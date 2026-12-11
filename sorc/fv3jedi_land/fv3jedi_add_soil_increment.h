#pragma once

#include <string>
#include <map>
#include <vector>

#include "eckit/config/LocalConfiguration.h"

#include "fv3jedi/Geometry/Geometry.h"
#include "fv3jedi/Increment/Increment.h"
#include "fv3jedi/State/State.h"

#include "oops/base/Variables.h"
#include "oops/interface/VariableChange.h"
#include "oops/mpi/mpi.h"
#include "oops/runs/Application.h"
#include "oops/util/DateTime.h"
#include "oops/util/Duration.h"
#include "oops/util/Logger.h"

#include "soil_increments.hpp"
#include "noahmp_snow_increments.hpp"

namespace landincr {
  /**
   * AddLandIncrement Class Implementation
   *
   */

  class AddLandIncrement : public oops::Application {
   public:
    explicit AddLandIncrement(const eckit::mpi::Comm & comm = oops::mpi::world())
      : Application(comm) {}

    virtual ~AddLandIncrement() {}

    static const std::string classname() {return "landincr::AddLandIncrement";}

    int execute(const eckit::Configuration & fullConfig) const override {

      int myrank = this->getComm().rank();

      // We assume both state and increment are in the same geometry
      // const ijedi::Geometry<fv3jedi::Traits> geom_(eckit::LocalConfiguration(fullConfig, "geometry"),this->getComm());
      fv3jedi::Geometry geom_(eckit::LocalConfiguration(fullConfig, "geometry"),this->getComm());
      // oops::Log::info() << "geom ny "<<geom_.npy() << " nx " << geom_.npx() << std::endl;

      // Read state
      // ijedi::State<ijedi::Traits> xx(geom_, eckit::LocalConfiguration(fullConfig, "background state"));
      fv3jedi::State xx(geom_, eckit::LocalConfiguration(fullConfig, "background state"));
      oops::Log::test() << "Background state: " << xx << std::endl;

      atlas::FieldSet bkg_fs;
      xx.toFieldSet(bkg_fs);

      const auto read_fields = [&bkg_fs](const std::string& field_name) {
        if (!bkg_fs.has(field_name)) {
          oops::Log::error() << "Missing required field " << field_name
                             << " in state FieldSet. Aborting." << std::endl;
          throw eckit::BadValue("Missing required field in state FieldSet", Here());
        }
        return atlas::array::make_view<double, 2>(bkg_fs[field_name]);
      };

      // common fields (to soil and snow)
      const std::vector<std::string> bkg_vec_common = {"sheleg", "stc", "slmsk", "vtype", "stype"} 
      
      std::map<std::string, atlas::array::ArrayView<double, 2>> bkg_views;
      for (const std::string& field_name : bkg_vec_common) {
        bkg_views.emplace(field_name, read_fields(field_name));
      }
      auto bkgv_swe = bkg_views.at("sheleg");
      auto bkgv_stc = bkg_views.at("stc");
      auto bkgv_slmsk = bkg_views.at("slmsk");
      auto bkgv_vtype = bkg_views.at("vtype");
      auto bkgv_stype = bkg_views.at("stype");
      // oops::Log::info() << "Finished reading background state" << std::endl;
      
      // mask, vtype and stype to integers
      int len_land_vec = bkg_fs["sheleg"].shape(0);
      int lsoil = bkg_fs["stc"].shape(1);
      if (lsoil != lsoilc) {
	 oops::Log::error() << "lsoil " << lsoil << " must be equal to " << lsoilc << std::endl;
	 throw eckit::BadValue("The expected number of soil layers is "+std::toString(lsoilc), Here());
      }

      // state vectors. TODO: do this in the fort-cpp interface
      auto bkg_swe = viewToVector1D(bkgv_swe);
      auto bkg_stc = viewToVector2D(bkgv_stc);
      auto bk_bkg_stc = viewToVector2D(bkgv_stc);
      // Adjust grid cells for ice fraction if field exists
      std::vector<double> bkg_fice;
      if (bkg_fs.has("fraction_of_ice") ) {
          auto bkgv_fice = atlas::array::make_view<double, 2>(bkg_fs["fraction_of_ice"]);
          bkg_fice = viewToVector1D(bkgv_fice);
      } else {
          oops::Log::warning() << "Field fice not found. Setting all to zero." << std::endl;
          bkg_fice.assign(len_land_vec, 0.0);
      }

      // stype and vtype as int 
      std::vector<int> ivtype(len_land_vec, -1);
      std::vector<int> istype(len_land_vec, -1);
      std::vector<int> soil_mask(len_land_vec, -1);  // 
      for (int i = 0; i < len_land_vec; ++i) {
        ivtype[i] = static_cast<int>(bkgv_vtype(i, 0));
        istype[i] = static_cast<int>(bkgv_stype(i, 0));
        soil_mask[i] = static_cast<int>(bkgv_slmsk(i, 0));
      }

      // read/construct mask for landice and snow tiles
      // std::vector<int> mask_landice(geom_.nlevsfc(), 0);
      // std::vector<int> soil_mask(len_land_vec, 0);
      // TODO: check if landfrac and icefrac are relevant for mask
      // SoilIncrements::calculateLandIncrementMask(bkg_swe, bkg_vtype, bkg_stype,
      //                        len_land_vec, veg_type_landice, soil_mask);
      soil_increments::calculate_landinc_mask(bkg_swe, ivtype, istype, bkg_fice,
                      len_land_vec, veg_type_landice, soil_mask);

      // Read increment
      // oops::Log::info() << "Reading increment" << std::endl;
      const eckit::LocalConfiguration incParams(fullConfig, "increment");
      oops::Variables incVars(incParams, "variables");
      // ijedi::Increment<ijedi::Traits> dx(geom_, incVars, xx.validTime());
      fv3jedi::Increment dx(geom_, incVars, xx.validTime());
      dx.read(incParams);
      oops::Log::test() << "Increment: " << dx << std::endl;

      bool upd_stc = false, upd_slc = false, upd_snowd = false;
      atlas::FieldSet inc_fs;
      dx.toFieldSet(inc_fs);

      int lsoil_incr = incParams.getInt("lsoil_incr");
      std::vector<std::vector<double>> stc_inc(len_land_vec, std::vector<double>(lsoil_incr, 0.0f));
      if (inc_fs.has("stc")) {
        auto stcv_inc = atlas::array::make_view<double, 2>(inc_fs["stc"]);
        stc_inc = viewToVector2D(stcv_inc);
        upd_stc = true;
        oops::Log::info() << "Updating stc" << std::endl;
      }
      
      std::vector<std::vector<double>> slc_inc(len_land_vec, std::vector<double>(lsoil_incr, 0.0f));
      if (inc_fs.has("slc")) {
        auto slcv_inc = atlas::array::make_view<double, 2>(inc_fs["slc"]);
        slc_inc = viewToVector2D(slcv_inc);
        upd_slc = true;
        oops::Log::info() << "Updating slc" << std::endl;
      }
      
      std::vector<double> snd_inc(len_land_vec, 0.0f);
      if (inc_fs.has("totalSnowDepth")) {
        auto sndv_inc = atlas::array::make_view<double, 2>(inc_fs["totalSnowDepth"]);
        snd_inc = viewToVector1D(sndv_inc);
        upd_snowd = true;
        oops::Log::info() << "Updating snowd" << std::endl;
      }
      // oops::Log::info() << "Done reading increment. len_land_vec: " << len_land_vec << std::endl;
 
      // soil fields
      const std::vector<std::string> bkg_vec_smc = {"slc", "soilMoistureVolumetric"};
      // snow fields
      const std::vector<std::string> bkg_vec_snd = {"totalSnowDepth", "snowxy", "sneqvoxy",
                                     "zsnsoxy", "tsnoxy", "snicexy", "snliqxy"}
      
      std::vector<std::vector<double>> bkg_slc, bkg_smc;
      snow_increments::NoahMPSnowState snow_state;

      if (upd_snowd) {

         for (const std::string& field_name : bkg_vec_snd) {
             bkg_views.emplace(field_name, read_fields(field_name));
         }
         
	 snow_state.resize(len_land_vec);

         for (std::size_t i = 0; i < len_land_vec; ++i) {
             snow_state.swe[i] = bkgv_swe(i, 0);
             snow_state.snow_depth[i] = bkg_views.at("totalSnowDepth")(i, 0);
             snow_state.active_snow_layers[i] = bkg_views.at("snowxy")(i, 0);
             snow_state.swe_previous[i] = bkg_views.at("sneqvoxy")(i, 0);
         
             // Noah-MP snow arrays can have upto three active snow layers.
             for (std::size_t k = 0; k < snow_increments::kSnowLayers; ++k) {
               snow_state.temperature_snow[i][k] = bkg_views.at("tsnoxy")(i, k);
         
               snow_state.snow_ice_layer[i][k] = bkg_views.at("snicexy")(i, k);
         
               snow_state.snow_liq_layer[i][k] = bkg_views.at("snliqxy")(i, k);
             }
         
             // zsnsoxy has seven interfaces.
             for (std::size_t k = 0; k < snow_increments::kSnowInterfaces; ++k) {
               snow_state.snow_soil_interface[i][k] = bkg_views.at("zsnsoxy")(i, k);
             }
         
             // The Fortran code uses the first soil-temperature layer.
             snow_state.temperature_soil[i] = bkgv_stc(i, 0);
         }
        
	 // zero out incs at mask not equal to 1
	 for (int i = 0; i < len_land_vec; ++i) {
              if (soil_mask[i] != 1) {
                  snd_inc[i][j] = 0.0;
              }
          }

      } else if (upd_stc || upd_slc) {

          for (const std::string& field_name : bkg_vec_smc) {
              bkg_views.emplace(field_name, read_fields(field_name));
          }
          bkg_slc = viewToVector2D(bkg_views.at("slc"));
          bkg_smc = viewToVector2D(bkg_views.at("soilMoistureVolumetric"));
    
          // zero out increments for mask not equal to 1
          for (int i = 0; i < len_land_vec; ++i) {
              if (soil_mask[i] != 1) {
                  for (int j = 0; j < lsoil_incr; ++j) {
                      stc_inc[i][j] = 0.0;
                      slc_inc[i][j] = 0.0;
                  }
              }
          }
      } else {
          oops::Log::error() << "No valid increment variable specified. Aborting." << std::endl;
          throw eckit::BadValue("Missing required increment variable(s) ", Here());
      }


      // Add increment to state
      // TODO: see if we can sync xx and dx configs, zero-out dx, then xx += dx;
      bool print_summary = false, print_debug = false;
      fullConfig.get("print_summary", print_summary);
      fullConfig.get("print_debug", print_debug);
      double noincr_threshold = 999999999.9;
      incParams.get("noincr_threshold", noincr_threshold);

      if (upd_snowd) { 

          snow_increments::NoahMPSnowIncrementer::updateAllLayers(
          nland,
          snow_depth_increment,
          snow_state,
          noincr_threshold,
          print_summary,
          print_debug);
  
          // Copy the updated land-vector state back to Atlas.
          for (std::size_t i = 0; i < nland; ++i) {
            bkgv_swe(i, 0) = snow_state.swe[i];
            snow_depth_view(i, 0) = snow_state.snow_depth[i];
            active_layers_view(i, 0) = snow_state.active_snow_layers[i];
            swe_previous_view(i, 0) = snow_state.swe_previous[i];
      
            for (std::size_t k = 0; k < snow_increments::kSnowLayers; ++k) {
              snow_temperature_view(i, k) = snow_state.temperature_snow[i][k];
      
              snow_ice_view(i, k) = snow_state.snow_ice_layer[i][k];
      
              snow_liq_view(i, k) = snow_state.snow_liq_layer[i][k];
            }
      
            for (std::size_t k = 0; k < snow_increments::kSnowInterfaces; ++k) {
              interface_view(i, k) = snow_state.snow_soil_interface[i][k];
            }
          }
      } else {
          std::vector<int> stc_updated(len_land_vec, 0);
          std::vector<int> slc_updated(len_land_vec, 0);
          
          soil_increments::add_increment_soil(lsoil_incr,stc_inc, slc_inc,bkg_stc, bkg_smc, bkg_slc, 
    		       stc_updated, slc_updated, soil_mask, len_land_vec, lsoil, myrank, 
    		       upd_stc, upd_slc, print_summary, print_debug);
    
          // post-increment adjustments to ensure consistency b/n soil T and soil M
          soil_increments::apply_land_da_adjustments_soil(lsoil_incr, isot, ivegsrc, len_land_vec, lsoil,
    		     istype, soil_mask,
    		     bk_bkg_stc, bkg_stc, bkg_smc, bkg_slc,
                         stc_updated, slc_updated, zsoil,
                         upd_stc, upd_slc, myrank, print_summary, print_debug);
    
          // update state
          for (size_t i = 0; i < bkg_stc.size(); ++i) {
            for (size_t j = 0; j < bkg_stc[i].size(); ++j) {
              bkgv_stc(i, j) = bkg_stc[i][j];
              bkgv_slc(i, j) = bkg_slc[i][j];
              bkgv_smc(i, j) = bkg_smc[i][j];
            }
          }
      }

      xx.fromFieldSet(bkg_fs);      
      oops::Log::test() << "Updated State: " << xx << std::endl;

      // Write updated state to file
      xx.write(eckit::LocalConfiguration(fullConfig, "output state"));

      return 0;
    }

   private:
      const std::vector<double> zsoil = { -0.1, -0.4, -1.0, -2.0 };
      static constexpr int veg_type_landice = 15;
      static constexpr int lsoilc = 4;     // zsoil is hard-coded for 4 layers
      static constexpr int ivegsrc = 1;   // The NOAHMP LSM expects that the ivegsrc physics parameter is 1
      static constexpr int isot = 1;      // Noahmp expects 1
      // hard coded defaults--unlikely to change
      bool frac_grid = true;
      float fice_threshold = 0.0;
      float lfrac_threshold = 0.0001;
      
      std::vector<double> viewToVector1D(const atlas::array::ArrayView<double, 2>& view) const {
        std::vector<double> vector1D(view.shape(0),0.0);
        for (size_t i = 0; i < view.shape(0); ++i) {
            vector1D[i] = view(i, 0); 
        }
        return vector1D;
      }  

       std::vector<std::vector<double>> viewToVector2D(const atlas::array::ArrayView<double, 2>& view) const {
	std::vector<std::vector<double>> vector2D(view.shape(0), std::vector<double>(view.shape(1),0.0));
        for (size_t i = 0; i < view.shape(0); ++i) {
          for (size_t j = 0; j < view.shape(1); ++j) {
            vector2D[i][j] = view(i, j);
          }
        }
        return vector2D;
      }

      // -----------------------------------------------------------------------------
      std::string appname() const override {
        return "landincr::AddLandIncrement";
      }
  };
}  // namespace land-apply_jedi_incr
