################################################################################
# fv3jedi_soil_incr
################################################################################

list( APPEND sorc_files_fv3jedilandinc
    ./fv3jedi_add_land_increment.cc
    ./fv3jedi_add_land_increment.h
    ./soil_increments.hpp
    ./noahmp_snow_increments.hpp
)

ecbuild_add_executable( TARGET          fv3jedi_land_incr.x
                        SOURCES         ${sorc_files_fv3jedilandinc} )
target_compile_features( fv3jedi_land_incr.x PUBLIC cxx_std_17)
target_link_libraries( fv3jedi_land_incr.x PUBLIC NetCDF::NetCDF_CXX NetCDF::NetCDF_Fortran oops atlas fv3jedi)

################################################################################
