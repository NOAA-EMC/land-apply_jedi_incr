
# When independently running (outside GDASApp) make sure to set GDASAPP_LAND_TESTDATA
# to local directory containing land/land_inc_fv3jedi
# on Ursa: GDASAPP_LAND_TESTDATA="/scratch4/NCEPDEV/land/data/DA/LAND_INC/land/land_inc_fv3jedi"

if(DEFINED ENV{GDASAPP_LAND_TESTDATA})
  set(GDASAPP_LAND_TESTDATA "$ENV{GDASAPP_LAND_TESTDATA}")
elseif(DEFINED ENV{GDASAPP_TESTDATA})
  set(GDASAPP_TESTDATA "$ENV{GDASAPP_TESTDATA}")
  set(GDASAPP_LAND_TESTDATA
      "${GDASAPP_TESTDATA}/land/land_inc_fv3jedi")
else()
  message(FATAL_ERROR
    "Neither GDASAPP_TESTDATA nor GDASAPP_LAND_TESTDATA is set.")
endif()

if(NOT IS_DIRECTORY "${GDASAPP_LAND_TESTDATA}")
  message(FATAL_ERROR
    "Land inc test data dir '${GDASAPP_LAND_TESTDATA}' was not found.")
endif()

add_subdirectory(soil)     
add_subdirectory(snow)
