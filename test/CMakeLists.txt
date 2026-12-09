
if(DEFINED ENV{GDASAPP_LAND_TESTDATA})
    set(GDASAPP_LAND_TESTDATA "$ENV{GDASAPP_LAND_TESTDATA}")
    if(NOT IS_DIRECTORY "${GDASAPP_LAND_TESTDATA}/soil")
      message(FATAL_ERROR
            "Soil inc test data dir  '${GDASAPP_LAND_TESTDATA}/soil' was not found."
            "Set GDASAPP_LAND_TESTDATA to a directory containing 'soil'."
        )
    endif()
    if(NOT IS_DIRECTORY "${GDASAPP_LAND_TESTDATA}/snow")
      message(FATAL_ERROR
            "Snow inc test data dir  '${GDASAPP_LAND_TESTDATA}/snow' was not found."
            "Set GDASAPP_LAND_TESTDATA to a directory containing 'snow'."
        )
    endif()    
endif()    
# ToDO: store and get soil test data to/from EMC FTP server with the rest of GDASApp test data

# When independently running (outside GDASApp) make sure to set GDASAPP_LAND_TESTDATA

#IF(DEFINED ENV{GDASAPP_TESTDATA})
#  set(GDASAPP_TESTDATA "$ENV{GDASAPP_TESTDATA}")
#  set(GDASAPP_LAND_TESTDATA ${GDASAPP_TESTDATA})
#  if(NOT IS_DIRECTORY "${GDASAPP_LAND_TESTDATA}/soil")
#    message(FATAL_ERROR
#	    "Soil inc test data dir  '${GDASAPP_LAND_TESTDATA}/soil' was not found."
#	    "Set GDASAPP_TESTDATA to a directory containing 'soil'."
#      )
#  endif()
#ELSE()
#  if(DEFINED ENV{GDASAPP_LAND_TESTDATA})
#    set(GDASAPP_LAND_TESTDATA "$ENV{GDASAPP_LAND_TESTDATA}")
#    if(NOT IS_DIRECTORY "${GDASAPP_LAND_TESTDATA}/soil")
#      message(FATAL_ERROR
#            "Soil inc test data dir  '${GDASAPP_LAND_TESTDATA}/soil' was not found."
#	    "Set GDASAPP_LAND_TESTDATA to a directory containing 'soil'."
#        )
#    endif()
#  else()
#    message(FATAL_ERROR
#	    "Neither GDASAPP_TESTDATA nor GDASAPP_LAND_TESTDATA set."
#      )
#  endif()
#ENDIF()

## create testrun dir
#file(MAKE_DIRECTORY ${PROJECT_BINARY_DIR}/test/testrun)
## create testinput dir
#file(MAKE_DIRECTORY ${PROJECT_BINARY_DIR}/test/testinput)
## create testout dir
#file(MAKE_DIRECTORY ${PROJECT_BINARY_DIR}/test/testoutput)
## create testreference dir
#file(MAKE_DIRECTORY ${PROJECT_BINARY_DIR}/test/testreference)

add_subdirectory(soil)     
add_subdirectory(snow)
