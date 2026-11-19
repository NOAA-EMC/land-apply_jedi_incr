
# ToDO: store and get soil test data to/from EMC FTP server with the rest of GDASApp test data
# When independently running (outside GDASApp) set GDASAPP_UNIT_TEST_DATA_PATH

IF(DEFINED ENV{GDASAPP_UNIT_TEST_DATA_PATH})
  set(GDASAPP_UNIT_TEST_DATA_PATH "$ENV{GDASAPP_UNIT_TEST_DATA_PATH}")
  if(EXISTS "${GDASAPP_UNIT_TEST_DATA_PATH}/soil")
    file(COPY "${GDASAPP_UNIT_TEST_DATA_PATH}/soil" DESTINATION ${CMAKE_CURRENT_BINARY_DIR})
  else()
    message(FATAL_ERROR
      "GDASAPP_UNIT_TEST_DATA_PATH is set to '${GDASAPP_UNIT_TEST_DATA_PATH}', but 'soil' was not found there. "
      "Set GDASAPP_UNIT_TEST_DATA_PATH to a directory containing 'soil'."
      )
  endif()
ELSE()
    message(FATAL_ERROR
      "Set GDASAPP_UNIT_TEST_DATA_PATH to a directory containing 'soil'."
      )
ENDIF()

# create testrun dir
file(MAKE_DIRECTORY ${PROJECT_BINARY_DIR}/test/testrun)

# create testout dir
file(MAKE_DIRECTORY ${PROJECT_BINARY_DIR}/test/testoutput)

# create testreference dir
file(MAKE_DIRECTORY ${PROJECT_BINARY_DIR}/test/testreference)


add_subdirectory(soil)      # 
#add_subdirectory(snow) # ToDO: add snow da tests if necessary
