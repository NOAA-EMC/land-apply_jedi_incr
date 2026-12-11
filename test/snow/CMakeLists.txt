# test adding snow increment with fv3-jedi_snow_inc
file(MAKE_DIRECTORY "${PROJECT_BINARY_DIR}/test/testrun")
add_test(NAME test_fv3jedi_snow_incr
         COMMAND ${PROJECT_SOURCE_DIR}/test/snow/fv3jedi_snow_incr.sh ${PROJECT_BINARY_DIR} ${CMAKE_SOURCE_DIR}
         WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/test/testrun)
set_tests_properties(test_fv3jedi_snow_incr
    PROPERTIES ENVIRONMENT "GDASAPP_LAND_TESTDATA=$ENV{GDASAPP_LAND_TESTDATA}")
