# North Clear Creek above its mouth near Black Hawk, Colorado, in the storm
# of September 2013, with the values of the Bear Creek case unchanged. The
# case itself needs downloaded data and is not run here
# (Tests/NorthClearCreek/README.md). Included from Tests/CMakeLists.txt.
# CMAKE_CURRENT_SOURCE_DIR is Tests/.
#
# north_clear_creek_helpers: test_north_clear_creek.py, with no download
# (the deck and the Manning table against those of Tests/BearCreek, value
# for value; the site and the sites that are refused; the run domain that
# starts on the south face of the gauge's row and the basin cells it
# leaves out; the scores on the water that leaves across the south side;
# --coarsen; the helpers of check_rain_gauges.py and check_long_record.py
# against values worked by hand).
# Needs numpy; not registered without it.
set(north_clear_creek_dir ${CMAKE_CURRENT_SOURCE_DIR}/NorthClearCreek)

execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy"
                RESULT_VARIABLE north_clear_creek_py OUTPUT_QUIET ERROR_QUIET)
if(north_clear_creek_py EQUAL 0)
    add_test(NAME north_clear_creek_helpers
        COMMAND ${Python3_EXECUTABLE} ${north_clear_creek_dir}/test_north_clear_creek.py)
    set_tests_properties(north_clear_creek_helpers PROPERTIES LABELS "unit"
                         PASS_REGULAR_EXPRESSION "all passed"
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
else()
    message(STATUS "north_clear_creek_helpers not registered (numpy missing)")
endif()
