# Bear Creek above Evergreen, Colorado, in the storm of September 2013. The
# case itself needs downloaded data and is not run here
# (Tests/BearCreek/README.md). Included from Tests/CMakeLists.txt.
# CMAKE_CURRENT_SOURCE_DIR is Tests/.
#
# bear_creek_helpers: the unit tests of the helpers of
# prepare_bear_creek.py, compare_bear_creek.py (both now in
# tools/flume_prep: gauged_basin.py, basin_scores.py) and screen_soil_water.py,
# with no download (the soil grids of two map units worked by hand from
# Table 4-7 of the SWMM manual, the conductivity from SSURGO's ksat and
# where that table comes from, the run domain, the row order of the
# grids, the gauge discharge from the cumulative outflow, the capacity and
# the grids of the soil layer, the soil options and their ranges, and the
# two stores of the screen). Needs numpy; not registered without it.
#
# bear_creek_snow_and_loss: the unit tests of compare_snow_and_loss.py, with no
# download (the store of snow, the laws of the loss, the scores, the files and
# the options). Needs numpy; parts of it need pyproj, netCDF4 or rasterio.
set(bear_creek_dir ${CMAKE_CURRENT_SOURCE_DIR}/BearCreek)

execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy"
                RESULT_VARIABLE bear_creek_py OUTPUT_QUIET ERROR_QUIET)
if(bear_creek_py EQUAL 0)
    add_test(NAME bear_creek_helpers
        COMMAND ${Python3_EXECUTABLE} ${bear_creek_dir}/test_bear_creek.py)
    set_tests_properties(bear_creek_helpers PROPERTIES LABELS "unit"
                         PASS_REGULAR_EXPRESSION "all passed"
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    add_test(NAME bear_creek_snow_and_loss
        COMMAND ${Python3_EXECUTABLE} ${bear_creek_dir}/test_snow_and_loss.py)
    set_tests_properties(bear_creek_snow_and_loss PROPERTIES LABELS "unit"
                         PASS_REGULAR_EXPRESSION "all passed"
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
else()
    message(STATUS "bear_creek_helpers and bear_creek_snow_and_loss not registered (numpy missing)")
endif()
