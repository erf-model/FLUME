# Las Flores Canyon below the Eaton Fire scar. The case itself needs
# downloaded data and is not run here (Tests/EatonLasFlores/README.md).
# Included from Tests/CMakeLists.txt, whose function (flume_add_regtest) it
# uses. CMAKE_CURRENT_SOURCE_DIR is Tests/.
#
# las_flores_helpers: the unit tests of the helpers of
# prepare_las_flores.py, with no download (texture classes, the Rawls
# table, the conductivity of the main map unit worked by hand, peak
# intensities, hyetographs, and the basin on a synthetic valley). Needs
# numpy; not registered without it.
#
# las_flores_basin_rain: the device that keeps the rain off every cell
# outside the basin (a canopy capacity of 1e5 mm there, 0 inside) on 20 x
# 20 cells of 10 m in four boxes on 2 ranks, 900 s, about 85 steps, under
# a second. The rain, intercepted and stored columns against the closed
# form at every line, and the depth in the basin and at the cell its
# mirror would hold, to 1000 machine epsilons.
set(las_flores_dir ${CMAKE_CURRENT_SOURCE_DIR}/EatonLasFlores)

execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy"
                RESULT_VARIABLE las_flores_numpy OUTPUT_QUIET ERROR_QUIET)
if(las_flores_numpy EQUAL 0)
    add_test(NAME las_flores_helpers
        COMMAND ${Python3_EXECUTABLE} ${las_flores_dir}/test_las_flores.py)
    set_tests_properties(las_flores_helpers PROPERTIES LABELS "unit"
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
else()
    message(STATUS "las_flores_helpers not registered (numpy missing)")
endif()

set(las_flores_setup ${FLUME_TEST_RUN_DIR}/las_flores_basin_rain_setup)
add_test(NAME las_flores_basin_rain_setup
    COMMAND ${Python3_EXECUTABLE} ${las_flores_dir}/check_basin_rain.py --write ${las_flores_setup})
set_tests_properties(las_flores_basin_rain_setup PROPERTIES LABELS "setup"
                     ENVIRONMENT PYTHONDONTWRITEBYTECODE=1
                     FIXTURES_SETUP las_flores_basin_rain_setup)
flume_add_regtest(las_flores_basin_rain NPROCS 2
    INPUTS ${las_flores_dir}/inputs_basin_rain
    ARGS flume.bed.file=${las_flores_setup}/bed.asc
         flume.interception.capacity_file=${las_flores_setup}/capacity.asc
         flume.rain.file=${las_flores_setup}/rain.txt
    CHECK ${Python3_EXECUTABLE} ${las_flores_dir}/check_basin_rain.py)
if(TEST las_flores_basin_rain)
    set_tests_properties(las_flores_basin_rain PROPERTIES
                         FIXTURES_REQUIRED las_flores_basin_rain_setup)
endif()
