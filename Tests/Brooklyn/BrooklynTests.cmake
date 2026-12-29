# The validation basin of Annis, Badas and Mascaro (2026) in Brooklyn. The
# runs need downloaded data and are not tests (Tests/Brooklyn/README.md).
# Included from Tests/CMakeLists.txt. CMAKE_CURRENT_SOURCE_DIR is Tests/.
#
# brooklyn_helpers: the helpers of prepare_brooklyn.py, compare_brooklyn.py
# and plot_ida.py, with no download (rain that varies shed from two roofs by
# hand, the rain grids of tools/prepare_rain.py on the terrain and each check
# of them, a whole case on made files with rain from grids and from the gauge
# record, the times and areas of plot_ida.py). Needs numpy; the parts that
# need scipy, rasterio, pyshp and pyproj are left out, with a line, without
# them.
set(brooklyn_dir ${CMAKE_CURRENT_SOURCE_DIR}/Brooklyn)

execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy"
                RESULT_VARIABLE brooklyn_py OUTPUT_QUIET ERROR_QUIET)
if(brooklyn_py EQUAL 0)
    add_test(NAME brooklyn_helpers
        COMMAND ${Python3_EXECUTABLE} ${brooklyn_dir}/test_brooklyn.py)
    set_tests_properties(brooklyn_helpers PROPERTIES LABELS "unit"
                         PASS_REGULAR_EXPRESSION "all passed"
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
else()
    message(STATUS "brooklyn_helpers not registered (numpy missing)")
endif()
