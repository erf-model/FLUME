# ---------------------------------------------------------------------------
# A FLUME run scored against a stage gauge and high-water marks
# (Tests/GaugeScores/README.md). Included from the tools block of
# Tests/CMakeLists.txt, so only when the packages of tools/ import.
#
# gauge_scores_prep runs tools/prepare_gauges.py on the synthetic record of
# data/usgs/ and on marks.csv; gauge_scores runs FLUME on inputs with the
# gauges.inputs it writes and checks the scores of tools/compare_gauges.py
# against closed-form values (check_gauge_scores.py).
# ---------------------------------------------------------------------------
set(gs_dir ${CMAKE_CURRENT_SOURCE_DIR}/GaugeScores)
set(gs_prep ${FLUME_TEST_RUN_DIR}/gauge_scores_prep)
add_test(NAME gauge_scores_prep
         COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tools/prepare_gauges.py
                 --crs EPSG:26918 --lower 594400 4523600 --cells 40 30 --cell 25
                 --start 2021-09-01T18:00 --end 2021-09-01T18:01
                 --sites ${gs_dir}/sites.txt --data ${gs_dir}/data --out ${gs_prep}
                 --marks ${gs_dir}/marks.csv --mark-columns x y z id --mark-crs EPSG:26918)
set_tests_properties(gauge_scores_prep PROPERTIES LABELS tools
                     ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 FIXTURES_SETUP gauge_scores)
# On 3 ranks (boxes of 16 cells): a lake at rest at 10 m on the plane bed
# 9 + 0.001 x + 0.002 y. The gauge in cell (6, 3) and the marks in cells
# (10, 2), (2, 9), (20, 8), (30, 20) and (35, 25): each cell has its own bed, so a
# cell read as (j, i), or a file format compare_gauges.py does not read,
# fails the check.
flume_add_regtest(gauge_scores NPROCS 3
    INPUTS ${gs_dir}/inputs
    ARGS FILE=${gs_prep}/gauges.inputs
    CHECK ${Python3_EXECUTABLE} ${gs_dir}/check_gauge_scores.py ${gs_prep}
          ${CMAKE_SOURCE_DIR}/tools)
if(TEST gauge_scores)
    set_tests_properties(gauge_scores PROPERTIES FIXTURES_REQUIRED gauge_scores
                         LABELS "regression;tools" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
endif()
