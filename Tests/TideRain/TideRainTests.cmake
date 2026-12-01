# A town on a tidal creek: a king tide, 6 h of rain, and eight outfalls
# with flap gates. All synthetic, no measured data. Included from
# Tests/CMakeLists.txt, whose function (flume_add_regtest) it uses.
# CMAKE_CURRENT_SOURCE_DIR is Tests/. See Tests/TideRain/README.md.
#
# tide_rain_setup writes the bed, the buildings, the tides, the rain, the
# creek inflow and the two outfall decks (gates and no gates).
#
# Four runs of 22356 s (half a tidal period) at 100 x 80 cells of 10 m, in
# 4 boxes of 50 x 40 on 3 ranks (an uneven split), 38000 to 46000 steps each, 30 to
# 90 s each in Release:
#   tide_rain_tide_only: the king tide, no rain. The tide reaches the creek
#     (creek_low at 1.55 m or more); no lowland cell is wet and no water
#     passes an outfall.
#   tide_rain_rain_only: the rain at mean sea level. The outfalls drain the
#     town: at most 5000 m2 flooded to 0.15 m.
#   tide_rain_compound: the rain at the king tide. For each outfall, from
#     the gauges on its pit and its creek cell: while the creek stands
#     0.01 m above the pit (0.24 to 3.79 h), no water passes it; while the
#     pit stands 0.01 m above the creek, with water in it, water leaves the
#     town; no water ever comes in. At least 60000 m2 flooded to 0.15 m,
#     and the lowland gauge at 0.4 m or more.
#   tide_rain_no_gates: as compound, without the gates. Each outfall brings
#     the tide in while the creek is above its pit; at least 90000 m2
#     flooded.
# tide_rain_compare: compound > tide only + rain only, and no gates >
# compound, in flooded area.
#
# Failing runs, checked on 30 November 2026: the gate never shut
# (Source/FLUME_Culverts.cpp, the flap-gate return made dead): tide_only
# fails (1350 lowland cells wet) and compound fails (water comes in through
# o1s at 838 s); banks at 1.4 m instead of 2.0 m, below high water:
# tide_only fails (the tide overtops); tide_only with gates_open.inputs
# fails. Each check mode also fails on the runs of the other modes, and
# compare fails with the compound and rain-only runs swapped.
#
# The box seams lie at i = 50 and on the creek centre line (j = 40), so
# both ends of each outfall are in one box; the culvert sum across ranks
# is tested in Tests/Culverts. The answers on 1, 3 and 4 ranks give the
# same checked numbers.
#
# Not in Debug builds, which were not timed for these runs, nor without MPI.
if(CMAKE_BUILD_TYPE STREQUAL "Debug" OR NOT FLUME_MPI)
    return()
endif()
set(tide_rain_dir ${CMAKE_CURRENT_SOURCE_DIR}/TideRain)
set(tide_rain_setup ${FLUME_TEST_RUN_DIR}/tide_rain_setup)
set(tide_rain_check ${Python3_EXECUTABLE} ${tide_rain_dir}/check_tide_rain.py)

add_test(NAME tide_rain_setup
    COMMAND ${Python3_EXECUTABLE} ${tide_rain_dir}/prepare_tide_rain.py --out ${tide_rain_setup})
set_tests_properties(tide_rain_setup PROPERTIES LABELS "setup"
                     ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 FIXTURES_SETUP tide_rain_setup)

set(tide_rain_common
    flume.bed.file=${tide_rain_setup}/bed.asc
    flume.buildings.file=${tide_rain_setup}/buildings.asc
    flume.bc.creek.file=${tide_rain_setup}/inflow.txt)
set(tide_rain_rain
    flume.rain.type=hyetograph flume.rain.file=${tide_rain_setup}/rain.txt
    flume.rain.interpolation=linear)

flume_add_regtest(tide_rain_tide_only NPROCS 3
    INPUTS ${tide_rain_dir}/inputs_town
    ARGS ${tide_rain_common} FILE=${tide_rain_setup}/outfalls.inputs
         flume.bc.sea.file=${tide_rain_setup}/tide_high.txt
    CHECK ${tide_rain_check} tide_only)

flume_add_regtest(tide_rain_rain_only NPROCS 3
    INPUTS ${tide_rain_dir}/inputs_town
    ARGS ${tide_rain_common} FILE=${tide_rain_setup}/outfalls.inputs
         flume.bc.sea.file=${tide_rain_setup}/tide_mean.txt ${tide_rain_rain}
    CHECK ${tide_rain_check} rain_only --max-area 5000)

flume_add_regtest(tide_rain_compound NPROCS 3
    INPUTS ${tide_rain_dir}/inputs_town
    ARGS ${tide_rain_common} FILE=${tide_rain_setup}/outfalls.inputs
         flume.bc.sea.file=${tide_rain_setup}/tide_high.txt ${tide_rain_rain}
    CHECK ${tide_rain_check} compound --min-area 60000 --min-gauge 0.4)

flume_add_regtest(tide_rain_no_gates NPROCS 3
    INPUTS ${tide_rain_dir}/inputs_town
    ARGS ${tide_rain_common} FILE=${tide_rain_setup}/gates_open.inputs
         flume.bc.sea.file=${tide_rain_setup}/tide_high.txt ${tide_rain_rain}
    CHECK ${tide_rain_check} no_gates --min-area 90000)

set(tide_rain_runs tide_rain_tide_only tide_rain_rain_only tide_rain_compound tide_rain_no_gates)
foreach(t IN LISTS tide_rain_runs)
    set_tests_properties(${t} PROPERTIES FIXTURES_REQUIRED tide_rain_setup
                         FIXTURES_SETUP ${t} TIMEOUT 300
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
endforeach()

add_test(NAME tide_rain_compare
    COMMAND ${tide_rain_check} compare
            ${FLUME_TEST_RUN_DIR}/tide_rain_tide_only ${FLUME_TEST_RUN_DIR}/tide_rain_rain_only
            ${FLUME_TEST_RUN_DIR}/tide_rain_compound ${FLUME_TEST_RUN_DIR}/tide_rain_no_gates)
set_tests_properties(tide_rain_compare PROPERTIES LABELS "regression"
                     FIXTURES_REQUIRED "${tide_rain_runs}"
                     ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
