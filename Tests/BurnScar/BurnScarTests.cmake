# A steep synthetic catchment under one storm, unburned, burned at low
# severity, half burned and burned at high severity, draining to a road on
# an embankment with a culvert. All synthetic, no measured data. Included
# from Tests/CMakeLists.txt, whose function (flume_add_regtest) it uses.
# CMAKE_CURRENT_SOURCE_DIR is Tests/. See Tests/BurnScar/README.md.
#
# burn_scar_setup and burn_scar_setup_fine write the bed, the burn grids,
# the table, the rain and the culvert on cells of 5 and 2.5 m.
#
# Four runs of 7200 s at 60 x 120 cells of 5 m, in 8 boxes of 30 x 30 on 4
# ranks, 3700 to 8600 steps each, a line of the log every step, 1.6 to 3.6 s
# each in Release on 4 ranks: burn_scar_unburned, burn_scar_low,
# burn_scar_half, burn_scar_high. Each checks rain and canopy against the
# closed form at every line, no water on the surface until the closed-form
# Green-Ampt ponding time, the loss against the runoff-at-once closed form
# (to 1e-4 of it, README.md), which assets flood, and peak outflow, volume
# out, volume through the culvert and time above at the road and the pad
# within 5 % of the values in README.md.
#
# burn_scar_unburned_after: burn_scar_unburned with
# flume.sources_in_stages = 0, so rain and infiltration both act after the
# stages; the loss bound then holds to round-off at every line, where the
# default run falls short of it by up to 0.072 m3 (5.1e-5 of it).
#
# burn_scar_high_fine: burn_scar_high on 120 x 240 cells of 2.5 m in 32
# boxes of 30 x 30, about 20000 steps, 21 s. Peak outflow and runoff volume
# within 2 % of those on 5 m, time above the road and the pad within 5 %.
# Boxes of 30 x 30 as on 5 m: with boxes of 60 x 60 the intercepted column,
# a sum of 3600 cumulative canopy stores per box, rounds by about 60
# machine epsilons of the rain while the canopy fills, and the water
# balance of run_case.py (64 epsilons of the totals between two lines)
# failed by 0.2 % at one line.
#
# burn_scar_compare: peak outflow and runoff volume rise from unburned to
# low, half and high.
#
# Failing runs (check_burn_scar.py must fail on each): see
# Tests/BurnScar/README.md, CTest.
#
# Not in Debug builds, which were not timed for these runs, nor without MPI.
# CMAKE_BUILD_TYPE is empty with multi-config generators, which then
# register the tests in every configuration.
if(CMAKE_BUILD_TYPE STREQUAL "Debug" OR NOT FLUME_MPI)
    return()
endif()
set(burn_scar_dir ${CMAKE_CURRENT_SOURCE_DIR}/BurnScar)
set(burn_scar_setup ${FLUME_TEST_RUN_DIR}/burn_scar_setup)
set(burn_scar_setup_fine ${FLUME_TEST_RUN_DIR}/burn_scar_setup_fine)
set(burn_scar_check ${Python3_EXECUTABLE} ${burn_scar_dir}/check_burn_scar.py)

add_test(NAME burn_scar_setup
    COMMAND ${Python3_EXECUTABLE} ${burn_scar_dir}/prepare_burn_scar.py --out ${burn_scar_setup})
add_test(NAME burn_scar_setup_fine
    COMMAND ${Python3_EXECUTABLE} ${burn_scar_dir}/prepare_burn_scar.py --cell 2.5
            --out ${burn_scar_setup_fine})
set_tests_properties(burn_scar_setup PROPERTIES LABELS "setup"
                     ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 FIXTURES_SETUP burn_scar_setup)
set_tests_properties(burn_scar_setup_fine PROPERTIES LABELS "setup"
                     ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 FIXTURES_SETUP burn_scar_setup_fine)

# A line of the log every step, for the ponding time.
set(burn_scar_common
    flume.rain.file=${burn_scar_setup}/rain.txt
    FILE=${burn_scar_setup}/culvert.inputs
    flume.log_int=1)
set(burn_scar_table flume.burn.table=${burn_scar_setup}/burn_table)

flume_add_regtest(burn_scar_unburned NPROCS 4
    INPUTS ${burn_scar_dir}/inputs_burn_scar
    ARGS flume.bed.file=${burn_scar_setup}/bed.asc ${burn_scar_common}
    CHECK ${burn_scar_check} unburned)

foreach(kind low half high)
    flume_add_regtest(burn_scar_${kind} NPROCS 4
        INPUTS ${burn_scar_dir}/inputs_burn_scar
        ARGS flume.bed.file=${burn_scar_setup}/bed.asc ${burn_scar_common} ${burn_scar_table}
             flume.burn.severity_file=${burn_scar_setup}/severity_${kind}.asc
        CHECK ${burn_scar_check} ${kind})
endforeach()

flume_add_regtest(burn_scar_unburned_after NPROCS 4
    INPUTS ${burn_scar_dir}/inputs_burn_scar
    ARGS flume.bed.file=${burn_scar_setup}/bed.asc ${burn_scar_common}
         flume.sources_in_stages=0
    CHECK ${burn_scar_check} unburned --split after)

# The pole's critical level is 0.04 m over the bed of its cell: on 2.5 m,
# 1.2625 + 0.04 = 1.3025 m (prepare_burn_scar.py --cell 2.5 prints it).
flume_add_regtest(burn_scar_high_fine NPROCS 4
    INPUTS ${burn_scar_dir}/inputs_burn_scar
    ARGS flume.bed.file=${burn_scar_setup_fine}/bed.asc
         flume.rain.file=${burn_scar_setup_fine}/rain.txt
         FILE=${burn_scar_setup_fine}/culvert.inputs flume.log_int=1
         flume.burn.table=${burn_scar_setup_fine}/burn_table
         flume.burn.severity_file=${burn_scar_setup_fine}/severity_high.asc
         "flume.n_cell=120 240"
         flume.gauges.pole.critical_elevation=1.3025
    CHECK ${burn_scar_check} fine --coarse ${FLUME_TEST_RUN_DIR}/burn_scar_high)
# About 20000 steps: the limit of ea_test4_points_10m rather than 120 s.
set_tests_properties(burn_scar_high_fine PROPERTIES TIMEOUT 300)

add_test(NAME burn_scar_compare
    COMMAND ${burn_scar_check} compare --runs
            ${FLUME_TEST_RUN_DIR}/burn_scar_unburned ${FLUME_TEST_RUN_DIR}/burn_scar_low
            ${FLUME_TEST_RUN_DIR}/burn_scar_half ${FLUME_TEST_RUN_DIR}/burn_scar_high)
set_tests_properties(burn_scar_compare PROPERTIES LABELS "regression"
                     ENVIRONMENT PYTHONDONTWRITEBYTECODE=1
                     FIXTURES_REQUIRED "burn_scar_runs")

foreach(t burn_scar_unburned burn_scar_low burn_scar_half burn_scar_high burn_scar_unburned_after)
    set_tests_properties(${t} PROPERTIES FIXTURES_REQUIRED burn_scar_setup)
endforeach()
set_tests_properties(burn_scar_unburned burn_scar_low burn_scar_half
                     PROPERTIES FIXTURES_SETUP burn_scar_runs)
set_tests_properties(burn_scar_high PROPERTIES FIXTURES_SETUP "burn_scar_runs;burn_scar_high_run")
set_tests_properties(burn_scar_high_fine PROPERTIES
                     FIXTURES_REQUIRED "burn_scar_setup_fine;burn_scar_high_run")
