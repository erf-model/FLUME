# ---------------------------------------------------------------------------
# Scenario runs of tools/run_scenarios.py (Tests/ScenarioRuns/README.md).
# Included from Tests/CMakeLists.txt when numpy imports (the design storm
# of each scenario is written by tools/prepare_design_storm.py).
#
# scenario_runs_setup writes the substation of Tests/Substation, the
# critical levels and the river levels. scenario_runs_write writes the four
# scenarios of scenarios.csv, each with the 25-year 1-hour storm of Rock
# Valley, IA: the design flood with the sump pump in service and out of
# service from 3600 to 7200 s (group design), and the river 0.1 m under the
# wall crest and 0.3 m over it (group river). scenario_runs_run runs them
# one after another, 10800 s each, about 15 s each on 2 ranks in Release. scenario_runs_gather
# writes the tables. scenario_runs_check reads the files FLUME wrote with its
# own parser and checks the tables against them, the rain against the storm
# depth and the pump against its outage.
#
# Not in Debug builds, which were not timed for these runs (as
# Tests/Substation, CMAKE_BUILD_TYPE is empty with multi-config generators,
# which then register the tests). Without MPI the runs go without a launcher
# (--np 0).
# ---------------------------------------------------------------------------
if(CMAKE_BUILD_TYPE STREQUAL "Debug")
    return()
endif()
set(scen_dir ${CMAKE_CURRENT_SOURCE_DIR}/ScenarioRuns)
set(scen_setup ${FLUME_TEST_RUN_DIR}/scenario_runs_setup)
set(scen_out ${FLUME_TEST_RUN_DIR}/scenario_runs)
set(scen_tool ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tools/run_scenarios.py)
# The launcher of every other test (flume_launcher in Tests/CMakeLists.txt),
# with {np} for the ranks, as one string for --launcher: each word quoted
# for the shell-like split of run_scenarios.py.
if(FLUME_MPI)
    flume_launcher(scen_words "{np}")
    set(scen_launcher "")
    foreach(w ${scen_words})
        string(REPLACE "\\" "\\\\" w "${w}")
        string(REPLACE "\"" "\\\"" w "${w}")
        string(APPEND scen_launcher " \"${w}\"")
    endforeach()
    string(STRIP "${scen_launcher}" scen_launcher)
    set(scen_launch --np 2 --launcher ${scen_launcher})
    set(scen_procs 2)
else()
    set(scen_launch --np 0)
    set(scen_procs 1)
endif()
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(scen_single --single)
else()
    set(scen_single "")
endif()

add_test(NAME scenario_runs_setup
         COMMAND ${Python3_EXECUTABLE} ${scen_dir}/prepare_scenario_runs.py --out ${scen_setup})
set(scen_write_args
    --scenarios ${scen_setup}/scenarios.csv
    --deck ${CMAKE_CURRENT_SOURCE_DIR}/Substation/inputs_substation
    --out ${scen_out}
    --pfds ${CMAKE_CURRENT_SOURCE_DIR}/DesignStorm/rock_valley_ia_pds_inches.csv
    --include ${scen_setup}/walls.inputs --include ${scen_setup}/pump.inputs
    --include ${scen_setup}/outfall.inputs --include ${scen_setup}/assets.inputs
    --set flume.bed.file=${scen_setup}/bed.asc
    --set flume.buildings.file=${scen_setup}/buildings.asc)
foreach(a ${FLUME_TEST_ARGS})
    list(APPEND scen_write_args --set ${a})
endforeach()
add_test(NAME scenario_runs_write COMMAND ${scen_tool} write ${scen_write_args})
add_test(NAME scenario_runs_run
         COMMAND ${scen_tool} run --out ${scen_out} --flume $<TARGET_FILE:flume> --again
                 ${scen_launch})
add_test(NAME scenario_runs_gather COMMAND ${scen_tool} gather --out ${scen_out})
add_test(NAME scenario_runs_check
         COMMAND ${Python3_EXECUTABLE} ${scen_dir}/check_scenario_runs.py ${scen_out}
                 ${scen_single})

set_tests_properties(scenario_runs_setup PROPERTIES FIXTURES_SETUP scenario_runs_setup)
set_tests_properties(scenario_runs_write PROPERTIES FIXTURES_REQUIRED scenario_runs_setup
                     FIXTURES_SETUP scenario_runs_write)
set_tests_properties(scenario_runs_run PROPERTIES FIXTURES_REQUIRED scenario_runs_write
                     FIXTURES_SETUP scenario_runs_run TIMEOUT 600 PROCESSORS ${scen_procs})
set_tests_properties(scenario_runs_gather PROPERTIES FIXTURES_REQUIRED scenario_runs_run
                     FIXTURES_SETUP scenario_runs_gather)
set_tests_properties(scenario_runs_check PROPERTIES FIXTURES_REQUIRED scenario_runs_gather)
set_tests_properties(scenario_runs_setup scenario_runs_write scenario_runs_run
                     scenario_runs_gather scenario_runs_check
                     PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
set_tests_properties(scenario_runs_setup scenario_runs_write scenario_runs_gather
                     scenario_runs_check PROPERTIES LABELS tools)
set_tests_properties(scenario_runs_run PROPERTIES LABELS "tools;regression")

# --sites: the design flood at two sites of the same substation, site B with
# the pump out of service (sites.csv and site_scenarios.csv of the setup).
# scenario_runs_sites_check compares each site with the one-site run it
# repeats (A with pump_on, B with pump_out): every column of assets.csv and
# balance.csv the same, and the spreads per site.
set(scen_sites_out ${FLUME_TEST_RUN_DIR}/scenario_runs_sites)
set(scen_sites_args
    --scenarios ${scen_setup}/site_scenarios.csv --sites ${scen_setup}/sites.csv
    --out ${scen_sites_out}
    --include ${scen_setup}/walls.inputs --include ${scen_setup}/pump.inputs
    --include ${scen_setup}/outfall.inputs --include ${scen_setup}/assets.inputs
    --set flume.bed.file=${scen_setup}/bed.asc
    --set flume.buildings.file=${scen_setup}/buildings.asc)
foreach(a ${FLUME_TEST_ARGS})
    list(APPEND scen_sites_args --set ${a})
endforeach()
add_test(NAME scenario_runs_sites_write COMMAND ${scen_tool} write ${scen_sites_args})
add_test(NAME scenario_runs_sites_run
         COMMAND ${scen_tool} run --out ${scen_sites_out} --flume $<TARGET_FILE:flume> --again
                 ${scen_launch})
add_test(NAME scenario_runs_sites_gather COMMAND ${scen_tool} gather --out ${scen_sites_out})
add_test(NAME scenario_runs_sites_check
         COMMAND ${Python3_EXECUTABLE} ${scen_dir}/check_scenario_sites.py ${scen_sites_out}
                 ${scen_out})
set_tests_properties(scenario_runs_sites_write PROPERTIES FIXTURES_REQUIRED scenario_runs_setup
                     FIXTURES_SETUP scenario_runs_sites_write)
set_tests_properties(scenario_runs_sites_run PROPERTIES
                     FIXTURES_REQUIRED scenario_runs_sites_write
                     FIXTURES_SETUP scenario_runs_sites_run TIMEOUT 600
                     PROCESSORS ${scen_procs})
set_tests_properties(scenario_runs_sites_gather PROPERTIES
                     FIXTURES_REQUIRED scenario_runs_sites_run
                     FIXTURES_SETUP scenario_runs_sites_gather)
set_tests_properties(scenario_runs_sites_check PROPERTIES
                     FIXTURES_REQUIRED "scenario_runs_sites_gather;scenario_runs_gather")
set_tests_properties(scenario_runs_sites_write scenario_runs_sites_run
                     scenario_runs_sites_gather scenario_runs_sites_check
                     PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
set_tests_properties(scenario_runs_sites_write scenario_runs_sites_gather
                     scenario_runs_sites_check PROPERTIES LABELS tools)
set_tests_properties(scenario_runs_sites_run PROPERTIES LABELS "tools;regression")
