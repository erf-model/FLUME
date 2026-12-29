# ---------------------------------------------------------------------------
# A Green-Ampt deficit grid written by tools/prepare_moisture.py from a
# National Water Model land file, read by FLUME (Tests/SoilMoisture/README.md).
# Included from the tools block of Tests/CMakeLists.txt, so only when the
# packages of tools/ import (netCDF4 too), after
# Tests/Infiltration/InfiltrationTests.cmake, whose check and reference run
# it takes.
#
# moisture_prep_<mode>_prep writes a synthetic NWM file, runs
# prepare_moisture.py on it and checks the grid against the deficit written
# by hand (run_moisture_prep.py).
# moisture_prep_uniform runs Tests/Infiltration/inputs_rain_green_ampt with
# that grid (0.3 in every cell) in place of .deficit = 0.3, on 3 ranks: every
# value of every cell must be that of infiltration_green_ampt_rain (4 ranks)
# to the bit.
# moisture_prep_half_wet runs a domain whose west half has deficit 0.053
# and east half 0.303, the east half 1 m higher: each cell's infiltrated
# depth must follow its own closed form (Rossman and Huber 2016, eqs 4-29
# and 4-31), the west half ponding at 253.9 s and the east half at
# 1451.4 s; and the domain's water must balance.
# ---------------------------------------------------------------------------
set(sm_dir ${CMAKE_CURRENT_SOURCE_DIR}/SoilMoisture)
set(sm_check ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Infiltration/check_infiltration.py)
execute_process(COMMAND ${Python3_EXECUTABLE} -c "import netCDF4"
                RESULT_VARIABLE sm_netcdf OUTPUT_QUIET ERROR_QUIET)
if(NOT sm_netcdf EQUAL 0)
    message(STATUS "FLUME: moisture_prep* not registered, and tools_pytest skips its "
                   "NetCDF tests (netCDF4 missing)")
    return()
endif()
foreach(sm_mode uniform half_wet)
    set(sm_name moisture_prep_${sm_mode})
    set(sm_prep ${FLUME_TEST_RUN_DIR}/${sm_name}_prep)
    add_test(NAME ${sm_name}_prep
             COMMAND ${Python3_EXECUTABLE} ${sm_dir}/run_moisture_prep.py ${CMAKE_SOURCE_DIR}/tools
                     ${sm_prep} ${sm_mode})
    set_tests_properties(${sm_name}_prep PROPERTIES LABELS tools PASS_REGULAR_EXPRESSION "PASS"
                         FAIL_REGULAR_EXPRESSION "FAIL|Traceback"
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 FIXTURES_SETUP ${sm_name})
endforeach()

set(sm_ga 10.922 109.982)
flume_add_regtest(moisture_prep_uniform NPROCS 3
    INPUTS ${sm_dir}/inputs_uniform
    ARGS flume.infiltration.green_ampt.deficit_file=${FLUME_TEST_RUN_DIR}/moisture_prep_uniform_prep/out/deficit.asc
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py rga
          ${FLUME_TEST_RUN_DIR}/infiltration_green_ampt_rain --cells)
flume_add_regtest(moisture_prep_half_wet NPROCS 2
    INPUTS ${sm_dir}/inputs_half_wet
    ARGS flume.infiltration.green_ampt.deficit_file=${FLUME_TEST_RUN_DIR}/moisture_prep_half_wet_prep/out/deficit.asc
         flume.bed.file=${FLUME_TEST_RUN_DIR}/moisture_prep_half_wet_prep/bed.asc
    CHECK ${sm_check} rhw --green-ampt ${sm_ga} 0 --rain 36 --loss-only
          --deficit-map ${FLUME_TEST_RUN_DIR}/moisture_prep_half_wet_prep/out/deficit.asc
          --n-plotfiles 8)
flume_add_regtest(moisture_prep_half_wet_balance NPROCS 2
    INPUTS ${sm_dir}/inputs_half_wet
    ARGS flume.infiltration.green_ampt.deficit_file=${FLUME_TEST_RUN_DIR}/moisture_prep_half_wet_prep/out/deficit.asc
         flume.bed.file=${FLUME_TEST_RUN_DIR}/moisture_prep_half_wet_prep/bed.asc
    CHECK ${sm_check} rhw --balance --rain 36 --n-plotfiles 8)
if(TEST infiltration_green_ampt_rain)
    set_tests_properties(infiltration_green_ampt_rain PROPERTIES
                         FIXTURES_SETUP infiltration_green_ampt_rain)
endif()
foreach(t moisture_prep_uniform moisture_prep_half_wet moisture_prep_half_wet_balance)
    if(NOT TEST ${t})
        continue()
    endif()
    string(REGEX REPLACE "_balance$" "" sm_fix ${t})
    set(sm_fixtures ${sm_fix})
    if(t STREQUAL "moisture_prep_uniform")
        # The 4-rank reference; both are added only with MPI.
        list(APPEND sm_fixtures infiltration_green_ampt_rain)
    endif()
    set_tests_properties(${t} PROPERTIES FIXTURES_REQUIRED "${sm_fixtures}"
                         LABELS "regression;tools" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
endforeach()
