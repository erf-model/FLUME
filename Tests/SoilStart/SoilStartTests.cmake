# ---------------------------------------------------------------------------
# The starting soil water written by tools/prepare_soil_start.py, against
# FLUME's own stores (Tests/SoilStart/README.md). Included from the tools
# block of Tests/CMakeLists.txt, so only when the packages of tools/ import.
#
# soil_start_prep writes two days of rain and a soil and runs the tool on
# them with --returned soaks.
# soil_start_weeks runs FLUME under the same rain from empty stores: its
# stores after the two days are the grids of the tool.
# soil_start_used starts FLUME from the grids: its stores at step 0 are they.
# ---------------------------------------------------------------------------
set(ss_dir ${CMAKE_CURRENT_SOURCE_DIR}/SoilStart)
set(ss_prep ${FLUME_TEST_RUN_DIR}/soil_start_prep)
set(ss_check ${Python3_EXECUTABLE} ${ss_dir}/check_soil_start.py sst ${ss_prep}/out)
set(ss_args flume.rain.file=${ss_prep}/rain/index.txt
            flume.soil_water.capacity_file=${ss_prep}/capacity.asc
            flume.soil_water.return_time_file=${ss_prep}/return_time.asc)
add_test(NAME soil_start_prep
         COMMAND ${Python3_EXECUTABLE} ${ss_dir}/run_soil_start_prep.py ${CMAKE_SOURCE_DIR}/tools
                 ${ss_prep})
set_tests_properties(soil_start_prep PROPERTIES LABELS tools PASS_REGULAR_EXPRESSION "PASS"
                     FAIL_REGULAR_EXPRESSION "FAIL|Traceback"
                     ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 FIXTURES_SETUP soil_start)
flume_add_regtest(soil_start_weeks NPROCS 2
    INPUTS ${ss_dir}/inputs_weeks
    ARGS ${ss_args} flume.soil_water.initial=0
    CHECK ${ss_check} last --tol 1e-5)
flume_add_regtest(soil_start_used NPROCS 1
    INPUTS ${ss_dir}/inputs_weeks
    ARGS ${ss_args} flume.soil_water.initial_file=${ss_prep}/out/soil_initial.asc
         flume.soil_water.lower_initial_file=${ss_prep}/out/soil_lower_initial.asc
         flume.stop_time=120
    CHECK ${ss_check} first --tol 1e-5)
foreach(t soil_start_weeks soil_start_used)
    if(TEST ${t})
        set_tests_properties(${t} PROPERTIES FIXTURES_REQUIRED soil_start
                             LABELS "regression;tools" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    endif()
endforeach()
