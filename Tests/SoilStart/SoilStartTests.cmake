# ---------------------------------------------------------------------------
# The starting soil water written by tools/prepare_soil_start.py, against
# FLUME's own stores (Tests/SoilStart/README.md). Included from the tools
# block of Tests/CMakeLists.txt, so only when the packages of tools/ import.
#
# soil_start_<case>_prep writes two days of rain and a soil and runs the tool
# on them with --returned soaks: quarters (rain and soil differ in the four
# quarters), film (uniform, with returned water left on the surface) and table
# (film with an evaporation that changes in time, flume.evaporation.file).
# soil_start_<case> runs FLUME under the same rain from empty stores: its
# stores after the two days are the grids of the tool.
# soil_start_used starts FLUME from the grids of quarters, through
# soil_start.inputs: its stores at step 0 are they.
# ---------------------------------------------------------------------------
set(ss_dir ${CMAKE_CURRENT_SOURCE_DIR}/SoilStart)
set(ss_check ${Python3_EXECUTABLE} ${ss_dir}/check_soil_start.py sst)
set(ss_quarters_dry flume.evaporation.rate=0.5)
set(ss_quarters_np 2)
set(ss_quarters_opt "")
set(ss_film_dry flume.evaporation.rate=0.1)
set(ss_film_np 1)
set(ss_film_opt --film)
set(ss_table_dry flume.evaporation.file=${FLUME_TEST_RUN_DIR}/soil_start_table_prep/evaporation.txt)
set(ss_table_np 1)
set(ss_table_opt --film)
foreach(ss_case quarters film table)
    set(ss_prep ${FLUME_TEST_RUN_DIR}/soil_start_${ss_case}_prep)
    set(ss_${ss_case}_args flume.rain.file=${ss_prep}/rain/index.txt
        flume.soil_water.capacity_file=${ss_prep}/capacity.asc
        flume.soil_water.return_time_file=${ss_prep}/return_time.asc
        ${ss_${ss_case}_dry}
        flume.soil_water.depletion_fraction=0.3)
    add_test(NAME soil_start_${ss_case}_prep
             COMMAND ${Python3_EXECUTABLE} ${ss_dir}/run_soil_start_prep.py
                     ${CMAKE_SOURCE_DIR}/tools ${ss_prep} ${ss_case})
    set_tests_properties(soil_start_${ss_case}_prep PROPERTIES LABELS tools
                         PASS_REGULAR_EXPRESSION "PASS" FAIL_REGULAR_EXPRESSION "FAIL|Traceback"
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1
                         FIXTURES_SETUP soil_start_${ss_case})
    flume_add_regtest(soil_start_${ss_case} NPROCS ${ss_${ss_case}_np}
        INPUTS ${ss_dir}/inputs_weeks
        ARGS ${ss_${ss_case}_args} flume.soil_water.initial=0
        CHECK ${ss_check} ${ss_prep}/out last --tol 1e-5 ${ss_${ss_case}_opt})
endforeach()
set(ss_prep ${FLUME_TEST_RUN_DIR}/soil_start_quarters_prep)
flume_add_regtest(soil_start_used NPROCS 1
    INPUTS ${ss_dir}/inputs_weeks
    ARGS ${ss_quarters_args} FILE=${ss_prep}/out/soil_start.inputs flume.stop_time=120
    CHECK ${ss_check} ${ss_prep}/out first --tol 1e-5)
foreach(t quarters film table used)
    if(TEST soil_start_${t})
        set(ss_fixture soil_start_${t})
        if(t STREQUAL "used")
            set(ss_fixture soil_start_quarters)
        endif()
        set_tests_properties(soil_start_${t} PROPERTIES FIXTURES_REQUIRED ${ss_fixture}
                             LABELS "regression;tools" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    endif()
endforeach()
