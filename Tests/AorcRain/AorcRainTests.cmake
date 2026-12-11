# ---------------------------------------------------------------------------
# AORC rain written by tools/prepare_rain.py --aorc and read by FLUME
# (Tests/AorcRain/README.md). Included from the tools block of
# Tests/CMakeLists.txt, so only when the packages of tools/ import, after
# Tests/Rain/RainTests.cmake, whose check it uses.
#
# aorc_prep_<mode>_prep writes a synthetic AORC Zarr store, runs
# prepare_rain.py on it and checks every value written against the value
# written by hand (run_aorc_prep.py).
# aorc_prep_hourly: 36 mm in the hour after 13:00Z: the depth of every
# cell of every plotfile of the closed, flat, dry domain is the rain fallen
# at 36 mm/h, and the discharges are 0 (Tests/Rain/check_rain.py).
# aorc_prep_two_hours: 36 then 72 mm in two hours, run to 5400 s: 36 mm/h
# to 3600 s and 72 mm/h after, the same check against the hyetograph
# written by hand.
# ---------------------------------------------------------------------------
set(ao_dir ${CMAKE_CURRENT_SOURCE_DIR}/AorcRain)
foreach(ao_mode hourly two_hours)
    set(ao_name aorc_prep_${ao_mode})
    add_test(NAME ${ao_name}_prep
             COMMAND ${Python3_EXECUTABLE} ${ao_dir}/run_aorc_prep.py ${CMAKE_SOURCE_DIR}/tools
                     ${FLUME_TEST_RUN_DIR}/${ao_name}_prep ${ao_mode})
    set_tests_properties(${ao_name}_prep PROPERTIES LABELS tools PASS_REGULAR_EXPRESSION "PASS"
                         FAIL_REGULAR_EXPRESSION "FAIL|Traceback"
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 FIXTURES_SETUP ${ao_name})
endforeach()

set(ao_prep ${FLUME_TEST_RUN_DIR}/aorc_prep)
flume_add_regtest(aorc_prep_hourly NPROCS 2
    INPUTS ${ao_dir}/inputs_flat
    ARGS flume.rain.file=${ao_prep}_hourly_prep/out/rain/index.txt
    OUTPUT "rain: gridded from [^\n]*index\\.txt"
    CHECK ${check_rain} aflat --rate 36 --uniform --n-plotfiles 4)
flume_add_regtest(aorc_prep_two_hours NPROCS 1
    INPUTS ${ao_dir}/inputs_flat
    ARGS flume.rain.file=${ao_prep}_two_hours_prep/out/rain/index.txt flume.stop_time=5400
         flume.plot_int=200
    CHECK ${check_rain} aflat --hyetograph ${ao_prep}_two_hours_prep/hyetograph.txt --uniform
          --n-plotfiles 4)
foreach(t aorc_prep_hourly aorc_prep_two_hours)
    if(TEST ${t})
        set_tests_properties(${t} PROPERTIES FIXTURES_REQUIRED ${t}
                             LABELS "regression;tools" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    endif()
endforeach()
