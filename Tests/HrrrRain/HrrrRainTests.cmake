# ---------------------------------------------------------------------------
# HRRR forecast rain written by tools/prepare_rain.py --hrrr and read by
# FLUME (Tests/HrrrRain/README.md). Included from the tools block of
# Tests/CMakeLists.txt, so only when the packages of tools/ import, after
# Tests/Rain/RainTests.cmake, whose check it uses.
#
# hrrr_prep_<mode>_prep writes synthetic HRRR GRIB2 messages, runs
# prepare_rain.py on them and checks every value written against the value
# written by hand (run_hrrr_prep.py); members also checks the scenario
# table members.csv.
# hrrr_prep_hourly: 36 mm in the hour after 13:00Z: the depth of every
# cell of every plotfile of the closed, flat, dry domain is the rain fallen
# at 36 mm/h, and the discharges are 0 (Tests/Rain/check_rain.py).
# hrrr_prep_quarter: 9 then 18 mm in two 15-minute intervals: 36 mm/h to
# 900 s and 72 mm/h after, the same check against the hyetograph written by
# hand.
# ---------------------------------------------------------------------------
set(hr_dir ${CMAKE_CURRENT_SOURCE_DIR}/HrrrRain)
foreach(hr_mode hourly quarter members)
    set(hr_name hrrr_prep_${hr_mode})
    add_test(NAME ${hr_name}_prep
             COMMAND ${Python3_EXECUTABLE} ${hr_dir}/run_hrrr_prep.py ${CMAKE_SOURCE_DIR}/tools
                     ${FLUME_TEST_RUN_DIR}/${hr_name}_prep ${hr_mode})
    set_tests_properties(${hr_name}_prep PROPERTIES LABELS tools PASS_REGULAR_EXPRESSION "PASS"
                         FAIL_REGULAR_EXPRESSION "FAIL|Traceback"
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 FIXTURES_SETUP ${hr_name})
endforeach()

set(hr_prep ${FLUME_TEST_RUN_DIR}/hrrr_prep)
flume_add_regtest(hrrr_prep_hourly NPROCS 2
    INPUTS ${hr_dir}/inputs_flat
    ARGS flume.rain.file=${hr_prep}_hourly_prep/out/rain/index.txt
    OUTPUT "rain: gridded from [^\n]*index\\.txt"
    CHECK ${check_rain} hflat --rate 36 --uniform --n-plotfiles 4)
flume_add_regtest(hrrr_prep_quarter NPROCS 1
    INPUTS ${hr_dir}/inputs_flat
    ARGS flume.rain.file=${hr_prep}_quarter_prep/out/rain/index.txt
    CHECK ${check_rain} hflat --hyetograph ${hr_prep}_quarter_prep/hyetograph.txt --uniform
          --n-plotfiles 4)
foreach(t hrrr_prep_hourly hrrr_prep_quarter)
    if(TEST ${t})
        set_tests_properties(${t} PROPERTIES FIXTURES_REQUIRED ${t}
                             LABELS "regression;tools" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    endif()
endforeach()
