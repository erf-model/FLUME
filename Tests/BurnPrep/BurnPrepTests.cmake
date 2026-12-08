# ---------------------------------------------------------------------------
# A burn severity grid written by tools/prepare_burn.py, read by FLUME
# (Tests/BurnPrep/README.md). Included from the tools block of
# Tests/CMakeLists.txt, so only when the packages of tools/ import, and
# after Tests/Burn/BurnTests.cmake, whose deck, table and check it takes.
#
# burn_prep_<mode>_prep writes a synthetic MTBS or dNBR raster, or two FLARE
# fire plotfiles, runs prepare_burn.py on it and checks the grid against
# classes written by hand (run_burn_prep.py). burn_prep_<mode> runs the canopy deck of Tests/Burn on
# that grid, moved to its place in EPSG:26911, and checks with
# Tests/Burn/check_burn.py that burn_severity holds the class of every cell
# and that each cell's canopy fills to 2 mm times the factor of its class.
# ---------------------------------------------------------------------------
set(bp_dir ${CMAKE_CURRENT_SOURCE_DIR}/BurnPrep)
foreach(bp_mode mtbs dnbr flare)
    set(bp_name burn_prep_${bp_mode})
    set(bp_prep ${FLUME_TEST_RUN_DIR}/${bp_name}_prep)
    if(bp_mode STREQUAL "mtbs")
        set(bp_counts 24 16 12 12)
        set(bp_np 4)
    elseif(bp_mode STREQUAL "dnbr")
        set(bp_counts 16 16 16 16)
        set(bp_np 3)
    else()
        set(bp_counts 16 16 16 16)
        set(bp_np 2)
    endif()
    add_test(NAME ${bp_name}_prep
             COMMAND ${Python3_EXECUTABLE} ${bp_dir}/run_burn_prep.py ${CMAKE_SOURCE_DIR}/tools
                     ${bp_prep} ${bp_mode})
    set_tests_properties(${bp_name}_prep PROPERTIES LABELS tools PASS_REGULAR_EXPRESSION "PASS"
                         FAIL_REGULAR_EXPRESSION "FAIL|Traceback"
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 FIXTURES_SETUP ${bp_name})
    flume_add_regtest(${bp_name} NPROCS ${bp_np}
        INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/Burn/inputs_canopy
        ARGS flume.prob_lo=384000.0\ 3780000.0 flume.prob_hi=384080.0\ 3780080.0
             flume.burn.severity_file=${bp_prep}/out/burn_severity.asc
             flume.burn.table=${CMAKE_CURRENT_SOURCE_DIR}/Burn/table
        CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Burn/check_burn.py bcn
              --map ${bp_prep}/out/burn_severity.asc --table ${CMAKE_CURRENT_SOURCE_DIR}/Burn/table
              --classes --canopy 2 --rain 36 --expect-counts ${bp_counts} --n-plotfiles 6)
    if(TEST ${bp_name})
        set_tests_properties(${bp_name} PROPERTIES FIXTURES_REQUIRED ${bp_name}
                             LABELS "regression;tools" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    endif()
endforeach()
