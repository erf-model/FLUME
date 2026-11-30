# ---------------------------------------------------------------------------
# The CO-UDlabs manhole rig (Tests/Manhole/README.md): flow out of a
# surcharged pipe through a manhole onto a floodplain, against the measured
# exchange Qe = Q3 - Q4. Included from Tests/CMakeLists.txt when
# FLUME_WITH_SWMM is on, after Tests/Sewer/SewerTests.cmake.
#
# Each run is one test of manhole_ng.csv with the coefficients fitted on the
# NG_NSF series (0.0725, 0.25). NG_2_SF, NG_3_SF and NG_6_SF have surface
# inflow and were not in the fit: they are predictions. NG_42_NSF is a test
# of the fit. check_manhole.py asks for Qe within 0.35 l/s of the measured
# value (the flow meters' 2.5 % of Q3 and Q4) and within 1 % of README.md.
# ---------------------------------------------------------------------------
set(mh_dir ${CMAKE_CURRENT_SOURCE_DIR}/Manhole)
set(mh_csv ${mh_dir}/manhole_ng.csv)
set(mh_band 0.35)

# The keys of the case.inputs that prepare_manhole.py writes, as the tests
# give them (@DIR@ is the test's directory); the boundary keys only when the
# test has surface inflow (q1.txt). sewer_manhole_inputs_current checks that
# they are those of case.inputs, with flume.stop_time of inputs_manhole.
set(mh_keys flume.sewer.inp_file=@DIR@/rig.inp)
set(mh_bc_keys flume.bc.segments=in\ out flume.bc.in.side=xlo
               flume.bc.in.type=discharge flume.bc.in.file=@DIR@/q1.txt)

# mh_test(<name> <test> <expected Qe, l/s> <ranks> [key=value...])
function(mh_test name test expected nprocs)
    set(keys ${mh_keys})
    if(EXISTS ${mh_dir}/ctest/${test}/q1.txt)
        list(APPEND keys ${mh_bc_keys})
    endif()
    string(REPLACE "@DIR@" "${mh_dir}/ctest/${test}" keys "${keys}")
    set(args ${ARGN} ${keys} flume.sewer.nodes_file=${mh_dir}/nodes_manhole.txt)
    flume_add_regtest(${name} NPROCS ${nprocs}
        INPUTS ${mh_dir}/inputs_manhole
        ARGS ${args}
        CHECK ${Python3_EXECUTABLE} ${mh_dir}/check_manhole.py ${mh_csv} ${test}
              ${mh_band} ${expected})
endfunction()
mh_test(sewer_manhole_NG_2_SF NG_2_SF 2.198 1)
mh_test(sewer_manhole_NG_3_SF NG_3_SF 2.659 1)
mh_test(sewer_manhole_NG_6_SF NG_6_SF 2.921 1)
mh_test(sewer_manhole_NG_42_NSF NG_42_NSF 5.331 1)
# The same on 3 ranks in boxes of at most 8 cells: 18 boxes, so the surface
# inflow, the manhole cell and the open side are on different boxes.
mh_test(sewer_manhole_NG_3_SF_boxes_8_np3 NG_3_SF 2.659 3 flume.max_grid_size=8)

# The networks of ctest/ are those prepare_manhole.py writes from the CSV,
# and the keys the tests give are those of the case.inputs it writes.
add_test(NAME sewer_manhole_inputs_current
    COMMAND ${Python3_EXECUTABLE} ${mh_dir}/check_manhole_inputs.py ${mh_dir}
            ${FLUME_TEST_RUN_DIR}/sewer_manhole_inputs_current
            --keys ${mh_keys} --bc-keys ${mh_bc_keys})
set_tests_properties(sewer_manhole_inputs_current PROPERTIES LABELS "swmm;regression")

get_directory_property(mh_all TESTS)
foreach(t IN LISTS mh_all)
    if(t MATCHES "^sewer_manhole_NG")
        set_tests_properties(${t} PROPERTIES LABELS "swmm;regression")
    endif()
endforeach()
