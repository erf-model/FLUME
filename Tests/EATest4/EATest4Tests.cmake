# Environment Agency 2D benchmark Test 4 (Neelz and Pender 2013) against the
# LISFLOOD-FP 8.0 results of Shaw et al. (2021), included from
# Tests/CMakeLists.txt, whose function (flume_add_regtest) it uses.
# CMAKE_CURRENT_SOURCE_DIR is Tests/. See Tests/EATest4/README.md.
#
# Tests/EATest4/compare_ea4.py compares the run with the DG2 results at 5 m
# in Tests/EATest4/reference (CC BY 4.0). Every bound fails for a run with
# n = 0.045 instead of 0.05 or with flume.order = 1. With MPI the tests run
# on 4 and 3 ranks (32 boxes each); without it, on 1.
#
# Not in Debug builds: there the two take 517 s and 294 s (Release: 18 s and
# 10 s). Both pass in Debug with signalling-NaN fills and the trap on invalid
# operations (checked on 30 November 2026).
if(CMAKE_BUILD_TYPE STREQUAL "Debug")
    return()
endif()
set(ea4_dir ${CMAKE_CURRENT_SOURCE_DIR}/EATest4)
set(compare_ea4 ${Python3_EXECUTABLE} ${ea4_dir}/compare_ea4.py --ref ${ea4_dir}/reference)
if(FLUME_MPI)
    set(ea4_np_points 4)
    set(ea4_np_profile 3)
else()
    set(ea4_np_points 1)
    set(ea4_np_profile 1)
endif()

# The six points over the full 5 h at 10 m (100 x 200 cells, 32 boxes), 18 s
# on 4 ranks in Release. FLUME at 10 m against DG2 at 5 m: RMS depth up to
# 2.4 mm, peak depth within 1.8 mm, arrival up to 65 s early, RMS speed up to
# 0.010 m/s. Failing runs: n = 0.045 (RMS depth 14 mm, arrival 169 s);
# inflow times 0.95 (RMS depth 9 mm); first order (RMS depth 10 mm, arrival
# 498 s); the same inflow through a 10 m breach (RMS speed 0.032 m/s at
# point 1) or a 40 m breach (RMS depth 5.0 mm).
flume_add_regtest(ea_test4_points_10m NPROCS ${ea4_np_points}
    INPUTS ${ea4_dir}/inputs_ea4
    ARGS flume.n_cell=100\ 200 flume.max_grid_size=25 flume.bc.breach.file=${ea4_dir}/hydrograph_ea4.txt
    CHECK ${compare_ea4} --gauges . --max-rms-depth 0.0035 --max-peak-depth 0.003
          --max-arrival 100 --max-rms-speed 0.015)
set_tests_properties(ea_test4_points_10m PROPERTIES TIMEOUT 300)

# The depth along y = 997.5 m after 1 h at 5 m, the standard grid, 32 boxes
# on 3 ranks (an uneven split), 10 s in Release. FLUME against DG2: RMS
# 6.1 mm over the line, 1.2 mm over x >= 50 m (the cells beside the breach
# left out), front at 392.5 m as in DG2. Failing runs: n = 0.045 (8.9 mm
# over x >= 50 m, front 10 m further); first order (9.7 mm, front 30 m
# further); a 10 m breach (8.9 mm over the line). Over x >= 50 m the breach
# width does not change the depth; the points test catches it.
flume_add_regtest(ea_test4_profile_5m NPROCS ${ea4_np_profile}
    INPUTS ${ea4_dir}/inputs_ea4
    ARGS flume.stop_time=3600 flume.bc.breach.file=${ea4_dir}/hydrograph_ea4.txt
    CHECK ${compare_ea4} --profile . --max-profile-rms 0.0075 --max-profile-rms-far 0.002
          --max-front 5)
set_tests_properties(ea_test4_profile_5m PROPERTIES TIMEOUT 120)
