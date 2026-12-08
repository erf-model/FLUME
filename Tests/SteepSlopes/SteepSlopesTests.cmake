# Rain on steep planes (30, 45 and 60 %) against the kinematic-wave
# solution, two planes with a break of slope, and still water in a steep
# bowl. Included from Tests/CMakeLists.txt, whose function
# (flume_add_regtest) it uses. CMAKE_CURRENT_SOURCE_DIR is Tests/. See
# Tests/SteepSlopes/README.md for the numbers and Docs/sphinx_doc/
# Verification.rst for the solution.
#
# Each plane run is 600 s of rain of 100 mm/h on 100 m, a line of the log
# every step, 144 to 783 steps (README.md, Time steps), 0.1 to 0.3 s in
# Release on 2 ranks.
# check_steep_slopes.py plane checks the stored water at every line of the
# log against the closed form (over the whole run and up to t_e), the
# outflow at equilibrium against i L, and the depth and the outlet speed of
# the last plotfile; the rain is exact, so the outflow error is the storage
# error and is not checked apart. Bounds are about 1.3 times the errors the
# runs give (README.md).
#
# Order 2 (inputs_steep_plane), cells of 2.5 m: steep_plane_30,
# steep_plane_45, steep_plane_60. Storage error 0.32, 0.38 and 0.43 % of the
# stored volume at equilibrium over the run, 0.17, 0.19 and 0.21 % up to t_e
# (--rise-max); 383, 396 and 407 steps.
#
# Convergence at 45 %: steep_plane_45_cell5 and steep_plane_45_cell1p25 with
# steep_plane_45, and steep_plane_45_grids: the largest storage error falls
# by 3.2 and 2.9 times from 5 to 2.5 to 1.25 m (at least 2.5 required).
#
# The known errors, pinned so that a change to them is seen (README.md,
# Docs/sphinx_doc/Limitations.rst):
# - steep_plane_45_order1 (flume.order = 1, the default of the key): the
#   bed step of a cell (1.1 m) is far above the depth (7 mm), so the
#   hydrostatic reconstruction drives the film too weakly: 67 % more water
#   stored at the end (band +60 to +75 %), outlet speed 90 % low (at least
#   80 % low). steep_plane_45_order1_cell5, steep_plane_45_order1_cell1p25
#   and steep_plane_45_order1_grids: the error falls by only 1.07 and 1.06
#   times per halving of the cell (at most 1.15). steep_plane_30_order1 and
#   steep_plane_60_order1: the depth and the discharges are those at 45 %
#   to the last bit: the scheme drives the film with g h^2 / (2 dx), which
#   holds no slope (Docs/sphinx_doc/theory/SourceTerms.rst, Friction).
# - steep_plane_45_split (order 2, flume.sources_in_stages = 0): friction
#   after the stages, 57 % less water stored at the end (band -65 to -48 %).
#   This error depends on the step and the cell: at CFL 0.25 it is -70 %, so
#   the band holds for the default CFL (0.5) only.
#
# Slope breaks (inputs_steep_break, beds of prepare_steep_slopes.py):
# steep_break_30_60 and steep_break_60_30, 30 % above 60 % and the reverse,
# break on a cell face at x = 50 m: stored volume 0.60 and 0.52 % from the
# equilibrium, depth L1 0.58 and 0.59 %.
#
# Still water in a steep bowl (inputs_steep_bowl), 3 ranks, 50 steps (the
# check requires step 50):
# steep_bowl_rest_order1 and steep_bowl_rest_order2: the depth unchanged and
# the discharges zero within 64 epsilons (largest discharge 1.2e-13 and
# 6.1e-13 m2/s against 1.6e-11).
#
# Failing runs (check_steep_slopes.py must fail on each): see
# Tests/SteepSlopes/README.md, CTest.
set(steep_dir ${CMAKE_CURRENT_SOURCE_DIR}/SteepSlopes)
set(steep_check ${Python3_EXECUTABLE} ${steep_dir}/check_steep_slopes.py)
if(FLUME_MPI)
    set(steep_np 2)
    set(steep_bowl_np 3)
else()
    set(steep_np 1)
    set(steep_bowl_np 1)
endif()
# The outflow at equilibrium: steady to 1.3e-7 of i L in double precision,
# 5.3e-7 in single.
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(steep_eq_rtol 1e-5)
else()
    set(steep_eq_rtol 1e-6)
endif()
set(steep_plane ${steep_dir}/inputs_steep_plane)
set(steep_break ${steep_dir}/inputs_steep_break)
set(steep_cell5 "flume.n_cell=20 2" "flume.prob_hi=100 10" flume.max_grid_size=8)
set(steep_cell1p25 "flume.n_cell=80 2" "flume.prob_hi=100 2.5" flume.max_grid_size=20)

# Order 2 on three slopes, cells of 2.5 m.
foreach(pc 30 45 60)
    flume_add_regtest(steep_plane_${pc} NPROCS ${steep_np}
        INPUTS ${steep_plane}
        ARGS flume.bed.elevation=${pc} "flume.bed.slope=-0.${pc} 0"
        CHECK ${steep_check} plane --deck ${steep_plane} --slope 0.${pc} --storage-max 0.0055
              --rise-max 0.0028 --depth-l1-max 0.0055 --speed-max 0.002
              --equilibrium-rtol ${steep_eq_rtol})
endforeach()

# Convergence at 45 %, order 2: 5 m and 1.25 m beside steep_plane_45. On 5 m
# the outflow is still 9.7e-6 of i L from steady at 600 s: no equilibrium
# check there.
flume_add_regtest(steep_plane_45_cell5 NPROCS ${steep_np}
    INPUTS ${steep_plane}
    ARGS ${steep_cell5}
    CHECK ${steep_check} plane --deck ${steep_plane} --slope 0.45 --storage-max 0.016)
flume_add_regtest(steep_plane_45_cell1p25 NPROCS ${steep_np}
    INPUTS ${steep_plane}
    ARGS ${steep_cell1p25}
    CHECK ${steep_check} plane --deck ${steep_plane} --slope 0.45 --storage-max 0.0017
          --equilibrium-rtol ${steep_eq_rtol})
add_test(NAME steep_plane_45_grids
    COMMAND ${steep_check} grids --ratio-min 2.5 --finest-max 0.0017 --runs
            ${FLUME_TEST_RUN_DIR}/steep_plane_45_cell5 ${FLUME_TEST_RUN_DIR}/steep_plane_45
            ${FLUME_TEST_RUN_DIR}/steep_plane_45_cell1p25)
set_tests_properties(steep_plane_45_grids PROPERTIES LABELS "regression"
                     ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 FIXTURES_REQUIRED steep_plane_45_runs)
set_tests_properties(steep_plane_45_cell5 steep_plane_45 steep_plane_45_cell1p25
                     PROPERTIES FIXTURES_SETUP steep_plane_45_runs)

# Order 1: the known error of the hydrostatic reconstruction on steep beds.
set(steep_order1_band --end-band 0.60 0.75 --speed-min 0.80)
# A plotfile every 40 steps (9 in all, with steps 0 and 284), for steep_plane_30_order1 and _60_.
flume_add_regtest(steep_plane_45_order1 NPROCS ${steep_np}
    INPUTS ${steep_plane}
    ARGS flume.order=1 flume.plot_int=40
    CHECK ${steep_check} plane --deck ${steep_plane} --slope 0.45 ${steep_order1_band})
flume_add_regtest(steep_plane_45_order1_cell5 NPROCS ${steep_np}
    INPUTS ${steep_plane}
    ARGS flume.order=1 ${steep_cell5}
    CHECK ${steep_check} plane --deck ${steep_plane} --slope 0.45 ${steep_order1_band})
flume_add_regtest(steep_plane_45_order1_cell1p25 NPROCS ${steep_np}
    INPUTS ${steep_plane}
    ARGS flume.order=1 ${steep_cell1p25}
    CHECK ${steep_check} plane --deck ${steep_plane} --slope 0.45 ${steep_order1_band})
add_test(NAME steep_plane_45_order1_grids
    COMMAND ${steep_check} grids --ratio-max 1.15 --runs
            ${FLUME_TEST_RUN_DIR}/steep_plane_45_order1_cell5
            ${FLUME_TEST_RUN_DIR}/steep_plane_45_order1
            ${FLUME_TEST_RUN_DIR}/steep_plane_45_order1_cell1p25)
set_tests_properties(steep_plane_45_order1_grids PROPERTIES LABELS "regression"
                     ENVIRONMENT PYTHONDONTWRITEBYTECODE=1
                     FIXTURES_REQUIRED steep_plane_45_order1_runs)
set_tests_properties(steep_plane_45_order1_cell5 steep_plane_45_order1_cell1p25
                     PROPERTIES FIXTURES_SETUP steep_plane_45_order1_runs)
set_tests_properties(steep_plane_45_order1 PROPERTIES
                     FIXTURES_SETUP "steep_plane_45_order1_runs;steep_plane_45_order1_ref")
# The same at 30 and 60 %: depth and discharges equal to those at 45 % in
# every cell of every plotfile, to the last bit; the bed is checked to be
# the plane of each slope. They need only the run at 45 % (fixture
# steep_plane_45_order1_ref).
foreach(pc 30 60)
    flume_add_regtest(steep_plane_${pc}_order1 NPROCS ${steep_np}
        INPUTS ${steep_plane}
        ARGS flume.order=1 flume.plot_int=40 flume.bed.elevation=${pc} "flume.bed.slope=-0.${pc} 0"
        CHECK ${steep_check} same --deck ${steep_plane} --slope 0.${pc}
              --reference ${FLUME_TEST_RUN_DIR}/steep_plane_45_order1)
    set_tests_properties(steep_plane_${pc}_order1 PROPERTIES
                         FIXTURES_REQUIRED steep_plane_45_order1_ref)
endforeach()

# Order 2 with every source after the stages.
flume_add_regtest(steep_plane_45_split NPROCS ${steep_np}
    INPUTS ${steep_plane}
    ARGS flume.sources_in_stages=0
    CHECK ${steep_check} plane --deck ${steep_plane} --slope 0.45 --end-band -0.65 -0.48)

# Two planes with a break of slope at x = 50 m.
flume_add_regtest(steep_break_30_60 NPROCS ${steep_np}
    INPUTS ${steep_break}
    ARGS flume.bed.file=${steep_dir}/bed_break_30_60.asc
    CHECK ${steep_check} plane --deck ${steep_break} --slope 0.30 --break 50 0.60 --storage-max 0.0075
          --depth-l1-max 0.0075 --speed-max 0.002 --equilibrium-rtol ${steep_eq_rtol})
flume_add_regtest(steep_break_60_30 NPROCS ${steep_np}
    INPUTS ${steep_break}
    ARGS flume.bed.file=${steep_dir}/bed_break_60_30.asc
    CHECK ${steep_check} plane --deck ${steep_break} --slope 0.60 --break 50 0.30 --storage-max 0.0075
          --depth-l1-max 0.0075 --speed-max 0.002 --equilibrium-rtol ${steep_eq_rtol})

# Still water in a steep bowl, at both orders.
flume_add_regtest(steep_bowl_rest_order1 NPROCS ${steep_bowl_np}
    INPUTS ${steep_dir}/inputs_steep_bowl
    CHECK ${steep_check} rest --surface -12.5 --bowl-depth 50 --bowl-radius 100 --steps 50)
flume_add_regtest(steep_bowl_rest_order2 NPROCS ${steep_bowl_np}
    INPUTS ${steep_dir}/inputs_steep_bowl
    ARGS flume.order=2
    CHECK ${steep_check} rest --surface -12.5 --bowl-depth 50 --bowl-radius 100 --steps 50)
