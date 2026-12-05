# ---------------------------------------------------------------------------
# Outflow by a depth-discharge law on boundary segments
# (flume.bc.<name>.type = normal_depth or rating_curve;
# Tests/RatingCurve/README.md). Included from Tests/CMakeLists.txt, which
# defines the functions and ${ok}, after Tests/Stage/StageTests.cmake, which
# defines ${check_st}, and Tests/Restart/RestartTests.cmake, which defines
# flume_add_restart_test.
#
# Tests/RatingCurve/check_rating.py compares the last plotfile and the water
# balance with a closed form.
# ---------------------------------------------------------------------------
set(rc_dir ${CMAKE_CURRENT_SOURCE_DIR}/RatingCurve)
set(rc_bad ${rc_dir}/bad)
set(check_rc ${Python3_EXECUTABLE} ${rc_dir}/check_rating.py)

# Round-off of a few thousand steps, in machine epsilons of the state.
set(rc_eps 4096)
# Tolerances that follow the precision of the build, as st_exact of the stage
# tests: the column of the segment against the volume lost (2.9e-6 in single
# precision), and the section settled from rest (1.3e-5 in single).
set(rc_out 1e-9)
set(rc_settle 1e-6)
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(rc_out 1e-5)
    set(rc_settle 1e-4)
endif()

# --- normal_depth: uniform flow ----------------------------------------------
# Tests/RatingCurve/inputs_channel: 1 m2/s on a slope of 0.001 with n = 0.03,
# started as uniform flow, 0.968886 m deep, to 600 s. With the slope of the
# segment equal to that of the bed the flow stays uniform up to the side. The
# law holds the level of the boundary cell, half a cell up the slope from
# the face, so the level at the side is 0.5 mm (5e-4 of the depth) too high
# and backs the channel up: within 8.9e-4 in depth and 1.0e-3 in discharge at
# first order, 7.7e-4 and 7.2e-4 at second. On 3 ranks and 4 boxes of
# uneven size (64, 64, 64 and 8 cells along the channel).
set(rc_hn 0.9688861611972635)
set(rc_un 1.03211299742819)
set(rc_uniform --segment out --mode uniform --depth ${rc_hn} --unit-discharge 1 --rtol 3e-3)
foreach(o 1 2)
    flume_add_regtest(normal_depth_uniform_order${o} NPROCS 3
        INPUTS ${rc_dir}/inputs_channel
        ARGS flume.order=${o} flume.bc.in.file=${rc_dir}/inflow_2.txt
        OUTPUT "FLUME: normal depth out: slope 0.001 on xhi"
        CHECK ${check_rc} chan ${rc_uniform})
endforeach()
# The other three sides: the same channel turned, to 200 s.
set(rc_turn flume.bc.in.file=${rc_dir}/inflow_2.txt flume.stop_time=200)
flume_add_regtest(normal_depth_uniform_xlo NPROCS 2
    INPUTS ${rc_dir}/inputs_channel
    ARGS ${rc_turn} flume.bed.slope=0.001\ 0 flume.init.surface_slope=0.001\ 0
         flume.init.velocity=-${rc_un}\ 0 flume.init.surface_elevation=11.0688861611972635
         flume.bc.in.side=xhi flume.bc.out.side=xlo
    CHECK ${check_rc} chan ${rc_uniform} --side xlo)
flume_add_regtest(normal_depth_uniform_yhi NPROCS 2
    INPUTS ${rc_dir}/inputs_channel
    ARGS ${rc_turn} flume.n_cell=2\ 200 flume.prob_hi=2\ 200 flume.periodic=1\ 0
         flume.bed.slope=0\ -0.001 flume.init.surface_slope=0\ -0.001
         flume.init.velocity=0\ ${rc_un} flume.bc.in.side=ylo flume.bc.out.side=yhi
    CHECK ${check_rc} chan ${rc_uniform} --side yhi)
flume_add_regtest(normal_depth_uniform_ylo NPROCS 2
    INPUTS ${rc_dir}/inputs_channel
    ARGS ${rc_turn} flume.n_cell=2\ 200 flume.prob_hi=2\ 200 flume.periodic=1\ 0
         flume.bed.slope=0\ 0.001 flume.init.surface_slope=0\ 0.001
         flume.init.velocity=0\ -${rc_un} flume.init.surface_elevation=11.0688861611972635
         flume.bc.in.side=yhi flume.bc.out.side=ylo
    CHECK ${check_rc} chan ${rc_uniform} --side ylo)
# From a dry bed (Tests/RatingCurve/inputs_channel_dry), to 1200 s: the front
# reaches the segment and the flow settles to the same uniform flow. While
# the thin front arrives, faster than the law lets it leave, the flux of the
# solver at the face points in (4e-3 m3 over 26 steps at second order,
# without RatingCurve::close_inflow): the log is written every 10 steps and
# check_rating.py requires that the column of the segment never falls.
flume_add_regtest(normal_depth_dry_start NPROCS 3
    INPUTS ${rc_dir}/inputs_channel_dry
    ARGS flume.bc.in.file=${rc_dir}/inflow_2.txt flume.log_int=10
    CHECK ${check_rc} chan ${rc_uniform})
# Water that leaves faster than the waves: a slope of 0.02, where the uniform
# flow is 0.394424 m deep at a Froude number of 1.29. The law would draw
# more than the critical flow, the state outside is the critical point, and
# the flow passes as it comes. Compared over the 150 m next to the segment
# (the discharge segment lets the water in at the critical depth, and it
# speeds up over the first metres). At first order the cells are 0.39745 m
# deep up to the side (the bed step is 5 % of the depth); at second order
# the depth departs by up to 2.3 %. Over the copied bed
# (flume.bc.extrapolate_bed = 0) the last cell is 3.3 % deeper at second
# order, as beside a stage segment in the same flow (3.1 % beside an outflow
# or a zero_gradient segment).
set(rc_fast flume.bc.in.file=${rc_dir}/inflow_2.txt flume.bed.slope=-0.02\ 0
            flume.init.surface_slope=-0.02\ 0 flume.init.surface_elevation=8.3944243823605448
            flume.init.velocity=2.5353402191193553\ 0 flume.bc.out.slope=0.02 flume.stop_time=200)
flume_add_regtest(normal_depth_supercritical_order1 NPROCS 2
    INPUTS ${rc_dir}/inputs_channel
    ARGS ${rc_fast} flume.order=1
    CHECK ${check_rc} chan --segment out --mode uniform --depth 0.3944243823605448
          --unit-discharge 1 --rtol 0.01 --range 0 150)
flume_add_regtest(normal_depth_supercritical_order2 NPROCS 2
    INPUTS ${rc_dir}/inputs_channel
    ARGS ${rc_fast}
    CHECK ${check_rc} chan --segment out --mode uniform --depth 0.3944243823605448
          --unit-discharge 1 --rtol 0.04 --range 0 150)

# --- normal_depth: the Manning coefficient of each boundary cell -------------
# Tests/RatingCurve/inputs_lanes: two lanes between walls, n = 0.03 with
# 1 m2/s and n = 0.06 with 0.5 m2/s, both 0.968886 m deep in uniform flow.
# With the coefficient of one lane in both, the lane of n = 0.06 would be
# held at 0.639 m at the side.
flume_add_regtest(normal_depth_manning_map NPROCS 3
    INPUTS ${rc_dir}/inputs_lanes
    ARGS flume.friction.manning_file=${rc_dir}/manning_lanes.asc
         flume.bc.in_a.file=${rc_dir}/inflow_1.txt flume.bc.in_b.file=${rc_dir}/inflow_05.txt
    CHECK ${check_rc} chan --segment out --mode uniform --depth ${rc_hn}
          --unit-discharge 1 0.5 --rtol 6e-3)

# --- normal_depth: a slope other than that of the bed ------------------------
# The channel of inputs_channel with the segment on a steeper slope (0.004:
# the depth at the face is 0.639226 m and the water draws down to it) and on
# a flatter one (0.00025: 1.468557 m, and the water backs up), against the
# equation of gradually varied flow integrated from the face
# (check_rating.py --mode profile). The drawdown is steady by 1200 s (depth
# within 2.3e-3); the backwater still moves then (1.4e-4) and is steady by
# 2400 s (4.0e-4).
flume_add_regtest(normal_depth_drawdown NPROCS 2
    INPUTS ${rc_dir}/inputs_channel
    ARGS flume.bc.in.file=${rc_dir}/inflow_2.txt flume.bc.out.slope=0.004 flume.stop_time=1200
    CHECK ${check_rc} chan --segment out --mode profile --unit-discharge 1 --manning 0.03
          --bed-slope 0.001 --outlet-slope 0.004 --rtol 5e-3)
flume_add_regtest(normal_depth_backwater NPROCS 2
    INPUTS ${rc_dir}/inputs_channel
    ARGS flume.bc.in.file=${rc_dir}/inflow_2.txt flume.bc.out.slope=0.00025
         flume.stop_time=2400
    CHECK ${check_rc} chan --segment out --mode profile --unit-discharge 1 --manning 0.03
          --bed-slope 0.001 --outlet-slope 0.00025 --rtol 2e-3)

# --- rating_curve: a section of two bed levels -------------------------------
# Tests/RatingCurve/inputs_section: the surface at 1 m over beds at 0.1 m and
# 0.3 m, 1 m/s everywhere. The curve passes 1.6 m3/s at 1 m, the wet section
# is 1.6 m2, and each face takes its depth times 1 m/s: the flow stays as it
# is to round-off (2.2e-13 after 3086 steps), at both orders. With the
# discharge shared evenly between the faces it would not.
set(rc_section flume.bc.in_a.file=${rc_dir}/inflow_09.txt flume.bc.in_b.file=${rc_dir}/inflow_07.txt
               flume.bc.out.file=${rc_dir}/curve_section.txt)
set(rc_section_check --segment out --mode uniform --depth 0.9 0.7 --unit-discharge 0.9 0.7)
foreach(o 1 2)
    flume_add_regtest(rating_curve_section_order${o} NPROCS 2
        INPUTS ${rc_dir}/inputs_section
        ARGS ${rc_section} flume.order=${o}
        OUTPUT "FLUME: rating curve out: 3 entries from [^ ]*curve_section.txt, elevations 0.2 to 2 m, discharge up to 6 m3/s, on xhi [(]bed of its cells 0\\.1[0-9]* to 0\\.3[0-9]* m[)]"
        NO_OUTPUT "rating curve out: note"
        CHECK ${check_rc} sect ${rc_section_check} --tol-eps ${rc_eps})
endforeach()
# The same on 1 rank, which a build without MPI runs too.
flume_add_regtest(rating_curve_section_serial NPROCS 1
    INPUTS ${rc_dir}/inputs_section
    ARGS ${rc_section}
    CHECK ${check_rc} sect ${rc_section_check} --tol-eps ${rc_eps})
# From rest at 1.2 m the flow settles to the same state: within 1e-7 at
# 1500 s.
flume_add_regtest(rating_curve_section_settle NPROCS 3
    INPUTS ${rc_dir}/inputs_section
    ARGS ${rc_section} flume.init.surface_elevation=1.2 flume.init.velocity=0\ 0
         flume.stop_time=1500
    CHECK ${check_rc} sect ${rc_section_check} --rtol ${rc_settle})

# --- rating_curve: a basin that drains ---------------------------------------
# Tests/RatingCurve/inputs_pool: still water at 1 m over a bed that rises
# along the segment, which uncovers cells of the segment as the level falls
# to 0.655 m in 600 s. The stored volume follows dV/dt = -Q(e(V))
# (check_rating.py --mode pool) within 3.8e-4 of the 114 m3 that leave at
# first order. At second order the reconstruction changes the state inside
# the face, and the discharge passed differs from the curve by a term that
# falls with the cell size: 4.6e-3, 2.2e-3 and 1.1e-3 with cells of 2 m, 1 m
# and 0.5 m.
set(rc_pool flume.bc.out.file=${rc_dir}/curve_pool.txt)
set(rc_pool_check --segment out --mode pool --curve ${rc_dir}/curve_pool.txt
                  --rtol-out ${rc_out})
flume_add_regtest(rating_curve_pool_order1 NPROCS 3
    INPUTS ${rc_dir}/inputs_pool
    ARGS ${rc_pool} flume.order=1
    CHECK ${check_rc} pool ${rc_pool_check} --rtol 8e-4)
flume_add_regtest(rating_curve_pool_order2 NPROCS 3
    INPUTS ${rc_dir}/inputs_pool
    ARGS ${rc_pool}
    CHECK ${check_rc} pool ${rc_pool_check} --rtol 3.5e-3)
flume_add_regtest(rating_curve_pool_order2_fine NPROCS 4
    INPUTS ${rc_dir}/inputs_pool
    ARGS ${rc_pool} flume.n_cell=40\ 40 flume.max_grid_size=16
    CHECK ${check_rc} pool ${rc_pool_check} --rtol 1.6e-3)
# First order on 1 rank, which a build without MPI runs too.
flume_add_regtest(rating_curve_pool_serial NPROCS 1
    INPUTS ${rc_dir}/inputs_pool
    ARGS ${rc_pool} flume.order=1
    CHECK ${check_rc} pool ${rc_pool_check} --rtol 8e-4)

# --- rating_curve: a level at or below the first elevation --------------------
# The basin over a rough bed with a curve that starts at 2 m: nothing leaves,
# the face is a wall, and the water stays at rest to round-off.
foreach(o 1 2)
    flume_add_regtest(rating_curve_rest_order${o} NPROCS 3
        INPUTS ${rc_dir}/inputs_pool
        ARGS flume.bc.out.file=${rc_dir}/curve_high.txt flume.order=${o} flume.max_step=200
             flume.bed.noise=0.05
        CHECK ${check_st} pool --segment out --level 1 --mode rest)
endforeach()

# --- The time step ------------------------------------------------------------
# Tests/RatingCurve/inputs_fall: 1 m of still water in cells of 1 m by 4 m
# beside a curve far above the critical flow. The state outside is the
# critical point, 2/3 c0, and bounds the step before the cells do:
# dt = 0.5 / ((4/3 + 1/6) sqrt(9.81)) s; the cells alone give
# 0.5 / (1.25 c0).
flume_add_regtest(rating_curve_step NPROCS 1
    INPUTS ${rc_dir}/inputs_fall
    ARGS flume.bc.out.file=${rc_dir}/curve_fall.txt
    CHECK ${check_st} fall --segment out --level 1 --mode step --dt 0.10642514280235015
          --rtol ${st_exact})

# Water that runs at 1 m/s towards a segment whose curve starts above it meets
# a wall: nothing leaves while a bore runs back up the channel.
foreach(o 1 2)
    flume_add_regtest(rating_curve_closed_order${o} NPROCS 2
        INPUTS ${rc_dir}/inputs_section
        ARGS flume.bc.in_a.file=${rc_dir}/inflow_09.txt flume.bc.in_b.file=${rc_dir}/inflow_07.txt
             flume.bc.out.file=${rc_dir}/curve_high.txt flume.order=${o}
             flume.stop_time=20
        CHECK ${check_rc} sect --segment out --mode closed --min-speed 0.5)
endforeach()
# The same water under a curve that is nearly closed (curve_shut.txt: 1 l/s
# at 3 m). The law holds the level at which the water comes to rest, far
# above that of the first thin layers that reach it, and the flux of the
# solver between the two can point in: the faces pass no water in. With the
# log written every step, out_out never falls (every mode of check_rating.py
# checks that), and less than 1e-4 of the stored volume leaves.
foreach(o 1 2)
    flume_add_regtest(rating_curve_nearly_closed_order${o} NPROCS 2
        INPUTS ${rc_dir}/inputs_section
        ARGS flume.bc.in_a.file=${rc_dir}/inflow_09.txt flume.bc.in_b.file=${rc_dir}/inflow_07.txt
             flume.bc.out.file=${rc_dir}/curve_shut.txt flume.order=${o}
             flume.stop_time=20 flume.log_int=1
        CHECK ${check_rc} sect --segment out --mode closed --min-speed 0.5 --rtol-out 1e-4)
endforeach()

# --- Still water at the first elevation of the curve --------------------------
# The basin of inputs_pool with its surface at 0.5 m, the first elevation of
# curve_pool.txt, which passes nothing there. The segment is a wall to
# round-off: out_out stays within 4 machine epsilons of the stored volume on
# every step (--tol-eps 4). The water moves at round-off only (below 1e-15
# m/s on the sloping bed), so the speed is not checked (--min-speed -1).
# Until the second-order bed sources in the stages (#70, 2b6857d) out_out
# stayed exactly 0 here, and the test (--tol-eps 0) caught a rest depth taken
# from the square of half the invariant (c_rest^2 / g) instead of the cell's
# depth. Since #70 the round-off motion reaches the boundary cells of this
# surface too: without fused multiply-adds (x86 builds, clang and gcc
# Debug) a boundary level rises one rounding above 0.5 m after about 16 s,
# and 2.2e-16 of the stored volume leaves; that change of rest depth lets
# out 2.5e-16. This test no longer tells the two apart.
flume_add_regtest(rating_curve_still_at_first_elevation NPROCS 2
    INPUTS ${rc_dir}/inputs_pool
    ARGS flume.bc.out.file=${rc_dir}/curve_pool.txt flume.init.surface_elevation=0.5
         flume.stop_time=60 flume.log_int=1
    CHECK ${check_rc} pool --segment out --mode closed --tol-eps 4 --min-speed -1)

# --- The velocity along the side ----------------------------------------------
# Each pair of runs differs only in the velocity along y of its initial state,
# 1 m/s more in the second (Tests/RatingCurve/check_shift.py). The domains are
# periodic in y, the beds flat and without friction and flume.max_dt sets the
# step, so the depth and the discharge along x of the two runs agree to the
# last bit and the discharge along y differs by 1 m/s times the depth.
#
# inputs_shear: the shear layer of a dam that changes only that velocity (1 to
# 0 m/s in the second run, 0 to -1 m/s in the first) leaves through
# curve_shear.txt. The ghost cells carry the velocity of the boundary cells
# along the side (h_g u_t), so the minmod slope of the boundary cells is that
# of the first run; ghost cells without it (0) give them a slope where the
# velocity falls towards the side, and a discharge along y 4e-2 off. Order 2
# only: at order 1 the faces take that velocity from upwind, the cells.
flume_add_regtest(rating_curve_shear_reference NPROCS 2
    INPUTS ${rc_dir}/inputs_shear
    ARGS flume.bc.out.file=${rc_dir}/curve_shear.txt
         flume.init.velocity=0.5\ 0.0 flume.init.dam_velocity=0.5\ -1.0
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_balance.py --expect-columns stored out_out)
flume_add_regtest(rating_curve_shear NPROCS 2
    INPUTS ${rc_dir}/inputs_shear
    ARGS flume.bc.out.file=${rc_dir}/curve_shear.txt
         flume.init.velocity=0.5\ 1.0 flume.init.dam_velocity=0.5\ 0.0
    CHECK ${Python3_EXECUTABLE} ${rc_dir}/check_shift.py shear
          ${FLUME_TEST_RUN_DIR}/rating_curve_shear_reference --shift 1.0 --dry 1e-6)
if(TEST rating_curve_shear_reference AND TEST rating_curve_shear)
    set_tests_properties(rating_curve_shear_reference PROPERTIES FIXTURES_SETUP rating_curve_shear)
    set_tests_properties(rating_curve_shear PROPERTIES FIXTURES_REQUIRED rating_curve_shear)
endif()
# inputs_shear_front: a dry-bed dam break, at rest in the first run and moving
# along y at 1 m/s in the second, reaches the nearly closed curve_shut.txt
# as a thin layer, where the flux of the solver points in. close_segment sets
# that mass flux and the flux of momentum along the side it carries to zero;
# keeping the second gives the boundary cell a discharge along y 70 (order 2)
# and 0.34 (order 1) off. The cells the front wets hold no discharge at or
# below the dry depth D = 1e-6 m in either run; each of the N = 25 cells the
# front crosses loses up to V D more in the second run, carried on to the
# boundary cell, so the shift holds to N V D = 2.5e-5 (2e-5 measured), not
# to round-off: --rtol 1e-4. The front arrives faster than its waves, and
# the faces pass the flux of the cells until the bore forms: at order 2, 5e-4
# of the stored volume leaves, more than the law gives. The first runs check
# their water balance.
foreach(o 1 2)
    flume_add_regtest(rating_curve_front_reference_order${o} NPROCS 2
        INPUTS ${rc_dir}/inputs_shear_front
        ARGS flume.bc.out.file=${rc_dir}/curve_shut.txt flume.init.velocity=0.0\ 0.0 flume.order=${o}
        CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_balance.py --expect-columns stored out_out)
    flume_add_regtest(rating_curve_front_order${o} NPROCS 2
        INPUTS ${rc_dir}/inputs_shear_front
        ARGS flume.bc.out.file=${rc_dir}/curve_shut.txt flume.init.velocity=0.0\ 1.0 flume.order=${o}
        CHECK ${Python3_EXECUTABLE} ${rc_dir}/check_shift.py front
              ${FLUME_TEST_RUN_DIR}/rating_curve_front_reference_order${o} --shift 1.0 --dry 1e-6
              --rtol 1e-4)
    if(TEST rating_curve_front_reference_order${o} AND TEST rating_curve_front_order${o})
        set_tests_properties(rating_curve_front_reference_order${o} PROPERTIES
                             FIXTURES_SETUP rating_curve_front_order${o})
        set_tests_properties(rating_curve_front_order${o} PROPERTIES
                             FIXTURES_REQUIRED rating_curve_front_order${o})
    endif()
endforeach()

# --- A share that falls as the level rises ------------------------------------
# curve_step.txt is nearly level from 0.3 m to 1 m, where the wet section of
# inputs_section grows eightfold: the face of the lane with its bed at 0.1 m
# passes less as the level rises. The run prints a note with that range and
# the number of bed levels; the section tests above print none. The run
# itself goes on: out_out never falls and the water balance closes.
flume_add_regtest(rating_curve_falling_share NPROCS 2
    INPUTS ${rc_dir}/inputs_section
    ARGS flume.bc.in_a.file=${rc_dir}/inflow_09.txt flume.bc.in_b.file=${rc_dir}/inflow_07.txt
         flume.bc.out.file=${rc_dir}/curve_step.txt flume.stop_time=20 flume.log_int=1
    OUTPUT "FLUME: rating curve out: note: between 0\\.3[0-9]* and 1 m the discharge of the faces of 1 bed level[(]s[)] falls as the level rises"
    CHECK ${check_rc} sect --segment out --mode closed --min-speed 0.5 --rtol-out 0.5)

# --- Above the last elevation of the curve -----------------------------------
# The section with 12.7 m3/s, more than the 6 m3/s of the last line of the
# curve: the level at the segment passes 2 m and the run stops. So does the
# free fall of inputs_fall from 6 m of water: the curve asks for more than
# the critical flow, and the critical level, 8/3 m, is above its last
# elevation, 2 m.
flume_add_abort_test(abort_rating_curve_above_top_critical
    EXPECT "flume\\.bc\\.out\\.file \\([^)]*curve_fall\\.txt\\): the water at the segment has risen to 2\\.66[0-9]+ m, above the last elevation of the curve, 2 m: add lines to the curve for higher levels"
    ARGS ${rc_dir}/inputs_fall flume.bc.out.file=${rc_dir}/curve_fall.txt
         flume.init.surface_elevation=6)
flume_add_abort_test(abort_rating_curve_above_top
    EXPECT "flume\\.bc\\.out\\.file \\([^)]*curve_section\\.txt\\): the water at the segment has risen to 2\\.[0-9]+ m, above the last elevation of the curve, 2 m: add lines to the curve for higher levels"
    ARGS ${rc_dir}/inputs_section ${rc_section} flume.bc.in_a.file=${rc_dir}/inflow_12.txt)

# --- Restart ------------------------------------------------------------------
# The basin to 100 s with a checkpoint at step 500; a restart from it gives
# every plotfile to the last bit and, on the same ranks, the log byte for
# byte. The law depends on the state alone: the checkpoint holds nothing of
# its own.
set(rc_rs ${rc_pool} flume.stop_time=100 flume.plot_file=plt flume.plot_int=250
          flume.check_int=500)
flume_add_regtest(rating_curve_restart_reference NPROCS 2
    INPUTS ${rc_dir}/inputs_pool
    ARGS ${rc_rs}
    CHECK ${check_rs} --expect chk00500)
if(TEST rating_curve_restart_reference)
    set_tests_properties(rating_curve_restart_reference PROPERTIES
                         FIXTURES_SETUP rating_curve_restart_reference)
endif()
flume_add_restart_test(rating_curve_restart_np2 REFERENCE rating_curve_restart_reference
    INPUTS ${rc_dir}/inputs_pool
    FIRST_NPROCS 2 RESTART_NPROCS 2
    FIRST_ARGS ${rc_rs} flume.max_step=600
    RESTART_ARGS ${rc_rs} flume.restart=chk00500
    CHECK_ARGS --gauges 0 --rewound)
flume_add_restart_test(rating_curve_restart_np2_np1 REFERENCE rating_curve_restart_reference
    INPUTS ${rc_dir}/inputs_pool
    FIRST_NPROCS 2 RESTART_NPROCS 1
    FIRST_ARGS ${rc_rs} flume.max_step=600
    RESTART_ARGS ${rc_rs} flume.restart=chk00500
    CHECK_ARGS --gauges 0 --rewound --balance-rtol 1e-14)
rs_abort(abort_rating_curve_restart_range rating_curve_restart_reference
    EXPECT "flume\\.restart: [^ ]*chk00500: its outflow, zero-gradient, discharge, stage, normal-depth and rating-curve segments \\( out:xhi:0:19 \\) cover other faces than those of the inputs \\( out:xhi:0:9 \\)"
    ARGS ${rc_dir}/inputs_pool ${rc_rs}
         flume.restart=${FLUME_TEST_RUN_DIR}/rating_curve_restart_reference/chk00500
         flume.bc.out.range=0\ 10)
# The uniform flow of inputs_channel, with Manning friction, to 60 s with a
# checkpoint at step 500.
set(nd_rs flume.bc.in.file=${rc_dir}/inflow_2.txt flume.bc.out.slope=0.004 flume.stop_time=60
          flume.plot_file=plt flume.plot_int=250 flume.check_int=500)
flume_add_regtest(normal_depth_restart_reference NPROCS 2
    INPUTS ${rc_dir}/inputs_channel
    ARGS ${nd_rs}
    CHECK ${check_rs} --expect chk00500)
if(TEST normal_depth_restart_reference)
    set_tests_properties(normal_depth_restart_reference PROPERTIES
                         FIXTURES_SETUP normal_depth_restart_reference)
endif()
flume_add_restart_test(normal_depth_restart_np2_np1 REFERENCE normal_depth_restart_reference
    INPUTS ${rc_dir}/inputs_channel
    FIRST_NPROCS 2 RESTART_NPROCS 1
    FIRST_ARGS ${nd_rs} flume.max_step=600
    RESTART_ARGS ${nd_rs} flume.restart=chk00500
    CHECK_ARGS --gauges 0 --rewound --balance-rtol 1e-14)
# A restart may change the type of a segment among those that let water
# out (Docs/sphinx_doc/Running.rst): the basin goes on through an outflow
# segment, and the channel through a rating curve in place of the normal
# depth. Each run starts, prints its segment and closes its water balance
# over the whole run (check_restart_balance.py puts the log of the first
# run, to the checkpoint, in front of that of the restart).
function(rc_restart_as name fixture)
    flume_add_regtest(${name} ${ARGN})
    if(TEST ${name} AND TEST ${fixture})
        set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED ${fixture})
    elseif(TEST ${name})
        set_tests_properties(${name} PROPERTIES DISABLED TRUE)
    endif()
endfunction()
set(rc_check_bal ${Python3_EXECUTABLE} ${rc_dir}/check_restart_balance.py --first-step 500)
rc_restart_as(rating_curve_restart_as_outflow rating_curve_restart_reference NPROCS 2
    INPUTS ${rc_dir}/inputs_pool_outflow
    ARGS flume.stop_time=100 flume.plot_file=plt
         flume.restart=${FLUME_TEST_RUN_DIR}/rating_curve_restart_reference/chk00500
    OUTPUT "FLUME: boundary segment out: outflow on xhi"
    CHECK ${rc_check_bal} --expect-columns stored out_out --reference
          ${FLUME_TEST_RUN_DIR}/rating_curve_restart_reference/water_balance.txt)
rc_restart_as(normal_depth_restart_as_rating_curve normal_depth_restart_reference NPROCS 3
    INPUTS ${rc_dir}/inputs_channel_curve
    ARGS flume.bc.in.file=${rc_dir}/inflow_2.txt flume.stop_time=60 flume.plot_file=plt
         flume.bc.out.file=${rc_dir}/curve_channel.txt
         flume.restart=${FLUME_TEST_RUN_DIR}/normal_depth_restart_reference/chk00500
    OUTPUT "FLUME: rating curve out: 3 entries from [^ ]*curve_channel.txt"
    CHECK ${rc_check_bal} --expect-columns stored in_in out_out --reference
          ${FLUME_TEST_RUN_DIR}/normal_depth_restart_reference/water_balance.txt)

# --- Aborts -------------------------------------------------------------------
# The keys of the two types, on the 8 x 8 m deck ${ok}.
set(rc_seg flume.bc.segments=a flume.bc.a.side=xlo)
set(rc_nd ${ok} ${rc_seg} flume.bc.a.type=normal_depth flume.friction.manning=0.03)
flume_add_abort_test(abort_normal_depth_slope_missing
    EXPECT "flume\\.bc\\.a\\.type = normal_depth needs flume\\.bc\\.a\\.slope: the slope of the friction line at the side, above 0 and at most 1"
    ARGS ${rc_nd})
foreach(v 0 -0.001 1.5 1e308)
    flume_add_abort_test(abort_normal_depth_slope_${v}
        EXPECT "flume\\.bc\\.a\\.slope must be above 0 and at most 1; it is "
        ARGS ${rc_nd} flume.bc.a.slope=${v})
endforeach()
foreach(v nan inf)
    flume_add_abort_test(abort_normal_depth_slope_${v}
        EXPECT "flume\\.bc\\.a\\.slope must be finite"
        ARGS ${rc_nd} flume.bc.a.slope=${v})
endforeach()
flume_add_abort_test(abort_normal_depth_slope_two_values
    EXPECT "flume\\.bc\\.a\\.slope needs exactly 1 value; it has 2"
    ARGS ${rc_nd} flume.bc.a.slope=0.001\ 0.002)
foreach(type wall outflow zero_gradient)
    flume_add_abort_test(abort_normal_depth_slope_with_${type}
        EXPECT "flume\\.bc\\.a\\.slope is read only with flume\\.bc\\.a\\.type = normal_depth"
        ARGS ${ok} ${rc_seg} flume.bc.a.type=${type} flume.bc.a.slope=0.001)
endforeach()
flume_add_abort_test(abort_normal_depth_slope_with_rating_curve
    EXPECT "flume\\.bc\\.a\\.slope is read only with flume\\.bc\\.a\\.type = normal_depth"
    ARGS ${ok} ${rc_seg} flume.bc.a.type=rating_curve flume.bc.a.file=${rc_dir}/curve_flat.txt
         flume.bc.a.slope=0.001)
flume_add_abort_test(abort_normal_depth_slope_with_discharge
    EXPECT "flume\\.bc\\.a\\.slope is read only with flume\\.bc\\.a\\.type = normal_depth"
    ARGS ${ok} ${rc_seg} flume.bc.a.type=discharge flume.bc.a.file=${rc_dir}/inflow_1.txt
         flume.bc.a.slope=0.001)
flume_add_abort_test(abort_normal_depth_slope_with_stage
    EXPECT "flume\\.bc\\.a\\.slope is read only with flume\\.bc\\.a\\.type = normal_depth"
    ARGS ${ok} ${rc_seg} flume.bc.a.type=stage flume.bc.a.level=1 flume.bc.a.slope=0.001)
flume_add_abort_test(abort_normal_depth_no_friction
    EXPECT "flume\\.bc\\.a\\.type = normal_depth needs Manning friction: flume\\.friction\\.manning above 0, or flume\\.friction\\.manning_file"
    ARGS ${ok} ${rc_seg} flume.bc.a.type=normal_depth flume.bc.a.slope=0.001)
# manning_zero.asc: the coefficient is 0 in three boundary cells of xlo.
flume_add_abort_test(abort_normal_depth_cells_no_friction
    EXPECT "flume\\.bc\\.a\\.type = normal_depth: 3 boundary cell\\(s\\) of the segment have a Manning coefficient of 0 \\(flume\\.friction\\.manning_file\\): without friction there is no normal depth"
    ARGS ${ok} ${rc_seg} flume.bc.a.type=normal_depth flume.bc.a.slope=0.001
         flume.friction.manning_file=${rc_dir}/manning_zero.asc)
# The same map with the segment on the cells that have friction runs (and
# run_case.py checks its water balance, as that of every run).
flume_add_regtest(normal_depth_cells_with_friction NPROCS 1
    INPUTS ${rc_dir}/inputs_friction_map
    ARGS flume.friction.manning_file=${rc_dir}/manning_zero.asc
    OUTPUT "FLUME: normal depth a: slope 0.001 on xlo"
    CHECK ${CMAKE_COMMAND} -E true)
flume_add_abort_test(abort_normal_depth_file
    EXPECT "flume\\.bc\\.a\\.file is read only with flume\\.bc\\.a\\.type = discharge, stage or rating_curve"
    ARGS ${rc_nd} flume.bc.a.slope=0.001 flume.bc.a.file=${rc_dir}/curve_flat.txt)
flume_add_abort_test(abort_normal_depth_level
    EXPECT "flume\\.bc\\.a\\.level is read only with flume\\.bc\\.a\\.type = stage"
    ARGS ${rc_nd} flume.bc.a.slope=0.001 flume.bc.a.level=1)
flume_add_abort_test(abort_normal_depth_one_cell_order2
    EXPECT "flume\\.bc\\.a\\.type = normal_depth needs at least 2 cells across its side with flume\\.order = 2; flume\\.n_cell is 1 in x"
    ARGS flume.n_cell=1\ 8 flume.prob_hi=1\ 8 ${rc_seg} flume.bc.a.type=normal_depth
         flume.friction.manning=0.03 flume.bc.a.slope=0.001 flume.order=2)

set(rc_rc ${ok} ${rc_seg} flume.bc.a.type=rating_curve)
flume_add_abort_test(abort_rating_curve_file_missing
    EXPECT "flume\\.bc\\.a\\.type = rating_curve needs flume\\.bc\\.a\\.file: lines of a surface elevation in m and a discharge in m3/s"
    ARGS ${rc_rc})
flume_add_abort_test(abort_rating_curve_file_not_found
    EXPECT "flume\\.bc\\.a\\.file \\([^)]*no_such\\.txt\\): the file cannot be opened"
    ARGS ${rc_rc} flume.bc.a.file=${rc_bad}/no_such.txt)
flume_add_abort_test(abort_rating_curve_one_line
    EXPECT "flume\\.bc\\.a\\.file \\([^)]*one_line\\.txt\\): a rating curve needs at least two lines; the file holds 1"
    ARGS ${rc_rc} flume.bc.a.file=${rc_bad}/one_line.txt)
flume_add_abort_test(abort_rating_curve_empty
    EXPECT "flume\\.bc\\.a\\.file \\([^)]*empty\\.txt\\): the file holds no entry: it needs at least one line with a surface elevation in m and a discharge in m3/s"
    ARGS ${rc_rc} flume.bc.a.file=${rc_bad}/empty.txt)
flume_add_abort_test(abort_rating_curve_first_not_zero
    EXPECT "flume\\.bc\\.a\\.file \\([^)]*first_not_zero\\.txt\\): the discharge of the first line must be 0 \\(its elevation is the level at and below which no water leaves\\); it is 1"
    ARGS ${rc_rc} flume.bc.a.file=${rc_bad}/first_not_zero.txt)
flume_add_abort_test(abort_rating_curve_falls
    EXPECT "flume\\.bc\\.a\\.file \\([^)]*falls\\.txt\\): the discharge must not fall as the elevation rises; entry 3 holds 3 m3/s after 4"
    ARGS ${rc_rc} flume.bc.a.file=${rc_bad}/falls.txt)
flume_add_abort_test(abort_rating_curve_all_zero
    EXPECT "flume\\.bc\\.a\\.file \\([^)]*all_zero\\.txt\\): the discharge is 0 on every line: no water would leave \\(a wall\\)"
    ARGS ${rc_rc} flume.bc.a.file=${rc_bad}/all_zero.txt)
flume_add_abort_test(abort_rating_curve_level_repeats
    EXPECT "flume\\.bc\\.a\\.file \\([^)]*level_repeats\\.txt\\), line 3: the surface elevation must be above the surface elevation of the entry before \\(1\\.5 m\\); it is 1\\.5"
    ARGS ${rc_rc} flume.bc.a.file=${rc_bad}/level_repeats.txt)
flume_add_abort_test(abort_rating_curve_negative
    EXPECT "flume\\.bc\\.a\\.file \\([^)]*negative\\.txt\\), line 2: the discharge must be >= 0 m3/s; it is -4"
    ARGS ${rc_rc} flume.bc.a.file=${rc_bad}/negative.txt)
flume_add_abort_test(abort_rating_curve_not_finite
    EXPECT "flume\\.bc\\.a\\.file \\([^)]*not_finite\\.txt\\), line 2: the discharge must be a finite number; it is \"nan\""
    ARGS ${rc_rc} flume.bc.a.file=${rc_bad}/not_finite.txt)
flume_add_abort_test(abort_rating_curve_one_number
    EXPECT "flume\\.bc\\.a\\.file \\([^)]*one_number\\.txt\\), line 2: a line holds two numbers, a surface elevation in m and a discharge in m3/s; it holds 1 item\\(s\\)"
    ARGS ${rc_rc} flume.bc.a.file=${rc_bad}/one_number.txt)
flume_add_abort_test(abort_rating_curve_level_beyond
    EXPECT "flume\\.bc\\.a\\.file \\([^)]*level_large\\.txt\\): the surface elevations must be from -1e5 to 1e5 m; they run from 0\\.5 to 200000"
    ARGS ${rc_rc} flume.bc.a.file=${rc_bad}/level_large.txt)
flume_add_abort_test(abort_rating_curve_interpolation
    EXPECT "flume\\.bc\\.a\\.interpolation is read only with flume\\.bc\\.a\\.type = discharge or stage"
    ARGS ${rc_rc} flume.bc.a.file=${rc_dir}/curve_flat.txt flume.bc.a.interpolation=step)
flume_add_abort_test(abort_rating_curve_level
    EXPECT "flume\\.bc\\.a\\.level is read only with flume\\.bc\\.a\\.type = stage"
    ARGS ${rc_rc} flume.bc.a.file=${rc_dir}/curve_flat.txt flume.bc.a.level=1)
flume_add_abort_test(abort_rating_curve_one_cell_order2
    EXPECT "flume\\.bc\\.a\\.type = rating_curve needs at least 2 cells across its side with flume\\.order = 2; flume\\.n_cell is 1 in x"
    ARGS flume.n_cell=1\ 8 flume.prob_hi=1\ 8 ${rc_seg} flume.bc.a.type=rating_curve
         flume.bc.a.file=${rc_dir}/curve_flat.txt flume.order=2)
# A dry domain with no water to come: nothing sets the step, as before.
flume_add_abort_test(abort_normal_depth_dry_without_stop_time
    EXPECT "and no rain falls and no water enters through a discharge segment, a stage segment, an inflow [(]flume\\.inflows\\.names[)] or a sub-grid channel [(]flume\\.channels\\.names[)] from this time on, so nothing sets the time step: set flume\\.stop_time"
    ARGS ${rc_nd} flume.bc.a.slope=0.001 flume.max_step=1)

# --- Dry cells left out of the step (Tests/DryCells) --------------------------
# Each pair runs with flume.skip_dry_cells = 0 and with the default, and the
# second run gives the plotfiles and the log of the first byte for byte. The
# channel fills from a dry bed towards the normal_depth segment for 40 s (80 m3
# enter; the front has not reached the side, whose cells are dry). The pool
# starts at 0.8 m, with the cells whose bed is above that level dry, four of
# them on the segment, and drains through its curve.
if(COMMAND dc_pair)
    foreach(o 1 2)
        dc_pair(dry_cells_normal_depth_order${o} NPROCS 3
            INPUTS ${rc_dir}/inputs_channel_dry PREFIX chan
            ARGS flume.bc.in.file=${rc_dir}/inflow_2.txt flume.order=${o} flume.stop_time=40
            REFERENCE_CHECK ${check_dc_balance} --expect-final in_in=80
            SAME_ARGS --min-dry 100 --min-wet 100)
        dc_pair(dry_cells_rating_curve_order${o} NPROCS 2
            INPUTS ${rc_dir}/inputs_pool PREFIX pool
            ARGS ${rc_pool} flume.order=${o} flume.init.surface_elevation=0.8
            REFERENCE_CHECK ${check_rc} pool ${rc_pool_check} --rtol 3.5e-3
            SAME_ARGS --min-dry 60 --min-wet 200)
    endforeach()
endif()
