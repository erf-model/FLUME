# ---------------------------------------------------------------------------
# Weirs (flume.weirs.*; Tests/Weirs/README.md). Included from
# Tests/CMakeLists.txt, which defines the functions, after
# Tests/Restart/RestartTests.cmake, which defines flume_add_restart_test,
# ${check_rs} and rs_abort, and after Tests/DryCells/DryCellsTests.cmake,
# which defines dc_pair.
#
# Tests/Weirs/check_weirs.py checks the water of the two basins of
# inputs_basins and the weir columns of the water balance against the
# discharge law and its closed forms. Every run also closes its water
# balance to round-off (run_case.py).
# ---------------------------------------------------------------------------
set(we_dir ${CMAKE_CURRENT_SOURCE_DIR}/Weirs)
set(we_deck ${we_dir}/inputs_basins)
set(we_flat flume.bed.elevation=0.0)
set(we_step_bed flume.bed.file=${we_dir}/bed_step.asc)
set(we_rough_bed flume.bed.file=${we_dir}/bed_rough.asc)
# Weir w: the whole grid line x = 8 m, between the two basins.
set(we_line flume.weirs.names=w "flume.weirs.w.start=8 0" "flume.weirs.w.end=8 8")
set(check_we ${Python3_EXECUTABLE} ${we_dir}/check_weirs.py basins)
# The runs the restart tests compare with write plt?????, the name
# Tests/Restart/check_restart.py looks for.
set(check_we_plt ${Python3_EXECUTABLE} ${we_dir}/check_weirs.py plt)

# --- One step: the discharge law, case by case -------------------------------
# The basins start still, at the level LOW for x < 8 m
# (flume.init.surface_elevation) and HIGH beyond
# (flume.init.dam_surface_elevation), so the first step of the weir sees
# exactly these levels. At first order check_weirs.py evaluates the law from
# them and the step: the cell on the higher side of each face has lost
# q dt / dx, the other has gained it, every other cell is as it was and no
# cell holds a discharge, to 1e-12. The discharge is also pinned to a number
# worked out by hand from the formula of the case (g = 9.81 m/s2), with H
# the head and T the tail water over the crest Z:
#   free     C (2/3)^(3/2) sqrt(g) H^(3/2), C = 0.8, H = 0.5 m     0.482217102 m2/s
#   drowned  C T sqrt(2 g (H - T)), C = 0.8, H = 0.1 m, T = 0.08 m 0.040090777
#   step     the free form with H = 0.4 m                            0.345046470
#   name          bed   Z    C    LOW        HIGH  case
#   free          flat  1.5  0.8  1          2     tail water under the crest
#   drowned       flat  1.9  0.8  1.98       2     tail water above 2/3 of the head
#   up            flat  1.5  0.8  2          1     towards higher x
#   drowned_up    flat  1.9  0.8  2          1.98
#   dry           flat  1.5  0.8  0          2     onto a dry bed
#   quarter       flat  1    0.8  1.9        2     more than a quarter of the level difference: the limit of a stage
#   under         flat  2.5  0.8  1          2     both levels under the crest: nothing moves
#   level         step  1.5  0.8  2          2     equal levels over the bed step: nothing moves
#   step          step  1    0.8  1.2        1.4   bed at 0 m for x < 8 m and 0.5 m beyond
#   step_drowned  step  1.3  0.8  1.38       1.4
#   film          step  0.5  1.5  0.2        0.5000005  crest on the bed, water under the dry depth: nothing moves
function(we_step name bed z c low high q limit)
    set(expect)
    if(NOT q STREQUAL "-")
        set(expect --expect-q ${q})
    endif()
    foreach(np ${ARGN})
        flume_add_regtest(weirs_step_${name}_np${np} NPROCS ${np}
            INPUTS ${we_deck}
            ARGS ${${bed}} ${we_line} flume.weirs.w.crest=${z}
                 flume.weirs.w.discharge_coefficient=${c}
                 flume.init.surface_elevation=${low} flume.init.dam_surface_elevation=${high}
                 flume.order=1 flume.max_step=1 flume.plot_int=1 flume.log_int=1
            CHECK ${check_we} step --name w --crest ${z} --coefficient ${c} ${expect}
                  --expect-limit ${limit})
    endforeach()
endfunction()
we_step(free         we_flat     1.5 0.8 1    2   0.482217102 none 1 2)
we_step(drowned      we_flat     1.9 0.8 1.98 2   0.040090777 none 1 2)
we_step(up           we_flat     1.5 0.8 2    1   0.482217102 none 1 2)
we_step(drowned_up   we_flat     1.9 0.8 2    1.98 0.040090777 none 1 2)
we_step(dry          we_flat     1.5 0.8 0    2   0.482217102 none 1 2)
we_step(quarter      we_flat     1   0.8 1.9  2   -           quarter 1 2)
we_step(under        we_flat     2.5 0.8 1    2   0           none 1)
we_step(level        we_step_bed 1.5 0.8 2    2   0           none 1)
we_step(step         we_step_bed 1   0.8 1.2  1.4 0.345046470 none 1 2)
we_step(step_drowned we_step_bed 1.3 0.8 1.38 1.4 0.040090777 none 1 2)
# The quarter case with a second weir v along y = 4 m from x = 8 m, its
# crest at 10 m, above both levels: v moves nothing, but the cells (8, 3)
# and (8, 4), on the high side of w, then have two weir faces, so the limit
# of a stage on their faces of w is half that of the other rows (an eighth
# of the level difference).
foreach(np 1 2)
    flume_add_regtest(weirs_step_quarter_corner_np${np} NPROCS ${np}
        INPUTS ${we_deck}
        ARGS ${we_flat} "flume.weirs.names=w v" "flume.weirs.w.start=8 0" "flume.weirs.w.end=8 8"
             flume.weirs.w.crest=1 flume.weirs.w.discharge_coefficient=0.8
             "flume.weirs.v.start=8 4" "flume.weirs.v.end=16 4" flume.weirs.v.crest=10
             flume.weirs.v.discharge_coefficient=0.8
             flume.init.surface_elevation=1.9 flume.init.dam_surface_elevation=2
             flume.order=1 flume.max_step=1 flume.plot_int=1 flume.log_int=1
        CHECK ${check_we} step --name w --crest 1 --coefficient 0.8 --expect-limit quarter
              --two-faces 3 4)
endforeach()
if(NOT FLUME_PRECISION STREQUAL "SINGLE")
    # 0.5000005 m is 5e-7 m of water in double precision only.
    we_step(film     we_step_bed 0.5 1.5 0.2  0.5000005 0     none 1)
endif()

# A weir across y, on part of a grid line: still water at 1 m for y < 4 m and
# at 2 m beyond, weir w on y = 4 m from x = 4 to 12 m (cells 4 to 11), and
# the weirs a and b, with their crest at 10 m, closing the rest of the line.
foreach(np 1 3)
    flume_add_regtest(weirs_step_y_np${np} NPROCS ${np}
        INPUTS ${we_deck}
        ARGS ${we_flat} "flume.weirs.names=a w b"
             "flume.weirs.a.start=0 4" "flume.weirs.a.end=4 4" flume.weirs.a.crest=10
             flume.weirs.a.discharge_coefficient=1
             "flume.weirs.w.start=12 4" "flume.weirs.w.end=4 4" flume.weirs.w.crest=1.5
             flume.weirs.w.discharge_coefficient=0.8
             "flume.weirs.b.start=12 4" "flume.weirs.b.end=16 4" flume.weirs.b.crest=10
             flume.weirs.b.discharge_coefficient=1
             flume.init.dam_direction=y flume.init.dam_position=4
             flume.init.surface_elevation=1 flume.init.dam_surface_elevation=2
             flume.order=1 flume.max_step=1 flume.plot_int=1 flume.log_int=1
        OUTPUT "FLUME: weir w: 8 face\\(s\\) at y = 4 m, x from 4 to 12 m, crest 1\\.5 m, discharge coefficient 0\\.8\n"
        CHECK ${check_we} step --name w --crest 1.5 --coefficient 0.8 --direction y --line 4
              --rows 4 11 --expect-q 0.482217102 --expect-limit none)
endforeach()
# The same with the two points of w at the centres of its end cells (x = 4.5
# and 11.5 m): a centre at a point is between the points, in single and in
# double precision, so the faces and the result are the same.
flume_add_regtest(weirs_step_centre_np1 NPROCS 1
    INPUTS ${we_deck}
    ARGS ${we_flat} "flume.weirs.names=a w b"
         "flume.weirs.a.start=0 4" "flume.weirs.a.end=4 4" flume.weirs.a.crest=10
         flume.weirs.a.discharge_coefficient=1
         "flume.weirs.w.start=11.5 4" "flume.weirs.w.end=4.5 4" flume.weirs.w.crest=1.5
         flume.weirs.w.discharge_coefficient=0.8
         "flume.weirs.b.start=12 4" "flume.weirs.b.end=16 4" flume.weirs.b.crest=10
         flume.weirs.b.discharge_coefficient=1
         flume.init.dam_direction=y flume.init.dam_position=4
         flume.init.surface_elevation=1 flume.init.dam_surface_elevation=2
         flume.order=1 flume.max_step=1 flume.plot_int=1 flume.log_int=1
    OUTPUT "FLUME: weir w: 8 face\\(s\\) at y = 4 m, x from 4 to 12 m, crest 1\\.5 m, discharge coefficient 0\\.8\n"
    CHECK ${check_we} step --name w --crest 1.5 --coefficient 0.8 --direction y --line 4
          --rows 4 11 --expect-q 0.482217102 --expect-limit none)
# A weir on a grid line inside the boxes (x = 10 m; the boxes are 4 cells).
foreach(np 1 2)
    flume_add_regtest(weirs_step_inside_np${np} NPROCS ${np}
        INPUTS ${we_deck}
        ARGS ${we_flat} flume.weirs.names=w "flume.weirs.w.start=10 0" "flume.weirs.w.end=10 8"
             flume.weirs.w.crest=1.5 flume.weirs.w.discharge_coefficient=0.8
             flume.init.dam_position=10
             flume.init.surface_elevation=1 flume.init.dam_surface_elevation=2
             flume.order=1 flume.max_step=1 flume.plot_int=1 flume.log_int=1
        CHECK ${check_we} step --name w --crest 1.5 --coefficient 0.8 --line 10
              --expect-q 0.482217102 --expect-limit none)
endforeach()
# Two points off the grid lines, at x = 9.7 m and at x = 10.3 m: the weir
# lies on the nearest line, x = 10 m, not on the line below or above them.
foreach(at 9.7 10.3)
    string(REPLACE "." "_" at_name ${at})
    flume_add_regtest(weirs_step_near_${at_name}_np1 NPROCS 1
        INPUTS ${we_deck}
        ARGS ${we_flat} flume.weirs.names=w "flume.weirs.w.start=${at} 0" "flume.weirs.w.end=${at} 8"
             flume.weirs.w.crest=1.5 flume.weirs.w.discharge_coefficient=0.8
             flume.init.dam_position=10
             flume.init.surface_elevation=1 flume.init.dam_surface_elevation=2
             flume.order=1 flume.max_step=1 flume.plot_int=1 flume.log_int=1
        OUTPUT "FLUME: weir w: 8 face\\(s\\) at x = 10 m, y from 0 to 8 m, crest 1\\.5 m, discharge coefficient 0\\.8\n"
        CHECK ${check_we} step --name w --crest 1.5 --coefficient 0.8 --line 10
              --expect-q 0.482217102 --expect-limit none)
endforeach()

# --- One step in moving water: the momentum of the two sides -----------------
# inputs_stream: water 1 m deep moving at (1, 0.5) m/s beside water 2 m deep
# moving at (-0.5, 0.25) m/s, with a weir of crest 0.5 m and coefficient 0.8
# where they meet. H = 1.5 m and T = 0.5 m: q = C (2/3)^(3/2) sqrt(g) H^(3/2)
# = 2.505673562 m2/s. The cells of the high side lose it and keep their
# velocity; the cells of the low side gain it with the velocity of the high
# side; the pressure of one side does not reach the other.
foreach(np 1 3)
    flume_add_regtest(weirs_stream_np${np} NPROCS ${np}
        INPUTS ${we_dir}/inputs_stream
        ARGS flume.weirs.names=w "flume.weirs.w.start=16 0" "flume.weirs.w.end=16 8"
             flume.weirs.w.crest=0.5 flume.weirs.w.discharge_coefficient=0.8
        CHECK ${Python3_EXECUTABLE} ${we_dir}/check_weirs.py stream stream --crest 0.5
              --coefficient 0.8 --expect-q 2.505673562)
endforeach()

# --- Water at rest stays at rest ---------------------------------------------
# A rough bed (bed_rough.asc, 0 to 0.4 m) under still water, with weir w on
# x = 8 m and weir v on y = 4 m crossing it, at both orders.
#   under  water at 1 m, crest of w at 0.7 m (under water), of v at 1.5 m
#   wall   water at 1 m for x < 8 m and 1.3 m beyond, crest of w at 1.5 m,
#          of v at 0.6 m: two levels that the weir keeps apart
set(we_cross ${we_rough_bed} "flume.weirs.names=w v"
             "flume.weirs.w.start=8 0" "flume.weirs.w.end=8 8"
             flume.weirs.w.discharge_coefficient=0.8
             "flume.weirs.v.start=0 4" "flume.weirs.v.end=16 4"
             flume.weirs.v.discharge_coefficient=1.5
             flume.stop_time=20 flume.plot_int=50)
foreach(order 1 2)
    foreach(np 1 3)
        flume_add_regtest(weirs_rest_under_order${order}_np${np} NPROCS ${np}
            INPUTS ${we_deck}
            ARGS ${we_cross} flume.weirs.w.crest=0.7 flume.weirs.v.crest=1.5
                 flume.init.surface_elevation=1 flume.init.dam_surface_elevation=1
                 flume.order=${order}
            CHECK ${check_we} rest)
        flume_add_regtest(weirs_rest_wall_order${order}_np${np} NPROCS ${np}
            INPUTS ${we_deck}
            ARGS ${we_cross} flume.weirs.w.crest=1.5 flume.weirs.v.crest=0.6
                 flume.init.surface_elevation=1 flume.init.dam_surface_elevation=1.3
                 flume.order=${order}
            CHECK ${check_we} rest)
    endforeach()
endforeach()

# Cells with two weir faces, all crests under water, for 120 s:
#   cross   w on x = 8 m (crest 0.7 m) and v on y = 4 m (crest 0.5 m): the four
#           cells at the crossing have two weir faces each
#   stair   nine weirs a to i, crest 0.7 m, from (6, 0) to (10, 8) m in steps
#           of one cell: a line oblique to the grid, with two weir faces in
#           the cells at its corners
# at both orders, and at first order with flume.cfl = 1. The limit of a
# stage is a quarter of the level difference over the number of weir faces
# of the cell. With half the difference on every face the round-off of these
# decks grows and the water moves (cross: 4e-3 m2/s within 80 s at
# flume.cfl = 0.5; a single line: 1e-2 m2/s at flume.cfl = 1).
set(we_many ${we_rough_bed} flume.init.surface_elevation=1 flume.init.dam_surface_elevation=1
            flume.stop_time=120 flume.plot_int=5000)
set(we_many_cross "flume.weirs.names=w v"
    "flume.weirs.w.start=8 0" "flume.weirs.w.end=8 8" flume.weirs.w.crest=0.7
    flume.weirs.w.discharge_coefficient=0.8
    "flume.weirs.v.start=0 4" "flume.weirs.v.end=16 4" flume.weirs.v.crest=0.5
    flume.weirs.v.discharge_coefficient=1.5)
set(we_many_stair "flume.weirs.names=a b c d e f g h i")
set(we_stair_points "6 0" "6 2" "7 2" "7 3" "8 3" "8 4" "9 4" "9 5" "10 5" "10 8")
set(we_k 0)
foreach(we_name a b c d e f g h i)
    list(GET we_stair_points ${we_k} we_from)
    math(EXPR we_k "${we_k} + 1")
    list(GET we_stair_points ${we_k} we_to)
    list(APPEND we_many_stair "flume.weirs.${we_name}.start=${we_from}"
         "flume.weirs.${we_name}.end=${we_to}" flume.weirs.${we_name}.crest=0.7
         flume.weirs.${we_name}.discharge_coefficient=0.8)
endforeach()
foreach(shape cross stair)
    foreach(order 1 2)
        foreach(np 1 3)
            flume_add_regtest(weirs_rest_${shape}_order${order}_np${np} NPROCS ${np}
                INPUTS ${we_deck}
                ARGS ${we_many} ${we_many_${shape}} flume.order=${order}
                CHECK ${check_we} rest)
        endforeach()
    endforeach()
    flume_add_regtest(weirs_rest_${shape}_cfl1_np2 NPROCS 2
        INPUTS ${we_deck}
        ARGS ${we_many} ${we_many_${shape}} flume.order=1 flume.cfl=1
        CHECK ${check_we} rest)
endforeach()

# --- A basin that drains over the weir: the closed form ----------------------
# Weir w, 2 m long (x = 8 m, y from 3 to 5 m), crest 1.5 m, coefficient 0.5;
# the weirs s and n, with their crest at 10 m, close the rest of the line.
# The basin x < 8 m (64 m2) starts at 1.7 m and the other at 0.5 m, which
# stays under the crest: q = C (2/3)^(3/2) sqrt(g) H^(3/2), so
# H(t) = (H(0)^(-1/2) + k t / 2)^(-2) with k = C b (2/3)^(3/2) sqrt(g) / A.
# Every plotfile agrees within 0.002 of the first head at second order (the
# run: 1.2e-3) and 0.005 at first order (the run: 3.4e-3): the weir reads
# the level of the cells beside it, which its own water draws down
# (README.md). These numbers belong to this deck: they move with the weir,
# the step and the order without a change of the code. Checkpoint at step
# 500 for the restart tests.
set(we_gate "flume.weirs.names=s w n"
            "flume.weirs.s.start=8 0" "flume.weirs.s.end=8 3" flume.weirs.s.crest=10
            flume.weirs.s.discharge_coefficient=1
            "flume.weirs.w.start=8 3" "flume.weirs.w.end=8 5" flume.weirs.w.crest=1.5
            flume.weirs.w.discharge_coefficient=0.5
            "flume.weirs.n.start=8 5" "flume.weirs.n.end=8 8" flume.weirs.n.crest=10
            flume.weirs.n.discharge_coefficient=1)
set(we_drain ${we_flat} ${we_gate} flume.init.surface_elevation=1.7
             flume.init.dam_surface_elevation=0.5 flume.plot_int=400 flume.check_int=500
             flume.plot_file=plt)
set(we_drain_check drain --name w --crest 1.5 --coefficient 0.5 --rows 3 4)
foreach(np 1 2 3)
    flume_add_regtest(weirs_drain_np${np} NPROCS ${np}
        INPUTS ${we_deck}
        ARGS ${we_drain}
        OUTPUT "FLUME: weir w: 2 face\\(s\\) at x = 8 m, y from 3 to 5 m, crest 1\\.5 m, discharge coefficient 0\\.5\n(.*\n)*FLUME: sources: weir_s_lo, weir_s_hi, weir_w_lo, weir_w_hi, weir_n_lo, weir_n_hi\n"
        CHECK ${check_we_plt} ${we_drain_check} --rtol 0.002)
    if(TEST weirs_drain_np${np})
        set_tests_properties(weirs_drain_np${np} PROPERTIES
            FIXTURES_SETUP weirs_drain_np${np})
    endif()
endforeach()
flume_add_regtest(weirs_drain_order1_np2 NPROCS 2
    INPUTS ${we_deck}
    ARGS ${we_drain} flume.order=1
    CHECK ${check_we_plt} ${we_drain_check} --rtol 0.005)
# The same onto a dry bed, with and without flume.skip_dry_cells: the same
# files, byte for byte.
dc_pair(weirs_drain_dry_np3 NPROCS 3 INPUTS ${we_deck} PREFIX plt
    ARGS ${we_drain} flume.init.dam_surface_elevation=0
    REFERENCE_CHECK ${check_we_plt} ${we_drain_check} --rtol 0.002
    SAME_ARGS --min-dry 0 --min-wet 100)

# --- The two basins come level ------------------------------------------------
# Weir w on the whole line, crest 1.2 m, coefficient 0.8, between water at
# 2 m and at 1 m, with a Manning coefficient of 0.03 s/m^(1/3) so the water
# comes to rest: at 2000 s each basin holds 96 m3, and 32 m3 have crossed
# the weir towards higher x. The mean levels do not pass each other by more
# than 1e-3 of their first difference (the run: 3.4e-6 at the plotfiles).
flume_add_regtest(weirs_level_np2 NPROCS 2
    INPUTS ${we_deck}
    ARGS ${we_flat} ${we_line} flume.weirs.w.crest=1.2 flume.weirs.w.discharge_coefficient=0.8
         flume.init.surface_elevation=2 flume.init.dam_surface_elevation=1
         flume.friction.manning=0.03 flume.stop_time=2000 flume.plot_int=500
    CHECK ${check_we} volumes --lo 96 --hi 96 --column w=32)
# The same with a culvert (flume.culverts.*, #44) through the weir, between
# the cells on its two sides in the row y = 3.5 m: the water crosses over
# the crest and through the barrel, each basin ends with 96 m3, and the
# column of the weir and that of the second end of the culvert add up to
# the 32 m3 that crossed. The two parts are what this deck gives (30.309 m3
# over the crest and 1.691 m3 through the barrel), held to 1e-3 of each, so
# that neither of the two can stand still.
flume_add_regtest(weirs_culvert_level_np2 NPROCS 2
    INPUTS ${we_deck}
    ARGS ${we_flat} ${we_line} flume.weirs.w.crest=1.2 flume.weirs.w.discharge_coefficient=0.8
         flume.culverts.names=c "flume.culverts.c.end1=7.5 3.5" "flume.culverts.c.end2=8.5 3.5"
         flume.culverts.c.width=0.5 flume.culverts.c.height=0.2 flume.culverts.c.invert=0.3
         flume.culverts.c.discharge_coefficient=0.8
         flume.init.surface_elevation=2 flume.init.dam_surface_elevation=1
         flume.friction.manning=0.03 flume.stop_time=2000 flume.plot_int=500
    CHECK ${check_we} volumes --lo 96 --hi 96 --sum weir_w_hi culvert_c_end2 32
          --share weir_w_hi 30.309 1e-3 --share culvert_c_end2 1.691 1e-3)

# --- Restart -----------------------------------------------------------------
# A restart from the checkpoint at step 500, while the weir flows, gives
# every plotfile to the last bit and, on the same ranks, the log byte for
# byte; on 3 ranks the log agrees to 1e-14 of each column.
flume_add_restart_test(weirs_restart_np1 REFERENCE weirs_drain_np1
    INPUTS ${we_deck}
    FIRST_NPROCS 1 RESTART_NPROCS 1
    FIRST_ARGS ${we_drain} flume.max_step=700
    RESTART_ARGS ${we_drain} flume.restart=chk00500
    CHECK_ARGS --gauges 2 --rewound)
flume_add_restart_test(weirs_restart_np2 REFERENCE weirs_drain_np2
    INPUTS ${we_deck}
    FIRST_NPROCS 2 RESTART_NPROCS 2
    FIRST_ARGS ${we_drain} flume.max_step=700
    RESTART_ARGS ${we_drain} flume.restart=chk00500
    CHECK_ARGS --gauges 2 --rewound)
flume_add_restart_test(weirs_restart_np2_np3 REFERENCE weirs_drain_np2
    INPUTS ${we_deck}
    FIRST_NPROCS 2 RESTART_NPROCS 3
    FIRST_ARGS ${we_drain} flume.max_step=700
    RESTART_ARGS ${we_drain} flume.restart=chk00500
    CHECK_ARGS --gauges 2 --rewound --balance-rtol 1e-14)
# A restart with the weir on other faces stops: the volume belongs to the
# faces of the weir. Without the weirs the list of sources differs.
set(we_chk flume.restart=${FLUME_TEST_RUN_DIR}/weirs_drain_np2/chk00500)
rs_abort(abort_weirs_restart_moved weirs_drain_np2
    EXPECT "weir s is on grid line 8 in x, cells 0 to 1 in y and was on grid line 8 in x, cells 0 to 2 in y when the checkpoint was written [(]flume\\.weirs\\.s\\.start and \\.end[)]"
    ARGS ${we_deck} ${we_drain} ${we_chk} "flume.weirs.s.end=8 2" "flume.weirs.w.start=8 2")
rs_abort(abort_weirs_restart_none weirs_drain_np2
    EXPECT "its sources [(]weir_s_lo weir_s_hi weir_w_lo weir_w_hi weir_n_lo weir_n_hi[)] differ from those of the inputs [(]none[)]"
    ARGS ${we_deck} ${we_flat} flume.init.surface_elevation=1.7
         flume.init.dam_surface_elevation=0.5 ${we_chk})

# --- A crest in time (flume.weirs.<name>.crest_file) -------------------------
# The drain deck above with the crest of w from a table in place of
# flume.weirs.w.crest. check_weirs.py crest reads the table itself and
# integrates the weir law from the first level of the basin, with the crest
# of the table: the column weir_w_hi at every line of the log (one per
# step) is within 0.01 of the largest volume of the law (the runs: 3.1e-3
# for close, 1.6e-3 for open, 4.9e-3 for ramp; the drawdown at the weir of
# README.md, as in the drain tests). The exact checks:
#   same   one entry at 1.5 m: plotfiles and log identical, byte for byte,
#          to weirs_drain_np2 (flume.weirs.w.crest = 1.5)
#   close  step, 1.5 m until 50 s, then 10 m: the column changes on the
#          step that holds 50 s (its first stage) and not after it; also
#          at first order
#   open   step, 10 m until 50 s, then 1.5 m: the column is 0 before 50 s
#          and above 0 on the first line at or after it, by less than 0.75
#          of the next gain (only the second stage of the step that holds
#          50 s, at its end, reads 1.5 m; the run: 0.52)
#   ramp   linear (the default), 1.5 m at 0 s to 1.9 m at 100 s: the crest
#          reaches 1.7 m, the first level of the basin, at 50 s; the column
#          does not change from 42 s on (the run: from 41.3 s; the law
#          integrated by the check: 41.2 s)
set(we_gate_table ${we_gate})
list(REMOVE_ITEM we_gate_table flume.weirs.w.crest=1.5)
set(we_crest_run ${we_flat} ${we_gate_table} flume.init.surface_elevation=1.7
                 flume.init.dam_surface_elevation=0.5 flume.plot_int=400 flume.plot_file=plt
                 flume.log_int=1)
set(we_crest_check crest --name w --coefficient 0.5 --rows 3 4)
flume_add_regtest(weirs_crest_same_np2 NPROCS 2
    INPUTS ${we_deck}
    ARGS ${we_flat} ${we_gate_table} flume.init.surface_elevation=1.7
         flume.init.dam_surface_elevation=0.5 flume.plot_int=400 flume.check_int=500
         flume.plot_file=plt flume.weirs.w.crest_file=${we_dir}/crest_constant.txt
    OUTPUT "FLUME: weir w: 2 face\\(s\\) at x = 8 m, y from 3 to 5 m, crest from [^\n]*crest_constant\\.txt \\(1 entry, linear, from 1\\.5 to 1\\.5 m\\), discharge coefficient 0\\.5\n"
    CHECK ${check_dc} plt ${FLUME_TEST_RUN_DIR}/weirs_drain_np2 --min-dry 0 --min-wet 100)
if(TEST weirs_crest_same_np2 AND TEST weirs_drain_np2)
    set_tests_properties(weirs_crest_same_np2 PROPERTIES FIXTURES_REQUIRED weirs_drain_np2)
endif()
foreach(np 1 3)
    flume_add_regtest(weirs_crest_close_np${np} NPROCS ${np}
        INPUTS ${we_deck}
        ARGS ${we_crest_run} flume.weirs.w.crest_file=${we_dir}/crest_close.txt
             flume.weirs.w.interpolation=step
        OUTPUT "FLUME: weir w: 2 face\\(s\\) at x = 8 m, y from 3 to 5 m, crest from [^\n]*crest_close\\.txt \\(2 entries, step, from 1\\.5 to 10 m\\), discharge coefficient 0\\.5\n"
        CHECK ${check_we_plt} ${we_crest_check} --table ${we_dir}/crest_close.txt
              --interpolation step --stops 50 --shuts)
endforeach()
# The same at first order, where the step has one stage, at its start.
flume_add_regtest(weirs_crest_close_order1_np2 NPROCS 2
    INPUTS ${we_deck}
    ARGS ${we_crest_run} flume.order=1 flume.weirs.w.crest_file=${we_dir}/crest_close.txt
         flume.weirs.w.interpolation=step
    CHECK ${check_we_plt} ${we_crest_check} --table ${we_dir}/crest_close.txt
          --interpolation step --stops 50 --shuts)
# Checkpoint at step 500 (30.6 s), before the gate opens, for the restarts.
set(we_crest_open ${we_crest_run} flume.weirs.w.crest_file=${we_dir}/crest_open.txt
                  flume.weirs.w.interpolation=step flume.check_int=500)
flume_add_regtest(weirs_crest_open_np2 NPROCS 2
    INPUTS ${we_deck}
    ARGS ${we_crest_open}
    CHECK ${check_we_plt} ${we_crest_check} --table ${we_dir}/crest_open.txt
          --interpolation step --opens 50)
if(TEST weirs_crest_open_np2)
    set_tests_properties(weirs_crest_open_np2 PROPERTIES FIXTURES_SETUP weirs_crest_open_np2)
endif()
flume_add_regtest(weirs_crest_ramp_np2 NPROCS 2
    INPUTS ${we_deck}
    ARGS ${we_crest_run} flume.weirs.w.crest_file=${we_dir}/crest_ramp.txt
    CHECK ${check_we_plt} ${we_crest_check} --table ${we_dir}/crest_ramp.txt
          --interpolation linear --stops 42)
# A restart at step 500, before the entry at 50 s, through the opening:
# every plotfile to the last bit and the log byte for byte on 2 ranks, within
# 1e-14 on 3. The crest is a function of the time: nothing of the table is
# in the checkpoint.
flume_add_restart_test(weirs_crest_restart_np2 REFERENCE weirs_crest_open_np2
    INPUTS ${we_deck}
    FIRST_NPROCS 2 RESTART_NPROCS 2
    FIRST_ARGS ${we_crest_open} flume.max_step=700
    RESTART_ARGS ${we_crest_open} flume.restart=chk00500
    CHECK_ARGS --gauges 2 --rewound)
flume_add_restart_test(weirs_crest_restart_np2_np3 REFERENCE weirs_crest_open_np2
    INPUTS ${we_deck}
    FIRST_NPROCS 2 RESTART_NPROCS 3
    FIRST_ARGS ${we_crest_open} flume.max_step=700
    RESTART_ARGS ${we_crest_open} flume.restart=chk00500
    CHECK_ARGS --gauges 2 --rewound --balance-rtol 1e-14)

# --- A breach (flume.weirs.<name>.breach.*) -----------------------------------
# At a time: the drain deck with the crest of w at 1.9 m, above the basin
# (1.7 m), which breaches at 20 s to 1.5 m over 30 s. The crest passes
# 1.7 m at 35 s, when water starts to cross. crest_breach.txt is the same
# crest as a linear table (0 1.9, 20 1.9, 50 1.5):
#   table  the table run: the law integrated with the table, as the crest
#          tests above (within 0.01 of the largest volume)
#   time   the breach on 2 ranks: plotfiles and log identical, byte for
#          byte, to the table run (double precision: in single precision
#          the crest 1.9 of the key and the 1.9 of the table differ in the
#          last bits); on 1 and 3 ranks the law, as the table run
set(we_breach_time ${we_gate_table} flume.weirs.w.crest=1.9 flume.weirs.w.breach.time=20
                   flume.weirs.w.breach.base=1.5 flume.weirs.w.breach.duration=30)
set(we_breach_check ${we_crest_check} --table ${we_dir}/crest_breach.txt
                    --interpolation linear)
flume_add_regtest(weirs_breach_table_np2 NPROCS 2
    INPUTS ${we_deck}
    ARGS ${we_crest_run} flume.weirs.w.crest_file=${we_dir}/crest_breach.txt
    CHECK ${check_we_plt} ${we_breach_check})
if(TEST weirs_breach_table_np2)
    set_tests_properties(weirs_breach_table_np2 PROPERTIES FIXTURES_SETUP weirs_breach_table_np2)
endif()
if(NOT FLUME_PRECISION STREQUAL "SINGLE")
    flume_add_regtest(weirs_breach_time_np2 NPROCS 2
        INPUTS ${we_deck}
        ARGS ${we_flat} ${we_breach_time} flume.init.surface_elevation=1.7
             flume.init.dam_surface_elevation=0.5 flume.plot_int=400 flume.plot_file=plt
             flume.log_int=1
        OUTPUT "FLUME: weir w: 2 face\\(s\\) at x = 8 m, y from 3 to 5 m, crest 1\\.9 m, discharge coefficient 0\\.5, breach to 1\\.5 m over 30 s from 20 s\n"
        CHECK ${check_dc} plt ${FLUME_TEST_RUN_DIR}/weirs_breach_table_np2 --min-dry 0 --min-wet 100)
    if(TEST weirs_breach_time_np2 AND TEST weirs_breach_table_np2)
        set_tests_properties(weirs_breach_time_np2 PROPERTIES
            FIXTURES_REQUIRED weirs_breach_table_np2)
    endif()
endif()
foreach(np 1 3)
    flume_add_regtest(weirs_breach_time_np${np} NPROCS ${np}
        INPUTS ${we_deck}
        ARGS ${we_flat} ${we_breach_time} flume.init.surface_elevation=1.7
             flume.init.dam_surface_elevation=0.5 flume.plot_int=400 flume.plot_file=plt
             flume.log_int=1
        CHECK ${check_we_plt} ${we_breach_check})
endforeach()

# On a head over the crest: weir w on the whole line, crest 1.5 m, still
# water at 1.55 m beyond it and 0.5 m before it, rain at 3600 mm/h (1 mm/s)
# on both. The discharge coefficient is 1e-6, so the weir moves next to
# nothing and the surface beside it rises with the rain alone: it reaches
# 1.6 m, a head of 0.1 m over the crest, at t* = 50 s. With
# trigger_head = 0.1 the breach starts at the end of the first step that ends
# at or after t* (the run: step 792, at 50.056 s; the surface rises 5.6e-5
# m past the trigger in that step, 0.89 of the step, against the 2.2e-7 m
# the weir draws down beside it, which could only make the start late). Then the crest falls to 1 m over 20 s.
#   hi        the water beyond the weir (higher x) on 1, 3 and 4 ranks: the
#             same start line, character for character
#   lo        the two levels swapped: the water before the weir
#   at_start  trigger_head = 0.04 m, below the 0.05 m of the start: the
#             breach starts at the end of step 1 (the head is read at the
#             end of each step)
# Checkpoints every 300 steps for the restarts: step 600 (37.6 s) is before
# the start, step 900 (56.4 s) after it.
set(we_trig ${we_flat} ${we_line} flume.weirs.w.crest=1.5
            flume.weirs.w.discharge_coefficient=1e-6 flume.weirs.w.breach.base=1
            flume.weirs.w.breach.duration=20 flume.rain.type=constant flume.rain.rate=3600
            flume.log_int=1)
set(we_trig_hi ${we_trig} flume.weirs.w.breach.trigger_head=0.1
               flume.init.surface_elevation=0.5 flume.init.dam_surface_elevation=1.55)
set(we_trig_check ${check_we} trigger --name w --crest 1.5 --initial 1.55 --rain 3600)
set(we_trig_ref ${we_trig_hi} flume.stop_time=80 flume.plot_int=300 flume.check_int=300
                flume.plot_file=plt)
flume_add_regtest(weirs_breach_trigger_hi_np1 NPROCS 1
    INPUTS ${we_deck}
    ARGS ${we_trig_ref}
    OUTPUT "FLUME: weir w: 8 face\\(s\\) at x = 8 m, y from 0 to 8 m, crest 1\\.5 m, discharge coefficient 1e-06, breach to 1 m over 20 s once the head over the crest reaches 0\\.1 m\n"
    CHECK ${we_trig_check} --trigger-head 0.1)
if(TEST weirs_breach_trigger_hi_np1)
    set_tests_properties(weirs_breach_trigger_hi_np1 PROPERTIES
        FIXTURES_SETUP weirs_breach_trigger_hi_np1)
endif()
foreach(np 2 3 4)
    flume_add_regtest(weirs_breach_trigger_hi_np${np} NPROCS ${np}
        INPUTS ${we_deck}
        ARGS ${we_trig_ref}
        CHECK ${we_trig_check} --trigger-head 0.1
              --same-start ${FLUME_TEST_RUN_DIR}/weirs_breach_trigger_hi_np1)
    if(TEST weirs_breach_trigger_hi_np${np})
        set_tests_properties(weirs_breach_trigger_hi_np${np} PROPERTIES
            FIXTURES_REQUIRED weirs_breach_trigger_hi_np1)
    endif()
endforeach()
if(TEST weirs_breach_trigger_hi_np2)
    set_tests_properties(weirs_breach_trigger_hi_np2 PROPERTIES
        FIXTURES_SETUP weirs_breach_trigger_hi_np2)
endif()
flume_add_regtest(weirs_breach_trigger_lo_np2 NPROCS 2
    INPUTS ${we_deck}
    ARGS ${we_trig} flume.weirs.w.breach.trigger_head=0.1 flume.init.surface_elevation=1.55
         flume.init.dam_surface_elevation=0.5 flume.stop_time=60
    CHECK ${we_trig_check} --trigger-head 0.1)
flume_add_regtest(weirs_breach_trigger_at_start_np2 NPROCS 2
    INPUTS ${we_deck}
    ARGS ${we_trig} flume.weirs.w.breach.trigger_head=0.04 flume.init.surface_elevation=0.5
         flume.init.dam_surface_elevation=1.55 flume.max_step=2
    CHECK ${we_trig_check} --trigger-head 0.04 --at-start)
# Restarts before and after the start: every plotfile to the last bit and
# the log byte for byte on 2 ranks, within 1e-14 on 3. After the start, the
# start time comes from the checkpoint: found again on the first step after
# the restart, it would be later and the crest another.
foreach(chk 600 900)
    math(EXPR first "${chk} + 50")
    flume_add_restart_test(weirs_breach_restart_${chk}_np2 REFERENCE weirs_breach_trigger_hi_np2
        INPUTS ${we_deck}
        FIRST_NPROCS 2 RESTART_NPROCS 2
        FIRST_ARGS ${we_trig_ref} flume.max_step=${first}
        RESTART_ARGS ${we_trig_ref} flume.restart=chk00${chk}
        CHECK_ARGS --gauges 2 --rewound)
    flume_add_restart_test(weirs_breach_restart_${chk}_np2_np3 REFERENCE weirs_breach_trigger_hi_np2
        INPUTS ${we_deck}
        FIRST_NPROCS 2 RESTART_NPROCS 3
        FIRST_ARGS ${we_trig_ref} flume.max_step=${first}
        RESTART_ARGS ${we_trig_ref} flume.restart=chk00${chk}
        CHECK_ARGS --gauges 2 --rewound --balance-rtol 1e-14)
endforeach()
# A restart whose breach on a head differs from that of the checkpoint (the
# keys, or the crest that falls) stops: the start time belongs to them.
set(we_trig_chk flume.restart=${FLUME_TEST_RUN_DIR}/weirs_breach_trigger_hi_np2/chk00900)
rs_abort(abort_weirs_breach_restart_other weirs_breach_trigger_hi_np2
    EXPECT "the breach of weir w [(]trigger_head 0\\.2, crest 1\\.5, base 1, duration 20[)] differs from the one the checkpoint was written with [(]trigger_head 0\\.1, crest 1\\.5, base 1, duration 20[)]: flume\\.weirs\\.w\\.crest and \\.breach\\.\\*"
    ARGS ${we_deck} ${we_trig} flume.weirs.w.breach.trigger_head=0.2
         flume.init.surface_elevation=0.5 flume.init.dam_surface_elevation=1.55 ${we_trig_chk})
set(we_trig_crest ${we_trig_hi})
list(REMOVE_ITEM we_trig_crest flume.weirs.w.crest=1.5)
rs_abort(abort_weirs_breach_restart_crest weirs_breach_trigger_hi_np2
    EXPECT "the breach of weir w [(]trigger_head 0\\.1, crest 1\\.6, base 1, duration 20[)] differs from the one the checkpoint was written with [(]trigger_head 0\\.1, crest 1\\.5, base 1, duration 20[)]"
    ARGS ${we_deck} ${we_trig_crest} flume.weirs.w.crest=1.6 ${we_trig_chk})
rs_abort(abort_weirs_breach_restart_none weirs_breach_trigger_hi_np2
    EXPECT "weir w had a breach on a head over its crest when the checkpoint was written, and the inputs give it none [(]flume\\.weirs\\.w\\.breach\\.trigger_head[)]"
    ARGS ${we_deck} ${we_flat} ${we_line} flume.weirs.w.crest=1.5
         flume.weirs.w.discharge_coefficient=1e-6 flume.rain.type=constant
         flume.rain.rate=3600 flume.init.surface_elevation=0.5
         flume.init.dam_surface_elevation=1.55 ${we_trig_chk})
rs_abort(abort_weirs_breach_restart_new weirs_drain_np2
    EXPECT "weir w has a breach on a head over its crest [(]flume\\.weirs\\.w\\.breach\\.trigger_head[)], and the checkpoint holds none for it"
    ARGS ${we_deck} ${we_drain} ${we_chk} flume.weirs.w.breach.trigger_head=0.1
         flume.weirs.w.breach.base=1 flume.weirs.w.breach.duration=10)

# The crest falls after a trigger: weir w with a discharge coefficient of
# 0.5, still water at 1.45 m beyond it and 0.5 m before it, rain at 1 mm/s.
# The surface passes the crest at about 50 s and the weir holds it back;
# the head reaches the trigger head of 0.03 m at about 91 s (the run: step
# 1398, 90.697 s), then the crest falls to 1 m over 20 s and 30.4 m3 have
# crossed at 150 s. check_weirs.py as-time runs the same deck with
# breach.time set to the start time the run printed (every digit) in place
# of the trigger head: the plotfiles and the log byte for byte. A crest that
# did not fall after a trigger, or fell from another time, would differ.
set(we_flow ${we_flat} ${we_line} flume.weirs.w.crest=1.5
            flume.weirs.w.discharge_coefficient=0.5 flume.weirs.w.breach.base=1
            flume.weirs.w.breach.duration=20 flume.rain.type=constant flume.rain.rate=3600
            flume.init.surface_elevation=0.5 flume.init.dam_surface_elevation=1.45
            flume.stop_time=150 flume.log_int=1 flume.plot_int=300 flume.plot_file=plt)
flume_launcher(we_flow_launcher 2)
flume_add_regtest(weirs_breach_trigger_flow_np2 NPROCS 2
    INPUTS ${we_deck}
    ARGS ${we_flow} flume.weirs.w.breach.trigger_head=0.03
    CHECK ${check_we_plt} as-time --name w
          --command ${we_flow_launcher} $<TARGET_FILE:flume> ${we_deck} ${we_flow} ${FLUME_TEST_ARGS})

# A breach at a time added on a restart from a checkpoint without it: it
# keeps no state, so a restart before its start gives the run that had it
# from the beginning. The drain deck, breach of w at 40 s from 1.5 m to
# 1.2 m over 10 s; the checkpoint at step 500 (30.6 s) is written without
# the breach. The reference against the law with crest_breach_late.txt.
set(we_late ${we_drain} flume.weirs.w.breach.time=40 flume.weirs.w.breach.base=1.2
            flume.weirs.w.breach.duration=10)
flume_add_regtest(weirs_breach_late_np2 NPROCS 2
    INPUTS ${we_deck}
    ARGS ${we_late} flume.log_int=1
    CHECK ${check_we_plt} ${we_crest_check} --table ${we_dir}/crest_breach_late.txt
          --interpolation linear)
if(TEST weirs_breach_late_np2)
    set_tests_properties(weirs_breach_late_np2 PROPERTIES FIXTURES_SETUP weirs_breach_late_np2)
endif()
flume_add_restart_test(weirs_breach_late_restart_np2 REFERENCE weirs_breach_late_np2
    INPUTS ${we_deck}
    FIRST_NPROCS 2 RESTART_NPROCS 2
    FIRST_ARGS ${we_drain} flume.log_int=1 flume.max_step=550
    RESTART_ARGS ${we_late} flume.log_int=1 flume.restart=chk00500
    CHECK_ARGS --gauges 2 --rewound)

# --- Inputs that abort -------------------------------------------------------
set(we_none ${we_deck} ${we_flat} flume.init.surface_elevation=1
            flume.init.dam_surface_elevation=2)
set(we_z flume.weirs.w.crest=1.5)
set(we_c flume.weirs.w.discharge_coefficient=0.8)
set(we_s flume.weirs.names=w "flume.weirs.w.start=8 0")
set(we_e "flume.weirs.w.end=8 8")
flume_add_abort_test(abort_weirs_name
    EXPECT "flume\\.weirs\\.names: a name may hold only letters, digits and _; it is \"w-1\""
    ARGS ${we_none} flume.weirs.names=w-1)
flume_add_abort_test(abort_weirs_name_twice
    EXPECT "flume\\.weirs\\.names lists w twice"
    ARGS ${we_none} "flume.weirs.names=w w" "flume.weirs.w.start=8 0" ${we_e} ${we_z} ${we_c})
flume_add_abort_test(abort_weirs_name_lo
    EXPECT "flume\\.weirs\\.names: a name must not end in _lo or _hi [^\n]*; it is \"w_lo\""
    ARGS ${we_none} flume.weirs.names=w_lo)
flume_add_abort_test(abort_weirs_name_hi
    EXPECT "flume\\.weirs\\.names: a name must not end in _lo or _hi [^\n]*; it is \"w_hi\""
    ARGS ${we_none} flume.weirs.names=w_hi)
flume_add_abort_test(abort_weirs_missing_start
    EXPECT "flume\\.weirs\\.names lists w, which needs flume\\.weirs\\.w\\.start \\(x y of one end of the weir, m\\)"
    ARGS ${we_none} flume.weirs.names=w ${we_e} ${we_z} ${we_c})
flume_add_abort_test(abort_weirs_missing_end
    EXPECT "flume\\.weirs\\.names lists w, which needs flume\\.weirs\\.w\\.end \\(x y of the other end of the weir, m\\)"
    ARGS ${we_none} ${we_s} ${we_z} ${we_c})
flume_add_abort_test(abort_weirs_missing_crest
    EXPECT "flume\\.weirs\\.names lists w, which needs flume\\.weirs\\.w\\.crest \\(the elevation of the crest, m\\) or flume\\.weirs\\.w\\.crest_file \\(lines of a time in s and a crest elevation in m\\)"
    ARGS ${we_none} ${we_s} ${we_e} ${we_c})
flume_add_abort_test(abort_weirs_missing_coefficient
    EXPECT "flume\\.weirs\\.names lists w, which needs flume\\.weirs\\.w\\.discharge_coefficient \\(above 0, at most 1\\.5\\)"
    ARGS ${we_none} ${we_s} ${we_e} ${we_z})
flume_add_abort_test(abort_weirs_start_count
    EXPECT "flume\\.weirs\\.w\\.start"
    ARGS ${we_none} flume.weirs.names=w "flume.weirs.w.start=8 0 1" ${we_e} ${we_z} ${we_c})
flume_add_abort_test(abort_weirs_end_count
    EXPECT "flume\\.weirs\\.w\\.end"
    ARGS ${we_none} ${we_s} flume.weirs.w.end=8 ${we_z} ${we_c})
flume_add_abort_test(abort_weirs_start_not_finite
    EXPECT "flume\\.weirs\\.w\\.start"
    ARGS ${we_none} flume.weirs.names=w "flume.weirs.w.start=nan 0" ${we_e} ${we_z} ${we_c})
flume_add_abort_test(abort_weirs_end_not_finite
    EXPECT "flume\\.weirs\\.w\\.end"
    ARGS ${we_none} ${we_s} "flume.weirs.w.end=8 inf" ${we_z} ${we_c})
flume_add_abort_test(abort_weirs_start_outside
    EXPECT "flume\\.weirs\\.w\\.start must be inside the domain: from 0 to 8 in y \\(flume\\.prob_lo and flume\\.prob_hi\\); it is -1"
    ARGS ${we_none} flume.weirs.names=w "flume.weirs.w.start=8 -1" ${we_e} ${we_z} ${we_c})
flume_add_abort_test(abort_weirs_end_outside
    EXPECT "flume\\.weirs\\.w\\.end must be inside the domain: from 0 to 16 in x \\(flume\\.prob_lo and flume\\.prob_hi\\); it is 17"
    ARGS ${we_none} ${we_s} "flume.weirs.w.end=17 0" ${we_z} ${we_c})
flume_add_abort_test(abort_weirs_same_point
    EXPECT "flume\\.weirs\\.w\\.start and flume\\.weirs\\.w\\.end are the same point, \\(8, 0\\): a weir has a length"
    ARGS ${we_none} ${we_s} "flume.weirs.w.end=8 0" ${we_z} ${we_c})
flume_add_abort_test(abort_weirs_oblique
    EXPECT "flume\\.weirs\\.w\\.start and flume\\.weirs\\.w\\.end must share x or y: [^\n]*; they are \\(8, 0\\) and \\(9, 8\\)"
    ARGS ${we_none} ${we_s} "flume.weirs.w.end=9 8" ${we_z} ${we_c})
flume_add_abort_test(abort_weirs_crest_not_finite
    EXPECT "flume\\.weirs\\.w\\.crest"
    ARGS ${we_none} ${we_s} ${we_e} flume.weirs.w.crest=nan ${we_c})
flume_add_abort_test(abort_weirs_crest_count
    EXPECT "flume\\.weirs\\.w\\.crest"
    ARGS ${we_none} ${we_s} ${we_e} "flume.weirs.w.crest=1.5 2" ${we_c})
flume_add_abort_test(abort_weirs_coefficient_zero
    EXPECT "flume\\.weirs\\.w\\.discharge_coefficient must be above 0 and at most 1\\.5; it is 0"
    ARGS ${we_none} ${we_s} ${we_e} ${we_z} flume.weirs.w.discharge_coefficient=0)
flume_add_abort_test(abort_weirs_coefficient_negative
    EXPECT "flume\\.weirs\\.w\\.discharge_coefficient must be above 0 and at most 1\\.5; it is -0\\.8"
    ARGS ${we_none} ${we_s} ${we_e} ${we_z} flume.weirs.w.discharge_coefficient=-0.8)
flume_add_abort_test(abort_weirs_coefficient_above
    EXPECT "flume\\.weirs\\.w\\.discharge_coefficient must be above 0 and at most 1\\.5; it is 1\\.6"
    ARGS ${we_none} ${we_s} ${we_e} ${we_z} flume.weirs.w.discharge_coefficient=1.6)
flume_add_abort_test(abort_weirs_coefficient_not_finite
    EXPECT "flume\\.weirs\\.w\\.discharge_coefficient"
    ARGS ${we_none} ${we_s} ${we_e} ${we_z} flume.weirs.w.discharge_coefficient=inf)
# The place of the weir on the grid.
flume_add_abort_test(abort_weirs_edge_low
    EXPECT "flume\\.weirs\\.w\\.start and flume\\.weirs\\.w\\.end put weir w on the edge of the domain in x \\(the grid line nearest to x = 0\\.3 m is line 0 of 0 to 16\\): a weir lies between two cells of the domain, on lines 1 to 15"
    ARGS ${we_none} flume.weirs.names=w "flume.weirs.w.start=0.3 0" "flume.weirs.w.end=0.3 8"
         ${we_z} ${we_c})
flume_add_abort_test(abort_weirs_edge_high
    EXPECT "flume\\.weirs\\.w\\.start and flume\\.weirs\\.w\\.end put weir w on the edge of the domain in y \\(the grid line nearest to y = 8 m is line 8 of 0 to 8\\)"
    ARGS ${we_none} flume.weirs.names=w "flume.weirs.w.start=0 8" "flume.weirs.w.end=16 8"
         ${we_z} ${we_c})
flume_add_abort_test(abort_weirs_midway
    EXPECT "flume\\.weirs\\.w\\.start and flume\\.weirs\\.w\\.end put weir w midway between two grid lines in x \\(x = 7\\.5 m is a cell centre; the cells are 1 m\\): give the x of a cell edge"
    ARGS ${we_none} flume.weirs.names=w "flume.weirs.w.start=7.5 0" "flume.weirs.w.end=7.5 8"
         ${we_z} ${we_c})
flume_add_abort_test(abort_weirs_no_face
    EXPECT "flume\\.weirs\\.w\\.start and flume\\.weirs\\.w\\.end hold no cell face: no cell centre lies between y = 2\\.6 m and 3\\.4 m \\(the cells are 1 m in y\\)"
    ARGS ${we_none} flume.weirs.names=w "flume.weirs.w.start=8 3.4" "flume.weirs.w.end=8 2.6"
         ${we_z} ${we_c})
flume_add_abort_test(abort_weirs_shared_face
    EXPECT "flume\\.weirs\\.v\\.start and flume\\.weirs\\.v\\.end: weir v shares a cell face with weir w \\(flume\\.weirs\\.w\\.start and \\.end\\)"
    ARGS ${we_none} ${we_s} ${we_e} ${we_z} ${we_c} "flume.weirs.names=w v"
         "flume.weirs.v.start=8.2 7" "flume.weirs.v.end=8.2 8" flume.weirs.v.crest=2
         flume.weirs.v.discharge_coefficient=1)
flume_add_abort_test(abort_weirs_beside
    EXPECT "flume\\.weirs\\.v\\.start and flume\\.weirs\\.v\\.end: weir v and weir w \\(flume\\.weirs\\.w\\.start and \\.end\\) lie on neighbouring grid lines in x, with one cell between them: a cell may have a weir on one of its two sides in x only"
    ARGS ${we_none} ${we_s} ${we_e} ${we_z} ${we_c} "flume.weirs.names=w v"
         "flume.weirs.v.start=9 2" "flume.weirs.v.end=9 6" flume.weirs.v.crest=1.5
         flume.weirs.v.discharge_coefficient=0.8)
flume_add_abort_test(abort_weirs_building_high
    EXPECT "flume\\.weirs\\.w\\.start and flume\\.weirs\\.w\\.end put weir w beside a building cell \\(flume\\.buildings\\.file\\)"
    ARGS ${we_none} ${we_s} ${we_e} flume.weirs.w.crest=5 ${we_c}
         flume.buildings.file=${we_dir}/buildings_block.asc)
flume_add_abort_test(abort_weirs_building_low
    EXPECT "flume\\.weirs\\.w\\.start and flume\\.weirs\\.w\\.end put weir w beside a building cell"
    ARGS ${we_none} flume.weirs.names=w "flume.weirs.w.start=9 0" "flume.weirs.w.end=9 8"
         flume.weirs.w.crest=5 ${we_c} flume.buildings.file=${we_dir}/buildings_block.asc)
flume_add_abort_test(abort_weirs_crest_below_bed
    EXPECT "flume\\.weirs\\.w\\.crest must be at or above the bed of the cells on the two sides of the weir, which is up to 0\\.5 m; it is 0\\.4"
    ARGS ${we_deck} ${we_step_bed} flume.init.surface_elevation=1
         flume.init.dam_surface_elevation=2 ${we_s} ${we_e} flume.weirs.w.crest=0.4 ${we_c})
flume_add_abort_test(abort_weirs_pressure_gradient
    EXPECT "flume\\.weirs\\.names cannot be used with an air pressure that varies"
    ARGS ${we_none} ${we_s} ${we_e} ${we_z} ${we_c} "flume.surge.pressure_gradient=0.01 0")
# Air-pressure grids (flume.surge.pressure_grids, #45), even a uniform one.
flume_add_abort_test(abort_weirs_pressure_grids
    EXPECT "flume\\.weirs\\.names cannot be used with an air pressure that varies [(][^)]*flume\\.surge\\.pressure_grids[)]"
    ARGS ${we_none} ${we_s} ${we_e} ${we_z} ${we_c}
         flume.surge.pressure_grids=${we_dir}/pressure_flat.txt)
# The crest table.
set(we_t flume.weirs.w.crest_file=${we_dir}/crest_close.txt)
flume_add_abort_test(abort_weirs_crest_and_file
    EXPECT "flume\\.weirs\\.w\\.crest and flume\\.weirs\\.w\\.crest_file cannot both be given"
    ARGS ${we_none} ${we_s} ${we_e} ${we_z} ${we_t} ${we_c})
flume_add_abort_test(abort_weirs_interpolation_value
    EXPECT "flume\\.weirs\\.w\\.interpolation must be step or linear; it is cubic"
    ARGS ${we_none} ${we_s} ${we_e} ${we_t} ${we_c} flume.weirs.w.interpolation=cubic)
flume_add_abort_test(abort_weirs_interpolation_count
    EXPECT "flume\\.weirs\\.w\\.interpolation"
    ARGS ${we_none} ${we_s} ${we_e} ${we_t} ${we_c} "flume.weirs.w.interpolation=step linear")
flume_add_abort_test(abort_weirs_interpolation_no_file
    EXPECT "flume\\.weirs\\.w\\.interpolation is read only with flume\\.weirs\\.w\\.crest_file"
    ARGS ${we_none} ${we_s} ${we_e} ${we_z} ${we_c} flume.weirs.w.interpolation=step)
flume_add_abort_test(abort_weirs_crest_file_missing
    EXPECT "flume\\.weirs\\.w\\.crest_file \\([^\n]*no_such_table\\.txt\\): the file cannot be opened"
    ARGS ${we_none} ${we_s} ${we_e} ${we_c} flume.weirs.w.crest_file=${we_dir}/no_such_table.txt)
flume_add_abort_test(abort_weirs_crest_file_order
    EXPECT "flume\\.weirs\\.w\\.crest_file[^\n]*crest_order\\.txt\\), line 4: the time must be above the time of the entry before \\(50 s\\); it is 50"
    ARGS ${we_none} ${we_s} ${we_e} ${we_c} flume.weirs.w.crest_file=${we_dir}/crest_order.txt)
flume_add_abort_test(abort_weirs_crest_file_below_bed
    EXPECT "flume\\.weirs\\.w\\.crest_file \\([^\n]*crest_below_bed\\.txt\\) holds a crest of 0\\.4 m at 30 s: every crest must be at or above the bed of the cells on the two sides of the weir, which is up to 0\\.5 m"
    ARGS ${we_deck} ${we_step_bed} flume.init.surface_elevation=1
         flume.init.dam_surface_elevation=2 ${we_s} ${we_e} ${we_c}
         flume.weirs.w.crest_file=${we_dir}/crest_below_bed.txt)
# Keys nothing reads.
flume_add_abort_test(abort_weirs_unlisted
    EXPECT "Unknown key\\(s\\) in the flume namespace:\n *flume\\.weirs\\.v\\.crest"
    ARGS ${we_none} ${we_s} ${we_e} ${we_z} ${we_c} flume.weirs.v.crest=2)
flume_add_abort_test(abort_weirs_unknown_key
    EXPECT "Unknown key\\(s\\) in the flume namespace:\n *flume\\.weirs\\.w\\.width"
    ARGS ${we_none} ${we_s} ${we_e} ${we_z} ${we_c} flume.weirs.w.width=2)
flume_add_abort_test(abort_weirs_no_names
    EXPECT "Unknown key\\(s\\) in the flume namespace:\n *flume\\.weirs\\.w\\.crest"
    ARGS ${we_none} ${we_z})

# A breach.
set(we_b ${we_none} ${we_s} ${we_e} ${we_z} ${we_c})
set(we_bb flume.weirs.w.breach.base=1 flume.weirs.w.breach.duration=10)
flume_add_abort_test(abort_weirs_breach_both
    EXPECT "flume\\.weirs\\.w\\.breach\\.time and flume\\.weirs\\.w\\.breach\\.trigger_head cannot both be given"
    ARGS ${we_b} ${we_bb} flume.weirs.w.breach.time=10 flume.weirs.w.breach.trigger_head=0.1)
flume_add_abort_test(abort_weirs_breach_time
    EXPECT "flume\\.weirs\\.w\\.breach\\.time must be >= 0 [(]s[)]; it is -1"
    ARGS ${we_b} ${we_bb} flume.weirs.w.breach.time=-1)
flume_add_abort_test(abort_weirs_breach_trigger_head
    EXPECT "flume\\.weirs\\.w\\.breach\\.trigger_head must be above 0 [(]m over the crest[)]; it is 0"
    ARGS ${we_b} ${we_bb} flume.weirs.w.breach.trigger_head=0)
flume_add_abort_test(abort_weirs_breach_missing_base
    EXPECT "flume\\.weirs\\.w\\.breach\\.time needs flume\\.weirs\\.w\\.breach\\.base [(]the crest at the end of the breach, m[)]"
    ARGS ${we_b} flume.weirs.w.breach.time=10 flume.weirs.w.breach.duration=10)
flume_add_abort_test(abort_weirs_breach_missing_duration
    EXPECT "flume\\.weirs\\.w\\.breach\\.trigger_head needs flume\\.weirs\\.w\\.breach\\.duration [(]the time the crest takes to fall to the base, s[)]"
    ARGS ${we_b} flume.weirs.w.breach.trigger_head=0.1 flume.weirs.w.breach.base=1)
flume_add_abort_test(abort_weirs_breach_duration
    EXPECT "flume\\.weirs\\.w\\.breach\\.duration must be above 0 [(]s[)]; it is 0"
    ARGS ${we_b} flume.weirs.w.breach.time=10 flume.weirs.w.breach.base=1
         flume.weirs.w.breach.duration=0)
flume_add_abort_test(abort_weirs_breach_base_crest
    EXPECT "flume\\.weirs\\.w\\.breach\\.base must be below flume\\.weirs\\.w\\.crest [(]1\\.5 m[)]; it is 1\\.5"
    ARGS ${we_b} flume.weirs.w.breach.time=10 flume.weirs.w.breach.base=1.5
         flume.weirs.w.breach.duration=10)
flume_add_abort_test(abort_weirs_breach_base_bed
    EXPECT "flume\\.weirs\\.w\\.breach\\.base must be at or above the bed of the cells on the two sides of the weir, which is up to 0\\.5 m; it is 0\\.25"
    ARGS ${we_deck} ${we_step_bed} flume.init.surface_elevation=1
         flume.init.dam_surface_elevation=2 ${we_s} ${we_e} ${we_z} ${we_c}
         flume.weirs.w.breach.time=10 flume.weirs.w.breach.base=0.25
         flume.weirs.w.breach.duration=10)
flume_add_abort_test(abort_weirs_breach_crest_file
    EXPECT "flume\\.weirs\\.w\\.breach\\.time cannot be used with flume\\.weirs\\.w\\.crest_file: a breach lowers a fixed crest [(]flume\\.weirs\\.w\\.crest[)]"
    ARGS ${we_none} ${we_s} ${we_e} ${we_c} flume.weirs.w.crest_file=${we_dir}/crest_open.txt
         flume.weirs.w.breach.time=10 ${we_bb})
flume_add_abort_test(abort_weirs_breach_base_alone
    EXPECT "flume\\.weirs\\.w\\.breach\\.base is read only with flume\\.weirs\\.w\\.breach\\.time or flume\\.weirs\\.w\\.breach\\.trigger_head"
    ARGS ${we_b} flume.weirs.w.breach.base=1)
flume_add_abort_test(abort_weirs_breach_duration_alone
    EXPECT "flume\\.weirs\\.w\\.breach\\.duration is read only with flume\\.weirs\\.w\\.breach\\.time or flume\\.weirs\\.w\\.breach\\.trigger_head"
    ARGS ${we_b} flume.weirs.w.breach.duration=10)
