# ---------------------------------------------------------------------------
# Bridges (flume.bridges.*; Tests/Bridges/README.md). Included from
# Tests/CMakeLists.txt, which defines the functions, after
# Tests/Restart/RestartTests.cmake, which defines flume_add_restart_test and
# rs_abort, and after Tests/Weirs/WeirsTests.cmake.
#
# Tests/Bridges/check_bridges.py checks the water of the two basins of
# inputs_basins and the bridge columns of the water balance against the
# laws of the opening and of the deck, the blend with the flux of the
# scheme, and runs without the bridge. Every run also closes its water
# balance to round-off (run_case.py).
# ---------------------------------------------------------------------------
set(br_dir ${CMAKE_CURRENT_SOURCE_DIR}/Bridges)
set(br_deck ${br_dir}/inputs_basins)
set(br_flat flume.bed.elevation=0.0)
set(br_step_bed flume.bed.file=${br_dir}/bed_step.asc)
# Bridge b: the whole grid line x = 8 m, between the two basins.
set(br_line flume.bridges.names=b "flume.bridges.b.start=8 0" "flume.bridges.b.end=8 8")
set(check_br ${Python3_EXECUTABLE} ${br_dir}/check_bridges.py basins)

# br_pair(<name> NPROCS <n> ARGS <keys of both runs>... BRIDGE <keys of the
#         bridge>... CHECK <check_bridges.py mode and options>...)
# <name>_ref runs without the bridge; <name> runs with it and checks against
# the directory of <name>_ref (the mode takes it as its first argument).
function(br_pair name)
    cmake_parse_arguments(T "" "NPROCS;MODE" "ARGS;BRIDGE;CHECK" ${ARGN})
    if(T_UNPARSED_ARGUMENTS)
        message(FATAL_ERROR "br_pair(${name}): arguments not taken: ${T_UNPARSED_ARGUMENTS}")
    endif()
    flume_add_regtest(${name}_ref NPROCS ${T_NPROCS}
        INPUTS ${br_deck}
        ARGS ${T_ARGS}
        CHECK ${Python3_EXECUTABLE} -c "pass")
    flume_add_regtest(${name} NPROCS ${T_NPROCS}
        INPUTS ${br_deck}
        ARGS ${T_ARGS} ${T_BRIDGE}
        CHECK ${check_br} ${T_MODE} ${FLUME_TEST_RUN_DIR}/${name}_ref ${T_CHECK})
    if(TEST ${name}_ref AND TEST ${name})
        set_tests_properties(${name}_ref PROPERTIES FIXTURES_SETUP ${name})
        set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED ${name})
    endif()
endfunction()

# --- One step: the laws and the blend, case by case --------------------------
# The basins start still, at the level LOW for x < 8 m and HIGH beyond, so
# the first step sees exactly these levels. At first order check_bridges.py
# evaluates the laws and the weight from them, and takes the flux of the
# scheme from the same step without the bridge: on each face the change of
# the two cells is (1 - w) times that of the run without the bridge plus w
# times that of the law, their discharges (1 - w) times those of that run,
# and every other cell is as in that run, to 1e-12. The discharge of the
# law and its weight are also pinned to numbers worked out by hand from the
# formulas of the case (g = 9.81 m/s2), with H the head and T the tail water
# over the bed of the face and D the height of the opening:
#   blend     critical flow under the deck, C_O (4/3) sqrt(2 g (2/3)),
#             C_O = 0.4, H = 2 m, D = 1.6 m: w = 0.5        1.928868407 m2/s
#   pressure  full opening, free outlet, C_O D sqrt(2 g (H - D)),
#             C_O = 0.4, H = 2 m, D = 1 m: w = 1             1.771778767
#   drowned   full opening under water at both ends,
#             C_O D sqrt(2 g (H - T)), C_O = 0.2, T = 1.6 m  0.560285641
#   deck      the full opening, C_O = 0.3, plus the deck as a free weir,
#             C_W (2/3)^(3/2) sqrt(g) (H - 1.5)^(3/2), C_W = 0.8  1.811051177
#   step      the bed at 0 m for x < 8 m and 0.5 m beyond, z_f = 0.5 m,
#             H = 1.5 m, D = 1 m, T = 0: C_O D sqrt(2 g (H - D)), C_O = 0.4
#                                                            1.252836781
#   name      bed   ZL   ZH   C_O  C_W  LOW  HIGH  case
#   blend     flat  1.6  3    0.4  1    1    2     the weight halfway
#   pressure  flat  1    3    0.4  1    0.5  2     the weight 1, full opening
#   up        flat  1    3    0.4  1    2    0.5   towards higher x
#   drowned   flat  1    3    0.2  1    1.6  2     full opening under water
#   deck      flat  1    1.5  0.3  0.8  0.5  2     the water over the deck too
#   quarter   flat  1    3    1    1    1.9  2     the limit of a stage
#   step      step  1.5  3    0.4  1    0.5  2     a bed step at the bridge
function(br_step name bed zl zh co cw low high q w limit)
    set(expect)
    if(NOT q STREQUAL "-")
        set(expect --expect-q ${q})
    endif()
    foreach(np ${ARGN})
        br_pair(bridges_step_${name}_np${np} NPROCS ${np} MODE step
            ARGS ${${bed}} flume.init.surface_elevation=${low}
                 flume.init.dam_surface_elevation=${high}
                 flume.order=1 flume.max_step=1 flume.plot_int=1 flume.log_int=1
            BRIDGE ${br_line} flume.bridges.b.low_chord=${zl} flume.bridges.b.high_chord=${zh}
                   flume.bridges.b.opening_coefficient=${co}
                   flume.bridges.b.deck_coefficient=${cw}
            CHECK --name b --low-chord ${zl} --high-chord ${zh} --opening ${co} --deck ${cw}
                  ${expect} --expect-w ${w} --expect-limit ${limit})
    endforeach()
endfunction()
br_step(blend    br_flat     1.6 3   0.4 1   1   2   1.928868407 0.5 none 1 2)
br_step(pressure br_flat     1   3   0.4 1   0.5 2   1.771778767 1   none 1 2)
br_step(up       br_flat     1   3   0.4 1   2   0.5 1.771778767 1   none 1)
br_step(drowned  br_flat     1   3   0.2 1   1.6 2   0.560285641 1   none 1 2)
br_step(deck     br_flat     1   1.5 0.3 0.8 0.5 2   1.811051177 1   none 1 2)
br_step(quarter  br_flat     1   3   1   1   1.9 2   -           1   quarter 1)
br_step(step     br_step_bed 1.5 3   0.4 1   0.5 2   1.252836781 1   none 1 2)
# The quarter case with a second bridge v along y = 4 m from x = 8 m, its
# low chord at 10 m, above both levels: v keeps the flux of the scheme, but
# the cells (8, 3) and (8, 4), on the high side of b, then have two bridge
# faces, so the limit of a stage on their faces of b is half that of the
# other rows.
br_pair(bridges_step_quarter_corner_np2 NPROCS 2 MODE step
    ARGS ${br_flat} flume.init.surface_elevation=1.9 flume.init.dam_surface_elevation=2
         flume.order=1 flume.max_step=1 flume.plot_int=1 flume.log_int=1
    BRIDGE "flume.bridges.names=b v" "flume.bridges.b.start=8 0" "flume.bridges.b.end=8 8"
           flume.bridges.b.low_chord=1 flume.bridges.b.high_chord=3
           flume.bridges.b.opening_coefficient=1 flume.bridges.b.deck_coefficient=1
           "flume.bridges.v.start=8 4" "flume.bridges.v.end=16 4" flume.bridges.v.low_chord=10
           flume.bridges.v.high_chord=10 flume.bridges.v.opening_coefficient=1
           flume.bridges.v.deck_coefficient=1
    CHECK --name b --low-chord 1 --high-chord 3 --opening 1 --deck 1 --expect-limit quarter
          --two-faces 3 4)
# The cases blend and deck with the basins and the bridge across y: the
# domain is 8 x 16 cells, the dam and the bridge on y = 8 m. The checks read
# the plotfiles with x and y swapped (--across y), so they are those of the
# cases across x, and the law, its weight and the correction of the
# bed-slope term act across y.
set(br_y flume.n_cell=8\ 16 flume.prob_hi=8\ 16 flume.init.dam_direction=y
         flume.gauges.high.location=1.5\ 13.5 flume.gauges.low.location=6.5\ 2.5)
foreach(case "blend;1.6;3;0.4;1;1.928868407;0.5" "deck;1;1.5;0.3;0.8;1.811051177;1")
    list(GET case 0 name)
    list(GET case 1 zl)
    list(GET case 2 zh)
    list(GET case 3 co)
    list(GET case 4 cw)
    list(GET case 5 q)
    list(GET case 6 w)
    if(name STREQUAL "blend")
        set(low 1)
    else()
        set(low 0.5)
    endif()
    br_pair(bridges_step_${name}_y_np2 NPROCS 2 MODE step
        ARGS ${br_flat} ${br_y} flume.init.surface_elevation=${low}
             flume.init.dam_surface_elevation=2
             flume.order=1 flume.max_step=1 flume.plot_int=1 flume.log_int=1
        BRIDGE flume.bridges.names=b "flume.bridges.b.start=0 8" "flume.bridges.b.end=8 8"
               flume.bridges.b.low_chord=${zl} flume.bridges.b.high_chord=${zh}
               flume.bridges.b.opening_coefficient=${co} flume.bridges.b.deck_coefficient=${cw}
        CHECK --across y --name b --low-chord ${zl} --high-chord ${zh} --opening ${co}
              --deck ${cw} --expect-q ${q} --expect-w ${w} --expect-limit none)
endforeach()
# The case blend with water that moves: 0.3 m/s across and 0.2 m/s along
# the bridge in the low basin, -0.4 and 0.25 m/s in the high one. The water
# flows from the high basin, so the law carries its velocity. With --moving
# check_bridges.py takes the flux of the scheme on the line from the step
# without the bridge in a row away from the walls (first order, flat bed,
# each basin uniform) and predicts every component of the cells of the
# line from it and the law, with the velocity of the cell the water leaves
# and the pressure of the depth of each cell.
foreach(across x y)
    if(across STREQUAL "x")
        set(geom)
        set(line ${br_line})
        set(vel "flume.init.velocity=0.3 0.2" "flume.init.dam_velocity=-0.4 0.25")
    else()
        set(geom ${br_y})
        set(line flume.bridges.names=b "flume.bridges.b.start=0 8" "flume.bridges.b.end=8 8")
        set(vel "flume.init.velocity=0.2 0.3" "flume.init.dam_velocity=0.25 -0.4")
    endif()
    br_pair(bridges_step_moving_${across}_np2 NPROCS 2 MODE step
        ARGS ${br_flat} ${geom} flume.init.surface_elevation=1
             flume.init.dam_surface_elevation=2 ${vel}
             flume.order=1 flume.max_step=1 flume.plot_int=1 flume.log_int=1
        BRIDGE ${line} flume.bridges.b.low_chord=1.6 flume.bridges.b.high_chord=3
               flume.bridges.b.opening_coefficient=0.4 flume.bridges.b.deck_coefficient=1
        CHECK --across ${across} --moving 0.3 0.2 -0.4 0.25 --name b --low-chord 1.6 --high-chord 3
              --opening 0.4 --deck 1 --expect-q 1.928868407 --expect-w 0.5
              --expect-limit none)
endforeach()

# --- Below the low chord the bridge changes nothing --------------------------
# One step with the low chord at the higher level (2 m): the weight is 0
# and the files are those of the run without the bridge, byte for byte.
br_pair(bridges_touch_np2 NPROCS 2 MODE same
    ARGS ${br_flat} flume.init.surface_elevation=1 flume.init.dam_surface_elevation=2
         flume.order=1 flume.max_step=1 flume.plot_int=1 flume.log_int=1
    BRIDGE ${br_line} flume.bridges.b.low_chord=2 flume.bridges.b.high_chord=3
           flume.bridges.b.opening_coefficient=0.6 flume.bridges.b.deck_coefficient=1)
# The dam break between the basins at second order for 20 s with the low
# chord at 10 m, on 3 ranks (8 boxes: 3, 3 and 2): every plotfile is that of
# the run without the bridge, byte for byte.
br_pair(bridges_high_deck_np3 NPROCS 3 MODE same
    ARGS ${br_flat} flume.init.surface_elevation=1 flume.init.dam_surface_elevation=2
         flume.stop_time=20 flume.plot_int=20
    BRIDGE ${br_line} flume.bridges.b.low_chord=10 flume.bridges.b.high_chord=11
           flume.bridges.b.opening_coefficient=0.6 flume.bridges.b.deck_coefficient=1)

# --- Water at rest stays at rest ----------------------------------------------
# The bed step, the water at 3 m on both sides, above the deck (low chord
# 1.5 m, high chord 2.5 m): the weight is 1 and the two surfaces are level,
# so the law moves nothing and the pressure of each side acts on it alone.
# 200 steps at both orders, on 1 and 3 ranks.
foreach(order 1 2)
    foreach(np 1 3)
        flume_add_regtest(bridges_rest_order${order}_np${np} NPROCS ${np}
            INPUTS ${br_deck}
            ARGS ${br_step_bed} ${br_line} flume.bridges.b.low_chord=1.5
                 flume.bridges.b.high_chord=2.5 flume.bridges.b.opening_coefficient=0.6
                 flume.bridges.b.deck_coefficient=1
                 flume.init.surface_elevation=3 flume.init.dam_surface_elevation=3
                 flume.order=${order} flume.max_step=200 flume.plot_int=50
            CHECK ${check_br} rest)
    endforeach()
endforeach()
# The same with the water at 1.75 m, 1.25 m over the bed of the face (0.5 m)
# under a low chord at 1.5 m: the weight is 0.5, so the flux is half that of
# the scheme and half that of the law, and the bed-slope term of the low
# side is corrected by half the difference.
foreach(order 1 2)
    flume_add_regtest(bridges_rest_blend_order${order}_np3 NPROCS 3
        INPUTS ${br_deck}
        ARGS ${br_step_bed} ${br_line} flume.bridges.b.low_chord=1.5
             flume.bridges.b.high_chord=2.5 flume.bridges.b.opening_coefficient=0.6
             flume.bridges.b.deck_coefficient=1
             flume.init.surface_elevation=1.75 flume.init.dam_surface_elevation=1.75
             flume.order=${order} flume.max_step=200 flume.plot_int=50
        CHECK ${check_br} rest)
endforeach()

# --- The two basins come level -------------------------------------------------
# Bridge b on the whole line, low chord 1.2 m, high chord 1.8 m, between
# water at 2 m and at 1 m, with a Manning coefficient of 0.03 s/m^(1/3) so the
# water comes to rest: at 2000 s each basin holds 96 m3, and 32 m3 have
# crossed the bridge towards higher x. On 2 ranks, and on 3 (8 boxes: 3, 3
# and 2). Checkpoint at step 500 for the restart tests.
set(br_level ${br_flat} ${br_line} flume.bridges.b.low_chord=1.2 flume.bridges.b.high_chord=1.8
             flume.bridges.b.opening_coefficient=0.6 flume.bridges.b.deck_coefficient=1
             flume.init.surface_elevation=2 flume.init.dam_surface_elevation=1
             flume.friction.manning=0.03 flume.stop_time=2000 flume.plot_int=500
             flume.check_int=500 flume.plot_file=plt)
foreach(np 2 3)
    flume_add_regtest(bridges_level_np${np} NPROCS ${np}
        INPUTS ${br_deck}
        ARGS ${br_level}
        OUTPUT "FLUME: bridge b: 8 face\\(s\\) at x = 8 m, y from 0 to 8 m, low chord 1\\.2 m, high chord 1\\.8 m, opening coefficient 0\\.6, deck coefficient 1\n(.*\n)*FLUME: sources: bridge_b_lo, bridge_b_hi, manning_friction\n"
        CHECK ${Python3_EXECUTABLE} ${br_dir}/check_bridges.py plt volumes --lo 96 --hi 96
              --column b=32)
    if(TEST bridges_level_np${np})
        set_tests_properties(bridges_level_np${np} PROPERTIES FIXTURES_SETUP bridges_level_np${np})
    endif()
endforeach()
# A weir w (flume.weirs.*, #46) and a bridge on one grid line, end to end:
# the weir from y = 0 to 4 m with its crest at 1.2 m, the bridge beyond.
# Each carries water, and the two together carry the 32 m3 that cross the
# line, each counted once.
flume_add_regtest(bridges_weir_level_np2 NPROCS 2
    INPUTS ${br_deck}
    ARGS ${br_flat} flume.bridges.names=b "flume.bridges.b.start=8 4" "flume.bridges.b.end=8 8"
         flume.bridges.b.low_chord=1.2 flume.bridges.b.high_chord=1.8
         flume.bridges.b.opening_coefficient=0.6 flume.bridges.b.deck_coefficient=1
         flume.weirs.names=w "flume.weirs.w.start=8 0" "flume.weirs.w.end=8 4"
         flume.weirs.w.crest=1.2 flume.weirs.w.discharge_coefficient=0.8
         flume.init.surface_elevation=2 flume.init.dam_surface_elevation=1
         flume.friction.manning=0.03 flume.stop_time=2000 flume.plot_int=500
    CHECK ${check_br} volumes --lo 96 --hi 96 --sum 32 weir_w_hi bridge_b_hi)

# --- Restart -----------------------------------------------------------------
# A restart from the checkpoint at step 500, while the bridge flows, gives
# every plotfile to the last bit and, on the same ranks, the log byte for
# byte; on 3 ranks the log agrees to 1e-14 of each column.
flume_add_restart_test(bridges_restart_np2 REFERENCE bridges_level_np2
    INPUTS ${br_deck}
    FIRST_NPROCS 2 RESTART_NPROCS 2
    FIRST_ARGS ${br_level} flume.max_step=700
    RESTART_ARGS ${br_level} flume.restart=chk00500
    CHECK_ARGS --gauges 2 --rewound)
flume_add_restart_test(bridges_restart_np2_np3 REFERENCE bridges_level_np2
    INPUTS ${br_deck}
    FIRST_NPROCS 2 RESTART_NPROCS 3
    FIRST_ARGS ${br_level} flume.max_step=700
    RESTART_ARGS ${br_level} flume.restart=chk00500
    CHECK_ARGS --gauges 2 --rewound --balance-rtol 1e-14)
set(br_chk flume.restart=${FLUME_TEST_RUN_DIR}/bridges_level_np2/chk00500)
rs_abort(abort_bridges_restart_moved bridges_level_np2
    EXPECT "bridge b is on grid line 8 in x, cells 0 to 6 in y and was on grid line 8 in x, cells 0 to 7 in y when the checkpoint was written [(]flume\\.bridges\\.b\\.start and \\.end[)]"
    ARGS ${br_deck} ${br_level} ${br_chk} "flume.bridges.b.end=8 7")
rs_abort(abort_bridges_restart_none bridges_level_np2
    EXPECT "its sources [(]bridge_b_lo bridge_b_hi manning_friction[)] differ from those of the inputs [(]manning_friction[)]"
    ARGS ${br_deck} ${br_flat} flume.init.surface_elevation=2 flume.init.dam_surface_elevation=1
         flume.friction.manning=0.03 ${br_chk})

# --- Inputs that abort -------------------------------------------------------
set(br_none ${br_deck} ${br_flat} flume.init.surface_elevation=1
            flume.init.dam_surface_elevation=2)
set(br_s flume.bridges.names=b "flume.bridges.b.start=8 0")
set(br_e "flume.bridges.b.end=8 8")
set(br_zl flume.bridges.b.low_chord=1.5)
set(br_zh flume.bridges.b.high_chord=2.5)
set(br_co flume.bridges.b.opening_coefficient=0.6)
set(br_cw flume.bridges.b.deck_coefficient=1)
set(br_all ${br_s} ${br_e} ${br_zl} ${br_zh} ${br_co} ${br_cw})
flume_add_abort_test(abort_bridges_name
    EXPECT "flume\\.bridges\\.names: a name may hold only letters, digits and _; it is \"b-1\""
    ARGS ${br_none} flume.bridges.names=b-1)
flume_add_abort_test(abort_bridges_name_twice
    EXPECT "flume\\.bridges\\.names lists b twice"
    ARGS ${br_none} ${br_all} "flume.bridges.names=b b")
flume_add_abort_test(abort_bridges_name_lo
    EXPECT "flume\\.bridges\\.names: a name must not end in _lo or _hi [^\n]*; it is \"b_lo\""
    ARGS ${br_none} flume.bridges.names=b_lo)
flume_add_abort_test(abort_bridges_name_hi
    EXPECT "flume\\.bridges\\.names: a name must not end in _lo or _hi [^\n]*; it is \"b_hi\""
    ARGS ${br_none} flume.bridges.names=b_hi)
flume_add_abort_test(abort_bridges_missing_start
    EXPECT "flume\\.bridges\\.names lists b, which needs flume\\.bridges\\.b\\.start \\(x y of one end of the bridge, m\\)"
    ARGS ${br_none} flume.bridges.names=b ${br_e} ${br_zl} ${br_zh} ${br_co} ${br_cw})
flume_add_abort_test(abort_bridges_missing_end
    EXPECT "flume\\.bridges\\.names lists b, which needs flume\\.bridges\\.b\\.end \\(x y of the other end of the bridge, m\\)"
    ARGS ${br_none} ${br_s} ${br_zl} ${br_zh} ${br_co} ${br_cw})
flume_add_abort_test(abort_bridges_missing_low_chord
    EXPECT "flume\\.bridges\\.names lists b, which needs flume\\.bridges\\.b\\.low_chord \\(the elevation of the underside of the deck, m\\)"
    ARGS ${br_none} ${br_s} ${br_e} ${br_zh} ${br_co} ${br_cw})
flume_add_abort_test(abort_bridges_missing_high_chord
    EXPECT "flume\\.bridges\\.names lists b, which needs flume\\.bridges\\.b\\.high_chord \\(the elevation of the top of the deck, m\\)"
    ARGS ${br_none} ${br_s} ${br_e} ${br_zl} ${br_co} ${br_cw})
flume_add_abort_test(abort_bridges_missing_opening
    EXPECT "flume\\.bridges\\.names lists b, which needs flume\\.bridges\\.b\\.opening_coefficient \\(above 0, at most 1\\)"
    ARGS ${br_none} ${br_s} ${br_e} ${br_zl} ${br_zh} ${br_cw})
flume_add_abort_test(abort_bridges_missing_deck
    EXPECT "flume\\.bridges\\.names lists b, which needs flume\\.bridges\\.b\\.deck_coefficient \\(above 0, at most 1\\.5\\)"
    ARGS ${br_none} ${br_s} ${br_e} ${br_zl} ${br_zh} ${br_co})
flume_add_abort_test(abort_bridges_start_not_finite
    EXPECT "flume\\.bridges\\.b\\.start"
    ARGS ${br_none} ${br_all} "flume.bridges.b.start=nan 0")
flume_add_abort_test(abort_bridges_end_outside
    EXPECT "flume\\.bridges\\.b\\.end must be inside the domain: from 0 to 16 in x \\(flume\\.prob_lo and flume\\.prob_hi\\); it is 17"
    ARGS ${br_none} ${br_all} "flume.bridges.b.end=17 0")
flume_add_abort_test(abort_bridges_start_outside
    EXPECT "flume\\.bridges\\.b\\.start must be inside the domain: from 0 to 8 in y \\(flume\\.prob_lo and flume\\.prob_hi\\); it is -1"
    ARGS ${br_none} ${br_all} "flume.bridges.b.start=8 -1")
flume_add_abort_test(abort_bridges_same_point
    EXPECT "flume\\.bridges\\.b\\.start and flume\\.bridges\\.b\\.end are the same point, \\(8, 0\\): a bridge has a length"
    ARGS ${br_none} ${br_all} "flume.bridges.b.end=8 0")
flume_add_abort_test(abort_bridges_oblique
    EXPECT "flume\\.bridges\\.b\\.start and flume\\.bridges\\.b\\.end must share x or y: [^\n]*; they are \\(8, 0\\) and \\(9, 8\\)"
    ARGS ${br_none} ${br_all} "flume.bridges.b.end=9 8")
flume_add_abort_test(abort_bridges_low_chord_not_finite
    EXPECT "flume\\.bridges\\.b\\.low_chord"
    ARGS ${br_none} ${br_all} flume.bridges.b.low_chord=nan)
flume_add_abort_test(abort_bridges_high_below_low
    EXPECT "flume\\.bridges\\.b\\.high_chord must be at or above flume\\.bridges\\.b\\.low_chord, 1\\.5; it is 1\\.25"
    ARGS ${br_none} ${br_all} flume.bridges.b.high_chord=1.25)
flume_add_abort_test(abort_bridges_high_chord_not_finite
    EXPECT "flume\\.bridges\\.b\\.high_chord"
    ARGS ${br_none} ${br_all} flume.bridges.b.high_chord=inf)
flume_add_abort_test(abort_bridges_opening_zero
    EXPECT "flume\\.bridges\\.b\\.opening_coefficient must be above 0 and at most 1; it is 0"
    ARGS ${br_none} ${br_all} flume.bridges.b.opening_coefficient=0)
flume_add_abort_test(abort_bridges_opening_above
    EXPECT "flume\\.bridges\\.b\\.opening_coefficient must be above 0 and at most 1; it is 1\\.1"
    ARGS ${br_none} ${br_all} flume.bridges.b.opening_coefficient=1.1)
flume_add_abort_test(abort_bridges_deck_zero
    EXPECT "flume\\.bridges\\.b\\.deck_coefficient must be above 0 and at most 1\\.5; it is 0"
    ARGS ${br_none} ${br_all} flume.bridges.b.deck_coefficient=0)
flume_add_abort_test(abort_bridges_deck_above
    EXPECT "flume\\.bridges\\.b\\.deck_coefficient must be above 0 and at most 1\\.5; it is 1\\.6"
    ARGS ${br_none} ${br_all} flume.bridges.b.deck_coefficient=1.6)
# The place of the bridge on the grid (place_face_line, shared with the weirs).
flume_add_abort_test(abort_bridges_edge
    EXPECT "flume\\.bridges\\.b\\.start and flume\\.bridges\\.b\\.end put bridge b on the edge of the domain in x \\(the grid line nearest to x = 0\\.3 m is line 0 of 0 to 16\\): a bridge lies between two cells of the domain, on lines 1 to 15"
    ARGS ${br_none} ${br_all} "flume.bridges.b.start=0.3 0" "flume.bridges.b.end=0.3 8")
flume_add_abort_test(abort_bridges_midway
    EXPECT "flume\\.bridges\\.b\\.start and flume\\.bridges\\.b\\.end put bridge b midway between two grid lines in x \\(x = 7\\.5 m is a cell centre; the cells are 1 m\\): give the x of a cell edge"
    ARGS ${br_none} ${br_all} "flume.bridges.b.start=7.5 0" "flume.bridges.b.end=7.5 8")
flume_add_abort_test(abort_bridges_no_face
    EXPECT "flume\\.bridges\\.b\\.start and flume\\.bridges\\.b\\.end hold no cell face: no cell centre lies between y = 2\\.6 m and 3\\.4 m \\(the cells are 1 m in y\\)"
    ARGS ${br_none} ${br_all} "flume.bridges.b.start=8 3.4" "flume.bridges.b.end=8 2.6")
set(br_v flume.bridges.v.low_chord=1.5 flume.bridges.v.high_chord=2.5
         flume.bridges.v.opening_coefficient=0.6 flume.bridges.v.deck_coefficient=1)
flume_add_abort_test(abort_bridges_shared_face
    EXPECT "flume\\.bridges\\.v\\.start and flume\\.bridges\\.v\\.end: bridge v shares a cell face with bridge b \\(flume\\.bridges\\.b\\.start and \\.end\\)"
    ARGS ${br_none} ${br_all} "flume.bridges.names=b v" "flume.bridges.v.start=8.2 7"
         "flume.bridges.v.end=8.2 8" ${br_v})
flume_add_abort_test(abort_bridges_beside
    EXPECT "flume\\.bridges\\.v\\.start and flume\\.bridges\\.v\\.end: bridge v and bridge b \\(flume\\.bridges\\.b\\.start and \\.end\\) lie on neighbouring grid lines in x, with one cell between them: a cell may have a bridge on one of its two sides in x only"
    ARGS ${br_none} ${br_all} "flume.bridges.names=b v" "flume.bridges.v.start=9 2"
         "flume.bridges.v.end=9 6" ${br_v})
# A bridge and a weir (flume.weirs.*, #46).
set(br_w flume.weirs.names=w flume.weirs.w.crest=1.5 flume.weirs.w.discharge_coefficient=0.8)
flume_add_abort_test(abort_bridges_weir_face
    EXPECT "flume\\.bridges\\.b\\.start and flume\\.bridges\\.b\\.end: bridge b and weir w \\(flume\\.weirs\\.w\\.start and \\.end\\) share a cell face"
    ARGS ${br_none} ${br_all} ${br_w} "flume.weirs.w.start=8 7" "flume.weirs.w.end=8 8")
flume_add_abort_test(abort_bridges_weir_cross
    EXPECT "flume\\.bridges\\.b\\.start and flume\\.bridges\\.b\\.end: bridge b and weir w \\(flume\\.weirs\\.w\\.start and \\.end\\) are beside a same cell: a cell may be beside a weir or a bridge, not both, unless the two lie end to end on one grid line"
    ARGS ${br_none} ${br_all} ${br_w} "flume.weirs.w.start=8 4" "flume.weirs.w.end=16 4")
flume_add_abort_test(abort_bridges_weir_beside
    EXPECT "flume\\.bridges\\.b\\.start and flume\\.bridges\\.b\\.end: bridge b and weir w \\(flume\\.weirs\\.w\\.start and \\.end\\) are beside a same cell"
    ARGS ${br_none} ${br_all} ${br_w} "flume.weirs.w.start=9 0" "flume.weirs.w.end=9 2")
flume_add_abort_test(abort_bridges_building
    EXPECT "flume\\.bridges\\.b\\.start and flume\\.bridges\\.b\\.end put bridge b beside a building cell \\(flume\\.buildings\\.file\\)"
    ARGS ${br_none} ${br_all} flume.buildings.file=${br_dir}/buildings_block.asc)
flume_add_abort_test(abort_bridges_low_chord_at_bed
    EXPECT "flume\\.bridges\\.b\\.low_chord must be above the bed of the cells on the two sides of the bridge, which is up to 0\\.5 m; it is 0\\.5"
    ARGS ${br_deck} ${br_step_bed} flume.init.surface_elevation=1
         flume.init.dam_surface_elevation=2 ${br_all} flume.bridges.b.low_chord=0.5)
flume_add_abort_test(abort_bridges_pressure_gradient
    EXPECT "flume\\.bridges\\.names cannot be used with an air pressure that varies [(]flume\\.surge\\.pressure_gradient"
    ARGS ${br_none} ${br_all} "flume.surge.pressure_gradient=0.01 0")
# A surge table (flume.surge.file, #43) that holds a pressure gradient.
flume_add_abort_test(abort_bridges_surge_file
    EXPECT "flume\\.bridges\\.names cannot be used with an air pressure that varies [(][^)]*the table of flume\\.surge\\.file"
    ARGS ${br_none} ${br_all} flume.surge.file=${CMAKE_CURRENT_SOURCE_DIR}/Surge/storm.txt
         flume.surge.drag_coefficient=0.0012)
# Air-pressure grids (flume.surge.pressure_grids, #45), even a uniform one.
flume_add_abort_test(abort_bridges_pressure_grids
    EXPECT "flume\\.bridges\\.names cannot be used with an air pressure that varies [(][^)]*flume\\.surge\\.pressure_grids[)]"
    ARGS ${br_none} ${br_all} flume.surge.pressure_grids=${br_dir}/pressure_flat.txt)
# Keys nothing reads.
flume_add_abort_test(abort_bridges_unlisted
    EXPECT "Unknown key\\(s\\) in the flume namespace:\n *flume\\.bridges\\.v\\.low_chord"
    ARGS ${br_none} ${br_all} flume.bridges.v.low_chord=2)
flume_add_abort_test(abort_bridges_unknown_key
    EXPECT "Unknown key\\(s\\) in the flume namespace:\n *flume\\.bridges\\.b\\.width"
    ARGS ${br_none} ${br_all} flume.bridges.b.width=2)
flume_add_abort_test(abort_bridges_no_names
    EXPECT "Unknown key\\(s\\) in the flume namespace:\n *flume\\.bridges\\.b\\.low_chord"
    ARGS ${br_none} ${br_zl})
