# ---------------------------------------------------------------------------
# Prescribed water levels on boundary segments (flume.bc.<name>.type = stage;
# Tests/Stage/README.md). Included from Tests/CMakeLists.txt, which defines
# the functions and ${ok}, after Tests/Restart/RestartTests.cmake, which
# defines flume_add_restart_test.
#
# Tests/Stage/check_stage.py compares the last plotfile, the gauge files and
# the column out_<name> of the water balance with a closed form.
# ---------------------------------------------------------------------------
set(st_dir ${CMAKE_CURRENT_SOURCE_DIR}/Stage)
set(check_st ${Python3_EXECUTABLE} ${st_dir}/check_stage.py)

# --- Water at rest under the level --------------------------------------------
# Tests/Stage/inputs_rest: the surface at 0.3 m over a rough sloping bed and
# three stage segments at 0.3 m, beside wet cells, beside cells whose bed is
# above the level, and on a side that is dry. 200 steps on 3 ranks and 8
# boxes, both orders: 1048 of the 1500 cells stay dry, the depth stays within
# 5.6e-17 m, the discharge within 9.1e-16 m2/s, and each segment passes at
# most 1.7e-13 m3 (round-off of a stored 274 m3).
foreach(o 1 2)
    flume_add_regtest(stage_rest_order${o} NPROCS 3
        INPUTS ${st_dir}/inputs_rest
        ARGS flume.order=${o}
        OUTPUT "FLUME: stage south: level 0.3 m on ylo"
        CHECK ${check_st} rest --segment sea south hill --level 0.3 --mode rest)
endforeach()

# --- A basin that fills to the level, and one that drains to it ---------------
# Tests/Stage/inputs_fill: dry at the start, a stage segment at 0.3 m on part
# of side xlo. At 3000 s the depth of every cell is max(0.3 m - bed, 0)
# within 7.0e-8 m and the stored volume is the closed form 144.3734 m3 within
# 3e-8 of it (second order; first order 8.5e-9 m and 1e-9). The same basin
# with a flat smooth bed and water 0.5 m deep drains to 0.3 m: 320 m3 leave,
# within 7e-5 (second order) of the 480 m3 that stay.
#
# Column out_sea adds up some 10500 steps, and with them the rounding each
# step leaves in the depths. In single precision it is off its closed form
# by 237 epsilons of the volume (fill, order 1), 12 (fill, order 2) and 58
# (drain, order 1). In double precision it equals the change of the stored
# volume to 1e-13, so its error there is that of the stored volume (1.2e-9
# fill order 1 up to 4.7e-5 drain order 2, within --rtol). Single less
# double is 237, 12 and 64 epsilons; --rtol-out-eps allows four times or
# more: 1024, 64 and 256 epsilons (2.3e-13 or less in double precision).
# The rounding grows with the steps: a longer run needs more.
foreach(o 1 2)
    set(st_fill_out_eps 64)
    if(o EQUAL 1)
        set(st_fill_out_eps 1024)
    endif()
    flume_add_regtest(stage_fill_order${o} NPROCS 3
        INPUTS ${st_dir}/inputs_fill
        ARGS flume.order=${o}
        OUTPUT "boundary segment sea: stage on xlo, cells 2 to 5 in y"
        CHECK ${check_st} fill --segment sea --level 0.3 --mode fill --rtol 1e-6
              --rtol-out-eps ${st_fill_out_eps})
    # The surface is within 5.6e-7 m of the level at order 1.
    set(st_drain_rtol 3e-4)
    set(st_drain_out_eps 0)
    if(o EQUAL 1)
        set(st_drain_rtol 6e-6)
        set(st_drain_out_eps 256)
    endif()
    flume_add_regtest(stage_drain_order${o} NPROCS 2
        INPUTS ${st_dir}/inputs_fill
        ARGS flume.order=${o} flume.bed.slope=0\ 0 flume.bed.noise=0
             flume.init.surface_elevation=0.5
        CHECK ${check_st} fill --segment sea --level 0.3 --mode fill --rtol ${st_drain_rtol}
              --rtol-out-eps ${st_drain_out_eps})
    if(TEST stage_fill_order${o})
        set_tests_properties(stage_fill_order${o} stage_drain_order${o} PROPERTIES TIMEOUT 300)
    endif()
endforeach()

# --- A bed that rises toward the stage ----------------------------------------
# Tests/Stage/inputs_rise: the level is 4 cm above the bed of the boundary
# cell and level with the continued bed of the second ghost layer, which is
# then dry. The ghost cells keep the discharge of the side only where they
# are deeper than the boundary cell and its velocity where they are
# shallower, so the basin comes to rest at 11.03 m: every depth within 3e-13
# m and the stored volume (53 m3) within 5e-14 of it, at both orders. With
# the discharge kept over the thin ghost layer the boundary cell swings
# between inflow and outflow and is 8 mm high at 3000 s. In single
# precision the depths are within 6e-6 m and the stored volume within 1e-5
# of it, but column out_out, summed over 3000 s of steps, is off by up to
# 4.5e-4 of the volume (order 1), hence 1e-3.
set(st_rise_rtol 1e-9)
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(st_rise_rtol 1e-3)
endif()
foreach(o 1 2)
    flume_add_regtest(stage_rising_bed_order${o} NPROCS 2
        INPUTS ${st_dir}/inputs_rise
        ARGS flume.order=${o}
        CHECK ${check_st} rise --segment out --level 11.03 --mode fill --rtol ${st_rise_rtol})
endforeach()

# --- A level held from the start beside still water ---------------------------
# Tests/Stage/inputs_riemann: water 1 m deep at rest, a flat bed, no friction,
# 200 cells of 1 m, to 20 s. The closed forms are in check_stage.py
# (--mode riemann). Largest error of the depth and of the discharge over the
# cells compared, and error of the volume through the side, first order in
# brackets:
#
#   level   solution                  depth          discharge      volume
#   -1 m    below the bed: the face   0.24 % (1.4)   0.42 % (2.1)   0.26 % (0.42)
#           at the critical depth
#   0.2 m   below the critical depth  the numbers of -1 m
#   0.7 m   rarefaction, to 20 m      0.011 % (0.13) 0.054 % (0.51) 0.17 % (0.54)
#   1.5 m   bore                      0.014 % (0.06) 0.065 % (0.28) 0.51 % (1.0)
#   0.5 m   on a dry bed (H0 = 0)     0.55 % (2.3)   1.1 % (2.7)    1e-15
#
# The volume of the bore is high by the first steps, in which the cell
# beside the side passes the level; the error falls with the cell size
# (Docs/sphinx_doc/theory/Boundaries.rst). On the dry bed the water enters
# at the critical speed of the level, which the solver takes whole from the
# ghost cell: the volume is h_g c_g W T to round-off. The dry-bed run starts
# with no wave speed inside: the state outside the segment sets its step.
set(st_riemann ${st_dir}/inputs_riemann)
function(stage_riemann name nprocs level h0 range rtol rtol_out)
    flume_add_regtest(${name} NPROCS ${nprocs}
        INPUTS ${st_riemann}
        ARGS flume.bc.sea.level=${level} ${ARGN}
        CHECK ${check_st} riemann --segment sea --level ${level} --mode riemann --h0 ${h0}
              --range 0 ${range} --rtol ${rtol} --rtol-out ${rtol_out})
endfunction()
stage_riemann(stage_overfall_order1       1 -1.0 1 40 0.03   0.007  flume.order=1)
stage_riemann(stage_overfall_order2       1 -1.0 1 40 0.007  0.004  flume.order=2)
stage_riemann(stage_below_critical_order2 1  0.2 1 40 0.007  0.004  flume.order=2)
stage_riemann(stage_rarefaction_order1    1  0.7 1 20 0.008  0.008  flume.order=1)
stage_riemann(stage_rarefaction_order2    1  0.7 1 20 0.001  0.003  flume.order=2)
stage_riemann(stage_bore_order1           1  1.5 1 40 0.005  0.015  flume.order=1)
stage_riemann(stage_bore_order2           1  1.5 1 40 0.001  0.008  flume.order=2)
# The volume through the side of the dry-bed run is exact to round-off: 1e-12
# in double precision, 1e-6 in single (5.8e-8 there).
set(st_exact 1e-12)
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(st_exact 1e-6)
endif()
stage_riemann(stage_dry_bed_order1        1  0.5 0 100 0.04  ${st_exact}  flume.order=1
              flume.init.surface_elevation=0)
stage_riemann(stage_dry_bed_order2        1  0.5 0 100 0.016 ${st_exact}  flume.order=2
              flume.init.surface_elevation=0)

# The other three sides, on 3 ranks and 5 boxes of 40 cells: the rarefaction
# and the bore give the numbers of side xlo.
foreach(side xhi ylo yhi)
    set(grid "")
    if(side MATCHES "^y")
        set(grid flume.n_cell=2\ 200 flume.prob_hi=2\ 200 flume.periodic=1\ 0)
    endif()
    flume_add_regtest(stage_rarefaction_${side} NPROCS 3
        INPUTS ${st_riemann}
        ARGS flume.bc.sea.level=0.7 flume.bc.sea.side=${side} flume.max_grid_size=40 ${grid}
        CHECK ${check_st} riemann --segment sea --level 0.7 --mode riemann --h0 1
              --side ${side} --range 0 20 --rtol 0.001 --rtol-out 0.003)
    flume_add_regtest(stage_bore_${side} NPROCS 3
        INPUTS ${st_riemann}
        ARGS flume.bc.sea.level=1.5 flume.bc.sea.side=${side} flume.max_grid_size=40 ${grid}
        CHECK ${check_st} riemann --segment sea --level 1.5 --mode riemann --h0 1
              --side ${side} --range 0 40 --rtol 0.001 --rtol-out 0.008)
endforeach()

# Water that leaves faster than the waves (6 m/s in 1 m of water, Froude
# number 1.9), fed from the far end through a zero-gradient segment. A level
# of 1.5 m, or one below the bed, cannot act on it: the flow stays uniform to
# round-off. A level of 2.5 m stops it: a jump runs up the channel at
# 0.551 m/s with the level's depth behind it.
set(st_fast flume.bc.segments=sea\ up flume.bc.up.side=xhi flume.bc.up.type=zero_gradient
            flume.init.velocity=-6\ 0)
foreach(o 1 2)
    foreach(case "low|-1.0" "high|1.5" "below_conjugate|2.0")
        string(REPLACE "|" ";" pair "${case}")
        list(GET pair 0 tag)
        list(GET pair 1 level)
        flume_add_regtest(stage_fast_outflow_${tag}_order${o} NPROCS 2
            INPUTS ${st_riemann}
            ARGS flume.bc.sea.level=${level} flume.order=${o} ${st_fast}
            CHECK ${check_st} riemann --segment sea --level ${level} --mode riemann --h0 1 --u0 6
                  --range 0 200 --rtol ${st_exact} --rtol-out ${st_exact})
    endforeach()
endforeach()
flume_add_regtest(stage_jump_order1 NPROCS 2
    INPUTS ${st_riemann}
    ARGS flume.bc.sea.level=2.5 flume.order=1 ${st_fast}
    CHECK ${check_st} riemann --segment sea --level 2.5 --mode riemann --h0 1 --u0 6
          --range 0 8 --rtol 0.007 --rtol-out 0.015)
flume_add_regtest(stage_jump_order2 NPROCS 2
    INPUTS ${st_riemann}
    ARGS flume.bc.sea.level=2.5 flume.order=2 ${st_fast}
    CHECK ${check_st} riemann --segment sea --level 2.5 --mode riemann --h0 1 --u0 6
          --range 0 8 --rtol 0.03 --rtol-out 0.009)

# The bore with the water inside moving at 1 m/s along the side (side xlo,
# periodic in y). The water that enters has no velocity along the side: at
# 20 s the discharge along the side is zero to 14.3 m and 1.5 m2/s from
# 42.9 m to 70 m, the bore at 85.8 m.
flume_add_regtest(stage_bore_along_side NPROCS 2
    INPUTS ${st_riemann}
    ARGS flume.bc.sea.level=1.5 flume.init.velocity=0\ 1
    CHECK ${check_st} riemann --segment sea --level 1.5 --mode riemann --h0 1 --v0 1
          --range 0 70 --rtol 0.002 --rtol-out 0.008)

# A level that rises above a dry bed at 10 s (level_late.txt, held between
# entries: -1 m, then 0.5 m). Nothing moves before, so only the levels to
# come set the step; the fan of the dry-bed run then starts at 10 s, late by
# less than a step.
flume_add_regtest(stage_dry_bed_late NPROCS 1
    INPUTS ${st_riemann}
    ARGS flume.bc.sea.file=${st_dir}/level_late.txt flume.bc.sea.interpolation=step
         flume.init.surface_elevation=0 flume.stop_time=30
    CHECK ${check_st} riemann --segment sea --level 0.5 --mode riemann --h0 0 --start 10
          --range 0 100 --rtol 0.016 --rtol-out 0.004)

# The level from a file. One entry (level_one.txt, 1.5 m) is the bore above.
# Two entries, 1.5 m at 0 s and -1 m at 100 s (level_two.txt), held between
# entries (step): the bore again; linear between them the level falls from
# the start, and the test passes only when the bore check fails (--differs).
flume_add_regtest(stage_bore_file NPROCS 1
    INPUTS ${st_riemann}
    ARGS flume.bc.sea.file=${st_dir}/level_one.txt
    OUTPUT "FLUME: stage sea: level from [^ ]*level_one.txt, 1 entries, linear in time, from 1.5 to 1.5 m on xlo"
    CHECK ${check_st} riemann --segment sea --level 1.5 --mode riemann --h0 1
          --range 0 40 --rtol 0.001 --rtol-out 0.008)
flume_add_regtest(stage_bore_file_step NPROCS 1
    INPUTS ${st_riemann}
    ARGS flume.bc.sea.file=${st_dir}/level_two.txt flume.bc.sea.interpolation=step
    OUTPUT "FLUME: stage sea: level from [^ ]*level_two.txt, 2 entries, step in time, from -1 to 1.5 m on xlo"
    CHECK ${check_st} riemann --segment sea --level 1.5 --mode riemann --h0 1
          --range 0 40 --rtol 0.001 --rtol-out 0.008)
flume_add_regtest(stage_bore_file_linear_differs NPROCS 1
    INPUTS ${st_riemann}
    ARGS flume.bc.sea.file=${st_dir}/level_two.txt
    CHECK ${check_st} riemann --segment sea --level 1.5 --mode riemann --h0 1
          --range 0 40 --rtol 0.001 --rtol-out 0.008 --differs)

# --- A tide in a channel closed at the far end --------------------------------
# Tests/Stage/inputs_tide with the level of tide.txt, 10 m + 1 mm
# sin(2 pi t / 60 s), to 300 s: the wave runs in, the wall sends it back and
# the level sends it in again with the sign changed (linear closed form in
# check_stage.py, --mode tide). Root mean square error of the surface at the
# three gauges over the amplitude, and error of the volume through the side
# over W c A P / (2 pi):
#
#   order  cells  near    mid     wall    volume
#   2      120    1.4 %   1.6 %   2.0 %   1.1 %
#   2      240    0.67 %  0.65 %  0.82 %  0.28 %
#   1      240    1.0 %   8.5 %   11 %    18 %
#
# In single precision the wave, 1e-4 of the depth, moves the surface of a
# cell from the next (2.5 m away) by 2.6e-5 m, some 27 roundings of the
# 10 m depth.
# The gauge near the side reads as in double precision; farther in, the
# rounding adds to the error (single less double, in rho = eps H / A =
# 1.19e-3, eps the machine epsilon):
#
#   order  cells  root mean square  late          volume
#   2      120    2.9 rho           1.5 rho       8.5 rho
#   2      240    22 rho            5.6 rho       36 rho
#   1      240    40 rho            (not tested)  70 rho
#
# (late in units of rho P / (2 pi) = 0.0114 s). --rtol-eps, --late-eps and
# --rtol-out-eps allow four times or more of each: 16, 8 and 40 (120
# cells); 96, 24 and 144 (240 cells); 160, -, 288 (order 1). In double
# precision rho is 2.2e-12 and they add 6.4e-10 or less. These are fits to
# this deck, not a law in rho: with A = 1e-4 single precision needs about
# twice as many rho, and with A = 1e-2 it matches double precision.
set(st_tide ${st_dir}/inputs_tide)
set(st_tide_args --segment sea --level 10 --mode tide --amplitude 1e-3 --period 60 --depth 10
                 --gauges near mid wall)
flume_add_regtest(stage_tide_order2 NPROCS 2
    INPUTS ${st_tide}
    ARGS flume.bc.sea.file=${st_dir}/tide.txt
    CHECK ${check_st} tide ${st_tide_args} --rtol 0.012 --rtol-out 0.004
          --late 0.01 --late-gauges mid wall --rtol-eps 96 --late-eps 24
          --rtol-out-eps 144)
# The gauge near the open end is left out of --late: its surface is late by
# most of a step (0.077 s of 0.084 s) at any time of the level, as the
# boundary cell is first-order accurate.
flume_add_regtest(stage_tide_order2_coarse NPROCS 2
    INPUTS ${st_tide}
    ARGS flume.bc.sea.file=${st_dir}/tide.txt flume.n_cell=120\ 2
         flume.gauges.near.location=2.5\ 2.5 flume.gauges.mid.location=302.5\ 2.5
         flume.gauges.wall.location=597.5\ 2.5
    CHECK ${check_st} tide ${st_tide_args} --rtol 0.03 --rtol-out 0.016
          --late 0.03 --late-gauges mid wall --rtol-eps 16 --late-eps 8
          --rtol-out-eps 40)
flume_add_regtest(stage_tide_order1 NPROCS 2
    INPUTS ${st_tide}
    ARGS flume.bc.sea.file=${st_dir}/tide.txt flume.order=1
    CHECK ${check_st} tide ${st_tide_args} --rtol 0.16 --rtol-out 0.25
          --rtol-eps 160 --rtol-out-eps 288)

# --- Restart ------------------------------------------------------------------
# The tide to 100 s with a checkpoint at step 600 (50.5 s, the level falling
# through 10 m); a restart from it gives every plotfile to the last bit, the
# gauge files byte for byte and, on the same ranks, the log byte for byte.
set(st_rs flume.bc.sea.file=${st_dir}/tide.txt flume.stop_time=100 flume.plot_file=plt
          flume.plot_int=300 flume.check_int=600)
flume_add_regtest(stage_restart_reference NPROCS 2
    INPUTS ${st_tide}
    ARGS ${st_rs}
    CHECK ${check_rs} --expect chk00600)
if(TEST stage_restart_reference)
    set_tests_properties(stage_restart_reference PROPERTIES
                         FIXTURES_SETUP stage_restart_reference)
endif()
flume_add_restart_test(stage_restart_np2 REFERENCE stage_restart_reference INPUTS ${st_tide}
    FIRST_NPROCS 2 RESTART_NPROCS 2
    FIRST_ARGS ${st_rs} flume.max_step=700
    RESTART_ARGS ${st_rs} flume.restart=chk00600
    CHECK_ARGS --gauges 3 --rewound)
flume_add_restart_test(stage_restart_np2_np1 REFERENCE stage_restart_reference INPUTS ${st_tide}
    FIRST_NPROCS 2 RESTART_NPROCS 1
    FIRST_ARGS ${st_rs} flume.max_step=700
    RESTART_ARGS ${st_rs} flume.restart=chk00600
    CHECK_ARGS --gauges 3 --rewound --balance-rtol 1e-14)
rs_abort(abort_stage_restart_range stage_restart_reference
    EXPECT "flume\\.restart: [^ ]*chk00600: its outflow, zero-gradient, discharge, stage, normal-depth and rating-curve segments \\( sea:xlo:0:1 \\) cover other faces than those of the inputs \\( sea:xlo:0:0 \\)"
    ARGS ${st_tide} ${st_rs} flume.restart=${FLUME_TEST_RUN_DIR}/stage_restart_reference/chk00600
         flume.bc.sea.range=0\ 5)

# --- Aborts -------------------------------------------------------------------
# The keys of a stage segment, on the 8 x 8 m deck ${ok}.
set(st_seg flume.bc.segments=a flume.bc.a.side=xlo)
flume_add_abort_test(abort_stage_level_missing
    EXPECT "flume\\.bc\\.a\\.type = stage needs flume\\.bc\\.a\\.level, a surface elevation in m, or flume\\.bc\\.a\\.file: lines of a time in s and a surface elevation in m"
    ARGS ${ok} ${st_seg} flume.bc.a.type=stage)
flume_add_abort_test(abort_stage_level_and_file
    EXPECT "flume\\.bc\\.a\\.level and flume\\.bc\\.a\\.file are both given: a stage segment takes one of them, a surface elevation in m or a file of it"
    ARGS ${ok} ${st_seg} flume.bc.a.type=stage flume.bc.a.level=1 flume.bc.a.file=${st_dir}/level_one.txt)
foreach(type wall outflow zero_gradient)
    flume_add_abort_test(abort_stage_level_with_${type}
        EXPECT "flume\\.bc\\.a\\.level is read only with flume\\.bc\\.a\\.type = stage"
        ARGS ${ok} ${st_seg} flume.bc.a.type=${type} flume.bc.a.level=1)
endforeach()
flume_add_abort_test(abort_stage_level_with_discharge
    EXPECT "flume\\.bc\\.a\\.level is read only with flume\\.bc\\.a\\.type = stage"
    ARGS ${ok} ${st_seg} flume.bc.a.type=discharge flume.bc.a.level=1
         flume.bc.a.file=${CMAKE_CURRENT_SOURCE_DIR}/Inflow/hydrograph_steady.txt)
flume_add_abort_test(abort_stage_level_not_finite
    EXPECT "flume\\.bc\\.a\\.level must be finite"
    ARGS ${ok} ${st_seg} flume.bc.a.type=stage flume.bc.a.level=inf)
flume_add_abort_test(abort_stage_level_nan
    EXPECT "flume\\.bc\\.a\\.level must be finite"
    ARGS ${ok} ${st_seg} flume.bc.a.type=stage flume.bc.a.level=nan)
foreach(v 1.5e5 -1.5e5 1e308)
    flume_add_abort_test(abort_stage_level_beyond_${v}
        EXPECT "flume\\.bc\\.a\\.level must be from -1e5 to 1e5 m; it is "
        ARGS ${ok} ${st_seg} flume.bc.a.type=stage flume.bc.a.level=${v})
endforeach()
flume_add_abort_test(abort_stage_file_level_beyond
    EXPECT "flume\\.bc\\.a\\.file \\([^)]*level_large\\.txt\\): the surface elevations must be from -1e5 to 1e5 m; they run from 1 to 200000"
    ARGS ${ok} ${st_seg} flume.bc.a.type=stage flume.bc.a.file=${st_dir}/level_large.txt)
# One cell across the side at second order: the ghost cells that a wall on
# the far side mirrors are those the stage segment writes afterwards.
flume_add_abort_test(abort_stage_one_cell_order2
    EXPECT "flume\\.bc\\.sea\\.type = stage needs at least 2 cells across its side with flume\\.order = 2; flume\\.n_cell is 1 in x"
    ARGS ${st_dir}/inputs_fill flume.order=2 flume.n_cell=1\ 8 flume.prob_hi=2\ 16)
flume_add_regtest(stage_one_cell_order1 NPROCS 1
    INPUTS ${st_dir}/inputs_fill
    ARGS flume.order=1 flume.n_cell=1\ 8 flume.prob_hi=2\ 16 flume.stop_time=50
    CHECK ${CMAKE_COMMAND} -E true)
flume_add_abort_test(abort_stage_level_two_values
    EXPECT "flume\\.bc\\.a\\.level needs exactly 1 value"
    ARGS ${ok} ${st_seg} flume.bc.a.type=stage "flume.bc.a.level=1 2")
flume_add_abort_test(abort_stage_interpolation_with_level
    EXPECT "flume\\.bc\\.a\\.interpolation is read only with flume\\.bc\\.a\\.file: flume\\.bc\\.a\\.level does not change in time"
    ARGS ${ok} ${st_seg} flume.bc.a.type=stage flume.bc.a.level=1 flume.bc.a.interpolation=step)
flume_add_abort_test(abort_stage_interpolation_unknown
    EXPECT "flume\\.bc\\.a\\.interpolation must be step or linear. it is cubic"
    ARGS ${ok} ${st_seg} flume.bc.a.type=stage flume.bc.a.file=${st_dir}/level_one.txt
         flume.bc.a.interpolation=cubic)
flume_add_abort_test(abort_stage_interpolation_with_wall
    EXPECT "flume\\.bc\\.a\\.interpolation is read only with flume\\.bc\\.a\\.type = discharge or stage"
    ARGS ${ok} ${st_seg} flume.bc.a.type=wall flume.bc.a.interpolation=step)
flume_add_abort_test(abort_stage_file_with_outflow
    EXPECT "flume\\.bc\\.a\\.file is read only with flume\\.bc\\.a\\.type = discharge, stage or rating_curve"
    ARGS ${ok} ${st_seg} flume.bc.a.type=outflow flume.bc.a.file=${st_dir}/level_one.txt)
flume_add_abort_test(abort_stage_file_empty_name
    EXPECT "flume\\.bc\\.a\\.file must not be empty: the name of a file of the water level"
    ARGS ${ok} ${st_seg} flume.bc.a.type=stage "flume.bc.a.file=\"\"")
flume_add_abort_test(abort_stage_periodic_side
    EXPECT "flume\\.bc\\.a\\.side is xlo, but flume\\.periodic is 1 in x: a periodic side has no boundary to set"
    ARGS ${ok} flume.periodic=1\ 0 ${st_seg} flume.bc.a.type=stage flume.bc.a.level=1)
# The file itself: the bad files of the hyetograph tests (Tests/Rain/bad),
# which the same reader takes. A level below zero is not a fault: the file
# negative.txt (-1 at 60 s) is read, and the run starts.
set(st_bad ${CMAKE_CURRENT_SOURCE_DIR}/Rain/bad)
set(sbad "flume\\.bc\\.a\\.file \\([^)]*\\)")
flume_add_abort_test(abort_stage_file_not_found
    EXPECT "flume\\.bc\\.a\\.file \\([^)]*no_such_file\\.txt\\): the file cannot be opened"
    ARGS ${ok} ${st_seg} flume.bc.a.type=stage flume.bc.a.file=${st_bad}/no_such_file.txt)
foreach(case
        "one_item|, line 2: a line holds two numbers, a time in s and a surface elevation in m; it holds 1 item\\(s\\)"
        "time_not_a_number|, line 2: the time must be a finite number; it is \"sixty\""
        "rate_inf|, line 2: the surface elevation must be a finite number; it is \"inf\""
        "not_increasing|, line 3: the time must be above the time of the entry before \\(60 s\\); it is 30"
        "empty|: the file holds no entry: it needs at least one line with a time in s and a surface elevation in m")
    # The file, then the message, which may hold a ";" (a list split would
    # drop what follows it).
    string(REGEX MATCH "^([^|]*)[|](.*)$" pair "${case}")
    set(file "${CMAKE_MATCH_1}")
    set(expect "${CMAKE_MATCH_2}")
    flume_add_abort_test(abort_stage_file_${file} EXPECT "${sbad}${expect}"
        ARGS ${ok} ${st_seg} flume.bc.a.type=stage flume.bc.a.file=${st_bad}/${file}.txt)
endforeach()
flume_add_regtest(stage_file_negative_level NPROCS 1
    INPUTS ${st_riemann}
    ARGS flume.bc.sea.file=${st_bad}/negative.txt flume.max_step=2
    OUTPUT "FLUME: stage sea: level from [^ ]*negative.txt, [0-9]+ entries, linear in time, from -1 to 10 m on xlo"
    CHECK ${CMAKE_COMMAND} -E true)
# A dry domain, no stop time and every level from now on below the bed: nothing
# sets the step.
flume_add_abort_test(abort_stage_dry_without_stop_time
    EXPECT "and no rain falls and no water enters through a discharge segment, a stage segment, an inflow [(]flume\\.inflows\\.names[)] or a sub-grid channel [(]flume\\.channels\\.names[)] from this time on, so nothing sets the time step: set flume\\.stop_time"
    ARGS ${ok} ${st_seg} flume.bc.a.type=stage flume.bc.a.level=-1 flume.max_step=1)

# The state outside a stage segment bounds the step. Over a dry bed that
# rises along the side (0.2 m + 1 cm per metre, cells of 1 m by 2 m), under a
# level of 1 m on the upper half of the side, the deepest state outside is
# that of the first cell of the segment, 0.59 m, at its critical speed:
# dt = cfl / (2 c_g / dx + c_g / dy) = 0.5 / (2.5 sqrt(9.81 * 0.59)) s. The
# bed, the range and the term along the side each change it.
flume_add_regtest(stage_step_dry_bed NPROCS 1
    INPUTS ${st_dir}/inputs_step
    CHECK ${check_st} step --segment sea --level 1 --mode step --dt 0.0831322406544998
          --rtol ${st_exact})
# A level that drops below the bed within the first step (level_drop.txt,
# held between entries, at 0.05 s) beside 1 m of still water in cells of 1 m
# by 4 m: the state outside at the lowest level is the critical point,
# 2/3 c0, and bounds the step before the cells do:
# dt = 0.5 / ((4/3 + 1/6) sqrt(9.81)) s; the cells alone give 0.5 / (1.25 c0).
flume_add_regtest(stage_step_level_drop NPROCS 1
    INPUTS ${st_riemann}
    ARGS flume.prob_hi=200\ 8 flume.max_step=1 flume.bc.sea.file=${st_dir}/level_drop.txt
         flume.bc.sea.interpolation=step
    CHECK ${check_st} riemann --segment sea --level 1 --mode step --dt 0.10642514280235015
          --rtol ${st_exact})

# A level above the bed by less than flume.dry_depth holds no water: the
# domain stays dry.
flume_add_abort_test(abort_stage_level_within_dry_depth
    EXPECT "and no rain falls and no water enters through a discharge segment, a stage segment, an inflow [(]flume\\.inflows\\.names[)] or a sub-grid channel [(]flume\\.channels\\.names[)] from this time on, so nothing sets the time step: set flume\\.stop_time"
    ARGS ${ok} ${st_seg} flume.bc.a.type=stage flume.bc.a.level=5e-4 flume.dry_depth=1e-3
         flume.max_step=1)

# The time of the level at first order: each step takes the level at its
# start. With a level that equals the still water until 10 s and rises then
# (level_rise.txt, held between entries), every step of a run to 10 s starts
# before the rise, so the water is still at rest at 10 s.
flume_add_regtest(stage_level_time_order1 NPROCS 1
    INPUTS ${st_riemann}
    ARGS flume.order=1 flume.stop_time=10 flume.bc.sea.file=${st_dir}/level_rise.txt
         flume.bc.sea.interpolation=step
    CHECK ${check_st} riemann --segment sea --level 1.0 --mode rest)
