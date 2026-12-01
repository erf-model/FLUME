# ---------------------------------------------------------------------------
# Sub-grid channels (flume.channels.*; Tests/Channels/*/README.md). Included
# from Tests/CMakeLists.txt, which defines the functions, after
# Tests/Bridges/BridgesTests.cmake. Every run also closes its water balance
# to round-off (run_case.py).
# ---------------------------------------------------------------------------
set(ch_dir ${CMAKE_CURRENT_SOURCE_DIR}/Channels)

# --- SWASHES pseudo-2D channels (Tests/Channels/Pseudo2D) --------------------
# Cases 3.5.1 to 3.5.4 of SWASHES, Q = 20 m3/s, with the channel along the
# middle of three rows of 10 m cells (beta = 1, 20 cells) and stretched by
# beta = 10 (200 cells). check_pseudo2d.py compares the depth and discharge
# of the channel with the exact solution of pseudo2d.py. The bounds are the
# errors measured when the tests were written times about 1.2:
#   case           order beta  depth L1   max |Q - 20| / 20
#   subcritical    2     1     5.529e-3   6.137e-3
#                  2     10    1.902e-4   2.563e-4
#                  1     10    3.814e-3   5.844e-3
#   supercritical  2     1     4.807e-3   9.449e-3
#                  2     10    9.375e-5   9.703e-5
#                  1     10    8.303e-3   4.0e-13
#   transition     2     1     5.837e-3   4.744e-3
#                  2     10    5.868e-5   6.290e-4
#                  1     10    5.968e-3   3.210e-3
#   jump           2     1     4.789e-3   2.380e-2   (15 m around the jump left out)
#                  2     10    1.863e-4   1.480e-2
#                  1     10    5.065e-3   1.913e-2
# At second order (flume.order = 2) the depth error falls by 25 to 80 from
# beta = 1 to beta = 10; the first-order runs keep the scheme of order 1
# reachable and are pinned too. Away from the jump every run is steady to
# about 1e-13 m; --steady checks it (1e-10 m, 1e-3 m in single precision,
# whose round-off moves the depth by about 1e-5 m).
set(p2d_dir ${ch_dir}/Pseudo2D)
set(check_p2d ${Python3_EXECUTABLE} ${p2d_dir}/check_pseudo2d.py)
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(ch_steady 1e-3)
else()
    set(ch_steady 1e-10)
endif()

# p2d_case(<case> <order> <beta> <outlet> <outlet level or -> <inflow depth or ->
#          <l1> <max q> <np>... )
function(p2d_case case order beta outlet level depth l1 maxq)
    math(EXPR n "20 * ${beta}")
    math(EXPR len "200 * ${beta}")
    if(beta EQUAL 1)
        set(manning 0.03)
        set(time flume.stop_time=4000 flume.plot_int=500)
    else()
        set(manning 0.009486832980505138)
        set(time flume.stop_time=20000 flume.plot_int=5000)
    endif()
    set(args "flume.n_cell=${n} 3" "flume.prob_hi=${len} 30" flume.order=${order}
        flume.bed.file=${p2d_dir}/bed_${case}_b${beta}.asc
        flume.channels.c.file=${p2d_dir}/channel_${case}_b${beta}.txt
        flume.channels.c.manning=${manning} flume.channels.c.outlet=${outlet} ${time})
    if(NOT level STREQUAL "-")
        list(APPEND args flume.channels.c.outlet_level=${level}
                         flume.init.surface_elevation=${level})
    endif()
    if(NOT depth STREQUAL "-")
        list(APPEND args flume.channels.c.inflow_depth=${depth})
    endif()
    set(skip)
    if(case STREQUAL "jump")
        set(skip --skip 15)
    endif()
    set(name channels_pseudo2d_${case}_b${beta})
    if(order EQUAL 1)
        set(name ${name}_order1)
    endif()
    # The discharge of the supercritical first-order case is exact to
    # round-off, 1e-11 m3/s; in single precision it is 1.1e-5.
    if(FLUME_PRECISION STREQUAL "SINGLE" AND maxq LESS 1e-6)
        set(maxq 3e-5)
    endif()
    foreach(np ${ARGN})
        flume_add_regtest(${name}_np${np} NPROCS ${np}
            INPUTS ${p2d_dir}/inputs_pseudo2d
            ARGS ${args}
            CHECK ${check_p2d} ${case} ${beta} --l1 ${l1} --max-q ${maxq}
                  --steady ${ch_steady} ${skip})
    endforeach()
endfunction()
#        case          order beta outlet level            inflow depth       l1     max q
p2d_case(subcritical   2 1  level 0.9020213840997257 -                  6.7e-3 7.4e-3 1)
p2d_case(subcritical   2 10 level 0.9020213840997257 -                  2.3e-4 3.1e-4 1 3)
p2d_case(subcritical   1 10 level 0.9020213840997257 -                  4.6e-3 7.1e-3 1)
p2d_case(supercritical 2 1  free  -                  0.5033689734995427 5.8e-3 1.2e-2 1)
p2d_case(supercritical 2 10 free  -                  0.5033689734995427 1.2e-4 1.2e-4 1 3)
p2d_case(supercritical 1 10 free  -                  0.5033689734995427 1.0e-2 1e-11  1)
p2d_case(transition    2 1  free  -                  -                  7.1e-3 5.7e-3 1)
p2d_case(transition    2 10 free  -                  -                  7.1e-5 7.6e-4 1 3)
p2d_case(transition    1 10 free  -                  -                  7.2e-3 3.9e-3 1)
p2d_case(jump          2 1  level 1.499236193864557  0.7                5.8e-3 2.9e-2 1)
p2d_case(jump          2 10 level 1.499236193864557  0.7                2.3e-4 1.8e-2 1 3)
p2d_case(jump          1 10 level 1.499236193864557  0.7                6.1e-3 2.3e-2 1)

# --- Manning normal depth (Tests/Channels/NormalDepth) -----------------------
# Uniform flow on a constant slope, the channel along the middle row of three
# (normal.py). check_normal.py compares the depth and discharge of the
# channel, and over the bank the depth and unit discharge of the floodplain,
# with Manning's law over the cells given. The bounds are the errors measured
# when the tests were written times about 1.2, or 1e-12 where the error is
# round-off:
#   case       grid            cells   depth     discharge  floodplain
#   inbank_x   60 x 10 m       3-56    4.0e-15   5.8e-14    dry
#   inbank_y   60 x 10 m       3-56    4.0e-15   5.8e-14    dry  (along y)
#   coarse     20 x 500 m      0-19    3.1e-15   7.0e-15    dry
#   overbank   60 x 10 m       30-54   5.314e-4  1.168e-3   1.840e-3
# In bank, the second-order reconstruction of the channel (its bed, surface
# and discharge, with ghost cells at both ends) carries uniform flow exactly,
# even where the bed falls by 0.35 of the depth from one cell to the next
# (coarse, S dx / H). Over the bank the cells start at 30: the floodplain of
# the channel row enters over the whole 10 m of its inlet face and reaches
# the unit discharge of the other rows about 30 cells down. Each row of the
# floodplain has its own discharge segment at the inlet, (dx - w) q(h) for
# the channel row and dx q(h) for the other two, and its own normal_depth
# segment at the outlet, the slope of the channel row (1 - w / dx)^2 S so
# that its face lets out (dx - w) q(h): the boundaries carry the uniform
# flow, which a shorter reach than the backwater length, H / S = 7.5 km,
# needs.
set(nd_dir ${ch_dir}/NormalDepth)
set(check_nd ${Python3_EXECUTABLE} ${nd_dir}/check_normal.py)
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(nd_exact 1e-4)
else()
    set(nd_exact 1e-12)
endif()
set(nd_inbank flume.channels.c.inflow=10.0 flume.channels.c.outlet_level=1.222238733241725
              flume.init.surface_elevation=1.222238733241725)
foreach(np 1 3)
    flume_add_regtest(channels_normal_inbank_x_np${np} NPROCS ${np}
        INPUTS ${nd_dir}/inputs_normal
        ARGS flume.bed.file=${nd_dir}/bed_inbank_x.asc
             flume.channels.c.file=${nd_dir}/channel_inbank_x.txt ${nd_inbank}
        CHECK ${check_nd} inbank_x --first 3 --last 56 --depth ${nd_exact}
              --discharge ${nd_exact} --steady ${ch_steady})
endforeach()
flume_add_regtest(channels_normal_inbank_y_np1 NPROCS 1
    INPUTS ${nd_dir}/inputs_normal
    ARGS "flume.n_cell=3 60" "flume.prob_hi=30 600" flume.bed.file=${nd_dir}/bed_inbank_y.asc
         flume.channels.c.file=${nd_dir}/channel_inbank_y.txt ${nd_inbank}
    CHECK ${check_nd} inbank_y --first 3 --last 56 --depth ${nd_exact}
          --discharge ${nd_exact} --steady ${ch_steady})
# A free outlet at first order: the end face takes the step of the bed of a
# ghost cell that continues the slope, so the last cell gets the whole force
# of the slope. The run starts level at the normal-depth surface, so the
# outlet must hold that depth by itself. Measured over cells 0 to 59: depth
# 1.877e-3 below the normal depth in every cell but the first (the
# first-order error on a slope), discharge 2.56e-3 in those cells and
# 5.149e-3 in the first, which gets half the force of the slope. With the
# outlet face level the outlet depth was 3.8 times the normal depth. The
# change between the last two plotfiles is 6.2e-10 m.
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(nd_free_steady 1e-3)
else()
    set(nd_free_steady 1e-8)
endif()
flume_add_regtest(channels_normal_inbank_x_free_order1_np1 NPROCS 1
    INPUTS ${nd_dir}/inputs_normal
    ARGS flume.bed.file=${nd_dir}/bed_inbank_x.asc
         flume.channels.c.file=${nd_dir}/channel_inbank_x.txt
         flume.channels.c.inflow=10.0 flume.channels.c.outlet=free flume.order=1
         flume.init.surface_elevation=1.222238733241725
    CHECK ${check_nd} inbank_x --first 0 --last 59 --depth 2.3e-3
          --discharge 6.2e-3 --steady ${nd_free_steady})
foreach(np 1 2)
    flume_add_regtest(channels_normal_coarse_np${np} NPROCS ${np}
        INPUTS ${nd_dir}/inputs_normal
        ARGS "flume.n_cell=20 3" "flume.prob_hi=10000 1500"
             flume.bed.file=${nd_dir}/bed_coarse.asc
             flume.channels.c.file=${nd_dir}/channel_coarse.txt
             flume.channels.c.manning=0.035 flume.channels.c.inflow=50.0
             flume.channels.c.outlet_level=-14.842892485385347
             flume.init.surface_elevation=-14.842892485385347
             flume.stop_time=100000 flume.plot_int=500
        CHECK ${check_nd} coarse --first 0 --last 19 --depth ${nd_exact}
              --discharge ${nd_exact} --steady ${ch_steady})
endforeach()
set(nd_over flume.bed.file=${nd_dir}/bed_overbank.asc
    flume.channels.c.file=${nd_dir}/channel_overbank.txt
    flume.channels.c.inflow=3.3866412258293477 flume.channels.c.outlet_level=2.38
    flume.init.surface_elevation=2.38 flume.friction.manning=0.03
    "flume.bc.segments=a m b ao mo bo")
foreach(seg "a;0 10;side" "m;10 20;middle" "b;20 30;side")
    list(GET seg 0 n)
    list(GET seg 1 range)
    list(GET seg 2 file)
    list(APPEND nd_over flume.bc.${n}.side=xlo flume.bc.${n}.type=discharge
                        "flume.bc.${n}.range=${range}"
                        flume.bc.${n}.file=${nd_dir}/${file}_overbank.txt)
endforeach()
foreach(seg "ao;0 10;0.0002" "mo;10 20;5e-05" "bo;20 30;0.0002")
    list(GET seg 0 n)
    list(GET seg 1 range)
    list(GET seg 2 slope)
    list(APPEND nd_over flume.bc.${n}.side=xhi flume.bc.${n}.type=normal_depth
                        "flume.bc.${n}.range=${range}" flume.bc.${n}.slope=${slope})
endforeach()
foreach(np 1 3)
    flume_add_regtest(channels_normal_overbank_np${np} NPROCS ${np}
        INPUTS ${nd_dir}/inputs_normal
        ARGS ${nd_over}
        CHECK ${check_nd} overbank --first 30 --last 54 --depth 6.4e-4 --discharge 1.4e-3
              --floodplain 2.2e-3 --steady ${ch_steady})
endforeach()

# --- One-cell contraction (Tests/Channels/Contraction) -----------------------
# 1 m3/s through a 9 m wide channel that narrows to 0.5 m in one cell, to a
# level outlet of 2.0 m (contraction.py). The width ratio of the time-step
# bound keeps the narrow cell stable at the largest CFL number of each order
# that the floodplain takes. Measured after 3000 s:
#   order cfl   max |Q - 1|  max |eta - 2| (m)  change between plotfiles (m)
#   1     0.9   6.351e-2     6.717e-3           9.3e-8
#   2     0.5   5.815e-2     1.171e-2           2.3e-7
# Without the width ratio the narrow cell emptied at order 1 and its
# neighbours carried -9.5 to +12 m3/s. In single precision the depth of 2 m
# moves by round-off of about 1e-6 m between plotfiles.
set(con_dir ${ch_dir}/Contraction)
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(con_steady 1e-4)
else()
    set(con_steady 1e-5)
endif()
foreach(oc "1;0.9" "2;0.5")
    list(GET oc 0 order)
    list(GET oc 1 cfl)
    flume_add_regtest(channels_contraction_order${order}_np1 NPROCS 1
        INPUTS ${con_dir}/inputs_contraction
        ARGS flume.bed.file=${con_dir}/bed_contraction.asc
             flume.channels.c.file=${con_dir}/channel_contraction.txt
             flume.order=${order} flume.cfl=${cfl}
        CHECK ${Python3_EXECUTABLE} ${con_dir}/contraction.py --check --discharge 7.6e-2
              --level 1.4e-2 --steady ${con_steady})
endforeach()
flume_add_regtest(channels_contraction_order2_np2 NPROCS 2
    INPUTS ${con_dir}/inputs_contraction
    ARGS flume.bed.file=${con_dir}/bed_contraction.asc
         flume.channels.c.file=${con_dir}/channel_contraction.txt
    CHECK ${Python3_EXECUTABLE} ${con_dir}/contraction.py --check --discharge 7.6e-2
          --level 1.4e-2 --steady ${con_steady})

# --- Still water (Tests/Channels/StillWater) ---------------------------------
# A channel that turns twice, of varying width and bank, on a floodplain that
# rises with x and y, walls everywhere: the level surface must stay still to
# 1e-12 m and 1e-12 m2/s after 200 steps (still.py). At 3 m the water is in
# the channel only and one channel cell is dry; at 4 m it is over 3 of the
# 10 banks and 24 of the 64 floodplain cells; at 6 m it is over all of
# them. The largest errors measured were 9e-14 m3/s and 1.3e-15 m. In single
# precision the round-off of a 6 m level moves the water by up to 5.7e-7 m
# and 8.3e-5 m3/s (6.5e-6 m2/s on the floodplain); the bounds there are
# 2e-6 m and 2e-4.
set(still_dir ${ch_dir}/StillWater)
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(still_tol --depth-tol 2e-6 --discharge-tol 2e-4)
else()
    set(still_tol)
endif()
foreach(level 3.0 4.0 6.0)
    foreach(order 1 2)
        set(nps 1)
        if(level STREQUAL "6.0" AND order EQUAL 2)
            set(nps 1 3)
        endif()
        foreach(np ${nps})
            flume_add_regtest(channels_still_${level}_order${order}_np${np} NPROCS ${np}
                INPUTS ${still_dir}/inputs_still
                ARGS flume.bed.file=${still_dir}/bed_still.asc
                     flume.channels.c.file=${still_dir}/channel_still.txt
                     flume.init.surface_elevation=${level} flume.order=${order}
                CHECK ${Python3_EXECUTABLE} ${still_dir}/still.py --check ${level} ${still_tol})
        endforeach()
    endforeach()
endforeach()

# --- Neal et al. (2012) test 2, rebuilt (Tests/Channels/Neal) ----------------
# A 100 m wide channel, 4.35 m deep, down a 10 km by 500 m valley (Figs. S1
# and S4 of the supporting information); the slope (8e-4), Manning n (0.035)
# and grids are the choices of neal.py. A flood of 100 to 1600 m3/s goes over
# the bank and back. The fine grid (100 m cells, the channel a row of cells
# cut into the bed) is the reference of the sub-grid channel (500 m cells).
# check_neal.py: after the flood the depth at the control points is the
# Manning normal depth of 100 m3/s (fine grid: wide channel, control points
# 1 and 2; sub-grid: FLUME's rectangular channel, all three), and the
# sub-grid levels follow the fine ones. Measured when the tests were written
# (the bounds are about 1.2 times these):
#   normal depth   fine 3.2e-5, sub-grid 2.5e-13
#   control point          1        2        3
#   peak level difference  -0.023   +0.091   +0.071 m
#   peak time difference   +143     -37      +357 s
#   largest difference     0.19     0.31     0.89 m  (on the falling limb,
#                                                     at the return to bank)
# The bounds are per control point. The 500 m grid without the channel
# (inputs_nochannel, the inflow through a discharge segment) is off by
# 3.65, 3.70 and 3.84 m at the three points: channels_neal_nochannel_np1
# requires at least 3 m at each, and the sub-grid run fails that check.
set(neal_dir ${ch_dir}/Neal)
set(check_neal ${Python3_EXECUTABLE} ${neal_dir}/check_neal.py)
# In single precision the fine normal depth is off by 5.3e-5 at control
# point 2.
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(neal_fine_normal 1e-4)
else()
    set(neal_fine_normal 4e-5)
endif()
flume_add_regtest(channels_neal_fine_np1 NPROCS 1
    INPUTS ${neal_dir}/inputs_fine
    ARGS flume.bed.file=${neal_dir}/bed_fine.asc flume.bc.in.file=${neal_dir}/inflow_test.txt
    CHECK ${check_neal} fine --normal ${neal_fine_normal})
if(TEST channels_neal_fine_np1)
    set_tests_properties(channels_neal_fine_np1 PROPERTIES FIXTURES_SETUP channels_neal_fine)
endif()
# The sub-grid run writes a checkpoint at step 2000 (t = 47 244 s, over the
# bank) for the restart tests below.
set(neal_sub flume.bed.file=${neal_dir}/bed_subgrid.asc
             flume.channels.c.file=${neal_dir}/channel_subgrid.txt
             flume.channels.c.inflow_file=${neal_dir}/inflow_test.txt flume.max_grid_size=8)
foreach(np 1 2)
    flume_add_regtest(channels_neal_subgrid_np${np} NPROCS ${np}
        INPUTS ${neal_dir}/inputs_subgrid
        ARGS ${neal_sub} flume.check_int=2000
        CHECK ${check_neal} subgrid --fine ${FLUME_TEST_RUN_DIR}/channels_neal_fine_np1
              --normal ${nd_exact} --peak 0.03 0.11 0.086 --peak-time 172 45 430
              --max 0.23 0.38 1.08)
    if(TEST channels_neal_subgrid_np${np})
        set_tests_properties(channels_neal_subgrid_np${np} PROPERTIES
                             FIXTURES_REQUIRED channels_neal_fine
                             FIXTURES_SETUP channels_neal_subgrid_np${np})
    endif()
endforeach()

flume_add_regtest(channels_neal_nochannel_np1 NPROCS 1
    INPUTS ${neal_dir}/inputs_nochannel
    ARGS flume.bed.file=${neal_dir}/bed_subgrid.asc flume.bc.in.file=${neal_dir}/inflow_test.txt
    CHECK ${check_neal} nochannel --fine ${FLUME_TEST_RUN_DIR}/channels_neal_fine_np1
          --at-least 3.0)
if(TEST channels_neal_nochannel_np1)
    set_tests_properties(channels_neal_nochannel_np1 PROPERTIES
                         FIXTURES_REQUIRED channels_neal_fine)
endif()

# --- Restart (Tests/Restart/check_restart.py) ---------------------------------
# A restart of the sub-grid run from its checkpoint at step 2000, while the
# flood is over the bank, gives every plotfile to the last bit (the channel
# depth and discharge with the floodplain) and the gauge files byte for byte,
# with the channel columns. On 2 ranks the water balance log is the same byte
# for byte; on 3 (one box per rank) it agrees to 1e-14 of each column.
flume_add_restart_test(channels_restart_np2 REFERENCE channels_neal_subgrid_np2
    INPUTS ${neal_dir}/inputs_subgrid
    FIRST_NPROCS 2 RESTART_NPROCS 2
    FIRST_ARGS ${neal_sub} flume.check_int=2000 flume.max_step=2500
    RESTART_ARGS ${neal_sub} flume.restart=chk02000
    CHECK_ARGS --gauges 3 --prefix sub --rewound)
flume_add_restart_test(channels_restart_np2_np3 REFERENCE channels_neal_subgrid_np2
    INPUTS ${neal_dir}/inputs_subgrid
    FIRST_NPROCS 2 RESTART_NPROCS 3
    FIRST_ARGS ${neal_sub} flume.check_int=2000 flume.max_step=2500
    RESTART_ARGS ${neal_sub} flume.restart=chk02000
    CHECK_ARGS --gauges 3 --prefix sub --rewound --balance-rtol 1e-14)

# A restart with the channel on other cells (the same rows, downstream
# first) stops: the checkpoint keeps the cells of each channel. The abort
# tests read the checkpoint of the 1-rank run, which every build has (the
# 2-rank run needs MPI).
flume_add_abort_test(abort_channels_restart_moved
    EXPECT "channel c, row 1 is in cell \\(19, 0\\) and was in cell \\(0, 0\\) when the checkpoint was written \\(flume\\.channels\\.c\\.file\\)"
    ARGS ${neal_dir}/inputs_subgrid ${neal_sub}
         flume.channels.c.file=${neal_dir}/channel_reversed.txt
         flume.restart=${FLUME_TEST_RUN_DIR}/channels_neal_subgrid_np1/chk02000)
# A restart with a row of another width or bed stops: the checkpoint keeps
# both, which set the water a depth of the channel holds.
flume_add_abort_test(abort_channels_restart_widened
    EXPECT "channel c, row 3 has the width 120 m and had 100 m when the checkpoint was written \\(flume\\.channels\\.c\\.file\\): the water of the channel would change"
    ARGS ${neal_dir}/inputs_subgrid ${neal_sub}
         flume.channels.c.file=${neal_dir}/channel_widened.txt
         flume.restart=${FLUME_TEST_RUN_DIR}/channels_neal_subgrid_np1/chk02000)
flume_add_abort_test(abort_channels_restart_lowered
    EXPECT "channel c, row 20 has the bed 87\\.3(5|49)[0-9]* m and had 87\\.8(5|49)[0-9]* m when the checkpoint was written"
    ARGS ${neal_dir}/inputs_subgrid ${neal_sub}
         flume.channels.c.file=${neal_dir}/channel_lowered.txt
         flume.restart=${FLUME_TEST_RUN_DIR}/channels_neal_subgrid_np1/chk02000)
foreach(t moved widened lowered)
    if(TEST abort_channels_restart_${t})
        set_tests_properties(abort_channels_restart_${t} PROPERTIES
            FIXTURES_REQUIRED channels_neal_subgrid_np1)
    endif()
endforeach()

# --- Dry cells left out (flume.skip_dry_cells, Tests/DryCells) ---------------
# The sub-grid run to 64 000 s, when the flood has left 10 of the 20
# floodplain cells: with the dry cells and boxes left out of the step
# (the default) it gives the plotfiles and the water balance log of the run
# with flume.skip_dry_cells = 0, byte for byte, on 2 ranks. At least 5 cells
# must be dry and 5 wet, so that both kinds take part.
dc_pair(channels_neal_skip_dry NPROCS 2
    INPUTS ${neal_dir}/inputs_subgrid PREFIX sub
    ARGS ${neal_sub} flume.stop_time=64000
    REFERENCE_CHECK ${check_dc_balance}
        --expect-columns stored channel_c_inflow channel_c_outflow channel_c_storage out_out
    SAME_ARGS --min-dry 5 --min-wet 5)

# --- Aborts (Tests/Channels/Aborts) ------------------------------------------
# Every key of flume.channels.* and every check of the channel file stops the
# run with a message that names the key (or the file and row). The deck is
# that of Tests/Channels/StillWater, one step; Aborts/*.txt are the faulty
# channel files, each with a comment saying what is wrong.
set(ab_dir ${ch_dir}/Aborts)
set(ch_grid "flume.n_cell=8 8" "flume.prob_hi=80 80" flume.max_step=1
            flume.bed.file=${still_dir}/bed_still.asc)
set(ch_ok flume.channels.names=c flume.channels.c.file=${still_dir}/channel_still.txt
          flume.channels.c.manning=0.03 flume.channels.c.outlet=wall)
set(ch_c flume.channels.c.file=${still_dir}/channel_still.txt
         flume.channels.c.manning=0.03 flume.channels.c.outlet=wall)
set(ch_k "flume\\.channels\\.c\\.")
# ch_abort(<name> <expected> <keys>...)
function(ch_abort name expect)
    flume_add_abort_test(abort_channels_${name} EXPECT "${expect}" ARGS ${ch_grid} ${ARGN})
endfunction()
ch_abort(name "flume\\.channels\\.names: a name may hold only letters, digits and _; it is \"c-1\""
    flume.channels.names=c-1)
ch_abort(name_twice "flume\\.channels\\.names lists c twice" "flume.channels.names=c c" ${ch_c})
ch_abort(name_tail "flume\\.channels\\.names: a name must not end in _inflow, _outflow or _storage [^\n]*; it is \"c_inflow\""
    flume.channels.names=c_inflow)
ch_abort(missing_file "flume\\.channels\\.names lists c, which needs ${ch_k}file"
    flume.channels.names=c flume.channels.c.manning=0.03 flume.channels.c.outlet=wall)
ch_abort(missing_manning "flume\\.channels\\.names lists c, which needs ${ch_k}manning"
    flume.channels.names=c flume.channels.c.file=${still_dir}/channel_still.txt
    flume.channels.c.outlet=wall)
ch_abort(missing_outlet "flume\\.channels\\.names lists c, which needs ${ch_k}outlet \\(free, level or wall"
    flume.channels.names=c flume.channels.c.file=${still_dir}/channel_still.txt
    flume.channels.c.manning=0.03)
ch_abort(manning_zero "${ch_k}manning must be above 0 and at most 1 s/m\\^\\(1/3\\); it is 0"
    ${ch_ok} flume.channels.c.manning=0)
ch_abort(manning_high "${ch_k}manning must be above 0 and at most 1 s/m\\^\\(1/3\\); it is 1\\.5"
    ${ch_ok} flume.channels.c.manning=1.5)
ch_abort(inflow_negative "${ch_k}inflow must be from 0 to 1e6 m3/s; it is -1" ${ch_ok} flume.channels.c.inflow=-1)
ch_abort(inflow_high "${ch_k}inflow must be from 0 to 1e6 m3/s; it is 2000000" ${ch_ok} flume.channels.c.inflow=2e6)
ch_abort(inflow_file_high "${ch_k}inflow_file \\([^)]*inflow_high\\.txt\\), line of time 3600 s: the discharge must be from 0 to 1e6 m3/s; it is 2000000"
    ${ch_ok} flume.channels.c.inflow_file=${ab_dir}/inflow_high.txt)
ch_abort(inflow_both "${ch_k}inflow and ${ch_k}inflow_file cannot both be given"
    ${ch_ok} flume.channels.c.inflow=1 flume.channels.c.inflow_file=${neal_dir}/inflow_test.txt)
ch_abort(interpolation "${ch_k}interpolation must be step or linear; it is cubic"
    ${ch_ok} flume.channels.c.inflow_file=${neal_dir}/inflow_test.txt
    flume.channels.c.interpolation=cubic)
ch_abort(interpolation_alone "${ch_k}interpolation is read only with ${ch_k}inflow_file"
    ${ch_ok} flume.channels.c.interpolation=linear)
ch_abort(inflow_depth_zero "${ch_k}inflow_depth must be above 0 and at most 1e3 m; it is 0"
    ${ch_ok} flume.channels.c.inflow=1 flume.channels.c.inflow_depth=0)
ch_abort(inflow_depth_high "${ch_k}inflow_depth must be above 0 and at most 1e3 m; it is 2000"
    ${ch_ok} flume.channels.c.inflow=1 flume.channels.c.inflow_depth=2000)
ch_abort(inflow_depth_alone "${ch_k}inflow_depth is read only with ${ch_k}inflow or ${ch_k}inflow_file"
    ${ch_ok} flume.channels.c.inflow_depth=1)
ch_abort(outlet "${ch_k}outlet must be free, level or wall; it is open"
    ${ch_ok} flume.channels.c.outlet=open)
ch_abort(outlet_level_alone "${ch_k}outlet_level is read only with ${ch_k}outlet = level"
    ${ch_ok} flume.channels.c.outlet_level=1)
ch_abort(outlet_level_missing "${ch_k}outlet = level needs ${ch_k}outlet_level"
    ${ch_ok} flume.channels.c.outlet=level)
ch_abort(outlet_level_range "${ch_k}outlet_level must be from -1e5 to 1e5 m; it is 200000"
    ${ch_ok} flume.channels.c.outlet=level flume.channels.c.outlet_level=2e5)
set(ch_init "flume\\.channels\\.names cannot be used with flume\\.init\\.dam_position, flume\\.init\\.wave_amplitude, flume\\.init\\.surface_slope or flume\\.init\\.surface_curvature")
ch_abort(init_dam "${ch_init}"
    ${ch_ok} flume.init.dam_position=40 flume.init.surface_elevation=4
    flume.init.dam_surface_elevation=5)
ch_abort(init_wave "${ch_init}" ${ch_ok} flume.init.surface_elevation=4
    flume.init.wave_amplitude=0.1 flume.init.wave_direction=x "flume.periodic=1 0")
ch_abort(init_slope "${ch_init}" ${ch_ok} flume.init.surface_elevation=4
    "flume.init.surface_slope=1e-3 0")
ch_abort(init_curvature "${ch_init}" ${ch_ok} flume.init.surface_elevation=4
    flume.init.surface_curvature=1e-4)
ch_abort(init_velocity "flume\\.channels\\.names cannot be used with a flume\\.init\\.velocity other than 0 0: a channel starts at rest"
    ${ch_ok} flume.init.surface_elevation=4 "flume.init.velocity=0 0.5")
flume_add_abort_test(abort_channels_square_cells
    EXPECT "flume\\.channels\\.names: a channel needs square cells; the cells are 10 m in x and 20 m in y"
    ARGS "flume.n_cell=8 4" "flume.prob_hi=80 80" flume.max_step=1 ${ch_ok})
foreach(f one_row outside edge width apart twice high_bed)
    set(ab_${f} flume.channels.names=c flume.channels.c.file=${ab_dir}/${f}.txt
                flume.channels.c.manning=0.03 flume.channels.c.outlet=wall)
endforeach()
set(ab_file "${ch_k}file \\([^)]*")
ch_abort(file_one_row "${ab_file}one_row\\.txt\\): a channel needs at least 2 rows \\(cells\\); it has 1" ${ab_one_row})
ch_abort(file_outside "${ab_file}outside\\.txt\\), row 2: the point \\(-5, 35\\) is outside the domain" ${ab_outside})
ch_abort(file_edge "${ab_file}edge\\.txt\\), row 2: the point \\(10, 35\\) is on a cell edge in x" ${ab_edge})
ch_abort(file_width "${ab_file}width\\.txt\\), row 1: the width must be above 0 and below the cell size, 10 m; it is 10" ${ab_width})
ch_abort(file_apart "${ab_file}apart\\.txt\\), row 2: the cell of a row must be beside the cell of the row before" ${ab_apart})
ch_abort(file_twice "${ab_file}twice\\.txt\\), row 3: cell \\(0, 3\\) is already a cell of channel c \\(row 1\\)" ${ab_twice})
ch_abort(file_high_bed "${ab_file}high_bed\\.txt\\), row 1: the bed elevation of the channel must be below the bed of its cell, 3\\.45[0-9]* m \\(the bank\\); it is 4" ${ab_high_bed})
ch_abort(two_channels "cell \\(0, 3\\) is already a cell of channel c" "flume.channels.names=c d" ${ch_c}
    flume.channels.d.file=${still_dir}/channel_still.txt flume.channels.d.manning=0.03
    flume.channels.d.outlet=wall)
ch_abort(building "${ab_file}channel_still\\.txt\\), row 1: cell \\(0, 3\\) is a building cell \\(flume\\.buildings\\.file\\)" ${ch_ok}
    flume.buildings.file=${ab_dir}/buildings_one.asc)
ch_abort(weir "${ch_k}file: rows 1 and 2 share a face of weir w: a weir does not cross a channel" ${ch_ok}
    flume.weirs.names=w "flume.weirs.w.start=10 30" "flume.weirs.w.end=10 40" flume.weirs.w.crest=5
    flume.weirs.w.discharge_coefficient=0.8)
ch_abort(bridge "${ch_k}file: rows 1 and 2 share a face of bridge b: a bridge does not cross a channel" ${ch_ok}
    flume.bridges.names=b "flume.bridges.b.start=10 30" "flume.bridges.b.end=10 40"
    flume.bridges.b.low_chord=6 flume.bridges.b.high_chord=7
    flume.bridges.b.opening_coefficient=0.6 flume.bridges.b.deck_coefficient=1)
ch_abort(pressure "flume\\.channels\\.names cannot be used with an air pressure that varies" ${ch_ok}
    "flume.surge.pressure_gradient=1 0")
