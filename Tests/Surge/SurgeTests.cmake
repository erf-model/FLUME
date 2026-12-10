# ---------------------------------------------------------------------------
# Wind and air pressure on the water (flume.surge.*; Tests/Surge/README.md).
# Included from Tests/CMakeLists.txt, which defines the functions and ${ok},
# after Tests/Restart/RestartTests.cmake, which defines
# flume_add_restart_test.
#
# Tests/Surge/check_surge.py compares the last plotfile with a closed form.
# ---------------------------------------------------------------------------
set(sg_dir ${CMAKE_CURRENT_SOURCE_DIR}/Surge)
set(check_sg ${Python3_EXECUTABLE} ${sg_dir}/check_surge.py)

# --- Still water under a pressure gradient ------------------------------------
# Tests/Surge/inputs_rest: a rough sloping bed, walls, and a pressure that
# rises by 49.05 Pa/m in x and falls by 19.62 Pa/m in y. The surface that
# falls by 0.005 in x and rises by 0.002 in y is at rest: 200 steps on 3
# ranks and 8 boxes, both orders. 661 of the 1500 cells are wet, the surface
# rises by 0.5 m across the domain, the depth stays within 2.3e-16 m and the
# discharge within 2.8e-15 m2/s (below 4e-15 in the variants that follow).
foreach(o 1 2)
    flume_add_regtest(surge_rest_order${o} NPROCS 3
        INPUTS ${sg_dir}/inputs_rest
        ARGS flume.order=${o}
        OUTPUT "FLUME: surge: constant, pressure gradient up to 52\\.8284[0-9]* Pa/m, water 1000 kg/m3"
        CHECK ${check_sg} rest --mode rest --level 0.4 --gradient 49.05 -19.62)
    # The same in a basin that is periodic in y, with the gradient along x
    # only (a surface that rises in y cannot be periodic).
    flume_add_regtest(surge_rest_periodic_order${o} NPROCS 2
        INPUTS ${sg_dir}/inputs_rest
        ARGS flume.order=${o} flume.periodic=0\ 1 flume.surge.pressure_gradient=49.05\ 0
             flume.init.surface_slope=-0.005\ 0
        CHECK ${check_sg} rest --mode rest --level 0.4 --gradient 49.05 0)
    # A stage segment on side xlo that holds the surface of its boundary
    # cells, 0.4 + 0.005 x 49 = 0.645 m, with the gradient along x: at rest,
    # and the segment passes at most 2.9e-13 m3 of the 848 m3 stored.
    flume_add_regtest(surge_rest_stage_order${o} NPROCS 3
        INPUTS ${sg_dir}/inputs_rest
        ARGS flume.order=${o} flume.surge.pressure_gradient=49.05\ 0
             flume.init.surface_slope=-0.005\ 0 flume.bc.segments=sea flume.bc.sea.side=xlo
             flume.bc.sea.type=stage flume.bc.sea.level=0.645
        CHECK ${check_sg} rest --mode rest --level 0.4 --gradient 49.05 0 --segment sea)
endforeach()
# A bed that is dry everywhere under wind and pressure: nothing moves
# (flume.max_dt sets the step of a dry run).
flume_add_regtest(surge_dry NPROCS 2
    INPUTS ${sg_dir}/inputs_rest
    ARGS flume.init.surface_elevation=-5 flume.max_dt=0.5 flume.surge.wind=30\ 20
         flume.surge.drag_coefficient=0.002 flume.friction.manning=0.03
    OUTPUT "FLUME: sources: wind_stress, manning_friction"
    CHECK ${check_sg} rest --mode rest --level -5 --gradient 49.05 -19.62)
# The same dry bed with every key at a limit of its range: the limits are
# allowed. The line of the run gives the size of the wind and of the
# gradient, not the largest component.
foreach(water 500 2000)
    flume_add_regtest(surge_limits_water_${water} NPROCS 1
        INPUTS ${sg_dir}/inputs_rest
        ARGS flume.init.surface_elevation=-5 flume.max_dt=0.5 flume.max_step=4
             flume.surge.wind=200\ -200 flume.surge.pressure_gradient=-100\ 100
             flume.surge.drag_coefficient=0.1 flume.surge.air_density=10
             flume.surge.water_density=${water}
        OUTPUT "FLUME: surge: constant, wind up to 282\\.84[0-9]* m/s \\(drag coefficient 0\\.1, air 10 kg/m3\\), pressure gradient up to 141\\.42[0-9]* Pa/m, water ${water} kg/m3"
        CHECK ${check_sg} rest --mode rest --level -5 --gradient -100 100 --water ${water})
endforeach()
# A wind of zero: the run says that nothing acts.
flume_add_regtest(surge_zero NPROCS 1
    INPUTS ${sg_dir}/inputs_channel
    ARGS flume.stop_time=50 flume.surge.wind=0\ 0 flume.surge.drag_coefficient=0.002
    OUTPUT "FLUME: surge: note: the wind and the pressure gradient are zero at every time: nothing acts on the water"
    CHECK ${check_sg} channel --mode uniform --depth 2 --wind 0 0 --drag 0.002 --still)

# The tolerances are those of the precision of the build. Of the tests that
# use them, a build without MPI (which may be in single precision) runs only
# the two on 1 rank.
# In single precision the balance is within 9.1e-5 (the stress of one step is
# 3e-4 of the discharge it is added to) and the integral within 1.2e-6.
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(sg_rtol_balance 1e-3)
    set(sg_rtol_impulse 1e-5)
else()
    set(sg_rtol_balance 1e-11)
    set(sg_rtol_impulse 1e-12)
endif()

# --- Wind against friction ----------------------------------------------------
# Tests/Surge/inputs_channel: a periodic channel 2 m deep, Manning n = 0.03.
# A wind of 20 m/s along (12, -16) with C_d = 0.002: the stress
# 1.225e-3 x 0.002 x 20 x (12, -16) m2/s2 and the friction balance at the
# discharge (0.4487559, -0.5983412) m2/s. At 20000 s the run is within
# 1.4e-13 of it: the friction step that follows the stress has this balance
# as its fixed point, whatever the step.
# The rounding of a step, a few eps of |q|, is carried over many steps. A
# step adds a stress of delta = 3e-4 of |q| and the friction takes it back,
# so the map q -> r (q + tau dt) has the slope 1 - 2 delta at the balance and
# the rounding grows by up to 1 / (2 delta) = 1.7e3. The runs are within
# 420-800 eps of |q| in both precisions: --rtol-eps adds 2048 eps (2.4e-4
# in single precision, 4.5e-13 in double).
foreach(o 1 2)
    flume_add_regtest(surge_wind_friction_order${o} NPROCS 2
        INPUTS ${sg_dir}/inputs_channel
        ARGS flume.order=${o} flume.surge.wind=12\ -16 flume.surge.drag_coefficient=0.002
        OUTPUT "FLUME: surge: constant, wind up to 20 m/s \\(drag coefficient 0.002, air 1.225 kg/m3\\)"
        CHECK ${check_sg} channel --mode uniform --depth 2 --manning 0.03 --wind 12 -16
              --drag 0.002 --rtol 1e-11 --rtol-eps 2048)
endforeach()
# Other densities: air 1.3 kg/m3, water 1025 kg/m3.
flume_add_regtest(surge_wind_friction_densities NPROCS 1
    INPUTS ${sg_dir}/inputs_channel
    ARGS flume.stop_time=60000 flume.surge.wind=-9\ 3 flume.surge.drag_coefficient=0.0015
         flume.surge.air_density=1.3 flume.surge.water_density=1025
    CHECK ${check_sg} channel --mode uniform --depth 2 --manning 0.03 --wind -9 3
          --drag 0.0015 --air 1.3 --water 1025 --rtol ${sg_rtol_balance})

# --- A pressure gradient against friction -------------------------------------
# The same channel under a pressure that falls by 1 Pa/m along (0.6, -0.8):
# the water runs down the gradient as down a bed of slope 1 / (1000 g), at
# the Manning discharge h^(5/3) sqrt(S) / n = 1.068474 m2/s. Second order:
# within 7e-14 (200 eps of |q|; 380 eps in single precision, the rounding
# of the balance above): --rtol-eps adds 2048 eps. First order: within
# 9.6e-5, the error of the bed-slope term of that scheme on a plane.
flume_add_regtest(surge_pressure_friction_order1 NPROCS 2
    INPUTS ${sg_dir}/inputs_channel
    ARGS flume.order=1 flume.surge.pressure_gradient=-0.6\ 0.8
    CHECK ${check_sg} channel --mode uniform --depth 2 --manning 0.03 --gradient -0.6 0.8
          --rtol 2e-4)
flume_add_regtest(surge_pressure_friction_order2 NPROCS 2
    INPUTS ${sg_dir}/inputs_channel
    ARGS flume.order=2 flume.surge.pressure_gradient=-0.6\ 0.8
    CHECK ${check_sg} channel --mode uniform --depth 2 --manning 0.03 --gradient -0.6 0.8
          --rtol 1e-11 --rtol-eps 2048)
# Wind and pressure together, second order, with gravity 3.7 m/s2, air of
# 1.3 kg/m3 and water of 1025 kg/m3. Within 1.3e-12 in double precision and
# 19 eps of |q| in single: --rtol-eps adds 256 eps.
flume_add_regtest(surge_wind_pressure_friction NPROCS 3
    INPUTS ${sg_dir}/inputs_channel
    ARGS flume.order=2 flume.gravity=3.7 flume.surge.pressure_gradient=0.2\ 0.1
         flume.surge.wind=25\ 10 flume.surge.drag_coefficient=0.003
         flume.surge.air_density=1.3 flume.surge.water_density=1025
    CHECK ${check_sg} channel --mode uniform --depth 2 --manning 0.03 --gradient 0.2 0.1
          --wind 25 10 --drag 0.003 --gravity 3.7 --air 1.3 --water 1025 --rtol 1e-11
          --rtol-eps 256)

# --- Tables in time -----------------------------------------------------------
# The channel without friction, to 500 s. Tests/Surge/wind_turn.txt: the
# wind from 50 s to 400 s (held before and after). The discharge is the
# integral of the stress, exact for the table whatever the steps: within
# 1e-12, with step and with linear interpolation. The rounding of the sum is
# below 10 eps of |q| in both precisions: --rtol-eps adds 64 eps.
foreach(mode step linear)
    flume_add_regtest(surge_table_wind_${mode} NPROCS 2
        INPUTS ${sg_dir}/inputs_channel
        ARGS flume.friction.manning=0 flume.stop_time=500 flume.surge.file=${sg_dir}/wind_turn.txt
             flume.surge.interpolation=${mode} flume.surge.drag_coefficient=0.002
        OUTPUT "FLUME: surge: table from [^ ]*wind_turn.txt, ${mode} in time, wind up to 14\\.4222"
        CHECK ${check_sg} channel --mode uniform --depth 2 --table ${sg_dir}/wind_turn.txt
              --interpolation ${mode} --drag 0.002 --rtol 1e-12 --rtol-eps 64)
endforeach()
# The default interpolation is linear.
flume_add_regtest(surge_table_wind_default NPROCS 1
    INPUTS ${sg_dir}/inputs_channel
    ARGS flume.friction.manning=0 flume.stop_time=500 flume.surge.file=${sg_dir}/wind_turn.txt
         flume.surge.drag_coefficient=0.002
    CHECK ${check_sg} channel --mode uniform --depth 2 --table ${sg_dir}/wind_turn.txt
          --interpolation linear --drag 0.002 --rtol ${sg_rtol_impulse})
# Tests/Surge/storm.txt: wind and a pressure gradient that changes sign,
# held or linear between the lines. The stress and the pressure gradient of
# a step are the means of the table over the step, so the discharge is the
# integral: within 2e-15 at second order, and within 3e-6 at first order,
# the error of the bed-slope term of that scheme on a plane.
# The gradients of 0.01-0.04 Pa/m drop the head by 1e-5 to 4e-5 m over a
# cell, on a surface 2 m above the bed that rounds by eps x 2 m. Second
# order: within 150 eps of |q| in both precisions; --rtol-eps adds 1024
# eps. First order: within 3700 eps of |q| in single precision (3.3e-4,
# against the 3e-6 above); --rtol-eps adds 16384 eps (2e-3 in single
# precision, 3.6e-12 in double).
set(sg_rtol_storm_1 1e-5)
set(sg_rtol_storm_2 1e-11)
set(sg_rtol_eps_storm_1 16384)
set(sg_rtol_eps_storm_2 1024)
foreach(o 1 2)
    foreach(mode step linear)
        flume_add_regtest(surge_table_storm_${mode}_order${o} NPROCS 2
            INPUTS ${sg_dir}/inputs_channel
            ARGS flume.order=${o} flume.friction.manning=0 flume.stop_time=500
                 flume.surge.file=${sg_dir}/storm.txt flume.surge.interpolation=${mode}
                 flume.surge.drag_coefficient=0.002
            CHECK ${check_sg} channel --mode uniform --depth 2 --table ${sg_dir}/storm.txt
                  --interpolation ${mode} --drag 0.002 --rtol ${sg_rtol_storm_${o}}
                  --rtol-eps ${sg_rtol_eps_storm_${o}})
    endforeach()
endforeach()

# --- Wind setup in a closed basin ---------------------------------------------
# Tests/Surge/inputs_setup: 1600 m of water 2 m deep between walls, a wind
# stress that rises over 3612 s to that of 20 m/s. At 12000 s the surface is
# the closed form h^2 = C + 2 T x / g, a rise of 7.99 cm from end to end:
# within 0.09 % of the rise at first order and 0.08 % at second, the water
# slower than 1.9 mm/s. 3612 s is five periods of the longest wave between
# the walls (722.5 s): a rise over 5.5 periods leaves a wave of 2 % of the
# rise, which the friction damps slowly at second order.
foreach(o 1 2)
    flume_add_regtest(surge_setup_order${o} NPROCS 2
        INPUTS ${sg_dir}/inputs_setup
        ARGS flume.order=${o} flume.surge.file=${sg_dir}/wind_ramp.txt
        CHECK ${check_sg} setup --mode setup --depth 2 --table ${sg_dir}/wind_ramp.txt
              --drag 0.002 --rtol 0.004 --speed 0.01)
    if(TEST surge_setup_order${o})
        set_tests_properties(surge_setup_order${o} PROPERTIES TIMEOUT 300)
    endif()
endforeach()

# --- Restart ------------------------------------------------------------------
# Tests/Restart/inputs_first_order with the wind and the pressure gradient of
# Tests/Surge/gusts.txt: the restart from the checkpoint of step 300, on the
# same and on another rank count and boxes, gives every plotfile of the run
# without a break to the last bit. The tables depend on the time only.
set(sg_restart flume.surge.file=${sg_dir}/gusts.txt flume.surge.drag_coefficient=0.002)
flume_add_regtest(surge_restart_reference NPROCS 1
    INPUTS ${rs_first}
    ARGS ${sg_restart} flume.check_int=300
    OUTPUT "FLUME: sources: [a-z_, ]*wind_stress, manning_friction"
    CHECK ${check_rs} --expect chk00300 chk00600)
if(TEST surge_restart_reference)
    set_tests_properties(surge_restart_reference PROPERTIES
                         FIXTURES_SETUP surge_restart_reference)
endif()
flume_add_restart_test(surge_restart_np1 REFERENCE surge_restart_reference
    INPUTS ${rs_first}
    FIRST_NPROCS 1 RESTART_NPROCS 1
    FIRST_ARGS ${sg_restart} flume.check_int=300 flume.max_step=450
    RESTART_ARGS ${sg_restart} flume.check_int=300 flume.restart=chk00300
    CHECK_ARGS --gauges 0 --rewound)
flume_add_restart_test(surge_restart_np2_np1_boxes_8
    REFERENCE surge_restart_reference INPUTS ${rs_first}
    FIRST_NPROCS 2 RESTART_NPROCS 1
    FIRST_ARGS ${sg_restart} flume.check_int=300 flume.max_step=450
    RESTART_ARGS ${sg_restart} flume.restart=chk00300 flume.max_grid_size=8
    CHECK_ARGS --gauges 0 --rewound --balance-rtol 1e-14)
# The same at second order (784 steps), where the pressure gradient is taken
# at both ends of each step.
flume_add_regtest(surge_restart_order2_reference NPROCS 1
    INPUTS ${rs_first}
    ARGS flume.order=2 ${sg_restart} flume.check_int=300
    CHECK ${check_rs} --expect chk00300 chk00600 chk00784)
if(TEST surge_restart_order2_reference)
    set_tests_properties(surge_restart_order2_reference PROPERTIES
                         FIXTURES_SETUP surge_restart_order2_reference)
endif()
flume_add_restart_test(surge_restart_order2_np2_np3
    REFERENCE surge_restart_order2_reference INPUTS ${rs_first}
    FIRST_NPROCS 2 RESTART_NPROCS 3
    FIRST_ARGS flume.order=2 ${sg_restart} flume.check_int=300 flume.max_step=450
    RESTART_ARGS flume.order=2 ${sg_restart} flume.check_int=300 flume.restart=chk00300
    CHECK_ARGS --gauges 0 --rewound --balance-rtol 1e-14)

# --- Wind and pressure grids --------------------------------------------------
# flume.surge.wind_grids and flume.surge.pressure_grids: the grids and index
# files are in Tests/Surge/grids, written by Tests/Surge/make_surge_grids.py.
set(sgg ${sg_dir}/grids)
# Still water under a low over the centre of Tests/Surge/inputs_rest_grids,
# p = 100000 + rho_w g k r^2 with k = 2e-4 1/m, on a grid whose cell centres
# are those of the solver: the surface 0.4 - k r^2 is at rest, with a shore,
# on 3 ranks and 8 boxes, both orders.
foreach(o 1 2)
    flume_add_regtest(surge_grid_rest_bowl_order${o} NPROCS 3
        INPUTS ${sg_dir}/inputs_rest_grids
        ARGS flume.order=${o} flume.surge.pressure_grids=${sgg}/pressure_bowl.txt
             flume.init.surface_curvature=-2e-4
        OUTPUT "FLUME: surge: air pressure from 1 grid\\(s\\) of [^ ]*pressure_bowl\\.txt, linear in time, from 100003\\.92[0-9]* to 106[0-9.]* Pa, water 1000 kg/m3"
        NO_OUTPUT "FLUME: surge: constant"
        CHECK ${check_sg} rest --mode rest --level 0.4 --curvature=-2e-4)
    # The gradient of surge_rest_order<o> (49.05 and -19.62 Pa/m) as a grid of
    # 10 m cells offset from the solver's: bilinear interpolation gives the
    # plane, and the surface of that test is at rest.
    flume_add_regtest(surge_grid_rest_plane_order${o} NPROCS 3
        INPUTS ${sg_dir}/inputs_rest_grids
        ARGS flume.order=${o} flume.surge.pressure_grids=${sgg}/pressure_plane.txt
             flume.init.surface_slope=-0.005\ 0.002
        CHECK ${check_sg} rest --mode rest --level 0.4 --gradient 49.05 -19.62)
endforeach()
# The same plane under a pressure that is the same in every cell and changes
# in time (-2000 Pa at 0 s, 0 at 40 s, +1500 Pa at 120 s): still at rest.
# Each step takes the mean of the grids over the step, which must keep the
# plane; a head that is not divided by the length of the step tilts it.
foreach(mode step linear)
    flume_add_regtest(surge_grid_rest_drift_${mode} NPROCS 2
        INPUTS ${sg_dir}/inputs_rest_grids
        ARGS flume.order=2 flume.surge.pressure_grids=${sgg}/pressure_drift.txt
             flume.surge.interpolation=${mode} flume.init.surface_slope=-0.005\ 0.002
        OUTPUT "FLUME: surge: air pressure from 3 grid\\(s\\) of [^ ]*pressure_drift\\.txt, ${mode} in time"
        CHECK ${check_sg} rest --mode rest --level 0.4 --gradient 49.05 -19.62)
endforeach()
# A plane of pressure whose gradient swings in time (pressure_swing: 49.05
# -19.62, then -30 25 at 15 s, then 10 40 at 30 s, Pa/m), and the same
# gradients as a table of flume.surge.file (pressure_swing_table.txt): the
# water sloshes between the walls, and the grids give the plotfile of the
# table to 1e-12 of each quantity (2e-15 measured) on other ranks. Both take
# the mean of the step of the head; a head taken at the start of the step
# differs by the order of the step.
foreach(mode step linear)
    flume_add_regtest(surge_grid_swing_table_${mode} NPROCS 2
        INPUTS ${sg_dir}/inputs_rest_grids
        ARGS flume.order=2 flume.init.surface_slope=-0.005\ 0.002
             flume.surge.file=${sgg}/pressure_swing_table.txt flume.surge.drag_coefficient=0.002
             flume.surge.interpolation=${mode}
        CHECK ${check_rs} --expect rest00200)
    if(TEST surge_grid_swing_table_${mode})
        set_tests_properties(surge_grid_swing_table_${mode} PROPERTIES
                             FIXTURES_SETUP surge_grid_swing_table_${mode})
    endif()
    flume_add_regtest(surge_grid_swing_${mode} NPROCS 3
        INPUTS ${sg_dir}/inputs_rest_grids
        ARGS flume.order=2 flume.init.surface_slope=-0.005\ 0.002
             flume.surge.pressure_grids=${sgg}/pressure_swing.txt flume.surge.interpolation=${mode}
        CHECK ${check_sg} rest --mode match --rtol ${sg_rtol_impulse}
              --reference ${FLUME_TEST_RUN_DIR}/surge_grid_swing_table_${mode})
    if(TEST surge_grid_swing_${mode})
        set_tests_properties(surge_grid_swing_${mode} PROPERTIES
                             FIXTURES_REQUIRED surge_grid_swing_table_${mode})
    endif()
endforeach()
# A dry bed under the low and a wind that varies in space: nothing moves.
flume_add_regtest(surge_grid_dry NPROCS 2
    INPUTS ${sg_dir}/inputs_rest_grids
    ARGS flume.init.surface_elevation=-5 flume.max_dt=0.5
         flume.surge.pressure_grids=${sgg}/pressure_bowl.txt
         flume.surge.wind_grids=${sgg}/wind_shear_x.txt flume.surge.drag_coefficient=0.002
         flume.friction.manning=0.03
    OUTPUT "FLUME: sources: wind_stress, manning_friction"
    CHECK ${check_sg} rest --mode rest --level -5 --curvature=-2e-4)
# Tests/Surge/inputs_channel under a wind that varies across the channel:
# W_x = -20 + 0.5 y (wind_shear_x, from -17.5 to 17.5 m/s over the rows) or
# W_y = 4 + 0.1 x (wind_shear_y, from 4.5 to 19.5 m/s over the columns), on
# grids of 20 m cells offset from the solver's 10 m cells. No water crosses
# the rows (columns), so each holds the friction balance of its own stress,
# up to 0.73 m2/s in size. The row of the weakest wind gets there last: at
# 100000 s each is within 1e-11 of the largest (5.6e-12 measured).
# The speed is printed from the stress in the precision of the build:
# 17.49999959 and 19.50000007 in single precision.
set(sg_speed_x "17\\.(5|49999[0-9]*|50000[0-9]*)")
set(sg_speed_y "19\\.(5|49999[0-9]*|50000[0-9]*)")
foreach(dir x y)
    foreach(o 1 2)
        flume_add_regtest(surge_grid_shear_${dir}_order${o} NPROCS 2
            INPUTS ${sg_dir}/inputs_channel
            ARGS flume.order=${o} flume.surge.wind_grids=${sgg}/wind_shear_${dir}.txt
                 flume.surge.drag_coefficient=0.002 flume.stop_time=100000
            OUTPUT "FLUME: surge: wind from 1 grid pair\\(s\\) of [^ ]*wind_shear_${dir}\\.txt, linear in time, up to ${sg_speed_${dir}} m/s \\(drag coefficient 0\\.002, air 1\\.225 kg/m3\\), water 1000 kg/m3"
            CHECK ${check_sg} channel --mode field --depth 2 --manning 0.03 --drag 0.002
                  --fields ${sgg}/wind_shear_${dir}_fields.txt --rtol ${sg_rtol_balance})
    endforeach()
endforeach()
# Three frames of W_x linear in y (wind_frames), without friction, to 500 s:
# each row gains the integral of its stress, exact for the frames whatever
# the steps, with step and with linear interpolation.
foreach(mode step linear)
    flume_add_regtest(surge_grid_frames_${mode} NPROCS 3
        INPUTS ${sg_dir}/inputs_channel
        ARGS flume.friction.manning=0 flume.stop_time=500
             flume.surge.wind_grids=${sgg}/wind_frames.txt flume.surge.interpolation=${mode}
             flume.surge.drag_coefficient=0.002
        CHECK ${check_sg} channel --mode field --depth 2 --drag 0.002 --interpolation ${mode}
              --fields ${sgg}/wind_frames_fields.txt --rtol ${sg_rtol_impulse})
    # The wind of Tests/Surge/wind_turn.txt, the same in every cell, as grids:
    # the closed form of the table (surge_table_wind_<mode>).
    flume_add_regtest(surge_grid_turn_${mode} NPROCS 2
        INPUTS ${sg_dir}/inputs_channel
        ARGS flume.friction.manning=0 flume.stop_time=500
             flume.surge.wind_grids=${sgg}/wind_turn_grids.txt
             flume.surge.interpolation=${mode} flume.surge.drag_coefficient=0.002
        CHECK ${check_sg} channel --mode uniform --depth 2 --table ${sg_dir}/wind_turn.txt
              --interpolation ${mode} --drag 0.002 --rtol ${sg_rtol_impulse})
endforeach()
# The wind of flume.surge.wind with a pressure grid that is the same in every
# cell, on the periodic channel: the pressure moves no water, and the wind
# balances the friction as in surge_wind_friction_order2.
# The range on the line is taken back from the head (p - 101325) / (rho_w g)
# held in the precision of the build: in single precision 100000 Pa comes
# back as 99999.99997 Pa (3e-10 of it).
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(sg_p_flat "(100000|99999\\.9999[0-9]*)")
else()
    set(sg_p_flat "100000")
endif()
flume_add_regtest(surge_grid_mixed NPROCS 3
    INPUTS ${sg_dir}/inputs_channel
    ARGS flume.order=2 flume.surge.wind=12\ -16 flume.surge.drag_coefficient=0.002
         flume.surge.pressure_grids=${sgg}/pressure_flat_channel.txt
    # One expression: the two lines in the order the run prints them.
    OUTPUT "FLUME: surge: constant, wind up to 20 m/s[\\s\\S]*FLUME: surge: air pressure from 1 grid\\(s\\) of [^ ]*pressure_flat_channel\\.txt, linear in time, from ${sg_p_flat} to ${sg_p_flat} Pa"
    CHECK ${check_sg} channel --mode uniform --depth 2 --manning 0.03 --wind 12 -16
          --drag 0.002 --rtol ${sg_rtol_balance})
# Both grids at once, on the channel made a wall in y: a wind of 12 m/s along
# x (wind_along_x) and a pressure rising 98.1 Pa/m in y (pressure_rise_y).
# The surface tilts by -0.01 in y and is at rest across the rows, from 2.4 m
# to 1.6 m of water, and each row holds the friction balance of the wind in
# its own depth: without the pressure the rows would hold one discharge,
# without the wind none.
foreach(o 1 2)
    flume_add_regtest(surge_grid_both_order${o} NPROCS 3
        INPUTS ${sg_dir}/inputs_channel
        ARGS flume.order=${o} flume.periodic=1\ 0 flume.stop_time=100000
             flume.init.surface_slope=0\ -0.01
             flume.surge.wind_grids=${sgg}/wind_along_x.txt flume.surge.drag_coefficient=0.002
             flume.surge.pressure_grids=${sgg}/pressure_rise_y.txt
        OUTPUT "FLUME: surge: wind from 1 grid pair\\(s\\) of [^ ]*wind_along_x\\.txt[\\s\\S]*FLUME: surge: air pressure from 1 grid\\(s\\) of [^ ]*pressure_rise_y\\.txt"
        CHECK ${check_sg} channel --mode field --depth 2 --gradient 0 98.1 --manning 0.03
              --drag 0.002 --fields ${sgg}/wind_along_x_fields.txt --rtol ${sg_rtol_balance})
endforeach()
# Order 2 runs about 9 to 15 s in the Release jobs of the CI and 96 s to
# beyond 120 s in the Debug job (two timeouts on Nov 30; order 1 takes 28 to
# 48 s there), against the 120 s that flume_add_regtest allows. It gets 300 s,
# as do surge_grid_shear_{x,y}_order2: 93 s in the Debug job on Dec 6 and
# a timeout at 120 s in the next run.
foreach(t surge_grid_both_order2 surge_grid_shear_x_order2 surge_grid_shear_y_order2)
    if(TEST ${t})
        set_tests_properties(${t} PROPERTIES TIMEOUT 300)
    endif()
endforeach()
# Restart under wind and pressure grids that vary in x, y and time
# (restart_wind, restart_pressure) on Tests/Restart/inputs_first_order: the
# restart from step 300 gives every plotfile of the run without a break to
# the last bit, on the same and on other rank counts and boxes.
set(sgg_restart flume.surge.wind_grids=${sgg}/restart_wind.txt
    flume.surge.pressure_grids=${sgg}/restart_pressure.txt flume.surge.drag_coefficient=0.002)
flume_add_regtest(surge_grid_restart_reference NPROCS 1
    INPUTS ${rs_first}
    ARGS ${sgg_restart} flume.check_int=300
    OUTPUT "FLUME: sources: [a-z_, ]*wind_stress, manning_friction"
    CHECK ${check_rs} --expect chk00300 chk00600)
if(TEST surge_grid_restart_reference)
    set_tests_properties(surge_grid_restart_reference PROPERTIES
                         FIXTURES_SETUP surge_grid_restart_reference)
endif()
flume_add_restart_test(surge_grid_restart_np1 REFERENCE surge_grid_restart_reference
    INPUTS ${rs_first}
    FIRST_NPROCS 1 RESTART_NPROCS 1
    FIRST_ARGS ${sgg_restart} flume.check_int=300 flume.max_step=450
    RESTART_ARGS ${sgg_restart} flume.check_int=300 flume.restart=chk00300
    CHECK_ARGS --gauges 0 --rewound)
flume_add_restart_test(surge_grid_restart_np2_np3_boxes_8
    REFERENCE surge_grid_restart_reference INPUTS ${rs_first}
    FIRST_NPROCS 2 RESTART_NPROCS 3
    FIRST_ARGS ${sgg_restart} flume.check_int=300 flume.max_step=450
    RESTART_ARGS ${sgg_restart} flume.restart=chk00300 flume.max_grid_size=8
    CHECK_ARGS --gauges 0 --rewound --balance-rtol 1e-14)

# --- Inputs that abort ---------------------------------------------------------
set(sg_wind flume.surge.wind=10\ 0 flume.surge.drag_coefficient=0.002)
flume_add_abort_test(abort_surge_wind_one_value
    EXPECT "flume\\.surge\\.wind needs exactly 2 values \\(x and y\\); it has 1"
    ARGS ${ok} flume.surge.wind=10 flume.surge.drag_coefficient=0.002)
flume_add_abort_test(abort_surge_wind_nan
    EXPECT "flume\\.surge\\.wind must be finite in x and y"
    ARGS ${ok} flume.surge.wind=10\ nan flume.surge.drag_coefficient=0.002)
flume_add_abort_test(abort_surge_wind_large
    EXPECT "flume\\.surge\\.wind must be >= -200 and <= 200 \\(m/s\\) in x and y; it is -200\\.5 in y"
    ARGS ${ok} flume.surge.wind=10\ -200.5 flume.surge.drag_coefficient=0.002)
flume_add_abort_test(abort_surge_pressure_gradient_three_values
    EXPECT "flume\\.surge\\.pressure_gradient needs exactly 2 values \\(x and y\\); it has 3"
    ARGS ${ok} flume.surge.pressure_gradient=1\ 2\ 3)
flume_add_abort_test(abort_surge_pressure_gradient_inf
    EXPECT "flume\\.surge\\.pressure_gradient must be finite in x and y"
    ARGS ${ok} flume.surge.pressure_gradient=inf\ 0)
flume_add_abort_test(abort_surge_pressure_gradient_large
    EXPECT "flume\\.surge\\.pressure_gradient must be >= -100 and <= 100 \\(Pa/m\\) in x and y; it is 100\\.25 in x"
    ARGS ${ok} flume.surge.pressure_gradient=100.25\ 0)
flume_add_abort_test(abort_surge_file_with_wind
    EXPECT "flume\\.surge\\.file cannot be used with flume\\.surge\\.wind: the file gives the wind at every time"
    ARGS ${ok} ${sg_wind} flume.surge.file=${sg_dir}/storm.txt)
flume_add_abort_test(abort_surge_file_with_pressure_gradient
    EXPECT "flume\\.surge\\.file cannot be used with flume\\.surge\\.pressure_gradient: the file gives the pressure gradient at every time"
    ARGS ${ok} flume.surge.pressure_gradient=1\ 0 flume.surge.file=${sg_dir}/storm.txt
         flume.surge.drag_coefficient=0.002)
flume_add_abort_test(abort_surge_interpolation_without_file
    EXPECT "flume\\.surge\\.interpolation is read only with flume\\.surge\\.file, flume\\.surge\\.wind_grids or flume\\.surge\\.pressure_grids"
    ARGS ${ok} ${sg_wind} flume.surge.interpolation=linear)
flume_add_abort_test(abort_surge_interpolation_unknown
    EXPECT "flume\\.surge\\.interpolation must be step or linear; it is cubic"
    ARGS ${ok} flume.surge.file=${sg_dir}/storm.txt flume.surge.drag_coefficient=0.002
         flume.surge.interpolation=cubic)
flume_add_abort_test(abort_surge_drag_coefficient_missing_wind
    EXPECT "flume\\.surge\\.drag_coefficient is required with flume\\.surge\\.wind, flume\\.surge\\.file, flume\\.surge\\.wind_grids or flume\\.surge\\.erf_wind = 1"
    ARGS ${ok} flume.surge.wind=10\ 0)
flume_add_abort_test(abort_surge_drag_coefficient_missing_file
    EXPECT "flume\\.surge\\.drag_coefficient is required with flume\\.surge\\.wind, flume\\.surge\\.file, flume\\.surge\\.wind_grids or flume\\.surge\\.erf_wind = 1"
    ARGS ${ok} flume.surge.file=${sg_dir}/storm.txt)
flume_add_abort_test(abort_surge_drag_coefficient_zero
    EXPECT "flume\\.surge\\.drag_coefficient must be > 0 and <= 0\\.1; it is 0"
    ARGS ${ok} flume.surge.wind=10\ 0 flume.surge.drag_coefficient=0)
flume_add_abort_test(abort_surge_drag_coefficient_large
    EXPECT "flume\\.surge\\.drag_coefficient must be > 0 and <= 0\\.1; it is 0\\.125"
    ARGS ${ok} flume.surge.wind=10\ 0 flume.surge.drag_coefficient=0.125)
flume_add_abort_test(abort_surge_drag_coefficient_nan
    EXPECT "flume\\.surge\\.drag_coefficient must be finite"
    ARGS ${ok} flume.surge.wind=10\ 0 flume.surge.drag_coefficient=nan)
flume_add_abort_test(abort_surge_drag_coefficient_without_wind
    EXPECT "flume\\.surge\\.drag_coefficient is read only with flume\\.surge\\.wind, flume\\.surge\\.file, flume\\.surge\\.wind_grids or flume\\.surge\\.erf_wind = 1"
    ARGS ${ok} flume.surge.pressure_gradient=1\ 0 flume.surge.drag_coefficient=0.002)
flume_add_abort_test(abort_surge_drag_coefficient_alone
    EXPECT "flume\\.surge\\.drag_coefficient is read only with flume\\.surge\\.wind, flume\\.surge\\.file, flume\\.surge\\.wind_grids or flume\\.surge\\.erf_wind = 1"
    ARGS ${ok} flume.surge.drag_coefficient=0.002)
flume_add_abort_test(abort_surge_air_density_zero
    EXPECT "flume\\.surge\\.air_density must be > 0 and <= 10 \\(kg/m3\\); it is 0"
    ARGS ${ok} ${sg_wind} flume.surge.air_density=0)
flume_add_abort_test(abort_surge_air_density_large
    EXPECT "flume\\.surge\\.air_density must be > 0 and <= 10 \\(kg/m3\\); it is 10\\.5"
    ARGS ${ok} ${sg_wind} flume.surge.air_density=10.5)
flume_add_abort_test(abort_surge_air_density_without_wind
    EXPECT "flume\\.surge\\.air_density is read only with flume\\.surge\\.wind, flume\\.surge\\.file, flume\\.surge\\.wind_grids, flume\\.surge\\.erf_wind = 1 or flume\\.surge\\.erf_pressure = 1"
    ARGS ${ok} flume.surge.pressure_gradient=1\ 0 flume.surge.air_density=1.2)
flume_add_abort_test(abort_surge_water_density_small
    EXPECT "flume\\.surge\\.water_density must be >= 500 and <= 2000 \\(kg/m3\\); it is 499\\.5"
    ARGS ${ok} ${sg_wind} flume.surge.water_density=499.5)
flume_add_abort_test(abort_surge_water_density_large
    EXPECT "flume\\.surge\\.water_density must be >= 500 and <= 2000 \\(kg/m3\\); it is 2000\\.5"
    ARGS ${ok} ${sg_wind} flume.surge.water_density=2000.5)
flume_add_abort_test(abort_surge_water_density_inf
    EXPECT "flume\\.surge\\.water_density must be finite"
    ARGS ${ok} ${sg_wind} flume.surge.water_density=inf)
flume_add_abort_test(abort_surge_water_density_alone
    EXPECT "flume\\.surge\\.water_density is read only with flume\\.surge\\.wind, flume\\.surge\\.pressure_gradient, flume\\.surge\\.file, flume\\.surge\\.wind_grids, flume\\.surge\\.pressure_grids, flume\\.surge\\.erf_wind = 1 or flume\\.surge\\.erf_pressure = 1"
    ARGS ${ok} flume.surge.water_density=1025)
flume_add_abort_test(abort_surge_file_empty_name
    EXPECT "flume\\.surge\\.file must not be empty: the name of a table"
    ARGS ${ok} "flume.surge.file=\"\"" flume.surge.drag_coefficient=0.002)
flume_add_abort_test(abort_surge_file_not_found
    EXPECT "flume\\.surge\\.file \\([^)]*no_such_file\\.txt\\): the file cannot be opened"
    ARGS ${ok} flume.surge.file=${sg_dir}/bad/no_such_file.txt flume.surge.drag_coefficient=0.002)
set(sbad "flume\\.surge\\.file \\([^)]*\\)")
set(slayout "a time in s, the wind in x in m/s, the wind in y in m/s, the pressure gradient in x in Pa/m, the pressure gradient in y in Pa/m")
foreach(case
        "four_items|, line 2: a line holds 5 numbers, ${slayout}; it holds 4 item\\(s\\)"
        "six_items|, line 3: a line holds 5 numbers, ${slayout}; it holds 6 item\\(s\\)"
        "time_not_a_number|, line 3: the time must be a finite number; it is \"sixty\""
        "wind_nan|, line 3: the wind in y must be a finite number; it is \"nan\""
        "wind_hex|, line 3: the wind in y must be a finite number; it is \"0x2\""
        "wind_large|, line 3: the wind in y must be >= -200 and <= 200 m/s; it is -250"
        "gradient_large|, line 3: the pressure gradient in y must be >= -100 and <= 100 Pa/m; it is 101"
        "gradient_inf|, line 3: the pressure gradient in x must be a finite number; it is \"inf\""
        "not_increasing|, line 4: the time must be above the time of the entry before \\(60 s\\); it is 30"
        "empty|: the file holds no entry: it needs at least one line with ${slayout}")
    # The file, then the message, which may hold a ";" (a list split would
    # drop what follows it).
    string(REGEX MATCH "^([^|]*)[|](.*)$" pair "${case}")
    set(file "${CMAKE_MATCH_1}")
    set(expect "${CMAKE_MATCH_2}")
    flume_add_abort_test(abort_surge_file_${file} EXPECT "${sbad}${expect}"
        ARGS ${ok} flume.surge.file=${sg_dir}/bad/${file}.txt flume.surge.drag_coefficient=0.002)
endforeach()
flume_add_abort_test(abort_surge_file_directory
    EXPECT "flume\\.surge\\.file \\([^)]*bad\\): the path is not a regular file"
    ARGS ${ok} flume.surge.file=${sg_dir}/bad flume.surge.drag_coefficient=0.002)
flume_add_abort_test(abort_surge_file_two_names
    EXPECT "flume\\.surge\\.file needs exactly 1 value; it has 2"
    ARGS ${ok} flume.surge.file=a.txt\ b.txt flume.surge.drag_coefficient=0.002)
flume_add_abort_test(abort_surge_drag_coefficient_negative
    EXPECT "flume\\.surge\\.drag_coefficient must be > 0 and <= 0\\.1; it is -0\\.002"
    ARGS ${ok} flume.surge.wind=10\ 0 flume.surge.drag_coefficient=-0.002)
flume_add_abort_test(abort_surge_drag_coefficient_two_values
    EXPECT "flume\\.surge\\.drag_coefficient needs exactly 1 value; it has 2"
    ARGS ${ok} flume.surge.wind=10\ 0 flume.surge.drag_coefficient=0.002\ 0.003)
flume_add_abort_test(abort_surge_air_density_nan
    EXPECT "flume\\.surge\\.air_density must be finite"
    ARGS ${ok} ${sg_wind} flume.surge.air_density=nan)
flume_add_abort_test(abort_surge_air_density_alone
    EXPECT "flume\\.surge\\.air_density is read only with flume\\.surge\\.wind, flume\\.surge\\.file, flume\\.surge\\.wind_grids, flume\\.surge\\.erf_wind = 1 or flume\\.surge\\.erf_pressure = 1"
    ARGS ${ok} flume.surge.air_density=1.2)
flume_add_abort_test(abort_surge_air_density_two_values
    EXPECT "flume\\.surge\\.air_density needs exactly 1 value; it has 2"
    ARGS ${ok} ${sg_wind} flume.surge.air_density=1.2\ 1.3)
flume_add_abort_test(abort_surge_water_density_two_values
    EXPECT "flume\\.surge\\.water_density needs exactly 1 value; it has 2"
    ARGS ${ok} ${sg_wind} flume.surge.water_density=1000\ 1025)
flume_add_abort_test(abort_surge_interpolation_two_values
    EXPECT "flume\\.surge\\.interpolation needs exactly 1 value; it has 2"
    ARGS ${ok} flume.surge.file=${sg_dir}/storm.txt flume.surge.drag_coefficient=0.002
         flume.surge.interpolation=step\ linear)
# The pressure head is added to the bed elevation: a rise per cell near the
# rounding of a bed with a high datum stops the run (1e-8 Pa/m is 1e-12 m per
# cell of 1 m; a bed at 1000 m holds 2.2e-11 m in double precision).
flume_add_abort_test(abort_surge_pressure_gradient_not_resolved
    EXPECT "flume\\.surge\\.pressure_gradient \\(or the table of flume\\.surge\\.file\\): the pressure head rises by at most [0-9.e-]* m per cell in y; it must rise by [0-9.e-]* m or more, 100 times the rounding of the bed elevation, which is up to 1000 m in size"
    ARGS ${ok} flume.bed.elevation=1000 flume.init.surface_elevation=1001
         flume.surge.pressure_gradient=0\ 1e-8)
# --- Grids that abort ----------------------------------------------------------
set(sgw flume.surge.wind_grids=${sgg}/ok_wind.txt flume.surge.drag_coefficient=0.002)
set(sgp flume.surge.pressure_grids=${sgg}/ok_pressure.txt)
flume_add_abort_test(abort_surge_wind_grids_with_wind
    EXPECT "flume\\.surge\\.wind_grids cannot be used with flume\\.surge\\.wind: the grids give the wind in every cell"
    ARGS ${ok} ${sgw} flume.surge.wind=1\ 0)
flume_add_abort_test(abort_surge_wind_grids_with_file
    EXPECT "flume\\.surge\\.wind_grids cannot be used with flume\\.surge\\.file: the file gives the wind at every time"
    ARGS ${ok} ${sgw} flume.surge.file=${sg_dir}/storm.txt)
flume_add_abort_test(abort_surge_pressure_grids_with_gradient
    EXPECT "flume\\.surge\\.pressure_grids cannot be used with flume\\.surge\\.pressure_gradient: the grids give the pressure in every cell"
    ARGS ${ok} ${sgp} flume.surge.pressure_gradient=1\ 0)
flume_add_abort_test(abort_surge_pressure_grids_with_file
    EXPECT "flume\\.surge\\.pressure_grids cannot be used with flume\\.surge\\.file: the file gives the pressure gradient at every time"
    ARGS ${ok} ${sgp} flume.surge.file=${sg_dir}/storm.txt flume.surge.drag_coefficient=0.002)
flume_add_abort_test(abort_surge_drag_coefficient_missing_wind_grids
    EXPECT "flume\\.surge\\.drag_coefficient is required with flume\\.surge\\.wind, flume\\.surge\\.file, flume\\.surge\\.wind_grids or flume\\.surge\\.erf_wind = 1"
    ARGS ${ok} flume.surge.wind_grids=${sgg}/ok_wind.txt)
flume_add_abort_test(abort_surge_drag_coefficient_with_pressure_grids
    EXPECT "flume\\.surge\\.drag_coefficient is read only with flume\\.surge\\.wind, flume\\.surge\\.file, flume\\.surge\\.wind_grids or flume\\.surge\\.erf_wind = 1"
    ARGS ${ok} ${sgp} flume.surge.drag_coefficient=0.002)
flume_add_abort_test(abort_surge_wind_grids_empty_name
    EXPECT "flume\\.surge\\.wind_grids must not be empty: the name of an index of grids"
    ARGS ${ok} "flume.surge.wind_grids=\"\"" flume.surge.drag_coefficient=0.002)
flume_add_abort_test(abort_surge_pressure_grids_two_names
    EXPECT "flume\\.surge\\.pressure_grids needs exactly 1 value; it has 2"
    ARGS ${ok} flume.surge.pressure_grids=a.txt\ b.txt)
flume_add_abort_test(abort_surge_pressure_grids_not_found
    EXPECT "flume\\.surge\\.pressure_grids \\([^)]*no_such_index\\.txt\\): the file cannot be opened"
    ARGS ${ok} flume.surge.pressure_grids=${sgg}/no_such_index.txt)
set(sgbad "${sgg}/bad")
foreach(case
        "wind|wind_one_grid|, line 2: a line holds a time in s and the paths of two ESRI ASCII grids, of the wind in x and of the wind in y in m/s; it holds 2 item\\(s\\)"
        "pressure|pressure_two_grids|, line 2: a line holds a time in s and the path of an ESRI ASCII grid of the air pressure in Pa; it holds 3 item\\(s\\)"
        "pressure|not_increasing|, line 4: the time must be above the time of the entry before \\(60 s\\); it is 60"
        "pressure|empty|: the file holds no entry: it needs at least one line with a time in s and the path of an ESRI ASCII grid of the air pressure in Pa"
        "pressure|missing_grid|, entry 1 at 0 s: grid of the air pressure \\([^)]*no_such_grid\\.asc\\): the file cannot be opened"
        "wind|wind_large|, entry 2 at 30 s: grid of the wind in y \\([^)]*wind_large\\.asc\\): the wind must be >= -200 and <= 200 m/s; it is -250 in the cell whose west edge is at x = 4 and south edge at y = 4"
        "wind|wind_large_x|, entry 1 at 0 s: grid of the wind in x \\([^)]*wind_large_x\\.asc\\): the wind must be >= -200 and <= 200 m/s; it is 200\\.5 in the cell whose west edge is at x = -4 and south edge at y = -4"
        "wind|wind_nodata|, entry 1 at 0 s: grid of the wind in y \\([^)]*wind_nodata\\.asc\\).*NODATA"
        "pressure|pressure_high|, entry 1 at 0 s: grid of the air pressure \\([^)]*pressure_high\\.asc\\): the air pressure must be >= 80000 and <= 110000 Pa; it is 110000\\.5 in the cell whose west edge is at x = 4 and south edge at y = -4"
        "pressure|pressure_hpa|, entry 1 at 0 s: grid of the air pressure \\([^)]*pressure_hpa\\.asc\\): the air pressure must be >= 80000 and <= 110000 Pa; it is 1013\\.25 in the cell whose west edge is at x = -4 and south edge at y = -4"
        "pressure|pressure_nodata|, entry 1 at 0 s: grid of the air pressure \\([^)]*pressure_nodata\\.asc\\).*NODATA"
        "pressure|pressure_small|, entry 1 at 0 s: grid of the air pressure \\([^)]*pressure_small\\.asc\\).*does not hold the domain")
    # As for the table files: the message may hold a ";".
    string(REGEX MATCH "^([^|]*)[|]([^|]*)[|](.*)$" triple "${case}")
    set(kind "${CMAKE_MATCH_1}")
    set(file "${CMAKE_MATCH_2}")
    set(expect "${CMAKE_MATCH_3}")
    set(args flume.surge.${kind}_grids=${sgbad}/${file}.txt)
    if(kind STREQUAL "wind")
        list(APPEND args flume.surge.drag_coefficient=0.002)
    endif()
    flume_add_abort_test(abort_surge_${kind}_grids_${file}
        EXPECT "flume\\.surge\\.${kind}_grids \\([^)]*${file}\\.txt\\)${expect}"
        ARGS ${ok} ${args})
endforeach()
# The head of the grids rises by 1.02e-11 m per cell in y; a bed at 1000 m
# holds 2.2e-11 m in double precision.
flume_add_abort_test(abort_surge_pressure_grids_not_resolved
    EXPECT "flume\\.surge\\.pressure_grids: the pressure head rises by at most [0-9.e-]* m per cell in y; it must rise by [0-9.e-]* m or more, 100 times the rounding of the bed elevation, which is up to 1000 m in size"
    ARGS ${ok} flume.bed.elevation=1000 flume.init.surface_elevation=1001
         flume.surge.pressure_grids=${sgbad}/pressure_unresolved.txt)
flume_add_abort_test(abort_surge_key_misspelled
    EXPECT "Unknown key\\(s\\) in the flume namespace: flume\\.surge\\.winds "
    ARGS ${ok} flume.surge.winds=1\ 0)
