# ---------------------------------------------------------------------------
# The recovery of the Green-Ampt infiltration capacity between storms
# (flume.infiltration.green_ampt.recovery, Tests/GreenAmptRecovery/README.md).
# Included from Tests/CMakeLists.txt, which defines the functions and ${rok},
# after Tests/Infiltration/InfiltrationTests.cmake (check_inf and its decks),
# Tests/Restart/RestartTests.cmake (flume_add_restart_test, rs_abort),
# Tests/SoilWater/SoilWaterTests.cmake (check_sw and its decks) and
# Tests/Burn/BurnTests.cmake (burn_dir, burn_table).
#
# Tests/GreenAmptRecovery/check_green_ampt_recovery.py computes every value
# from the keys: the three constants of Rossman and Huber (2016, eqs. 4-33,
# 4-36 and 4-37), the Green-Ampt closed form of each storm from the state at
# its start, and the recovery of the dry cells.
# ---------------------------------------------------------------------------
set(gar_dir ${CMAKE_CURRENT_SOURCE_DIR}/GreenAmptRecovery)
set(check_gar ${Python3_EXECUTABLE} ${gar_dir}/check_green_ampt_recovery.py)
set(gar_inf ${CMAKE_CURRENT_SOURCE_DIR}/Infiltration)
set(gar_key flume.infiltration.green_ampt.recovery)
set(gar_key_re "flume\\.infiltration\\.green_ampt\\.recovery")
set(gar_fields --extra-var green_ampt_event_depth --extra-var green_ampt_upper_deficit
               --extra-var green_ampt_suction_storage --extra-var green_ampt_dry_time_left)

# Four storms of 76.2 mm/h for 30 min on K = 1 in/h (inputs_storms), at 0,
# 4 h, 16 h and 120 h: L_u = 101.6 mm, 1 / k_r = 75 h, T_r = 4.5 h.
#   - storm 1 ponds at 590.6 s and infiltrates 31.11 mm while it rains;
#   - storm 2 comes 3.3 h after the cell dried, less than T_r: the same
#     storm goes on with F = 36.97 mm and infiltrates 19.56 mm;
#   - storm 3 comes 11.0 h after, more than T_r: a new storm with F = 0 and
#     M = 25 mm x 3.714 / 25.4 = 3.656 mm, 19.12 mm;
#   - storm 4 comes after 103 h, more than 75 h: the soil is as at the start
#     and the storm repeats storm 1 (--repeat).
# Without recovery (the fixture below) storm 4 infiltrates 15.3 mm while it
# rains, with recovery 31.1 mm (--more-than, at the end of its rain).
set(gar_storms --storm 0 1800 76.2 --storm 14400 1800 76.2 --storm 57600 1800 76.2
               --storm 432000 1800 76.2)
# Both runs are on 1 rank (4 boxes), so that they, and the tests that read
# their directories, are also registered without MPI.
flume_add_regtest(green_ampt_recovery_none NPROCS 1
    INPUTS ${gar_dir}/inputs_storms
    ARGS flume.rain.file=${gar_dir}/hyetograph_storms.txt ${gar_key}=none flume.check_int=900
    NO_OUTPUT "Green-Ampt recovery"
    CHECK ${check_inf} gar --balance --hyetograph ${gar_dir}/hyetograph_storms.txt --n-plotfiles 246)
flume_add_regtest(green_ampt_recovery_storms NPROCS 1
    INPUTS ${gar_dir}/inputs_storms
    ARGS flume.rain.file=${gar_dir}/hyetograph_storms.txt flume.check_int=900
    OUTPUT "Green-Ampt recovery \\(swmm\\): upper zone 101\\.6 mm, time to recover 75 h, least dry time between storms 4\\.5 h"
    CHECK ${check_gar} gar --soil 25.4 100 0.25 --dt 30 ${gar_storms} --repeat 0 432000 5400
          --more-than ${FLUME_TEST_RUN_DIR}/green_ampt_recovery_none 433800 15 --n-plotfiles 246)
if(TEST green_ampt_recovery_none)
    set_tests_properties(green_ampt_recovery_none PROPERTIES
                         FIXTURES_SETUP green_ampt_recovery_none)
endif()
if(TEST green_ampt_recovery_storms)
    set_tests_properties(green_ampt_recovery_storms PROPERTIES
                         FIXTURES_SETUP green_ampt_recovery_storms
                         FIXTURES_REQUIRED green_ampt_recovery_none)
endif()
# The same on 3 ranks (4 boxes, so one rank holds two), and in one box.
flume_add_regtest(green_ampt_recovery_storms_ranks NPROCS 3
    INPUTS ${gar_dir}/inputs_storms
    ARGS flume.rain.file=${gar_dir}/hyetograph_storms.txt
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py gar
          ${FLUME_TEST_RUN_DIR}/green_ampt_recovery_storms --cells)
if(TEST green_ampt_recovery_storms_ranks AND TEST green_ampt_recovery_storms)
    set_tests_properties(green_ampt_recovery_storms_ranks PROPERTIES
                         FIXTURES_REQUIRED green_ampt_recovery_storms)
endif()
flume_add_regtest(green_ampt_recovery_storms_one_box NPROCS 1
    INPUTS ${gar_dir}/inputs_storms
    ARGS flume.rain.file=${gar_dir}/hyetograph_storms.txt flume.max_grid_size=8
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py gar
          ${FLUME_TEST_RUN_DIR}/green_ampt_recovery_storms --cells)
if(TEST green_ampt_recovery_storms_one_box AND TEST green_ampt_recovery_storms)
    set_tests_properties(green_ampt_recovery_storms_one_box PROPERTIES
                         FIXTURES_REQUIRED green_ampt_recovery_storms)
endif()

# F and D stop at their bounds (hyetograph_short.txt): a burst of one step
# gives F = 0.635 mm and starts T; in the dry spell F falls to 0 and D rises
# to D_max after 1.875 h, and both stay there. The storm at 3 h comes
# before T_r, so it goes on with F = 0 and M = 25 mm.
flume_add_regtest(green_ampt_recovery_bounds NPROCS 2
    INPUTS ${gar_dir}/inputs_storms
    ARGS flume.rain.file=${gar_dir}/hyetograph_short.txt flume.stop_time=18000
    CHECK ${check_gar} gar --soil 25.4 100 0.25 --dt 30 --storm 0 30 76.2 --storm 10800 1800 76.2
          --n-plotfiles 11)

# Steps of 0.5 s (hyetograph_storms.txt to 2 h): a dry step moves D and F by
# 4.7e-11 m, below the rounding of a single-precision D of 0.0254 m
# (1.9e-9 m). F, D and T keep the rounding of their value beside it, so the
# recovery of the 1.3 dry hours (0.44 mm) is not lost. The test fails in
# single precision without the carries.
flume_add_regtest(green_ampt_recovery_small_steps NPROCS 2
    INPUTS ${gar_dir}/inputs_storms
    ARGS flume.rain.file=${gar_dir}/hyetograph_storms.txt flume.max_dt=0.5 flume.stop_time=7200
         flume.plot_int=1200
    CHECK ${check_gar} gar --soil 25.4 100 0.25 --dt 0.5 --storm 0 1800 76.2
          --n-plotfiles 13)

# Two soils under light rain (inputs_two_soils): K = 0.1 and 0.5 in/h, the
# examples of the manual below eq. 4-33 (upper zones of 1.26 in = 32.1 mm
# and 2.83 in = 71.8 mm). No step has more water than K dt, so T stays 0 and
# the first dry step starts a new storm: F = 0 and M = M_max D / D_max.
flume_add_regtest(green_ampt_recovery_two_soils NPROCS 2
    INPUTS ${gar_dir}/inputs_two_soils
    ARGS flume.rain.file=${gar_dir}/hyetograph_light.txt
         flume.infiltration.green_ampt.conductivity_file=${gar_dir}/two_soils.asc
    OUTPUT "Green-Ampt recovery \\(swmm\\): upper zone 32\\.1287 to 71\\.842 mm, time to recover 106\\.066 to 237\\.171 h, least dry time between storms 6\\.36396 to 14\\.2302 h"
    CHECK ${check_gar} gat --soil 0 100 0.25 --conductivity-file ${gar_dir}/two_soils.asc --dt 30
          --storm 0 7200 2 --storm 43200 3600 2 --n-plotfiles 31)

# One storm is the storm without recovery: Tests/Infiltration's rain and
# ponded decks with recovery follow the same closed forms (the rain never
# stops, so no cell recovers).
flume_add_regtest(green_ampt_recovery_one_storm NPROCS 2
    INPUTS ${gar_inf}/inputs_rain_green_ampt
    ARGS ${gar_key}=swmm
    OUTPUT "Green-Ampt recovery \\(swmm\\): upper zone 66\\.6236 mm, time to recover 114\\.374 h, least dry time between storms 6\\.86244 h"
    CHECK ${check_inf} rga --green-ampt 10.922 109.982 0.3 --rain 36 --ledger-eps 4 --n-plotfiles 8
          ${gar_fields})
flume_add_regtest(green_ampt_recovery_ponded NPROCS 2
    INPUTS ${gar_inf}/inputs_ponded
    ARGS ${gar_key}=swmm
    CHECK ${check_inf} ponded --green-ampt 6.604 166.878 0.3 --initial-depth 0.5
          --time-shift 1e-5 --ledger-eps 4 --n-plotfiles 10 ${gar_fields})
# A cell never loses more water than it holds, with recovery as without
# (infiltration_green_ampt_cap): 1 mm of water on a soil that could take
# 28 m in the first step.
flume_add_regtest(green_ampt_recovery_cap NPROCS 1
    INPUTS ${gar_inf}/inputs_ponded
    ARGS flume.plot_file=cap flume.init.surface_elevation=0.001 ${gar_key}=swmm
         flume.infiltration.green_ampt.conductivity=1e6 flume.max_step=3 flume.plot_int=1
    CHECK ${check_inf} cap --cap --n-plotfiles 3 ${gar_fields})
# recovery = none is the run without the key, to the bit (on other ranks).
flume_add_regtest(green_ampt_recovery_none_is_default NPROCS 2
    INPUTS ${gar_inf}/inputs_rain_green_ampt
    ARGS ${gar_key}=none
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py rga
          ${FLUME_TEST_RUN_DIR}/infiltration_green_ampt_rain --cells)
if(TEST green_ampt_recovery_none_is_default AND TEST infiltration_green_ampt_rain)
    set_tests_properties(infiltration_green_ampt_rain PROPERTIES
                         FIXTURES_SETUP infiltration_green_ampt_rain)
    set_tests_properties(green_ampt_recovery_none_is_default PROPERTIES
                         FIXTURES_REQUIRED infiltration_green_ampt_rain)
endif()

# The recovery takes K as the infiltration does, with the burn factor
# (Tests/Burn/inputs_green_ampt, sandy loam, K = 10.922 mm/h): class 3
# everywhere (factor 0.25) halves sqrt(K), so the upper zone is 33.31 mm,
# not 66.62 mm, and the two times double (114.4 and 6.862 h unburned, the
# print of green_ampt_recovery_one_storm).
flume_add_regtest(green_ampt_recovery_burn NPROCS 2
    INPUTS ${burn_dir}/inputs_green_ampt
    ARGS flume.burn.severity_file=${burn_dir}/severity_class3.asc flume.burn.table=${burn_table}
         ${gar_key}=swmm flume.max_dt=5 flume.plot_int=120 flume.stop_time=3600
    OUTPUT "Green-Ampt recovery \\(swmm\\): upper zone 33\\.3118 mm, time to recover 228\\.748 h, least dry time between storms 13\\.7249 h"
    CHECK ${check_gar} bga --soil 2.7305 109.982 0.3 --dt 5 --storm 0 3600 36 --n-plotfiles 7)

# Water that moves (Tests/Infiltration/inputs_balance: a sloped, walled
# domain, second order, a conductivity map and buildings) under two bursts
# with 10 dry minutes between them (hyetograph_gaps.txt), on 3 ranks: the
# water on the surface plus the water infiltrated is the rain that fell.
set(gar_bal flume.rain.file=${gar_dir}/hyetograph_gaps.txt
            flume.infiltration.green_ampt.conductivity_file=${gar_inf}/conductivity_columns.asc
            flume.buildings.file=${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc
            flume.plot_file=garb ${gar_key}=swmm)
flume_add_regtest(green_ampt_recovery_balance NPROCS 3
    INPUTS ${gar_inf}/inputs_balance
    ARGS ${gar_bal} flume.check_int=3000
    CHECK ${check_inf} garb --balance --hyetograph ${gar_dir}/hyetograph_gaps.txt
          --impervious ${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc
          --impervious-zero ${gar_inf}/conductivity_columns.asc --n-plotfiles 5
          ${gar_fields})
# The same on 2 ranks in boxes of 8 cells, tiles of 4: every value of every
# cell is that of the run on 9 boxes.
flume_add_regtest(green_ampt_recovery_balance_boxes NPROCS 2
    INPUTS ${gar_inf}/inputs_balance
    ARGS ${gar_bal} flume.max_grid_size=8 fabarray.mfiter_tile_size=4\ 4\ 1024
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py garb
          ${FLUME_TEST_RUN_DIR}/green_ampt_recovery_balance --cells)
if(TEST green_ampt_recovery_balance)
    set_tests_properties(green_ampt_recovery_balance PROPERTIES
                         FIXTURES_SETUP green_ampt_recovery_balance)
    if(TEST green_ampt_recovery_balance_boxes)
        set_tests_properties(green_ampt_recovery_balance_boxes PROPERTIES
                             FIXTURES_REQUIRED green_ampt_recovery_balance)
    endif()
endif()

# With the soil water (Tests/SoilWater): the layer that fills follows its
# closed form with recovery on, and with every store at work under the two
# bursts each cell's infiltrated water is what the stores gained and lost.
flume_add_regtest(green_ampt_recovery_soil_water_fill NPROCS 2
    INPUTS ${sw_dir}/inputs_fill
    ARGS ${gar_key}=swmm
    CHECK ${check_sw} swf --fill 36 30 6 --n-plotfiles 8)
flume_add_regtest(green_ampt_recovery_soil_water NPROCS 3
    INPUTS ${gar_inf}/inputs_balance
    ARGS ${gar_bal} flume.soil_water.type=column flume.soil_water.capacity=8
         flume.soil_water.initial=2 flume.soil_water.percolation=20
         flume.soil_water.return_time=0.05 flume.soil_water.deep_fraction=0.2
    CHECK ${check_sw} garb --ledger 2 --capacity 8
          --buildings ${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc --n-plotfiles 5)

# Restarts. In the dry spell after storm 2 (step 900, 27000 s: F falling,
# D rising, T running) on the same ranks; inside storm 3 (step 2000,
# 60000 s: water on the cells, which infiltrates with the M of the new
# storm, 3.66 mm, not the 25 mm of the start) on others; and from step 3000
# of the run with moving water.
flume_add_restart_test(green_ampt_recovery_restart_np1_np1 REFERENCE green_ampt_recovery_storms
    INPUTS ${gar_dir}/inputs_storms
    FIRST_NPROCS 1 RESTART_NPROCS 1
    FIRST_ARGS flume.rain.file=${gar_dir}/hyetograph_storms.txt flume.check_int=900 flume.max_step=1000
    RESTART_ARGS flume.rain.file=${gar_dir}/hyetograph_storms.txt flume.check_int=900 flume.restart=chk00900
    CHECK_ARGS --prefix gar --gauges 0 --rewound --cut-line)
flume_add_restart_test(green_ampt_recovery_restart_np1_np3 REFERENCE green_ampt_recovery_storms
    INPUTS ${gar_dir}/inputs_storms
    FIRST_NPROCS 1 RESTART_NPROCS 3
    FIRST_ARGS flume.rain.file=${gar_dir}/hyetograph_storms.txt flume.check_int=2000 flume.max_step=2000
    RESTART_ARGS flume.rain.file=${gar_dir}/hyetograph_storms.txt flume.check_int=900 flume.restart=chk02000
    CHECK_ARGS --prefix gar --gauges 0 --balance-rtol 1e-13)
flume_add_restart_test(green_ampt_recovery_restart_moving REFERENCE green_ampt_recovery_balance
    INPUTS ${gar_inf}/inputs_balance
    FIRST_NPROCS 2 RESTART_NPROCS 4
    FIRST_ARGS ${gar_bal} flume.check_int=3000 flume.max_step=3000
    RESTART_ARGS ${gar_bal} flume.check_int=3000 flume.restart=chk03000
    CHECK_ARGS --prefix garb --gauges 0 --balance-rtol 1e-13)

# A checkpoint written with recovery restarts only with it, one written
# without only without, and the soil must be that of the checkpoint.
set(gar_rs ${gar_dir}/inputs_storms flume.rain.file=${gar_dir}/hyetograph_storms.txt)
rs_abort(abort_green_ampt_recovery_restart_without green_ampt_recovery_storms
    EXPECT "it was written with ${gar_key_re} = swmm, and the inputs have no recovery"
    ARGS ${gar_rs} ${gar_key}=none
         flume.restart=${FLUME_TEST_RUN_DIR}/green_ampt_recovery_storms/chk00900)
rs_abort(abort_green_ampt_recovery_restart_added green_ampt_recovery_none
    EXPECT "it was written without ${gar_key_re}, and the inputs have swmm"
    ARGS ${gar_rs} flume.restart=${FLUME_TEST_RUN_DIR}/green_ampt_recovery_none/chk00900)
rs_abort(abort_green_ampt_recovery_restart_conductivity green_ampt_recovery_storms
    EXPECT "its Green-Ampt parameters \\(flume\\.infiltration\\.green_ampt\\.conductivity, suction and deficit, and the burn factors\\) differ from those of the inputs"
    ARGS ${gar_rs} flume.infiltration.green_ampt.conductivity=12.7
         flume.restart=${FLUME_TEST_RUN_DIR}/green_ampt_recovery_storms/chk00900)
rs_abort(abort_green_ampt_recovery_restart_deficit green_ampt_recovery_storms
    EXPECT "its Green-Ampt parameters \\(flume\\.infiltration\\.green_ampt\\.conductivity, suction and deficit, and the burn factors\\) differ from those of the inputs"
    ARGS ${gar_rs} flume.infiltration.green_ampt.deficit=0.5 flume.infiltration.green_ampt.suction=50
         flume.restart=${FLUME_TEST_RUN_DIR}/green_ampt_recovery_storms/chk00900)
rs_abort(abort_green_ampt_recovery_restart_suction green_ampt_recovery_storms
    EXPECT "its Green-Ampt parameters \\(flume\\.infiltration\\.green_ampt\\.conductivity, suction and deficit, and the burn factors\\) differ from those of the inputs"
    ARGS ${gar_rs} flume.infiltration.green_ampt.suction=50
         flume.restart=${FLUME_TEST_RUN_DIR}/green_ampt_recovery_storms/chk00900)

# --- Inputs that stop the run -------------------------------------------------
set(gar_ga flume.infiltration.type=green_ampt flume.infiltration.green_ampt.conductivity=10
           flume.infiltration.green_ampt.suction=100 flume.infiltration.green_ampt.deficit=0.3)
flume_add_abort_test(abort_green_ampt_recovery_unknown
    EXPECT "${gar_key_re} must be none or swmm; it is horton"
    ARGS ${rok} ${gar_ga} ${gar_key}=horton)
flume_add_abort_test(abort_green_ampt_recovery_two_values
    EXPECT "${gar_key_re} needs exactly 1 value; it has 2"
    ARGS ${rok} ${gar_ga} "${gar_key}=swmm swmm")
flume_add_abort_test(abort_green_ampt_recovery_without_type
    EXPECT "${gar_key_re} is read only with flume\\.infiltration\\.type = green_ampt"
    ARGS ${rok} ${gar_key}=swmm)
flume_add_abort_test(abort_green_ampt_recovery_none_without_type
    EXPECT "${gar_key_re} is read only with flume\\.infiltration\\.type = green_ampt"
    ARGS ${rok} ${gar_key}=none)
flume_add_abort_test(abort_green_ampt_recovery_with_curve_number
    EXPECT "${gar_key_re} is read only with flume\\.infiltration\\.type = green_ampt"
    ARGS ${rok} flume.infiltration.type=curve_number flume.infiltration.cn.number=75
         flume.rain.type=constant flume.rain.rate=10 ${gar_key}=swmm)
