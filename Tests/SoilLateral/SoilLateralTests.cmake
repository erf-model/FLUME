# ---------------------------------------------------------------------------
# Lateral flow of the soil water (flume.soil_water.type = lateral,
# Tests/SoilLateral/README.md). Included from Tests/CMakeLists.txt, which
# defines the functions and ${rok}, after Tests/SoilWater/SoilWaterTests.cmake
# (whose run soil_water_balance and settings ${sw_bal_args}, ${sw_inf} it
# uses) and Tests/Restart/RestartTests.cmake (flume_add_restart_test,
# rs_abort).
#
# Tests/SoilLateral/check_soil_lateral.py computes each closed form from the
# keys on its own (--pulse, --foot, --hillslope). Its --ledger adds up the
# water of the soil over the cells.
# ---------------------------------------------------------------------------
set(sl_dir ${CMAKE_CURRENT_SOURCE_DIR}/SoilLateral)
set(check_sl ${Python3_EXECUTABLE} ${sl_dir}/check_soil_lateral.py)
set(sl_keys --capacity 100 --transmissivity 3.6)
set(sl_pulse flume.soil_water.capacity=100
             flume.soil_water.initial_file=${sl_dir}/pulse_initial.asc)

# A block of soil water on a plane that falls in x and in y (inputs_pulse),
# on 3 ranks in 12 boxes: every cell follows the trinomial of the scheme at
# 8 times to round-off, and the centre of the water moves at the Darcy speed.
flume_add_regtest(soil_lateral_pulse NPROCS 3
    INPUTS ${sl_dir}/inputs_pulse
    ARGS ${sl_pulse}
    OUTPUT "soil water \\(lateral\\): transmissivity 3.6 m2/h"
    CHECK ${check_sl} slp ${sl_keys} --slope -0.2 -0.1
          --pulse ${sl_dir}/pulse_initial.asc 10 --n-plotfiles 9)
# The same on 2 ranks in boxes of 16 cells, tiles of 4: every value of every
# cell is that of the run on 12 boxes.
flume_add_regtest(soil_lateral_pulse_boxes NPROCS 2
    INPUTS ${sl_dir}/inputs_pulse
    ARGS ${sl_pulse} flume.max_grid_size=16 fabarray.mfiter_tile_size=4\ 4\ 1024
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py slp
          ${FLUME_TEST_RUN_DIR}/soil_lateral_pulse --cells)
if(TEST soil_lateral_pulse)
    set_tests_properties(soil_lateral_pulse PROPERTIES FIXTURES_SETUP soil_lateral_pulse)
    if(TEST soil_lateral_pulse_boxes)
        set_tests_properties(soil_lateral_pulse_boxes PROPERTIES
                             FIXTURES_REQUIRED soil_lateral_pulse)
    endif()
endif()
# The bed rises in x: the water moves towards x- and y+, from a block in the
# east (pulse_initial_east.asc: i = 26..28, j = 4..7). On 1 rank.
flume_add_regtest(soil_lateral_pulse_west NPROCS 1
    INPUTS ${sl_dir}/inputs_pulse
    ARGS flume.soil_water.capacity=100
         flume.soil_water.initial_file=${sl_dir}/pulse_initial_east.asc
         flume.bed.slope=0.2\ -0.1 flume.bed.elevation=20
    CHECK ${check_sl} slp ${sl_keys} --slope 0.2 -0.1
          --pulse ${sl_dir}/pulse_initial_east.asc 10 --n-plotfiles 9)
# The plane falls in y only: nothing moves in x.
flume_add_regtest(soil_lateral_pulse_y NPROCS 1
    INPUTS ${sl_dir}/inputs_pulse
    ARGS ${sl_pulse} flume.bed.slope=0\ -0.1
    CHECK ${check_sl} slp ${sl_keys} --slope 0 -0.1
          --pulse ${sl_dir}/pulse_initial.asc 10 --n-plotfiles 9)
# Both directions periodic, the plane continued across the sides
# (flume.bed.continue_slope = 1): in 60000 s the water goes round the domain
# and the block meets its own tail, across box and rank boundaries.
flume_add_regtest(soil_lateral_pulse_periodic NPROCS 2
    INPUTS ${sl_dir}/inputs_pulse
    ARGS ${sl_pulse} flume.periodic=1\ 1 flume.bed.continue_slope=1 flume.stop_time=60000
         flume.plot_int=1500
    CHECK ${check_sl} slp ${sl_keys} --slope -0.2 -0.1 --periodic 1 1
          --pulse ${sl_dir}/pulse_initial.asc 10 --n-plotfiles 5)
# Periodic in y only, the bed repeated (no continue_slope): a slope in x
# alone, the sides in y periodic. As soil_lateral_pulse without flow in y.
flume_add_regtest(soil_lateral_pulse_periodic_y NPROCS 1
    INPUTS ${sl_dir}/inputs_pulse
    ARGS ${sl_pulse} flume.periodic=0\ 1 flume.bed.slope=-0.2\ 0
    CHECK ${check_sl} slp ${sl_keys} --slope -0.2 0 --periodic 0 1
          --pulse ${sl_dir}/pulse_initial.asc 10 --n-plotfiles 9)
# 20000 steps of 1e-4 s: a layer loses 6.5e-8 of its water per step, about
# half the rounding of a single-precision value. Held as a value and its
# rounding the layers follow the closed form to 10 steps of rounding; a
# single-precision layer held as one value would be off by far more.
flume_add_regtest(soil_lateral_pulse_small_steps NPROCS 1
    INPUTS ${sl_dir}/inputs_pulse
    ARGS ${sl_pulse} flume.max_dt=1e-4 flume.stop_time=2 flume.plot_int=5000
    CHECK ${check_sl} slp ${sl_keys} --slope -0.2 -0.1
          --pulse ${sl_dir}/pulse_initial.asc 1e-4 --n-plotfiles 5 --max-growth 10)

# A hillslope returns its soil water at its foot (inputs_foot): nothing on
# the surface until the foot layers are full at step 251, then lam S0 per
# unit time; the soil water plus the exfiltrated depth of every row is what
# it started with, and the surface holds the exfiltrated water.
flume_add_regtest(soil_lateral_foot NPROCS 2
    INPUTS ${sl_dir}/inputs_foot
    ARGS flume.soil_water.capacity=100 flume.soil_water.initial=50
    CHECK ${check_sl} slf ${sl_keys} --slope -0.2 0 --foot 50 10 --n-plotfiles 10)
# The foot column has no soil layer (capacity 0): a seepage face, which
# returns all it receives from the first step. On 1 rank.
flume_add_regtest(soil_lateral_seep NPROCS 1
    INPUTS ${sl_dir}/inputs_foot
    ARGS flume.soil_water.capacity_file=${sl_dir}/seep_capacity.asc
         flume.soil_water.initial_file=${sl_dir}/seep_initial.asc
    CHECK ${check_sl} slf ${sl_keys} --slope -0.2 0 --foot 50 10 --foot-capacity 0
          --n-plotfiles 10)

# The step the lateral flow allows. inputs_foot with T = 360 m2/h and no
# flume.max_dt in the way: a layer hands 50 mm x 0.04 1/s across a face, so
# the rain-limited step takes the rate 8 mm/s and the first step is 2.698 s
# (the largest dt with dt Sg (sqrt(h_dry) + sqrt(r dt)) <= 0.5). Without
# the term of the lateral flow a dry domain takes flume.max_dt.
flume_add_regtest(soil_lateral_step_bound NPROCS 1
    INPUTS ${sl_dir}/inputs_foot
    ARGS flume.soil_water.capacity=100 flume.soil_water.initial=50
         flume.soil_water.transmissivity=360 flume.max_dt=1000 flume.max_step=1
         flume.plot_int=1
    CHECK ${check_sl} slf --capacity 100 --transmissivity 360 --slope -0.2 0
          --step-bound 50 0.5 1e-6)

# A flat bed under 1 m of water (Tests/SoilWater/inputs_fill with a starting
# surface): nothing moves. Green-Ampt takes its loss from the depth as the
# depth rounds it, which leaves every layer above C by 2e-17 m in double
# precision; a layer that received nothing returns nothing, so the
# exfiltrated depth is exactly 0.
flume_add_regtest(soil_lateral_flat_ponded NPROCS 1
    INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/SoilWater/inputs_fill
    ARGS flume.rain.rate=3 flume.init.surface_elevation=1 flume.soil_water.type=lateral
         flume.soil_water.transmissivity=1 flume.stop_time=1200 flume.max_dt=7
    CHECK ${check_sl} swf --capacity 30 --transmissivity 1 --slope 0 0 --ledger 6
          --no-exfiltration)

# A rough bed (flume.bed.noise = 1 m on a flat plane): cells with one to
# four lower neighbours, ridges that only lose water and pits that collect
# and return it; T = 36000 m2/h, so a layer hands on nearly all it holds
# each step and the ridges fall to the smallest numbers a real holds. No
# layer goes below 0, and the water of the soil adds up.
flume_add_regtest(soil_lateral_rough_bed NPROCS 2
    INPUTS ${sl_dir}/inputs_pulse
    ARGS flume.bed.slope=0\ 0 flume.bed.noise=1 flume.soil_water.capacity=100
         flume.soil_water.initial=50
         flume.soil_water.transmissivity=36000 flume.stop_time=400 flume.plot_int=3
    CHECK ${check_sl} slp --capacity 100 --transmissivity 36000 --slope 0 0 --ledger 50
          --n-plotfiles 10)
# The same bed with T = 3.6 m2/h and no soil layer in a quarter of the cells
# (noisy_capacity.asc): seepage cells with several donors return all they
# receive and hold nothing below 0.
flume_add_regtest(soil_lateral_rough_bed_seep NPROCS 2
    INPUTS ${sl_dir}/inputs_pulse
    ARGS flume.bed.slope=0\ 0 flume.bed.noise=1
         flume.soil_water.capacity_file=${sl_dir}/noisy_capacity.asc
         flume.soil_water.initial_file=${sl_dir}/noisy_initial.asc
    CHECK ${check_sl} slp --capacity 100 --transmissivity 3.6 --slope 0 0
          --ledger ${sl_dir}/noisy_initial.asc --n-plotfiles 9)

# A hillslope under steady rain (inputs_hillslope): the layers hold the rain
# of the slope above them up to the column where that fills them; below it
# they are full, and the foot returns T |S| / dx.
flume_add_regtest(soil_lateral_hillslope NPROCS 1
    INPUTS ${sl_dir}/inputs_hillslope
    CHECK ${check_sl} slh ${sl_keys} --slope -0.2 0 --hillslope 27 5)

# flume.soil_water.valley_width: a V-shaped valley (inputs_valley) returns the
# same water per metre of valley on cells of 15, 5 and 3 m, that of the closed
# form, within 0.3 % (the steps of 10 s are of first order); without the key the
# valley of the 15 m cells does not fill.
set(check_sv ${Python3_EXECUTABLE} ${sl_dir}/check_valley.py)
set(sv_keys --capacity 100 --initial 50 --width 2)
foreach(n 21 63 105)
    flume_add_regtest(soil_lateral_valley_${n} NPROCS 2
        INPUTS ${sl_dir}/inputs_valley
        ARGS flume.bed.file=${sl_dir}/valley_x.asc flume.n_cell=${n}\ 4
        OUTPUT "valley width 2 m: 4 valley cell\\(s\\), 4 with a soil layer narrower"
        CHECK ${check_sv} slv ${sv_keys} --vee 36 3.6 0.2 x --tol 0.003 --n-plotfiles 7)
endforeach()
# The valley across y, on cells of 5 m by 15 m: the strip is 2 / 15 of the
# cell, not 2 / 5. The lower store starts with 10 mm (lower_initial) over
# the whole cell, in the valley too: the strip narrows the soil layer only.
flume_add_regtest(soil_lateral_valley_y NPROCS 1
    INPUTS ${sl_dir}/inputs_valley
    ARGS flume.bed.file=${sl_dir}/valley_y.asc flume.n_cell=12\ 21 flume.prob_hi=60\ 315
         flume.soil_water.lower_initial=10
    OUTPUT "valley width 2 m: 12 valley cell\\(s\\), 12 with a soil layer narrower"
    CHECK ${check_sv} slv ${sv_keys} --vee 36 3.6 0.2 y --lower 10 --tol 0.003
          --n-plotfiles 7)
# A valley that falls along its axis at 0.1: the strip hands on the flux of
# a strip, not that of a whole cell.
flume_add_regtest(soil_lateral_valley_fall NPROCS 2
    INPUTS ${sl_dir}/inputs_valley
    ARGS flume.bed.file=${sl_dir}/valley_fall.asc flume.n_cell=63\ 12
    CHECK ${check_sv} slv ${sv_keys} --vee 36 3.6 0.2 x --fall 0.1 --tol 0.003 --n-plotfiles 7)
# Cells of 1.36 m by 5 m: the bed is interpolated along the level rows, and
# differs from cell to cell by its rounding. Those dips are no valleys.
flume_add_regtest(soil_lateral_valley_level NPROCS 2
    INPUTS ${sl_dir}/inputs_valley
    ARGS flume.bed.file=${sl_dir}/valley_y.asc flume.n_cell=44\ 63 flume.prob_hi=60\ 315
    OUTPUT "valley width 2 m: 44 valley cell\\(s\\), 44 with a soil layer narrower"
    CHECK ${check_sv} slv ${sv_keys} --vee 36 3.6 0.2 y --tol 0.003 --n-plotfiles 7)

# A rough bed with buildings of 5 mm (their footprint bed is below that of
# many neighbours), on cells of 5 m by 4 m with a strip of 2 m: the starting
# water of every cell is S0 times the part check_valley.py works out from the
# bed, no layer holds more than its strip, and the water adds up.
set(sv_rough flume.bed.slope=0\ 0 flume.bed.noise=1 flume.soil_water.capacity=100
             flume.soil_water.initial=50 flume.soil_water.percolation=1
             flume.plot_int=500 flume.stop_time=4000
             flume.soil_water.valley_width=2)
flume_add_regtest(soil_lateral_valley_cells NPROCS 3
    INPUTS ${sl_dir}/inputs_pulse
    ARGS ${sv_rough} flume.check_int=1000
    CHECK ${check_sv} slp ${sv_keys} --cells --n-plotfiles 3)
flume_add_regtest(soil_lateral_valley_buildings NPROCS 2
    INPUTS ${sl_dir}/inputs_pulse
    ARGS ${sv_rough} flume.buildings.file=${sl_dir}/valley_buildings.asc
         flume.buildings.height=0.005
    CHECK ${check_sv} slp ${sv_keys} --cells --n-plotfiles 5
          --buildings ${sl_dir}/valley_buildings.asc)
# The same cells on 2 ranks in boxes of 16, tiles of 4: the bed of a
# neighbour in another box is read from the ghost cells.
flume_add_regtest(soil_lateral_valley_boxes NPROCS 2
    INPUTS ${sl_dir}/inputs_pulse
    ARGS ${sv_rough} flume.max_grid_size=16 fabarray.mfiter_tile_size=4\ 4\ 1024
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py slp
          ${FLUME_TEST_RUN_DIR}/soil_lateral_valley_cells --cells)
# A strip of the cell size or more is the whole cell: every value of
# soil_lateral_valley_wide is that of the run without the key.
flume_add_regtest(soil_lateral_valley_none NPROCS 2
    INPUTS ${sl_dir}/inputs_pulse
    ARGS flume.bed.slope=0\ 0 flume.bed.noise=1 flume.soil_water.capacity=100
         flume.soil_water.initial=50 flume.soil_water.percolation=1 flume.plot_int=500
         flume.stop_time=4000
    CHECK ${check_sl} slp ${sl_keys} --slope 0 0 --ledger 50 --n-plotfiles 3)
flume_add_regtest(soil_lateral_valley_wide NPROCS 2
    INPUTS ${sl_dir}/inputs_pulse
    ARGS ${sv_rough} flume.soil_water.valley_width=20
    OUTPUT "valley width 20 m: [1-9][0-9]* valley cell\\(s\\), 0 with a soil layer narrower"
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py slp
          ${FLUME_TEST_RUN_DIR}/soil_lateral_valley_none --cells)
foreach(pair "valley_cells;valley_boxes" "valley_none;valley_wide")
    list(GET pair 0 first)
    list(GET pair 1 second)
    if(TEST soil_lateral_${first})
        set_tests_properties(soil_lateral_${first} PROPERTIES
                             FIXTURES_SETUP soil_lateral_${first})
        if(TEST soil_lateral_${second})
            set_tests_properties(soil_lateral_${second} PROPERTIES
                                 FIXTURES_REQUIRED soil_lateral_${first})
        endif()
    endif()
endforeach()
# A restart on other ranks follows the run, and one with another width, or
# without it, stops.
flume_add_restart_test(soil_lateral_valley_restart REFERENCE soil_lateral_valley_cells
    INPUTS ${sl_dir}/inputs_pulse
    FIRST_NPROCS 3 RESTART_NPROCS 2
    FIRST_ARGS ${sv_rough} flume.check_int=1000 flume.max_step=1000
    RESTART_ARGS ${sv_rough} flume.check_int=1000 flume.restart=chk01000
    CHECK_ARGS --prefix slp --gauges 0 --balance-rtol 1e-13)
foreach(v "width;flume.soil_water.valley_width=3" "none;")
    list(GET v 0 name)
    list(GET v 1 key)
    set(deck ${sv_rough})
    list(FILTER deck EXCLUDE REGEX "valley_width=")
    rs_abort(abort_soil_lateral_restart_valley_${name} soil_lateral_valley_cells
        EXPECT "its soil-water parameters \\(flume\\.soil_water\\.capacity, percolation, return_time, deep_fraction and valley_width\\) differ"
        ARGS ${sl_dir}/inputs_pulse ${deck} ${key}
             flume.restart=${FLUME_TEST_RUN_DIR}/soil_lateral_valley_cells/chk01000)
endforeach()

# Every store at work with lateral flow (Tests/Infiltration/inputs_balance
# with the settings of soil_water_balance: a sloped, walled domain, second
# order, a burst of rain, a conductivity map and buildings), buildings 5 mm
# high, so that the bed of a building cell is below that of its upslope
# neighbour (20 mm per cell in x): only the mask keeps the soil water out of
# the buildings. T = 1.44 m2/h on layers of 8 mm: lam_x = 1e-3 1/s. The
# water of the surface balances with the soil_return column (run_case.py);
# the water of the soil adds up over the cells; building cells hold nothing.
set(sl_bal_args ${sw_bal_args} flume.plot_file=slb flume.soil_water.type=lateral
                flume.soil_water.transmissivity=1.44 flume.buildings.height=0.005)
flume_add_regtest(soil_lateral_balance NPROCS 3
    INPUTS ${sw_inf}/inputs_balance
    ARGS ${sl_bal_args} flume.check_int=3000
    OUTPUT "256 building cell\\(s\\) hold none"
    CHECK ${check_sl} slb --capacity 8 --transmissivity 1.44 --slope 0.02 0.01 --ledger 2
          --buildings ${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc --n-plotfiles 5)
flume_add_regtest(soil_lateral_balance_boxes NPROCS 2
    INPUTS ${sw_inf}/inputs_balance
    ARGS ${sl_bal_args} flume.max_grid_size=8 fabarray.mfiter_tile_size=4\ 4\ 1024
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py slb
          ${FLUME_TEST_RUN_DIR}/soil_lateral_balance --cells)
if(TEST soil_lateral_balance)
    set_tests_properties(soil_lateral_balance PROPERTIES FIXTURES_SETUP soil_lateral_balance)
    if(TEST soil_lateral_balance_boxes)
        set_tests_properties(soil_lateral_balance_boxes PROPERTIES
                             FIXTURES_REQUIRED soil_lateral_balance)
    endif()
endif()

# A transmissivity of 0 is the column model: every value of every cell of
# soil_water_balance (flume.soil_water.type = column), to the bit, and the
# same steps.
flume_add_regtest(soil_lateral_zero_is_column NPROCS 3
    INPUTS ${sw_inf}/inputs_balance
    ARGS ${sw_bal_args} flume.soil_water.type=lateral flume.soil_water.transmissivity=0
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py swb
          ${FLUME_TEST_RUN_DIR}/soil_water_balance --cells --skip-var soil_exfiltrated_depth)
if(TEST soil_lateral_zero_is_column AND TEST soil_water_balance)
    # soil_water_balance sets the fixture (SoilWaterTests.cmake).
    set_tests_properties(soil_lateral_zero_is_column PROPERTIES
                         FIXTURES_REQUIRED soil_water_balance)
endif()

# Restarts from step 3000, while water still runs: on the same ranks (the
# plotfiles and the balance to the bit) and on others (the plotfiles to the
# bit, the balance to round-off).
flume_add_restart_test(soil_lateral_restart_np3_np3 REFERENCE soil_lateral_balance
    INPUTS ${sw_inf}/inputs_balance
    FIRST_NPROCS 3 RESTART_NPROCS 3
    FIRST_ARGS ${sl_bal_args} flume.check_int=3000 flume.max_step=3500
    RESTART_ARGS ${sl_bal_args} flume.check_int=3000 flume.restart=chk03000
    CHECK_ARGS --prefix slb --gauges 0 --rewound --cut-line)
flume_add_restart_test(soil_lateral_restart_np2_np4 REFERENCE soil_lateral_balance
    INPUTS ${sw_inf}/inputs_balance
    FIRST_NPROCS 2 RESTART_NPROCS 4
    FIRST_ARGS ${sl_bal_args} flume.check_int=3000 flume.max_step=3000
    RESTART_ARGS ${sl_bal_args} flume.check_int=3000 flume.restart=chk03000
    CHECK_ARGS --prefix slb --gauges 0 --balance-rtol 1e-13)
# A restart with another transmissivity stops.
rs_abort(abort_soil_lateral_restart_transmissivity soil_lateral_balance
    EXPECT "its flume\\.soil_water\\.transmissivity over capacity differs from that of the inputs"
    ARGS ${sw_inf}/inputs_balance ${sl_bal_args} flume.soil_water.transmissivity=1.5
         flume.restart=${FLUME_TEST_RUN_DIR}/soil_lateral_balance/chk03000)
# A checkpoint with lateral flow and inputs with the column model, and the
# reverse (the checkpoint of soil_water_balance).
set(sl_as_column ${sl_bal_args})
list(FILTER sl_as_column EXCLUDE REGEX "soil_water\\.(type|transmissivity)=")
rs_abort(abort_soil_lateral_restart_as_column soil_lateral_balance
    EXPECT "it was written with flume\\.soil_water\\.type = lateral, and the inputs have column"
    ARGS ${sw_inf}/inputs_balance ${sl_as_column} flume.soil_water.type=column
         flume.restart=${FLUME_TEST_RUN_DIR}/soil_lateral_balance/chk03000)
rs_abort(abort_soil_lateral_restart_from_column soil_water_balance
    EXPECT "it was written with flume\\.soil_water\\.type = column, and the inputs have lateral"
    ARGS ${sw_inf}/inputs_balance ${sw_bal_args} flume.soil_water.type=lateral
         flume.soil_water.transmissivity=1.44
         flume.restart=${FLUME_TEST_RUN_DIR}/soil_water_balance/chk03000)

# --- Inputs that stop the run -------------------------------------------------
set(sl ${sw} flume.soil_water.type=lateral flume.soil_water.transmissivity=1)
flume_add_abort_test(abort_soil_lateral_transmissivity_negative
    EXPECT "${swk}\\.transmissivity must be >= 0 \\(m2/h\\); it is -1"
    ARGS ${rok} ${sl} flume.soil_water.transmissivity=-1)
flume_add_abort_test(abort_soil_lateral_transmissivity_nan
    EXPECT "${swk}\\.transmissivity must be finite"
    ARGS ${rok} ${sl} flume.soil_water.transmissivity=nan)
flume_add_abort_test(abort_soil_lateral_transmissivity_inf
    EXPECT "${swk}\\.transmissivity must be finite"
    ARGS ${rok} ${sl} flume.soil_water.transmissivity=inf)
set(sl_no_t ${sl})
list(FILTER sl_no_t EXCLUDE REGEX "soil_water\\.transmissivity=")
flume_add_abort_test(abort_soil_lateral_transmissivity_missing
    EXPECT "${swk}\\.type = lateral needs ${swk}\\.transmissivity or ${swk}\\.transmissivity_file"
    ARGS ${rok} ${sl_no_t})
# The five keys of the column model are needed with lateral too.
set(deck ${sl})
list(FILTER deck EXCLUDE REGEX "soil_water\\.capacity=")
flume_add_abort_test(abort_soil_lateral_capacity_missing
    EXPECT "${swk}\\.type = lateral needs ${swk}\\.capacity or ${swk}\\.capacity_file"
    ARGS ${rok} ${deck})
flume_add_abort_test(abort_soil_lateral_transmissivity_with_column
    EXPECT "${swk}\\.transmissivity is read only with ${swk}\\.type = lateral"
    ARGS ${rok} ${sw} flume.soil_water.transmissivity=1)
flume_add_abort_test(abort_soil_lateral_transmissivity_without_type
    EXPECT "${swk}\\.transmissivity_file is read only with ${swk}\\.type = lateral"
    ARGS ${rok} flume.soil_water.transmissivity_file=${sl_dir}/seep_capacity.asc)
flume_add_abort_test(abort_soil_lateral_value_and_file
    EXPECT "${swk}\\.transmissivity_file cannot be used with ${swk}\\.transmissivity"
    ARGS ${rok} ${sl} flume.soil_water.transmissivity_file=${sl_dir}/seep_capacity.asc)
flume_add_abort_test(abort_soil_lateral_transmissivity_file_negative
    EXPECT "${swk}\\.transmissivity_file \\([^)]*negative\\.asc\\): 16 cell\\(s\\) of the domain take a value that is not >= 0 \\(m2/h\\)"
    ARGS ${rok} ${sl_no_t} flume.soil_water.transmissivity_file=${bad}/negative.asc)
flume_add_abort_test(abort_soil_lateral_without_green_ampt
    EXPECT "${swk}\\.type = lateral needs flume\\.infiltration\\.type = green_ampt or sma"
    ARGS ${rok} flume.infiltration.type=curve_number flume.infiltration.cn.number=75
         flume.rain.type=constant flume.rain.rate=10 flume.soil_water.type=lateral
         flume.soil_water.capacity=30 flume.soil_water.initial=5
         flume.soil_water.percolation=10 flume.soil_water.return_time=2
         flume.soil_water.deep_fraction=0.1 flume.soil_water.transmissivity=1)
# T / C above 1e30 m/s stops with the message, also with the traps on
# overflow and on division by zero: the check forms no quotient that
# overflows.
flume_add_abort_test(abort_soil_lateral_speed_too_large
    EXPECT "${swk}\\.transmissivity / capacity: 64 cell\\(s\\) give a speed above 1e30 m/s"
    ARGS ${rok} ${sl} flume.soil_water.capacity=1e-30 flume.soil_water.initial=0
         flume.soil_water.percolation=0 flume.soil_water.transmissivity=1e20
         amrex.fpe_trap_overflow=1 amrex.fpe_trap_zero=1)
foreach(v 0 -2)
    flume_add_abort_test(abort_soil_lateral_valley_width_${v}
        EXPECT "${swk}\\.valley_width must be > 0 \\(m\\); it is ${v}"
        ARGS ${rok} ${sl} flume.soil_water.valley_width=${v})
endforeach()
foreach(v nan inf)
    flume_add_abort_test(abort_soil_lateral_valley_width_${v}
        EXPECT "${swk}\\.valley_width must be finite"
        ARGS ${rok} ${sl} flume.soil_water.valley_width=${v})
endforeach()
flume_add_abort_test(abort_soil_lateral_valley_width_with_column
    EXPECT "${swk}\\.valley_width is read only with ${swk}\\.type = lateral"
    ARGS ${rok} ${sw} flume.soil_water.valley_width=2)
