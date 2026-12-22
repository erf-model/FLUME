# ---------------------------------------------------------------------------
# SMA infiltration (flume.infiltration.type = sma,
# Tests/SmaInfiltration/README.md). Included from Tests/CMakeLists.txt, which
# defines the functions, ${rok} and ${bad}, after
# Tests/SoilWater/SoilWaterTests.cmake and
# Tests/SoilLateral/SoilLateralTests.cmake (their checkers, decks and
# reference runs), Tests/Burn/BurnTests.cmake (its grid and table) and
# Tests/Restart/RestartTests.cmake (flume_add_restart_test, rs_abort).
#
# Tests/SmaInfiltration/check_sma.py computes each closed form from the keys
# on its own (--ponded, --rain, --split).
# ---------------------------------------------------------------------------
set(sma_dir ${CMAKE_CURRENT_SOURCE_DIR}/SmaInfiltration)
set(check_sma ${Python3_EXECUTABLE} ${sma_dir}/check_sma.py)

# Under ponding (inputs_ponded): the layer fills as C - (C - S0) e^(-a t).
flume_add_regtest(sma_ponded NPROCS 2
    INPUTS ${sma_dir}/inputs_ponded
    OUTPUT "SMA infiltration: max rate 36 mm/h"
    CHECK ${check_sma} smp --ponded 36 100 20 500 --tol-eps 0.25 --n-plotfiles 19)
# The step is exact, so steps 10 times shorter give the same closed form
# (1 h, 7200 steps).
flume_add_regtest(sma_ponded_small_steps NPROCS 1
    INPUTS ${sma_dir}/inputs_ponded
    ARGS flume.max_dt=0.5 flume.stop_time=3600 flume.plot_int=1800
    CHECK ${check_sma} smp --ponded 36 100 20 500 --tol-eps 0.25 --n-plotfiles 5)

# Under steady rain (inputs_rain): all the rain infiltrates to t_p = 6000 s,
# where the capacity has fallen to the rain; the capacity limits after. The
# time of ponding and the water taken do not depend on the step: the same
# closed form on the solver's steps and on steps of at most 7 s, which do
# not land on t_p.
flume_add_regtest(sma_rain NPROCS 3
    INPUTS ${sma_dir}/inputs_rain
    CHECK ${check_sma} smr --rain 18 36 100 20 --tol-eps 0.25 --n-plotfiles 9)
flume_add_regtest(sma_rain_steps_of_7s NPROCS 1
    INPUTS ${sma_dir}/inputs_rain
    ARGS flume.max_dt=7 flume.plot_int=300
    CHECK ${check_sma} smr --rain 18 36 100 20 --tol-eps 0.25 --n-plotfiles 7)
# Rain above the capacity at the start (36 mm/h against 28.8): ponded from
# the first step.
flume_add_regtest(sma_rain_ponds_at_once NPROCS 2
    INPUTS ${sma_dir}/inputs_rain
    ARGS flume.rain.rate=36
    CHECK ${check_sma} smr --rain 36 36 100 20 --tol-eps 0.25 --n-plotfiles 9)
# A full layer at the start takes nothing: the depth is all the rain.
flume_add_regtest(sma_rain_full_layer NPROCS 1
    INPUTS ${sma_dir}/inputs_rain
    ARGS flume.soil_water.initial=100
    CHECK ${check_sma} smr --rain 18 36 100 100 --tol-eps 0.25 --n-plotfiles 9)
# No soil layer (capacity 0) takes nothing, and the rate f_max / C is 0, not
# a division by zero: with the traps on division by zero and on invalid.
flume_add_regtest(sma_no_soil NPROCS 2
    INPUTS ${sma_dir}/inputs_rain
    ARGS flume.soil_water.capacity=0 flume.soil_water.initial=0 amrex.fpe_trap_zero=1
         amrex.fpe_trap_invalid=1
    CHECK ${check_sw} smr --fill 18 0 0 --n-plotfiles 9)
# f_max = 0 is an impervious cell.
flume_add_regtest(sma_zero_rate NPROCS 1
    INPUTS ${sma_dir}/inputs_rain
    ARGS flume.infiltration.sma.max_rate=0
    CHECK ${check_sma} smr --rain 18 0 100 20 --tol-eps 0.25 --n-plotfiles 9)

# Infiltration and percolation together (inputs_ponded with P = 18 mm/h, a
# lower store of 2 h, a quarter lost deep): a step is the infiltration, then
# the two stores. On steps of exactly 4 s every soil field follows the two
# repeated step by step (--split), and the layer differs from the solution
# of the two acting together by 4.40e-3 mm at most; on steps of 2 s by
# 2.20e-3 mm (first order in the step; 2.26e-3 mm in single precision, so
# the bounds are 4.2e-3 to 4.6e-3 and 2.1e-3 to 2.3e-3 mm).
set(sma_split flume.soil_water.percolation=18 flume.soil_water.return_time=2
              flume.soil_water.deep_fraction=0.25 flume.stop_time=7200)
flume_add_regtest(sma_percolation NPROCS 2
    INPUTS ${sma_dir}/inputs_ponded
    ARGS ${sma_split} flume.max_dt=4 flume.plot_int=300
    CHECK ${check_sma} smp --split 36 100 20 18 2 0.25 500 4 --n-plotfiles 7
          --together-min 4.2e-3 --together-max 4.6e-3)
flume_add_regtest(sma_percolation_half_step NPROCS 2
    INPUTS ${sma_dir}/inputs_ponded
    ARGS ${sma_split} flume.max_dt=2 flume.plot_int=600
    CHECK ${check_sma} smp --split 36 100 20 18 2 0.25 500 2 --n-plotfiles 7
          --together-min 2.1e-3 --together-max 2.3e-3)

# Small steps on a slow rain: 0.036 mm/h, all taken, adds 5e-12 m per step
# of 0.5 s to a layer that holds 50 mm, below the rounding of a
# single-precision S. With the carry of the layer each cell's ledger closes
# (Tests/SoilWater/check_soil_water.py --ledger, tolerances as
# soil_water_fill_small_steps). The ledger also closes when nothing
# infiltrates, so the run must print that all the rain did.
flume_add_regtest(sma_rain_small_steps NPROCS 2
    INPUTS ${sma_dir}/inputs_rain
    ARGS flume.rain.rate=0.036 flume.soil_water.initial=50 flume.max_dt=0.5
         flume.stop_time=600 flume.plot_int=400
    OUTPUT "rain (0\\.0384|0\\.03839999[0-9]*), infiltrated (0\\.0384|0\\.03839999[0-9]*),"
    CHECK ${check_sw} smr --ledger 50 --capacity 100 --tol-eps ${sw_fill_tol} --n-plotfiles 4)

# A very large f_max leaves saturation excess alone: every value of every
# cell of the Green-Ampt run of Tests/SoilWater/inputs_fill (K above the
# rain, a layer of 30 mm that fills at 2400 s), to the bit, and the same
# steps. Both on one rank, so the pair also runs without MPI.
flume_add_regtest(sma_reference_green_ampt NPROCS 1
    INPUTS ${sw_dir}/inputs_fill
    CHECK ${check_sw} swf --fill 36 30 6 --n-plotfiles 8)
flume_add_regtest(sma_large_rate_is_green_ampt NPROCS 1
    INPUTS ${sma_dir}/inputs_rain
    ARGS flume.rain.rate=36 flume.soil_water.capacity=30 flume.soil_water.initial=6
         flume.infiltration.sma.max_rate=1e30 flume.stop_time=7200 flume.plot_file=swf
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py swf
          ${FLUME_TEST_RUN_DIR}/sma_reference_green_ampt --cells)
if(TEST sma_reference_green_ampt)
    set_tests_properties(sma_reference_green_ampt PROPERTIES
                         FIXTURES_SETUP sma_reference_green_ampt)
    set_tests_properties(sma_large_rate_is_green_ampt PROPERTIES
                         FIXTURES_REQUIRED sma_reference_green_ampt)
endif()

# Every store at work (inputs_balance: a sloped, walled domain, second
# order, a burst of rain, a map of f_max with two impervious columns, and
# buildings). The water of the surface balances with the soil_return column
# (run_case.py), and in every cell the water infiltrated is what the stores
# gained and lost; the building cells hold nothing. The ledger also closes
# when nothing infiltrates, so the volumes of the last balance line are
# pinned: 4.33 m3 infiltrated and 2.86 m3 returned (to the digits both
# precisions share).
set(sma_files flume.rain.file=${CMAKE_CURRENT_SOURCE_DIR}/Rain/hyetograph_steps.txt
              flume.infiltration.sma.max_rate_file=${sw_inf}/conductivity_columns.asc
              flume.buildings.file=${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc)
set(sma_bal_args ${sma_files} flume.soil_water.type=column)
flume_add_regtest(sma_balance NPROCS 3
    INPUTS ${sma_dir}/inputs_balance
    ARGS ${sma_bal_args} flume.check_int=3000
    OUTPUT "(?s)SMA infiltration: max rate from 0 to 120\\.396 \\([^)]*conductivity_columns\\.asc\\) mm/h; 256 building cell\\(s\\) impervious.*infiltrated 4\\.33[23][0-9]*, soil_return 2\\.86"
    CHECK ${check_sw} smb --ledger 2 --capacity 8
          --buildings ${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc --n-plotfiles 5)
# The same on 2 ranks in boxes of 8 cells, tiles of 4: every value of every
# cell is that of the run on 9 boxes.
flume_add_regtest(sma_balance_boxes NPROCS 2
    INPUTS ${sma_dir}/inputs_balance
    ARGS ${sma_bal_args} flume.max_grid_size=8 fabarray.mfiter_tile_size=4\ 4\ 1024
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py smb
          ${FLUME_TEST_RUN_DIR}/sma_balance --cells)
if(TEST sma_balance)
    set_tests_properties(sma_balance PROPERTIES FIXTURES_SETUP sma_balance)
    if(TEST sma_balance_boxes)
        set_tests_properties(sma_balance_boxes PROPERTIES FIXTURES_REQUIRED sma_balance)
    endif()
endif()
# With lateral flow of the soil layer (flume.soil_water.type = lateral;
# T = 1.44 m2/h, buildings 5 mm high as soil_lateral_balance): the water of
# the soil adds up over the cells (Tests/SoilLateral/check_soil_lateral.py
# --ledger). SMA infiltration alone never fills a layer; here the layers
# start with 6 of their 8 mm and percolate at 2 mm/h, so the water handed
# down the slope fills those at the walls, which return what they cannot
# take (the check requires exfiltration). The volumes of the last balance
# line are pinned: 1.48 m3 infiltrated and 1.64 m3 returned.
flume_add_regtest(sma_lateral_balance NPROCS 3
    INPUTS ${sma_dir}/inputs_balance
    ARGS ${sma_files} flume.soil_water.type=lateral flume.soil_water.transmissivity=1.44
         flume.buildings.height=0.005 flume.plot_file=sml flume.soil_water.initial=6
         flume.soil_water.percolation=2
    OUTPUT "infiltrated 1\\.48[34][0-9]*, soil_return 1\\.64"
    CHECK ${check_sl} sml --capacity 8 --transmissivity 1.44 --slope 0.02 0.01 --ledger 6
          --buildings ${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc --n-plotfiles 5)

# The same with noise on the bed and flume.soil_water.valley_width = 0.5 m on
# cells of 1 m: each layer starts with, and holds at most, the part of its
# valley strip (check_valley.py --cells), and the water adds up.
set(sma_valley_args ${sma_files} flume.soil_water.type=lateral
    flume.soil_water.transmissivity=1.44 flume.buildings.height=0.005 flume.bed.noise=0.05
    flume.plot_file=smv flume.soil_water.initial=6 flume.soil_water.percolation=2)
flume_add_regtest(sma_lateral_valley NPROCS 3
    INPUTS ${sma_dir}/inputs_balance
    ARGS ${sma_valley_args} flume.soil_water.valley_width=0.5 flume.check_int=1000
    CHECK ${check_sv} smv --capacity 8 --initial 6 --width 0.5 --cells --n-plotfiles 3
          --buildings ${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc)
if(TEST sma_lateral_valley)
    set_tests_properties(sma_lateral_valley PROPERTIES FIXTURES_SETUP sma_lateral_valley)
endif()
rs_abort(abort_sma_restart_valley_width sma_lateral_valley
    EXPECT "flume\\.soil_water\\.capacity, which flume\\.soil_water\\.valley_width lowers in valley cells\\) differs"
    ARGS ${sma_dir}/inputs_balance ${sma_valley_args} flume.soil_water.valley_width=0.25
         flume.restart=${FLUME_TEST_RUN_DIR}/sma_lateral_valley/chk01000)

# Restarts from step 3000, while water still runs: on the same ranks (the
# plotfiles and the balance to the bit) and on others (the plotfiles to the
# bit, the balance to round-off).
flume_add_restart_test(sma_restart_np3_np3 REFERENCE sma_balance
    INPUTS ${sma_dir}/inputs_balance
    FIRST_NPROCS 3 RESTART_NPROCS 3
    FIRST_ARGS ${sma_bal_args} flume.check_int=3000 flume.max_step=3500
    RESTART_ARGS ${sma_bal_args} flume.check_int=3000 flume.restart=chk03000
    CHECK_ARGS --prefix smb --gauges 0 --rewound --cut-line)
flume_add_restart_test(sma_restart_np2_np4 REFERENCE sma_balance
    INPUTS ${sma_dir}/inputs_balance
    FIRST_NPROCS 2 RESTART_NPROCS 4
    FIRST_ARGS ${sma_bal_args} flume.check_int=3000 flume.max_step=3000
    RESTART_ARGS ${sma_bal_args} flume.check_int=3000 flume.restart=chk03000
    CHECK_ARGS --prefix smb --gauges 0 --balance-rtol 1e-13)
# A restart with another f_max stops.
rs_abort(abort_sma_restart_max_rate sma_balance
    EXPECT "its infiltration rate \\(flume\\.infiltration\\.sma\\.max_rate over flume\\.soil_water\\.capacity, which flume\\.soil_water\\.valley_width lowers in valley cells\\) differs from that of the inputs"
    ARGS ${sma_dir}/inputs_balance flume.rain.file=${CMAKE_CURRENT_SOURCE_DIR}/Rain/hyetograph_steps.txt
         flume.buildings.file=${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc
         flume.infiltration.sma.max_rate=20 flume.soil_water.type=column
         flume.restart=${FLUME_TEST_RUN_DIR}/sma_balance/chk03000)
# A checkpoint written with Green-Ampt infiltration (soil_water_balance) and
# inputs with sma.
rs_abort(abort_sma_restart_from_green_ampt soil_water_balance
    EXPECT "its sources \\(rain green_ampt_infiltration soil_water manning_friction\\) differ from those of the inputs \\(rain sma_infiltration soil_water manning_friction\\)"
    ARGS ${sma_dir}/inputs_balance ${sma_bal_args}
         flume.restart=${FLUME_TEST_RUN_DIR}/soil_water_balance/chk03000)

# --- Inputs that stop the run -------------------------------------------------
set(sma_soil flume.soil_water.type=column flume.soil_water.capacity=30
             flume.soil_water.initial=5 flume.soil_water.percolation=10
             flume.soil_water.return_time=2 flume.soil_water.deep_fraction=0.1)
set(sma flume.infiltration.type=sma flume.infiltration.sma.max_rate=20 ${sma_soil})
set(smak "flume\\.infiltration\\.sma")
flume_add_abort_test(abort_sma_max_rate_negative
    EXPECT "${smak}\\.max_rate must be >= 0 \\(mm/h\\); it is -1"
    ARGS ${rok} ${sma} flume.infiltration.sma.max_rate=-1)
flume_add_abort_test(abort_sma_max_rate_inf
    EXPECT "${smak}\\.max_rate must be finite"
    ARGS ${rok} ${sma} flume.infiltration.sma.max_rate=inf)
flume_add_abort_test(abort_sma_max_rate_nan
    EXPECT "${smak}\\.max_rate must be finite"
    ARGS ${rok} ${sma} flume.infiltration.sma.max_rate=nan)
flume_add_abort_test(abort_sma_max_rate_missing
    EXPECT "flume\\.infiltration\\.type = sma needs ${smak}\\.max_rate or ${smak}\\.max_rate_file"
    ARGS ${rok} flume.infiltration.type=sma ${sma_soil})
flume_add_abort_test(abort_sma_max_rate_value_and_file
    EXPECT "${smak}\\.max_rate_file cannot be used with ${smak}\\.max_rate"
    ARGS ${rok} ${sma} flume.infiltration.sma.max_rate_file=${sw_inf}/conductivity_columns.asc)
flume_add_abort_test(abort_sma_max_rate_file_negative
    EXPECT "${smak}\\.max_rate_file \\([^)]*negative\\.asc\\): 16 cell\\(s\\) of the domain take a value that is not >= 0 \\(mm/h\\)"
    ARGS ${rok} flume.infiltration.type=sma ${sma_soil}
         flume.infiltration.sma.max_rate_file=${bad}/negative.asc)
# The key or its file without the type, and with another type.
flume_add_abort_test(abort_sma_max_rate_without_type
    EXPECT "${smak}\\.max_rate is read only with flume\\.infiltration\\.type = sma"
    ARGS ${rok} flume.infiltration.sma.max_rate=20)
flume_add_abort_test(abort_sma_max_rate_file_with_green_ampt
    EXPECT "${smak}\\.max_rate_file is read only with flume\\.infiltration\\.type = sma"
    ARGS ${rok} flume.infiltration.type=green_ampt flume.infiltration.green_ampt.conductivity=10
         flume.infiltration.green_ampt.suction=100 flume.infiltration.green_ampt.deficit=0.3
         flume.infiltration.sma.max_rate_file=${sw_inf}/conductivity_columns.asc)
# sma needs the soil layer it fills.
flume_add_abort_test(abort_sma_without_soil_water
    EXPECT "flume\\.infiltration\\.type = sma needs flume\\.soil_water\\.type = column or lateral"
    ARGS ${rok} flume.infiltration.type=sma flume.infiltration.sma.max_rate=20)
flume_add_abort_test(abort_sma_soil_water_none
    EXPECT "flume\\.infiltration\\.type = sma needs flume\\.soil_water\\.type = column or lateral"
    ARGS ${rok} flume.infiltration.type=sma flume.infiltration.sma.max_rate=20
         flume.soil_water.type=none)
# The keys of Green-Ampt are not read with sma.
flume_add_abort_test(abort_sma_with_green_ampt_conductivity
    EXPECT "flume\\.infiltration\\.green_ampt\\.conductivity is read only with flume\\.infiltration\\.type = green_ampt"
    ARGS ${rok} ${sma} flume.infiltration.green_ampt.conductivity=10)
flume_add_abort_test(abort_sma_with_green_ampt_recovery
    EXPECT "flume\\.infiltration\\.green_ampt\\.recovery is read only with flume\\.infiltration\\.type = green_ampt"
    ARGS ${rok} ${sma} flume.infiltration.green_ampt.recovery=swmm)
# f_max / C above 1e30 1/s stops with the message, also with the traps on
# overflow and on division by zero: the check forms no rate that overflows.
flume_add_abort_test(abort_sma_rate_too_large
    EXPECT "${smak}\\.max_rate / flume\\.soil_water\\.capacity: 64 cell\\(s\\) give a rate above 1e30 1/s"
    ARGS ${rok} ${sma} flume.soil_water.capacity=1e-30 flume.soil_water.initial=0
         flume.soil_water.percolation=0 flume.infiltration.sma.max_rate=1e20
         amrex.fpe_trap_overflow=1 amrex.fpe_trap_zero=1)
# The burn table has a conductivity factor for Green-Ampt only: a factor
# other than 1 with sma stops (Tests/Burn/table: 0.8 for class 1).
flume_add_abort_test(abort_sma_burn_conductivity
    EXPECT "class 1 has a conductivity factor of 0\\.8000000[0-9]*, but the run has no Green-Ampt infiltration"
    ARGS ${ok} flume.rain.type=constant flume.rain.rate=10 flume.friction.manning=0.03
         flume.interception.capacity=1 ${sma} ${burn_grid} flume.burn.table=${burn_table})
