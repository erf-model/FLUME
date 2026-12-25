# ---------------------------------------------------------------------------
# Evaporation from the soil layer (flume.soil_water.depletion_fraction,
# Tests/SoilEvaporation/README.md). Included from Tests/CMakeLists.txt, which
# defines the functions and ${rok}, after the tests of the soil water
# (Tests/SoilWater, whose zone_*.asc, deck arguments, checker and reference
# run it uses), of the restart (rs_abort) and of the evaporation.
#
# Tests/SoilEvaporation/check_soil_evaporation.py computes the closed form of
# the layer from the keys on its own.
# ---------------------------------------------------------------------------
set(sev_dir ${CMAKE_CURRENT_SOURCE_DIR}/SoilEvaporation)
set(check_sev ${Python3_EXECUTABLE} ${sev_dir}/check_soil_evaporation.py)
# The keys the deck leaves to the command line: a surface that takes no
# water, the layer, the rate.
set(sev_k0 flume.infiltration.type=green_ampt flume.infiltration.green_ampt.conductivity=0
           flume.infiltration.green_ampt.suction=109.982
           flume.infiltration.green_ampt.deficit=0.3)
set(sev_soil flume.soil_water.capacity=100 flume.soil_water.initial=80)
set(sev_rate flume.evaporation.rate=36)

# The layer dries (inputs_dry): the whole rate down to 60 mm, then a rate
# that falls with the water left. The step that passes 60 mm is exact too.
flume_add_regtest(soil_evaporation_dry NPROCS 3
    INPUTS ${sev_dir}/inputs_dry
    ARGS ${sev_k0} ${sev_soil} ${sev_rate}
    OUTPUT "soil evaporation: the soil layer meets the demand the surface water leaves, depletion fraction 0\\.4"
    CHECK ${check_sev} sev --capacity 100 --initial 80 --depletion 0.4 --rate 36
          --n-plotfiles 5)
# 7 mm on the surface goes first, on 1 rank: the soil layer loses only what
# is left of the demand, also in the step in which the surface dries.
flume_add_regtest(soil_evaporation_pond NPROCS 1
    INPUTS ${sev_dir}/inputs_dry
    ARGS ${sev_k0} ${sev_soil} ${sev_rate}
         flume.init.surface_elevation=0.007
    CHECK ${check_sev} sev --capacity 100 --initial 80 --depletion 0.4 --rate 36 --pond 7
          --n-plotfiles 5)
# A rate from a table, linear in time (Tests/Evaporation/rate_day.txt, 9 mm in
# 4 h) on a layer of 12 mm holding 10: the layer follows its integral.
flume_add_regtest(soil_evaporation_table NPROCS 2
    INPUTS ${sev_dir}/inputs_dry
    ARGS ${sev_k0} ${sev_soil}
         flume.soil_water.capacity=12 flume.soil_water.initial=10
         flume.soil_water.depletion_fraction=0.5 flume.stop_time=16000 flume.evaporation.interpolation=linear
         flume.evaporation.file=${CMAKE_CURRENT_SOURCE_DIR}/Evaporation/rate_day.txt
    CHECK ${check_sev} sev --capacity 12 --initial 10 --depletion 0.5
          --table ${CMAKE_CURRENT_SOURCE_DIR}/Evaporation/rate_day.txt --linear --n-plotfiles 5)
# A depletion fraction of 1: the whole rate until the layer is empty, at
# 5000 s with 50 mm, and nothing after. With the traps on division by zero
# and on invalid: (1 - p) C = 0 divides nothing.
flume_add_regtest(soil_evaporation_full_rate NPROCS 2
    INPUTS ${sev_dir}/inputs_dry
    ARGS ${sev_k0} ${sev_soil} ${sev_rate}
         flume.soil_water.depletion_fraction=1 flume.soil_water.initial=50
         amrex.fpe_trap_zero=1 amrex.fpe_trap_invalid=1
    CHECK ${check_sev} sev --capacity 100 --initial 50 --depletion 1 --rate 36 --n-plotfiles 5)
# A layer of 1 mm under steps that ask for 0.9 mm: each step asks for more
# than (1 - p) C = 0.5 mm, and the layer still follows the closed form.
flume_add_regtest(soil_evaporation_thin_layer NPROCS 1
    INPUTS ${sev_dir}/inputs_dry
    ARGS ${sev_k0} ${sev_soil} ${sev_rate}
         flume.soil_water.depletion_fraction=0.5
         flume.soil_water.capacity=1 flume.soil_water.initial=1
    CHECK ${check_sev} sev --capacity 1 --initial 1 --depletion 0.5 --rate 36 --n-plotfiles 5)
# No soil layer (capacity 0): nothing to lose, with the same traps.
flume_add_regtest(soil_evaporation_no_soil NPROCS 1
    INPUTS ${sev_dir}/inputs_dry
    ARGS ${sev_k0} ${sev_soil} ${sev_rate}
         flume.soil_water.capacity=0 flume.soil_water.initial=0
         amrex.fpe_trap_zero=1 amrex.fpe_trap_invalid=1
    CHECK ${check_sev} sev --capacity 0 --initial 0 --depletion 0.4 --rate 36 --n-plotfiles 5)
# A depletion fraction of 0, with percolation: the rate falls from the start,
# both losses are linear in S and the steps commute, so S is exact; the split
# of the loss between the two is of first order.
flume_add_regtest(soil_evaporation_percolation NPROCS 2
    INPUTS ${sev_dir}/inputs_dry
    ARGS ${sev_k0} ${sev_soil} ${sev_rate}
         flume.soil_water.depletion_fraction=0 flume.soil_water.percolation=36
    CHECK ${check_sev} sev --capacity 100 --initial 80 --depletion 0 --rate 36
          --percolation 36 --rtol 0.0025 --n-plotfiles 5)
# The same through (1 - p) C: of first order in the step. A step 9 times
# shorter has an error 9 times smaller.
flume_add_regtest(soil_evaporation_percolation_limit NPROCS 2
    INPUTS ${sev_dir}/inputs_dry
    ARGS ${sev_k0} ${sev_soil} ${sev_rate}
         flume.soil_water.percolation=36
    CHECK ${check_sev} sev --capacity 100 --initial 80 --depletion 0.4 --rate 36
          --percolation 36 --rtol 0.0025 --n-plotfiles 5)
flume_add_regtest(soil_evaporation_percolation_limit_10s NPROCS 2
    INPUTS ${sev_dir}/inputs_dry
    ARGS ${sev_k0} ${sev_soil} ${sev_rate}
         flume.soil_water.percolation=36 flume.max_dt=10 flume.plot_int=200
    CHECK ${check_sev} sev --capacity 100 --initial 80 --depletion 0.4 --rate 36
          --percolation 36 --rtol 0.00028 --n-plotfiles 5)
# Capacity and starting water from files with two halves (100 and 40 mm, 50
# and 40 mm): each cell follows its own closed form.
flume_add_regtest(soil_evaporation_files NPROCS 2
    INPUTS ${sev_dir}/inputs_dry
    ARGS ${sev_k0} ${sev_rate}
         flume.soil_water.depletion_fraction=0.55
         flume.soil_water.capacity_file=${sw_dir}/zone_capacity.asc
         flume.soil_water.initial_file=${sw_dir}/zone_initial.asc
    CHECK ${check_sev} sev --capacity-file ${sw_dir}/zone_capacity.asc
          --initial-file ${sw_dir}/zone_initial.asc --depletion 0.55 --rate 36 --n-plotfiles 5)
# With SMA infiltration the layer dries by the same rule.
flume_add_regtest(soil_evaporation_sma NPROCS 2
    INPUTS ${sev_dir}/inputs_dry
    ARGS ${sev_soil} ${sev_rate}
         flume.infiltration.type=sma flume.infiltration.sma.max_rate=0
    CHECK ${check_sev} sev --capacity 100 --initial 80 --depletion 0.4 --rate 36
          --n-plotfiles 5)
# flume.soil_water.valley_width: a strip of 2 m in the valley cells of 15 m
# loses 2 / 15 of the demand of the cell, so it dries as the layers beside it
# (Tests/SoilLateral/valley_x.asc; T = 0, so no layer hands water on).
flume_add_regtest(soil_evaporation_valley NPROCS 2
    INPUTS ${sev_dir}/inputs_dry
    ARGS ${sev_k0} ${sev_soil} ${sev_rate}
         flume.n_cell=21\ 4 flume.prob_hi=315\ 60
         flume.bed.file=${CMAKE_CURRENT_SOURCE_DIR}/SoilLateral/valley_x.asc
         flume.soil_water.type=lateral flume.soil_water.transmissivity=0
         flume.soil_water.valley_width=2
    OUTPUT "valley width 2 m: 4 valley cell\\(s\\), 4 with a soil layer narrower"
    CHECK ${check_sev} sev --capacity 100 --initial 80 --depletion 0.4 --rate 36
          --strip 10 0.13333333333333333 --n-plotfiles 5)
# Steps that take 4e-10 m from a layer of 50 mm, a tenth of the rounding of a
# single-precision S: the layer keeps its rounding, so it follows the closed
# form. In double precision each step rounds S once.
set(sev_tol 1)
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(sev_tol 0.01)
endif()
flume_add_regtest(soil_evaporation_small_steps NPROCS 2
    INPUTS ${sev_dir}/inputs_dry
    ARGS ${sev_k0} ${sev_soil} ${sev_rate}
         flume.evaporation.rate=0.0036 flume.soil_water.initial=50 flume.max_dt=0.5
         flume.stop_time=600 flume.plot_int=400
    CHECK ${check_sev} sev --capacity 100 --initial 50 --depletion 0.4 --rate 0.0036
          --tol-eps ${sev_tol} --n-plotfiles 4)
# 40 of 50 mm in 1200 steps, at p = 1: the depth lost since the start keeps
# its rounding too, so in single precision it does not drift.
flume_add_regtest(soil_evaporation_many_steps NPROCS 1
    INPUTS ${sev_dir}/inputs_dry
    ARGS ${sev_k0} ${sev_soil} ${sev_rate}
         flume.evaporation.rate=240 flume.soil_water.initial=50 flume.max_dt=0.5
         flume.soil_water.depletion_fraction=1 flume.stop_time=600 flume.plot_int=400
    CHECK ${check_sev} sev --capacity 100 --initial 50 --depletion 1 --rate 240
          --tol-eps ${sev_tol} --n-plotfiles 4)
# Example 37 of FAO Irrigation and Drainage Paper 56 (Allen et al. 1998): 160
# mm of available water, a depletion of 55 mm at the start, p = 0.40, 6 mm/d.
# The water left at the end of each of the 10 days within 1 mm of the
# published daily balance, which holds the rate over each day; FLUME follows
# the falling rate within it.
flume_add_regtest(soil_evaporation_fao56_example NPROCS 1
    INPUTS ${sev_dir}/inputs_dry
    ARGS ${sev_k0} ${sev_soil} ${sev_rate}
         flume.soil_water.capacity=160 flume.soil_water.initial=105
         flume.evaporation.rate=0.25 flume.max_dt=3600 flume.stop_time=864000
         flume.plot_int=24
    CHECK ${check_sev} sev --capacity 160 --initial 105 --depletion 0.4 --rate 0.25
          --published 99.0,93.0,87.2,81.7,76.6,71.8,67.4,63.1,59.2,55.5 --published-tol 1.0
          --n-plotfiles 11)

# Rain, runoff, Green-Ampt on a conductivity map, buildings, both stores and
# evaporation at 20 mm/h (the deck of soil_water_balance): the surface water
# balances, in every cell the water infiltrated is what the stores gained
# and lost, the evaporation of the layer included, and building cells hold
# and lose none.
set(sev_bal ${sw_bal_args} flume.soil_water.depletion_fraction=0.5 flume.evaporation.rate=20)
flume_add_regtest(soil_evaporation_balance NPROCS 3
    INPUTS ${sw_inf}/inputs_balance
    ARGS ${sev_bal} flume.check_int=3000
    CHECK ${check_sw} swb --ledger 2 --capacity 8 --evaporates
          --buildings ${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc --n-plotfiles 5)
if(TEST soil_evaporation_balance)
    set_tests_properties(soil_evaporation_balance PROPERTIES
                         FIXTURES_SETUP soil_evaporation_balance)
endif()
flume_add_regtest(soil_evaporation_balance_boxes NPROCS 2
    INPUTS ${sw_inf}/inputs_balance
    ARGS ${sev_bal} flume.max_grid_size=8 fabarray.mfiter_tile_size=4\ 4\ 1024
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py swb
          ${FLUME_TEST_RUN_DIR}/soil_evaporation_balance --cells)
if(TEST soil_evaporation_balance AND TEST soil_evaporation_balance_boxes)
    set_tests_properties(soil_evaporation_balance_boxes PROPERTIES
                         FIXTURES_REQUIRED soil_evaporation_balance)
endif()
# With lateral flow of the soil layer (the deck of soil_lateral_balance): the
# water of the soil adds up over the cells, the evaporation included.
flume_add_regtest(soil_evaporation_lateral_balance NPROCS 3
    INPUTS ${sw_inf}/inputs_balance
    ARGS ${sev_bal} flume.plot_file=slb flume.soil_water.type=lateral
         flume.soil_water.transmissivity=1.44 flume.buildings.height=0.005
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/SoilLateral/check_soil_lateral.py slb
          --capacity 8 --transmissivity 1.44 --slope 0.02 0.01 --ledger 2 --evaporates
          --buildings ${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc --n-plotfiles 5)
# With SMA infiltration (the deck of sma_balance), whose rate rises as the
# layer dries: each cell's ledger closes, and the volume infiltrated is
# pinned: 3.70 m3, against 3.55 m3 at the same rate without the key.
flume_add_regtest(soil_evaporation_sma_balance NPROCS 3
    INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/SmaInfiltration/inputs_balance
    ARGS flume.rain.file=${CMAKE_CURRENT_SOURCE_DIR}/Rain/hyetograph_steps.txt
         flume.infiltration.sma.max_rate_file=${sw_inf}/conductivity_columns.asc
         flume.buildings.file=${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc
         flume.soil_water.type=column flume.soil_water.depletion_fraction=1
         flume.evaporation.rate=20
    OUTPUT "infiltrated 3\\.69[78]"
    CHECK ${check_sw} smb --ledger 2 --capacity 8 --evaporates
          --buildings ${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc --n-plotfiles 5)
# A restart may change the fraction: the run goes on, and the ledgers close.
# Without a water-balance log, which run_case.py reads from step 0.
flume_add_regtest(soil_evaporation_restart_other_fraction NPROCS 3
    INPUTS ${sw_inf}/inputs_balance
    ARGS ${sev_bal} flume.soil_water.depletion_fraction=1 flume.log_int=0
         flume.restart=${FLUME_TEST_RUN_DIR}/soil_evaporation_balance/chk03000
    OUTPUT "depletion fraction 1"
    CHECK ${check_sw} swb --ledger 2 --capacity 8 --evaporates
          --buildings ${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc --n-plotfiles 2)
if(TEST soil_evaporation_balance AND TEST soil_evaporation_restart_other_fraction)
    set_tests_properties(soil_evaporation_restart_other_fraction PROPERTIES
                         FIXTURES_REQUIRED soil_evaporation_balance)
endif()
# A rate of 0 takes nothing: every value of soil_water_balance, to the bit.
flume_add_regtest(soil_evaporation_zero_rate NPROCS 3
    INPUTS ${sw_inf}/inputs_balance
    ARGS ${sw_bal_args} flume.soil_water.depletion_fraction=0.5 flume.evaporation.rate=0
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py swb
          ${FLUME_TEST_RUN_DIR}/soil_water_balance --cells --skip-var evaporated_depth
          --skip-var soil_evaporated_depth)
if(TEST soil_evaporation_zero_rate AND TEST soil_water_balance)
    set_tests_properties(soil_evaporation_zero_rate PROPERTIES
                         FIXTURES_REQUIRED soil_water_balance)
endif()

# Restarts from step 3000, on the same ranks and on others.
flume_add_restart_test(soil_evaporation_restart_np3_np3 REFERENCE soil_evaporation_balance
    INPUTS ${sw_inf}/inputs_balance
    FIRST_NPROCS 3 RESTART_NPROCS 3
    FIRST_ARGS ${sev_bal} flume.check_int=3000 flume.max_step=3000
    RESTART_ARGS ${sev_bal} flume.check_int=3000 flume.restart=chk03000
    CHECK_ARGS --prefix swb --gauges 0)
flume_add_restart_test(soil_evaporation_restart_np2_np4 REFERENCE soil_evaporation_balance
    INPUTS ${sw_inf}/inputs_balance
    FIRST_NPROCS 2 RESTART_NPROCS 4
    FIRST_ARGS ${sev_bal} flume.check_int=3000 flume.max_step=3000
    RESTART_ARGS ${sev_bal} flume.check_int=3000 flume.restart=chk03000
    CHECK_ARGS --prefix swb --gauges 0 --balance-rtol 1e-13)
# A checkpoint with the soil evaporation and inputs without it.
rs_abort(abort_soil_evaporation_restart_without soil_evaporation_balance
    EXPECT "its sources \\(rain green_ampt_infiltration soil_water evaporation soil_evaporation manning_friction\\) differ from those of the inputs \\(rain green_ampt_infiltration soil_water evaporation manning_friction\\)"
    ARGS ${sw_inf}/inputs_balance ${sw_bal_args} flume.evaporation.rate=20
         flume.restart=${FLUME_TEST_RUN_DIR}/soil_evaporation_balance/chk03000)
# The reverse: a checkpoint without it and inputs with it.
rs_abort(abort_soil_evaporation_restart_added soil_water_balance
    EXPECT "its sources \\(rain green_ampt_infiltration soil_water manning_friction\\) differ from those of the inputs \\(rain green_ampt_infiltration soil_water evaporation soil_evaporation manning_friction\\)"
    ARGS ${sw_inf}/inputs_balance ${sev_bal}
         flume.restart=${FLUME_TEST_RUN_DIR}/soil_water_balance/chk03000)

# --- Inputs that stop the run -------------------------------------------------
foreach(value -0.1 1.5)
    flume_add_abort_test(abort_soil_evaporation_depletion_fraction_${value}
        EXPECT "flume\\.soil_water\\.depletion_fraction must be >= 0 and <= 1; it is ${value}"
        ARGS ${rok} ${sw} flume.evaporation.rate=1 flume.soil_water.depletion_fraction=${value})
endforeach()
flume_add_abort_test(abort_soil_evaporation_depletion_fraction_inf
    EXPECT "flume\\.soil_water\\.depletion_fraction must be finite"
    ARGS ${rok} ${sw} flume.evaporation.rate=1 flume.soil_water.depletion_fraction=inf)
flume_add_abort_test(abort_soil_evaporation_without_type
    EXPECT "flume\\.soil_water\\.depletion_fraction is read only with flume\\.soil_water\\.type = column or lateral"
    ARGS ${rok} flume.evaporation.rate=1 flume.soil_water.depletion_fraction=0.5)
flume_add_abort_test(abort_soil_evaporation_without_rate
    EXPECT "flume\\.soil_water\\.depletion_fraction needs flume\\.evaporation\\.rate or flume\\.evaporation\\.file"
    ARGS ${rok} ${sw} flume.soil_water.depletion_fraction=0.5)
