# ---------------------------------------------------------------------------
# The water of the soil below each cell (flume.soil_water.*,
# Tests/SoilWater/README.md). Included from Tests/CMakeLists.txt, which
# defines the functions and ${rok}, after
# Tests/Infiltration/InfiltrationTests.cmake (whose decks and reference run
# it uses) and Tests/Restart/RestartTests.cmake (flume_add_restart_test,
# rs_abort).
#
# Tests/SoilWater/check_soil_water.py computes the layer that fills and the
# exact solution of the two stores from the keys on its own (--fill,
# --drain, --drain-files). Its --ledger compares the solver's fields with
# each other: in every cell the water infiltrated equal to what the stores
# gained and lost.
# ---------------------------------------------------------------------------
set(sw_dir ${CMAKE_CURRENT_SOURCE_DIR}/SoilWater)
set(check_sw ${Python3_EXECUTABLE} ${sw_dir}/check_soil_water.py)
set(sw_inf ${CMAKE_CURRENT_SOURCE_DIR}/Infiltration)
set(sw_fields --skip-var soil_storage --skip-var lower_storage --skip-var soil_returned_depth
              --skip-var deep_loss_depth)

# The layer fills (inputs_fill): 36 mm/h on a soil that takes it all and
# holds 30 mm, 6 mm at the start. Every cell infiltrates all the rain to
# 2400 s and none after; the depth is then the rain since 2400 s.
flume_add_regtest(soil_water_fill NPROCS 2
    INPUTS ${sw_dir}/inputs_fill
    OUTPUT "soil water \\(column\\): capacity 30 mm, initial 6 mm, percolation 0 mm/h, return time 1 h, deep fraction 0"
    CHECK ${check_sw} swf --fill 36 30 6 --n-plotfiles 8)

# No soil layer (capacity 0, a rock cell) with a percolation rate: the cells
# take no water, so the depth is all the rain, and the rate P / C is 0, not
# 0 / 0. With the trap on division by zero: the conversion never divides
# by 0, also where the compiler divides before it selects.
flume_add_regtest(soil_water_no_soil NPROCS 2
    INPUTS ${sw_dir}/inputs_fill
    ARGS flume.soil_water.capacity=0 flume.soil_water.initial=0
         flume.soil_water.percolation=36 amrex.fpe_trap_zero=1 amrex.fpe_trap_invalid=1
    CHECK ${check_sw} swf --fill 36 0 0 --n-plotfiles 8)

# The stores drain (inputs_drain): no rain, an impervious surface; the
# layer, the lower store, the water returned and the water lost deep follow
# the exact solution, on 3 ranks.
flume_add_regtest(soil_water_drain NPROCS 3
    INPUTS ${sw_dir}/inputs_drain
    CHECK ${check_sw} swd --drain 100 50 36 0.5 0.25 --n-plotfiles 6)
# a = b (P / C = 1 / k = 1/h): the solution is a S0 t e^(-a t), which the
# step takes through the same formula (soil_column_step).
flume_add_regtest(soil_water_drain_equal_rates NPROCS 1
    INPUTS ${sw_dir}/inputs_drain
    ARGS flume.soil_water.percolation=100 flume.soil_water.return_time=1
         flume.soil_water.deep_fraction=0
    CHECK ${check_sw} swd --drain 100 50 100 1 0 --n-plotfiles 6)

# Rates that differ by 4e-8 of themselves (return time 0.99999996 h): the
# step takes the series of psi near 0 ((b - a) dt is at most 6.7e-10 on
# steps of at most 60 s), and the result is the exact solution to round-off.
flume_add_regtest(soil_water_drain_close_rates NPROCS 1
    INPUTS ${sw_dir}/inputs_drain
    ARGS flume.soil_water.percolation=100 flume.soil_water.return_time=0.99999996
         flume.soil_water.deep_fraction=0
    CHECK ${check_sw} swd --drain 100 50 100 0.99999996 0 --n-plotfiles 6)

# Every parameter from a file with two halves (zone_*.asc: capacity 100 and
# 40 mm, initial 50 and 40 mm, percolation 36 and 80 mm/h, return time 0.5
# and 2 h, deep fraction 0.25 and 0): each cell's stores follow the exact
# solution of its own values, so the files reach the right cells in the
# right units. In the east half P / C is above 1 / k (the other branch of
# soil_column_step). The returned water flows from one half to the other,
# so the depth is not checked. The deck sets no flume.max_dt: on the dry
# domain the first step is the one the returned water limits, as rain does
# (SoilReturn::max_depth_rate); without that bound the run stops for want
# of a step.
set(sw_zone flume.soil_water.capacity_file=${sw_dir}/zone_capacity.asc
            flume.soil_water.initial_file=${sw_dir}/zone_initial.asc
            flume.soil_water.percolation_file=${sw_dir}/zone_percolation.asc
            flume.soil_water.return_time_file=${sw_dir}/zone_return_time.asc
            flume.soil_water.deep_fraction_file=${sw_dir}/zone_deep_fraction.asc)
flume_add_regtest(soil_water_drain_files NPROCS 2
    INPUTS ${sw_dir}/inputs_drain_files
    ARGS ${sw_zone}
    OUTPUT "soil water \\(column\\): capacity from 40 to 100 \\([^)]*zone_capacity\\.asc\\) mm"
    CHECK ${check_sw} swd --drain-files ${sw_dir}/zone_capacity.asc ${sw_dir}/zone_initial.asc
          ${sw_dir}/zone_percolation.asc ${sw_dir}/zone_return_time.asc
          ${sw_dir}/zone_deep_fraction.asc --n-plotfiles 6)

# The lower store starts with water (flume.soil_water.lower_initial):
# 20 mm of its own beside what the layer hands it, against the exact
# solution; and the same with type = lateral, whose layers do not move on a
# flat bed.
flume_add_regtest(soil_water_drain_lower NPROCS 3
    INPUTS ${sw_dir}/inputs_drain
    ARGS flume.soil_water.lower_initial=20
    OUTPUT "deep fraction 0\\.25, lower store at the start 20 mm"
    CHECK ${check_sw} swd --drain 100 50 36 0.5 0.25 --lower 20 --n-plotfiles 6)
flume_add_regtest(soil_water_drain_lower_lateral NPROCS 2
    INPUTS ${sw_dir}/inputs_drain
    ARGS flume.soil_water.lower_initial=20 flume.soil_water.type=lateral
         flume.soil_water.transmissivity=1
    OUTPUT "deep fraction 0\\.25, lower store at the start 20 mm"
    CHECK ${check_sw} swd --drain 100 50 36 0.5 0.25 --lower 20 --n-plotfiles 6)

# The lower store alone, in cells with no soil layer (capacity 0): 20 mm
# that drain as G0 e^(-b t). The deck sets no flume.max_dt, so on the dry
# domain the return of the lower store alone sets the first step.
flume_add_regtest(soil_water_drain_lower_alone NPROCS 2
    INPUTS ${sw_dir}/inputs_drain_files
    ARGS flume.soil_water.capacity=0 flume.soil_water.initial=0
         flume.soil_water.percolation=36 flume.soil_water.return_time=0.5
         flume.soil_water.deep_fraction=0.25 flume.soil_water.lower_initial=20
         amrex.fpe_trap_zero=1 amrex.fpe_trap_invalid=1
    CHECK ${check_sw} swd --drain 0 0 36 0.5 0.25 --lower 20 --n-plotfiles 6)

# The starting water of the lower store from a file too (10 and 30 mm). On
# 1 rank, so builds without MPI run it too.
flume_add_regtest(soil_water_drain_lower_file NPROCS 1
    INPUTS ${sw_dir}/inputs_drain_files
    ARGS ${sw_zone} flume.soil_water.lower_initial_file=${sw_dir}/zone_lower_initial.asc
    OUTPUT "lower store at the start from 10 to 30 \\([^)]*zone_lower_initial\\.asc\\) mm"
    CHECK ${check_sw} swd --drain-files ${sw_dir}/zone_capacity.asc ${sw_dir}/zone_initial.asc
          ${sw_dir}/zone_percolation.asc ${sw_dir}/zone_return_time.asc
          ${sw_dir}/zone_deep_fraction.asc --lower-file ${sw_dir}/zone_lower_initial.asc
          --n-plotfiles 6)

# Small steps on slow stores: a dt = 5e-8 and b dt = 1e-6 per step of 0.5 s,
# below the relative rounding of a single-precision S. Each store keeps its
# rounding (soil_carry, lower_carry), so in every cell the stores, the water
# returned and the water lost deep add up to S0 to 0.05 eps of the scale
# per step: without the carries S does not move in single precision while
# the outflow is paid out, several times that bound.
flume_add_regtest(soil_water_drain_small_steps NPROCS 2
    INPUTS ${sw_dir}/inputs_drain
    ARGS flume.soil_water.percolation=0.036 flume.soil_water.return_time=139
         flume.max_dt=0.5 flume.stop_time=600 flume.plot_int=400
    CHECK ${check_sw} swd --ledger 50 --tol-eps 0.05 --n-plotfiles 4)

# The same for the water that infiltrates: 0.036 mm/h of rain, all taken,
# adds 5e-12 m per step of 0.5 s to a layer that holds 50 mm, below the
# rounding of a single-precision S. With the carry of the layer each cell's
# ledger closes; without it S does not move while the infiltrated depth
# grows. In double precision S has no carry (every sum is formed in double)
# and each step rounds it by up to half its last digit, so the bound there
# is one rounding per step.
set(sw_fill_tol 1)
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(sw_fill_tol 0.05)
endif()
flume_add_regtest(soil_water_fill_small_steps NPROCS 2
    INPUTS ${sw_dir}/inputs_fill
    ARGS flume.rain.rate=0.036 flume.soil_water.capacity=100 flume.soil_water.initial=50
         flume.max_dt=0.5 flume.stop_time=600 flume.plot_int=400
    CHECK ${check_sw} swf --ledger 50 --capacity 100 --tol-eps ${sw_fill_tol} --n-plotfiles 4)

# A soil layer that never fills and does not percolate changes nothing:
# Tests/Infiltration/inputs_rain_green_ampt with a capacity of 1e12 mm gives
# every value of every cell of infiltration_green_ampt_rain (4 ranks) on 2
# ranks, to the bit, and takes the same steps.
flume_add_regtest(soil_water_never_full NPROCS 2
    INPUTS ${sw_inf}/inputs_rain_green_ampt
    ARGS flume.soil_water.type=column flume.soil_water.capacity=1e12
         flume.soil_water.initial=0 flume.soil_water.percolation=0
         flume.soil_water.return_time=1 flume.soil_water.deep_fraction=0
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py rga
          ${FLUME_TEST_RUN_DIR}/infiltration_green_ampt_rain --cells ${sw_fields})
if(TEST soil_water_never_full AND TEST infiltration_green_ampt_rain)
    # The reference run is the fixture (also set, to the same name, where
    # Tests/SoilMoisture is registered).
    set_tests_properties(infiltration_green_ampt_rain PROPERTIES
                         FIXTURES_SETUP infiltration_green_ampt_rain)
    set_tests_properties(soil_water_never_full PROPERTIES
                         FIXTURES_REQUIRED infiltration_green_ampt_rain)
endif()

# Every store at work (Tests/Infiltration/inputs_balance: a sloped, walled
# domain, second order, a burst of rain, a conductivity map and buildings):
# a layer of 8 mm, 2 mm at the start, percolating at 20 mm/h, a lower store
# of 3 min, a fifth lost deep. The water of the surface balances with the
# soil_return column (run_case.py), and in every cell the water infiltrated
# is what the stores gained and lost; the building cells hold nothing.
set(sw_bal_plain flume.rain.file=${CMAKE_CURRENT_SOURCE_DIR}/Rain/hyetograph_steps.txt
                flume.infiltration.green_ampt.conductivity_file=${sw_inf}/conductivity_columns.asc
                flume.buildings.file=${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc flume.plot_file=swb)
set(sw_bal_args flume.rain.file=${CMAKE_CURRENT_SOURCE_DIR}/Rain/hyetograph_steps.txt
                flume.infiltration.green_ampt.conductivity_file=${sw_inf}/conductivity_columns.asc
                flume.buildings.file=${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc
                flume.plot_file=swb flume.soil_water.type=column flume.soil_water.capacity=8
                flume.soil_water.initial=2 flume.soil_water.percolation=20
                flume.soil_water.return_time=0.05 flume.soil_water.deep_fraction=0.2)
flume_add_regtest(soil_water_balance NPROCS 3
    INPUTS ${sw_inf}/inputs_balance
    ARGS ${sw_bal_args} flume.check_int=3000
    OUTPUT "256 building cell\\(s\\) hold none"
    CHECK ${check_sw} swb --ledger 2 --capacity 8 --buildings ${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc
          --n-plotfiles 5)
# The same on 2 ranks in boxes of 8 cells, tiles of 4: every value of every
# cell is that of the run on 9 boxes.
# The key at 0, given, is the default: an empty store.
flume_add_regtest(soil_water_balance_boxes NPROCS 2
    INPUTS ${sw_inf}/inputs_balance
    ARGS ${sw_bal_args} flume.max_grid_size=8 fabarray.mfiter_tile_size=4\ 4\ 1024
         flume.soil_water.lower_initial=0
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py swb
          ${FLUME_TEST_RUN_DIR}/soil_water_balance --cells)
if(TEST soil_water_balance)
    set_tests_properties(soil_water_balance PROPERTIES FIXTURES_SETUP soil_water_balance)
    if(TEST soil_water_balance_boxes)
        set_tests_properties(soil_water_balance_boxes PROPERTIES
                             FIXTURES_REQUIRED soil_water_balance)
    endif()
endif()

# The same with 3 mm in the lower store at the start: the balance and the
# ledger close with it, and the building cells hold none of it.
flume_add_regtest(soil_water_balance_lower NPROCS 3
    INPUTS ${sw_inf}/inputs_balance
    ARGS ${sw_bal_args} flume.soil_water.lower_initial=3 flume.check_int=3000
    CHECK ${check_sw} swb --ledger 2 --lower 3 --capacity 8
          --buildings ${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc --n-plotfiles 5)
if(TEST soil_water_balance_lower)
    set_tests_properties(soil_water_balance_lower PROPERTIES
                         FIXTURES_SETUP soil_water_balance_lower)
endif()
# A restart takes the store from the checkpoint, not from the key: with
# another lower_initial the run is that without a restart, to the bit.
flume_add_restart_test(soil_water_restart_lower REFERENCE soil_water_balance_lower
    INPUTS ${sw_inf}/inputs_balance
    FIRST_NPROCS 3 RESTART_NPROCS 3
    FIRST_ARGS ${sw_bal_args} flume.soil_water.lower_initial=3 flume.check_int=3000
               flume.max_step=3000
    RESTART_ARGS ${sw_bal_args} flume.soil_water.lower_initial=7 flume.check_int=3000
                 flume.restart=chk03000
    CHECK_ARGS --prefix swb --gauges 0)

# Restarts from step 3000, while water still runs: on the same ranks (the
# plotfiles and the balance to the bit) and on others (the plotfiles to the
# bit, the balance to round-off).
flume_add_restart_test(soil_water_restart_np3_np3 REFERENCE soil_water_balance
    INPUTS ${sw_inf}/inputs_balance
    FIRST_NPROCS 3 RESTART_NPROCS 3
    FIRST_ARGS ${sw_bal_args} flume.check_int=3000 flume.max_step=3500
    RESTART_ARGS ${sw_bal_args} flume.check_int=3000 flume.restart=chk03000
    CHECK_ARGS --prefix swb --gauges 0 --rewound --cut-line)
flume_add_restart_test(soil_water_restart_np2_np4 REFERENCE soil_water_balance
    INPUTS ${sw_inf}/inputs_balance
    FIRST_NPROCS 2 RESTART_NPROCS 4
    FIRST_ARGS ${sw_bal_args} flume.check_int=3000 flume.max_step=3000
    RESTART_ARGS ${sw_bal_args} flume.check_int=3000 flume.restart=chk03000
    CHECK_ARGS --prefix swb --gauges 0 --balance-rtol 1e-13)
# A restart with other soil parameters stops.
rs_abort(abort_soil_water_restart_parameters soil_water_balance
    EXPECT "its soil-water parameters \\(flume\\.soil_water\\.capacity, percolation, return_time, deep_fraction and valley_width\\) differ from those of the inputs"
    ARGS ${sw_inf}/inputs_balance ${sw_bal_args} flume.soil_water.percolation=21
         flume.restart=${FLUME_TEST_RUN_DIR}/soil_water_balance/chk03000)

# --- Inputs that stop the run -------------------------------------------------
set(sw flume.infiltration.type=green_ampt flume.infiltration.green_ampt.conductivity=10
       flume.infiltration.green_ampt.suction=100 flume.infiltration.green_ampt.deficit=0.3
       flume.soil_water.type=column flume.soil_water.capacity=30 flume.soil_water.initial=5
       flume.soil_water.percolation=10 flume.soil_water.return_time=2
       flume.soil_water.deep_fraction=0.1)
set(swk "flume\\.soil_water")
flume_add_abort_test(abort_soil_water_type_unknown
    EXPECT "${swk}\\.type must be none, column or lateral; it is sideways"
    ARGS ${rok} ${sw} flume.soil_water.type=sideways)
foreach(case
        "capacity|-5|>= 0 \\(mm\\)"
        "initial|-1|>= 0 \\(mm\\)"
        "lower_initial|-1|>= 0 \\(mm\\)"
        "percolation|-1|>= 0 \\(mm/h\\)"
        "return_time|0|> 0 \\(h\\)"
        "deep_fraction|-0.1|>= 0 and <= 1"
        "deep_fraction|1.5|>= 0 and <= 1")
    string(REPLACE "|" ";" c "${case}")
    list(GET c 0 name)
    list(GET c 1 value)
    list(GET c 2 range)
    flume_add_abort_test(abort_soil_water_${name}_${value}
        EXPECT "${swk}\\.${name} must be ${range}; it is ${value}"
        ARGS ${rok} ${sw} flume.soil_water.${name}=${value})
endforeach()
foreach(name capacity initial percolation return_time deep_fraction)
    set(deck ${sw})
    list(FILTER deck EXCLUDE REGEX "soil_water\\.${name}=")
    flume_add_abort_test(abort_soil_water_${name}_missing
        EXPECT "${swk}\\.type = column needs ${swk}\\.${name} or ${swk}\\.${name}_file"
        ARGS ${rok} ${deck})
endforeach()
flume_add_abort_test(abort_soil_water_return_time_inf
    EXPECT "${swk}\\.return_time must be finite"
    ARGS ${rok} ${sw} flume.soil_water.return_time=inf)
flume_add_abort_test(abort_soil_water_lower_initial_inf
    EXPECT "${swk}\\.lower_initial must be finite"
    ARGS ${rok} ${sw} flume.soil_water.lower_initial=inf)
flume_add_abort_test(abort_soil_water_lower_initial_value_and_file
    EXPECT "${swk}\\.lower_initial_file cannot be used with ${swk}\\.lower_initial"
    ARGS ${rok} ${sw} flume.soil_water.lower_initial=1
         flume.soil_water.lower_initial_file=${sw_dir}/zone_lower_initial.asc)
flume_add_abort_test(abort_soil_water_lower_initial_without_type
    EXPECT "${swk}\\.lower_initial is read only with ${swk}\\.type = column or lateral"
    ARGS ${rok} flume.soil_water.lower_initial=1)
flume_add_abort_test(abort_soil_water_value_and_file
    EXPECT "${swk}\\.capacity_file cannot be used with ${swk}\\.capacity"
    ARGS ${rok} ${sw} flume.soil_water.capacity_file=${sw_inf}/conductivity_columns.asc)
flume_add_abort_test(abort_soil_water_without_type
    EXPECT "${swk}\\.percolation is read only with ${swk}\\.type = column"
    ARGS ${rok} flume.soil_water.percolation=10)
flume_add_abort_test(abort_soil_water_without_green_ampt
    EXPECT "${swk}\\.type = column needs flume\\.infiltration\\.type = green_ampt or sma"
    ARGS ${rok} flume.infiltration.type=curve_number flume.infiltration.cn.number=75
         flume.rain.type=constant flume.rain.rate=10 flume.soil_water.type=column
         flume.soil_water.capacity=30 flume.soil_water.initial=5
         flume.soil_water.percolation=10 flume.soil_water.return_time=2
         flume.soil_water.deep_fraction=0.1)
flume_add_abort_test(abort_soil_water_initial_above_capacity
    EXPECT "${swk}\\.initial: 64 cell\\(s\\) start with more water than ${swk}\\.capacity"
    ARGS ${rok} ${sw} flume.soil_water.initial=31)
# A key or a file without the type.
flume_add_abort_test(abort_soil_water_file_without_type
    EXPECT "${swk}\\.capacity_file is read only with ${swk}\\.type = column"
    ARGS ${rok} flume.soil_water.capacity_file=${sw_dir}/zone_capacity.asc)
# A file that starts some cells above their capacity: the east half of
# zone_capacity.asc holds 40 mm.
flume_add_abort_test(abort_soil_water_initial_above_capacity_file
    EXPECT "${swk}\\.initial: 32 cell\\(s\\) start with more water than ${swk}\\.capacity"
    ARGS ${sw_dir}/inputs_drain_files flume.soil_water.capacity_file=${sw_dir}/zone_capacity.asc
         flume.soil_water.initial=60 flume.soil_water.percolation=36
         flume.soil_water.return_time=0.5 flume.soil_water.deep_fraction=0.25)
# A rate P / C or 1 / k above 1e30 1/s stops with the message, also with the
# trap on overflow: the check forms no rate that overflows.
flume_add_abort_test(abort_soil_water_percolation_rate_too_large
    EXPECT "${swk}\\.percolation / capacity or 1 / return_time: 64 cell\\(s\\) give a rate above 1e30 1/s"
    ARGS ${rok} ${sw} flume.soil_water.capacity=1e-30 flume.soil_water.initial=0
         flume.soil_water.percolation=1e20 amrex.fpe_trap_overflow=1 amrex.fpe_trap_zero=1)
flume_add_abort_test(abort_soil_water_return_rate_too_large
    EXPECT "${swk}\\.percolation / capacity or 1 / return_time: 64 cell\\(s\\) give a rate above 1e30 1/s"
    ARGS ${rok} ${sw} flume.soil_water.return_time=1e-36 amrex.fpe_trap_overflow=1
         amrex.fpe_trap_zero=1)
# A checkpoint with soil water and inputs without it, and the reverse.
rs_abort(abort_soil_water_restart_without soil_water_balance
    EXPECT "its sources \\(rain green_ampt_infiltration soil_water manning_friction\\) differ from those of the inputs \\(rain green_ampt_infiltration manning_friction\\)"
    ARGS ${sw_inf}/inputs_balance ${sw_bal_plain}
         flume.restart=${FLUME_TEST_RUN_DIR}/soil_water_balance/chk03000)
# (soil_water_checkpoint_without writes the checkpoint with no soil water:
# 20 steps of the same deck.)
flume_add_regtest(soil_water_checkpoint_without NPROCS 1
    INPUTS ${sw_inf}/inputs_balance
    ARGS ${sw_bal_plain} flume.max_step=20 flume.check_int=20
    CHECK ${CMAKE_COMMAND} -E md5sum chk00020/Header)
if(TEST soil_water_checkpoint_without)
    set_tests_properties(soil_water_checkpoint_without PROPERTIES
                         FIXTURES_SETUP soil_water_checkpoint_without)
endif()
rs_abort(abort_soil_water_restart_added soil_water_checkpoint_without
    EXPECT "its sources \\(rain green_ampt_infiltration manning_friction\\) differ from those of the inputs \\(rain green_ampt_infiltration soil_water manning_friction\\)"
    ARGS ${sw_inf}/inputs_balance ${sw_bal_args}
         flume.restart=${FLUME_TEST_RUN_DIR}/soil_water_checkpoint_without/chk00020)

# A file cell out of range names the key and the file (Tests/Raster/bad
# holds grids with a negative value).
# negative.asc: one quadrant of 4 x 4 cells at -0.5, the rest 0.
foreach(name capacity initial lower_initial percolation return_time deep_fraction)
    set(deck ${sw})
    list(FILTER deck EXCLUDE REGEX "soil_water\\.${name}=")
    if(name STREQUAL "capacity")
        set(range ">= 0 \\(mm\\)")
    elseif(name MATCHES "initial$")
        set(range ">= 0 \\(mm\\)")
    elseif(name STREQUAL "percolation")
        set(range ">= 0 \\(mm/h\\)")
    elseif(name STREQUAL "return_time")
        # 0 is out of range too: every cell of negative.asc.
        set(range "> 0 \\(h\\)")
    else()
        set(range ">= 0 and <= 1")
    endif()
    set(count 16)
    if(name STREQUAL "return_time")
        set(count 64)
    endif()
    flume_add_abort_test(abort_soil_water_${name}_file_negative
        EXPECT "${swk}\\.${name}_file \\([^)]*negative\\.asc\\): ${count} cell\\(s\\) of the domain take a value that is not ${range}"
        ARGS ${rok} ${deck} flume.soil_water.${name}_file=${bad}/negative.asc)
endforeach()
