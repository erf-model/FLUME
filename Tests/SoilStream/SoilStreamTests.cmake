# ---------------------------------------------------------------------------
# The lower soil stores that drain to the streams (flume.soil_water.stream_file,
# Tests/SoilStream/README.md). Included from Tests/CMakeLists.txt, which
# defines the functions and ${rok}, after Tests/SoilWater/SoilWaterTests.cmake
# (whose decks, grids and settings ${sw}, ${sw_zone}, ${sw_bal_args} it uses)
# and Tests/Restart/RestartTests.cmake (flume_add_restart_test, rs_abort).
#
# Tests/SoilStream/check_soil_stream.py computes the closed forms from the
# keys and the grids on its own (--drain, --first-step). Its --ledger adds up
# the solver's own fields over each slope.
# ---------------------------------------------------------------------------
set(ss_dir ${CMAKE_CURRENT_SOURCE_DIR}/SoilStream)
set(check_ss ${Python3_EXECUTABLE} ${ss_dir}/check_soil_stream.py)
set(ss_six ${sw_dir}/zone_capacity.asc ${sw_dir}/zone_initial.asc ${sw_dir}/zone_percolation.asc
           ${sw_dir}/zone_return_time.asc ${sw_dir}/zone_deep_fraction.asc
           ${sw_dir}/zone_lower_initial.asc)
set(ss_zone ${sw_zone} flume.soil_water.lower_initial_file=${sw_dir}/zone_lower_initial.asc
            flume.soil_water.stream_file=${ss_dir}/zone_slopes.asc)

# Three slopes (numbers 3, 7 and 40; one, two and one stream cells) over boxes
# and ranks, and cells of none, on stores of two sets of values: every store
# follows its closed form, and the stream cells get the water of their slope.
set(ss_drain_closed ${check_ss} swd --slopes ${ss_dir}/zone_slopes.asc --drain ${ss_six}
                    --n-plotfiles 4)
flume_add_regtest(soil_stream_drain NPROCS 3
    INPUTS ${sw_dir}/inputs_drain_files
    ARGS ${ss_zone} amrex.fpe_trap_zero=1 amrex.fpe_trap_invalid=1
    OUTPUT "the lower stores of 41 cell\\(s\\), 3 slope\\(s\\), drain to 4 stream cell\\(s\\)"
    CHECK ${ss_drain_closed})
# The same on 1 rank in one box, tiles of 4: every value of every cell is
# that of the run on 4 boxes, to the bit. A build without MPI has no run on 3
# ranks to compare with, and there this one is held to the closed forms.
if(FLUME_MPI)
    set(ss_boxes_check ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py swd
                       ${FLUME_TEST_RUN_DIR}/soil_stream_drain --cells)
else()
    set(ss_boxes_check ${ss_drain_closed})
endif()
flume_add_regtest(soil_stream_drain_boxes NPROCS 1
    INPUTS ${sw_dir}/inputs_drain_files
    ARGS ${ss_zone} flume.max_grid_size=8 fabarray.mfiter_tile_size=4\ 4\ 1024
    CHECK ${ss_boxes_check})
if(TEST soil_stream_drain)
    set_tests_properties(soil_stream_drain PROPERTIES FIXTURES_SETUP soil_stream_drain)
    if(TEST soil_stream_drain_boxes)
        set_tests_properties(soil_stream_drain_boxes PROPERTIES
                             FIXTURES_REQUIRED soil_stream_drain)
    endif()
endif()
# Two slopes, the larger inflow of a stream cell in the one with two of them:
# that inflow, not the return of any cell, limits the first step on the dry
# domain, with the water that could infiltrate during a step of up to 4 h.
flume_add_regtest(soil_stream_first_step NPROCS 2
    INPUTS ${sw_dir}/inputs_drain_files
    ARGS ${sw_zone} flume.soil_water.lower_initial_file=${sw_dir}/zone_lower_initial.asc
         flume.soil_water.stream_file=${ss_dir}/two_slopes.asc flume.max_step=1
         flume.plot_int=1 flume.cfl=0.45 flume.dry_depth=1e-6 flume.gravity=9.81
    CHECK ${check_ss} swd --slopes ${ss_dir}/two_slopes.asc --first-step ${ss_six}
          --cfl 0.45 --dry-depth 1e-6 --span 14400 --governs 2)
# A run of 10 min: that water has no time to pass both stores, and the bound is
# the one that grows with the step.
flume_add_regtest(soil_stream_first_step_short NPROCS 2
    INPUTS ${sw_dir}/inputs_drain_files
    ARGS ${sw_zone} flume.soil_water.lower_initial_file=${sw_dir}/zone_lower_initial.asc
         flume.soil_water.stream_file=${ss_dir}/two_slopes.asc flume.max_step=1 flume.stop_time=600
         flume.plot_int=1 flume.cfl=0.45 flume.dry_depth=1e-6 flume.gravity=9.81
    CHECK ${check_ss} swd --slopes ${ss_dir}/two_slopes.asc --first-step ${ss_six}
          --cfl 0.45 --dry-depth 1e-6 --span 600 --governs 2)

# Every store at work (Tests/Infiltration/inputs_balance with a burst of rain,
# a conductivity map and buildings): two slopes that drain to the cells along
# x = 0 and a corner of none. The water balance closes (run_case.py), and over
# each slope the water infiltrated is what the stores gained and lost.
set(ss_bal ${sw_bal_args} flume.soil_water.stream_file=${ss_dir}/streets_slopes.asc)
set(ss_ledger --slopes ${ss_dir}/streets_slopes.asc --ledger 2
              --buildings ${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc --n-plotfiles 5)
flume_add_regtest(soil_stream_balance NPROCS 3
    INPUTS ${sw_inf}/inputs_balance
    ARGS ${ss_bal} flume.check_int=3000
    CHECK ${check_ss} swb ${ss_ledger})
flume_add_regtest(soil_stream_balance_boxes NPROCS 2
    INPUTS ${sw_inf}/inputs_balance
    ARGS ${ss_bal} flume.max_grid_size=8 fabarray.mfiter_tile_size=4\ 4\ 1024
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py swb
          ${FLUME_TEST_RUN_DIR}/soil_stream_balance --cells)
if(TEST soil_stream_balance)
    set_tests_properties(soil_stream_balance PROPERTIES FIXTURES_SETUP soil_stream_balance)
    if(TEST soil_stream_balance_boxes)
        set_tests_properties(soil_stream_balance_boxes PROPERTIES
                             FIXTURES_REQUIRED soil_stream_balance)
    endif()
endif()
# With lateral flow of the soil layers.
flume_add_regtest(soil_stream_lateral NPROCS 3
    INPUTS ${sw_inf}/inputs_balance
    ARGS ${ss_bal} flume.soil_water.type=lateral flume.soil_water.transmissivity=3
    CHECK ${check_ss} swb ${ss_ledger} --lateral)
# And with a strip of 2 m in the valley cells of a rough bed (the case of
# soil_lateral_valley_cells); each cell starts with the water of plotfile 0.
flume_add_regtest(soil_stream_valley NPROCS 3
    INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/SoilLateral/inputs_pulse
    ARGS ${sv_rough} flume.soil_water.stream_file=${ss_dir}/rough_slopes.asc
    OUTPUT "valley width 2 m: [1-9][0-9]* valley cell"
    CHECK ${check_ss} slp --slopes ${ss_dir}/rough_slopes.asc --ledger -1 --lateral
          --n-plotfiles 3)

# Restarts from step 3000: on the same ranks and on others.
flume_add_restart_test(soil_stream_restart_np3_np3 REFERENCE soil_stream_balance
    INPUTS ${sw_inf}/inputs_balance
    FIRST_NPROCS 3 RESTART_NPROCS 3
    FIRST_ARGS ${ss_bal} flume.check_int=3000 flume.max_step=3500
    RESTART_ARGS ${ss_bal} flume.check_int=3000 flume.restart=chk03000
    CHECK_ARGS --prefix swb --gauges 0 --rewound --cut-line)
flume_add_restart_test(soil_stream_restart_np2_np4 REFERENCE soil_stream_balance
    INPUTS ${sw_inf}/inputs_balance
    FIRST_NPROCS 2 RESTART_NPROCS 4
    FIRST_ARGS ${ss_bal} flume.check_int=3000 flume.max_step=3000
    RESTART_ARGS ${ss_bal} flume.check_int=3000 flume.restart=chk03000
    CHECK_ARGS --prefix swb --gauges 0 --balance-rtol 1e-13)
rs_abort(abort_soil_stream_restart_without soil_stream_balance
    EXPECT "it was written with flume\\.soil_water\\.stream_file, and the inputs have none"
    ARGS ${sw_inf}/inputs_balance ${sw_bal_args}
         flume.restart=${FLUME_TEST_RUN_DIR}/soil_stream_balance/chk03000)
rs_abort(abort_soil_stream_restart_with soil_water_balance
    EXPECT "it was written without flume\\.soil_water\\.stream_file, and the inputs have one"
    ARGS ${sw_inf}/inputs_balance ${ss_bal}
         flume.restart=${FLUME_TEST_RUN_DIR}/soil_water_balance/chk03000)
rs_abort(abort_soil_stream_restart_other soil_stream_balance
    EXPECT "its slopes and stream cells differ from those of flume\\.soil_water\\.stream_file"
    ARGS ${sw_inf}/inputs_balance ${sw_bal_args}
         flume.soil_water.stream_file=${ss_dir}/streets_slopes_other.asc
         flume.restart=${FLUME_TEST_RUN_DIR}/soil_stream_balance/chk03000)

# --- Inputs that stop the run -------------------------------------------------
set(ssk "flume\\.soil_water\\.stream_file")
# (No semicolon in a pattern: it would end it here.)
foreach(case
        "not_whole|1 value\\(s\\) in or beside the domain are not whole numbers"
        "too_large|1 value\\(s\\) in or beside the domain are not whole numbers from -16777216 to 16777216"
        "no_stream|1 slope\\(s\\) have no stream cell in the domain .* the first is 40, with no cell of -40")
    string(REPLACE "|" ";" c "${case}")
    list(GET c 0 name)
    list(GET c 1 what)
    flume_add_abort_test(abort_soil_stream_${name}
        EXPECT "${ssk} \\([^)]*bad_${name}\\.asc\\): ${what}"
        ARGS ${sw_dir}/inputs_drain_files ${sw_zone}
             flume.soil_water.stream_file=${ss_dir}/bad_${name}.asc)
endforeach()
flume_add_abort_test(abort_soil_stream_all_zero
    EXPECT "${ssk} \\([^)]*\\): every cell of the domain takes 0"
    ARGS ${sw_dir}/inputs_drain_files ${sw_zone}
         flume.soil_water.stream_file=${ss_dir}/zero_slopes.asc)
flume_add_abort_test(abort_soil_stream_building
    EXPECT "${ssk} \\([^)]*\\): 256 stream cell\\(s\\) are building cells"
    ARGS ${sw_inf}/inputs_balance ${sw_bal_args}
         flume.soil_water.stream_file=${ss_dir}/all_stream.asc)
flume_add_abort_test(abort_soil_stream_without_type
    EXPECT "${ssk} is read only with flume\\.soil_water\\.type = column or lateral"
    ARGS ${rok} flume.soil_water.stream_file=${ss_dir}/zone_slopes.asc)
