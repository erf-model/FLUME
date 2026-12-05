# ---------------------------------------------------------------------------
# Whole dry boxes left out of the stages of the step (flume.skip_dry_cells;
# Source/FLUME_DryBoxes.H, Tests/DryBoxes/README.md). Included from
# Tests/CMakeLists.txt after Tests/DryCells/DryCellsTests.cmake, whose
# ${dc_town} it uses, with ${check_dc_balance}.
#
# Each case runs twice on the same ranks and boxes (4 x 4 cells, or 16 x 2
# for the channel):
# <name>_all with flume.skip_dry_cells = 0 and <name> with the default (1).
# The second run must give the plotfiles and the water balance log of the
# first, byte for byte (Tests/DryBoxes/check_same.py), and must print how many
# boxes it left out: the count, summed over the stages, is pinned. It is the
# same on any rank count: dry_boxes_sheet_pool pins it on 3 ranks and
# dry_boxes_sheet_pool_np1 on 1. The first run must not print it.
# ---------------------------------------------------------------------------
set(db_dir ${CMAKE_CURRENT_SOURCE_DIR}/DryBoxes)
set(check_db ${Python3_EXECUTABLE} ${db_dir}/check_same.py)

# db_pair(<name> NPROCS <n> INPUTS <deck> PREFIX <plotfile prefix>
#         LEFT_OUT "<idle box-stages> of <boxes times stages>"
#         [ARGS <key=value>...] REFERENCE_CHECK <command of the run without the skip>)
function(db_pair name)
    cmake_parse_arguments(T "" "NPROCS;INPUTS;PREFIX;LEFT_OUT" "ARGS;REFERENCE_CHECK" ${ARGN})
    if(T_UNPARSED_ARGUMENTS)
        message(FATAL_ERROR "db_pair(${name}): arguments not taken: ${T_UNPARSED_ARGUMENTS}")
    endif()
    flume_add_regtest(${name}_all NPROCS ${T_NPROCS}
        INPUTS ${T_INPUTS}
        ARGS ${T_ARGS} flume.skip_dry_cells=0
        NO_OUTPUT "dry boxes left out"
        CHECK ${T_REFERENCE_CHECK})
    flume_add_regtest(${name} NPROCS ${T_NPROCS}
        INPUTS ${T_INPUTS}
        ARGS ${T_ARGS}
        OUTPUT "FLUME: dry boxes left out of the stages: ${T_LEFT_OUT} "
        CHECK ${check_db} ${T_PREFIX} ${FLUME_TEST_RUN_DIR}/${name}_all)
    # A build without MPI registers no test on more than one rank.
    # ${name} compares with ${name}_all; a test that compares with ${name}
    # (a restart, REFERENCE ${name}) requires the fixture ${name}, so ${name}
    # itself sets it up, and ${name}_all comes first through ${name}_all.
    if(TEST ${name}_all AND TEST ${name})
        set_tests_properties(${name}_all PROPERTIES FIXTURES_SETUP ${name}_all)
        set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED ${name}_all
                                                FIXTURES_SETUP ${name})
    endif()
endfunction()

# --- A film below the dry depth that starts moving ----------------------------
# Tests/DryBoxes/inputs_moving_film on 3 ranks: the film boxes hold no water
# but a discharge in the first stage, so they are computed, and are left out
# from the second on until the wave of the pool reaches them. Walls on every
# side: the 3.968 m3 stay.
foreach(o 1 2)
    if(o EQUAL 1)
        set(left_out "102 of 192")
    else()
        set(left_out "220 of 384")
    endif()
    db_pair(dry_boxes_film_order${o} NPROCS 3
        INPUTS ${db_dir}/inputs_moving_film PREFIX film LEFT_OUT ${left_out}
        ARGS flume.order=${o}
        REFERENCE_CHECK ${check_dc_balance} --expect-final stored=3.968)
endforeach()

# The same deck with a dry bed (surface 0) under (-0.1, -0.02) m/s: the
# initial discharge hu = h*u of a dry cell is -0, which the update of a dry
# cell writes as +0, so a -0 must keep its box for one stage. Only the sign bit
# of the zeros in the plotfiles shows it; the water balance is the same.
db_pair(dry_boxes_film_signed_zero NPROCS 3
    INPUTS ${db_dir}/inputs_moving_film PREFIX film LEFT_OUT "110 of 192"
    ARGS flume.order=1 flume.init.surface_elevation=0.0 "flume.init.velocity=-0.1 -0.02"
    REFERENCE_CHECK ${check_dc_balance} --expect-final stored=3.2)

# --- A sheet that drains and dries between two open sides ---------------------
# Tests/DryBoxes/inputs_draining_sheet on 3 ranks, with the ghost cells and new
# data filled with signalling NaN: the boxes at the dry east end are left out
# from the first stage, so their fluxes, which the water balance reads on the
# open side, must be written as zero then. The whole domain is dry from about
# 1.7 s, when no fluxes are computed.
db_pair(dry_boxes_sheet NPROCS 3
    INPUTS ${db_dir}/inputs_draining_sheet PREFIX sheet LEFT_OUT "58 of 272"
    ARGS amrex.init_snan=1
    REFERENCE_CHECK ${check_dc_balance} --expect-columns stored evaporated out_west out_east)
# The same with a pool 0.05 m deep beyond x = 24 m, which keeps the domain wet:
# the boxes at the west end stop after a stage with water leaving them, so
# their fluxes must be written as zero again.
db_pair(dry_boxes_sheet_pool NPROCS 3
    INPUTS ${db_dir}/inputs_draining_sheet PREFIX sheet LEFT_OUT "104 of 480"
    ARGS amrex.init_snan=1 flume.init.dam_surface_elevation=0.05
    REFERENCE_CHECK ${check_dc_balance} --expect-columns stored evaporated out_west out_east)
db_pair(dry_boxes_sheet_pool_np1 NPROCS 1
    INPUTS ${db_dir}/inputs_draining_sheet PREFIX sheet LEFT_OUT "104 of 480"
    ARGS amrex.init_snan=1 flume.init.dam_surface_elevation=0.05
    REFERENCE_CHECK ${check_dc_balance} --expect-columns stored evaporated out_west out_east)
# A restart at step 20 (2 s), when the boxes at the west end are left out:
# the restarted run counts every box as computed before its first stage, so
# it writes their fluxes as zero again, over the signalling NaN of the new
# fluxes. Every plotfile and the log must be those of dry_boxes_sheet_pool.
flume_add_restart_test(dry_boxes_sheet_pool_restart REFERENCE dry_boxes_sheet_pool
    INPUTS ${db_dir}/inputs_draining_sheet
    FIRST_NPROCS 3 RESTART_NPROCS 3
    FIRST_ARGS amrex.init_snan=1 flume.init.dam_surface_elevation=0.05
               flume.check_int=1000 flume.max_step=20
    RESTART_ARGS amrex.init_snan=1 flume.init.dam_surface_elevation=0.05
                 flume.check_int=1000 flume.restart=chk00020
    CHECK_ARGS --gauges 0 --prefix sheet)

# --- The dry town of Tests/DryCells in boxes of 4 x 4 --------------------------
# Tests/DryCells/inputs_town, 100 boxes: the discharge segment `north` writes
# the fluxes of its faces into dry cells, so its boxes are always computed.
db_pair(dry_boxes_town_order1 NPROCS 5
    INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/DryCells/inputs_town PREFIX town LEFT_OUT "5916 of 16400"
    ARGS ${dc_town} flume.order=1 flume.max_grid_size=4
    REFERENCE_CHECK ${check_dc_balance} --expect-final in_north=40)
db_pair(dry_boxes_town_order2 NPROCS 3
    INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/DryCells/inputs_town PREFIX town LEFT_OUT "12998 of 33000"
    ARGS ${dc_town} flume.order=2 flume.max_grid_size=4
    REFERENCE_CHECK ${check_dc_balance} --expect-final in_north=40)

# --- A dry channel fed from its low end ---------------------------------------
# Tests/RatingCurve/inputs_channel_dry on 3 ranks in boxes of 16: a discharge
# segment on the side x = 0 and a normal_depth segment on the side x = 200 m,
# at second order, to 300 s. The boxes on both sides are always computed.
db_pair(dry_boxes_channel NPROCS 3
    INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/RatingCurve/inputs_channel_dry PREFIX chan LEFT_OUT "15015 of 117936"
    ARGS flume.bc.in.file=${CMAKE_CURRENT_SOURCE_DIR}/RatingCurve/inflow_2.txt
         flume.max_grid_size=16 flume.stop_time=300 flume.plot_int=500 flume.log_int=50
    REFERENCE_CHECK ${check_dc_balance} --expect-columns stored in_in out_out)

# --- A bridge in a dry basin ----------------------------------------------------
# Tests/Bridges/inputs_basins on 3 ranks (8 boxes of 4 x 4), flat bed: water
# 0.5 m deep beyond x = 12 m runs under the bridge on the grid line x = 8 m
# (low chord 0.2 m, so the law is blended in) into the dry basin. The boxes
# beside the bridge are always computed: without that the results here are
# the same, but 50 boxes are left out instead of 42. Walls: the 16 m3 stay.
db_pair(dry_boxes_bridge NPROCS 3
    INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/Bridges/inputs_basins PREFIX basins LEFT_OUT "42 of 2416"
    ARGS flume.bed.elevation=0.0 flume.init.dam_position=12 flume.init.surface_elevation=0.0
         flume.init.dam_surface_elevation=0.5 flume.stop_time=20 flume.plot_int=20
         flume.bridges.names=b "flume.bridges.b.start=8 0" "flume.bridges.b.end=8 8"
         flume.bridges.b.low_chord=0.2 flume.bridges.b.high_chord=1
         flume.bridges.b.opening_coefficient=0.4 flume.bridges.b.deck_coefficient=1
    REFERENCE_CHECK ${check_dc_balance} --expect-final stored=16)
