# ---------------------------------------------------------------------------
# Dry cells left out of the arithmetic of the step (flume.skip_dry_cells;
# Tests/DryCells/README.md). Included from Tests/CMakeLists.txt, which defines
# the functions, ${ok}, ${raster}, ${streets}, ${streets_check},
# ${check_raster}, ${check_bowl}, ${check_dam_break} and ${planar}.
#
# Each case runs twice on the same ranks and boxes: <name>_all with
# flume.skip_dry_cells = 0 and <name> with the default (1). The second run
# must give the plotfiles and the water balance log of the first, byte for
# byte (Tests/DryCells/check_same.py), and must hold dry and wet cells at the
# end.
# ---------------------------------------------------------------------------
set(dc_dir ${CMAKE_CURRENT_SOURCE_DIR}/DryCells)
set(check_dc ${Python3_EXECUTABLE} ${dc_dir}/check_same.py)
set(check_dc_balance ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_balance.py)

# dc_pair(<name> NPROCS <n> INPUTS <deck> PREFIX <plotfile prefix>
#         [ARGS <key=value>...] REFERENCE_CHECK <command of the run without the skip>
#         [SAME_ARGS <options of check_same.py>])
function(dc_pair name)
    cmake_parse_arguments(T "" "NPROCS;INPUTS;PREFIX" "ARGS;REFERENCE_CHECK;SAME_ARGS" ${ARGN})
    if(T_UNPARSED_ARGUMENTS)
        message(FATAL_ERROR "dc_pair(${name}): arguments not taken: ${T_UNPARSED_ARGUMENTS}")
    endif()
    flume_add_regtest(${name}_all NPROCS ${T_NPROCS}
        INPUTS ${T_INPUTS}
        ARGS ${T_ARGS} flume.skip_dry_cells=0
        CHECK ${T_REFERENCE_CHECK})
    flume_add_regtest(${name} NPROCS ${T_NPROCS}
        INPUTS ${T_INPUTS}
        ARGS ${T_ARGS}
        CHECK ${check_dc} ${T_PREFIX} ${FLUME_TEST_RUN_DIR}/${name}_all ${T_SAME_ARGS})
    # A build without MPI registers no test on more than one rank.
    if(TEST ${name}_all AND TEST ${name})
        set_tests_properties(${name}_all PROPERTIES FIXTURES_SETUP ${name})
        set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED ${name})
    endif()
endfunction()

# --- A dry town with a discharge, a level and an outflow side -----------------
# Tests/DryCells/inputs_town, 20 s, on 5 ranks and 9 boxes (2, 2, 2, 2 and 1
# box): 40 m3 enter through `north` (2 m3/s), the level of `east` floods
# the streets from the other side and `south` lets water out. At the end 458
# of the 1600 cells are dry at first order and 495 at second (the roofs and
# the streets the water has not reached).
set(dc_town ${streets} flume.bc.north.file=${CMAKE_CURRENT_SOURCE_DIR}/Inflow/hydrograph_half.txt)
foreach(o 1 2)
    dc_pair(dry_cells_town_order${o} NPROCS 5
        INPUTS ${dc_dir}/inputs_town PREFIX town
        ARGS ${dc_town} flume.order=${o}
        REFERENCE_CHECK ${check_dc_balance} --expect-final in_north=40
        SAME_ARGS --min-dry 400 --min-wet 400)
endforeach()
# One rank and one box, second order: the pair a build without MPI runs.
dc_pair(dry_cells_town_one_box NPROCS 1
    INPUTS ${dc_dir}/inputs_town PREFIX town
    ARGS ${dc_town} flume.order=2 flume.max_grid_size=40
    REFERENCE_CHECK ${check_dc_balance} --expect-final in_north=40
    SAME_ARGS --min-dry 400 --min-wet 400)

# --- The same town under rain, with a film below the dry depth ----------------
# Rain of 120 mm/h (1.0667 m3 in 20 s) and flume.dry_depth = 5 mm: the rain
# leaves 0.67 mm in 20 s, so the roofs and the far streets hold water that
# counts as dry (a film) to the end: 514 cells at first order, 551 at
# second. Such a cell takes rain but gives nothing to its faces.
foreach(o 1 2)
    dc_pair(dry_cells_film_order${o} NPROCS 5
        INPUTS ${dc_dir}/inputs_town PREFIX town
        ARGS ${dc_town} flume.order=${o} flume.rain.type=constant flume.rain.rate=120
             flume.dry_depth=0.005
        REFERENCE_CHECK ${check_dc_balance} --expect-final in_north=40 rain=1.0666666666666667
        SAME_ARGS --dry-depth 0.005 --min-dry 400 --min-wet 400 --min-film 400)
endforeach()

# --- A shoreline that moves over a dry bed ------------------------------------
# Tests/Bowl/inputs for half a period (bowl_planar_half), on 3 ranks and 16
# boxes (6, 5 and 5): cells dry out and get wet again in every step.
foreach(o 1 2)
    dc_pair(dry_cells_bowl_order${o} NPROCS 3
        INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/Bowl/inputs PREFIX bowl
        ARGS flume.stop_time=2.242850732733187 flume.order=${o}
        REFERENCE_CHECK ${check_bowl} ${planar} --periods 0.5 --l1-max 0.15 0.22
        SAME_ARGS --min-dry 3000 --min-wet 1500)
endforeach()

# --- A column that the outflow limit keeps at zero depth or above --------------
# The draining column (draining_column_cfl_1.0, draining_column_second_order)
# on 3 ranks: without the limit the column would lose more water than it
# holds, so its faces are scaled. A face with a factor of exactly 1 is left as
# it is; these pairs fail if a scaled face is left as it is too.
dc_pair(dry_cells_column_order1 NPROCS 3
    INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/DamBreak/inputs PREFIX dam
    ARGS flume.periodic=1\ 0 flume.prob_hi=100\ 1000 flume.init.dam_position=0.3
         flume.init.dam_surface_elevation=0 flume.cfl=1.0 flume.max_grid_size=64
    REFERENCE_CHECK ${check_dam_break} dam --time 5 --direction x --position 0.3
          --surface-lo 2 --surface-hi 0 --mass-only --min-change 1.9 --dry-depth 1e-6
    SAME_ARGS --min-dry 500 --min-wet 800)
dc_pair(dry_cells_column_order2 NPROCS 3
    INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/DamBreak/inputs PREFIX dam
    ARGS flume.order=2 flume.periodic=1\ 0 flume.prob_hi=100\ 1000
         flume.init.dam_position=0.3 flume.init.dam_surface_elevation=0 flume.cfl=0.5
         flume.max_grid_size=64
    REFERENCE_CHECK ${check_dam_break} dam --time 5 --direction x --position 0.3
          --surface-lo 2 --surface-hi 0 --mass-only --min-change 1.9 --dry-depth 1e-6
    SAME_ARGS --min-dry 600 --min-wet 800)

# --- A dam break into the streets ---------------------------------------------
# Tests/Raster/inputs_streets (raster_streets), on 2 ranks and 9 boxes (5 and
# 4): a front that runs between blocks whose roofs stay dry.
foreach(o 1 2)
    dc_pair(dry_cells_streets_order${o} NPROCS 2
        INPUTS ${raster}/inputs_streets PREFIX str
        ARGS ${streets} flume.order=${o}
        REFERENCE_CHECK ${check_raster} str ${streets_check}
        SAME_ARGS --min-dry 200 --min-wet 200)
endforeach()

# --- Inputs -------------------------------------------------------------------
flume_add_abort_test(abort_skip_dry_cells_two
    EXPECT "flume\\.skip_dry_cells must be >= 0 and <= 1. it is 2"
    ARGS ${ok} flume.skip_dry_cells=2)
flume_add_abort_test(abort_skip_dry_cells_negative
    EXPECT "flume\\.skip_dry_cells must be >= 0 and <= 1. it is -1"
    ARGS ${ok} flume.skip_dry_cells=-1)
flume_add_abort_test(abort_skip_dry_cells_two_values
    EXPECT "flume\\.skip_dry_cells needs exactly 1 value. it has 2"
    ARGS ${ok} "flume.skip_dry_cells=0 1")
