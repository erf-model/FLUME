# ---------------------------------------------------------------------------
# Critical levels at gauges (flume.gauges.<name>.critical_elevation,
# Tests/AssetLevels/README.md). Included from Tests/CMakeLists.txt, which
# defines the functions and ${ok}, after Tests/Restart/RestartTests.cmake,
# whose function it uses.
#
# inputs_basin: a still, level basin whose surface rises and falls at known
# constant rates (rain and evaporation), so every time it crosses a level
# has a closed form. check_asset_levels.py computes it from the inputs alone.
# ---------------------------------------------------------------------------
set(al_dir ${CMAKE_CURRENT_SOURCE_DIR}/AssetLevels)
set(al_rain ${al_dir}/hyetograph_two_bursts.txt)
set(al_deck ${al_dir}/inputs_basin)
set(check_al ${Python3_EXECUTABLE} ${al_dir}/check_asset_levels.py
    --h0 0.1 --rain ${al_rain} --evaporation 14.4 --stop 12000
    --level mid=0.11 --level bed=0 --level high=0.2)

# The basin on 3 ranks (4 boxes, two on one rank): mid goes above 0.11 m at
# 1666.67 s and 10666.67 s and back below at 6500 s and 11000 s, 5166.67 s
# in all; bed is above from the start; high is never reached. The times
# within 1e-9 s, the counts exactly, the highest surface that of the gauge
# file. Checkpoints at steps 1000 (mid above its level) and 4000 (below,
# before the second burst).
flume_add_regtest(asset_levels_basin NPROCS 3
    INPUTS ${al_deck}
    ARGS flume.rain.file=${al_rain} flume.check_int=1000
    OUTPUT "FLUME: gauge mid watches the critical elevation 0\\.1[01][0-9]* m \\(bed 0 m\\)"
    CHECK ${check_al})
if(TEST asset_levels_basin)
    set_tests_properties(asset_levels_basin PROPERTIES FIXTURES_SETUP asset_levels_basin)
endif()
# The same on 1 rank in one box: the same file to the last digit.
flume_add_regtest(asset_levels_basin_np1_one_box NPROCS 1
    INPUTS ${al_deck}
    ARGS flume.rain.file=${al_rain} flume.max_grid_size=8
    CHECK ${check_al})

# A dry film (thinner than flume.dry_depth) under one level and over the
# other: neither gauge is ever above.
flume_add_regtest(asset_levels_dry_film NPROCS 2
    INPUTS ${al_dir}/inputs_film
    CHECK ${Python3_EXECUTABLE} ${al_dir}/check_asset_levels.py --never f g)

# Restart: from step 1000, while mid is above its level, and from step 4000,
# below it; on another rank count and boxes. asset_levels.txt, the gauge
# files and every plotfile are those of the run without a break, to the bit.
flume_add_restart_test(asset_levels_restart_above
    REFERENCE asset_levels_basin INPUTS ${al_deck}
    FIRST_NPROCS 3 RESTART_NPROCS 2
    FIRST_ARGS flume.rain.file=${al_rain} flume.check_int=1000 flume.max_step=1500
    RESTART_ARGS flume.rain.file=${al_rain} flume.restart=chk01000 flume.max_grid_size=8
    CHECK_ARGS --gauges 3 --rewound --balance-rtol 1e-14)
flume_add_restart_test(asset_levels_restart_below
    REFERENCE asset_levels_basin INPUTS ${al_deck}
    FIRST_NPROCS 3 RESTART_NPROCS 3
    FIRST_ARGS flume.rain.file=${al_rain} flume.check_int=4000 flume.max_step=4100
    RESTART_ARGS flume.rain.file=${al_rain} flume.restart=chk04000
    CHECK_ARGS --gauges 3 --rewound)

# A checkpoint written with a gauge but no level, for the abort test below.
flume_add_regtest(asset_levels_no_level_checkpoint NPROCS 1
    INPUTS ${al_dir}/inputs_no_level
    NO_OUTPUT "watches the critical elevation"
    CHECK ${check_rs} --expect chk00010)
if(TEST asset_levels_no_level_checkpoint)
    set_tests_properties(asset_levels_no_level_checkpoint PROPERTIES
                         FIXTURES_SETUP asset_levels_no_level_checkpoint)
endif()

# The same small run with a level: a checkpoint with asset levels, which a
# restart without them must not continue.
flume_add_regtest(asset_levels_level_checkpoint NPROCS 1
    INPUTS ${al_dir}/inputs_no_level
    ARGS flume.gauges.g.critical_elevation=0.05
    CHECK ${check_rs} --expect chk00010)
if(TEST asset_levels_level_checkpoint)
    set_tests_properties(asset_levels_level_checkpoint PROPERTIES
                         FIXTURES_SETUP asset_levels_level_checkpoint)
endif()

# --- Inputs that abort ---------------------------------------------------------
set(al_gauge flume.log_int=1 flume.gauges.names=g flume.gauges.g.location=4\ 4)
flume_add_abort_test(abort_asset_level_inf
    EXPECT "flume\\.gauges\\.g\\.critical_elevation must be finite"
    ARGS ${ok} ${al_gauge} flume.gauges.g.critical_elevation=inf)
flume_add_abort_test(abort_asset_level_two_values
    EXPECT "flume\\.gauges\\.g\\.critical_elevation needs exactly 1 value; it has 2"
    ARGS ${ok} ${al_gauge} flume.gauges.g.critical_elevation=1\ 2)
# The bed of the gauge's cell (4, 4) on a plane z = 0.5 + 0.1 x is 0.95 m.
# The digits are left open: single precision prints fewer.
flume_add_abort_test(abort_asset_level_below_bed
    EXPECT "flume\\.gauges\\.g\\.critical_elevation must not be below the bed of the gauge's cell \\(4, 4\\), 0\\.9[45][0-9]* m; it is 0\\.94[89][0-9]*"
    ARGS ${ok} ${al_gauge} flume.bed.elevation=0.5 flume.bed.slope=0.1\ 0
         flume.gauges.g.critical_elevation=0.949)
# Restart with another level, or from a checkpoint without levels.
if(TEST asset_levels_basin)
    flume_add_abort_test(abort_asset_level_restart_other_level
        EXPECT "flume\\.restart: .*chk01000: its asset levels \\(mid:3:3:0\\.1[01][0-9]* bed:0:7:0 high:7:0:0\\.[12][0-9]*\\) differ from those of the inputs \\(mid:3:3:0\\.1[12][0-9]* bed:0:7:0 high:7:0:0\\.[12][0-9]*\\)"
        ARGS ${al_deck} flume.rain.file=${al_rain} flume.gauges.mid.critical_elevation=0.12
             flume.restart=${FLUME_TEST_RUN_DIR}/asset_levels_basin/chk01000)
    set_tests_properties(abort_asset_level_restart_other_level PROPERTIES
                         FIXTURES_REQUIRED asset_levels_basin)
endif()
if(TEST asset_levels_no_level_checkpoint)
    flume_add_abort_test(abort_asset_level_restart_no_levels
        EXPECT "flume\\.restart: .*chk00010: it holds no asset levels"
        ARGS ${ok} ${al_gauge} flume.gauges.g.critical_elevation=0.5
             flume.restart=${FLUME_TEST_RUN_DIR}/asset_levels_no_level_checkpoint/chk00010)
    set_tests_properties(abort_asset_level_restart_no_levels PROPERTIES
                         FIXTURES_REQUIRED asset_levels_no_level_checkpoint)
endif()
if(TEST asset_levels_level_checkpoint)
    flume_add_abort_test(abort_asset_level_restart_levels_dropped
        EXPECT "flume\\.restart: .*chk00010: it holds asset levels, but no gauge of the inputs has a flume\\.gauges\\.<name>\\.critical_elevation"
        ARGS ${ok} ${al_gauge}
             flume.restart=${FLUME_TEST_RUN_DIR}/asset_levels_level_checkpoint/chk00010)
    set_tests_properties(abort_asset_level_restart_levels_dropped PROPERTIES
                         FIXTURES_REQUIRED asset_levels_level_checkpoint)
endif()
