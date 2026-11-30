# The storm surge driven by ERF's wind (flume.surge.erf_wind = 1) and air
# pressure (flume.surge.erf_pressure = 1), with FLUME_WITH_ERF. Included from Tests/CMakeLists.txt after
# ERFRain/ERFRainTests.cmake and ERFReplay/ERFReplayTests.cmake, whose decks,
# sounding and helpers it uses. See Tests/ERFSurge/README.md.

set(erf_surge_dir ${CMAKE_CURRENT_SOURCE_DIR}/ERFSurge)
set(check_erf_surge ${Python3_EXECUTABLE} ${erf_surge_dir}/check_erf_surge.py)

# erf_flume_surge_wind: a uniform wind of (6, -8) m/s in ERF, 5 m above its
# ground (at 3 m), over the periodic channel of Tests/Surge. FLUME brings it to
# 10 m with the log law, times ln(10 / 0.0002) / ln(5 / 0.0002) = 1.0684480,
# and after 40000 s the discharge of every cell is the steady one of the
# Manning friction under that wind, to 1e-6 of it: ERF's wind drifts by 3e-8
# of itself over the run, and the discharge with it.
# A single-precision build prints the factor as 1.068447948.
erf_flume_add_regtest(erf_flume_surge_wind NPROCS 2
    INPUTS ${erf_surge_dir}/inputs_wind
    ARGS FILE=${erf_surge_dir}/flume_channel erf.check_int=-1
    EXPECT_OUTPUT "FLUME: surge: ERF's wind at the centre of its lowest cell, 5 to 5 m above the ground, brought to 10 m by the neutral log law with roughness length 0\\.0002 m: times 1\\.0684479(54|48) to 1\\.0684479(54|48)"
    CHECK ${check_erf_surge} closed --z1 5 --z0 0.0002 --wind 6 -8
          --depth 2 --manning 0.03 --drag 0.002 --rtol 1e-6)

# erf_flume_surge_wind_replay: the dam break of Tests/ERFRain/flume_basin
# without rain, under the outflow of ERF's cold bubble (inputs_kessler, on 4
# ranks), 16 m above the ground: the wind varies in space and in time. It is
# written to wind/replay.txt. The stand-alone run of Tests/ERFReplay/
# inputs_replay (4 ranks, 16 boxes) that reads it back with
# flume.surge.wind_grids gives the coupled flood at 15 s and 30 s to the bit.
# ERF then continues from its checkpoint of step 60 and writes the same index
# and grids, to the byte; the restart without the index, with an index cut
# short, or from a checkpoint without the state of the index, stops.
set(erf_surge_replay_args FILE=${erf_rain_dir}/flume_basin ${erf_rain_sounding}
    amr.max_grid_size=8\ 8\ 32 erf.fixed_dt=0.25 flume.max_dt=0.25 flume.rain.type=none
    flume.surge.erf_wind=1 flume.surge.roughness_length=0.0002
    flume.surge.drag_coefficient=0.002 flume.surge.wind_replay_file=wind/replay.txt)
erf_flume_add_regtest(erf_flume_surge_wind_replay NPROCS 4
    INPUTS ${erf_rain_dir}/inputs_kessler
    ARGS ${erf_surge_replay_args}
    EXPECT_OUTPUT "FLUME: surge: writing the wind of the host model for a replay to wind/replay\\.txt"
    CHECK ${check_erf_surge} replay wind/replay.txt 0.25 120
          --replay ${launcher_np4} $<TARGET_FILE:flume> ${erf_replay_dir}/inputs_replay
                   FILE=${erf_rain_dir}/flume_basin flume.rain.type=none
                   flume.surge.interpolation=step flume.surge.drag_coefficient=0.002
                   ${FLUME_TEST_ARGS}
          --restart chk00060 ${launcher_np4} $<TARGET_FILE:erf_exec> ${erf_rain_dir}/inputs_kessler
                    ${erf_surge_replay_args} erf.restart=chk00060 ${FLUME_TEST_ARGS})

# erf_flume_surge_pressure: the flood of erf_flume_surge_wind_replay under
# ERF's air pressure (flume.surge.erf_pressure = 1) instead of its wind, with
# a hill under ERF (a radial Witch of Agnesi hill, prob.dir = 2, 40 m
# high, 300 m half-width, erf.terrain_type = StaticFittedMesh): the ground of the columns
# varies by 33 m, and the pressure at the datum by 47 to 133 Pa over the
# cells. The pressure is written to pressure/replay.txt. Line n of the index
# must be ERF's surface pressure of the 2D plotfile of step n (surf_pres,
# filled by the same function as the pressure ERF hands over) plus
# 1.225 kg/m3 x 9.81 m/s2 times the height of the ground (z_surf),
# interpolated bilinearly between the column centres (ratio 2), to 1e-12 of
# itself; the lines of the steps before and after differ by 21 to 101 Pa. The
# replay with flume.surge.pressure_grids and flume.surge.interpolation = step
# gives the coupled flood to the bit, and the restart from step 60 writes the
# same index and grids, to the byte. Without the pressure the discharge in y
# is 0 everywhere; with it, up to 1.5e-4 m2/s.
# FLUME takes the pressure at the datum and its interpolation in Real: to
# 1e-12 of itself in double precision, about 1e-7 in single.
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(erf_surge_pressure_rtol 1e-6)
else()
    set(erf_surge_pressure_rtol 1e-12)
endif()
set(erf_surge_pressure_args FILE=${erf_rain_dir}/flume_basin ${erf_rain_sounding}
    amr.max_grid_size=8\ 8\ 32 erf.fixed_dt=0.25 flume.max_dt=0.25 flume.rain.type=none
    erf.terrain_type=StaticFittedMesh prob.custom_terrain_type=WoA prob.dir=2 prob.hmax=40
    prob.L=300 erf.plot2d_vars_1=z_surf\ surf_pres erf.plot2d_int_1=20
    flume.surge.erf_pressure=1 flume.surge.pressure_replay_file=pressure/replay.txt)
erf_flume_add_regtest(erf_flume_surge_pressure NPROCS 4
    INPUTS ${erf_rain_dir}/inputs_kessler
    ARGS ${erf_surge_pressure_args}
    EXPECT_OUTPUT "FLUME: surge: air pressure from the host model, brought to the datum with air 1\\.225 kg/m3 and held over each host step, water 1000 kg/m3"
    CHECK ${check_erf_surge} pressure pressure/replay.txt 0.25 120
          --plt2d 20 40 60 80 100 120 --air-density 1.225 --gravity 9.81
          --rtol ${erf_surge_pressure_rtol}
          --replay ${launcher_np4} $<TARGET_FILE:flume> ${erf_replay_dir}/inputs_replay
                   FILE=${erf_rain_dir}/flume_basin flume.rain.type=none
                   flume.surge.interpolation=step ${FLUME_TEST_ARGS}
          --restart chk00060 ${launcher_np4} $<TARGET_FILE:erf_exec> ${erf_rain_dir}/inputs_kessler
                    ${erf_surge_pressure_args} erf.restart=chk00060 ${FLUME_TEST_ARGS})

# erf_flume_surge_pressure_patch: the same atmosphere with a refined patch,
# level 1 over x 400 to 1200 m and y 500 to 1300 m (ratio 2 in x and y), and
# the flood grid on it: 32 x 32 cells of 25 m, not periodic, so the columns
# beyond each edge of the patch take the value of the column at the edge.
# ERF's step on level 1 is 0.125 s, two per step of level 0, and so is
# FLUME's: line 2n of the index must be level 1 of ERF's 2D plotfile of step
# n, to 1e-12 of itself (wrapping the columns across the edges instead gives
# 2e-4 of itself). The air is 1.1 kg/m3 here, not the default 1.225, so a
# density that is not flume.surge.air_density fails (by 40 Pa over the hill).
set(erf_surge_patch_args ${erf_surge_pressure_args} amr.max_level=1
    amr.ref_ratio_vect=2\ 2\ 1 erf.refinement_indicators=box1 erf.box1.max_level=1
    erf.box1.in_box_lo_indices=8\ 10\ 0 erf.box1.in_box_hi_indices=23\ 25\ 31
    flume.max_dt=0.125 flume.surge.air_density=1.1)
erf_flume_add_regtest(erf_flume_surge_pressure_patch NPROCS 4
    INPUTS ${erf_rain_dir}/inputs_kessler
    ARGS ${erf_surge_patch_args} max_step=40 erf.check_int=-1 erf.plot_int_1=-1
         erf.flood.plot_int=-1 erf.plot2d_int_1=10
    EXPECT_OUTPUT "\\[FLOOD\\] Flood grid on level 1 of 0-1: x 400 to 1200 m, y 500 to 1300 m, 32 x 32 flood cells of 25 x 25 m"
    CHECK ${check_erf_surge} pressure pressure/replay.txt 0.125 80
          --plt2d 10 20 30 40 --air-density 1.1 --gravity 9.81 --level 1 --substeps 2
          --edges hold --rtol ${erf_surge_pressure_rtol})

# The flood grid on level 0 under the patch (erf.flood.anchor_level = 0):
# FLUME notes that ERF hands over the pressure of level 0 before level 1
# averages down onto it.
erf_flume_add_regtest(erf_flume_surge_pressure_note NPROCS 4
    INPUTS ${erf_rain_dir}/inputs_kessler
    ARGS ${erf_surge_patch_args} flume.max_dt=0.25 erf.flood.anchor_level=0 max_step=2
         erf.check_int=-1 erf.plot_int_1=-1 erf.flood.plot_int=-1 erf.plot2d_int_1=-1
         flume.surge.pressure_replay_file=pressure/replay.txt
    EXPECT_OUTPUT "FLUME: surge: note: the flood grid is on level 0 and the finest level is 1: under a finer level ERF hands over the surface pressure of level 0 before the finer level averages down onto it"
    CHECK ${CMAKE_COMMAND} -E true)

# The keys of the wind from ERF: one ERF step of the closed-form case, one
# rank, with the FLUME keys on the command line (no FILE, so a key can be
# left out): the water of flume_channel and the keys given.
set(erf_surge_keys flume.surge.erf_wind=1 flume.surge.roughness_length=0.0002
    flume.surge.drag_coefficient=0.002)
function(erf_flume_surge_abort name expect)
    flume_launcher(launcher 1)
    add_test(NAME ${name}
        COMMAND ${Python3_EXECUTABLE} ${FLUME_RUN_CASE}
                --dir ${FLUME_TEST_RUN_DIR}/${name}
                --expect-abort "${expect}"
                --run ${launcher} $<TARGET_FILE:erf_exec> ${erf_surge_dir}/inputs_wind
                      max_step=1 erf.check_int=-1 erf.flood.plot_int=-1
                      flume.bed.elevation=0.0 flume.init.surface_elevation=2.0
                      ${ARGN} ${FLUME_TEST_ARGS} amrex.call_addr2line=0)
    set_tests_properties(${name} PROPERTIES LABELS "erf;abort" TIMEOUT 120)
endfunction()
erf_flume_surge_abort(abort_erf_flume_surge_roughness_missing
    "flume\\.surge\\.roughness_length is required with flume\\.surge\\.erf_wind = 1"
    flume.surge.erf_wind=1 flume.surge.drag_coefficient=0.002)
erf_flume_surge_abort(abort_erf_flume_surge_roughness_zero
    "flume\\.surge\\.roughness_length must be > 0 and < 10 \\(m\\); it is 0"
    ${erf_surge_keys} flume.surge.roughness_length=0)
erf_flume_surge_abort(abort_erf_flume_surge_roughness_ten
    "flume\\.surge\\.roughness_length must be > 0 and < 10 \\(m\\); it is 10"
    ${erf_surge_keys} flume.surge.roughness_length=10)
# 0.6 m is within the range of the key, but more than a tenth of the height
# of the centre of ERF's lowest cell above the ground (5 m): the factor of
# the log law would be 2.9, and it grows without bound as z0 comes up to z1.
erf_flume_surge_abort(abort_erf_flume_surge_roughness_above_tenth
    "flume\\.surge\\.roughness_length \\(0\\.59999999999999998 m\\) must be at most a tenth of the height of the centre of ERF's lowest cell above the ground in every column, which is as low as 5 m"
    ${erf_surge_keys} flume.surge.roughness_length=0.6)
# A wind of 190 m/s in ERF is within the limit, but 203 m/s at 10 m.
erf_flume_surge_abort(abort_erf_flume_surge_wind_above_limit
    "flume\\.surge\\.erf_wind: the wind of ERF at 10 m must be >= -200 and <= 200 m/s in x and in y; its largest size is 203\\.0"
    ${erf_surge_keys} prob.U_0=190 prob.V_0=0)
erf_flume_surge_abort(abort_erf_flume_surge_drag_missing
    "flume\\.surge\\.drag_coefficient is required with flume\\.surge\\.wind, flume\\.surge\\.file, flume\\.surge\\.wind_grids or flume\\.surge\\.erf_wind = 1"
    flume.surge.erf_wind=1 flume.surge.roughness_length=0.0002)
erf_flume_surge_abort(abort_erf_flume_surge_with_interpolation
    "flume\\.surge\\.interpolation is read only with flume\\.surge\\.file, flume\\.surge\\.wind_grids or flume\\.surge\\.pressure_grids"
    ${erf_surge_keys} flume.surge.interpolation=step)
erf_flume_surge_abort(abort_erf_flume_surge_replay_empty
    "flume\\.surge\\.wind_replay_file must not be empty"
    ${erf_surge_keys} "flume.surge.wind_replay_file=\"\"")
erf_flume_surge_abort(abort_erf_flume_surge_erf_wind_two
    "flume\\.surge\\.erf_wind must be >= 0 and <= 1"
    ${erf_surge_keys} flume.surge.erf_wind=2)
erf_flume_surge_abort(abort_erf_flume_surge_with_wind
    "flume\\.surge\\.erf_wind = 1 cannot be used with flume\\.surge\\.wind: ERF gives the wind"
    ${erf_surge_keys} flume.surge.wind=1\ 1)
erf_flume_surge_abort(abort_erf_flume_surge_with_file
    "flume\\.surge\\.erf_wind = 1 cannot be used with flume\\.surge\\.file: the file gives the wind at every time"
    ${erf_surge_keys} flume.surge.file=${CMAKE_CURRENT_SOURCE_DIR}/Surge/storm.txt)
erf_flume_surge_abort(abort_erf_flume_surge_with_wind_grids
    "flume\\.surge\\.erf_wind = 1 cannot be used with flume\\.surge\\.wind_grids: the grids give the wind in every cell"
    ${erf_surge_keys} flume.surge.wind_grids=${CMAKE_CURRENT_SOURCE_DIR}/Surge/grids/ok_wind.txt)
erf_flume_surge_abort(abort_erf_flume_surge_roughness_without_erf_wind
    "flume\\.surge\\.roughness_length is read only with flume\\.surge\\.erf_wind = 1"
    flume.surge.wind=1\ 1 flume.surge.drag_coefficient=0.002
    flume.surge.roughness_length=0.0002)
erf_flume_surge_abort(abort_erf_flume_surge_replay_without_erf_wind
    "flume\\.surge\\.wind_replay_file is read only with flume\\.surge\\.erf_wind = 1"
    flume.surge.wind=1\ 1 flume.surge.drag_coefficient=0.002
    flume.surge.wind_replay_file=wind/replay.txt)
erf_flume_surge_abort(abort_erf_flume_surge_replay_directory
    "flume\\.surge\\.wind_replay_file: wind/: not the name of a file"
    ${erf_surge_keys} flume.surge.wind_replay_file=wind/)
erf_flume_surge_abort(abort_erf_flume_surge_replay_hash
    "flume\\.surge\\.wind_replay_file: wind/a#b\\.txt: its name holds a blank or a '#'"
    ${erf_surge_keys} "flume.surge.wind_replay_file=wind/a#b.txt")
# The keys of the pressure from ERF, on the closed-form deck (flat ground at
# 3 m, a uniform atmosphere at theta = 300 K).
set(erf_surge_pressure_keys flume.surge.erf_pressure=1)
erf_flume_surge_abort(abort_erf_flume_surge_erf_pressure_two
    "flume\\.surge\\.erf_pressure must be >= 0 and <= 1"
    flume.surge.erf_pressure=2)
erf_flume_surge_abort(abort_erf_flume_surge_pressure_with_gradient
    "flume\\.surge\\.erf_pressure = 1 cannot be used with flume\\.surge\\.pressure_gradient: ERF gives the air pressure"
    ${erf_surge_pressure_keys} flume.surge.pressure_gradient=0.01\ 0)
erf_flume_surge_abort(abort_erf_flume_surge_pressure_with_file
    "flume\\.surge\\.erf_pressure = 1 cannot be used with flume\\.surge\\.file: the file gives the pressure gradient at every time"
    ${erf_surge_pressure_keys} flume.surge.file=${CMAKE_CURRENT_SOURCE_DIR}/Surge/storm.txt
    flume.surge.drag_coefficient=0.002)
erf_flume_surge_abort(abort_erf_flume_surge_pressure_with_grids
    "flume\\.surge\\.erf_pressure = 1 cannot be used with flume\\.surge\\.pressure_grids: the grids give the pressure in every cell"
    ${erf_surge_pressure_keys}
    flume.surge.pressure_grids=${CMAKE_CURRENT_SOURCE_DIR}/Surge/grids/ok_pressure.txt)
erf_flume_surge_abort(abort_erf_flume_surge_pressure_replay_without
    "flume\\.surge\\.pressure_replay_file is read only with flume\\.surge\\.erf_pressure = 1"
    ${erf_surge_keys} flume.surge.pressure_replay_file=pressure/replay.txt)
erf_flume_surge_abort(abort_erf_flume_surge_pressure_replay_empty
    "flume\\.surge\\.pressure_replay_file must not be empty"
    ${erf_surge_pressure_keys} "flume.surge.pressure_replay_file=\"\"")
erf_flume_surge_abort(abort_erf_flume_surge_pressure_replay_same_as_wind
    "flume\\.surge\\.pressure_replay_file must not be flume\\.surge\\.wind_replay_file \\(replay/index\\.txt\\)"
    ${erf_surge_keys} ${erf_surge_pressure_keys} flume.surge.wind_replay_file=replay/index.txt
    flume.surge.pressure_replay_file=./replay/../replay/index.txt)
# The pressure and the wind indexes in one directory with one stem: their
# grids would have the same names.
erf_flume_surge_abort(abort_erf_flume_surge_pressure_replay_stem_of_wind
    "flume\\.surge\\.pressure_replay_file must not be flume\\.surge\\.wind_replay_file \\(replay/index\\.txt\\), nor have its directory and stem"
    ${erf_surge_keys} ${erf_surge_pressure_keys} flume.surge.wind_replay_file=replay/index.txt
    flume.surge.pressure_replay_file=replay/index.idx)
# A uniform atmosphere of 0.9 kg/m3 at theta = 300 K (70055.359375 Pa in
# single precision): ERF's equation of
# state gives p = 1e5 (287 x 0.9 x 300 / 1e5)^1.4 = 69975.16 Pa in the lowest
# cell, plus 0.9 x 9.81 x 5 to its ground 5 m below, plus 1.225 x 9.81 x 3 to
# the datum 3 m below that: 70055.36 Pa, under the 80000 Pa of the pressure
# grids.
erf_flume_surge_abort(abort_erf_flume_surge_pressure_below_range
    "flume\\.surge\\.erf_pressure: the air pressure of ERF at the datum must be >= 80000 and <= 110000 Pa, as that of the pressure grids; it is from 70055\\.3[56][0-9]* to 70055\\.3[56][0-9]* Pa in the step from 0 s to 2 s"
    ${erf_surge_pressure_keys} prob.rho_0=0.9)
# A weir or a bridge reads the bed itself, not the bed with the pressure head.
erf_flume_surge_abort(abort_erf_flume_surge_pressure_weir
    "flume\\.weirs\\.names cannot be used with an air pressure that varies [(][^)]*flume\\.surge\\.erf_pressure = 1"
    ${erf_surge_pressure_keys} flume.weirs.names=w "flume.weirs.w.start=8 0"
    "flume.weirs.w.end=8 8" flume.weirs.w.crest=1.5 flume.weirs.w.discharge_coefficient=0.8)
erf_flume_surge_abort(abort_erf_flume_surge_pressure_bridge
    "flume\\.bridges\\.names cannot be used with an air pressure that varies [(][^)]*flume\\.surge\\.erf_pressure = 1"
    ${erf_surge_pressure_keys} flume.bridges.names=b "flume.bridges.b.start=8 0"
    "flume.bridges.b.end=8 8" flume.bridges.b.low_chord=2.5 flume.bridges.b.high_chord=3
    flume.bridges.b.opening_coefficient=0.6 flume.bridges.b.deck_coefficient=1)

# The wind and the rain written to the same index: the rain of the deck of
# erf_flume_surge_wind_replay, with both replay files the same.
flume_launcher(launcher_np1 1)
add_test(NAME abort_erf_flume_surge_replay_same_as_rain
    COMMAND ${Python3_EXECUTABLE} ${FLUME_RUN_CASE}
            --dir ${FLUME_TEST_RUN_DIR}/abort_erf_flume_surge_replay_same_as_rain
            --expect-abort "flume\\.surge\\.wind_replay_file must not be flume\\.rain\\.replay_file \\(replay/index\\.txt\\)"
            --run ${launcher_np1} $<TARGET_FILE:erf_exec> ${erf_rain_dir}/inputs_kessler
                  FILE=${erf_rain_dir}/flume_basin ${erf_rain_sounding} max_step=1
                  erf.check_int=-1 erf.flood.plot_int=-1 ${erf_surge_keys}
                  flume.rain.replay_file=replay/index.txt
                  flume.surge.wind_replay_file=./replay/index.txt
                  ${FLUME_TEST_ARGS} amrex.call_addr2line=0)
set_tests_properties(abort_erf_flume_surge_replay_same_as_rain PROPERTIES LABELS "erf;abort"
                     TIMEOUT 120)

# The pressure and the rain written to the same index, and to two indexes
# with one directory and stem.
add_test(NAME abort_erf_flume_surge_pressure_replay_same_as_rain
    COMMAND ${Python3_EXECUTABLE} ${FLUME_RUN_CASE}
            --dir ${FLUME_TEST_RUN_DIR}/abort_erf_flume_surge_pressure_replay_same_as_rain
            --expect-abort "flume\\.surge\\.pressure_replay_file must not be flume\\.rain\\.replay_file \\(replay/index\\.txt\\)"
            --run ${launcher_np1} $<TARGET_FILE:erf_exec> ${erf_rain_dir}/inputs_kessler
                  FILE=${erf_rain_dir}/flume_basin ${erf_rain_sounding} max_step=1
                  erf.check_int=-1 erf.flood.plot_int=-1 ${erf_surge_pressure_keys}
                  flume.rain.replay_file=replay/index.txt
                  flume.surge.pressure_replay_file=./replay/index.txt
                  ${FLUME_TEST_ARGS} amrex.call_addr2line=0)
set_tests_properties(abort_erf_flume_surge_pressure_replay_same_as_rain PROPERTIES
                     LABELS "erf;abort" TIMEOUT 120)
add_test(NAME abort_erf_flume_surge_pressure_replay_stem_of_rain
    COMMAND ${Python3_EXECUTABLE} ${FLUME_RUN_CASE}
            --dir ${FLUME_TEST_RUN_DIR}/abort_erf_flume_surge_pressure_replay_stem_of_rain
            --expect-abort "flume\\.surge\\.pressure_replay_file must not be flume\\.rain\\.replay_file \\(out/forcing\\.txt\\), nor have its directory and stem"
            --run ${launcher_np1} $<TARGET_FILE:erf_exec> ${erf_rain_dir}/inputs_kessler
                  FILE=${erf_rain_dir}/flume_basin ${erf_rain_sounding} max_step=1
                  erf.check_int=-1 erf.flood.plot_int=-1 ${erf_surge_pressure_keys}
                  flume.rain.replay_file=out/forcing.txt
                  flume.surge.pressure_replay_file=./out/forcing.idx
                  ${FLUME_TEST_ARGS} amrex.call_addr2line=0)
set_tests_properties(abort_erf_flume_surge_pressure_replay_stem_of_rain PROPERTIES
                     LABELS "erf;abort" TIMEOUT 120)

# Terrain that moves: ERF's own moving-terrain case (Exec/RegTests/
# MovingTerrain, 40 x 8 x 20 cells) with the flood on, as the closed-form
# deck cannot move its ground.
add_test(NAME abort_erf_flume_surge_moving_terrain
    COMMAND ${Python3_EXECUTABLE} ${FLUME_RUN_CASE}
            --dir ${FLUME_TEST_RUN_DIR}/abort_erf_flume_surge_moving_terrain
            --expect-abort "flume\\.surge\\.erf_wind = 1 needs erf\\.terrain_type = None or StaticFittedMesh \\(it is MovingFittedMesh\\)"
            --run ${launcher_np1} $<TARGET_FILE:erf_exec>
                  ${FLUME_ERF_DIR}/Exec/RegTests/MovingTerrain/inputs
                  max_step=1 erf.plot_int_1=-1 amr.n_cell=40\ 8\ 20 erf.flood.enable=true
                  erf.flood.engine=flume erf.flood.grid_ratio=1 erf.flood.plot_int=-1
                  flume.bed.elevation=0.0 flume.init.surface_elevation=2.0 ${erf_surge_keys}
                  ${FLUME_TEST_ARGS} amrex.call_addr2line=0)
set_tests_properties(abort_erf_flume_surge_moving_terrain PROPERTIES LABELS "erf;abort"
                     TIMEOUT 120)
add_test(NAME abort_erf_flume_surge_pressure_moving_terrain
    COMMAND ${Python3_EXECUTABLE} ${FLUME_RUN_CASE}
            --dir ${FLUME_TEST_RUN_DIR}/abort_erf_flume_surge_pressure_moving_terrain
            --expect-abort "flume\\.surge\\.erf_pressure = 1 needs erf\\.terrain_type = None or StaticFittedMesh \\(it is MovingFittedMesh\\)"
            --run ${launcher_np1} $<TARGET_FILE:erf_exec>
                  ${FLUME_ERF_DIR}/Exec/RegTests/MovingTerrain/inputs
                  max_step=1 erf.plot_int_1=-1 amr.n_cell=40\ 8\ 20 erf.flood.enable=true
                  erf.flood.engine=flume erf.flood.grid_ratio=1 erf.flood.plot_int=-1
                  flume.bed.elevation=0.0 flume.init.surface_elevation=2.0
                  ${erf_surge_pressure_keys} ${FLUME_TEST_ARGS} amrex.call_addr2line=0)
set_tests_properties(abort_erf_flume_surge_pressure_moving_terrain PROPERTIES
                     LABELS "erf;abort" TIMEOUT 120)

# A stand-alone run cannot take the pressure from ERF.
flume_add_abort_test(abort_surge_erf_pressure_standalone
    EXPECT "flume\\.surge\\.erf_pressure = 1 takes the air pressure from ERF and needs FLUME inside ERF \\(erf\\.flood\\.engine = flume\\)"
    ARGS ${CMAKE_CURRENT_SOURCE_DIR}/Surge/inputs_channel flume.max_step=1
         flume.surge.erf_pressure=1)
# A stand-alone run cannot take the wind from ERF.
flume_add_abort_test(abort_surge_erf_wind_standalone
    EXPECT "flume\\.surge\\.erf_wind = 1 takes the wind from ERF and needs FLUME inside ERF \\(erf\\.flood\\.engine = flume\\)"
    ARGS ${CMAKE_CURRENT_SOURCE_DIR}/Surge/inputs_channel flume.max_step=1
         flume.surge.erf_wind=1 flume.surge.roughness_length=0.0002
         flume.surge.drag_coefficient=0.002)
