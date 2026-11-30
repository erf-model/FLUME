# The storm surge driven by ERF's wind (flume.surge.erf_wind = 1), with
# FLUME_WITH_ERF. Included from Tests/CMakeLists.txt after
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

# A stand-alone run cannot take the wind from ERF.
flume_add_abort_test(abort_surge_erf_wind_standalone
    EXPECT "flume\\.surge\\.erf_wind = 1 takes the wind from ERF and needs FLUME inside ERF \\(erf\\.flood\\.engine = flume\\)"
    ARGS ${CMAKE_CURRENT_SOURCE_DIR}/Surge/inputs_channel flume.max_step=1
         flume.surge.erf_wind=1 flume.surge.roughness_length=0.0002
         flume.surge.drag_coefficient=0.002)
