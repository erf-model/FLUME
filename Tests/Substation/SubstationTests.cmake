# A substation on a river floodplain: a design flood, rain, and the works
# that keep the water out of the yard (a flood wall, a sump pump and a gated
# outfall). All synthetic, no measured data. Included from
# Tests/CMakeLists.txt, whose function (flume_add_regtest) it uses.
# CMAKE_CURRENT_SOURCE_DIR is Tests/. See Tests/Substation/README.md.
#
# substation_setup writes the bed, the buildings, the river levels, the
# rain, the pump curve and the decks of the wall, the pump and the outfall
# (gate shut and gate open).
#
# Five runs of 10800 s at 75 x 50 cells of 4 m, in 6 boxes of 25 x 25 on 4
# ranks (an uneven split), 32000 to 50000 steps each, 11 to 17 s each in
# Release on 4 ranks:
#   substation_baseline: no works. The yard gauges read the river level,
#     1.7 m, to 5 mm from 5000 to 5400 s; every asset is flooded by 0.1 m.
#   substation_walled: wall, pump, gated outfall. No water crosses the wall
#     (weir columns exactly 0); the water in the yard closes against rain,
#     pump and outfall at every plotfile to 1e-9; the gate never lets water
#     in; the pump runs at exactly the 0.05 m3/s of its curve; no asset is
#     flooded.
#   substation_no_pump: as walled without the pump.
#   substation_gate_open: as walled with flap_gate = 0. The river comes in
#     through the outfall and floods the lowest pad (breaker_1) by 0.05 m.
#   substation_overtopped: river peak 2.6 m, 0.3 m over the wall. The yard
#     volume closes with the weir columns; the water over the wall stays
#     under the free broad-crested weir law; every asset is flooded.
#
# Failing runs (check_substation.py must fail on each): see
# Tests/Substation/README.md, CTest.
#
# The box seams lie at x = 100 and 200 m and at y = 100 m: every wall
# crosses a seam, so its weir column is summed over ranks. No wall lies on a
# seam, so which box owns a face on a seam is not tested here. The pump and
# the outfall have both ends in one box; their sums across ranks are tested
# in Tests/Pumps and Tests/Culverts.
#
# Not in Debug builds, which were not timed for these runs, nor without MPI.
# CMAKE_BUILD_TYPE is empty with multi-config generators, which then
# register the tests in every configuration.
if(CMAKE_BUILD_TYPE STREQUAL "Debug" OR NOT FLUME_MPI)
    return()
endif()
set(substation_dir ${CMAKE_CURRENT_SOURCE_DIR}/Substation)
set(substation_setup ${FLUME_TEST_RUN_DIR}/substation_setup)
set(substation_check ${Python3_EXECUTABLE} ${substation_dir}/check_substation.py)

add_test(NAME substation_setup
    COMMAND ${Python3_EXECUTABLE} ${substation_dir}/prepare_substation.py --out ${substation_setup})
set_tests_properties(substation_setup PROPERTIES LABELS "setup"
                     ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 FIXTURES_SETUP substation_setup)

# A plotfile every 2000 steps for the yard volume (a multiple of
# flume.log_int = 50, so each is on a line of the log).
set(substation_common
    flume.bed.file=${substation_setup}/bed.asc
    flume.buildings.file=${substation_setup}/buildings.asc
    flume.rain.type=hyetograph flume.rain.file=${substation_setup}/rain.txt
    flume.rain.interpolation=linear
    flume.plot_int=2000)
set(substation_design flume.bc.river.file=${substation_setup}/stage_design.txt)
set(substation_walls FILE=${substation_setup}/walls.inputs)
set(substation_pump FILE=${substation_setup}/pump.inputs)
set(substation_outfall FILE=${substation_setup}/outfall.inputs)

flume_add_regtest(substation_baseline NPROCS 4
    INPUTS ${substation_dir}/inputs_substation
    ARGS ${substation_common} ${substation_design}
    CHECK ${substation_check} baseline)

flume_add_regtest(substation_walled NPROCS 4
    INPUTS ${substation_dir}/inputs_substation
    ARGS ${substation_common} ${substation_design}
         ${substation_walls} ${substation_pump} ${substation_outfall}
    CHECK ${substation_check} walled)

flume_add_regtest(substation_no_pump NPROCS 4
    INPUTS ${substation_dir}/inputs_substation
    ARGS ${substation_common} ${substation_design}
         ${substation_walls} ${substation_outfall}
    CHECK ${substation_check} no_pump)

flume_add_regtest(substation_gate_open NPROCS 4
    INPUTS ${substation_dir}/inputs_substation
    ARGS ${substation_common} ${substation_design}
         ${substation_walls} ${substation_pump} FILE=${substation_setup}/outfall_open.inputs
    CHECK ${substation_check} gate_open)

flume_add_regtest(substation_overtopped NPROCS 4
    INPUTS ${substation_dir}/inputs_substation
    ARGS ${substation_common} flume.bc.river.file=${substation_setup}/stage_extreme.txt
         ${substation_walls} ${substation_pump} ${substation_outfall}
    CHECK ${substation_check} overtopped)

foreach(t substation_baseline substation_walled substation_no_pump substation_gate_open
          substation_overtopped)
    set_tests_properties(${t} PROPERTIES FIXTURES_REQUIRED substation_setup TIMEOUT 300
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
endforeach()
