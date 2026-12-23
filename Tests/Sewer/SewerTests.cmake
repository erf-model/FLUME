# ---------------------------------------------------------------------------
# The drainage network (flume.sewer.*, EPA SWMM 5.2; Tests/Sewer/README.md).
# Included from Tests/CMakeLists.txt when FLUME_WITH_SWMM is on, after
# Tests/Restart/RestartTests.cmake, whose flume_add_restart_test and rs_abort
# it uses. Tests/Sewer/check_sewer.py computes the expected numbers.
# ---------------------------------------------------------------------------
set(sw_dir ${CMAKE_CURRENT_SOURCE_DIR}/Sewer)
set(check_sw ${Python3_EXECUTABLE} ${sw_dir}/check_sewer.py)
set(check_same ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Restart/check_restart.py)
set(sw_pipe flume.sewer.inp_file=${sw_dir}/pipe.inp
            flume.sewer.nodes_file=${sw_dir}/nodes_pipe.txt)

# A closed basin over a pipe that is too small (Tests/Sewer/inputs_surcharge,
# 1800 s): the inlet takes about 2.8 times the full-pipe flow of C1, and J1's
# overflow returns to its cell. The basin must lose Q_full + dT dc/dt to
# 1e-5 of Q_full over each of four windows from 600 s (the run is within
# 1.3e-6), and the volumes the run prints must match the water balance and
# SWMM's report. It writes checkpoints at steps 8000, 16000 and 24000 for
# the restart test below. In single precision the stored volume rounds to
# about 1e-4 m3 (the run is within 1.5e-4 of Q_full): the check allows 4e-4,
# below the 7.8e-4 of the lag.
set(sw_rtol "")
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(sw_rtol --rtol 4e-4)
endif()
flume_add_regtest(sewer_surcharge NPROCS 1
    INPUTS ${sw_dir}/inputs_surcharge
    ARGS ${sw_pipe} flume.check_int=8000
    OUTPUT "FLUME: sewer node J1 in cell \\(24, 24\\), 1 inlet cell\\(s\\)"
    CHECK ${check_sw} surcharge ${sw_rtol})
if(TEST sewer_surcharge)
    set_tests_properties(sewer_surcharge PROPERTIES FIXTURES_SETUP sewer_surcharge)
endif()
# The same on 4 ranks in boxes of 8 (16 boxes in place of 4): every value of
# every plotfile is that of sewer_surcharge to the last bit (the water the
# inlet cell takes is summed to the I/O rank one value per cell).
flume_add_regtest(sewer_surcharge_boxes_8_np4 NPROCS 4
    INPUTS ${sw_dir}/inputs_surcharge
    ARGS ${sw_pipe} flume.max_grid_size=8
    CHECK ${check_same} --compare ${FLUME_TEST_RUN_DIR}/sewer_surcharge)
if(TEST sewer_surcharge_boxes_8_np4)
    set_tests_properties(sewer_surcharge_boxes_8_np4 PROPERTIES FIXTURES_REQUIRED sewer_surcharge)
endif()
# Continued from the checkpoint of step 8000 on 3 ranks: SWMM is replayed
# from its start with the inflows the checkpoint keeps, and the plotfiles
# must be those of sewer_surcharge to the last bit.
flume_add_restart_test(sewer_restart_np1_np3 REFERENCE sewer_surcharge
    INPUTS ${sw_dir}/inputs_surcharge
    FIRST_NPROCS 1 RESTART_NPROCS 3
    FIRST_ARGS ${sw_pipe} flume.check_int=8000 flume.max_step=9000
    RESTART_ARGS ${sw_pipe} flume.restart=chk08000
    CHECK_ARGS --gauges 0 --rewound --balance-rtol 1e-14)

# Two branches (Tests/Sewer/inputs_tree, 600 s): inlets a and b into J1,
# whose water overflows at J2, a node not on the surface; three inlets of a
# list file into J3, whose overflow returns to its cell; inlet c with no
# node. The volumes the run prints must match the water balance and SWMM's
# report, with water lost at J2.
set(sw_tree flume.sewer.inp_file=${sw_dir}/tree.inp flume.sewer.nodes_file=${sw_dir}/nodes_tree.txt
            flume.drains.st.file=${sw_dir}/inlets_tree.txt)
flume_add_regtest(sewer_tree NPROCS 1
    INPUTS ${sw_dir}/inputs_tree
    ARGS ${sw_tree} amrex.parmparse.verbose=1 flume.check_int=2000
    OUTPUT "2 node\\(s\\) on the surface, 5 coupled inlet cell\\(s\\), routing step 5 s, run of 600 s"
    NO_OUTPUT "[Uu]nused"
    CHECK ${check_sw} balance --expect-lost)
# (It writes checkpoints at steps 2000 and 4000 for the restart tests below.)
if(TEST sewer_tree)
    set_tests_properties(sewer_tree PROPERTIES FIXTURES_SETUP sewer_tree)
endif()
# The same on 4 ranks in boxes of 8: the inlet cells lie on several ranks,
# and every value of every plotfile is that of sewer_tree to the last bit.
flume_add_regtest(sewer_tree_boxes_8_np4 NPROCS 4
    INPUTS ${sw_dir}/inputs_tree
    ARGS ${sw_tree} flume.max_grid_size=8
    CHECK ${check_same} --compare ${FLUME_TEST_RUN_DIR}/sewer_tree)
if(TEST sewer_tree_boxes_8_np4)
    set_tests_properties(sewer_tree_boxes_8_np4 PROPERTIES FIXTURES_REQUIRED sewer_tree)
endif()
# The same network on a bed rising to the north (slope 0.045 in y, water
# surface at 1 m): J3's cell and its boxes start dry, and the overflow of J3
# wets them. With flume.skip_dry_cells=1 and boxes of 4, the dry boxes left
# out of the stages must take that water back in: every plotfile and the
# water balance log equal those with skip_dry_cells=0 byte for byte.
set(sw_slope ${sw_tree} flume.bed.slope=0 0.045 flume.init.surface_elevation=1.0
             flume.max_grid_size=4 flume.plot_int=500)
flume_add_regtest(sewer_tree_slope_all NPROCS 1
    INPUTS ${sw_dir}/inputs_tree
    ARGS ${sw_slope} flume.skip_dry_cells=0
    OUTPUT " [1-9][0-9.]* m3 returned to the surface"
    NO_OUTPUT "dry boxes left out"
    CHECK ${check_sw} balance --expect-lost)
flume_add_regtest(sewer_tree_slope_dry_boxes NPROCS 1
    INPUTS ${sw_dir}/inputs_tree
    ARGS ${sw_slope} flume.skip_dry_cells=1
    OUTPUT "FLUME: dry boxes left out of the stages: [1-9]"
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/DryBoxes/check_same.py plt
          ${FLUME_TEST_RUN_DIR}/sewer_tree_slope_all)
if(TEST sewer_tree_slope_all AND TEST sewer_tree_slope_dry_boxes)
    set_tests_properties(sewer_tree_slope_all PROPERTIES FIXTURES_SETUP sewer_tree_slope)
    set_tests_properties(sewer_tree_slope_dry_boxes PROPERTIES FIXTURES_REQUIRED sewer_tree_slope)
endif()
# The same network routed by dynamic wave with a variable step
# (Tests/Sewer/tree_dynwave.inp, steps of 0.5 to 5 s, under its routing step
# of 5 s): SWMM must never be given more water than the inlets of a node
# took (the summary prints the largest volume given ahead, which must be 0
# to rounding), and the volumes must match the water balance. SWMM's report
# is not checked: it books each step's flows over halves of steps of other
# lengths.
flume_add_regtest(sewer_tree_dynwave NPROCS 1
    INPUTS ${sw_dir}/inputs_tree
    ARGS flume.sewer.inp_file=${sw_dir}/tree_dynwave.inp flume.sewer.nodes_file=${sw_dir}/nodes_tree.txt
         flume.drains.st.file=${sw_dir}/inlets_tree.txt flume.check_int=2000
    CHECK ${check_sw} balance --expect-lost --variable-step)
# (It writes a checkpoint at step 2000 for abort_restart_sewer_exchange_head.)
if(TEST sewer_tree_dynwave)
    set_tests_properties(sewer_tree_dynwave PROPERTIES FIXTURES_SETUP sewer_tree_dynwave)
endif()
# Continued from its checkpoint of step 2000 to the end on 2 ranks: the
# volumes the run prints, with the volume given and the volume lost at J2
# that the checkpoint keeps, must match the water balance and the report of
# SWMM, which the replay ran from its start.
flume_add_regtest(sewer_tree_restart_summary_np2 NPROCS 2
    INPUTS ${sw_dir}/inputs_tree
    ARGS ${sw_tree} flume.restart=${FLUME_TEST_RUN_DIR}/sewer_tree/chk02000
    OUTPUT "FLUME: drainage network: replayed [0-9]+ SWMM step\\(s\\)"
    CHECK ${check_sw} balance --expect-lost --restarted)
if(TEST sewer_tree_restart_summary_np2)
    set_tests_properties(sewer_tree_restart_summary_np2 PROPERTIES FIXTURES_REQUIRED sewer_tree)
endif()

# flume.sewer.exchange = overflow, given: every value of every plotfile is
# that of sewer_surcharge (the default) to the last bit.
flume_add_regtest(sewer_surcharge_exchange_overflow NPROCS 1
    INPUTS ${sw_dir}/inputs_surcharge
    ARGS ${sw_pipe} flume.sewer.exchange=overflow
    CHECK ${check_same} --compare ${FLUME_TEST_RUN_DIR}/sewer_surcharge)
if(TEST sewer_surcharge_exchange_overflow)
    set_tests_properties(sewer_surcharge_exchange_overflow PROPERTIES FIXTURES_REQUIRED sewer_surcharge)
endif()

# flume.sewer.exchange = head (Tests/Sewer/README.md). A lake 0.5 m deep at
# rest over a full network (Tests/Sewer/inputs_head_lake, 1200 s): the
# outfalls O1 and J1T (the rim of J1, through the manhole orifice M1) take
# the level of their cells as their stage, the inlet into J1 is limited by
# the head of J1. Every level and head must stay within 5e-4 m of 0.5 m
# (the run: 7e-5 m), at most 0.05 m3 may move through the network (the
# run: 0.016 m3), and the volumes must match the water balance and the log
# sewer_exchange.txt.
set(sw_lake flume.sewer.inp_file=${sw_dir}/head_lake.inp
            flume.sewer.nodes_file=${sw_dir}/nodes_head_lake.txt)
flume_add_regtest(sewer_head_lake NPROCS 1
    INPUTS ${sw_dir}/inputs_head_lake
    ARGS ${sw_lake} amrex.parmparse.verbose=1
    OUTPUT "FLUME: drainage network: 2 outfall\\(s\\) coupled by head: J1T O1"
    NO_OUTPUT "[Uu]nused"
    CHECK ${check_sw} head --rest 0.5)
# A junction that surcharges onto its cell (Tests/Sewer/inputs_head_geyser,
# 600 s): SWMM's own inflow into J1 rises to 0.3 m3/s, its pipe is too
# small, and J1 empties onto its cell through the manhole orifice M1
# (Qcoeff 0.167, CIRCULAR 0.5 m) into the rim outfall J1T. The flow of
# J1T must follow C A sqrt(2 g dH) to 1 % over the steps where dH is above
# 0.3 m (the run: 0.6 %), the inlet into J1 must take nothing once the head
# of J1 stays 0.01 m above its cell, and the volumes must match the water
# balance and the log. It writes a checkpoint at step 2000 for the restart
# test below.
set(sw_geyser flume.sewer.inp_file=${sw_dir}/head_geyser.inp
              flume.sewer.nodes_file=${sw_dir}/nodes_head_geyser.txt)
flume_add_regtest(sewer_head_geyser NPROCS 1
    INPUTS ${sw_dir}/inputs_head_geyser
    ARGS ${sw_geyser} flume.check_int=2000
    OUTPUT "FLUME: drainage network by head: [1-9][0-9.]* m3 net out of the outfalls"
    CHECK ${check_sw} head --orifice 0.167 0.5)
if(TEST sewer_head_geyser)
    set_tests_properties(sewer_head_geyser PROPERTIES FIXTURES_SETUP sewer_head_geyser)
endif()
# The same on 4 ranks in boxes of 8: J1 and J1T share a cell, the inlet cell
# is on another rank, and every value of every plotfile is that of
# sewer_head_geyser to the last bit.
flume_add_regtest(sewer_head_geyser_boxes_8_np4 NPROCS 4
    INPUTS ${sw_dir}/inputs_head_geyser
    ARGS ${sw_geyser} flume.max_grid_size=8
    CHECK ${check_same} --compare ${FLUME_TEST_RUN_DIR}/sewer_head_geyser)
if(TEST sewer_head_geyser_boxes_8_np4)
    set_tests_properties(sewer_head_geyser_boxes_8_np4 PROPERTIES FIXTURES_REQUIRED sewer_head_geyser)
endif()
# With a SurDepth of 1 m (Tests/Sewer/head_geyser_flood.inp), on 2 ranks:
# J1 also overflows, and its overflow and the flow of J1T reach their one
# cell together. The water balance must close to round-off (the check of
# every run), with the checks above and some water returned by overflow.
flume_add_regtest(sewer_head_geyser_flood_np2 NPROCS 2
    INPUTS ${sw_dir}/inputs_head_geyser
    ARGS flume.sewer.inp_file=${sw_dir}/head_geyser_flood.inp
         flume.sewer.nodes_file=${sw_dir}/nodes_head_geyser.txt
    CHECK ${check_sw} head --orifice 0.167 0.5 --flood)
# A lake 0.05 m deep drains into the empty network through a large opening
# of J1 (Tests/Sewer/head_drain.inp: Qcoeff 0.6, CIRCULAR 1 m, steps of
# 5 s), which draws more in some SWMM steps than the cell of J1T holds: the
# cell gives what it holds, and the rest waits as its debt, paid from the
# water that flows back into it. The volume returned plus the volume not
# yet added to the cell must equal the net volume out of the outfalls, and
# the water balance must close.
flume_add_regtest(sewer_head_drain NPROCS 1
    INPUTS ${sw_dir}/inputs_head_geyser
    ARGS flume.sewer.inp_file=${sw_dir}/head_drain.inp
         flume.sewer.nodes_file=${sw_dir}/nodes_head_geyser.txt
         flume.init.surface_elevation=0.05
    CHECK ${check_sw} head --drain)
# One step of that lake: the outfall flow of the cell of J1 and J1T bounds
# the step, against the closed-form root of the rate-limited cubic.
flume_add_regtest(sewer_head_first_step NPROCS 1
    INPUTS ${sw_dir}/inputs_head_geyser
    ARGS flume.sewer.inp_file=${sw_dir}/head_drain.inp
         flume.sewer.nodes_file=${sw_dir}/nodes_head_geyser.txt
         flume.init.surface_elevation=0.05 flume.max_step=1 flume.plot_int=1
    CHECK ${check_sw} first-step 0.05 ${sw_dir}/nodes_head_geyser.txt)
# An outfall on the surface below the bed of its cell stops the run.
flume_add_abort_test(abort_sewer_exchange_head_outfall_below_bed
    EXPECT "outfall J1T has its invert at [^ ]+ m, below the bed of its cell"
    ARGS ${sw_dir}/inputs_head_geyser flume.sewer.inp_file=${sw_dir}/bad/head_outfall_below_bed.inp
         flume.sewer.nodes_file=${sw_dir}/nodes_head_geyser.txt)
# Continued from the checkpoint of step 2000 on 3 ranks: the outfall flows,
# the inlet limits and the net outfall volume come from the checkpoint, and
# the plotfiles must be those of sewer_head_geyser to the last bit.
flume_add_restart_test(sewer_head_restart_np1_np3 REFERENCE sewer_head_geyser
    INPUTS ${sw_dir}/inputs_head_geyser
    FIRST_NPROCS 1 RESTART_NPROCS 3
    FIRST_ARGS ${sw_geyser} flume.check_int=2000 flume.max_step=2500
    RESTART_ARGS ${sw_geyser} flume.restart=chk02000
    CHECK_ARGS --gauges 0 --rewound --balance-rtol 1e-14)
# The log sewer_exchange.txt of that run, restarted where it ran (its lines
# after the checkpoint dropped, then appended to), is that of
# sewer_head_geyser byte for byte.
if(TEST sewer_head_restart_np1_np3)
    add_test(NAME sewer_head_restart_log
        COMMAND ${CMAKE_COMMAND} -E compare_files
                ${FLUME_TEST_RUN_DIR}/sewer_head_restart_np1_np3/sewer_exchange.txt
                ${FLUME_TEST_RUN_DIR}/sewer_head_geyser/sewer_exchange.txt)
    set_tests_properties(sewer_head_restart_np1_np3 PROPERTIES
        FIXTURES_SETUP sewer_head_restart_np1_np3)
    set_tests_properties(sewer_head_restart_log PROPERTIES LABELS regression
        FIXTURES_REQUIRED "sewer_head_restart_np1_np3;sewer_head_geyser")
endif()
# Continued from the checkpoint of step 2000 of sewer_head_geyser to the
# end on 2 ranks, in a directory of its own: the volumes it prints, with
# the net volume out of the outfalls that the checkpoint keeps, must be
# those of sewer_head_geyser to the digits printed.
flume_add_regtest(sewer_head_restart_summary_np2 NPROCS 2
    INPUTS ${sw_dir}/inputs_head_geyser
    ARGS ${sw_geyser} flume.restart=${FLUME_TEST_RUN_DIR}/sewer_head_geyser/chk02000
    OUTPUT "FLUME: drainage network: replayed [0-9]+ SWMM step\\(s\\)"
    CHECK ${check_sw} head-restart ${FLUME_TEST_RUN_DIR}/sewer_head_geyser)
if(TEST sewer_head_restart_summary_np2)
    set_tests_properties(sewer_head_restart_summary_np2 PROPERTIES FIXTURES_REQUIRED sewer_head_geyser)
endif()
# The same junction with no inlet (Tests/Sewer/inputs_head_no_inlet): the
# outfall J1T alone couples the network. The flow of J1T must follow the
# orifice law as in sewer_head_geyser, nothing may be taken into the network
# and nothing drained, and the volumes must match the water balance and the
# log. It writes a checkpoint at step 2000 for the restart tests below.
set(sw_no_inlet ${sw_dir}/inputs_head_no_inlet)
flume_add_regtest(sewer_head_no_inlet NPROCS 1
    INPUTS ${sw_no_inlet}
    ARGS ${sw_geyser} flume.check_int=2000 amrex.parmparse.verbose=1
    OUTPUT "FLUME: drainage network: 1 outfall\\(s\\) coupled by head: J1T"
    NO_OUTPUT "[Uu]nused"
    CHECK ${check_sw} head --orifice 0.167 0.5 --inlet none)
if(TEST sewer_head_no_inlet)
    set_tests_properties(sewer_head_no_inlet PROPERTIES FIXTURES_SETUP sewer_head_no_inlet)
endif()
# Continued from the checkpoint of step 2000 on 3 ranks, with no inlet: the
# replay of SWMM and the outfall flows come from the checkpoint alone, and
# the plotfiles must be those of sewer_head_no_inlet to the last bit.
flume_add_restart_test(sewer_head_no_inlet_restart_np1_np3 REFERENCE sewer_head_no_inlet
    INPUTS ${sw_no_inlet}
    FIRST_NPROCS 1 RESTART_NPROCS 3
    FIRST_ARGS ${sw_geyser} flume.check_int=2000 flume.max_step=2500
    RESTART_ARGS ${sw_geyser} flume.restart=chk02000
    CHECK_ARGS --gauges 0 --rewound --balance-rtol 1e-14)
# Continued from the checkpoint of step 2000 of sewer_head_no_inlet to the
# end on 2 ranks: the volumes it prints must be those of sewer_head_no_inlet
# to the digits printed.
flume_add_regtest(sewer_head_no_inlet_restart_summary_np2 NPROCS 2
    INPUTS ${sw_no_inlet}
    ARGS ${sw_geyser} flume.restart=${FLUME_TEST_RUN_DIR}/sewer_head_no_inlet/chk02000
    OUTPUT "FLUME: drainage network: replayed [0-9]+ SWMM step\\(s\\)"
    CHECK ${check_sw} head-restart ${FLUME_TEST_RUN_DIR}/sewer_head_no_inlet)
if(TEST sewer_head_no_inlet_restart_summary_np2)
    set_tests_properties(sewer_head_no_inlet_restart_summary_np2 PROPERTIES
        FIXTURES_REQUIRED sewer_head_no_inlet)
endif()
# An inlet that names no node, with exchange by head (the inlet of
# inputs_head_geyser, given with no flume.drains.g.node): it drains its cell,
# and its water leaves the run as in overflow; it limits nothing and is not
# coupled. J1T alone couples the network, and the checks are those above,
# with more than 1 m3 drained.
flume_add_regtest(sewer_head_inlet_no_node NPROCS 1
    INPUTS ${sw_no_inlet}
    ARGS ${sw_geyser} flume.drains.names=g flume.drains.g.location=8.5\ 8.5
         flume.drains.g.perimeter=2.0 flume.drains.g.area=0.1 amrex.parmparse.verbose=1
    OUTPUT "2 node\\(s\\) on the surface, 0 coupled inlet cell\\(s\\)"
    NO_OUTPUT "[Uu]nused"
    CHECK ${check_sw} head --orifice 0.167 0.5 --inlet no-node)
# With flume.sewer.exchange = overflow an outfall of the nodes file that no
# inlet names is not coupled (Tests/Sewer/nodes_pipe_outfall.txt lists O1 of
# pipe.inp): the run names it, and every value of every plotfile is that of
# sewer_surcharge to the last bit (SWMM never gives an outfall an overflow,
# so this holds by SWMM's design; the new part is the line printed).
flume_add_regtest(sewer_surcharge_outfall_listed NPROCS 1
    INPUTS ${sw_dir}/inputs_surcharge
    ARGS flume.sewer.inp_file=${sw_dir}/pipe.inp
         flume.sewer.nodes_file=${sw_dir}/nodes_pipe_outfall.txt
    OUTPUT "FLUME: drainage network: 1 outfall\\(s\\) of flume\\.sewer\\.nodes_file not coupled \\([^)]*\\): O1"
    CHECK ${check_same} --compare ${FLUME_TEST_RUN_DIR}/sewer_surcharge)
if(TEST sewer_surcharge_outfall_listed)
    set_tests_properties(sewer_surcharge_outfall_listed PROPERTIES FIXTURES_REQUIRED sewer_surcharge)
endif()
# The same with the inlet into O1: O1 takes the inlet's water, and the run
# does not name it as not coupled; nothing returns, and the water balance
# closes (Tests/run_case.py).
flume_add_regtest(sewer_surcharge_inlet_into_outfall NPROCS 1
    INPUTS ${sw_dir}/inputs_surcharge
    ARGS flume.sewer.inp_file=${sw_dir}/pipe.inp
         flume.sewer.nodes_file=${sw_dir}/nodes_pipe_outfall.txt
         flume.drains.grate.node=O1 flume.max_step=2000
    OUTPUT "FLUME: sewer node O1 in cell \\(8, 24\\), 1 inlet cell\\(s\\)"
    NO_OUTPUT "not coupled"
    CHECK ${CMAKE_COMMAND} -E true)

# --- Aborts: each check names its input -------------------------------------
set(sw_in ${sw_dir}/inputs_surcharge)
set(swn "flume\\.sewer\\.nodes_file \\([^)]*\\)")
set(swi "flume\\.sewer\\.inp_file \\([^)]*\\)")
function(sw_abort name expect)
    flume_add_abort_test(${name} EXPECT "${expect}" ARGS ${sw_in} ${ARGN})
endfunction()
function(sw_nodes name file expect)
    sw_abort(${name} "${expect}" flume.sewer.inp_file=${sw_dir}/pipe.inp
             flume.sewer.nodes_file=${sw_dir}/bad/${file} ${ARGN})
endfunction()
function(sw_inp name file expect)
    sw_abort(${name} "${expect}" flume.sewer.inp_file=${sw_dir}/bad/${file}
             flume.sewer.nodes_file=${sw_dir}/nodes_pipe.txt ${ARGN})
endfunction()
sw_nodes(abort_sewer_nodes_missing no_such_file.txt "${swn}: the file cannot be opened")
sw_nodes(abort_sewer_nodes_empty nodes_empty.txt "${swn}: the file holds no node")
sw_nodes(abort_sewer_nodes_items nodes_items.txt
    "${swn}, line 2: a line holds a node name, its x and its y in m; it holds 2 item\\(s\\)")
sw_nodes(abort_sewer_nodes_twice nodes_twice.txt "${swn}, line 2: node J1 is listed twice")
sw_nodes(abort_sewer_nodes_nan nodes_nan.txt "${swn}, line 1: y must be a finite number; it is \"nan\"")
sw_nodes(abort_sewer_nodes_hex nodes_hex.txt "${swn}, line 1: x must be a finite number; it is \"0x18\"")
sw_nodes(abort_sewer_nodes_long_word nodes_long_word.txt
    "${swn}, line 1: y must be a finite number; it is \"metres__metres__metres__metres__metres__\\.\\.\\.\" \\(200 characters\\)")
sw_nodes(abort_sewer_nodes_outside nodes_outside.txt
    "${swn}, line 1: node J1 must be inside the domain: from 0 to 32 in y \\(flume\\.prob_lo and flume\\.prob_hi\\); it is 32\\.5")
sw_nodes(abort_sewer_nodes_same_cell nodes_same_cell.txt
    "${swn}: nodes J1 and O1 are both in cell \\(24, 24\\): a cell holds one node")
# The same at UTM scale: (500024.5, 4700010.2) and (500024.5, 4700010.8) m
# are both in cell (24, 10) of 1 m. The file's coordinates are taken in
# double: rounded to single precision first, O1 would move to cell (24, 11).
sw_nodes(abort_sewer_nodes_utm_same_cell nodes_utm_same_cell.txt
    "${swn}: nodes J1 and O1 are both in cell \\(24, 10\\): a cell holds one node"
    flume.prob_lo=500000\ 4700000 flume.prob_hi=500032\ 4700032
    flume.drains.grate.location=500008.5\ 4700008.5)
sw_nodes(abort_sewer_node_not_in_network nodes_unknown.txt
    "${swn} lists node J9, which is not in the network of [^ ]*pipe\\.inp")
sw_nodes(abort_sewer_inlet_node_unlisted nodes_k1.txt
    "flume\\.drains\\.grate\\.node is J1, which flume\\.sewer\\.nodes_file \\([^)]*\\) does not list")
# A node in a building cell: cell (12, 30) of the streets of
# Tests/Raster/inputs_streets.
sw_nodes(abort_sewer_node_building nodes_building.txt
    "${swn} puts node J1 in a building cell \\(12, 30\\) \\(flume\\.buildings\\.file\\)"
    flume.n_cell=40\ 40 flume.prob_hi=40\ 40
    flume.buildings.file=${CMAKE_CURRENT_SOURCE_DIR}/Raster/streets_heights.asc)
sw_inp(abort_sewer_inp_missing no_such_file.inp "${swi}: the file cannot be opened")
sw_inp(abort_sewer_inp_cfs pipe_cfs.inp "${swi}: FLOW_UNITS must be CMS \\(m3/s\\), the units of FLUME")
sw_inp(abort_sewer_inp_ponding pipe_ponding.inp "${swi}: ALLOW_PONDING must be NO")
sw_inp(abort_sewer_inp_inlet_usage pipe_inlet_usage.inp
    "${swi}, line 4[0-9]: the section \\[INLET_USAGE\\] uses SWMM's own street inlets")
sw_inp(abort_sewer_inp_events pipe_events.inp
    "${swi}: the section \\[EVENTS\\] limits routing to 1 event\\(s\\); between events SWMM does not route")
sw_inp(abort_sewer_inp_error pipe_bad_node.inp "${swi}: .*ERROR.*\\(see sewer\\.rpt\\)")
sw_inp(abort_sewer_inp_short pipe_short.inp
    "flume\\.stop_time, 1800 s, is after the end of the SWMM run of flume\\.sewer\\.inp_file \\([^)]*\\), 600 s from the start at 0 s")
# The SWMM run ends at 600 s and the run, with no stop time, goes on: the
# deck of ${rok} with water 0.1 m deep and 1000 steps.
flume_add_abort_test(abort_sewer_run_ended
    EXPECT "The SWMM run of flume\\.sewer\\.inp_file \\([^)]*\\) ends at 600 s, and the run goes on"
    ARGS ${rok} flume.init.surface_elevation=0.1 flume.max_step=1000
         flume.drains.names=g flume.drains.g.location=12\ 12 flume.drains.g.perimeter=1
         flume.drains.g.area=0.1 flume.drains.g.node=J1
         flume.sewer.inp_file=${sw_dir}/bad/pipe_short.inp
         flume.sewer.nodes_file=${sw_dir}/nodes_pipe.txt)
# Two keys that name one file, also through "." or "..": on copies in the
# build tree, so that a run that misses it writes over copies only.
set(sw_copy ${CMAKE_CURRENT_BINARY_DIR}/sewer_files)
file(MAKE_DIRECTORY ${sw_copy}/sub)
configure_file(${sw_dir}/pipe.inp ${sw_copy}/pipe.inp COPYONLY)
configure_file(${sw_dir}/nodes_pipe.txt ${sw_copy}/nodes_pipe.txt COPYONLY)
set(sw_pipe_copy flume.sewer.inp_file=${sw_copy}/pipe.inp
                 flume.sewer.nodes_file=${sw_copy}/nodes_pipe.txt)
sw_abort(abort_sewer_same_files
    "flume\\.sewer\\.inp_file and flume\\.sewer\\.report_file name one file, [^ ]*pipe\\.inp: SWMM would write over it"
    ${sw_pipe_copy} flume.sewer.report_file=${sw_copy}/sub/../pipe.inp)
sw_abort(abort_sewer_same_files_output_nodes
    "flume\\.sewer\\.nodes_file and flume\\.sewer\\.output_file name one file, [^ ]*nodes_pipe\\.txt: SWMM would write over it"
    ${sw_pipe_copy} flume.sewer.output_file=${sw_copy}/./nodes_pipe.txt)
sw_abort(abort_sewer_same_files_inp_nodes
    "flume\\.sewer\\.inp_file and flume\\.sewer\\.nodes_file name one file, [^ ]*pipe\\.inp: they are two files of their own"
    flume.sewer.inp_file=${sw_copy}/pipe.inp flume.sewer.nodes_file=${sw_copy}/pipe.inp)
sw_abort(abort_sewer_exchange_value "flume\\.sewer\\.exchange must be overflow or head; it is weir"
    ${sw_pipe} flume.sewer.exchange=weir)
sw_abort(abort_sewer_exchange_head_kinwave
    "flume\\.sewer\\.exchange = head needs FLOW_ROUTING DYNWAVE in ${swi}"
    ${sw_pipe} flume.sewer.exchange=head)
flume_add_abort_test(abort_sewer_exchange_head_inlet_outfall
    EXPECT "flume\\.drains\\.grate\\.node is O1, an outfall: with flume\\.sewer\\.exchange = head"
    ARGS ${sw_dir}/inputs_head_lake ${sw_lake} flume.drains.grate.node=O1)
sw_abort(abort_sewer_no_nodes_file "flume\\.sewer\\.inp_file needs flume\\.sewer\\.nodes_file"
    flume.sewer.inp_file=${sw_dir}/pipe.inp)
sw_abort(abort_sewer_drains_node_empty
    "flume\\.drains\\.grate\\.node must not be empty: the name of a node in flume\\.sewer\\.nodes_file"
    ${sw_pipe} "flume.drains.grate.node=\"\"")
# The decks below have no network, or no inlet with a node (${rok}, the
# deck of Tests/CMakeLists.txt with no drains).
set(sw_g flume.drains.names=g flume.drains.g.location=12\ 12 flume.drains.g.perimeter=1
         flume.drains.g.area=0.1)
flume_add_abort_test(abort_sewer_no_inlet_node
    EXPECT "flume\\.sewer\\.inp_file is given, but no inlet names a node"
    ARGS ${rok} ${sw_pipe} ${sw_g})
# With exchange by head an outfall of the nodes file couples the network too,
# so the check above is left for later; with no inlet and no outfall listed
# (J1 and J3 of tree_dynwave.inp are junctions) nothing couples it.
flume_add_abort_test(abort_sewer_exchange_head_nothing_coupled
    EXPECT "flume\\.sewer\\.exchange = head, but no inlet names a node and no node of flume\\.sewer\\.nodes_file \\([^)]*nodes_tree\\.txt\\) is an outfall of [^ ]*tree_dynwave\\.inp: nothing couples the network to the surface; list an outfall in the nodes file or set flume\\.drains\\.<name>\\.node"
    ARGS ${rok} flume.sewer.inp_file=${sw_dir}/tree_dynwave.inp
         flume.sewer.nodes_file=${sw_dir}/nodes_tree.txt flume.sewer.exchange=head)
flume_add_abort_test(abort_sewer_node_without_network
    EXPECT "flume\\.drains\\.g\\.node is read only with flume\\.sewer\\.inp_file"
    ARGS ${rok} ${sw_g} flume.drains.g.node=J1)
foreach(k nodes_file report_file output_file)
    flume_add_abort_test(abort_sewer_key_without_network_${k}
        EXPECT "flume\\.sewer\\.${k} is read only with flume\\.sewer\\.inp_file"
        ARGS ${rok} flume.sewer.${k}=f.txt)
endforeach()
flume_add_abort_test(abort_sewer_key_without_network_exchange
    EXPECT "flume\\.sewer\\.exchange is read only with flume\\.sewer\\.inp_file"
    ARGS ${rok} flume.sewer.exchange=head)

# A restart with another network or other node cells stops.
set(sw_chk flume.restart=${FLUME_TEST_RUN_DIR}/sewer_surcharge/chk08000)
rs_abort(abort_restart_sewer_inp sewer_surcharge
    EXPECT "its drainage network differs from that of the inputs"
    ARGS ${sw_in} ${sw_chk} flume.sewer.inp_file=${sw_dir}/bad/pipe_retitled.inp
         flume.sewer.nodes_file=${sw_dir}/nodes_pipe.txt)
rs_abort(abort_restart_sewer_node_moved sewer_surcharge
    EXPECT "its drainage network differs from that of the inputs"
    ARGS ${sw_in} ${sw_chk} flume.sewer.inp_file=${sw_dir}/pipe.inp
         flume.sewer.nodes_file=${sw_dir}/bad/nodes_moved.txt)
# A restart with another flume.sewer.exchange stops and names the key: an
# overflow checkpoint continued by head, and a head checkpoint continued by
# overflow (J1 alone in its cell, as overflow needs).
rs_abort(abort_restart_sewer_exchange_head sewer_tree_dynwave
    EXPECT "flume\\.sewer\\.exchange = overflow, and the inputs give head"
    ARGS ${sw_dir}/inputs_tree flume.restart=${FLUME_TEST_RUN_DIR}/sewer_tree_dynwave/chk02000
         flume.sewer.inp_file=${sw_dir}/tree_dynwave.inp flume.sewer.nodes_file=${sw_dir}/nodes_tree.txt
         flume.drains.st.file=${sw_dir}/inlets_tree.txt flume.sewer.exchange=head)
rs_abort(abort_restart_sewer_exchange_overflow sewer_head_geyser
    EXPECT "flume\\.sewer\\.exchange = head, and the inputs give overflow"
    ARGS ${sw_dir}/inputs_head_geyser flume.restart=${FLUME_TEST_RUN_DIR}/sewer_head_geyser/chk02000
         flume.sewer.inp_file=${sw_dir}/head_geyser.inp flume.sewer.nodes_file=${sw_dir}/nodes_pipe.txt
         flume.sewer.exchange=overflow)
# The inlets of name st sent their water to J3, and now to J1: the volumes
# given to each node would no longer match what its inlets took.
rs_abort(abort_restart_sewer_inlet_node_changed sewer_tree
    EXPECT "its drainage network differs from that of the inputs"
    ARGS ${sw_dir}/inputs_tree flume.restart=${FLUME_TEST_RUN_DIR}/sewer_tree/chk02000
         ${sw_tree} flume.drains.st.node=J1)
# A later flume.stop_time than the end of the SWMM run (1800 s) stops at the
# restart, not when the run reaches 1800 s.
rs_abort(abort_restart_sewer_stop_time sewer_surcharge
    EXPECT "flume\\.stop_time, 2000 s, is after the end of the SWMM run"
    ARGS ${sw_in} ${sw_chk} ${sw_pipe} flume.stop_time=2000)

# Every test of this file also has the label swmm (ctest -L swmm).
get_directory_property(sw_all TESTS)
foreach(t IN LISTS sw_all)
    if(t MATCHES "sewer")
        get_test_property(${t} LABELS sw_labels)
        set_tests_properties(${t} PROPERTIES LABELS "swmm;${sw_labels}")
    endif()
endforeach()
