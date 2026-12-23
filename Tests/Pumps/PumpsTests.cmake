# ---------------------------------------------------------------------------
# Pumps (flume.pumps.*; Tests/Pumps/README.md). Included from
# Tests/CMakeLists.txt, which defines the functions, after
# Tests/Restart/RestartTests.cmake, which defines flume_add_restart_test,
# ${check_rs} and rs_abort.
#
# Tests/Pumps/check_pumps.py checks the water of the two basins of
# inputs_basins and the pump columns of the water balance against closed
# forms. Every run also closes its water balance to round-off (run_case.py).
# ---------------------------------------------------------------------------
set(pu_dir ${CMAKE_CURRENT_SOURCE_DIR}/Pumps)
set(pu_deck ${pu_dir}/inputs_basins)
set(pu_bed flume.bed.file=${pu_dir}/bed_basins.asc)
# Pump p: from cell (2, 3) of the low basin, to cell (13, 5) of the high one.
set(pu_in flume.pumps.names=p "flume.pumps.p.intake=2.5 3.5")
set(pu_p ${pu_in} "flume.pumps.p.outlet=13.5 5.5")
set(check_pu ${Python3_EXECUTABLE} ${pu_dir}/check_pumps.py basins)

# --- A fixed rate: Q t from one basin to the other ---------------------------
# 0.05 m3/s for 200 s from cell (2, 3) of the low basin to cell (13, 5) of
# the high one, on another box and, on 3 ranks, another rank: 10 m3, so the
# basins hold 144 - 10 and 40 + 10 m3 and both columns read 10 m3, within
# 1e-12 (the run: 9e-14 m3 of 184).
foreach(np 1 3)
    flume_add_regtest(pumps_fixed_np${np} NPROCS ${np}
        INPUTS ${pu_deck}
        ARGS ${pu_bed} ${pu_p} flume.pumps.p.rate=0.05
        OUTPUT "FLUME: pump p: 0\\.05 m3/s from cell \\(2, 3\\), at \\(2\\.5, 3\\.5\\) m, to cell \\(13, 5\\), at \\(13\\.5, 5\\.5\\) m\n"
        CHECK ${check_pu} volumes --low 134 --high 50 --pumped p=10 --returned p=10)
endforeach()
# The same pump the other way: from the high basin to the low one.
flume_add_regtest(pumps_fixed_down_np2 NPROCS 2
    INPUTS ${pu_deck}
    ARGS ${pu_bed} flume.pumps.names=p flume.pumps.p.rate=0.05 "flume.pumps.p.intake=13.5 5.5"
         "flume.pumps.p.outlet=2.5 3.5"
    CHECK ${check_pu} volumes --low 154 --high 30 --pumped p=10 --returned p=10)
# Without an outlet the water leaves the domain: the low basin loses 10 m3,
# the high one keeps its 40, and the balance has the column pumped_p alone.
foreach(np 1 2)
    flume_add_regtest(pumps_out_np${np} NPROCS ${np}
        INPUTS ${pu_deck}
        ARGS ${pu_bed} ${pu_in} flume.pumps.p.rate=0.05
        OUTPUT "from cell \\(2, 3\\), at \\(2\\.5, 3\\.5\\) m, out of the domain\nFLUME: sources: pump_p\n"
        CHECK ${check_pu} volumes --low 134 --high 40 --pumped p=10)
endforeach()
# A rate of 0 is allowed and moves nothing. The columns read 0, not -0, on
# one rank and on two (check_pumps.py reads the text).
flume_add_regtest(pumps_rate_zero NPROCS 1
    INPUTS ${pu_deck}
    ARGS ${pu_bed} ${pu_p} flume.pumps.p.rate=0 flume.stop_time=20
    CHECK ${check_pu} volumes --low 144 --high 40 --pumped p=0 --returned p=0)
# An intake on the dry ridge, cell (9, 2): the pump finds no water, and the
# two basins stay as they are.
flume_add_regtest(pumps_dry_intake NPROCS 2
    INPUTS ${pu_deck}
    ARGS ${pu_bed} flume.pumps.names=p flume.pumps.p.rate=0.05 "flume.pumps.p.intake=9.5 2.5"
         "flume.pumps.p.outlet=13.5 5.5" flume.stop_time=20
    CHECK ${check_pu} volumes --low 144 --high 40 --pumped p=0 --returned p=0)

# --- Two pumps: the order of flume.pumps.names -------------------------------
# Pump a lifts 0.05 m3/s from the low basin to the dry ridge cell (9, 2), and
# pump b takes 0.05 m3/s from that cell out of the domain. In the order
# "a b", b finds each step the water a has just brought and takes it all: the
# ridge stays dry, the high basin keeps its 40 m3, and b has pumped the 10 m3
# of a.
foreach(np 1 2)
    flume_add_regtest(pumps_chain_np${np} NPROCS ${np}
        INPUTS ${pu_deck}
        ARGS ${pu_bed} "flume.pumps.names=a b" flume.pumps.a.rate=0.05
             "flume.pumps.a.intake=2.5 3.5" "flume.pumps.a.outlet=9.5 2.5"
             flume.pumps.b.rate=0.05 "flume.pumps.b.intake=9.5 2.5"
        OUTPUT "FLUME: sources: pump_a, pump_a_return, pump_b\n"
        CHECK ${check_pu} volumes --low 134 --high 40 --pumped a=10 b=10 --returned a=10)
endforeach()

# --- A curve: the level difference against its closed form -------------------
# curve_linear.txt: 0.05 m3/s at no lift, falling in a straight line to 0 at
# 1 m, in two pieces. The basins start level, so the level difference
# follows H = 1 - exp(-k t), k = 0.05 (1/72 + 1/40) = 1.944e-3 1/s; the run
# goes to 1000 s (H = 0.857 m) and each of its 5 plotfiles after the first
# agrees within 0.003 m (the run: 8.1e-4 m; the pump reads the levels of its
# two cells, which its own water draws down and raises, README.md).
flume_add_regtest(pumps_curve_np4 NPROCS 4
    INPUTS ${pu_deck}
    ARGS ${pu_bed} ${pu_p} flume.pumps.p.file=${pu_dir}/curve_linear.txt flume.stop_time=1000
         flume.plot_int=4000
    OUTPUT "FLUME: pump p: curve from [^\n]*curve_linear\\.txt, 3 entries, up to 0\\.05 m3/s from cell"
    CHECK ${check_pu} curve --q0 0.05 --shutoff 1)

# A curve that ends above 0 (curve_floor.txt: 0.05 m3/s at no lift, a
# straight line to 0.02 m3/s at 0.5 m): above its last level difference the
# pump keeps the last discharge. With k = 1/72 + 1/40 1/m2 the level
# difference reaches 0.5 m at t1 = ln(2.5) / (0.06 k) = 392.70 s, after
# 0.5 / k = 12.857 m3; then 0.02 m3/s to 1000 s: 25.0032 m3 (the run: 24.982,
# the pump reading the levels of its own two cells), within 0.055 m3.
foreach(np 1 2)
    flume_add_regtest(pumps_curve_floor_np${np} NPROCS ${np}
        INPUTS ${pu_deck}
        ARGS ${pu_bed} ${pu_p} flume.pumps.p.file=${pu_dir}/curve_floor.txt flume.stop_time=1000
        OUTPUT "FLUME: pump p: curve from [^\n]*curve_floor\\.txt, 2 entries, up to 0\\.05 m3/s"
        CHECK ${check_pu} volumes --low 118.9967777 --high 65.0032223 --pumped p=25.0032223
              --returned p=25.0032223 --rtol 0.0003)
endforeach()

# A curve of one entry is a constant discharge: curve_constant.txt holds
# 0.05 m3/s, and the run is that of the fixed rate.
flume_add_regtest(pumps_curve_constant NPROCS 1
    INPUTS ${pu_deck}
    ARGS ${pu_bed} ${pu_p} flume.pumps.p.file=${pu_dir}/curve_constant.txt
    OUTPUT "curve_constant\\.txt, 1 entries, up to 0\\.05 m3/s"
    CHECK ${check_pu} volumes --low 134 --high 50 --pumped p=10 --returned p=10)

# --- On and off levels -------------------------------------------------------
# An inflow of 0.004 m3/s feeds the low basin, and a pump of 0.01 m3/s
# starts at the level 2.05 m of its intake and stops at 2.0 m. From the
# level 2.0 m: on after 0.05 x 72 / 0.004 = 900 s, off 0.05 x 72 / 0.006 =
# 600 s later, and again at 2400 and 3000 s. The switch times are read from
# the column pumped_p: the first on, and then each time from one switch to
# the next (600 s on, 900 s off), agree within 0.005 of the closed form plus
# the 2.2 s of two lines (the run: on at 900.1 and 2395.4 s, off at 1498.3
# and 2993.6 s; the pump stops early by the drawdown of its own cell, which
# does not go to 0 with the step, README.md), and while on the column grows
# at 0.01 m3/s. Checkpoints at steps 20000 (the pump is on) and 40000 (off),
# for the restart tests.
set(pu_sw ${pu_bed} flume.pumps.p.rate=0.01 flume.pumps.p.on_level=2.05
              flume.pumps.p.off_level=2.0 flume.inflows.names=feed
              "flume.inflows.feed.location=7.5 1.5"
              flume.inflows.feed.file=${pu_dir}/hydrograph_feed.txt flume.stop_time=3300
              flume.log_int=20 flume.plot_int=10000 flume.plot_file=plt flume.check_int=20000)
set(pu_switch ${pu_sw} ${pu_p})
# In single precision the depths round at each of the 60000 steps (the run
# ends with 0.04 m3 more than the feed gave), and the times between two
# switches are 0.3 to 1 % short: the check allows 2 %.
set(pu_switch_rtol "")
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(pu_switch_rtol --rtol 0.02)
endif()
foreach(np 1 2)
    flume_add_regtest(pumps_switch_np${np} NPROCS ${np}
        INPUTS ${pu_deck}
        ARGS ${pu_switch}
        OUTPUT "FLUME: pump p: on at [89][0-9][0-9]\\.[0-9]+ s, level 2\\.0[45][0-9]* m\n"
        CHECK ${Python3_EXECUTABLE} ${pu_dir}/check_pumps.py plt switch --pump p --rate 0.01
              --feed 0.004 --on-level 2.05 --off-level 2.0 ${pu_switch_rtol})
    if(TEST pumps_switch_np${np})
        set_tests_properties(pumps_switch_np${np} PROPERTIES FIXTURES_SETUP pumps_switch_np${np})
    endif()
endforeach()

# --- Restart -----------------------------------------------------------------
# A restart from the checkpoint at step 20000, where the pump is on and the
# level of its intake lies between the off and the on level (so the inputs
# and the state alone do not say whether it runs), gives every plotfile to
# the last bit and, on the same ranks, the log byte for byte; on 3 ranks the
# log agrees to 1e-14 of each column. The restart prints the state of the
# switch. From the checkpoint at step 40000 the pump is off, between the two
# levels again.
flume_add_restart_test(pumps_restart_np1 REFERENCE pumps_switch_np1
    INPUTS ${pu_deck}
    FIRST_NPROCS 1 RESTART_NPROCS 1
    FIRST_ARGS ${pu_switch} flume.max_step=20500
    RESTART_ARGS ${pu_switch} flume.restart=chk20000
    CHECK_ARGS --gauges 2 --rewound)
flume_add_restart_test(pumps_restart_off_np2 REFERENCE pumps_switch_np2
    INPUTS ${pu_deck}
    FIRST_NPROCS 2 RESTART_NPROCS 2
    FIRST_ARGS ${pu_switch} flume.max_step=40500
    RESTART_ARGS ${pu_switch} flume.restart=chk40000
    CHECK_ARGS --gauges 2 --rewound)
flume_add_restart_test(pumps_restart_np2 REFERENCE pumps_switch_np2
    INPUTS ${pu_deck}
    FIRST_NPROCS 2 RESTART_NPROCS 2
    FIRST_ARGS ${pu_switch} flume.max_step=20500
    RESTART_ARGS ${pu_switch} flume.restart=chk20000
    CHECK_ARGS --gauges 2 --rewound)
flume_add_restart_test(pumps_restart_np2_np3 REFERENCE pumps_switch_np2
    INPUTS ${pu_deck}
    FIRST_NPROCS 2 RESTART_NPROCS 3
    FIRST_ARGS ${pu_switch} flume.max_step=20500
    RESTART_ARGS ${pu_switch} flume.restart=chk20000
    CHECK_ARGS --gauges 2 --rewound --balance-rtol 1e-14)
# A restart with the intake or the outlet in another cell stops: the totals
# belong to the cells of the pump. Without the outlet the list of sources
# differs (no pump_p_return), and the restart stops at that.
set(pu_chk flume.restart=${FLUME_TEST_RUN_DIR}/pumps_switch_np2/chk20000)
rs_abort(abort_pumps_restart_moved pumps_switch_np2
    EXPECT "its pump p:2:3:13:5 differs from that of the inputs [(]p:3:3:13:5[)]"
    ARGS ${pu_deck} ${pu_switch} ${pu_chk} "flume.pumps.p.intake=3.5 3.5")
rs_abort(abort_pumps_restart_outlet_moved pumps_switch_np2
    EXPECT "its pump p:2:3:13:5 differs from that of the inputs [(]p:2:3:14:5[)]"
    ARGS ${pu_deck} ${pu_switch} ${pu_chk} "flume.pumps.p.outlet=14.5 5.5")
rs_abort(abort_pumps_restart_no_outlet pumps_switch_np2
    EXPECT "its sources [(]inflow_feed pump_p pump_p_return[)] differ from those of the inputs [(]inflow_feed pump_p[)]"
    ARGS ${pu_deck} ${pu_sw} ${pu_in} ${pu_chk})

# A pump that had no on and off levels and has them at the restart is off,
# as at the start of a run, whatever the level. The first part: 0.05 m3/s in
# steps of 0.05 s (flume.max_dt), 5 m3 by the checkpoint at step 2000, to
# 110 s. The restart, run by check_pumps.py in the same directory, gives the
# pump an on level of 3 m, which the water at 2 m does not reach: the columns
# stay at 5 m3 to 200 s, and the restart says the pump is off.
set(pu_chk_run ${pu_bed} ${pu_p} flume.pumps.p.rate=0.05 flume.max_dt=0.05)
flume_launcher(pu_launcher 1)
flume_add_regtest(pumps_restart_levels NPROCS 1
    INPUTS ${pu_deck}
    ARGS ${pu_chk_run} flume.check_int=2000 flume.stop_time=110
    CHECK ${check_pu} restart --low 139 --high 45 --pumped p=5 --returned p=5
          --expect "FLUME: pump p: off at the restart \\(the checkpoint has no on and off levels\\)\n"
          --restart ${pu_launcher} $<TARGET_FILE:flume> ${pu_deck} ${pu_chk_run}
                flume.pumps.p.on_level=3 flume.pumps.p.off_level=1.5 flume.restart=chk02000
                ${FLUME_TEST_ARGS})

# --- An intake that runs dry -------------------------------------------------
# 0.5 m3/s would move 300 m3 in 600 s; the low basin holds 144. The pump
# moves 0.5 m3/s while the basin is deep (the lines before 150 s), then
# what reaches its cell: 143.85 m3 by 600 s, no depth below 0, and the high
# basin holds 40 m3 plus the column.
foreach(np 1 2)
    flume_add_regtest(pumps_runs_dry_np${np} NPROCS ${np}
        INPUTS ${pu_deck}
        ARGS ${pu_bed} ${pu_p} flume.pumps.p.rate=0.5 flume.stop_time=600 flume.log_int=200
        CHECK ${check_pu} dry --pump p --rate 0.5 --least 143.5)
endforeach()

# --- The level of the intake includes its bed --------------------------------
# The pump takes from the high basin (bed at 1 m, 1 m deep, level 2 m), on
# at 1.5 m and off at 1.2 m: it starts in the first step and stops when the
# basin is 0.2 m deep, 32 m3 later. Read as depths the two levels would leave
# it off for the whole run. The level is that of the intake cell, which the
# pump draws below the basin, so it stops a little early (the run: 31.79 m3,
# at 635.9 s; 31.75 m3 with a step 8 times smaller); within 0.37 m3.
flume_add_regtest(pumps_switch_bed_np2 NPROCS 2
    INPUTS ${pu_deck}
    ARGS ${pu_bed} flume.pumps.names=p "flume.pumps.p.intake=13.5 5.5" "flume.pumps.p.outlet=2.5 3.5"
         flume.pumps.p.rate=0.05 flume.pumps.p.on_level=1.5 flume.pumps.p.off_level=1.2
         flume.stop_time=800
    OUTPUT "FLUME: pump p: off at 63[0-9]\\.[0-9]+ s, level 1\\.(19|20)[0-9]* m\n"
    CHECK ${check_pu} volumes --low 176 --high 8 --pumped p=32 --returned p=32 --rtol 0.002)

# --- One step in a uniform stream: the discharge and the time step -----------
# inputs_stream: water 1 m deep moving at 1 m/s, periodic. After one step
# the intake cell (2, 3) has lost Q dt / A and kept its velocity, the outlet
# cell (5, 5), in another box, has gained it with the discharge it had, the
# other cells are as they were, and the step is the root of the cubic of the
# rain-limited step with the rate Q / A of the outlet (0.0599 s; 0.0688 s
# without the pump's rate).
set(pu_stream ${pu_dir}/inputs_stream)
set(check_st ${Python3_EXECUTABLE} ${pu_dir}/check_pumps.py stream stream --pump p)
foreach(np 1 2)
    flume_add_regtest(pumps_stream_np${np} NPROCS ${np}
        INPUTS ${pu_stream}
        ARGS ${pu_in} "flume.pumps.p.outlet=5.5 5.5" flume.pumps.p.rate=0.5
        CHECK ${check_st} --rate 0.5 --intake 2 3 --outlet 5 5)
endforeach()
# A pump without an outlet that asks for more than its cell holds (5 m3/s
# from 0.1 m3 over a step of 0.168 s): the cell is left with no water and no
# discharge, and the column reads the 0.1 m3 it held.
foreach(np 1 2)
    flume_add_regtest(pumps_stream_empty_np${np} NPROCS ${np}
        INPUTS ${pu_stream}
        ARGS ${pu_in} flume.pumps.p.rate=5 flume.init.surface_elevation=0.1
        CHECK ${check_st} --rate 5 --intake 2 3 --depth 0.1)
endforeach()

# --- Out of service (flume.pumps.<name>.outage) ------------------------------
# The fixed pump of pumps_fixed out of service from 50 to 120 s: it runs
# 130 s of the 200, so it moves 6.5 m3, and at every line of the log its
# columns read 0.05 m3/s times the time in service so far, within 1e-12 of
# 184 m3 (a step that holds the start or the end of the span counts only
# its time in service). The run prints the span and the two times.
foreach(np 1 3)
    flume_add_regtest(pumps_outage_np${np} NPROCS ${np}
        INPUTS ${pu_deck}
        ARGS ${pu_bed} ${pu_p} flume.pumps.p.rate=0.05 "flume.pumps.p.outage=50 120"
             flume.log_int=10
        OUTPUT "to cell \\(13, 5\\), at \\(13\\.5, 5\\.5\\) m; out of service from 50 to 120 s\n[\\s\\S]*\nFLUME: pump p: out of service at 50 s\n[\\s\\S]*\nFLUME: pump p: back in service at 120 s\n"
        CHECK ${check_pu} outage --pump p --rate 0.05 --outage 50 120 --low 137.5 --high 46.5)
endforeach()
# Two spans, 20 to 40 s and 100 to 150.5 s, that do not fall on a step, on a
# pump with no outlet: 129.5 s in service, 6.475 m3 out of the domain.
flume_add_regtest(pumps_outage_two_np2 NPROCS 2
    INPUTS ${pu_deck}
    ARGS ${pu_bed} ${pu_in} flume.pumps.p.rate=0.05 "flume.pumps.p.outage=20 40 100 150.5"
         flume.log_int=10
    OUTPUT "out of the domain; out of service from 20 to 40 s, from 100 to 150\\.5 s\n"
    CHECK ${check_pu} outage --pump p --rate 0.05 --outage 20 40 100 150.5 --low 137.525
          --high 40)
# A span from the start of the run, 0 to 50 s: the run says so in its first
# step, and the pump moves 0.05 m3/s for the 150 s left, 7.5 m3.
flume_add_regtest(pumps_outage_start_np1 NPROCS 1
    INPUTS ${pu_deck}
    ARGS ${pu_bed} ${pu_p} flume.pumps.p.rate=0.05 "flume.pumps.p.outage=0 50"
         flume.log_int=10
    OUTPUT "FLUME: pump p: out of service at the start, until 50 s\n[\\s\\S]*\nFLUME: pump p: back in service at 50 s\n"
    CHECK ${check_pu} outage --pump p --rate 0.05 --outage 0 50 --low 136.5 --high 47.5)
# The switched pump of pumps_switch out of service from 800 to 1200 s. Its
# level reaches the on level 2.05 m at 900 s, inside the span: the switch
# turns on, as a float switch would (the line says until when the pump is
# out of service), and the pump moves nothing until
# 1200 s, when the level is 2.0 + 0.004 x 1200 / 72 = 2.0667 m. It then
# runs at 0.01 m3/s, the column 0.01 (t - 1200) m3 to round-off, until the
# level falls back to 2.0 m 0.0667 x 72 / 0.006 = 800 s later, at 2000 s
# (the run: on at 900.1 s, off at 1998.1 s, early by the drawdown of its
# own cell, as in pumps_switch; in single precision 894.8 and 2001.2 s, so
# the output is matched within 1 %). Checkpoint at step 20000, inside the span with the pump
# on, for the restart tests.
set(pu_sw_out ${pu_switch} "flume.pumps.p.outage=800 1200")
flume_add_regtest(pumps_outage_switch_np2 NPROCS 2
    INPUTS ${pu_deck}
    ARGS ${pu_sw_out}
    OUTPUT "FLUME: pump p: out of service at 800 s\n[\\s\\S]*\nFLUME: pump p: on at (8[89]|9[01])[0-9]\\.[0-9]+ s, level 2\\.05[0-9]* m \\(out of service until 1200 s\\)\n[\\s\\S]*\nFLUME: pump p: back in service at 1200 s\n[\\s\\S]*\nFLUME: pump p: off at (19[89]|20[01])[0-9]\\.[0-9]+ s, level (1\\.99|2\\.00)[0-9]* m\n"
    CHECK ${Python3_EXECUTABLE} ${pu_dir}/check_pumps.py plt outage --pump p --rate 0.01
          --outage 800 1200 --on 900 --until 1980)
if(TEST pumps_outage_switch_np2)
    set_tests_properties(pumps_outage_switch_np2 PROPERTIES FIXTURES_SETUP pumps_outage_switch_np2)
endif()
# A restart from step 20000, out of service with the switch on: the pump
# comes back in service at 1200 s and runs, every plotfile to the last bit,
# on the same ranks and on 3.
flume_add_restart_test(pumps_outage_restart_np2 REFERENCE pumps_outage_switch_np2
    INPUTS ${pu_deck}
    FIRST_NPROCS 2 RESTART_NPROCS 2
    FIRST_ARGS ${pu_sw_out} flume.max_step=20500
    RESTART_ARGS ${pu_sw_out} flume.restart=chk20000
    CHECK_ARGS --gauges 2 --rewound)
flume_add_restart_test(pumps_outage_restart_np2_np3 REFERENCE pumps_outage_switch_np2
    INPUTS ${pu_deck}
    FIRST_NPROCS 2 RESTART_NPROCS 3
    FIRST_ARGS ${pu_sw_out} flume.max_step=20500
    RESTART_ARGS ${pu_sw_out} flume.restart=chk20000
    CHECK_ARGS --gauges 2 --rewound --balance-rtol 1e-14)

# --- Inputs that abort -------------------------------------------------------
set(pu_none ${pu_deck} ${pu_bed})
set(pu_base ${pu_none} ${pu_p})
flume_add_abort_test(abort_pumps_name
    EXPECT "flume\\.pumps\\.names: a name may hold only letters, digits and _; it is \"p-1\""
    ARGS ${pu_none} flume.pumps.names=p-1)
flume_add_abort_test(abort_pumps_name_twice
    EXPECT "flume\\.pumps\\.names lists p twice"
    ARGS ${pu_none} "flume.pumps.names=p p" "flume.pumps.p.intake=2.5 3.5" flume.pumps.p.rate=0.05)
flume_add_abort_test(abort_pumps_name_return
    EXPECT "flume\\.pumps\\.names: a name must not end in _return [^\n]*; it is \"p_return\""
    ARGS ${pu_none} flume.pumps.names=p_return "flume.pumps.p_return.intake=2.5 3.5"
         flume.pumps.p_return.rate=0.05)
flume_add_abort_test(abort_pumps_missing_intake
    EXPECT "flume\\.pumps\\.names lists q, which needs flume\\.pumps\\.q\\.intake"
    ARGS ${pu_none} flume.pumps.names=q flume.pumps.q.rate=0.05)
flume_add_abort_test(abort_pumps_intake_count
    EXPECT "flume\\.pumps\\.p\\.intake needs exactly 2 values \\(x and y\\); it has 3"
    ARGS ${pu_none} flume.pumps.names=p flume.pumps.p.rate=0.05 "flume.pumps.p.intake=2.5 3.5 1")
flume_add_abort_test(abort_pumps_intake_outside
    EXPECT "flume\\.pumps\\.p\\.intake must be inside the domain: from 0 to 16 in x [^\n]*; it is 16\\.5"
    ARGS ${pu_none} flume.pumps.names=p flume.pumps.p.rate=0.05 "flume.pumps.p.intake=16.5 3.5")
flume_add_abort_test(abort_pumps_outlet_outside
    EXPECT "flume\\.pumps\\.p\\.outlet must be inside the domain: from 0 to 8 in y [^\n]*; it is -0\\.5"
    ARGS ${pu_none} ${pu_in} flume.pumps.p.rate=0.05 "flume.pumps.p.outlet=13.5 -0.5")
flume_add_abort_test(abort_pumps_outlet_not_finite
    EXPECT "flume\\.pumps\\.p\\.outlet must be finite in x and y"
    ARGS ${pu_none} ${pu_in} flume.pumps.p.rate=0.05 "flume.pumps.p.outlet=13.5 inf")
flume_add_abort_test(abort_pumps_missing_rate
    EXPECT "flume\\.pumps\\.names lists p, which needs flume\\.pumps\\.p\\.rate \\(m3/s\\) or flume\\.pumps\\.p\\.file"
    ARGS ${pu_base})
flume_add_abort_test(abort_pumps_rate_and_file
    EXPECT "flume\\.pumps\\.p\\.rate and flume\\.pumps\\.p\\.file cannot both be given"
    ARGS ${pu_base} flume.pumps.p.rate=0.05 flume.pumps.p.file=${pu_dir}/curve_linear.txt)
flume_add_abort_test(abort_pumps_rate_negative
    EXPECT "flume\\.pumps\\.p\\.rate must be >= 0 \\(m3/s\\); it is -0\\.5(?![\\w.])"
    ARGS ${pu_base} flume.pumps.p.rate=-0.5)
flume_add_abort_test(abort_pumps_rate_not_finite
    EXPECT "flume\\.pumps\\.p\\.rate must be finite"
    ARGS ${pu_base} flume.pumps.p.rate=nan)
flume_add_abort_test(abort_pumps_file_empty
    EXPECT "flume\\.pumps\\.p\\.file must not be empty: the name of a pump curve file"
    ARGS ${pu_base} "flume.pumps.p.file=\"\"")
flume_add_abort_test(abort_pumps_file_no_outlet
    EXPECT "flume\\.pumps\\.p\\.file gives the discharge against the level difference between the outlet and the intake, so it needs flume\\.pumps\\.p\\.outlet"
    ARGS ${pu_none} ${pu_in} flume.pumps.p.file=${pu_dir}/curve_linear.txt)
flume_add_abort_test(abort_pumps_file_missing
    EXPECT "flume\\.pumps\\.p\\.file \\([^\n]*no_such_curve\\.txt\\): the file cannot be opened"
    ARGS ${pu_base} flume.pumps.p.file=${pu_dir}/no_such_curve.txt)
flume_add_abort_test(abort_pumps_curve_rising
    EXPECT "flume\\.pumps\\.p\\.file \\([^\n]*curve_rising\\.txt\\): the discharge must not increase with the level difference: entry 2 \\(0\\.0[23][0-9]* m3/s at 0\\.5 m\\) is above entry 1"
    ARGS ${pu_base} flume.pumps.p.file=${pu_dir}/bad/curve_rising.txt)
flume_add_abort_test(abort_pumps_curve_negative
    EXPECT "flume\\.pumps\\.p\\.file \\([^\n]*curve_negative\\.txt\\), line 3: the discharge must be >= 0 m3/s; it is -0\\.01"
    ARGS ${pu_base} flume.pumps.p.file=${pu_dir}/bad/curve_negative.txt)
flume_add_abort_test(abort_pumps_curve_repeated
    EXPECT "flume\\.pumps\\.p\\.file \\([^\n]*curve_repeated\\.txt\\), line 3: the level difference must be above the level difference of the entry before"
    ARGS ${pu_base} flume.pumps.p.file=${pu_dir}/bad/curve_repeated.txt)
flume_add_abort_test(abort_pumps_on_without_off
    EXPECT "flume\\.pumps\\.p\\.on_level and flume\\.pumps\\.p\\.off_level must be given together [^\n]*; only flume\\.pumps\\.p\\.on_level is given"
    ARGS ${pu_base} flume.pumps.p.rate=0.05 flume.pumps.p.on_level=2.05)
flume_add_abort_test(abort_pumps_off_without_on
    EXPECT "only flume\\.pumps\\.p\\.off_level is given"
    ARGS ${pu_base} flume.pumps.p.rate=0.05 flume.pumps.p.off_level=2.0)
flume_add_abort_test(abort_pumps_off_not_below_on
    EXPECT "flume\\.pumps\\.p\\.off_level must be below flume\\.pumps\\.p\\.on_level; they are 2\\.5 and 2\\.5(?![\\w.])"
    ARGS ${pu_base} flume.pumps.p.rate=0.05 flume.pumps.p.on_level=2.5
         flume.pumps.p.off_level=2.5)
flume_add_abort_test(abort_pumps_off_above_on
    EXPECT "flume\\.pumps\\.p\\.off_level must be below flume\\.pumps\\.p\\.on_level; they are 2\\.5 and 2\\.25(?![\\w.])"
    ARGS ${pu_base} flume.pumps.p.rate=0.05 flume.pumps.p.on_level=2.25
         flume.pumps.p.off_level=2.5)
flume_add_abort_test(abort_pumps_on_not_finite
    EXPECT "flume\\.pumps\\.p\\.on_level must be finite"
    ARGS ${pu_base} flume.pumps.p.rate=0.05 flume.pumps.p.on_level=inf
         flume.pumps.p.off_level=2.0)
# The levels are surface elevations: the intake cell (13, 5) has its bed at
# 1 m, and an off level of 0.5 m, a depth, would never stop the pump.
flume_add_abort_test(abort_pumps_off_below_bed
    EXPECT "flume\\.pumps\\.p\\.off_level must be at or above the bed of the intake cell \\(13, 5\\), 1 m: the on and off levels are surface elevations, not depths; it is 0\\.5(?![\\w.])"
    ARGS ${pu_none} flume.pumps.names=p "flume.pumps.p.intake=13.5 5.5"
         "flume.pumps.p.outlet=2.5 3.5" flume.pumps.p.rate=0.05 flume.pumps.p.on_level=0.75
         flume.pumps.p.off_level=0.5)
# The number just below the bed of 1 m in the build's precision: the message
# shows every digit, and does not say that 1 m is below 1 m.
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(pu_below 0.99999994)
else()
    set(pu_below 0.99999999999999989)
endif()
string(REPLACE "." "\\." pu_below_re "${pu_below}")
flume_add_abort_test(abort_pumps_off_just_below_bed
    EXPECT "\\(13, 5\\), 1 m: the on and off levels are surface elevations, not depths; it is ${pu_below_re}(?![\\w.])"
    ARGS ${pu_none} flume.pumps.names=p "flume.pumps.p.intake=13.5 5.5"
         "flume.pumps.p.outlet=2.5 3.5" flume.pumps.p.rate=0.05 flume.pumps.p.on_level=1.5
         flume.pumps.p.off_level=${pu_below})
flume_add_abort_test(abort_pumps_rate_count
    EXPECT "flume\\.pumps\\.p\\.rate"
    ARGS ${pu_base} "flume.pumps.p.rate=0.05 0.06")
flume_add_abort_test(abort_pumps_outlet_count
    EXPECT "flume\\.pumps\\.p\\.outlet needs exactly 2 values \\(x and y\\); it has 1"
    ARGS ${pu_none} ${pu_in} flume.pumps.p.rate=0.05 flume.pumps.p.outlet=13.5)
flume_add_abort_test(abort_pumps_curve_empty
    EXPECT "flume\\.pumps\\.p\\.file \\([^\n]*curve_empty\\.txt\\)"
    ARGS ${pu_base} flume.pumps.p.file=${pu_dir}/bad/curve_empty.txt)
flume_add_abort_test(abort_pumps_same_cell
    EXPECT "flume\\.pumps\\.p\\.outlet is in the cell of flume\\.pumps\\.p\\.intake, \\(2, 3\\)"
    ARGS ${pu_none} ${pu_in} flume.pumps.p.rate=0.05 "flume.pumps.p.outlet=2.9 3.1")
flume_add_abort_test(abort_pumps_intake_in_building
    EXPECT "flume\\.pumps\\.p\\.intake puts pump p in a building cell \\(4, 5\\) \\(flume\\.buildings\\.file\\)"
    ARGS ${pu_none} flume.buildings.file=${pu_dir}/buildings_block.asc flume.pumps.names=p
         flume.pumps.p.rate=0.05 "flume.pumps.p.intake=4.5 5.5" "flume.pumps.p.outlet=13.5 5.5")
flume_add_abort_test(abort_pumps_outlet_in_building
    EXPECT "flume\\.pumps\\.p\\.outlet puts pump p in a building cell \\(13, 2\\) \\(flume\\.buildings\\.file\\)"
    ARGS ${pu_none} ${pu_in} flume.buildings.file=${pu_dir}/buildings_block.asc
         flume.pumps.p.rate=0.05 "flume.pumps.p.outlet=13.5 2.5")
# A key of a pump that flume.pumps.names does not list is unknown, as are a
# misspelled key of a listed pump and a pump key without flume.pumps.names.
flume_add_abort_test(abort_pumps_unlisted
    EXPECT "Unknown key\\(s\\) in the flume namespace: flume\\.pumps\\.q\\.rate = "
    ARGS ${pu_base} flume.pumps.p.rate=0.05 flume.pumps.q.rate=0.05)
flume_add_abort_test(abort_pumps_unknown_key
    EXPECT "Unknown key\\(s\\) in the flume namespace: flume\\.pumps\\.p\\.rat = "
    ARGS ${pu_base} flume.pumps.p.rate=0.05 flume.pumps.p.rat=0.05)
flume_add_abort_test(abort_pumps_no_names
    EXPECT "Unknown key\\(s\\) in the flume namespace: flume\\.pumps\\.p\\.intake = 2\\.5 3\\.5; flume\\.pumps\\.p\\.rate = "
    ARGS ${pu_none} "flume.pumps.p.intake=2.5 3.5" flume.pumps.p.rate=0.05)
# A pump moves water that is there: on a dry domain (inputs_stream with no
# water, no stop time) its rate does not set the time step, and the run
# stops as it does without the pump.
flume_add_abort_test(abort_pumps_dry_domain
    EXPECT "No cell has a wave speed above zero [^\n]* so nothing sets the time step: set flume\\.stop_time or flume\\.max_dt"
    ARGS ${pu_stream} ${pu_in} "flume.pumps.p.outlet=5.5 5.5" flume.pumps.p.rate=0.5
         flume.init.surface_elevation=0 "flume.init.velocity=0 0")
# The spans out of service: pairs, finite, >= 0, strictly increasing.
flume_add_abort_test(abort_pumps_outage_one
    EXPECT "flume\\.pumps\\.p\\.outage needs pairs of a start and an end time \\(s\\): an even number of values, at least 2; it has 1"
    ARGS ${pu_base} flume.pumps.p.rate=0.05 flume.pumps.p.outage=50)
flume_add_abort_test(abort_pumps_outage_odd
    EXPECT "flume\\.pumps\\.p\\.outage needs pairs [^\n]*; it has 3"
    ARGS ${pu_base} flume.pumps.p.rate=0.05 "flume.pumps.p.outage=50 60 70")
flume_add_abort_test(abort_pumps_outage_not_finite
    EXPECT "flume\\.pumps\\.p\\.outage must be finite; value 2 is inf"
    ARGS ${pu_base} flume.pumps.p.rate=0.05 "flume.pumps.p.outage=50 inf")
flume_add_abort_test(abort_pumps_outage_negative
    EXPECT "flume\\.pumps\\.p\\.outage must be >= 0 \\(s\\); value 1 is -10"
    ARGS ${pu_base} flume.pumps.p.rate=0.05 "flume.pumps.p.outage=-10 60")
flume_add_abort_test(abort_pumps_outage_empty_span
    EXPECT "flume\\.pumps\\.p\\.outage must be strictly increasing [^\n]*; value 2 is 50, after 50"
    ARGS ${pu_base} flume.pumps.p.rate=0.05 "flume.pumps.p.outage=50 50")
flume_add_abort_test(abort_pumps_outage_overlap
    EXPECT "flume\\.pumps\\.p\\.outage must be strictly increasing [^\n]*; value 3 is 90, after 100"
    ARGS ${pu_base} flume.pumps.p.rate=0.05 "flume.pumps.p.outage=50 100 90 120")
