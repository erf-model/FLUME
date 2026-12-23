# ---------------------------------------------------------------------------
# Culverts (flume.culverts.*; Tests/Culverts/README.md). Included from
# Tests/CMakeLists.txt, which defines the functions, after
# Tests/Restart/RestartTests.cmake, which defines flume_add_restart_test,
# ${check_rs} and rs_abort.
#
# Tests/Culverts/check_culverts.py checks the water of the two basins of
# inputs_basins and the culvert columns of the water balance against closed
# forms. Every run also closes its water balance to round-off (run_case.py).
# ---------------------------------------------------------------------------
set(cu_dir ${CMAKE_CURRENT_SOURCE_DIR}/Culverts)
set(cu_deck ${cu_dir}/inputs_basins)
set(cu_bed flume.bed.file=${cu_dir}/bed_basins.asc)
# Culvert c: between cell (2, 3) of the low basin and cell (13, 5) of the
# high one.
set(cu_ends flume.culverts.names=c "flume.culverts.c.end1=2.5 3.5"
            "flume.culverts.c.end2=13.5 5.5")
set(check_cu ${Python3_EXECUTABLE} ${cu_dir}/check_culverts.py basins)
# The runs the restart tests compare with write plt?????, the name
# Tests/Restart/check_restart.py looks for.
set(check_cu_plt ${Python3_EXECUTABLE} ${cu_dir}/check_culverts.py plt)

# --- One step: the discharge law, case by case -------------------------------
# The basins start still, at the level LOW (flume.init.surface_elevation) and
# HIGH (flume.init.dam_surface_elevation), so the first step of the culvert
# sees exactly these levels. check_culverts.py evaluates the law from them
# and the step: the cell of the higher end has lost Q dt / A, the other has
# gained it, every other cell is as it was, to 1e-12. For the first five the
# discharge is also pinned to a number worked out by hand from the formula
# of the case (C = 0.8, g = 9.81 m/s2):
#   free        C B (2/3)^(3/2) sqrt(g) H^(3/2), H = 0.6 m             0.126778168 m3/s
#   drowned     C B T sqrt(2 g (H - T)), H = 2 m, T = 1.8 m             0.570501758
#   full_free   C B D sqrt(2 g (H - D)), H = 1 m, D = 0.2 m             0.126778168
#   full_under  C B D sqrt(2 g dE), dE = 1 m, D = 0.1 m                 0.070871151
#   up          C B T sqrt(2 g (H - T)), H = 2 m, T = 1.5 m             0.751702069
#   name          Z    D    B    LOW  HIGH  case
#   free          2.5  1    0.2  2    3.1   critical flow, outlet above the tail water
#   drowned       1    5    0.2  2.8  3     tail water above 2/3 of the head
#   full_free     2.5  0.2  0.2  2    3.5   full barrel, outlet above the tail water
#   full_under    1    0.1  0.2  2    3     full barrel, both ends under water
#   up            1    5    0.2  3    2.5   from the low basin to the high one
#   half          1    1    500  2    3     more than half the level difference: the two cells level
#   floor         2.9  1    500  2    3     more than the head: the higher cell at the floor
#   empty         1    5    500  0    1.05  the floor on the bed, onto a dry bed: the higher cell left with no water
#   under_floor   3.5  1    0.2  2    3     both levels under the floor: nothing moves
#   level         1    1    0.2  2    2     equal levels: nothing moves
function(cu_step name z d b low high q)
    set(expect)
    if(NOT q STREQUAL "-")
        set(expect --expect-q ${q})
    endif()
    foreach(np ${ARGN})
        flume_add_regtest(culverts_step_${name}_np${np} NPROCS ${np}
            INPUTS ${cu_deck}
            ARGS ${cu_bed} ${cu_ends} flume.culverts.c.width=${b} flume.culverts.c.height=${d}
                 flume.culverts.c.invert=${z} flume.culverts.c.discharge_coefficient=0.8
                 flume.init.surface_elevation=${low} flume.init.dam_surface_elevation=${high}
                 flume.max_step=1 flume.plot_int=1 flume.log_int=1
            CHECK ${check_cu} step --name c --width ${b} --height ${d} --coefficient 0.8
                  --invert ${z} --low-level ${low} --high-level ${high} --end1 2 3 --end2 13 5
                  ${expect})
    endforeach()
endfunction()
cu_step(free        2.5 1   0.2 2   3.1  0.126778168 1 2)
cu_step(drowned     1   5   0.2 2.8 3    0.570501758 1 2)
cu_step(full_free   2.5 0.2 0.2 2   3.5  0.126778168 1 2)
cu_step(full_under  1   0.1 0.2 2   3    0.070871151 1 2)
cu_step(up          1   5   0.2 3   2.5  0.751702069 1 2)
cu_step(half        1   1   500 2   3    - 1 2)
cu_step(floor       2.9 1   500 2   3    - 1 2)
cu_step(empty       1   5   500 0   1.05 - 1 2)
cu_step(under_floor 3.5 1   0.2 2   3    - 1)
cu_step(level       1   1   0.2 2   2    - 1)

# --- A flap gate at end 2: one step each way ---------------------------------
# flume.culverts.c.flap_gate = 1. End 1 is in the low basin, end 2 in the
# high one. gate_shut: the levels of drowned (the high basin above), so the
# gate shuts and no cell changes. gate_open: the levels of up (the low basin
# above), so water passes from end 1 to end 2 at the discharge of up,
# 0.751702069 m3/s, as without the gate: the open tests pin that the gate
# does not block the forward direction, the shut tests that it blocks the
# other. Proved 2026-11-30 against mutants
# of Culvert::apply: with the gate test removed, gate_shut fails; with the
# gate on the first end (from == 0), gate_shut and gate_open fail; with the
# gate on in every culvert, 35 of the other culvert tests fail.
function(cu_gate name z d b low high q)
    set(expect)
    if(NOT q STREQUAL "-")
        set(expect --expect-q ${q})
    endif()
    foreach(np ${ARGN})
        flume_add_regtest(culverts_${name}_np${np} NPROCS ${np}
            INPUTS ${cu_deck}
            ARGS ${cu_bed} ${cu_ends} flume.culverts.c.width=${b} flume.culverts.c.height=${d}
                 flume.culverts.c.invert=${z} flume.culverts.c.discharge_coefficient=0.8
                 flume.culverts.c.flap_gate=1
                 flume.init.surface_elevation=${low} flume.init.dam_surface_elevation=${high}
                 flume.max_step=1 flume.plot_int=1 flume.log_int=1
            OUTPUT "\\(13\\.5, 5\\.5\\) m, flap gate at the second end: from the first to the second only\n"
            CHECK ${check_cu} step --name c --width ${b} --height ${d} --coefficient 0.8
                  --invert ${z} --low-level ${low} --high-level ${high} --end1 2 3 --end2 13 5
                  --flap-gate ${expect})
    endforeach()
endfunction()
cu_gate(gate_shut 1 5 0.2 2.8 3   - 1 2)
cu_gate(gate_open 1 5 0.2 3   2.5 0.751702069 1 2)

# --- One step in moving water: the momentum of the two cells -----------------
# inputs_stream: water 2 m deep beside water 1 m deep, all of it moving at
# 1 m/s in x and 0.5 m/s in y. A culvert 0.5 m wide and 5 m high with its
# floor on the bed, from cell (24, 3) to cell (8, 5), and from cell (8, 5)
# as end 1: the higher cell loses Q dt / A and keeps its velocity, the lower
# cell gains it and keeps its discharges, the cells around are unchanged.
# Q = C B (2 H / 3) sqrt(2 g H / 3) with H = 2 m: 1.928868407 m3/s.
foreach(np 1 3)
    flume_add_regtest(culverts_stream_np${np} NPROCS ${np}
        INPUTS ${cu_dir}/inputs_stream
        ARGS flume.culverts.names=c "flume.culverts.c.end1=24.5 3.5"
             "flume.culverts.c.end2=8.5 5.5" flume.culverts.c.width=0.5
             flume.culverts.c.height=5 flume.culverts.c.invert=0
             flume.culverts.c.discharge_coefficient=0.8
        CHECK ${Python3_EXECUTABLE} ${cu_dir}/check_culverts.py stream stream --width 0.5
              --height 5 --coefficient 0.8 --invert 0 --velocity 1 0.5 --up 24 3 --down 8 5
              --expect-q 1.928868407)
endforeach()
flume_add_regtest(culverts_stream_up_np2 NPROCS 2
    INPUTS ${cu_dir}/inputs_stream
    ARGS flume.culverts.names=c "flume.culverts.c.end1=8.5 5.5"
         "flume.culverts.c.end2=24.5 3.5" flume.culverts.c.width=0.5
         flume.culverts.c.height=5 flume.culverts.c.invert=0
         flume.culverts.c.discharge_coefficient=0.8
    CHECK ${Python3_EXECUTABLE} ${cu_dir}/check_culverts.py stream stream --width 0.5
          --height 5 --coefficient 0.8 --invert 0 --velocity 1 0.5 --up 24 3 --down 8 5
          --expect-q 1.928868407)

# --- Both ends under water: the orifice closed form --------------------------
# A barrel 0.2 m wide and 0.1 m high with its floor at 1 m, coefficient 0.8,
# between the low basin at 2 m and the high basin at 3 m: both ends stay
# under water, so Q = C B D sqrt(2 g dE) and sqrt(dE) falls in a straight
# line, to 0 at 725.66 s. Each of the 8 plotfiles after the first agrees
# within 0.002 of the first level difference (the run: 9.6e-4; the culvert
# reads the levels of its two cells, which its own water draws down and
# raises, README.md). The 9.6e-4 belongs to this barrel at second order with
# flume.cfl = 0.5: it grows with the barrel and moves with the step and the
# order, so a change of the deck moves it without a change of the code. Checkpoint at step 5000 (265 s) for the restart tests.
set(cu_small ${cu_bed} ${cu_ends} flume.culverts.c.width=0.2 flume.culverts.c.height=0.1
             flume.culverts.c.invert=1.0 flume.culverts.c.discharge_coefficient=0.8)
set(cu_orifice ${cu_small} flume.init.dam_surface_elevation=3.0 flume.stop_time=800
               flume.plot_int=2000 flume.check_int=5000 flume.plot_file=plt)
foreach(np 1 2 3)
    flume_add_regtest(culverts_orifice_np${np} NPROCS ${np}
        INPUTS ${cu_deck}
        ARGS ${cu_orifice}
        OUTPUT "FLUME: culvert c: 0\\.2 m wide, 0\\.1 m high, floor at 1 m, coefficient 0\\.8, between cell \\(2, 3\\), at \\(2\\.5, 3\\.5\\) m, and cell \\(13, 5\\), at \\(13\\.5, 5\\.5\\) m\nFLUME: sources: culvert_c, culvert_c_end2\n"
        CHECK ${check_cu_plt} orifice --width 0.2 --height 0.1 --coefficient 0.8 --low-level 2
              --high-level 3 --rtol 0.002)
    if(TEST culverts_orifice_np${np})
        set_tests_properties(culverts_orifice_np${np} PROPERTIES
                             FIXTURES_SETUP culverts_orifice_np${np})
    endif()
endforeach()
# The same run to its end: the basins level at 2 + 25.714 / 72 m, the low
# one 25.714 m3 = 1 / (1/72 + 1/40) fuller, and the column of end 1 reads
# that gain (within 1e-6 of 224 m3: the basins still move by 1e-8 m).
# Double precision only: in single precision the basins stop 1.4e-6 m apart
# and the culvert keeps levelling its two cells by a few last digits per
# step, so the column grows past the gain of the basin (README.md).
if(NOT FLUME_PRECISION STREQUAL "SINGLE")
    flume_add_regtest(culverts_orifice_end_np2 NPROCS 2
        INPUTS ${cu_deck}
        ARGS ${cu_orifice} flume.stop_time=1000
        CHECK ${check_cu_plt} volumes --low 169.7142857 --high 54.2857143 --end1 c=25.7142857
              --rtol 1e-6)
endif()
# The other way: the low basin at 3 m, the high one at 2.5 m. The same
# closed form with dE(0) = 0.5 m; the levels meet at 513.1 s.
flume_add_regtest(culverts_orifice_up_np2 NPROCS 2
    INPUTS ${cu_deck}
    ARGS ${cu_small} flume.init.surface_elevation=3.0 flume.init.dam_surface_elevation=2.5
         flume.stop_time=600 flume.plot_int=2000
    CHECK ${check_cu} orifice --width 0.2 --height 0.1 --coefficient 0.8 --low-level 3
          --high-level 2.5 --rtol 0.002)
# Two equal culverts, c and d, between other cells of the two basins: twice
# the discharge, so the levels meet at 362.8 s.
foreach(np 1 2)
    flume_add_regtest(culverts_pair_np${np} NPROCS ${np}
        INPUTS ${cu_deck}
        ARGS ${cu_small} "flume.culverts.names=c d" "flume.culverts.d.end1=14.5 2.5"
             "flume.culverts.d.end2=5.5 6.5" flume.culverts.d.width=0.2
             flume.culverts.d.height=0.1 flume.culverts.d.invert=1.0
             flume.culverts.d.discharge_coefficient=0.8
             flume.init.dam_surface_elevation=3.0 flume.stop_time=400 flume.plot_int=1500
        OUTPUT "FLUME: sources: culvert_c, culvert_c_end2, culvert_d, culvert_d_end2\n"
        CHECK ${check_cu} orifice --width 0.2 --height 0.1 --coefficient 0.8 --low-level 2
              --high-level 3 --count 2 --rtol 0.002)
endforeach()

# Two culverts with one cell, (2, 3), in common, and a pump of rate 0 on the
# same two cells as culvert c: the pump acts first, then the culverts in the
# order of flume.culverts.names; d takes from what c left. The closed form of
# two culverts holds within 0.004 (the shared cell holds the mound of both).
flume_add_regtest(culverts_shared_np3 NPROCS 3
    INPUTS ${cu_deck}
    ARGS ${cu_small} "flume.culverts.names=c d" "flume.culverts.d.end1=14.5 2.5"
         "flume.culverts.d.end2=2.5 3.5" flume.culverts.d.width=0.2
         flume.culverts.d.height=0.1 flume.culverts.d.invert=1.0
         flume.culverts.d.discharge_coefficient=0.8
         flume.pumps.names=p "flume.pumps.p.intake=2.5 3.5" "flume.pumps.p.outlet=13.5 5.5"
         flume.pumps.p.rate=0
         flume.init.dam_surface_elevation=3.0 flume.stop_time=400 flume.plot_int=1500
    OUTPUT "FLUME: sources: pump_p, pump_p_return, culvert_c, culvert_c_end2, culvert_d, culvert_d_end2\n"
    CHECK ${check_cu} orifice --width 0.2 --height 0.1 --coefficient 0.8 --low-level 2
          --high-level 3 --count 2 --rtol 0.004)

# --- A flap gate over a whole run --------------------------------------------
# The orifice runs with flume.culverts.c.flap_gate = 1. With the high basin
# (end 2) above, the gate stays shut: after 800 s the basins hold what they
# held at the start, 72 x 2 = 144 m3 and 40 x 2 = 80 m3, and the column of
# end 1 is 0, to round-off. With the low basin (end 1) above, the gate is
# open and the levels follow the orifice closed form of orifice_up; once
# they meet, at 513.1 s, nothing moves back; the gate then opens and shuts
# with the small seiches of the basins, and small volumes still pass forward
# (2.4e-6 m3 to 800 s, inside the bound). At 800 s the basins are level
# at 316 / 112 m: 203.142857 m3 and 72.857143 m3, end 1 has lost 12.857143 m3.
# Proved 2026-11-30: with the gate test removed from Culvert::apply the
# shut runs fail; with the gate on the first end the open runs fail.
foreach(np 1 2)
    flume_add_regtest(culverts_gate_shut_run_np${np} NPROCS ${np}
        INPUTS ${cu_deck}
        ARGS ${cu_small} flume.culverts.c.flap_gate=1 flume.init.dam_surface_elevation=3.0
             flume.stop_time=800 flume.plot_int=2000
        CHECK ${check_cu} volumes --low 144 --high 80 --end1 c=0)
endforeach()
flume_add_regtest(culverts_gate_open_run_np2 NPROCS 2
    INPUTS ${cu_deck}
    ARGS ${cu_small} flume.culverts.c.flap_gate=1 flume.init.surface_elevation=3.0
         flume.init.dam_surface_elevation=2.5 flume.stop_time=600 flume.plot_int=2000
    CHECK ${check_cu} orifice --width 0.2 --height 0.1 --coefficient 0.8 --low-level 3
          --high-level 2.5 --rtol 0.002)
set(cu_gate_open ${cu_small} flume.culverts.c.flap_gate=1 flume.init.surface_elevation=3.0
                 flume.init.dam_surface_elevation=2.5 flume.stop_time=800
                 flume.plot_int=2000 flume.check_int=5000 flume.plot_file=plt)
# The gated run to its end: the basins level at 2.8214 m. In single
# precision they stop 1.9e-6 m apart, and from the time the levels meet
# (513 s) to the end the culvert levels its two cells by a few last digits
# per step, as in culverts_orifice_end_np2: the column of end 1 grows past
# the gain of the basin by 5e-3 m3. The largest difference is then 213
# epsilons of the 276 m3 of water, against 1e-6 of it in double precision
# (the digits of the closed form); --rtol-eps 1024 allows 4.8 times that
# (2.3e-13 in double precision).
flume_add_regtest(culverts_gate_open_end_np3 NPROCS 3
    INPUTS ${cu_deck}
    ARGS ${cu_gate_open}
    CHECK ${check_cu_plt} volumes --low 203.1428571 --high 72.8571429 --end1 c=-12.8571429
          --rtol 1e-6 --rtol-eps 1024)
if(TEST culverts_gate_open_end_np3)
    set_tests_properties(culverts_gate_open_end_np3 PROPERTIES
                         FIXTURES_SETUP culverts_gate_open_end_np3)
endif()

# --- A discharge below the last digit of the depth ---------------------------
# A barrel 1e-14 m wide passes 3.5436e-15 m3/s under 1 m of level
# difference: 1.8e-16 m of depth in a step of 0.05 s, less than half the
# last digit of the 2 m of water in its cell. The culvert carries what a
# step rounds away to the next, so after 200 s the column of end 1 reads
# Q t = 7.087e-13 m3 within 0.1 % (the last digit of the depth is 4.4e-16 m);
# without the carry it reads 0. Double precision only: in single precision
# the same holds at 1e-7 of the depth, which the weir tests cover.
if(NOT FLUME_PRECISION STREQUAL "SINGLE")
    flume_add_regtest(culverts_small_np2 NPROCS 2
        INPUTS ${cu_deck}
        ARGS ${cu_bed} ${cu_ends} flume.culverts.c.width=1e-14 flume.culverts.c.height=0.1
             flume.culverts.c.invert=1.0 flume.culverts.c.discharge_coefficient=0.8
             flume.init.dam_surface_elevation=3.0
        CHECK ${check_cu} column --name c --value 7.0872e-13 --rtol 0.001)
endif()

# --- A free outlet: the weir closed form -------------------------------------
# The floor at 2 m, the high basin at 2.2 m and the low one at 1.2 m, a
# barrel 0.1 m wide and 1 m high: critical flow over the floor,
# Q = C B (2/3)^(3/2) sqrt(g) H^(3/2), and H^(-1/2) grows in a straight line:
# from 0.2 m to 0.0942 m at 600 s. Each plotfile agrees within 0.002 of the
# first head (the runs: 5.7e-4).
set(cu_weir ${cu_bed} ${cu_ends} flume.culverts.c.width=0.1 flume.culverts.c.height=1.0
            flume.culverts.c.invert=2.0 flume.culverts.c.discharge_coefficient=0.8
            flume.init.dam_surface_elevation=2.2 flume.stop_time=600 flume.plot_int=2000)
foreach(np 1 2)
    flume_add_regtest(culverts_weir_np${np} NPROCS ${np}
        INPUTS ${cu_deck}
        ARGS ${cu_weir} flume.init.surface_elevation=1.2
        CHECK ${check_cu} weir --width 0.1 --coefficient 0.8 --invert 2.0 --high-level 2.2 --rtol 0.002)
endforeach()
# The same onto a dry bed: the low basin holds no water at the start, and
# the head of the high basin follows the same closed form.
foreach(np 1 3)
    flume_add_regtest(culverts_weir_dry_np${np} NPROCS ${np}
        INPUTS ${cu_deck}
        ARGS ${cu_weir} flume.init.surface_elevation=0.0
        CHECK ${check_cu} weir --width 0.1 --coefficient 0.8 --invert 2.0 --high-level 2.2 --rtol 0.002)
endforeach()

# --- A barrel far larger than the cells can feed ------------------------------
# 5 m wide and 2 m high between basins 1 m apart: the law asks for more than
# half the level difference of the two cells in every step, so each step
# leaves the two cells level and the basins fill through them. No depth
# falls below 0 (checked in every plotfile), the water is kept, and at 400 s
# the basins are level within 1e-6 of 224 m3.
flume_add_regtest(culverts_large_np2 NPROCS 2
    INPUTS ${cu_deck}
    ARGS ${cu_bed} ${cu_ends} flume.culverts.c.width=5 flume.culverts.c.height=2
         flume.culverts.c.invert=1.0 flume.culverts.c.discharge_coefficient=1
         flume.init.dam_surface_elevation=3.0 flume.stop_time=400 flume.plot_int=100
         flume.friction.manning=0.03
    CHECK ${check_cu} volumes --low 169.7142857 --high 54.2857143 --end1 c=25.7142857
          --rtol 1e-6)

# --- Restart -----------------------------------------------------------------
# A restart from the checkpoint at step 5000, while the culvert flows, gives
# every plotfile to the last bit and, on the same ranks, the log byte for
# byte; on 3 ranks the log agrees to 1e-14 of each column.
flume_add_restart_test(culverts_restart_np1 REFERENCE culverts_orifice_np1
    INPUTS ${cu_deck}
    FIRST_NPROCS 1 RESTART_NPROCS 1
    FIRST_ARGS ${cu_orifice} flume.max_step=5500
    RESTART_ARGS ${cu_orifice} flume.restart=chk05000
    CHECK_ARGS --gauges 2 --rewound)
flume_add_restart_test(culverts_restart_np2 REFERENCE culverts_orifice_np2
    INPUTS ${cu_deck}
    FIRST_NPROCS 2 RESTART_NPROCS 2
    FIRST_ARGS ${cu_orifice} flume.max_step=5500
    RESTART_ARGS ${cu_orifice} flume.restart=chk05000
    CHECK_ARGS --gauges 2 --rewound)
flume_add_restart_test(culverts_restart_np2_np3 REFERENCE culverts_orifice_np2
    INPUTS ${cu_deck}
    FIRST_NPROCS 2 RESTART_NPROCS 3
    FIRST_ARGS ${cu_orifice} flume.max_step=5500
    RESTART_ARGS ${cu_orifice} flume.restart=chk05000
    CHECK_ARGS --gauges 2 --rewound --balance-rtol 1e-14)
# The same from the checkpoint at step 15000 (707 s) of the gated run of
# culverts_gate_open_end_np3, after the levels have met: the gate is shut
# in each of the 1952 steps to the end (counted 2026-11-30). The gate has
# no state of its own, so the restart gives the same bits.
flume_add_restart_test(culverts_gate_restart_np3 REFERENCE culverts_gate_open_end_np3
    INPUTS ${cu_deck}
    FIRST_NPROCS 3 RESTART_NPROCS 3
    FIRST_ARGS ${cu_gate_open} flume.max_step=15500
    RESTART_ARGS ${cu_gate_open} flume.restart=chk15000
    CHECK_ARGS --gauges 2 --rewound)
# A restart with an end in another cell stops: the totals belong to the
# cells of the culvert. Without the culvert the list of sources differs.
set(cu_chk flume.restart=${FLUME_TEST_RUN_DIR}/culverts_orifice_np2/chk05000)
rs_abort(abort_culverts_restart_moved culverts_orifice_np2
    EXPECT "its culvert c:2:3:13:5 differs from that of the inputs [(]c:3:3:13:5[)]"
    ARGS ${cu_deck} ${cu_orifice} ${cu_chk} "flume.culverts.c.end1=3.5 3.5")
rs_abort(abort_culverts_restart_end2_moved culverts_orifice_np2
    EXPECT "its culvert c:2:3:13:5 differs from that of the inputs [(]c:2:3:14:5[)]"
    ARGS ${cu_deck} ${cu_orifice} ${cu_chk} "flume.culverts.c.end2=14.5 5.5")
rs_abort(abort_culverts_restart_none culverts_orifice_np2
    EXPECT "its sources [(]culvert_c culvert_c_end2[)] differ from those of the inputs [(]none[)]"
    ARGS ${cu_deck} ${cu_bed} flume.init.dam_surface_elevation=3.0 ${cu_chk})

# --- Inputs that abort -------------------------------------------------------
set(cu_none ${cu_deck} ${cu_bed} flume.init.dam_surface_elevation=3.0)
set(cu_w flume.culverts.c.width=0.2)
set(cu_h flume.culverts.c.height=0.1)
set(cu_z flume.culverts.c.invert=1.0)
set(cu_cd flume.culverts.c.discharge_coefficient=0.8)
set(cu_e1 flume.culverts.names=c "flume.culverts.c.end1=2.5 3.5")
set(cu_e2 "flume.culverts.c.end2=13.5 5.5")
set(cu_barrel ${cu_w} ${cu_h} ${cu_z} ${cu_cd})
flume_add_abort_test(abort_culverts_name
    EXPECT "flume\\.culverts\\.names: a name may hold only letters, digits and _; it is \"c-1\""
    ARGS ${cu_none} flume.culverts.names=c-1)
flume_add_abort_test(abort_culverts_name_twice
    EXPECT "flume\\.culverts\\.names lists c twice"
    ARGS ${cu_none} ${cu_e1} ${cu_e2} ${cu_barrel} "flume.culverts.names=c c")
flume_add_abort_test(abort_culverts_name_end2
    EXPECT "flume\\.culverts\\.names: a name must not end in _end2 [^\n]*; it is \"c_end2\""
    ARGS ${cu_none} flume.culverts.names=c_end2)
flume_add_abort_test(abort_culverts_name_end1
    EXPECT "flume\\.culverts\\.names: a name must not end in _end1 [^\n]*; it is \"c_end1\""
    ARGS ${cu_none} flume.culverts.names=c_end1)
flume_add_abort_test(abort_culverts_missing_end1
    EXPECT "flume\\.culverts\\.names lists c, which needs flume\\.culverts\\.c\\.end1 \\(x y of one end of the culvert, m\\)"
    ARGS ${cu_none} flume.culverts.names=c ${cu_e2} ${cu_barrel})
flume_add_abort_test(abort_culverts_missing_end2
    EXPECT "flume\\.culverts\\.names lists c, which needs flume\\.culverts\\.c\\.end2"
    ARGS ${cu_none} ${cu_e1} ${cu_barrel})
flume_add_abort_test(abort_culverts_missing_width
    EXPECT "flume\\.culverts\\.names lists c, which needs flume\\.culverts\\.c\\.width \\(the width of the barrel, m\\)"
    ARGS ${cu_none} ${cu_e1} ${cu_e2} ${cu_h} ${cu_z} ${cu_cd})
flume_add_abort_test(abort_culverts_missing_height
    EXPECT "flume\\.culverts\\.names lists c, which needs flume\\.culverts\\.c\\.height \\(the height of the barrel, m\\)"
    ARGS ${cu_none} ${cu_e1} ${cu_e2} ${cu_w} ${cu_z} ${cu_cd})
flume_add_abort_test(abort_culverts_missing_invert
    EXPECT "flume\\.culverts\\.names lists c, which needs flume\\.culverts\\.c\\.invert \\(the elevation of the floor of the barrel, m\\)"
    ARGS ${cu_none} ${cu_e1} ${cu_e2} ${cu_w} ${cu_h} ${cu_cd})
flume_add_abort_test(abort_culverts_missing_coefficient
    EXPECT "flume\\.culverts\\.names lists c, which needs flume\\.culverts\\.c\\.discharge_coefficient \\(above 0 and at most 1; it has no default\\)"
    ARGS ${cu_none} ${cu_e1} ${cu_e2} ${cu_w} ${cu_h} ${cu_z})
flume_add_abort_test(abort_culverts_end1_count
    EXPECT "flume\\.culverts\\.c\\.end1 needs exactly 2 values \\(x and y\\); it has 3"
    ARGS ${cu_none} flume.culverts.names=c "flume.culverts.c.end1=2.5 3.5 1" ${cu_e2}
         ${cu_barrel})
flume_add_abort_test(abort_culverts_end2_count
    EXPECT "flume\\.culverts\\.c\\.end2 needs exactly 2 values \\(x and y\\); it has 1"
    ARGS ${cu_none} ${cu_e1} flume.culverts.c.end2=13.5 ${cu_barrel})
flume_add_abort_test(abort_culverts_end1_outside
    EXPECT "flume\\.culverts\\.c\\.end1 must be inside the domain: from 0 to 16 in x [^\n]*; it is 16\\.5"
    ARGS ${cu_none} flume.culverts.names=c "flume.culverts.c.end1=16.5 3.5" ${cu_e2}
         ${cu_barrel})
flume_add_abort_test(abort_culverts_end2_outside
    EXPECT "flume\\.culverts\\.c\\.end2 must be inside the domain: from 0 to 8 in y [^\n]*; it is -0\\.5"
    ARGS ${cu_none} ${cu_e1} "flume.culverts.c.end2=13.5 -0.5" ${cu_barrel})
flume_add_abort_test(abort_culverts_end2_not_finite
    EXPECT "flume\\.culverts\\.c\\.end2 must be finite in x and y"
    ARGS ${cu_none} ${cu_e1} "flume.culverts.c.end2=13.5 inf" ${cu_barrel})
flume_add_abort_test(abort_culverts_flap_gate_range
    EXPECT "flume\\.culverts\\.c\\.flap_gate must be >= 0 and <= 1; it is 2"
    ARGS ${cu_none} ${cu_e1} ${cu_e2} ${cu_barrel} flume.culverts.c.flap_gate=2)
flume_add_abort_test(abort_culverts_flap_gate_unlisted
    EXPECT "Unknown key\\(s\\) in the flume namespace: flume\\.culverts\\.d\\.flap_gate = 1(?![\\w.])"
    ARGS ${cu_none} ${cu_e1} ${cu_e2} ${cu_barrel} flume.culverts.d.flap_gate=1)
flume_add_abort_test(abort_culverts_width_zero
    EXPECT "flume\\.culverts\\.c\\.width must be > 0 \\(m\\); it is 0"
    ARGS ${cu_none} ${cu_e1} ${cu_e2} flume.culverts.c.width=0 ${cu_h} ${cu_z} ${cu_cd})
flume_add_abort_test(abort_culverts_width_not_finite
    EXPECT "flume\\.culverts\\.c\\.width must be finite"
    ARGS ${cu_none} ${cu_e1} ${cu_e2} flume.culverts.c.width=nan ${cu_h} ${cu_z} ${cu_cd})
flume_add_abort_test(abort_culverts_height_negative
    EXPECT "flume\\.culverts\\.c\\.height must be > 0 \\(m\\); it is -0\\.1"
    ARGS ${cu_none} ${cu_e1} ${cu_e2} ${cu_w} flume.culverts.c.height=-0.1 ${cu_z} ${cu_cd})
flume_add_abort_test(abort_culverts_height_count
    EXPECT "flume\\.culverts\\.c\\.height needs exactly 1 value; it has 2"
    ARGS ${cu_none} ${cu_e1} ${cu_e2} ${cu_w} "flume.culverts.c.height=0.1 0.2" ${cu_z}
         ${cu_cd})
flume_add_abort_test(abort_culverts_height_not_finite
    EXPECT "flume\\.culverts\\.c\\.height must be finite"
    ARGS ${cu_none} ${cu_e1} ${cu_e2} ${cu_w} flume.culverts.c.height=inf ${cu_z} ${cu_cd})
flume_add_abort_test(abort_culverts_end1_not_finite
    EXPECT "flume\\.culverts\\.c\\.end1 must be finite in x and y"
    ARGS ${cu_none} flume.culverts.names=c "flume.culverts.c.end1=nan 3.5" ${cu_e2}
         ${cu_barrel})
flume_add_abort_test(abort_culverts_coefficient_negative
    EXPECT "flume\\.culverts\\.c\\.discharge_coefficient must be > 0 and <= 1; it is -0\\.8"
    ARGS ${cu_none} ${cu_e1} ${cu_e2} ${cu_w} ${cu_h} ${cu_z}
         flume.culverts.c.discharge_coefficient=-0.8)
flume_add_abort_test(abort_culverts_invert_not_finite
    EXPECT "flume\\.culverts\\.c\\.invert must be finite"
    ARGS ${cu_none} ${cu_e1} ${cu_e2} ${cu_w} ${cu_h} flume.culverts.c.invert=inf ${cu_cd})
flume_add_abort_test(abort_culverts_coefficient_zero
    EXPECT "flume\\.culverts\\.c\\.discharge_coefficient must be > 0 and <= 1; it is 0"
    ARGS ${cu_none} ${cu_e1} ${cu_e2} ${cu_w} ${cu_h} ${cu_z}
         flume.culverts.c.discharge_coefficient=0)
flume_add_abort_test(abort_culverts_coefficient_above_one
    EXPECT "flume\\.culverts\\.c\\.discharge_coefficient must be > 0 and <= 1; it is 1\\.5"
    ARGS ${cu_none} ${cu_e1} ${cu_e2} ${cu_w} ${cu_h} ${cu_z}
         flume.culverts.c.discharge_coefficient=1.5)
flume_add_abort_test(abort_culverts_coefficient_not_finite
    EXPECT "flume\\.culverts\\.c\\.discharge_coefficient must be finite"
    ARGS ${cu_none} ${cu_e1} ${cu_e2} ${cu_w} ${cu_h} ${cu_z}
         flume.culverts.c.discharge_coefficient=nan)
flume_add_abort_test(abort_culverts_same_cell
    EXPECT "flume\\.culverts\\.c\\.end2 is in the cell of flume\\.culverts\\.c\\.end1, \\(2, 3\\): a culvert joins two cells"
    ARGS ${cu_none} ${cu_e1} "flume.culverts.c.end2=2.9 3.1" ${cu_barrel})
flume_add_abort_test(abort_culverts_end1_in_building
    EXPECT "flume\\.culverts\\.c\\.end1 puts culvert c in a building cell \\(4, 5\\) \\(flume\\.buildings\\.file\\)"
    ARGS ${cu_none} flume.buildings.file=${cu_dir}/buildings_block.asc flume.culverts.names=c
         "flume.culverts.c.end1=4.5 5.5" ${cu_e2} ${cu_barrel})
flume_add_abort_test(abort_culverts_end2_in_building
    EXPECT "flume\\.culverts\\.c\\.end2 puts culvert c in a building cell \\(13, 2\\) \\(flume\\.buildings\\.file\\)"
    ARGS ${cu_none} flume.buildings.file=${cu_dir}/buildings_block.asc ${cu_e1}
         "flume.culverts.c.end2=13.5 2.5" ${cu_barrel})
# The invert is an elevation: the cell of end 2 has its bed at 1 m, and an
# invert of 0.5 m lies under it. An end on the embankment (bed at 8 m) is
# above any floor of the tests.
flume_add_abort_test(abort_culverts_invert_below_bed
    EXPECT "flume\\.culverts\\.c\\.invert must be at or above the bed of the cell of end2, \\(13, 5\\), 1 m: it is the elevation of the floor of the barrel, not a depth; it is 0\\.5"
    ARGS ${cu_none} ${cu_e1} ${cu_e2} ${cu_w} ${cu_h} flume.culverts.c.invert=0.5 ${cu_cd})
flume_add_abort_test(abort_culverts_invert_below_bed_end1
    EXPECT "flume\\.culverts\\.c\\.invert must be at or above the bed of the cell of end1, \\(9, 3\\), 8 m: [^\n]*; it is 1"
    ARGS ${cu_none} flume.culverts.names=c "flume.culverts.c.end1=9.5 3.5" ${cu_e2}
         ${cu_barrel})
# A key of a culvert that flume.culverts.names does not list is unknown, as
# are a misspelled key of a listed culvert and a culvert key without
# flume.culverts.names.
flume_add_abort_test(abort_culverts_unlisted
    EXPECT "Unknown key\\(s\\) in the flume namespace: flume\\.culverts\\.d\\.width = "
    ARGS ${cu_none} ${cu_e1} ${cu_e2} ${cu_barrel} flume.culverts.d.width=0.2)
flume_add_abort_test(abort_culverts_unknown_key
    EXPECT "Unknown key\\(s\\) in the flume namespace: flume\\.culverts\\.c\\.wid = "
    ARGS ${cu_none} ${cu_e1} ${cu_e2} ${cu_barrel} flume.culverts.c.wid=0.2)
flume_add_abort_test(abort_culverts_no_names
    EXPECT "Unknown key\\(s\\) in the flume namespace: flume\\.culverts\\.c\\.end1 = 2\\.5 3\\.5(?![\\w.])"
    ARGS ${cu_none} "flume.culverts.c.end1=2.5 3.5")
