# ---------------------------------------------------------------------------
# Evaporation at a prescribed rate (Tests/Evaporation/README.md). Included
# from Tests/CMakeLists.txt, which defines the functions and ${ok}, after
# Tests/Restart/RestartTests.cmake, whose function it uses.
#
# Every test pins the depth each cell has lost to the integral of the rate,
# capped by the water the cell held, both computed in
# Tests/Evaporation/check_evaporation.py from the inputs alone.
# ---------------------------------------------------------------------------
set(evp_dir ${CMAKE_CURRENT_SOURCE_DIR}/Evaporation)
set(evp_rain_bad ${CMAKE_CURRENT_SOURCE_DIR}/Rain/bad)
set(check_evp ${Python3_EXECUTABLE} ${evp_dir}/check_evaporation.py)

# A still pond of 2 mm at 7.2 mm/h (inputs_pond): the depth falls in a
# straight line and the pond is dry at 1000 s; at 1500 s every cell holds no
# water and no discharge and has lost its 2 mm, not the 3 mm asked for.
flume_add_regtest(evaporation_pond NPROCS 2
    INPUTS ${evp_dir}/inputs_pond
    OUTPUT "FLUME: evaporation: constant, 7\\.2 mm/h"
    CHECK ${check_evp} evp --rate 7.2 --initial-depth 0.002 --expect-dry --expect-final-mm 2
          --n-plotfiles 8)
if(TEST evaporation_pond)
    set_tests_properties(evaporation_pond PROPERTIES FIXTURES_SETUP evaporation_pond)
    # The columns of that run's log: 2 mm on 6400 m2 is 12.8 m3, all of it
    # evaporated.
    add_test(NAME evaporation_pond_columns
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_balance.py
                ${FLUME_TEST_RUN_DIR}/evaporation_pond/water_balance.txt
                --expect-columns stored evaporated
                --expect-final evaporated=12.8 stored=0 --rtol 1e-14)
    set_tests_properties(evaporation_pond_columns PROPERTIES FIXTURES_REQUIRED evaporation_pond
                         LABELS regression)
endif()
# The same pond, 20 mm deep, moving at (0.5, 0.25) m/s on a periodic domain
# with no friction: the water that evaporates takes its share of the
# discharge, so the velocity stays (0.5, 0.25) m/s while the depth falls.
flume_add_regtest(evaporation_pond_moving NPROCS 1
    INPUTS ${evp_dir}/inputs_pond
    ARGS flume.periodic=1\ 1 flume.init.velocity=0.5\ 0.25 flume.init.surface_elevation=0.02
    CHECK ${check_evp} evp --rate 7.2 --initial-depth 0.02 --velocity 0.5 0.25
          --expect-final-mm 3 --n-plotfiles 8)
# Rain that starts at 600 s on a dry domain, with 3.6 mm/h of evaporation
# from the start (inputs_rain): the dry cells lose nothing and owe nothing,
# so 3 mm have evaporated at the end, not 3.6 mm.
flume_add_regtest(evaporation_late_rain NPROCS 1
    INPUTS ${evp_dir}/inputs_rain
    ARGS flume.rain.file=${evp_dir}/hyetograph_late.txt
    CHECK ${check_evp} evr --rate 3.6 --hyetograph ${evp_dir}/hyetograph_late.txt
          --expect-final-mm 3 --n-plotfiles 8)
# Rain below the evaporation rate, then above it (hyetograph_light.txt:
# 1.8 mm/h for 600 s, then 36 mm/h): for 600 s each step's rain evaporates
# in the same step and the cells end every step dry, having lost the 0.3 mm
# of rain and not the 0.6 mm asked for. The 0.3 mm they could not lose is not
# taken from the later rain: 3.3 mm have evaporated at the end.
flume_add_regtest(evaporation_light_rain NPROCS 1
    INPUTS ${evp_dir}/inputs_rain
    ARGS flume.rain.file=${evp_dir}/hyetograph_light.txt
    CHECK ${check_evp} evr --rate 3.6 --hyetograph ${evp_dir}/hyetograph_light.txt
          --expect-final-mm 3.3 --n-plotfiles 8)
# The rate from a table (inputs_table, rate_day.txt), held between the
# entries and linear between them: 9 mm either way, by two paths.
flume_add_regtest(evaporation_table_step NPROCS 1
    INPUTS ${evp_dir}/inputs_table
    ARGS flume.evaporation.file=${evp_dir}/rate_day.txt
    OUTPUT "FLUME: evaporation: table from [^,]*rate_day\\.txt, step in time, up to 3\\.6 mm/h"
    CHECK ${check_evp} evt --table ${evp_dir}/rate_day.txt --initial-depth 0.02
          --expect-final-mm 9 --n-plotfiles 8)
flume_add_regtest(evaporation_table_linear NPROCS 2
    INPUTS ${evp_dir}/inputs_table
    ARGS flume.evaporation.file=${evp_dir}/rate_day.txt flume.evaporation.interpolation=linear
    OUTPUT "FLUME: evaporation: table from [^,]*rate_day\\.txt, linear in time, up to 3\\.6 mm/h"
    CHECK ${check_evp} evt --table ${evp_dir}/rate_day.txt --linear --initial-depth 0.02
          --expect-final-mm 9 --n-plotfiles 8)
# A table whose first time is above 0 (rate_late.txt: 7.2 mm/h at 600 s, 0
# at 1200 s): the first rate acts from the start of the run, as for a
# hyetograph, and the run says so. 2.4 mm of the 20 mm evaporate.
flume_add_regtest(evaporation_table_late_start NPROCS 1
    INPUTS ${evp_dir}/inputs_table
    ARGS flume.evaporation.file=${evp_dir}/rate_late.txt flume.stop_time=1500
         flume.plot_int=2
    OUTPUT "FLUME: evaporation: note: the first time of [^ ]*rate_late\\.txt is 600 s; its rate, 7\\.2 mm/h, acts from the start of the run"
    CHECK ${check_evp} evt --table ${evp_dir}/rate_late.txt --initial-depth 0.02
          --expect-final-mm 2.4 --n-plotfiles 8)
# A pond of 0.5 m on cells of 2 cm: each of the many steps asks for a depth
# near 1e-8 of the pond, which the subtraction rounds. The depth lost stays
# within a few epsilons of the integral of the rate, with a tolerance that
# does not grow with the steps: what a subtraction rounds away is asked for
# again in the next step.
flume_add_regtest(evaporation_many_steps NPROCS 1
    INPUTS ${evp_dir}/inputs_pond
    ARGS flume.plot_file=evmany flume.n_cell=4\ 4 flume.prob_hi=0.08\ 0.08
         flume.init.surface_elevation=0.5 flume.plot_int=20000 flume.stop_time=600
    CHECK ${check_evp} evmany --rate 7.2 --initial-depth 0.5 --expect-final-mm 1.2
          --n-plotfiles 4)
# Every loss in one run: the canopy (2 mm), curve-number infiltration
# (CN 75) and evaporation (1.8 mm/h) under 36 mm/h for 1 h on the domain of
# Tests/Interception/inputs_rain. The log has one column per loss and closes
# (Tests/run_case.py). The rain (230.4 m3), the store (12.8 m3) and the
# curve-number loss of the 34 mm of throughfall (31.1369 mm, 199.276 m3) do
# not depend on the evaporation.
flume_add_regtest(evaporation_all_losses NPROCS 2
    INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/Interception/inputs_rain
    ARGS flume.infiltration.type=curve_number flume.infiltration.cn.number=75
         flume.evaporation.rate=1.8 flume.plot_int=100000
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_balance.py
          --expect-columns stored rain intercepted infiltrated evaporated
          --expect-final rain=230.4 intercepted=12.8 infiltrated=199.27626037570994
          --rtol 1e-13)
# The evaporated volume of that run. With S = 84.667 mm the curve-number
# retention and x = T - 0.2 S the throughfall above the initial abstraction,
# the excess Q = x^2 / (x + S) starts at 1893.3 s and grows slower than the
# evaporation until dQ/dx = 1.8 / 36, at x = S (0.95^-1/2 - 1) = 2.1995 mm
# (2113.28 s): to there the ground loses each step's excess, Q = 0.05569 mm,
# and from there 1.8 mm/h, 0.74336 mm. The sum is 0.79905 mm, 5.11393 m3, in
# the limit of short steps; the run, in 126 steps of about 29 s, gives 5.11492
# and stores 13.20882 m3 for 13.20981: both 0.00099 m3 off, from the step
# (flume.max_dt = 3 s gives 5.113937, 1.5 s gives 5.113926). --rtol is of the
# largest stored volume (13.2 m3): 3e-4 is 0.0040 m3, which holds both, and
# a rate 0.1 % high (1.8018 mm/h) evaporates 0.0057 m3 more and fails it.
if(TEST evaporation_all_losses)
    set_tests_properties(evaporation_all_losses PROPERTIES FIXTURES_SETUP evaporation_all_losses)
    add_test(NAME evaporation_all_losses_evaporated
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_balance.py
                ${FLUME_TEST_RUN_DIR}/evaporation_all_losses/water_balance.txt
                --expect-final evaporated=5.11393 stored=13.20981 --rtol 3e-4)
    set_tests_properties(evaporation_all_losses_evaporated PROPERTIES
                         FIXTURES_REQUIRED evaporation_all_losses LABELS regression)
endif()

# --- Restart ------------------------------------------------------------------
# Tests/Restart/inputs_first_order with 20 mm/h of evaporation: the restart
# from the checkpoint of step 300, on the same and on another rank count and
# boxes, gives every plotfile of the run without a break to the last bit, and
# so the depth lost, its carry and the pending demand are read back.
flume_add_regtest(evaporation_restart_reference NPROCS 1
    INPUTS ${rs_first}
    ARGS flume.evaporation.rate=20 flume.check_int=300
    CHECK ${check_rs} --expect chk00300 chk00600)
if(TEST evaporation_restart_reference)
    set_tests_properties(evaporation_restart_reference PROPERTIES
                         FIXTURES_SETUP evaporation_restart_reference)
endif()
flume_add_restart_test(evaporation_restart_np1 REFERENCE evaporation_restart_reference
    INPUTS ${rs_first}
    FIRST_NPROCS 1 RESTART_NPROCS 1
    FIRST_ARGS flume.evaporation.rate=20 flume.check_int=300 flume.max_step=450
    RESTART_ARGS flume.evaporation.rate=20 flume.check_int=300 flume.restart=chk00300
    CHECK_ARGS --gauges 0 --rewound)
flume_add_restart_test(evaporation_restart_np2_np1_boxes_8
    REFERENCE evaporation_restart_reference INPUTS ${rs_first}
    FIRST_NPROCS 2 RESTART_NPROCS 1
    FIRST_ARGS flume.evaporation.rate=20 flume.check_int=300 flume.max_step=450
    RESTART_ARGS flume.evaporation.rate=20 flume.restart=chk00300 flume.max_grid_size=8
    CHECK_ARGS --gauges 0 --rewound --balance-rtol 1e-14)

# --- Inputs that abort ---------------------------------------------------------
flume_add_abort_test(abort_evaporation_rate_negative
    EXPECT "flume\\.evaporation\\.rate must be >= 0 \\(mm/h\\); it is -1"
    ARGS ${ok} flume.evaporation.rate=-1)
flume_add_abort_test(abort_evaporation_rate_inf
    EXPECT "flume\\.evaporation\\.rate must be finite"
    ARGS ${ok} flume.evaporation.rate=inf)
flume_add_abort_test(abort_evaporation_rate_two_values
    EXPECT "flume\\.evaporation\\.rate needs exactly 1 value; it has 2"
    ARGS ${ok} flume.evaporation.rate=1\ 2)
flume_add_abort_test(abort_evaporation_rate_with_file
    EXPECT "flume\\.evaporation\\.file cannot be used with flume\\.evaporation\\.rate: the file gives the rate at every time"
    ARGS ${ok} flume.evaporation.rate=1 flume.evaporation.file=${evp_dir}/rate_day.txt)
flume_add_abort_test(abort_evaporation_interpolation_without_file
    EXPECT "flume\\.evaporation\\.interpolation is read only with flume\\.evaporation\\.file"
    ARGS ${ok} flume.evaporation.rate=1 flume.evaporation.interpolation=linear)
flume_add_abort_test(abort_evaporation_interpolation_unknown
    EXPECT "flume\\.evaporation\\.interpolation must be step or linear; it is cubic"
    ARGS ${ok} flume.evaporation.file=${evp_dir}/rate_day.txt
         flume.evaporation.interpolation=cubic)
flume_add_abort_test(abort_evaporation_file_empty_name
    EXPECT "flume\\.evaporation\\.file must not be empty: the name of a table"
    ARGS ${ok} "flume.evaporation.file=\"\"")
flume_add_abort_test(abort_evaporation_file_not_found
    EXPECT "flume\\.evaporation\\.file \\([^)]*no_such_file\\.txt\\): the file cannot be opened"
    ARGS ${ok} flume.evaporation.file=${evp_rain_bad}/no_such_file.txt)
# The table is read as a hyetograph is (Tests/Rain/bad), with the messages
# naming the rate of evaporation.
set(ebad "flume\\.evaporation\\.file \\([^)]*\\)")
foreach(case
        "one_item|, line 2: a line holds two numbers, a time in s and a rate of evaporation in mm/h; it holds 1 item\\(s\\)"
        "time_not_a_number|, line 2: the time must be a finite number; it is \"sixty\""
        "rate_inf|, line 2: the rate of evaporation must be a finite number; it is \"inf\""
        "negative|, line 2: the rate of evaporation must be >= 0 mm/h; it is -1"
        "not_increasing|, line 3: the time must be above the time of the entry before \\(60 s\\); it is 30"
        "empty|: the file holds no entry: it needs at least one line with a time in s and a rate of evaporation in mm/h")
    # The file, then the message, which may hold a ";" (a list split would
    # drop what follows it).
    string(REGEX MATCH "^([^|]*)[|](.*)$" pair "${case}")
    set(file "${CMAKE_MATCH_1}")
    set(expect "${CMAKE_MATCH_2}")
    flume_add_abort_test(abort_evaporation_file_${file} EXPECT "${ebad}${expect}"
        ARGS ${ok} flume.evaporation.file=${evp_rain_bad}/${file}.txt)
endforeach()
flume_add_abort_test(abort_evaporation_key_misspelled
    EXPECT "Unknown key\\(s\\) in the flume namespace:[^a-z]*flume\\.evaporation\\.rat "
    ARGS ${ok} flume.evaporation.rat=1)
