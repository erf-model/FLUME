# ---------------------------------------------------------------------------
# Canopy interception (Tests/Interception/README.md). Included from
# Tests/CMakeLists.txt, which defines the functions, ${ok}, ${rok} and ${bad},
# after Tests/Restart/RestartTests.cmake, whose function it uses.
#
# Every test pins the store of each cell to min(P, C), with P the rain fallen
# at the time of the plotfile and C the capacity, both computed in
# Tests/Interception/check_interception.py from the inputs alone.
# ---------------------------------------------------------------------------
set(icp_dir ${CMAKE_CURRENT_SOURCE_DIR}/Interception)
set(icp_bad ${icp_dir}/bad)
set(check_icp ${Python3_EXECUTABLE} ${icp_dir}/check_interception.py)
set(icp_storm ${CMAKE_CURRENT_SOURCE_DIR}/Rain/hyetograph_steps.txt)

# 36 mm/h for 1 h on a closed, flat, dry domain whose canopy stores 2 mm
# (inputs_rain): the store fills at 200 s, inside a step; at the end every
# one of the 64 cells holds 2 mm in the canopy and 34 mm on the ground. The
# water-balance log (checked by Tests/run_case.py) closes with the rain
# column holding all the rain and the intercepted column the store.
flume_add_regtest(interception_rain NPROCS 2
    INPUTS ${icp_dir}/inputs_rain
    OUTPUT "FLUME: interception: capacity 2 mm"
    CHECK ${check_icp} icp --capacity 2 --rain 36 --flat --expect-full 64 --n-plotfiles 30)
if(TEST interception_rain)
    set_tests_properties(interception_rain PROPERTIES FIXTURES_SETUP interception_rain)
endif()
# The columns of that run's log: 36 mm on 6400 m2 is 230.4 m3 of rain, 2 mm
# is 12.8 m3 in the canopy, and the rest is on the ground.
if(TEST interception_rain)
    add_test(NAME interception_rain_columns
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_balance.py
                ${FLUME_TEST_RUN_DIR}/interception_rain/water_balance.txt
                --expect-columns stored rain intercepted
                --expect-final rain=230.4 intercepted=12.8 stored=217.6 --rtol 1e-14)
    set_tests_properties(interception_rain_columns PROPERTIES FIXTURES_REQUIRED interception_rain
                         LABELS regression)
endif()
# A canopy the storm does not fill (50 mm): all 36 mm stay in the canopy and
# the ground stays dry, with no discharge.
flume_add_regtest(interception_never_full NPROCS 1
    INPUTS ${icp_dir}/inputs_rain
    ARGS flume.interception.capacity=50
    CHECK ${check_icp} icp --capacity 50 --rain 36 --flat --expect-full 0 --n-plotfiles 3)
# A capacity of 0 is a domain with no canopy: every store stays at exactly 0
# and the ground takes all the rain.
flume_add_regtest(interception_capacity_zero NPROCS 1
    INPUTS ${icp_dir}/inputs_rain
    ARGS flume.interception.capacity=0
    CHECK ${check_icp} icp --capacity 0 --rain 36 --flat --expect-full 0 --expect-bare 64
          --n-plotfiles 30)
# The same rain on a still pond of 0.5 m on cells of 2 cm, for 300 s: the
# steps are short from the start, so the store takes many thousands of them
# to fill, each adding a depth far below the store. The store stays within a
# few epsilons of the rain fallen, with a tolerance that does not grow with
# the steps: it is a compensated sum.
flume_add_regtest(interception_many_steps NPROCS 1
    INPUTS ${icp_dir}/inputs_rain
    ARGS flume.plot_file=icmany flume.n_cell=4\ 4 flume.prob_hi=0.08\ 0.08
         flume.init.surface_elevation=0.5 flume.stop_time=300 flume.plot_int=10000
    CHECK ${check_icp} icmany --capacity 2 --rain 36 --flat --initial-depth 0.5
          --expect-full 16 --n-plotfiles 8)
# Capacities from a map, with flow (inputs_map): columns of 0, 0.5, 1, 2, 5,
# 12, 17.5 and 50 mm under a storm of 18 mm in two bursts. Water runs between
# the cells, yet each store holds min(P, C) of its own cell: 1200 cells end
# full, the 200 of the 0 mm column hold exactly 0, and the 200 of the 50 mm
# column hold all 18 mm. On 4 ranks with 9 boxes (uneven). The water on
# the surface and lost sums to the rain within 1e-12 plus 16 epsilons: the
# flow's rounding over 5889 steps leaves the sum 3.2e-14 off in double
# precision and 2.3 epsilons (2.7e-7) in single.
flume_add_regtest(interception_map NPROCS 4
    INPUTS ${icp_dir}/inputs_map
    ARGS flume.rain.file=${icp_storm}
         flume.interception.capacity_file=${icp_dir}/capacity_columns.asc
    OUTPUT "FLUME: interception: capacity from 0 to 50 \\([^)]*capacity_columns\\.asc\\) mm"
    CHECK ${check_icp} icm --capacity-map ${icp_dir}/capacity_columns.asc
          --hyetograph ${icp_storm} --balance --balance-eps 16 --expect-full 1200
          --expect-bare 200 --n-plotfiles 4)
# Curve-number infiltration (CN 75) under the canopy of inputs_rain: the
# loss of each cell is that of the throughfall, 34 mm at the end, not of the
# 36 mm of rain.
flume_add_regtest(interception_curve_number NPROCS 1
    INPUTS ${icp_dir}/inputs_rain
    ARGS flume.infiltration.type=curve_number flume.infiltration.cn.number=75
    CHECK ${check_icp} icp --capacity 2 --rain 36 --flat --curve-number 75 --expect-full 64
          --n-plotfiles 5)

# --- Restart ------------------------------------------------------------------
# Tests/Restart/inputs_first_order (100 mm/h for 60 s) with a canopy of
# 1 mm, which fills at 36 s: the checkpoint of step 300 holds stores that are
# part full. The restart, on the same and on another rank count and boxes,
# gives every plotfile of the run without a break to the last bit, and so the
# store and its carry are read back. A plotfile every 5 steps shows the
# store while it fills: a carry that is not read back shifts it by one
# rounding in some of them.
# On another rank count the columns of the log are sums in another order:
# they agree to 1e-13 (3.5e-14 was seen with tiles of 4 cells).
flume_add_regtest(interception_restart_reference NPROCS 1
    INPUTS ${rs_first}
    ARGS flume.interception.capacity=1.0 flume.plot_int=5 flume.check_int=300
    CHECK ${check_rs} --expect chk00300 chk00600)
if(TEST interception_restart_reference)
    set_tests_properties(interception_restart_reference PROPERTIES
                         FIXTURES_SETUP interception_restart_reference)
endif()
flume_add_restart_test(interception_restart_np1 REFERENCE interception_restart_reference
    INPUTS ${rs_first}
    FIRST_NPROCS 1 RESTART_NPROCS 1
    FIRST_ARGS flume.interception.capacity=1.0 flume.plot_int=5 flume.check_int=300 flume.max_step=450
    RESTART_ARGS flume.interception.capacity=1.0 flume.plot_int=5 flume.check_int=300 flume.restart=chk00300
    CHECK_ARGS --gauges 0 --rewound)
flume_add_restart_test(interception_restart_np2_np1_boxes_8
    REFERENCE interception_restart_reference INPUTS ${rs_first}
    FIRST_NPROCS 2 RESTART_NPROCS 1
    FIRST_ARGS flume.interception.capacity=1.0 flume.plot_int=5 flume.check_int=300 flume.max_step=450
    RESTART_ARGS flume.interception.capacity=1.0 flume.plot_int=5 flume.restart=chk00300 flume.max_grid_size=8
    CHECK_ARGS --gauges 0 --rewound --balance-rtol 1e-13)

# --- Inputs that abort ---------------------------------------------------------
set(icp_rain flume.rain.type=constant flume.rain.rate=10)
flume_add_abort_test(abort_interception_capacity_negative
    EXPECT "flume\\.interception\\.capacity must be >= 0 \\(mm\\); it is -1"
    ARGS ${ok} ${icp_rain} flume.interception.capacity=-1)
flume_add_abort_test(abort_interception_capacity_inf
    EXPECT "flume\\.interception\\.capacity must be finite"
    ARGS ${ok} ${icp_rain} flume.interception.capacity=inf)
flume_add_abort_test(abort_interception_capacity_two_values
    EXPECT "flume\\.interception\\.capacity needs exactly 1 value; it has 2"
    ARGS ${ok} ${icp_rain} flume.interception.capacity=1\ 2)
flume_add_abort_test(abort_interception_value_with_file
    EXPECT "flume\\.interception\\.capacity_file cannot be used with flume\\.interception\\.capacity: the file gives the value of every cell"
    ARGS ${rok} ${icp_rain} flume.interception.capacity=1
         flume.interception.capacity_file=${icp_dir}/capacity_columns.asc)
flume_add_abort_test(abort_interception_without_rain
    EXPECT "flume\\.interception\\.capacity needs rain \\(flume\\.rain\\.type\\): the canopy takes its water from the rain"
    ARGS ${ok} flume.interception.capacity=1)
flume_add_abort_test(abort_interception_file_without_rain
    EXPECT "flume\\.interception\\.capacity_file needs rain \\(flume\\.rain\\.type\\)"
    ARGS ${rok} flume.interception.capacity_file=${icp_dir}/capacity_columns.asc)
flume_add_abort_test(abort_interception_file_empty_name
    EXPECT "flume\\.interception\\.capacity_file must not be empty: the name of an ESRI ASCII grid file"
    ARGS ${rok} ${icp_rain} "flume.interception.capacity_file=\"\"")
flume_add_abort_test(abort_interception_file_negative
    EXPECT "flume\\.interception\\.capacity_file \\([^)]*capacity_negative\\.asc\\): 16 cell\\(s\\) of the domain take a value that is not >= 0 \\(mm\\)"
    ARGS ${rok} ${icp_rain} flume.interception.capacity_file=${icp_bad}/capacity_negative.asc)
flume_add_abort_test(abort_interception_file_nodata
    EXPECT "flume\\.interception\\.capacity_file \\([^)]*\\): 16 cell\\(s\\) of the domain read a NODATA_value cell"
    ARGS ${rok} ${icp_rain} flume.interception.capacity_file=${bad}/nodata.asc)
flume_add_abort_test(abort_interception_file_not_found
    EXPECT "flume\\.interception\\.capacity_file \\([^)]*no_such_file\\.asc\\)"
    ARGS ${rok} ${icp_rain} flume.interception.capacity_file=${icp_bad}/no_such_file.asc)
flume_add_abort_test(abort_interception_key_misspelled
    EXPECT "Unknown key\\(s\\) in the flume namespace: flume\\.interception\\.capacty "
    ARGS ${ok} ${icp_rain} flume.interception.capacty=1)
