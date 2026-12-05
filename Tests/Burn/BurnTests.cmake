# ---------------------------------------------------------------------------
# Burn severity as a land-surface input (Tests/Burn/README.md). Included from
# Tests/CMakeLists.txt, which defines the functions, ${ok}, ${check_rs},
# ${check_friction} and rs_abort, after Tests/Restart/RestartTests.cmake.
#
# The tables hold synthetic factors, each different from the others, so a
# factor taken from the wrong class or the wrong column changes the answer.
# Every check computes the answer from the map and the table on its own
# (Tests/Burn/check_burn.py), or compares with the run without flume.burn.*.
# ---------------------------------------------------------------------------
set(burn_dir ${CMAKE_CURRENT_SOURCE_DIR}/Burn)
set(burn_bad ${burn_dir}/bad)
set(check_burn ${Python3_EXECUTABLE} ${burn_dir}/check_burn.py)
set(compare_pf ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py)
set(burn_table ${burn_dir}/table)
set(burn_mixed flume.burn.severity_file=${burn_dir}/severity_mixed.asc flume.burn.table=${burn_table})
set(burn_ga --green-ampt 10.922 109.982 0.3 --rain 36)

# The canopy of inputs_canopy under a mixed map (16 cells of each class, in
# bands of 20 m in x and y, read from a raster of 4 m cells): the store of
# each cell fills to 2 mm times its canopy factor (2, 1.4, 0.8 and 0.2 mm),
# whatever water runs between the cells; burn_severity holds each cell's
# class. On 4 ranks with 9 boxes of uneven size.
flume_add_regtest(burn_canopy_mixed NPROCS 4
    INPUTS ${burn_dir}/inputs_canopy
    ARGS ${burn_mixed}
    OUTPUT "FLUME: burn: severity from .*severity_mixed\\.asc: 16 unburned, 16 low, 16 moderate, 16 high cell\\(s\\)"
    CHECK ${check_burn} bcn --map ${burn_dir}/severity_mixed.asc --table ${burn_table} --classes
          --canopy 2 --rain 36 --expect-counts 16 16 16 16 --n-plotfiles 6)
if(TEST burn_canopy_mixed)
    set_tests_properties(burn_canopy_mixed PROPERTIES FIXTURES_SETUP burn_canopy_mixed)
    # The canopy holds 100 m2 x 16 x (2 + 1.4 + 0.8 + 0.2) mm = 7.04 m3 of
    # the 115.2 m3 of rain.
    add_test(NAME burn_canopy_mixed_columns
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_balance.py
                ${FLUME_TEST_RUN_DIR}/burn_canopy_mixed/water_balance.txt
                --expect-final rain=115.2 intercepted=7.04 infiltrated=0 --rtol 1e-13)
    set_tests_properties(burn_canopy_mixed_columns PROPERTIES FIXTURES_REQUIRED burn_canopy_mixed
                         LABELS regression)
endif()

# Green-Ampt under rain (inputs_green_ampt) with one class everywhere: the
# closed form with K times the conductivity factor of the class (8.7376,
# 5.461 and 2.7305 mm/h), ponding at 1057.5, 590.0 and 270.8 s (1437 s
# unburned).
set(np_of_class1 1)
set(np_of_class2 2)
set(np_of_class3 3)
foreach(c 1 2 3)
    flume_add_regtest(burn_green_ampt_class${c} NPROCS ${np_of_class${c}}
        INPUTS ${burn_dir}/inputs_green_ampt
        ARGS flume.burn.severity_file=${burn_dir}/severity_class${c}.asc flume.burn.table=${burn_table}
        CHECK ${check_burn} bga --map ${burn_dir}/severity_class${c}.asc --table ${burn_table}
              --classes ${burn_ga} --n-plotfiles 8)
endforeach()

# The run without flume.burn.*, and two that must give it to the bit (every
# field but burn_severity): every cell of class 0, with the factors of
# ${burn_table}; and the mixed map with every factor 1. It also writes the
# checkpoint that burn keys may not be added to.
flume_add_regtest(burn_green_ampt_unburned NPROCS 2
    INPUTS ${burn_dir}/inputs_green_ampt
    ARGS flume.check_int=400
    CHECK ${check_rs} --expect chk00400 chk00723)
if(TEST burn_green_ampt_unburned)
    set_tests_properties(burn_green_ampt_unburned PROPERTIES FIXTURES_SETUP burn_green_ampt_unburned)
endif()
flume_add_regtest(burn_class0_same_as_unburned NPROCS 3
    INPUTS ${burn_dir}/inputs_green_ampt
    ARGS flume.burn.severity_file=${burn_dir}/severity_class0.asc flume.burn.table=${burn_table}
    OUTPUT "FLUME: burn: severity from .*severity_class0\\.asc: 64 unburned, 0 low, 0 moderate, 0 high cell\\(s\\)"
    CHECK ${compare_pf} bga ${FLUME_TEST_RUN_DIR}/burn_green_ampt_unburned --cells
          --skip-var burn_severity)
flume_add_regtest(burn_ones_same_as_unburned NPROCS 1
    INPUTS ${burn_dir}/inputs_green_ampt
    ARGS flume.burn.severity_file=${burn_dir}/severity_mixed.asc flume.burn.table=${burn_dir}/table_ones
    CHECK ${compare_pf} bga ${FLUME_TEST_RUN_DIR}/burn_green_ampt_unburned --cells
          --skip-var burn_severity)
foreach(t burn_class0_same_as_unburned burn_ones_same_as_unburned)
    # Without MPI the 2-rank reference is not added: the 1-rank test is
    # then disabled, as rs_abort does, rather than failing on a missing run.
    if(TEST ${t} AND TEST burn_green_ampt_unburned)
        set_tests_properties(${t} PROPERTIES FIXTURES_REQUIRED burn_green_ampt_unburned)
    elseif(TEST ${t})
        set_tests_properties(${t} PROPERTIES DISABLED TRUE)
    endif()
endforeach()

# The friction channel of Tests/Friction/inputs at order 2 with one class
# per row (0 to 3 from the south): each row follows the closed form with
# 0.03 s/m^(1/3) times its Manning factor (0.03, 0.027, 0.0225, 0.018), as
# raster_manning_rows_second_order does with a Manning map.
flume_add_regtest(burn_friction_rows NPROCS 3
    INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/Friction/inputs
    ARGS flume.order=2 flume.burn.severity_file=${burn_dir}/severity_rows.asc
         flume.burn.table=${burn_dir}/table_friction
    CHECK ${check_friction} fric --time 100 --depth 1 --slope -0.001 0
          --manning-rows 0.03 0.027 0.0225 0.018 --q-rtol 2e-4 --q-rtol-eps 1024
          --extra-vars burn_severity)

# The same channel with the coefficient from a uniform map of 0.03
# (Tests/Raster/inputs_manning, manning_uniform.asc): the factors act on a
# map as on a value.
flume_add_regtest(burn_friction_rows_map NPROCS 2
    INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/Raster/inputs_manning
    ARGS flume.order=2
         flume.friction.manning_file=${CMAKE_CURRENT_SOURCE_DIR}/Raster/manning_uniform.asc
         flume.burn.severity_file=${burn_dir}/severity_rows.asc
         flume.burn.table=${burn_dir}/table_friction
    CHECK ${check_friction} fric --time 100 --depth 1 --slope -0.001 0
          --manning-rows 0.03 0.027 0.0225 0.018 --q-rtol 2e-4 --q-rtol-eps 1024
          --extra-vars burn_severity)

# The normal_depth outflow of Tests/RatingCurve/inputs_channel (1 m2/s on a
# slope of 0.001, n = 0.03) with class 2 everywhere (Manning factor 0.75):
# the flow stays uniform at the normal depth of n' = 0.0225,
# (q n' / S^(1/2))^(3/5) = 0.815285 m, also at the outflow, whose law takes
# n' of its cells. With n = 0.03 at the side the outflow would hold 0.968886
# m and back the channel up. Tolerance as normal_depth_uniform_order2.
set(burn_hn 0.8152851104301642)
flume_add_regtest(burn_normal_depth NPROCS 3
    INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/RatingCurve/inputs_channel
    ARGS flume.bc.in.file=${CMAKE_CURRENT_SOURCE_DIR}/RatingCurve/inflow_2.txt
         flume.init.surface_elevation=10.7152851104301642 flume.init.velocity=1.226564777409434\ 0
         flume.burn.severity_file=${burn_dir}/severity_channel.asc
         flume.burn.table=${burn_dir}/table_friction
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/RatingCurve/check_rating.py chan
          --segment out --mode uniform --depth ${burn_hn} --unit-discharge 1 --rtol 3e-3
          --extra-vars burn_severity)

# --- Restart ------------------------------------------------------------------
# The mixed canopy run without a break, with checkpoints at 100 and 200 of
# its 211 steps; the restart from step 100, on 4 then 3 ranks and on 2 then
# 1 rank with boxes of 8, gives every plotfile to the last bit.
flume_add_regtest(burn_restart_reference NPROCS 2
    INPUTS ${burn_dir}/inputs_canopy
    ARGS ${burn_mixed} flume.check_int=100
    CHECK ${check_rs} --expect chk00100 chk00200 chk00211)
if(TEST burn_restart_reference)
    set_tests_properties(burn_restart_reference PROPERTIES FIXTURES_SETUP burn_restart_reference)
endif()
flume_add_restart_test(burn_restart_np4_np3 REFERENCE burn_restart_reference
    INPUTS ${burn_dir}/inputs_canopy
    FIRST_NPROCS 4 RESTART_NPROCS 3
    FIRST_ARGS ${burn_mixed} flume.check_int=100 flume.max_step=150
    RESTART_ARGS ${burn_mixed} flume.check_int=100 flume.restart=chk00100
    CHECK_ARGS --gauges 0 --rewound --prefix bcn --balance-rtol 1e-13)
flume_add_restart_test(burn_restart_np2_np1_boxes_8 REFERENCE burn_restart_reference
    INPUTS ${burn_dir}/inputs_canopy
    FIRST_NPROCS 2 RESTART_NPROCS 1
    FIRST_ARGS ${burn_mixed} flume.check_int=100 flume.max_step=150
    RESTART_ARGS ${burn_mixed} flume.check_int=100 flume.restart=chk00100 flume.max_grid_size=8
    CHECK_ARGS --gauges 0 --rewound --prefix bcn --balance-rtol 1e-13)

set(burn_chk ${FLUME_TEST_RUN_DIR}/burn_restart_reference/chk00100)
rs_abort(abort_burn_restart_other_map burn_restart_reference
    EXPECT "its burn severity differs from that of flume\\.burn\\.severity_file \\([^)]*severity_class3\\.asc\\) in at least one cell"
    ARGS ${burn_dir}/inputs_canopy flume.restart=${burn_chk}
         flume.burn.severity_file=${burn_dir}/severity_class3.asc flume.burn.table=${burn_table})
rs_abort(abort_burn_restart_other_table burn_restart_reference
    EXPECT "its burn table differs from flume\\.burn\\.table \\([^)]*table_ones\\): class 1 had a conductivity factor of 0\\.8000000[0-9]*; the table gives 1"
    ARGS ${burn_dir}/inputs_canopy flume.restart=${burn_chk}
         flume.burn.severity_file=${burn_dir}/severity_mixed.asc flume.burn.table=${burn_dir}/table_ones)
rs_abort(abort_burn_restart_without_burn burn_restart_reference
    EXPECT "it holds a burn severity \\(flume\\.burn\\.severity_file\\), but the inputs have none"
    ARGS ${burn_dir}/inputs_canopy flume.restart=${burn_chk})
rs_abort(abort_burn_restart_added_burn burn_green_ampt_unburned
    EXPECT "it holds no burn severity \\(it was written without flume\\.burn\\.severity_file\\)"
    ARGS ${burn_dir}/inputs_green_ampt flume.restart=${FLUME_TEST_RUN_DIR}/burn_green_ampt_unburned/chk00400
         flume.burn.severity_file=${burn_dir}/severity_class0.asc flume.burn.table=${burn_table})

# --- Inputs that abort ---------------------------------------------------------
set(burn_ga_deck ${burn_dir}/inputs_green_ampt)
set(burn_grid flume.burn.severity_file=${burn_dir}/severity_class1.asc)
flume_add_abort_test(abort_burn_grid_without_table
    EXPECT "flume\\.burn\\.severity_file needs flume\\.burn\\.table"
    ARGS ${burn_ga_deck} ${burn_grid})
flume_add_abort_test(abort_burn_table_without_grid
    EXPECT "flume\\.burn\\.table is read only with flume\\.burn\\.severity_file"
    ARGS ${burn_ga_deck} flume.burn.table=${burn_table})
flume_add_abort_test(abort_burn_curve_number
    EXPECT "flume\\.burn\\.severity_file cannot be used with flume\\.infiltration\\.type = curve_number"
    ARGS ${ok} flume.rain.type=constant flume.rain.rate=10 flume.infiltration.type=curve_number
         flume.infiltration.cn.number=75 ${burn_grid} flume.burn.table=${burn_dir}/table_friction)
# An empty name cannot be given on the command line (ParmParse refuses a key
# with no value there), so these two come from decks.
flume_add_abort_test(abort_burn_grid_empty
    EXPECT "flume\\.burn\\.severity_file must not be empty: the name of an ESRI ASCII grid file"
    ARGS ${burn_bad}/inputs_grid_empty ${ok})
flume_add_abort_test(abort_burn_table_empty_name
    EXPECT "flume\\.burn\\.table must not be empty: the name of a table of burn severity factors"
    ARGS ${burn_bad}/inputs_table_empty ${ok})
flume_add_abort_test(abort_burn_table_no_file
    EXPECT "flume\\.burn\\.table \\(no_such_table\\): the file cannot be opened"
    ARGS ${burn_ga_deck} ${burn_grid} flume.burn.table=no_such_table)
flume_add_abort_test(abort_burn_grid_no_file
    EXPECT "::flume\\.burn\\.severity_file \\(no_such_grid\\.asc\\): the file cannot be opened"
    ARGS ${burn_ga_deck} flume.burn.severity_file=no_such_grid.asc flume.burn.table=${burn_table})
# A grid that does not hold the domain (severity_rows.asc is 8 x 4 m; the
# deck's domain is 80 x 80 m).
flume_add_abort_test(abort_burn_grid_small
    EXPECT "::flume\\.burn\\.severity_file \\([^)]*severity_rows\\.asc\\): .*domain"
    ARGS ${burn_ga_deck} flume.burn.severity_file=${burn_dir}/severity_rows.asc
         flume.burn.table=${burn_table})

# Lines of the table (Tests/Burn/bad/table_*).
foreach(case
        "class0|entry 1: the class must be 1 \\(low\\), 2 \\(moderate\\) or 3 \\(high\\); it is 0 \\(class 0, unburned, keeps every parameter and has no entry\\)"
        "class4|entry 3: the class must be 1 \\(low\\), 2 \\(moderate\\) or 3 \\(high\\); it is 4"
        "class_half|entry 2: the class must be 1 \\(low\\), 2 \\(moderate\\) or 3 \\(high\\); it is 1\\.5"
        "twice|entry 3: class 2 is given twice"
        "missing|class 3 \\(high\\) has no entry: the table needs one line for each of the classes 1, 2 and 3"
        "zero|entry 2 \\(class 2\\): the manning factor must be above 0 and at most 1; it is 0"
        "above_one|entry 1 \\(class 1\\): the conductivity factor must be above 0 and at most 1; it is 1\\.5"
        "negative|entry 3 \\(class 3\\): the canopy factor must be above 0 and at most 1; it is -0\\.1"
        "three_items|line 4: a line holds 4 numbers, the class, the conductivity factor, the manning factor, the canopy factor; it holds 3 item\\(s\\)"
        "word|line 3: the canopy factor must be a finite number; it is \"x\""
        "empty|the file holds no entry: it needs at least one line with the class, the conductivity factor, the manning factor, the canopy factor")
    string(FIND "${case}" "|" bar)
    string(SUBSTRING "${case}" 0 ${bar} name)
    math(EXPR start "${bar} + 1")
    string(SUBSTRING "${case}" ${start} -1 expect)
    flume_add_abort_test(abort_burn_table_${name}
        EXPECT "flume\\.burn\\.table \\([^)]*table_${name}\\)[,:] .*${expect}"
        ARGS ${burn_ga_deck} ${burn_grid} flume.burn.table=${burn_bad}/table_${name})
endforeach()

# A factor of 1e-40 is a subnormal number in single precision: the run
# stops there. In double precision it is a factor like any other.
if(FLUME_PRECISION STREQUAL "SINGLE")
    flume_add_abort_test(abort_burn_table_tiny
        EXPECT "flume\\.burn\\.table \\([^)]*table_tiny\\), entry 1 \\(class 1\\): the conductivity factor [0-9.]*e-4[01] is below the smallest normal number of the build"
        ARGS ${burn_ga_deck} ${burn_grid} flume.burn.table=${burn_bad}/table_tiny)
endif()

# A factor other than 1 on a process the run does not have. The factor as
# the run prints it: in single precision 0.9 is 0.899999976.
flume_add_abort_test(abort_burn_conductivity_without_green_ampt
    EXPECT "class 1 has a conductivity factor of 0\\.8000000[0-9]*, but the run has no Green-Ampt infiltration"
    ARGS ${ok} flume.rain.type=constant flume.rain.rate=10 flume.friction.manning=0.03
         flume.interception.capacity=1 ${burn_grid} flume.burn.table=${burn_table})
flume_add_abort_test(abort_burn_manning_without_friction
    EXPECT "class 1 has a manning factor of 0\\.(9000000|8999999)[0-9]*, but the run has no friction"
    ARGS ${burn_ga_deck} ${burn_grid} flume.burn.table=${burn_table} flume.friction.manning=0)
flume_add_abort_test(abort_burn_canopy_without_interception
    EXPECT "class 1 has a canopy factor of 0\\.6999999[0-9]*, but the run has no interception"
    ARGS ${ok} flume.rain.type=constant flume.rain.rate=10 flume.friction.manning=0.03
         flume.infiltration.type=green_ampt flume.infiltration.green_ampt.conductivity=1
         flume.infiltration.green_ampt.suction=10 flume.infiltration.green_ampt.deficit=0.3
         ${burn_grid} flume.burn.table=${burn_table})

# Severity grids that are not classes 0 to 3 (Tests/Burn/bad/severity_*.asc).
foreach(name class4 class_half class_negative)
    flume_add_abort_test(abort_burn_severity_${name}
        EXPECT "flume\\.burn\\.severity_file \\([^)]*severity_${name}\\.asc\\): 1 cell\\(s\\) of the domain take a value that is not a class 0 \\(unburned\\), 1 \\(low\\), 2 \\(moderate\\) or 3 \\(high\\)"
        ARGS ${burn_ga_deck} flume.burn.severity_file=${burn_bad}/severity_${name}.asc
             flume.burn.table=${burn_table})
endforeach()
flume_add_abort_test(abort_burn_severity_nodata
    EXPECT "::flume\\.burn\\.severity_file \\([^)]*severity_nodata\\.asc\\): 1 cell\\(s\\) of the domain read a NODATA_value"
    ARGS ${burn_ga_deck} flume.burn.severity_file=${burn_bad}/severity_nodata.asc
         flume.burn.table=${burn_table})
