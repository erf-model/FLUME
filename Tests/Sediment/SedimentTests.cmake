# ---------------------------------------------------------------------------
# A suspended sediment (flume.sediment.*, Tests/Sediment/README.md). Included
# from Tests/CMakeLists.txt, which defines the functions and ${ok},
# after Tests/Restart/RestartTests.cmake (flume_add_restart_test,
# rs_abort) and Tests/Burn/BurnTests.cmake.
#
# Each check computes its answer from the keys on its own
# (Tests/Sediment/check_sediment.py): closed forms of settling, the
# equilibrium of uniform flow, a uniform concentration carried by any flow,
# a lake at rest that keeps its surface while its sediment settles, and the
# sediment of the water and the bed held to round-off.
# ---------------------------------------------------------------------------
set(sed_dir ${CMAKE_CURRENT_SOURCE_DIR}/Sediment)
set(check_sed ${Python3_EXECUTABLE} ${sed_dir}/check_sediment.py)
set(check_bal ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_balance.py)
set(compare_pf ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py)
set(sed_settle ${sed_dir}/inputs_settling)
set(sed_eq ${sed_dir}/inputs_equilibrium)
set(sed_dam ${sed_dir}/inputs_dam)
set(sed_law 1e-5 0.045 0.004 1.65)
# The sediment of the dam break (inputs_dam holds the water only).
set(sed_dam_keys flume.sediment.erosion_coefficient=0.002 flume.sediment.critical_shields=0.045
    flume.sediment.grain_diameter=0.0005 flume.sediment.relative_density=1.65
    flume.sediment.settling_velocity=0.02 flume.sediment.hindered_exponent=2
    flume.sediment.porosity=0.4 flume.sediment.initial_concentration=0.005)

# --- Settling in still water ---------------------------------------------------
# c = c0 exp(-2 omega t / h): exact to round-off with m = 0 (the update is
# exact while 2c <= 1 - p). With m = 1 from c0 = 0.2, c / (1 - 2c) =
# c0 / (1 - 2c0) exp(-2 omega t / h); FLUME holds the rate of a step and is
# first order in the step there (the error is a quarter of the bound).
flume_add_regtest(sediment_settling_m0 NPROCS 2
    INPUTS ${sed_settle}
    ARGS flume.plot_int=150
    OUTPUT "FLUME: sediment: erosion coefficient 0 m\\^1\\.2, critical Shields 0\\.045, grain 0\\.004 m, s 1\\.65, settling 0\\.001 m/s, hindered exponent 0, porosity 0\\.4, initial concentration 0\\.01; the bed is held"
    CHECK ${check_sed} sst --n-plotfiles 5 --settling 1 0.01 0.001 0 0.4)
flume_add_regtest(sediment_settling_m1 NPROCS 1
    INPUTS ${sed_settle}
    ARGS flume.plot_int=150 flume.sediment.hindered_exponent=1
         flume.sediment.initial_concentration=0.2
    CHECK ${check_sed} sst --n-plotfiles 5 --settling 1 0.2 0.001 1 0.4)
# From above the cap, c0 = 0.5 > (1 - p) / 2: the deposition is
# omega (1 - p), and c falls on a straight line to 0.3 at 166.7 s, then
# exponentially. FLUME's update is exact on both branches.
flume_add_regtest(sediment_settling_capped NPROCS 1
    INPUTS ${sed_settle}
    ARGS flume.plot_int=50 flume.stop_time=300 flume.sediment.settling_velocity=0.002
         flume.sediment.initial_concentration=0.5
    CHECK ${check_sed} sst --n-plotfiles 3 --settling 1 0.5 0.002 0 0.4)
# All the sediment settles in the first step (c0 = 1 - p, omega = 10 m/s,
# k dt = 220), with the bed changing: the deposit takes the whole depth,
# 0.11 m, and the depth must be 0, not h - (1 - p) h / (1 - p), which rounds
# to -1.4e-17 at h = 0.11, p = 0.4 and stopped the run as a negative depth.
# Every cell keeps its sediment and the surface stays at 0.11 m.
flume_add_regtest(sediment_settling_all NPROCS 1
    INPUTS ${sed_settle}
    ARGS flume.plot_int=1 flume.stop_time=20 flume.init.surface_elevation=0.11
         flume.sediment.bed_change=1 flume.sediment.settling_velocity=10
         flume.sediment.initial_concentration=0.6
    CHECK ${check_sed} sst --still 0.4 --conserve 0.4 --n-plotfiles 2)

# --- Equilibrium of uniform flow ---------------------------------------------------
# The endless channel of inputs_equilibrium: by 600 s the concentration in
# every cell is E / (2 omega) (m = 0) or (1 - sqrt(1 - 4 E / omega)) / 4
# (m = 1), E from the depth and discharge of the cell, to 1e-10.
flume_add_regtest(sediment_equilibrium_m0 NPROCS 3
    INPUTS ${sed_eq}
    CHECK ${check_sed} seq --manning 0.03 --equilibrium 0.05 0 ${sed_law} --rtol 1e-10)
flume_add_regtest(sediment_equilibrium_m1 NPROCS 1
    INPUTS ${sed_eq}
    ARGS flume.sediment.hindered_exponent=1
    CHECK ${check_sed} seq --manning 0.03 --equilibrium 0.05 1 ${sed_law} --rtol 1e-10)
# With the bed changing: the equilibrium is the same (the exchange stops),
# the sediment eroded from the bed is in the water to round-off, and the
# water balance closes with the column sediment_exchange (the pores of the
# eroded bed, 0.0128 m3). The depth grows by those pores while the
# concentration rises, so the approach is slower: 1e-9 at 600 s.
flume_add_regtest(sediment_equilibrium_bed NPROCS 3
    INPUTS ${sed_eq}
    ARGS flume.sediment.bed_change=1 flume.plot_int=500
    CHECK ${check_sed} seq --manning 0.03 --equilibrium 0.05 0 ${sed_law} --rtol 1e-9
          --conserve 0.4 --n-plotfiles 15)
if(TEST sediment_equilibrium_bed)
    set_tests_properties(sediment_equilibrium_bed PROPERTIES FIXTURES_SETUP sediment_equilibrium_bed)
    add_test(NAME sediment_equilibrium_bed_balance
        COMMAND ${check_bal} ${FLUME_TEST_RUN_DIR}/sediment_equilibrium_bed/water_balance.txt
                --expect-columns stored sediment_exchange)
    set_tests_properties(sediment_equilibrium_bed_balance PROPERTIES
                         FIXTURES_REQUIRED sediment_equilibrium_bed LABELS regression)
endif()
# Burn severity by row (Tests/Burn/severity_rows.asc: class j in row j, the
# Manning factors 1): the erosion coefficient of row j is 1e-5 times 1, 1.5,
# 2.5 and 4, and each row reaches its own equilibrium.
flume_add_regtest(sediment_equilibrium_burn NPROCS 2
    INPUTS ${sed_eq}
    ARGS flume.burn.severity_file=${CMAKE_CURRENT_SOURCE_DIR}/Burn/severity_rows.asc
         flume.burn.table=${CMAKE_CURRENT_SOURCE_DIR}/Burn/table_ones
         flume.sediment.burn_erosion_factors=1.5\ 2.5\ 4
    OUTPUT "FLUME: sediment: erosion coefficient times 1\\.5, 2\\.5, 4 on burn severity classes 1, 2, 3"
    CHECK ${check_sed} seq --manning 0.03 --equilibrium 0.05 0 ${sed_law} --rtol 1e-10
          --row-factors 1 1.5 2.5 4)

# With the bed held the water keeps no more sediment than (1 - p) h: an
# erosion coefficient 1e5 times that of the equilibrium deck would carry c
# far above 1 (E is above the largest deposition, omega p^m (1 - p)).
flume_add_regtest(sediment_equilibrium_held_cap NPROCS 2
    INPUTS ${sed_eq}
    ARGS flume.sediment.erosion_coefficient=1 flume.stop_time=100 flume.plot_int=500
    CHECK ${check_sed} seq --bounds 0.6 --n-plotfiles 2)

# --- An eroding sheet ------------------------------------------------------------------
# A uniform sheet on a periodic flat bed erodes with the bed changing: the
# depth, discharge, concentration and bed change of every cell after 10
# steps against the friction of FLUME and an RK4 integration of the
# exchange within each step (check_sediment.py --sheet), to 1e-3. Holding
# the entrainment of the start of each step misses the depth by 21 %.
flume_add_regtest(sediment_sheet NPROCS 1
    INPUTS ${sed_dir}/inputs_sheet
    CHECK ${check_sed} ssh --manning 0.01 --sheet 0.02 2 0.003 0.045 0.001 1.65 0.4
          --rtol 1e-3)

# --- A lake at rest over a bump --------------------------------------------------
# The sediment settles with the bed changing: the surface stays at 10 m and
# the water at rest in every cell, and each cell keeps its sediment
# (c h + (1 - p) bed_change = c0 h0), at both orders.
foreach(o 1 2)
    flume_add_regtest(sediment_bump_order${o} NPROCS 3
        INPUTS ${sed_dir}/inputs_bump
        ARGS flume.bed.file=${sed_dir}/bump.asc flume.order=${o}
        CHECK ${check_sed} sbu --still 0.4 --conserve 0.4 --n-plotfiles 10)
endforeach()

# --- A dam break over an uneven bed ------------------------------------------------
# Without erosion or settling a uniform concentration stays uniform in every
# wet cell, across wet-dry fronts, at both orders.
foreach(o 1 2)
    flume_add_regtest(sediment_dam_uniform_order${o} NPROCS 4
        INPUTS ${sed_dam}
        ARGS ${sed_dam_keys} flume.order=${o} flume.sediment.erosion_coefficient=0
             flume.sediment.settling_velocity=0
        CHECK ${check_sed} sdb --uniform 0.005 --conserve 0.4 --n-plotfiles 8)
endforeach()
# --- Clear water flushes a channel ---------------------------------------------------
# The water entering across x = 0 carries no sediment: the 2 m3 of the
# start leave across x = 100 m (the log's column out), the sediment balance
# closes, and every cell keeps 0 <= c <= c0, at both orders. Order 1 on
# 1 rank, so that builds without MPI run it.
foreach(o 1 2)
    flume_add_regtest(sediment_flush_order${o} NPROCS ${o}
        INPUTS ${sed_dir}/inputs_flush
        ARGS flume.bc.in.file=${sed_dir}/hydrograph_flush.txt flume.order=${o}
        CHECK ${check_sed} sfl --bounds 0.01 --expect-out 1.99 --n-plotfiles 20)
endforeach()

# The hydraulics of clear water: with bed_change = 0 the depth and the
# discharges are those of the run without flume.sediment.*, to the bit
# (on other ranks: the plotfiles are compared cell by cell), at both orders.
# The reference at order 1 writes a checkpoint without sediment.
set(sed_order1 flume.check_int=400)
set(sed_order2 flume.order=2 flume.cfl=0.5)
foreach(o 1 2)
    set(ref sediment_dam_clear_reference)
    set(run sediment_dam_clear_water)
    if(o EQUAL 2)
        set(ref ${ref}_order2)
        set(run ${run}_order2)
    endif()
    flume_add_regtest(${ref} NPROCS 2
        INPUTS ${sed_dam}
        ARGS ${sed_order${o}}
        CHECK ${check_rs} --expect sdb00000)
    if(TEST ${ref})
        set_tests_properties(${ref} PROPERTIES FIXTURES_SETUP ${ref})
        flume_add_regtest(${run} NPROCS 4
            INPUTS ${sed_dam}
            ARGS ${sed_dam_keys} ${sed_order${o}}
            CHECK ${compare_pf} sdb ${FLUME_TEST_RUN_DIR}/${ref} --cells
                  --skip-var concentration --skip-var bed_change)
        if(TEST ${run})
            set_tests_properties(${run} PROPERTIES FIXTURES_REQUIRED ${ref})
        endif()
    endif()
endforeach()
# Erosion and deposition with the bed changing, at order 2: the sediment of
# the water and the bed is held, both balances close, and checkpoints are
# written for the restarts (which run at order 2 too).
flume_add_regtest(sediment_dam_bed_reference NPROCS 4
    INPUTS ${sed_dam}
    ARGS ${sed_dam_keys} ${sed_order2} flume.sediment.bed_change=1 flume.check_int=400
    CHECK ${check_sed} sdb --conserve 0.4 --n-plotfiles 8)
if(TEST sediment_dam_bed_reference)
    set_tests_properties(sediment_dam_bed_reference PROPERTIES
                         FIXTURES_SETUP sediment_dam_bed_reference)
    add_test(NAME sediment_dam_bed_balance
        COMMAND ${check_bal} ${FLUME_TEST_RUN_DIR}/sediment_dam_bed_reference/water_balance.txt
                --expect-columns stored sediment_exchange)
    set_tests_properties(sediment_dam_bed_balance PROPERTIES
                         FIXTURES_REQUIRED sediment_dam_bed_reference LABELS regression)
endif()
# Restarts: the same ranks (every plotfile and both balances to the bit,
# the logs rewound from step 550 and cut short), and other ranks (the
# plotfiles to the bit, the balances to round-off). The bed of the restart is
# the bed of the inputs plus the bed change of the checkpoint.
flume_add_restart_test(sediment_restart_np4_np4 REFERENCE sediment_dam_bed_reference
    INPUTS ${sed_dam}
    FIRST_NPROCS 4 RESTART_NPROCS 4
    FIRST_ARGS ${sed_dam_keys} ${sed_order2} flume.sediment.bed_change=1 flume.check_int=400
               flume.max_step=550
    RESTART_ARGS ${sed_dam_keys} ${sed_order2} flume.sediment.bed_change=1 flume.check_int=400
                 flume.restart=chk00400
    CHECK_ARGS --prefix sdb --gauges 0 --rewound --cut-line)
flume_add_restart_test(sediment_restart_np2_np3 REFERENCE sediment_dam_bed_reference
    INPUTS ${sed_dam}
    FIRST_NPROCS 2 RESTART_NPROCS 3
    FIRST_ARGS ${sed_dam_keys} ${sed_order2} flume.sediment.bed_change=1 flume.check_int=400
               flume.max_step=400
    RESTART_ARGS ${sed_dam_keys} ${sed_order2} flume.sediment.bed_change=1 flume.check_int=400
                 flume.restart=chk00400
    CHECK_ARGS --prefix sdb --gauges 0 --balance-rtol 1e-13)

# --- Inputs that stop the run ------------------------------------------------------
# Every range, every key needed with another, and every feature that cannot
# go with the sediment, named in one line.
set(sed_keys flume.sediment.erosion_coefficient=0 flume.sediment.critical_shields=0.045
    flume.sediment.grain_diameter=0.004 flume.sediment.relative_density=1.65
    flume.sediment.settling_velocity=0.001 flume.sediment.hindered_exponent=0
    flume.sediment.porosity=0.4)
set(sed_ok ${ok} ${sed_keys})
foreach(case
        "erosion_coefficient;-1;>= 0 and <= 1000000 \\(m\\^1\\.2\\)"
        "critical_shields;0;> 0 and <= 10 \\(no unit\\)"
        "grain_diameter;0;> 0 and <= 1 \\(m\\)"
        "relative_density;21;> 0 and <= 20 \\(no unit\\)"
        "settling_velocity;-0.1;>= 0 and <= 10 \\(m/s\\)"
        "hindered_exponent;11;>= 0 and <= 10 \\(no unit\\)"
        "porosity;1;>= 0 and < 1 \\(no unit\\)")
    list(GET case 0 key)
    list(GET case 1 value)
    list(GET case 2 range)
    flume_add_abort_test(abort_sediment_${key}
        EXPECT "flume\\.sediment\\.${key} must be ${range}; it is ${value}"
        ARGS ${sed_ok} flume.sediment.${key}=${value})
endforeach()
flume_add_abort_test(abort_sediment_nan
    EXPECT "flume\\.sediment\\.settling_velocity must be finite"
    ARGS ${sed_ok} flume.sediment.settling_velocity=nan)
flume_add_abort_test(abort_sediment_missing
    EXPECT "flume\\.sediment\\.porosity is required when any of flume\\.sediment\\.erosion_coefficient, critical_shields, grain_diameter, relative_density, settling_velocity, hindered_exponent and porosity is given: the sediment needs all seven"
    ARGS ${ok} flume.sediment.erosion_coefficient=0 flume.sediment.critical_shields=0.045
         flume.sediment.grain_diameter=0.004 flume.sediment.relative_density=1.65
         flume.sediment.settling_velocity=0.001 flume.sediment.hindered_exponent=0)
flume_add_abort_test(abort_sediment_initial_range
    EXPECT "flume\\.sediment\\.initial_concentration must be >= 0 and <= 1 - flume\\.sediment\\.porosity \\(0\\.59+8\\); it is 0\\.69+6"
    ARGS ${sed_ok} flume.sediment.initial_concentration=0.7)
flume_add_abort_test(abort_sediment_bed_change_range
    EXPECT "flume\\.sediment\\.bed_change must be >= 0 and <= 1; it is 2"
    ARGS ${sed_ok} flume.sediment.bed_change=2)
foreach(key initial_concentration bed_change)
    flume_add_abort_test(abort_sediment_${key}_alone
        EXPECT "flume\\.sediment\\.${key} is read only with the flume\\.sediment\\.\\* keys"
        ARGS ${ok} flume.sediment.${key}=0)
endforeach()
flume_add_abort_test(abort_sediment_burn_factors_count
    EXPECT "flume\\.sediment\\.burn_erosion_factors needs exactly 3 values \\(classes 1, 2 and 3\\); it has 2"
    ARGS ${sed_ok} flume.sediment.burn_erosion_factors=1\ 2)
flume_add_abort_test(abort_sediment_burn_factors_range
    EXPECT "flume\\.sediment\\.burn_erosion_factors: each factor must be > 0 and <= 1e6; the factor of class 2 is 0"
    ARGS ${sed_ok} flume.sediment.burn_erosion_factors=1\ 0\ 2)
flume_add_abort_test(abort_sediment_burn_factors_no_map
    EXPECT "flume\\.sediment\\.burn_erosion_factors is read only with flume\\.burn\\.severity_file: the factors act by severity class"
    ARGS ${sed_ok} flume.sediment.burn_erosion_factors=1\ 2\ 3)
flume_add_abort_test(abort_sediment_burn_factors_no_erosion
    EXPECT "flume\\.sediment\\.burn_erosion_factors is read only with flume\\.sediment\\.erosion_coefficient above 0: the factors multiply it"
    ARGS ${sed_ok} flume.burn.severity_file=${CMAKE_CURRENT_SOURCE_DIR}/Burn/severity_rows.asc
         flume.burn.table=${CMAKE_CURRENT_SOURCE_DIR}/Burn/table_ones
         flume.sediment.burn_erosion_factors=1\ 2\ 3)
flume_add_abort_test(abort_sediment_burn_factors_alone
    EXPECT "flume\\.sediment\\.burn_erosion_factors is read only with the flume\\.sediment\\.\\* keys"
    ARGS ${ok} flume.sediment.burn_erosion_factors=1\ 2\ 3)
flume_add_abort_test(abort_sediment_no_manning
    EXPECT "flume\\.sediment\\.erosion_coefficient above 0 needs Manning friction \\(flume\\.friction\\.manning or flume\\.friction\\.manning_file\\): the bed shear of the erosion law is the Manning stress"
    ARGS ${sed_ok} flume.sediment.erosion_coefficient=0.01)
# Features that move water by another path than the fluxes between cells,
# each with all its own keys, so that the sediment stops the run.
set(sed_moves "The flume\\.sediment\\.\\* keys cannot be used with")
set(sed_moves_end "the water it moves would leave its sediment behind")
flume_add_abort_test(abort_sediment_with_culverts
    EXPECT "${sed_moves} flume\\.culverts\\.names: ${sed_moves_end}"
    ARGS ${sed_ok} flume.culverts.names=c flume.culverts.c.end1=2.5\ 3.5
         flume.culverts.c.end2=5.5\ 3.5 flume.culverts.c.width=0.2 flume.culverts.c.height=0.1
         flume.culverts.c.invert=0 flume.culverts.c.discharge_coefficient=0.6)
flume_add_abort_test(abort_sediment_with_pumps
    EXPECT "${sed_moves} flume\\.pumps\\.names: ${sed_moves_end}"
    ARGS ${sed_ok} flume.pumps.names=p flume.pumps.p.intake=2.5\ 3.5
         flume.pumps.p.outlet=5.5\ 5.5 flume.pumps.p.rate=0.01)
flume_add_abort_test(abort_sediment_with_drains
    EXPECT "${sed_moves} flume\\.drains\\.names: ${sed_moves_end}"
    ARGS ${sed_ok} flume.drains.names=g flume.drains.g.location=2\ 2
         flume.drains.g.perimeter=1 flume.drains.g.area=0.1)
flume_add_abort_test(abort_sediment_with_channels
    EXPECT "${sed_moves} flume\\.channels\\.names: ${sed_moves_end}"
    ARGS ${ch_grid} ${ch_ok} ${sed_keys})
if(FLUME_WITH_SWMM)
    flume_add_abort_test(abort_sediment_with_sewer
        EXPECT "${sed_moves} flume\\.sewer\\.inp_file: ${sed_moves_end}"
        ARGS ${rok} ${sed_keys} flume.drains.names=g flume.drains.g.location=12\ 12
             flume.drains.g.perimeter=1 flume.drains.g.area=0.1 flume.drains.g.node=J1
             flume.sewer.inp_file=${CMAKE_CURRENT_SOURCE_DIR}/Sewer/pipe.inp
             flume.sewer.nodes_file=${CMAKE_CURRENT_SOURCE_DIR}/Sewer/nodes_pipe.txt)
endif()
# Features that keep the bed of the start, with bed_change = 1.
set(sed_fixed "flume\\.sediment\\.bed_change = 1 cannot be used with")
set(sed_fixed_end "it keeps the bed elevation of the start")
flume_add_abort_test(abort_sediment_bed_change_with_weirs
    EXPECT "${sed_fixed} flume\\.weirs\\.names: ${sed_fixed_end}"
    ARGS ${sed_ok} flume.sediment.bed_change=1 flume.weirs.names=w flume.weirs.w.start=4\ 0
         flume.weirs.w.end=4\ 8 flume.weirs.w.crest=1 flume.weirs.w.discharge_coefficient=1)
flume_add_abort_test(abort_sediment_bed_change_with_bridges
    EXPECT "${sed_fixed} flume\\.bridges\\.names: ${sed_fixed_end}"
    ARGS ${sed_ok} flume.sediment.bed_change=1 flume.bridges.names=b flume.bridges.b.start=4\ 0
         flume.bridges.b.end=4\ 8 flume.bridges.b.low_chord=1.2 flume.bridges.b.high_chord=1.8
         flume.bridges.b.opening_coefficient=0.8 flume.bridges.b.deck_coefficient=1)
flume_add_abort_test(abort_sediment_bed_change_with_pressure
    EXPECT "${sed_fixed} an air pressure \\(flume\\.surge\\.pressure_gradient, \\.file, \\.pressure_grids or \\.erf_pressure\\): ${sed_fixed_end}"
    ARGS ${sed_ok} flume.sediment.bed_change=1 flume.surge.pressure_gradient=1\ 0)
flume_add_abort_test(abort_sediment_bed_change_with_pressure_file
    EXPECT "${sed_fixed} an air pressure \\(flume\\.surge\\.pressure_gradient, \\.file, \\.pressure_grids or \\.erf_pressure\\): ${sed_fixed_end}"
    ARGS ${sed_ok} flume.sediment.bed_change=1
         flume.surge.file=${CMAKE_CURRENT_SOURCE_DIR}/Surge/storm.txt
         flume.surge.drag_coefficient=0.0012)
flume_add_abort_test(abort_sediment_bed_change_with_buildings
    EXPECT "${sed_fixed} flume\\.buildings\\.file: ${sed_fixed_end}"
    ARGS ${sed_ok} flume.sediment.bed_change=1
         flume.buildings.file=${CMAKE_CURRENT_SOURCE_DIR}/Sediment/bump.asc)
flume_add_abort_test(abort_sediment_bed_change_with_rating_curve
    EXPECT "${sed_fixed} a normal_depth or rating_curve segment \\(flume\\.bc\\.<name>\\.type\\): ${sed_fixed_end}"
    ARGS ${sed_ok} flume.sediment.bed_change=1 flume.bc.segments=s flume.bc.s.side=xhi
         flume.bc.s.type=rating_curve
         flume.bc.s.file=${CMAKE_CURRENT_SOURCE_DIR}/RatingCurve/curve_flat.txt)
flume_add_abort_test(abort_sediment_bed_change_with_critical_elevation
    EXPECT "${sed_fixed} flume\\.gauges\\.<name>\\.critical_elevation: ${sed_fixed_end}"
    ARGS ${sed_ok} flume.sediment.bed_change=1 flume.gauges.names=g flume.gauges.g.location=1\ 1
         flume.gauges.g.critical_elevation=1)
flume_add_abort_test(abort_sediment_bed_change_with_normal_depth
    EXPECT "${sed_fixed} a normal_depth or rating_curve segment \\(flume\\.bc\\.<name>\\.type\\): ${sed_fixed_end}"
    ARGS ${sed_ok} flume.sediment.bed_change=1 flume.friction.manning=0.03 flume.bc.segments=s
         flume.bc.s.side=xhi flume.bc.s.type=normal_depth flume.bc.s.slope=0.01)
# Restarts that change the sediment.
rs_abort(abort_sediment_restart_parameters sediment_dam_bed_reference
    EXPECT "its sediment parameters \\(flume\\.sediment\\.erosion_coefficient, critical_shields, grain_diameter, relative_density, settling_velocity, hindered_exponent, porosity, bed_change and burn_erosion_factors\\) differ from those of the inputs"
    ARGS ${sed_dam} ${sed_dam_keys} flume.sediment.bed_change=1 flume.sediment.settling_velocity=0.03
         flume.restart=${FLUME_TEST_RUN_DIR}/sediment_dam_bed_reference/chk00400)
rs_abort(abort_sediment_restart_bed_change sediment_dam_bed_reference
    EXPECT "its sediment parameters .* differ from those of the inputs"
    ARGS ${sed_dam} ${sed_dam_keys} flume.restart=${FLUME_TEST_RUN_DIR}/sediment_dam_bed_reference/chk00400)
rs_abort(abort_sediment_restart_added sediment_dam_clear_reference
    EXPECT "its sources \\(manning_friction\\) differ from those of the inputs \\(manning_friction sediment\\)"
    ARGS ${sed_dam} ${sed_dam_keys}
         flume.restart=${FLUME_TEST_RUN_DIR}/sediment_dam_clear_reference/chk00400)
rs_abort(abort_sediment_restart_removed sediment_dam_bed_reference
    EXPECT "its sources \\(manning_friction sediment\\) differ from those of the inputs \\(manning_friction\\)"
    ARGS ${sed_dam} flume.restart=${FLUME_TEST_RUN_DIR}/sediment_dam_bed_reference/chk00400)
