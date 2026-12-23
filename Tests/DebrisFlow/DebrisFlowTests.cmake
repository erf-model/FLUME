# ---------------------------------------------------------------------------
# Debris-flow friction and bulking (flume.friction.model = quadratic or
# voellmy, flume.debris.*; Tests/DebrisFlow/README.md). Included from
# Tests/CMakeLists.txt, which defines the functions and ${ok}.
#
# Tests/DebrisFlow/check_debris.py computes each answer from the keys: the
# discharge of uniform flow down a plane (a Riccati equation), the stop of
# slowing Voellmy flow, the deposit a yield holds on flat ground, and a still
# step of depth at 0.99 and 1.01 of the yield of the face lock.
# ---------------------------------------------------------------------------
set(deb_dir ${CMAKE_CURRENT_SOURCE_DIR}/DebrisFlow)
set(check_deb ${Python3_EXECUTABLE} ${deb_dir}/check_debris.py)
set(check_deb_bal ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_balance.py)
# The Glenwood 1 sample of O'Brien and Julien (1988, Table 2) in SI units:
# tau_y = 3.45e-3 exp(20.1 C) Pa, eta = 2.83e-4 exp(23.0 C) Pa s.
set(deb_glenwood flume.friction.model=quadratic flume.friction.manning=0.05
    flume.friction.yield_stress=3.45e-3\ 20.1 flume.friction.viscosity=2.83e-4\ 23.0)
# The law for the checker: alpha_y beta_y alpha_v beta_v K C s n.
set(deb_law_04 --quadratic 3.45e-3 20.1 2.83e-4 23.0 24 0.4 1.65 0.05)
set(deb_law_05 --quadratic 3.45e-3 20.1 2.83e-4 23.0 24 0.5 1.65 0.05)
# Sediment that neither erodes nor settles: a concentration that only moves.
set(deb_sediment flume.sediment.erosion_coefficient=0 flume.sediment.critical_shields=0.045
    flume.sediment.grain_diameter=0.001 flume.sediment.relative_density=1.65
    flume.sediment.settling_velocity=0 flume.sediment.hindered_exponent=0
    flume.sediment.porosity=0.4)
set(deb_voellmy flume.friction.model=voellmy flume.friction.voellmy_mu=0.1
    flume.friction.voellmy_xi=500)
set(deb_slope_02 flume.bed.slope=-0.02\ 0 flume.init.surface_slope=-0.02\ 0)
set(deb_slope_15 flume.bed.slope=-0.15\ 0 flume.init.surface_slope=-0.15\ 0
    flume.init.surface_elevation=9.9)

# --- Quadratic law: uniform flow down a plane ------------------------------
# 0.5 m of mixture at C = 0.4 from rest on a slope of 0.05, 8 boxes on 3
# ranks: g H S = 0.245 m2/s2 against a yield of 0.0063 m2/s2. At 20 s the
# discharge is the closed form to the time error of the scheme (1.4e-4).
flume_add_regtest(debris_quadratic_uniform NPROCS 3
    INPUTS ${deb_dir}/inputs_uniform
    ARGS ${deb_glenwood} flume.debris.concentration=0.4
    OUTPUT "quadratic friction \\(O'Brien et al\\. 1993\\): tau_y = 0\\.00345 exp\\(20\\.1 C\\) Pa, eta = 0\\.000283 exp\\(23 C\\) Pa s, K = 24"
    CHECK ${check_deb} uniform deb --time 20 --depth 0.5 --slope -0.05 0 ${deb_law_04}
          --q-rtol 5e-4)
# At 600 s the flow is steady: the root q1 to round-off.
flume_add_regtest(debris_quadratic_uniform_steady NPROCS 2
    INPUTS ${deb_dir}/inputs_uniform
    ARGS ${deb_glenwood} flume.debris.concentration=0.4 flume.stop_time=600
    CHECK ${check_deb} uniform deb --time 600 --depth 0.5 --slope -0.05 0 ${deb_law_04}
          --q-rtol-eps 4096)
# The concentration from the transported sediment, uniform at 0.4, with no
# erosion and no settling: the same law in every cell, the same answer.
flume_add_regtest(debris_quadratic_sediment NPROCS 3
    INPUTS ${deb_dir}/inputs_uniform
    ARGS ${deb_glenwood} ${deb_sediment} flume.sediment.initial_concentration=0.4
    OUTPUT "quadratic friction: C from the transported sediment, s = 1\\.65"
    CHECK ${check_deb} uniform deb --time 20 --depth 0.5 --slope -0.05 0 ${deb_law_04}
          --q-rtol 5e-4 --extra-vars concentration bed_change)
# The yield depth tau_y / (rho_m g S) = 0.2231 m at C = 0.5 on a slope of
# 0.02 (Huang and Garcia 1998, Eq. 3.3). At 0.98 of it the mixture does not
# start: every cell stays at rest, exactly.
flume_add_regtest(debris_quadratic_below_yield NPROCS 2
    INPUTS ${deb_dir}/inputs_uniform
    ARGS ${deb_glenwood} flume.debris.concentration=0.5 ${deb_slope_02}
         flume.init.surface_elevation=10.138648 flume.stop_time=100
    CHECK ${check_deb} uniform deb --time 100 --depth 0.218648 --slope -0.02 0 ${deb_law_05}
          --rest)
# At 1.02 of it the mixture flows, and is steady at 100 s.
flume_add_regtest(debris_quadratic_above_yield NPROCS 2
    INPUTS ${deb_dir}/inputs_uniform
    ARGS ${deb_glenwood} flume.debris.concentration=0.5 ${deb_slope_02}
         flume.init.surface_elevation=10.147572 flume.stop_time=100
    CHECK ${check_deb} uniform deb --time 100 --depth 0.227572 --slope -0.02 0 ${deb_law_05}
          --q-rtol-eps 4096)

# --- Voellmy law ------------------------------------------------------------
# mu = 0.1, xi = 500 m/s2, 0.5 m deep from rest on a slope of 0.15: g H S =
# 0.736 m2/s2 against mu g H = 0.491 m2/s2. At 5 s (accelerating) and at
# 300 s (steady).
flume_add_regtest(debris_voellmy_uniform NPROCS 3
    INPUTS ${deb_dir}/inputs_uniform
    ARGS ${deb_voellmy} ${deb_slope_15} flume.stop_time=5
    OUTPUT "Voellmy friction"
    CHECK ${check_deb} uniform deb --time 5 --depth 0.5 --slope -0.15 0 --voellmy 0.1 500
          --q-rtol 5e-3)
flume_add_regtest(debris_voellmy_uniform_steady NPROCS 2
    INPUTS ${deb_dir}/inputs_uniform
    ARGS ${deb_voellmy} ${deb_slope_15} flume.stop_time=300
    CHECK ${check_deb} uniform deb --time 300 --depth 0.5 --slope -0.15 0 --voellmy 0.1 500
          --q-rtol-eps 4096)
# On the slope of 0.05 (below mu) water starting at 2 m/s slows along the
# tangent law and stops at 3.71 s. At 2 s it is slowing; at 10 s every cell is
# at rest, exactly.
flume_add_regtest(debris_voellmy_slowing NPROCS 2
    INPUTS ${deb_dir}/inputs_uniform
    ARGS ${deb_voellmy} flume.init.velocity=2\ 0 flume.stop_time=2
    CHECK ${check_deb} uniform deb --time 2 --depth 0.5 --slope -0.05 0 --voellmy 0.1 500
          --speed0 2 --q-rtol 1e-2)
flume_add_regtest(debris_voellmy_stops NPROCS 3
    INPUTS ${deb_dir}/inputs_uniform
    ARGS ${deb_voellmy} flume.init.velocity=2\ 0 flume.stop_time=10
    CHECK ${check_deb} uniform deb --time 10 --depth 0.5 --slope -0.05 0 --voellmy 0.1 500
          --speed0 2)

# --- Order 1 --------------------------------------------------------------
# At first order the bed drives a layer on a slope S with g S (h - S dx / 2)
# (Docs, Manning friction, Limitations). Voellmy, mu = 0.2, on a slope of
# 0.3, 0.5 m deep from rest: at 5 s the discharge is the closed form with
# that drive (0.238 m2/s; with g h S it would be 1.88 m2/s).
set(deb_slope_30 flume.order=1 flume.bed.slope=-0.3\ 0 flume.init.surface_slope=-0.3\ 0)
set(deb_voellmy_02 flume.friction.model=voellmy flume.friction.voellmy_mu=0.2
    flume.friction.voellmy_xi=500)
flume_add_regtest(debris_voellmy_order1 NPROCS 2
    INPUTS ${deb_dir}/inputs_uniform
    ARGS ${deb_voellmy_02} ${deb_slope_30} flume.init.surface_elevation=9.3
         flume.stop_time=5
    OUTPUT "note: at flume\\.order = 1 the bed drives a layer on a slope S with g S \\(h - S dx / 2\\)"
    CHECK ${check_deb} uniform deb --time 5 --depth 0.5 --slope -0.3 0 --voellmy 0.2 500
          --first-order-dx 1 --q-rtol 2e-3)
# 0.15 m deep the reduced drive, g S (h - 0.15), is below mu g h: the layer
# stays at rest, where g h S would start it.
flume_add_regtest(debris_voellmy_order1_held NPROCS 2
    INPUTS ${deb_dir}/inputs_uniform
    ARGS ${deb_voellmy_02} ${deb_slope_30} flume.init.surface_elevation=8.95
         flume.stop_time=5
    CHECK ${check_deb} uniform deb --time 5 --depth 0.15 --slope -0.3 0 --voellmy 0.2 500
          --first-order-dx 1 --rest)

# --- The face yield lock ----------------------------------------------------
# A still step of depth across one face, the pressure force across it 0.99
# and 1.01 of the yield of the face: Y0 = tau_y / rho_m = 0.04377 m2/s2 for
# the quadratic law at C = 0.5; mu g (h_L + h_R) / 2 for the Voellmy law,
# where the test is a surface step of 0.99 and 1.01 mu dx.
flume_add_regtest(debris_lock_quadratic_holds NPROCS 2
    INPUTS ${deb_dir}/inputs_step
    ARGS ${deb_glenwood} flume.debris.concentration=0.5
         flume.init.surface_elevation=0.3143805175629159
    CHECK ${check_deb} still stp --time 5 --rest)
flume_add_regtest(debris_lock_quadratic_opens NPROCS 2
    INPUTS ${deb_dir}/inputs_step
    ARGS ${deb_glenwood} flume.debris.concentration=0.5
         flume.init.surface_elevation=0.3146642605862012
    CHECK ${check_deb} still stp --time 5 --moves)
# The quadratic law with the concentration of the sediment, 0.5 in every
# cell (no erosion, no settling): the same yield, the same step held.
flume_add_regtest(debris_lock_sediment_holds NPROCS 2
    INPUTS ${deb_dir}/inputs_step
    ARGS ${deb_glenwood} ${deb_sediment} flume.sediment.initial_concentration=0.5
         flume.init.surface_elevation=0.3143805175629159
    CHECK ${check_deb} still stp --time 5 --rest --extra-vars concentration bed_change)
flume_add_regtest(debris_lock_voellmy_holds NPROCS 1
    INPUTS ${deb_dir}/inputs_step
    ARGS ${deb_voellmy} flume.init.surface_elevation=0.399
    CHECK ${check_deb} still stp --time 5 --rest)
flume_add_regtest(debris_lock_voellmy_opens NPROCS 1
    INPUTS ${deb_dir}/inputs_step
    ARGS ${deb_voellmy} flume.init.surface_elevation=0.401
    CHECK ${check_deb} still stp --time 5 --moves)

# --- Dam break to a deposit -------------------------------------------------
# 10 m of mixture 1 m deep at C = 0.5 spreads on a flat bed and stops: the
# front is the closed form 29.32 m within a cell, the surface stands at the
# yield (h dh/dx = -Y / g) to 0.5 %, and nothing moves at 200 s.
flume_add_regtest(debris_deposit NPROCS 4
    INPUTS ${deb_dir}/inputs_deposit
    ARGS flume.debris.concentration=0.5
    CHECK ${check_deb} deposit dep --time 200 --reservoir 10 1 ${deb_law_05}
          --front-cells 1 --slope-rtol 5e-3)

# The same with the concentration carried by the sediment (0.5 in every wet
# cell, no erosion, no settling), on 4 ranks, writing checkpoints. A restart
# from step 2000 on 4 and on 3 ranks gives every plotfile of the reference to
# the bit: the sediment, read back into its field, gives the friction and
# the lock their concentration again.
flume_add_regtest(debris_deposit_sediment_reference NPROCS 4
    INPUTS ${deb_dir}/inputs_deposit
    ARGS ${deb_sediment} flume.sediment.initial_concentration=0.5 flume.check_int=2000
         flume.plot_int=2000
    CHECK ${check_deb} deposit dep --time 200 --reservoir 10 1 ${deb_law_05}
          --front-cells 1 --slope-rtol 5e-3 --extra-vars concentration bed_change)
if(TEST debris_deposit_sediment_reference)
    set_tests_properties(debris_deposit_sediment_reference PROPERTIES
                         FIXTURES_SETUP debris_deposit_sediment_reference)
endif()
foreach(np 4 3)
    flume_add_restart_test(debris_restart_np4_np${np} REFERENCE debris_deposit_sediment_reference
        INPUTS ${deb_dir}/inputs_deposit
        FIRST_NPROCS 4 RESTART_NPROCS ${np}
        FIRST_ARGS ${deb_sediment} flume.sediment.initial_concentration=0.5
                   flume.check_int=2000 flume.plot_int=2000 flume.max_step=2500
        RESTART_ARGS ${deb_sediment} flume.sediment.initial_concentration=0.5
                     flume.check_int=2000 flume.plot_int=2000 flume.restart=chk02000
        CHECK_ARGS --prefix dep --gauges 0 --rewound --cut-line)
endforeach()

# --- Bulking of the water that enters ---------------------------------------
# flume.debris.concentration = 0.2 multiplies the hydrographs by
# 1 / (1 - 0.2) = 1.25: the basins of Tests/Inflow (boundary segments) and
# Tests/InflowSource (inflows inside) take 250 and 325 m3 in place of 200
# and 260 m3, and hold 800 + 575 m3, to round-off.
flume_add_regtest(debris_bulking_boundary NPROCS 4
    INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/Inflow/inputs_basin
    ARGS flume.bc.a.file=${CMAKE_CURRENT_SOURCE_DIR}/Inflow/hydrograph_triangle.txt
         flume.bc.b.file=${CMAKE_CURRENT_SOURCE_DIR}/Inflow/hydrograph_steps.txt
         flume.debris.concentration=0.2
    OUTPUT "inflow a: discharge bulked by 1 / \\(1 - 0\\.2\\) = 1\\.25"
    CHECK ${check_deb_bal} --expect-columns stored in_a in_b
          --expect-final in_a=250 in_b=325 stored=1375)
flume_add_regtest(debris_bulking_source NPROCS 4
    INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/InflowSource/inputs_basin
    ARGS flume.inflows.a.file=${CMAKE_CURRENT_SOURCE_DIR}/Inflow/hydrograph_triangle.txt
         flume.inflows.b.file=${CMAKE_CURRENT_SOURCE_DIR}/Inflow/hydrograph_steps.txt
         flume.debris.concentration=0.2
    OUTPUT "inflow a: discharge bulked by 1\\.25"
    CHECK ${check_deb_bal} --expect-columns stored inflow_a inflow_b
          --expect-final inflow_a=250 inflow_b=325 stored=1375)

# A sub-grid channel (the subcritical case of Tests/Channels/Pseudo2D, on
# inputs_channel) fed with 20 m3/s, then with Tests/Inflow/hydrograph_steady.txt
# (4 m3/s): in 100 s it takes 20 x 1.25 x 100 = 2500 m3 and 4 x 1.25 x 100 =
# 500 m3.
set(deb_p2d ${CMAKE_CURRENT_SOURCE_DIR}/Channels/Pseudo2D)
set(deb_channel flume.bed.file=${deb_p2d}/bed_subcritical_b1.asc
    flume.channels.c.file=${deb_p2d}/channel_subcritical_b1.txt
    flume.channels.c.manning=0.03 flume.channels.c.outlet=level
    flume.channels.c.outlet_level=0.9020213840997257
    flume.init.surface_elevation=0.9020213840997257 flume.stop_time=100
    flume.debris.concentration=0.2)
flume_add_regtest(debris_bulking_channel NPROCS 1
    INPUTS ${deb_dir}/inputs_channel
    ARGS ${deb_channel} flume.channels.c.inflow=20
    OUTPUT "channel c: inflow bulked by 1\\.25"
    CHECK ${check_deb_bal} --expect-final channel_c_inflow=2500)
flume_add_regtest(debris_bulking_channel_file NPROCS 1
    INPUTS ${deb_dir}/inputs_channel
    ARGS ${deb_channel}
         flume.channels.c.inflow_file=${CMAKE_CURRENT_SOURCE_DIR}/Inflow/hydrograph_steady.txt
    OUTPUT "channel c: inflow bulked by 1\\.25"
    CHECK ${check_deb_bal} --expect-final channel_c_inflow=500)

# --- The Manning law, named: the same answer as the default ----------------
flume_add_regtest(debris_manning_named NPROCS 1
    INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/Friction/inputs
    ARGS flume.friction.model=manning
    OUTPUT "FLUME: sources: manning_friction"
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_plotfiles.py fric
          ${FLUME_TEST_RUN_DIR}/friction_channel)
if(TEST friction_channel AND TEST debris_manning_named)
    # Appended: Tests/SteepSlopes names a fixture of the same run too.
    set_property(TEST friction_channel APPEND PROPERTY FIXTURES_SETUP friction_default)
    set_tests_properties(debris_manning_named PROPERTIES FIXTURES_REQUIRED friction_default)
endif()

# --- Inputs that abort ------------------------------------------------------
set(deb_q ${ok} ${deb_glenwood} flume.debris.concentration=0.4)
set(deb_qkeys flume.friction.model=quadratic flume.friction.manning=0.05
    flume.debris.concentration=0.4)
foreach(case
        "yield_stress;-1 20;yield_stress \\(alpha\\) must be >= 0 and <= 100000 \\(Pa\\); it is -1"
        "yield_stress;1 61;yield_stress \\(beta\\) must be >= 0 and <= 60 \\(no unit\\); it is 61"
        "viscosity;20000 1;viscosity \\(alpha\\) must be >= 0 and <= 10000 \\(Pa s\\); it is 20000"
        "viscosity;1 -1;viscosity \\(beta\\) must be >= 0 and <= 60 \\(no unit\\); it is -1"
        "viscosity;1 2 3;viscosity needs exactly 2 values \\(alpha beta\\); it has 3"
        "viscosity;nan 2;viscosity must be two finite reals \\(alpha beta\\)"
        "laminar_resistance;20;laminar_resistance must be >= 24 and <= 100000 \\(no unit\\); it is 20"
        "laminar_resistance;2e5;laminar_resistance must be >= 24 and <= 100000 \\(no unit\\); it is 200000"
        "yield_stress;2e5 1;yield_stress \\(alpha\\) must be >= 0 and <= 100000 \\(Pa\\); it is 200000")
    list(GET case 0 key)
    list(GET case 1 value)
    list(GET case 2 msg)
    string(MAKE_C_IDENTIFIER "${value}" tag)
    flume_add_abort_test(abort_debris_${key}_${tag}
        EXPECT "flume\\.friction\\.${msg}"
        ARGS ${deb_q} "flume.friction.${key}=${value}")
endforeach()
foreach(case
        "voellmy_mu;1.5;voellmy_mu must be >= 0 and <= 1 \\(no unit\\); it is 1\\.5"
        "voellmy_xi;0;voellmy_xi must be > 0 and <= 100000 \\(m/s2\\); it is 0"
        "voellmy_mu;-0.1;voellmy_mu must be >= 0 and <= 1 \\(no unit\\); it is -0\\.1"
        "voellmy_xi;2e5;voellmy_xi must be > 0 and <= 100000 \\(m/s2\\); it is 200000")
    list(GET case 0 key)
    list(GET case 1 value)
    list(GET case 2 msg)
    string(MAKE_C_IDENTIFIER "${value}" tag)
    flume_add_abort_test(abort_debris_${key}_${tag}
        EXPECT "flume\\.friction\\.${msg}"
        ARGS ${ok} ${deb_voellmy} "flume.friction.${key}=${value}")
endforeach()
flume_add_abort_test(abort_debris_model
    EXPECT "flume\\.friction\\.model must be manning, quadratic or voellmy; it is bingham"
    ARGS ${ok} flume.friction.model=bingham)
flume_add_abort_test(abort_debris_quadratic_needs_law
    EXPECT "flume\\.friction\\.model = quadratic needs flume\\.friction\\.yield_stress and flume\\.friction\\.viscosity \\(alpha beta of each\\)"
    ARGS ${ok} ${deb_qkeys} flume.friction.yield_stress=3.45e-3\ 20.1)
flume_add_abort_test(abort_debris_quadratic_needs_manning
    EXPECT "flume\\.friction\\.model = quadratic needs flume\\.friction\\.manning above 0, or flume\\.friction\\.manning_file"
    ARGS ${ok} ${deb_glenwood} flume.friction.manning=0 flume.debris.concentration=0.4)
flume_add_abort_test(abort_debris_quadratic_keys_unread
    EXPECT "flume\\.friction\\.yield_stress, viscosity and laminar_resistance are read only with flume\\.friction\\.model = quadratic"
    ARGS ${ok} flume.friction.manning=0.03 flume.friction.laminar_resistance=24)
flume_add_abort_test(abort_debris_voellmy_needs_xi
    EXPECT "flume\\.friction\\.model = voellmy needs flume\\.friction\\.voellmy_mu and flume\\.friction\\.voellmy_xi"
    ARGS ${ok} flume.friction.model=voellmy flume.friction.voellmy_mu=0.1)
flume_add_abort_test(abort_debris_voellmy_manning
    EXPECT "flume\\.friction\\.manning and manning_file cannot be used with flume\\.friction\\.model = voellmy"
    ARGS ${ok} ${deb_voellmy} flume.friction.manning=0.03)
flume_add_abort_test(abort_debris_voellmy_keys_unread
    EXPECT "flume\\.friction\\.voellmy_mu and voellmy_xi are read only with flume\\.friction\\.model = voellmy"
    ARGS ${ok} flume.friction.voellmy_xi=500)
flume_add_abort_test(abort_debris_concentration_range
    EXPECT "flume\\.debris\\.concentration must be > 0 and <= 0\\.7 \\(no unit\\); it is 0\\.8"
    ARGS ${deb_q} flume.debris.concentration=0.8)
flume_add_abort_test(abort_debris_concentration_zero
    EXPECT "flume\\.debris\\.concentration must be > 0 and <= 0\\.7 \\(no unit\\); it is 0"
    ARGS ${deb_q} flume.debris.concentration=0)
flume_add_abort_test(abort_debris_concentration_unread
    EXPECT "flume\\.debris\\.concentration is read only with flume\\.friction\\.model = quadratic, or with a discharge that enters"
    ARGS ${ok} flume.debris.concentration=0.3)
flume_add_abort_test(abort_debris_concentration_sediment
    EXPECT "flume\\.debris\\.concentration cannot be used with the flume\\.sediment\\.\\* keys"
    ARGS ${deb_q} ${deb_sediment})
flume_add_abort_test(abort_debris_relative_density_range
    EXPECT "flume\\.debris\\.relative_density must be > 0 and <= 20 \\(no unit\\); it is 25"
    ARGS ${deb_q} flume.debris.relative_density=25)
flume_add_abort_test(abort_debris_relative_density_zero
    EXPECT "flume\\.debris\\.relative_density must be > 0 and <= 20 \\(no unit\\); it is 0"
    ARGS ${deb_q} flume.debris.relative_density=0)
flume_add_abort_test(abort_debris_quadratic_needs_yield
    EXPECT "flume\\.friction\\.model = quadratic needs flume\\.friction\\.yield_stress and flume\\.friction\\.viscosity"
    ARGS ${ok} ${deb_qkeys} flume.friction.viscosity=2.83e-4\ 23.0)
flume_add_abort_test(abort_debris_manning_named_without_coefficient
    EXPECT "flume\\.friction\\.model = manning needs flume\\.friction\\.manning above 0 or flume\\.friction\\.manning_file: without either the run has no friction"
    ARGS ${ok} flume.friction.model=manning)
flume_add_abort_test(abort_debris_relative_density_unread
    EXPECT "flume\\.debris\\.relative_density is read only with flume\\.friction\\.model = quadratic and flume\\.debris\\.concentration"
    ARGS ${ok} flume.debris.relative_density=1.5)
flume_add_abort_test(abort_debris_quadratic_needs_concentration
    EXPECT "flume\\.friction\\.model = quadratic needs a concentration: flume\\.debris\\.concentration, or the flume\\.sediment\\.\\* keys"
    ARGS ${ok} ${deb_glenwood})
