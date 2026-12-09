# ---------------------------------------------------------------------------
# A dam break over an erodible bed (Tests/CaoDamBreak/README.md): the case of
# Cao et al. (2004) with the parameters of Benkhaldoun, Sari and Seaid (2012,
# Table 1). Included from Tests/CMakeLists.txt, which defines the functions.
#
# Each run checks its settling velocity against the formula, that the
# sediment of the water and the bed is held, and pins FLUME's own front,
# deepest scour, highest concentration and surface at the dam
# (check_cao.py): the published answers are figures only.
# ---------------------------------------------------------------------------
set(cao_dir ${CMAKE_CURRENT_SOURCE_DIR}/CaoDamBreak)
set(check_cao ${Python3_EXECUTABLE} ${cao_dir}/check_cao.py cao)
# Settling velocities of Simpson and Castelltort (2006) with s = 1.65,
# nu = 1.2e-6 m2/s (check_cao.py recomputes them).
set(cao_d4 flume.sediment.grain_diameter=0.004 flume.sediment.settling_velocity=0.24504648368558643)
set(cao_d8 flume.sediment.grain_diameter=0.008 flume.sediment.settling_velocity=0.35003732876342053)

# d = 4 mm at 5, 10 and 15 min.
flume_add_regtest(cao_dam_break_d4_t300 NPROCS 4
    INPUTS ${cao_dir}/inputs_cao
    ARGS ${cao_d4} flume.stop_time=300
    CHECK ${check_cao} --grain 0.004
          --pin front=30025 bed_min=-13.72347 x_bed_min=23675 c_max=0.4950969 x_c_max=28625
                surface_dam=19.36245)
flume_add_regtest(cao_dam_break_d4_t600 NPROCS 4
    INPUTS ${cao_dir}/inputs_cao
    ARGS ${cao_d4} flume.stop_time=600
    CHECK ${check_cao} --grain 0.004
          --pin front=34475 bed_min=-12.28518 x_bed_min=29775 c_max=0.5124808 x_c_max=31425
                surface_dam=19.85112)
flume_add_regtest(cao_dam_break_d4_t900 NPROCS 4
    INPUTS ${cao_dir}/inputs_cao
    ARGS ${cao_d4} flume.stop_time=900
    CHECK ${check_cao} --grain 0.004
          --pin front=38775 bed_min=-11.71015 x_bed_min=32025 c_max=0.5154791 x_c_max=33975
                surface_dam=20.26342)
# d = 8 mm at 10 min.
flume_add_regtest(cao_dam_break_d8_t600 NPROCS 1
    INPUTS ${cao_dir}/inputs_cao
    ARGS ${cao_d8} flume.stop_time=600
    CHECK ${check_cao} --grain 0.008
          --pin front=34475 bed_min=-5.325454 x_bed_min=22325 c_max=0.4310608 x_c_max=32225
                surface_dam=20.42134)
