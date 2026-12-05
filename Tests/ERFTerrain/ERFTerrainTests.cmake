# The bed from ERF's terrain (flume.bed.erf_terrain = 1), with FLUME_WITH_ERF.
# Included from Tests/CMakeLists.txt after Tests/ERF/ERFTests.cmake, whose
# functions and variables it uses. See Tests/ERFTerrain/README.md.

set(erf_terrain_dir ${CMAKE_CURRENT_SOURCE_DIR}/ERFTerrain)
set(check_terrain_bed ${Python3_EXECUTABLE} ${erf_terrain_dir}/check_terrain_bed.py)
set(erf_flume_terrain FILE=${erf_terrain_dir}/flume_terrain)
# ERF's terrain over the 64 x 8 m domain, not periodic in y: the twisted
# surface z = 1 - 0.01 x + 0.005 y + 0.0005 x y is not periodic in y.
set(erf_terrain_twist_args ${erf_flume_terrain}
    erf.terrain_file_name=${erf_terrain_dir}/twist.txt
    geometry.is_periodic=0\ 0\ 0 ylo.type=SlipWall yhi.type=SlipWall)
set(erf_terrain_twist_surface --surface 1.0 -0.01 0.005 0.0005)

# erf_terrain_tables: the tables in the repository are those make_tables.py
# writes.
add_test(NAME erf_terrain_tables
         COMMAND ${Python3_EXECUTABLE} ${erf_terrain_dir}/make_tables.py --check)
set_tests_properties(erf_terrain_tables PROPERTIES LABELS "erf;regression")

# erf_flume_terrain_twist: the flood grid on level 0, ratio 2, 8 ERF steps.
# Every cell's bed is the twisted surface at its centre (moved by the 1e-3 m
# ERF's reader looks past each node), to 1e-12 m; the flood fields of ERF's
# plotfile are the means of FLUME's cells over each column.
erf_flume_add_regtest(erf_flume_terrain_twist NPROCS 2
    INPUTS ${erf_terrain_dir}/inputs_terrain
    ARGS ${erf_terrain_twist_args} max_step=8 erf.check_int=-1 erf.plot_int_1=8
         erf.flood.plot_int=8
    EXPECT_OUTPUT "FLUME: bed from ERF's terrain \\(flume.bed.erf_terrain = 1\\)"
    CHECK ${check_terrain_bed} flood ${erf_terrain_twist_surface}
          -- ${check_coupled} flood --dt 0.25 --column-mean plt00008 flood00008 2)

# erf_flume_terrain_patch: the flood grid on a refined patch, level 1 over
# x 8 to 24 m and y 2 to 6 m (ratio 2 in x and y), refined by 3: an odd
# ratio, and columns that start at (8, 2), not at 0. ERF reads the table
# again for level 1. The bed is the same surface, to 1e-12 m.
erf_flume_add_regtest(erf_flume_terrain_patch NPROCS 4
    INPUTS ${erf_terrain_dir}/inputs_terrain
    ARGS ${erf_terrain_twist_args} max_step=4 erf.check_int=-1 erf.plot_int_1=-1
         erf.flood.plot_int=4 amr.max_level=1 amr.ref_ratio_vect=2\ 2\ 1
         erf.refinement_indicators=box1 erf.box1.max_level=1
         erf.box1.in_box_lo_indices=8\ 2\ 0 erf.box1.in_box_hi_indices=23\ 5\ 7
         erf.flood.grid_ratio=3 flume.max_dt=0.125
         flume.gauges.mid.location=16.1\ 4.1 flume.gauges.outlet.location=23.9\ 4.1
    EXPECT_OUTPUT "\\[FLOOD\\] Flood grid on level 1 of 0-1: x 8 to 24 m, y 2 to 6 m, 48 x 12 flood cells"
    CHECK ${check_terrain_bed} flood ${erf_terrain_twist_surface})

# erf_flume_terrain_flat: erf.terrain_type = None (Tests/ERF/inputs_erf):
# the bottom nodes are flat at z = 0, and so is every cell's bed, exactly.
erf_flume_add_regtest(erf_flume_terrain_flat NPROCS 1
    INPUTS ${erf_case_dir}/inputs_erf
    ARGS ${erf_flume_terrain} max_step=1 erf.check_int=-1 erf.plot_int_1=-1
         erf.flood.plot_int=1
    EXPECT_OUTPUT "FLUME: bed from ERF's terrain \\(flume.bed.erf_terrain = 1\\)"
    CHECK ${check_terrain_bed} flood --surface 0 0 0 0 --tol 0)

# erf_terrain_plane_standalone: the stand-alone run of Tests/ERF
# (max_dt_plane) with the plane 1e-5 m lower, as ERF gives it from plane.txt
# (0.01 x 1e-3 m: ERF reads the table 1e-3 m past each node).
flume_add_regtest(erf_terrain_plane_standalone NPROCS 2
    INPUTS ${erf_case_dir}/inputs_standalone
    ARGS FILE=${erf_case_dir}/flume_plane flume.bed.elevation=0.99999
    CHECK ${CMAKE_COMMAND} -E true)

# erf_flume_terrain_plane: the rain on the plane of Tests/ERF inside ERF,
# the bed from ERF's terrain-fitted mesh over plane.txt. Every flood
# plotfile has the bed of erf_terrain_plane_standalone to 1e-12 m, and its
# depth and discharges to 1e-14; the fields of ERF's plotfile are the column
# means; then ERF continues from its checkpoint of step 300, which holds the
# bed FLUME built from the terrain, and gives the files of the first run
# (copied to first_run) again, to the bit (the restart refuses a bed that
# differs from the checkpoint's by a bit).
erf_flume_add_regtest(erf_flume_terrain_plane NPROCS 2
    INPUTS ${erf_terrain_dir}/inputs_terrain
    ARGS ${erf_flume_terrain} erf.terrain_file_name=${erf_terrain_dir}/plane.txt
    CHECK ${check_terrain_bed} flood --surface 1.0 -0.01 0 0
          --reference ${FLUME_TEST_RUN_DIR}/erf_terrain_plane_standalone --shift 0
          --state-tol 1e-14 --copy-to first_run ${erf_logs}
          -- ${check_coupled} flood --dt 0.25 --reference first_run --reference-is-copy --log ${erf_logs}
             --column-mean plt00600 flood00600 2
             --restart chk00300 ${launcher_np2} $<TARGET_FILE:erf_exec>
                       ${erf_terrain_dir}/inputs_terrain ${erf_flume_terrain}
                       erf.terrain_file_name=${erf_terrain_dir}/plane.txt
                       erf.restart=chk00300 ${FLUME_TEST_ARGS})
if(TEST erf_flume_terrain_plane AND TEST erf_terrain_plane_standalone)
    set_tests_properties(erf_terrain_plane_standalone PROPERTIES
                         FIXTURES_SETUP erf_terrain_plane_standalone)
    set_tests_properties(erf_flume_terrain_plane PROPERTIES
                         FIXTURES_REQUIRED erf_terrain_plane_standalone)
endif()

# The key's refusals. erf_terrain_add_abort_test(<name> EXPECT <regular
# expression> ARGS <key=value>...): erf_exec on inputs_terrain and
# flume_terrain, one rank, one step, with the keys given.
function(erf_terrain_add_abort_test name)
    cmake_parse_arguments(PARSE_ARGV 1 T "" "EXPECT" "ARGS")
    if(T_UNPARSED_ARGUMENTS)
        message(FATAL_ERROR "erf_terrain_add_abort_test(${name}): arguments not taken: ${T_UNPARSED_ARGUMENTS}")
    endif()
    flume_launcher(launcher 1)
    add_test(NAME ${name}
        COMMAND ${Python3_EXECUTABLE} ${FLUME_RUN_CASE}
                --dir ${FLUME_TEST_RUN_DIR}/${name}
                --expect-abort "${T_EXPECT}"
                --run ${launcher} $<TARGET_FILE:erf_exec> ${erf_terrain_dir}/inputs_terrain
                      ${erf_flume_terrain} erf.terrain_file_name=${erf_terrain_dir}/plane.txt
                      max_step=1 ${T_ARGS} ${FLUME_TEST_ARGS} amrex.call_addr2line=0)
    set_tests_properties(${name} PROPERTIES LABELS "erf;abort" TIMEOUT 120)
endfunction()

flume_add_abort_test(abort_bed_erf_terrain_standalone
    EXPECT "flume.bed.erf_terrain = 1 takes the bed from ERF's terrain and needs FLUME inside ERF"
    ARGS ${erf_case_dir}/inputs_standalone FILE=${erf_case_dir}/flume_plane
         flume.bed.erf_terrain=1)
erf_terrain_add_abort_test(abort_erf_flume_bed_erf_terrain_range
    EXPECT "flume.bed.erf_terrain must be >= 0 and <= 1; it is 2"
    ARGS flume.bed.erf_terrain=2)
erf_terrain_add_abort_test(abort_erf_flume_bed_erf_terrain_slope
    EXPECT "flume.bed.erf_terrain = 1 cannot be used with flume.bed.slope: ERF's terrain gives the bed of every cell"
    ARGS flume.bed.slope=-0.01\ 0)
erf_terrain_add_abort_test(abort_erf_flume_bed_erf_terrain_file
    EXPECT "flume.bed.erf_terrain = 1 cannot be used with flume.bed.file: ERF's terrain gives the bed of every cell"
    ARGS flume.bed.file=${erf_terrain_dir}/plane.txt)
erf_terrain_add_abort_test(abort_erf_flume_bed_erf_terrain_elevation
    EXPECT "flume.bed.erf_terrain = 1 cannot be used with flume.bed.elevation"
    ARGS flume.bed.elevation=1)
erf_terrain_add_abort_test(abort_erf_flume_bed_erf_terrain_continue_slope
    EXPECT "flume.bed.erf_terrain = 1 cannot be used with flume.bed.continue_slope"
    ARGS flume.bed.continue_slope=0)
# A bowl needs both keys; the depth is named first.
erf_terrain_add_abort_test(abort_erf_flume_bed_erf_terrain_bowl
    EXPECT "flume.bed.erf_terrain = 1 cannot be used with flume.bed.bowl_depth"
    ARGS flume.bed.bowl_depth=0.1 flume.bed.bowl_radius=1)
erf_terrain_add_abort_test(abort_erf_flume_bed_erf_terrain_noise
    EXPECT "flume.bed.erf_terrain = 1 cannot be used with flume.bed.noise"
    ARGS flume.bed.noise=0.01)
# A moving mesh (FullyCompressible without gravity, as ERF asks of it with
# a uniform start): its bottom nodes are no ground that stands still.
erf_terrain_add_abort_test(abort_erf_flume_bed_erf_terrain_moving
    EXPECT "flume: flume.bed.erf_terrain = 1 needs erf.terrain_type = None or StaticFittedMesh \\(it is MovingFittedMesh\\)"
    ARGS erf.terrain_type=MovingFittedMesh erf.compressibility_type=FullyCompressible
         erf.use_gravity=false)
# Immersed forcing: the terrain lies inside the mesh, not under it.
erf_terrain_add_abort_test(abort_erf_flume_bed_erf_terrain_immersed
    EXPECT "flume: flume.bed.erf_terrain = 1 needs erf.terrain_type = None or StaticFittedMesh \\(it is ImmersedForcing\\)"
    ARGS erf.terrain_type=ImmersedForcing)
