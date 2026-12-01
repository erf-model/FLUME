# Rain on a laboratory board with cube buildings, Zhang et al. (2020), Front.
# Earth Sci. 8:305, against the outlet hydrographs digitised from Fig. 2 of
# the paper (CC BY). Included from Tests/CMakeLists.txt, whose function
# (flume_add_regtest) it uses. CMAKE_CURRENT_SOURCE_DIR is Tests/. See
# Tests/UrbanRainLab/README.md.
#
# Each run test runs one layout for 500 s at 80 x 40 cells (0.037 m, 4 x 4
# cells per cube) in 8 boxes, on 3 ranks (an uneven split) with MPI and on
# 1 without it, 6 to 17 s each in Release (the longer times on a loaded
# machine). compare_urban_rain.py checks the plateau against rain x area
# (0.1 %), the time to half the plateau against the measured one (10 s)
# and the RMS of Q / plateau at the stars (0.10). The blank board is also
# checked against the kinematic-wave solution with the same n (t50 within
# 1 s, RMS of Q / Qe within 0.02). At 80 x 40: t50 within 7.7 s of the
# measured, RMS up to 0.072, plateau within 0.01 %; kinematic t50 within
# 0.1 s, RMS 0.008.
#
# Failing runs, checked on 30 November 2026: blank board with n = 0.040 or
# 0.050 instead of 0.045 (kinematic check), or first order; I-79.56 or
# S-73.35 with n = 0.015, I-79.56 with n = 0.10 (measured t50); rain of
# 70 instead of 79.56 mm/h (plateau); the inline or staggered deck without
# its buildings file (the count of raised cells). Passing runs: the other
# layout of cubes, and an outflow outlet instead of the free fall; the
# outlet hydrograph does not tell these apart. urban_rain_masks checks that
# the two masks are those prepare_urban_rain.py writes.
#
# Not in Debug builds, which were not timed for these runs.
if(CMAKE_BUILD_TYPE STREQUAL "Debug")
    return()
endif()
set(urban_rain_dir ${CMAKE_CURRENT_SOURCE_DIR}/UrbanRainLab)
set(compare_urban_rain ${Python3_EXECUTABLE} ${urban_rain_dir}/compare_urban_rain.py
    --measured ${urban_rain_dir}/measured_fig2.txt)
if(FLUME_MPI)
    set(urban_rain_np 3)
else()
    set(urban_rain_np 1)
endif()

flume_add_regtest(urban_rain_blank NPROCS ${urban_rain_np}
    INPUTS ${urban_rain_dir}/inputs_blank
    ARGS flume.n_cell=80\ 40 flume.max_grid_size=20
    CHECK ${compare_urban_rain} B-77.43=. --kinematic 0.045)

# 50 cubes of 4 x 4 cells at 80 x 40.
flume_add_regtest(urban_rain_inline NPROCS ${urban_rain_np}
    INPUTS ${urban_rain_dir}/inputs_inline
    ARGS flume.n_cell=80\ 40 flume.max_grid_size=20
         flume.buildings.file=${urban_rain_dir}/buildings_inline.asc
    OUTPUT "buildings_inline.asc: 800 cell\\(s\\) raised"
    CHECK ${compare_urban_rain} I-79.56=.)

flume_add_regtest(urban_rain_staggered NPROCS ${urban_rain_np}
    INPUTS ${urban_rain_dir}/inputs_staggered
    ARGS flume.n_cell=80\ 40 flume.max_grid_size=20
         flume.buildings.file=${urban_rain_dir}/buildings_staggered.asc
    OUTPUT "buildings_staggered.asc: 800 cell\\(s\\) raised"
    CHECK ${compare_urban_rain} S-73.35=.)

add_test(NAME urban_rain_masks
         COMMAND ${Python3_EXECUTABLE} ${urban_rain_dir}/prepare_urban_rain.py --check)
set_tests_properties(urban_rain_masks PROPERTIES LABELS "regression"
                     ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
