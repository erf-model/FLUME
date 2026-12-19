# ---------------------------------------------------------------------------
# Unit-hydrograph inflows written by tools/prepare_unit_hydrograph.py
# (Tests/UnitHydrograph/README.md). Included from Tests/CMakeLists.txt when
# numpy imports.
#
# unit_hydrograph_prep runs the tool on the two cases of the folder and
# checks each table from its file: the volume, and for one block of rain
# the time and the value of the peak against the closed form.
# unit_hydrograph_inflow runs FLUME with the unit_hydrograph.inputs it
# writes on a closed basin: the inflow column of the water balance ends at
# the rain excess times the area of the basin.
# unit_hydrograph_plane_rain runs rain on a plane and sets its outflow
# beside the unit-hydrograph inflow of the same plane and rain.
# ---------------------------------------------------------------------------
set(uhg_dir ${CMAKE_CURRENT_SOURCE_DIR}/UnitHydrograph)
set(uhg_prep ${FLUME_TEST_RUN_DIR}/unit_hydrograph_prep)
add_test(NAME unit_hydrograph_prep
         COMMAND ${Python3_EXECUTABLE} ${uhg_dir}/prepare_unit_hydrograph_case.py ${uhg_prep}
                 ${CMAKE_SOURCE_DIR}/tools)
set_tests_properties(unit_hydrograph_prep PROPERTIES LABELS tools
                     ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 FIXTURES_SETUP unit_hydrograph_prep)
# One block of 4 mm on 0.1 km2: 400 m3 into 800 m3 of still water. On 1
# rank, so that a build without MPI runs it too. The table holds 400 m3 to
# round-off; FLUME's own sum over its steps of the table read linear in time
# is pinned to 1e-9 in double precision.
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(uhg_rtol 1e-5)
else()
    set(uhg_rtol 1e-9)
endif()
flume_add_regtest(unit_hydrograph_inflow NPROCS 1
    INPUTS ${uhg_dir}/inputs_basin
    ARGS FILE=${uhg_prep}/block/unit_hydrograph.inputs
    OUTPUT "inflow up: hydrograph from [^\n]*block.inflow_up\\.txt, 26 entries, linear in time, up to 1\\.2494"
    CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_balance.py
          --expect-columns stored inflow_up
          --expect-final inflow_up=400 stored=1200 --rtol ${uhg_rtol})
# 50 mm/h for 180 s on the plane of 200 m2: 0.5 m3, about half the time of
# concentration (349.1 s). The run: the outlet holds the kinematic-wave
# plateau sqrt(S0)/n (i D)^(5/3) W = 9.210e-4 m3/s (9.235e-4, bound 1 %)
# until the wave from the upper end arrives; 4.9 % of the rain is still on
# the plane at 1500 s (bound 6 %). The unit hydrograph of the standard curve
# (peak rate factor 484) peaks at 1.4645e-3 m3/s, 1.586 times the run
# (bounds 1.55 and 1.62), and its centroid is 65 s before that of the water
# that left the plane by 1500 s (bounds 55 and 75 s). With a peak rate factor of 300 the peak is
# 1.041 times the run's (bounds 1.01 and 1.07). These are differences
# between two methods on a plane, which is not the natural watershed the
# standard curve was drawn from; they are stated, not an accuracy.
flume_add_regtest(unit_hydrograph_plane_rain NPROCS 1
    INPUTS ${uhg_dir}/inputs_plane
    ARGS flume.rain.file=${uhg_dir}/hyetograph_burst.txt
    CHECK ${Python3_EXECUTABLE} ${uhg_dir}/check_unit_hydrograph.py
          ${uhg_prep}/plane/inflow_plane.txt --rain-volume 0.5 --run-peak 9.21008e-4 0.01
          --peak-ratio 1.55 1.62 --centroid-delay -75 -55 --left-max 0.06
          --also ${uhg_prep}/plane/inflow_plane300.txt 1.01 1.07)
foreach(t unit_hydrograph_inflow unit_hydrograph_plane_rain)
    if(TEST ${t})
        set_tests_properties(${t} PROPERTIES FIXTURES_REQUIRED unit_hydrograph_prep
                             LABELS "regression;tools" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    endif()
endforeach()
