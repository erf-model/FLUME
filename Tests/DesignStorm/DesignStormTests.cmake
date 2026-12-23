# ---------------------------------------------------------------------------
# Design storms written by tools/prepare_design_storm.py
# (Tests/DesignStorm/README.md). Included from Tests/CMakeLists.txt when
# numpy imports.
#
# design_storm_prep runs the tool on the NOAA Atlas 14 files of the folder
# (Rock Valley, IA) and checks that each hyetograph holds the Atlas 14 depth
# (times 0.798 for the storm with --areal-reduction).
# design_storm_nrcs, design_storm_atlas14 and design_storm_areal run FLUME with the rain.inputs
# it writes on a closed, flat domain and check the depth in every cell of
# every plotfile, and the depth of the storm at its end.
# design_storm_sites: the --sites option (below).
# ---------------------------------------------------------------------------
set(dst_dir ${CMAKE_CURRENT_SOURCE_DIR}/DesignStorm)
set(dst_prep ${FLUME_TEST_RUN_DIR}/design_storm_prep)
add_test(NAME design_storm_prep
         COMMAND ${Python3_EXECUTABLE} ${dst_dir}/prepare_design_storm_case.py ${dst_prep}
                 ${CMAKE_SOURCE_DIR}/tools)
set_tests_properties(design_storm_prep PROPERTIES LABELS tools
                     ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 FIXTURES_SETUP design_storm_prep)
# design_storm_sites runs the tool with --sites on two sites whose PFDS files
# are in place with their records (no network): each storm must be byte for
# byte the 25-year 1-hour storm of design_storm_prep.
add_test(NAME design_storm_sites
         COMMAND ${Python3_EXECUTABLE} ${dst_dir}/prepare_design_storm_sites.py
                 ${FLUME_TEST_RUN_DIR}/design_storm_sites ${CMAKE_SOURCE_DIR}/tools
                 ${dst_prep}/nrcs_25y_1h)
set_tests_properties(design_storm_sites PROPERTIES LABELS tools
                     ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 FIXTURES_REQUIRED design_storm_prep)
# 25-year 1-hour, NRCS: 2.53 in = 64.262 mm by 3600 s; peak 216.0016 mm/h from
# 1800 s (the line FLUME prints is matched to its first digits).
# 100-year 24-hour, Atlas 14 first quartile: 6.59 in = 167.386 mm from 1800 s
# to 88200 s; peak 29.0917 mm/h from 7200 s.
# 25-year 3-hour, NRCS, --areal-reduction of 200 square miles: 3.47 in times
# 0.798 = 70.3341 mm; peak 172.369 mm/h from 5400 s.
# The 1-hour run on 1 rank, so that a build without MPI runs it too.
foreach(storm "nrcs;nrcs_25y_1h;3600;64.262;216.00;1"
              "atlas14;atlas14_100y_24h;90000;167.386;29.09;2"
              "areal;areal_25y_3h;10800;70.334124;172.36;1")
    list(GET storm 0 name)
    list(GET storm 1 dir)
    list(GET storm 2 stop)
    list(GET storm 3 depth)
    list(GET storm 4 peak)
    list(GET storm 5 np)
    string(REPLACE "." "\\." peak_re ${peak})
    flume_add_regtest(design_storm_${name} NPROCS ${np}
        INPUTS ${dst_dir}/inputs
        ARGS FILE=${dst_prep}/${dir}/rain.inputs flume.stop_time=${stop}
        OUTPUT "rain: hyetograph from [^\n]*${dir}.hyetograph\\.txt, step in time, up to ${peak_re}"
        CHECK ${Python3_EXECUTABLE} ${dst_dir}/check_design_storm.py storm
              ${dst_prep}/${dir}/hyetograph.txt ${depth})
    if(TEST design_storm_${name})
        set_tests_properties(design_storm_${name} PROPERTIES FIXTURES_REQUIRED design_storm_prep
                             LABELS "regression;tools" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    endif()
endforeach()
