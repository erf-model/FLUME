# ---------------------------------------------------------------------------
# A network written by tools/prepare_sewer.py, coupled to the surface
# (Tests/SewerPrep/README.md). Included from the tools block of
# Tests/CMakeLists.txt when FLUME_WITH_SWMM is on, so only when the packages
# of tools/ import.
#
# sewer_prep writes the grids of the case and runs tools/prepare_sewer.py on
# streets.geojson in both exchange modes; it checks both networks against
# the layout and pipes worked out by hand (prepare_sewer_case.py).
# sewer_prep_overflow and sewer_prep_head run FLUME with the sewer.inputs it
# writes and check the coupling (check_sewer_prep.py).
# ---------------------------------------------------------------------------
set(spp_dir ${CMAKE_CURRENT_SOURCE_DIR}/SewerPrep)
set(spp_prep ${FLUME_TEST_RUN_DIR}/sewer_prep)
add_test(NAME sewer_prep
         COMMAND ${Python3_EXECUTABLE} ${spp_dir}/prepare_sewer_case.py ${spp_prep}
                 ${CMAKE_SOURCE_DIR}/tools)
set_tests_properties(sewer_prep PROPERTIES LABELS tools
                     ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 FIXTURES_SETUP sewer_prep)
# On 3 ranks (boxes of 16 cells): rain at the design intensity for 1800 s.
# Each listed manhole is coupled in its own cell with its inlet; the manhole
# under the building, (20, 8), is not.
foreach(mode overflow head)
    flume_add_regtest(sewer_prep_${mode} NPROCS 3
        INPUTS ${spp_dir}/inputs
        ARGS flume.bed.file=${spp_prep}/bed.asc flume.buildings.file=${spp_prep}/buildings.asc
             FILE=${spp_prep}/${mode}/sewer.inputs
        CHECK ${Python3_EXECUTABLE} ${spp_dir}/check_sewer_prep.py ${mode} ${spp_prep})
    if(TEST sewer_prep_${mode})
        set_tests_properties(sewer_prep_${mode} PROPERTIES FIXTURES_REQUIRED sewer_prep
                             LABELS "regression;tools" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    endif()
endforeach()
