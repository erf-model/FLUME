# ---------------------------------------------------------------------------
# A FLUME run laid out by tools/prepare_site.py (Tests/SiteBuilder/README.md).
# Included from the tools block of Tests/CMakeLists.txt, so only when the
# packages of tools/ import.
#
# site_builder_prep runs prepare_site.py on a synthetic river network and
# prepare_gauges.py on the sites file it writes (run_site_tools.py);
# site_builder runs FLUME on 3 ranks with the keys the two tools wrote and
# checks the crossings against their known places, the inflow volumes,
# that 3 m3/s leave through the east side once the flow is steady, and the
# volume stored then (check_site_builder.py). The _width pair does the same
# with --outflow-width 60, so that FLUME reads the range the tool writes.
# The _gauge pair takes the inflow of reach 760000001 from a synthetic USGS
# gauge (--gauges-source usgs), scaled by the area ratio 0.9 to the same
# 2 m3/s, and adds the gauge's stage line.
# ---------------------------------------------------------------------------
set(sb_dir ${CMAKE_CURRENT_SOURCE_DIR}/SiteBuilder)
foreach(sb_mode whole width gauge)
    if(sb_mode STREQUAL "whole")
        set(sb_name site_builder)
        set(sb_width "")
    elseif(sb_mode STREQUAL "width")
        set(sb_name site_builder_width)
        set(sb_width 60)
    else()
        set(sb_name site_builder_gauge)
        set(sb_width gauge)
    endif()
    set(sb_prep ${FLUME_TEST_RUN_DIR}/${sb_name}_prep)
    add_test(NAME ${sb_name}_prep
             COMMAND ${Python3_EXECUTABLE} ${sb_dir}/run_site_tools.py ${CMAKE_SOURCE_DIR}/tools
                     ${sb_dir} ${sb_prep} ${sb_width})
    set_tests_properties(${sb_name}_prep PROPERTIES LABELS tools
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 FIXTURES_SETUP ${sb_name})
    flume_add_regtest(${sb_name} NPROCS 3
        INPUTS ${sb_dir}/inputs
        ARGS FILE=${sb_prep}/run.inputs
        CHECK ${Python3_EXECUTABLE} ${sb_dir}/check_site_builder.py ${sb_prep}
              ${CMAKE_SOURCE_DIR}/tools ${sb_mode})
    if(TEST ${sb_name})
        set_tests_properties(${sb_name} PROPERTIES FIXTURES_REQUIRED ${sb_name}
                             LABELS "regression;tools" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    endif()
endforeach()
