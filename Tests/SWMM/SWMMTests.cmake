# ---------------------------------------------------------------------------
# EPA SWMM 5.2 built with FLUME (FLUME_WITH_SWMM; Tests/SWMM/README.md).
# Included from Tests/CMakeLists.txt only when FLUME_WITH_SWMM is on.
#
# swmm_toolkit_check runs one pipe through the SWMM toolkit
# twice, once with the inflow set by swmm_setValue before every step and once
# with the same inflow in the [INFLOWS] section of the network file.
# Tests/SWMM/check_toolkit.py requires the two runs to agree to the bit, and
# the full-pipe flow and the steady overflow to match closed forms.
# ---------------------------------------------------------------------------
set(swmm_dir ${CMAKE_CURRENT_SOURCE_DIR}/SWMM)

add_executable(swmm_toolkit_check ${swmm_dir}/swmm_toolkit_check.cpp)
target_link_libraries(swmm_toolkit_check PRIVATE FLUME::swmm)
if(MSVC)
    target_compile_options(swmm_toolkit_check PRIVATE /W4)
    target_compile_definitions(swmm_toolkit_check PRIVATE _CRT_SECURE_NO_WARNINGS)
    if(FLUME_WERROR)
        target_compile_options(swmm_toolkit_check PRIVATE /WX)
    endif()
else()
    target_compile_options(swmm_toolkit_check PRIVATE -Wall -Wextra -Wpedantic -Wshadow)
    if(FLUME_WERROR)
        target_compile_options(swmm_toolkit_check PRIVATE -Werror)
    endif()
endif()

# swmm_toolkit: Q = 0.2 m3/s (2.07 times the full-pipe flow of C1) into
# junction J1. swmm_toolkit_near_full: Q = 0.1 m3/s (1.034 times), where
# SWMM's kinematic wave carries more than the full-pipe flow. The SWMM
# reports and binary results (api.rpt, api.out, inflows.rpt, inflows.out)
# are written into each test's directory under the build tree.
foreach(case "swmm_toolkit;pipe_inflows.inp;0.2"
             "swmm_toolkit_near_full;pipe_inflows_near_full.inp;0.1")
    list(GET case 0 name)
    list(GET case 1 inflows)
    list(GET case 2 q)
    add_test(NAME ${name}
        COMMAND ${Python3_EXECUTABLE} ${FLUME_RUN_CASE}
                --dir ${FLUME_TEST_RUN_DIR}/${name}
                --run $<TARGET_FILE:swmm_toolkit_check>
                      ${swmm_dir}/pipe_api.inp ${swmm_dir}/${inflows} ${q} J1 C1
                --check ${Python3_EXECUTABLE} ${swmm_dir}/check_toolkit.py)
    set_tests_properties(${name} PROPERTIES LABELS "swmm;regression" TIMEOUT 120)
endforeach()
