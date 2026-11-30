# ---------------------------------------------------------------------------
# EPA SWMM 5.2, the Storm Water Management Model of the US Environmental
# Protection Agency, as a static library for FLUME (FLUME_WITH_SWMM).
#
# The sources are those of FLUME_SWMM_DIR (Submodules/SWMM, pinned to the
# release v5.2.4), compiled unchanged. SWMM's own CMake is not used: it builds
# a shared library only, and it links OpenMP when it finds it, while FLUME
# builds without OpenMP. Here the solver is compiled into one static library
# with no OpenMP flag, so its OpenMP pragmas are ignored and SWMM runs on one
# thread. SWMM is public domain and provided "as is" (README of
# USEPA/Stormwater-Management-Model).
#
# The library keeps its state in global variables, so one process holds one
# network at a time.
# ---------------------------------------------------------------------------

set(_swmm_solver ${FLUME_SWMM_DIR}/src/solver)
if(NOT EXISTS ${_swmm_solver}/include/swmm5.h)
    if(FLUME_SWMM_DIR STREQUAL "${PROJECT_SOURCE_DIR}/Submodules/SWMM")
        set(_swmm_hint "Run:\n  git submodule update --init Submodules/SWMM")
    else()
        set(_swmm_hint "Set FLUME_SWMM_DIR to an EPA SWMM 5.2 source tree.")
    endif()
    message(FATAL_ERROR
        "FLUME_WITH_SWMM: SWMM was not found: FLUME_SWMM_DIR=${FLUME_SWMM_DIR} "
        "has no src/solver/include/swmm5.h. ${_swmm_hint}")
endif()
# The toolkit calls FLUME needs (swmm_getValue, swmm_NODE_LATFLOW) are those
# of SWMM 5.2.
file(STRINGS ${_swmm_solver}/include/swmm5.h _swmm_latflow REGEX "swmm_NODE_LATFLOW")
if(NOT _swmm_latflow)
    message(FATAL_ERROR
        "FLUME_WITH_SWMM: FLUME_SWMM_DIR=${FLUME_SWMM_DIR} is not SWMM 5.2: its "
        "swmm5.h has no swmm_NODE_LATFLOW.")
endif()

# The C files of the solver. The submodule is pinned, so the list changes only
# when the pin does.
file(GLOB _swmm_sources CONFIGURE_DEPENDS ${_swmm_solver}/*.c)
if(NOT _swmm_sources)
    message(FATAL_ERROR "FLUME_WITH_SWMM: no C sources in ${_swmm_solver}")
endif()

add_library(flume_swmm STATIC ${_swmm_sources})
add_library(FLUME::swmm ALIAS flume_swmm)

# Position-independent, as SWMM's own build, so the library can go into a
# shared library later. SWMM calls realpath, which strict ISO C hides.
set_target_properties(flume_swmm PROPERTIES POSITION_INDEPENDENT_CODE ON C_EXTENSIONS ON)

# Without OpenMP, SWMM's project.c defines its own omp_get_max_threads()
# returning 1. Renamed here, so it cannot replace the OpenMP runtime's in a
# program that also uses OpenMP.
target_compile_definitions(flume_swmm PRIVATE omp_get_max_threads=flume_swmm_omp_get_max_threads)

# swmm5.h is the toolkit interface. SYSTEM: FLUME's warning flags do not
# apply to it in FLUME's sources.
target_include_directories(flume_swmm SYSTEM PUBLIC ${_swmm_solver}/include)
target_include_directories(flume_swmm PRIVATE ${_swmm_solver})

# The sources are SWMM's, unchanged: they are not held to FLUME's warning
# flags, and FLUME_WERROR does not apply to them.
if(MSVC)
    target_compile_options(flume_swmm PRIVATE /W0)
    target_compile_definitions(flume_swmm PRIVATE _CRT_SECURE_NO_WARNINGS)
else()
    target_compile_options(flume_swmm PRIVATE -w)
    target_link_libraries(flume_swmm PUBLIC m)
endif()
