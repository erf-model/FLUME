# EPA SWMM 5.2 (FLUME_WITH_SWMM): the static library flume_swmm.
if(FLUME_WITH_SWMM)
    add_subdirectory(SWMM)
endif()

# The solver is a library so the executable and later unit tests link the
# same compiled code.
add_library(flume_lib STATIC
    FLUME_Advance.cpp
    FLUME_AssetLevels.cpp
    FLUME_Burn.cpp
    FLUME_Sediment.cpp
    FLUME_SoilEvaporation.cpp
    FLUME_SoilLateral.cpp
    FLUME_SoilStream.cpp
    FLUME_SoilWater.cpp
    FLUME_Boundary.cpp
    FLUME_Bridges.cpp
    FLUME_Channels.cpp
    FLUME_Buildings.cpp
    FLUME_CellExchange.cpp
    FLUME_CellParameter.cpp
    FLUME_Checkpoint.cpp
    FLUME_Culverts.cpp
    FLUME_Drains.cpp
    FLUME_DryBoxes.cpp
    FLUME_Evaporation.cpp
    FLUME_FaceLine.cpp
    FLUME_Flood.cpp
    FLUME_FloodMaps.cpp
    FLUME_Forcing.cpp
    FLUME_Friction.cpp
    FLUME_Gauges.cpp
    FLUME_HostPressure.cpp
    FLUME_HostWind.cpp
    FLUME_Inflow.cpp
    FLUME_InflowSource.cpp
    FLUME_GreenAmptRecovery.cpp
    FLUME_Infiltration.cpp
    FLUME_Interception.cpp
    FLUME_IO.cpp
    FLUME_Init.cpp
    FLUME_Inputs.cpp
    FLUME_PressureReplay.cpp
    FLUME_Pumps.cpp
    FLUME_Rain.cpp
    FLUME_RainField.cpp
    FLUME_SmaInfiltration.cpp
    FLUME_RainReplay.cpp
    FLUME_ReplayIndex.cpp
    FLUME_RatingCurve.cpp
    FLUME_Raster.cpp
    FLUME_Source.cpp
    FLUME_Stage.cpp
    FLUME_Surge.cpp
    FLUME_SurgeField.cpp
    FLUME_TimeStep.cpp
    FLUME_TimeTable.cpp
    FLUME_WaterBalance.cpp
    FLUME_Weirs.cpp
    FLUME_WindReplay.cpp)

target_include_directories(flume_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(flume_lib PUBLIC AMReX::amrex)

# The drainage network (FLUME_Sewer), with SWMM only.
if(FLUME_WITH_SWMM)
    target_sources(flume_lib PRIVATE FLUME_Sewer.cpp)
    target_compile_definitions(flume_lib PUBLIC FLUME_WITH_SWMM)
    target_link_libraries(flume_lib PUBLIC FLUME::swmm)
endif()

add_executable(flume main.cpp)
target_link_libraries(flume PRIVATE flume_lib)

# Warning flags for FLUME's own sources only (AMReX is a SYSTEM subdirectory).
# GPU builds get none, on every platform. With CUDA the sources compile as
# CUDA, and nvcc reads a bare /W4 as a second input file.
foreach(tgt flume_lib flume)
    if(MSVC AND FLUME_GPU_BACKEND STREQUAL "NONE")
        target_compile_options(${tgt} PRIVATE /W4)
        if(FLUME_WERROR)
            target_compile_options(${tgt} PRIVATE /WX)
        endif()
    elseif(FLUME_GPU_BACKEND STREQUAL "NONE")
        target_compile_options(${tgt} PRIVATE -Wall -Wextra -Wpedantic -Wshadow)
        if(FLUME_WERROR)
            target_compile_options(${tgt} PRIVATE -Werror)
            # GCC (15 and 16) with AMReX's assertions (FLUME_TESTING) in an
            # optimised build reports array-bounds in AMReX headers inlined
            # into FLUME: amrex::BATbndryReg indexes an IntVect with the
            # direction of an Orientation, which is -1 only when default
            # built. Inlining past BL_ASSERT(i >= 0) makes a path with
            # vect[-1] that no run takes. The warning stays; it is not an
            # error there.
            if(FLUME_TESTING AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
                target_compile_options(${tgt} PRIVATE
                    $<$<NOT:$<CONFIG:Debug>>:-Wno-error=array-bounds>)
            endif()
        endif()
    endif()
endforeach()

if(FLUME_GPU_BACKEND STREQUAL "CUDA")
    include(AMReXTargetHelpers)
    setup_target_for_cuda_compilation(flume_lib)
    setup_target_for_cuda_compilation(flume)
endif()
