# reconstruct_unit: the second-order reconstruction of one cell
# (flume::reconstruct, FLUME_Reconstruct.H) with and without
# flume.wet_bed_slope, on a smooth slope, a bed step larger than the depth
# and next to a dry cell. A small driver linked to flume_lib checks the
# depth and the bed on both sides exactly (every value is a sum of powers
# of 2). Serial. Included from Tests/CMakeLists.txt; see
# Tests/Reconstruct/README.md.
add_executable(reconstruct_unit ${CMAKE_CURRENT_SOURCE_DIR}/Reconstruct/reconstruct_unit.cpp)
target_link_libraries(reconstruct_unit PRIVATE flume_lib)
if(FLUME_GPU_BACKEND STREQUAL "CUDA")
    include(AMReXTargetHelpers)
    setup_target_for_cuda_compilation(reconstruct_unit)
endif()
flume_launcher(reconstruct_launcher 1)
add_test(NAME reconstruct_unit COMMAND ${reconstruct_launcher} $<TARGET_FILE:reconstruct_unit>)
set_tests_properties(reconstruct_unit PROPERTIES LABELS "regression"
                     PROCESSORS 1 TIMEOUT 60
                     PASS_REGULAR_EXPRESSION "PASS: 6 cases"
                     FAIL_REGULAR_EXPRESSION "FAIL:")
