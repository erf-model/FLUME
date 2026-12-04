# ---------------------------------------------------------------------------
# FLUME results as ERAD flood input (tools/export_erad.py,
# Tests/ERADExport/README.md). Included from the tools block of
# Tests/CMakeLists.txt, so only when the packages of tools/ import.
#
# The still, level basin of Tests/AssetLevels on 3 ranks, moved to UTM zone
# 14N; check_erad_export.py runs export_erad.py on its gauge files (every
# line and the peak) and on its plotfiles, and checks the water levels
# against the gauge files, the plotfiles and the closed form of the surface.
# ---------------------------------------------------------------------------
set(ee_dir ${CMAKE_CURRENT_SOURCE_DIR}/ERADExport)
set(ee_rain ${CMAKE_CURRENT_SOURCE_DIR}/AssetLevels/hyetograph_two_bursts.txt)
flume_add_regtest(erad_export NPROCS 3
    INPUTS ${ee_dir}/inputs
    ARGS flume.rain.file=${ee_rain}
    CHECK ${Python3_EXECUTABLE} ${ee_dir}/check_erad_export.py ${CMAKE_SOURCE_DIR}/tools
          ${ee_rain})
if(TEST erad_export)
    set_tests_properties(erad_export PROPERTIES LABELS "regression;tools"
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
endif()
