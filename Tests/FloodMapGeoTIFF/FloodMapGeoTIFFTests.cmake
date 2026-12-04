# ---------------------------------------------------------------------------
# Flood maps of a FLUME run as GeoTIFF (tools/export_flood_maps.py,
# Tests/FloodMapGeoTIFF/README.md). Included from the tools block of
# Tests/CMakeLists.txt, so only when the packages of tools/ import.
#
# A lake at rest on a sloped bed in UTM zone 18N, on 3 ranks (boxes of 16
# cells), with flume.flood_maps = 1. check_flood_map_geotiff.py writes the
# GeoTIFF files from the last plotfile with --crs and with --rasters, and
# checks every cell, the grid and the coordinate system against the closed
# form of the lake.
# ---------------------------------------------------------------------------
set(fg_dir ${CMAKE_CURRENT_SOURCE_DIR}/FloodMapGeoTIFF)
flume_add_regtest(flood_map_geotiff NPROCS 3
    INPUTS ${fg_dir}/inputs
    CHECK ${Python3_EXECUTABLE} ${fg_dir}/check_flood_map_geotiff.py ${CMAKE_SOURCE_DIR}/tools)
if(TEST flood_map_geotiff)
    set_tests_properties(flood_map_geotiff PROPERTIES LABELS "regression;tools"
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
endif()
