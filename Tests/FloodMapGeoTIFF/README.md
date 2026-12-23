# Flood maps of a FLUME run as GeoTIFF

## Purpose

Check `tools/export_flood_maps.py` on a plotfile that FLUME itself writes.
The tool writes the flood maps of a run with `flume.flood_maps = 1` (the
largest depth, speed and depth times speed, and the arrival time) and the
highest water level as GeoTIFF files on the run's grid, for a side-by-side
with published inundation maps in GIS. FLUME runs a lake at rest on a
sloped bed in UTM zone 18N, so every map has a closed form and every cell
has its own depth. The check writes the files with `--crs` and with
`--rasters`, and compares every cell, the grid and the coordinate system
with the closed form. The lake is at rest, so the speeds are round-off
and every arrival is at time 0, and the largest depth is the depth at
every time: the values of moving water, and the largest over time, are
checked by `tools/tests/test_export_flood_maps.py` on plotfiles with a
value of its own in each cell. The tool is described in `tools/README.md` (Flood
maps as GeoTIFF) and `Docs/sphinx_doc/Preprocessing.rst`.

## Files

| File | What it is |
| --- | --- |
| `inputs` | 40 x 30 cells of 25 m in EPSG:26918 (UTM zone 18N, NAD83) from (594400, 4523600) m, boxes of 16 cells, closed. The bed is 9 m at the lower corner and rises 0.001 in x and 0.002 in y; the water starts still and level at 10 m. `flume.flood_maps = 1` with `flume.flood_maps.arrival_depth = 0.05`; to 60 s, a plotfile at the start and the end. |
| `check_flood_map_geotiff.py` | Runs `export_flood_maps.py` on the last plotfile with `--crs EPSG:26918` and with `--rasters` (a `rasters.txt` it writes for the grid), once with neither, once with `--buildings` and once with `--channel-depth`, and checks the files (below). |
| `FloodMapGeoTIFFTests.cmake` | The CTest definition, included from the tools block of `Tests/CMakeLists.txt`. |

The closed form: the lake stays at rest at $S = 10$ m. The bed of cell
$(i, j)$ is $z_b = 9 + 0.001 \cdot 25 (i + 1/2) + 0.002 \cdot 25 (j + 1/2)$
m, so its depth is

$$h = \max(0.9625 - 0.025\,i - 0.05\,j,\ 0)\ \text{m}.$$

400 of the 1200 cells are wet. The depths are multiples of 0.025 m plus
0.0125 m, so none equals the arrival depth of 0.05 m: 361 cells are above
it, and the 39 cells of 0.0125 m and 0.0375 m are wet but never arrive.

The checks:

1. Each of the five files: EPSG:26918, 40 x 30 cells, the upper-left
   corner (594400, 4524350) m, cells of 25 m, no-data -9999; the
   `--rasters` file equal to the `--crs` file.
2. `max_depth.tif` equal to $h$ in every cell within $10^{-5}$ m (float32);
   `max_surface_elevation.tif` 10 m in the 400 wet cells and no-data in
   the 800 dry ones, and the water level less $z_b$ equal to $h$;
   `arrival_time.tif` 0 s in the 361 cells above the arrival depth and
   no-data in the other 839; `max_speed.tif` and `max_depth_speed.tif`
   below $10^{-5}$ (a single-precision run reaches $3.4 \times 10^{-7}$).
3. The depth read at the centres of cells (5, 3) and (33, 2), as GIS reads
   a point: 0.6875 m and 0.0375 m.
4. `flood_maps.txt`: 400 wet cells, 361 arrived, the time 60 s.
5. Without `--crs` or `--rasters` the tool stops with its message and
   writes no directory.
6. With `--buildings`, a grid the check writes with one wet building cell,
   (5, 3), and one dry one, (39, 29): both no-data in all five files, every
   other cell as without the option, and one wet cell fewer in
   `flood_maps.txt`. The FLUME run itself has no buildings.
7. `--channel-depth` stops with its message, since the run has no channel.
   The values of `channel_depth.tif` are checked by
   `tools/tests/test_export_flood_maps.py`.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The lake and its place
are synthetic.

## How to run

From the build directory (the test is registered when the packages of
`tools/` import):

```bash
ctest -R flood_map_geotiff --output-on-failure
```

By hand, from an empty directory, with `FLUME` the source tree:

```bash
mpiexec -n 3 /path/to/flume $FLUME/Tests/FloodMapGeoTIFF/inputs
```

```bash
python3 $FLUME/Tests/FloodMapGeoTIFF/check_flood_map_geotiff.py $FLUME/tools
```

## Expected Results

On 4 December 2026 (Release, double precision, 3 ranks, under 1 s):

| Check | Result |
| --- | --- |
| Grid and coordinate system | as above, in all five files, with `--crs` and `--rasters` |
| `max_depth` | largest gap to $h$ 2.4e-8 m (the float32 rounding) |
| `max_surface_elevation`, `arrival_time` | no-data in 800 and 839 cells, the closed form in the rest exactly |
| Speeds | at most 8.3e-16 m/s and 7.6e-16 m^2/s |

One-line changes to the tool that this test catches (each checked): the
rows written south first, the water level taken as the depth alone, the
water level written in dry cells, an arrival at time 0 taken as no
arrival, the transform anchored at the lower corner, and the cell counts
of the header swapped.

The CI runs this test in double precision only (its single-precision job
has no MPI). A single-precision build was run by hand on 1 and 3 ranks:
all checks pass, the largest depth gap 7.6e-7 m.

## CTest

`flood_map_geotiff` (labels `regression` and `tools`), in
`FloodMapGeoTIFFTests.cmake`.
