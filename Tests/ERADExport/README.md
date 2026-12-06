# FLUME results as ERAD flood input

## Purpose

Check `tools/export_erad.py` on files that FLUME itself writes. The tool
turns the gauge files or the plotfiles of a run into the flood input of
ERAD (NLR-Distribution-Suite/erad): one polygon per cell that holds an
asset, in longitude and latitude, with the cell's water surface elevation
and speed at each time or at the peak. FLUME runs the still basin of
`Tests/AssetLevels`, moved to UTM zone 14N (north-west Iowa) and put on a
sloped bed, so the surface has a closed form at every time and every cell
has its own bed and depth. The check compares every exported value with the
gauge files, the plotfiles and the closed form. The tool is described in
`tools/README.md` (Output for ERAD) and `Docs/sphinx_doc/Preprocessing.rst`.

## Files

| File | What it is |
| --- | --- |
| `inputs` | 8 x 8 cells of 10 m in EPSG:26914 (UTM zone 14N, NAD83) from (720000, 4787000) m, 4 boxes, closed. The bed is 300 m at the lower corner and rises 0.0002 in x and 0.0004 in y; the water starts still and level at 300.10 m. Rain of 36 mm/h from 0 to 3600 s and from 9000 to 10800 s (`Tests/AssetLevels/hyetograph_two_bursts.txt`, given on the command line) and 14.4 mm/h of evaporation, to 12000 s. A gauge line every 5 steps, a plotfile every 150 steps. Three gauges, `pad_a`, `pad_b` and `pole`, in cells (3, 3), (4, 1) and (7, 7), each in another box. |
| `check_erad_export.py` | Runs `export_erad.py` three times in the run directory (every gauge line, `--peak`, and the plotfiles with an asset file of the three gauge points in lon/lat) and checks each GeoJSON (below). |
| `ERADExportTests.cmake` | The CTest definition, included from the tools block of `Tests/CMakeLists.txt`. |

The closed form: the water stays still and level, so in every cell

$$S(t) = 300.10 + R(t) - E\,t,$$

with $R(t)$ the rain depth to $t$ (each rate of the hyetograph held until
the next entry, FLUME's default) and $E = 14.4$ mm/h $= 4 \times 10^{-6}$ m/s. $S$ rises at
$6 \times 10^{-6}$ m/s under rain and falls at $4 \times 10^{-6}$ m/s
without; its highest value is $300.1216$ m at 3600 s, and it never falls
below 300.10 m, so every cell stays wet (the highest bed is 300.045 m, in
cell (7, 7), where the water is 0.055 m deep at 0 s and 9000 s). The
bed of cell $(i, j)$ is $z_b = 300 + 0.0002 \cdot 10 (i + 1/2) + 0.0004
\cdot 10 (j + 1/2)$ m.

The checks:

1. Every gauge line: one flood model per line at `--start` plus its time,
   three areas each; each area's water elevation equals the gauge file's
   `surface_elevation` at that line to the last digit and $S(t)$ within
   $4 \epsilon Z$, its depth equals the gauge file's, its bed equals $z_b$ of
   its cell within $4 \epsilon Z$, its speed is below $4 \epsilon c$; its
   polygon, taken back to UTM, is the gauge's cell within 1 mm and holds
   the gauge point.
2. `--peak`: one model at the last time; each area at the largest surface
   of its gauge file, within one log interval of 3600 s, and within
   $4 \epsilon Z$ of the largest $S$ over the gauge times.
3. Plotfiles: one model per plotfile; each area's water elevation equals
   the gauge file's at the same step and the plotfile's
   `surface_elevation` of the cell, its depth the plotfile's `depth` of
   the cell (a cell read as $(j, i)$ gives another depth), and its speed
   that of the gauge file within 4 epsilons of the speed. The water is
   still, so the speeds are round-off; the speed formula is pinned by
   `tools/tests/test_export_erad.py`. A plotfile holds its time in the
   precision of the build, a gauge file in double: the two are matched
   in the precision of the build, and so are the values. In single
   precision this hides a tool error below half a float32 spacing (for
   example a surface rebuilt in double as bed + depth); the double build
   still catches it.

The bounds are in machine epsilons $\epsilon$ of the plotfile's reals
($2^{-23}$ in single precision, $2^{-52}$ in double), as in
`Tests/check_balance.py`. $Z = 300.13$ m is above the highest surface:
the bed and the surface are formed near 300 m, so each rounding there is
up to $\epsilon Z / 2$; $4 \epsilon Z$ is $1.4 \times 10^{-4}$ m in single
and $2.7 \times 10^{-13}$ m in double, and the runs are within $0.85
\epsilon Z$. Rain and evaporation are added to the depth as compensated
sums, so it drifts by about one rounding of $h$ over the run.
$c = \sqrt{g h} = 1.08$ m/s is the gravity-wave speed at the largest depth
(0.119 m). The scheme is well balanced, so the rounding at 300 m drives no
flow, and a disturbance of about one rounding of $h$ moves the water at
$u = c\,\eta / h \approx \epsilon c$. $4 \epsilon c$ is $5.1 \times
10^{-7}$ m/s in single and $9.6 \times 10^{-16}$ m/s in double, and the
runs are at $0.64 \epsilon c$ and $0.69 \epsilon c$.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The basin, its place and
the asset points are synthetic. The flood input follows the classes
`FloodModel` and `FloodModelArea` of ERAD, the Energy Resilience Analysis
for electric Distribution systems tool of the National Laboratory of the
Rockies (A. Latif, K. Duwadi, K. Sedzro, S. A. Abraham, B. Palmintier;
<https://github.com/NLR-Distribution-Suite/erad>, BSD 3-Clause, read at
commit bf6d6a5). Thanks to the ERAD developers for an open flood model. No
ERAD code is copied, and this test does not need ERAD.

## How to run

From the build directory (the test is registered when the packages of
`tools/` import):

```bash
ctest -R erad_export --output-on-failure
```

By hand, from an empty directory, with `FLUME` the source tree:

```bash
mpiexec -n 3 /path/to/flume $FLUME/Tests/ERADExport/inputs flume.rain.file=$FLUME/Tests/AssetLevels/hyetograph_two_bursts.txt
```

```bash
python3 $FLUME/Tests/ERADExport/check_erad_export.py $FLUME/tools $FLUME/Tests/AssetLevels/hyetograph_two_bursts.txt
```

## Expected Results

On 3 December 2026 (Release, double precision, 3 ranks, about 1.5 s):

| Check | Result |
| --- | --- |
| Gauge lines | 990 times x 3 areas; largest gap to $S(t)$ 5.7e-14 m |
| Peak | $S$ 300.1216 m at 3600 s; log interval up to 12.8 s |
| Plotfiles | 34 times x 3 areas, the values of the gauge files |

On 5 December 2026, single precision (same machine): largest gap to $S(t)$
2.2e-5 m (bound 1.4e-4 m), largest bed gap 3.0e-5 m, largest speed
8.3e-8 m/s (bound 5.1e-7 m/s); 4944 steps, 34 plotfiles.

One-line changes to the tool that this test catches (each checked): the
surface read from the depth column, the depth taken as the surface less
300 m, the cell corners from $(j, i)$, the plotfile cell read as $(j, i)$.
One-line changes to `inputs` that it catches in both precisions (each
checked): `flume.evaporation.rate = 14.5` (gap 3.4e-4 m),
`flume.bed.slope = 0.00021 0.0004` (bed 3.5e-4 m off at `pad_a`),
`flume.init.velocity = 2e-6 0`. `flume.init.surface_elevation =
300.1000000001` (gap 1e-10 m) fails in double only: in single it is below
the rounding of a surface at 300 m.

## CTest

`erad_export` (labels `regression` and `tools`), in
`ERADExportTests.cmake`.
