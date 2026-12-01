# Environment Agency Test 4: a slow wave over a flat floodplain

## Purpose

A comparison of FLUME with another solver on a published benchmark. Test 4
of the Environment Agency 2D benchmarks (Néelz and Pender 2013) floods a
dry, flat floodplain through a breach. The case uses the set-up of the test
for LISFLOOD-FP 8.0 and its results, published by Shaw et al. (2021) with
their paper:

J. Shaw, G. Kesserwani, J. Neal, P. Bates and M. K. Sharifian (2021),
LISFLOOD-FP 8.0: the new discontinuous Galerkin shallow-water solver for
multi-core CPUs and GPUs, *Geoscientific Model Development* 14, 3577-3602,
<https://doi.org/10.5194/gmd-14-3577-2021> (Sect. 3.1, Figs. 6 and 7).

The test:

| Item | Value |
| --- | --- |
| Floodplain | 1000 x 2000 m, flat, bed at 0 m, dry at the start |
| Friction | Manning n = 0.05 |
| Breach | 20 m wide, in the middle of the west side (y = 990 to 1010 m) |
| Inflow | 0 to 300 s: none; rises linearly to 20 m3/s at 3600 s; held to 14400 s; falls to 0 at 18000 s |
| Other sides | free outflow; the rest of the west side is a wall |
| Run | 5 h |
| Output | depth and speed at six points; depth along a line through the breach at 1 h |

The six points, in m: (50, 1000), (100, 1000), (200, 1000), (300, 1000),
(400, 1000) and (300, 1300).

LISFLOOD-FP gives results for three of its solvers at 5 m, the standard grid
of the test: ACC (local inertial), FV1 (first-order finite volume) and DG2
(second-order discontinuous Galerkin). FLUME is compared with all three, and
checked against DG2, the closest of the three in method to FLUME's
second-order scheme.

What is the same as in LISFLOOD-FP: the domain, the bed, n, the breach, the
inflow, the free sides, the wall, the points and the run time. The run
time, n, the breach position, the inflow, which sides are free, the points,
the domain and the flat 5 m DEM are read from the LISFLOOD-FP files by
`prepare_ea4.py`, which fails if `inputs_ea4` or `hydrograph_ea4.txt` says
otherwise.

What differs:

- **The solver.** FLUME's HLLC scheme at second order, CFL 0.45.
- **The points.** The points lie on cell corners at 5 m and 10 m. FLUME
  reads the cell above and to the right of the corner (x = 50 to 55 m,
  y = 1000 to 1005 m for point 1 at 5 m). LISFLOOD-FP counts its rows from
  the top and reads the row below (y = 995 to 1000 m). For points 1 to 5
  the two rows hold the same depths, by the symmetry of the test about
  y = 1000 m. Point 6 (300, 1300) is read 5 m from where LISFLOOD-FP reads
  it; at 5 h the two FLUME rows differ there by 0.12 mm.
- **The line.** LISFLOOD-FP writes the depth of the row of cells centred on
  y = 997.5 m at 5 m (y = 999.5 m at 1 m). `compare_ea4.py` takes FLUME's
  row nearest that y, read from the LISFLOOD-FP file, and prints its y: the
  same row at 5 m, the row centred on y = 995 m at 10 m.
- **Beside the breach.** The depth of the first cells from the breach
  depends on how each code brings the inflow in. There FLUME is 44 mm above
  DG2 in the first cell (0.532 against 0.488 m at 1 h), and ACC differs from
  DG2 by as much. These cells carry most of the RMS along the line, so
  `compare_ea4.py` also gives the RMS over x >= 50 m.
- **Output times.** LISFLOOD-FP writes the points every 60 s; FLUME writes
  them every 20 steps (`flume.log_int`), about 9 s at 5 m and 17 s at 10 m.
  The arrival is the time the depth reaches 0.01 m, interpolated linearly
  between the samples around it in both series.

## Files

| File | What it is |
| --- | --- |
| `inputs_ea4` | The deck at 5 m: 200 x 400 cells, boxes of 50, second order, the breach as a discharge segment, the six gauges. |
| `hydrograph_ea4.txt` | The inflow in m3/s: the `ea4.bdy` values (m2/s) times the 20 m of the breach, linear between the lines. |
| `reference/acc`, `reference/fv1`, `reference/dg2` | The LISFLOOD-FP 8.0 results at 5 m: `ea4.stage` (depth at the six points), `ea4.velocity` (speed at the six points) and `ea4-0001.wd.sampleline` (depth along the line at 1 h). Unchanged copies of the files in `ea4.zip`, 147 KB in all. |
| `prepare_ea4.py` | Downloads `ea4.zip` (16.8 MB) from Zenodo, or reads a copy already downloaded (`--zip FILE`), checks its MD5, checks the deck and the hydrograph against the LISFLOOD-FP set-up and the 5 m DEM, and writes the results of the three solvers at 5 m or 1 m. At 5 m it checks that they are the files of `reference/`, byte for byte. Needs only Python 3. |
| `compare_ea4.py` | Reads FLUME's gauge files and plotfiles and the LISFLOOD-FP files. Prints the errors at each point and along the line, against each solver, and the same errors between the LISFLOOD-FP solvers. Checks bounds if given. Draws the figure with `--plot` (needs matplotlib). Otherwise needs only Python 3. |
| `EATest4Tests.cmake` | The two CTest tests below. |

`compare_ea4.py` takes:

| Argument | What it does |
| --- | --- |
| `--ref DIR` | The directory holding `acc/`, `fv1/` and `dg2/` (`reference` or the output of `prepare_ea4.py`). Required. |
| `--gauges RUN` | The run directory whose `gauge_p1.txt` ... `gauge_p6.txt` are read. The run must reach 18000 s. |
| `--profile RUN` | The run directory whose last plotfile, at 3600 s, gives the depth along the line. |
| `--against acc\|fv1\|dg2` | The solver the bounds apply to (default `dg2`). |
| `--max-rms-depth`, `--max-peak-depth`, `--max-arrival`, `--max-rms-speed` | Bounds at every point on the RMS depth difference (m), the peak depth difference (m), the arrival time difference (s, depth of 0.01 m, interpolated in time) and the RMS speed difference (m/s, while both depths are at least 0.01 m). Need `--gauges`. |
| `--max-profile-rms`, `--max-profile-rms-far`, `--max-front` | Bounds on the RMS depth difference along the line (m), the same over x >= 50 m (m), and the difference in front position (m, last cell of 0.01 m, each run on its own cells). The RMS is over the cells where either depth is at least 0.01 m. Need `--profile`. |
| `--plot FILE` | Writes the figure. |

## Data and acknowledgements

The set-up and the results come from the Zenodo record of the paper:

J. Shaw, G. Kesserwani, J. Neal, P. Bates and M. K. Sharifian (2021),
*LISFLOOD-FP 8.0 results of Environment Agency and Storm Desmond
simulations*, Zenodo, <https://doi.org/10.5281/zenodo.4661888>, file
`ea4.zip`. Creative Commons Attribution 4.0 (CC BY 4.0), read on
30 November 2026. The paper cites the record as
<https://doi.org/10.5281/zenodo.4066823>.

What is redistributed: the nine result files of `reference/` (the 5 m
results of ACC, FV1 and DG2), unchanged, under CC BY 4.0. What the user
downloads: `ea4.zip`, with `prepare_ea4.py`, for the set-up check and the
1 m results. The deck and the hydrograph are written from the set-up files
`ea4.par`, `ea4.bci`, `ea4.bdy` and `ea4.stage`.

The test itself is that of S. Néelz and G. Pender, *Benchmarking the latest
generation of 2D hydraulic modelling packages*, Environment Agency report
SC120002 (2013). LISFLOOD-FP is developed by the LISFLOOD-FP developers
(<https://doi.org/10.5281/zenodo.4073011>).

Thanks to J. Shaw, G. Kesserwani, J. Neal, P. Bates and M. K. Sharifian for
publishing the complete set-up and results of their runs under an open
licence. Thanks to S. Néelz and G. Pender and the Environment Agency for the
benchmark, and to the LISFLOOD-FP developers.

## How to run

From an empty directory, with an MPI build:

```bash
python3 <repo>/Tests/EATest4/prepare_ea4.py lisflood
```

```bash
mkdir run5 && cd run5 && mpiexec -n 4 <build>/flume <repo>/Tests/EATest4/inputs_ea4 flume.bc.breach.file=<repo>/Tests/EATest4/hydrograph_ea4.txt && cd ..
```

```bash
mkdir run5h1 && cd run5h1 && mpiexec -n 4 <build>/flume <repo>/Tests/EATest4/inputs_ea4 flume.bc.breach.file=<repo>/Tests/EATest4/hydrograph_ea4.txt flume.stop_time=3600 && cd ..
```

```bash
python3 <repo>/Tests/EATest4/compare_ea4.py --ref <repo>/Tests/EATest4/reference --gauges run5 --profile run5h1 --plot ea4.png
```

The first step is optional: `reference/` already holds the 5 m results.
With `--resolution 1m`, `prepare_ea4.py` writes the 1 m results, which
`compare_ea4.py --ref lisflood` reads the same way. For 10 m cells add
`flume.n_cell="100 200" flume.max_grid_size=25`.

## Expected Results

From the runs of 30 November 2026 (FLUME at fa5e484, Apple clang, macOS
arm64, Release, double precision, 4 ranks).

![FLUME and LISFLOOD-FP 8.0 on EA Test 4](../../Docs/sphinx_doc/figures/ea_test4.png)

The figure: depth and speed at points 1, 3, 5 and 6 (the points of Fig. 6 of
the paper) over 5 h, and the depth along the line at 1 h (Fig. 7), at 5 m.

Errors at the six points, FLUME at 5 m less LISFLOOD-FP at 5 m, over 5 h.
The bold rows are against DG2. The last row gives the same errors between
ACC and DG2, as a scale.

| Against | RMS depth, mm | Peak depth, mm | Arrival, s | RMS speed, m/s |
| --- | --- | --- | --- | --- |
| ACC | 0.6 to 1.7 | -0.3 to +1.5 | -9 to +36 | 0.001 to 0.032 |
| FV1 | 2.4 to 5.0 | +0.1 to +3.6 | +55 to +273 | 0.002 to 0.053 |
| **DG2** | **0.4 to 1.5** | **-0.1 to +1.7** | **-43 to -4** | **0.0015 to 0.009** |
| ACC less DG2 | 0.8 to 1.4 | -0.2 to +0.6 | -58 to -21 | 0.002 to 0.023 |

The depth along the line at 1 h:

| Run | RMS against DG2, mm | Over x >= 50 m, mm | Front, m |
| --- | --- | --- | --- |
| **FLUME, 5 m** | **6.1** | **1.2** | **392.5** |
| FLUME, 10 m (row at y = 995 m) | 5.3 | 3.3 | 395.0 |
| LISFLOOD-FP ACC, 5 m | 6.2 | 2.7 | 397.5 |
| LISFLOOD-FP FV1, 5 m | 9.7 | 9.8 | 422.5 |
| LISFLOOD-FP DG2, 5 m | - | - | 392.5 |

Over x >= 50 m the error falls from 3.3 to 1.2 mm when the cells go from
10 to 5 m. Over the whole line the 10 m run is lower only through the first
cell, whose depth is an average over 10 m.

FLUME at 10 m against DG2 at 5 m, at the six points: RMS depth up to
2.4 mm, peak depth within 1.8 mm, arrival up to 65 s early, RMS speed up to
0.010 m/s.

The water balance closes: 285,000 m3 enter through the breach in 5 h, and
the residual stays below 2e-10 m3. At 5 h FLUME holds 265,382 m3 on the
floodplain and 19,618 m3 have left it. Integrating the depth of the
LISFLOOD-FP runs at 5 h gives 265,650 m3 (DG2), 264,080 m3 (FV1) and
230,200 m3 (ACC). Their `.mass` files show where the rest went: 19,455,
20,888 and 54,792 m3 left through the free sides.

Running time on 4 ranks: 193 s for 5 h at 5 m, 8.2 s for 1 h at 5 m, 18.5 s
for 5 h at 10 m. The time step at 5 m is 0.35 to 0.45 s (0.347 s from 1 h
to 4 h). It is set by the cell beside the breach, and FLUME adds the wave
speeds in x and y in its CFL condition.

At 10 m, to 1 h, the same results come from one box per rank (2 boxes of
100 x 100 cells on 2 ranks, no tiling) and from 32 boxes on 3 ranks with tiles of 8 x 8 cells,
with `amrex.init_snan=1 fab.do_initval=1 amrex.fpe_trap_invalid=1`: the
gauge files agree to the last digit.

## CTest

| Test | Ranks | What it runs | Bounds against DG2 | FLUME gives |
| --- | --- | --- | --- | --- |
| `ea_test4_points_10m` | 4 (1 without MPI) | 5 h at 10 m (32 boxes), 18 s | RMS depth 3.5 mm, peak depth 3 mm, arrival 100 s, RMS speed 0.015 m/s, at every point | 2.4 mm, 1.8 mm, 65 s, 0.010 m/s |
| `ea_test4_profile_5m` | 3 (1 without MPI) | 1 h at 5 m (32 boxes on 3 ranks), 10 s | RMS along the line 7.5 mm, over x >= 50 m 2 mm, front 5 m | 6.1 mm, 1.2 mm, 0 m |

The tests are left out of Debug builds, where they take 517 s and 294 s.
Both pass there with signalling-NaN fills and the trap on invalid
operations.

Runs that fail, checked on 30 November 2026:

| Change | Points test | Profile test |
| --- | --- | --- |
| n = 0.045 instead of 0.05 | fails: RMS depth 14 mm, arrival 169 s | fails: 8.9 mm over x >= 50 m, front 10 m |
| Inflow times 0.95 | fails: RMS depth 9 mm | not run |
| `flume.order = 1` | fails: RMS depth 10 mm, arrival 498 s | fails: 9.7 mm over x >= 50 m, front 30 m |
| The same inflow through a 10 m breach | fails: RMS speed 0.032 m/s at point 1 | fails: 8.9 mm along the line |
| The same inflow through a 40 m breach | fails: RMS depth 5.0 mm at point 1 | passes |

Away from the breach the width of the breach does not change the depth,
so the profile test does not see a 40 m breach; the points test does.
