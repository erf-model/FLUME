# Rain on a laboratory board with cube buildings

## Purpose

A comparison of FLUME with measurements of rain falling on streets between
buildings. Zhang et al. (2020) let constant rain fall on an impervious board
with no buildings, with 50 cubes in line, or with 50 cubes staggered, and
measured the runoff at the outlet. The case runs the three runs with the
highest rain and compares the outlet hydrographs with the measured ones,
digitised from Fig. 2 of the paper. The run without buildings is also
checked against the kinematic-wave solution for a plane:

T. Zhang, Y. Xiao, D. Liang, H. Tang, S. Yuan and B. Luan (2020), Rainfall
runoff and dissolved pollutant transport processes over idealized urban
catchments, *Frontiers in Earth Science* 8:305,
<https://doi.org/10.3389/feart.2020.00305> (Sect. "Experimental setup",
Figs. 1 and 2).

The experiment:

| Item | Value |
| --- | --- |
| Board | 2.96 m along x (down the slope) by 1.48 m along y, impervious wood, slope 1 degree |
| Sides | walls of 4 cm on three sides; the water falls freely over the downstream side, x = 2.96 m |
| Buildings | 50 cubes of 0.148 m, 0.10 m high, one in each 0.296 m square of a 10 x 5 grid (25 % of the board); none, in line or staggered (Fig. 1) |
| Rain | constant from t = 0 on a dry board, nozzles 17 m up, uniformity above 90 % |
| Runs used | B-77.43 (no buildings, 77.43 mm/h), I-79.56 (in line, 79.56 mm/h), S-73.35 (staggered, 73.35 mm/h) |
| Measured | runoff at the outlet, mL/s (Fig. 2, stars); the figure leaves out 500 to 1500 s |
| Manning n | 0.045 without buildings, 0.050 with them: the values the paper fitted to its runs |

What is the same as in the paper: the board, the slope, the walls, the free
outlet, the cubes and both layouts, the rain rates, n.

What differs:

- **The solver.** FLUME's HLLC scheme at second order, CFL 0.45, on
  240 x 120 cells of 0.01233 m. The paper used 301 x 151 grid points,
  300 x 150 cells of 0.0098667 m.
- **The cells of the cubes.** At 240 x 120 a cube is 12 x 12 cells with 6
  cells on each side of it in its square, so the cubes lie on cell edges.
  The paper's grid puts 15 cells in a cube and 7.5 on each side. The same
  masks serve runs of 80 x 40 and 480 x 240 cells.
- **The cubes.** FLUME raises the bed by 0.10 m in the cells of a cube. Rain
  falls on the roofs and runs off them into the streets. The paper cut the
  cubes out of its mesh and added the roof rain to the ground around them.
  Both send the roof rain to the outlet; at steady state the outflow is the
  rain rate times the whole board.
- **The outlet.** A `stage` segment along x = 2.96 m with its level
  (0 m) 0.048 m below the bed there, which gives a free fall: the boundary
  state is critical flow out. At 500 s the water at the outlet is 1.2 mm
  deep.
- **The time compared.** Only 0 to 500 s, the left part of Fig. 2. The text
  gives 1680 s of rain for every run, but in Fig. 2 the recession of the B
  runs starts about 80 s before that of the I and S runs, so the end of the
  rain is not known to better than that for each run.
- **The plateau.** The measured plateaus are 7.3 % above the rain rate
  times the board area (4.381 m2) for B-77.43, 0.4 % above for I-79.56 and
  1.4 % below for S-73.35. The paper's own computed lines, read from Fig. 2,
  level off 2 to 3 % above the rain rate times the board; the paper states
  that the equilibrium equals the rain input and gives no reason for the
  difference. FLUME levels off at the rain rate times the board.
  `compare_urban_rain.py` compares the shapes with each hydrograph divided
  by its own plateau, and prints the absolute values.
- **Manning n.** The decks use the paper's fitted n. With the same n the
  paper's computed line for B-77.43 rises sooner than FLUME: read from
  Fig. 2, it reaches half its plateau at about 37 s (to within about 3 s),
  FLUME and the kinematic-wave solution at 49 s. So the fitted n of the
  paper's model is not the n that best fits the measurements in FLUME
  (see the sweep of n below).
- **The flow regime.** At the outlet the discharge per unit width is about
  6.4e-5 m2/s, a Reynolds number of about 64: sheet flow that would be
  laminar without the rain. Manning n is an effective value here, as in
  the paper.

## Files

| File | What it is |
| --- | --- |
| `inputs_blank`, `inputs_inline`, `inputs_staggered` | The decks of B-77.43, I-79.56 and S-73.35: 240 x 120 cells in 8 boxes, second order, 500 s, the free outlet as a stage segment, the water balance every 20 steps. |
| `buildings_inline.asc`, `buildings_staggered.asc` | The cubes of the two layouts: ESRI ASCII grids of 240 x 120 cells, 1 in a cube and 0 elsewhere. |
| `prepare_urban_rain.py` | Writes the two masks; with `--check` fails unless the files here are the ones it writes. Needs only Python 3. |
| `measured_fig2.txt` | The measured runoff of the three runs from 0 to 500 s: 59 points (run, time in s, runoff in mL/s), digitised from Fig. 2. |
| `digitise_fig2.py` | Reads the stars of the three runs from the image of Fig. 2 in the PDF of the paper and writes `measured_fig2.txt`; with `--check FILE` fails unless FILE holds the same points. Its docstring gives the method and the three rules checked by eye. Needs numpy, scipy and Pillow. |
| `compare_urban_rain.py` | Reads `water_balance.txt` of each run, takes Q(t) as the time derivative of the outlet volume, prints the plateau, the times to 50 % and 90 % of the plateau and the RMS difference of Q / plateau, optionally compares with the kinematic-wave solution, and checks bounds. Draws the figure with `--plot` (needs matplotlib). Otherwise needs only Python 3. |
| `UrbanRainLabTests.cmake` | The four CTest tests below. |

`compare_urban_rain.py` takes:

| Argument | What it does |
| --- | --- |
| `RUN=DIR` | One or more runs: `B-77.43`, `I-79.56` or `S-73.35`, and the directory holding the `water_balance.txt` of that run. The run must reach 500 s. |
| `--measured FILE` | The measured points (default `measured_fig2.txt` beside the script). |
| `--max-plateau-error F` | Bound on the model plateau, the mean Q over 300 to 500 s, relative to the rain rate times the board area (default 0.001). |
| `--max-dt S` | Bound on the difference between the model and measured times to half the plateau, in s (default 10). The measured time is interpolated between the stars, with runoff 0 at t = 0, relative to the mean of the stars after 150 s. |
| `--max-rms F` | Bound on the RMS difference of Q / plateau at the times of the stars, model and measured each divided by its own plateau (default 0.10). |
| `--kinematic N` | Also compares each run with the kinematic-wave solution on the plane with Manning n = N (below). |
| `--max-kw-dt S`, `--max-kw-rms F` | Bounds on the difference from the kinematic-wave time to half the plateau, in s (default 1), and on the RMS difference of Q / Qe over 0 to 2 t_eq (default 0.02). |
| `--plot FILE` | Writes the figure. |

The kinematic-wave solution for constant rain i on a plane of length L,
slope S and Manning n, from a dry start, with Qe the rain rate times the
board:

```text
t_eq = (n L / (sqrt(S) i^(2/3)))^(3/5)
Q / Qe = (t / t_eq)^(5/3) for t <= t_eq, 1 after
```

For B-77.43 with n = 0.045, t_eq = 74.0 s and Q reaches half of Qe at
0.5^(3/5) t_eq = 48.8 s. The kinematic number S L / (F^2 h) is about 300, so
the kinematic wave applies.

The time to 90 % of the plateau is printed but not checked. The measured
I-79.56 and S-73.35 creep up the last 15 % of their plateaus over 90 to
250 s, so their 90 % crossing falls on a flat stretch and moves by tens of
seconds with the level. FLUME, the kinematic wave and the paper's own
computed lines all level off by about 100 s; the slow approach is in the
measurements only, and the paper gives no cause for it. About 15 of the
roughly 20 stars of each run lie on the plateau, where both curves are
near 1 after the division; t50 is the check that sees the rising limb.

## Data and acknowledgements

The experiment and the measurements are those of Zhang et al. (2020), cited
above, published open access under the Creative Commons Attribution
License (CC BY), as the article states. The paper states that its datasets
are included in the article and its supplementary material; the
hydrographs are given only as Fig. 2.

What is redistributed: the 59 points of `measured_fig2.txt`, digitised from
Fig. 2, and the two masks, written from the description of the board and
Fig. 1, under CC BY with credit to Zhang et al. (2020). What the user
downloads: the PDF of the paper, only to repeat the digitisation, from
<https://doi.org/10.3389/feart.2020.00305>. The image of Fig. 2 is extracted
with poppler's `pdfimages -f 5 -l 5 -j feart-08-00305.pdf fig2`; its MD5 is
`0d538a69492192291ed9351dfa924642`.

Thanks to T. Zhang, Y. Xiao, D. Liang, H. Tang, S. Yuan and B. Luan for the
experiments and for publishing them under an open licence.

## How to run

From an empty directory, with an MPI build, for each layout:

```bash
mkdir blank && cd blank && mpiexec -n 4 <build>/flume <repo>/Tests/UrbanRainLab/inputs_blank && cd ..
```

```bash
mkdir inline && cd inline && mpiexec -n 4 <build>/flume <repo>/Tests/UrbanRainLab/inputs_inline flume.buildings.file=<repo>/Tests/UrbanRainLab/buildings_inline.asc && cd ..
```

```bash
mkdir staggered && cd staggered && mpiexec -n 4 <build>/flume <repo>/Tests/UrbanRainLab/inputs_staggered flume.buildings.file=<repo>/Tests/UrbanRainLab/buildings_staggered.asc && cd ..
```

```bash
python3 <repo>/Tests/UrbanRainLab/compare_urban_rain.py B-77.43=blank I-79.56=inline S-73.35=staggered --plot urban_rain_lab.png
```

For 80 x 40 cells add `flume.n_cell="80 40" flume.max_grid_size=20`. To
check the masks and the digitised points:

```bash
python3 <repo>/Tests/UrbanRainLab/prepare_urban_rain.py --check
```

```bash
python3 <repo>/Tests/UrbanRainLab/digitise_fig2.py fig2-000.jpg --check <repo>/Tests/UrbanRainLab/measured_fig2.txt
```

## Expected Results

From the runs of 30 November 2026 (FLUME at fc86a0f, Apple clang, macOS
arm64, Release, double precision, 4 ranks).

![FLUME and the measured runoff of Zhang et al. (2020)](../../Docs/sphinx_doc/figures/urban_rain_lab.png)

At 240 x 120:

| Run | Rain x area, mL/s | FLUME plateau, mL/s | Measured plateau, mL/s | t50 FLUME, s | t50 measured, s | t90 FLUME, s | t90 measured, s | RMS of Q / plateau |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| B-77.43 | 94.22 | 94.22 | 101.14 | 48.7 | 41.1 | 69.9 | 66.3 | 0.059 |
| I-79.56 | 96.82 | 96.82 | 97.21 | 51.3 | 46.1 | 77.3 | 135.7 | 0.070 |
| S-73.35 | 89.26 | 89.26 | 88.01 | 53.7 | 57.7 | 79.8 | 92.1 | 0.043 |

FLUME reaches the plateau sooner than the measured I-79.56 and S-73.35
runs, which rise slowly over their last 15 % (see the figure). B-77.43
rises faster than FLUME in the measurements and levels off 7 % higher. The
measured t50 grows from B to I to S (41, 46, 58 s); FLUME gives 49, 51 and
54 s.

The grid:

| Cells | Cell, m | t50 B / I / S, s | RMS B / I / S | Time, 4 ranks per run |
| --- | --- | --- | --- | --- |
| 80 x 40 | 0.037 | 48.8 / 49.5 / 51.2 | 0.059 / 0.072 / 0.053 | 3 to 5 s (3 ranks) |
| **240 x 120** | **0.0123** | **48.7 / 51.3 / 53.7** | **0.059 / 0.070 / 0.043** | **100 to 120 s** |
| 480 x 240 | 0.0062 | 48.7 / 51.7 / 54.1 | 0.059 / 0.070 / 0.041 | 1060 to 1250 s |

The times are for the three runs at once on a 12-core machine; the 80 x 40
runs used 3 ranks each. Without buildings t50 does not change with the grid
(48.8, 48.7, 48.7 s); with them it grows by 2.2 and 2.9 s from 80 x 40 to
480 x 240, by 0.4 s from 240 x 120 to 480 x 240.

The kinematic wave, B-77.43 with n = 0.045, t_eq = 74.0 s:

| Cells | t50 FLUME, s | t50 kinematic wave, s | RMS of Q / Qe over 0 to 148 s |
| --- | --- | --- | --- |
| 80 x 40 | 48.8 | 48.8 | 0.0082 |
| 240 x 120 | 48.7 | 48.8 | 0.0080 |
| 480 x 240 | 48.7 | 48.8 | 0.0081 |

The mean depth at steady state is 1.00 mm (stored volume over the board);
the kinematic wave gives 5/8 of the depth at the outlet, 0.99 mm.

Manning n, at 80 x 40: the runs pass all three checks for

| Run | n that pass (of 0.020, 0.025, 0.030, 0.035, 0.040, 0.045, 0.050, 0.060, 0.070, 0.080) | Lowest RMS |
| --- | --- | --- |
| B-77.43 | 0.025 to 0.045 | 0.037 at n = 0.035 |
| I-79.56 | 0.040 to 0.060 | 0.064 at n = 0.060 |
| S-73.35 | 0.045 to 0.080 | 0.032 at n = 0.060 |

All three pass at n = 0.045, and at the paper's values (0.045 without
buildings, 0.050 with them).

The water balance closes: the residual stays below 5e-15 m3 over 500 s.
The water is at most 1.6 mm deep on the board without buildings and 3.2 mm
in the streets with them; it does not reach the roofs.

At 80 x 40, the I-79.56 and S-73.35 runs give the same results from one
box per rank (2 boxes of 40 x 40 cells on 2 ranks, no tiling) and from
8 boxes on 3 ranks with tiles of 8 x 8 cells, with
`amrex.the_arena_init_size=0 amrex.init_snan=1 fab.do_initval=1 amrex.fpe_trap_invalid=1`:
the same number of steps, the volumes at 500 s within 1e-17 m3, and the
same printed results.

## CTest

| Test | Ranks | What it runs | Bounds | FLUME gives |
| --- | --- | --- | --- | --- |
| `urban_rain_blank` | 3 (1 without MPI) | B-77.43, 500 s at 80 x 40 (8 boxes), 5 to 10 s | plateau 0.1 %, t50 10 s, RMS 0.10; kinematic wave with n = 0.045: t50 1 s, RMS of Q / Qe 0.02 | 0.0 %, 7.7 s, 0.059; 0.0 s, 0.008 |
| `urban_rain_inline` | 3 (1 without MPI) | I-79.56, the same, 6 to 14 s | plateau, t50 and RMS as above; the run prints 800 raised cells | 0.0 %, 3.4 s, 0.072 |
| `urban_rain_staggered` | 3 (1 without MPI) | S-73.35, the same, 6 to 17 s | the same | 0.0 %, 6.5 s, 0.053 |
| `urban_rain_masks` | - | `prepare_urban_rain.py --check` | the masks are those the script writes | - |

The longer times are from a loaded machine.

The tests are left out of Debug builds, which were not timed for these
runs.

Runs that fail and runs that pass, at 80 x 40, checked on 30 November 2026:

| Change | Result |
| --- | --- |
| n = 0.015 with buildings (I-79.56, S-73.35) | fail: t50 25 and 27 s, RMS 0.17 and 0.18 |
| n = 0.10 with buildings (I-79.56) | fails: t50 74 s, RMS 0.11 |
| n = 0.050 or 0.020 without buildings (B-77.43) | fail: t50 51.9 and 30.2 s against 41.1 s measured |
| n = 0.040 or 0.050 without buildings (B-77.43, kinematic check) | fail: t50 45.5 and 51.9 s against 48.8 s, RMS of Q / Qe 0.037 |
| `flume.order = 1` (B-77.43) | fails: t50 28.1 s, kinematic RMS 0.17 |
| The inline deck without its buildings file | fails: no "800 cell(s) raised" in the output |
| A changed cell in `buildings_inline.asc` | `urban_rain_masks` fails |
| Rain of 70 instead of 79.56 mm/h (I-79.56) | fails: plateau 12 % below rain x area |
| The staggered cubes in the I-79.56 run | passes: t50 49.8 s, RMS 0.072 |
| No cubes in the I-79.56 run, n = 0.050 | passes: t50 51.3 s, RMS 0.077 |
| An `outflow` outlet instead of the free fall (I-79.56) | passes: t50 49.8 s, RMS 0.071 |

The outlet hydrograph does not tell the two layouts apart, or the cubes
from no cubes at the same n, or the two outlets. With the same n the cubes
change t50 by under 2 s in FLUME. The tests check the friction, the rain,
the volume balance with roof rain draining to the outlet, that the cubes
are raised, and that the masks are unchanged; not where in the board the
cubes stand.
