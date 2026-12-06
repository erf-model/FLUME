# A FLUME run scored against a gauge and high-water marks

## Purpose

Check `tools/prepare_gauges.py` and `tools/compare_gauges.py` on files that
FLUME itself writes. `prepare_gauges.py` turns a synthetic USGS stage record
and a file of high-water marks into a stage table, `marks.txt` and the
gauge keys of `gauges.inputs`; FLUME runs a lake at rest on a sloped bed
with those keys; `compare_gauges.py` reads the gauge file and the last
plotfile of the run and scores them. The check compares every score with
its closed form. The bed is a plane that rises in x and in y, so each cell
has its own bed: a cell read as (j, i) instead of (i, j), a gauge file or
plotfile that `compare_gauges.py` reads wrongly, or a gauge datum left out
changes a printed value. The tools are described in `tools/README.md` and
the gauges of FLUME in `Docs/sphinx_doc/Inputs.rst` (`flume.gauges.*`).

## Files

| File | What it is |
| --- | --- |
| `inputs` | 40 x 30 cells of 25 m in EPSG:26918 (UTM zone 18N) from (594400, 4523600) m, boxes of 16 cells, closed. The bed is 9 m at the lower corner and rises 0.001 in x and 0.002 in y; the surface is level at 10 m, so the cells whose bed is at or above 10 m are dry. To 60 s, a log line every 5 steps, flood maps on. The gauge keys come from `FILE=<prep>/gauges.inputs`. |
| `sites.txt` | One stage gauge `g`, the synthetic site `USGS-00000001`, at (594557, 4523686) m, in cell (6, 3). |
| `data/usgs/USGS-00000001_00065_20210901T180000_20210901T180100.json` | The synthetic record: gage height 2.5, 2.8, 3.1, 3.4, 3.0 and 0.5 ft at 0, 10, ..., 50 s after 2021-09-01T18:00Z, all approved, on a gauge datum of 30 ft NAVD88 (9.144 m). It has the layout that `--download` writes. |
| `marks.csv` | Six marks in EPSG:26918 (columns `x y z id`): `w1`, `w2` and `w3` under the lake, in cells (10, 2), (2, 9) and (20, 8); `d1` in the dry cell (30, 20), 0.2125 m above its bed; `b1` in the dry cell (35, 25), below its bed; `out` outside the domain. The cell (8, 20), that of `w3` read as (j, i), is dry. |
| `check_gauge_scores.py` | Runs `compare_gauges.py` on the run directory and the prep directory and checks each printed score against its closed form (below), the cells that `prepare_gauges.py` gave the gauge and the marks, and that the gauge file keeps the surface at 10 m. |
| `GaugeScoresTests.cmake` | The CTest definitions, included from the tools block of `Tests/CMakeLists.txt`. |

The closed forms, with $z_b(i, j) = 9 + 0.001 \cdot 25 (i + 1/2) + 0.002
\cdot 25 (j + 1/2)$ m the bed of cell (i, j) and the model at 10 m in every
wet cell:

- stage: $o_k = 9.144 + 0.3048 h_k$ m; with $e_k = 10 - o_k$, NSE
  $= 1 - \sum e_k^2 / \sum (o_k - \bar o)^2$, RMSE $= \sqrt{\overline{e^2}}$,
  bias $= \bar e$; the cell bed $z_b(6, 3) = 9.3375$ m, and one observation
  (0.5 ft, 9.2964 m) is below it;
- marks: the errors $10 - z$ of `w1`, `w2` and `w3` give the MAE, the mean
  error and the largest error; `d1` and `b1` are dry; `d1` is $11 -
  z_b(30, 20) = 0.2125$ m above its bed, and `b1` is below $z_b(35, 25) =
  11.1625$ m.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The record, the sites and
the marks are synthetic, written for this test; the site `USGS-00000001` is
not a USGS site. The record has the layout of the USGS Water Data APIs
(U.S. Geological Survey, <https://api.waterdata.usgs.gov/>), whose data
`tools/prepare_gauges.py` reads for real cases.

## How to run

From the build directory (the tests are registered when the packages of
`tools/` import):

```bash
ctest -R gauge_scores --output-on-failure
```

By hand, from an empty directory:

```bash
python3 <repo>/tools/prepare_gauges.py --crs EPSG:26918 --lower 594400 4523600 --cells 40 30 --cell 25 --start 2021-09-01T18:00 --end 2021-09-01T18:01 --sites <repo>/Tests/GaugeScores/sites.txt --data <repo>/Tests/GaugeScores/data --out prep --marks <repo>/Tests/GaugeScores/marks.csv --mark-columns x y z id --mark-crs EPSG:26918
```

```bash
mpiexec -n 3 <build>/flume <repo>/Tests/GaugeScores/inputs FILE=prep/gauges.inputs
```

```bash
python3 <repo>/Tests/GaugeScores/check_gauge_scores.py prep <repo>/tools
```

## Expected Results

| Test | Result |
| --- | --- |
| `gauge_scores_prep` | `gauges.txt` places `g` in cell (6, 3); `marks.txt` holds 5 marks, 1 left out |
| `gauge_scores` | stage `g`: n 6, NSE -0.0729, RMSE 0.3021 m, bias +0.07876 m, observed peak 10.1803 m at 30 s, cell bed 9.3375 m, 1 observation below it. Marks: n 5, dry 2, MAE 0.03333 m, mean error -0.01333 m, largest error 0.05 m, a dry mark up to 0.2125 m above its bed, 1 below the bed of its cell. The surface stays at 10 m and the depth of the gauge cell at its closed form within 4 epsilons of 10 m (4.8e-6 m in single precision, 8.9e-15 m in double; the runs are within 5.7e-7 m and 0 m). |

`compare_gauges.py` prints 4 significant digits; the check allows half a
unit of the last digit. Nine mutants of `tools/` (the cell index of the
bed, the surface and the wet mask of a mark, the bed and the count below it
of a gauge, the surface of the flood map, the order of a plotfile box, the
gauge datum and the foot) each fail this test.
The one-line change `flume.init.surface_elevation = 10.000006` of `inputs`
fails the two checks of `gauge_g.txt` alone, in both precisions (in single
the depth is 5.2e-6 m off, against 4.8e-6 m; the scores stay within their
own bounds). `flume.init.surface_elevation = 10.000000000001` fails it in
double only (in single it is below the rounding of a surface at 10 m).

## CTest

`gauge_scores_prep` (label `tools`) and `gauge_scores` (labels `regression`
and `tools`, 3 ranks), which needs the first.
