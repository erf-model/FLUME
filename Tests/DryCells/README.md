# Dry cell tests

## Purpose

Check `flume.skip_dry_cells` (default 1): the step leaves out the arithmetic
of faces and cells that hold no water, and the results are the same to the
last bit as with `flume.skip_dry_cells = 0`, where every face and cell is
computed. Each case runs twice on the same ranks and boxes, once each way.
The second run must give every plotfile and the water balance log of the
first, byte for byte, and must hold dry and wet cells at the end, so the
comparison is not between two runs with nothing to skip. The first run is
also checked against the closed form or the pinned numbers of the test it is
taken from. The rule is in `Docs/sphinx_doc/theory/WettingDrying.rst` (Dry
cells in the step) and the input in `Docs/sphinx_doc/Inputs.rst`.

## Files

| File | What it is |
| --- | --- |
| `inputs_town` | 40 x 40 cells of 1 m in boxes of 16, the bed and the buildings of `Tests/Raster` (streets between blocks), a dry start, Manning 0.02, to 20 s. Three segments: `north` (discharge, 2 m3/s from `Tests/Inflow/hydrograph_half.txt`), `east` (stage at 0.15 m) and `south` (outflow). |
| `check_same.py` | Compares the plotfiles of a run with those of a reference run (`Tests/compare_plotfiles.py`, to the last bit), compares `water_balance.txt` byte for byte (both runs must write it), and counts the dry, wet and film cells of the last plotfile (`--min-dry`, `--min-wet`, `--min-film`; a film is a depth above 0 and at or below `--dry-depth`). |
| `DryCellsTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The other cases reuse `Tests/Bowl/inputs`, `Tests/Raster/inputs_streets` and
`Tests/DamBreak/inputs`.

## Data and acknowledgements

Every bed, building map and hydrograph is synthetic, written for the tests
of this repository. No external data are used or redistributed, and nothing
needs to be downloaded.

## How to run

From the build directory:

```bash
ctest -R dry_cells --output-on-failure
```

By hand, from two empty directories `all` and `skip` next to each other:

```bash
cd all
mpiexec -n 5 <build>/flume <repo>/Tests/DryCells/inputs_town \
    flume.bed.file=<repo>/Tests/Raster/streets_bed.asc \
    flume.buildings.file=<repo>/Tests/Raster/streets_heights.asc \
    flume.bc.north.file=<repo>/Tests/Inflow/hydrograph_half.txt \
    flume.order=2 flume.skip_dry_cells=0
cd ../skip
mpiexec -n 5 <build>/flume <repo>/Tests/DryCells/inputs_town \
    flume.bed.file=<repo>/Tests/Raster/streets_bed.asc \
    flume.buildings.file=<repo>/Tests/Raster/streets_heights.asc \
    flume.bc.north.file=<repo>/Tests/Inflow/hydrograph_half.txt \
    flume.order=2
python3 <repo>/Tests/DryCells/check_same.py town ../all --min-dry 400 --min-wet 400
```

## Expected Results

Double precision. In every pair the plotfiles and the log are the same byte
for byte. Cells at the end of the run:

| Case | Ranks, boxes | Order 1 | Order 2 |
| --- | --- | --- | --- |
| Town, 20 s: dry cells of 1600 | 5, 9 | 458 | 495 |
| Town, one box | 1, 1 | not run | 495 |
| Town under rain of 120 mm/h, dry depth 5 mm: film cells | 5, 9 | 514 | 551 |
| Bowl, half a period: dry cells of 10000 | 3, 16 | 6960 | 7862 |
| Dam break into the streets: dry cells | 2, 9 | 256 | 256 |
| Draining column, 5 s: dry cells of 1600 | 3, 7 | 556 | 692 |

The town runs take in 40 m3 through `north` (and 1.0667 m3 of rain in the
film case), as the closed form gives.

## CTest

Each name stands for two tests: `<name>_all` (`flume.skip_dry_cells = 0`,
checked against its reference) and `<name>` (the default, compared with
`<name>_all`).

| Tests | What they check |
| --- | --- |
| `dry_cells_town_order{1,2}` | A dry town with a discharge, a stage and an outflow segment, on 5 ranks (2, 2, 2, 2 and 1 box). |
| `dry_cells_town_one_box` | The same on one rank and one box; the pair a build without MPI runs. |
| `dry_cells_film_order{1,2}` | Rain on the town with a dry depth of 5 mm: cells that hold a film and count as dry. |
| `dry_cells_bowl_order{1,2}` | A shoreline that moves over a dry bed: cells dry out and get wet in every step. |
| `dry_cells_streets_order{1,2}` | A dam break between blocks whose roofs stay dry. |
| `dry_cells_column_order{1,2}` | The draining column, where the outflow limit scales the fluxes. |
| `abort_skip_dry_cells_two`, `_negative`, `_two_values` | A value other than 0 or 1, or two values, stops the run with a message that names the key. |

The pairs show that the two settings give the same results. They do not
show that the skip is taken: a build that never skipped would pass them, and
no test pins the default of 1. That the skipped branches are taken was shown
once by hand with one-line changes (a face skipped when only one side is
dry, a skipped zero not written, a shallow wet cell treated as dry, the
momentum of a cell that ends dry not set to zero, the outflow limit not
applied): each fails at least one pair. Three changes that skip fewer cells
(a strict `<` in either test, and a negative depth counted as empty) pass,
as they give the same results.
