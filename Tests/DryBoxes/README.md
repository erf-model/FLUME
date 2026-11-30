# Dry box tests

## Purpose

Check the whole boxes that `flume.skip_dry_cells` (default 1) leaves out of
the stages of the step (`Source/FLUME_DryBoxes.H`). A box is left out when
its valid cells hold no water and no discharge, the ghost cells beside its
faces hold no water, and no boundary segment, weir or bridge writes the
fluxes of its faces. The results must be the same to the last bit as with
`flume.skip_dry_cells = 0`.

Each case runs twice on the same ranks, in boxes of 4 x 4 cells (16 x 2 for
the channel), once each way. The second run must give every plotfile and the water balance log of
the first, byte for byte, and must print the number of boxes it left out,
summed over the stages. That number is pinned, so the comparison is not
between two runs with nothing to leave out. It does not depend on the rank
count: the sheet with the pool pins the same number on 1 and 3 ranks. The first run must not print it, and is checked against the closed
form or the columns of its water balance.

The cases are chosen so that each part of the rule has a test that fails
when that part is taken out:

| Part of the rule | Case that fails without it |
| --- | --- |
| A valid cell with a discharge keeps its box | `dry_boxes_film_order*` |
| ... and so does a discharge of -0 (only the sign bits in the plotfiles differ) | `dry_boxes_film_signed_zero` |
| The ghost cells beside the faces | all cases |
| The fluxes of a box are written as zero in its first stage left out | `dry_boxes_sheet*` |
| ... and again after a stage in which it was computed | `dry_boxes_sheet_pool` |
| A discharge segment keeps its boxes | `dry_boxes_town_order*` (on a high side), `dry_boxes_channel` (on a low side) |

Boxes beside a `normal_depth` or `rating_curve` segment, a weir or a bridge
are also always computed. No case here gives other results without that:
the ghost cells of such a box show the water on the other side. It is kept
as a guard. For a bridge, `dry_boxes_bridge` fails through its pinned count
(50 boxes left out instead of 42).

## Files

| File | What it is |
| --- | --- |
| `inputs_moving_film` | 32 x 8 cells of 1 m, walls, flat bed, no friction, to 4 s. For x < 24 m a film 4 mm deep, below `flume.dry_depth` = 5 mm, starts at (0.1, 0.02) m/s; beyond, a still pool 0.05 m deep. With `flume.init.surface_elevation=0.0` and `flume.init.velocity=-0.1 -0.02` the bed is dry for x < 24 m and its initial discharges are -0. |
| `inputs_draining_sheet` | 32 x 8 cells of 1 m, flat bed, no friction, outflow segments `west` and `east`, to 3 s. For x < 24 m a sheet 6 mm deep runs out of `west` at 0.1 m/s; evaporation of 2160 mm/h takes it below the dry depth at about 1.7 s. Beyond x = 24 m the bed is dry, or holds a pool with `flume.init.dam_surface_elevation=0.05`. |
| `check_same.py` | Compares the plotfiles of a run with those of a reference run (`Tests/compare_plotfiles.py`, to the last bit) and `water_balance.txt` byte for byte. It reads no field of the plotfiles, so plotfiles with `evaporated_depth` can be compared. |
| `DryBoxesTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The town cases reuse `Tests/DryCells/inputs_town`, the channel case
`Tests/RatingCurve/inputs_channel_dry` (a discharge segment at x = 0 and a
`normal_depth` segment at x = 200 m, in boxes of 16), and the bridge case
`Tests/Bridges/inputs_basins` (a bridge on the line x = 8 m, water 0.5 m
deep beyond x = 12 m, a dry bed elsewhere).

## Data and acknowledgements

Every bed, building map and hydrograph is synthetic, written for the tests
of this repository. No external data are used or redistributed, and nothing
needs to be downloaded.

## How to run

From the build directory:

```bash
ctest -R dry_boxes --output-on-failure
```

By hand, from two empty directories `all` and `skip` next to each other:

```bash
cd all
mpiexec -n 3 <build>/flume <repo>/Tests/DryBoxes/inputs_draining_sheet \
    amrex.init_snan=1 flume.init.dam_surface_elevation=0.05 flume.skip_dry_cells=0
cd ../skip
mpiexec -n 3 <build>/flume <repo>/Tests/DryBoxes/inputs_draining_sheet \
    amrex.init_snan=1 flume.init.dam_surface_elevation=0.05
python3 <repo>/Tests/DryBoxes/check_same.py sheet ../all
```

The second run ends with the line
`FLUME: dry boxes left out of the stages: 104 of 480 (21.7 %)`.

## Expected Results

Double precision. In every pair the plotfiles and the log are the same byte
for byte. Boxes left out, summed over the stages, of boxes times stages:

| Case | Ranks, boxes | Order | Left out |
| --- | --- | --- | --- |
| Moving film | 3, 16 | 1 | 102 of 192 |
| Moving film | 3, 16 | 2 | 220 of 384 |
| Dry bed, discharges -0 | 3, 16 | 1 | 110 of 192 |
| Draining sheet, dry east end | 3, 16 | 1 | 58 of 272 |
| Draining sheet, pool at the east end | 3, 16 | 1 | 104 of 480 |
| Draining sheet, pool at the east end | 1, 16 | 1 | 104 of 480 |
| Town of `Tests/DryCells` | 5, 100 | 1 | 5916 of 16400 |
| Town of `Tests/DryCells` | 3, 100 | 2 | 12860 of 33000 |
| Dry channel of `Tests/RatingCurve`, 300 s | 3, 13 | 2 | 14983 of 117962 |
| Bridge into a dry basin, 20 s | 3, 8 | 2 | 42 of 2416 |

The draining sheet with a dry east end counts 17 of its 30 steps: from about
1.7 s every cell is dry and the step computes no fluxes at all. A restarted
run counts the stages from the restart on.

## CTest

| Test | Ranks | What it checks |
| --- | --- | --- |
| `dry_boxes_film_order1`, `_order2` | 3 | Same files as `*_all`; boxes left out pinned. `*_all`: 3.968 m3 stored at the end. |
| `dry_boxes_sheet` | 3 | As above, with `amrex.init_snan=1`. `*_all`: the columns of the water balance. |
| `dry_boxes_film_signed_zero` | 3 | As above, on the dry bed. `*_all`: 3.2 m3 stored at the end. |
| `dry_boxes_sheet_pool` | 3 | As above, with the pool. |
| `dry_boxes_sheet_pool_np1` | 1 | The same on 1 rank: the same number of boxes left out. |
| `dry_boxes_sheet_pool_restart` | 3 | The run with the pool to step 20 (2 s), when the boxes at the west end are left out, then a restart from `chk00020`: every plotfile and the log are those of `dry_boxes_sheet_pool` (`Tests/Restart/check_restart.py --prefix sheet`). |
| `dry_boxes_town_order1` | 5 | As above. `*_all`: 40 m3 in through `north`. |
| `dry_boxes_town_order2` | 3 | As above. |
| `dry_boxes_channel` | 3 | As above. `*_all`: the columns of the water balance. |
| `dry_boxes_bridge` | 3 | As above, with a bridge. `*_all`: 16 m3 stored at the end. |
