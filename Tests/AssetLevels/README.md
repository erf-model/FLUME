# Asset level tests

## Purpose

Check `flume.gauges.<name>.critical_elevation` and `asset_levels.txt`: for
each gauge with a level, the first and last time the water at its cell was
above that level, the total time above, the number of times it went above
and the largest surface. The basin test has a closed form: a flat, closed
basin with still water, raised by two bursts of rain and lowered by
constant evaporation. The water stays level, and its surface is a straight
line in time between the entries of the hyetograph. So every crossing time
is known exactly, and the solver's crossings, placed inside the step by
linear interpolation, must match it to round-off. Further tests check that
a film thinner than `flume.dry_depth` is never above a level, that a
restart writes the same file as the run without a break, and that every
bad input stops the run with a message naming the key. The method is in
`Docs/sphinx_doc/Running.rst` (Critical levels at gauges) and the input in
`Docs/sphinx_doc/Inputs.rst`.

## Files

| File | What it is |
| --- | --- |
| `inputs_basin` | 8 x 8 cells of 10 m in 4 boxes, closed and flat at 0; still water 0.1 m deep; rain from a hyetograph (given on the command line) and 14.4 mm/h of evaporation, to 12000 s, with `flume.max_dt = 20`. Gauges `mid` (level 0.11 m), `bed` (level 0, the bed) and `high` (level 0.2 m). |
| `hyetograph_two_bursts.txt` | 36 mm/h from 0 to 3600 s and from 9000 to 10800 s, else 0. |
| `inputs_film` | 8 x 8 cells of 1 m, a still film 0.5 mm deep with `flume.dry_depth = 0.001`; gauge `f` with level 0.2 mm (below the film's surface) and `g` with level 0 (the bed). |
| `inputs_no_level` | A small run with a gauge and no level, whose checkpoint holds no asset levels; with a level on the command line, one whose checkpoint holds them (for the abort tests). |
| `check_asset_levels.py` | Computes the surface S(t) = H0 + R(t) - E t from the inputs alone and, for each level, its crossing times, time above and count; checks `asset_levels.txt` against them, and the largest surface against the gauge file. `--never` checks only that the named gauges were never above. |
| `AssetLevelsTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The restart tests use `Tests/Restart/check_restart.py`, which compares
`asset_levels.txt` byte for byte with that of the run without a break.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The decks and the
hyetograph are synthetic, written for these tests. The rates are round
numbers chosen so that the closed form is short; they are not measured or
taken from a publication.

## How to run

From the build directory:

```bash
ctest -R asset --output-on-failure
```

By hand, from an empty directory:

```bash
mpiexec -n 3 <build>/flume <repo>/Tests/AssetLevels/inputs_basin \
    flume.rain.file=<repo>/Tests/AssetLevels/hyetograph_two_bursts.txt
python3 <repo>/Tests/AssetLevels/check_asset_levels.py --h0 0.1 \
    --rain <repo>/Tests/AssetLevels/hyetograph_two_bursts.txt \
    --evaporation 14.4 --stop 12000 \
    --level mid=0.11 --level bed=0 --level high=0.2
```

## Expected Results

The surface rises at 21.6 mm/h during the bursts and falls at 14.4 mm/h
between them: 0.1216 m at 3600 s, 0.1 m at 9000 s, 0.1108 m at 10800 s.

| Gauge | Level, m | First above, s | Last above, s | Time above, s | Times |
| --- | --- | --- | --- | --- | --- |
| `mid` | 0.11 | 1666.667 | 11000 | 5166.667 | 2 |
| `bed` | 0 | 0 | 12000 (still above) | 12000 | 1 |
| `high` | 0.2 | never | never | 0 | 0 |

| Test | Result |
| --- | --- |
| `asset_levels_basin` | 5012 steps on 3 ranks; largest gap between the logged surface and S 4.2e-17 m; every time within tol_t = 1.0e-9 s of the closed form (the gap over the slowest rate, plus 1e-9 s); highest surface 0.1215963 m at 3600.92 s (the peak, 0.1216 m, is between two step ends) |
| `asset_levels_basin_np1_one_box` | the same on 1 rank in one box |
| `asset_levels_dry_film` | neither gauge ever above |
| `asset_levels_restart_above` | from step 1000 (`mid` above its level), 3 ranks in 4 boxes to 2 ranks in one box: `asset_levels.txt`, the gauge files and the plotfiles those of the run without a break; the log within 1e-14 |
| `asset_levels_restart_below` | from step 4000 (`mid` below its level) on the same 3 ranks: all byte for byte |

Each test fails against a one-line change of `Source/FLUME_AssetLevels.cpp`:
a crossing put at the end of its step (off by up to 2.5 s), the count or
the last time not advanced, `>=` in place of `>`, a dry cell counted by
its surface, or the time above not read back from the checkpoint.

## CTest

`asset_levels_basin`, `asset_levels_basin_np1_one_box`,
`asset_levels_dry_film`, `asset_levels_restart_above`,
`asset_levels_restart_below`, `asset_levels_no_level_checkpoint`,
`asset_levels_level_checkpoint`, and the
`abort_asset_level_*` tests. They run on 1 to 3 ranks.
