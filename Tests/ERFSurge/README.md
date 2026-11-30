# Storm surge driven by ERF's wind

## Purpose

Check `flume.surge.erf_wind`, `flume.surge.roughness_length` and
`flume.surge.wind_replay_file`. Inside ERF, with `flume.surge.erf_wind = 1`,
FLUME takes the wind of the storm surge from ERF: after each ERF step, the
velocity at the centre of the lowest cell of each column, brought to 10 m by
the neutral log law,

    W = ln(10 / z0) / ln(z1 / z0) u1,

with z0 the roughness length and z1 the height of the centre above the
ground of the column. Every flood cell under the column takes that wind,
held over the ERF step. With `flume.surge.wind_replay_file` FLUME also
writes the wind it takes as wind grids, which a stand-alone run reads back
with `flume.surge.wind_grids` and `flume.surge.interpolation = step`.

The checks:

- over a uniform wind, the factor of the log law and the steady discharge
  of the channel are those of the closed form (the coupling as a whole);
- the index and its grids are complete, closed by grids of zero, and hold a
  wind that varies in space and in time;
- the stand-alone replay gives the coupled flood to the bit;
- a restart of the coupled run from ERF's checkpoint writes the same index
  and grids, to the byte, and gives the flood of the first run, to the bit;
- a restart without the index, with an index cut short, or from a
  checkpoint without the state of the index, stops;
- each key out of its range, or with a key it cannot go with, stops with a
  message that names it.

The theory is in `Docs/sphinx_doc/theory/Surge.rst` (Wind from ERF). The
closed-form check is set for double precision: a single-precision build
gives the discharge to 2.6e-5 of it and fails the tolerance of 1e-6, as the
stand-alone surge tests fail theirs. The replay check passes to the bit in
both precisions. The roughness length must be at most a
tenth of the height of the centre of the lowest cell above the ground: the
factor of the log law grows without bound as the two come together.

## Files

| File | What it is |
| --- | --- |
| `inputs_wind` | ERF: a uniform atmosphere moving at (6, -8) m/s (ERF's `bubble` problem with no bubble), 160 x 80 x 80 m in 4 x 2 x 8 cells of 40 x 40 x 10 m, periodic in x and y, with slip walls at the bottom and the top and no diffusion. The ground is at 3 m (`geometry.prob_lo`), so the centre of the lowest cell is 5 m above it. ERF's step is 2 s, 20000 steps to 40000 s. The flood grid refines level 0 by 4: 16 x 8 cells of 10 m. |
| `flume_channel` | FLUME: the periodic channel of `Tests/Surge/inputs_channel`, water 2 m deep on a flat bed, Manning 0.03, `flume.surge.erf_wind = 1`, roughness length 0.0002 m, drag coefficient 0.002. |
| `check_erf_surge.py` | `closed`: computes the factor of the log law and calls `Tests/Surge/check_surge.py channel --mode uniform` with the wind at 10 m. `replay`: checks the index and the grids, runs the replay in `replay/`, the three restarts that must stop in `abort_index/`, `abort_stale/` and `abort_entries/`, and the restart. |
| `ERFSurgeTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt` with `FLUME_WITH_ERF=ON`. |

The replay test uses `Tests/ERFRain/inputs_kessler`, `sounding_moist` and
`flume_basin` (see `Tests/ERFRain/README.md`) without rain, with
`amr.max_grid_size = 8 8 32` (4 boxes for 4 ranks), `erf.fixed_dt = 0.25`
and `flume.max_dt = 0.25`. The outflow of ERF's cold bubble gives a wind
16 m above the ground that varies in space and in time. The replay is
`Tests/ERFReplay/inputs_replay` (4 ranks, 16 boxes).

## Data and acknowledgements

No external data are used or redistributed, and nothing needs to be
downloaded. The atmospheres are ERF's `bubble` problem and that of ERF's
`Tests/FloodEngineExample` (through `Tests/ERFRain`), and the moving-terrain
abort test runs ERF's `Exec/RegTests/MovingTerrain` deck, all from the ERF
repository (`Submodules/ERF`, BSD-3-Clause-LBNL licence), with thanks to the
ERF developers.

## How to run

From the build directory of a `-DFLUME_WITH_ERF=ON -DFLUME_MPI=ON` build:

```bash
ctest -R "erf_flume_surge|surge_erf_wind" --output-on-failure
```

By hand, from an empty directory:

```bash
mpiexec -n 2 <build>/ERF/Exec/erf_exec <repo>/Tests/ERFSurge/inputs_wind \
    FILE=<repo>/Tests/ERFSurge/flume_channel erf.check_int=-1
python3 <repo>/Tests/ERFSurge/check_erf_surge.py closed --z1 5 --z0 0.0002 \
    --wind 6 -8 --depth 2 --manning 0.03 --drag 0.002 --rtol 1e-6
```

## Expected Results

| Check | Result |
| --- | --- |
| Log law | ERF prints `5 to 5 m above the ground ... times 1.068447954 to 1.068447954` (1.068447948 in single precision); ln(10 / 0.0002) / ln(5 / 0.0002) = 1.0684479540581269. |
| Closed form | At 40000 s the discharge is (0.23973617700658956, -0.319648236008783) m2/s against (0.23973617261776103, -0.3196482301570147) m2/s: 7.3e-9 m2/s apart (1.8e-8 of it), tolerance 1e-6 of it. The depth is 2 m in every cell. |
| Index | 121 lines: 120 pairs of grids from 0 s to 29.75 s and the closing pair of zero at 30 s. The wind varies by up to 0.39 m/s over the cells and 0.065 m/s in time. |
| Replay | flood00060 and flood00120 of the replay are the coupled flood to the bit (largest discharge 0.0086 m2/s). |
| Restart | From `chk00060`: the index and the 241 grids are those of the first run, to the byte, and `flood00120` is that of the replay (the first run's), to the bit. |
| Aborts | Without the index: `flume.surge.wind_replay_file: wind/replay.txt: cannot be opened`. With the index cut back and closed earlier: `... does not hold what the run wrote up to the checkpoint`. From a checkpoint without the `wind_replay` entries: `flume.restart: ...: it was written without flume.surge.wind_replay_file`. |

The tolerance of the closed form: nothing changes ERF's wind but
round-off, which drifts by 3e-8 of the wind over the 20000 steps; the
discharge drifts with it. The replay is exact: each wind is written with 17
digits, which read back to the same double, and the stress of a held grid
over a flood step has the same weight as the stress of the ERF step.

Each check fails against these one-line changes:

| Change | Check that fails |
| --- | --- |
| No log factor (the wind of the lowest cell is used at 10 m) | Closed form |
| z1 is the height of the centre, not its height above the ground | Closed form |
| The replay writes the wind in x for both grids | Replay (depths differ by 2.3e-5 m at flood00060) |
| A flood step gains the stress of the whole ERF step, not of the overlap | Closed form |
| u is taken from the faces in y | Closed form |
| The slab of the ground is made with `BoxArray::set` on ERF's grids | Both (ERF's grids change under it) |
| The roughness length need only be below z1 (not a tenth of it) | `abort_erf_flume_surge_roughness_above_tenth` |
| The limit of 200 m/s on the wind at 10 m is not checked | `abort_erf_flume_surge_wind_above_limit` |
| The wind and rain replay files may be the same | `abort_erf_flume_surge_replay_same_as_rain` |
| After a restart, the first ERF step takes half its wind, after the index has its whole wind | Restart (depth 1.1e-6 m off at flood00120; the index and grids still match) |

## CTest

`erf_flume_surge_wind` (2 ranks) and `erf_flume_surge_wind_replay`
(4 ranks). The aborts, on 1 rank: `abort_erf_flume_surge_roughness_missing`,
`_roughness_zero`, `_roughness_ten`, `_roughness_above_tenth`,
`_wind_above_limit`, `_drag_missing`, `_with_interpolation`,
`_replay_empty`, `_erf_wind_two`, `_with_wind`, `_with_file`,
`_with_wind_grids`, `_roughness_without_erf_wind`,
`_replay_without_erf_wind`, `_replay_directory`, `_replay_hash`,
`_replay_same_as_rain` and `_moving_terrain` (each
`abort_erf_flume_surge_*`), and `abort_surge_erf_wind_standalone`. See
`Docs/sphinx_doc/TestCatalog.rst`.
