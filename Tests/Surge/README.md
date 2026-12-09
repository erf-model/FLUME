# Surge tests: wind and air pressure

## Purpose

Check the wind stress and the pressure gradient of `flume.surge.*`: the two
terms a storm adds to the momentum of the water, the same in every cell,
constant or from a table in time, or varying in space, from grids in time
(`flume.surge.wind_grids`, `flume.surge.pressure_grids`). Each term is checked against a closed
form: still water whose surface tilts under a pressure gradient (with
walls, a periodic direction, a stage segment and a shore), the steady
discharge where wind or pressure balance Manning friction, the discharge
that a table of wind and pressure adds without friction, and the wind setup
of a closed basin. With grids: still water under a low and under a plane
of pressure that rises and falls in time, each row of a channel holding the
friction balance of its own wind, and the discharge that frames of a wind
that varies in space add without friction. Further tests check that a dry bed stays dry and still,
that a restart gives the run without a break, and that every malformed
input or file stops the run with a message naming the key and the file. The
model is in `Docs/sphinx_doc/theory/Surge.rst` and the inputs in
`Docs/sphinx_doc/Inputs.rst`.

## Files

| File | What it is |
| --- | --- |
| `check_surge.py` | Reads the last plotfile of a run and compares it with a closed form computed from the inputs (`--wind`, `--gradient`, or `--table` with `--interpolation`): `--mode rest` (the tilted surface, no discharge; `--curvature` adds the bowl k r^2 of a low; `--segment` adds the water through a stage segment), `--mode uniform` (one discharge in every cell: the balance with friction, `--manning`, or the integral of the forcing), `--mode field` (the discharge of each cell from its own wind, from the linear fields of `--fields`) and `--mode setup` (the surface of a closed basin under wind). |
| `make_surge_grids.py` | Writes every file in `grids/` from formulas; running it again writes them byte for byte. |
| `inputs_rest` | 50 x 30 cells of 2 m in 8 boxes, a rough sloping bed that is partly dry, walls; a pressure gradient of (49.05, -19.62) Pa/m and the surface that it holds at rest. |
| `inputs_rest_grids` | `inputs_rest` without the pressure gradient and the initial slope: the tests give the pressure grids and the surface. |
| `inputs_channel` | 16 x 8 cells of 10 m, periodic in x and y, flat, 2 m of still water, Manning n = 0.03, to 20000 s. The tests add the wind or the pressure. |
| `inputs_setup` | 64 x 4 cells, 1600 m between walls, flat, 2 m of water, Manning n = 0.03, to 12000 s. The tests give the wind file. |
| `wind_ramp.txt` | A wind along x whose stress rises over 3612 s to that of 20 m/s. |
| `wind_turn.txt` | A wind that rises, turns and dies between 50 s and 400 s; no pressure gradient. |
| `storm.txt` | The same wind with a pressure gradient that changes sign. |
| `gusts.txt` | A minute of wind and pressure, for the restart tests. |
| `grids/` | Wind and pressure grids (ESRI ASCII) and their index files: a low (`pressure_bowl`), a plane (`pressure_plane`) and the plane raised and lowered in time (`pressure_drift`), winds linear in x or y (`wind_shear_x`, `wind_shear_y`, `wind_frames`) with their fields (`*_fields.txt`), the wind of `wind_turn.txt` as grids, a plane whose gradient swings in time (`pressure_swing`, with the same gradients as a table in `pressure_swing_table.txt`), a wind along x with a pressure rising in y (`wind_along_x`, `pressure_rise_y`), a pressure the same everywhere, the restart fields and the small grids of the abort tests. |
| `grids/bad/` | Thirteen malformed index files and grids, one per check of the grid reader. |
| `bad/` | Ten malformed tables, one per check of the reader; the folder itself is the path that is not a file. |
| `SurgeTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The restart tests take `Tests/Restart/inputs_first_order` and
`Tests/Restart/check_restart.py`; `check_surge.py` reads plotfiles with
`Tests/check_dam_break.py` and the log with `Tests/check_balance.py`.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The decks, tables and grids are
synthetic, written for these tests (the grids by `make_surge_grids.py`). The winds, pressure gradients and drag
coefficients are round numbers chosen so that the closed forms are short;
they are not measured or taken from a publication.

## How to run

From the build directory:

```bash
ctest -R surge --output-on-failure
```

By hand, from an empty directory:

```bash
mpiexec -n 2 <build>/flume <repo>/Tests/Surge/inputs_channel \
    "flume.surge.wind=12 -16" flume.surge.drag_coefficient=0.002
python3 <repo>/Tests/Surge/check_surge.py channel --mode uniform \
    --depth 2 --manning 0.03 --wind 12 -16 --drag 0.002 --rtol 1e-11
```

## Expected Results

| Case | Closed form | Largest difference |
| --- | --- | --- |
| Still water under a pressure gradient, 661 of 1500 cells wet | surface slope -G / (rho_w g): 0.5 m across the domain | depth 2.3e-16 m, discharge below 4e-15 m2/s, both orders |
| The same with a stage segment | no water through the segment | 2.9e-13 m3 of 848 m3 |
| Wind of 20 m/s against friction | \|q\| = sqrt(tau h^(7/3) / (g n^2)) = 0.748 m2/s | 1.4e-13 of it, both orders |
| Pressure falling by 1 Pa/m against friction | \|q\| = h^(5/3) sqrt(S) / n = 1.068 m2/s | 9.6e-5 at first order, 6.7e-14 at second |
| Wind from a table, no friction | q = integral of the stress | below 1e-15, held and linear |
| Wind and pressure from a table, held and linear | q = integral of both | 3e-6 at first order, 5e-14 at second |
| Wind setup, 1600 m, 20 m/s | h^2 = C + 2 tau x / g, a rise of 7.99 cm | 0.09 % of the rise at first order, 0.08 % at second |
| Still water under a low from a pressure grid, 108 cells wet | surface L - k r^2: 0.68 m across the domain | depth 8.4e-16 m, discharge below 2e-16 m2/s, both orders |
| The gradient above as a grid of offset 10 m cells; also drifting in time | the same plane at rest | depth 9.0e-16 m, discharge below 2.5e-15 m2/s |
| Wind grid across a periodic channel, 4.5 to 19.5 m/s, against friction | the balance of each row, up to 0.73 m2/s | 5.6e-12 of the largest, both orders |
| Three frames of a wind grid, no friction | q = integral of the stress of each row | below 1e-15, held and linear |
| A plane of pressure swinging in time, as grids and as a table | the plotfile of the table | 1.3e-14 of the largest discharge, held and linear |
| Both grids: wind along x, pressure tilting the surface in y | the balance of each row in its own depth, up to 0.54 m2/s | 4.8e-12 of the largest, both orders |
| Grids of the wind of `wind_turn.txt` | the closed form of the table | below 1e-15, held and linear |

In the setup case the stress rises over five periods of the longest wave
between the walls (722.5 s). A rise over 5.5 periods leaves a wave of 2 % of
the rise, which the friction damps slowly at second order.

In single precision the surge tests hold to 1e-3 (the balance) and 1e-5
(the integral); of the tests with these tolerances, a build without MPI
runs only the two on 1 rank.

The tests of the balances and of the tables that have a fixed tolerance
also allow `--rtol-eps` machine epsilons of the size of the discharge, set
from the rounding of each case. At the wind-friction balance a step adds a
stress of 3e-4 of the discharge and the friction takes it back, so the
rounding of a step grows by up to 1 / (2 x 3e-4) = 1.7e3; under the
pressure tables of `storm.txt` the head drops by 1e-5 to 4e-5 m over a cell
on a surface 2 m above the bed. Largest difference, in epsilons of the
discharge (arm64, Release, MPI):

| Tests | Single | Double | `--rtol-eps` |
| --- | --- | --- | --- |
| `surge_wind_friction_order1`, `_order2` | 438, 416 | 589, 796 | 2048 |
| `surge_pressure_friction_order2` | 384 | 203 | 2048 |
| `surge_wind_pressure_friction` | 19 | 5732 (1.3e-12, within `--rtol 1e-11`) | 256 |
| `surge_table_wind_step`, `_linear` | 3.3, 9.7 | 2.5, 1.2 | 64 |
| `surge_table_storm_step_order2`, `_linear_order2` | 66, 147 | 2.3, 145 | 1024 |
| `surge_table_storm_step_order1`, `_linear_order1` | 2789, 3702 | 3.0e-6, 1.5e-6 (within `--rtol 1e-5`) | 16384 |

In single precision `surge_grid_mixed` prints the pressure 100000 Pa as
99999.99997 Pa: the range is taken back from the head held in the
precision of the build.

Each check was shown to fail on a changed solver: the pressure head with the
other sign, a periodic side that does not continue the pressure plane, the
ghost cells of the pressure bed not filled, the pressure taken at the start
of the step in place of its mean, a pressure bed that is not rebuilt when
the gradient changes, a stage segment that sees the pressure bed, the
stress from the wind component in place of the wind speed, the stress times
the step in place of its integral, the stress on dry cells, the stress
after the friction, and each density left at its default. The grid tests
were shown to fail on: the mean head not divided by the step, the stress
from W in place of |W| W, the wind in x and in y swapped, the ghost cells
of the head not filled, the head with the other sign, the wind on dry
cells, the first entry of a step only, the head at the start of the step
in place of its mean, the pressure grid not given to the stages, nearest
sampling in place of bilinear (of the wind and of the pressure), and each
of the wind and pressure limits widened.

The `--rtol-eps` bounds were shown to fail in both precisions on: the wind
stress 0.1 % too large (the wind balances, `surge_wind_pressure_friction`,
the wind tables and the storm tables at second order), the pressure head
0.1 % too large (`surge_pressure_friction_order2`,
`surge_wind_pressure_friction` and the storm tables at second order), and
the stress or the head 1 % too large (the storm tables at first order). The
line of `surge_grid_mixed` was shown to fail on a range printed 0.01 % too
large.

## CTest

`ctest -R '^(abort_)?surge_'` runs 55 regression tests (`surge_rest_*`, `surge_dry`,
`surge_limits_*`, `surge_zero`, `surge_wind_friction_*`,
`surge_pressure_friction_*`, `surge_wind_pressure_friction`,
`surge_table_*`, `surge_setup_*`, `surge_restart_*`, and the 25 grid tests
`surge_grid_*`) and 69 abort tests (`abort_surge_*`, 22 of them on grids). The largest runs on 3 ranks. A build without MPI runs
the tests on 1 rank.
