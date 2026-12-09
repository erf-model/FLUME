# Prescribed water level tests

## Purpose

Check the boundary segment of type `stage` (`flume.bc.<name>.type = stage`):
a water surface elevation on the datum of the bed, as one value
(`flume.bc.<name>.level`) or in time from a file (`flume.bc.<name>.file`),
held or linear between entries. The tests check that still water under the
level stays at rest; that a dry channel fills to the level and a full one
drains to it; that the states next to the side match the exact solution of
the Riemann problem (rarefaction, bore, critical point, dry bed, jump
against fast outflow) on each of the four sides; that a small tide in a
closed channel follows the linear closed form with its reflections; that the
water balance column `out_<name>` holds the volume of the closed form; that
a restart continues the run to the last bit; and that every malformed input
or file stops the run with a message naming the key. The model is in
`Docs/sphinx_doc/theory/Boundaries.rst` (Prescribed level), the inputs in
`Docs/sphinx_doc/Inputs.rst` (Boundaries) and the numbers in
`Docs/sphinx_doc/Verification.rst` (Prescribed level).

## Files

| File | What it is |
| --- | --- |
| `check_stage.py` | Reads the last plotfile, `water_balance.txt` and the gauge files of a run and compares them with a closed form: still water (`--mode rest`), a level surface at the level (`fill`), the Riemann problem at the side (`riemann`), the tide with its reflections (`tide`) or the first step (`step`). Its docstring gives each formula. |
| `inputs_rest` | 50 x 30 cells over 100 x 60 m in boxes of 16, a bed that rises by 1 cm per metre with 0.05 m of noise, a surface at 0.3 m, three stage segments at 0.3 m (`sea` on xlo, `south` on part of ylo, `hill` on xhi, where the bed is above the level), 200 steps. |
| `inputs_fill` | 50 x 8 cells over 100 x 16 m, a dry bed that rises by 0.5 cm per metre with 0.02 m of noise, Manning 0.1, segment `sea` at 0.3 m on xlo from 4 m to 12 m, to 3000 s. |
| `inputs_rise` | 50 x 2 cells of 1 m, periodic across, a smooth bed that rises by 2 cm per metre toward segment `out` on xhi, no friction, still water at 10.9 m, a level of 11.03 m (4 cm over the boundary cell, level with the continued bed of the second ghost layer), to 3000 s. The tests give the order. |
| `inputs_riemann` | 200 x 2 cells over 200 x 2 m, periodic across, flat bed, no friction, 1 m of still water, segment `sea` on xlo, second order, to 20 s. Each test sets the level. |
| `inputs_tide` | 240 x 2 cells over 600 x 10 m, periodic across, flat bed, no friction, 10 m of still water, segment `sea` on xlo, a wall at the far end, gauges `near`, `mid` and `wall`, second order, to 300 s. |
| `tide.txt` | The level 10 m + 1 mm sin(2 pi t / 60 s), each second to 600 s. Written by `make_tide.py`. |
| `make_tide.py` | Writes `tide.txt`. |
| `level_one.txt` | One entry: 1.5 m. |
| `level_two.txt` | 1.5 m from 0 s, -1 m from 100 s. Held between entries it is 1.5 m for the 20 s of the run; read linearly it falls from the start. |
| `level_late.txt` | -1 m from 0 s, 0.5 m from 10 s. |
| `level_rise.txt` | 1 m from 0 s, 1.5 m from 10 s. |
| `level_drop.txt` | 1 m from 0 s, -1 m from 0.05 s. |
| `level_large.txt` | A level of 2e5 m at 60 s, beyond the largest level: the run stops. |
| `inputs_step` | 10 x 20 cells of 1 m by 2 m, a dry bed at 0.2 m that rises by 1 cm per metre along the side, segment `sea` at 1 m on the upper half of xlo, one step. |
| `StageTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The abort tests reuse the malformed files of `Tests/Rain/bad`, which the same
reader takes, and the 8 x 8 m deck of the other abort tests.

## Data and acknowledgements

Every level and every file is synthetic, written for these tests. No
external data are used or redistributed, and nothing needs to be downloaded.

## How to run

From the build directory:

```bash
ctest -R stage --output-on-failure
```

By hand, from an empty directory (`flume.bc.<name>.file` takes an absolute
path, or a path relative to the directory the run starts in):

```bash
mpiexec -n 2 <build>/flume <repo>/Tests/Stage/inputs_riemann flume.bc.sea.level=1.5
python3 <repo>/Tests/Stage/check_stage.py riemann --segment sea --level 1.5 \
    --mode riemann --h0 1 --range 0 40 --rtol 0.001 --rtol-out 0.008
```

```bash
mpiexec -n 2 <build>/flume <repo>/Tests/Stage/inputs_tide \
    flume.bc.sea.file=<repo>/Tests/Stage/tide.txt
python3 <repo>/Tests/Stage/check_stage.py tide --segment sea --level 10 \
    --mode tide --amplitude 1e-3 --period 60 --depth 10 --gauges near mid wall \
    --rtol 0.012 --rtol-out 0.004 --late 0.01 --late-gauges mid wall
```

To write `tide.txt` again:

```bash
python3 <repo>/Tests/Stage/make_tide.py
```

## Expected Results

Double precision. Errors are relative to the largest depth or discharge of
the closed form unless a unit is given.

| Run | Order 1 | Order 2 |
| --- | --- | --- |
| At rest, 200 steps: depth change, largest discharge | 5.6e-17 m, 9.1e-16 m2/s | the same |
| Fill to 0.3 m (144.3734 m3): largest depth error | 8.5e-9 m | 7.0e-8 m |
| Drain to 0.3 m: largest depth error | 5.6e-7 m | 2.0e-5 m |
| Rarefaction (level 0.7 m): depth, discharge, volume | 1.3e-3, 5.1e-3, 5.4e-3 | 1.1e-4, 5.4e-4, 1.7e-3 |
| Bore (level 1.5 m): depth, discharge, volume | 5.6e-4, 2.8e-3, 1.0e-2 | 1.4e-4, 6.5e-4, 5.1e-3 |
| Overfall (level -1 m): depth, discharge, volume | 1.36e-2, 2.14e-2, 4.2e-3 | 2.4e-3, 4.2e-3, 2.6e-3 |
| Dry bed (level 0.5 m): depth, discharge | 2.3e-2, 2.7e-2 | 5.5e-3, 1.05e-2 |
| Fast outflow (6 m/s), level -1 m, 1.5 m or 2 m | uniform to round-off | the same |
| Jump (6 m/s against 2.5 m): depth, discharge, volume | 1.3e-3, 4.6e-3, 1.0e-2 | 8.6e-3, 2.1e-2, 5.8e-3 |
| Tide, 2.5 m cells: error over amplitude at near, mid, wall; volume | 1.0e-2, 8.5e-2, 1.1e-1; 1.8e-1 | 6.7e-3, 6.5e-3, 8.2e-3; 2.8e-3 |
| Tide, 5 m cells | not run | 1.4e-2, 1.6e-2, 2.0e-2; 1.1e-2 |

The restart tests give every plotfile of the tide run to the last bit, on
the same ranks and on another number.

Single precision (with MPI). The depths and the stored volumes stay within
the bounds of double precision. Two kinds of number take an allowance in
machine epsilons `eps`, set per test in `StageTests.cmake` at four times or
more of what the run needs (single less double):

- Column `out_sea` of the fill and drain runs adds up some 10500 steps,
  and with them the rounding each step leaves in the depths: it is off its
  closed form by 237 epsilons of the volume (fill, order 1), 12 (fill,
  order 2) and 58 (drain, order 1). `--rtol-out-eps` 1024, 64 and 256.
- The tide is 1e-4 of the depth: a cell's surface differs from the next by
  2.6e-5 m, some 27 roundings of the 10 m depth. The gauge near the side
  reads as in double precision (0.0069 A against 0.0067 A); farther in the
  rounding adds to the error. In units of rho = eps H / A = 1.19e-3:

  | Cells, order | Root mean square | Late | Volume | `--rtol-eps` | `--late-eps` | `--rtol-out-eps` |
  | --- | --- | --- | --- | --- | --- | --- |
  | 240, 2 | 22 rho | 5.6 rho | 36 rho | 96 | 24 | 144 |
  | 120, 2 | 2.9 rho | 1.5 rho | 8.5 rho | 16 | 8 | 40 |
  | 240, 1 | 40 rho | not tested | 70 rho | 160 | – | 288 |

  (late in units of rho P / (2 pi) = 0.0114 s: 0.28 s and 0.12 s allowed.) In single precision the
  tide tests then fail for a tide 1.5 times too high (all three) or 1.2
  times (second order), but not for a surface late by one step (0.084 s),
  which double precision catches. In double precision rho is 2.2e-12 and
  the allowances add 6.4e-10 or less. The values fit this deck only: run
  with A = 1e-2, single precision matches double precision (wall gauge
  0.0119 A against 0.0122 A); with A = 1e-4 it needs about twice as many
  rho. The column `out_sea` of the fill and drain runs equals the
  residual of the water balance there, and it grows with the steps.

Known limits, described in the theory page: a level that rises abruptly
lets in too much water while the bore forms (the bore volume above), and a
level of about 2.9 times the depth inside or more gives inflow at the
critical speed of the level.

## CTest

| Tests | What they check |
| --- | --- |
| `stage_rest_order{1,2}` | Lake at rest under three segments, 3 ranks. |
| `stage_fill_order{1,2}`, `stage_drain_order{1,2}` | Fill and drain to the level; stored volume and `out_sea`. |
| `stage_rising_bed_order{1,2}` | A bed that rises toward the side comes to rest at the level: every depth within 3e-13 m, stored volume 53 m3 (bound 1e-9 of the largest depth). |
| `stage_rarefaction_*`, `stage_bore_*`, `stage_overfall_*`, `stage_below_critical_order2`, `stage_dry_bed_*` | The Riemann problem at the side, both orders, four sides. |
| `stage_fast_outflow_{low,high,below_conjugate}_order{1,2}`, `stage_jump_order{1,2}` | Water that leaves faster than the waves, with and without a jump. |
| `stage_bore_along_side` | The water that enters has no momentum along the side. |
| `stage_dry_bed_late` | A level that rises above a dry bed at 10 s sets the step from the start. |
| `stage_bore_file`, `_file_step`, `_file_linear_differs`, `stage_file_negative_level` | Level files: one entry, held and linear, levels below 0. |
| `stage_step_dry_bed`, `stage_step_level_drop` | The first step, 0.0831322 s and 0.1064251 s, where the state outside the segment bounds it. |
| `stage_level_time_order1` | At first order a step takes the level at its start. |
| `stage_tide_order2`, `_order2_coarse`, `_order1` | The tide against the closed form, and the time by which the surface is late. |
| `stage_restart_reference`, `stage_restart_np2`, `_np2_np1` | Restart to the last bit. |
| `abort_stage_*` | Each input check (among them a level beyond 1e5 m in size, and one cell across the side at second order), five checks of the file reader on files of `Tests/Rain/bad`, and a restart with the segment on other faces. |
| `stage_one_cell_order1` | One cell across the side at first order: the water balance closes. |
