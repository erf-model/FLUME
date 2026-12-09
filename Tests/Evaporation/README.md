# Evaporation tests

## Purpose

Check the evaporation of `flume.evaporation.rate` and
`flume.evaporation.file`: every wet cell loses the integral of a prescribed
rate, and never more than the water it holds. The depth each cell has lost
is checked against closed forms on flat domains where every cell is the
same: a pond that dries, moving water, rain that starts late or is lighter
than the evaporation, and a rate from a table. Further tests check that the
loss keeps its accuracy over many steps, that the water balance has one
column per loss and closes, that a restart gives the run without a break,
and that every malformed input or file stops the run with a message naming
the key and the file. The model is in
`Docs/sphinx_doc/theory/SourceTerms.rst` (Evaporation) and the inputs in
`Docs/sphinx_doc/Inputs.rst`.

## Files

| File | What it is |
| --- | --- |
| `check_evaporation.py` | Reads every plotfile of a run and checks the depth and `evaporated_depth` of each cell against the integral of the rate (`--rate`, or `--table` with `--linear`), capped by the water of the cell (`--initial-depth`, `--hyetograph`); `--velocity` checks that moving water keeps its velocity, `--expect-dry` that every cell ends dry, and `--expect-final-mm` pins the loss at the end. |
| `inputs_pond` | 8 x 8 cells of 10 m in 4 boxes, closed and flat; 2 mm of still water at 7.2 mm/h, to 1500 s. |
| `inputs_rain` | The same domain, dry; a hyetograph (given on the command line) and 3.6 mm/h of evaporation, to 1 h. |
| `inputs_table` | The same domain with 20 mm of still water; the rate from a table (given on the command line), to 5 h. |
| `hyetograph_late.txt` | Dry for 600 s, then 36 mm/h. |
| `hyetograph_light.txt` | 1.8 mm/h for 600 s, then 36 mm/h. |
| `rate_late.txt` | 7.2 mm/h at 600 s and 0 at 1200 s: a table whose first time is above 0. |
| `rate_day.txt` | Evaporation rates of 0, 1.8, 3.6, 3.6 and 0 mm/h at 0, 1, 2, 3 and 4 h. |
| `EvaporationTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The all-losses test takes `Tests/Interception/inputs_rain`; the restart
tests take `Tests/Restart/inputs_first_order` and
`Tests/Restart/check_restart.py`; the column tests take
`Tests/check_balance.py`; the abort tests use the files of `Tests/Rain/bad`.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The decks and tables are
synthetic, written for these tests. The rates are round numbers chosen so
that the closed forms are short; they are not measured or taken from a
publication.

## How to run

From the build directory:

```bash
ctest -R evaporation --output-on-failure
```

By hand, from an empty directory:

```bash
mpiexec -n 2 <build>/flume <repo>/Tests/Evaporation/inputs_pond
python3 <repo>/Tests/Evaporation/check_evaporation.py evp \
    --rate 7.2 --initial-depth 0.002 --expect-dry --expect-final-mm 2
```

```bash
mpiexec -n 2 <build>/flume <repo>/Tests/Evaporation/inputs_table \
    flume.evaporation.file=<repo>/Tests/Evaporation/rate_day.txt \
    flume.evaporation.interpolation=linear
python3 <repo>/Tests/Evaporation/check_evaporation.py evt \
    --table <repo>/Tests/Evaporation/rate_day.txt --linear \
    --initial-depth 0.02 --expect-final-mm 9
```

## Expected Results

| Test | Result |
| --- | --- |
| `evaporation_pond` | dry at 1000 s; 2 mm lost to the last bit (of 0.002 m as the run holds it: 0.0020000000949949026 in single precision), not the 3 mm asked for; largest difference 0.2 epsilons of 2 mm |
| `evaporation_pond_columns` | 12.8 m3 evaporated, 0 stored |
| `evaporation_pond_moving` | 3 mm lost of 20 mm, velocity (0.5, 0.25) m/s kept; 0.4 epsilons of 20 mm |
| `evaporation_late_rain` | 3 mm lost and 27 mm on the surface at 1 h (172.8 m3 stored, 19.2 m3 evaporated of 192 m3 of rain); 1.0 epsilon of 30 mm |
| `evaporation_light_rain` | 3.3 mm lost and 27 mm on the surface at 1 h; 1.3 epsilons of 30.3 mm |
| `evaporation_table_step`, `_linear` | 9 mm lost of 20 mm at 5 h (57.6 m3), by both paths; 0.4 epsilons of 20 mm |
| `evaporation_table_late_start` | the first rate acts from the start: 2.4 mm lost of 20 mm, and the note in the log |
| `evaporation_many_steps` | a pond of 0.5 m on 2 cm cells, 265608 steps to 600 s; 1.2 mm lost; 0.2 epsilons of 0.5 m (the test fails without the demand carried between steps) |
| `evaporation_all_losses` | 230.4 m3 of rain, 12.8 m3 intercepted, 199.276 m3 infiltrated, 5.115 m3 evaporated, 13.209 m3 stored; residual 8.3e-14 m3 |
| `evaporation_all_losses_evaporated` | the evaporated volume within 1.9e-4 of the 5.11393 m3 of short steps (bound 3e-4 of the largest stored volume, 0.0040 m3; a rate 0.1 % high fails it) |
| `evaporation_restart_np1`, `_np2_np1_boxes_8` | 9 plotfiles identical to those of the run without a break; the log byte for byte on the same rank count, to 7.2e-16 on another |

The numbers are what the runs give in double precision, not the bounds the
checks use (`EvaporationTests.cmake`, `Docs/sphinx_doc/Verification.rst`).

## CTest

`evaporation_pond`, `evaporation_pond_columns`, `evaporation_pond_moving`,
`evaporation_late_rain`, `evaporation_light_rain`, `evaporation_table_step`,
`evaporation_table_linear`, `evaporation_table_late_start`,
`evaporation_many_steps`, `evaporation_all_losses`,
`evaporation_all_losses_evaporated`, `evaporation_restart_reference`,
`evaporation_restart_np1`, `evaporation_restart_np2_np1_boxes_8`, and the
`abort_evaporation_*` tests. They run on 1 or 2 ranks.
