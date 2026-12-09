# Burn severity tests

## Purpose

Check burn severity as a land-surface input (`flume.burn.severity_file`,
`flume.burn.table`): each cell takes a class 0 (unburned) to 3 (high) from a
grid, and the table's factors for that class multiply its Green-Ampt
conductivity, Manning coefficient and canopy capacity. The tests check each
factor on its own process against a closed form, the class of every cell,
that every factor 1 or every cell of class 0 gives the run without the keys
to the bit, that a restart gives the run without a break, and that every
malformed input, grid, table or restart stops the run with a message naming
the key and the file. Recovery (`flume.burn.recovery`,
`flume.burn.recovery_table`, `flume.burn.time_since_fire`) relaxes each
factor toward 1 with the time since the fire; the tests check the recovered
factors against the closed form on the canopy and on Green-Ampt, that a
time of 0 gives the burned run to the bit and a time past recovery the
unburned run to the bit, both laws, restarts, and every malformed recovery
input. The model is in
`Docs/sphinx_doc/theory/SourceTerms.rst` (Burn severity), the inputs in
`Docs/sphinx_doc/Inputs.rst` and the table format in
`Docs/sphinx_doc/InputFiles.rst`.

## Files

| File | What it is |
| --- | --- |
| `check_burn.py` | Reads every plotfile of a run and, with the grid (`--map`) and the table (`--table`) read on its own: `--classes` checks `burn_severity` of every cell; `--green-ampt` the infiltrated depth and depth of every cell against the Green-Ampt closed form with the scaled conductivity (one class everywhere, so no water moves); `--canopy` the store of every cell against min(P, f C). With `--recovery LAW T TIMES` each factor is first recovered by the law of `FLUME_Burn.H`, computed here on its own. |
| `make_burn_grids.py` | Writes the `.asc` files below; running it again writes them byte for byte. |
| `inputs_green_ampt` | 8 x 8 cells of 10 m in 4 boxes, closed, flat and dry; 36 mm/h for 2 h on sandy loam (as `Tests/Infiltration/inputs_rain_green_ampt`), n = 0.03, a canopy of capacity 0. |
| `inputs_canopy` | 8 x 8 cells of 10 m in 9 boxes, closed, flat and dry; 36 mm/h for 30 min on a canopy of 2 mm, Green-Ampt with K = 0, n = 0.03. |
| `table` | Factors of every test but two: conductivity 0.8, 0.5, 0.25; Manning 0.9, 0.75, 0.6; canopy 0.7, 0.4, 0.1 for classes 1 to 3. |
| `table_ones` | Every factor 1. |
| `recovery` | Recovery times, days, of every recovery test: conductivity 200, 300, 350; Manning 400, 500, 550; canopy 600, 700, 800 for classes 1 to 3. |
| `recovery_other` | `recovery` with the conductivity time of class 3 at 351 days (restart test). |
| `table_friction` | Manning factors of `table`, the others 1 (the friction channel has no soil or canopy). |
| `severity_mixed.asc` | 21 x 21 cells of 4 m from (-2, -2) m: class (x div 20 + y div 20) mod 4, 16 cells of each class on the 10 m grid. |
| `severity_class0.asc` to `severity_class3.asc` | 8 x 8 cells of 10 m, one class everywhere. |
| `severity_rows.asc` | 8 x 4 cells of 1 m: class 0 to 3 from the southern row. |
| `severity_channel.asc` | 200 x 2 cells of 1 m, class 2 everywhere (the channel of `Tests/RatingCurve/inputs_channel`). |
| `bad/severity_*.asc` | One cell of class 4, 0.5, -1, or `NODATA`. |
| `bad/table_*` | Tables that break one rule each (class 0, class 4, class 1.5, a class twice or missing, a factor 0, 1.5 or -0.1, a short line, a word, no entry; `table_tiny`, a factor of 1e-40, stops only a single-precision build). |
| `bad/recovery_*` | Recovery tables that break one rule each (class 0, class 4, a class twice or missing, a time 0 or -800, a short line, a word, no entry). |
| `bad/inputs_grid_empty`, `bad/inputs_table_empty`, `bad/inputs_recovery_table_empty` | An empty file name for each file key (a command line cannot give one). |
| `BurnTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The normal-depth test takes `Tests/RatingCurve/inputs_channel`,
`inflow_2.txt` and `check_rating.py`; the friction tests take `Tests/Friction/inputs`, `Tests/Raster/inputs_manning`,
`Tests/Raster/manning_uniform.asc` and `Tests/check_friction.py`; the
restart tests take `Tests/Restart/check_restart.py`; the comparisons take
`Tests/compare_plotfiles.py`; the column test takes `Tests/check_balance.py`.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The grids, tables and
decks are synthetic, written for these tests. The factors and recovery
times are chosen to differ from each other, so that a value taken from the
wrong class or column changes the answer; they are not taken from a
publication and are not values for use. The sandy loam parameters are those of
`Tests/Infiltration/inputs_rain_green_ampt`, where their source is named.

## How to run

From the build directory:

```bash
ctest -R burn --output-on-failure
```

By hand, from an empty directory:

```bash
mpiexec -n 4 <build>/flume <repo>/Tests/Burn/inputs_canopy \
    flume.burn.severity_file=<repo>/Tests/Burn/severity_mixed.asc \
    flume.burn.table=<repo>/Tests/Burn/table
python3 <repo>/Tests/Burn/check_burn.py bcn \
    --map <repo>/Tests/Burn/severity_mixed.asc --table <repo>/Tests/Burn/table \
    --classes --canopy 2 --rain 36 --expect-counts 16 16 16 16
```

## Expected Results

| Test | Result |
| --- | --- |
| `burn_canopy_mixed` | 16 cells of each class; stores of 2, 1.4, 0.8 and 0.2 mm, each exact; `burn_severity` equal to the class of every cell |
| `burn_canopy_mixed_columns` | 115.2 m3 of rain, 7.04 m3 intercepted, 0 infiltrated |
| `burn_green_ampt_class1`, `_class2`, `_class3` | K' = 8.7376, 5.461, 2.7305 mm/h, ponding at 1057.5, 590.0 and 270.8 s (1437 s unburned); every cell within 4.5e-17 m of the closed form |
| `burn_class0_same_as_unburned`, `burn_ones_same_as_unburned` | every field but `burn_severity` identical to the run without the keys |
| `burn_friction_rows`, `burn_friction_rows_map` | n' = 0.03, 0.027, 0.0225, 0.018 by row; largest relative error of the discharge 1.65e-4 at 100 s, as with a Manning map |
| `burn_normal_depth` | n' = 0.0225 everywhere: uniform flow at 0.815285 m up to the `normal_depth` outflow, whose law takes n' |
| `burn_restart_np4_np3`, `_np2_np1_boxes_8` | every plotfile identical to those of the run without a break |
| `burn_recovery_canopy_linear`, `_exponential` | 300 days after the fire: stores of 2, 1.7, 1.314286, 0.875 mm (linear) and 2, 1.636082, 1.218273, 0.762879 mm (exponential) by class; largest difference 0 and 1.1e-19 m |
| `burn_recovery_green_ampt_linear`, `_exponential` | class 2, K' = 8.1915 mm/h at 150 days (linear, factor 0.75) and 8.913010 mm/h at 300 days (exponential, factor 0.816060); ponding at 971.9 and 1085.7 s; every cell within 4.9e-17 m of the closed form |
| `burn_recovery_linear_time0_same_as_burned`, `burn_recovery_exponential_time0_same_as_burned` | every field identical to `burn_canopy_mixed` |
| `burn_recovery_*_recovered_same_as_unburned`, `burn_recovery_*_recovered_canopy_same_as_unburned` | linear at 800 days and exponential at 32000 days: every field but `burn_severity` identical to the run without `flume.burn.*` (at 799 days the canopy run differs) |
| `burn_recovery_normal_depth` | class 2, linear at 250 days: n' = 0.02625 (factor 0.875); uniform flow at 0.894288 m up to the outflow |
| `burn_recovery_restart_np4_np3` | every plotfile identical to those of the run without a break (205 steps) |

The numbers are what the runs give in double precision, not the bounds the
checks use (`BurnTests.cmake`).

## CTest

`burn_canopy_mixed`, `burn_canopy_mixed_columns`, `burn_green_ampt_class1`,
`burn_green_ampt_class2`, `burn_green_ampt_class3`,
`burn_green_ampt_unburned`, `burn_class0_same_as_unburned`,
`burn_ones_same_as_unburned`, `burn_friction_rows`,
`burn_friction_rows_map`, `burn_normal_depth`, `burn_restart_reference`, `burn_restart_np4_np3`,
`burn_restart_np2_np1_boxes_8`, `burn_canopy_unburned`,
`burn_recovery_canopy_linear`, `burn_recovery_canopy_exponential`,
`burn_recovery_green_ampt_linear`, `burn_recovery_green_ampt_exponential`,
`burn_recovery_linear_time0_same_as_burned`,
`burn_recovery_exponential_time0_same_as_burned`,
`burn_recovery_linear_recovered_same_as_unburned`,
`burn_recovery_exponential_recovered_same_as_unburned`,
`burn_recovery_linear_recovered_canopy_same_as_unburned`,
`burn_recovery_exponential_recovered_canopy_same_as_unburned`,
`burn_recovery_normal_depth`, `burn_recovery_restart_reference`,
`burn_recovery_restart_np4_np3`, the
`abort_burn_restart_*` tests and the `abort_burn_*` tests. They run on 1 to
4 ranks; without MPI only the 1-rank tests are registered.
