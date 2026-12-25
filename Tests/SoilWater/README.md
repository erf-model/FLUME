# Soil water tests

## Purpose

Check the soil water below each cell (`flume.soil_water.type = column`):
a soil layer that Green-Ampt fills up to its capacity, which then makes
runoff (saturation excess); its percolation to a lower store; and the
outflow of that store, part lost to deep groundwater and the rest returned
to the surface. The layer that fills and the two stores that drain, the lower
one also with water at the start (`flume.soil_water.lower_initial`), are
checked against their closed forms. A run with flow, a conductivity map and
buildings is checked for the water balance and, in every cell, for the
water infiltrated against what the stores gained and lost. Further tests
check that a layer that never fills changes nothing, to the bit; that
restarts give the run without a restart; and that every malformed input
stops the run with a message naming the key. The model is in
`Docs/sphinx_doc/theory/SourceTerms.rst` (Soil water) and the inputs in
`Docs/sphinx_doc/Inputs.rst`.

## Files

| File | What it is |
| --- | --- |
| `check_soil_water.py` | Reads every plotfile of a run and checks it: the layer that fills under constant rain (`--fill R C S0`), the exact solution of the two stores with no rain (`--drain C S0 P K D`), and in every cell `infiltrated_depth = soil_storage + lower_storage + soil_returned_depth + deep_loss_depth - S0` (`--ledger S0`; with `--buildings`, building cells hold 0 in every soil field; with `--evaporates`, `soil_evaporated_depth` is part of the sum, for `Tests/SoilEvaporation`), and the exact solution per cell with the parameters from files (`--drain-files`). `--lower G0` (`--lower-file` with `--drain-files`) gives the water of the lower store at the start. The numbers of `--fill`, `--drain` and `--drain-files` are computed from the keys, not from the solver; `--ledger` compares the solver's own fields with each other. |
| `inputs_fill` | 8 x 8 cells of 10 m, closed, flat and dry; 36 mm/h for 2 h on a soil that takes water faster than it falls (K = 100 mm/h) and holds 30 mm, 6 mm at the start, with no percolation. |
| `inputs_drain` | The same domain, no rain, an impervious surface (K = 0); a layer of 100 mm holding 50 mm, percolating at 36 mm/h, a lower store of 0.5 h and a deep fraction of 0.25, to 4 h. |
| `inputs_drain_files`, `zone_*.asc` | The drain deck with the parameters left to the command line, and one grid per parameter with two halves of 4 x 8 cells: capacity 100 and 40 mm, initial 50 and 40 mm, lower store at the start 10 and 30 mm, percolation 36 and 80 mm/h, return time 0.5 and 2 h, deep fraction 0.25 and 0. |
| `SoilWaterTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The other tests take the decks of `Tests/Infiltration` (`inputs_rain_green_ampt`,
`inputs_balance`), the conductivity map `Tests/Infiltration/conductivity_columns.asc`,
the buildings of `Tests/Raster/streets_heights.asc`, the hyetograph
`Tests/Rain/hyetograph_steps.txt`, and `Tests/Raster/bad/negative.asc` for
the abort tests.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The decks are synthetic,
written for these tests. The structure of the two stores follows the soil
and groundwater layers that D. D. Woolridge (2019), *An assessment of
streamflow production mechanisms for dam safety applications in the
Colorado Front Range*, M.S. thesis, Colorado State University, used in the
soil moisture accounting of HEC-HMS. The percolation P S / C has the form
of equation 32 of section 8.11 of the *HEC-HMS Technical Reference Manual*
(Hydrologic Engineering Center, U.S. Army Corps of Engineers, 2023); the
steps in time and the closed forms are FLUME's.

## How to run

From the build directory:

```bash
ctest -R soil_water --output-on-failure
```

By hand, from an empty directory:

```bash
mpiexec -n 3 <build>/flume <repo>/Tests/SoilWater/inputs_drain
python3 <repo>/Tests/SoilWater/check_soil_water.py swd --drain 100 50 36 0.5 0.25
```

```bash
mpiexec -n 3 <build>/flume <repo>/Tests/Infiltration/inputs_balance \
    flume.rain.file=<repo>/Tests/Rain/hyetograph_steps.txt \
    flume.infiltration.green_ampt.conductivity_file=<repo>/Tests/Infiltration/conductivity_columns.asc \
    flume.buildings.file=<repo>/Tests/Raster/streets_heights.asc flume.plot_file=swb \
    flume.soil_water.type=column flume.soil_water.capacity=8 flume.soil_water.initial=2 \
    flume.soil_water.percolation=20 flume.soil_water.return_time=0.05 \
    flume.soil_water.deep_fraction=0.2
python3 <repo>/Tests/SoilWater/check_soil_water.py swb --ledger 2 --capacity 8 \
    --buildings <repo>/Tests/Raster/streets_heights.asc
```

## Expected Results

| Test | Result |
| --- | --- |
| `soil_water_fill` | 153.6 m3 (24 mm) infiltrated, all of it before 2400 s; balance residual 3.1e-13 m3; worst error 7.3e-4 of the tolerance |
| `soil_water_no_soil` | capacity 0 with percolation 36 mm/h: nothing infiltrates, the depth is all the rain |
| `soil_water_drain` | 170.67 m3 returned to the surface; balance residual 0; worst error 5.7e-3 of the tolerance |
| `soil_water_drain_equal_rates`, `_close_rates` | P / C = 1 / k, and 1 / k larger by 4e-8 of itself: the exact solution to round-off |
| `soil_water_drain_files` | each cell follows the exact solution of the values its files give it; 190.25 m3 returned to the surface |
| `soil_water_drain_lower`, `_lateral` | 20 mm in the lower store at the start: 266.64 m3 returned to the surface; balance residual 0; worst error 0.021 of the tolerance; with `lateral` on the flat bed the same solution |
| `soil_water_drain_lower_alone` | 20 mm in the lower store below cells with no soil layer: 95.97 m3 returned, the exact solution to 2.5e-3 of the tolerance |
| `soil_water_drain_lower_file` | 10 and 30 mm from a file: each cell follows the exact solution of its own values; 297.25 m3 returned |
| `soil_water_drain_small_steps` | steps of 0.5 s on stores of 139 h and longer: each cell's ledger closes (worst error 0.06 of the tolerance in single precision) |
| `soil_water_never_full` | every value of every cell, and every step, of `infiltration_green_ampt_rain` |
| `soil_water_balance` | 11.94 m3 infiltrated and 5.69 m3 returned of 28.8 m3 of rain; balance residual 8.0e-15 m3; every cell's ledger within 3.6e-3 of the tolerance; building cells hold nothing |
| `soil_water_balance_lower` | with 3 mm in the lower store at the start, 12.27 m3 infiltrated and 9.18 m3 returned; balance residual 3.6e-15 m3; ledgers within 5.1e-3 of the tolerance; building cells hold nothing |
| `soil_water_balance_boxes` | the run of `soil_water_balance` in boxes of 8 and tiles of 4 on 2 ranks, with `lower_initial = 0` given: every value of every cell identical |
| `soil_water_restart_np3_np3`, `_np2_np4` | restart from step 3000: the plotfiles to the bit; the balance to the bit on the same ranks and to 1e-13 on others |
| `soil_water_restart_lower` | restart with another `lower_initial`: the store comes from the checkpoint, and the plotfiles and the balance are those without a restart, to the bit |
| `soil_water_checkpoint_without` | 20 steps with no soil water, for the checkpoint of `abort_soil_water_restart_added` |
| `abort_soil_water_*` | each malformed input or mismatched restart stops the run with the message that names its key or the sources |

The numbers are what the runs give in double precision, not the bounds the
checks use (`SoilWaterTests.cmake`).

## CTest

`soil_water_fill`, `soil_water_no_soil`, `soil_water_drain`,
`soil_water_drain_equal_rates`, `soil_water_drain_close_rates`,
`soil_water_drain_files`, `soil_water_drain_lower`,
`soil_water_drain_lower_lateral`, `soil_water_drain_lower_alone`,
`soil_water_drain_lower_file`, `soil_water_drain_small_steps`,
`soil_water_checkpoint_without`,
`soil_water_never_full`, `soil_water_balance`, `soil_water_balance_boxes`,
`soil_water_balance_lower`, `soil_water_restart_np3_np3`,
`soil_water_restart_np2_np4`, `soil_water_restart_lower`, and the
`abort_soil_water_*` tests. They run on 1 to 4 ranks.
