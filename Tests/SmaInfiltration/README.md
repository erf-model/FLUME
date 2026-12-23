# SMA infiltration tests

## Purpose

Check infiltration at a capacity that falls as the soil layer fills
(`flume.infiltration.type = sma`): `f = f_max (1 - S / C)`, with `S` the
water of the soil layer and `C` its capacity (`flume.soil_water.*`). The
layer under ponding and under steady rain is checked against its closed
form, on more than one set of steps, since the step is exact for a steady
supply. Infiltration and percolation together are checked step by step and
against the solution of the two acting together, at two step sizes. A run
with flow, a map of `f_max` and buildings is checked for the water balance
and, in every cell, for the water infiltrated against what the stores
gained and lost, with and without lateral flow of the soil layer. Further
tests check that a very large `f_max` gives the Green-Ampt run on the same
layer, to the bit; that restarts give the run without a restart; and that
every malformed input stops the run with a message naming the key. The
model is in `Docs/sphinx_doc/theory/SourceTerms.rst` (SMA infiltration) and
the inputs in `Docs/sphinx_doc/Inputs.rst`.

## Files

| File | What it is |
| --- | --- |
| `check_sma.py` | Reads every plotfile of a run and checks it against a closed form computed from the keys: the layer under ponding (`--ponded FMAX C S0 H0`), under steady rain with its time of ponding (`--rain R FMAX C S0`), and with percolation on steps of a fixed length, repeated step by step and compared with the solution of the two acting together (`--split FMAX C S0 P K D H0 DT`). |
| `inputs_ponded` | 8 x 8 cells of 40 m, closed and flat, still water 0.5 m deep, no rain; `f_max` = 36 mm/h on a layer of 100 mm holding 20 mm, with no percolation, to 6 h. |
| `inputs_rain` | 8 x 8 cells of 10 m, closed, flat and dry; 18 mm/h for 4 h on the same layer. |
| `inputs_balance` | The domain of `Tests/Infiltration/inputs_balance` (40 x 40 cells of 1 m, walls, second order, a sloping bed) with SMA infiltration and a layer of 8 mm holding 2 mm, percolating at 20 mm/h to a lower store of 3 min, a fifth lost deep. |
| `SmaInfiltrationTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The tests also take `Tests/SoilWater/check_soil_water.py` (`--fill`,
`--ledger`), `Tests/SoilLateral/check_soil_lateral.py` (`--ledger`),
`Tests/SoilWater/inputs_fill` for the Green-Ampt reference run, the map
`Tests/Infiltration/conductivity_columns.asc` (used as `f_max`), the
buildings of `Tests/Raster/streets_heights.asc`, the hyetograph
`Tests/Rain/hyetograph_steps.txt`, the burn grid and table of `Tests/Burn`,
and `Tests/Raster/bad/negative.asc` for the abort tests.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The decks are synthetic,
written for these tests. The capacity law is equation 29 of section 8.11
of the *HEC-HMS Technical Reference Manual* (Hydrologic Engineering Center,
U.S. Army Corps of Engineers, 2023), the model D. D. Woolridge (2019, *An
assessment of streamflow production mechanisms for dam safety applications
in the Colorado Front Range*, M.S. thesis, Colorado State University) ran
on Bear Creek. HEC-HMS steps the law with the rate at the beginning of a
time step; the step and the closed forms here are FLUME's.

## How to run

From the build directory:

```bash
ctest -R sma_ --output-on-failure
```

By hand, from an empty directory:

```bash
mpiexec -n 3 <build>/flume <repo>/Tests/SmaInfiltration/inputs_rain
python3 <repo>/Tests/SmaInfiltration/check_sma.py smr --rain 18 36 100 20
```

```bash
mpiexec -n 2 <build>/flume <repo>/Tests/SmaInfiltration/inputs_ponded \
    flume.soil_water.percolation=18 flume.soil_water.return_time=2 \
    flume.soil_water.deep_fraction=0.25 flume.stop_time=7200 flume.max_dt=4 \
    flume.plot_int=300
python3 <repo>/Tests/SmaInfiltration/check_sma.py smp --split 36 100 20 18 2 0.25 500 4
```

## Expected Results

| Test | Result |
| --- | --- |
| `sma_ponded` | the layer holds 90.77 mm after 6 h; 7247.26 m3 infiltrated; balance residual 3.8e-11 m3; worst error 0.10 of the tolerance |
| `sma_ponded_small_steps` | steps of 0.5 s for 1 h: the same closed form; worst error 0.10 of the tolerance |
| `sma_rain` | all the rain infiltrates to 6000 s; 373.85 m3 (58.41 mm) of 460.8 m3 infiltrated in 4 h; balance residual -1.1e-13 m3; worst error 0.046 of the tolerance |
| `sma_rain_steps_of_7s` | steps of at most 7 s: the same 373.85 m3; worst error 0.027 of the tolerance |
| `sma_rain_ponds_at_once` | 36 mm/h against a capacity of 28.8 mm/h at the start: 390.69 m3 infiltrated of 921.6 m3 |
| `sma_rain_full_layer`, `sma_no_soil`, `sma_zero_rate` | nothing infiltrates; the depth is all the rain |
| `sma_percolation` | steps of 4 s: every soil field as the two steps repeated (worst error 1.1e-3 of the tolerance); the layer within 4.40e-3 mm of the two acting together |
| `sma_percolation_half_step` | steps of 2 s: within 2.20e-3 mm, half of that at 4 s |
| `sma_rain_small_steps` | steps of 0.5 s under 0.036 mm/h: each cell's ledger closes (worst error 0.24 of the tolerance in double precision) |
| `sma_large_rate_is_green_ampt` | `f_max` = 1e30 mm/h: every value of every cell, and every step, of `sma_reference_green_ampt` |
| `sma_balance` | 4.33 m3 infiltrated and 2.86 m3 returned of 28.8 m3 of rain; balance residual 2.1e-14 m3; every cell's ledger within 5.5e-3 of the tolerance; building cells hold nothing |
| `sma_balance_boxes` | the same run in boxes of 8 and tiles of 4 on 2 ranks: every value of every cell identical |
| `sma_lateral_balance` | with lateral flow: 1.48 m3 infiltrated and 1.64 m3 returned; the water of the soil adds up within 7.2e-5 of the tolerance; some cells exfiltrate |
| `sma_lateral_valley` | the same with noise on the bed and valley strips of 0.5 m: 517 valley cells; every starting layer is that of the bed; the water adds up |
| `sma_restart_np3_np3`, `_np2_np4` | restart from step 3000: the plotfiles to the bit; the balance to the bit on the same ranks and to 1e-13 on others |
| `abort_sma_*` | each malformed input or mismatched restart stops the run with the message that names its key or the sources |

The numbers are what the runs give in double precision, not the bounds the
checks use (`SmaInfiltrationTests.cmake`).

## CTest

`sma_ponded`, `sma_ponded_small_steps`, `sma_rain`, `sma_rain_steps_of_7s`,
`sma_rain_ponds_at_once`, `sma_rain_full_layer`, `sma_no_soil`,
`sma_zero_rate`, `sma_percolation`, `sma_percolation_half_step`,
`sma_rain_small_steps`, `sma_reference_green_ampt`,
`sma_large_rate_is_green_ampt`, `sma_balance`, `sma_balance_boxes`,
`sma_lateral_balance`, `sma_lateral_valley`, `sma_restart_np3_np3`, `sma_restart_np2_np4`, and
the `abort_sma_*` tests. They run on 1 to 4 ranks.
