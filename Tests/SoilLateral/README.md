# Lateral soil flow tests

## Purpose

Check the lateral flow of the soil water (`flume.soil_water.type = lateral`):
the soil layer of each cell hands water to the lower cells beside it, at
the Darcy flux of its saturated part along the slope of the bed, and a
layer that receives more than it holds returns the excess to the surface.
The scheme has closed forms on a plane, and the tests check every cell
against them: a block of soil water that travels and spreads, a hillslope
that fills at its foot and then returns water there, and a hillslope under
steady rain. A run with flow, a conductivity map and buildings is checked
for the water balance and for the water of the soil added up over the
cells. Further tests check that a transmissivity of 0 gives the `column`
model, to the bit; that other boxes, tiles and ranks give the same values;
that restarts give the run without a restart; that a valley strip
(`flume.soil_water.valley_width`) returns the same water on three cell
sizes; and that every malformed
input stops the run with a message naming the key. The model is in
`Docs/sphinx_doc/theory/SourceTerms.rst` (Lateral flow of soil water) and
the inputs in `Docs/sphinx_doc/Inputs.rst`.

## Files

| File | What it is |
| --- | --- |
| `check_soil_lateral.py` | Reads every plotfile of a run and checks it: the trinomial of a block of soil water on a plane (`--pulse INITIAL DT`, with `--periodic X Y` for periodic sides), the foot of a hillslope that fills and then exfiltrates (`--foot S0 DT`, with `--foot-capacity CF` for a foot column of another capacity), the steady state under rain (`--hillslope R DTMAX`), the water of the soil added up over the cells (`--ledger INITIAL`; with `--buildings`, building cells hold 0 in every soil field; with `--no-exfiltration`, no cell has had water returned), and the first step of a dry domain against the rain-limited step (`--step-bound S0 CFL HDRY`). The numbers of `--pulse`, `--foot` and `--hillslope` are computed from the keys, not from the solver; `--ledger` compares the solver's own fields with each other. |
| `inputs_pulse` | 32 x 24 cells of 5 m by 4 m, closed, a plane with slopes -0.2 and -0.1, no rain, an impervious surface (K = 0); layers of 100 mm with T = 3.6 m2/h; equal steps of 10 s to 20000 s. The capacity (100 mm) and the starting water come from the test. |
| `pulse_initial.asc`, `pulse_initial_east.asc` | The starting water: 60 mm in cells i = 3..5 (or 26..28), j = 4..7, none elsewhere. |
| `inputs_foot` | 24 x 4 cells of 5 m, closed, slope -0.2 in x, no rain, K = 0, T = 3.6 m2/h; equal steps of 10 s while the surface is dry, to 5000 s. The capacity and the starting water come from the test. |
| `noisy_capacity.asc`, `noisy_initial.asc` | 16 x 12 raster cells of 10 m: 100 mm capacity holding 50 mm, and no soil layer in a quarter of them (drawn once at random). |
| `seep_capacity.asc`, `seep_initial.asc` | 100 mm capacity and 50 mm of water in columns 0..22, and no soil layer in column 23. |
| `check_valley.py` | Checks `flume.soil_water.valley_width`: the water a V-shaped valley returns against its closed form (`--vee P T S AXIS`), or, on any bed, the starting water of every cell against the part worked out from the bed (`--cells`, with `--buildings`), no layer above its strip, and the water added up. |
| `inputs_valley` | Two planes of slope 0.2 that meet in the middle of 315 m, level along the valley, no rain, K = 0; 50 mm in layers of 100 mm, percolation 36 mm/h, T = 3.6 m2/h, a strip of 2 m; equal steps of 10 s to 3000 s. The test gives the bed and the cells. |
| `valley_x.asc`, `valley_y.asc`, `valley_fall.asc` | The bed of that valley on raster cells of 3 m, across x, across y, and across x with a fall of 0.1 towards y-. |
| `valley_buildings.asc` | Buildings in 60 of the 768 cells of `inputs_pulse`. |
| `inputs_hillslope` | 12 x 4 cells of 5 m, slope -0.2 in x, open at the foot; 27 mm/h on a soil that takes the rain where it has room (K = 100 mm/h); layers of 100 mm, 50 mm at the start, T = 3.6 m2/h; first order, steps of at most 5 s, to 30 h. |
| `SoilLateralTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The other tests take the deck `Tests/Infiltration/inputs_balance`, the
conductivity map `Tests/Infiltration/conductivity_columns.asc`, the
buildings of `Tests/Raster/streets_heights.asc`, the hyetograph
`Tests/Rain/hyetograph_steps.txt`, `Tests/SoilWater/inputs_fill`, the settings and the run of
`soil_water_balance` (`Tests/SoilWater`), and `Tests/Raster/bad/negative.asc`
for an abort test.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The decks are synthetic,
written for these tests. The flux is Darcy's law along the slope of the
bed, linear in the water of the layer; the equations and the scheme are
FLUME's.

## How to run

From the build directory:

```bash
ctest -R soil_lateral --output-on-failure
```

By hand, from an empty directory:

```bash
mpiexec -n 3 <build>/flume <repo>/Tests/SoilLateral/inputs_pulse \
    flume.soil_water.capacity=100 \
    flume.soil_water.initial_file=<repo>/Tests/SoilLateral/pulse_initial.asc
python3 <repo>/Tests/SoilLateral/check_soil_lateral.py slp --capacity 100 \
    --transmissivity 3.6 --slope -0.2 -0.1 \
    --pulse <repo>/Tests/SoilLateral/pulse_initial.asc 10
```

```bash
mpiexec -n 2 <build>/flume <repo>/Tests/SoilLateral/inputs_foot \
    flume.soil_water.capacity=100 flume.soil_water.initial=50
python3 <repo>/Tests/SoilLateral/check_soil_lateral.py slf --capacity 100 \
    --transmissivity 3.6 --slope -0.2 0 --foot 50 10
```

```bash
<build>/flume <repo>/Tests/SoilLateral/inputs_hillslope
python3 <repo>/Tests/SoilLateral/check_soil_lateral.py slh --capacity 100 \
    --transmissivity 3.6 --slope -0.2 0 --hillslope 27 5
```

## Expected Results

With these keys the water of the soil moves at T s / C = 2e-3 m/s in x
(a slope of 0.2) and 1e-3 m/s in y (0.1); a layer hands on 4e-4 of its
water per second in x and 2.5e-4 in y.

| Test | Result |
| --- | --- |
| `soil_lateral_pulse` | the 12 cells of 60 mm travel 40 m in x and 20 m in y in 20000 s and spread; every cell follows the trinomial at 8 times (worst error 6.6e-3 of the tolerance); 0.72 m summed over the cells at every time; nothing on the surface |
| `soil_lateral_pulse_boxes` | the same run in boxes of 16 and tiles of 4 on 2 ranks: every value of every cell identical |
| `soil_lateral_pulse_west`, `_y` | the block started in the east on a bed that rises in x, and a bed that falls in y only: the trinomial towards x- and y+, and the binomial in y |
| `soil_lateral_pulse_periodic`, `_periodic_y` | 60000 s with both directions periodic and the plane continued (the water goes round the domain: 120 m in x of 160 m, 60 m in y of 96 m, and its tail wraps), and periodic sides in y on a slope in x |
| `soil_lateral_pulse_small_steps` | 20000 steps of 1e-4 s: the closed form within 10 roundings of a real plus 20000 of a double (worst error 0.012 of that in single precision) |
| `soil_lateral_foot` | nothing on the surface for the first 250 steps; the foot layers are full at step 251 (t_f = 2500 s), then return 50 mm x 4e-4 1/s; 4.987 m3 returned by 5000 s; each row keeps its 1.2 m of soil water plus exfiltrated depth; balance residual 0 |
| `soil_lateral_seep` | no soil layer in the foot column: it returns water from the first step, 9.996 m3 by 5000 s; balance residual 0 |
| `soil_lateral_step_bound` | T = 360 m2/h on the dry foot deck with no cap on the step: the first step is 2.698 s, the rain-limited step for the 8 mm/s the lateral flow could add |
| `soil_lateral_flat_ponded` | a flat bed under 1 m of water: every layer ends 2e-17 m above its capacity (the rounding of the depth) and the exfiltrated depth is exactly 0 |
| `soil_lateral_rough_bed`, `_seep` | a flat plane with 1 m of noise: with T = 36000 m2/h ridge layers fall to the smallest numbers a real holds and none goes below 0; with no soil layer in a quarter of the cells, those cells return what several donors hand them and hold nothing below 0; the water of the soil adds up |
| `soil_lateral_hillslope` | the layers hold 18.73, 37.50, 56.27, 75.03 and 93.80 mm in columns 0..4 (closed form 18.75 to 93.75 mm) and 100 mm below; the foot cells return 4e-5 m/s (T s / dx); of 972 m3 of rain 459.3 m3 infiltrate, 421.2 m3 return and 932.7 m3 leave at the foot; balance residual -2.3e-13 m3 |
| `soil_lateral_balance` | 11.97 m3 infiltrated and 5.81 m3 returned of 28.8 m3 of rain (5.69 m3 with `column`); balance residual -8.9e-15 m3; the water of the soil adds up within 1.4e-4 of the tolerance; building cells hold nothing |
| `soil_lateral_balance_boxes` | the same run in boxes of 8 and tiles of 4 on 2 ranks: every value of every cell identical |
| `soil_lateral_zero_is_column` | T = 0: every value of every cell, and every step, of `soil_water_balance` |
| `soil_lateral_restart_np3_np3`, `_np2_np4` | restart from step 3000: the plotfiles to the bit; the balance to the bit on the same ranks and to 1e-13 on others |
| `soil_lateral_valley_21`, `_63`, `_105`, `_y` | the strip fills at 557.3 s; by 3000 s the valley has returned 0.3606, 0.3605 and 0.3604 m2 per metre on cells of 15, 5 and 3 m, and 0.3608 across y on cells of 5 m by 15 m (closed form 0.3611), where the lower store starts with 10 mm in every cell, the valley cells too |
| `soil_lateral_valley_fall` | a valley falling at 0.1 along its axis, on cells of 5 m: the upper end has returned 0.1259 m2 per metre by 3000 s (closed form 0.1259) |
| `soil_lateral_valley_level` | cells of 1.36 m by 5 m: 44 valley cells, the row at the bottom, and none in the level rows whose bed differs by rounding |
| `soil_lateral_valley_cells`, `_buildings` | a rough bed with 335 valley cells of 768 (289 with buildings, where 69 cells would be valleys if a building counted as higher): every starting layer is that of the bed; the water adds up |
| `soil_lateral_valley_boxes` | the same run on other boxes and tiles: every value identical |
| `soil_lateral_valley_none`, `_wide` | a strip of 20 m on cells of 5 m by 4 m: every value of the run without the key |
| `soil_lateral_valley_restart` | restart from step 1000 on other ranks: the plotfiles to the bit |
| `abort_soil_lateral_*` | each malformed input or mismatched restart stops the run with the message that names its key |

The numbers are what the runs give in double precision, not the bounds the
checks use (`SoilLateralTests.cmake`, `check_soil_lateral.py`).

## CTest

`soil_lateral_pulse`, `soil_lateral_pulse_boxes`, `soil_lateral_pulse_west`,
`soil_lateral_pulse_y`, `soil_lateral_pulse_periodic`,
`soil_lateral_pulse_periodic_y`, `soil_lateral_pulse_small_steps`,
`soil_lateral_foot`, `soil_lateral_seep`, `soil_lateral_step_bound`,
`soil_lateral_flat_ponded`, `soil_lateral_rough_bed`,
`soil_lateral_rough_bed_seep`, `soil_lateral_hillslope`,
`soil_lateral_balance`, `soil_lateral_balance_boxes`,
`soil_lateral_zero_is_column`, `soil_lateral_restart_np3_np3`,
`soil_lateral_restart_np2_np4`, `soil_lateral_valley_21`,
`soil_lateral_valley_63`, `soil_lateral_valley_105`,
`soil_lateral_valley_y`, `soil_lateral_valley_fall`,
`soil_lateral_valley_level`, `soil_lateral_valley_cells`,
`soil_lateral_valley_buildings`, `soil_lateral_valley_boxes`,
`soil_lateral_valley_none`, `soil_lateral_valley_wide`,
`soil_lateral_valley_restart`, and the `abort_soil_lateral_*` tests. They
run on 1 to 4 ranks.
