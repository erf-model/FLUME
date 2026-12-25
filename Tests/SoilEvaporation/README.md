# Evaporation from the soil layer

## Purpose

Check that the soil layer of `flume.soil_water` dries by evaporation
(`flume.soil_water.depletion_fraction`): the surface water meets the
evaporation rate first, and the layer meets the rest, in full while it holds
more than (1 - p) of its capacity and in proportion to its water below that.
Each run on a flat, closed surface is compared in every cell with the closed
form of the layer. One run repeats a published worked example. A run with
rain, runoff and buildings is checked for the water balance and for every
cell's ledger, on other boxes and after restarts. The model is in
`Docs/sphinx_doc/theory/SourceTerms.rst` (Evaporation from the soil layer)
and the inputs in `Docs/sphinx_doc/Inputs.rst`.

## Files

| File | What it is |
| --- | --- |
| `inputs_dry` | 8 x 8 cells of 10 m, closed, flat and dry, no rain; p = 0.4, no percolation, to 8000 s. The capacity, the starting water, the infiltration and the rate come from the command line. |
| `check_soil_evaporation.py` | Computes the closed form from the keys and compares every cell of every plotfile; also the sum of the water in each cell, and the published example (`--published`). |
| `SoilEvaporationTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The tests also use `Tests/SoilWater/zone_*.asc` and `check_soil_water.py`,
`Tests/SoilLateral/valley_x.asc` and `check_soil_lateral.py`,
`Tests/SmaInfiltration/inputs_balance`, `Tests/Evaporation/rate_day.txt`, and the
deck, maps and hyetograph of `soil_water_balance` (`Tests/SoilWater`).

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The decks are synthetic.
The law and the worked example (Example 37: its inputs and its daily
depletion) are from R. G. Allen, L. S. Pereira, D. Raes and M. Smith (1998),
*Crop evapotranspiration: Guidelines for computing crop water requirements*,
FAO Irrigation and Drainage Paper 56, chapter 8, Food and Agriculture
Organization of the United Nations, Rome
(<https://www.fao.org/4/x0490e/x0490e00.htm>). We thank the authors and the
FAO for keeping it readable online. The paper is under FAO copyright: no
text or table of it is copied here, only the ten daily values the test
compares with.

## How to run

From the build directory:

```bash
ctest -R soil_evaporation --output-on-failure
```

By hand, from an empty directory:

```bash
mpiexec -n 3 <build>/flume <repo>/Tests/SoilEvaporation/inputs_dry \
    flume.infiltration.type=green_ampt flume.infiltration.green_ampt.conductivity=0 \
    flume.infiltration.green_ampt.suction=109.982 flume.infiltration.green_ampt.deficit=0.3 \
    flume.soil_water.capacity=100 flume.soil_water.initial=80 flume.evaporation.rate=36
python3 <repo>/Tests/SoilEvaporation/check_soil_evaporation.py sev --capacity 100 \
    --initial 80 --depletion 0.4 --rate 36
```

## Expected Results

Double precision; the bounds are in `SoilEvaporationTests.cmake`.

| Test | Result |
| --- | --- |
| `soil_evaporation_dry` | 80 mm fall to 60 mm at 2000 s and then by e^(-E t / 60 mm); worst error 0.015 of the tolerance |
| `soil_evaporation_pond` | 7 mm on the surface evaporate by 700 s, and the layer then follows the rest of the demand; 3.7e-3 of the tolerance |
| `soil_evaporation_table` | 9 mm of demand in 4 h, linear in time, on a layer of 12 mm holding 10; 3.2e-3 of the tolerance |
| `soil_evaporation_full_rate`, `_no_soil` | with p = 1, 50 mm are gone at 5000 s; a capacity of 0 loses nothing; no floating-point trap |
| `soil_evaporation_thin_layer` | each step asks for more than (1 - p) C of a 1 mm layer; the closed form |
| `soil_evaporation_percolation` | p = 0: the water left is exact; the split between the two losses is off by up to 0.18 % of the start |
| `soil_evaporation_percolation_limit`, `_10s` | off by up to 0.21 % of the start with steps of 90 s, 0.023 % with 10 s |
| `soil_evaporation_files`, `_sma`, `_valley` | each cell follows its own closed form; at most 0.019 of the tolerance |
| `soil_evaporation_small_steps` | losses of 4e-10 m per step from 50 mm, a tenth of the single-precision rounding: the closed form, also in single precision |
| `soil_evaporation_many_steps` | 40 of 50 mm in 1200 steps: the total lost does not drift, also in single precision |
| `soil_evaporation_fao56_example` | 56.4 mm left after 10 days against 55.5 mm in the paper, whose balance holds the rate over each day |
| `soil_evaporation_balance` | of 28.8 m3 of rain, 11.83 m3 evaporate from the surface; balance residual 1.8e-15 m3; ledgers within 0.013 of the tolerance |
| `soil_evaporation_lateral_balance` | with lateral flow the water of the soil adds up over the cells |
| `soil_evaporation_sma_balance` | 3.70 m3 infiltrate, against 3.55 m3 at the same rate without the key: the drier layer takes water faster |
| `soil_evaporation_restart_other_fraction` | a restart with p = 1 instead of 0.5 runs, and the ledgers close |
| `soil_evaporation_balance_boxes`, `_zero_rate` | identical to `soil_evaporation_balance` and to `soil_water_balance` |
| `soil_evaporation_restart_np3_np3`, `_np2_np4` | the plotfiles to the bit; the balance to the bit on the same ranks and to 1e-13 on others |
| `abort_soil_evaporation_*` | each stops the run with the message that names the key or the sources |

## CTest

`soil_evaporation_*` and `abort_soil_evaporation_*`. They run on 1 to 4
ranks.
