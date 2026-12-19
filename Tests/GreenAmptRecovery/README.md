# Green-Ampt recovery tests

## Purpose

Check the recovery of the Green-Ampt infiltration capacity between storms
(`flume.infiltration.green_ampt.recovery = swmm`), the routine of Rossman
and Huber (2016, sections 4.4.2 and 4.4.3). A cell with no water on it
recovers: the moisture deficit of its upper soil zone rises, the
infiltration of the storm in progress falls, and after a dry time of `T_r`
new rain is a new storm that starts from the recovered deficit. The three
constants (`L_u`, `k_r`, `T_r`), every storm and every dry spell are checked
against closed forms computed from the keys. Further tests check that one
storm with recovery is the storm without it; that `recovery = none` is the
run without the key, to the bit; that the recovery takes the conductivity
after the burn factors; that it works with moving water, on other boxes,
with the soil water, and across restarts; and that every malformed input
stops the run with a message naming the key. The model is in
`Docs/sphinx_doc/theory/SourceTerms.rst` (Recovery of the infiltration
capacity between storms) and the key in `Docs/sphinx_doc/Inputs.rst`.

## Files

| File | What it is |
| --- | --- |
| `check_green_ampt_recovery.py` | Reads every plotfile of a run of uniform cells (or of cells in groups of one conductivity, `--conductivity-file`) under storms of constant rain, and checks the depth, the discharge, `infiltrated_depth` and the four recovery fields of every cell against closed forms: `L_u = 4 s` in, `k_r = s / 75` 1/h and `T_r = 4.5 / s` h with `s = sqrt(K in in/h)`; the Green-Ampt solution of each storm from the state at its start; and the linear recovery of the dry cells. `--repeat` compares two storms with each other; `--more-than` compares the infiltrated depth with that of a run without recovery. The numbers are computed from the keys, not from the solver. |
| `inputs_storms` | 8 x 8 cells of 100 m, closed, flat and dry, steps of 30 s; K = 1 in/h = 25.4 mm/h (so `L_u` = 101.6 mm, `1 / k_r` = 75 h, `T_r` = 4.5 h), suction 100 mm, deficit 0.25; to 441000 s (122.5 h). |
| `hyetograph_storms.txt` | Four storms of 76.2 mm/h (3 in/h) for 30 min, at 0, 4 h, 16 h and 120 h. |
| `hyetograph_short.txt` | A burst of one step (0.635 mm), 3 h dry, then 76.2 mm/h for 30 min. |
| `inputs_two_soils`, `two_soils.asc`, `hyetograph_light.txt` | The same domain with K = 0.1 in/h in the west half and 0.5 in/h in the east half, the two examples of the manual below eq. 4-33, under two storms of 2 mm/h (below both K) with 10 h between them. |
| `hyetograph_gaps.txt` | Two bursts of 72 mm/h for 5 min with 10 dry minutes between them, for the runs with moving water. |
| `GreenAmptRecoveryTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The other tests take the decks of `Tests/Infiltration`
(`inputs_rain_green_ampt`, `inputs_ponded`, `inputs_balance`, with
`check_infiltration.py`, which reads the recovery fields with `--extra-var`),
`Tests/SoilWater/inputs_fill` with `check_soil_water.py`,
`Tests/Burn/inputs_green_ampt` with the burn table and the class 3 map, the
conductivity map `Tests/Infiltration/conductivity_columns.asc` and the
buildings of `Tests/Raster/streets_heights.asc`.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The decks are synthetic,
written for these tests. The recovery routine and its constants are those
of L. A. Rossman and W. C. Huber (2016), *Storm Water Management Model
Reference Manual, Volume I: Hydrology (Revised)*, EPA/600/R-15/162A, U.S.
Environmental Protection Agency, sections 4.4.2 and 4.4.3; we thank the
authors and the EPA for a public manual that states the scheme in full. The
two conductivities of `two_soils.asc` are the examples the manual gives
below its eq. 4-33.

## How to run

From the build directory:

```bash
ctest -R green_ampt_recovery --output-on-failure
```

By hand, from an empty directory:

```bash
<build>/flume <repo>/Tests/GreenAmptRecovery/inputs_storms \
    flume.rain.file=<repo>/Tests/GreenAmptRecovery/hyetograph_storms.txt
python3 <repo>/Tests/GreenAmptRecovery/check_green_ampt_recovery.py gar \
    --soil 25.4 100 0.25 --dt 30 --storm 0 1800 76.2 --storm 14400 1800 76.2 \
    --storm 57600 1800 76.2 --storm 432000 1800 76.2 --repeat 0 432000 5400
```

```bash
mpiexec -n 2 <build>/flume <repo>/Tests/GreenAmptRecovery/inputs_two_soils \
    flume.rain.file=<repo>/Tests/GreenAmptRecovery/hyetograph_light.txt \
    flume.infiltration.green_ampt.conductivity_file=<repo>/Tests/GreenAmptRecovery/two_soils.asc
python3 <repo>/Tests/GreenAmptRecovery/check_green_ampt_recovery.py gat \
    --soil 0 100 0.25 --conductivity-file <repo>/Tests/GreenAmptRecovery/two_soils.asc \
    --dt 30 --storm 0 7200 2 --storm 43200 3600 2
```

## Expected Results

| Test | Result |
| --- | --- |
| `green_ampt_recovery_storms` | prints `upper zone 101.6 mm, time to recover 75 h, least dry time between storms 4.5 h`; infiltrated while it rains: 31.11, 19.56, 19.12 and 31.11 mm of the 38.1 mm of each storm (without recovery 31.11, 19.40, 16.47 and 15.31 mm); 246 plotfiles, worst error 0.052 of the tolerance (0.0018 in single precision) |
| `green_ampt_recovery_storms_ranks`, `_one_box` | the same run on 3 ranks, and in one box: every value of every cell identical |
| `green_ampt_recovery_none` | no recovery line in the output; the water balances |
| `green_ampt_recovery_bounds` | F reaches 0 and D reaches D_max in the 3 dry hours and stay there |
| `green_ampt_recovery_small_steps` | steps of 0.5 s for 2 h: the closed forms hold (in single precision too, where a dry step moves D by less than its rounding) |
| `green_ampt_recovery_two_soils` | prints `upper zone 32.1287 to 71.842 mm, time to recover 106.066 to 237.171 h, least dry time between storms 6.36396 to 14.2302 h`; each half follows the closed forms of its own K |
| `green_ampt_recovery_one_storm`, `_ponded`, `_cap` | the checks of `infiltration_green_ampt_rain`, `_ponded` and `_cap` pass with recovery on |
| `green_ampt_recovery_none_is_default` | every value of every cell of `infiltration_green_ampt_rain` |
| `green_ampt_recovery_burn` | prints `upper zone 33.3118 mm, time to recover 228.748 h, least dry time between storms 13.7249 h` (K scaled by 0.25) |
| `green_ampt_recovery_balance`, `_boxes` | the water balances to round-off; the same run on other boxes and tiles is identical in every cell |
| `green_ampt_recovery_soil_water_fill`, `_soil_water` | the layer fills as without recovery; every cell's soil ledger closes |
| `green_ampt_recovery_restart_np1_np1`, `_np1_np3`, `_moving` | the plotfiles of the run without a restart, to the bit |
| `abort_green_ampt_recovery_*` | each malformed input or mismatched restart stops the run with the message that names the key |

The numbers are what the runs give in double precision, not the bounds the
checks use (`GreenAmptRecoveryTests.cmake`).

## CTest

All tests are registered by `GreenAmptRecoveryTests.cmake` under the label
`regression` (the abort tests under `abort`); those on more than one rank
also carry `mpi`. They need Python 3 and no package beyond the standard
library, so they run in every CI job that runs tests.
