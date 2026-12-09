# Culverts: a rectangular barrel between two cells

## Purpose

Check the culverts of `flume.culverts.*`: water moved between the cells of
the two ends of a barrel, from the higher surface to the lower, at the
discharge of the energy equation with one coefficient. Two basins on the
two sides of an embankment, each with still water at its own level, check
one step in each case of the discharge law (free surface, drowned, full
barrel with a free outlet, full barrel under water), the limits of a step,
and the levels of the basins in time against the closed forms of the
orifice and of the weir. One step in moving water checks what the culvert
does to the discharge of its two cells. Further tests pin restarts on the
same and another rank count while the culvert flows, and that every
malformed input stops the run with a message naming the key. A flap gate
at the second end (`flume.culverts.<name>.flap_gate = 1`) is checked to
shut in one step and over a whole run when the second basin is the higher,
and to pass the water as without the gate when the first is. The model is
in `Docs/sphinx_doc/theory/SourceTerms.rst` (Culverts) and the inputs in
`Docs/sphinx_doc/Inputs.rst`.

## Files

| File | What it is |
| --- | --- |
| `inputs_basins` | 16 x 8 cells of 1 m in 8 boxes, walls on every side, still water at one level for x < 10 m (`flume.init.surface_elevation`) and another beyond (`flume.init.dam_surface_elevation`), to 200 s. Gauges `low` and `high`. The bed, the level of the high basin and the culverts are given on the command line. |
| `bed_basins.asc` | The bed of `inputs_basins`: a low basin of 72 m2 at 0 m (columns 0 to 8), an embankment at 8 m (columns 9 and 10) and a high basin of 40 m2 at 1 m (columns 11 to 15). |
| `buildings_block.asc` | Buildings of 3 m on cells (4, 4), (5, 4), (4, 5), (5, 5) and (13, 2), for the abort tests of a culvert end in a building cell. |
| `make_bed.py` | Writes `bed_basins.asc` and `buildings_block.asc`. |
| `inputs_stream` | 32 x 8 cells of 1 m in 8 boxes, periodic, flat bed, water 1 m deep for x < 16 m and 2 m deep beyond, moving at 1 m/s in x and 0.5 m/s in y, one step. |
| `check_culverts.py` | `column`: the last value of the column `culvert_<name>_end1` against a value, relative to that value. `step`: the plotfile at step 1 against the discharge law, evaluated in the script from the two starting levels; with `--expect-q` the discharge of the script is also compared with a number worked out by hand; with `--flap-gate` nothing moves when the cell of end 2 is the higher. `stream`: the depth and the two discharges of the two cells after one step of `inputs_stream`. `orifice`: the level difference of the basins at every plotfile against `(sqrt(dE0) - K t / 2)^2`. `weir`: the head of the high basin at every plotfile against `(H0^-1/2 + k t / 2)^-2`. `volumes`: the water of the two basins at the last plotfile and the last value of the column `culvert_<name>_end1` against given volumes, and no depth below 0 in any plotfile. Every mode checks that the two columns of each culvert sum to 0 on every line, and that the embankment is dry. |
| `plot_flap_gate_setup.py` | Draws the basins and the gated culvert of the flap-gate tests, `Docs/sphinx_doc/figures/culvert_flap_gate.png` (needs matplotlib). |
| `CulvertsTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The water balance of every run is checked by `Tests/check_balance.py` and
the restarts by `Tests/Restart/check_restart.py`.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The decks and the beds are
synthetic, written for these tests. The closed forms follow from the
discharge law of the docs and the areas of the basins; no reference is
used.

## How to run

From the build directory:

```bash
ctest -R culverts --output-on-failure
```

By hand, from an empty directory:

```bash
mpiexec -n 3 <build>/flume <repo>/Tests/Culverts/inputs_basins flume.bed.file=<repo>/Tests/Culverts/bed_basins.asc flume.init.dam_surface_elevation=3.0 flume.culverts.names=c "flume.culverts.c.end1=2.5 3.5" "flume.culverts.c.end2=13.5 5.5" flume.culverts.c.width=0.2 flume.culverts.c.height=0.1 flume.culverts.c.invert=1.0 flume.culverts.c.discharge_coefficient=0.8 flume.stop_time=800 flume.plot_int=2000
```

```bash
python3 <repo>/Tests/Culverts/check_culverts.py basins orifice --width 0.2 --height 0.1 --coefficient 0.8 --low-level 2 --high-level 3
```

```bash
mpiexec -n 2 <build>/flume <repo>/Tests/Culverts/inputs_stream flume.culverts.names=c "flume.culverts.c.end1=24.5 3.5" "flume.culverts.c.end2=8.5 5.5" flume.culverts.c.width=0.5 flume.culverts.c.height=5 flume.culverts.c.invert=0 flume.culverts.c.discharge_coefficient=0.8
```

```bash
python3 <repo>/Tests/Culverts/check_culverts.py stream stream --width 0.5 --height 5 --coefficient 0.8 --invert 0 --velocity 1 0.5 --up 24 3 --down 8 5
```

## Expected Results

| Test | Result |
| --- | --- |
| `culverts_step_free_np1`, `_np2` | floor 2.5 m, levels 2 and 3.1 m: Q = 0.126778 m3/s (critical flow), step 0.05508 s, 6.98297 mm moved; both cells and the column to 1e-12 |
| `culverts_step_drowned_`, `_full_free_`, `_full_under_`, `_up_` | the other three cases of the law, and the flow from the low basin to the high one: both cells and the column to 1e-12, the other cells unchanged |
| `culverts_step_half_np1`, `_np2` | a barrel 500 m wide between levels 2 and 3 m: both cells at 2.5 m |
| `culverts_step_floor_np1`, `_np2` | the same with the floor at 2.9 m: the higher cell at 2.9 m, the lower at 2.1 m |
| `culverts_step_empty_np1` | the floor on the bed of the higher cell, 5 cm deep, onto a dry bed: the higher cell dry, the lower 5 cm deep |
| `culverts_step_under_floor_np1`, `culverts_step_level_np1` | nothing moves; the columns read 0 |
| `culverts_stream_np1`, `_np3`, `culverts_stream_up_np2` | Q = 1.928868 m3/s, step 0.048268 s: the higher cell 1.906898 m with discharges 1.906898 and 0.953449 m2/s (velocity 1 and 0.5 m/s), the lower cell 1.093102 m with discharges 1 and 0.5 m2/s; the cells around unchanged |
| `culverts_orifice_np1`, `_np2`, `_np3` | level difference from 1 m to 0 at 725.66 s; largest departure from the closed form 9.6e-4 m (bound 0.002) |
| `culverts_orifice_up_np2` | level difference from 0.5 m to 0 at 513.12 s; largest departure 1.3e-3 of 0.5 m (bound 0.002) |
| `culverts_orifice_end_np2` | at 1000 s the basins hold 169.714286 and 54.285714 m3 and the column of end 1 reads 25.714286 m3 |
| `culverts_pair_np1`, `_np2` | two culverts: levels meet at 362.83 s; largest departure 9.6e-4 m (bound 0.002) |
| `culverts_shared_np3` | two culverts that share the cell (2, 3), after a pump of rate 0: levels meet at 362.83 s; largest departure 2.0e-3 m (bound 0.004); columns in the order pump, culvert `c`, culvert `d` |
| `culverts_small_np2` | a barrel 1e-14 m wide: the column of end 1 reads 7.0877e-13 m3 at 200 s; Q t is 7.0872e-13 m3 |
| `culverts_weir_np1`, `_np2` | head from 0.2 m to 0.09427 m at 600 s; the closed form gives 0.09415 m; largest departure 5.7e-4 of 0.2 m (bound 0.002) |
| `culverts_weir_dry_np1`, `_np3` | the same onto a dry bed: 0.09426 m at 600 s; largest departure 5.6e-4 of 0.2 m |
| `culverts_gate_shut_np1`, `_np2` | a flap gate at end 2, in the high basin, with levels 2.8 and 3 m: the gate shuts, no cell changes, the columns read 0 |
| `culverts_gate_open_np1`, `_np2` | the same gate with levels 3 and 2.5 m: Q = 0.751702069 m3/s from end 1 to end 2, as without the gate; both cells and the column to 1e-12 |
| `culverts_gate_shut_run_np1`, `_np2` | the orifice with the gate, the high basin above: at 800 s the basins still hold 144 and 80 m3 and the column of end 1 reads 0 |
| `culverts_gate_open_run_np2` | the gate with the low basin above (levels 3 and 2.5 m): the level difference against the orifice closed form, largest departure within the bound 0.002 of 0.5 m |
| `culverts_gate_open_end_np3` | the same to 800 s: the basins level, 203.142855 and 72.857145 m3 against 203.142857 and 72.857143 m3, the column of end 1 at -12.857145 m3 (bound 1e-6 plus 1024 epsilons of the 276 m3, `--rtol-eps`; in single precision the basins stop 1.9e-6 m apart and the column grows past the gain of the basin after the levels meet, as below: 213 epsilons) |
| `culverts_large_np2` | a barrel 5 m wide and 2 m high: no depth below 0; at 400 s the basins hold 169.714286 and 54.285714 m3 |
| `culverts_restart_np1`, `_np2` | a restart at step 5000 (265 s): plotfiles to the last bit, log and gauges byte for byte |
| `culverts_restart_np2_np3` | written on 2 ranks, restarted on 3: plotfiles to the last bit, log within 1e-14 |
| `culverts_gate_restart_np3` | the gated run of `culverts_gate_open_end_np3` restarted at step 15000 (707 s), after the levels meet: plotfiles to the last bit, log and gauges byte for byte |
| `abort_culverts_restart_moved`, `_end2_moved`, `_none` | a restart with an end in another cell, or without the culvert, stops |
| `abort_culverts_*` (36 tests) | each malformed input stops the run with a message naming the key |

The orifice and weir results are not to round-off because a culvert reads
the levels of its own two cells, where its own water holds a drawdown and
a mound, so the level difference it reads is not that of the basins. At
the settings of the tests (second order, `flume.cfl = 0.5`) it reads a
slightly smaller one and the levels meet a little later than the closed
form. The departure grows with the discharge and depends on the step and
the order of the scheme (`Docs/sphinx_doc/theory/SourceTerms.rst`,
Limitations), so the bounds hold for the decks as they are: a change of
`flume.cfl`, of the order or of the barrel moves the departure without a
change of the code. The one-step tests pin the law itself to 1e-12. The
numbers are what the runs give in double precision, not the bounds the
checks use (`CulvertsTests.cmake`).

`culverts_small_np2` and `culverts_orifice_end_np2` are defined in double
precision only. In single precision the two basins come to rest 1.4e-6 m
apart and the culvert keeps levelling its two cells by a few last digits
per step, so the column of end 1 grows by 4.8e-7 m3 per step past the gain
of the basin (25.7206 against 25.7146 m3 at 1000 s). The gated run
`culverts_gate_open_end_np3` drifts the same way after its levels meet,
and takes an allowance instead (`--rtol-eps 1024`, for its 800 s), so that
its restart test also runs in single precision. These two could take one
the same way (not done).

## CTest

`culverts_step_free_np1`, `culverts_step_free_np2`,
`culverts_step_drowned_np1`, `culverts_step_drowned_np2`,
`culverts_step_full_free_np1`, `culverts_step_full_free_np2`,
`culverts_step_full_under_np1`, `culverts_step_full_under_np2`,
`culverts_step_up_np1`, `culverts_step_up_np2`, `culverts_step_half_np1`,
`culverts_step_half_np2`, `culverts_step_floor_np1`,
`culverts_step_floor_np2`, `culverts_step_empty_np1`,
`culverts_step_empty_np2`, `culverts_step_under_floor_np1`,
`culverts_step_level_np1`, `culverts_stream_np1`, `culverts_stream_np3`,
`culverts_stream_up_np2`, `culverts_orifice_np1`, `culverts_orifice_np2`,
`culverts_orifice_np3`, `culverts_orifice_end_np2`,
`culverts_orifice_up_np2`, `culverts_pair_np1`, `culverts_pair_np2`,
`culverts_shared_np3`, `culverts_small_np2`, `culverts_weir_np1`,
`culverts_weir_np2`, `culverts_weir_dry_np1`, `culverts_weir_dry_np3`,
`culverts_large_np2`, `culverts_gate_shut_np1`, `culverts_gate_shut_np2`,
`culverts_gate_open_np1`, `culverts_gate_open_np2`,
`culverts_gate_shut_run_np1`, `culverts_gate_shut_run_np2`,
`culverts_gate_open_run_np2`, `culverts_gate_open_end_np3`,
`culverts_restart_np1`, `culverts_restart_np2`,
`culverts_restart_np2_np3`, `culverts_gate_restart_np3`, `abort_culverts_restart_moved`,
`abort_culverts_restart_end2_moved`, `abort_culverts_restart_none`,
`abort_culverts_name`, `abort_culverts_name_twice`,
`abort_culverts_name_end2`, `abort_culverts_name_end1`, `abort_culverts_missing_end1`,
`abort_culverts_missing_end2`, `abort_culverts_missing_width`,
`abort_culverts_missing_height`, `abort_culverts_missing_invert`,
`abort_culverts_missing_coefficient`, `abort_culverts_end1_count`,
`abort_culverts_end2_count`, `abort_culverts_end1_outside`,
`abort_culverts_end2_outside`, `abort_culverts_end2_not_finite`,
`abort_culverts_width_zero`, `abort_culverts_width_not_finite`,
`abort_culverts_height_negative`, `abort_culverts_height_count`,
`abort_culverts_height_not_finite`, `abort_culverts_end1_not_finite`,
`abort_culverts_coefficient_negative`, `abort_culverts_invert_not_finite`,
`abort_culverts_coefficient_zero`, `abort_culverts_coefficient_above_one`,
`abort_culverts_coefficient_not_finite`, `abort_culverts_same_cell`,
`abort_culverts_end1_in_building`, `abort_culverts_end2_in_building`,
`abort_culverts_invert_below_bed`, `abort_culverts_invert_below_bed_end1`,
`abort_culverts_unlisted`, `abort_culverts_unknown_key`,
`abort_culverts_no_names`, `abort_culverts_flap_gate_range`,
`abort_culverts_flap_gate_unlisted`.
