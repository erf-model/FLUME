# Weirs: a crest on a line of cell faces

## Purpose

Check the weirs of `flume.weirs.*`: a line of cell faces along x or along
y where water crosses only over a crest, at the discharge of the weir law
`q = C y sqrt(2 g (H - y))`, `y = max(T, 2 H / 3)`. Two basins on the two
sides of a weir, each with still water at its own level, check one step in
each case of the law (free, drowned, both directions, onto a dry bed, on a
bed that steps at the weir), the limit of a stage, water at rest on a rough
bed, the level of a basin that drains over the weir against its closed
form, and two basins that come level. One step between two streams checks
what the weir does to the discharges of the cells on its two sides. A crest
that follows a table in time (`flume.weirs.<name>.crest_file`: a gate that
shuts, a gate that opens, stop-logs that raise the crest) is checked
against the law integrated with the table. A breach
(`flume.weirs.<name>.breach.*`) at a time is checked against the same
law and against the equivalent linear table, byte for byte; a breach on
overtopping, in still water that rain raises, against the closed-form
time the trigger head is reached. Further
tests pin restarts on the same and another rank count while the weir flows,
and that every malformed input stops the run with a message naming the key.
The model is in `Docs/sphinx_doc/theory/Weirs.rst` and the inputs in
`Docs/sphinx_doc/Inputs.rst`.

## Files

| File | What it is |
| --- | --- |
| `inputs_basins` | 16 x 8 cells of 1 m in 8 boxes, walls on every side, still water at one level for x < 8 m (`flume.init.surface_elevation`) and another beyond (`flume.init.dam_surface_elevation`), second order, to 200 s. Gauges `low` and `high`. The bed, the two levels and the weirs are given on the command line. |
| `inputs_stream` | 32 x 8 cells of 1 m in 4 boxes, periodic, flat bed, first order, one step. Water 1 m deep moving at (1, 0.5) m/s for x < 16 m and water 2 m deep moving at (-0.5, 0.25) m/s beyond. |
| `bed_step.asc` | A bed at 0 m for x < 8 m and at 0.5 m beyond. |
| `bed_rough.asc` | A bed of `0.2 + 0.2 sin(1.7 i + 0.3) cos(2.3 j + 1.1)` m in cell (i, j): 0 to 0.4 m. |
| `buildings_block.asc` | A building of 3 m on cell (8, 3), for the abort tests of a weir beside a building cell. |
| `pressure_flat.txt`, `pressure_flat.asc` | A uniform air pressure of 101325 Pa over the basins (`flume.surge.pressure_grids`, #45), for the abort test of a weir with pressure grids. |
| `make_bed.py` | Writes the three rasters. |
| `crest_constant.txt`, `crest_close.txt`, `crest_open.txt`, `crest_ramp.txt` | Crest tables (`flume.weirs.w.crest_file`): 1.5 m at all times; 1.5 m then 10 m from 50 s; 10 m then 1.5 m from 50 s; 1.5 m at 0 s to 1.9 m at 100 s. |
| `crest_breach.txt`, `crest_breach_late.txt` | The crest of the breach tests as linear tables: 1.9 m to 20 s, then down to 1.5 m at 50 s; 1.5 m to 40 s, then down to 1.2 m at 50 s. |
| `crest_below_bed.txt`, `crest_order.txt` | Crest tables for the abort tests: an entry under the bed, and two equal times. |
| `check_weirs.py` | `step`: the plotfile at step 1 against the law, evaluated in the script from the plotfile at step 0; with `--expect-q` the discharge of the script is also compared with a number worked out by hand, and with `--expect-limit` the limit that acts is checked. `stream`: the depth and the two discharges of the cells on the two sides after one step of `inputs_stream`. `rest`: every plotfile holds the depths of the first one and no discharge. `drain`: the head of the draining basin at every plotfile against `(H0^-1/2 + k t / 2)^-2`. `volumes`: the water of the two basins at the last plotfile and the last value of the column `weir_<name>_hi` against given volumes; with `--sum`, the last values of the named columns together against a volume. `crest`: the column `weir_<name>_hi` at every line of the log against the law integrated in the script with the crest table, read on its own; with `--stops T` the column must not change from the step that holds T on (with `--shuts`, it must still change on that step), with `--opens T` it must be 0 before T and above 0 on the first line at or after T, by less than 0.75 of the next gain. `trigger`: from `run.out`, the one line where the breach of a weir starts, against the first step that ends at or after the time `(Z + H - L) / R` the rain takes to raise the surface from L to a head H over the crest Z; with `--at-start`, at the end of step 1; with `--same-start DIR`, the same line as in `DIR/run.out`. `as-time`: runs the same deck with `breach.time` at the start time of `run.out` in the folder `as_time` and compares the plotfiles and the log byte for byte. Every mode checks that the two columns of each weir sum to 0 on every line and that no depth is below 0. |
| `WeirsTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The water balance of every run is checked by `Tests/check_balance.py`, the
restarts by `Tests/Restart/check_restart.py` and the runs with and without
`flume.skip_dry_cells` by `Tests/DryCells/check_same.py`.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The decks and the beds are
synthetic, written for these tests. The closed forms follow from the
discharge law of the docs and the areas of the basins; no reference is
used.

## How to run

From the build directory:

```bash
ctest -R weirs --output-on-failure
```

By hand, from an empty directory:

```bash
mpiexec -n 3 <build>/flume <repo>/Tests/Weirs/inputs_basins flume.bed.elevation=0 "flume.weirs.names=s w n" "flume.weirs.s.start=8 0" "flume.weirs.s.end=8 3" flume.weirs.s.crest=10 flume.weirs.s.discharge_coefficient=1 "flume.weirs.w.start=8 3" "flume.weirs.w.end=8 5" flume.weirs.w.crest=1.5 flume.weirs.w.discharge_coefficient=0.5 "flume.weirs.n.start=8 5" "flume.weirs.n.end=8 8" flume.weirs.n.crest=10 flume.weirs.n.discharge_coefficient=1 flume.init.surface_elevation=1.7 flume.init.dam_surface_elevation=0.5 flume.plot_int=400
```

```bash
python3 <repo>/Tests/Weirs/check_weirs.py basins drain --name w --crest 1.5 --coefficient 0.5 --rows 3 4 --rtol 0.002
```

```bash
mpiexec -n 2 <build>/flume <repo>/Tests/Weirs/inputs_stream flume.weirs.names=w "flume.weirs.w.start=16 0" "flume.weirs.w.end=16 8" flume.weirs.w.crest=0.5 flume.weirs.w.discharge_coefficient=0.8
```

```bash
python3 <repo>/Tests/Weirs/check_weirs.py stream stream --crest 0.5 --coefficient 0.8
```

## Expected Results

| Test | Result |
| --- | --- |
| `weirs_step_free_np1`, `_np2` | crest 1.5 m, levels 1 and 2 m, C = 0.8: q = 0.482217 m2/s from the high side to the low side; the cells beside the weir and the columns to 1e-12, the other cells unchanged |
| `weirs_step_drowned_`, `_up_`, `_drowned_up_`, `_dry_` | the drowned form (H = 0.1 m, T = 0.08 m: 0.040091 m2/s), the flow towards higher x, and the flow onto a dry bed: the same checks |
| `weirs_step_step_`, `_step_drowned_` | a bed that steps by 0.5 m at the weir: 0.345046 and 0.040091 m2/s |
| `weirs_step_quarter_np1`, `_np2` | H = 1 m, T = 0.9 m, step 0.05644 s: the law gives 1.0085 m2/s and the limit of a stage 0.4429 m2/s; a quarter of the difference moves, and the cells hold 1.975 and 1.925 m |
| `weirs_step_quarter_corner_np1`, `_np2` | the same with a second weir v along y = 4 m from x = 8 m, crest 10 m: the cells (8, 3) and (8, 4) have two weir faces, and their faces of w move 0.2215 m2/s, half of the others; the column reads 0.175 m3 |
| `weirs_step_under_np1`, `weirs_step_level_np1` (equal levels over the bed step), `weirs_step_film_np1` | nothing moves; the columns read 0 |
| `weirs_step_y_np1`, `_np3` | a weir across y from x = 4 to 12 m between two weirs with a crest at 10 m: 0.482217 m2/s on its 8 faces, nothing on the others |
| `weirs_step_centre_np1` | the same weir given from x = 11.5 to 4.5 m, the centres of its end cells: the same 8 faces and the same result |
| `weirs_step_inside_np1`, `_np2` | a weir on x = 10 m, inside the boxes: 0.482217 m2/s |
| `weirs_step_near_9_7_np1`, `weirs_step_near_10_3_np1` | the two points at x = 9.7 m, or at 10.3 m: the weir lies on the nearest grid line, x = 10 m, and the run prints so |
| `weirs_stream_np1`, `_np3` | q = 2.505674 m2/s, step 0.052035 s: the deep side 1.921652 m with its velocity (-0.5, 0.25) m/s unchanged, the other side 1.182418 m with discharges 0.986844 and 0.558613 m2/s |
| `weirs_rest_under_order1_np1` ... `weirs_rest_wall_order2_np3` (8 tests) | largest change of depth 4e-16 m, largest discharge 3.4e-15 m2/s in 20 s |
| `weirs_rest_cross_order1_np1` ... `_order2_np3` (4 tests) | two crossing weirs, both under water, 120 s: largest change of depth 3e-16 m, largest discharge 4e-15 m2/s |
| `weirs_rest_stair_order1_np1` ... `_order2_np3` (4 tests) | nine weirs in a staircase from (6, 0) to (10, 8) m, all under water, 120 s: largest change of depth 3e-16 m, largest discharge 3e-15 m2/s |
| `weirs_rest_cross_cfl1_np2`, `weirs_rest_stair_cfl1_np2` | the two at first order with `flume.cfl = 1`: the same |
| `weirs_drain_np1`, `_np2`, `_np3` | head from 0.2 m to 0.04176 m at 200 s; the closed form gives 0.04165 m; largest departure 1.2e-3 of 0.2 m (bound 0.002) |
| `weirs_drain_order1_np2` | the same at first order: largest departure 3.4e-3 (bound 0.005) |
| `weirs_drain_dry_np3`, `weirs_drain_dry_np3_all` | the same onto a dry bed: largest departure 1.2e-3; the files of the run with `flume.skip_dry_cells` and of the run without are the same byte for byte |
| `weirs_level_np2` | at 2000 s each basin holds 96 m3 and the column `weir_w_hi` reads 32 m3 |
| `weirs_culvert_level_np2` | the same with a culvert of `flume.culverts.*` between the cells (7, 3) and (8, 3), on the two sides of the weir: each basin holds 96 m3; 30.309 m3 over the crest and 1.691 m3 through the barrel, 32 m3 together |
| `weirs_restart_np1`, `_np2` | a restart at step 500: plotfiles to the last bit, log and gauges byte for byte |
| `weirs_restart_np2_np3` | written on 2 ranks, restarted on 3: plotfiles to the last bit, log within 1e-14 |
| `weirs_crest_same_np2` | a crest table of one line at 1.5 m: the plotfiles and the log of `weirs_drain_np2` byte for byte |
| `weirs_crest_close_np1`, `_np3` | gate shut at 50 s: 5.1846 m3 against 5.2007 m3 of the law, largest departure 3.1e-3 of the volume (bound 0.01); no change from 50 s on |
| `weirs_crest_open_np2` | gate opened at 50 s: 0 before 50 s, 0.0047 m3 on the step that holds 50 s; 9.2208 m3 at 200 s against 9.2299 m3 (largest departure 1.6e-3); the gain on that step is 0.52 of the next |
| `weirs_crest_ramp_np2` | crest from 1.5 to 1.9 m over 100 s, linear: the flow stops at 41.3 s (the law: 41.2 s); 2.2449 m3 against 2.2512 m3 (largest departure 4.9e-3) |
| `weirs_crest_close_order1_np2` | the gate case at first order: the column changes on the step that holds 50 s and not after it |
| `weirs_crest_restart_np2`, `_np2_np3` | a restart at step 500 (30.6 s), before the gate opens: plotfiles to the last bit, log byte for byte on 2 ranks and within 1e-14 on 3 |
| `weirs_breach_table_np2` | the linear table of the breach: 9.3504 m3 at 200 s against 9.3593 m3 of the law, largest departure 1.6e-3 of the volume (bound 0.01) |
| `weirs_breach_time_np2` | the breach at 20 s: the plotfiles and the log of `weirs_breach_table_np2` byte for byte (double precision only: in single precision the 1.9 of the key and of the table differ in the last bits) |
| `weirs_breach_time_np1`, `_np3` | the breach at 20 s against the law, as the table run |
| `weirs_breach_trigger_hi_np1`, `_np2`, `_np3`, `_np4` | water beyond the weir: the breach starts at the end of step 792, 50.056 s, the first step to end at or after t* = 50 s (t* falls at 0.11 of the step); the same start line on every rank count |
| `weirs_breach_trigger_lo_np2` | the same with the water before the weir |
| `weirs_breach_trigger_at_start_np2` | a trigger head of 0.04 m, below the 0.05 m at the start: the breach starts at the end of step 1 (the head is read at the end of each step) |
| `weirs_breach_trigger_flow_np2` | discharge coefficient 0.5, water from 1.45 m: the trigger head of 0.03 m is reached at 90.697 s (step 1398), and 30.4 m3 cross by 150 s; the same deck with `breach.time` at that time gives the plotfiles and the log byte for byte |
| `weirs_breach_late_np2` | the drain deck with a breach at 40 s from 1.5 to 1.2 m over 10 s: 27.0199 m3 at 200 s against 27.0441 m3 of the law (`crest_breach_late.txt`), largest departure 2.5e-3 |
| `weirs_breach_late_restart_np2` | the drain deck without the breach to step 500 (30.6 s), restarted with it: the plotfiles of `weirs_breach_late_np2` to the last bit, the log byte for byte |
| `weirs_breach_restart_600_np2`, `_600_np2_np3`, `_900_np2`, `_900_np2_np3` | restarts at step 600 (37.6 s, before the start) and step 900 (56.4 s, after it): plotfiles to the last bit, log byte for byte on 2 ranks and within 1e-14 on 3 |
| `abort_weirs_restart_moved`, `_none` | a restart with a weir on other faces, or without the weirs, stops |
| `abort_weirs_breach_restart_other`, `_crest`, `_none`, `_new` | a restart with another trigger head or crest, without the breach on a head, or with one the checkpoint lacks, stops (a breach at a time keeps nothing and may be added or changed) |
| `abort_weirs_*` (the other 54 tests) | each malformed input stops the run with a message naming the key |

In single precision the columns of the runs that come level also allow for
the water the rounding of the depths drops: once the basins are level, a
change of a depth below its rounding is lost from the state but counted in
the column. The allowance is the steps times the faces of the line times
2^-23 times the largest depth times the cell area (one ulp per step;
`float_drift` in `check_weirs.py`).

The drain results are not to round-off because a weir reads the level of
the cells beside it, where its own water holds a drawdown, and leaves out
the velocity of the water that approaches it
(`Docs/sphinx_doc/theory/Weirs.rst`, Limitations). The departure depends on
the weir, the grid and the order of the scheme, so the bounds hold for the
decks as they are. The one-step tests pin the law itself to 1e-12. The
numbers are what the runs give in double precision, not the bounds the
checks use (`WeirsTests.cmake`).

`weirs_step_film_np1` is defined in double precision only: its 5e-7 m of
water over a bed at 0.5 m is not a single-precision number.

## CTest

`weirs_step_free_np1`, `weirs_step_free_np2`, `weirs_step_drowned_np1`,
`weirs_step_drowned_np2`, `weirs_step_up_np1`, `weirs_step_up_np2`,
`weirs_step_drowned_up_np1`, `weirs_step_drowned_up_np2`,
`weirs_step_dry_np1`, `weirs_step_dry_np2`, `weirs_step_quarter_np1`,
`weirs_step_quarter_np2`, `weirs_step_quarter_corner_np1`,
`weirs_step_quarter_corner_np2`, `weirs_step_under_np1`, `weirs_step_level_np1`,
`weirs_step_step_np1`, `weirs_step_step_np2`,
`weirs_step_step_drowned_np1`, `weirs_step_step_drowned_np2`,
`weirs_step_film_np1`, `weirs_step_y_np1`, `weirs_step_y_np3`,
`weirs_step_centre_np1`, `weirs_step_inside_np1`, `weirs_step_inside_np2`, `weirs_step_near_9_7_np1`,
`weirs_step_near_10_3_np1`,
`weirs_stream_np1`,
`weirs_stream_np3`, `weirs_rest_under_order1_np1`,
`weirs_rest_under_order1_np3`, `weirs_rest_under_order2_np1`,
`weirs_rest_under_order2_np3`, `weirs_rest_wall_order1_np1`,
`weirs_rest_wall_order1_np3`, `weirs_rest_wall_order2_np1`,
`weirs_rest_wall_order2_np3`, `weirs_rest_cross_order1_np1`,
`weirs_rest_cross_order1_np3`, `weirs_rest_cross_order2_np1`,
`weirs_rest_cross_order2_np3`, `weirs_rest_cross_cfl1_np2`,
`weirs_rest_stair_order1_np1`, `weirs_rest_stair_order1_np3`,
`weirs_rest_stair_order2_np1`, `weirs_rest_stair_order2_np3`,
`weirs_rest_stair_cfl1_np2`, `weirs_drain_np1`, `weirs_drain_np2`,
`weirs_drain_np3`, `weirs_drain_order1_np2`, `weirs_drain_dry_np3`,
`weirs_drain_dry_np3_all`, `weirs_level_np2`, `weirs_culvert_level_np2`,
`weirs_restart_np1`,
`weirs_restart_np2`, `weirs_restart_np2_np3`, `weirs_crest_same_np2`,
`weirs_crest_close_np1`, `weirs_crest_close_np3`,
`weirs_crest_close_order1_np2`, `weirs_crest_open_np2`,
`weirs_crest_ramp_np2`, `weirs_crest_restart_np2`,
`weirs_crest_restart_np2_np3`, `weirs_breach_table_np2`,
`weirs_breach_time_np1`, `weirs_breach_time_np2`, `weirs_breach_time_np3`,
`weirs_breach_trigger_hi_np1`, `weirs_breach_trigger_hi_np2`,
`weirs_breach_trigger_hi_np3`, `weirs_breach_trigger_hi_np4`,
`weirs_breach_trigger_lo_np2`, `weirs_breach_trigger_at_start_np2`,
`weirs_breach_restart_600_np2`, `weirs_breach_restart_600_np2_np3`,
`weirs_breach_restart_900_np2`, `weirs_breach_restart_900_np2_np3`,
`weirs_breach_trigger_flow_np2`, `weirs_breach_late_np2`,
`weirs_breach_late_restart_np2`,
`abort_weirs_breach_restart_other`, `abort_weirs_breach_restart_crest`,
`abort_weirs_breach_restart_none`,
`abort_weirs_breach_restart_new`, `abort_weirs_restart_moved`,
`abort_weirs_restart_none`, `abort_weirs_name`, `abort_weirs_name_twice`,
`abort_weirs_name_lo`, `abort_weirs_name_hi`, `abort_weirs_missing_start`,
`abort_weirs_missing_end`, `abort_weirs_missing_crest`,
`abort_weirs_missing_coefficient`, `abort_weirs_start_count`,
`abort_weirs_end_count`, `abort_weirs_start_not_finite`,
`abort_weirs_end_not_finite`, `abort_weirs_start_outside`,
`abort_weirs_end_outside`, `abort_weirs_same_point`, `abort_weirs_oblique`,
`abort_weirs_crest_not_finite`, `abort_weirs_crest_count`,
`abort_weirs_coefficient_zero`, `abort_weirs_coefficient_negative`,
`abort_weirs_coefficient_above`, `abort_weirs_coefficient_not_finite`,
`abort_weirs_edge_low`, `abort_weirs_edge_high`, `abort_weirs_midway`, `abort_weirs_no_face`,
`abort_weirs_shared_face`, `abort_weirs_beside`, `abort_weirs_building_high`,
`abort_weirs_building_low`, `abort_weirs_crest_below_bed`,
`abort_weirs_pressure_gradient`, `abort_weirs_pressure_grids`,
`abort_weirs_crest_and_file`, `abort_weirs_interpolation_value`,
`abort_weirs_interpolation_count`, `abort_weirs_interpolation_no_file`,
`abort_weirs_crest_file_missing`, `abort_weirs_crest_file_order`,
`abort_weirs_crest_file_below_bed`, `abort_weirs_unlisted`,
`abort_weirs_unknown_key`, `abort_weirs_no_names`, `abort_weirs_breach_both`,
`abort_weirs_breach_time`, `abort_weirs_breach_trigger_head`,
`abort_weirs_breach_missing_base`, `abort_weirs_breach_missing_duration`,
`abort_weirs_breach_duration`, `abort_weirs_breach_base_crest`,
`abort_weirs_breach_base_bed`, `abort_weirs_breach_crest_file`,
`abort_weirs_breach_base_alone`, `abort_weirs_breach_duration_alone`.
