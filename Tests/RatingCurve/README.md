# Normal-depth and rating-curve outflow tests

## Purpose

Check the boundary segments of type `normal_depth`
(`flume.bc.<name>.type = normal_depth`, with `flume.bc.<name>.slope`) and
`rating_curve` (`flume.bc.<name>.type = rating_curve`, with
`flume.bc.<name>.file`). Through both, water leaves by a law that ties the
discharge to the depth at the side: Manning's law of uniform flow on a given
slope, or a curve of surface elevation against discharge.

The tests check that uniform flow down a channel passes a `normal_depth`
segment of the bed slope without change, on each of the four sides, from a
wet and from a dry start, in tranquil and in fast flow; that the law takes
the Manning coefficient of each boundary cell; that an outlet slope steeper
or milder than the bed gives the drawdown and the backwater curve of
gradually varied flow; that a `rating_curve` segment over a section with a
cross slope passes the discharge of the curve and shares it among its faces
by depth; that a basin draining through a curve follows the closed form in
time; that water below the first elevation of a curve stays at rest, and
still water at that elevation lets nothing out; that the velocity along the
side leaves with the water and does not enter where no water does; that
the state outside bounds the time step; that no water enters while a front
arrives at a dry segment; that the run stops when the water
rises above the last elevation of the curve; that a restart continues the
run to the last bit; and that every malformed input or file stops the run
with a message naming the key. The model is in
`Docs/sphinx_doc/theory/Boundaries.rst` (Normal depth and rating curve), the
inputs in `Docs/sphinx_doc/Inputs.rst` (Boundaries) and the numbers in
`Docs/sphinx_doc/Verification.rst` (Normal depth and rating curve).

## Files

| File | What it is |
| --- | --- |
| `check_restart_balance.py` | For a restart with another segment type: checks the columns of its water balance and that segment columns never fall, and joins the log to that of the first run so that the balance check of every test covers the whole run. |
| `check_rating.py` | Reads the last plotfile and `water_balance.txt` of a run and compares them with a closed form: uniform flow (`--mode uniform`), the profile of gradually varied flow (`profile`), a basin that drains through a curve (`pool`) or a side that passes nothing (`closed`). Its docstring gives each formula. It imports `Tests/check_dam_break.py` and `Tests/Stage/check_stage.py`. |
| `check_shift.py` | Compares two runs that differ only in the velocity along y of their initial state: the depth and the discharge along x must agree to the last bit and the discharge along y must differ by that velocity times the depth. It imports `Tests/check_dam_break.py`. |
| `inputs_channel` | 200 x 2 cells over 200 x 2 m, periodic across, a bed that falls by 1 mm per metre, Manning 0.03, uniform flow of 1 m2/s at the start (depth 0.96888616 m), a `discharge` segment `in` on xlo and a `normal_depth` segment `out` of slope 0.001 on xhi, second order, to 600 s. |
| `inputs_channel_dry` | The same channel from a dry bed, to 1200 s. |
| `inputs_lanes` | Two lanes of 1 m between walls, Manning 0.03 in one and 0.06 in the other (`manning_lanes.asc`), 1 m2/s and 0.5 m2/s in, one `normal_depth` segment over both. |
| `inputs_section` | 100 x 2 cells of 1 m, a bed that rises by 0.2 m per metre across the channel and is level along it, a surface at 1 m (depths 0.9 m and 0.7 m), 1 m/s along the channel, two `discharge` segments in and a `rating_curve` segment `out` on xhi. |
| `inputs_pool` | 20 x 20 cells over 20 x 20 m in boxes of 8, a bed that rises by 5 cm per metre along the side, still water at 1 m, a `rating_curve` segment `out` on xhi, to 600 s. |
| `inputs_pool_outflow`, `inputs_channel_curve` | The basin with an `outflow` segment and the channel with a `rating_curve` segment (`curve_channel.txt`), for the restarts with another type. |
| `inputs_shear` | 40 x 4 cells of 1 m, periodic in y, flat and without friction, 1 m of water towards a `rating_curve` segment on xhi, a dam at 30 m that changes only the velocity along y (the velocities, 0.5 m/s along x and the ones along y, are set by the tests), `flume.max_dt = 0.02`, to 30 s. |
| `inputs_shear_front` | 50 x 4 cells of 1 m by 10 m, periodic in y, flat and without friction, a dry-bed dam break from 1 m at 25 m towards `curve_shut.txt` on xhi (the velocity along y is set by the tests), `flume.max_dt = 0.004`, to 10 s. |
| `inputs_fall` | 200 x 2 cells of 1 m by 4 m, 1 m of still water, a `rating_curve` segment on xlo, one step. |
| `inputs_friction_map` | 8 x 8 cells, a `normal_depth` segment on xlo from 0 to 5 m, five steps. |
| `inflow_2.txt`, `inflow_1.txt`, `inflow_05.txt`, `inflow_09.txt`, `inflow_07.txt`, `inflow_12.txt` | Hydrographs of one line: 2, 1, 0.5, 0.9, 0.7 and 1.2 m3/s. |
| `curve_section.txt` | 0 m3/s at 0.2 m, 1.6 m3/s at 1 m, 6 m3/s at 2 m. |
| `curve_pool.txt` | 0 m3/s at 0.5 m, 0.02 at 0.6 m, 0.2 at 0.8 m, 0.5 at 1.2 m. |
| `curve_shear.txt` | 0 m3/s at 0 m, 2 m3/s at 1 m, 6 m3/s at 2 m: the discharge of `inputs_shear` at its depth. |
| `curve_flat.txt` | 0 m3/s at 0.5 m, 4 m3/s at 1.5 m; for the abort tests. |
| `curve_fall.txt` | 0 m3/s at 0 m, 1000 m3/s at 2 m: more than the critical flow, so the water falls freely. |
| `curve_high.txt` | 0 m3/s at 2 m, 5 m3/s at 3 m: the first elevation is above the water. |
| `curve_shut.txt` | 0 m3/s at 0.2 m, 1 l/s at 3 m: nearly closed. |
| `curve_step.txt` | Nearly level from 0.3 m to 1 m: the discharge of the lower face of `inputs_section` falls as the level rises, and the run prints a note. |
| `curve_channel.txt` | 0 m3/s at 9.8 m, 2 m3/s at 10.77 m, 20 m3/s at 13 m: for the outlet of `inputs_channel`, in the restart with another type. |
| `manning_lanes.asc` | Manning 0.03 in the lower lane and 0.06 in the upper. |
| `manning_zero.asc` | Manning 0.03 over 8 x 8 cells but 0 in three xlo cells of the top rows. |
| `bad/` | Malformed curves, one fault each: one line, no line, a first discharge above 0, a discharge that falls, every discharge 0, an elevation that repeats, a discharge below 0, an elevation beyond 1e5 m, a line of one number, a discharge that is not a number. |
| `RatingCurveTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

## Data and acknowledgements

Every curve, hydrograph and raster is synthetic, written for these tests. No
external data are used or redistributed, and nothing needs to be downloaded.

## How to run

From the build directory:

```bash
ctest -R "normal_depth|rating_curve" --output-on-failure
```

By hand, from an empty directory (`flume.bc.<name>.file` takes an absolute
path, or a path relative to the directory the run starts in):

```bash
mpiexec -n 3 <build>/flume <repo>/Tests/RatingCurve/inputs_channel \
    flume.bc.in.file=<repo>/Tests/RatingCurve/inflow_2.txt flume.plot_file=chan
python3 <repo>/Tests/RatingCurve/check_rating.py chan --segment out --mode uniform \
    --depth 0.9688861611972635 --unit-discharge 1 --rtol 3e-3
```

```bash
mpiexec -n 2 <build>/flume <repo>/Tests/RatingCurve/inputs_pool \
    flume.bc.out.file=<repo>/Tests/RatingCurve/curve_pool.txt flume.plot_file=pool
python3 <repo>/Tests/RatingCurve/check_rating.py pool --segment out --mode pool \
    --curve <repo>/Tests/RatingCurve/curve_pool.txt --rtol 3.5e-3
```

## Expected Results

Double precision. Depths and discharges are relative to the closed form;
the pool volume is relative to the volume that leaves in the run.

| Run | Order 1 | Order 2 |
| --- | --- | --- |
| Uniform flow, slope 0.001, 1 m2/s: depth, discharge (each side) | 8.9e-4, 1.0e-3 | 7.7e-4, 7.2e-4 |
| From a dry bed, 1200 s: depth, discharge | not run | within 3e-3 |
| Fast uniform flow, slope 0.02, cells up to 150 m from the side | within 1e-2 | within 4e-2 |
| Two lanes, Manning 0.03 and 0.06: depth, discharge | not run | 8.6e-4, 3.5e-3 |
| Drawdown, outlet slope 0.004: depth | not run | 2.3e-3 |
| Backwater, outlet slope 0.00025, 2400 s: depth | not run | 4.0e-4 |
| Section under its curve: depth and discharge | 2.2e-13 | 2.2e-13 |
| Section from 1.2 m of still water, 1500 s | not run | 9e-8 |
| Pool, 1 m cells: stored volume | 3.8e-4 | 2.2e-3 |
| Pool, 0.5 m cells: stored volume | not run | 1.1e-3 |
| Still water below the curve, 200 steps: volume out | within 3e-16 m3 | the same |
| Flow at 1 m/s towards a curve that starts above it, 20 s: volume out over volume stored | below 1e-19 | below 1e-19 |
| The same towards a curve of 1 l/s at 3 m, 20 s: volume out over volume stored; steps on which `out_out` falls | 3.9e-5; 0 of 309 | 4.4e-5; 0 of 309 |
| Still water at the first elevation, 519 steps: volume out | not run | within 4 eps of the stored volume |
| Velocity along the side shifted by 1 m/s: discharge along y against the shift | not run (shear); 1.6e-5 (front) | 2.3e-15 (shear); 1.8e-5 (front) |
| First step with a free fall on xlo | 0.10642514280235015 s | not run |

The restart tests give every plotfile of the pool run and of the channel
run to the last bit, on the same ranks and on another number.

Known limits, described in the theory page. The law holds the level of
the boundary cell, half a cell up the slope from the face, so the level at
the side is half a bed step too high: in uniform flow at 1 m cells and a
slope of 0.001 the depth departs from Manning's law by up to 8.9e-4
(order 1) and 7.7e-4 (order 2), and the offset halves with the cell size. At second order the discharge passed in a transient differs
from the curve by a term proportional to the cell size (the pool rows). In
fast flow at second order the depth beside the side departs by up to
2.3 % from uniform flow (about 3 % over the bed of the boundary cell,
whatever the type of the segment), and the inflow
end of the fast channel enters at the critical depth; the fast test
therefore compares the cells up to 150 m from the side with a wider
tolerance.

## CTest

| Tests | What they check |
| --- | --- |
| `normal_depth_uniform_order{1,2}`, `_xlo`, `_yhi`, `_ylo` | Uniform flow through the segment, 3 ranks, each side. |
| `normal_depth_dry_start` | The same state from a dry bed; `out_out` never falls while the front arrives. |
| `normal_depth_supercritical_order{1,2}` | Fast uniform flow: the law does not act. |
| `normal_depth_manning_map` | The law takes the Manning coefficient of each boundary cell. |
| `normal_depth_drawdown`, `normal_depth_backwater` | The profile of gradually varied flow above an outlet slope steeper or milder than the bed. |
| `rating_curve_section_order{1,2}`, `_serial` | A section with two depths under its curve: steady to round-off, the faces sharing the discharge by depth. |
| `rating_curve_section_settle` | The same state reached from still water at another level. |
| `rating_curve_pool_order1`, `_order2`, `_order2_fine`, `_serial` | A basin draining through a curve of three pieces: stored volume and `out_out` in time. |
| `rating_curve_rest_order{1,2}` | Still water below the first elevation over a rough bed stays at rest. |
| `rating_curve_closed_order{1,2}` | Water that runs at 1 m/s towards a segment whose curve starts above it meets a wall: `out_out` stays at 0. |
| `rating_curve_nearly_closed_order{1,2}` | The same water under a curve that passes 1 l/s at 3 m: `out_out`, written every step, never falls, and less than 1e-4 of the stored volume leaves. |
| `rating_curve_still_at_first_elevation` | Still water at the first elevation of `curve_pool.txt` (0.5 m), order 2: `out_out` stays within 4 machine epsilons of the stored volume on every step (round-off motion lets 2.2e-16 of it out on builds without fused multiply-adds). |
| `rating_curve_shear_reference`, `rating_curve_shear` | A shear layer leaves through the curve: `check_shift.py` against the run with 1 m/s less along y, to 4096 epsilons. |
| `rating_curve_front_reference_order{1,2}`, `rating_curve_front_order{1,2}` | A dry-bed dam break reaches a nearly closed curve: `check_shift.py` to 1e-4 (cells at or below the dry depth hold no discharge). The first runs check their water balance. |
| `rating_curve_falling_share` | A curve under which the discharge of a face falls as the level rises: the note at the start, with its range of levels; the section tests print none. |
| `rating_curve_step` | The state outside a free fall bounds the first step. |
| `abort_rating_curve_above_top`, `_critical` | The run stops when the level at which the curve is read rises above the last elevation: the level it holds, or the critical level of a free fall. |
| `rating_curve_restart_*`, `normal_depth_restart_*` | Restart to the last bit, on 2 ranks and from 2 ranks to 1; a segment with another range stops the restart; a restart with another type (`_as_outflow`, `_as_rating_curve`) runs and closes its balance. |
| `abort_normal_depth_*`, `abort_rating_curve_*` | Each key and each fault of a curve file stops the run with its message. |
| `normal_depth_cells_with_friction` | Cells without friction outside the segment do not stop the run. |
| `dry_cells_normal_depth_order{1,2}`, `dry_cells_rating_curve_order{1,2}` (each with `_all`) | Pairs of `Tests/DryCells`: with and without `flume.skip_dry_cells` the plotfiles and the log are the same byte for byte, with dry cells on the segment. |
