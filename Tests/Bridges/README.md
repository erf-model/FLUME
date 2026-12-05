# Bridges: an opening under a deck on a line of cell faces

## Purpose

Check the bridges of `flume.bridges.*`: a line of cell faces along x or
along y under a deck, from the low chord to the high chord. While the water
is below the low chord the faces keep the flux of the scheme, bit for bit.
Above it the flux is blended with the law of the bridge, with the weight
`w = min(max((H - D) / (D / 2), 0), 1)`. The law is the discharge through
the opening, `q = C_O y sqrt(2 g (H - max(T, y)))`,
`y = min(max(T, 2 H / 3), D)`, plus the discharge over the deck as a weir
with its crest at the high chord. Two basins on the two sides of a bridge,
each with still water at its own level, check one step in each case of the
law (critical flow under the deck with the weight halfway, a full opening
with a free outlet, both directions, a drowned opening, water over the
deck, a bed that steps at the bridge, the bridge across y, water that
moves in both basins), the limit of a stage, a bridge the water does not
reach, water at rest above the deck and halfway up the blend, and two basins that
come level, with and without a weir of `flume.weirs.*` (#46) on the same
grid line. Further tests pin restarts on the same and another rank count
while the bridge flows, and that every malformed input stops the run with a
message naming the key. The model is in
`Docs/sphinx_doc/theory/Bridges.rst` and the inputs in
`Docs/sphinx_doc/Inputs.rst`.

## Files

| File | What it is |
| --- | --- |
| `inputs_basins` | 16 x 8 cells of 1 m in 8 boxes, walls on every side, still water at one level for x < 8 m (`flume.init.surface_elevation`) and another beyond (`flume.init.dam_surface_elevation`), second order, to 200 s. Gauges `low` and `high`. The bed, the two levels and the bridges are given on the command line. |
| `bed_step.asc` | A bed at 0 m for x < 8 m and at 0.5 m beyond. |
| `buildings_block.asc` | A building of 3 m on cell (8, 3), for the abort test of a bridge beside a building cell. |
| `../Surge/storm.txt` | A surge file of `Tests/Surge` whose pressure varies, for the abort test of a bridge with it. |
| `pressure_flat.txt`, `pressure_flat.asc` | A uniform air pressure of 101325 Pa over the basins (`flume.surge.pressure_grids`, #45), for the abort test of a bridge with pressure grids. |
| `check_bridges.py` | `step`: the plotfiles at steps 0 and 1 against the run without the bridge and the law, evaluated in the script from the plotfile at step 0; with `--across y` the plotfiles are read with x and y swapped; with `--moving` the cells of the line are predicted from the flux of the scheme that the run without the bridge gives in a row away from the walls (first order, flat bed, each basin uniform), for water that moves; with `--expect-q` and `--expect-w` the law and its weight are also compared with numbers worked out by hand, and with `--expect-limit` the limit that acts is checked. `same`: every plotfile of the run and of the run without the bridge, byte for byte. `rest`: every plotfile holds the depths of the first one and no discharge. `volumes`: the water of the two basins at the last plotfile and the last value of the column `bridge_<name>_hi` against given volumes; with `--sum`, the last values of the named columns together against a volume. Every mode but `same` checks that the two columns of each bridge sum to 0 on every line and that no depth is below 0. |
| `BridgesTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The water balance of every run is checked by `Tests/check_balance.py` and
the restarts by `Tests/Restart/check_restart.py`.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The decks and the beds are
synthetic, written for these tests. The closed forms follow from the laws
of the docs and the areas of the basins; no reference is used.

## How to run

From the build directory:

```bash
ctest -R bridges --output-on-failure
```

By hand, from an empty directory, the case `blend` (the run without the
bridge in `ref`, the run with it in `run`):

```bash
mkdir ref run
```

```bash
cd ref && <build>/flume <repo>/Tests/Bridges/inputs_basins flume.bed.elevation=0 flume.init.surface_elevation=1 flume.init.dam_surface_elevation=2 flume.order=1 flume.max_step=1 flume.plot_int=1 && cd ..
```

```bash
cd run && <build>/flume <repo>/Tests/Bridges/inputs_basins flume.bed.elevation=0 flume.init.surface_elevation=1 flume.init.dam_surface_elevation=2 flume.order=1 flume.max_step=1 flume.plot_int=1 flume.bridges.names=b "flume.bridges.b.start=8 0" "flume.bridges.b.end=8 8" flume.bridges.b.low_chord=1.6 flume.bridges.b.high_chord=3 flume.bridges.b.opening_coefficient=0.4 flume.bridges.b.deck_coefficient=1
```

```bash
python3 <repo>/Tests/Bridges/check_bridges.py basins step ../ref --name b --low-chord 1.6 --high-chord 3 --opening 0.4 --deck 1 --expect-q 1.928868407 --expect-w 0.5 --expect-limit none
```

## Expected Results

| Test | Result |
| --- | --- |
| `bridges_step_blend_np1`, `_np2` | low chord 1.6 m, levels 1 and 2 m, C_O = 0.4: w = 0.5, critical flow under the deck, 1.928869 m2/s from the law; the cells beside the bridge and the columns to 1e-12, the other cells as without the bridge |
| `bridges_step_pressure_`, `_up_` | low chord 1 m, levels 0.5 and 2 m: w = 1, a full opening with a free outlet, 1.771779 m2/s, towards lower and towards higher x |
| `bridges_step_drowned_np1`, `_np2` | a full opening under water at both ends, C_O = 0.2, T = 1.6 m: 0.560286 m2/s |
| `bridges_step_deck_np1`, `_np2` | high chord 1.5 m: the full opening with C_O = 0.3 plus the deck as a free weir with C_W = 0.8, 1.811051 m2/s |
| `bridges_step_step_np1`, `_np2` | a bed that steps by 0.5 m at the bridge, low chord 1.5 m: 1.252837 m2/s |
| `bridges_step_blend_y_np2`, `bridges_step_deck_y_np2` | the cases blend and deck with the domain 8 x 16 cells and the bridge on y = 8 m |
| `bridges_step_moving_x_np2`, `_y_np2` | the case blend with 0.3 m/s across and 0.2 m/s along the bridge in the low basin, -0.4 and 0.25 m/s in the high one: every component of the cells of the line to 1e-12, the law carrying the velocity of the high basin; the column reads -0.9556561782 m3 |
| `bridges_step_quarter_np1` | levels 1.9 and 2 m, C_O = 1, step 0.05644 s: the law gives 1.4007 m2/s and the limit of a stage 0.4429 m2/s; a quarter of the difference moves, and the cells hold 1.975 and 1.925 m |
| `bridges_step_quarter_corner_np2` | the same with a second bridge v along y = 4 m from x = 8 m, low chord 10 m: the cells (8, 3) and (8, 4) have two bridge faces, and their faces of b move half of the others; the column reads 0.175 m3 |
| `bridges_touch_np2` | low chord at the higher level: w = 0, the files are those of the run without the bridge, byte for byte |
| `bridges_high_deck_np3` | the dam break for 20 s at second order with the low chord at 10 m: every plotfile is that of the run without the bridge, byte for byte |
| `bridges_rest_order1_np1` ... `_order2_np3` (4 tests) | water at 3 m over the bed step and above the deck, 200 steps: largest change of depth 9e-16 m, largest discharge 5.4e-15 m2/s, largest bridge column 2.3e-13 m3 |
| `bridges_rest_blend_order1_np3`, `_order2_np3` | water at 1.75 m over the bed step, low chord 1.5 m, so w = 0.5: the depths do not change, largest discharge 2.2e-17 m2/s, largest column 3.7e-16 m3 |
| `bridges_level_np2`, `_np3` | at 2000 s each basin holds 96 m3 and the column `bridge_b_hi` reads 32 m3; this checks conservation, not the law |
| `bridges_weir_level_np2` | the same with a weir w from y = 0 to 4 m and the bridge beyond: 2.063 m3 over the weir and 29.937 m3 through the bridge, 32 m3 together; the sum is pinned, not the split |
| `bridges_restart_np2` | a restart at step 500: plotfiles to the last bit, log and gauges byte for byte |
| `bridges_restart_np2_np3` | written on 2 ranks, restarted on 3: plotfiles to the last bit, log within 1e-14 |
| `abort_bridges_restart_moved`, `_none` | a restart with a bridge on other faces, or without the bridges, stops |
| `abort_bridges_*` (the other 38 tests) | each malformed input stops the run with a message naming the key |

The one-step tests pin the cells beside the bridge to 1e-12 of the largest
depth, and the discharge of the law and its weight to 1e-6 of its value and
to 1e-9, against the numbers in `BridgesTests.cmake` worked out by hand. The
numbers above are what the runs give in double precision, not the bounds
the checks use. In single precision the cells are checked to 1e-5, and the
columns of the runs that come level also allow for the water the rounding
of the depths drops: once the basins are level, a change of a depth below
its rounding is lost from the state but counted in the column. The
allowance is the steps times the faces of the line times 2^-23 times the
largest depth times the cell area (one ulp per step; `float_drift` in
`check_bridges.py`), 0.059 m3 here, against a drift of 0.012 m3.

## CTest

`bridges_step_blend_np1`, `bridges_step_blend_np2`,
`bridges_step_pressure_np1`, `bridges_step_pressure_np2`,
`bridges_step_up_np1`, `bridges_step_drowned_np1`,
`bridges_step_drowned_np2`, `bridges_step_deck_np1`, `bridges_step_deck_np2`,
`bridges_step_quarter_np1`, `bridges_step_step_np1`, `bridges_step_step_np2`,
`bridges_step_quarter_corner_np2`, `bridges_step_blend_y_np2`,
`bridges_step_deck_y_np2`, `bridges_step_moving_x_np2`,
`bridges_step_moving_y_np2`, `bridges_touch_np2`,
`bridges_high_deck_np3`, each with its run without the bridge
(`<name>_ref`); `bridges_rest_order1_np1`, `bridges_rest_order1_np3`,
`bridges_rest_order2_np1`, `bridges_rest_order2_np3`,
`bridges_rest_blend_order1_np3`, `bridges_rest_blend_order2_np3`, `bridges_level_np2`,
`bridges_level_np3`, `bridges_weir_level_np2`, `bridges_restart_np2`,
`bridges_restart_np2_np3`, `abort_bridges_restart_moved`,
`abort_bridges_restart_none`, `abort_bridges_name`,
`abort_bridges_name_twice`, `abort_bridges_name_lo`, `abort_bridges_name_hi`,
`abort_bridges_missing_start`, `abort_bridges_missing_end`,
`abort_bridges_missing_low_chord`, `abort_bridges_missing_high_chord`,
`abort_bridges_missing_opening`, `abort_bridges_missing_deck`,
`abort_bridges_start_not_finite`, `abort_bridges_end_outside`,
`abort_bridges_start_outside`, `abort_bridges_same_point`,
`abort_bridges_oblique`, `abort_bridges_low_chord_not_finite`,
`abort_bridges_high_below_low`, `abort_bridges_high_chord_not_finite`,
`abort_bridges_opening_zero`, `abort_bridges_opening_above`,
`abort_bridges_deck_zero`, `abort_bridges_deck_above`, `abort_bridges_edge`,
`abort_bridges_midway`, `abort_bridges_no_face`,
`abort_bridges_shared_face`, `abort_bridges_beside`,
`abort_bridges_weir_face`, `abort_bridges_weir_cross`,
`abort_bridges_weir_beside`, `abort_bridges_building`,
`abort_bridges_low_chord_at_bed`, `abort_bridges_pressure_gradient`,
`abort_bridges_pressure_grids`, `abort_bridges_surge_file`, `abort_bridges_unlisted`,
`abort_bridges_unknown_key`, `abort_bridges_no_names`.
