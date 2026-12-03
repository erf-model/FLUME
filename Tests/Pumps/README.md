# Pumps: water moved from one point to another

## Purpose

Check the pumps of `flume.pumps.*`: water taken from the cell of an intake
and returned to the cell of an outlet, or removed from the domain, at a
fixed rate or at the rate of a curve against the level difference, and
optionally switched by on and off levels at the intake. Two basins joined
by a pump check the volumes moved against closed forms: a fixed rate, a
curve that falls to its shut-off head, a curve whose last discharge is
held, on and off switching times, a pump that asks for more than its basin
holds, two pumps in a chain, and a pump out of service over given times
(`flume.pumps.<name>.outage`). One step in a uniform stream checks what
the pump does to the discharge of its two cells, and the time step.
Further tests pin restarts on the same and another rank count with the
pump on, and that every malformed input stops the run with a message
naming the key. The model is in `Docs/sphinx_doc/theory/SourceTerms.rst`
(Pumps) and the inputs in `Docs/sphinx_doc/Inputs.rst`.

## Files

| File | What it is |
| --- | --- |
| `inputs_basins` | 16 x 8 cells of 1 m in 8 boxes, walls on every side, still water at the level 2 m, to 200 s. Gauges `low` and `high`. The bed and the pumps are given on the command line. |
| `bed_basins.asc` | The bed of `inputs_basins`: a low basin of 72 m2 at 0 m (columns 0 to 8), a ridge at 8 m (columns 9 and 10) and a high basin of 40 m2 at 1 m (columns 11 to 15). With water at 2 m: 144 m3 and 40 m3. |
| `buildings_block.asc` | Buildings of 3 m on cells (4, 4), (5, 4), (4, 5), (5, 5) and (13, 2), for the abort tests of a pump in a building cell. |
| `make_bed.py` | Writes `bed_basins.asc` and `buildings_block.asc`. |
| `inputs_stream` | 8 x 8 cells of 1 m in 4 boxes, periodic, flat bed, water 1 m deep moving at 1 m/s in x, one step. |
| `curve_linear.txt` | 0.05 m3/s at no lift, a straight line to 0 at 1 m (the shut-off head), in two pieces. |
| `curve_constant.txt` | One entry: 0.05 m3/s at any level difference. |
| `curve_floor.txt` | 0.05 m3/s at no lift, a straight line to 0.02 m3/s at 0.5 m; 0.02 m3/s above that. |
| `hydrograph_feed.txt` | Steady 0.004 m3/s, the inflow of the switching tests. |
| `bad/curve_rising.txt`, `bad/curve_negative.txt`, `bad/curve_repeated.txt`, `bad/curve_empty.txt` | Curves with a discharge that rises, a discharge below 0, and a level difference given twice, and a file with no entry. |
| `check_pumps.py` | `volumes`: the water of the two basins at the last plotfile and the last values of the pump columns against given volumes; the ridge must be dry. `curve`: the level difference of the basins at every plotfile against `H_s (1 - exp(-Q_0 k t / H_s))`. `switch`: the time from each switch to the next, read from the column `pumped_<name>`, against the closed-form cycle. `restart`: runs a restart in the test directory, checks a line of its output, then the volumes. `dry`: a pump that empties its basin. `outage`: at every line of the water balance, the pump columns against the rate times the time in service (outside the spans of `--outage`), and the basins of the last plotfile. `stream`: the cells and the step of `inputs_stream` after one step. |
| `PumpsTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The water balance of every run is checked by `Tests/check_balance.py` and
the restarts by `Tests/Restart/check_restart.py`.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The decks, the beds, the
curves and the hydrograph are synthetic, written for these tests.

## How to run

From the build directory:

```bash
ctest -R pumps --output-on-failure
```

By hand, from an empty directory:

```bash
mpiexec -n 3 <build>/flume <repo>/Tests/Pumps/inputs_basins flume.bed.file=<repo>/Tests/Pumps/bed_basins.asc flume.pumps.names=p "flume.pumps.p.intake=2.5 3.5" "flume.pumps.p.outlet=13.5 5.5" flume.pumps.p.rate=0.05
```

```bash
python3 <repo>/Tests/Pumps/check_pumps.py basins volumes --low 134 --high 50 --pumped p=10 --returned p=10
```

```bash
mpiexec -n 2 <build>/flume <repo>/Tests/Pumps/inputs_stream flume.pumps.names=p "flume.pumps.p.intake=2.5 3.5" "flume.pumps.p.outlet=5.5 5.5" flume.pumps.p.rate=0.5
```

```bash
python3 <repo>/Tests/Pumps/check_pumps.py stream stream --pump p --rate 0.5 --intake 2 3 --outlet 5 5
```

## Expected Results

| Test | Result |
| --- | --- |
| `pumps_fixed_np1`, `_np3` | 0.05 m3/s for 200 s: both columns 10 m3 exactly; the basins 134 and 50 m3 within 9e-14 |
| `pumps_fixed_down_np2` | the same pump from the high basin to the low one: 154 and 30 m3 |
| `pumps_out_np1`, `_np2` | no outlet: the low basin 134 m3, the high one 40 m3, the column `pumped_p` alone, residual 0 |
| `pumps_rate_zero`, `pumps_dry_intake` | a rate of 0, and an intake on the dry ridge: nothing moves, both columns read 0 (not -0) on 1 and 2 ranks |
| `pumps_chain_np1`, `_np2` | pump `a` to a ridge cell, pump `b` from it out of the domain: 10 m3 in each column and at most 1e-12 m left in the ridge cell |
| `pumps_curve_np4` | the level difference within 8.1e-4 of the shut-off head of its closed form at five times to 1000 s (0.8563 m against 0.8569 m at 1000 s) |
| `pumps_curve_floor_np1`, `_np2` | 24.982 m3 by 1000 s; the closed form is 25.003 m3 |
| `pumps_curve_constant` | a curve of one entry, 0.05 m3/s: 10 m3, as the fixed rate |
| `pumps_switch_np1`, `_np2` | on at 900.1 and 2395.4 s, off at 1498.3 and 2993.6 s; the closed form is 900, 2400, 1500 and 3000 s; while on the column grows at 0.01 m3/s to round-off |
| `pumps_switch_bed_np2` | an intake on the bed at 1 m, on at 1.5 m, off at 1.2 m: on in the first step, off at 635.9 s after 31.79 m3 (32 m3 for a basin that stays level; 31.77 and 31.76 m3 with `flume.cfl` of 0.25 and 0.125) |
| `pumps_restart_np1`, `_np2`, `_np2_np3` | from step 20000, with the pump on: 7 plotfiles and 2 gauge files to the last bit; the log byte for byte on the same ranks and within 5.8e-16 of each column's scale on 3 |
| `pumps_restart_off_np2` | from step 40000, with the pump off between its two levels: the same |
| `pumps_restart_levels` | a pump of 0.05 m3/s in steps of 0.05 s, 5 m3 at step 2000; restarted with an on level of 3 m it is off: 5 m3 at 200 s |
| `abort_pumps_restart_moved`, `_outlet_moved`, `_no_outlet` | a restart with the intake or the outlet in another cell, or without the outlet, stops |
| `pumps_outage_np1`, `_np3` | out of service from 50 to 120 s: 6.5 m3 in both columns and 137.5 and 46.5 m3 in the basins; at each of the 366 lines the columns are 0.05 m3/s times the time in service within 8.9e-16 m3 |
| `pumps_outage_start_np1` | out of service from 0 to 50 s: the first step says so; 7.5 m3, the same at each line |
| `pumps_outage_two_np2` | no outlet, out of service from 20 to 40 s and from 100 to 150.5 s (neither on a step): 6.475 m3, the same at each line |
| `pumps_outage_switch_np2` | the pump of `pumps_switch` out of service from 800 to 1200 s: on at 900.1 s, inside the span, and the line says until when it is out of service; nothing moves until 1200 s, then 0.01 (t - 1200) m3 within 8.9e-16 m3 to 1980 s; off at 1998.1 s (closed form 2000 s) |
| `pumps_outage_restart_np2`, `_np2_np3` | from step 20000 (1099.4 s), out of service with the switch on: every plotfile and gauge file to the last bit on 2 and 3 ranks |
| `abort_pumps_outage_*` | an odd count, a value that is not finite or below 0, an empty span, overlapping spans: the run stops with a message naming the key |
| `pumps_runs_dry_np1`, `_np2` | 0.5 m3/s from a basin of 144 m3: the column is Q t before 150 s and 143.849 m3 at 600 s; no depth below 0 |
| `pumps_stream_np1`, `_np2` | step 0.05989311108787 s, the closed form to 13 digits; the intake cell 0.97005344 m at 1 m/s, the outlet cell 1.02994656 m with 1 m2/s; the other cells unchanged |
| `pumps_stream_empty_np1`, `_np2` | 5 m3/s from a cell that holds 0.1 m3, step 0.1677 s: the cell is left with no water and no discharge, the column reads 0.1 m3 |

The curve and switching results are not to round-off because a pump reads
the levels of its own two cells, where its own water holds a drawdown and
a mound of 0.15 to 0.3 of Q / (sqrt(g h) dx). This does not go to 0 with
the step (`Docs/sphinx_doc/theory/SourceTerms.rst`, Limitations). The numbers are
what the runs give in double precision, not the bounds the checks use
(`PumpsTests.cmake`).

## CTest

`pumps_fixed_np1`, `pumps_fixed_np3`, `pumps_fixed_down_np2`,
`pumps_out_np1`, `pumps_out_np2`, `pumps_rate_zero`, `pumps_dry_intake`,
`pumps_chain_np1`, `pumps_chain_np2`, `pumps_curve_np4`,
`pumps_curve_floor_np1`, `pumps_curve_floor_np2`, `pumps_curve_constant`,
`pumps_switch_np1`, `pumps_switch_np2`, `pumps_switch_bed_np2`,
`pumps_restart_np1`, `pumps_restart_np2`, `pumps_restart_np2_np3`,
`pumps_restart_off_np2`, `pumps_restart_levels`, `abort_pumps_restart_moved`,
`abort_pumps_restart_outlet_moved`, `abort_pumps_restart_no_outlet`,
`pumps_runs_dry_np1`, `pumps_runs_dry_np2`, `pumps_stream_np1`,
`pumps_stream_np2`, `pumps_stream_empty_np1`, `pumps_stream_empty_np2`,
`pumps_outage_np1`, `pumps_outage_np3`, `pumps_outage_start_np1`,
`pumps_outage_two_np2`,
`pumps_outage_switch_np2`, `pumps_outage_restart_np2`,
`pumps_outage_restart_np2_np3`, and the `abort_pumps_*` tests. They run on 1 to 4 ranks.
