# Drainage network tests

## Purpose

Check the drainage network of `flume.sewer.*`: the inlets of a name with
`flume.drains.<name>.node` send their water to a node of a pipe network
routed by EPA SWMM 5.2, and the water a full node cannot hold returns to the
node's surface cell. SWMM steps first, with the water the inlets took over
the step before; the surface steps land on the end of each SWMM step.

A closed basin drains through one inlet into a pipe that is too small. Per
SWMM step k the surface loses the volume C_k its inlet takes and gains the
overflow (I_k - Q_full) dT, where I_k dT = C_(k-1), so the basin loses

    -dV/dt = Q_full + dT dc/dt,

c the rate the inlet takes water at. The test pins this to 1e-5 of Q_full,
with Q_full from Manning's formula in SWMM's constants (the number
`Tests/SWMM` pins). A second network with two branches, a node that is not
on the surface, inlets of a list file and an inlet with no node checks the
volumes the run prints against the water balance and SWMM's report; the same
network routed by dynamic wave with a variable step checks that SWMM is
never given more water than the inlets took. Further tests check the independence of the ranks and boxes, a restart that replays
SWMM, and that every malformed input stops the run with a message naming
the key.

With `flume.sewer.exchange = head`, each outfall in the nodes file takes
the level of its cell as its stage and gives the cell the net flow of its
links, and an inlet drains its cell no lower than the head of its node. A
manhole is an SWMM orifice from its junction to an outfall at the rim, in
the junction's cell. Four cases check this: a lake at rest over a full
network must stay at rest; a junction that surcharges must empty onto its
cell by the orifice law C A sqrt(2 g dH), while its inlet takes nothing;
the same junction also overflowing; and a shallow lake draining into an
empty network, where the outfall asks its cell for more than it holds.
Further tests check the first time step, the ranks and boxes, the restart
and the log `sewer_exchange.txt`. The model is in
`Docs/sphinx_doc/theory/SourceTerms.rst`
(Drainage network) and the inputs in `Docs/sphinx_doc/Inputs.rst`.

## Files

| File | What it is |
| --- | --- |
| `check_sewer.py` | `first-step H NODES_FILE`: a one-step run from still water H deep; the step against the closed-form root of the rate-limited cubic, with the largest net outfall flow of a cell (from the first line of `sewer_exchange.txt`) over the cell area, to 1e-12 (1e-5 in single precision). `head`: with `flume.sewer.exchange = head`, the volumes the run prints against the water balance, the volume returned against the net volume out of the outfalls (`--flood`: above it by over 1 m3), and the log `sewer_exchange.txt` against that volume; `--rest ETA` holds every level and head within 5e-4 m of ETA and the volumes moved under 0.05 m3; `--drain` holds more than 1 m3 into the network through the outfalls; the volume not added to the node cells by the end counts in the balance. `--orifice C D` holds the flow of J1T to the orifice law within 1 % where dH > 0.6 D, more than 10 m3 out, and no water taken by the inlet once J1's head stays 0.01 m above its cell. `--inlet none` or `no-node` (`inputs_head_no_inlet`): no inlet couples the network, so nothing is taken into it and the inlet check of `--orifice` is left out; with `none` nothing drains, with `no-node` an inlet with no node drains more than 1 m3 of its cell. `head-restart REFERENCE`: a restarted run prints the volumes of the run in REFERENCE. `surcharge`: the loss of the basin over the windows between the times of `--windows` (default 600, 900, 1200, 1500 and 1790 s) against Q_full + dT dc/dt (`--rtol`, default 1e-5), dc/dt from the column `drained`, then `balance`. `balance`: the volumes of the network summary the run prints (`run.out`, kept by `Tests/run_case.py`) against `drained` and `sewer_return` of `water_balance.txt`, and against External Inflow and Flooding Loss of `sewer.rpt`, less half of the last SWMM step, which SWMM's report counts by half. It also requires that SWMM was never given more water than the inlets of a node took (the largest volume given ahead, which the run prints) and that the water waiting is about the inflow over a routing step. `--expect-lost` or `--no-lost` for the overflow of nodes not on the surface; `--all-coupled` when every inlet has a node; `--variable-step` leaves out the report checks (with a variable step the report's totals are not the run's volumes); `--restarted` keeps the log of a run restarted in a directory of its own as `water_balance_restarted.txt`, since it starts at the checkpoint. |
| `pipe.inp` | One circular pipe C1 (D = 0.3 m, L = 100 m, n = 0.013, drop 1 m) from junction J1 to a free outfall O1, kinematic wave, 5 s steps, 30 min; CMS units, no ponding. |
| `nodes_pipe.txt` | J1 in cell (24, 24). |
| `nodes_pipe_outfall.txt` | J1 in cell (24, 24) and the outfall O1 in cell (8, 24). |
| `inputs_surcharge` | 32 x 32 cells of 1 m in boxes of 16, closed and flat, still water 1 m deep, one inlet (P = 2 m, A = 0.1 m2) in cell (8, 8) into J1, to 1800 s. The tests give the network and nodes files. |
| `tree.inp` | J1 through a wide pipe C1 (D = 0.6 m) to J2, which drains through a narrow pipe C2 (D = 0.15 m) to O1; J3 through C3 (D = 0.3 m, L = 150 m) to O1. 10 min. |
| `tree_dynwave.inp` | The network of `tree.inp` routed by dynamic wave with a variable step (VARIABLE_STEP 0.75, steps of 0.5 to 5 s under a routing step of 5 s), C2 and C3 shortened to 12 m and 20 m to make the steps vary, and an outfall O2 for C3. |
| `nodes_tree.txt` | J1 in cell (16, 4) and J3 in cell (27, 27); J2 is not listed. |
| `inlets_tree.txt` | The three inlets of name `st`, into J3. |
| `inputs_tree` | The basin of `inputs_surcharge` with water 0.5 m deep: inlets `a` and `b` into J1, `st` into J3, `c` with no node, to 600 s. |
| `head_lake.inp` | J1 (invert -2 m, rim at the bed) through C1 (D = 0.5 m) rising 2 m to the outfall O1 at the bed, and the manhole orifice M1 of J1 (`BOTTOM`, offset 2 m, `Qcoeff` 0.167, `CIRCULAR` 0.5 m) to the outfall J1T at the rim. J1 starts 2.5 m deep, O1 and J1T at a fixed stage of 0.5 m. Dynamic wave, 1 s steps, 20 min. |
| `nodes_head_lake.txt` | J1 and J1T in cell (8, 24), O1 in cell (24, 24). |
| `inputs_head_lake` | The basin with still water 0.5 m deep, one inlet in cell (8, 8) into J1, `flume.sewer.exchange = head`, to 1200 s. |
| `head_geyser.inp` | J1 (invert -2 m, `MaxDepth` 2, `SurDepth` 10) with SWMM's own inflow rising to 0.3 m3/s, a pipe C1 too small for it to the free outfall O1, and the manhole orifice M1 of `head_lake.inp` to the free outfall J1T. Dynamic wave, 1 s steps, 10 min. |
| `head_geyser_flood.inp` | `head_geyser.inp` with a `SurDepth` of 1 m, so J1 also overflows. |
| `head_drain.inp` | `head_geyser.inp` with no inflow, J1T a free outfall at the bed, M1 with `Qcoeff` 0.6 and an opening of 1 m, and a SWMM step of 5 s, so the outfall asks its cell for more than it holds. Not a calibrated manhole: it exercises the volume that waits. |
| `bad/head_outfall_below_bed.inp` | `head_geyser.inp` with J1T 0.5 m below the bed: the run stops. |
| `nodes_head_geyser.txt` | J1 and J1T in cell (24, 24). |
| `inputs_head_geyser` | The basin with still water 0.2 m deep, one inlet in cell (8, 8) into J1, `flume.sewer.exchange = head`, to 600 s. |
| `inputs_head_no_inlet` | `inputs_head_geyser` with no inlet: the outfall J1T alone couples the network. |
| `bad/` | Nodes files and network files that must stop the run: a line of two items, a node twice, a node at NaN, a coordinate in hexadecimal, a word of 200 characters, a node outside the domain, two nodes in a cell (also at UTM coordinates, `nodes_utm_same_cell.txt`), a node not in the network, a node that no inlet's node matches, no node, a node in a building cell; CFS units, ponding, `[INLET_USAGE]`, `[EVENTS]`, an unknown node in a conduit, a 10 min run. `pipe_retitled.inp` and `nodes_moved.txt` are a changed network and a moved node for the restart aborts. |
| `SewerTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt` when `FLUME_WITH_SWMM` is on. |

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The decks and networks are
synthetic, written for these tests. The networks are routed by EPA SWMM
5.2.4, the Storm Water Management Model of the US Environmental Protection
Agency (https://github.com/USEPA/Stormwater-Management-Model), public
domain and provided "as is", built from `Submodules/SWMM`. We thank its
authors and the EPA for making it freely available; its use here does not
imply endorsement by the EPA.

The discharge coefficient 0.167 of the manhole orifice in `head_lake.inp`,
`head_geyser.inp` and `head_geyser_flood.inp` is the value of Rubinato et al. (2017), setting S3,
for flow out of a surcharged manhole: M. Rubinato, R. Martins, G.
Kesserwani, J. Leandro, S. Djordjević and J. Shucksmith, "Experimental
calibration and validation of sewer/surface flow exchange equations in
steady and unsteady flow conditions", Journal of Hydrology 552, 421–432
(2017), https://doi.org/10.1016/j.jhydrol.2017.06.024 (CC BY 4.0). Only
the number is used; none of their data are in the repository. We thank the
authors for publishing their measurements openly.

## How to run

From a build configured with `-DFLUME_WITH_SWMM=ON`:

```bash
ctest -R sewer --output-on-failure
```

By hand, from an empty directory:

```bash
<build>/flume <repo>/Tests/Sewer/inputs_surcharge flume.sewer.inp_file=<repo>/Tests/Sewer/pipe.inp flume.sewer.nodes_file=<repo>/Tests/Sewer/nodes_pipe.txt > run.out
python3 <repo>/Tests/Sewer/check_sewer.py surcharge
```

```bash
<build>/flume <repo>/Tests/Sewer/inputs_tree flume.sewer.inp_file=<repo>/Tests/Sewer/tree.inp flume.sewer.nodes_file=<repo>/Tests/Sewer/nodes_tree.txt flume.drains.st.file=<repo>/Tests/Sewer/inlets_tree.txt > run.out
python3 <repo>/Tests/Sewer/check_sewer.py balance --expect-lost
```

```bash
<build>/flume <repo>/Tests/Sewer/inputs_head_geyser flume.sewer.inp_file=<repo>/Tests/Sewer/head_geyser.inp flume.sewer.nodes_file=<repo>/Tests/Sewer/nodes_head_geyser.txt > run.out
python3 <repo>/Tests/Sewer/check_sewer.py head --orifice 0.167 0.5
```

## Expected Results

- `sewer_surcharge`: over each window from 600 s the basin loses about
  0.09664 m3/s, within 1.3e-6 of Q_full + dT dc/dt (Q_full =
  0.0967192447765544 m3/s); dT dc/dt is 7.6e-4 to 8.0e-4 of Q_full. The
  inlet takes about 0.28 m3/s (2.8 Q_full) and about 0.18 m3/s returns. At
  1800 s: 506.28 m3 taken, 504.95 m3 given to SWMM, 331.33 m3 returned, the
  surface balance closed to 1.1e-13 m3. SWMM's continuity error is -1.14 %,
  from its kinematic wave with an overflowing node (`Tests/SWMM/README.md`).
- `sewer_tree`: 352.02 m3 taken by the coupled inlets, 93.58 m3 returned
  at J3, 182.42 m3 lost at J2; SWMM reports 349 m3 of inflow and 275 m3 of
  flooding, as the run's volumes less half the last step give. SWMM's
  continuity error is -4.47 %.
- `sewer_tree_dynwave`: 327.42 m3 taken, 325.59 m3 given, at most 2.2e-16 m3 given
  ahead of the inlets (rounding), 114.36 m3 lost at J2; SWMM's steps average 3.1 s.
- `sewer_tree_slope_all` and `sewer_tree_slope_dry_boxes`: on a bed rising
  to the north (slope 0.045 in y, water surface at 1 m), J3's cell starts
  dry and J3 returns 2.23 m3 there. With `flume.skip_dry_cells=1` and boxes
  of 4, 3.5 % of the box-stages are left out, and the plotfiles and the
  water balance log are those of `flume.skip_dry_cells=0` byte for byte.
- The 4-rank runs and the restart give the plotfiles of the 1-rank run to
  the last bit; the restart of `sewer_tree` on 2 ranks prints the volumes
  of `sewer_tree`.
- `sewer_head_lake`: every level and head within 7e-5 m of 0.5 m; the
  inlet takes 0.0164 m3 and 0.0102 m3 moves out of the outfalls over
  1200 s. SWMM's continuity error is 0.000 %.
- `sewer_head_geyser`: the flow of J1T follows the orifice law within
  0.59 % over 296 steps; 50.06 m3 out of J1T onto its cell, 8.61 m3 taken
  by the inlet before J1 rises above it, the surface balance closed to
  5.3e-13 m3. SWMM's continuity error is 8.5 % (9.3 % for SWMM alone on
  the same `.inp`): SWMM uses the storage of a surcharged junction in its
  dynamics but does not book it as volume. `SURCHARGE_METHOD SLOT` brings
  it to 2.9 %.
- `sewer_head_no_inlet`: the flow of J1T follows the orifice law within
  0.60 % over 296 steps; 43.52 m3 net out of J1T onto its cell (about
  9.8 m3 first flows from the cell into the network), nothing taken by
  inlets.
  Its restart on 3 ranks gives the plotfiles of the 1-rank run to the last
  bit, and on 2 ranks prints its volumes.
- `sewer_head_inlet_no_node`: the inlet drains 69.58 m3 of its cell out of
  the model; 43.70 m3 net out of J1T, nothing taken by inlets; the orifice law within
  0.55 % over 294 steps.
- `sewer_surcharge_outfall_listed`: the run names O1 as not coupled, and
  the plotfiles are those of `sewer_surcharge` to the last bit.
- `sewer_head_geyser_flood_np2`: 51.30 m3 returned, of which 39.20 m3 out
  of J1T and 12.10 m3 overflow of J1.
- `sewer_head_drain`: 12.65 m3 drains from the lake into the network
  through J1T over 600 s, and the inlet takes 10.60 m3; in some steps J1T
  asks its cell for more than it holds, and the rest waits for the next
  steps. SWMM's continuity error is -5.3 %.
- `sewer_head_first_step`: the first step is 0.23319009719325826 s, the
  closed form to the last digit (0.357 s without the outfall flow).
- The 4-rank head run and the head restart give the plotfiles of the
  1-rank run to the last bit, the restart's log is that of the run byte for
  byte, and the 2-rank restart prints the volumes of the run.
- In single precision the surcharge run is within 1.5e-4 of Q_full, and
  the check allows 4e-4.

Each part was first shown to fail with a one-line change of
`Source/FLUME_Sewer.cpp` (or the file named):

| Mutant | Test that fails |
| --- | --- |
| The overflow is not returned | `sewer_surcharge`, `sewer_tree` |
| The inflow is divided by 2 dT (it reaches SWMM late) | `sewer_surcharge` (7.8e-4 apart) |
| The given volume is not booked for the first 100 steps | `sewer_surcharge`, `sewer_tree` |
| The sum of the inlet cells to the I/O rank is left out | `sewer_tree_boxes_8_np4` |
| The replay leaves out the last SWMM step | `sewer_restart_np1_np3` |
| The overflow of the nodes not on the surface is not counted | `sewer_tree` |
| The inflow is the water waiting over the last SWMM step, not the routing step | `sewer_tree_dynwave` |
| The file keys are compared as strings | `abort_sewer_same_files`, `abort_sewer_same_files_output_nodes` |
| The node coordinates are rounded to the build's precision before their cell is found (single precision) | `abort_sewer_nodes_utm_same_cell` |
| The node of each inlet name is left out of the checkpoint | `abort_restart_sewer_inlet_node_changed` |
| The stop time is not checked at a restart | `abort_restart_sewer_stop_time` |
| The volume lost at nodes off the surface is not restored | `sewer_tree_restart_summary_np2` |
| The dry boxes are marked only in the first stage (`Source/FLUME_Flood.cpp`) | `sewer_tree_slope_dry_boxes` |

For `flume.sewer.exchange = head`:

| Mutant | Test that fails |
| --- | --- |
| The inlet is not limited by the head (`Source/FLUME_Drains.H`) | `sewer_head_lake`, `sewer_head_geyser`, `sewer_head_geyser_flood_np2` |
| The inlet limit is lowered by 0.05 m | `sewer_head_lake`, `sewer_head_geyser`, `sewer_head_geyser_flood_np2` |
| The outfall stage is not set | `sewer_head_geyser`, `sewer_head_geyser_flood_np2` |
| The flow of a link into an outfall counts with the wrong sign | `sewer_head_geyser`, `sewer_head_geyser_flood_np2` |
| Two nodes of one cell write their depth one after the other | `sewer_head_lake`, `sewer_head_geyser`, `sewer_head_geyser_flood_np2` |
| The outfall flows are not restored | `sewer_head_restart_np1_np3`, `sewer_head_restart_summary_np2` |
| The inlet limits are not restored | `sewer_head_restart_np1_np3`, `sewer_head_restart_summary_np2` |
| The net outfall volume is not restored | `sewer_head_restart_summary_np2` |
| The log is not cut back at a restart | `sewer_head_restart_log` |
| The volume an outfall could not take from its cell is dropped | `sewer_head_drain` |
| The replay does not set the outfall stages (the outfall flows after the replay are then checked) | `sewer_head_restart_np1_np3`, `sewer_head_restart_summary_np2`, with the message of that check |
| The outfall flows are left out of the time-step limit, or counted only when above 0 | `sewer_head_first_step` |
| An outfall below the bed of its cell is not refused | `abort_sewer_exchange_head_outfall_below_bed` |
| A restart with another exchange is not refused by its own check | `abort_restart_sewer_exchange_head`, `abort_restart_sewer_exchange_overflow` |
| The replay sets the outfall stages only when an inlet is coupled | `sewer_head_no_inlet_restart_np1_np3`, `sewer_head_no_inlet_restart_summary_np2` (the restarts of `sewer_head_geyser` pass) |
| The outfall flows are dropped when no inlet is coupled | `sewer_head_no_inlet`, `sewer_head_inlet_no_node` (`sewer_head_geyser` passes) |
| SWMM 5.3 asked for in place of 5.2 | no CTest (the SWMM built in is 5.2.4); checked by hand: every run with a network stops with "FLUME needs EPA SWMM 5.2.x ..." |
| Every listed outfall named as not coupled, also one an inlet names | `sewer_surcharge_inlet_into_outfall` |

The sum to the I/O rank does not change `sewer_surcharge_boxes_8_np4`: its
inlet cell is on the I/O rank. With the check of the outfall flows after the
replay removed, no test fails: the replay of the code gives those flows
exactly, and the check stops a restart only when it does not (the mutant of
the replay above). In `sewer_head_first_step` J1 does not overflow, so the
test does not tell the sum of the nodes of a cell from the largest node.

## CTest

`SewerTests.cmake` registers `sewer_surcharge`, `sewer_surcharge_boxes_8_np4`,
`sewer_restart_np1_np3`, `sewer_tree`, `sewer_tree_boxes_8_np4`,
`sewer_tree_dynwave`, `sewer_tree_slope_all`, `sewer_tree_slope_dry_boxes`,
`sewer_tree_restart_summary_np2`, `sewer_surcharge_exchange_overflow`,
`sewer_head_lake`, `sewer_head_geyser`, `sewer_head_geyser_boxes_8_np4`,
`sewer_head_geyser_flood_np2`, `sewer_head_restart_np1_np3`,
`sewer_head_restart_log`, `sewer_head_restart_summary_np2`,
`sewer_head_no_inlet`, `sewer_head_no_inlet_restart_np1_np3`,
`sewer_head_no_inlet_restart_summary_np2`, `sewer_head_inlet_no_node`,
`sewer_surcharge_outfall_listed`, `sewer_surcharge_inlet_into_outfall`,
`sewer_head_drain`, `sewer_head_first_step`, the abort tests
`abort_sewer_*` and the restart aborts `abort_restart_sewer_inp`,
`abort_restart_sewer_node_moved`, `abort_restart_sewer_inlet_node_changed`
`abort_restart_sewer_stop_time`, `abort_restart_sewer_exchange_head` and
`abort_restart_sewer_exchange_overflow`. The tests of two keys naming one file
run on copies of `pipe.inp` and `nodes_pipe.txt` in the build tree
(`<build>/Tests/sewer_files`), so a run that missed the check would write
over copies only. All have the label `swmm`, with
`regression` or `abort`.
