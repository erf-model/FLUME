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
the key. The model is in `Docs/sphinx_doc/theory/SourceTerms.rst`
(Drainage network) and the inputs in `Docs/sphinx_doc/Inputs.rst`.

## Files

| File | What it is |
| --- | --- |
| `check_sewer.py` | `surcharge`: the loss of the basin over four windows from 600 s against Q_full + dT dc/dt (`--rtol`, default 1e-5), dc/dt from the column `drained`, then `balance`. `balance`: the volumes of the network summary the run prints (`run.out`, kept by `Tests/run_case.py`) against `drained` and `sewer_return` of `water_balance.txt`, and against External Inflow and Flooding Loss of `sewer.rpt`, less half of the last SWMM step, which SWMM's report counts by half. It also requires that SWMM was never given more water than the inlets of a node took (the largest volume given ahead, which the run prints) and that the water waiting is about the inflow over a routing step. `--expect-lost` or `--no-lost` for the overflow of nodes not on the surface; `--all-coupled` when every inlet has a node; `--variable-step` leaves out the report checks (with a variable step the report's totals are not the run's volumes); `--restarted` keeps the log of a run restarted in a directory of its own as `water_balance_restarted.txt`, since it starts at the checkpoint. |
| `pipe.inp` | One circular pipe C1 (D = 0.3 m, L = 100 m, n = 0.013, drop 1 m) from junction J1 to a free outfall O1, kinematic wave, 5 s steps, 30 min; CMS units, no ponding. |
| `nodes_pipe.txt` | J1 in cell (24, 24). |
| `inputs_surcharge` | 32 x 32 cells of 1 m in boxes of 16, closed and flat, still water 1 m deep, one inlet (P = 2 m, A = 0.1 m2) in cell (8, 8) into J1, to 1800 s. The tests give the network and nodes files. |
| `tree.inp` | J1 through a wide pipe C1 (D = 0.6 m) to J2, which drains through a narrow pipe C2 (D = 0.15 m) to O1; J3 through C3 (D = 0.3 m, L = 150 m) to O1. 10 min. |
| `tree_dynwave.inp` | The network of `tree.inp` routed by dynamic wave with a variable step (VARIABLE_STEP 0.75, steps of 0.5 to 5 s under a routing step of 5 s), C2 and C3 shortened to 12 m and 20 m to make the steps vary, and an outfall O2 for C3. |
| `nodes_tree.txt` | J1 in cell (16, 4) and J3 in cell (27, 27); J2 is not listed. |
| `inlets_tree.txt` | The three inlets of name `st`, into J3. |
| `inputs_tree` | The basin of `inputs_surcharge` with water 0.5 m deep: inlets `a` and `b` into J1, `st` into J3, `c` with no node, to 600 s. |
| `bad/` | Nodes files and network files that must stop the run: a line of two items, a node twice, a node at NaN, outside the domain, two nodes in a cell, a node not in the network, a node that no inlet's node matches, no node, a node in a building cell; CFS units, ponding, `[INLET_USAGE]`, an unknown node in a conduit, a 10 min run. `pipe_retitled.inp` and `nodes_moved.txt` are a changed network and a moved node for the restart aborts. |
| `SewerTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt` when `FLUME_WITH_SWMM` is on. |

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The decks and networks are
synthetic, written for these tests. The networks are routed by EPA SWMM
5.2.4, the Storm Water Management Model of the US Environmental Protection
Agency (https://github.com/USEPA/Stormwater-Management-Model), public
domain and provided "as is", built from `Submodules/SWMM`. We thank its
authors and the EPA for making it freely available; its use here does not
imply endorsement by the EPA.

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
| The node of each inlet name is left out of the checkpoint | `abort_restart_sewer_inlet_node_changed` |
| The stop time is not checked at a restart | `abort_restart_sewer_stop_time` |
| The volume lost at nodes off the surface is not restored | `sewer_tree_restart_summary_np2` |
| The dry boxes are marked only in the first stage (`Source/FLUME_Flood.cpp`) | `sewer_tree_slope_dry_boxes` |

The sum to the I/O rank does not change `sewer_surcharge_boxes_8_np4`: its
inlet cell is on the I/O rank.

## CTest

`SewerTests.cmake` registers `sewer_surcharge`, `sewer_surcharge_boxes_8_np4`,
`sewer_restart_np1_np3`, `sewer_tree`, `sewer_tree_boxes_8_np4`,
`sewer_tree_dynwave`, `sewer_tree_slope_all`, `sewer_tree_slope_dry_boxes`,
`sewer_tree_restart_summary_np2`, the abort tests
`abort_sewer_*` and the restart aborts `abort_restart_sewer_inp`,
`abort_restart_sewer_node_moved`, `abort_restart_sewer_inlet_node_changed`
and `abort_restart_sewer_stop_time`. The tests of two keys naming one file
run on copies of `pipe.inp` and `nodes_pipe.txt` in the build tree
(`<build>/Tests/sewer_files`), so a run that missed the check would write
over copies only. All have the label `swmm`, with
`regression` or `abort`.
