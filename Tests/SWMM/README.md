# SWMM: the EPA SWMM toolkit built with FLUME

## Purpose

Check the EPA SWMM 5.2 library that `-DFLUME_WITH_SWMM=ON` builds from
`Submodules/SWMM`, before any coupling to FLUME. The drainage network will
put the water of FLUME's inlets into SWMM nodes through the toolkit
(`swmm_setValue(swmm_NODE_LATFLOW)`) and take back what a full node gives
up (`swmm_getValue(swmm_NODE_OVERFLOW)`). These tests pin both calls on one
pipe whose answer is known:

- an inflow set through the toolkit before every step gives the same run,
  to the bit, as the same inflow given in the network file;
- the full-pipe flow is Manning's formula, in SWMM's units and constants;
- at steady state the junction overflows the inflow less the full-pipe
  flow, and the pipe carries what SWMM's kinematic wave gives for that
  inflow (below).

The build is described in `Docs/sphinx_doc/Building.rst` (Building EPA
SWMM with FLUME) and the tests in `Docs/sphinx_doc/TestCatalog.rst`.

## Files

| File | What it is |
| --- | --- |
| `pipe_api.inp` | SWMM network: junction J1 (invert 10 m) drains through the circular conduit C1 (D = 0.3 m, L = 100 m, n = 0.013) to the free outfall O1 (invert 9 m). CMS units, kinematic-wave routing, 5 s routing steps, one hour. No inflow: the program sets it. |
| `pipe_inflows.inp` | The same network with a constant inflow of 0.2 m3/s at J1 in `[INFLOWS]` (2.07 times the full-pipe flow). |
| `pipe_inflows_near_full.inp` | The same with 0.1 m3/s (1.034 times the full-pipe flow). |
| `swmm_toolkit_check.cpp` | `swmm_toolkit_check <api.inp> <inflows.inp> <Q> <node> <link>`. Runs `<api.inp>` with the inflow Q set by `swmm_setValue(swmm_NODE_LATFLOW)` before every step, then `<inflows.inp>` with no toolkit call, and writes the SWMM version, the units, routing step, slope and full flow of the link and, at every step, the time, the flow in the link, the overflow of the node and the inflow of the node of both runs to `results.txt`. Each run writes its SWMM report and binary results (`api.rpt`, `api.out`, `inflows.rpt`, `inflows.out`). |
| `check_toolkit.py` | Checks `results.txt` (below). |
| `SWMMTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt` when `FLUME_WITH_SWMM` is on. |

`check_toolkit.py` checks:

1. SWMM 5.2.4 (`swmm_getVersion` = 52004), CMS units (`swmm_CMS` = 3) and
   a routing step of 5 s in both runs, and all 720 steps, the last ending
   at 3600 s. `swmm_step` returns an elapsed time of 0 for the step that
   ends the run, so the program counts the steps; that step is routed and
   is recorded.
2. The time, flow in C1, overflow of J1 and inflow of J1 of the two runs
   are equal at every step, to the bit, and the inflow of J1 is Q from the
   first step. The two paths convert Q to ft3/s differently: the toolkit
   as `Q / QCF` (`swmm5.c`, `setNodeLatFlow`), `[INFLOWS]` as
   `Q * (1 / QCF)` (`inflow.c`). These are the same double for 0.2 and
   0.1, but not for every Q (0.07 differs by one ulp, which grows to
   0.3 % in the flow of C1 during the filling of the pipe). The script
   first requires the two to be equal, so a Q that breaks this fails with
   that reason.
3. The slope of C1 is `dz / sqrt(L^2 - dz^2)` and its full flow is

   `Q_full = (PHI / n) A R^(2/3) S^(1/2) QCF`, with `A = PI D^2 / 4` and
   `R = D / 4`, D in feet,

   in SWMM's constants: `PHI = 1.486`, `PI = 3.141592654` (`consts.h`),
   `QCF = 0.02832` m3/s per ft3/s (`swmm5.c`), 1 ft = 0.3048 m. That is
   0.0967192447765544 m3/s (SWMM gives 0.0967192447765545), to 1e-12.
   The SI form `(1/n) A R^(2/3) S^(1/2)` with lengths in m is 1.66e-4
   lower: 5.5e-5 from PHI against `1/0.3048^(1/3)`, 1.11e-4 from QCF
   against `0.3048^3`, and 1.3e-10 from SWMM's PI. The gap, 1.6616e-4, is
   checked to 1e-8, so a change of SWMM's constants fails the test even if
   the script's constants are changed to follow it.
4. At the last step, to 1e-12, the overflow of J1 is `Q - Q_full` when
   `Q > Q_full` (0 below), and the flow in C1 is:

   | Q | Flow in C1 | Test |
   | --- | --- | --- |
   | below `Q_full` | `Q` | none |
   | `Q_full` to about `1.134 Q_full` | `(1 - WX) Q_full + WX Q`, `WX = 0.6` | `swmm_toolkit_near_full` |
   | above about `1.134 Q_full` | `Q_full` | `swmm_toolkit` |

   In the middle band SWMM's kinematic wave (`kinwave.c`,
   `kinwave_execute`) builds its equation with the inflow before it caps
   it at the full-pipe flow, so the pipe carries more than `Q_full` while
   the junction still overflows `Q - Q_full`. Flow plus overflow then
   exceed the inflow by `WX (Q - Q_full)`: 1.968e-3 m3/s at Q = 0.1 m3/s.
   Above the band the equation has no root below the full area and the
   pipe carries `Q_full`. The band's upper end is not a closed form, so
   the script accepts Q below `0.99 Q_full`, between `Q_full` and
   `1.1 Q_full`, or above `1.2 Q_full`, and stops for a Q nearer a
   boundary.

Properties of SWMM found while writing the tests. They matter for the
coupling and are recorded here:

- `swmm_start` sets the toolkit inflow of every node to 0. An inflow set
  before `swmm_start` is lost (one of the mutants below).
- The toolkit inflow stays set until it is set again: setting it once
  after `swmm_start` gives the same run as setting it before every step.
  The tests do not tell the two apart. A coupled node whose inlets capture
  nothing must be set back to 0.
- For an inflow between `Q_full` and about `1.134 Q_full`, SWMM makes
  water (item 4).
- An inflow `Q` reaches SWMM as `Q / QCF`; one ulp of difference in it
  changes the kinematic-wave flows by up to 0.3 % (item 2).

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The three network files
are synthetic, written for these tests.

The test runs EPA SWMM 5.2, the Storm Water Management Model of the US
Environmental Protection Agency (https://github.com/USEPA/Stormwater-Management-Model,
release v5.2.4), pinned as the submodule `Submodules/SWMM`. SWMM is public
domain and provided "as is"; FLUME thanks its authors. Its use here does
not imply endorsement by the EPA. Its sources are not copied into this
repository and are compiled unchanged.

## How to run

From a build configured with `-DFLUME_WITH_SWMM=ON`:

```bash
ctest -L swmm --output-on-failure
```

By hand, from an empty directory (with a multi-config generator the program
is in `<build>/<Config>/`):

```bash
<build>/swmm_toolkit_check <repo>/Tests/SWMM/pipe_api.inp <repo>/Tests/SWMM/pipe_inflows.inp 0.2 J1 C1
```

```bash
python3 <repo>/Tests/SWMM/check_toolkit.py
```

## Expected Results

| Quantity | `swmm_toolkit` (Q = 0.2 m3/s) | `swmm_toolkit_near_full` (Q = 0.1 m3/s) |
| --- | --- | --- |
| Steps | 720 identical steps in the two runs | 720 identical steps |
| Slope of C1 | 0.0100005000375031 | the same |
| Full flow of C1 | SWMM 0.0967192447765545 m3/s, closed form 0.0967192447765544 (SI form 0.0967031762036257, 1.662e-4 lower) | the same |
| Last step: flow in C1 | 0.0967192447765545 m3/s (`Q_full`) | 0.0986876979106215 m3/s (`0.4 Q_full + 0.6 Q`) |
| Last step: overflow of J1 | 0.103280755223446 m3/s | 0.00328075522344552 m3/s |
| Flow + overflow - Q | 0 | 1.968e-3 m3/s |
| SWMM flow routing continuity error | -0.732 % in both runs | -2.690 % in both runs |

The continuity errors are SWMM's own figures. They are the same in the two
runs, so they do not come from the toolkit inflow, and the tests do not pin
them. At Q = 0.2 m3/s SWMM's storage of C1 at the end, `0.5 (a1 + a2) L`
(`flowrout.c`), is the full pipe, 7.07 m3, while the routed flows of
`results.txt` put about 1.8 m3 into C1; that difference is -0.73 % of the
inflow. At Q = 0.1 m3/s the water made in item 4, about 7.1 m3 over the
hour, adds -1.97 %. The balance of the coupled runs (planned) will be
checked against SWMM's own continuity figures for this reason.

Each part of the tests was first shown to fail:

| Mutant | Result |
| --- | --- |
| The inflow set once, before `swmm_start` | fails: inflow and overflow of J1 differ at step 1 |
| The toolkit inflow 1e-4 too high | fails: inflow and overflow of J1 differ at step 1 |
| `PHI` 1.49 in SWMM's `consts.h` | fails: full flow, flow in C1 and overflow of J1 |
| SWMM's CMS factor set to `0.3048^3`, and the script's `QCF` and pinned number changed to follow it | fails: the gap to the SI form is 5.48e-5, not 1.6616e-4 |
| SWMM's `kinwave.c` caps the inflow before it builds its equation | `swmm_toolkit_near_full` fails: flow in C1 is `Q_full`, not `0.4 Q_full + 0.6 Q` |
| The step that ends the run not recorded | both fail: 719 steps, not 720 |
| Q = 0.07 m3/s | fails: `Q / QCF` and `Q * (1 / QCF)` differ, and so do the two runs |
| The inflow set every other step | passes, as expected: the toolkit inflow stays set |

## CTest

| Test | Labels |
| --- | --- |
| `swmm_toolkit` | `swmm`, `regression` |
| `swmm_toolkit_near_full` | `swmm`, `regression` |
