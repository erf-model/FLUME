# SWASHES steady states

## Purpose

Compare FLUME with eight steady one-dimensional solutions of SWASHES
(Delestre et al. 2013): flow over a bump without friction, subcritical,
transcritical and with a jump (paper section 3.1); MacDonald channels with
Manning friction, subcritical, subcritical to supercritical and with a jump
(section 3.2); and a MacDonald channel under uniform rain (section 3.3). Each
solution is exact: the depth comes from the Bernoulli relation on a known
bed, or the depth is chosen and the bed follows from the steady momentum
balance. The cases test the bed-slope term of the hydrostatic
reconstruction, the friction, the rain source, and the `discharge` and
`stage` sides on a sloping bed, together and at steady state. The model is in
`Docs/sphinx_doc/theory` and the numbers in `Docs/sphinx_doc/Verification.rst`
(SWASHES steady states).

## Files

| File | What it is |
| --- | --- |
| `swashes.py` | The exact solutions: depth, discharge and bed of each case, the jump of the bump and its Rankine-Hugoniot relation, the bed of the MacDonald cases by Gauss-Legendre quadrature of the steady balance from z(L) = 0. Run as a script it writes `bed_<case>.asc` and `hydrograph_<case>.txt` for a number of cells. Python standard library only. |
| `check_swashes.py` | Reads the last plotfile of a run (and the one before it) and compares every cell with the exact solution: bed, both rows the same, the relative L1 and largest errors of the depth, the largest error of the discharge, and the change since the plotfile before. Its docstring gives each bound. |
| `inputs_bump` | 200 x 2 cells over 25 x 2 m, periodic across, second order, a `discharge` side on xlo and a `stage` side on xhi. Each test sets the bed, the hydrograph, the level and the initial surface. |
| `inputs_macdonald` | 200 x 2 cells, periodic across, a `discharge` side on xlo. Each test sets the length, the bed, the hydrograph, the friction, the side xhi, the initial state and the rain. |
| `bed_<case>.asc` | The bed of each case on 200 cells, written by `swashes.py`: one value per cell centre, two equal rows. |
| `hydrograph_<case>.txt` | The constant inflow of each case: the discharge per unit width of the paper times the width of the channel. |
| `SWASHESTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The cases, their parameters and the measured errors:

| Case | Paper | Channel | Downstream side | Depth L1, order 1 | Depth L1, order 2 |
| --- | --- | --- | --- | --- | --- |
| `bump_subcritical` | 3.1.3 | 25 m, q = 4.42 m²/s, no friction | stage, 2 m | 7.38e-04 | 6.35e-05 |
| `bump_transcritical` | 3.1.4 | 25 m, q = 1.53 m²/s, no friction | stage, 0.66 m (not felt) | 3.83e-03 | 6.15e-04 |
| `bump_shock` | 3.1.5 | 25 m, q = 0.18 m²/s, jump at 11.6656 m | stage, 0.33 m | 4.77e-03 | 1.56e-03 |
| `long_subcritical` | 3.2.1 | 1000 m, q = 2 m²/s, n = 0.033 | stage, 0.748324 m | 4.36e-03 | 4.00e-05 |
| `long_transcritical` | 3.2.1 | 1000 m, q = 2 m²/s, n = 0.0218 | outflow | 5.84e-03 | 1.46e-05 |
| `short_shock` | 3.2.2 | 100 m, q = 2 m²/s, n = 0.0328, jump at 200/3 m | stage, 2.878708 m | 3.21e-03 | 9.35e-04 |
| `short_transcritical` | 3.2.2 | 100 m, q = 2 m²/s, n = 0.0328 | outflow | 2.29e-03 | 1.29e-05 |
| `rain_subcritical` | 3.3.1 | 1000 m, q(0) = 1 m²/s, n = 0.033, rain 0.001 m/s | stage, 0.748324 m | 3.40e-03 | 3.10e-05 |

The errors are relative L1 errors of the depth on 200 cells. The channel is
2L/25 wide (two cells across, so that the step is set by the cells along
it); the inflow is the discharge per unit width times that width.

## Data and acknowledgements

The solutions are those of SWASHES, by O. Delestre, C. Lucas, P.-A. Ksinant,
F. Darboux, C. Laguerre, T. N. T. Vo, F. James and S. Cordier:

- O. Delestre et al. (2013). SWASHES: a compilation of shallow water analytic
  solutions for hydraulic and environmental studies. *International Journal
  for Numerical Methods in Fluids* 72(3), 269-300.
  https://doi.org/10.1002/fld.3741 (open copy, version 7:
  https://arxiv.org/abs/1110.0288).

We thank the authors for publishing the solutions with every parameter. The
formulas of `swashes.py` were written here from the paper. No SWASHES code
(CeCILL-V2) and no data file is used or redistributed; the beds and
hydrographs are computed, and nothing needs to be downloaded.

## How to run

From the build directory:

```bash
ctest -R swashes --output-on-failure
```

By hand, from an empty directory (on 800 cells, for example):

```bash
python3 <repo>/Tests/SWASHES/swashes.py long_subcritical --n 800
<build>/flume <repo>/Tests/SWASHES/inputs_macdonald "flume.n_cell=800 2" \
    "flume.prob_hi=1000 80" flume.friction.manning=0.033 \
    flume.bed.file=bed_long_subcritical.asc \
    flume.bc.in.file=hydrograph_long_subcritical.txt \
    flume.bc.out.type=stage flume.bc.out.level=0.7483236 \
    flume.stop_time=6000 flume.plot_int=10000
python3 <repo>/Tests/SWASHES/check_swashes.py sw --case long_subcritical \
    --time 6000 --h-l1 1 --h-max 1 --q-max 1
```

`SWASHESTests.cmake` gives the keys of each case.

## Expected Results

On 200 cells, double precision, the tests measure the errors of the table
above to the digits printed. In short (`Docs/sphinx_doc/Verification.rst`
has the refinement table):

- **Second order where the flow is smooth.** The L1 error falls by about
  four per refinement over the bumps and in the MacDonald channels (rates
  1.5 to 2.0). The largest error is at the edge of the bump, or at the
  sonic point (1.5e-2 at x = 10.06 m) for `bump_transcritical`. First order
  with a jump.
- **Friction and rain act inside the stages** (`flume.sources_in_stages`),
  so the steady state does not depend on the step. Split from the stages,
  as before that option, the second-order scheme converged at first order:
  4.63e-3, 2.81e-3 and 2.04e-3 for `long_subcritical` on 200, 400 and 800
  cells.
- **End cells.** The ghost cells continue the slope of the bed
  (`flume.bc.extrapolate_bed`). In `long_subcritical` at second order the
  first cell is 9.5e-4 too deep on 200 cells (11 % over the bed of the
  boundary cell). The depth of the last cell, beside the `stage` side, is
  8.8e-4 off and does not fall with the cell; its discharge is 1.8 % off on
  200 cells and 0.27 % on 800. The bounds of the largest errors take this
  in.
- **The wet bed slope** (`flume.wet_bed_slope`) costs at the sonic point of
  `bump_transcritical`: 6.15e-4 against 4.29e-4 without it.
- **Steady state.** Every case but the two with a jump settles to 1e-10 or
  better (the bumps to 1e-6 by 200 s). The jump of `bump_shock` moves back
  and forth within a cell, that of `short_shock` at second order by 7e-6 of
  the depth. The `--steady` bound of each test is about three times the
  change measured, and at least 1e-10.
- **The level downstream.** `long_subcritical` ends at its normal depth
  (0.7483 m against 0.7484 m), so the outflow law hardly matters there: a
  stage side that ignores its level passes that test. The level is tested
  by the bumps and by `short_shock`, where it sets the jump.

## CTest

Eighteen tests, each on 3 ranks, in `SWASHESTests.cmake`; each takes 0.5
to 3 s:

- `swashes_<case>_order1` and `swashes_<case>_order2` for the eight cases;
- `swashes_long_subcritical_order2_old`: the scheme before the three
  options (all at 0), pinned to its L1 error of 4.63e-3;
- `swashes_bump_transcritical_order2_old`: `flume.wet_bed_slope = 0`,
  pinned to 4.29e-4.

Both old-scheme tests fail their bounds under the default scheme.

Each test was run against a one-line change of the source before it was
kept:

| Change | Tests that fail |
| --- | --- |
| Friction with h² instead of h^(7/3) (`FLUME_Friction.cpp`) | the ten MacDonald tests and `long_subcritical_order2_old` |
| Stage ghost at the inside depth and velocity, the level ignored (`FLUME_Stage.H`) | `bump_subcritical`, `bump_shock`, `short_shock`, both orders |
| Stage level 1 cm high (`FLUME_Stage.cpp`) | the same six |
| Rain 3 % low (`mm_per_h` in `FLUME_Forcing.H`) | `rain_subcritical`, both orders |
| The last half step of the friction a whole step (`FLUME_Flood.cpp`) | the five MacDonald tests at order 2 |
| Rain left off the state of the mean (`FLUME_Flood.cpp`) | `rain_subcritical_order2` |
| Ghost bed from one bed difference, not the minmod of two (`FLUME_Boundary.cpp`) | `long_subcritical_order2`, `rain_subcritical_order2` |
| Stage ghost depth copied over the continued bed, not the level kept (`FLUME_Boundary.cpp`) | `short_shock_order2`, `rain_subcritical_order2` |
