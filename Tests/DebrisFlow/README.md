# Debris-flow friction and bulking: closed forms

## Purpose

These decks check FLUME's debris-flow friction (`flume.friction.model =
quadratic` or `voellmy`) and the bulking of entering water
(`flume.debris.concentration`) against closed forms. The theory is in
`Docs/sphinx_doc/theory/SourceTerms.rst`.

- The quadratic law is that of O'Brien, Julien and Fullerton (1993, Eq. 9):
  a yield slope, a viscous slope and a Manning slope. The yield stress and
  viscosity grow exponentially with the concentration (O'Brien and Julien
  1988, Eqs. 3 and 4).
- The Voellmy law is that of RAMMS (Christen, Kowalski and Bartelt 2010,
  Eq. 5, as corrected in 2011).
- Each answer is computed by `check_debris.py` from the keys alone, never
  from the run.

The tests use the Glenwood 1 sample of O'Brien and Julien (1988, Table 2),
converted to SI units: tau_y = 3.45e-3 exp(20.1 C) Pa, eta = 2.83e-4
exp(23.0 C) Pa s.

| Deck | What it holds | What is checked |
| --- | --- | --- |
| `inputs_uniform` | an endless plane of slope 0.05 (or 0.02, 0.15, 0.3), 0.5 m of mixture, periodic | the discharge of the Riccati equation `dq/dt = g H S - Y - a q - b q^2` (transient and steady); at rest below the yield depth `tau_y / (rho_m g S)`; the Voellmy tangent law of slowing flow, and the stop; at first order the drive `g S (H - S dx / 2)` |
| `inputs_step` | a still step of depth across one face, flat bed, walls | the face lock: at 0.99 of the yield every cell stays as it was, to the last bit; at 1.01 the step moves |
| `inputs_deposit` | a dam break of 10 m x 1 m of mixture at C = 0.5 on a flat bed, C fixed or carried by the sediment | the deposit at rest: `h dh/dx = -Y / g` (Huang and Garcia 1998, Eq. 4.47 with theta = 0), front `x_f = (3 V / (2 sqrt(2 Y / g)))^(2/3)` = 29.32 m (a lower bound of the run-out); restarts to the bit |
| `Tests/Inflow/inputs_basin`, `Tests/InflowSource/inputs_basin` | the closed basins of those tests, with `flume.debris.concentration = 0.2` | the water that enters is bulked by `1 / (1 - C)` = 1.25: 575 m3 in place of 460 m3 |
| `inputs_channel` | the sub-grid channel of `Tests/Channels/Pseudo2D` without its inflow, C = 0.2 | a constant inflow of 20 m3/s and a file of 4 m3/s take 2500 m3 and 500 m3 in 100 s |

## Files

| File | What it is |
| --- | --- |
| `inputs_uniform`, `inputs_step`, `inputs_deposit`, `inputs_channel` | the decks; the tests add the law and its keys on the command line (`DebrisFlowTests.cmake`) |
| `check_debris.py` | the checks: `uniform`, `deposit`, `still` |
| `DebrisFlowTests.cmake` | the CTest registrations, included from `Tests/CMakeLists.txt` |

## Data and acknowledgements

The cases are synthetic. No data was downloaded and none is redistributed.
The coefficients of the Glenwood 1 sample are taken from Table 2 of
O'Brien and Julien (1988). The laws and closed forms are those of:

- J. S. O'Brien, P. Y. Julien and W. T. Fullerton (1993). Two-dimensional
  water flood and mudflow simulation. *Journal of Hydraulic Engineering*
  119(2), 244-261. https://doi.org/10.1061/(ASCE)0733-9429(1993)119:2(244)
- J. S. O'Brien and P. Y. Julien (1988). Laboratory analysis of mudflow
  properties. *Journal of Hydraulic Engineering* 114(8), 877-887.
  https://doi.org/10.1061/(ASCE)0733-9429(1988)114:8(877)
- M. Christen, J. Kowalski and P. Bartelt (2010). RAMMS: Numerical
  simulation of dense snow avalanches in three-dimensional terrain. *Cold
  Regions Science and Technology* 63, 1-14.
  https://doi.org/10.1016/j.coldregions.2010.04.005 (and its 2011 erratum)
- X. Huang and M. H. Garcia (1998). A Herschel-Bulkley model for mud flow
  down a slope. *Journal of Fluid Mechanics* 374, 305-333.
  https://doi.org/10.1017/S0022112098002845

Thanks to the authors of these papers for writing out their models in full.
The papers are cited only; nothing from them is copied here.

## How to run

From an empty directory, with `<repo>` the repository and `<build>` the
build:

```bash
mpiexec -n 3 <build>/flume <repo>/Tests/DebrisFlow/inputs_uniform flume.friction.model=quadratic flume.friction.manning=0.05 "flume.friction.yield_stress=3.45e-3 20.1" "flume.friction.viscosity=2.83e-4 23.0" flume.debris.concentration=0.4
python3 <repo>/Tests/DebrisFlow/check_debris.py uniform deb --time 20 --depth 0.5 --slope -0.05 0 --quadratic 3.45e-3 20.1 2.83e-4 23.0 24 0.4 1.65 0.05 --q-rtol 5e-4
```

```bash
mpiexec -n 4 <build>/flume <repo>/Tests/DebrisFlow/inputs_deposit flume.debris.concentration=0.5
python3 <repo>/Tests/DebrisFlow/check_debris.py deposit dep --time 200 --reservoir 10 1 --quadratic 3.45e-3 20.1 2.83e-4 23.0 24 0.5 1.65 0.05 --front-cells 1 --slope-rtol 5e-3
```

The other runs are listed in `DebrisFlowTests.cmake`.

## Expected Results

In double precision on 1 to 4 ranks:

| Check | Result |
| --- | --- |
| Quadratic, uniform flow at 20 s (accelerating) | 1.4e-4 relative, the time error of the scheme |
| Quadratic, steady at 600 s | 1.4e-15 relative |
| Quadratic, C from the transported sediment | the same as the fixed C, 1.4e-4 |
| Quadratic, 0.98 of the yield depth | at rest, exactly |
| Quadratic, 1.02 of the yield depth | flows, steady at 1.2e-13 relative |
| Voellmy, accelerating at 5 s / steady at 300 s | 2.8e-3 / 1.9e-14 relative |
| Voellmy, slowing at 2 s / stopped (closed form at 3.71 s) at 10 s | 5.6e-3 relative / at rest, exactly |
| Face lock at 0.99 / 1.01 of the yield (quadratic, sediment, Voellmy) | every cell unchanged / the step moves |
| Voellmy at first order, slope 0.3, 0.5 m / 0.15 m deep | the reduced-drive closed form to 9.3e-4 (0.238 m2/s, against 1.88 with `g H S`) / at rest, exactly |
| Deposit, C fixed or from the sediment | at rest; front at 29.50 m against 29.32 m (within a cell of 0.25 m); `-d(h^2)/dx` is `2 Y / g` within 0.21 % from `x_f / 4` to `x_f - 2 dx` |
| Restart of the sediment deposit from step 2000, 4 to 4 and 4 to 3 ranks | every plotfile to the bit |
| Bulking, boundary segments and inflows inside | 250 + 325 m3 in, 1375 m3 stored, to round-off |
| Bulking, sub-grid channel (constant, file) | 2500 m3 and 500 m3 in, to round-off |

Nearer the wall the deposit stands below the yield (`-d(h^2)/dx` down to
0.56 of `2 Y / g`). The flow carries water forward before it stops, so the
deposit there is not the one that the yield alone would leave.

In single precision the same checks pass with their epsilon-scaled
tolerances. The face lock gives the same plotfiles with one box per tile
(`fabarray.mfiter_tile_size = 1024 1024 1024`) and with tiles of 4 x 4.

## CTest

`ctest -R debris` runs 55 tests: 22 runs against closed forms, 2 restarts,
the Manning law named against the default (byte for byte), and 30 aborts.
Tests on more than one rank need MPI. Builds without it run
`debris_lock_voellmy_holds`, `debris_lock_voellmy_opens`,
`debris_bulking_channel`, `debris_bulking_channel_file`,
`debris_manning_named` and the aborts.
