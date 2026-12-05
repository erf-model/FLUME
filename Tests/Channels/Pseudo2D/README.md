# SWASHES pseudo-2D channels in a sub-grid channel

## Purpose

Compare the sub-grid channel (`flume.channels.*`) with the four MacDonald
pseudo-2D solutions of SWASHES (Delestre et al. 2013, section 3.5): steady
flow of 20 m³/s in a rectangular channel whose width narrows from 10 m to
5 m and widens again, with Manning friction. The cases are subcritical
(3.5.1), supercritical (3.5.2), subcritical to supercritical (3.5.3) and
supercritical to subcritical through a hydraulic jump (3.5.4). For each one
the depth is chosen and the bed follows from the steady balance, so the
solution is exact. The cases test the channel scheme alone: the water stays
below the bank. They cover a varying width, friction, the bed slope, the
inflow (with and without a held depth), the `level` and `free` outlets, and
the second-order reconstruction (`flume.order = 2`) against the first order.

## Files

| File | What it is |
| --- | --- |
| `pseudo2d.py` | The exact solutions: width, depth and bed of each case, the bed by Gauss-Legendre quadrature of the steady balance (paper p. 18) from z(L) = 0, and the stretch by beta. Run as a script it writes `channel_<case>_b<beta>.txt` and `bed_<case>_b<beta>.asc`. Python standard library and `Tests/SWASHES/swashes.py`. |
| `check_pseudo2d.py` | Reads the last two plotfiles of a run and compares the channel cells with the exact solution: the relative L1 error of the depth, the largest relative error of the discharge, and the largest change of depth between the two plotfiles. Its docstring gives each option. |
| `inputs_pseudo2d` | Three rows of 10 m cells, the channel along the middle row, its bank 5 m above its bed; a 20 m³/s inflow. Each test sets the length, the files, the Manning coefficient, the outlet and the initial state. |
| `channel_<case>_b<beta>.txt` | The channel of each case: one row per cell (x, y, width, bed). |
| `bed_<case>_b<beta>.asc` | The floodplain bed: the channel bed plus the 5 m bank. |

The channel is narrower than a cell: B(x) is at most 9.59 m, the cells are
10 m. beta = 1 gives 20 cells over 200 m. A finer grid along the channel
comes from stretching it by beta: x' = beta x and n' = n / sqrt(beta) give
the same depth and bed at the same fraction of the length. beta = 10 gives
200 cells over 2000 m.

The measured errors (double precision; the bounds of `ChannelsTests.cmake`
are about 1.2 times these):

| Case | Paper | Order | beta | Depth L1 | Largest discharge error |
| --- | --- | --- | --- | --- | --- |
| `subcritical` | 3.5.1 | 2 | 1 | 5.53e-3 | 6.14e-3 |
| | | 2 | 10 | 1.90e-4 | 2.56e-4 |
| | | 1 | 10 | 3.81e-3 | 5.84e-3 |
| `supercritical` | 3.5.2 | 2 | 1 | 4.81e-3 | 9.45e-3 |
| | | 2 | 10 | 9.38e-5 | 9.70e-5 |
| | | 1 | 10 | 8.30e-3 | 4.0e-13 |
| `transition` | 3.5.3 | 2 | 1 | 5.84e-3 | 4.74e-3 |
| | | 2 | 10 | 5.87e-5 | 6.29e-4 |
| | | 1 | 10 | 5.97e-3 | 3.21e-3 |
| `jump` | 3.5.4 | 2 | 1 | 4.79e-3 | 2.38e-2 |
| | | 2 | 10 | 1.86e-4 | 1.48e-2 |
| | | 1 | 10 | 5.07e-3 | 1.91e-2 |

For `jump` the 15 m around the jump are left out.

## Data and acknowledgements

The solutions are those of SWASHES, by O. Delestre, C. Lucas, P.-A. Ksinant,
F. Darboux, C. Laguerre, T. N. T. Vo, F. James and S. Cordier:

- O. Delestre et al. (2013). SWASHES: a compilation of shallow water analytic
  solutions for hydraulic and environmental studies. *International Journal
  for Numerical Methods in Fluids* 72(3), 269-300.
  https://doi.org/10.1002/fld.3741 (open copy, version 7:
  https://arxiv.org/abs/1110.0288).

We thank the authors for publishing the solutions with every parameter. The
formulas of `pseudo2d.py` were written here from the paper. No SWASHES code
(CeCILL-V2) and no data file is used or redistributed; the channels and beds
are computed, and nothing needs to be downloaded.

Table 2 of the paper lists h_out = 0.902921 m for 3.5.1 and 1.215485 m for
3.5.4. The depth formulas of the paper give 0.902021 m and 1.499238 m at
x = 200 m. The bed follows from the formulas, so the tests hold the depth
of the formulas at the outlet.

## How to run

From the build directory:

```bash
ctest -R channels_pseudo2d --output-on-failure
```

By hand, from an empty directory:

```bash
python3 <repo>/Tests/Channels/Pseudo2D/pseudo2d.py subcritical --beta 1 --dir .
<build>/flume <repo>/Tests/Channels/Pseudo2D/inputs_pseudo2d \
    flume.bed.file=bed_subcritical_b1.asc \
    flume.channels.c.file=channel_subcritical_b1.txt \
    flume.channels.c.manning=0.03 flume.channels.c.outlet=level \
    flume.channels.c.outlet_level=0.9020213840997257 \
    flume.init.surface_elevation=0.9020213840997257 \
    flume.stop_time=4000 flume.plot_int=500
python3 <repo>/Tests/Channels/Pseudo2D/check_pseudo2d.py subcritical 1 \
    --l1 1 --max-q 1 --steady 1
```

`ChannelsTests.cmake` gives the keys of each case.

## Expected Results

- **Second order.** The depth error falls by 25 to 100 from beta = 1 to
  beta = 10. The first-order runs keep the old scheme reachable
  (`flume.order = 1`): their depth error is 20 to 102 times larger at
  beta = 10.
- **Steady state.** Away from the jump every run settles to about 1e-13 m.
  The `--steady` bound is 1e-10 m (1e-3 m in single precision).
- **Discharge.** The discharge is reconstructed rather than the velocity,
  so a steady flow keeps one discharge along the varying width. The
  largest discharge errors are next to the jump and at the sonic point of
  `transition`.
- **Ranks.** The beta = 10 cases at second order also run on 3 ranks, with
  the same bounds.

## CTest

`ChannelsTests.cmake`, section "SWASHES pseudo-2D channels":
`channels_pseudo2d_<case>_b<beta>[_order1]_np<n>`.
