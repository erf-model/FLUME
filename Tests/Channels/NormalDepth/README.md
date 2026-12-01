# Manning normal depth in a sub-grid channel

## Purpose

Check that steady uniform flow in a sub-grid channel (`flume.channels.*`) on
a constant slope has the Manning normal depth. In bank, the depth is set by
Manning's law with FLUME's hydraulic radius R = W H / (W + 2 H). Over the
bank it is set by the channel plus the floodplain, which carries
(1 / n_f) h^(5/3) S^(1/2) per unit width. The cases test the friction of
the channel (exact implicit Manning), the bed slope term, the ghost cells at
both ends of the channel, a channel along y as well as x, coarse cells where
the bed falls by a third of the depth from one cell to the next, and the
split of the flow between the channel and the floodplain over the bank
(Neal et al. 2012, Eqs. 12 to 14).

## Files

| File | What it is |
| --- | --- |
| `normal.py` | The cases (grid, slope, channel, Manning coefficients, inflow), the normal depth (bisection in bank; chosen over the bank), the inflows and the outlet level. Run as a script it writes the files below. Its docstring gives the formulas. Python standard library only. |
| `check_normal.py` | Reads the last two plotfiles of a run and checks the depth and discharge of the channel over the cells given, a dry floodplain in bank, the depth and unit discharge of the floodplain over the bank, and the change between the two plotfiles. |
| `inputs_normal` | 60 x 3 cells of 10 m, the channel along the middle row, a `level` outlet held at the normal-depth surface, second order. Each test sets the grid, the files, the inflow and, over the bank, the floodplain friction and boundaries. |
| `channel_<case>.txt`, `bed_<case>.asc` | The channel and the floodplain bed of each case. |
| `side_overbank.txt`, `middle_overbank.txt` | The constant floodplain inflows of the over-bank case: one side row, and the floodplain of the channel row. |

| Case | Grid | Slope | Channel | Flow |
| --- | --- | --- | --- | --- |
| `inbank_x` | 60 x 10 m along x | 2e-4 | W 5 m, D 4 m, n 0.03 | Q 10 m³/s, H_n 3.3422 m |
| `inbank_y` | the same along y | 2e-4 | as `inbank_x` | as `inbank_x` |
| `coarse` | 20 x 500 m along x | 8e-4 | W 50 m, D 10 m, n 0.035 | Q 50 m³/s, H_n 1.1571 m |
| `overbank` | 60 x 10 m along x | 2e-4 | W 5 m, D 1 m, n 0.03; floodplain n 0.03 | H 1.5 m chosen, Q 7.0987 m³/s in all |

The measured errors (double precision; the bounds of `ChannelsTests.cmake`
are about 1.2 times these, or 1e-12 at round-off):

| Case | Cells | Depth | Discharge | Floodplain |
| --- | --- | --- | --- | --- |
| `inbank_x`, `inbank_y` | 3 to 56 | 4.0e-15 | 5.8e-14 | dry |
| `coarse` | 0 to 19 | 3.1e-15 | 7.0e-15 | dry |
| `overbank` | 30 to 54 | 5.31e-4 | 1.17e-3 | 1.59e-3 (depth), 1.84e-3 (unit discharge) |
| `inbank_x`, `free` outlet, order 1 | 0 to 59 | 1.88e-3 | 5.15e-3 | dry |

## Data and acknowledgements

No external data. The over-bank split of the flow follows the sub-grid
channel model of Neal, Schumann and Bates:

- J. Neal, G. Schumann and P. Bates (2012). A subgrid channel model for
  simulating river hydraulics and floodplain inundation over large and data
  sparse areas. *Water Resources Research* 48, W11506.
  https://doi.org/10.1029/2012WR012514

We thank the authors for the method. Everything here is computed by
`normal.py`; nothing needs to be downloaded.

## How to run

From the build directory:

```bash
ctest -R channels_normal --output-on-failure
```

By hand, from an empty directory:

```bash
python3 <repo>/Tests/Channels/NormalDepth/normal.py --dir .
<build>/flume <repo>/Tests/Channels/NormalDepth/inputs_normal \
    flume.bed.file=bed_inbank_x.asc flume.channels.c.file=channel_inbank_x.txt \
    flume.channels.c.inflow=10.0 flume.channels.c.outlet_level=1.222238733241725 \
    flume.init.surface_elevation=1.222238733241725
python3 <repo>/Tests/Channels/NormalDepth/check_normal.py inbank_x \
    --first 3 --last 56 --depth 1 --discharge 1 --steady 1
```

`ChannelsTests.cmake` gives the keys of each case.

## Expected Results

- **In bank, exact.** The second-order reconstruction of the channel (its
  bed, surface and discharge, with a ghost cell beyond each end) carries
  uniform flow to round-off, on 10 m cells and on 500 m cells. With
  first-order face depths the 500 m case was 20 % too shallow, and with the
  linearised friction the steady state depended on the time step.
- **Over the bank.** The floodplain of the channel row enters over the whole
  10 m of its inlet face. It reaches the unit discharge of the other rows
  about 30 cells down, so the check starts at cell 30. Each floodplain row
  has its own inflow and its own `normal_depth` outlet: the slope of the
  channel row is (1 - W / dx)² S, so that its face lets out (dx - W) q(h).
- **Free outlet at first order.** `inbank_x` with `outlet = free` and
  `flume.order = 1` starts level at the normal-depth surface and must hold
  it by itself. The depth is 1.88e-3 below the normal depth in every cell
  (the first-order error on a slope); the discharge of the first cell is
  off by 5.15e-3, that of the others by 2.56e-3. Before the face of the
  free outlet took the step of the ghost bed, the outlet depth rose to 3.8
  times the normal depth.
- **Ranks.** `inbank_x` and `overbank` also run on 3 ranks and `coarse` on
  2, with the same bounds.

## CTest

`ChannelsTests.cmake`, section "Manning normal depth":
`channels_normal_<case>_np<n>` and `channels_normal_inbank_x_free_order1_np1`.
