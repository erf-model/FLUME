# Neal et al. (2012) test 2: sub-grid channel against a fine grid

## Purpose

Compare a sub-grid channel (`flume.channels.*`) on coarse cells with a fine
grid that resolves the same channel, after the second synthetic test of
Neal, Schumann and Bates (2012, supporting information, Figs. S1, S3 and
S4). A 100 m wide channel runs down a 10 km by 500 m valley. A flood goes
over the bank, spreads over the floodplain and drains back. The fine grid
has 100 m cells, so the channel is one row of cells cut into the bed. The
coarse grid has 500 m cells, one row of 20, with the channel inside it. The
test checks the exchange between the channel and the floodplain at the bank
in both directions, mass conservation over a flood, and the steady normal
depth after it.

## Files

| File | What it is |
| --- | --- |
| `neal.py` | Writes the beds, the channel file and the test hydrograph. Its docstring lists every choice the paper leaves open. With `--s03 <eps>` it also reads the inflow of Fig. S3a from the user's copy of the supplement file (see below). Python standard library; `--s03` needs Ghostscript. |
| `check_neal.py` | Reads the gauge files at the three control points: the normal depth at the end, and, for the sub-grid run, the peak level, peak time and largest level difference against the fine run, with a bound for each point. For the run without the channel it requires a largest level difference of at least 3 m. |
| `inputs_fine` | 100 x 5 cells of 100 m, a `discharge` inlet on the channel row, a `normal_depth` outlet. |
| `inputs_subgrid` | 20 x 1 cells of 500 m, channel `c` with an inflow file and a `free` outlet, a `normal_depth` outlet for the floodplain. |
| `inputs_nochannel` | The same 500 m grid without the channel: the inflow enters through a `discharge` segment over the upstream face. |
| `bed_fine.asc`, `bed_subgrid.asc`, `channel_subgrid.txt` | The beds and the channel (written by `neal.py`). |
| `channel_reversed.txt` | The rows of `channel_subgrid.txt`, downstream first: a restart with it from a checkpoint of `channel_subgrid.txt` must stop. |
| `channel_widened.txt`, `channel_lowered.txt` | `channel_subgrid.txt` with row 3 120 m wide, and with the bed of row 20 0.5 m lower: a restart with either must stop too. |
| `inflow_test.txt` | The test hydrograph: 100 m³/s, a rise to 1600 m³/s at 40 000 s, back to 100 m³/s at 80 000 s, end at 120 000 s. |

The paper gives neither the slope, the Manning coefficients, the cell sizes
nor the downstream boundary. This rebuild takes a slope of 8e-4, n = 0.035
everywhere, a bankfull depth of 4.35 m (Fig. S4) and uniform flow at the
outlet. The control points are at x = 250, 4750 and 9750 m on the channel
axis, the centres of sub-grid cells 0, 9 and 19 (Fig. S1: about 400, 4700
and 9650 m). The numbers below are therefore those of this rebuild, not
those of the paper.

## Data and acknowledgements

The test is that of J. Neal, G. Schumann and P. Bates:

- J. Neal, G. Schumann and P. Bates (2012). A subgrid channel model for
  simulating river hydraulics and floodplain inundation over large and data
  sparse areas. *Water Resources Research* 48, W11506.
  https://doi.org/10.1029/2012WR012514

We thank the authors for the method and for the supporting information
(data set DS01, files `wrcr13623-sup-0001` to `-0004`), from which the
geometry and the inflow are taken.

No file of the supplement is redistributed here, and its licence is not
stated. The CTest hydrograph is a shorter flood written by `neal.py`. To run
the full flood of Fig. S3a, download the supplement from the journal page of
the paper and run `neal.py --s03 wrcr13623-sup-0004-s03.eps`. This reads the
101-point inflow from the vector paths of the figure into
`inflow_s03.txt`, on the user's own machine.

## How to run

From the build directory:

```bash
ctest -R channels_neal --output-on-failure
```

By hand, the full flood, from an empty directory with the supplement file:

```bash
python3 <repo>/Tests/Channels/Neal/neal.py --dir . --s03 wrcr13623-sup-0004-s03.eps
<build>/flume <repo>/Tests/Channels/Neal/inputs_subgrid \
    flume.channels.c.inflow_file=inflow_s03.txt flume.stop_time=5441000
```

and the same with `inputs_fine` and `flume.bc.in.file=inflow_s03.txt` in a
second directory holding `bed_fine.asc`.

## Expected Results

**CTest hydrograph** (120 000 s; fine run 4.3 s, sub-grid 0.4 s on one
core):

| | CP1 | CP2 | CP3 |
| --- | --- | --- | --- |
| Peak level, sub-grid − fine (m) | −0.023 | +0.091 | +0.071 |
| Peak time, sub-grid − fine (s) | +143 | −37 | +357 |
| Largest level difference (m) | 0.19 | 0.31 | 0.89 |
| RMS level difference (m) | 0.056 | 0.082 | 0.217 |

- The largest differences are on the falling limb, when the water returns
  to the bank (61 000 to 69 500 s). Bounds, CP1 to CP3: peak 0.03, 0.11
  and 0.086 m; peak time 172, 45 and 430 s; largest difference 0.23, 0.38
  and 1.08 m.
- At the end the sub-grid depth is the Manning normal depth of its
  rectangular channel (1.146708 m) to 2.5e-13 at all three points. The fine
  grid is the wide-channel normal depth (1.136354 m) to 3.2e-5 at CP1 and
  CP2.
- The water balance closes to 2.6e-7 m³ of 5.7e7 m³ on the sub-grid and
  to 0 on the fine grid. The sub-grid run gives the same numbers on 2
  ranks.
- The same 500 m grid without the channel (`inputs_nochannel`) misses the
  fine levels by up to 3.65, 3.70 and 3.84 m, and its peaks by +1.39,
  +1.39 and +1.54 m. CTest requires at least 3 m at each point.

**Full flood of Fig. S3a** (5.441e6 s, 141 to 1632 m³/s; not in CTest),
levels compared every 1000 s from 100 000 s:

| | CP1 | CP2 | CP3 |
| --- | --- | --- | --- |
| Peak level, sub-grid − fine (m) | −0.027 | +0.093 | +0.045 |
| Peak time, sub-grid − fine (s) | +165 | −280 | +419 |
| Largest level difference (m) | +0.150 | +0.165 | +0.517 |
| RMS level difference (m) | 0.074 | 0.088 | 0.169 |

The sub-grid run took 225 259 steps and the fine run 1 363 867. The water
balance residual was 1.3e-5 m³ of 3.5e9 m³ on the sub-grid and 0 on the
fine grid.

## CTest

`ChannelsTests.cmake`, section "Neal et al. (2012) test 2":
`channels_neal_fine_np1` (fixture), `channels_neal_subgrid_np<n>` and
`channels_neal_nochannel_np1`.
Section "Restart": `channels_restart_np2` and `channels_restart_np2_np3`,
from the checkpoint at step 2000 of `channels_neal_subgrid_np2`;
`abort_channels_restart_moved`, `_widened` and `_lowered`, from that of
`channels_neal_subgrid_np1`, which builds without MPI also have.
