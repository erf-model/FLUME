# Still water over a sub-grid channel

## Purpose

Check that a level water surface over a sub-grid channel (`flume.channels.*`)
stays still: the lake at rest. The channel turns twice, so it has faces
across x and across y and two corners. Its width goes from 2 m to 6 m and
its bank from 1 m to 3 m below the floodplain, cell by cell, on a floodplain
that rises with x and y. Three levels test the channel alone, the channel
partly over its bank, and the channel under a wet floodplain everywhere.
Each level runs at both orders. The cases test the balance of the pressure
and bed-slope terms of the channel, the exchange between the channel and
the floodplain at the bank, the floodplain mass scaling psi = 1 - w_f / dx,
and dry channel cells.

## Files

| File | What it is |
| --- | --- |
| `still.py` | Writes `channel_still.txt` and `bed_still.asc`; with `--check <level>` it checks the last plotfile of a run. Its docstring gives the geometry. Python standard library only. |
| `inputs_still` | 8 x 8 cells of 10 m, walls on every side, 200 steps. Each test sets the files, the level and the order. |
| `channel_still.txt`, `bed_still.asc` | The channel (10 cells) and the floodplain bed. |

| Level | Water |
| --- | --- |
| 3.0 m | in the channel only; one channel cell is dry |
| 4.0 m | over 3 of the 10 banks and 24 of the 64 floodplain cells |
| 6.0 m | over every bank and the whole floodplain |

## Data and acknowledgements

No external data; everything is computed by `still.py`, and nothing needs to
be downloaded.

## How to run

From the build directory:

```bash
ctest -R channels_still --output-on-failure
```

By hand, from an empty directory:

```bash
<build>/flume <repo>/Tests/Channels/StillWater/inputs_still \
    flume.bed.file=<repo>/Tests/Channels/StillWater/bed_still.asc \
    flume.channels.c.file=<repo>/Tests/Channels/StillWater/channel_still.txt \
    flume.init.surface_elevation=4.0 flume.order=2
python3 <repo>/Tests/Channels/StillWater/still.py --check 4.0
```

## Expected Results

After 200 steps every depth is the level surface to 1e-12 m and every
discharge is below 1e-12 (m²/s on the floodplain, m³/s in the channel), at
both orders. The largest errors measured were 9e-14 m³/s and 1.3e-15 m. The
6 m level at second order also runs on 3 ranks.

## CTest

`ChannelsTests.cmake`, section "Still water":
`channels_still_<level>_order<order>_np<n>`.
