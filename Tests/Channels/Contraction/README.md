# Steady flow through a one-cell contraction of a sub-grid channel

## Purpose

Check that a sub-grid channel (`flume.channels.*`) whose width changes
sharply from one cell to the next stays stable and reaches a steady state.
A 9 m wide channel narrows to 0.5 m in one cell. The velocity Q / (w H) of
the narrow cell is then eighteen times that of its neighbours, while both
of its faces have the mean width 4.75 m. The case tests the width ratio of
the time-step bound of the channel (Docs/sphinx_doc/theory/Channels.rst,
"Time step"): each cell bounds the step by
(|Q| / (w_min H) + sqrt(g H)) times the widest of its faces over its own
width, over dx. Without the width ratio the narrow cell emptied.

## Files

| File | What it is |
| --- | --- |
| `contraction.py` | Writes `channel_contraction.txt` and `bed_contraction.asc`; with `--check` it checks the last two plotfiles of a run. Its docstring gives the geometry and the checks. Python standard library only. |
| `inputs_contraction` | 40 x 3 cells of 10 m, the channel along the middle row, 1 m³/s at the upstream end, a `level` outlet at 2.0 m, 3000 s. Each test sets the order and the CFL number. |
| `channel_contraction.txt`, `bed_contraction.asc` | The channel (40 cells, 9 m wide, 0.5 m in cell 20, slope 1e-4) and the floodplain bed, 20 m above the channel bed. |

## Data and acknowledgements

No external data; everything is computed by `contraction.py`, and nothing
needs to be downloaded.

## How to run

From the build directory:

```bash
ctest -R channels_contraction --output-on-failure
```

By hand, from an empty directory:

```bash
<build>/flume <repo>/Tests/Channels/Contraction/inputs_contraction \
    flume.bed.file=<repo>/Tests/Channels/Contraction/bed_contraction.asc \
    flume.channels.c.file=<repo>/Tests/Channels/Contraction/channel_contraction.txt \
    flume.order=1 flume.cfl=0.9
python3 <repo>/Tests/Channels/Contraction/contraction.py --check \
    --discharge 7.6e-2 --level 1.4e-2 --steady 1e-5
```

## Expected Results

After 3000 s (double precision):

| Order | CFL | max \|Q − 1\| | max \|η − 2\| (m) | Smallest H (m) | Change between plotfiles (m) |
| --- | --- | --- | --- | --- | --- |
| 1 | 0.9 | 6.35e-2 | 6.7e-3 | 2.007 | 9.3e-8 |
| 1 | 0.5 | 6.35e-2 | 6.7e-3 | 2.007 | 1.8e-6 |
| **2** | **0.5** | 5.82e-2 | 1.17e-2 | 2.012 | 2.3e-7 |
| 2 | 0.25 | 5.82e-2 | 1.17e-2 | 2.012 | 3.3e-7 |

- The largest discharge error is that of the narrow cell. Its discharge is
  the state of the cell, not the flux of its faces, and is 6 % below the
  inflow; its neighbours are within 0.6 %.
- The surface falls by about 6 mm across the narrow cell. A contraction
  resolved by the grid would lower the surface of the narrow part by
  u² / (2 g) = 0.05 m. The scheme sees the narrow cell through faces of the
  mean width, 9.5 times wider than the cell, so a one-cell contraction is
  smoothed. This is a limit of the sub-grid model, stated in the theory
  page.
- With the width ratio removed from the time-step bound, the order-1 run
  ends with the narrow cell dry and its neighbours at −9.5 and +12 m³/s,
  and the order-2 run with a surface 4.6 m off the outlet level.

## CTest

`ChannelsTests.cmake`, section "One-cell contraction":
`channels_contraction_order1_np1`, `channels_contraction_order2_np1` and
`channels_contraction_order2_np2`.
