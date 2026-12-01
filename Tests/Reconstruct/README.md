# Reconstruction of one cell

## Purpose

Check the second-order reconstruction of a cell (`flume::reconstruct`,
`Source/FLUME_Reconstruct.H`) on its own, with and without the wet bed slope
(`flume.wet_bed_slope`). With the wet bed slope and both neighbours wet, the
bed on the sides takes the limited slope of the bed alone and the depth the
rest of the surface, as long as that depth difference is at most the depth
of the cell. The test shows each branch: the bed slope used, the bed slope
refused at a step of the bed larger than the depth (where it would give a
side below 0 deep), and the bed slope not used next to a dry cell. The model
is in `Docs/sphinx_doc/theory/Discretization.rst`.

## Files

| File | What it is |
| --- | --- |
| `reconstruct_unit.cpp` | A driver linked to the FLUME library: three cells of still water along x, cell 1 reconstructed in six cases (three states, each with and without the wet bed slope). Its header gives each state and the sides expected. |
| `ReconstructTests.cmake` | The CTest definition, included from `Tests/CMakeLists.txt`. |

## Data and acknowledgements

No data. The states are made up for the test.

## How to run

From the build directory:

```bash
ctest -R reconstruct_unit --output-on-failure
```

or run `<build>/reconstruct_unit` (at the root of the build tree) by hand.

## Expected Results

Every depth and bed is a sum of powers of 2, so each side is checked for
equality, in double and in single precision:

| Case | Depths on the sides | Beds on the sides |
| --- | --- | --- |
| smooth slope, wet bed slope | 0.875, 0.625 | -0.25, 0.25 |
| smooth slope, without | 0.75, 0.75 | -0.125, 0.125 |
| step larger than the depth, both settings | 0.125, 0.125 | 0, 0 |
| next to a dry cell, both settings | 0.875, 0.625 | -0.125, 0.125 |

The run prints `PASS: 6 cases`.

## CTest

`reconstruct_unit`, serial. It fails when the guard on the step is removed
(a side 0.125 m below 0 deep), when the wet bed slope is used next to a dry
cell, and when the flag is ignored either way.
