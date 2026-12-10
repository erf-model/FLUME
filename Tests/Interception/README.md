# Canopy interception tests

## Purpose

Check the canopy interception of `flume.interception.capacity`: each cell
holds back the rain that falls on it until its store reaches the capacity,
and only the rest reaches the ground. The store of every cell is checked
against min(P, C), with P the rain fallen and C the capacity, on flat
domains and on a sloped domain with flow and a capacity map. Further tests
check that the water balances, that the curve-number infiltration takes its
loss from the throughfall, that the store keeps its accuracy over many
steps, that a restart gives the run without a break, and that every
malformed input or file stops the run with a message naming the key and the
file. The model is in `Docs/sphinx_doc/theory/SourceTerms.rst` (Canopy
interception) and the inputs in `Docs/sphinx_doc/Inputs.rst`.

## Files

| File | What it is |
| --- | --- |
| `check_interception.py` | Reads every plotfile of a run and checks `intercepted_depth` of each cell against min(P, C), with P from a constant rate (`--rain`) or a hyetograph (`--hyetograph`) and C one value (`--capacity`) or a map (`--capacity-map`); `--flat` checks the depth and each cell's water on a still domain, `--curve-number` the loss of the throughfall, `--balance` the sum over a closed domain, and `--expect-full` and `--expect-bare` the number of full stores and of cells with no canopy. |
| `make_interception_grids.py` | Writes the `.asc` files below; running it again writes them byte for byte. |
| `inputs_rain` | 8 x 8 cells of 10 m in 4 boxes, closed, flat and dry; 36 mm/h for 1 h on a canopy of 2 mm. |
| `inputs_map` | 40 x 40 cells of 1 m in 9 boxes, walls, bed sloping towards x = 0 and y = 0, n = 0.03, second order; a hyetograph and a capacity map (both given on the command line), to 22 min. |
| `capacity_columns.asc` | 8 x 8 cells of 5 m: columns of C = 0, 0.5, 1, 2, 5, 12, 17.5 and 50 mm. |
| `bad/capacity_negative.asc` | 2 x 2 cells of 20 m, one quadrant at -1 mm. |
| `InterceptionTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The map test takes the hyetograph `Tests/Rain/hyetograph_steps.txt`; the
restart tests take `Tests/Restart/inputs_first_order` and
`Tests/Restart/check_restart.py`; the column test takes
`Tests/check_balance.py`; an abort test uses `Tests/Raster/bad/nodata.asc`.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The grids and decks are
synthetic, written for these tests. The capacities are round numbers chosen
to fill at different times of the storm; they are not taken from a
publication.

## How to run

From the build directory:

```bash
ctest -R interception --output-on-failure
```

By hand, from an empty directory:

```bash
mpiexec -n 2 <build>/flume <repo>/Tests/Interception/inputs_rain
python3 <repo>/Tests/Interception/check_interception.py icp \
    --capacity 2 --rain 36 --flat --expect-full 64
```

```bash
mpiexec -n 4 <build>/flume <repo>/Tests/Interception/inputs_map \
    flume.rain.file=<repo>/Tests/Rain/hyetograph_steps.txt \
    flume.interception.capacity_file=<repo>/Tests/Interception/capacity_columns.asc
python3 <repo>/Tests/Interception/check_interception.py icm \
    --capacity-map <repo>/Tests/Interception/capacity_columns.asc \
    --hyetograph <repo>/Tests/Rain/hyetograph_steps.txt --balance \
    --expect-full 1200 --expect-bare 200
```

## Expected Results

| Test | Result |
| --- | --- |
| `interception_rain` | every store full (2 mm) from 200 s; 34 mm on the ground at 1 h; store exact, each cell's water to 0.8 epsilons of 36 mm |
| `interception_rain_columns` | 230.4 m3 of rain, 12.8 m3 intercepted, 217.6 m3 stored |
| `interception_never_full` | C = 50 mm: 36 mm in every store, the ground dry |
| `interception_capacity_zero` | C = 0: every store exactly 0, 36 mm on the ground |
| `interception_many_steps` | a pond of 0.5 m on 2 cm cells, 132934 steps to 300 s; store exact (0.8 epsilons in single precision, where the test fails without the compensated sum) |
| `interception_map` | 1200 stores full, 200 cells with no canopy at exactly 0, 200 cells holding all 18 mm; 11.2 m3 intercepted and 17.6 m3 on the surface of 28.8 m3 of rain; store to 0.6 epsilons, sum to 2.3e-14 (bound 1e-12 plus 16 epsilons, `--balance-eps`; single precision 2.3 epsilons, from the rounding of the flowing water over 5889 steps) |
| `interception_curve_number` | CN 75: 31.14 mm lost of 34 mm of throughfall (199.276 m3), 18.324 m3 on the surface |
| `interception_restart_np1`, `_np2_np1_boxes_8` | 158 plotfiles identical to those of the run without a break; the log byte for byte on the same rank count, to 3.9e-15 on another |

The numbers are what the runs give in double precision, not the bounds the
checks use (`InterceptionTests.cmake`, `Docs/sphinx_doc/Verification.rst`).

## CTest

`interception_rain`, `interception_rain_columns`, `interception_never_full`,
`interception_capacity_zero`, `interception_many_steps`, `interception_map`,
`interception_curve_number`, `interception_restart_reference`,
`interception_restart_np1`, `interception_restart_np2_np1_boxes_8`, and the
`abort_interception_*` tests. They run on 1 to 4 ranks.
