# Unit-hydrograph inflows written by prepare_unit_hydrograph.py

## Purpose

Check `tools/prepare_unit_hydrograph.py` from a rain to a FLUME run. The
script turns the rain on a basin outside the domain into an inflow by the
NRCS dimensionless unit hydrograph (`Docs/sphinx_doc/Preprocessing.rst`,
"Inflow of a basin outside the domain"). Three things are checked here:

- one block of rain against the closed form: the inflow is then one unit
  hydrograph, with its peak at Tp = step/2 + 0.6 Tc, a peak of
  (484 / 645.33) A Q / Tp times the volume factor the script reports, and
  the volume A Q to round-off;
- that FLUME reads the keys and the table the script writes, and takes
  that volume;
- the method beside rain on the grid, for the one basin where both are
  cheap and the run has a closed form: an impermeable plane. The
  difference is stated; it is not an accuracy of either method.

The method itself is pinned to the handbook's worked example in
`tools/tests/test_prepare_unit_hydrograph.py`.

## Files

| File | What it is |
| --- | --- |
| `hyetograph_block.txt` | 300 mm/h for 48 s, then 0: 4 mm in one block. |
| `hyetograph_burst.txt` | 50 mm/h for 180 s, then 0: 2.5 mm. |
| `prepare_unit_hydrograph_case.py` | Runs the script for the block (0.1 km2, time of concentration 0.1 h, curve number 100) and for the plane as a basin (200 m2, time of concentration 349.1 s from the kinematic wave, curve number 100; once with the standard curve, once with a peak rate factor of 300), and checks each table from its file. |
| `inputs_basin` | 20 x 20 cells of 2 m in 4 boxes, closed, 0.5 m of still water. The test gives `FILE=<prep>/block/unit_hydrograph.inputs`. |
| `inputs_plane` | The plane of `Tests/Rain/inputs_plane` on 400 x 2 cells of 0.25 m by 1 m: slope 0.01, Manning n 0.01, an outflow side at x = 100 m, order 2, to 1500 s. The test gives the burst as `flume.rain.file`. |
| `check_unit_hydrograph.py` | Reads `water_balance.txt` of the plane run and an inflow table: the rain and the table volume, the water left on the plane, the run's peak against a closed form, and the peak and centroid of the table against those of the run within given bounds. |
| `UnitHydrographTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt` when numpy imports. |

## Data and acknowledgements

Every rain and basin here is synthetic, written for these tests. No
external data are used or redistributed, and nothing needs to be
downloaded.

The method is from USDA Natural Resources Conservation Service, *National
Engineering Handbook, Part 630 Hydrology, Chapter 16: Hydrographs*,
210-VI-NEH, March 2007, a U.S. Government publication. Thanks to its
authors and to NRCS for the dimensionless unit hydrograph and a worked
example with every number printed.

## How to run

From the build directory (the tests are registered when numpy imports):

```bash
ctest -R unit_hydrograph --output-on-failure
```

By hand, from an empty directory:

```bash
python3 <repo>/Tests/UnitHydrograph/prepare_unit_hydrograph_case.py prep <repo>/tools
```

```bash
<build>/flume <repo>/Tests/UnitHydrograph/inputs_basin FILE=prep/block/unit_hydrograph.inputs
```

```bash
python3 <repo>/Tests/check_balance.py --expect-final inflow_up=400 stored=1200 --rtol 1e-9
```

The plane, in a new directory inside that one (`mkdir plane` and `cd plane`):

```bash
<build>/flume <repo>/Tests/UnitHydrograph/inputs_plane flume.rain.file=<repo>/Tests/UnitHydrograph/hyetograph_burst.txt
```

```bash
python3 <repo>/Tests/UnitHydrograph/check_unit_hydrograph.py ../prep/plane/inflow_plane.txt --rain-volume 0.5 --run-peak 9.21008e-4 0.01 --peak-ratio 1.55 1.62 --centroid-delay -75 -55 --left-max 0.06 --also ../prep/plane/inflow_plane300.txt 1.01 1.07
```

## Expected Results

One block of rain (`prep/block`):

| Quantity | Closed form | Script |
| --- | --- | --- |
| Block | 2/15 x 360 s = 48 s | 48 s |
| Time of the peak | Tp = 24 + 0.6 x 360 = 240 s | 240 s |
| Peak | 0.75 x 1e5 m2 x 0.004 m / 240 s = 1.25 m3/s, times the volume factor | 1.249413 m3/s (factor 0.99953) |
| Volume | 1e5 m2 x 0.004 m = 400 m3 | 400 m3 within 1e-12 |
| Last time | 5 Tp = 1200 s | 1200 s, 26 values |

FLUME on its keys: the `inflow_up` column of the water balance ends at
400 m3 and the stored water at 1200 m3, within 1e-9 (1e-5 in single
precision).

The plane, 50 mm/h for 180 s (0.5 m3 on 200 m2):

| Quantity | Rain on the grid (FLUME) | Unit hydrograph, standard curve | Unit hydrograph, peak rate factor 300 |
| --- | --- | --- | --- |
| Peak (m3/s) | 9.235e-4 | 1.4645e-3 | 9.615e-4 |
| Peak over the run's | 1 | 1.586 | 1.041 |
| Time of the peak (s) | a plateau from about 180 s to 398 s | 326 | 326 |
| Centroid of the discharge (s) | 433 (to 1500 s) | 368 | 454 |
| Volume (m3) | 0.4757 out by 1500 s, 4.9 % still on the plane | 0.5 | 0.5 |

The run agrees with the kinematic wave: under a burst shorter than the
time of concentration the outlet holds sqrt(S0)/n (i D)^(5/3) W =
9.210e-4 m3/s until the wave from the upper end arrives (398 s); FLUME
gives 9.235e-4, 0.3 % above. The standard curve puts the same volume into
a peak 59 % higher, with its centroid 65 s before that of the water that
left the plane by 1500 s (the 4.9 % still on the plane leaves later, so
the centroid of the whole recession is later still). A plane sheds a short
burst as a flat-topped wave, and the standard curve was drawn from natural
watersheds, so the two need not agree; a peak rate factor of 300 brings
the peak within about 4 %. The time of concentration used here is the
time to equilibrium under 50 mm/h; on a plane it depends on the rain
rate. The case shows what the tool cannot know by itself:
the time of concentration and the peak rate factor decide the peak, and
they are the user's. The bounds of the CTest (1.55 to 1.62, 55 to 75 s,
1.01 to 1.07) hold these numbers in place; they are not tolerances of the
method.

## CTest

| Test | Ranks | What it checks |
| --- | --- | --- |
| `unit_hydrograph_prep` | none | The script on both cases; each table from its file (above). Label `tools`. |
| `unit_hydrograph_inflow` | 1 | The run prints the inflow line with 26 entries, linear in time, up to 1.2494 m3/s; the water balance has the columns `stored` and `inflow_up`, ending at 1200 and 400 m3. Labels `regression`, `tools`. |
| `unit_hydrograph_plane_rain` | 1 | The plane run beside the two tables, with the bounds above; the run's peak within 1 % of the kinematic-wave plateau; at most 6 % of the rain left on the plane. Labels `regression`, `tools`. |

Both runs are on 1 rank so that a build without MPI registers them. The
unit tests of the script (`tools_prepare_unit_hydrograph`, or
`tools_pytest` where the geospatial packages import) run 89 tests; the one
of `--basin-crs` needs pyproj and is skipped without it.
