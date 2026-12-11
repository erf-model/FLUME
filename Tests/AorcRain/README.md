# AORC rain written by prepare_rain.py --aorc

## Purpose

Check `tools/prepare_rain.py --aorc` through to a FLUME run. The tool
writes the gridded rain of a run from the Analysis of Record for
Calibration (AORC) of the NOAA Office of Water Prediction: the total
precipitation of each hour, from yearly Zarr stores, from February 1979 on.

Here the tool reads a synthetic AORC store whose rain is known by
construction. Every value it writes is compared with the value written by
hand, and FLUME then runs on the rain:

- **hourly:** 36 mm in the hour after the run starts: 36 mm/h.
- **two_hours:** 36 mm and then 72 mm in the next two hours: 36 mm/h for
  3600 s, then 72 mm/h.

The store also holds 99 mm in the hour before the run and 5 mm in the hour
after it. A tool that took the time of a value as the start of its hour,
or read one hour too many, would write those.

On the closed, flat, dry domain the water stays level and still, so the
depth of every cell must be the rain fallen by its time (the check of
`Tests/Rain`).

The tool is described in `tools/README.md` (Rain from AORC) and
`Docs/sphinx_doc/Preprocessing.rst`.

## Files

| File | What it is |
| --- | --- |
| `run_aorc_prep.py` | Writes the store of four hours with numpy and json alone (not with `tools/flume_prep`), afresh every run; runs `prepare_rain.py --aorc` on it into `out/`; checks every rain grid, its header, the times of `rain/index.txt` and `rain.inputs` against the values written in the script. For `two_hours` it also writes `hyetograph.txt` by hand. |
| `inputs_flat` | `Tests/Rain/inputs_flat` (24 x 16 cells of 2 m, walls, bed at 0) moved to the grid's place in UTM, with gridded rain held in steps; 1200 s. |
| `AorcRainTests.cmake` | The CTest definitions, included from the tools block of `Tests/CMakeLists.txt`. |

The store has the layout of the real ones on the NOAA bucket (checked on
the store of 2013): a Zarr version 2 group `<year>.zarr` with the arrays
`time` (seconds since 1970, the end of each hour), `latitude` and
`longitude` (cell centres, 0.008333 degree apart, south and west first)
and `APCP_surface` (time, latitude, longitude) of 16-bit integers times
0.1, in kg/m^2, missing value -32767. Its chunks are 2 x 8 x 8 and not
compressed (the real ones are larger and compressed with zstd); GDAL reads
both. It covers 20 x 20 cells from 34.13 N, 118.18 W, around the run's
grid: 24 x 16 cells of 2 m in UTM zone 11N (EPSG:26911) from (395000,
3783000), in Altadena, California. The run starts at 2025-02-13 13 UTC.

## Theory

AORC holds, at each time, the depth D (mm) of the hour that ends then. A
depth over one hour is the rate D mm/h, held over the hour
(`flume.rain.interpolation = step`). Each rain cell takes the area-weighted
mean of the AORC cells under it (the exact weights of
`flume_prep/mrms.py`). On the flat, closed domain every cell then holds
the depth $I(t) = \int_0^t r\,dt$: 36 mm/h is 12 mm at 1200 s, and
36 mm/h to 3600 s then 72 mm/h is 36 + 36 = 72 mm at 5400 s.

## Data and acknowledgements

The tests download nothing. The store is synthetic, written by
`run_aorc_prep.py`. Its layout is that of AORC version 1.1 of the NOAA
Office of Water Prediction, served on the NOAA Open Data Dissemination
bucket `noaa-nws-aorc-v1-1-1km` (<https://registry.opendata.aws/noaa-nws-aorc/>),
read on 10 December 2026. NOAA data disseminated through NODD are open to
the public; NOAA asks for attribution and that modified data not be
presented as original. No AORC file is used or redistributed here. Thanks
to the NOAA Office of Water Prediction for AORC, and to the NODD program
and Amazon Web Services for hosting it.

## How to run

From the build directory:

```bash
ctest -R aorc_prep --output-on-failure
```

By hand, from the repository:

```bash
python3 Tests/AorcRain/run_aorc_prep.py tools /tmp/ao two_hours
```

## Expected Results

- `aorc_prep_*_prep`: `0 cells differ from` the value written by hand for
  every grid, then `PASS`.
- `aorc_prep_hourly` and `aorc_prep_two_hours`: no depth difference in
  any cell of any plotfile, discharges 0, `PASS`. The hourly run stops at
  1200 s (12 mm); the two-hour run at 5400 s (72 mm).

The real AORC rain of the storm of September 2013 over Bear Creek is in
`Tests/BearCreek`.

## CTest

| Test | Ranks | Checks |
| --- | --- | --- |
| `aorc_prep_hourly_prep` | 1 | The hourly rain grid written by the tool. |
| `aorc_prep_two_hours_prep` | 1 | The rain grids of two hours. |
| `aorc_prep_hourly` | 2 | Every depth equal to 36 mm/h fallen. |
| `aorc_prep_two_hours` | 1 | Every depth equal to the hyetograph written by hand. |

Labels `tools` (the `_prep` tests) and `regression` and `tools` (the
others); registered when the packages of `tools/` import; without MPI
only the `_prep` tests run. A tool that labels each hour by its start, or
drops the scale factor, fails both `_prep` tests.
