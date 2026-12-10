# HRRR forecast rain written by prepare_rain.py --hrrr

## Purpose

Check `tools/prepare_rain.py --hrrr` through to a FLUME run. The tool
writes the gridded rain of a run from the forecast rain of the
High-Resolution Rapid Refresh (HRRR) of NOAA: the total precipitation
(APCP) of each hour, or of each 15 minutes, of one forecast cycle. With
`--members N` it writes N cycles, the newest and those 1, 2, ... hours
before it (a time-lagged ensemble), each in its own folder, with a
scenario table for `tools/run_scenarios.py`.

Here the tool reads synthetic HRRR messages whose rain is known by
construction. Every value it writes is compared with the value written by
hand, and FLUME then runs on the rain:

- **hourly:** 36 mm in the hour after the run starts: 36 mm/h.
- **quarter:** 9 mm and then 18 mm in two 15-minute intervals: 36 mm/h for
  900 s, then 72 mm/h.
- **members:** three cycles, 2, 4 and 6 mm in the same hour: one folder
  each and `members.csv`, the table `run_scenarios.py` reads.

On the closed, flat, dry domain the water stays level and still, so the
depth of every cell must be the rain fallen by its time (the check of
`Tests/Rain`).

The tool is described in `tools/README.md` (Forecast rain from HRRR) and
`Docs/sphinx_doc/Preprocessing.rst`.

## Files

| File | What it is |
| --- | --- |
| `run_hrrr_prep.py` | Writes the HRRR messages of a mode (`hourly`, `quarter` or `members`) with rasterio alone; runs `prepare_rain.py` on them into `out/`; checks every rain grid, its header, the times of `rain/index.txt`, `rain.inputs` and, for `members`, `members.csv` against the values written in the script, without `tools/flume_prep`. For `quarter` it also writes `hyetograph.txt` by hand. |
| `inputs_flat` | `Tests/Rain/inputs_flat` (24 x 16 cells of 2 m, walls, bed at 0) moved to the grid's place in UTM, with gridded rain held in steps; 1200 s. |
| `HrrrRainTests.cmake` | The CTest definitions, included from the tools block of `Tests/CMakeLists.txt`. |

The messages have the layout of the real ones in the NOAA bucket (checked
on the files of the cycle 2025-02-13 12 UTC): one GRIB2 message of product
template 4.8 (APCP, an accumulation over one interval, reference time the
cycle), unit kg m-2, on HRRR's Lambert conformal grid (standard parallel
and origin 38.5 N, central meridian 97.5 W, sphere of 6371229 m) of 3 km
cells. GDAL reads their reference time, interval start and valid time as
it reads the real ones. They cover 7 x 6 cells of the CONUS grid from
column 268 and row 615 (from the north), around the run's grid: 24 x 16
cells of 2 m in UTM zone 11N (EPSG:26911) from (395000, 3783000), in
Altadena, California. The cycle is 2025-02-13 12 UTC; the run starts at
13 UTC, 1 h after it, so its first hour is in the file of forecast hour 2
(`wrfsfcf02`).

## Theory

HRRR holds, in each file of forecast hour h, the rain of hour h alone
(`{h-1}-{h} hour acc fcst`) and, from December 2020, the rain of each 15
minutes in the sub-hourly files (`{m-15}-{m} min acc fcst`). A depth D
(mm) over an interval of S minutes is the rate

$$r = D \, \frac{60}{S} \quad \text{mm/h},$$

held over the interval (`flume.rain.interpolation = step`). Each rain cell
takes the area-weighted mean of the HRRR cells under it (the exact weights
of `flume_prep/mrms.py`). On the flat, closed domain every cell then holds
the depth $I(t) = \int_0^t r\,dt$: 36 mm/h is 12 mm at 1200 s, and
36 mm/h to 900 s then 72 mm/h is 9 + 6 = 15 mm at 1200 s.

## Data and acknowledgements

The tests download nothing. The HRRR messages are synthetic, written by
`run_hrrr_prep.py`. Their layout is that of the HRRR output files of the
NOAA Global Systems Laboratory and the NCEP Environmental Modeling Center,
served on the NOAA Open Data Dissemination bucket `noaa-hrrr-bdp-pds`
(<https://registry.opendata.aws/noaa-hrrr-pds/>), read on 10 December
2026. NOAA data disseminated through NODD are open to the public; NOAA asks
for attribution and that modified data not be presented as original. No
HRRR file is used or redistributed here. Thanks to the NOAA Global
Systems Laboratory and the NCEP Environmental Modeling Center for HRRR
and its open output, and to the NODD program and Amazon Web Services for
hosting it.

The live check below reads the real files of 13 February 2025 (fetched by
the tool with `--download`) and the MRMS radar rain of NOAA, on the same
bucket program (`noaa-mrms-pds`). Neither is kept in the repository.

## How to run

From the build directory:

```bash
ctest -R hrrr_prep --output-on-failure
```

By hand, from the repository:

```bash
python3 Tests/HrrrRain/run_hrrr_prep.py tools /tmp/hr quarter
```

The live check: four HRRR members for the storm of 13 February 2025 over
the Las Flores Canyon basin of `Tests/EatonLasFlores` (36 rain messages,
about 0.5 MB each, under a minute):

```bash
python3 tools/prepare_rain.py --crs EPSG:26911 --lower 395900 3784950 --cells 180 490 --cell 5 --rain-cell 100 --start 2025-02-13T18:00Z --end 2025-02-14T03:00Z --hrrr 2025-02-13T12:00Z --members 4 --data data --download --out hrrr_members
```

The same command with `--data <MRMS folder>` and no `--hrrr` gives the
MRMS rain of the same hours (`MultiSensor_QPE_01H_Pass2`, the default).

## Expected Results

- `hrrr_prep_*_prep`: `0 cells differ from` the value written by hand for
  every grid, then `PASS`.
- `hrrr_prep_hourly` and `hrrr_prep_quarter`: `largest depth difference
  0 m` in every cell of every plotfile, discharges 0, `PASS`. The runs
  stop at 1200 s: 12 mm at 36 mm/h, and 9 + 6 = 15 mm for the quarter
  rain, whose second interval ends at 1800 s, after the run.

The live check, 18 UTC 13 February to 03 UTC 14 February 2025, over the
900 x 2450 m domain of the basin (mean over the domain, largest cell,
largest rate of a 100 m cell):

| Rain | Cycle | Domain mean, mm | Largest, mm | Peak rate, mm/h |
| --- | --- | --- | --- | --- |
| HRRR | 12 UTC | 52.58 | 61.93 | 13.48 |
| HRRR | 11 UTC | 60.30 | 68.37 | 14.86 |
| HRRR | 10 UTC | 62.14 | 72.02 | 17.90 |
| HRRR | 09 UTC | 60.40 | 71.34 | 18.22 |
| HRRR, 15 min | 12 UTC | 52.58 | 61.93 | 17.43 |
| MRMS, 1 h | (observed) | 46.38 | 47.50 | 9.40 |

The 15-minute rain of the 12 UTC cycle sums to the same depth as its
hourly rain, with a higher peak. The four members span 52.6 to 62.1 mm,
13 to 34 % above MRMS over the domain. The gauges of `Tests/EatonLasFlores` show rates 3
to 4.4 times those of MRMS there, so these numbers show the spread of the
forecasts, not their skill.

## CTest

| Test | Ranks | Checks |
| --- | --- | --- |
| `hrrr_prep_hourly_prep` | 1 | The hourly rain grids written by the tool. |
| `hrrr_prep_quarter_prep` | 1 | The 15-minute rain grids, as rates. |
| `hrrr_prep_members_prep` | 1 | Three members and `members.csv`. |
| `hrrr_prep_hourly` | 2 | Every depth equal to 36 mm/h fallen. |
| `hrrr_prep_quarter` | 1 | Every depth equal to the hyetograph written by hand. |

Labels `tools` (the `_prep` tests) and `regression` and `tools` (the
others); registered when the packages of `tools/` import; without MPI
only the `_prep` tests run. A tool that writes the 15-minute depths as
rates without the factor 60/S fails `hrrr_prep_quarter_prep`; one rain
cell of a grid changed by 0.1 mm/h fails `hrrr_prep_quarter` and
`hrrr_prep_hourly`.
