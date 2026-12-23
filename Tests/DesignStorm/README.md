# Design storms written by prepare_design_storm.py

## Purpose

Check `tools/prepare_design_storm.py` from the NOAA Atlas 14 files of one
place to a FLUME run. The script turns the precipitation-frequency depths
of a return period into a hyetograph that FLUME reads with
`flume.rain.type = hyetograph`. Three storms are written for Rock Valley,
Iowa (43.2050 N, 96.2950 W, Atlas 14 Volume 8):

- the 25-year 1-hour storm, from the NRCS nested distribution of NEH 630.0407
  (the middle hour of the 24-hour curve, as in NEH Example 4-5), in steps of
  6 minutes;
- the 100-year 24-hour storm, from the Atlas 14 temporal distribution of
  Volume 8 area 1, first-quartile cases, 50 %, in steps of 30 minutes,
  starting 1800 s into the run;
- the 25-year 3-hour storm, NRCS, with `--areal-reduction` of 200 square
  miles (517.998 km2): the area and duration of the worked example of TP-40,
  which reads a ratio of 0.8 from its figure 15; the table of the tool holds
  0.798.

Each storm must hold the Atlas 14 depth of its duration and return period,
the third 0.798 times it.
The case script reads that depth from the CSV file itself, not through the
tool. FLUME then rains each storm on a closed, flat, dry domain, where the
depth in every cell is the rain fallen so far. Every cell of every
plotfile must hold the rain of the hyetograph by its time, and the last
plotfile must hold the depth of the storm.

The NEH curve itself is pinned to the published worked example in
`tools/tests/test_prepare_design_storm.py` (NEH figures 4-63 to 4-69 and
4-35); this case checks the files of a real place and the run.

## Files

| File | What it is |
| --- | --- |
| `rock_valley_ia_pds_inches.csv` | The PFDS depths of Rock Valley, IA: partial-duration series, inches, 5 minutes to 60 days, return periods 1 to 1000 years. Downloaded on 3 December 2026 from the URL below; the blank lines at the end were removed. |
| `mw_1_24h_temporal.csv` | The Atlas 14 Volume 8 temporal distributions of area 1, 24 hours: quartile and all cases, deciles 10 to 90 %, at 0.5 h. Downloaded on 3 December 2026; the blank lines at the end were removed. |
| `prepare_design_storm_case.py` | Runs `prepare_design_storm.py` for the three storms and checks each hyetograph against the Atlas 14 depth read from the CSV file, times the factor of the storm (within 1e-9 of it) and its last rate (0). |
| `prepare_design_storm_sites.py` | Runs `prepare_design_storm.py --sites` on two sites at the Rock Valley point, with the PFDS file of this folder and its record put in each site folder first, so nothing is fetched. Checks each hyetograph against the one-site storm and `sites.csv` against the depth read from the CSV file. |
| `inputs` | 16 x 8 cells of 50 m, 2 boxes, closed on all sides, bed at 0, dry. The tests give `FILE=<prep>/<storm>/rain.inputs` and the stop time. The 1-hour and 3-hour storms run on 1 rank, the 24-hour storm on 2. |
| `check_design_storm.py` | Checks a run with `Tests/Rain/check_rain.py --uniform` against the hyetograph, then the last plotfile against the depth of the storm. |
| `DesignStormTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt` when numpy imports. |

## Data and acknowledgements

Both CSV files are NOAA Atlas 14 data from the Precipitation Frequency
Data Server (PFDS) of the NOAA National Weather Service, Office of Water
Prediction, Hydrometeorological Design Studies Center:

- depths: <https://hdsc.nws.noaa.gov/cgi-bin/new/fe_text_mean.csv?lat=43.2050&lon=-96.2950&data=depth&units=english&series=pds>;
- temporal distributions: <https://hdsc.nws.noaa.gov/pub/hdsc/data/mw/mw_1_24h_temporal.csv>.

Citation, as the volume gives it: S. Perica, D. Martin, S. Pavlovic, I. Roy,
M. St. Laurent, C. Trypaluk, D. Unruh, M. Yekta and G. Bonnin (2013), *NOAA
Atlas 14 Volume 8 Version 2, Precipitation-Frequency Atlas of the United
States, Midwestern States*, NOAA, National Weather Service, Silver Spring,
MD. The temporal distributions are described in its appendix A.5.

Terms, as read on 3 December 2026 at <https://www.weather.gov/disclaimer>:
information on NWS web pages is in the public domain unless noted
otherwise, and may be used for any lawful purpose so long as the user does
not claim it as their own, imply an NWS endorsement, or modify it and
present it as official. The two files are committed with that
acknowledgement; the only change is the blank lines removed at their ends.
The hyetographs written from them are derived data, not NOAA products.

The NRCS method is from W. H. Merkel, H. F. Moody and Q. D. Quan,
*National Engineering Handbook, Part 630 Hydrology, Chapter 4: Storm
Rainfall Depth and Distribution*, 210-630-H, Amend. 88, USDA Natural
Resources Conservation Service, August 2019 (sections 630.0405 to
630.0407).

The areal reduction factor is from figure 15 of D. M. Hershfield (1961),
*Rainfall Frequency Atlas of the United States*, U.S. Weather Bureau
Technical Paper No. 40, served by the NOAA National Weather Service at
<https://www.weather.gov/media/owp/oh/hdsc/docs/TechnicalPaper_No40.pdf>.
The paper is not redistributed; only the factor traced from the figure is
used.

Thanks to the Hydrometeorological Design Studies Center of the NOAA
National Weather Service, and to the authors of NOAA Atlas 14, for the
precipitation-frequency estimates, the temporal distributions and the
PFDS that serves them. Thanks to the authors of NEH 630 chapter 4 and to
NRCS for a procedure documented in enough detail to reproduce. Thanks to
D. M. Hershfield and the U.S. Weather Bureau for the area-depth curves.

## How to run

From the build directory (the tests are registered when numpy imports):

```bash
ctest -R design_storm --output-on-failure
```

By hand, from an empty directory:

```bash
python3 <repo>/Tests/DesignStorm/prepare_design_storm_case.py prep <repo>/tools
```

```bash
<build>/flume <repo>/Tests/DesignStorm/inputs FILE=prep/nrcs_25y_1h/rain.inputs flume.stop_time=3600
```

```bash
python3 <repo>/Tests/DesignStorm/check_design_storm.py storm prep/nrcs_25y_1h/hyetograph.txt 64.262
```

For the 24-hour storm, use `mpiexec -n 2`, `prep/atlas14_100y_24h`,
`flume.stop_time=90000` and `167.386`. For the 3-hour storm, use
`prep/areal_25y_3h`, `flume.stop_time=10800` and `70.334124`.

The sites check, after the first command:

```bash
python3 <repo>/Tests/DesignStorm/prepare_design_storm_sites.py sites <repo>/tools prep/nrcs_25y_1h
```

## Expected Results

| Storm | Atlas 14 depth | Lines of `hyetograph.txt` | Peak rate | From |
| --- | --- | --- | --- | --- |
| 25-year 1-hour, NRCS | 2.53 in = 64.262 mm | 11 (10 steps of 360 s and the closing 0) | 216.002 mm/h | 1800 s |
| 100-year 24-hour, Atlas 14 area 1, first quartile, 50 % | 6.59 in = 167.386 mm | 50 (a 0 from t = 0, 48 steps of 1800 s from 1800 s, the closing 0 at 88200 s) | 29.0917 mm/h | 7200 s |
| 25-year 3-hour, NRCS, 517.998 km2 | 3.47 in = 88.138 mm, times 0.798 = 70.334 mm | 31 (30 steps of 360 s and the closing 0) | 172.369 mm/h | 5400 s |

The 1-hour storm is symmetric about its middle except for its peak 6
minutes (1800 s to 2160 s), which hold the 6-minute depth of NEH step 8,
0.778 + 0.2 (1.14 - 0.778) = 0.8504 in, so 216.002 mm/h. The
first-quartile storm puts most of its rain in the first 6 hours.

The CTests check that every cell of every plotfile holds the rain fallen by
its time within the bound of `check_rain.py`, that both discharges stay 0,
that the water balance closes, and that the last plotfile holds the depth
of the storm within 1e-6 of it (1e-3 in single precision). In the runs made for
this case the largest differences were 3e-17 m in every plotfile and 3e-14
mm after the storm in double precision, 5e-6 mm in single precision, and
the balance residual was 0; these figures are not pinned.

The 25-year incremental intensity of Rock Valley falls at every duration
from 5 minutes to 24 hours, so `design_storm.txt` holds no note. (The NEH
worked example of Columbus, OH, rises once, at 6 hours; the unit tests pin
that note.)

## CTest

| Test | What it checks |
| --- | --- |
| `design_storm_prep` | Writes the three storms; each hyetograph holds the Atlas 14 depth, the third 0.798 times it, within 1e-9 and ends at 0. Fixture of the three runs. |
| `design_storm_nrcs` | 1 rank (so it runs without MPI too), to 3600 s. FLUME prints the hyetograph line with its peak (216.00... mm/h); every plotfile holds the rain of the hyetograph; the last holds 64.262 mm. |
| `design_storm_atlas14` | 2 ranks, to 90000 s. Peak 29.09... mm/h; every plotfile holds the rain of the hyetograph; the last holds 167.386 mm. |
| `design_storm_areal` | 1 rank, to 10800 s. Peak 172.36... mm/h; every plotfile holds the rain of the hyetograph; the last holds 70.334 mm. |
| `design_storm_sites` | `--sites` on two sites (`rock_valley`, `Rock-Valley.2`): each hyetograph byte for byte that of `design_storm_prep`'s 1-hour storm, each `pfds.csv` unchanged, `sites.csv` with both sites, 2.53 in and `kept`. Needs `design_storm_prep`. |

Each check was proven by a one-line change: taking the 24-hour depth for
every duration makes `design_storm_prep` fail (127.5 mm for 64.262 mm), a
rate of 0 in the second step makes it fail for the three storms, and a wrong
expected depth (64.0 mm) makes `check_design_storm.py` fail. Writing the
whole record line into the `pfds_source` column of `sites.csv` makes
`design_storm_sites` fail.
