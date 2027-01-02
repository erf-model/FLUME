# North Clear Creek near Black Hawk, Colorado, September 2013: a transfer test

## Purpose

The Bear Creek case (`Tests/BearCreek`) fitted its soil-water values with
the record of its own gauge in hand, on one storm. This case asks what
those values give on another basin of the same storm, with nothing
changed: North Clear Creek above its mouth near Black Hawk (USGS gauge
06718550, 60.0 mi2). The gauges of the two basins are 13.9 km apart and
the centres of the basins 21.8 km. Both are steep, forested foothill
basins on the east side of the Front Range, and the rain of AORC over the
180 hours is nearly the same on both in total (189.5 mm here, 187.3 mm on
Bear Creek).

The workflow, the options and the run values are those of the last Bear
Creek run (`lateral_ksat`, PR #129): the same prepare options, the same
deck values, the same Manning table, the same two run keys. Only the site
differs (the grid, the gauge and the side of the run domain the creek
leaves through). The case was prepared once and run once, and no value
was changed after the run. A second run of each basin on cells of 60 m
and three checks of the inputs (rain gauges, the gauge records to 1
November, regulation) follow under Expected Results; they show that the
result depends on the grid as much as on the basin. Values fitted to this
basin's own record come last (Values fitted to this basin).

**The result: the values do not transfer.** FLUME passes 4.2 times the
recorded event volume at the gauge, with a peak 3.2 times the recorded
one; the Nash-Sutcliffe efficiency of the event flow is -28.4. The times
are close: the main rise comes within about an hour of the record's. On
Bear Creek the same values gave 0.72 of the recorded volume and an
efficiency of 0.773. FLUME gives the two basins about the same runoff (17
% of the rain here, 14 % on Bear Creek); the records differ by a factor
of 4.8 (4 % here, 19 % on Bear Creek).
Nothing in the open data the case is built from (terrain, SSURGO, land
cover, AORC rain) tells the two basins apart that much, and the soil-water
model has no fitted value that could (Expected Results). With four values
fitted to its own record, and a valley width of 10 m, the volume here is
1.27 times the record's and the efficiency -0.138 at 30 m.

The case:

| Item | Value |
| --- | --- |
| Grid | 26.4 km (x, east) by 16.5 km (y, north) in UTM zone 13N (EPSG:26913), lower corner 442100 E, 4398100 N, 880 x 550 cells of 30 m |
| Basin | the cells that drain to the gauge (as in Bear Creek): 155.35 km2 (59.98 mi2; USGS 60.0 mi2), relief 1592 m, mean elevation 2790 m. The outlet cell lies 79.1 m from the gauge, on the channel |
| Run domain | the creek runs south-south-east at the gauge, so the run domain starts on the south face of the outlet's row, with 5 cells around the basin on the west, east and north: lower corner 444080 E, 4399870 N, 784 x 482 cells. 22 basin cells (0.02 km2, hillside below the gauge's row) lie south of that face and are left out; no cell kept drains through them (the script stops if one does) |
| Discharge | the water that leaves across the south side of the run domain (`out_south` of `water_balance.txt`), as a mean over 900 s centred on each 15-minute value of the record |
| Rain | AORC v1.1, hourly, 00:00 UTC on 9 September to 12:00 UTC on 16 September 2013 (180 hours): 189.54 mm over the basin, on the basin only |
| Soil | Green-Ampt from SSURGO; conductivity from SSURGO's `ksat_r` (`--conductivity ssurgo`): basin mean 92.06 mm/h (median 86.35; 0.1 % at 0), suction 109.0 mm, porosity 0.326. Textures: sandy loam 56.2 %, no soil 16.0 %, loam 11.7 %, silt loam 9.4 %, loamy sand 6.8 % |
| Soil layer | drainable water of SSURGO, basin mean 141.7 mm (Bear Creek: 117.8), empty at the start; percolation 2 mm/h, return time 240 h, deep fraction 0; `lateral` with transmissivity 1 |
| Streams | cells that at least 5 km2 drain through (1975 in the basin), cut through the depressions (1462 cells lowered, by up to 19.9 m) and with Manning 0.08 |
| Friction | Manning n per NLCD 2013 class, the table of Bear Creek; basin mean 0.378 |
| Run | 648000 s, HLLC second order, CFL 0.45, boxes of up to 64 x 64; water leaves on every side; the basin starts dry |

**Why this basin.** It is the nearest gauged basin of the storm with a
complete, approved 15-minute record (721 values, none provisional) and no
fire: the Interagency Fire Perimeter History has no perimeter of any year
inside the run domain. Three others were looked at and left: Turkey
Creek (06711040; no discharge for these days in the USGS service),
Fourmile Creek at Orodell (06727500; the record stops on 12 September,
and the basin burned in 2010) and Fourmile Creek at Logan Mill (burned in
2010).

## Files

| File | What it is |
| --- | --- |
| `prepare_north_clear_creek.py` | The site (grid, gauge, outlet side) and a call of `tools/flume_prep/gauged_basin.py`, the workflow it shares with `Tests/BearCreek/prepare_bear_creek.py`. Same options as that script. |
| `inputs_north_clear_creek` | The run deck: the values of `Tests/BearCreek/inputs_bear_creek`, one for one (`north_clear_creek_helpers` compares them). |
| `manning_nlcd.csv` | A copy of the Bear Creek table, byte for byte (the test compares them). |
| `compare_north_clear_creek.py` | Scores a run against the record (`tools/flume_prep/basin_scores.py`). |
| `plot_north_clear_creek.py` | Draws the rain and the discharge (`tools/flume_prep/basin_plot.py`); without `--out` it writes `Docs/sphinx_doc/figures/north_clear_creek_storm.png`. |
| `check_rain_gauges.py` | Sets the storm rain of a prepared case (either basin) beside the daily rain gauges of GHCN-Daily on its rain grid. |
| `check_long_record.py` | The volume a gauge passed up to 1 November 2013 and the time constants of its recession; with `--runs` and `--side`, the volumes of FLUME runs beside it. |
| `test_north_clear_creek.py` | Unit tests with no download (CTest `north_clear_creek_helpers`). |
| `NorthClearCreekTests.cmake` | The CTest definition. |

## Data and acknowledgements

Nothing downloaded is redistributed in this repository; the script
fetches each file from its provider. All are open US public data.

| Data | Provider | Use | Terms |
| --- | --- | --- | --- |
| 3DEP 10 m DEM | U.S. Geological Survey, 3D Elevation Program, https://www.usgs.gov/3d-elevation-program | bed | public domain |
| NLCD 2013 | J. Dewitz (2023), National Land Cover Database 2021 Products (ver. 2.0), USGS data release, https://doi.org/10.5066/P9JZ7AO3, served by the Multi-Resolution Land Characteristics Consortium, https://www.mrlc.gov | Manning n | public domain |
| SSURGO | Soil Survey Staff, USDA Natural Resources Conservation Service, Soil Data Access, https://sdmdataaccess.sc.egov.usda.gov | soil, conductivity, and the capacity of the soil layer | public domain |
| Discharge of gauge 06718550 | U.S. Geological Survey, Water Data for the Nation, Water Data APIs, https://api.waterdata.usgs.gov/ogcapi/v1 | observed discharge | public domain |
| AORC v1.1 | NOAA Office of Water Prediction, Analysis of Record for Calibration, NOAA Open Data Dissemination on AWS, https://registry.opendata.aws/noaa-nws-aorc/ | rain | open to the public; NOAA asks for attribution |
| National Water Model retrospective v3.0 | NOAA Office of Water Prediction, NOAA Open Data Dissemination on AWS, https://registry.opendata.aws/nwm-archive/ | starting moisture | open to the public; NOAA asks for attribution |
| GHCN-Daily, daily precipitation of the stations on the rain grids | M. J. Menne and others, Global Historical Climatology Network - Daily (GHCN-Daily), Version 3, NOAA National Centers for Environmental Information, https://doi.org/10.7289/V5D21VHZ; most stations here are of the Community Collaborative Rain, Hail and Snow Network (CoCoRaHS), https://www.cocorahs.org | `check_rain_gauges.py` | open; NOAA asks for the citation |
| Discharge of gauges 06718550 and 06710385, 1 July to 1 November 2013 | U.S. Geological Survey, Water Data APIs | `check_long_record.py` | public domain |
| Daily mean flow of gauge 06718550, 1994 to 2025; gridMET; 3DEP heights | U.S. Geological Survey, https://waterservices.usgs.gov and https://elevation.nationalmap.gov; J. T. Abatzoglou, Climatology Lab, https://www.climatologylab.org/gridmet.html | `Tests/BearCreek/compare_snow_and_loss.py` | public domain (gridMET: CC0) |
| Fire perimeters | National Interagency Fire Center, Interagency Fire Perimeter History, https://data-nifc.opendata.arcgis.com | checked once, not by the script: no perimeter inside the run domain | public domain |

The methods and their papers are those of the Bear Creek case and are
cited in `Tests/BearCreek/README.md`.

Read once, cited only: USGS Water-Data Reports (water-year summaries of
the two gauges, https://wdr.water.usgs.gov); R. A. Kimbrough and R. R.
Holmes, Jr., *Flooding in the South Platte River and Fountain Creek
Basins in eastern Colorado, September 9-18, 2013*, U.S. Geological Survey
Scientific Investigations Report 2015-5119, 2015,
https://pubs.usgs.gov/sir/2015/5119/ (public domain); Colorado Water
Conservation Board, document 158201 of its online records on the water
rights of North Clear Creek
(https://dnrweblink.state.co.us/CWCB/0/edoc/158201, read 22 December
2026; public record of the State of Colorado).

We thank the volunteer observers of CoCoRaHS and NOAA NCEI for the daily
rain; the Colorado Water Conservation Board for its records; the USGS
for 3DEP, the NLCD, the gauge record and its reports; the USDA NRCS
for SSURGO; the MRLC consortium; the NOAA Office of Water Prediction for
AORC and the National Water Model; John Abatzoglou and the Climatology Lab
for gridMET; the National Interagency Fire Center;
and the NOAA Open Data Dissemination program and Amazon Web Services for
hosting the NOAA data.

## How to run

The case needs about 200 MB of downloads (170 MB of it the National Water
Model file) and Python with numpy, rasterio, pyproj and shapely
(matplotlib too for the plot). With
`<repo>` the repository and `<build>` an MPI build in double precision,
from an empty directory (the options are those of the Bear Creek
`storm_ksat` case; here Soil Data Access gives the `ksat_r`):

```bash
python3 <repo>/Tests/NorthClearCreek/prepare_north_clear_creek.py --data data --out storm --download --window storm --soil-water --percolation 2 --return-time 240 --stream-area 5 --breach-streams --stream-manning 0.08 --conductivity ssurgo
```

The run, with the two keys of the Bear Creek `lateral` runs (give
`<build>` as an absolute path):

```bash
mkdir -p runs_storm/transfer && cd runs_storm/transfer && mpiexec -n 4 <build>/flume <repo>/Tests/NorthClearCreek/inputs_north_clear_creek FILE=../../storm/case.inputs FILE=../../storm/soil.inputs FILE=../../storm/soil_water.inputs flume.soil_water.type=lateral flume.soil_water.transmissivity=1 && cd ../..
```

It took 5 h 26 min (784061 steps) on 4 ranks of an Apple M-series laptop
in Release, with another job on the same cores for about two hours of
it. Then:

```bash
python3 <repo>/Tests/NorthClearCreek/compare_north_clear_creek.py --case storm --runs runs_storm/transfer
```

```bash
python3 <repo>/Tests/NorthClearCreek/plot_north_clear_creek.py --case storm --runs runs_storm/transfer --out north_clear_creek_storm.png
```

Without `--out` the plot overwrites
`Docs/sphinx_doc/figures/north_clear_creek_storm.png` in `<repo>`.

**The same case on cells of 60 m.** `--coarsen 2` (1, 2 or 3; default 1,
which changes nothing) with a `--data` folder of its own, then the same
run command with `storm60` for `storm`:

```bash
python3 <repo>/Tests/NorthClearCreek/prepare_north_clear_creek.py --data data60 --out storm60 --download --coarsen 2 --window storm --soil-water --percolation 2 --return-time 240 --stream-area 5 --breach-streams --stream-manning 0.08 --conductivity ssurgo
```

The rain cells are 4 solver cells, 240 m at 60 m; the basin's rain is
189.53 mm (189.54 at 30 m). `Tests/BearCreek/prepare_bear_creek.py` takes
the same option.

**The two checks of the inputs.** Neither needs a FLUME run. The first
needs a prepared storm case; the area and the rain of the second are
those of `case.txt` and of the compare script:

```bash
python3 <repo>/Tests/NorthClearCreek/check_rain_gauges.py --case storm --ghcnd ghcnd --download
```

```bash
python3 <repo>/Tests/NorthClearCreek/check_long_record.py --site USGS-06718550 --area-km2 155.350 --rain-mm 189.54 --data gauges --download
```

For Bear Creek: its storm case, and `--site USGS-06710385 --area-km2
265.873 --rain-mm 187.34`. `--runs <run> --side south` (`east` for Bear
Creek) adds the volumes of a run up to the last of 180, 300, 600 and
1272 h it reaches. The station list of GHCN-Daily is about 11 MB.

## Expected Results

Discharge at the gauge, time from 00:00 UTC on 9 September. The creek
carried 0.108 m3/s at the start; the event flow is the record less that.

| | Rain on the basin, mm | Volume at the gauge, m3 | Share of the rain | Peak, m3/s | Peak at, h | NSE of the event flow | Volume bias |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `transfer` | 189.54 | 4884432 | 0.166 | 36.60 | 103.50 | -28.41 | +3.157 |
| record, less 0.108 m3/s | | 1174000 | 0.040 | 11.28 | 100.75 | | |

Beside Bear Creek, with the same values (`lateral_ksat` of
`Tests/BearCreek`):

| | Bear Creek | North Clear Creek |
| --- | --- | --- |
| Rain on the basin, mm | 187.34 | 189.54 |
| Record: event volume, mm (share of the rain) | 35.6 (0.190) | 7.56 (0.040) |
| FLUME: volume at the gauge, mm (share of the rain) | 25.5 (0.136) | 31.4 (0.166) |
| FLUME volume over the record's | 0.72 | 4.16 |
| Peak of the main rise, FLUME / record, m3/s | 32.2 / 37.1 | 36.6 / 11.3 |
| at, h | 108.75 / 108.50 | 103.50 / 100.75 |
| NSE of the event flow | 0.773 | -28.41 |

What the run gives:

- **Too much water through the whole storm.** By period, FLUME passes
  2.7 times the record's volume before 96 h, 4.8 times from 96 to 110 h,
  4.6 times from 110 to 155 h and 3.9 times after. At 179.75 h FLUME has
  9.9 m3/s and the record, less its starting flow, 2.9.
- **The times are close.** The record rises from 99 h to its peak at
  100.75 h. FLUME, at about 3 m3/s before, passes 6 m3/s at 98 h and 14
  at 99 h.
  It is at 30 m3/s when the record peaks (11.3 m3/s at 100.75 h) and
  keeps rising to 36.6 at 103.5 h. The last rise peaks at 167.75 h (the
  record: 166.5 h). The record's peak is a short spike of under an hour
  above a flow near 6 m3/s; FLUME's is broad.
- **More of the rain in the main burst.** From 96 to 110 h the basin has
  65.9 mm of rain, with a highest hour of 14.7 mm (Bear Creek: 46.8 mm
  and 9.9 mm). The record passes 2.4 % of it in those hours (Bear Creek:
  10 %). The totals of the two basins are alike; the bursts are not.
- **A late start.** FLUME passes 1 m3/s at 50 h; the record at 30 h,
  after the first rain.

Where FLUME's water comes from, read from the files of this run (no
second run). Depths are the totals of the run domain over the basin
area, at the end of the run (the soil of cells outside the basin holds
0.5 mm of them here and 0.3 mm on Bear Creek, water that ran over the
divide on the ground):

| | Bear Creek | North Clear Creek |
| --- | --- | --- |
| Infiltrated (gross), mm | 221.7 | 216.7 |
| Returned by the lower store, mm | 31.1 | 28.1 |
| Returned where a soil layer is full, mm | 34.0 | 39.2 |
| In the soil layer at the end, mm | 59.5 | 61.1 |
| In the lower store at the end, mm | 97.1 | 88.3 |
| On the ground at the end, mm | 5.2 | 8.7 |
| Past the gauge, mm | 25.5 | 31.4 |

- The flow at the gauge is almost all returned soil water. The hourly
  rain is above the conductivity for at most 0.16 mm over this basin
  (Bear Creek: at most 3.5 mm, up to 14 % of its flow), so the hydrograph
  follows the soil layer and the lower store. AORC is hourly; shorter
  bursts are not in the run.
- Of the 67.3 mm returned, 31.4 mm passes the gauge, 8.7 mm is on the
  ground at the end and 27.2 mm soaks in again on the way (Bear Creek:
  65.1, 25.5, 5.2 and 34.4 mm). That is why the gross infiltration is
  above the rain.
- The two basins look alike to the model. The two returns add up to 65.1
  mm on Bear Creek and 67.3 mm here, and the gauge passes 25.5 and 31.4
  mm. The records say 35.6 and 7.6 mm.
- The lower store alone returns too much for this basin. At the end it
  holds 88.3 mm; with the return time of 240 h that is 0.37 mm/h, or 15.9
  m3/s, 5.5 times the record's 2.9 m3/s. On Bear Creek the same sum gives
  29.9 m3/s where the record has 30.9. So no change to the soil layer
  alone would close the gap here. The pace of the recession is not the
  main cause: the recession times of the two records are of the same
  order as the 240 h (The weeks after the storm, below). The store holds
  too much water for this basin.
- So the difference between the basins is in something the case does not
  hold. In the real basin about 182 of the 189.5 mm did not reach the
  gauge in the 180 hours. The model keeps 149 mm in its two stores, which
  have no outlet but the surface (`deep_fraction` 0), and returns the
  rest. Where the real water went cannot be read from this run: deeper
  storage with a slower return (the record is still at 2.9 m3/s at the
  end, so part of the water comes after the 180 hours), loss below the
  soil, less rain than AORC gives, water held or diverted above the
  gauge, or an error of the gauge's rating in the flood (the values are
  approved) are all possible (Limits).

What is exact: the water-balance residual is at most 1.8e-14 of the
rain, and no water leaves through the other three sides.

The numbers are what the run gives in double precision; no CTest pins
them.

### The same runs on cells of 60 m

`--coarsen 2` of the two prepare scripts writes the same case on cells of
60 m over the same area (each cell size needs its own `--data`, because
the downloaded rasters are those of one grid). One run per basin, with
the same values (Bear Creek 24 minutes, North Clear Creek 18 minutes on 4
ranks):

| 180 h, same values | Bear Creek 30 m | Bear Creek 60 m | North Clear Creek 30 m | North Clear Creek 60 m |
| --- | --- | --- | --- | --- |
| Basin cells | 295415 | 73843 | 172611 | 43159 |
| Volume at the gauge, mm (share of the rain) | 25.5 (0.136) | 11.1 (0.060) | 31.4 (0.166) | 12.7 (0.067) |
| Record, mm (share) | 35.6 (0.190) | 35.6 (0.190) | 7.56 (0.040) | 7.56 (0.040) |
| Highest flow, m3/s | 42.6 at 166.0 h | 25.6 at 170.25 h | 36.6 at 103.5 h | 14.0 at 106.25 h |
| NSE of the event flow | 0.773 | -0.115 | -28.41 | -1.25 |
| Returned by the lower store, mm | 31.1 | 32.5 | 28.1 | 29.9 |
| Returned where a soil layer is full, mm | 34.0 | 15.3 | 39.2 | 19.3 |
| On the ground at the end, mm | 5.2 | 8.7 | 8.7 | 14.9 |
| Soaked in again, mm | 34.4 | 27.9 | 27.2 | 21.6 |
| Mean slope of the bed in the basin | 0.284 | 0.270 | 0.267 | 0.249 |

- **The grid changes the result as much as the basin does.** From 30 m to
  60 m the water at the gauge falls by a factor of 2.3 on Bear Creek and
  2.5 on North Clear Creek. The Bear Creek score of 0.773 holds on the
  30 m grid only: the fitted values are a fit to that grid as well as to
  that basin.
- **The two basins still look alike to the model** on either grid (6.0
  and 6.7 % of the rain at 60 m).
- **Where the grid acts: full soil layers.** The return of the lower
  store changes little (1.4 and 1.8 mm more). The water returned where a
  soil layer is full halves. It comes from the same share of the basin on
  both grids (12.5 and 11.4 % of the cells on Bear Creek, 14.2 and 14.0 %
  here), so each such cell returns half the depth. Stream cells give 13
  and 16 % of it at 30 m and 19 and 25 % at 60 m; the rest comes from
  hollows and valley floors on the slopes. The main reason: a layer fills
  along the lines where the bed gathers the slopes' water, which are one
  cell wide on either grid, so a wider cell has twice the room and twice
  the percolation for the same inflow (the runs with a valley width below
  bear it out).
- **Where the grid acts: closed hollows.** The 60 m bed has more of them.
  After the streams are cut, the hollows of the prepared grid hold 3.51
  million m3 at 30 m and 8.79 million at 60 m here, and 1.12 and 3.56
  million on Bear Creek (`case.txt`). The water on the ground at the end
  rises by 6.2 mm here and 3.5 mm on Bear Creek, a third and a quarter of
  the fall at the gauge.
- That 60 m gives the better score on North Clear Creek is not a reason
  to use it: Bear Creek loses as much.
- **No grid finer than 30 m was run** (15 m would take about 8 times the
  30 m runs). The same reasoning points to more returned water on a finer
  grid; how much is not known.
- At 60 m, 17 basin cells (0.06 km2) lie beyond the outlet's face and are
  left out, against 22 cells (0.02 km2) at 30 m; the site's limit of 25
  is a count of cells.

### The same runs with a valley width of 10 m

`flume.soil_water.valley_width=10` on the command line of the same four
runs. The 10 m is an assumed width, not measured and not fitted to either
gauge. On 4 ranks Bear Creek took 3.5 hours at 30 m and 67 minutes at
60 m, North Clear Creek 5.9 hours and 36 minutes, with other work on the
machine:

| 180 h, valley width 10 m | Bear Creek 30 m | Bear Creek 60 m | North Clear Creek 30 m | North Clear Creek 60 m |
| --- | --- | --- | --- | --- |
| Valley cells | 44193 | 15784 | 38820 | 14635 |
| Volume at the gauge, mm (share of the rain) | 39.2 (0.209) | 35.0 (0.187) | 46.8 (0.247) | 36.7 (0.194) |
| Record, mm (share) | 35.6 (0.190) | 35.6 (0.190) | 7.56 (0.040) | 7.56 (0.040) |
| Highest flow, m3/s | 55.9 at 105.5 h | 49.0 at 107.25 h | 55.3 at 103.5 h | 43.6 at 104.75 h |
| NSE of the event flow | 0.733 | 0.832 | -71.22 | -42.45 |
| Returned by the lower store, mm | 29.1 | 28.9 | 25.8 | 25.4 |
| Returned where a soil layer is full, mm | 52.6 | 42.5 | 56.2 | 47.7 |
| On the ground at the end, mm | 5.7 | 11.2 | 9.5 | 23.2 |
| Soaked in again, mm | 36.7 | 25.2 | 25.8 | 13.2 |

- **The two grids are closer.** The volume at the gauge at 30 m is 1.12
  times that at 60 m on Bear Creek (2.3 without the width) and 1.27 times
  here (2.5 without). With the water left on the ground added, the
  60 m runs are 3 % and 6 % higher than the 30 m runs.
- **The fit is not better.** On Bear Creek at 30 m the efficiency goes
  from 0.773 to 0.733 and the peak is further above the record's 38.2
  m3/s. The other values were fitted at 30 m without the width.
- **The 0.832 at 60 m is not a reason to use 60 m**: part of the agreement
  comes from errors that cancel (the theory page on the valley width).
- **North Clear Creek moves away from its record**: 6.2 times its volume
  at 30 m and 4.9 times at 60 m. The width does not explain why the model
  gives the two basins about the same runoff.

### Values fitted to this basin

The four soil-water values fitted to the record of this gauge, with the
valley width of 10 m kept, and the same done for Bear Creek:

| | Bear Creek values | North Clear Creek, own fit | Bear Creek, new fit (not adopted) |
| --- | --- | --- | --- |
| `percolation`, mm/h | 2 | **10.5** | 3.64 |
| `transmissivity`, m2/h | 1 | **0.972** | 2.4 |
| `return_time`, h | 240 | **47.8** | 210 |
| `deep_fraction` | 0 | **0.0937** | 0.0205 |

**How they were chosen.** About 500 sets per basin were stepped in a
soil-only calculation of the `lateral` stores on the 60 m grid. Its outflow
was routed to the gauge through a ground store that fills first (12 mm on
Bear Creek, 25 mm here), a delay and a linear reservoir, all fitted to
earlier FLUME runs. The sets were scored on the event flow of the 180 h. The
20 best per basin were then run on to 600 h, and 44 more were scored on the
recorded volumes from 180 to 300 h and from 300 to 600 h as well. One set
per basin, the first of its 44, went to FLUME, once at 60 m and once at 30
m, and no value was changed after those runs. The soil-only calculation is
not in the repository.

North Clear Creek, 180 h (2 h 15 min at 30 m and about 30 minutes at
60 m, on 4 ranks):

| | Bear Creek values, 30 m | **Own values, 30 m** | Bear Creek values, 60 m | Own values, 60 m | Record |
| --- | --- | --- | --- | --- | --- |
| Volume at the gauge, mm (share of the rain) | 46.8 (0.247) | **9.6 (0.051)** | 36.7 (0.194) | 6.2 (0.033) | 7.56 (0.040) |
| Highest flow, m3/s | 55.3 at 103.5 h | **13.1 at 104.0 h** | 43.6 at 104.75 h | 13.4 at 168.0 h | 11.3 at 100.75 h |
| NSE of the event flow | -71.22 | **-0.138** | -42.45 | 0.439 | |
| Returned by the lower store, mm | 25.8 | 205.6 | 25.4 | 199.7 | |
| Returned where a soil layer is full, mm | 56.2 | 8.5 | 47.7 | 6.3 | |
| Soaked in again, mm | 25.8 | 197.6 | 13.2 | 182.8 | |
| Left through the deep fraction, mm | 0 | 21.3 | 0 | 20.6 | |

Bear Creek, 180 h:

| | Present values, 30 m | New fit, 30 m | Present values, 60 m | New fit, 60 m | Record |
| --- | --- | --- | --- | --- | --- |
| Volume at the gauge, mm | 39.2 | 42.0 | 35.0 | 37.0 | 35.6 |
| Highest flow, m3/s | 55.9 | 60.0 | 49.0 | 49.8 | 37.1 |
| NSE of the event flow | 0.733 | 0.645 | 0.832 | 0.824 | |

The weeks after, from runs of 600 h at 60 m (`check_long_record.py
--runs`), in mm at the gauge. The runs have no rain after 180 h; rain
that fell later is in the record and not in the runs:

| | 0 to 180 h | 180 to 300 h | 300 to 600 h |
| --- | --- | --- | --- |
| North Clear Creek, own values | 6.2 | 6.6 | 7.0 |
| Record | 7.6 | 6.2 | 6.5 |
| Bear Creek, present values | 35.0 | 13.3 | 17.1 |
| Bear Creek, new fit | 37.0 | 12.8 | 18.5 |
| Record | 35.6 | 27.2 | 20.1 |

- **North Clear Creek comes much closer to its record.** At 30 m the volume
  is 1.27 times the record's (6.2 times with the Bear Creek values) and the
  highest flow 13.1 m3/s against 11.3. At 60 m the volume is 0.82 times the
  record's, but the highest flow is that of the last rise (13.4 m3/s, where
  the record has 4.3); the main rise reaches 7.4 m3/s at 103.5 h.
- **The course of the flow still differs.** An efficiency of -0.138 at 30 m
  means that the mean of the record is a slightly better guide to the flow
  at a given time than the run. The model passes less than 0.1 mm before 90
  h, where the record has 1.2 mm; the basin starts dry. At 30 m the flow
  stays above the record for about 30 hours after the main peak, and the
  last rise reaches 11.0 m3/s where the record has 4.3. That last rise is
  the largest part of the error.
- **The weeks after are close in volume on North Clear Creek**: within 8 %
  of the record from 180 to 300 h and from 300 to 600 h, at 60 m. Both
  volumes were used in the fit. The record has no value from 245.75 to 366
  h; the straight line across that gap makes up 2.4 of its 6.2 mm and 2.2 of
  its 6.5 mm.
- **The Bear Creek values stay as they are.** The new fit lowers the
  efficiency on both grids. Between 180 and 300 h both sets pass about half
  of the recorded volume (13.3 and 12.8 of 27.2 mm); from 300 to 600 h the
  new fit is closer (18.5 against 17.1, record 20.1 mm).
  Of the 44 sets scored on the later volumes, 9 gave 22 mm or more between
  180 and 300 h (record 27.2); their efficiency for the storm is 0.64 at
  most in the soil-only calculation, where the present values have 0.70.
- **The fit holds less well on the other grid.** It was made at 60 m. At 30
  m the volume is 1.55 times that at 60 m here (1.27 with the Bear Creek
  values) and 1.14 times on Bear Creek (1.12).
- **The values are a calibration, not soil properties.** Quite different
  sets score alike: on North Clear Creek the 6 sets within 0.05 of the best
  efficiency have percolations from 4.5 to 16 mm/h and return times from 31
  to 120 h; on Bear Creek 19 sets are that close.
- **With the North Clear Creek set the water circulates.** The lower store
  returns about 200 mm in the 180 h, more than the rain, and about nine
  tenths of the water returned soaks in again. At 180 h (30 m) 9.6 mm of the
  189.5 mm of rain has passed the gauge, 21 mm has left through the deep
  fraction, 7 mm is on the ground and 152 mm is still in the two stores. The
  deep fraction is taken on each pass through the lower store, so the loss
  grows: 84 mm, 45 % of the rain, by 600 h at 60 m. That the basin's water
  does this is not known.
- **This is a fit, not a test.** The storm and the volumes up to 600 h were
  both used to choose the values. No other storm was run, and the values are
  not shown to hold for a third basin.

The North Clear Creek run at 30 m:

```bash
mkdir -p runs_storm/own_values && cd runs_storm/own_values && mpiexec -n 4 <build>/flume <repo>/Tests/NorthClearCreek/inputs_north_clear_creek FILE=../../storm/case.inputs FILE=../../storm/soil.inputs FILE=../../storm/soil_water.inputs flume.soil_water.type=lateral flume.soil_water.valley_width=10 flume.soil_water.percolation=10.5 flume.soil_water.transmissivity=0.972 flume.soil_water.return_time=47.8 flume.soil_water.deep_fraction=0.0937 && cd ../..
```

The figure in the docs sets it beside the same run with the Bear Creek
values and the width (the command of How to run with
`flume.soil_water.valley_width=10` added, in `runs_storm/bear_creek_values`):

```bash
python3 <repo>/Tests/NorthClearCreek/plot_north_clear_creek.py --case storm --runs runs_storm/bear_creek_values runs_storm/own_values --out north_clear_creek_fit.png
```

The run of 600 h, on the 60 m case and in a folder of its own. The
compare script refuses it, because it scores the 180 h of the case;
`check_long_record.py` reads it:

```bash
mkdir -p runs_storm60/own_values_600h && cd runs_storm60/own_values_600h && mpiexec -n 4 <build>/flume <repo>/Tests/NorthClearCreek/inputs_north_clear_creek FILE=../../storm60/case.inputs FILE=../../storm60/soil.inputs FILE=../../storm60/soil_water.inputs flume.stop_time=2160000 flume.soil_water.type=lateral flume.soil_water.valley_width=10 flume.soil_water.percolation=10.5 flume.soil_water.transmissivity=0.972 flume.soil_water.return_time=47.8 flume.soil_water.deep_fraction=0.0937 && cd ../..
```

```bash
python3 <repo>/Tests/NorthClearCreek/check_long_record.py --site USGS-06718550 --area-km2 155.350 --rain-mm 189.54 --data gauges --download --runs runs_storm60/own_values_600h --side south
```

### The rain against rain gauges

`check_rain_gauges.py` sets the case's rain beside the daily gauges of
GHCN-Daily on the rain grid, over the 8 dates of the storm:

| | Bear Creek | North Clear Creek |
| --- | --- | --- |
| Stations of the list on the rain grid | 47 | 17 |
| of them with a report for each of the 8 dates | 14 | 3 |
| Mean of those gauges, mm | 190.4 | 174.3 |
| Mean of the case's rain at them, mm | 183.0 | 224.3 |
| Ratio of the means (median of the ratios) | 0.96 (0.98) | 1.29 (1.38) |

A station counts when its daily values and its multi-day totals cover
each of the 8 dates once. AORC is close to the gauges around Bear Creek
and about 30 % above the three around North Clear Creek (1.08, 1.38 and
1.48). Only one of the three (Golden 9.4 WNW, 1.38) lies inside the
basin; Black Hawk 2.9 NNE (1.48) is about 300 m outside it. Three gauges
make a weak number. With the rain lower by that ratio the record's share
would be about 5 % of the rain, not 4 %: the rain explains a small part
of the difference between the basins.

### The weeks after the storm

`check_long_record.py` adds up each gauge's record to 1 November (1272 h)
and fits the recession:

| | Bear Creek | North Clear Creek |
| --- | --- | --- |
| Volume less the flow at 0 h, to 180 h, mm (share of the case's rain) | 35.6 (0.190) | 7.6 (0.040) |
| to 300 h | 62.9 (0.335) | 13.8 (0.073) |
| to 600 h | 83.0 (0.443) | 20.3 (0.107) |
| to 1272 h | 91.9 (0.491) | 25.4 (0.134) |
| Recession time of the whole flow, 180 to 300 h, h | 115 | 225 |
| 300 to 600 h | 262 | 321 |
| 600 to 1272 h | 675 | 783 |

- **The North Clear Creek record has no value from 245.75 to 366 h.** Its
  volume to 300 h ends inside that gap, which is crossed with a straight
  line; its first fit holds values to 245.75 h only and its second from
  366 h. On those same hours Bear Creek gives 96 and 289 h. The script
  prints the longest gap of every row.
- In 53 days Bear Creek passed about half the rain and North Clear Creek
  about an eighth.
- The recession times are of the same order in both and bracket the 240 h
  of the runs; North Clear Creek is slower by a factor of 1.1 to 2.3.
  The shares of the rain differ by 3.7 to 4.8. So the pace explains little: what
  differs is how much water ever comes back to the creek.
- **These runs have no place for water that does not come back.** With a
  deep fraction of 0 and no evaporation, all the water in the two stores
  (149 mm here and 157 mm on Bear Creek at 180 h) returns to the surface
  in time. So the Bear Creek values, fitted on 180 h, would also pass
  more than that basin's record over the 53 days. A deep fraction above
  0 lowers the amount without changing the pace; evaporation over the
  weeks is not in these runs (`flume.soil_water.depletion_fraction` was
  added later). The pace stays the
  same only where the returned water does not soak in again; it does so
  with the values fitted to this basin (above), which have a deep
  fraction of 0.0937.

### The loss over 31 years

The daily flow of 1995 to 2025 was used to try a loss of a fixed amount a
day in place of the deep fraction, without FLUME runs
(`Tests/BearCreek/compare_snow_and_loss.py`). Without snow
it gives a higher yearly error, 0.403 against 0.291, though a better daily
flow. With a store of snow the same loss does better. FLUME keeps the
fraction. The tables, the commands and the limits are in
`Tests/BearCreek/README.md`.

### Regulation and diversions

Read once, not by a script:

- The USGS water-year summaries give for North Clear Creek "Records good
  except for estimated daily discharges, which are poor", with no
  statement on regulation or diversion (water years 2003 and 2012; the
  2013 summary could not be retrieved). For Bear Creek above Evergreen
  (2013) they add "Natural flow of stream affected by small diversions
  for irrigation".
- Kimbrough and Holmes (2015), Table 1, give the September 2013 peaks:
  402 ft3/s at North Clear Creek (third of 19 years) and 1350 ft3/s at
  Bear Creek (first of 30). Neither carries a code for regulation.
- The basin holds Chase Gulch Reservoir of Central City (completed 1996;
  about 600 acre-feet in normal use and 1250 at most, from the web page
  snoflo.org, a secondary source that was not checked against the
  owner's figures; the storm's recorded volume is 950 acre-feet) and a
  ditch right of 33 ft3/s between Chase Gulch and the mouth (Colorado
  Water Conservation Board). Whether they held or took water in the
  storm was not found.

### Limits

- **One storm, two basins.** The result shows that the Bear Creek values
  are not general. It does not show which process is missing, and it is
  not a ranking of basins or of models.
- **The result depends on the grid.** On cells of 60 m the same values
  pass 2.5 times less water at the gauge (The same runs on cells of 60 m,
  above). No grid finer than 30 m was run.
- **Regulation and diversions are not modelled.** What was found about
  them is under Regulation and diversions, above; how much of the low
  recorded volume they explain is not known.
- **The rain is AORC as it is.** It is about 30 % above the three rain
  gauges with a full report on the rain grid (The rain against rain
  gauges, above); the case does not correct it.
- **No loss of soil water in `transfer`.** With a deep fraction of 0 and no
  evaporation the stores return all their water in time; the records
  over 53 days show less (The weeks after the storm, above).
- **Hollows off the streams.** After the streams are cut, the bed inside
  the basin still has closed hollows off the streams that hold 1.34
  million m3 (8.6 mm over the basin; Bear Creek: 1.7 mm). The run ends
  with 8.7 mm on the ground, 7.3 mm of it off the streams. Most of that
  water does not reach the gauge, so the hollows lower FLUME's volume
  here; without them FLUME's volume would be at most 5.3 times the
  record's.
- **22 basin cells are outside the run domain** (0.013 % of the basin),
  as the table above says.
- The limits of the Bear Creek case hold here too
  (`Tests/BearCreek/README.md`, `Docs/sphinx_doc/Limitations.rst`).

## CTest

```bash
ctest -R north_clear_creek --output-on-failure
```

`north_clear_creek_helpers` runs `test_north_clear_creek.py` (label
`unit`; registered only when the Python that CMake finds has numpy). It
checks that the deck and the Manning table are those of Bear Creek, the
site values and the sites that are refused, the run domain that starts on
the south face and the basin cells it leaves out, the scores on the
water that leaves across the south side, and the helpers of the two
check scripts. The case itself needs downloads
and is not a CTest.
