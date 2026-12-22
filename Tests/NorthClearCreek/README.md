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
was changed after the run.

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
model has no fitted value that could (Expected Results).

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
| Fire perimeters | National Interagency Fire Center, Interagency Fire Perimeter History, https://data-nifc.opendata.arcgis.com | checked once, not by the script: no perimeter inside the run domain | public domain |

The methods and their papers are those of the Bear Creek case and are
cited in `Tests/BearCreek/README.md`.

We thank the USGS for 3DEP, the NLCD and the gauge record; the USDA NRCS
for SSURGO; the MRLC consortium; the NOAA Office of Water Prediction for
AORC and the National Water Model; the National Interagency Fire Center;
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
- The lower store alone is too fast for this basin. At the end it holds
  88.3 mm; with the return time of 240 h that is 0.37 mm/h, or 15.9 m3/s,
  5.5 times the record's 2.9 m3/s. On Bear Creek the same sum gives 29.9
  m3/s where the record has 30.9. So no change to the soil layer alone
  would close the gap here: the return time fitted on Bear Creek does not
  describe this basin's recession.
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

### Limits

- **One run, one storm, two basins.** The result shows that the Bear
  Creek values are not general. It does not show which process is
  missing, and it is not a ranking of basins or of models.
- **Regulation and diversions were not checked.** The basin holds the
  water supplies of Black Hawk and Central City, Chase Gulch Reservoir
  and old mine workings. The USGS remarks on the gauge's record for 2013
  were not read (the water-year summary was not available), and the case
  accounts for none of them. How much of the low recorded volume they
  explain is not known.
- **The rain was not checked against gauges.** Gochis et al. (2015)
  report the Stage IV analysis low in the foothills in this storm; AORC
  over this basin was not compared with a rain gauge.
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
the south face and the basin cells it leaves out, and the scores on the
water that leaves across the south side. The case itself needs downloads
and is not a CTest.
