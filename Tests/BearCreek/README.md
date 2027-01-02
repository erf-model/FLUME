# Bear Creek above Evergreen, Colorado, September 2013

## Purpose

From 9 to 16 September 2013 heavy rain fell over the Colorado Front
Range foothills, locally more than 450 mm (Gochis et al. 2015). Bear Creek above Evergreen
(USGS gauge 06710385) reached 1350 ft3/s (38.2 m3/s) at 06:30 local time
on 13 September, the peak of its record (the highest before was 573 ft3/s
in 1995). The basin is steep (2182 m of relief over 266 km2), forested
and unburned: fires up to 2013 cover 0.08 km2 of it. The gauge recorded
the whole storm every 15 minutes, and every value is approved.

This case runs FLUME on the whole basin with the rain of AORC, the hourly
rain analysis of NOAA (`tools/prepare_rain.py --aorc`), from 18:00 UTC on
12 September to 12:00 UTC on 14 September, and compares the discharge at
the gauge with the record. It is a check of what FLUME gives on a steep
mountain basin without fire, with the inputs built only from open data. It
shows a limit of Green-Ampt alone (`flume.soil_water.type = none`, the
default): no flow through the soil and no limit on how much water the
soil takes. With Green-Ampt soil from SSURGO,
the soil takes almost all the rain, and the flow at the gauge stays near
zero while the creek rose to 38 m3/s. The hourly rain is below the soil's
conductivity in 89 % of the wet cell-hours, and Green-Ampt keeps taking
water at the conductivity once the soil is saturated: the soil has no
depth, so it never fills, and the water never returns to the creek. The
rain above the conductivity gives at most 6.1 mm of runoff over the
basin, less than the 8.7 mm the gauge passed above its starting flow. A
second run without infiltration gives the upper bound: all the basin's
rain on the surface. Its peak is 8 times the observed peak (11 times the
event peak) and 3 hours early.

Two more runs cover the whole storm, 9 to 16 September (180 hours), with
the soil-water models that came after that result
(`flume.soil_water.type = column` and `lateral`). With a soil layer that
holds the drainable water of SSURGO and hands it down the slope
(`lateral`), 13 % of the rain passes the gauge (the record: 19 %) and the
Nash-Sutcliffe efficiency of the event flow is 0.52, but the run has no
flow at the gauge for the first 106 hours and misses the rise of the
creek. With the same layer and no flow down the slope (`column`), the
flow stays near zero. The soil-water values of these runs were chosen
with this gauge's record in hand and the transmissivity was run once, by
judgement: the result is one fit on one storm at one gauge and one grid,
not a validation (Expected Results).

A third storm run repeats `lateral` on a bed whose streams are cut
through the depressions of the 30 m elevation model and with a channel
Manning value on the stream cells (`--stream-area`, `--breach-streams`,
`--stream-manning`). Flow then reaches the gauge from 63 hours, not 106,
and 16 % of the rain passes it, but the peak is 2.2 times the observed
event peak and 4 hours early; the efficiency is 0.53. It was run once,
with no value changed afterwards.

The case:

| Item | Value |
| --- | --- |
| Grid | 30 km (x, east) by 16.2 km (y, north) in UTM zone 13N (EPSG:26913), lower corner 443000 E, 4377000 N, 1000 x 540 cells of 30 m: every raster of the case is on it |
| Run domain | the basin with 5 cells around it on the west, south and north, ending on the east face of the gauge's column: lower corner 443390 E, 4377660 N, 927 x 505 cells in boxes of up to 64 x 64 |
| Bed | USGS 3DEP, 10 m, mean over each 30 m cell (`tools/prepare_rasters.py`) |
| Basin | the cells that drain to the gauge on D8 directions after a priority flood (`tools/flume_prep/basin.py`): 265.87 km2 (102.65 mi2; USGS 103 mi2), relief 2182 m, mean elevation 2927 m. The outlet is the cell of largest drainage area within 90 m of the gauge; it lies 99.8 m from it, on the channel |
| Discharge | the water that leaves across the east side of the run domain (`out_east` of `water_balance.txt`), as a mean over 900 s centred on each 15-minute value of the record |
| Rain on the basin only | a canopy capacity of 1e5 mm outside the basin, 0 inside (as in `Tests/EatonLasFlores`) |
| Rain | AORC v1.1, hourly, 0.008333 degree cells, on rain cells of 120 m with exact area weights; 42 hours, 59.08 mm over the basin |
| Soil | Green-Ampt from SSURGO map units (below): basin mean conductivity 8.41 mm/h (1.9 % at 0), suction 123.1 mm, porosity 0.332 |
| Starting moisture | the National Water Model retrospective v3.0 soil moisture over the top 0.4 m at 18:00 UTC on 12 September (`tools/prepare_moisture.py`), against the porosity of each map unit: basin mean deficit 0.0070, 68 % of the cells with soil saturated (see below) |
| Friction | Manning n per NLCD 2013 class (`manning_nlcd.csv`, from Table 3-5 of the SWMM manual); basin mean 0.383 (forest 0.40, channels included) |
| Run | 151200 s (42 h; the record and the plots go to 12:00 UTC on 14 September), HLLC second order, CFL 0.45; water leaves on every side; the basin starts dry |

**Soil.** For each SSURGO map unit the script takes from Soil Data Access
the first mineral horizon of each component: the forest soils of the basin
start with 1 to 5 cm of litter (slightly or moderately decomposed plant
material), which has no class in Table 4-7, so the horizon below it is
used. Each texture takes the conductivity and suction of Table 4-7 of
the SWMM manual (Rawls et al. 1983). Components with no soil (rock
outcrop, bedrock, rubble) take no water. A map unit's conductivity is the
mean over its components weighted by their percentages, with those as 0;
its suction and porosity are the means over its soil components. The
porosity is that of the whole soil, from the bulk density of the fine
earth and the coarse fragments, or from Table 4-7 times the fine earth
where SSURGO gives no bulk density. Textures in the basin: sandy loam
44.8 %, silt loam 23.1 %, no soil 21.8 %, loamy sand 6.2 %, loam 4.1 %.

**Conductivity from SSURGO (`--conductivity ssurgo`, off by default).**
Each soil component takes SSURGO's own saturated hydraulic conductivity
of the same horizon (`chorizon.ksat_r`, in um/s; 1 um/s = 3.6 mm/h) in
place of the Table 4-7 value of its texture. The map unit's mean is
taken the same way, with rock and the components with no horizon as 0.
The suction, the porosity and the deficit do not change. The basin mean
goes from 8.41 to 76.96 mm/h (median 76.19; the 268 soil components of
the basin's map units have 10.15 to 360 mm/h). With the table, 95.1 % of
the basin's cells have a conductivity above 0 and below 20 mm/h, the
highest hourly rain rate of the storm on a rain cell; with SSURGO's
values 11.4 % do. `ksat_r` is the survey's representative value, the
middle of a permeability class it assigned to the horizon, not a field
measurement: 89 % of the soil area of the basin has one of three values
(33.0, 101.6 and 330.3 mm/h), each standing for a threefold range.

**Starting moisture.** The deficit of a cell is its soil fraction times
the porosity less the water of the National Water Model, from 0 where the
model's water reaches the porosity (`--wet-as-saturated`). From 00:00 UTC
on 10 September to the start, 70.7 mm of AORC rain fell on the basin, and
Gochis et al. (2015) report soils near saturation in the region. The
model's water (0.31 to 0.44) reaches the SSURGO porosity in 68 % of the
basin's cells with soil. That figure is partly one of definitions: the
SSURGO porosity here is that of the whole soil, coarse fragments taken
out (0.25 to 0.41 over most of the basin), while the National Water Model
holds water in a soil of its own porosity, with no fragments; 44 % of the
cells with soil have a porosity below 0.31 and start saturated whatever
the model's state. A drier start would raise the infiltration, not lower
it: with the deficit 0 everywhere, infiltration-excess runoff at a point
is at most 6.1 mm of the 59.1 mm of rain.

**Why the run starts on 12 September at 18:00 UTC.** The creek carried
10.5 m3/s then, already raised by the rain of the days before, and rose
from there to the peak at 12:30 UTC on 13 September. FLUME starts with dry
channels and no groundwater. So the observed flow at the start is left in
the record, and the scores below compare the model with the record less
that starting flow (the event flow) as well.

Three storms of 2021 are also set beside what NOAA's FLASH showed for the
gauge's cell, and nine older storms beside EF5, the open model behind
FLASH (Expected Results).

## Files

| File | What it is |
| --- | --- |
| `prepare_bear_creek.py` | The site (grid, gauge, outlet side) and a call of `tools/flume_prep/gauged_basin.py`, the workflow shared with `Tests/NorthClearCreek`. Downloads the data (with `--download`), finds the basin and writes the case: the grids, the rain, the observed discharge, `case.inputs`, `soil.inputs` and `case.txt` (the numbers of the table above). With `--window storm` the case is the whole storm; with `--start` and `--end` it is any other dates; with `--soil-water` it also writes the soil-layer grids and `soil_water.inputs`, and with `--stream-slopes` as well `stream_slopes.asc`, the stream cell each lower store drains to. |
| `inputs_bear_creek` | The run deck. Give `FILE=<case>/case.inputs FILE=<case>/soil.inputs` for Green-Ampt, `FILE=<case>/case.inputs` alone for no infiltration, or the first two and `FILE=<case>/soil_water.inputs` for the storm runs with soil water. |
| `manning_nlcd.csv` | Manning n per NLCD class, from Table 3-5 of the SWMM manual (forest 0.40, grass 0.13, developed 0.019; water 0.032 and pasture 0.055 as given there for Yen's gravel soil and pasture). |
| `compare_bear_creek.py` | Calls `tools/flume_prep/basin_scores.py`. Scores each run against the record: rain, infiltration, the water the soil kept (infiltrated less returned), volume, peak, time of peak, Nash-Sutcliffe efficiency of the event flow, volume bias, depth and speed at the gauge, the balance residual. |
| `screen_soil_water.py` | Steps the two stores of `column` on every basin cell with the case's rain, without a FLUME run, and scores values of the percolation, the return time and the deep fraction against the record, best first. A screen to choose what to run, not a result: its scores do not carry over to FLUME (Expected Results). |
| `find_storms.py` | Finds other rain floods in the gauge's record by the rule under How to run, with their rain and snow. |
| `compare_storms.py` | One row of scores per storm and a figure with a panel per storm, with the scores of `compare_bear_creek.py`. |
| `compare_flash.py` | The peaks of NOAA's FLASH (tables of `tools/read_flash.py`) and of FLUME runs beside the gauge's, and a figure with a panel per storm. |
| `prepare_ef5.py` | Writes the input of EF5, the model behind FLASH, for a case: AORC rain on EF5's cells and a control file for each model and time step. EF5 and its maps are not in this repository. |
| `compare_ef5.py` | Scores EF5 and FLUME runs beside the gauge on the whole flow, and draws a figure with a panel per storm. |
| `fit_dry_weather.py` | The return time and the deep fraction of the lower store from the gauge's flow in dry weather, with no storm in the fit (How to run). |
| `compare_snow_and_loss.py` | A store of snow and two other laws for the deep loss, on the long daily record of this gauge or of North Clear Creek, and the store of snow against three SNOTEL stations. FLUME has none of them (Expected Results). |
| `prepare_warm_up.py` | The daily evaporation (gridMET) and the soil layer, 0 outside the basin, for a warm-up of a year or more with `tools/prepare_soil_start.py` (How to run). |
| `plot_bear_creek.py` | Calls `tools/flume_prep/basin_plot.py`. Draws the rain on the basin and the discharge at the gauge, observed and of each run; without `--out` it writes `Docs/sphinx_doc/figures/bear_creek.png` in the repository; a case of `--start` and `--end` needs `--out`. |
| `test_bear_creek.py` | Unit tests of the helpers of the scripts, with no download (CTest `bear_creek_helpers`). |
| `test_snow_and_loss.py` | Unit tests of `compare_snow_and_loss.py`, with no download (CTest `bear_creek_snow_and_loss`). |
| `BearCreekTests.cmake` | The CTest definitions. |

`prepare_bear_creek.py` also takes `--conductivity ssurgo` (the
Green-Ampt conductivity from SSURGO's `ksat_r`; default `texture`).
`Tests/NorthClearCreek` runs the values of the last storm run, unchanged,
on a neighbouring basin: they do not transfer (4.2 times the recorded
volume there; 1.27 times with values fitted to that basin).

`prepare_bear_creek.py --coarsen 2` writes the same case on cells of 60 m
(default 1; a `--data` folder of its own). With the values of
`lateral_ksat` that run gives 0.31 of the recorded volume and an
efficiency of -0.115 (0.72 and 0.773 at 30 m): the fit holds on the 30 m
grid only. With `flume.soil_water.valley_width=10` the two grids give 0.98
and 1.10 of the recorded volume (60 and 30 m), with efficiencies of 0.832
and 0.733. A new fit with the width gave 0.824 and 0.645, and like the
present values about half of the recorded volume from 180 to 300 h, so the
values stay. The tables and the two checks of the inputs
(`check_rain_gauges.py`, `check_long_record.py`) are in
`Tests/NorthClearCreek/README.md`.

## Data and acknowledgements

Nothing downloaded is redistributed in this repository; the script
fetches each file from its provider. All are open US public data except
the papers, which are read for context and cited.

| Data | Provider | Use | Terms |
| --- | --- | --- | --- |
| 3DEP 10 m DEM | U.S. Geological Survey, 3D Elevation Program, https://www.usgs.gov/3d-elevation-program (ImageServer at elevation.nationalmap.gov) | bed | public domain |
| NLCD 2013 | J. Dewitz (2023), National Land Cover Database 2021 Products (ver. 2.0), USGS data release, https://doi.org/10.5066/P9JZ7AO3, served by the Multi-Resolution Land Characteristics Consortium, https://www.mrlc.gov | Manning n | public domain |
| SSURGO | Soil Survey Staff, USDA Natural Resources Conservation Service, Soil Data Access, https://sdmdataaccess.sc.egov.usda.gov (and, with `--ssurgo-tables`, Web Soil Survey, https://websoilsurvey.nrcs.usda.gov) | soil, and the capacity of the soil layer | public domain |
| Discharge of gauge 06710385 | U.S. Geological Survey, Water Data for the Nation, Water Data APIs, https://api.waterdata.usgs.gov/ogcapi/v1 | observed discharge, and the record since 1986 for `find_storms.py` | public domain |
| AORC v1.1 | NOAA Office of Water Prediction, Analysis of Record for Calibration, NOAA Open Data Dissemination on AWS, https://registry.opendata.aws/noaa-nws-aorc/ | rain | open to the public; NOAA asks for attribution |
| National Water Model retrospective v3.0 | NOAA Office of Water Prediction, NOAA Open Data Dissemination on AWS, https://registry.opendata.aws/nwm-archive/ | starting moisture, and the snow water equivalent that `find_storms.py` reads | open to the public; NOAA asks for attribution |
| National Water Model retrospective v3.0, streamflow | NOAA Office of Water Prediction, NOAA Open Data Dissemination on AWS, https://registry.opendata.aws/nwm-archive/ | read once, not by a script here: the hourly flow of reach 188199 (gauge 06710385) in the tables of Expected Results | open to the public; NOAA asks for attribution |
| Daily mean flow of gauge 06710385 | U.S. Geological Survey, National Water Information System, https://waterservices.usgs.gov | `fit_dry_weather.py`, `compare_snow_and_loss.py` | public domain |
| gridMET, daily rain and grass reference evapotranspiration | J. T. Abatzoglou, Climatology Lab, https://www.climatologylab.org/gridmet.html | `fit_dry_weather.py`; the evaporation of the 90-day runs; `prepare_warm_up.py`; with the daily temperatures, `compare_snow_and_loss.py` | public domain (CC0) |
| SNOTEL, daily snow water of stations 936 (Echo Lake), 935 (Jackwhacker Gulch) and 937 (Michigan Creek) | USDA Natural Resources Conservation Service, National Water and Climate Center, https://wcc.sc.egov.usda.gov/awdbRestApi/swagger-ui/index.html (report service) | `compare_snow_and_loss.py --stations` | public domain |
| U.S. Climate Reference Network, Boulder 14 W, hourly | NOAA National Centers for Environmental Information, https://www.ncei.noaa.gov/pub/data/uscrn/products/hourly02/ | the check of AORC's time labels (`tools/README.md`) | public domain |
| Radar rain (`RadarOnly_QPE_15M`) and the FLASH files, May and July 2021 | NOAA National Severe Storms Laboratory, Multi-Radar Multi-Sensor (MRMS) and FLASH (developed with the University of Oklahoma; Flamig et al. 2020), from the NOAA Open Data Dissemination program, https://registry.opendata.aws/noaa-mrms-pds | the three storms of 2021 beside FLASH | open data; NOAA asks for attribution and that no endorsement by NOAA be implied |
| EF5 1.2.3, source code | Hydrometeorology and Remote Sensing Laboratory (HyDROS), University of Oklahoma, https://github.com/HyDROSLab/EF5, commit d71621b9 | the runs beside EF5; built by the user, nothing of it is here | public domain (Unlicense) |
| Settings of the operational FLASH, the 2 min step | HyDROS Laboratory, https://github.com/HyDROSLab/MRMS-FLASH-Configs | read once, not by a script here | no licence stated; not redistributed |
| EF5 parameter maps for the United States, 0.01 degree | Z. L. Flamig (2020), HyDROSLab/EF5-US-Parameters v1.0.0, Zenodo, https://doi.org/10.5281/zenodo.4009759 | `prepare_ef5.py`; downloaded by the user | "other (open)" on Zenodo; not redistributed here |
| Channel measurements of gauge 06710385 | U.S. Geological Survey, Water Data for the Nation, Water Data APIs, https://api.waterdata.usgs.gov/ogcapi/v1 | read once, not by a script here: the measured width of the creek | public domain |
| Fire perimeters | National Interagency Fire Center, Interagency Fire Perimeter History, https://data-nifc.opendata.arcgis.com | checked once, not by the script: the fires up to 2013 cover 0.08 km2 of the basin | public domain |
| Field-saturated conductivity at Sugarloaf, Colorado | B. A. Ebel, F. K. Rengers and G. E. Tucker (2016), Data release for observed and simulated hydrologic response for a first-order catchment during extreme rainfall 3 years after wildfire disturbance, U.S. Geological Survey data release, https://doi.org/10.5066/F7F769NK | read once, not by the script: 11 measurements on unburned soil, 81.9 to 487 mm/h, set beside the conductivity of the case (Expected Results) | public domain |

Papers and methods, cited only:

- B. A. Ebel, F. K. Rengers and G. E. Tucker, Observed and simulated
  hydrologic response for a first-order catchment during extreme rainfall
  3 years after wildfire disturbance, *Water Resources Research* 52,
  9367-9389, 2016, https://doi.org/10.1002/2016WR019110: measured
  conductivity of unburned forest soil about 40 km north of the basin, in this
  storm (Table 2), and a simulation with no surface runoff on the
  unburned slope.
- D. A. Martin and J. A. Moody, Comparison of soil infiltration rates in
  burned and unburned mountainous watersheds, *Hydrological Processes*
  15, 2893-2903, 2001, https://doi.org/10.1002/hyp.380: steady
  infiltration of unburned granitic soil under ponderosa pine near Pine,
  Colorado.
- B. A. Ebel, J. A. Moody and D. A. Martin, Post-fire temporal trends in
  soil-physical and -hydraulic properties and simulated runoff
  generation: Insights from different burn severities in the 2013 Black
  Forest Fire, CO, USA, *Science of the Total Environment* 802, 149847,
  2022, https://doi.org/10.1016/j.scitotenv.2021.149847: conductivity of
  long-unburned conifer forest soil.

- Z. L. Flamig, H. Vergara and J. J. Gourley, The Ensemble Framework For
  Flash Flood Forecasting (EF5) v1.2: description and case study,
  *Geoscientific Model Development* 13, 4943-4958, 2020,
  https://doi.org/10.5194/gmd-13-4943-2020: EF5, the model behind
  FLASH, and its parameter maps.
- D. Gochis and 25 others, The Great Colorado Flood of September 2013,
  *Bulletin of the American Meteorological Society* 96(9), 1461-1487,
  2015, https://doi.org/10.1175/BAMS-D-13-00241.1: the storm, the rain
  analyses (Stage IV low in the foothills, Table 2) and the saturated
  soils.
- S. E. Yochum, Colorado Front Range Flood of 2013: Peak flows and flood
  frequencies, *Proceedings of the 3rd Joint Federal Interagency
  Conference on Sedimentation and Hydrologic Modeling*, Reno, 2015,
  537-548: the peaks of the flood and their return intervals.
- L. A. Rossman and W. C. Huber, *Storm Water Management Model Reference
  Manual, Volume I: Hydrology (Revised)*, EPA/600/R-15/162A, U.S.
  Environmental Protection Agency, 2016: Tables 3-5 and 4-7, the latter
  from W. J. Rawls, D. L. Brakensiek and N. Miller, Green-Ampt infiltration
  parameters from soils data, *J. Hydraul. Eng.* 109(1), 62-70, 1983.
- D. D. Woolridge, *An assessment of streamflow production mechanisms for
  dam safety applications in the Colorado Front Range*, MS thesis,
  Colorado State University, 2019, and D. D. Woolridge and J. D. Niemann,
  *Mountain Basin Hydrologic Study*, Colorado Water Institute Completion
  Report 237, 2018: the 180-hour storm window, the capacity from the
  SSURGO depth to a restrictive layer, the percolation of 82.9 mm/h, and
  the HEC-HMS result for this storm.
- J. T. Abatzoglou, Development of gridded surface meteorological data for
  ecological applications and modelling, *International Journal of
  Climatology* 33, 121-131, 2013, https://doi.org/10.1002/joc.3413: the
  gridMET data.
- R. Barnes, C. Lehman and D. Mulla, Priority-flood: an optimal
  depression-filling and watershed-labeling algorithm for digital
  elevation models, *Computers & Geosciences* 62, 117-127, 2014.
- R. D. Jarrett, *Determination of Roughness Coefficients for Streams in
  Colorado*, U.S. Geological Survey Water-Resources Investigations Report
  85-4004, 1985, https://pubs.usgs.gov/wri/1985/4004/report.pdf (public
  domain): Eq. 6, the channel Manning value of the run with streams.

We thank the USGS for 3DEP, the NLCD, the gauge record and the channel
measurements; the NOAA National Severe Storms Laboratory and the
University of Oklahoma for MRMS and FLASH; Z. L. Flamig, H. Vergara,
J. J. Gourley and the HyDROS Laboratory for EF5 and its parameter maps; the
USDA NRCS for SSURGO and SNOTEL; the MRLC consortium; the NOAA Office of Water
Prediction for AORC and the National Water Model; NOAA NCEI for the
Climate Reference Network; John Abatzoglou and the Climatology Lab for
gridMET; the National Interagency Fire Center; B. A.
Ebel, F. K. Rengers and G. E. Tucker and the USGS for the Sugarloaf
measurements and their data release; D. A. Martin and J. A. Moody for
the infiltration measurements; the NOAA
Open Data Dissemination program and Amazon Web Services for hosting the
NOAA data; and the authors above.

## How to run

The case needs about 230 MB of downloads (190 MB of it the National Water Model file) and Python with numpy, rasterio,
pyproj and shapely. With `<repo>` the repository and `<build>` an MPI
build in double precision (the grid is on UTM coordinates), from an empty
directory:

```bash
python3 <repo>/Tests/BearCreek/prepare_bear_creek.py --data data --out case --download
```

A second run on the same `data` needs no `--download`; with it, only the
files not already there are fetched. Then the two runs (give
`<build>` as an absolute path):

```bash
mkdir -p runs/green_ampt && cd runs/green_ampt && mpiexec -n 8 <build>/flume <repo>/Tests/BearCreek/inputs_bear_creek FILE=../../case/case.inputs FILE=../../case/soil.inputs && cd ../..
```

```bash
mkdir -p runs/no_infiltration && cd runs/no_infiltration && mpiexec -n 8 <build>/flume <repo>/Tests/BearCreek/inputs_bear_creek FILE=../../case/case.inputs && cd ../..
```

Each run takes about 2 hours on 8 ranks of an Apple M-series laptop in
Release (the run with no infiltration 107 minutes, 199956 steps). Then:

```bash
python3 <repo>/Tests/BearCreek/compare_bear_creek.py --case case --runs runs/green_ampt runs/no_infiltration
```

```bash
python3 <repo>/Tests/BearCreek/plot_bear_creek.py --case case --runs runs/green_ampt runs/no_infiltration --out bear_creek.png
```

Without `--out` the plot overwrites `Docs/sphinx_doc/figures/bear_creek.png`
in `<repo>`.

**The whole storm with soil water.** `--window storm` sets the case to
00:00 UTC on 9 September to 12:00 UTC on 16 September, the 180 hours
Woolridge (2019) modelled, and `--soil-water` also writes
`soil_capacity.asc`, `soil_initial.asc` and `soil_water.inputs` (see
`Docs/sphinx_doc/theory/SourceTerms.rst`):

```bash
python3 <repo>/Tests/BearCreek/prepare_bear_creek.py --data data --out storm --download --window storm --soil-water --percolation 2 --return-time 240
```

The storm window takes the National Water Model file of its own start,
178 MB more. The soil is drier then than on 12 September: the basin mean
Green-Ampt deficit is 0.0387 (0.0070 in the 42-hour case).

- **Capacity.** The soil layer of FLUME drains all its water, so its
  capacity is the drainable water: for each SSURGO component, the porosity
  of the whole soil less its water at 1/3 bar (field capacity), times the
  depth to a restrictive layer (from Soil Data Access, or with
  `--ssurgo-tables DIR` from the tabular folder of a Web Soil Survey
  download; the same folder gives the `ksat_r` of
  `--conductivity ssurgo`, with or without `--soil-water`). A soil component with no 1/3-bar water is left out of the
  mean of its map unit (12 of the 268 soil components of the basin's map
  units, 0.5 % of the soil area; `case.txt` has the count).
  Basin mean 117.8 mm. `--capacity porosity` takes the whole porosity
  (213.6 mm) and `--capacity-factor` scales either.
- **Start.** The layer starts empty (`--initial-saturation 0`, the
  default): the storm window starts before the rain, and the layer holds
  only water above field capacity.
- **The other values.** `--percolation` (default 82.9 mm/h, the
  weathered-bedrock value Woolridge used), `--return-time` (default 24 h)
  and `--deep-fraction` (default 0) go to `soil_water.inputs` as they are.
  They are values to fit, not measurements.

`screen_soil_water.py` scores values of the three without a FLUME run,
best first:

```bash
python3 <repo>/Tests/BearCreek/screen_soil_water.py --case storm --percolation 2 8 82.9 --return-time 96 240 --deep-fraction 0 0.3 0.5
```

The two runs of the table below, on 4 ranks (the two keys after the
files replace the type of `soil_water.inputs` and add the transmissivity):

```bash
mkdir -p runs_storm/column && cd runs_storm/column && mpiexec -n 4 <build>/flume <repo>/Tests/BearCreek/inputs_bear_creek FILE=../../storm/case.inputs FILE=../../storm/soil.inputs FILE=../../storm/soil_water.inputs && cd ../..
```

```bash
mkdir -p runs_storm/lateral && cd runs_storm/lateral && mpiexec -n 4 <build>/flume <repo>/Tests/BearCreek/inputs_bear_creek FILE=../../storm/case.inputs FILE=../../storm/soil.inputs FILE=../../storm/soil_water.inputs flume.soil_water.type=lateral flume.soil_water.transmissivity=1 && cd ../..
```

They took 2 h 25 min (573606 steps) and 3 h 34 min (717943 steps) on an
Apple M-series laptop in Release. Score and plot them as above, with
`--case storm`; without `--out` the plot of a storm case overwrites
`Docs/sphinx_doc/figures/bear_creek_storm.png`.

**The storm with streams cut and a channel Manning value.** Three more
options of the prepare script go to `tools/prepare_rasters.py`
(`tools/README.md`, `Docs/sphinx_doc/Preprocessing.rst`). They are off by
default, and without them `bed.asc` and `manning.asc` are the same files
byte for byte:

```bash
python3 <repo>/Tests/BearCreek/prepare_bear_creek.py --data data --out storm_streams --window storm --soil-water --percolation 2 --return-time 240 --stream-area 5 --breach-streams --stream-manning 0.08
```

- **`--stream-area 5`.** Stream cells are the cells that at least 5 km2
  drain through, by the steepest of the four faces on the bed filled to
  its spill levels: 3844 cells of the basin, 1.3 % of it. The value is a
  judgement: down to 5 km2 the mean slope of the main stem is 0.037,
  inside the range of the equation below.
- **`--breach-streams`.** Going down each stream, a cell that stands
  above the lowest cell upstream of it is lowered to that level. Only
  stream cells change, only downward, and only to levels the bed already
  had: 783 cells, by up to 9.37 m, 638000 m3 of bed in all. The
  depressions of the run grid hold 1.12 million m3 after it (2.26 million
  m3 before); those off the streams stay. The basin (265.873 km2) and the
  outlet cell do not change.
- **`--stream-manning 0.08`.** Jarrett (1985), Eq. 6, from 21 stream
  sites in Colorado: n = 0.39 S^0.38 R^-0.16, with the friction slope S
  and the hydraulic radius R in feet, for slopes of 0.002 to 0.04 and R
  of 0.5 to 7 ft; standard error 28 %. The main stem below 50 km2 of
  drainage falls 0.0206 over 28 km; with R = 2 ft the equation gives
  0.080. On the steeper streams of 5 to 50 km2 (slope near 0.037) it
  gives 0.10 to 0.11, so 0.08 is 20 to 28 % low there. The land-cover
  value on these cells had a median of 0.40.

The run, with the same deck and soil values as `lateral`:

```bash
mkdir -p runs_streams/lateral_streams && cd runs_streams/lateral_streams && mpiexec -n 4 <build>/flume <repo>/Tests/BearCreek/inputs_bear_creek FILE=../../storm_streams/case.inputs FILE=../../storm_streams/soil.inputs FILE=../../storm_streams/soil_water.inputs flume.soil_water.type=lateral flume.soil_water.transmissivity=1 && cd ../..
```

It took 3 h 01 min (602634 steps). The figure of this run is
`Docs/sphinx_doc/figures/bear_creek_storm_streams.png`
(`plot_bear_creek.py --case storm_streams --runs <lateral> <lateral_streams> --out <file>`).

**The storm with SSURGO's conductivity.** One more option,
`--conductivity ssurgo` (Purpose, Soil), added to the command above. It
is off by default, and without it the files and `case.txt` do not
change. It needs SSURGO's `ksat_r`: from `--ssurgo-tables DIR`, or from
Soil Data Access (with `--download` the first time; kept in
`data/sda_ksat.json`).

```bash
python3 <repo>/Tests/BearCreek/prepare_bear_creek.py --data data --out storm_ksat --window storm --soil-water --percolation 2 --return-time 240 --ssurgo-tables <tabular> --stream-area 5 --breach-streams --stream-manning 0.08 --conductivity ssurgo
```

Only `conductivity.asc` differs from `storm_streams`. A map unit of the
basin with a soil component the source does not hold, or whose horizon
has no `ksat_r` above 0, stops the script. Outside the basin, where no
rain reaches the ground, such a map unit keeps the table's value;
`case.txt` counts them (21 here, all because the Web Soil Survey
download covers less than the grid). The run is the same command as
`lateral_streams` with `storm_ksat` for `storm_streams`. It took 4 h
51 min (571910 steps) with the Python tests running beside it for about
an hour. The figure is
`Docs/sphinx_doc/figures/bear_creek_storm_ksat.png`.

**Other storms.** `--start` and `--end` (UTC) take any dates in place of
`--window`. The rule of `find_storms.py` chose the storms:

1. The rise at a time is the discharge less the lowest of the 48 hours
   before. Peaks are taken from the highest rise down, more than 7 days
   apart, over the record from October 1986.
2. The window is the 180 hours from 00:00 UTC four days before the day of
   the peak, that of September 2013.
3. A window is left out past the end of the National Water Model archive
   (1 February 2023), with a gap in the record above 1 hour, or with a
   basin-mean snow water equivalent above 1 mm at its start or end.
4. The next eight in rank below September 2013 are the storms.

Two peaks above them in rank are past the end of the archive: 25 June
2026 (a rise of 35.7 m3/s, above the 30.4 of September 2013; the gauge's
record marks it estimated and affected by regulation or diversion) and
22 June 2023 (6.9 m3/s). Eight more are left out for snow. The plan also
has the first three storms on cells of 30 m.

The rule and the settings were written down before any of these runs, and
the scores to report before any result was read.

```bash
python3 <repo>/Tests/BearCreek/find_storms.py --case storm --data data --download --table storms.txt
python3 <repo>/Tests/BearCreek/prepare_bear_creek.py --data data60 --out s2006jul --download --coarsen 2 --start 2006-07-05T00:00 --end 2006-07-12T12:00 --soil-water --percolation 2 --return-time 240 --stream-area 5 --breach-streams --stream-manning 0.08 --conductivity ssurgo
mkdir -p runs_storms/s2006jul && cd runs_storms/s2006jul && mpiexec -n 4 <build>/flume <repo>/Tests/BearCreek/inputs_bear_creek FILE=../../s2006jul/case.inputs FILE=../../s2006jul/soil.inputs FILE=../../s2006jul/soil_water.inputs flume.soil_water.type=lateral flume.soil_water.transmissivity=1 flume.soil_water.valley_width=10 && cd ../..
python3 <repo>/Tests/BearCreek/compare_storms.py --cases s2006jul --runs runs_storms/s2006jul --table storms_table.txt --figure storms.png
```

The other storms take the same commands with the dates of the table in
Expected Results. `data60` is a folder of its own for the 60 m grid (the
30 m `data` stops the script); each storm adds a file of about 178 MB of
the National Water Model. A run takes 6 to 17 minutes on cells of 60 m
with 4 processes, 22 to 38 with the soil layer half full, and about 3
hours on cells of 30 m.

**Values of the lower store from dry weather.** `fit_dry_weather.py` reads
the daily flow of the case's gauge and gridMET's daily rain and grass reference
evapotranspiration at its points inside the basin. A dry spell is 7 days or
more in a row between 1 July and 31 October with at most 1 mm of rain a day, less
the first 5 dry days after a wet one; days with a missing or estimated
flow end it. Each spell gives a rate, minus the slope of ln Q, and the return
time is 1 over their median. The deep fraction is then the one with which the
two stores, stepped from 1 June to 31 October of every year and set to the
gauge's flow on 1 July, give the gauge's water over all the years.

```bash
python3 <repo>/Tests/BearCreek/fit_dry_weather.py --case s2006jul --data dry --download --leave-out 1987 1990 1997 1998 1999 2006 2013 2015 --table fit.txt
```

With `--free-run` at its end the same command also gives the deep fraction of stores that are never set from the gauge (0.47).

| Option | Default | Effect |
| --- | --- | --- |
| `--case` | required | a case of `--soil-water` without `--seal-streams`; a sealed one stops |
| `--data` | required | the folder of the downloads; files are named after the gauge and the gridMET point |
| `--first-year`, `--last-year` | 1987, 2022 | the years read, from 1979; the flow must reach the end of the last |
| `--leave-out` | none | years that give no value to the fit |
| `--percolation` | that of the case | mm/h, above 0: the percolation of the runs |
| `--free-run` | off | also the deep fraction of stores stepped through the whole record and never set from the gauge, from the water of 1 April to 31 October; the first year only warms them up; a year with less than half of that season measured is left out; needs 2 even and 2 odd years after the first. For runs that start from a long warm-up |
| `--download` | off | fetch what is not in `--data` |
| `--table` | none | also write the output to this file |

`compare_snow_and_loss.py` tries a store of snow and two other laws for the deep loss on the same record
(Expected Results). It changes no FLUME run.

| Option | Default | Effect |
| --- | --- | --- |
| `--case` | required | a case of either basin with `--soil-water` and without `--seal-streams`; a sealed one stops |
| `--data` | required | the folder of the downloads; one for each basin |
| `--download` | off | fetch what is not in `--data`: each variable and year of gridMET is a file of the whole country, cut to the points |
| `--first-year`, `--last-year` | 1987, 2022 | the years stepped, from 1979; the first only warms the stores up; 2 even and 2 odd years are needed after it |
| `--leave-out` | none | years that give no value to the fit and are scored apart; the first year gives none in any case |
| `--melt-factor` | none: no snow | mm/°C/day, above 0: with a store of snow |
| `--snow-temperature` | 1.5 | °C, -5 to 5: at or below it a day's precipitation is snow; stops without `--melt-factor` or `--stations` |
| `--evaporation-under-snow` | off | soil water evaporates on days with snow on the ground too; stops without `--melt-factor` |
| `--return-time` | 1604 | h, above 0 |
| `--percolation` | that of the case | mm/h, above 0 |
| `--also LAW VALUE` | none | also score this value of `share` (0 to 1), `amount` or `leak` (0 to 50 mm a day), not fitted |
| `--window DAY N` | none | also the water of N days from DAY on, over the days with a measured flow |
| `--stations` | off | the store of snow against the SNOTEL stations; no creek; without `--melt-factor` the factor is fitted, from 1.6 to 6.0. Of the options above it takes `--case`, `--data`, `--download`, `--melt-factor` and `--snow-temperature`, and stops with any other |
| `--table` | none | also write the output to this file |

Prepare a storm with the values of `fit_dry_weather.py` and run it:

```bash
python3 <repo>/Tests/BearCreek/prepare_bear_creek.py --data data60 --out s2006dry --coarsen 2 --start 2006-07-05T00:00 --end 2006-07-12T12:00 --soil-water --percolation 2 --return-time 1604 --deep-fraction 0.9116 --stream-area 5 --breach-streams --stream-manning 0.08 --stream-slopes --seal-streams --conductivity ssurgo
mkdir -p runs_storms/s2006dry && cd runs_storms/s2006dry && mpiexec -n 4 <build>/flume <repo>/Tests/BearCreek/inputs_bear_creek FILE=../../s2006dry/case.inputs FILE=../../s2006dry/soil.inputs FILE=../../s2006dry/soil_water.inputs flume.soil_water.type=lateral flume.soil_water.transmissivity=1 flume.soil_water.valley_width=10 flume.soil_water.initial_file=<soil> flume.soil_water.lower_initial_file=<lower> && cd ../..
```

- `--stream-slopes` writes `stream_slopes.asc` for
  `flume.soil_water.stream_file`. `--seal-streams` (off by default, only with
  `--stream-slopes`) writes 0 in `soil_capacity.asc` and `soil_initial.asc` on
  the stream cells: the creek then takes no water in, and returns what the
  soil beside it hands over.
- `<lower>` is a grid in mm that no script writes: one depth,
  `Q k / ((1 - d) A)`, on the basin cells with a soil layer, 0 elsewhere. `Q` is
  the gauge's daily mean flow of the last whole local day before the window (two days
  before its start date), `k` and `d` the values above, and `A` the area of those cells.
  Water put in the lower store of a sealed cell would return less the deep fraction.
- `<soil>` is the soil layer of `tools/prepare_soil_start.py` from 90 days of
  rain and evaporation, set to 0 on the stream cells and outside the basin.

The runs of Expected Results took the numbers of the streams on the bed with
the streams cut in, as the 90-day runs did.

**A warm-up of two years.** The soil layer and the lower store on 3 May 1999,
from the rain and the evaporation of the two years before and nothing of the
gauge, and the run of 90 days and the storm of 1 August from them. First the case of the storm,
its stream cells sealed, and the rain from 3 May to the end of the storm:

```bash
python3 <repo>/Tests/BearCreek/prepare_bear_creek.py --data data60 --out s1999dry --coarsen 2 --start 1999-08-01T00:00 --end 1999-08-08T12:00 --soil-water --percolation 2 --return-time 1604 --deep-fraction 0.9116 --stream-area 5 --breach-streams --stream-manning 0.08 --stream-slopes --seal-streams --conductivity ssurgo --download
python3 <repo>/tools/prepare_rain.py --crs EPSG:26913 --lower 443000 4377000 --cells 500 270 --cell 60 --rain-cell 240 --start 1999-05-03T00:00 --end 1999-08-08T12:00 --aorc --data aorc --download --out rain_run
```

Then the warm-up:

```bash
python3 <repo>/Tests/BearCreek/prepare_warm_up.py --case s1999dry --data gridmet --download --start 1997-05-03 --end 1999-05-03 --out warm_up
python3 <repo>/tools/prepare_rain.py --crs EPSG:26913 --lower 443000 4377000 --cells 500 270 --cell 60 --rain-cell 960 --start 1997-05-03T00:00 --end 1999-05-03T00:00 --aorc --data aorc --download --out rain_before
OPENBLAS_NUM_THREADS=1 python3 <repo>/tools/prepare_soil_start.py --crs EPSG:26913 --lower 443000 4377000 --cells 500 270 --cell 60 --rain rain_before/rain/index.txt --capacity warm_up/soil_capacity.asc --percolation 2 --return-time 1604 --deep-fraction 0.9116 --evaporation-file warm_up/evaporation.txt --depletion-fraction 1 --step 3600 --longest-hold 86400 --out soil_start
```

And the run, with the mean evaporation of the 90 days and none in the
storm window, as in the run from empty stores:

```bash
printf '0 0.18371\n7776000 0\n' > evaporation_run.txt
mkdir -p runs_storms/s1999warm && cd runs_storms/s1999warm && mpiexec -n 4 <build>/flume <repo>/Tests/BearCreek/inputs_bear_creek FILE=../../s1999dry/case.inputs FILE=../../s1999dry/soil.inputs FILE=../../s1999dry/soil_water.inputs flume.rain.file=../../rain_run/rain/index.txt flume.evaporation.file=../../evaporation_run.txt flume.stop_time=8424000 flume.soil_water.depletion_fraction=1 flume.soil_water.type=lateral flume.soil_water.transmissivity=1 flume.soil_water.valley_width=10 flume.soil_water.stream_file=../../s1999dry/stream_slopes.asc flume.soil_water.initial_file=../../soil_start/soil_initial.asc flume.soil_water.lower_initial_file=../../soil_start/soil_lower_initial.asc && cd ../..
```

For the run with the deep fraction of `--free-run` add `flume.soil_water.deep_fraction=0.47` to its command. The stores of the
warm-up stay as they are: the fraction acts on the water that leaves them.

The stores are those of 3 May 1999, 00:00 UTC: the run must start then, not at the
window of the storm. `soil_start/soil_start.inputs` names the same two
grids and also the capacity without the cells outside the basin; the run here
keeps the case's own. With one year (`--start 1998-05-03`) the
last command of the warm-up stops: the runs from empty and from full stores still differ
by up to 3.4 mm. The rain of the warm-up is about 25 MB of downloads and 17521 small grids.

| Option of `prepare_warm_up.py` | Default | Effect |
| --- | --- | --- |
| `--case` | required | a case of `--soil-water`, with or without `--seal-streams` |
| `--data` | required | the folder of the gridMET files, named after the gauge, the days and the point; a file with a day missing stops |
| `--download` | off | fetch what is not in `--data` or lacks a day; gridMET is a day or more behind |
| `--start`, `--end` | required | the first day of the warm-up (from 1979) and the day after its last |
| `--out` | required | gets `evaporation.txt` and `soil_capacity.asc`; not the case's own folder |

**Three storms of 2021 beside FLASH.** FLASH's archive starts on 14 October
2020, and the moisture archive of the cases ends on 1 February 2023. The
rises of 23 May, 6 July and 24 July 2021 are between them. Each case takes the
two commands of "Values of the lower store from dry weather" with its dates, and
`--download` on the first. The starts:

| Window from | 19 May | 2 July | 20 July |
| --- | --- | --- | --- |
| Evaporation of the 90 days before, mm/h (gridMET) | 0.10163 | 0.16314 | 0.18354 |
| Gauge's daily flow two days before, m3/s | 2.333 | 1.801 | 1.484 |
| Lower store, mm | 600 | 463 | 382 |

The soil layer is that of `prepare_soil_start.py` with `--percolation 2
--return-time 240 --deep-fraction 0 --depletion-fraction 1`. For 24 July, FLASH and the radar rain:

```bash
python3 <repo>/tools/read_flash.py --box -105.337 39.6335 -105.334 39.6365 --start 2021-07-23T00:00 --end 2021-07-24T23:50 --data flash --download --out s2021jul24.csv --products CREST_Q SAC_Q HP_Q
python3 <repo>/tools/prepare_rain.py --crs EPSG:26913 --lower 443000 4377000 --cells 500 270 --cell 60 --rain-cell 240 --start 2021-07-20T00:00 --end 2021-07-27T12:00 --product RadarOnly_QPE_15M --missing previous --data mrms --download --out radar/s2021jul24
python3 <repo>/Tests/BearCreek/compare_flash.py --cases s2021jul24 --flash s2021jul24.csv --runs "AORC rain" runs/s2021jul24 --runs "radar rain" runs_radar/s2021jul24 --table flash_table.txt --figure flash.png
```

| Option of `compare_flash.py` | Default | Effect |
| --- | --- | --- |
| `--cases` | required | cases of `prepare_bear_creek.py` |
| `--flash` | required | one table of `read_flash.py` for each case, in the same order, over the gauge's cell alone; a table of more cells or (with pyproj) of another cell, one not in m3/s, or one that does not cover the gauge's peak stops |
| `--runs NAME DIR ...` | required, may be repeated | a name and one run for each case, in the same order; a run that did not end, or whose water does not balance, stops. The order is not checked: the last column of the table names the folder of each run |
| `--table` | none | also write the table to this file |
| `--figure` | none | draw the flow of the gauge and the runs (at most 4 `--runs`), and FLASH's CREST peak where it has a time; needs matplotlib |

For a radar run, copy `case.inputs`, change its line `FILE = <case>/rain/rain.inputs` to
the `rain.inputs` of the radar folder, and give the copy in its place; the rest is that of the
AORC run. For 6 July `prepare_rain.py` stops: the archive lacks the four files of 2 July
08:00 to 08:45. That rain was made in two calls, to 07:45 and from 08:45, and their
`index.txt` joined by hand with a grid of 0 between (AORC has no rain on the grid from 04:00 to 13:00
that day). The runs of 2021 took 20 to 55 minutes on 4 processes.

**Nine older storms beside EF5.** FLASH has no archive before October 2020, but its
model is open. Build EF5 (https://github.com/HyDROSLab/EF5, commit d71621b9; it needs
libtiff and libgeotiff) and unpack its parameter archive
(https://doi.org/10.5281/zenodo.4009759, about 900 MB) into a folder, here `ef5_maps`; neither is changed.
The cases and runs are those of "Values of the lower store from dry weather", made with `--seal-streams`. Then, for each storm:

```bash
python3 <repo>/Tests/BearCreek/prepare_ef5.py --case s2006jul --parameters ef5_maps --data aorc --download --out ef5/s2006jul --model crest sac --step 2 5
ef5 ef5/s2006jul/crest_2min.txt
python3 <repo>/Tests/BearCreek/compare_ef5.py --cases s1999aug s2006jul --ef5 CREST ef5/s1999aug/crest_2min ef5/s2006jul/crest_2min --runs "sealed streams" runs/s1999aug runs/s2006jul --table ef5_table.txt --figure ef5.png
```

| Option of `prepare_ef5.py` | Default | Effect |
| --- | --- | --- |
| `--case` | required | a case of `prepare_bear_creek.py`; its start, end and gauge are used |
| `--parameters` | required | the unpacked archive, the folder that holds `crest.txt`; a missing map stops |
| `--data`, `--download` | required, off | the folder of the AORC files; fetch those that are missing (about 10 MB for a storm and the year before) |
| `--out` | required | a new or empty folder, with no space in its path (EF5 cannot read one) |
| `--model` | `crest` | `crest`, `sac` or both |
| `--step` | 2 | time steps in min, each dividing the hour. EF5 drains a fixed share of its interflow store in every step, so the step is part of the model: 2 is that of FLASH's published settings, 5 that of the archive's files |
| `--warm-up` | 365 | days of rain before the case, 0 to 3660; the run may not start before AORC does, 1 February 1979 |
| `--initial-water` | the archive's 75 | soil water at the start of the warm-up, 0 to 100 % of the capacity; CREST only |

| Option of `compare_ef5.py` | Default | Effect |
| --- | --- | --- |
| `--cases` | required | cases of `prepare_bear_creek.py` |
| `--ef5 NAME DIR ...` | required, may be repeated | a name and EF5's output folder for each case, in the same order; one that lacked a rain file, does not cover the case, has unequal steps or a flow that is not a number, or is of another gauge stops |
| `--runs NAME DIR ...` | none, may be repeated | a name and the FLUME run of each case, in the same order |
| `--table` | none | also write the table to this file |
| `--figure` | none | draw the flows, at most 4 `--ef5` and `--runs`; needs matplotlib |

The control file holds the parameter blocks of the archive's own file with two choices of this
script. The monthly evaporation map is read by the hour: with the archive's
`FREQ=1m` a run that starts inside a month reads the next month's map. And the gauge is given without its
area, with which EF5 may move it to another cell (here it does not). The rain grids have their corner half
a cell to the north-west: EF5 looks rain up at the corners of its cells in single precision, and on a grid with the same
edges most cells of this basin got the rain of the cell beside them. A run of a year takes about 10 s.

The runs on radar rain are not made by a script here: in a copy of the rain folder the last 180 h
are the 15 min files of `prepare_rain.py`'s download on EF5's cells in mm/h, each earlier hour is given four
times, and the control file has `FREQ=15u` and `NAME=rain_YYYYMMDD_HHUU.asc`. The four missing files of 2 July
2021 are 0.

## Expected Results

Discharge at the gauge (mean over 900 s centred on each value of the
record). Time from the start of the run, 18:00 UTC on 12 September; the
observed peak, 38.23 m3/s, is at 18.50 h, and the creek carried 10.53 m3/s
at the start. The event flow is the observed flow less that starting
flow: peak 27.69 m3/s, volume 2.32 million m3 (8.74 mm over the basin).

| Run | Rain on the basin, mm | Infiltrated, mm | Volume at the gauge, m3 | Peak, m3/s | Peak at, h | NSE of the event flow | Volume bias |
| --- | --- | --- | --- | --- | --- | --- | --- |
| green_ampt | 59.08 | 57.51 | 298 | 0.011 | 28.75 | -2.81 | -1.000 |
| no_infiltration | 59.08 | 0 | 13274550 | 303.1 | 15.50 | -131.8 | +4.710 |
| observed (event) | | | 2323070 | 27.69 | 18.50 | | |

The two runs bracket the record. With Green-Ampt, the gauge passes 298 m3
in 42 hours: the soil takes 97 % of the rain on the basin and the rest is
still on the ground at the end. With no infiltration, 84.5 % of the rain
passes the gauge (the rest is on the ground at the end, and 0.07 % crosses
the divide on the ground and leaves through the other sides), the peak is
11 times the observed event peak and comes 3 hours earlier, and the volume
is 5.7 times the event volume. The observed hydrograph is low and broad:
the creek stays above 30 m3/s for 18 hours. That is the shape of water
that passed through the soil, which these two runs do not model (Purpose).

What is exact: the water-balance residual is at most 4.1e-15 of the rain
in both runs, and the rain on the basin is the same in both (the canopy
store outside the basin never fills).

The numbers are what the runs give in double precision; no CTest pins
them.

**The whole storm with soil water.** Time from 00:00 UTC on 9 September.
The creek carried 1.14 m3/s at the start; the observed peak, 38.23 m3/s,
is at 108.50 h. The event flow has a peak of 37.09 m3/s and a volume of
9.46 million m3 (35.6 mm over the basin, 19 % of the rain). Both runs:
Green-Ampt from the same soil grids, with the starting deficit of
9 September (mean 0.0387), and a soil layer of the drainable water (mean
117.8 mm) that starts empty, percolation 2 mm/h, return time 240 h, deep
fraction 0. `lateral` adds a transmissivity of 1 m2/h.

| Run | Rain on the basin, mm | Infiltrated, mm | Kept by the soil, mm | Volume at the gauge, m3 | Peak, m3/s | Peak at, h | NSE of the event flow | Volume bias |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| column | 187.34 | 218.80 | 183.99 | 16270 | 1.10 | 166.50 | -1.47 | -0.998 |
| lateral | 187.34 | 214.04 | 152.94 | 6502807 | 54.59 | 110.50 | 0.52 | -0.314 |
| observed (event) | | | | 9462744 | 37.09 | 108.50 | | |

![The rain on the basin and the discharge at the gauge over the whole storm](../../Docs/sphinx_doc/figures/bear_creek_storm.png)

The infiltrated depth is gross: water that returns to the surface and
soaks in again downslope is counted each time, so it can be above the
rain. "Kept by the soil" is the infiltrated depth less the returned depth.

- **column.** The lower store returns 34.8 mm to the surface, each cell to
  itself. On the slopes the soil layer has room again by then, and the
  water soaks back in: 0.06 mm reaches the gauge.
- **lateral.** The soil layers hand water down the slope, the layers of
  the hollows and valley floors fill, and full layers take no more and
  return the excess: 61.1 mm returns to the surface, 26.7 mm of it soaks
  in again, 9.9 mm is still on the ground at the end and 24.5 mm passes
  the gauge. The run's peak is 2 hours after the observed one and 47 %
  above the observed event peak, and the three later rises come at about
  the right times.
- **What lateral misses.** It has no flow at the gauge before 106 h. The
  creek carried about 10 m3/s from 78 to 96 h and had reached 36.5 m3/s
  by 106 h, 8.5 mm in all: the run misses the whole rise, then arrives as
  a front (0 to 22.5 m3/s in one hour). By 106 h the soil had returned
  18.4 mm and 13.4 mm was on the ground, on its way: the channels start
  dry, the Manning values are those of overland flow, and the cells are
  30 m. Its recessions are faster than the record's. Part of the volume
  bias is water still on the ground at the end.
- **Where that water was (read from the checkpoints after the run).** Two
  things in the prepared case hold it, and neither is the soil model.
  (1) The 30 m bed has depressions: filling it to its spill levels (four
  neighbours, from the edge of the run box) takes 5.0 mm over the basin,
  2.5 mm of it on streams that drain more than 20 km2. One of them is on
  the main stem about 3 km above the gauge, with 247 of the 266 km2
  behind it: 76 cells, up to 9.4 m deep, 267000 m3. It was 6 % full at
  91.8 h, 38 % at 100.5 h and full at 110.3 h, so the front at 106 h is
  this pool spilling. What the barrier is (a road fill, a bridge deck, a
  canyon narrower than a cell) was not checked. At the end 4.9 mm sits
  below the spill levels, half of the 9.9 mm on the ground and close to
  half of the 11.1 mm the run is short of the record. (2) The Manning
  file comes from land cover alone, so the creek has the value of the
  forest floor: the median on the main stem (more than 50 km2 upstream)
  is 0.40, and the median speed there is 0.19 m/s at 100.5 h and 0.27 m/s
  at 110.3 h, more than a day over its 32 km. The run below changes
  both.

How the values were chosen, and what that makes the result:

- Capacity and start: from SSURGO as above, not fitted.
- Percolation, return time, deep fraction: the screen scored (2 mm/h,
  240 h, 0) second of the 18 combinations tried, against this record
  (NSE 0.756, volume ratio 1.00). The screen did not carry over: FLUME's
  `column` run with the same values has NSE -1.47 and a volume ratio of
  0.002, because the screen leaves out the water that soaks in again. So
  these values are not fitted to FLUME; they are the ones the screen
  pointed to. A first run with (82.9 mm/h, 240 h, 0.3) was stopped at
  115 h with no flow at the gauge and is not in the table.
- Transmissivity: one value, 1 m2/h, chosen once by judgement. Only its
  ratio to the capacity enters. For a soil 1 m deep it is a lateral
  conductivity of 1 m/h, about 120 times the mean Green-Ampt
  conductivity; the soils here are shallower (about 0.64 m on average),
  which makes it about 1.6 m/h. No other value was run.

So the `lateral` score is one fit on one storm at one gauge, with one run
of the last parameter and the record in hand. It is not a validation, and
other values may fit as well or better: in the screen the return time and
the deep fraction trade off and the window has no recession to tell them
apart. Woolridge (2019) reports a Nash-Sutcliffe coefficient of 0.83 for
this storm at the Colorado DWR gauge Bear Creek at Evergreen with HEC-HMS
soil moisture accounting calibrated per basin and other rain (SPAS), and
finds subsurface stormflow the dominant mechanism. The runs here are
consistent with that: nothing reaches the creek without water that passed
through the soil, and in FLUME that water reached the creek only with
`lateral`. The water-balance residual is at most 7.0e-15 of the rain on
the run domain in both runs.

**The storm with streams cut and a channel Manning value.** One run,
`lateral_streams`: the `lateral` run again, with the same soil values and
deck, on the case prepared with `--stream-area 5 --breach-streams
--stream-manning 0.08` (How to run). It was run once. The three values
were set before the run, from the bed and from Jarrett (1985), and none
was changed after it.

| Run | Infiltrated, mm | Kept by the soil, mm | Volume at the gauge, m3 | Peak, m3/s | Peak at, h | NSE of the event flow | Volume bias | First hour above 1 m3/s | On the ground at the end, mm |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| lateral | 214.04 | 152.94 | 6502807 | 54.59 | 110.50 | 0.516 | -0.314 | 106.0 | 9.9 |
| lateral_streams | 213.99 | 152.95 | 7782876 | 82.02 | 104.50 | 0.533 | -0.178 | 62.8 | 5.1 |
| observed (event) | | | 9462744 | 37.09 | 108.50 | | | 31.3 | |

![The discharge at the gauge over the whole storm, with and without the stream options](../../Docs/sphinx_doc/figures/bear_creek_storm_streams.png)

- **What changed for the better.** The pool on the main stem is gone, and
  with it the front at 106 h: flow passes the gauge from 63 h, and about
  3 m3/s from 70 to 96 h (the record: about 10). By the time of the
  observed peak 7.5 mm has passed the gauge (`lateral`: 1.0 mm; the
  record: 9.8 mm). The volume is 29.3 mm, 0.82 of the record's 35.6 mm
  (`lateral`: 24.5 mm, 0.69), and 5.1 mm is on the ground at the end, not
  9.9 mm.
- **What changed for the worse.** The peak is 82.0 m3/s, 2.2 times the
  observed event peak, and 4 hours early (`lateral`: 1.47 times, 2 hours
  late). The flow rises by 36 m3/s in one hour; the record's fastest
  hour is 4.8 m3/s. The two later rises are also higher and earlier:
  37.2 m3/s at 143.8 h and 45.4 m3/s at 167.5 h (the record: 24.6 at
  130.3 h and 34.0 at 171.8 h). The recessions are still faster than the
  record's.
- **The score.** The efficiency moves from 0.516 to 0.533: the gain
  before the peak is offset by the higher peak. The soil part is the
  same (61.0 mm returned, 26.7 mm soaked in again), so the difference is
  the path on the surface.
- **How to read it.** The two options remove an artefact of the prepared
  bed, and the early flow and the volume move toward the record. They
  also suggest that the peak of `lateral` was held down and delayed by
  that artefact: with the creek open and faster, the return of soil water
  after the burst of 97 to 100 h arrives too fast and too much at once.
  What would slow it (a soil return spread over a longer time, Manning
  values on the hillslopes, a channel narrower than a cell, storage on
  the valley floor) was not tried: no second run was made.

**The storm with SSURGO's conductivity.** One run, `lateral_ksat`:
`lateral_streams` again with `--conductivity ssurgo` (How to run), the
same deck, stream options and soil-layer values. It was run once and no
value was changed after it. Only the Green-Ampt conductivity differs:
basin mean 76.96 mm/h in place of 8.41.

Why this was tried. In `lateral`, 5.3 mm of the 35.8 mm of rain
between 88.4 and 100.5 h was not taken by the ground, and 2.4 mm of that
on soil that was not full, where the rain beat the Green-Ampt rate.
Measurements on unburned forest soil of the Front Range are far above
the table's values: 81.9 to 487 mm/h on 11 plots at Sugarloaf, geometric
mean 279 (Ebel et al. 2016, Table 2, and its data release); 120 ± 130
mm/h on granitic soil under ponderosa pine (Martin and Moody 2001); and
Ebel et al. (2022) put long-unburned conifer forest above 100 mm/h. The
simulation of the unburned slope at Sugarloaf in this storm gave no
surface runoff. These support the order of SSURGO's values, not the
values themselves.

| Run | Infiltrated, mm | Kept by the soil, mm | Volume at the gauge, m3 | Peak of the main rise, m3/s | at, h | Highest flow, m3/s | at, h | NSE of the event flow | Volume bias | First hour above 1 m3/s | Passed by 108.5 h, mm | On the ground at the end, mm |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| lateral | 214.04 | 152.94 | 6502807 | 54.59 | 110.50 | 54.59 | 110.50 | 0.516 | -0.314 | 106.0 | 1.0 | 9.9 |
| lateral_streams | 213.99 | 152.95 | 7782876 | 82.02 | 104.50 | 82.02 | 104.50 | 0.533 | -0.178 | 62.8 | 7.5 | 5.1 |
| lateral_ksat | 221.73 | 156.66 | 6781940 | 32.24 | 108.75 | 42.58 | 166.00 | 0.773 | -0.284 | 79.0 | 3.8 | 5.2 |
| record, less 1.14 m3/s | | | 9462744 | 37.09 | 108.50 | 37.09 | 108.50 | | | | 9.8 | |

- **What changed for the better.** The main rise peaks at 32.2 m3/s at
  108.75 h, 13 % below the observed event peak and 15 minutes after it
  (`lateral_streams`: 2.2 times and 4 hours early). The flow rises by at
  most 6.6 m3/s in one hour (`lateral_streams`: 36; the record: 4.8).
  The second rise is 26.8 m3/s at 120.2 h (the record: 30.0 at 120.0 h).
  The efficiency is 0.773 (0.533).
- **What changed for the worse.** The volume is 25.5 mm, 0.72 of the
  record's 35.6 mm (`lateral_streams`: 29.3 mm, 0.82). Flow passes 1
  m3/s at 79 h, not 63 h, and 3.8 mm has passed by the time of the
  observed peak (`lateral_streams`: 7.5; the record: 9.8). Before the
  main rise the run has about 4 m3/s where the record has about 10.
- **What did not change.** The last rise is still too high and too
  early, 42.6 m3/s at 166.0 h (the record: 34.0 at 171.8 h), and is now
  the highest flow of the run, which is why the score table of
  `compare_bear_creek.py` gives 42.58 at 166.00 h as the peak. The
  recessions are still faster than the record's: at 140 h the run has
  11.3 m3/s and the record 21.6.
- **How to read it.** With these conductivities almost no rain runs off
  soil that is not full; the surface flow comes from the 1.9 % of the
  basin with no soil, from full soil layers and from the return of soil
  water (65.1 mm; 61.0 before). The hydrograph then follows the soil
  layer: its capacity, the percolation rate, the return time and the
  transmissivity, which are those of `lateral` and were fitted on one
  storm there. The run is no longer sensitive to the conductivity
  itself. That is what the measurements and the Sugarloaf simulation
  describe for this storm. The better peak is one run on one storm and
  one gauge; it is not a calibration and was not checked on another
  storm.
- **Beside Woolridge (2019).** That study reports an efficiency of 0.83
  for this storm, a peak 2.8 m3/s under the record and a mean flow 24 %
  over it; this run has 0.773, a main peak 4.9 m3/s under and a volume
  28 % under. Its largest infiltration rates, 40 to 72 mm/h on Bear
  Creek, are close to the 77 mm/h mean here. The two are not like for
  like: Woolridge used HEC-HMS with sub-basins and a unit hydrograph,
  calibrated the soil storage and the groundwater values on this storm,
  and used SPAS rain and the Colorado DWR record; here the soil-layer
  values were fitted in `lateral`, the conductivity was not fitted, the
  rain is AORC and the record is the USGS one. The errors differ too:
  Woolridge reports too much flow early and after the main peak, this
  run too little before the main rise. One storm does not rank the two
  models.

**Other storms, values unchanged.** The values of `lateral_ksat` with
`valley_width` 10 m, on cells of 60 m, on the eight storms of the rule.
Nothing was changed after a run. Volumes are depths over the basin above
the flow at the start; the ratio is given where the record's is above
1 mm. Peaks are above the starting flow.

| Window from | Rain, mm | Record, mm | FLUME, mm | Ratio | Record peak, m3/s | FLUME peak, m3/s | Record, h | FLUME, h | NSE |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 12 June 2015 | 29.3 | 3.05 | 0.00 | 0.00 | 5.24 | 0.00 | 104.00 | none | -1.26 |
| 1 August 1999 | 50.4 | 3.11 | 1.17 | 0.38 | 4.50 | 2.06 | 108.25 | 147.50 | 0.15 |
| 26 June 1987 | 39.2 | 0.83 | 0.78 | not given | 4.50 | 1.06 | 97.00 | 127.00 | 0.12 |
| 7 August 1997 | 20.7 | -1.14 | 0.00 | not given | 3.71 | 0.00 | 118.25 | none | -1.12 |
| 22 July 1998 | 54.8 | 3.30 | 0.33 | 0.10 | 5.07 | 0.76 | 103.25 | 135.25 | -1.65 |
| 5 July 1990 | 51.5 | 2.35 | 1.04 | 0.44 | 4.79 | 1.78 | 104.00 | 126.00 | -0.39 |
| 12 August 1990 | 47.5 | 1.40 | 0.02 | 0.02 | 4.36 | 0.07 | 96.00 | 149.00 | -0.64 |
| 5 July 2006 | 69.3 | 3.74 | 3.74 | 1.00 | 4.67 | 5.45 | 125.50 | 111.50 | 0.83 |

The first three storms on cells of 30 m, beside those of 60 m:

| Window from | FLUME, mm, 60 m | 30 m | Peak, m3/s, 60 m | 30 m | Record peak, m3/s | Peak at, h, 60 m | 30 m | NSE, 60 m | 30 m |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 12 June 2015 | 0.00 | 0.00 | 0.00 | 0.01 | 5.24 | none | 1.00 | -1.26 | -1.26 |
| 1 August 1999 | 1.17 | 1.44 | 2.06 | 2.22 | 4.50 | 147.50 | 142.75 | 0.15 | 0.29 |
| 26 June 1987 | 0.78 | 0.96 | 1.06 | 1.39 | 4.50 | 127.00 | 119.00 | 0.12 | 0.08 |

The finer cells give 1.23 times the water of the coarser ones in the two
storms with flow, and peaks 5 to 8 hours earlier. That does not change the
result: the peaks stay at 0.49 and 0.31 of the record's and come 22 and
more hours after it. The other five storms were not run at 30 m.

With the same settings September 2013 has 187.3 mm of rain, a ratio of
0.98 and an efficiency of 0.83. The values carry over to one storm of the
eight, July 2006, which had the most rain of them. The run is too low in
the others: the peak in all seven, the volume in every one with a ratio.
June 1987 has close to the record's volume, 30 hours late and with 0.24
of its peak. The run of July 2006 is highest at the first of two near
equal peaks of the record, so its 14 hours early is less than it looks.

- The soil layer starts empty in every run. Its room is 101.4 mm in the
  mean (117.8 before `valley_width` narrows it in the 13.9 % of cells
  that are valleys), more than the rain of any of these storms. The
  valley cells have 23.6 mm in the mean and fill sooner. That the empty
  start is why the runs are low is likely, not shown; the check below
  bears on it.
- The records of June 1987, July 1990 and August 1990 are hourly, the
  others every 15 minutes. The land cover is that of 2013 in every storm.
- In the five low storms with flow in the run, its peak is 22 to 53 hours
  after the record's. The likely reason is the time to fill the soil
  layer and to pass through it: a half-full start cuts 32 hours to 9 in
  July 1998.
- In June 2015 a daily cycle of 1 to 3 m3/s, as of snowmelt, lies under a
  high flow (9.6 m3/s at the start), though the basin mean of the snow was
  0.4 mm, below the 1 mm of the rule. FLUME has no snow, so the volume is
  not a fair test. The highest peak follows 9 mm of rain in 6 hours, and
  the run has no flow for it.
- In August 1997 the creek was falling from earlier rain, so the record's
  volume above its starting flow is negative.

**The starting water of the soil layer.** A check outside the scored set,
asked for after the first five results: the layer half full at the start
(50.7 mm in the mean, 58.9 before the valley width;
`prepare_bear_creek.py --initial-saturation 0.5`), all else
unchanged.

| Window from | Ratio, empty | Ratio, half full | Peak, empty, m3/s | Peak, half full, m3/s | Record peak, m3/s | NSE, empty | NSE, half full |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 12 June 2015 | 0.00 | 1.39 | 0.00 | 3.55 | 5.24 | -1.26 | -0.76 |
| 22 July 1998 | 0.10 | 2.39 | 0.76 | 6.81 | 5.07 | -1.65 | -5.39 |
| 9 September 2013 | 0.98 | 1.55 | 49.0 | 76.8 | 37.1 | 0.83 | -0.07 |

Against the event flow, half full gives too much volume in all three. A
half-full layer also drains slowly, and so stands in for part of the flow
the creek already carried, which the event flow leaves out. Against the
whole flow of the record the ratios are 0.16 (June 2015), 1.16 (July
1998) and 1.44 (September 2013): June 2015 is below the whole flow, and
the other two are above it on both measures. The values were fitted to
September 2013 with an empty start. July 1998 needs a
wetter start than September 2013, and the flow at the start (1.4 and 1.1
m3/s) hardly tells the two apart. In July 1998 the half-full run stays
at 4 to 5 m3/s for about two days while the record's flow above its start
falls below 1: a wetter start raises the volume and does not give the
short rises of the record.

**Ninety days before the storm.** One storm, 1 August 1999, was also run
with the 90 days before it (3 May to 8 August 1999, cells of 60 m, stores
empty on 3 May), so that the model makes its own starting water. The
evaporation is one rate, 0.184 mm/h, from surface water and the soil layer
(`depletion_fraction = 1`), and none in the 7.5 days of the storm window. The
run was made twice: with the water of the lower store returned to its own
cell, and handed to the stream cells of its slope
(`flume.soil_water.stream_file`; stream cells drain at least 5 km2).
The rules were fixed before the runs, and no value was changed after them.

| | Gauge | Returned to its own cell | Handed to the streams |
| --- | --- | --- | --- |
| Mean flow, 90 days, m3/s | 4.28 | 0.00 | 1.37 |
| Water past the gauge, 90 days, mm | 125.1 | 0.01 | 40.0 |
| Daily NSE, 90 days | | -3.58 | -1.74 |
| Flow at the start of the window, m3/s | 3.28 | 0.32 | 9.28 |
| Volume ratio, storm window, whole flow | | 1.06 | 3.01 |
| Peak ratio, storm window, whole flow | | 1.59 | 2.45 |
| Hour of the peak | 108.2 | 112.5 | 130.5 |
| NSE, storm window, whole flow | | -0.84 | -34.55 |
| NSE, storm window, event flow | | -5.92 | -63.14 |

With the streams the creek has water from the end of May on and rises after the rain
of late May and June. It passes 0.32 of the gauge's water in the 90 days, and
almost none before 27 May, when the gauge has already risen from about 3 to
12 m3/s. Without them almost no
water reaches the gauge: of 236.6 mm of rain, 71.2 mm evaporates from surface
water and 104.6 mm from the soil layer. With them the surface loses 13.8 mm
and the soil layer 122.1 mm.

The storm fits worse. The last five days of July have 67 mm of rain; the run
goes from 1.5 to 7.5 m3/s, the gauge from 1.8 to 3.5. The run then has three
times the gauge's water in the window. The volume ratio of 1.06 without the
streams is not a better model of the creek: that run has the storm's water
and almost none of the flow before it.

- One storm and one grid, with the soil values fitted to September 2013. The
  return time of 240 h was not fitted to a dry spell: from 19 June to 7 July
  the run falls from 3.2 to 0.4 m3/s, the gauge from 5.6 to 3.1.
- FLUME has no snow, and the stores were empty on 3 May. Either may be behind
  the missing water of May; neither was tested.
- The slopes were numbered on the bed with the streams cut in, those of
  `prepare_bear_creek.py --stream-slopes` on the bed before the cuts: the
  stream cells are the same, and 368 of the 73741 cells with a slope drain to
  another one.
- The run with the streams took 3463030 steps, about 4.3 hours on 4 processes.

The daily flow is the record of USGS gauge 06710385. The evaporation rate is
the basin mean of gridMET's daily grass reference evapotranspiration
(Abatzoglou, 2013) over the 90 days. We thank the U.S. Geological Survey
and John Abatzoglou for these data. Neither is in the repository.

**Values from dry weather.** In the runs above the lower store empties in
240 h, a value fitted to one storm, and loses nothing. Here its return time
and its deep fraction come from the flow of the gauge in dry weather
(`fit_dry_weather.py`), with the years of the nine storms left out. No storm
enters the fit. The rules were written down before the fit, and no value was
changed after a run; the stream cells were
sealed after the first storm (below).

| Value | Before | From dry weather | Spread |
| --- | --- | --- | --- |
| `return_time`, h | 240 | 1604 | 1100 to 1994 (5 to 95 %, years resampled) |
| `deep_fraction` | 0 | 0.9116 | 0.72 to 1.07 with those return times |

The return time is that of 36 dry spells (451 days in 21 years, July to
October). It is 1070 h for the spells that start high and 1994 h for those
that start low, 836 h in July and August and 1989 h in September and October:
one linear store is a rough fit. With a deep fraction of 0 the stores
would give 1.72 times the water of the gauge.

The deep fraction is not well determined: "about 0.9, and not to be told apart
from the return time" is all the record gives. Of the 811 mm that passed the gauge in
the 22 seasons, 667 mm is the water of the flow on 1 July and 87 mm runoff from cells
with no soil, so the fit rests on the 57 mm left, against 637 mm that leaves
the lower store. Other choices, each changed alone, give:

| Choice | Deep fraction |
| --- | --- |
| as fitted | 0.91 |
| start on 15 June, on 15 July, not 1 July | 0.98, 0.84 |
| percolation 0.5, 10 mm/h, not 2 | 0.84, 0.94 |
| evaporation times 0.5, 1.5 | 0.99, 0.76 |
| rain times 0.9, 1.1 | 0.87, 0.94 |
| capacity of the soil layer times 0.5, 2 | 0.98, 0.80 |
| depletion fraction 0.75, not 1 (evaporation at the full rate until the layer is empty) | 0.97 |
| years drawn again, return time fitted again (100 draws, 5 to 95 %) | 0.70 to 1.13 |

A value of 1 or more has no meaning, and the script stops on it. On made-up
records with the real rain and evaporation the fit reads high: 1635 h and 1.01 for a
true 1600 h and 0.9, and 1637 h and 0.35 for 1600 h and 0.3, since a
little water still enters the lower store in the spells. Year by year the water is 0.56 to 1.99
of the gauge's and the daily efficiency -3.20 to 0.75, below 0 in 11 of the
22 years. Six more years (1996, 2000, 2009, 2019 to 2021) are not in the balance: the
flow of 1 July or more than 5 % of the days was not measured. The rules
did not foresee that. The deep fraction takes up
all that the balance lacks (roots below the soil layer, evaporation along the
valley, errors of the rain and of the evaporation). It is not a measured loss
to deep ground.

The lower store hands its water to the stream cells
(`flume.soil_water.stream_file`), and these have no soil layer
(`--seal-streams`): they take no water in. This was added when the
first storm of a set without it was read, and the rule written before any run with it. There the creek soaked in again: in the
first two days of August 1999 about 3 of the 3.9 mm handed to the streams went
back into the ground, where 91 % of it is lost. That set was
stopped after its second storm, with these scores on the whole flow:

| Storm | Volume ratio, open | Sealed | NSE, open | Sealed |
| --- | --- | --- | --- | --- |
| 1 August 1999 | 0.47 | 0.87 | -1.96 | -0.26 |
| 9 September 2013 | 0.75 | 0.88 | 0.77 | 0.83 |

The fit is made on the basin with its soil layer whole. With the stream cells
sealed 4.4 % of the basin has no soil, not 1.9 %; their rain is then runoff, and
the same balance has no deep fraction below 1. The run and the fit differ in this.

*Nine storms.* Cells of 60 m, the other soil values as before. The soil layer
starts with the water of 90 days of rain and evaporation, and the lower store
with what gives the gauge's daily mean flow of the last whole day before the
window, `Q k / (1 - d)` over the basin. So the level of the flow at the start
is taken from the gauge. The store this needs is 94 mm (July 2006) to 2556 mm
(June 2015): a way to set the flow, not water that is there. "Before" is the same storm with 240 h, 0,
no streams, and both stores from the 90 days. All scores are
on the whole flow, the starting flow included.

| Window from | Volume ratio, before | Now | Peak ratio, before | Now | Peak at, h, record | Now | NSE, before | Now |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 9 September 2013 | 0.94 | 0.88 | 1.33 | 1.20 | 108.5 | 107.2 | 0.81 | 0.83 |
| 12 June 2015 | 0.00 | 0.81 | 0.00 | 0.85 | 104.0 | 105.8 | -94.36 | -9.57 |
| 1 August 1999 | 0.43 | 0.87 | 0.78 | 1.12 | 108.2 | 113.2 | -2.53 | -0.26 |
| 26 June 1987 | 0.12 | 1.05 | 0.16 | 1.24 | 97.0 | 97.0 | -7.79 | -1.95 |
| 7 August 1997 | 0.01 | 0.75 | 0.06 | 0.50 | 118.2 | 102.8 | -47.94 | -8.71 |
| 22 July 1998 | 0.07 | 0.78 | 0.14 | 0.65 | 103.2 | 112.8 | -7.43 | -0.55 |
| 5 July 1990 | 0.26 | 0.98 | 0.37 | 0.79 | 104.0 | 102.0 | -2.31 | -0.33 |
| 12 August 1990 | 0.03 | 0.84 | 0.18 | 0.49 | 96.0 | 147.0 | -5.44 | -0.20 |
| 5 July 2006 | 0.86 | 1.30 | 1.22 | 1.54 | 125.5 | 109.0 | 0.69 | 0.12 |

- The volume is between 0.75 and 1.30 of the gauge's in all nine storms; before,
  in two. The efficiency rises in eight and falls in July 2006, from 0.69 to
  0.12. It is above 0 in two storms only: the level of the flow is about right, its
  shape within the storm is not.
- On the flow above that at the start, the score of the tables above, seven of the
  nine get worse (August 1999 from 0.02 to -3.08, July 2006 from 0.68 to
  -0.38, June 2015 from -1.26 to -51.46); September 2013 goes from 0.81 to
  0.85 and July 1998 from -1.55 to -0.90. The run's creek
  starts dry and fills over the first days, so that score counts the base flow
  of the run as storm water while it takes the gauge's off.
- September 2013 is the storm the other soil values were fitted to.
- The storms do not test the deep fraction. The starting store is divided by
  1 - d and its outflow multiplied by it, so d acts only on the water that enters
  during the storm. The better volumes come for a large part from the gauge's flow
  at the start. The values, the start and the sealed streams were changed together and
  not told apart.

*Beside two simple references.* The National Water Model (NOAA,
retrospective v3.0, reach 188199, hourly) covers the same storms. It
is run for the whole country, is not fitted to this gauge here and does not use its flow in the
retrospective, while the runs here start from the gauge. For a closer
comparison its flow is also moved by a constant so that it equals the gauge at
the start (values below 0 set to 0). "Constant" is the gauge's first value held
for the whole window. Efficiencies on the whole flow:

| Window from | FLUME | NWM | NWM, moved | Constant | Volume ratio, FLUME | NWM | NWM, moved | Constant |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 9 September 2013 | 0.83 | -1.07 | -1.01 | -1.48 | 0.88 | 0.18 | 0.20 | 0.07 |
| 12 June 2015 | -9.57 | -49.08 | -1.54 | -1.26 | 0.81 | 0.28 | 0.87 | 0.88 |
| 1 August 1999 | -0.26 | -2.31 | -0.61 | -0.66 | 0.87 | 0.47 | 0.72 | 0.72 |
| 26 June 1987 | -1.95 | -1.65 | -0.31 | -0.11 | 1.05 | 0.60 | 0.84 | 0.89 |
| 7 August 1997 | -8.71 | -15.25 | -1.04 | -1.12 | 0.75 | 0.44 | 1.15 | 1.15 |
| 22 July 1998 | -0.55 | -1.07 | -2.00 | -1.97 | 0.78 | 0.64 | 0.51 | 0.52 |
| 5 July 1990 | -0.33 | -0.95 | -0.89 | -0.90 | 0.98 | 0.51 | 0.52 | 0.52 |
| 12 August 1990 | -0.20 | -1.47 | -0.69 | -0.68 | 0.84 | 0.50 | 0.66 | 0.66 |
| 5 July 2006 | 0.12 | -0.84 | -1.08 | -0.99 | 1.30 | 0.35 | 0.26 | 0.29 |

The runs start from the gauge and use values fitted to this basin. How much of
the difference to the national model each explains was not tested: moving
the start raises that model's score in seven storms and lowers it in July 1998 and July 2006.
As it is, it scores above FLUME in June 1987. Against the moved flow and against the
constant one the runs score higher in the same six storms and lower in the
same three (June 1987, August 1997, June 2015), where the constant flow has 0.88 to
1.15 of the gauge's water. A national model and a
run of one basin with its gauge at hand answer different questions; the table
does not rank them.

*Ninety days before the storm, again.* The run from 3 May 1999 with empty
stores and nothing taken from the gauge, now with these values and sealed streams:

| | Gauge | 240 h, 0, streams | 1604 h, 0.9116, sealed streams |
| --- | --- | --- | --- |
| Mean flow, 90 days, m3/s | 4.28 | 1.37 | 0.11 |
| Water past the gauge, 90 days, mm | 125.1 | 40.0 | 3.2 |
| Daily NSE, 90 days | | -1.74 | -3.31 |
| Flow at the start of the window, m3/s | 3.28 | 9.28 | 3.09 |
| Volume ratio, storm window, whole flow | | 3.01 | 0.73 |
| Peak ratio, storm window, whole flow | | 2.45 | 0.94 |
| Hour of the peak | 108.2 | 130.5 | 114.2 |
| NSE, storm window, whole flow | | -34.55 | -0.18 |
| NSE, storm window, event flow | | -63.14 | -1.22 |

- The creek is nearly dry for the 90 days: 0.03 of the gauge's water. That was
  expected before the run, since the stores start empty and the lower one
  loses 91 % of what enters it. The National Water Model has 0.98 of the
  gauge's water and a daily efficiency of 0.60 over the same days.
- The storm itself fits better than before, without the gauge's flow: 0.73 of
  the volume and 0.94 of the peak, 6 hours late. The flow at the start of the
  window is close to the gauge's because 67 mm of rain fell in the five days
  before it. One storm does not show that a dry creek does not matter.
- So a run with these values needs the gauge's flow at its start. A long
  run without it needs more: a longer start, a lower store in two parts, water that
  evaporates from it, and snow. None is in this case.

*A warm-up of two years.* The run above starts on 3 May 1999 with empty stores, while the lower one
takes 1604 h (67 days) to empty by a factor e. Here both start with the
water of a long warm-up, and nothing else is changed.
`prepare_soil_start.py` steps them over the AORC rain and gridMET's
daily evaporation of the years before; no flow of the gauge enters. The
rules were written before the warm-up: whole years, and the fewest for which
the runs from empty and from full stores end within 1 mm in every cell. One
year leaves up to 3.37 mm, two years 0.014 mm, so the warm-up is two years
(3 May 1997 to 3 May 1999).

|  | Gauge | Empty stores | After two years |
| --- | --- | --- | --- |
| Lower store on 3 May, basin mean, mm |  | 0 | 152.8 |
| Soil layer on 3 May, basin mean, mm |  | 0 | 23.9 |
| Mean flow, 90 days, m3/s | 4.28 | 0.11 | 0.21 |
| Water past the gauge, 90 days, mm | 125.1 | 3.2 | 6.1 |
| Daily NSE, 90 days |  | -3.31 | -3.09 |
| Flow at the start of the window, m3/s | 3.28 | 3.09 | 3.28 |
| Volume ratio, storm window, whole flow |  | 0.73 | 0.77 |
| Peak ratio, storm window, whole flow |  | 0.94 | 0.97 |
| Hour of the peak | 108.2 | 114.2 | 114.2 |
| NSE, storm window, whole flow |  | -0.18 | -0.05 |
| NSE, storm window, event flow |  | -1.22 | -1.57 |

- **The creek stays nearly dry.** It passes 6.1 mm in the 90 days, 0.05 of the
  gauge's water, where the run from empty stores passes 3.2 mm. The storm of 1
  August changes little: 0.77 of the volume in place of 0.73. With these
  values a long warm-up alone does not replace the gauge's flow at the start.
- **Where the water of the start goes.** Against the run from empty stores,
  over the whole 97.5 days: 116.9 mm are lost deep, 39.9 are still in the
  lower store, 8.6 evaporate from the soil, and 15.2 return to the surface. Of
  those 15.2 only 3.4 pass the gauge. 6.6 soak in again, 5.9 of them on cells
  beside the stream cells, which keep their soil layer: the water does not
  stay on the stream cells on its way down the 60 m bed. 5.1 evaporate, 4.0 of
  them from the stream cells. These are 60 m wide, so at the full rate they
  evaporate 0.46 m3/s, much more than the creek would. The other 2.6 mm of the
  start are not in the run: a valley cell holds its layer in a strip of 10 m
  (`valley_width`).
- **The guess before the run was wrong.** It was about 10 mm more at the
  gauge, all that the lower store returns in 90 days if nothing falls. The
  store returned that much; the losses on the way were not counted.
- Two years of warm-up give the lower store 153 mm, which returns 0.62 m3/s to
  the stream cells on 3 May and, with nothing added, 10 mm in 90 days. The
  deep fraction sends the other 91 % of the store out of the basin: a store
  that gave the gauge's water by itself would need about 1900 mm, before any
  loss on the way.
- **One wet month sets the start.** Of the 1479 mm of the two years, 228 fell
  in April 1999. Without that month the stores start with 5.3 and 18.8 mm in
  place of 23.9 and 152.8: it gives 86 % of their water. Without all the
  precipitation from November to April (711 mm) and that of 1 and 2 May (13
  mm) they start with 0.0 and 1.9 mm. These two were looked at after the
  warm-up was made, and no FLUME run was made from them.
- **Snow.** FLUME and the tool take all precipitation as rain on the day it
  falls. What fell as snow in April may have reached
  the soil later (a store of snow is tried below). That alone cannot close the gap: if all the 393 mm
  from 1 November 1998 to 2 May 1999 stood in the lower store on 3 May, the
  creek would get at most 26 mm in the 90 days, 0.21 of the gauge's. That is before
  any loss on the way.
- The 1 mm of the rule holds for a lower store of 0 to 412 mm on the first
  day, the range the tool steps. From the 2556 mm that one storm above starts
  with, 12.5 mm would be left after one year and 0.05 mm after two.
- In the two years 671 mm evaporate, 513 mm leave by the deep fraction, and 50
  mm reach the creek from the lower store, all basin means. 69 mm run off,
  nearly all of it from the 4.4 % of cells with no soil layer, the sealed
  streams among them.
- One storm, one grid and one gauge. The warm-up moves no water between cells.
  The run took 4 hours 52 minutes on 4 processes, the warm-up about 2.5 minutes on one.

*A deep fraction for runs without a gauge start.* The deep fraction of 0.9116 comes from seasons whose lower
store is set to the gauge's flow on 1 July (`fit_dry_weather.py`). A run without a gauge start has no such
moment. With `--free-run` the script also steps the two stores through 1987 to 2022 without a stop, and takes
the deep fraction with which the water of 1 April to 31 October is the gauge's. That gives 0.47: 0.52 from the
even years and 0.42 from the odd ones. The years of the nine storms give no value to it, 1999 among them, nor
does 2000, with less than half of the season measured. The return time stays 1604 h; the value hardly depends
on it (0.46 to 0.47 for 1100 to 1994 h), so the free run says nothing about it. Years drawn again give 0.41 to
0.53 (5 to 95 %), and April to June alone 0.42, July to October 0.52.

Each half scored with the value of the other, beside a constant flow (the mean of the half that gave the
value):

|  | Even years | Odd years |
| --- | --- | --- |
| Deep fraction from the other half | 0.42 | 0.52 |
| Yearly volume, mean of abs(ln(model / gauge)) | 0.325 | 0.239 |
| the same, constant flow | 0.523 | 0.350 |
| Daily NSE | 0.35 | 0.36 |
| the same, constant flow | -0.35 | -0.12 |

The 90-day run after the two years of warm-up was made once more with a deep fraction of 0.47 and nothing else
changed. The starting stores are the same, since the deep fraction acts on the water that leaves the lower
store. The rule for it was written before the run: it helps if the 90-day volume and daily NSE come nearer the
gauge and the storm volume stays within 0.67 to 1.5 times the gauge's. It does.

|  | Gauge | Deep fraction 0.9116 | Deep fraction 0.47 |
| --- | --- | --- | --- |
| Mean flow, 90 days, m3/s | 4.28 | 0.21 | 2.20 |
| Water past the gauge, 90 days, mm | 125.1 | 6.1 | 64.4 |
| Daily NSE, 90 days |  | -3.09 | -0.55 |
| Flow at the start of the window, m3/s | 3.28 | 3.28 | 5.38 |
| Volume ratio, storm window, whole flow |  | 0.77 | 1.27 |
| Peak ratio, storm window, whole flow |  | 0.97 | 1.33 |
| Hour of the peak | 108.2 | 114.2 | 112.5 |
| NSE, storm window, whole flow |  | -0.05 | -0.29 |

- **The creek keeps flowing.** It passes 64.4 mm in the 90 days, 0.51 of the gauge's water, against 0.05. The
  daily NSE is still below 0: the mean of the gauge over the 90 days would score higher.
- **The storm fits worse.** The volume goes from 0.77 to 1.27 times the gauge's and the peak from 0.97 to
  1.33, and the NSE falls. The excess is in the flow the storm starts from, 5.4 against 3.3 m3/s. With each
  flow less its own start the rise has about 0.3 of the gauge's volume (0.17 before): too little, not too
  much. The rows of the event flow in the tables above are left out here: they set the whole flow of the run
  against the gauge's flow less its start.
- **The largest gap is in late May.** From 23 May to 1 June the gauge has 9.1 m3/s and the run 3.2: 19 of the
  61 mm that are missing. Snow melting then is a likely part of it and is not in the run
  (snow and a loss of a fixed amount, below).
- Over all 97.5 days 80 mm more return to the surface than with 0.9116: 64 mm more pass the gauge, 14 more
  soak in again and 1.6 more evaporate from the surface. Before the run 30 to 50 mm were expected at the gauge
  in 90 days; that was too low.
- The two stores of the fit (gridMET rain, from 1987 on) give 64 mm in those 90 days as well, 4 of them
  runoff. They lose no water on the way and keep the soil of the stream cells, so the match is partly chance.
- **The fit and the run are not quite the same basin.** The fit has a soil layer on the stream cells. With
  them sealed, as in the run, it gives 0.53, and the daily NSE of the halves is 0.07 and 0.21 in place of 0.35
  and 0.36. No run was made with 0.53.
- **Which value to take.** 0.9116 goes with a lower store set to the gauge's flow before a storm, 0.47 with
  stores that start from a long warm-up, for the water of a season. For the storm after it this one run fits
  worse than with 0.9116. The nine storms were not run again with 0.47.
- **Why the two differ.** It is not the season: on the same days of July to October, in the same 22 years, the
  free run needs 0.51. There the gauge's flow of 1 July, falling with 1604 h, gives 668 of the 811 mm at the
  gauge, so little is left for the seasons' own recharge; the free store gives 415 mm on those days from the
  water it held before. Water of the spring still in the creek, or a return time too long for July (836 h in
  July and August), may be behind it. Which one was not shown.
- **Dry and wet years.** The free run gives 2.3 to 2.5 times the gauge's water in the driest years (2002,
  2018, 2020) and 0.5 to 0.8 times it in the wettest (1995, 1998, 1999, 2007, 2015). One fraction for all
  years does not fit either end. The seven storm years, which give no value, have 0.69 of their water with it;
  fitted alone they would need 0.20.
- With a deep fraction of 0.47 the bound on snow above (26 mm at 0.9116, if all the precipitation of November
  to 2 May stood in the lower store) becomes about 155 mm. 60 of these are in the run already, from the store
  it starts with. The other 95 are more than the 61 missing, so this bound no longer rules snow out. Melt that
  runs off without soaking in is not in it.
- One basin, one grid and one 90-day run; the value is a fit to this gauge. The fit has no snow either, so it
  takes up that error. The run took 5 hours 56 minutes on 4 processes.

Three changes of the model were tried on the same record before this, each against a rule written first, two
to take the place of the fixed loss and one to change the store it acts on. None passed, and none is in the
tools or the solver. The scores are for the free run on the years left out of the value, the odd and then the
even ones; they keep the year 2000, so the present model has 0.36 and 0.34 here:

|  | Result |
| --- | --- |
| Water held for roots below the soil layer (FAO-56, Eq. 84; the size from SSURGO) | fails: daily NSE -1.83 and 0.19; over all years 93 % of the rain evaporates, 6 % passes the roots, and the deep fraction that closes the volume is below 0 (-2.1) |
| A lower store that drains faster when full (Kirchner 2009) | fails: daily NSE 0.26 and -0.10; its exponent is not determined (2.1, with 5 to 95 % at 0.5 to 2.35) |
| Evaporation left over from the soil layer drawn from that store | fails: daily NSE -3.4 and -2.5 |

For the second, the method for the exponent was changed after a first look at the record (the averaging of
Kirchner's section 5 gives no usable line there) and before any score was seen. With that store the two deep
fractions come closer, 0.56 and 0.45, but not in the fit of the even years.

Kirchner, J. W. (2009), Catchments as simple dynamical systems, Water Resources Research 45, W02429, doi
10.1029/2008WR006912. Allen, R. G., et al. (1998), Crop evapotranspiration, FAO Irrigation and Drainage Paper
56. We thank the NRCS for the available water storage of SSURGO, the U.S. Geological Survey for the record and
the Climatology Lab for gridMET.

*Snow and a loss of a fixed amount: tried, not in FLUME.* Two causes of the missing water were named above and not looked at: snow, and one loss fraction for dry and
wet years alike. Both were tried on the long records of this creek and of North Clear Creek, outside FLUME,
with `compare_snow_and_loss.py`. **Neither is in FLUME or its tools:** no form met the rules written for it on
both creeks. The rules were written before the results they judge; rows that were not part of a rule are
named.

**Snow alone.** Precipitation of a day at or below 1.5 °C is snow, and the snow melts by a fixed amount for
each degree above 0 °C (NEH 630, Eq. 11-5; typical values are 1.6 to 6.0 mm/°C/day, and 2.74 where nothing
else is known). Driven by gridMET, the store was held against the daily snow water of three SNOTEL stations,
water years 1999 to 2022. To pass at Echo Lake, inside the basin, each half of the years, with the factor of
the other half, needed an NSE of 0.7, a mean peak within 25 % and a median error of the day the snow is gone
of 10 days at most. With 2.74 it fails and with 1.6, fitted there between 1.6 and 6.0, it passes. The other
two stations gave no value to it:

| SNOTEL station | Melt factor, mm/°C/day | NSE, even and odd years | Mean peak over the measured | Error of the day the snow is gone, median size, days |
| --- | --- | --- | --- | --- |
| Echo Lake, 3249 m | 2.74 | 0.48, 0.44 | 0.95, 0.82 | 12, 12 |
| Echo Lake | **1.6** | **0.75, 0.77** | 1.06, 0.93 | 3, 7 |
| Jackwhacker Gulch, 3362 m | 1.6 | 0.89, 0.91 | 1.09, 0.98 | 8, 10 |
| Michigan Creek, 3261 m | 1.6 | 0.88, 0.83 | 0.89, 0.81 | 4, 3 |

Jackwhacker Gulch by itself gives 1.8 and 2.1. Its water years 2008 and 2009 are left out: 59 and 228 days
have no temperature there, and others are as low as -58 °C. That was decided after a first run on the
stations' own weather and before any with gridMET. With them the snow is gone 11 days off in its odd years,
over the 10 days, and the NSE is 0.86 and 0.90.

**Three laws for the loss.** `share` is FLUME's: a part `d` of what leaves the lower store. `amount` takes the
first `L` mm of each day from the outflow of each cell. `leak` takes `L` from the store itself while it holds
water, `dG/dt = R - G/k - L`, with `G` the water held, `R` the recharge and `k` = 1604 h. Each has one number,
found as the deep fraction of the free run is: the water of 1 April to 31 October is the gauge's. The stores
are those of the free run, but each cell takes the weather of its nearest gridMET point instead of the mean of
the points, which makes the share 0.48 instead of 0.47. With snow the temperature goes by bands of 200 m of
height.

**Evaporation under snow matters as much as the snow.** With "snow" in the tables no soil water evaporates on
a day that ends with snow on the ground; with "snow, evaporation on" it evaporates as if there were none. The
truth is likely between the two. The first was the trial. The share was also to be run with the second and
reported; `amount` and `leak` with it were run after all other results were known, at the suggestion of a
review, and decide nothing.

Bear Creek, 27 years: 1988 to 2022 without the storm years and 2000, which has too few measured days. The
halves are scored with the value of the other half, the seven storm years with that of the 27 (the eighth,
1987, warms the stores up). The yearly error is the mean of abs(ln(model / gauge)), and its change is from
FLUME's law without snow, the first row:

| Snow | Law | Value from all years | Yearly error, even and odd years | Change over all years (5 to 95 %) | Yearly error, storm years | Daily NSE, even and odd years | Water over the gauge's, driest, middle and wettest third |
| --- | --- | --- | --- | --- | --- | --- | --- |
| no | share (FLUME) | 0.48 | 0.325, 0.243 |  | 0.385 | 0.34, 0.34 | 1.45, 1.09, 0.78 |
| no | amount | 0.34 mm a day | 0.203, 0.232 | -0.069 (-0.146 to -0.002) | 0.186 | 0.39, 0.47 | 1.21, 1.10, 0.86 |
| no | leak | 0.36 mm a day | 0.224, 0.241 | -0.053 (-0.118 to +0.007) | 0.202 | 0.38, 0.45 | 1.23, 1.10, 0.85 |
| snow | share | 0.74 | 0.371, 0.233 | +0.019 (-0.019 to +0.059) | 0.491 | 0.41, 0.35 | 1.54, 1.06, 0.76 |
| snow | amount | 1.38 mm a day | 0.259, 0.172 | -0.068 (-0.162 to +0.023) | 0.319 | 0.16, 0.43 | 1.35, 0.98, 0.88 |
| snow | leak | 2.09 mm a day | 0.277, 0.175 | -0.057 (-0.137 to +0.020) | 0.347 | 0.14, 0.51 | 1.41, 0.98, 0.86 |
| snow, evaporation on | share | 0.57 | 0.341, 0.213 | -0.006 (-0.037 to +0.025) | 0.431 | 0.41, 0.37 | 1.49, 1.05, 0.78 |
| snow, evaporation on | amount | 0.52 mm a day | 0.191, 0.142 | -0.118 (-0.203 to -0.039) | 0.225 | 0.43, 0.51 | 1.27, 1.01, 0.89 |
| snow, evaporation on | leak | 0.72 mm a day | 0.245, 0.145 | -0.089 (-0.162 to -0.017) | 0.258 | 0.42, 0.56 | 1.35, 1.00, 0.87 |

- **Snow with FLUME's law fails its rule.** The daily NSE had to rise in both halves, as it does, with the
  yearly error at most 5 % higher in either; in the even years it is 14 % higher. With evaporation on it is
  4.9 % higher there, just inside. Over the 27 years both changes are within the noise.
- **Where the water goes.** Without evaporation under snow more water reaches the lower store, and the share
  has to take it away again: 0.74 in place of 0.48. That is a deep loss of about 270 mm a year, 44 % of the
  precipitation, which is hard to believe. It more likely stands in for evaporation, or for snow lost to the
  air, that the columns do not have.
- **The spring of 1999.** In the 90 days from 1 May the gauge has 125 mm and the stores 63 without snow, 102
  with snow and the share left at 0.484, and 55 with the share fitted again. So snow can supply much of what
  is missing there, but with that share the other years get 1.86 times their water.
- **Without snow a fixed amount nearly passes.** Against the share with the same snow, the yearly error had to
  fall by 10 % in both halves, the daily NSE not to fall, the error of the storm years not to rise, and the
  range of the change to lie below 0. `amount` misses the first: 4 % in the odd years. `leak` misses that and
  the range.
- **With snow the answer turns on the evaporation.** Without it under snow, `amount` and `leak` fail on the
  daily NSE of the even years. With it both meet every line of this rule.

**The second creek.** `amount` without snow was then tried on North Clear Creek, fitted there. This rule was
written after the result on Bear Creek and leaves out the 10 %, the one line `amount` had missed there, so
Bear Creek would have passed it. All 31 years, 1995 to 2025, are in the fit, the years of large storms too:

| Snow | Law | Value from all years | Yearly error, even and odd years | Change over all years (5 to 95 %) | Daily NSE, even and odd years | Water over the gauge's, driest, middle and wettest third |
| --- | --- | --- | --- | --- | --- | --- |
| no | share (FLUME) | 0.48 | 0.313, 0.271 |  | 0.25, 0.32 | 1.48, 1.13, 0.75 |
| no | **amount**, the trial | 0.34 mm a day | **0.484, 0.327** | +0.112 (+0.018 to +0.211) | 0.28, 0.41 | 1.17, 1.16, 0.84 |
| no | leak | 0.37 mm a day | 0.366, 0.331 | +0.057 (-0.020 to +0.132) | 0.26, 0.41 | 1.21, 1.16, 0.83 |
| snow | share | 0.70 | 0.335, 0.251 | +0.000 (-0.048 to +0.052) | 0.41, 0.30 | 1.50, 1.13, 0.74 |
| snow | amount | 1.08 mm a day | 0.225, 0.244 | -0.057 (-0.122 to +0.004) | 0.57, 0.57 | 1.09, 1.12, 0.89 |
| snow | leak | 1.52 mm a day | 0.197, 0.250 | -0.067 (-0.129 to -0.008) | 0.61, 0.60 | 1.13, 1.14, 0.86 |
| snow, evaporation on | share | 0.51 | 0.295, 0.245 | -0.022 (-0.052 to +0.009) | 0.30, 0.30 | 1.44, 1.12, 0.77 |
| snow, evaporation on | amount | 0.41 mm a day | 0.301, 0.260 | -0.012 (-0.092 to +0.074) | 0.40, 0.40 | 1.08, 1.12, 0.89 |
| snow, evaporation on | leak | 0.54 mm a day | 0.229, 0.248 | -0.053 (-0.123 to +0.020) | 0.46, 0.45 | 1.13, 1.13, 0.88 |

- **The trial fails:** the yearly error is higher in both halves, though the daily flow is better. It is
  higher on average, not by a clear margin. It rests on a few very dry years: in 2002 the amount leaves 0.26
  of the gauge's water. Without 2002 the change is +0.080 (-0.001 to +0.164), and with the six storm years of
  Bear Creek's list since 1995 left out of the fit here too, +0.066 (-0.025 to +0.160). One amount for all
  years, 0.343, gives an error of 0.347 against 0.291.
- The other rows were not part of the rule. With snow and the share, and with snow and `amount`, they were to
  be reported only.

**What this leaves.** FLUME keeps the deep fraction, and with it the error of the free run: too much water in
dry years and too little in wet ones. A loss of a fixed amount together with snow is the best lead. Against
FLUME's law it lowers the yearly error in both halves on both creeks, whichever way the evaporation under snow
is taken. But on North Clear Creek the range of the change holds 0 in three of the four cases, and on Bear
Creek the daily flow of the even years is much worse without evaporation under snow. How much water leaves a
snow-covered basin to the air is the open question. It would have to be settled from other data than these two
records, which have now been used to choose.

- The amounts without snow are alike on the two creeks (0.34 mm a day). That is partly chance: the halves give
  0.29 and 0.39 on North Clear Creek. The return time from that creek's own dry weather, 1603 h, is as close
  to 1604 by chance, since its years drawn again give 1150 to 2117 h. The flow records are not the same one
  (correlation 0.73).
- Limits: two basins next to each other, columns that pass no water to each other, one melt factor for forest,
  open ground, all slopes and all seasons, no rain-on-snow melt (the handbook's equation is not meant for it),
  no water held in the snow. Chase Gulch Reservoir, and any water the towns on North Clear Creek take, are not
  in the columns. The volume of April to June and a melt factor of 6.0 were looked at too and are not given
  here.

The tables come from these commands. Each takes about half a minute after the download: about 22 GB of yearly
files for Bear Creek with the stations and 13 GB for North Clear Creek, of which a few MB are kept. `s2006jul`
and `storm60` are cases of 60 m (`--coarsen 2`) of the two basins with `--soil-water` and without
`--seal-streams`:

```bash
S="python3 <repo>/Tests/BearCreek/compare_snow_and_loss.py"
B="--case s2006jul --data bear --download"
N="--case storm60 --data north --download --first-year 1994 --last-year 2025"
L="--leave-out 1987 1990 1997 1998 1999 2006 2013 2015 --window 1999-05-01 90"
$S $B --stations                         # the factor of each station
$S $B --stations --melt-factor 1.6       # the table; 2.74 for its first row
$S $B $L
$S $B $L --melt-factor 1.6 --also share 0.484
$S $B $L --melt-factor 1.6 --evaporation-under-snow
$S $N --also amount 0.343                # and with --leave-out 2002, or the six storm years
$S $N --melt-factor 1.6
$S $N --melt-factor 1.6 --evaporation-under-snow
```

The return time of 1603 h and its range, the correlation, the faults of the Jackwhacker Gulch record, its
scores with the two years, the 270 mm and the single year 2002 were worked out once, not by this script.

USDA Natural Resources Conservation Service (2004), National Engineering Handbook, Part 630, Chapter 11,
Snowmelt. Anderson, E. A. (2006), Snow Accumulation and Ablation Model - SNOW-17, NOAA National Weather
Service, for the temperature that parts snow from rain. We thank the NRCS for SNOTEL and the handbook, the
National Weather Service for SNOW-17, the U.S. Geological Survey for 3DEP and the two flow records, and the
Climatology Lab for gridMET.

*Limits.* One gauge and one grid. The rain and the evaporation of the fit are
daily gridMET values, those of the storms AORC. Sealed streams assume that the
creek gains water everywhere; on a reach that loses water to the ground they
would be wrong. The channels start dry in every run. The nine storm runs took 21 to
48 minutes on 4 processes, June 2015 44, and the 90 days 4 hours.

**Three storms of 2021 beside FLASH.** NOAA's FLASH (Flamig et al. 2020)
runs every ten minutes over the whole country on radar rain, on cells of
about 1 km, and points to where a flash flood is likely. A FLUME run takes
one basin and adds its terrain, its soil and its gauge. The two are set side by side
here to see what that local detail adds and where it fails. It is not a
contest: FLASH ran in real time with values set beforehand for the whole country. FLUME
ran years later on the rain that fell. Two of its values are fitted to this
gauge's dry-weather flow, two more were chosen with its flood of September 2013 in hand, and it
started from this gauge's flow. AORC is corrected with rain gauges; FLASH's rain is radar only.

The runs are those of the nine storms above (60 m, 1604 h, 0.9116, sealed
streams), with new dates. The rules were written before any of them was
run, and that of the radar set before any peak of the first was read; FLASH's and the gauge's peaks were known then. FLASH is read in the gauge's own
cell. Its archive rounds the flow to 0.1 m3/s and keeps no hydrograph, only the highest flow
expected in the next hours, so it has a peak and a time and no efficiency.
All flows are whole flows. Peaks in m3/s, and over the gauge's:

| | 23 May | 6 July | 24 July |
| --- | --- | --- | --- |
| Gauge | 5.86 | 5.78 | 4.96 |
| FLUME, AORC rain | 6.32 (1.08) | 9.76 (1.69) | 53.9 (10.9) |
| FLUME, radar rain | 4.70 (0.80) | 24.6 (4.25) | 78.5 (15.8) |
| FLASH, CREST | 5.9 (1.01) | 82.8 (14.3) | 183.4 (37.0) |
| FLASH, SAC | 0.3 (0.05) | 25.2 (4.36) | 96.0 (19.4) |
| FLASH, HP (no infiltration) | 130.6 (22.3) | 356.6 (61.7) | 796.4 (161) |

Hours from the gauge's peak, and the scores of the whole flow over 180 h. A minus says that the model's
peak passes before the gauge's, not how early a warning came:

| | 23 May | 6 July | 24 July |
| --- | --- | --- | --- |
| Peak, FLUME, AORC rain | +4.0 | +2.5 | -2.8 |
| Peak, FLUME, radar rain | 0.0 | -1.2 | -3.2 |
| Peak, FLASH, CREST | -7.1 | -7.9 | -6.5 |
| Basin rain, AORC, mm | 28.3 | 43.9 | 69.3 |
| Basin rain, radar, mm | 19.7 | 50.3 | 57.1 |
| Volume ratio, AORC rain | 0.87 | 1.07 | 2.38 |
| Volume ratio, radar rain | 0.77 | 1.37 | 2.32 |
| NSE, AORC rain | -0.80 | -3.55 | -75.8 |
| NSE, radar rain | -0.76 | -14.7 | -102 |

![The gauge, the FLUME runs and FLASH's CREST peak in three storms of 2021](../../Docs/sphinx_doc/figures/bear_creek_flash.png)

- FLUME's peak is closer to the gauge's than CREST's in the two July storms,
  with either rain, and CREST's is closer in May. With radar rain, the source FLASH
  uses, FLUME on 6 July is level with SAC (4.25 and 4.36).
- **24 July is a miss for both.** FLUME is 11 (AORC) to 16 times (radar) too high, CREST 37 times:
  not a usable flow. The nine earlier storms had 0.49 to 1.54 of the gauge's peak with the same values.
- FLUME's efficiency is below 0 in all three. In May that comes from the creek, which starts dry
  and fills in the first two to three days: from hour 72 it is 0.50 (AORC) and 0.55 (radar). In July it stays
  below 0 (-1.8 and -14.6, -99 and -135): the flow of the day before the rise is 1.2 to 1.7 times
  the gauge's, and the peaks are too high. These scores were worked out afterwards. The dry start also
  lowers the volume ratios.
- May is not a clean test. The National Water Model has 28 mm of snow water on the
  basin at the start of the window and 13 mm at its end, a loss of half the window's rain. FLUME has no snow: it
  lacks that melt and takes snowfall of the 90 days before as rain. The rule of
  `find_storms.py` leaves such a window out. Both July windows have none.
- Radar rain does not bring the July peaks down. On 6 July it falls harder than AORC: over three days
  0.59 million m3 is above the soil's conductivity in hourly steps (AORC 0.35). On 24 July it does not (0.62 and
  0.68), but in its own steps of 15 min it has 0.97: hourly rain smooths the bursts, which is the likely reason for
  the higher peak.
- One dry spell of 2021 is in the fit of the return time. Without that year
  the fit gives 1740 h and 0.965. The runs were not repeated with these.

*What was tried for 24 July.* The wettest hour has 22.5 mm over the basin (May
6.5, 6 July 9.8). Two possible causes were tried, each after the first runs were read, so they
are diagnoses of one storm and the scores above stand. Their inputs came from short
scripts that are not in the repository:

| 24 July, AORC rain | Peak, m3/s | Over the gauge's | Hours from the gauge's peak | Volume ratio |
| --- | --- | --- | --- | --- |
| as above | 53.9 | 10.9 | -2.8 | 2.38 |
| rain on the stream cells cut to the creek's width | 41.1 | 8.3 | -2.2 | 2.04 |
| forest soil at 120 mm/h | 30.6 | 6.2 | -2.0 | 2.25 |
| both | 23.1 | 4.7 | -1.0 | 1.92 |

- *Width.* A stream cell is 60 m wide and sealed, so all the rain on it runs
  off. The creek is 8.1 m wide (median of 95 USGS measurements at this gauge at
  1.4 to 5 m3/s), and narrower upstream. The rain of all stream cells was multiplied by 8.1/60; the rest, 2.2 % of the
  basin's rain, is dropped and not moved to the banks. Only the rain changes: the flow still runs on
  60 m cells with the same Manning value.
- *Forest soil.* The conductivity of the forest cells (NLCD 41 to 43) below 120 mm/h and
  above 0 was raised to 120 (`flume.infiltration.green_ampt.conductivity_file`), the steady infiltration Martin and Moody (2001) give for
  unburned ponderosa forest about 25 km away (plus or minus 130, three
  plots of 0.017 m2). It is the lowest mean of the measurements cited above. That is 62 % of the basin.
- With both, the peak is still 4.7 times the gauge's and the volume 1.9 times. Most of that water comes
  after the storm: from hour 120 on the run has 5.5 m3/s and the gauge 1.9, which is 0.78 of the 1.07
  million m3 too much. The soil returns 20 m3/s in the 12 hours after the rain and 9 from hour 120, and
  neither change lowers that. Why it returns so much was not found.

*The forest value on all twelve storms.* The rule, written before the
first of these runs: recommend it only if 24 July gets closer and the median
error of the peak, abs(ln(run / gauge)), of the other eleven does not grow. 24 July gets closer; the median goes from
0.2405 to 0.2406. So it is **not recommended**, by a margin that means nothing in itself. Only storms
with rain above the conductivity of the forest change: 6 July goes from 1.69 to 1.30 times the
gauge's peak (and from 2.5 to 4.2 h late), September 2013 from 1.20 to 1.19, and the other nine
by less than 0.01. The values of the case stay as they are.

*Limits.* Three storms at one gauge show no general skill of either model.
Flamig et al. (2020) report lower skill in the intermountain West and name radar errors in mountains and
snow; radar errors would also be in the radar runs here. FLUME's rain is what fell, not a
forecast. The time of FLASH's peak is worked out from files every 10 minutes (`compare_flash.py`); in
May CREST stays within 10 % of its peak for some hours, and its time could be 3 h later. The
gauge holds its peak of 24 July from 06:30 to 07:30 UTC and the first time is taken: the hours of that storm could
be 1 h lower.
CREST has no file at 3, 3 and 0 of the 288 times; the files on both sides of each are below the peak.

**Nine older storms beside EF5.** FLASH's archive starts in October 2020, so the nine storms
above cannot be set beside it. EF5, its model (Flamig et al. 2020), is open and can be
run on any rain. Here it runs on the AORC rain the FLUME runs had, a year of it
before each storm, with the published maps and settings. This takes most of the rain out of the comparison:
what is left is the two models, their values, their evaporation and their starts.

It is not a contest. EF5's values were set for the whole country, without this
gauge, and for radar rain every few minutes; hourly rain may be
a handicap for it. Values of FLUME were fitted to this gauge's dry weather and to September 2013, and
its lower store is set from the gauge's flow. FLASH says where in the country to look; FLUME adds the detail of one basin.
FLUME's channels start dry, so its flow is 0 at the start and takes 17 to 67 hours to reach half of the gauge's.
These hours are in all scores.

The rules (storms, settings, scores, and the counts against CREST) were written before the first run; the counts against
SAC and a constant flow, and the evaporation check, were added later. *The set-up was checked
first*, with radar rain, against the peaks of FLASH's archive of 2021:

| Peak, m3/s, run here / archive | 23 May | 6 July | 24 July |
| --- | --- | --- | --- |
| CREST | 11.1 / 5.9 | 75.7 / 82.8 | 163 / 183 |
| SAC | 0.9 / 0.3 | 26.0 / 25.2 | 79.3 / 96.0 |

The rule asked for CREST within a factor of 1.5 in the two July storms. The small rise of May was not covered by it,
is 1.9 times the archive's, and the cause was not looked for.

The whole flow, CREST and SAC with 2 min steps, FLUME with sealed streams. August 1999, July 2006 and September
2013 were the storms first planned; the other six were added before any run, so that none is picked:

| Window from | Peak ratio, FLUME | CREST | SAC | Volume ratio, FLUME | CREST | SAC | NSE, FLUME | CREST | SAC | Peak, h from the gauge's, FLUME | CREST |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 9 September 2013 | 1.20 | 3.25 | 5.55 | 0.88 | 1.09 | 1.53 | 0.83 | -2.05 | -6.92 | -1.25 | -8.50 |
| 12 June 2015 | 0.85 | 0.18 | 0.02 | 0.81 | 0.07 | 0.02 | -9.57 | -80.43 | -91.04 | +1.75 | -2.50 |
| 1 August 1999 | 1.12 | 1.68 | 0.15 | 0.87 | 0.51 | 0.16 | -0.26 | -4.30 | -5.77 | +5.00 | -10.50 |
| 26 June 1987 | 1.24 | 0.89 | 0.05 | 1.05 | 0.27 | 0.06 | -1.95 | -4.78 | -8.74 | +0.00 | -4.00 |
| 7 August 1997 | 0.50 | 0.39 | 0.07 | 0.75 | 0.23 | 0.10 | -8.71 | -28.54 | -39.94 | -15.50 | - |
| 22 July 1998 | 0.65 | 0.37 | 0.02 | 0.78 | 0.26 | 0.05 | -0.55 | -4.11 | -7.53 | +9.50 | +0.75 |
| 5 July 1990 | 0.79 | 0.41 | 0.03 | 0.98 | 0.35 | 0.07 | -0.33 | -1.30 | -3.38 | -2.00 | -24.00 |
| 12 August 1990 | 0.49 | 0.20 | 0.02 | 0.84 | 0.28 | 0.08 | -0.20 | -2.86 | -4.99 | +51.00 | +78.00 |
| 5 July 2006 | 1.54 | 2.65 | 0.27 | 1.30 | 0.91 | 0.30 | 0.12 | -1.81 | -0.73 | -16.50 | -47.75 |

![The gauge, FLUME and EF5's CREST in nine storms](../../Docs/sphinx_doc/figures/bear_creek_ef5.png)

With EF5's flow moved by a constant so that it starts at the gauge's (values below 0 set
to 0), as done above for the National Water Model. This gives EF5 the gauge's flow from the first hour, which
FLUME does not have:

| Window from | Peak ratio, CREST moved | Volume ratio, CREST moved | NSE, FLUME | NSE, CREST moved | NSE, SAC moved | NSE, National Water Model moved |
| --- | --- | --- | --- | --- | --- | --- |
| 9 September 2013 | 3.27 | 1.14 | 0.83 | -2.07 | -7.05 | -1.01 |
| 12 June 2015 | 0.80 | 0.92 | -9.57 | -0.15 | -1.00 | -1.54 |
| 1 August 1999 | 1.19 | 0.14 | -0.26 | -7.29 | -0.37 | -0.61 |
| 26 June 1987 | 1.22 | 1.04 | -1.95 | 0.57 | 0.01 | -0.31 |
| 7 August 1997 | 0.49 | 0.47 | -8.71 | -13.50 | -0.31 | -1.04 |
| 22 July 1998 | 0.52 | 0.62 | -0.55 | -0.72 | -1.96 | -2.00 |
| 5 July 1990 | 0.54 | 0.71 | -0.33 | 0.03 | -0.91 | -0.89 |
| 12 August 1990 | 0.35 | 0.76 | -0.20 | -0.12 | -0.68 | -0.69 |
| 5 July 2006 | 2.72 | 1.06 | 0.12 | -1.80 | -0.13 | -1.08 |

In how many of the nine storms FLUME is closer to the gauge (peak and volume by the size of the logarithm of the
ratio). Some are near ties: against CREST moved, the peaks of June 1987 (1.24 and 1.22) and August 1997 (0.50 and 0.49)
and the volume of June 1987 (1.05 and 1.04):

| FLUME against | Closer peak | Closer volume | Higher NSE |
| --- | --- | --- | --- |
| CREST | 8 | 7 | 9 |
| CREST, moved | 8 | 6 | 5 |
| SAC | 9 | 9 | 9 |
| SAC, moved | 9 | 7 | 6 |
| the gauge's first value held | 9 | 7 | 6 |
| CREST, less evaporation | 6 | 8 | 8 |
| CREST, less evaporation, moved | 7 | 7 | 7 |

- As they ran, FLUME is closer to the gauge than CREST in the peak of eight storms (not
  June 1987), in the volume of seven (not September 2013 and July 2006), and has the higher
  efficiency in all nine.
- Two storms are not independent for FLUME: values were fitted to September 2013, and the sealed
  streams were added after a run of August 1999 was read. In the other seven the counts are six, six and
  seven; against CREST moved, six, four and three.
- Against CREST moved to the gauge's first value the efficiency is about even, five of nine. CREST's is then higher in
  June 2015, June 1987 and both storms of 1990.
- CREST answers the rain fast and then falls back: in September 2013 and July 2006 it
  peaks at 3.2 and 2.6 times the gauge's flow, 8.5 and 48 hours early. In six of the other seven it is below
  the gauge. FLUME's peaks are 0.49 to 1.54 of the gauge's.
- SAC is low in eight storms (0.02 to 0.27 of the peak) and at 5.5 times in September 2013.
- Neither shows the short peaks of 7 August 1997 and 12 August 1990. In August 1997 CREST's
  highest flow is the first value of the window, so no time is given.
- Most efficiencies are below 0 for all: apart from FLUME in September 2013, to which it was fitted,
  none of these runs gives a hydrograph to rely on.

*Evaporation.* The published evaporation maps give 16 to 17 mm a day on this basin in June and July and about
2700 mm a year; gridMET's reference evapotranspiration is 4.9 mm a day in July and about 1040 mm a year. EF5 reads
the maps as their unit says, so this is a property of the published set-up. CREST was therefore run again
with its evaporation factor `ke` at 0.45 in place of 1, which still leaves more than gridMET's:

| Window from | Peak ratio, as published | less evaporation | Volume ratio, as published | less evaporation | NSE, as published | less evaporation |
| --- | --- | --- | --- | --- | --- | --- |
| 9 September 2013 | 3.25 | 4.47 | 1.09 | 1.60 | -2.05 | -5.43 |
| 12 June 2015 | 0.18 | 0.82 | 0.07 | 0.21 | -80.43 | -61.02 |
| 1 August 1999 | 1.68 | 4.44 | 0.51 | 1.16 | -4.30 | -17.03 |
| 26 June 1987 | 0.89 | 2.32 | 0.27 | 0.60 | -4.78 | -5.54 |
| 7 August 1997 | 0.39 | 0.96 | 0.23 | 0.60 | -28.54 | -11.61 |
| 22 July 1998 | 0.37 | 1.41 | 0.26 | 0.70 | -4.11 | -0.48 |
| 5 July 1990 | 0.41 | 1.37 | 0.35 | 0.84 | -1.30 | -1.06 |
| 12 August 1990 | 0.20 | 0.96 | 0.28 | 1.04 | -2.86 | -0.91 |
| 5 July 2006 | 2.65 | 4.84 | 0.91 | 1.80 | -1.81 | -8.12 |

Five of the six low peaks come up to 0.82 to 1.41 of the gauge's, the sixth, June 1987, to 2.32, and the three
high ones rise further. So the low flows of CREST here come largely from its evaporation map. The counts for FLUME stay above half. This run was added
after the results were read and is a check, not the main result; 0.45 was not fitted.

The three storms of 2021, on both rains (means over 900 s, as
all in these tables but the set-up check):

| Peak over the gauge's | FLUME, AORC rain | CREST, AORC rain | FLUME, radar rain | CREST, radar rain |
| --- | --- | --- | --- | --- |
| 23 May 2021 | 1.08 | 3.47 | 0.80 | 1.89 |
| 6 July 2021 | 1.69 | 6.56 | 4.25 | 13.1 |
| 24 July 2021 | 10.9 | 24.4 | 15.8 | 32.5 |

FLUME's peak is closer than CREST's in all three. AORC rain in place of radar rain brings both down in
July and up in May. 24 July stays a miss for both on either rain, so the rain alone does not explain it.

*Checks.*

- A warm-up from an empty and from a full soil gives the same flow within 0.16 m3/s in all nine storms.
- Steps of 5 min change CREST's peaks by 1 to 6 % and SAC's by up to 8 %, and no count.
- With the evaporation month read as in the archive's file (`FREQ=1m`), CREST's peak is 3.97 times the gauge's in
  September 2013 and 2.60 in August 1999, and the counts are 8, 8 and 9, moved 6, 5 and 4.
- Scored from hour 48 on, after FLUME's creek has mostly filled, FLUME has the higher efficiency in nine storms against CREST
  and in eight against CREST moved (not June 1987). This look was added after the results were read.
- EF5's printed rain is the mean of the rain files over its 281 cells above the gauge (about 1 % from the
  basin's 265.9 km2) to the last digit printed, in the four storms looked at. It is within 2 % of FLUME's in the
  nine storms and within 5 % in 2021.

*Limits.* One gauge. EF5 was run without snow, so the winter of the warm-up
enters as rain; in June 2015 the creek was high before the storm, which may be snowmelt, and EF5 has 0.07 of its
water (0.21 with less evaporation). FLUME's rain and EF5's are what fell, not a forecast.
This is EF5 with the maps published in 2020, which may differ from those in use at NOAA.

**Limits.**

- The storm runs are a fit, as stated above; the transmissivity has no
  measurement behind it.
- In the storm runs the channels start dry and the soil layer empty: the
  rise of the first 106 hours is missing from `lateral`, and that of the
  first 63 hours from `lateral_streams`.
- In `column`, `lateral` and the 42-hour runs the bed is the 30 m
  elevation model as downloaded, with its depressions (5.0 mm over the
  basin, one of 267000 m3 on the main stem), and the creek cells have
  the Manning value of their land cover (median 0.40). Both delay the
  flow at the gauge and the first keeps water back.
- `lateral_streams` is one run. The stream area (5 km2) and the breach
  are judgements, and 0.08 is one value for every stream cell: 20 to
  28 % below Jarrett's equation on the streams of 5 to 50 km2, and the
  equation has a standard error of 28 %. It is a value for a 30 m cell,
  not a calibrated channel value: a creek a few metres wide is spread
  over the cell, shallower and slower than the real one at the same
  discharge, and the path through the four faces is up to 41 % longer
  than the stream line. The breach cuts through whatever made the
  depression, a real pond or dam included; what the barrier on the main
  stem is was not checked. The cut is one cell wide. Its peak is 2.2
  times the observed one.
- `lateral_ksat` is one run. SSURGO's `ksat_r` is the survey's
  representative value, the middle of a permeability class, not a
  measurement; the measurements quoted are on plots of a few centimetres
  and about 40 km or more from the basin. The largest soil of the basin
  (Leighcan, 21.8 %) has 33 mm/h in its first horizon, below every
  measured value quoted. One conductivity stands for the whole column:
  the litter above it (360 to 1343 mm/h in SSURGO) is skipped, and the
  bedrock below (0.2 to 26 mm/h, at 35 to 90 cm) is in the run only
  through the capacity and the percolation rate of the soil layer. The
  suction is still that of the texture table (basin mean 123 mm; the
  papers give 1 to 10 mm); with a deficit of 0.04 it adds little. Rock
  outcrop inside a map unit sheds no water with these values: the map
  unit's mean conductivity, with rock as 0, is above the rain rate, so
  the rain on the rock enters the soil of the same cell (14.8 % of the
  basin is rock or other land with no soil, and 7.1 % is minor soils
  with no horizon in SSURGO, also counted as 0; only the 1.9 % of cells
  with no soil at all shed their rain). The rain is hourly: a rate above
  33 mm/h, which the Sugarloaf gauge had for 10 minutes (40 mm/h), would
  beat the conductivity on 32 % of the basin and is not in the run. The
  volume is 0.72 of the record's.
- One grid. The values were fitted on 30 m cells; on 60 m cells they give
  0.31 of the recorded volume (above). Soil water travels about 10 cells in 100 hours here,
  and the donor-cell scheme of `lateral` spreads a front by about 3 cells
  over that distance; the width of a seepage face is one cell; the water
  moves to the four neighbours only.
- `lateral` follows the bed, not the water table, and is of first order.
  Its flux is high by the factor 1 + s2 on a slope s, about 10 % at the
  mean slope of this basin, 0.31 (`Docs/sphinx_doc/theory/SourceTerms.rst`).
- The capacity takes the porosity from the bulk density, and one
  horizon's porosity and 1/3-bar water over the whole depth to the
  restrictive layer. SSURGO's own water content at saturation is lower
  than that porosity in this download (about a quarter lower, over its
  horizons, not weighted by area); with it the capacity would be about
  0.6 of the 117.8 mm.

- In the two 42-hour runs, no flow through the soil and no soil depth: the water that infiltrates
  never comes back, and a saturated soil goes on taking water at its
  conductivity. This is the limit those runs show.
- The starting flow of 10.5 m3/s, groundwater and the water of the days
  before, is not in the run: the channels start dry.
- The Manning coefficients are values for overland flow (SWMM Table
  3-5): forest 0.40 on most of the basin, its channels included. With no
  infiltration that sets how late and how flat the peak comes; a lower
  channel value would make the bound run's peak sooner and higher.
- AORC is an analysis of gauges, radar and other analyses on 1 km cells.
  Gochis et al. (2015) find Stage IV radar rain low in the foothills in
  this storm. AORC at 14 daily rain gauges on the rain grid is 0.96 of
  their mean over the storm (`Tests/NorthClearCreek/README.md`).
- No reservoir or diversion is modelled.
- The run ends at 12:00 UTC on 14 September; the recession went on for
  days.

## CTest

| Test | What is checked |
| --- | --- |
| `bear_creek_helpers` | the conductivity from SSURGO's ksat (the horizon read, the map units without a value, two map units by hand, the line of `case.txt`, where the values come from and when they are stored); the soil grids of two map units worked by hand from Table 4-7 (conductivity with rock as 0, suction, soil fraction, whole-soil porosity, rubble and cells outside every map unit), a basin with no soil, the run domain and its two stops, the row order of the grids, the gauge discharge as a window mean of the cumulative outflow, the Nash-Sutcliffe efficiency, the capacity of the soil layer of a map unit by hand (porosity times depth, and the drainable water with the 1/3-bar water taken off; components with no depth or no 1/3-bar water left out; more 1/3-bar water than porosity stops), the soil-layer grids of three map units by hand (the basin mean where a unit has no depth, the factor, the start inside and outside the basin), every soil option without `--soil-water` and out of its range (each stops and names the option), the two stores of the screen by hand over five steps with the first step in closed form (0.21759 mm), the depth the soil kept from a water-balance log, a case of given dates (whole hours, 3-hour start, the archive's ends, not with `--window`), scores of a record with steps up to 1 hour, the rule of `find_storms.py` on made-up records, and the row of a storm in `compare_storms.py`, the stream cells without a soil layer with `--seal-streams` and only with it, the whole of `soil_water.inputs`, and `fit_dry_weather.py` on made-up records (the spells and what ends them, the return time and the deep fraction of a record made with known ones, `--free-run` on a made record of nine years (the fraction of all, the even and the odd years, the years that must give no value, the scores by hand, the refusals), the units, the points of gridMET where pyproj is there, and the refusals: a sealed case, a flow file cut short, a missing point, options out of range), and `compare_flash.py` on a made case, run and FLASH table (the peaks, their times, the ratio, the volume, the missing files, a peak whose time the table cannot give, a second case with an hourly record and its outlet on the south, and the refusals), `prepare_ef5.py` (shared areas by hand, and with pyproj a made parameter archive: the rain files, the gauge's cell, the control files and the refusals) and `compare_ef5.py` (the 900 s means by hand, the table of two made cases with EF5 outputs, the moved flow and the refusals), and `prepare_warm_up.py` on made gridMET files (the rates of four days over a new year by hand, the soil layer inside the basin only, a missing day and the other refusals); needs numpy |
| `bear_creek_snow_and_loss` | `compare_snow_and_loss.py`: the store of snow over five days by hand, the day the snow is gone and the scores of two years by hand, the lapse rate of each month, the store that leaks in closed form and against small steps, the three laws by hand and as one without a loss, a made record with another loss in the even and the odd years (the two values, each half with the value of the other, the years left out, the window with days not measured, the change from the share without snow, the refusals), the units and the refusals of the files, the cells read from a made yearly file (with netCDF4) and a made height file (with rasterio), what is fetched and kept, a made case whose loss it gives back with and without snow (with pyproj), `--stations` on made stations, and every option out of its range; needs numpy |

The AORC rain itself is checked by `tools/tests/test_prepare_aorc.py` and
the CTests of `Tests/AorcRain`. The case needs the downloads and is not a
CTest.

Failing runs. These one-line changes each make a test fail:

| Change | Tests that fail |
| --- | --- |
| map units with no soil given a soil fraction of 1 | `bear_creek_helpers` |
| the discharge window ending at the time of the record, not centred on it | `bear_creek_helpers` |
| the 1/3-bar water not taken off the drainable capacity, or divided by 1000 | `bear_creek_helpers` |
| the depth kept by the soil without the returned water taken off | `bear_creek_helpers` |
| the screen: the upper store's water not counted against its room; the deep fraction not taken off the return; the lower store's loss linear in the step; percolation not added to the lower store | `bear_creek_helpers` |
| `--seal-streams` ignored, always on, on the slopes instead of the streams, or on one of the two grids only | `bear_creek_helpers` |
| the fit: a wet day at exactly 1 mm; a spell one day shorter; the mean rate for the median; the gridMET packing of 0.1 left out; the year left out kept in | `bear_creek_helpers` |
| `--free-run`: a season from May or to September; the warm-up year, a year left out or one of few measured days kept in the fit; days with no flow kept; the halves swapped; the constant flow from the scored half; `1 - d` as `d`; the runoff left out of the scores; the option ignored or always on; the years left out, the return time or the units not handed on; a dry creek; the fit lost where there is no value; a refusal left out | `bear_creek_helpers` |
| `compare_snow_and_loss.py`, 55 changes: snow below and not at the temperature; melt left out of the inflow; the halves swapped; the amount taken from the basin mean; the leak fed by the outflow; the store below 0; years left out kept in the fit; the lapse rate turned round; bands left out; evaporation under snow; the grid upside down; a refusal left out | `bear_creek_snow_and_loss` |
| `compare_flash.py`: the first file near the peak for the last; the 30 min left out; 1 % left out; a missing file after the peak passed over; the starting flow taken off the gauge; a table of several cells, or of another cell, let through; the case's start ignored; the first case's run or table read for every case; an unfinished run scored | `bear_creek_helpers` |
| `prepare_ef5.py`: the corner of the rain grids on the edges of EF5's cells; the source row one off; the rows south first; the archive's gauge or a comment kept; `FREQ=1m`; `HHUU` in the rain's name; the warm-up, the starting water or the download ignored; the folder left after a failure; a unit, the routing or the flow directions changed; a refusal left out | `bear_creek_helpers` |
| `compare_ef5.py`: the first step left out of the mean; the window twice as long; the shift without the start taken off, or flows below 0 kept; the rain of the warm-up counted; sums for areas; the second storm read from the first's folder; a curve left out of the figure; a refusal left out | `bear_creek_helpers` |
| `prepare_warm_up.py`: the rates a day early or late, or in mm a day; no line at the end; the layer kept outside the basin or cut to 6 decimals; a download that lacks a day kept; a new table left beside an old layer; a refusal left out | `bear_creek_helpers` |
| the organic litter kept as the first horizon | `tools/tests/test_greenampt.py` |
| AORC hours read one hour early; the rows not turned north first; the scale factor off by 1 % | `tools/tests/test_prepare_aorc.py` (and `aorc_prep_*_prep` for the first and third) |
