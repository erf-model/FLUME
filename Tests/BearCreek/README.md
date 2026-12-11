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
shows a limit of the model: FLUME has no flow through the soil and no
limit on how much water the soil takes. With Green-Ampt soil from SSURGO,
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

## Files

| File | What it is |
| --- | --- |
| `prepare_bear_creek.py` | Downloads the data (with `--download`), finds the basin and writes the case: the grids, the rain, the observed discharge, `case.inputs`, `soil.inputs` and `case.txt` (the numbers of the table above). |
| `inputs_bear_creek` | The run deck. Give `FILE=<case>/case.inputs FILE=<case>/soil.inputs` for Green-Ampt, or `FILE=<case>/case.inputs` alone for no infiltration. |
| `manning_nlcd.csv` | Manning n per NLCD class, from Table 3-5 of the SWMM manual (forest 0.40, grass 0.13, developed 0.019; water 0.032 and pasture 0.055 as given there for Yen's gravel soil and pasture). |
| `compare_bear_creek.py` | Scores each run against the record: rain, infiltration, volume, peak, time of peak, Nash-Sutcliffe efficiency of the event flow, volume bias, depth and speed at the gauge, the balance residual. |
| `plot_bear_creek.py` | Draws the rain on the basin and the discharge at the gauge, observed and of each run; without `--out` it writes `Docs/sphinx_doc/figures/bear_creek.png` in the repository. |
| `test_bear_creek.py` | Unit tests of the helpers of the two scripts, with no download (CTest `bear_creek_helpers`). |
| `BearCreekTests.cmake` | The CTest definition. |

## Data and acknowledgements

Nothing downloaded is redistributed in this repository; the script
fetches each file from its provider. All are open US public data except
the papers, which are read for context and cited.

| Data | Provider | Use | Terms |
| --- | --- | --- | --- |
| 3DEP 10 m DEM | U.S. Geological Survey, 3D Elevation Program, https://www.usgs.gov/3d-elevation-program (ImageServer at elevation.nationalmap.gov) | bed | public domain |
| NLCD 2013 | J. Dewitz (2023), National Land Cover Database 2021 Products (ver. 2.0), USGS data release, https://doi.org/10.5066/P9JZ7AO3, served by the Multi-Resolution Land Characteristics Consortium, https://www.mrlc.gov | Manning n | public domain |
| SSURGO | Soil Survey Staff, USDA Natural Resources Conservation Service, Soil Data Access, https://sdmdataaccess.sc.egov.usda.gov | soil | public domain |
| Discharge of gauge 06710385 | U.S. Geological Survey, Water Data for the Nation, Water Data APIs, https://api.waterdata.usgs.gov/ogcapi/v1 | observed discharge | public domain |
| AORC v1.1 | NOAA Office of Water Prediction, Analysis of Record for Calibration, NOAA Open Data Dissemination on AWS, https://registry.opendata.aws/noaa-nws-aorc/ | rain | open to the public; NOAA asks for attribution |
| National Water Model retrospective v3.0 | NOAA Office of Water Prediction, NOAA Open Data Dissemination on AWS, https://registry.opendata.aws/nwm-archive/ | starting moisture | open to the public; NOAA asks for attribution |
| U.S. Climate Reference Network, Boulder 14 W, hourly | NOAA National Centers for Environmental Information, https://www.ncei.noaa.gov/pub/data/uscrn/products/hourly02/ | the check of AORC's time labels (`tools/README.md`) | public domain |
| Fire perimeters | National Interagency Fire Center, Interagency Fire Perimeter History, https://data-nifc.opendata.arcgis.com | checked once, not by the script: the fires up to 2013 cover 0.08 km2 of the basin | public domain |

Papers and methods, cited only:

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
- R. Barnes, C. Lehman and D. Mulla, Priority-flood: an optimal
  depression-filling and watershed-labeling algorithm for digital
  elevation models, *Computers & Geosciences* 62, 117-127, 2014.

We thank the USGS for 3DEP, the NLCD and the gauge record; the
USDA NRCS for SSURGO; the MRLC consortium; the NOAA Office of Water
Prediction for AORC and the National Water Model; NOAA NCEI for the
Climate Reference Network; the National Interagency Fire Center; the NOAA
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
that passed through the soil, which FLUME does not model (Purpose).

What is exact: the water-balance residual is at most 4.1e-15 of the rain
in both runs, and the rain on the basin is the same in both (the canopy
store outside the basin never fills).

The numbers are what the runs give in double precision; no CTest pins
them.

**Limits.**

- No flow through the soil and no soil depth: the water that infiltrates
  never comes back, and a saturated soil goes on taking water at its
  conductivity. This is the limit the case shows.
- The starting flow of 10.5 m3/s, groundwater and the water of the days
  before, is not in the run: the channels start dry.
- The Manning coefficients are values for overland flow (SWMM Table
  3-5): forest 0.40 on most of the basin, its channels included. With no
  infiltration that sets how late and how flat the peak comes; a lower
  channel value would make the bound run's peak sooner and higher.
- AORC is an analysis of gauges, radar and other analyses on 1 km cells.
  Gochis et al. (2015) find Stage IV radar rain low in the foothills in
  this storm; AORC was not checked against a gauge in the basin.
- No reservoir or diversion is modelled.
- The run ends at 12:00 UTC on 14 September; the recession went on for
  days.

## CTest

| Test | What is checked |
| --- | --- |
| `bear_creek_helpers` | the soil grids of two map units worked by hand from Table 4-7 (conductivity with rock as 0, suction, soil fraction, whole-soil porosity, rubble and cells outside every map unit), a basin with no soil, the run domain and its two stops, the row order of the grids, the gauge discharge as a window mean of the cumulative outflow, and the Nash-Sutcliffe efficiency; needs numpy |

The AORC rain itself is checked by `tools/tests/test_prepare_aorc.py` and
the CTests of `Tests/AorcRain`. The case needs the downloads and is not a
CTest.

Failing runs. These one-line changes each make a test fail:

| Change | Tests that fail |
| --- | --- |
| map units with no soil given a soil fraction of 1 | `bear_creek_helpers` |
| the discharge window ending at the time of the record, not centred on it | `bear_creek_helpers` |
| the organic litter kept as the first horizon | `tools/tests/test_greenampt.py` |
| AORC hours read one hour early; the rows not turned north first; the scale factor off by 1 % | `tools/tests/test_prepare_aorc.py` (and `aorc_prep_*_prep` for the first and third) |
