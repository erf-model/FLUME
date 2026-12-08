# Las Flores Canyon below the Eaton Fire scar

## Purpose

The Eaton Fire burned the front of the San Gabriel Mountains above
Altadena, California, in January 2025. On 13 and 14 February 2025 the
first large storm after it fell on the scar. This case runs FLUME on one
of the burned basins, Las Flores Canyon, under that storm and under the
2-year 1-hour design storm, each with the burn severity input
(`flume.burn.severity_file`, `flume.burn.table`) and without it. It shows
how a real basin is set up from open US data with the tools of this
repository, and what FLUME gives there. It is not a validation: no
discharge was measured in the canyon during the storm.

Las Flores Canyon is pour point PP-10 of the Watershed Emergency Response
Team (WERT) report on the fire. The basin above the Las Flores debris
basin (WERT site LFC-03) is 0.43 mi2 in the report; 86 % of it burned at
moderate severity. A road crosses the canyon above the debris basin (WERT
site LFC-01). The case reports the discharge through the valley at that
crossing: the runs start at the grid row of the crossing, so the water
that leaves across their south side is that discharge, exactly as the
solver moves it.

The water is clear water. A storm on a fresh burn scar carries ash, soil
and rock and can turn into a debris flow: deeper, faster and denser than
clear water. FLUME does not model it. The WERT report gives a 2-year
debris-flow peak of 1373 ft3/s at PP-10, against 147 ft3/s of clear
water.

The case:

| Item | Value |
| --- | --- |
| Grid | 900 m (x, east) by 2450 m (y, north) in UTM zone 11N (EPSG:26911), lower corner 395900 E, 3784950 N, 180 x 490 cells of 5 m: every raster of the case is on it |
| Run domain | the grid from the row of the road crossing up, lower side at 3785255 N: 180 x 429 cells, in boxes of up to 45 x 45 |
| Bed | USGS 3DEP 1 m DEM, mean over each 5 m cell (`tools/prepare_rasters.py`) |
| Basin | the cells that drain to the debris basin on D8 directions after a priority flood: 1.1545 km2 (0.446 mi2; WERT 0.43 mi2), relief 2638 ft (WERT 2565 ft), mean elevation 2836 ft (WERT 2887 ft); 1.1161 km2 of it lies above the crossing, in the run domain. The outlet is the cell of largest drainage area in a square of 40 m half-width around LFC-03; it lies 56 m from LFC-03, on the channel |
| Discharge | the water that leaves across the south side of the run domain (`out_south` of `water_balance.txt`), as a mean over 60 s |
| Rain on the basin only | a canopy capacity of 1e5 mm outside the basin, 0 inside: the rain outside is held as intercepted and never reaches the ground |
| Soil | Green-Ampt from SSURGO map units (below): basin mean conductivity 3.147 mm/h unburned, 2.511 mm/h burned; suction 90.93 mm; deficit 0.0950 |
| Friction | Manning n per NLCD 2021 class (`manning_nlcd.csv`, from Table 3-5 of the SWMM manual); basin mean 0.387 (shrub 0.40) |
| Burn severity | the BAER soil burn severity map, 31 m, to FLUME classes 1 to 3 (`tools/prepare_burn.py --source barc`); in the basin 3.7 % unburned or outside the perimeter, 14.6 % low, 81.6 % moderate, 0.1 % high |
| Burn factors | conductivity 0.75 on moderate and high severity; 1 on low; Manning and canopy 1 (below) |
| Rains | the 2-year 1-hour design storm; the storm of 13 Feb 2025 18:00 UTC to 14 Feb 03:00 UTC from two rain gauges and from MRMS radar (below) |
| Run | 7200 s (design) or 32400 s (February), HLLC second order, CFL 0.45; water leaves on every side; the basin starts dry |

**Soil.** 89.8 % of the basin is SSURGO map unit 465340, Rock
outcrop-Chilao family-Haploxerolls complex: 40 % rock outcrop and gravelly
loam soils. For each map unit the script takes the texture of the surface
horizon of each component from Soil Data Access and the Green-Ampt
conductivity and suction of that texture from Table 4-7 of the SWMM manual
(Rawls et al. 1983; loam 0.13 in/h and 3.50 in, sandy loam 0.43 in/h and
4.33 in, loamy sand 1.18 in/h and 2.41 in). Words of coarse fragments
(gravelly, cobbly) are dropped. The conductivity of a map unit is the mean
over its components weighted by their percentages, with rock outcrop as 0;
the suction is the mean over its soil components. The deficit of a soil
is that of field capacity, the standard of the Los Angeles County
Hydrology Manual: its porosity less its water at 1/3 bar, both of the
whole soil of the surface horizon. SSURGO gives the bulk density of the
fine earth (< 2 mm) and the water at 1/3 bar as a percentage of the whole
soil, so the porosity is (1 - bulk density / 2.65)(1 - coarse fragment
volume). The deficit of a map unit is the mean over all its components
with rock as 0, as for the conductivity. A cell whose soil covers a
fraction a of it then has the Green-Ampt capacity of its soil, a K (1 + M
/ F_soil) with M the suction times the deficit of the soil and F_soil =
F / a the depth its soil has taken; written per cell, that is a K (1 + a
M / F). This holds where the runoff of the rock reaches soil in the same
cell. For 465340 this gives 2.9718 mm/h and a deficit of 0.0916, as
`test_las_flores.py` checks by hand.

**Burn factors.** Neither the BAER nor the WERT report gives a
conductivity, a Manning coefficient or a canopy store. The BAER report
finds 90 % of the moderate and high severity soil strongly water
repellent. The WERT report estimates its LA MODRAT flows with the method
of the Los Angeles County Hydrology Manual (2006, Eq. 6.3.3), where the
ratio of burned to unburned infiltration rate is K = 0.677 I^-0.102 (I the
rain intensity in in/h; WERT takes the 30-minute intensity). The case
takes the peak 15-minute MRMS intensity on the basin, 9.55 mm/h, which
gives K = 0.748 (0.766 at the 30-minute peak, 7.59 mm/h). The case takes 0.75 on the conductivity of
moderate and high severity cells and leaves low severity unchanged. With
no source for them, the Manning and canopy factors are 1.

**Rains.** Each rain is the same on every basin cell except MRMS:

| Rain | Source | On the basin, mm | Peak I15, mm/h | Peak I30, mm/h |
| --- | --- | --- | --- | --- |
| `design2yr` | NOAA Atlas 14 at 34.2117 N, 118.1251 W, 2-year 1-hour depth, NRCS pattern (`tools/prepare_design_storm.py`) | 29.21 | 56.79 | 39.98 |
| `eatc1` | LA County ALERT gauge 343, Eaton Canyon (EATC1), 5.2 km from the basin | 62.23 | 31.18 | 22.89 |
| `dvlc1` | LA County ALERT gauge 337, Devils Gate Dam (DVLC1), 4.8 km away | 62.99 | 42.26 | 30.59 |
| `mrms` | NOAA MRMS PrecipRate every 2 min on 0.01 degree cells, to 100 m cells (`tools/prepare_rain.py`) | 31.56 | 9.55 | 7.59 |

The gauge rains are the tipping records of the Hydrometeorological
Automated Data System (HADS), held as rates between records. The WERT
report gives Year-1 thresholds for debris flows on the scar of 20 mm/h
over 15 min, 16 over 30 min and 13 over 60 min (Table 4; method of Staley
et al. 2017). Both gauges exceed them; MRMS does not. On 13 February a
debris flow reached homes on Tanoble Drive in Altadena, inside the scar.
MRMS here holds a burst of a few kilometres at a mean of 2 min rates on
1 km cells; the gauges show 3 to 4.4 times its peak intensities.

## Files

| File | What it is |
| --- | --- |
| `prepare_las_flores.py` | downloads what is missing (with `--download`) and writes the case: `bed.asc`, `manning.asc`, `conductivity.asc`, `suction.asc`, `deficit.asc`, `capacity.asc`, `severity.asc`, `burn_table`, `burn.inputs`, the four rains with a `rain_<name>.inputs` each, `case.inputs` and `case.txt`; the outputs of the tools it calls stay in `rasters/` and `burn/`, with `sbs_class_map.csv` |
| `manning_nlcd.csv` | Manning n of each NLCD class, for `tools/prepare_rasters.py` |
| `inputs_las_flores` | the deck shared by the eight runs; the case files come on the command line |
| `compare_las_flores.py` | the table of the runs: rain, peak discharge at the crossing and its time, volume through it, depth and speed at the crossing gauge, water balance |
| `plot_las_flores.py` | draws `Docs/sphinx_doc/figures/las_flores.png` from the eight runs (needs matplotlib) |
| `test_las_flores.py` | unit tests of the helpers of `prepare_las_flores.py`, no download |
| `check_basin_rain.py`, `inputs_basin_rain` | a synthetic test of the canopy store that keeps the rain on the basin only |
| `EatonLasFloresTests.cmake` | the CTest tests |

## Data and acknowledgements

Nothing downloaded is redistributed in this repository; the script
fetches each file from its provider. All are open US public data except
the reports, which are read for numbers and cited.

| Data | Provider | Use | Terms |
| --- | --- | --- | --- |
| 3DEP 1 m DEM | U.S. Geological Survey, 3D Elevation Program, https://www.usgs.gov/3d-elevation-program (ImageServer at elevation.nationalmap.gov) | bed | public domain |
| Soil burn severity, Eaton Fire (eaton_ca3419211810520250108_sbs) | USDA Forest Service, Burned Area Emergency Response, https://burnseverity.cr.usgs.gov/baer/ (ImageServer at imagery.geoplatform.gov) | severity classes | US government work; no licence stated |
| SSURGO | USDA Natural Resources Conservation Service, Soil Data Access, https://sdmdataaccess.sc.egov.usda.gov | soil | public domain |
| NLCD 2021 | Multi-Resolution Land Characteristics Consortium, https://www.mrlc.gov | Manning n | public domain |
| MRMS PrecipRate | NOAA National Severe Storms Laboratory and NCEP, Multi-Radar Multi-Sensor, from the NOAA Open Data Dissemination program, https://noaa-mrms-pds.s3.amazonaws.com | rain | open data |
| HADS rain gauges EATC1, DVLC1 | gauges of Los Angeles County Public Works (ALERT); records of the National Weather Service HADS, from the archive of the Iowa Environmental Mesonet, Iowa State University, https://mesonet.agron.iastate.edu | rain | open data |
| Precipitation frequency | NOAA Atlas 14, Volume 6 (Perica et al. 2014), Hydrometeorological Design Studies Center, https://hdsc.nws.noaa.gov | design storm | public domain |

Reports and methods, cited only:

- USDA Forest Service, *Eaton Fire Burned Area Report* and *Technical
  Report*, Angeles National Forest, BAER team, 7 February 2025 (InciWeb).
- CAL FIRE and California Geological Survey, *Watershed Emergency
  Response Team Evaluation, Eaton Fire, CA-LAC-009989*, 4 February 2025,
  https://www.conservation.ca.gov/cgs/bwg/recent: pour point PP-10, sites
  LFC-01 and LFC-03, Tables 2 and 4.
- Los Angeles County Department of Public Works, *Hydrology Manual*,
  January 2006: Eq. 6.3.3 and Section 6.2.
- L. A. Rossman and W. C. Huber, *Storm Water Management Model Reference
  Manual, Volume I: Hydrology (Revised)*, EPA/600/R-15/162A, U.S.
  Environmental Protection Agency, 2016: Tables 3-5 and 4-7, the latter
  from W. J. Rawls, D. L. Brakensiek and N. Miller, Green-Ampt infiltration
  parameters from soils data, *J. Hydraul. Eng.* 109(1), 62-70, 1983.
- D. M. Staley, J. A. Negri, J. W. Kean, J. L. Laber, A. C. Tillery and
  A. M. Youberg, Prediction of spatially explicit rainfall
  intensity-duration thresholds for post-fire debris-flow generation in
  the western United States, *Geomorphology* 278, 149-162, 2017,
  https://doi.org/10.1016/j.geomorph.2016.10.019.
- R. Barnes, C. Lehman and D. Mulla, Priority-flood: an optimal
  depression-filling and watershed-labeling algorithm for digital
  elevation models, *Computers & Geosciences* 62, 117-127, 2014.

We thank the USGS, the USDA Forest Service and its BAER team, the USDA
NRCS, the MRLC consortium, NOAA and its NSSL, NCEP and HDSC, the National
Weather Service, Los Angeles County Public Works, the Iowa Environmental
Mesonet, CAL FIRE and the California Geological Survey and their WERT, and
the authors above.

## How to run

The case needs about 1.5 GB of downloads and Python with numpy, rasterio,
pyproj and shapely. With `<repo>` the repository and `<build>` an MPI
build in double precision (the grid is on UTM coordinates, whose
northings single precision holds only to 0.25 m), from an empty directory:

```bash
python3 <repo>/Tests/EatonLasFlores/prepare_las_flores.py --data data --out case --download
```

Then the eight runs, each in a directory named `<rain>_<state>` (give
`<build>` as an absolute path: the loop changes directory):

```bash
for rain in design2yr eatc1 dvlc1 mrms; do for state in burned unburned; do
    mkdir -p runs/${rain}_${state} && cd runs/${rain}_${state}
    burn=""; [ $state = burned ] && burn="FILE=../../case/burn.inputs"
    mpiexec -n 8 <build>/flume <repo>/Tests/EatonLasFlores/inputs_las_flores \
        FILE=../../case/case.inputs FILE=../../case/rain_${rain}.inputs $burn
    cd ../..
done; done
```

Each design run takes about 65 s, each February run 200 to 300 s, on 8
ranks of an Apple M-series laptop in Release. Then:

```bash
python3 <repo>/Tests/EatonLasFlores/compare_las_flores.py --case case --runs runs/*
python3 <repo>/Tests/EatonLasFlores/plot_las_flores.py --case case --runs runs/* --out las_flores.png
```

Without `--out` the plot overwrites `Docs/sphinx_doc/figures/las_flores.png`
in `<repo>`.

## Expected Results

Discharge at the road crossing (mean over 60 s), the volume through it,
and the deepest water and fastest speed at the crossing gauge. Time of the
peak from the start of the run (18:00 UTC on 13 February for the
February rains):

| Run | Rain on the basin, mm | Peak, m3/s | Peak at, h | Volume, m3 | Depth at the gauge, m | Speed, m/s |
| --- | --- | --- | --- | --- | --- | --- |
| design2yr burned | 29.21 | **10.52** | 1.00 | 19892 | 0.229 | 4.20 |
| design2yr unburned | 29.21 | 9.95 | 1.02 | 18589 | 0.218 | 4.15 |
| eatc1 burned | 62.23 | **5.58** | 7.53 | 34337 | 0.122 | 3.47 |
| eatc1 unburned | 62.23 | 5.30 | 7.54 | 30070 | 0.115 | 3.40 |
| dvlc1 burned | 62.99 | **8.12** | 7.41 | 37119 | 0.180 | 3.93 |
| dvlc1 unburned | 62.99 | 7.81 | 7.41 | 32793 | 0.173 | 3.88 |
| mrms burned | 31.56 | **0.77** | 7.93 | 2976 | 0.022 | 1.36 |
| mrms unburned | 31.56 | 0.28 | 8.38 | 819 | 0.016 | 1.07 |

The burn raises the peak by 4 to 6 % under the gauge and design rains, and
the volume by 7 to 14 %. Their intensities are 10 to 23 times the
conductivity of the soil (2.5 to 3.1 mm/h), so most of the rain runs off
burned or not. Under the MRMS rain, whose intensity is close to the
conductivity, the burn makes the difference: 2.75 times the peak and 3.6
times the volume. Nothing leaves across the other sides in any run.

The design peak, 10.52 m3/s (371 ft3/s), is 2.5 times the 2-year clear
water estimate of the WERT report (147 ft3/s, BAER protocol) and close to
its LA MODRAT peak of bulked flow (341 ft3/s), which holds sediment as
well as water. The unburned design peak, 9.95 m3/s, is 2.7 times the
report's prefire rational estimate (129 ft3/s, C = 0.3). The runoff of the
rocky basin in FLUME (rock outcrop takes no water, the soils are loam) is
higher than the runoff coefficients of those methods. These are
estimates by different methods for the same basin, not measurements.

What is exact: the water-balance residual is at most 6.4e-15 of the rain
in every run, and the rain held outside the basin equals the rain that
fell there (`las_flores_basin_rain` checks this to round-off on a
synthetic grid).

The numbers are what the runs give in double precision; no CTest pins
them.

**Limits.**

- Clear water only; no sediment, bulking or debris flow.
- Manning and canopy burn factors are 1, for want of a source; only the
  conductivity changes with the burn. The burned and unburned runs differ
  less than a burned and an unburned basin would.
- The factor 0.75 is the ratio of infiltration rates of the LA County
  method at the MRMS peak 15-minute intensity, applied to the Green-Ampt
  conductivity of each moderate or high severity cell, without the
  manual's fire factor (the severity map takes its place). At the peak gauge intensities (31 and 42 mm/h) the same
  formula gives 0.66 and 0.64, and at the design peak (57 mm/h) 0.62.
- Rock outcrop takes no water; the conductivity and deficit of a map unit
  are area-weighted means of its components. Coarse fragments lower the
  porosity but not the conductivity, which is that of the texture class
  (Rawls values, not site measurements).
- The rain falls on the basin only; flow from the slopes outside it, and
  the town below, are left out. Each February run covers 18:00 to 03:00
  UTC, not the whole storm.
- The 24-inch culvert at the road crossing is left out: the 3DEP bed
  shows no embankment there, the thalweg falls steadily through it.
- The debris basin below the crossing is outside the run domain; it
  serves only to find the basin.
- The Manning coefficients are values for overland flow (SWMM Table
  3-5). 95 % of the basin, its channels included, takes 0.40 (shrub);
  that sets how late and how flat the peak comes.
- Only the conductivity changes with the burn. Over a short storm much
  of the Green-Ampt loss comes from the suction term, which grows about
  as the square root of the conductivity, so a factor of 0.75 on the
  conductivity lowers the loss by less than 25 %.
- About 18 mm (EATC1) and 19 mm (DVLC1) fell in the 18 hours before the
  start of the February runs. The soil starting at field capacity stands
  for that rain.
- The gauge records are sparse (DVLC1 a median of 11 min between
  records, up to 86 min), so their peak intensities are lower bounds.
- MRMS holds a smaller burst than the gauges show (Rains above).


## CTest

| Test | What is checked |
| --- | --- |
| `las_flores_helpers` | texture classes, the Rawls table, the conductivity, suction and deficit (whole-soil porosity, rock as 0) of map unit 465340 worked by hand, peak intensities and hyetographs against closed forms, and the basin on a synthetic valley with a pit; needs numpy |
| `las_flores_basin_rain_setup`, `las_flores_basin_rain` | the rain on the basin only, on 20 x 20 cells of 10 m in four boxes on 2 ranks: the rain, intercepted and stored columns at every line, and the depth in the basin and at the cell its mirror would hold, against the closed form to 1000 machine epsilons |

The case itself needs the downloads and is not a CTest.

Failing runs. These one-line changes each make a test fail:

| Change | Tests that fail |
| --- | --- |
| the canopy lets the rain through while it fills (`FLUME_Interception.cpp`) | `las_flores_basin_rain` |
| `capacity.asc` written north row first | `las_flores_basin_rain` |
| D8 without the diagonal length; the basin of every cell that drains; no snap of the outlet | `las_flores_helpers` |
| conductivity off by 1e-4; rock not counted as 0; deficit without the 1/3-bar water, without the coarse fragments, or over the soil components only | `las_flores_helpers` |
| peak windows that end on a record left out | `las_flores_helpers` |

One change survives: the priority flood without raising a filled pit to
its spill level. It changes the drainage paths inside the pit, not the
basin.
