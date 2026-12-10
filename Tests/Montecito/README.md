# Montecito debris flows of 9 January 2018

## Purpose

On 9 January 2018 a burst of rain, up to 99 mm/h over 15 minutes, fell on
the front of the Santa Ynez Mountains above Montecito, California, three
weeks after the Thomas Fire burned it. Debris flows left the canyons and
ran more than 3 km down the alluvial fans to the ocean. They killed 23
people and damaged 408 homes. Kean et al. (2019b) mapped where the flows
went, how deep they ran and what they left behind, and released the maps
as a data set for testing runout models (Kean et al. 2019a).

Barnhart et al. (2021) ran three debris-flow models on that event: RAMMS
(Voellmy friction), FLO-2D (quadratic friction) and D-Claw. They split the
fans into three domains and scored each run against the mapped inundation
and the peak flow depths, with one combined number, Cm.

This case runs FLUME's debris-flow friction (`flume.friction.model =
quadratic` or `voellmy`, PF-08) on the same three domains, with the same
volumes, the same inflow method and the same score. It is a validation
against field data: the inundation and the depths were measured, not
computed.

| Item | Value |
| --- | --- |
| Domains | Montecito Creek; San Ysidro and Oak Creeks; Romero and Buena Vista Creeks. Each is the convex hull of its creeks' mapped inundation, grown by 100 m: 6.72, 6.11 and 7.83 km2 (Barnhart: 7.0, 5.7 and 5.6 km2) |
| Grid | 5 m cells in UTM zone 11N (EPSG 26911), NAVD88; each domain runs on the rectangle that holds it (469 x 1026, 378 x 838 and 666 x 774 cells) |
| Bed | the USGS 1 m bare-earth DEM of the post-event survey (CA_Montecito_2018, flown 11 Jan 2018), mean over each 5 m cell; the later CA_SoCal_Wildfires_B4_2018 DEM fills its gaps; empty cells (the sea) at -2 m. The mapped deposit is subtracted (below) |
| Inflows | one 40 m line across each channel where a basin of more than 0.5 km2 enters its domain, from a priority-flood drainage on the USGS 10 m DEM; basins less than 25 % burned at moderate or high severity, or reaching another domain, are left out. Two per domain; basins of 10.5, 8.1 and 5.9 km2 (Barnhart: 12.1, 8.7 and 7.7 km2) |
| Volumes | Barnhart's totals of water and sediment, split among a domain's inflows by the shares of the Gartner et al. (2014) emergency model (Eq. 3) |
| Hydrographs | a triangle per inflow, its peak by Rickenmann (1999, Eq. 1), Qp = 0.1 V^(5/6), at mid-duration, its duration 2 V / Qp, as Barnhart gave RAMMS and FLO-2D |
| Run | 7200 s, HLLC second order, CFL 0.45; water and debris leave on every side; peak depth from the flood maps (`flume.flood_maps = 1`) |

**Bed.** Barnhart's models ran on a 2015 survey before the event, which is
licensed and not public. The only public surveys of the fans are from after
it, with the deposits in place. The case takes the post-event DEM and
subtracts the deposit: an inverse-distance surface (power 2) through the
1,064 deposit-depth points of the data release (inundation and boundary
layers), 0 outside the mapped inundation. That surface holds 757,000 m3,
against about 680,000 m3 of sediment in Kean et al. (2019b). Run B without
the subtraction (`--no-deposit`) is below.

**Inflow shares.** Eq. 3 of Gartner et al. (2014) is ln V = 4.22 + 0.39
sqrt(i15) + 0.36 ln Bmh + 0.13 sqrt(R), with Bmh the area burned at
moderate or high severity (km2, from the BAER map) and R the basin relief
(m). The case uses only the ratios among the inflows of a domain, in which
the intensity term cancels. The Montecito intensities, 84 to 99 mm/h, lie
above the 72 mm/h the model was fitted to; the shares do not depend on
them.

**Runs.** Each domain has five decks (`prepare_montecito.py decks`):

| Run | Law | Values | Volume, m3 (M / SY / R) |
| --- | --- | --- | --- |
| A | Manning n = 0.027, clear water | | water only: 300,000 / 215,000 / 191,000 |
| B | quadratic | FLO-2D expert values (Barnhart Table 1): tau_y = 100 Pa, eta = 10 Pa s, K = 2290, n = 0.027; C = 0.435 / 0.588 / 0.425 | 531,000 / 522,000 / 332,000 |
| C | quadratic | FLO-2D best overall simulation of each domain (Table 2) | Table 2 Vt |
| D | Voellmy | RAMMS expert values: mu = 0.05, xi = 1000 m/s2 | as B |
| E | Voellmy | RAMMS best overall simulation of each domain (Table 2) | Table 2 Vt |

The quadratic runs give FLUME the water part (1 - C) of each hydrograph;
`flume.debris.concentration` bulks it back to the total. Yield stress and
viscosity are constants (beta = 0), as Table 2 gives them.

## Files

| File | What it is |
| --- | --- |
| `prepare_montecito.py` | writes the case from the downloaded files in three steps: `bed` (bed.tif, bed_post.tif, deposit.tif), `layout` (domains.geojson, basins.geojson, inflows.json) and `decks` (one folder per domain: bed.asc, case.inputs, run_A to run_E.inputs, a hydrograph file per inflow and run) |
| `montecito_lib.py` | the helpers: Rickenmann peak and triangle, water part, Gartner shares, drainage, deposit surface, and the scores of Barnhart et al. (2021) |
| `inputs_montecito` | the deck shared by every run; the case files come on the command line |
| `compare_montecito.py` | scores a run as Barnhart did and prints it beside Table 2 |
| `plot_montecito.py` | draws `Docs/sphinx_doc/figures/montecito.png` |
| `test_montecito.py` | unit tests of the helpers, no data |
| `MontecitoTests.cmake` | the CTest test |

## Data and acknowledgements

Nothing downloaded is redistributed in this repository. Download each file
from its provider (How to run).

| Data | Provider | Use | Terms |
| --- | --- | --- | --- |
| Debris-flow inundation and damage data from the 9 January 2018 Montecito debris-flow event (Kean et al. 2019a), file `GIS_9January2018_Montecito_Debris-Flow_Event.zip`, 2.0 GB | U.S. Geological Survey, https://doi.org/10.5066/P9JQJU0E | inundation polygons, peak-depth and deposit-depth points | public domain; the photographs of the release (not used) hold copyrighted items |
| 1 m DEM, projects CA_Montecito_2018 (tiles x25y382, x26y382, x27y382) and CA_SoCal_Wildfires_B4_2018 (x26y381, x27y381), 0.9 GB | U.S. Geological Survey, 3D Elevation Program, https://www.usgs.gov/3d-elevation-program | bed | public domain |
| 1/3 arc-second DEM, tile n35w120, 0.3 GB | U.S. Geological Survey, 3D Elevation Program | drainage above the fans | public domain |
| Soil burn severity, Thomas Fire 2017 (item thomas_soil_burn_severity) | USDA Forest Service, Burned Area Emergency Response, BAER Imagery Support Program (imagery.geoplatform.gov) | moderate and high severity area of each basin | CC BY 4.0 (data.gov) |

Papers, cited only:

- J. W. Kean, D. M. Staley, J. T. Lancaster, F. K. Rengers, B. J. Swanson,
  J. A. Coe, J. L. Hernandez, A. J. Sigman, K. E. Allstadt and D. N.
  Lindsay, Debris-flow inundation and damage data from the 9 January 2018
  Montecito debris-flow event, U.S. Geological Survey data release, 2019a,
  https://doi.org/10.5066/P9JQJU0E.
- J. W. Kean, D. M. Staley, J. T. Lancaster, F. K. Rengers, B. J. Swanson,
  J. A. Coe et al., Inundation, flow dynamics, and damage in the 9 January
  2018 Montecito debris-flow event, California, USA: Opportunities and
  challenges for post-wildfire risk assessment, *Geosphere* 15(4),
  1140-1163, 2019b, https://doi.org/10.1130/GES02048.1.
- K. R. Barnhart, R. P. Jones, D. L. George, B. W. McArdell, F. K. Rengers,
  D. M. Staley and J. W. Kean, Multi-model comparison of computed debris
  flow runout for the 9 January 2018 Montecito, California post-wildfire
  event, *J. Geophys. Res. Earth Surf.* 126, e2021JF006245, 2021,
  https://doi.org/10.1029/2021JF006245.
- J. E. Gartner, S. H. Cannon and P. M. Santi, Empirical models for
  predicting volumes of sediment deposited by debris flows and
  sediment-laden floods in the transverse ranges of southern California,
  *Eng. Geol.* 176, 45-56, 2014, https://doi.org/10.1016/j.enggeo.2014.04.008.
- D. Rickenmann, Empirical relationships for debris flows, *Nat. Hazards*
  19(1), 47-77, 1999, https://doi.org/10.1023/A:1008064220727.
- R. Barnes, C. Lehman and D. Mulla, Priority-flood: an optimal
  depression-filling and watershed-labeling algorithm for digital
  elevation models, *Computers & Geosciences* 62, 117-127, 2014.

We thank Jason Kean, Dennis Staley and their co-authors at the USGS and
the California Geological Survey for mapping the event and releasing the
data; Katherine Barnhart and her co-authors for the multi-model study this
case follows; the USGS 3D Elevation Program; and the USDA Forest Service
and its BAER teams.

## How to run

The case needs about 3.3 GB of downloads and Python with numpy, rasterio,
geopandas, pyogrio (with GDAL's OpenFileGDB driver, bundled in its wheels)
and shapely; matplotlib for the figure. With `<data>` a folder for the
downloads:

```bash
mkdir -p <data>/usgs_kean2019 <data>/dem_1m <data>/dem_10m <data>/sbs
curl -L -o <data>/usgs_kean2019/GIS_9January2018_Montecito_Debris-Flow_Event.zip \
    'https://www.sciencebase.gov/catalog/file/get/5c115fe6e4b034bf6a836bc2?f=__disk__68%2Fee%2F16%2F68ee1603cc6f51afdea39477945bec2f4b620df3'
unzip -d <data>/usgs_kean2019/extracted <data>/usgs_kean2019/GIS_9January2018_Montecito_Debris-Flow_Event.zip
for t in x25y382_CA_Montecito_2018 x26y382_CA_Montecito_2018 x27y382_CA_Montecito_2018; do
    curl -L -o <data>/dem_1m/USGS_one_meter_$t.tif \
        https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/1m/Projects/CA_Montecito_2018/TIFF/USGS_one_meter_$t.tif
done
for t in x26y381 x27y381; do
    curl -L -o <data>/dem_1m/USGS_one_meter_${t}_CA_SoCal_Wildfires_B4_2018.tif \
        https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/1m/Projects/CA_SoCal_Wildfires_B4_2018/TIFF/USGS_one_meter_${t}_CA_SoCal_Wildfires_B4_2018.tif
done
curl -L -o <data>/dem_10m/USGS_13_n35w120.tif \
    https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/13/TIFF/current/n35w120/USGS_13_n35w120.tif
curl -L -o <data>/sbs/sbs_thomas_10m.tif 'https://imagery.geoplatform.gov/iipp/rest/services/Fire_Aviation/USFS_EDW_BAER_SoilBurnSeverityClassification/ImageServer/exportImage?bbox=254000,3810500,264000,3822000&bboxSR=26911&imageSR=26911&size=1000,1150&format=tiff&pixelType=U8&interpolation=RSP_NearestNeighbor&mosaicRule=%7B%22mosaicMethod%22%3A%22esriMosaicLockRaster%22%2C%22lockRasterIds%22%3A%5B3248%5D%7D&renderingRule=%7B%22rasterFunction%22%3A%22None%22%7D&f=image'
```

The last call exports the Thomas Fire map alone (raster 3248) at 10 m, with
its raw classes (1 unburned, 2 low, 3 moderate, 4 high).

Then, with `<repo>` the repository, `<case>` an output folder and
`<build>` an MPI build in double precision (the grid is on UTM
coordinates):

```bash
python3 <repo>/Tests/Montecito/prepare_montecito.py bed --data <data> --out <case>
python3 <repo>/Tests/Montecito/prepare_montecito.py layout --data <data> --out <case>
python3 <repo>/Tests/Montecito/prepare_montecito.py decks --data <data> --out <case>
```

Each run, from an empty folder:

```bash
mpiexec -n 6 <build>/flume <repo>/Tests/Montecito/inputs_montecito \
    FILE=<case>/Montecito/case.inputs FILE=<case>/Montecito/run_B.inputs
python3 <repo>/Tests/Montecito/compare_montecito.py --case <case> --data <data> \
    --domain Montecito --run . --label B
```

A run of 2 h takes 10 to 20 min on 6 ranks of an Apple M-series laptop in
Release. `decks --no-deposit`, `--upstream-inflows --line-length 80` and
`--peak-factor <f>` write the variants of the last section in folders of
their own.

## Expected Results

The scores of Barnhart et al. (2021): a cell is inundated where the peak
depth is above 0.5 m. Omega_Tm = (FP + FN) / (TP + FP + FN) is 1 minus the
threat score. Delta_o and Delta_u sum the depths the model gives above and
below the observed ones at the peak-depth points (227, 145 and 263 here;
Barnhart: 223, 143 and 258). Lower is better for all of them.

**Two points of the paper do not agree with each other**, so the script
prints both readings:

- Eq. 8 and the text weight the inundation and the depths equally:
  Cm = (2 Omega_Tm + Delta_o + Delta_u) / 4. The 18 values of Cm in
  Table 2 instead all follow Cm = 0.5 Omega_Tm + 0.125 (Delta_o + Delta_u),
  to within 0.0007; Eq. 8 on the table's own columns gives 0.05 to 0.10
  more. `Cm Tab 2` below uses the weights of the table and is the one to
  compare with it.
- The text divides Delta_o and Delta_u by the sum of all residuals, which
  would make them add to 1; the rows of Table 2 do not. The case divides
  them by the sum of the observed depths (`montecito_lib.depth_deltas`).
  This is our reading.

Scores after 2 h, with Barnhart's best overall simulation of each domain
(Table 2) below each block. The Barnhart rows come from samples of
hundreds of runs over volume and flow properties; runs B and D take the
expert values, C and E the values of Barnhart's best runs.

| Domain | Run | Omega_Tm | Delta_o | Delta_u | Cm Eq. 8 | Cm Tab 2 | Threat score |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Montecito | B | 0.395 | 0.473 | 0.122 | 0.346 | **0.272** | **0.605** |
| | C | 0.396 | 0.445 | 0.122 | 0.340 | **0.269** | **0.604** |
| | E | 0.401 | 0.487 | 0.110 | 0.350 | **0.275** | **0.599** |
| | RAMMS best | 0.482 | 0.252 | 0.202 | 0.354 | 0.298 | 0.518 |
| | FLO-2D best | 0.418 | 0.317 | 0.209 | 0.341 | 0.275 | 0.582 |
| | D-Claw best | 0.461 | 0.138 | 0.317 | 0.344 | 0.288 | 0.539 |
| San Ysidro | B | 0.383 | 0.923 | 0.051 | 0.435 | **0.313** | **0.617** |
| | C | 0.451 | 0.489 | 0.145 | 0.384 | **0.305** | **0.549** |
| | E | 0.534 | 0.375 | 0.309 | 0.438 | 0.353 | 0.466 |
| | RAMMS best | 0.514 | 0.299 | 0.396 | 0.431 | 0.344 | 0.486 |
| | FLO-2D best | 0.526 | 0.516 | 0.249 | 0.454 | 0.359 | 0.474 |
| | D-Claw best | 0.487 | 0.281 | 0.382 | 0.409 | 0.327 | 0.513 |
| Romero | B | 0.568 | 0.562 | 0.219 | 0.479 | **0.382** | **0.432** |
| | C | 0.575 | 0.355 | 0.295 | 0.450 | **0.369** | **0.425** |
| | E | 0.620 | 0.448 | 0.259 | 0.487 | 0.398 | 0.380 |
| | RAMMS best | 0.639 | 0.331 | 0.424 | 0.508 | 0.414 | 0.361 |
| | FLO-2D best | 0.615 | 0.312 | 0.470 | 0.503 | 0.405 | 0.385 |
| | D-Claw best | 0.614 | 0.313 | 0.398 | 0.485 | 0.396 | 0.386 |

Bold: equal to or better than the best of the three models in Barnhart's
Table 2.

RUNS_A_D_PLACEHOLDER

The threat score of FLUME is above the best of the three models in 7 of
the 9 runs of B, C and E. Its Delta_o is the largest: the model runs
deeper than observed. On the Table 2 weights FLUME's best run is below
the best Cm of each domain (0.269 against 0.275, 0.305 against 0.327,
0.369 against 0.396). On Eq. 8 it is above it in all three. Mass is kept:
the water-balance residual of every run is below 1e-9 m3.

**Where the depths run high.** On the Montecito domain (run B) the
water surface of the model is within 0.2 m of the observed one (DEM plus
observed depth) on the lower fan, and 1.8 m above it in the kilometre
below the canyon mouth (26 points). Four variants of run B:

| Run B variant | Water surface, top km, mean / median, m | Cm Tab 2 | Threat score |
| --- | --- | --- | --- |
| as above | +1.83 / +1.58 | 0.272 | 0.605 |
| bed without the deposit subtraction | +2.07 / +1.74 | 0.275 | 0.597 |
| inflow lines 200 m up the canyon, 80 m long | +1.75 / +1.51 | 0.268 | 0.609 |
| Rickenmann peak times 0.5 (duration times 2) | +1.18 / +0.94 | 0.254 | 0.628 |
| Rickenmann peak times 0.25 (duration times 4) | +0.40 / +0.06 | 0.248 | 0.627 |

Neither the deposit nor where the inflow enters explains the excess; the
peak of the inflow does. The Rickenmann triangle puts each basin's volume
through in about 3 minutes (4,500 m3/s on Montecito Creek); the flows
took about 20 minutes to cross the fans (Kean et al. 2019b). The peak
factor is a sensitivity test, not Barnhart's method; the main table
keeps the Rickenmann peak.

These numbers are what the runs give in double precision; no CTest pins
them.

**Limits.**

- Barnhart's 2015 pre-event bed is licensed; this case runs on the
  post-event bed less an interpolated deposit, which is not the same
  surface.
- The inflow points are found from the drainage; Barnhart's are shown
  only in their Fig. 1b, with no coordinates. The source basins found are
  13 to 23 % smaller than theirs.
- The Gartner shares rest on a model fitted to intensities below those of
  this storm (the ratios do not use the intensity).
- Buildings are not in the bed, as in Barnhart et al. (2021).
- The concentration is fixed per domain; the flow does not deposit or
  erode, and the friction law acts on water pressure and inertia
  (`Docs/sphinx_doc/theory/SourceTerms.rst`, debris-flow friction).
- The two readings of Barnhart's scores above are open questions to the
  authors.

## CTest

| Test | What is checked |
| --- | --- |
| `montecito_helpers` | `test_montecito.py`: the Rickenmann peak (0.1 V^(5/6)) and the triangle's volume, also at a quarter peak; the water part and its bulking back; the Gartner shares; the confusion counts on a grid with cells outside the scored area; Omega_Tm, Delta_o and Delta_u by hand; Cm by Eq. 8 and with the Table 2 weights against four rows of Table 2 (to 8e-4); the drainage of a walled valley with and without a pit, and a cell that reaches its outlet only on a diagonal; the deposit surface (exact at the points, 0 outside). Needs numpy; not registered without it |

The case needs the downloads and is not a CTest.

Failing runs. These one-line changes each make `montecito_helpers` fail:

| Change | Check that fails |
| --- | --- |
| Rickenmann exponent 4/5 or constant 0.135; peak at 0.4 of the duration; duration V / Qp | peak, triangle |
| the water part not times 1 - C | water part |
| Gartner coefficient 0.39 for 0.36; relief without the square root | shares |
| threshold inclusive; unscored cells counted as observed or as simulated | confusion |
| a sign in Omega_T | Omega |
| Delta_o and Delta_u by the sum of the residuals | deltas |
| the factor 2 of Eq. 8 dropped; Delta_o not capped (Eq. 8 or Table 2); Eq. 8 weights in `cm_table2` | Cm |
| the peak factor ignored | quarter peak |
| a cell taken twice; no diagonal neighbours; accumulation adding 1 per donor, not its total; catchment one cell deep | drainage |
| the deposit surface not exact at a point, or not 0 outside the mask | deposit surface |

One change survives: the priority flood without raising a pit to its
spill level. It changes the paths inside a pit, not which cells drain to
an outlet.
