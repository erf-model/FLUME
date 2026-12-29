# Three storms in a Brooklyn basin, against FloodNet sensors

## Purpose

A validation of FLUME against measured street flooding. The case follows
S. Annis, M. G. Badas and G. Mascaro (2026), Increasing the fidelity of
hyperlocal simulations of urban pluvial flooding through street flooding
observations, *Advances in Water Resources* 209, 105223,
<https://doi.org/10.1016/j.advwatres.2026.105223>. It runs their validation
basin (0.8 km2 around 4th Avenue in Gowanus, Brooklyn) from the files they
published, under the three storms of the paper, and compares the depth at
the two FloodNet sensors of the basin with the measurements.

| Storm | Start of the run (EDT) | Rain at the gauge in 18 h |
| --- | --- | --- |
| Ophelia | 29 September 2023, 00:00 | 175.4 mm |
| Henri | 21 August 2021, 17:00 | 142.0 mm |
| Ida | 1 September 2021, 17:00 | 166.7 mm |

Ida is also run with MRMS radar rain, beside what NOAA's FLASH showed over
the basin ("Ida with radar rain, beside FLASH" below).

The sewer is treated in the three ways of the paper:

| `sewer` | In the paper | What it does |
| --- | --- | --- |
| `none` | No-SW | No sewer: all the net rain runs over the surface. |
| `design` | Sim-SW | 44 mm/h, the design storm of the sewer, is taken from the rain of every cell after the roofs have shed, as in the authors' script. This leaves 78.4 mm of Ophelia. Taken from the gauge rain before the roofs shed (Eq. 2 of the paper as written) it would leave 37.7 mm. |
| `inlets` | Out-SW | A sink at each of the 185 stormwater inlets, `Q = k u A Fr^a` with `A` = 0.4 m2, `a` = -0.816 and the paper's calibrated `k` = 0.226 (`flume.drains`, type `approach_flow`). |

What is the same as in the paper: the terrain, the buildings, the
roughness, the land cover, the leaf area, the basin outline, the inlet
positions and the gauge record are the authors' files; first order in
space; a dry start; walls on the north, east and south sides and an open
west side; rain on the basin only; roofs that shed their rain onto the
cells around them; 18 h of run.

What differs:

- **Cells of 2 m, not 1 m.** The files are on cells of 1 m and are
  averaged (below). `prepare_brooklyn.py ... 1` writes the case on 1 m.
- **The solver.** FLUME, not LISFLOOD-FP 8.1. No constant of the paper is
  calibrated again: `k` is the paper's.
- **Buildings are raised beds** of 10 m, not cells left out of the grid.
- **Infiltration.** Green-Ampt runs inside FLUME on the pervious cells, so
  water that flows onto them infiltrates too. The authors' script takes
  the loss from the rain of each cell before the flood run. The soil
  constants are those of their script (suction head 107.65 mm, moisture
  deficit 0.25, conductivity 3.6 mm/h); its initial infiltrated depth of
  0.1 m is not used.
- **Interception.** The canopy store (0.2 mm times the leaf area index of
  2) fills from the first rain. In the authors' script a share of the rain
  passes through the canopy while the store fills.
- **Inlet law.** The rate is Eq. 3 of the paper. The authors' solver file
  applies it for Froude numbers between 0.01 and 10 only; FLUME applies it
  at every Froude number, so it also drains deep, slow water (at 0.5 m and
  0.001 to 0.02 m/s, 48 to 84 L/s for each inlet, where the authors' file
  takes none). FLUME takes the momentum of the removed water with it; the
  authors' file leaves the discharge of the cell unchanged.

## Files

| File | What it is |
| --- | --- |
| `prepare_brooklyn.py` | Writes one case from the downloaded files: `bed.asc`, `buildings.asc`, `manning.asc`, `conductivity.asc`, `capacity.asc`, `rain/` (an index and one grid of rates for each depth of the gauge record), `inlets.txt`, `brooklyn.inputs` and `case.txt`. Arguments: the data directory, the case directory, the storm, the sewer and the cell size (2 or 1 m). With `--rain DIR` the rain is that of the grids `tools/prepare_rain.py` wrote into DIR, not the gauge record. `--gauge-label end` puts each gauge depth in the 5 min before its time; the default, `start`, in the 5 min after, as in the authors' file. `basin.asc` marks the cells of the basin. Needs numpy, scipy, rasterio, pyshp and pyproj. |
| `inputs_brooklyn` | The deck: first order, gridded rain, Green-Ampt, an open west side, flood maps, the log every 200 steps. |
| `compare_brooklyn.py` | Reads the gauge files of one or more runs and the FloodNet events. Prints the metrics of Appendix B of the paper, over the 18 h and over the event alone, and the water balance in mm over the basin. Draws the hydrographs. Fails if a run stopped before 18 h. Needs numpy and matplotlib. |
| `plot_ida.py` | Ida: the rain of one or two runs, FLASH's unit flow (the table of `tools/read_flash.py`), the depth at sensor 8 and the map of the largest depth in one figure. Prints the times and the flooded areas. Needs numpy and matplotlib. |
| `test_brooklyn.py`, `BrooklynTests.cmake` | The checks of these scripts on made files, and their CTest `brooklyn_helpers`. |

### How the case is built

- **Grid.** UTM zone 18N. The authors' terrain is 1542 x 1174 cells of 1 m
  from (585614.4639, 4502684.5126); the run is on 771 x 587 cells of 2 m.
- **Buildings.** The NODATA cells of the authors' terrain (324921 m2, all
  inside the basin). A cell of 2 m is a building when more than half of it
  is: 314160 m2 on the grid. No inlet and no sensor falls on a building
  cell. On 1 m the open cells are one joined area. On 2 m the buildings
  cut off 55 small groups of open cells, 500 m2 together. They take 0.6 mm
  of the 174.1 mm of Ophelia (0.3 %), which cannot leave them, and show as
  deep cells in the flood maps.
- **Bed and roughness.** The mean of the open 1 m cells of each cell. The
  bed under a building is that of the nearest open cell. Manning n is
  0.013, 0.05, 0.1 or 0.2 in the authors' file.
- **Basin.** The 1 m cells whose centre is inside `Bacino.shp`:
  828439 m2, of which 503518 m2 are open. The paper gives 503,518 open
  cells.
- **Rain.** The 5 min depths of the gauge BKNYRD, the same over the basin
  and zero outside it. As in the authors' `NetP_1_Buildings.py`, a
  building is a group of roof cells joined by their sides, and its rain
  goes in equal shares to the open cells that touch it by a side. This is
  done on 1 m. The 2 m rate is the mean of the four; what then lies on a
  2 m building cell goes to the nearest open cell; this step keeps the
  volume. The rain on the basin is 0.8 % less than the gauge depth: a roof
  at the outline sheds part of its rain onto cells outside the basin, where
  the rain is zero, as in the authors' script. On 2 m, 0.06 mm more lands
  on cells outside the basin. The record stamped with the start time is
  used for the first 5 min; the authors' script starts with 5 min of no
  rain. This adds 0.47 mm to Ophelia and nothing to Henri or Ida. One
  grid is written for each distinct depth of the record (about 80), and
  the index holds each for 5 min.
- **Soil and canopy.** Conductivity 3.6 mm/h on the classes grass and bare
  soil or tree pit of `LC_Basin_Infiltration.tif` (25197 m2 in the basin);
  canopy store 0.4 mm where `LAI_StudyBasin.tif` is 2 (223581 m2, 0.108 mm
  over the basin). Both are means of the four 1 m cells.
- **Inlets.** The 185 points of `NY_VB.bci`, at their positions.
- **Gauges.** `sensor7` is FloodNet's 4th Av / Garfield Pl and `sensor8`
  is Carroll St / 4th Av. The numbers 7 and 8 are read from Figure 1d of
  the paper and from the peaks of its Figure 11, not from a table.
- **Times.** The gauge record is in EDT, the FloodNet events in GMT.
  Ophelia starts at 00:00 as in the paper. For Henri and Ida the paper
  gives the day; 17:00 is read from the axes of its figures.

## Data and acknowledgements

Nothing is redistributed in the repository. The user downloads two sets of
files, read here on 28 November 2026, and for Ida with radar rain the NOAA
files of the third row. The last row was read to learn whether sensor 7
reported; no run uses it. Both were read on 28 December 2026.

| Data | Source | Terms, as read on that day |
| --- | --- | --- |
| Terrain with buildings, Manning grid, inlet positions (`LISFLOOD_FP_Setup_Annis_et_al_2025.zip`, 127 MB); land cover, leaf area, building raster, basin outline and the rain record of the gauge BKNYRD (`Data_NP_VB/`, 37 MB) | G. Mascaro, *Codes and data for urban flood simulations*, HydroShare, <https://doi.org/10.4211/hs.6cf42a4b61404099a3732147689f54b6>. The record of Annis, Badas and Mascaro (2026), funded by the U.S. National Science Foundation, award 2435015 | Creative Commons Attribution 4.0 (CC BY 4.0) |
| Depth profiles of the flood events of the two sensors | FloodNet (New York University, City University of New York and the City of New York; published by the Department of Environmental Protection), *Street Flooding Events Measured by FloodNet Sensors*, NYC Open Data, <https://data.cityofnewyork.us/d/aq7i-eu5q>; positions from *FloodNet: Sensor Deployment Metadata*, <https://data.cityofnewyork.us/d/kb2e-tjy3> | NYC Open Data terms of use. The records name no licence, so no row is committed. The data description asks users to cite the FloodNet publication it names |
| Radar rain (`PrecipRate`) and the FLASH files over the basin, 1 and 2 September 2021 | NOAA National Severe Storms Laboratory, Multi-Radar Multi-Sensor (MRMS) and FLASH (developed with the University of Oklahoma; Flamig et al. 2020, <https://doi.org/10.5194/gmd-13-4943-2020>), from the NOAA Open Data Dissemination program, <https://registry.opendata.aws/noaa-mrms-pds> | open data; NOAA asks for attribution and that no endorsement by NOAA be implied |
| Raw sensor readings, October 2020 to October 2022 | P. Challagonda, C. Mydlarz, E. Henaff, A. Silverman, T. Brain and J. Khan (2022), *FloodSense street sign mounted flood depth sensor*, v2.0, Zenodo, <https://zenodo.org/records/7245376> | CC BY 4.0 |

The authors built their files from public data, named in the paper: lidar
terrain from the NOAA Office for Coastal Management, land cover and
building footprints of the City of New York, catch basins of the New York
City Department of Environmental Protection, the street tree census of NYC
Parks, and 5 min rain of the New York State Mesonet (gauge BKNYRD).

Thanks to S. Annis, M. G. Badas and G. Mascaro for
publishing the complete set-up of their study under an open licence; this
case could not have been built without it. Thanks to the New York State
Mesonet for the rain record, and to the FloodNet team and the Department of
Environmental Protection for their open street-flood measurements, and to
the authors of the raw FloodNet export. Thanks to the NOAA National Severe
Storms Laboratory and the University of Oklahoma for MRMS and FLASH, and to
the NOAA Open Data Dissemination program for keeping them open. Thanks
also to the agencies above for the public data under the authors' files.

Two positions and the peak depths of the events are quoted in this README.
The scripts `NetP_*.py` and the solver file `fv1.cpp` of the record were
read to follow the authors' method; none of their code is used.

## How to run

Download from the HydroShare record the folder `Data_NP_VB` and the file
`LISFLOOD_FP_Setup_Annis_et_al_2025.zip` into one directory (`data` below)
and unpack the zip there. Save the events of the two sensors from NYC Open
Data as a CSV file (`events.csv` below): the rows of
<https://data.cityofnewyork.us/d/aq7i-eu5q> whose `sensor_id` is
`BK-carroll-st-4th-av-0ery00` or `BK-4th-av-garfield-pl-0erv80`, with all
columns.

Then, from an empty directory, with a stand-alone MPI build:

```bash
python3 <repo>/Tests/Brooklyn/prepare_brooklyn.py $PWD/data $PWD/ophelia_inlets ophelia inlets
```

```bash
mkdir run_ophelia_inlets && cd run_ophelia_inlets && mpiexec -n 6 <build>/flume <repo>/Tests/Brooklyn/inputs_brooklyn FILE=../ophelia_inlets/brooklyn.inputs && cd ..
```

```bash
python3 <repo>/Tests/Brooklyn/compare_brooklyn.py events.csv brooklyn.png ophelia_inlets:run_ophelia_inlets
```

The build must be in double precision: the positions of the inlets and
the gauges are UTM coordinates of 4.5e6 m.

The other cases are built the same way (`henri inlets`, `ida inlets`,
`ophelia none`, `ophelia design`); `compare_brooklyn.py` takes any number
of `<case>:<run>` pairs. The generated inputs hold the absolute paths of
the case directory: run `prepare_brooklyn.py` again if it moves.

Ida with radar rain needs GDAL (`tools/README.md`). The rain covers the
grid of the terrain, on whole-metre rain cells, from the start of the storm:

```bash
python3 <repo>/tools/prepare_rain.py --crs EPSG:26918 --lower 585614.4639 4502684.5126 --cells 1542 1174 --cell 1 --rain-cell 10 --start 2021-09-01T21:00 --end 2021-09-02T08:20 --product PrecipRate --data mrms --download --out radar
```

```bash
python3 <repo>/Tests/Brooklyn/prepare_brooklyn.py $PWD/data $PWD/ida_radar ida inlets --rain radar
```

```bash
python3 <repo>/tools/read_flash.py --box -73.99 40.67 -73.97 40.68 --start 2021-09-01T21:00 --end 2021-09-02T07:00 --data flash --download --out flash.csv --products CREST_UNITQ SAC_UNITQ HP_UNITQ ARI01H ARI03H FFG01H
```

```bash
python3 <repo>/Tests/Brooklyn/prepare_brooklyn.py $PWD/data $PWD/ida_gauge ida inlets --gauge-label end
```

The radar files are 224 MB and those of FLASH 375 MB. The box is that of the
two FLASH cells with 98 % of the basin.

```bash
mkdir run_ida_radar && cd run_ida_radar && mpiexec -n 4 <build>/flume <repo>/Tests/Brooklyn/inputs_brooklyn FILE=../ida_radar/brooklyn.inputs flume.max_grid_size=200 && cd ..
```

```bash
mkdir run_ida_gauge && cd run_ida_gauge && mpiexec -n 4 <build>/flume <repo>/Tests/Brooklyn/inputs_brooklyn FILE=../ida_gauge/brooklyn.inputs flume.max_grid_size=200 && cd ..
```

```bash
python3 <repo>/Tests/Brooklyn/compare_brooklyn.py events.csv ida.png ida_radar:run_ida_radar:"radar rain" ida_gauge:run_ida_gauge:"gauge rain"
```

```bash
python3 <repo>/Tests/Brooklyn/plot_ida.py events.csv flash.csv brooklyn_ida.png ida_radar:run_ida_radar:"radar rain" ida_gauge:run_ida_gauge:"gauge rain"
```

Each run of the three storms takes 549000 to 705000 steps and 70 to 105 min on 6 ranks (Apple
clang, macOS arm64, Release, with another job on four of the twelve cores).
The time step falls from a few seconds to between 0.084 and 0.091 s and
stays there to the end. It is set by the deepest ponds, not by the
streets: still water 3.1 to 3.6 m deep in hollows gives a wave speed of
5.5 to 5.9 m/s on 2 m cells at the CFL number 0.5. The largest speed of
the water itself is about 2 m/s. On 1 m cells the case was started and stopped after 666 s of the
storm; no 1 m run has been completed.

## Expected Results

From the runs of 28 November 2026 (FLUME at 7cd81c6, cells of 2 m).

![The Brooklyn runs against the sensors](../../Docs/sphinx_doc/figures/brooklyn.png)

The figure: the depth at the sensors, measured (grey) and simulated. The
measured depth is 0 outside the flood events of the FloodNet table.

Metrics of Appendix B of the paper, on steps of 1 min over the 18 h: the
correlation CC, the root mean square error RMSE, the mean bias MBE, and the
errors of the largest depth and of its time (simulated less measured).
The zeros between the events are part of the series. Over the minutes of
the events alone (a measured depth above 0; also printed by the script), the
four rows with the inlets have CC 0.54, 0.42, 0.12 and 0.70 and MBE from
-0.22 to -0.04 m. The gauge depths are held from their time on, as in the
paper (`--gauge-label start`); "Ida with radar rain" below gives Ida with
them 5 min earlier.

| Storm | Sewer | Sensor | Measured peak, m | FLUME peak, m | CC | RMSE, m | MBE, m | Peak error, m | Peak time error, min |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Ophelia | none | 7 | 0.42 | 0.67 | 0.55 | 0.335 | +0.310 | +0.25 | -3 |
| Ophelia | none | 8 | 0.91 | 1.05 | 0.47 | 0.659 | +0.618 | +0.14 | -5 |
| Ophelia | design | 7 | 0.42 | 0.55 | 0.43 | 0.236 | +0.180 | +0.14 | +17 |
| Ophelia | design | 8 | 0.91 | 0.94 | 0.39 | 0.515 | +0.422 | +0.03 | +15 |
| **Ophelia** | **inlets** | **7** | **0.42** | **0.33** | **0.86** | **0.057** | **+0.034** | **-0.08** | **+17** |
| **Ophelia** | **inlets** | **8** | **0.91** | **0.72** | **0.88** | **0.112** | **-0.016** | **-0.20** | **+15** |
| **Henri** | **inlets** | **8** | **0.73** | **0.62** | **0.60** | **0.127** | **-0.014** | **-0.11** | **+155** |
| **Ida** | **inlets** | **8** | **0.90** | **0.81** | **0.94** | **0.072** | **+0.001** | **-0.09** | **+7** |

For this basin with the inlets the paper reports CC from 0.54 to 0.98, RMSE
from 0.04 to 0.15 m, MBE from -0.003 to -0.002 m, peak errors from -0.35 to
-0.09 m and peak time errors from 5 to 140 min.

Water over the basin (828439 m2) at 18 h, in mm. Every run closes its
balance to less than 1e-9 m3. The last column is Table 3 of the paper.

| Storm | Sewer | Rain | Intercepted | Infiltrated | Inlets | Out west | On the surface | Inlets, paper |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Ophelia | none | 174.1 | 0.1 | 3.1 | - | 113.0 | 57.8 | - |
| Ophelia | design | 78.4 | 0.1 | 1.8 | - | 35.3 | 41.2 | - |
| Ophelia | inlets | 174.1 | 0.1 | 3.1 | 117.6 | 3.7 | 49.6 | 121 |
| Henri | inlets | 140.9 | 0.1 | 2.4 | 92.9 | 1.6 | 43.9 | 97 |
| Ida | inlets | 165.4 | 0.1 | 2.5 | 107.5 | 6.5 | 48.8 | 111 |

The rain less the two losses is 170.9, 138.4 and 162.8 mm for Ophelia,
Henri and Ida; the paper's net rain is 172, 140 and 164 mm. The gauge
depth less the two losses is 172.2, 139.5 and 164.1 mm.

Sensor 7 has no measurement for Henri or Ida. The deployment metadata give
15 July 2021 as its date of installation (the raw export 5 October 2020), but FloodNet's export of raw
readings (October 2020 to October 2022, below) has none from it before
7 October 2021, while sensor 8 reported through both storms. No event in the
table is therefore not a dry street. The paper compares sensor 8 alone for
these two storms, and so does the table above. FLUME gives 0.23 m (Henri)
and 0.43 m (Ida) at sensor 7, which nothing here can check.

What the runs show:

- **The order of the paper holds.** Without a sewer the depth at both
  sensors is far above the measurement before, during and after the event
  (bias +0.31 and +0.62 m). Taking the design storm from the rain lowers it
  and leaves water standing for hours (bias +0.18 and +0.42 m). With the
  inlets the depth rises and falls with the measurement (bias within
  0.04 m, CC 0.86 to 0.94 for Ophelia and Ida).
- **The peaks with the inlets are low**, by 0.08 to 0.20 m, as in the
  paper, and 7 to 17 min late for Ophelia and Ida.
- **Henri has two measured events and FLUME gives one.** The sensor
  recorded 0.73 m near hour 4.8 and 0.68 m near hour 7.4. FLUME gives
  0.15 m and 0.62 m. The peak error and the peak time error of the table
  compare FLUME's second peak with the measured first one. By half hours the
  gauge gives 24, 31, 39 and 36 mm/h around the first event and 51 and
  45 mm/h before the second. The rain is that of one gauge, used over the
  whole basin.
- **The inlets take 3 to 4 mm less than in the paper** in each storm, of
  93 to 118 mm.
- **Sensor 7 keeps 0.04 m of water** all through the Ophelia run with the
  inlets. This comes from the 2 m cells: the sensor's 1 m cell is at
  5.677 m and is not in a hollow, and the mean of its 2 m cell is 5.637 m
  because the cell takes in a gutter one 1 m cell wide. The 0.04 m is the
  whole of the bias of +0.034 m there.
- **A second peak at hour 13** of Ophelia (0.27 m at sensor 8 with the
  inlets) follows the rain of that hour, 20.6 mm at the gauge. The
  FloodNet table holds no event of either sensor then.
- **The paper reports the same two differences** for its own run with the
  inlets: the first peak of Henri is not reproduced, and a second, minor
  peak of Ophelia is simulated and was not observed. The authors give the
  rain gauge, 3 km from the basin, as the most plausible cause.
- **Where the water is at 18 h.** Of the 49.6 mm left on the surface in the
  Ophelia run with the inlets, 84 % is deeper than 0.3 m and 47 % deeper
  than 1 m, mostly in hollows between buildings; 22 % lies outside the
  basin outline, most of it towards the west side.
- **What the drained totals show, and what they do not.** 145 of the 185
  inlets never see more than 0.15 m of water and take 64 % of the drained
  volume. In such shallow flow the law asks for more than passes through
  the inlet's cell, so the volume taken depends on what reaches the cell,
  a strip of 2 m here and of 1 m in the paper, and less on `k`. Totals
  close to the paper's are therefore weak evidence that `k` carries over
  to another solver or cell size.

How far the numbers hold. The runs are on 2 m and the paper's on 1 m; the
effect of the cell size on these depths has not been measured here. `k`
was calibrated by the authors for their solver on their larger basin
during Ophelia; this basin is the one they validate on, and Henri and Ida
are storms it was not calibrated on. Two sensors and three storms are
a small sample. The peak depths at the two sensors, the event times and
the metrics above are the only measurements used.

## Ida with radar rain, beside FLASH

NOAA's FLASH (Flooded Locations and Simulated Hydrographs) runs every ten
minutes over the conterminous US on cells of about 1 km, with MRMS radar
rain. It says where a flash flood is likely, not how deep a street is.
FLUME can take the same radar rain onto the streets of one basin. This part
sets the two beside each other for Hurricane Ida. FLUME adds the street to
FLASH; it does not replace it, and the two are not scored against each
other.

The rules were written before the runs: one run with the radar rain and one
with the gauge rain on the same solver build, so that the rain is the only
difference; the paper's `k`; no scaling of the radar rain to the gauge; no
second radar product; no FLASH threshold chosen after the values were seen.
Two things were changed after the first scores were seen, both from a review:

- **The gauge run was made again with each depth 5 min earlier.** The first
  one held each depth over the 5 min after its time, as the authors' rain
  file does. The New York State Mesonet describes a 5 min value as that of
  the 5 min before its time. At the site of the gauge the record and the
  2 min radar rain agree better that way (correlation 0.87, against 0.67).
  `prepare_brooklyn.py --gauge-label end` does this. Both runs are below.
- **FLASH is read in two cells, not six.** The highest of the six cells that
  touch the grid of the terrain came from cells with 1 % of the basin. The
  two cells used here hold 98 % of it.

The rain and the case:

- **Rain.** MRMS `PrecipRate`, radar only, every 2 min, from 21:00 UTC on
  1 September to 08:20 UTC on 2 September 2021, on rain cells of 10 m. The
  bucket has no file of 08:24 and 10:24 UTC. The radar shows no rain around
  the basin after 06:06 UTC, and the last rain of the gauge is at 05:20 UTC,
  so the files stop before the gap.
- **Volume.** 167.6 mm on the basin before the roofs shed, 166.2 mm on the
  2 m grid. The gauge has 166.7 mm and 165.4 mm.
- **Everything else** is the case `ida inlets` above.

![Ida: rain, FLASH, street depth and the largest depth](../../Docs/sphinx_doc/figures/brooklyn_ida.png)

Depth at sensor 8, runs of 28 and 29 December 2026. The measured peak is
0.90 m. "Event" is the 104 min with a measured depth above 0:

| Rain | Peak, m | Peak error, m | Peak time error, min | CC, 18 h | RMSE, 18 h, m | MBE, 18 h, m | CC, event | RMSE, event, m | MBE, event, m |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| **radar** | **0.73** | **-0.17** | **+17** | **0.97** | **0.054** | **-0.000** | **0.95** | **0.150** | **-0.039** |
| gauge, label at the end of its 5 min | 0.81 | -0.09 | +2 | 0.97 | 0.055 | +0.001 | 0.91 | 0.146 | -0.026 |
| gauge, label at the start, as in the paper | 0.81 | -0.09 | +7 | 0.94 | 0.072 | +0.001 | 0.70 | 0.188 | -0.043 |

Sensor 7 has no measurement (above). Its largest simulated depth is 0.35 m
with the radar rain and 0.43 m with the gauge rain.

Times at sensor 8 (EDT; gauge with its label at the end). The sensor
reported about every 5 min. The measured times are read from straight lines
between its readings: it had 0 m at 21:27 and 0.46 m at 21:32. No reading
came between 21:38 and 21:48, so the measured peak is known only to within
several minutes:

| | Above 0.15 m | Above 0.3 m | Above 0.5 m | Peak | Below 0.15 m |
| --- | --- | --- | --- | --- | --- |
| measured | 21:29 | 21:31 | 21:34 | 21:48 | 23:04 |
| radar rain | 21:25 | 21:29 | 21:35 | 22:06 | 23:20 |
| gauge rain | 21:27 | 21:30 | 21:34 | 21:50 | 23:22 |

What FLASH held in the two cells with the basin (the higher of the two, at
the valid time of the file). The unit flow is the highest from 30 min before
the run of the model to 12 h after it (NOAA's
[product guide](https://vlab.noaa.gov/web/wdtd/-/maximum-unit-streamflow)),
so it is mostly what the model expects, not the flow at that time. The HP
balance lets nothing soak in:

| Time, EDT | CREST, m3/s/km2 | SAC, m3/s/km2 | HP, m3/s/km2 | Rain of 1 h over the flash flood guidance, % | Return period of the rain of 1 h, years | of 3 h, years |
| --- | --- | --- | --- | --- | --- | --- |
| 19:30 | 2.9 | 1.0 | 3.8 | 35 | 0 | 0 |
| 21:00 | 2.5 | 1.0 | 3.3 | 20 | 0 | 1 |
| 21:20 | 3.3 | 1.2 | 4.3 | 35 | 0 | 2 |
| 21:30 | 6.9 | 1.7 | 8.6 | 70 | 3 | 8 |
| 21:40 | 11.9 | 2.4 | 14.6 | 100 | 17 | 23 |
| 21:50 | 15.1 | 3.0 | 18.3 | 115 | 31 | 31 |
| 22:20 | 14.3 | 3.0 | 16.9 | 175 | 166 | 157 |

The highest values of CREST, SAC and HP are those of 21:50. The return period
of the rain of 3 h goes on to 200 years, where the files stop.

Open ground of the basin (51.3 ha) under water at any time of the run:

| Rain | Deeper than 0.1 m | 0.3 m | 0.5 m | 1 m |
| --- | --- | --- | --- | --- |
| radar | 8.26 ha | 3.63 ha | 2.56 ha | 1.12 ha |
| gauge | 9.95 ha | 3.82 ha | 2.62 ha | 1.13 ha |

Water over the basin at 18 h, in mm. Every run closes its balance to less
than 2e-9 m3, about 1e-14 of the rain:

| Rain | Rain | Intercepted | Infiltrated | Inlets | Out west | On the surface |
| --- | --- | --- | --- | --- | --- | --- |
| radar | 166.2 | 0.1 | 2.5 | 110.8 | 4.5 | 48.3 |
| gauge | 165.4 | 0.1 | 2.5 | 107.5 | 6.6 | 48.8 |

What it shows:

- **With radar rain alone the depth in the street follows the
  measurement**, as closely over the storm as with the gauge 3 km away.
- **The peak with radar rain is lower**: 0.17 m below the measured one, with
  the gauge 0.09 m. The two rains have the same total, and the radar has
  less in the hardest 30 min (47 mm, the gauge 58 mm). This fits the lower
  peak; no run was made to test it.
- **The peak with radar rain has a flat top.** It reaches 0.731 m at 21:49
  and 0.735 m at 22:06. The +17 min of the table is the time of the second,
  4 mm higher. The measured top is flat too: 0.90 m at 21:48, 0.89 m at
  22:04.
- **5 min in the clock of the gauge matter here.** They change the CC over
  the event from 0.70 to 0.91. The table of the three storms above has the
  clock of the paper, so its peak times would be about 5 min earlier with
  the label at the end; those runs were not made again.
- **Both runs drain 16 to 18 min later than measured**, at 0.15 m.
- **The street flooded as the values of FLASH rose.** The CREST unit flow
  is 2.2 to 3.3 m3/s/km2 from 19:00 to 21:20, 6.9 in the file of 21:30 and 11.9
  in that of 21:40. The street passed 0.15 m between 21:27 and 21:32. The
  rain of 1 h reached the guidance after 21:30 and by 21:40, when the street
  already stood above 0.5 m. These are the valid times of files read from
  an archive; when a forecaster could see them is not known from it, nor are
  other signals a forecaster had.
- **What the map adds** is where: two cells of FLASH hold 98 % of the basin,
  and in the run 7 % of its open ground is deeper than 0.3 m at some time.
  82 % of that area is still deeper than 0.3 m at 18 h: hollows that do
  not drain.

What it does not show. This is one storm, one basin and one sensor, run
after the storm with the measured radar rain; it is not a forecast. The
inlet coefficient `k` was calibrated by the authors on another storm in a
larger basin. The depths of the map away from sensor 8 are not checked by
any measurement.

Effort. With the basin set up already, the first radar run started about
15 min after the start of the work on its rain. The runs took 72 min
(radar), 90 min and 121 min (gauge; the last was paused for 9 min and shared
the machine with other jobs) on 4 ranks for 18 h of storm (Apple clang,
macOS arm64, Release).

## CTest

`brooklyn_helpers` runs `test_brooklyn.py`, which checks the scripts on
made files, with no download. The case itself is not a test: it needs the
downloads and runs for more than an hour. The
inlet law, the gridded rain, Green-Ampt and the interception store each
have their own tests (`Docs/sphinx_doc/Testing.rst`).
