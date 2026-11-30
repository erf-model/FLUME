# Preprocessing: rasters, rain and gauges from public US data

## Purpose

`prepare_rasters.py` writes the ESRI ASCII grids that FLUME reads for a
place in the United States: the bed, the buildings, a Manning map and a
Green-Ampt conductivity map. Every grid is on the grid of the run itself,
so FLUME reads each value at its own cell centre. The command also writes
`rasters.inputs`, the FLUME keys that name the grids, and `rasters.txt`,
the sources and the counts.

The terrain and building steps are those of `Tests/Gowanus/prepare_gowanus.py`,
moved here and made general: on the Gowanus square the bed agrees with that
script to its 3 decimals and the buildings agree cell for cell (Expected
Results; the buildings with `--gap-close-at-edge`). The Gowanus and
Brooklyn cases keep their own scripts for now.

No Manning or soil table is built in. You give your own table as a CSV, so
that every number in a run comes from a source you chose. Tables taken from
published papers are planned for a later PR.

`prepare_rain.py` writes the gridded rain of a run from NOAA MRMS radar
rain or from a CF NetCDF file: an index file for `flume.rain.type = gridded`
and one grid of the rate (mm/h) per interval, on cells of the run's
coordinate system. Each rain cell is the mean of the source cells over it,
weighted by the exact area each shares with it, so the rain volume is that
of the source over the same area.

`prepare_gauges.py` writes the river inflows and the stage gauges of a run
from USGS stream gauges, and the high-water marks of an event from a file
you give. `compare_gauges.py` scores a FLUME run against them: the
Nash-Sutcliffe efficiency, the error and the peak of each stage gauge, and
the error of the largest water surface at each mark.

These are PRs 1 to 3 of 4 of the preprocessing work. A synthetic sewer
network comes later, and river inflow from GEOGLOWS in a PR of its own.

## Files

| File | What it is |
| --- | --- |
| `prepare_rasters.py` | The command. Run it with `--help` to see every option. |
| `flume_prep/grid.py` | The grid of the run, the ESRI ASCII writer and the CSV tables. |
| `flume_prep/fetch.py` | The downloads: USGS 3DEP, MRLC NLCD and NRCS Soil Data Access. Standard library only. |
| `flume_prep/terrain.py` | The bed from a GeoTIFF, any raster GDAL reads, or a NetCDF file. |
| `flume_prep/netcdf.py` | A CF NetCDF file read with netCDF4 (not GDAL) and handed on as an in-memory GeoTIFF. |
| `flume_prep/buildings.py` | Heights or a mask from footprint polygons; closing small gaps between buildings. |
| `flume_prep/landcover.py` | Land-cover classes on the grid, and Manning's n from a table. |
| `flume_prep/soil.py` | Soil keys from SSURGO map units, and conductivity from a table. |
| `prepare_rain.py` | The rain command. Its options are in the table below. |
| `flume_prep/mrms.py` | MRMS products, file names, downloads, GRIB2 checks and the exact area weights (also used for NetCDF rain). |
| `flume_prep/ncrain.py` | Rain from a CF NetCDF file: the variable, its time intervals and its units. |
| `tests/test_flume_prep.py` | 52 tests of the rasters on synthetic data. No network. |
| `tests/test_netcdf.py` | 35 tests of NetCDF beds and classes against the same GeoTIFFs. No network; skipped without netCDF4. |
| `tests/test_prepare_rain.py` | 24 tests of the rain on synthetic MRMS GRIB2 files. No network. |
| `tests/test_netcdf_rain.py` | 56 tests of the rain on synthetic CF NetCDF files. No network; skipped without netCDF4. |
| `prepare_gauges.py` | The gauges command. Its options are in the table below. |
| `compare_gauges.py` | Scores a run against the files of `prepare_gauges.py`. |
| `flume_prep/usgs.py` | USGS Water Data API requests, the record of each download, the unit and time checks. |
| `flume_prep/gauges.py` | The sites file, the high-water marks, FLUME's gauge cell rule and the scores. |
| `flume_prep/plotfile.py` | A one-level FLUME plotfile read into arrays. |
| `tests/test_prepare_gauges.py` | 78 tests of the gauges and the scores on synthetic records and plotfiles. No network. |

Needs Python 3.9 or later with numpy, scipy, rasterio (on GDAL 3.5 or
later), pyproj, shapely 2, geopandas and pandas. A NetCDF bed or land
cover also needs netCDF4. The tests also need pytest.

### What each step does

| Option | Writes | How a grid cell gets its value |
| --- | --- | --- |
| `--bed 3dep` or `--bed FILE` | `bed.asc` (m) | The mean of the DEM cells inside it, when the DEM is on the run's coordinate system and its cells tile the grid cell. Otherwise GDAL's area-weighted average, or, when the DEM is coarser than the grid, GDAL's bilinear interpolation (an average would copy one DEM cell onto several grid cells and make steps). A cell that touches missing data stops the script. |
| `--buildings FILE` | `buildings.asc` | A building when its centre is inside a footprint or on its edge, and not inside a hole. With `--height-field`, the height (m) above the ground of the tallest footprint there; without it, a mask of 0 and 1 for `flume.buildings.height`. In mask mode `rasters.inputs` sets that key to `SET_BUILDING_HEIGHT`, which FLUME cannot read as a number, so the run stops until you set it. |
| `--landcover nlcd` or `--landcover FILE` | `landcover.asc` (class) | The class of the raster cell that holds its centre, when the grid is finer than the raster; a centre on a raster edge takes the cell east or north of it, as FLUME does. Otherwise the most common class among the raster cells it covers (GDAL's mode; a tie goes to the class GDAL meets first). A cell that covers any no-data stops the script. |
| `--manning-table CSV` | `manning.asc` (s/m^(1/3)) | The `manning` value of its class. |
| `--soil ssurgo` or `--soil FILE` | `soil.asc`, `soil_keys.txt` | The key of the polygon that holds its centre (GDAL's rasterize; it decides a centre on an edge between two polygons). A polygon with no key stops the script, and so does a grid with no cell in any polygon. |
| `--conductivity-table CSV` | `conductivity.asc` (mm/h) | The `conductivity` value of its key. |

**NetCDF files.** A bed or land-cover FILE may be a CF NetCDF file
(NetCDF-3, or NetCDF-4 with the suffix `.nc`, `.nc4`, `.cdf` or
`.netcdf`). It is read with the netCDF4 library, not GDAL's netCDF driver,
and only the part over the grid is read. The script finds:

| What | How |
| --- | --- |
| The variable | `--bed-var` or `--landcover-var`; without it, the only variable with two dimensions of more than one value, leaving out coordinates, `bounds` and the variables named in a `coordinates` attribute (2-D latitude and longitude). Dimensions of one value (a single time) are dropped; a dimension with no value stops the script. |
| x and y | The coordinate variable of each dimension, by its `axis`, `standard_name` or `units`, else its name (`x`, `lon`, `longitude`; `y`, `lat`, `latitude`). Both must be 1-D and evenly spaced. Rows and columns may run in either direction and in either order. The step and the first centre are fitted to all values by least squares. Coordinates stored with a resolution coarser than 1% of the cell (float32 at large values, such as UTM northings) stop the script; write them as float64. |
| The coordinate system | The `grid_mapping` variable, read with `pyproj.CRS.from_cf` (its `crs_wkt` when there is one). Without `grid_mapping`, longitude and latitude (marked by `standard_name` `longitude` and `latitude`, or units `degrees_east` and `degrees_north`) are taken on WGS 84 and `rasters.txt` says so; other coordinates stop the script. Longitudes from 0 to 360 are taken; a grid across the file's own longitude seam, or across 180 degrees, stops the script. |
| Coordinate units | Projected: m, km, ft or US survey feet, the same for x and y, converted to the units of the coordinate system; none means those units. Without `crs_wkt`, `false_easting` and `false_northing` are read in the units of the coordinates, as CF says. Geographic: degrees. |
| Values | `scale_factor` and `add_offset` applied; `_FillValue`, `missing_value`, `valid_min`, `valid_max` and `valid_range` are missing data. netCDF4 also takes netCDF's default fill as missing when there is no `_FillValue` (for example 255 in unsigned bytes), so a class of that value needs a `_FillValue`. The variable's `units` is the band unit for the feet check of `--bed-z-scale`. Classes must be integers, not packed, within the 32-bit signed integers. |

Curvilinear grids (2-D latitude and longitude), groups, and a choice of
time are not read; give a file of one time, or convert it first. A
NetCDF file always goes through netCDF4, not GDAL; without netCDF4 the
script stops and says so. A NetCDF-4 file with another suffix goes to GDAL.

**SSURGO soil keys.** For each map unit the key is the surface texture of
its dominant component. The dominant component has the largest percentage;
a tie goes to the smaller component key. The texture is the texture class
of the component's representative texture group at the surface (such as
`sandy loam`). Without a class it is the group's description (such as
`cemented material` for urban land). Without a surface horizon it is
`none` (such as water); `none` then needs a row in your table, or
`--soil-missing-key` another key. `rasters.txt` lists every key with its
number of cells, so you can see what your table needs.

**Conductivity values.** The table is yours. The conductivity of
Green-Ampt is often an effective value, smaller than the saturated
conductivity measured in the laboratory; give the source of the values you
use. If you take SSURGO's `ksat_r`, note that it is in µm/s: multiply by
3.6 for mm/h.

### Rain from MRMS

MRMS (Multi-Radar/Multi-Sensor System) grids are GRIB2 files on cells of
0.01 degree of longitude and latitude (about 0.85 km east-west by 1.1 km
north-south at New York)
over the conterminous US. `--product` takes one of three:

| `--product` | Every | A file at time T holds | Rate written (mm/h) |
| --- | --- | --- | --- |
| `MultiSensor_QPE_01H_Pass2` (default) | 1 h | the depth (mm) of (T - 1 h, T], radar corrected with gauges; out about 2 h after T | depth |
| `RadarOnly_QPE_15M` | 15 min | the depth (mm) of (T - 15 min, T], radar only | 4 x depth |
| `PrecipRate` | 2 min | the rate (mm/h) at T, radar only | the rate, held over (T - 2 min, T] |

**Times.** Time 0 of the run is `--start` (UTC). The files used are those
at `--start` + one step, ..., `--end`. A file at T becomes the index entry
at T - step - `--start`, so each rate holds over the interval it describes
(`flume.rain.interpolation = step`). A grid of 0 at `--end` - `--start`
closes the index, so no rain falls after `--end`. That a PrecipRate file
holds over the 2 minutes before its time was checked against the 15-minute
depths (Expected Results).

**Grids.** The rain grid starts at the run's corner, with cells of
`--rain-cell` m (a whole multiple of the run cell, by default the run cell)
and enough of them to hold the run. Each MRMS cell is drawn in the run's
coordinate system as a polygon with 8 points on each edge; adjacent cells
share their edge points, so the polygons tile the plane. A rain cell inside
one MRMS cell takes its value; a rain cell cut by an MRMS edge takes the
area-weighted mean of the MRMS cells it meets. The MRMS cells tried for it
are those its corners fall in and one more on each side, since a straight
edge in the run's coordinates bows in latitude; the shares found must sum
to 1 within 1e-6, or the script stops. The weights are found once and used
for every file. With the default `--rain-cell`, FLUME takes each
cell's value as it is, and the rain volume over the domain is that of MRMS.
With a coarser rain cell, the volume over the rain grid is kept, and each
run cell takes the value of the rain cell it is in.

**Checks.** Each file must hold the product named, its unit, the valid time
of its name and cells of 0.01 degree, on the same grid as the first file.
MRMS marks missing data with values below 0 (-1 missing, -3 no coverage):
any such value under the rain grid stops the script, with the number of
MRMS and rain cells; no missing value is taken as 0. A file that is not
there stops it, with a list of the times. A damaged or empty file stops it,
with its name. The grids are written into `rain.part`, which replaces
`rain` only at the end, and the old `rain.inputs` and `rain.txt` are
removed first, so a run that stops leaves no index that mixes two runs.

**Coordinates.** GRIB2 gives MRMS longitudes and latitudes on a spheroid
of radius 6378160 m and flattening 1/298.25. They are taken as WGS 84; in
UTM the two differ by about 0.3 m north-south, under 1/2500 of an MRMS
cell. GDAL finds the MRMS cell from the first and last points of the file,
which carry rounding (0.009999999714 degree); the script sets the cell to
0.01 degree and the corner to the nearest micro-degree, the unit of GRIB2.

**Size.** Each grid holds every rain cell with 6 significant digits. A run
of 1000 x 1000 cells writes about 5 MB a grid with rain (2 MB without):
120 MB a day of hourly grids, 3.6 GB a day of PrecipRate grids. A coarser
`--rain-cell` makes them smaller: fewer cells, each up to 8 bytes.

**Suction and deficit.** FLUME's Green-Ampt model also needs
`flume.infiltration.green_ampt.suction` and `.deficit`. This PR leaves them
as one value each in the deck; `rasters.inputs` says so in a comment.

### Options

| Option | Default | Allowed values and effect |
| --- | --- | --- |
| `--crs` | required | A projected coordinate system in metres, such as `EPSG:26918`. Downloads need an EPSG code. |
| `--lower X0 Y0` | required | The lower left corner of the grid (m). Finite. |
| `--cells NX NY` | required | Whole numbers from 1 to 2^30. |
| `--cell DX` | required | The cell size (m). Finite, above 0. |
| `--out DIR` | required | Where the grids, `rasters.inputs` and `rasters.txt` go. |
| `--data DIR` | none | With `--bed 3dep`, `--landcover nlcd` or `--soil ssurgo`, and required there: where downloads go and are read from. Not allowed without them. |
| `--download` | off | With `--data`: fetch `dem_3dep.tif`, `nlcd_<year>.tif` and `ssurgo.geojson` into `--data` before reading them, each with a `.request.json` record of the grid and the request. Without it, they must already be there, downloaded for the same grid, DEM cell and year; otherwise the script stops. |
| `--dem-cell` | `1` | With `--bed 3dep`: the cell (m) asked of 3DEP. Above 0; the grid cell must be a whole multiple of it. |
| `--bed-z-scale` | none | With `--bed FILE`: multiplies the elevations, for example `0.3048` for feet. Finite, above 0. Required when the DEM's coordinate system or band unit is not in metres. |
| `--bed-var` | none | With `--bed FILE`, a NetCDF file: the variable that holds the elevations. Not empty; must be a variable of the file. Required when the file has more than one candidate. Not allowed with `3dep` or a file that is not NetCDF. |
| `--height-field` | none | With `--buildings`: the field of the roof height. Without it, a mask is written. |
| `--height-scale` | `1` | With `--height-field`: multiplies the field, for example `0.3048` for feet. Finite, above 0. |
| `--min-height` | `0` | With `--height-field`: the least height (m), also given to a footprint with no height. Finite, at least 0. Must be above 0 when some footprint has no height. |
| `--gap-cells` | `0` | With `--buildings`: close groups of fewer than this many open cells that are shut in by buildings. Each group takes the height of the lowest building beside it, and loses the water it could hold. A group that touches the domain edge is left open, as the street may go on beyond it. Whole number, at least 0; 0 closes nothing. |
| `--gap-close-at-edge` | off | With `--gap-cells`: close the groups at the domain edge too, the rule of `prepare_gowanus.py`. |
| `--nlcd-year` | `2021` | With `--landcover nlcd`: 2001, 2004, 2006, 2008, 2011, 2013, 2016, 2019 or 2021. |
| `--manning-table` | none | With `--landcover`: a CSV with the header `class,manning`. Values finite, at least 0. Every class on the grid must have a row. |
| `--landcover-var` | none | With `--landcover FILE`, a NetCDF file: the variable that holds the classes. Same rules as `--bed-var`. Not allowed with `nlcd`. |
| `--soil-field` | `key` for `ssurgo` | With `--soil FILE`: the field that holds the key. Required there; not allowed with `ssurgo`. |
| `--soil-missing-key` | none | With `--soil`: the key of grid cells inside no polygon. Without it, such a cell stops the script. |
| `--conductivity-table` | none | With `--soil`: a CSV with the header `texture,conductivity` (mm/h). Values finite, at least 0. Keys are matched in lower case. Every key on the grid must have a row. |

Every check that fails stops the script with a message that names the
option or the file. An option given without the one it belongs to stops it
too.

### Rain from a NetCDF file

`--netcdf FILE` takes the rain from a CF NetCDF file instead of MRMS, read
with netCDF4 as a NetCDF bed is. The rain variable (`--rain-var`, or the
only variable with a time and two other axes) has one time dimension, whose
coordinate has units `<unit> since <date>`, and two dimensions in x and y;
any other dimension must have one value. Its grid, coordinate system,
packing (`scale_factor`, `add_offset`) and fill values are read as for a
NetCDF bed.

**Units.** The `units` of the variable say whether it holds a rate or a
depth. Spelling is free of case, `**` and `^`, and the UDUNITS dot between
units (`kg.m-2.s-1`) reads as a space.

| Kind | `units` | mm/h or mm in one unit |
| --- | --- | --- |
| rate | `mm/h`, `mm/hr`, `mm/hour`, `mm h-1`, `mm hr-1`, `mm hour-1` | 1 |
| rate | `mm/s`, `mm s-1`, `kg m-2 s-1`, `kg/m2/s`, `kg m-2/s`, `kg/(m2 s)`, `kg/m2 s` | 3600 |
| rate | `mm/day`, `mm/d`, `mm day-1`, `mm d-1` | 1/24 |
| rate | `m/s`, `m s-1` | 3.6e6 |
| rate | `m/h`, `m/hr`, `m h-1`, `m hr-1` | 1000 |
| rate | `in/h`, `in/hr`, `in h-1`, `in hr-1` | 25.4 |
| depth | `mm`, `kg m-2`, `kg/m2` | 1 |
| depth | `cm` | 10 |
| depth | `m` | 1000 |
| depth | `in`, `inch`, `inches` | 25.4 |

A kilogram of water over a square metre is 1 mm. Other units, or none, stop
the script. A depth with `cell_methods` `time: point` stops it too: a depth
needs an interval. A depth must be that of its own interval: a running total
from a fixed start (as WRF's `RAINNC`) with `--time-label` would count the
rain many times over; take its differences first. With CF bounds that all
start at one time the overlap check stops it.

**Intervals.** Each value holds over an interval of time. With CF time
bounds (the `bounds` attribute of the time coordinate), each interval is
that of its bounds; each time must lie in its bounds, and the intervals
must follow one another with no gap and no overlap (within 1e-6 s).
Without bounds, `--time-label` is required: `end` holds each value over the
step that ends at its time (as MRMS files are labelled), `start` over the
step that begins there. The step is the spacing of the times, which must be
even and needs at least two times. With bounds, `--time-label` stops the
script. A depth `d` (mm) over an interval of length `L` (s) becomes the rate
`3600 d / L` (mm/h); a rate is held as it is. A rate at an instant
(`cell_methods` `time: point`) is held over the step before or after its
time, not centred on it.

**Times.** The calendar must be `standard`, `gregorian` or
`proleptic_gregorian` (the default is `standard`); the unit of the time
coordinate seconds, minutes, hours or days. In the `standard` calendar a
reference date before 15 October 1582 (such as `hours since 1-1-1`) cannot
be read and stops the script; `proleptic_gregorian` takes it. A time stored
as a large number (such as `days since 1800-01-01`) carries float rounding:
the tolerance of the checks is 1e-6 s or 8 units in the last place of the
largest stored time, whichever is larger, and a time within it of a whole
second is set to that second, any other to the microsecond. A reference date with a time
zone, such as `hours since 2023-07-01 05:00 +05:00`, is turned into UTC.
The intervals must cover `--start` to `--end`; otherwise the script stops
and says what they cover. Those that meet the run become index entries: an
interval that begins before `--start` starts at 0, one that ends after
`--end` is closed by the grid of 0 at `--end`. An entry is a whole number
of seconds when it is one, otherwise written in full; the grid's name then
carries the microseconds. `--start` and `--end` need not be multiples of
the step.

**Grids and checks.** The area weights are those of MRMS, with the cells of
the NetCDF grid drawn in the run's system from the file's coordinate system
(8 points on each edge). The file must cover the rain grid with one cell to
spare on each side. A value that is a fill value, not finite or below 0
under the rain grid stops the script, with the time index and the number of
cells. A packed variable (`scale_factor`) can unpack a stored 0 a hair below
0 (as ERA5 files packed in 16 bits do); a value below 0 by less than one
`scale_factor` is set to 0, and `rain.txt` counts them
(`packed_below_0_set_to_0`). A missing `--netcdf` file stops the script. A
run that stops while writing leaves `rain.part`, which the next run
removes. `rain.txt` records the file, the variable, its kind and units, where
the intervals came from, their number and the same depths as for MRMS.

### Options of prepare_rain.py

`--crs`, `--lower`, `--cells` and `--cell` are those of
`prepare_rasters.py`.

| Option | Default | Allowed values and effect |
| --- | --- | --- |
| `--start` | required | Time 0 of the run, UTC: `YYYY-MM-DDTHH:MM`, with `:SS`, `Z` or `+00:00` if you like. Another offset stops. For MRMS, a whole multiple of the product's step past midnight. |
| `--end` | required | The end of the rain, as `--start`. After `--start`. For MRMS, a whole multiple of the step past midnight, and at most 50000 files from `--start`. |
| `--rain-cell` | the run cell | The rain grid's cell (m). A whole multiple of `--cell`. |
| `--data DIR` | none | MRMS rain: the files are read from `DIR/<product>/` under their MRMS names, `MRMS_<product>_00.00_<YYYYMMDD>-<HHMMSS>.grib2.gz` or the same without `.gz` (not both). Exactly one of `--data` and `--netcdf` is required. |
| `--product` | `MultiSensor_QPE_01H_Pass2` | With `--data`: `MultiSensor_QPE_01H_Pass2`, `RadarOnly_QPE_15M` or `PrecipRate`. Not allowed with `--netcdf`. |
| `--download` | off | With `--data`: fetch each file not yet in `DIR/<product>/` from the NOAA bucket on AWS, which starts on 14 October 2020. A file that is not there, or is not gzip, stops the script. Not allowed with `--netcdf`. |
| `--netcdf FILE` | none | NetCDF rain: a CF NetCDF file (NetCDF-3, or NetCDF-4 named `.nc`, `.nc4`, `.cdf` or `.netcdf`). |
| `--rain-var` | none | With `--netcdf`: the rain variable. Not empty; must be a variable of the file. Required when the file has more than one candidate. Not allowed with `--data`. |
| `--time-label` | none | With `--netcdf`, a file without time bounds, and required there: `end` or `start`, the end or the start of the interval each value holds over. Not allowed with time bounds or with `--data`. |
| `--out DIR` | required | Where `rain/index.txt`, the grids `rain/rain_<interval start>.asc`, `rain.inputs` and `rain.txt` go. `rain.txt` records the grid, the source and its date (for MRMS the product, for NetCDF the variable, its units and intervals), the times, the mean depth over the domain (`depth_mean_mm`), the largest depth and the largest rate. |

### Gauges and high-water marks

USGS stream gauges give the discharge (parameter `00060`, ft^3/s) and the
gage height (`00065`, ft) every 5 to 15 minutes. `prepare_gauges.py` reads
the instantaneous values (statistic `00011`) of [`--start`, `--end`] from
the USGS Water Data API, <https://api.waterdata.usgs.gov/ogcapi/v1>, and
writes:

| File | Holds |
| --- | --- |
| `inflow_<name>.txt` | time (s from `--start`) and discharge (m^3/s), for `flume.inflows` |
| `stage_<name>.txt` | time (s) and the observed water-surface elevation (m) |
| `marks.txt` | with `--marks`: each mark in the domain, its x, y, elevation (m) and cell (i, j) |
| `gauges.inputs` | the FLUME keys: `flume.inflows.*` with `interpolation = linear`, and `flume.gauges.*` |
| `gauges.txt` | the grid, the period, the source, and for each site the number of values, the span, the largest gap, the values not yet approved, the qualifiers, the peak and the volume (inflow) or the datum and the cell (stage) |

**Sites file.** One site a line; `#` starts a comment.

```
# name     site            use     where (m, on --crs)
bronx_q    USGS-01302020   inflow  point 594800 4524500
bronx      USGS-01302020   stage
bronx_up   USGS-01302025   stage   at 594900 4524300 datum=12.5
```

| Field | Allowed values and effect |
| --- | --- |
| name | Letters, digits and `_`. Names of the same use may not differ only in case. It names the files and the FLUME inflow or gauge. |
| site | A USGS monitoring location id, `USGS-` and the site number, such as `USGS-01302020`. |
| use | `inflow` writes the discharge as an inflow; `stage` writes a gauge and the observed stage. |
| `point X Y` or `line X0 Y0 X1 Y1` | Inflow only, one of them required: where FLUME adds the water. Inside the domain or on its edge; the two ends of a line must differ. |
| `at X Y` | Stage only, optional: where FLUME reads the stage. Without it, the site's own position from the API. Either must be inside the domain. |
| `datum=M` | Stage only, optional: the gauge datum (m) on the datum of the bed, in place of the USGS altitude. |

**Units and datum.** 1 ft = 0.3048 m exactly, so 1 ft^3/s =
0.028316846592 m^3/s. The stage is the gauge datum plus the gage height.
The gauge datum is the altitude of the site in the API (ft) when its
vertical datum is NAVD88, the datum of 3DEP; another datum stops the script
unless the line gives `datum=M`.

**Checks.** Every record is read and checked, and every table made,
before any file is written; the tables, `marks.txt`, `gauges.inputs` and
`gauges.txt` of an earlier run in `--out` are then removed, so none is left
to mix with the new ones. Each value must be a finite number with the unit
of its parameter, at a time with an offset from UTC. The values are put in
time order, and two at the same time stop the script. A negative
discharge (a tidal site) stops the script, since FLUME's inflows take
discharges of at least 0. A record that does not span [`--start`,
`--end`] is noted in `gauges.txt`; FLUME holds the end values beyond it.
Values not yet approved (provisional) and qualifiers (such as ice) are
counted, not left out.

**High-water marks** come from your own CSV with a header row.
`--mark-columns` names the x, y and elevation columns and, if you like, an
id column; without one, the id is the line number. A mark outside the
domain is left out and counted. The USGS Short-Term Network (STN), which
holds the marks of past floods, returned HTTP 403 to every request on
30 November 2026, so this PR does not download marks; export them from STN
or another source when you can.

**Scores.** `compare_gauges.py` reads `gauge_<name>.txt` of the run for
each stage gauge and checks that FLUME placed it in the cell of
`gauges.txt`. With $o_k$ the observed stage at time $t_k$, $m_k$ the
modelled stage read linearly in time at $t_k$, over the $n$ observed times
inside the run, and $\bar o$ the mean of the $o_k$:

$$\mathrm{NSE} = 1 - \frac{\sum_k (m_k - o_k)^2}{\sum_k (o_k - \bar o)^2},\qquad
\mathrm{RMSE} = \sqrt{\tfrac{1}{n}\sum_k (m_k - o_k)^2},\qquad
\mathrm{bias} = \tfrac{1}{n}\sum_k (m_k - o_k).$$

NSE is 1 for a perfect model and 0 for one no better than the observed
mean; it is not given when the observed stage is constant. The lag is the
time of the modelled peak minus that of the observed peak, both between
the first and the last of the $t_k$; when the modelled peak is at the last
of them, the lag is printed as a lower bound. Each observed time weighs
the same, so a record with gaps weighs the denser part more. For each gauge
the script also prints the bed of its cell (the surface minus the depth of
the first line of the gauge file) and the number of observations below it,
which point to a datum or a cell that does not match. The first line of the
scores gives the time of `--start`, time 0 of the run. For the marks the script reads the
largest water surface of each cell, `bed_elevation` + `max_depth`, from
`--plotfile` (a run with `flume.flood_maps = 1`), and gives the mean
absolute error, the mean error (model minus mark) and the largest error. A
mark in a cell whose largest depth is not above `--wet-depth` counts as
dry and is not in the errors; the script prints how far the highest dry
mark is above the bed of its cell, and how many marks are below the bed of
their cell (a datum, the DEM or a building cell). It prints the time of the
plotfile, and a note when the gauge files go on beyond it. FLUME must be
built in double precision: the gauge cell rule of `prepare_gauges.py` is
that of a double-precision run.

### Options of prepare_gauges.py

`--crs`, `--lower`, `--cells` and `--cell` are those of
`prepare_rasters.py`.

| Option | Default | Allowed values and effect |
| --- | --- | --- |
| `--start` | required | Time 0 of the run, UTC: `YYYY-MM-DDTHH:MM`, with `:SS`, `Z` or `+00:00` if you like. |
| `--end` | required | The end of the records, as `--start`. After `--start`. |
| `--sites FILE` | required | The sites file above. |
| `--data DIR` | required | The records are read from `DIR/usgs/`, one JSON file a site and parameter, named after the site, the parameter and the period. A record written for another request stops the script. |
| `--download` | off | Fetch each record not yet in `DIR/usgs/`. An API key in the environment variable `API_USGS_PAT` is sent with each request; without one, the API allows fewer requests an hour. |
| `--out DIR` | required | Where the files above go. The old `gauges.inputs`, `gauges.txt`, `marks.txt`, `inflow_*.txt` and `stage_*.txt` are removed first, once every check has passed. A path with a double quote stops the script, since it cannot go in a FLUME deck. The deck holds absolute paths: write it again if the directory moves. |
| `--marks CSV` | none | The high-water marks. |
| `--mark-columns X Y Z [ID]` | none | With `--marks`, and required there: 3 or 4 different column names. This and the two options below stop the script without `--marks`. |
| `--mark-crs` | `EPSG:4326` | With `--marks`: the coordinate system of X and Y (longitude and latitude for `EPSG:4326`). |
| `--mark-z-scale` | `1` | With `--marks`: multiplies the elevations, for example `0.3048` for feet. Finite, above 0. The elevations must be on the datum of the bed. |

### Options of compare_gauges.py

| Option | Default | Allowed values and effect |
| --- | --- | --- |
| `--prep DIR` | required | The `--out` directory of `prepare_gauges.py`. |
| `--run DIR` | required | The directory the run was started in, which holds `gauge_<name>.txt` (written when `flume.log_int` > 0). |
| `--plotfile PLT` | none | Required when `--prep` holds `marks.txt`, and not allowed without it. A plotfile of the run with `max_depth` and `bed_elevation`, on the grid of `gauges.txt`; the last plotfile holds the largest depth of the whole run. |
| `--wet-depth` | `1e-6` | The depth (m) a cell's largest depth must exceed for its mark to count: give the run's `flume.dry_depth` (default `1e-6`). Finite, at least 0. |
| `--out FILE` | `<run>/compare.txt` | Where the scores go; they are also printed. |

### What the grids do not hold

- The bed is a cell average. A wall or levee narrower than a cell is
  lowered (1 m wide and 2 m high on a 5 m cell becomes 0.4 m), and a narrow
  channel is partly filled. Rules that keep crests are not in this PR.
- 3DEP is bare earth and hydro-flattened: a water body is at its water
  surface, with no bathymetry (the Gowanus Canal is one). Culverts under
  embankments are absent.
- Building heights are heights above the ground. A field that holds the
  roof elevation, or a DEM that is a surface model with the buildings in
  it, counts the buildings twice.
- The bed keeps the vertical datum of its source; `rasters.txt` records it
  (NAVD88 for 3DEP). Tide, boundary and sewer invert levels must use the
  same datum.
- On a grid coarser than the land cover, a cell takes the most common
  class, so smaller classes do not count in its Manning's n.
- MRMS rain is on cells of about 1 km. A rain cell finer than that does not
  add detail: it splits the depth of one MRMS cell, or of the few it meets.
- `MultiSensor_QPE_01H_Pass2` is out about 2 hours after the hour and the
  radar-only products a few minutes after their time, so the script serves
  past events, not forecasts.
- A stage gauge reads one cell. A gauge on a channel narrower than a cell
  reads a cell whose bed is the cell mean, so the modelled stage is
  smoothed there.
- Datums other than NAVD88 are not converted (VDatum is not in this PR):
  give `datum=M` and marks already on the datum of the bed.
- An inflow adds water inside the domain and nothing else: it gives no
  momentum, and FLUME does not take water out at a negative discharge.

## Data and acknowledgements

Nothing is redistributed in the repository. `--download` fetches the files
from the services below. They are live services, so a later download can
differ; `rasters.txt`, `rain.txt` and `gauges.txt` record the date and the address. All were read on
30 November 2026.

| Data | Source | Terms, as read on that day |
| --- | --- | --- |
| Terrain, bare earth, NAVD88 | U.S. Geological Survey, *3D Elevation Program (3DEP)*, dynamic elevation service of The National Map, <https://elevation.nationalmap.gov/arcgis/rest/services/3DEPElevation/ImageServer> | USGS data are in the U.S. public domain |
| Land cover | J. Dewitz (2023), *National Land Cover Database (NLCD) 2021 Products* (ver. 2.0, June 2026), U.S. Geological Survey data release, <https://doi.org/10.5066/P9JZ7AO3>; served by the Multi-Resolution Land Characteristics Consortium, <https://www.mrlc.gov/geoserver/mrlc_download/wcs>. The earlier years are on the same service. | USGS data are in the U.S. public domain |
| Soil map units and surface texture | Soil Survey Staff, Natural Resources Conservation Service, U.S. Department of Agriculture, *Soil Survey Geographic (SSURGO) Database*, through Soil Data Access, <https://sdmdataaccess.sc.egov.usda.gov> | USDA data are in the U.S. public domain |
| Radar rain | NOAA *Multi-Radar/Multi-Sensor System (MRMS)*, NOAA Open Data Dissemination (NODD) on AWS, <https://registry.opendata.aws/noaa-mrms-pds>; product tables of the NOAA National Severe Storms Laboratory, <https://www.nssl.noaa.gov/projects/mrms/operational/tables.php>. Suggested citation: "NOAA Multi-Radar/Multi-Sensor System (MRMS) was accessed on [date] from https://registry.opendata.aws/noaa-mrms-pds.", with the date of `rain.txt`. | Open to the public, may be used as desired; NOAA asks for attribution, that no NOAA endorsement be implied, and that modified data not be presented as the original. The grids written here are modified: regridded and turned into rates |
| Stream discharge and gage height | U.S. Geological Survey, *USGS Water Data for the Nation*, Water Data APIs (OGC API), <https://api.waterdata.usgs.gov/ogcapi/v1>; the collections `monitoring-locations` and `continuous` | USGS data are in the U.S. public domain. Recent values are provisional and may be revised; `gauges.txt` counts them |
| High-water marks | Your own file. The USGS Short-Term Network (STN), <https://stn.wim.usgs.gov>, holds the marks of past floods; it returned HTTP 403 on that day, so nothing is downloaded from it | As given by the source of your file |
| Building footprints (the example below) | City of New York, Office of Technology and Innovation, *Building Footprints*, NYC Open Data, <https://data.cityofnewyork.us/d/5zhs-2jue> | NYC Open Data terms of use. The catalog record names no licence, so no file is committed |

Thanks to NOAA and the National Severe Storms Laboratory for MRMS and its
tables, and to the NOAA Open Data Dissemination program and Amazon Web
Services for hosting it. Thanks to the U.S. Geological Survey for the 3DEP
elevation and the NLCD, to the Multi-Resolution Land Characteristics Consortium for serving the
NLCD, to the Natural Resources Conservation Service for SSURGO and Soil
Data Access, and to the City of New York for its open building footprints.
Thanks to the U.S. Geological Survey and its Water Resources Mission Area
for the stream gauges and the Water Data APIs, and to the people who keep
the gauges running through floods.

The four-PR plan for preprocessing follows the data sources named in the
preprint of Z. Li (2026), *Inunda: a GPU-native, differentiable solver for
high-resolution flood inundation modeling*, arXiv:2607.09614. No code or
number is taken from it.

## How to run

The Gowanus square of `Tests/Gowanus` (UTM zone 18N, 500 x 500 cells of
2 m), with the footprints that `prepare_gowanus.py --download` puts in its
data directory:

```bash
python3 tools/prepare_rasters.py --crs EPSG:26918 \
    --lower 585400 4502900 --cells 500 500 --cell 2 \
    --data gowanus_data --out gowanus_rasters --download \
    --bed 3dep \
    --buildings gowanus_data/buildings.geojson --height-field height_roof \
    --height-scale 0.3048 --min-height 3 --gap-cells 25 --gap-close-at-edge \
    --landcover nlcd --manning-table my_manning.csv \
    --soil ssurgo --soil-missing-key none --conductivity-table my_conductivity.csv
```

Run it first without the two tables to see, in `rasters.txt`, which classes
and keys the grid holds. Then write the tables, with one row for each, and
run it again without `--download`.

Then add the rest of the deck (rain, time, output) to
`gowanus_rasters/rasters.inputs`, and set the Green-Ampt suction and
deficit:

```bash
mpirun -np 4 <build>/flume gowanus_rasters/rasters.inputs \
    flume.max_grid_size=250 flume.stop_time=3600 \
    flume.rain.type=constant flume.rain.rate=50 \
    flume.infiltration.green_ampt.suction=<mm> \
    flume.infiltration.green_ampt.deficit=<fraction>
```

Rain of Hurricane Ophelia's remnants over Brooklyn on 29 September 2023,
the hours that end at 12:00 and 13:00 UTC, on the 400 x 300 cells of 25 m
of the Expected Results below:

```bash
python3 tools/prepare_rain.py --crs EPSG:32618 \
    --lower 583000 4500000 --cells 400 300 --cell 25 \
    --start 2023-09-29T11:00 --end 2023-09-29T13:00 \
    --data mrms_data --download --out brooklyn_rain
```

`brooklyn_rain/rain.inputs` holds the three rain keys; add them to the deck.

The Bronx River at the New York Botanical Garden during the remnants of
Hurricane Ida, 1 September 2021 18:00 UTC to 2 September 12:00 UTC, on a
1 km square of cells of 10 m, with the first two lines of the sites-file
example above as `sites.txt`:

```bash
python3 tools/prepare_gauges.py --crs EPSG:26918 \
    --lower 594400 4523600 --cells 100 100 --cell 10 \
    --start 2021-09-01T18:00 --end 2021-09-02T12:00 \
    --sites sites.txt --data gauge_data --download --out ida_gauges
```

Add `ida_gauges/gauges.inputs` to the deck, with `flume.log_int` > 0 for
the gauge files, and after the run:

```bash
python3 tools/compare_gauges.py --prep ida_gauges --run <run directory>
```

## Expected Results

On the Gowanus square, run on 30 November 2026:

| Check | Result |
| --- | --- |
| Bed, on the 520 x 520 cells of `prepare_gowanus.py` | The same 3DEP request; equal to its `bed.asc` at every cell after rounding to its 3 decimals |
| Buildings, same options as `prepare_gowanus.py` and `--gap-close-at-edge` | 92784 building cells, 546 gap cells closed, 1854 footprints holding a centre: equal to its `buildings.asc` at every cell |
| Buildings, without `--gap-close-at-edge` | 545 gap cells closed: one cell at the domain edge stays open |
| NLCD 2021 | classes 22 (1102 cells), 23 (24845) and 24 (224053) |
| SSURGO | key `cemented material` (urban land, 245528 cells) and `none` (water, 4472 cells) |
| FLUME on the four grids | bed, buildings, Manning and conductivity read; water balance residual 2e-12 m3 after 30 s of rain on 4 ranks |

Rain, with the MRMS files of 29 September 2023 (run on 30 November 2026):

| Check | Result |
| --- | --- |
| Hourly rain, 400 x 300 cells of 25 m (command above) | 2 files; 6407 of 120000 rain cells cut by an MRMS edge; mean depth 53.966 mm, largest 90.4 mm; 1.7 s |
| The 13:00 hourly grid, 10 x 7.5 km with cells of 100 m, 250 m and 1250 m, against an independent reference: each rain cell drawn with 64 points an edge in longitude and latitude, clipped to the exact 0.01 degree cells and its pieces measured back in UTM | volume within 6.2e-9, each cell within 1.6e-5 mm; GDAL's average resampling differs in volume by 1.2e-4 to 1.3e-4 |
| Time of PrecipRate: the 15-minute depths at 12:00 and 12:15 UTC against the sum of the 2-minute rates, each held over the 2 minutes **before** its time (T - 14 min, ..., T), over the CONUS cells with data | root mean square difference 0.046 and 0.040 mm, correlation 0.9993 and 0.9995 |
| The same, each rate held over the 2 minutes after its time (T - 16 min, ..., T - 2 min) | 0.117 and 0.154 mm |
| Time of the 15-minute depth at 12:00 against the 2-minute rates summed over 11:45 to 12:00, and over 12:00 to 12:15 | correlation 0.999 and 0.622: the depth is that of the 15 minutes before its time |
| FLUME on the hourly rain, 4 ranks, to 7500 s (SNaN fills, invalid operations trapped) | 3 grids read, up to 62.9 mm/h; 4047437.3 m3 of rain, the mean depth 53.9658 mm times the 75 km2 domain; water balance residual 1.4e-9 m3 |

Gauges of the Bronx River (USGS-01302020) during Ida, with the command
above (run on 30 November 2026):

| Check | Result |
| --- | --- |
| Records | 73 values of each parameter, 0 to 64800 s every 15 min (largest gap 900 s), all approved |
| Inflow | peak 84.6674 m^3/s (2990 ft^3/s) at 11:30 UTC, 2.54958e6 m^3 over the 18 h |
| Stage | gauge datum 15.1973 m (49.86 ft NAVD88); peak 16.8981 m (5.58 ft); placed at (594863.243, 4524081.537), cell (46, 48) |
| The API's annual peak of water year 2021 (collection `peaks`) | 3000 ft^3/s and 5.59 ft on 2 September 2021: the instantaneous peak above to its rounding. The peaks record gives 12:45 UTC, the instantaneous values 11:30 UTC; the scripts use only the instantaneous values |
| FLUME, 4 ranks, the inflow and gauge on a closed flat basin of 1 m water, to 64800 s (SNaN fills, invalid operations trapped) | `inflow_bronx_q` 2549581.473048791 m^3, the trapezoid integral of `inflow_bronx_q.txt` within 5e-10 m^3; water balance residual 1.4e-9 m^3; the gauge file names cell (46, 48), and `compare_gauges.py` scores it |
| FLUME, a lake at rest at 10 m on a bed at 9 m, with `flume.flood_maps = 1`; 4 marks at 10.1 m, one outside the domain | 3 marks scored: MAE 0.1 m, mean error -0.1 m; 1 left out. The marks at the two corners of the domain read the corner cells |

The CTest `gauge_scores` (`Tests/GaugeScores`) repeats the whole chain
without the network: a synthetic record and marks, `prepare_gauges.py`,
FLUME on a lake at rest on a sloped bed, and `compare_gauges.py`, whose
scores it checks against their closed forms.

The footprints are a live service: the 1861 footprints of the Gowanus
README were 1854 on 30 November 2026. These results need the network, so
no test or CTest repeats them.

## Tests

```bash
python3 -m pytest tools/tests
```

or, from a build directory where pytest and the packages import,
`ctest -L tools` (the test `tools_prepare_rasters` runs every test file; it
is not registered when they do not import). The tests use synthetic rasters and polygons with
values known in closed form: a plane averaged onto the grid, footprints with
holes and overlaps, classes on cells that straddle, each check that must
stop, downloads recorded for another grid, a DEM in feet, an integer DEM
with no-data, a DEM coarser than the grid, centres on footprint and class
edges, gaps at the domain edge. One-line changes to the code (12 while
writing it and 19 after its review; among them the block offset, the order of overlapping footprints, the
centre rules, the gap size and edge rule, the class sampling, the no-data
guards, the table check, the tie of components, the download record, the
units check, the header and the tile split) were each caught by at least
one test.

The NetCDF tests write each GeoTIFF of the bed and class tests as a NetCDF
file as well, in every order of rows and columns, packed with
`scale_factor` and `add_offset`, in km, in feet, with a single time, in
longitude and latitude (with and without `grid_mapping`, and from 0 to
360), on a rotated pole, and as written by GDAL's own netCDF driver; each
gives the same grid as the GeoTIFF. Further tests cover a false easting in
km and in US survey feet without `crs_wkt`, float32 coordinates that are
too coarse or have a gap, the fitted step and origin, bounds and 2-D
auxiliary coordinates, an empty dimension, the longitude seam and the
180 degree meridian, and netCDF4 missing. 24 one-line changes to the
reader (the row flip, the column flip, the transpose, the unpacking, the
longitude shift and its undoing, the km and foot factors, the degree
check, the packed-class check, the half-cell origin, the false-easting
scaling, the float32 resolution check, the fitted step and origin, the
skipped bounds and auxiliary coordinates, the empty-dimension check, the
180 degree check, the netCDF4 import message, the class range, the
geographic unit check and the x and y unit check) were each caught by at
least one test.

The rain tests write MRMS-like GRIB2 files with GDAL, with the MRMS table
entries of the real files, so each reads back with the element, unit and
valid time of an MRMS file. On a plate carree projection the MRMS cells are
rectangles, and each rain cell is checked against the product of the
overlaps in x and in y. In UTM the volume is checked against MRMS cells
drawn on their own with 64 points an edge and cut by the whole rain grid
(within 1e-7), and single cells against 1600 sample points. A 10 km cell
on the UTM central meridian, whose north edge bows into the MRMS row beyond
its corners, keeps its whole area. The tests also cover the time of each
product, the closing grid of 0, missing values
inside and outside the window, a file on another grid, the GRIB2 checks,
the file list, downloads of only the missing files, a download cut short,
an empty file, the mean depth over the domain, a rerun that replaces the
rain, the grid set to 0.01 degree and every check that must stop. 27
one-line changes to the code (among them the time shift, the depth-to-rate
factor, the inside test, the edge points, the widened candidates, the row
and column order, the window offset, the corner of the MRMS grid, the
missing-value rule and the closing grid) were each caught by at least one
test.

The NetCDF rain tests write CF NetCDF files with netCDF4. A file on the
run's own cells must give each interval to the 6 digits written. On
150 m cells in UTM, and on 0.01 degree cells under plate carree, each rain
cell is checked against the product of the overlaps in x and in y. A file
in longitudes from 0 to 360 over a UTM run must give a uniform rate back.
The tests also cover each unit of the table, depths over uneven bounds,
`--time-label end` and `start`, intervals cut at `--start` and `--end`,
times that are not whole seconds and a reference with a fraction of a
second, a reference with a time zone, packed values with a fill value
outside the grid, a dimension of one value, the choice of the variable, and
every check that must stop (gaps, overlaps, bounds out of order or in other
units, a time outside its bounds, times that do not increase, too little
coverage, another calendar, an unknown time unit or date, unknown or no
units, a depth at a point in time, a value below 0 or a fill value under the
grid, a file that does not cover the grid or has no cell to spare, a
missing file, and the options of each source). Further tests cover packed
zeros that unpack a hair below 0, times stored as large numbers (days since
1800, hours since 1900 and hours since year 1), `--time-label start` with a
run cut inside intervals, a coarser rain cell at the domain edge, longitudes
from 0 to 360 against the closed form, UDUNITS dots and a time coordinate
without `since`. 32 one-line changes to the code (among them the
depth-to-rate factor, the `end` label, the cut at `--start` and at `--end`,
the gap check, the file's coordinate system for the weights, the time zone,
two unit factors, the microseconds in names, the fractional entries, the
bounds units, the coverage, the even spacing, the calendar, the choice of
the variable, the bounds that must meet exactly, the copy of inside cells
(by 1e-4; 1e-6 is below the 6 digits written), the packed zeros and their
bound, the snapping of times and its tolerance, the UDUNITS dots, the
missing file, an empty `--product` and the undoing of the longitude shift)
were each caught by at least one test. The MRMS outputs are the same, to
the byte, as before this change.

The gauge tests write USGS records in the layout of a download and serve
pages of the API's JSON to the download code, so no test needs the
network. They pin the unit factors, the gauge datum, FLUME's gauge cell
rule on faces and at the high edge, each check of the sites file, the
records and the marks, the paging and the API key header, NSE, RMSE and
bias against their formulas, the marks scored against a hand-built
plotfile of several boxes (8-byte little-endian and 4-byte big-endian),
each check of `compare_gauges.py`, and the shape of a record file. The
CTest `gauge_scores` runs the scripts on files that FLUME writes
(`Tests/GaugeScores/README.md`). 39 one-line changes to the code
(among them the unit factors, the face rule, the clamp at the high edge,
the NSE sum, the sign of the bias, the window of the run, the dry rule,
the byte order, the paging, the negative discharge, the trapezoid, the
gauge cell check, the grid check of the plotfile, the paging guards, the
layout and order of a record and the marks below the bed) were each caught
by at least one test.
