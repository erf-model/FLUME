# Preprocessing: rasters from public US data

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

This is PR 1 of 4 of the preprocessing work. Gridded MRMS radar rain,
gauges and high-water marks, and a synthetic sewer network come later.

## Files

| File | What it is |
| --- | --- |
| `prepare_rasters.py` | The command. Run it with `--help` to see every option. |
| `flume_prep/grid.py` | The grid of the run, the ESRI ASCII writer and the CSV tables. |
| `flume_prep/fetch.py` | The downloads: USGS 3DEP, MRLC NLCD and NRCS Soil Data Access. Standard library only. |
| `flume_prep/terrain.py` | The bed from a GeoTIFF. |
| `flume_prep/buildings.py` | Heights or a mask from footprint polygons; closing small gaps between buildings. |
| `flume_prep/landcover.py` | Land-cover classes on the grid, and Manning's n from a table. |
| `flume_prep/soil.py` | Soil keys from SSURGO map units, and conductivity from a table. |
| `tests/test_flume_prep.py` | 52 tests on synthetic data. No network. |

Needs Python 3.9 or later with numpy, scipy, rasterio (on GDAL 3.5 or
later), pyproj, shapely 2, geopandas and pandas. The tests also need pytest.

### What each step does

| Option | Writes | How a grid cell gets its value |
| --- | --- | --- |
| `--bed 3dep` or `--bed FILE` | `bed.asc` (m) | The mean of the DEM cells inside it, when the DEM is on the run's coordinate system and its cells tile the grid cell. Otherwise GDAL's area-weighted average, or, when the DEM is coarser than the grid, GDAL's bilinear interpolation (an average would copy one DEM cell onto several grid cells and make steps). A cell that touches missing data stops the script. |
| `--buildings FILE` | `buildings.asc` | A building when its centre is inside a footprint or on its edge, and not inside a hole. With `--height-field`, the height (m) above the ground of the tallest footprint there; without it, a mask of 0 and 1 for `flume.buildings.height`. In mask mode `rasters.inputs` sets that key to `SET_BUILDING_HEIGHT`, which FLUME cannot read as a number, so the run stops until you set it. |
| `--landcover nlcd` or `--landcover FILE` | `landcover.asc` (class) | The class of the raster cell that holds its centre, when the grid is finer than the raster; a centre on a raster edge takes the cell east or north of it, as FLUME does. Otherwise the most common class among the raster cells it covers (GDAL's mode; a tie goes to the class GDAL meets first). A cell that covers any no-data stops the script. |
| `--manning-table CSV` | `manning.asc` (s/m^(1/3)) | The `manning` value of its class. |
| `--soil ssurgo` or `--soil FILE` | `soil.asc`, `soil_keys.txt` | The key of the polygon that holds its centre (GDAL's rasterize; it decides a centre on an edge between two polygons). A polygon with no key stops the script, and so does a grid with no cell in any polygon. |
| `--conductivity-table CSV` | `conductivity.asc` (mm/h) | The `conductivity` value of its key. |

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
| `--height-field` | none | With `--buildings`: the field of the roof height. Without it, a mask is written. |
| `--height-scale` | `1` | With `--height-field`: multiplies the field, for example `0.3048` for feet. Finite, above 0. |
| `--min-height` | `0` | With `--height-field`: the least height (m), also given to a footprint with no height. Finite, at least 0. Must be above 0 when some footprint has no height. |
| `--gap-cells` | `0` | With `--buildings`: close groups of fewer than this many open cells that are shut in by buildings. Each group takes the height of the lowest building beside it, and loses the water it could hold. A group that touches the domain edge is left open, as the street may go on beyond it. Whole number, at least 0; 0 closes nothing. |
| `--gap-close-at-edge` | off | With `--gap-cells`: close the groups at the domain edge too, the rule of `prepare_gowanus.py`. |
| `--nlcd-year` | `2021` | With `--landcover nlcd`: 2001, 2004, 2006, 2008, 2011, 2013, 2016, 2019 or 2021. |
| `--manning-table` | none | With `--landcover`: a CSV with the header `class,manning`. Values finite, at least 0. Every class on the grid must have a row. |
| `--soil-field` | `key` for `ssurgo` | With `--soil FILE`: the field that holds the key. Required there; not allowed with `ssurgo`. |
| `--soil-missing-key` | none | With `--soil`: the key of grid cells inside no polygon. Without it, such a cell stops the script. |
| `--conductivity-table` | none | With `--soil`: a CSV with the header `texture,conductivity` (mm/h). Values finite, at least 0. Keys are matched in lower case. Every key on the grid must have a row. |

Every check that fails stops the script with a message that names the
option or the file. An option given without the one it belongs to stops it
too.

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

## Data and acknowledgements

Nothing is redistributed in the repository. `--download` fetches the files
from the services below. They are live services, so a later download can
differ; `rasters.txt` records the date and the address. All were read on
30 November 2026.

| Data | Source | Terms, as read on that day |
| --- | --- | --- |
| Terrain, bare earth, NAVD88 | U.S. Geological Survey, *3D Elevation Program (3DEP)*, dynamic elevation service of The National Map, <https://elevation.nationalmap.gov/arcgis/rest/services/3DEPElevation/ImageServer> | USGS data are in the U.S. public domain |
| Land cover | J. Dewitz (2023), *National Land Cover Database (NLCD) 2021 Products* (ver. 2.0, June 2026), U.S. Geological Survey data release, <https://doi.org/10.5066/P9JZ7AO3>; served by the Multi-Resolution Land Characteristics Consortium, <https://www.mrlc.gov/geoserver/mrlc_download/wcs>. The earlier years are on the same service. | USGS data are in the U.S. public domain |
| Soil map units and surface texture | Soil Survey Staff, Natural Resources Conservation Service, U.S. Department of Agriculture, *Soil Survey Geographic (SSURGO) Database*, through Soil Data Access, <https://sdmdataaccess.sc.egov.usda.gov> | USDA data are in the U.S. public domain |
| Building footprints (the example below) | City of New York, Office of Technology and Innovation, *Building Footprints*, NYC Open Data, <https://data.cityofnewyork.us/d/5zhs-2jue> | NYC Open Data terms of use. The catalog record names no licence, so no file is committed |

Thanks to the U.S. Geological Survey for the 3DEP elevation and the NLCD,
to the Multi-Resolution Land Characteristics Consortium for serving the
NLCD, to the Natural Resources Conservation Service for SSURGO and Soil
Data Access, and to the City of New York for its open building footprints.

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

The footprints are a live service: the 1861 footprints of the Gowanus
README were 1854 on 30 November 2026. These results need the network, so
no test or CTest repeats them.

## Tests

```bash
python3 -m pytest tools/tests
```

or, from a build directory where pytest and the packages import,
`ctest -L tools` (the test `tools_prepare_rasters`; it is not registered
when they do not import). The tests use synthetic rasters and polygons with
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
