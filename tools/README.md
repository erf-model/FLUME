# Preprocessing: rasters, rain, gauges, unit-hydrograph inflows, a sewer network and design storms from public data; burn severity from observed maps or a FLARE run; scenario runs; output for ERAD and GIS; a site builder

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

No Manning, canopy or soil table is built in. You give your own table as
a CSV, so that every number in a run comes from a source you chose. Tables taken from
published papers are planned for a later PR.

`prepare_rain.py` writes the gridded rain of a run from NOAA MRMS radar
rain, from the forecast rain of NOAA's HRRR model (one forecast, or
several successive ones as an ensemble), from NOAA's AORC hourly rain
analysis (1979 on) or from a CF NetCDF file: an index file for `flume.rain.type = gridded`
and one grid of the rate (mm/h) per interval, on cells of the run's
coordinate system. Each rain cell is the mean of the source cells over it,
weighted by the exact area each shares with it, so the rain volume is that
of the source over the same area.

`prepare_surge.py` writes the wind and the air pressure of a run from a CF
NetCDF file: the index files of `flume.surge.wind_grids` and
`flume.surge.pressure_grids`, with grids of the wind at 10 m (m/s) and of
the pressure at mean sea level (Pa) on cells of the run's coordinate
system. The values are interpolated bilinearly between the file's cell
centres, as FLUME interpolates its own grids, and the wind is turned onto
the run's x and y axes.

`prepare_gauges.py` writes the river inflows and the stage gauges of a run
from USGS stream gauges, and the high-water marks of an event from a file
you give. `compare_gauges.py` scores a FLUME run against them: the
Nash-Sutcliffe efficiency, the error and the peak of each stage gauge, and
the error of the largest water surface at each mark.

`prepare_sewer.py` writes a synthetic storm-sewer network of a run, for a
place where the real network is not at hand. It lays pipes under the
streets, from a vector file of street lines or from OpenStreetMap, sizes
them by the rational method and Manning's formula, and writes the EPA SWMM
5 input file, the nodes file and the inlet keys of FLUME's sewer coupling
(`flume.sewer.*`, `flume.drains.*`).

`prepare_design_storm.py` writes a design-storm hyetograph for
`flume.rain.type = hyetograph` from the NOAA Atlas 14
precipitation-frequency depths of a place: one return period and one
duration, in the NRCS nested distribution of the National Engineering
Handbook or an Atlas 14 temporal distribution. The storm holds the Atlas 14
depth of its duration exactly, or with `--areal-reduction` that depth times
the areal reduction factor of an area. With `--sites` it fetches the depths and
writes the storm of every site of a CSV file, with one table of all sites.

`prepare_unit_hydrograph.py` writes the inflow of basins outside the
domain from their rain, for a stream with no gauge and a storm too short
for GEOGLOWS: the mean rain of each basin, less its losses (a curve number
or Green-Ampt), through the NRCS dimensionless unit hydrograph of the
National Engineering Handbook. The inflow holds the rain excess times the
area of the basin to round-off.

`run_scenarios.py` runs FLUME over a table of scenarios, one row per run
(for example return periods and samples, or a pump out of service), and
gathers the asset levels and the water balance of every run into one
table of results, with the spread of each group of runs and the share of
the runs, weighted if the table gives weights, in which each asset was
above its critical level; `exceedance` writes the same share per cell for
a depth, as GeoTIFF maps. Its storms are
those of `prepare_design_storm.py`. It runs the decks itself, one after
another, or leaves a shell script for a batch job and a Slurm job array.
With `--sites` the same scenarios run at every site of a table, each site
with its own deck and storms, and the results of all sites go in one
table.

`export_erad.py` writes the water level and speed at the assets of a run as
the flood input of ERAD, the open-source distribution-grid resilience tool
of NLR (<https://github.com/NLR-Distribution-Suite/erad>): one polygon per
cell that holds an asset, in longitude and latitude, with the cell's water
surface elevation and speed at each time or at the peak. It reads the
gauge files of the run, or the plotfiles at the points of a list of
assets.

`export_flood_maps.py` writes the flood maps of a plotfile (a run with
`flume.flood_maps = 1`) as GeoTIFF files on the run's grid, for GIS: the
largest depth, the highest water level, the largest speed and depth times
speed, and the arrival time. It can leave the building cells out and add
the depth in the sub-grid channels.

`prepare_site.py` lays out a run around a site, such as a substation: the
domain, the rivers that enter it as inflows of their GEOGLOWS reach, and
the side they leave through as an outflow boundary. It can first screen
the site against a published flood depth grid and skip it when dry. With
`--data` and `--download` it fetches the GEOGLOWS reaches at the domain and
the Iowa DNR depth grid of the site's HUC-8 itself. With `--gauges-source
usgs` an inflow takes its discharge from a USGS gauge on the same river
where one qualifies, in place of the GEOGLOWS model.

`prepare_burn.py` writes the burn severity grid of a run
(`flume.burn.severity_file`, classes 0 unburned to 3 high) from an observed
severity map the user has: the MTBS thematic severity, a thematic map
such as BARC4 with the user's code-to-class table, or a continuous index
such as dNBR with the user's three thresholds. It also reads a FLARE run:
the fraction of fuel each fire cell lost between two fire plotfiles, with
the user's three thresholds. It reads local files only.

## Files

| File | What it is |
| --- | --- |
| `prepare_rasters.py` | The command. Run it with `--help` to see every option. |
| `flume_prep/grid.py` | The grid of the run, the ESRI ASCII reader and writer, the CSV tables, and the times of ISO 8601 text, index files and file names. |
| `flume_prep/files.py` | Files written whole: under a name of the run's own, renamed when complete, removed on a failure. Standard library only. |
| `flume_prep/fetch.py` | The downloads: USGS 3DEP, MRLC NLCD and NRCS Soil Data Access. Standard library only. |
| `flume_prep/terrain.py` | The bed from a GeoTIFF, any raster GDAL reads, or a NetCDF file. |
| `flume_prep/netcdf.py` | A CF NetCDF file read with netCDF4 (not GDAL) and handed on as an in-memory GeoTIFF. |
| `flume_prep/buildings.py` | Heights or a mask from footprint polygons; closing small gaps between buildings. |
| `flume_prep/landcover.py` | Land-cover classes on the grid, and Manning's n from a table. |
| `flume_prep/soil.py` | Soil keys from SSURGO map units, and conductivity from a table. |
| `prepare_rain.py` | The rain command. Its options are in the table below. |
| `flume_prep/mrms.py` | MRMS products, file names, downloads, GRIB2 checks and the exact area weights (also used for NetCDF rain). |
| `read_flash.py` | The FLASH command: what NOAA's FLASH showed over a small area, as a table. Its options are in the table below. |
| `tests/test_read_flash.py` | 26 tests on synthetic FLASH GRIB2 files: the cells a box touches, with every value outside it wrong; a box on cell edges, and edges as far off as in the real files; missing values; a file of another product or time; a file not there; a stand-in for the bucket (an absent file leaves its fields empty, any other failure stops); the names in the bucket; each check of the options. No network. |
| `flume_prep/ncrain.py` | Rain from a CF NetCDF file: the variable, its time intervals and its units. |
| `flume_prep/hrrr.py` | HRRR forecast rain: the intervals and leads of a cycle, the file addresses, the byte range of the rain message from the `.idx` file, the download of that message alone, and the checks of each message (element, unit, cycle, interval, 3 km cells). |
| `prepare_surge.py` | The wind and pressure command. Its options are in the table below. |
| `flume_prep/ncsurge.py` | Wind and pressure from a CF NetCDF file: the variables, their units and times, the bilinear sampling and the turn of the wind. |
| `tests/test_flume_prep.py` | 60 tests of the rasters on synthetic data, and of downloads that stop part way. No network. |
| `tests/test_netcdf.py` | 35 tests of NetCDF beds and classes against the same GeoTIFFs. No network; skipped without netCDF4. |
| `tests/test_prepare_rain.py` | 35 tests of the rain on synthetic MRMS GRIB2 files. No network. |
| `flume_prep/aorc.py` | AORC hourly rain: the hours of a period, the store of each year, the download of its metadata and of the chunks that hold the grid, and the checks and read of each hour through GDAL's Zarr driver. |
| `flume_prep/basin.py` | The D8 drainage basin of an outlet on a DEM, after a priority flood (moved from `Tests/EatonLasFlores`), and the drainage itself (filled levels, receivers, drainage areas) on eight or four neighbours. |
| `flume_prep/streams.py` | The stream cells of a bed on the four-neighbour drainage, the breached bed, the volume of the hollows, and the slope of each stream cell (`slopes`, `slopes_inside` for a part of the grid). numpy only. |
| `tests/test_streams.py` | 34 tests on a channel worked by hand (a barrier of 5 m with a hollow of 2250 m3 behind it): drainage areas, spill level, stream cells at and one cell above a threshold, the cell lowered and its level, a random bed (only stream cells change, streams run downhill, no new level), a junction (the lowest branch sets the level), a low cell that sets the level of four cells after it, a hollow crossed along its low cells whichever row is first, an area of exactly 123 cells, a bed with no hollow left as it is, each range, and the command (files without the options unchanged, the report lines, the Manning value alone, no `streams.asc` of an earlier run left, each option without the one it needs), the slopes of the channel, of a bed that is not symmetric and with a building on the stream. The command tests need rasterio; the others numpy only. No network. |
| `flume_prep/greenampt.py` | Green-Ampt soil from SSURGO: the texture classes and the conductivity, suction and porosity of Table 4-7 of the SWMM manual, a map unit's area-weighted values, and the Soil Data Access query (moved from `Tests/EatonLasFlores`, with the porosity and the first mineral horizon added). With `conductivity="ksat"`, `map_unit_soil` takes each component's `ksat` (mm/h) in place of the table's conductivity and stops on one that is not finite and above 0; `ssurgo_table_ksat` and `sda_ksat` read SSURGO's `chorizon.ksat_r` (um/s) per component and horizon from a tabular folder or from Soil Data Access, and `component_ksat` gives the value of one horizon in mm/h (1 um/s = 3.6 mm/h). |
| `tests/test_prepare_aorc.py` | 19 tests of the AORC rain on synthetic Zarr stores in the layout of the real ones: the hours of a period and whole hours, the hour each value belongs to (the end of its hour), the volume against AORC cells drawn as polygons and cut with shapely, the row order, a period across the new year (two stores), a stand-in for the bucket (only the chunks under the grid are fetched, and nothing twice), each check of a store (units, axes, spacing, an uneven axis, a grid outside the store, a missing chunk, a missing value, an hour the time axis lacks, the units and order of the time axis, an hour missing in the middle of it), the options, and the chunk names. No network. |
| `tests/test_greenampt.py` | The Table 4-7 porosity, the horizons with no soil, a map unit without the deficit, the porosity of a map unit, the first mineral horizon, the Soil Data Access queries, the conductivity of a map unit from ksat worked by hand (68.58 mm/h) with its stops, the table's conductivity to the last bit, the ksat of a horizon from a tabular folder and from Soil Data Access (21 map units in two queries, an answer with no horizon stops), the basin of a plane, and the outlet snapped near the edges of the grid or outside it. No network. |
| `tests/test_prepare_hrrr.py` | 18 tests of the HRRR rain on synthetic GRIB2 messages in the layout of the real ones: the intervals, leads and labels of 60- and 15-minute rain, the limits (before the cycle, off the steps, past 48 h, 15-minute rain before December 2020, a cycle not on the hour, before the bucket or in the future), the byte range from an index (with the first hour listed twice, as in the files of 2014-2016), each check of a message, the volume against HRRR cells drawn as polygons and cut with shapely, 15-minute depths as rates, three members and their scenario table read by `run_scenarios.py`, the weights by age against 2^(-a/H) by hand and each check of their two options, the options, a stand-in for the bucket (only the rain message is fetched; a message cut short stops), members that stop before a download (a forecast the bucket does not hold, a local message of a later member that is not there), runs of one layout into the folder of the other, and errors other than a missing file passed on whole. No network. |
| `tests/test_netcdf_rain.py` | 56 tests of the rain on synthetic CF NetCDF files. No network; skipped without netCDF4. |
| `tests/test_netcdf_surge.py` | 65 tests of the wind and pressure on synthetic CF NetCDF files. No network; skipped without netCDF4. |
| `prepare_gauges.py` | The gauges command. Its options are in the table below. |
| `compare_gauges.py` | Scores a run against the files of `prepare_gauges.py`. |
| `flume_prep/gauged_basin.py` | The case of a gauged basin under the September 2013 storm, from a site (grid, USGS gauge, outlet side) that a case script gives to `configure`: bed, Manning, Green-Ampt soil, starting moisture, soil layer, AORC rain, the gauge record and the run domain that ends at the gauge on its east or south side (`--coarsen N` writes it on cells N times the site's; a few basin cells beyond that face may be left out if the site allows a count and no kept cell drains through them) (moved from `Tests/BearCreek/prepare_bear_creek.py`; used by `Tests/BearCreek` and `Tests/NorthClearCreek`). |
| `flume_prep/basin_scores.py` | The scores of such a case against its gauge: discharge from the cumulative outflow of the outlet side, peak, volume, Nash-Sutcliffe efficiency, and the checks on the balance and on the water through the other sides (moved from `Tests/BearCreek/compare_bear_creek.py`). |
| `flume_prep/basin_plot.py` | The figure of such a case: hourly rain on the basin above, observed and modelled discharge below (moved from `Tests/BearCreek/plot_bear_creek.py`). Needs matplotlib. |
| `flume_prep/usgs.py` | USGS Water Data API requests, the record of each download, the unit and time checks. |
| `flume_prep/coops.py` | NOAA CO-OPS station datums: the request, the record of each download, and a tidal datum minus NAVD88 with its checks. |
| `flume_prep/geoglows.py` | GEOGLOWS v2 river discharge: the requests, the record of each download, the time intervals of each product and the step table. |
| `flume_prep/gauges.py` | The sites file, the high-water marks, FLUME's gauge cell rule and the scores. |
| `flume_prep/plotfile.py` | A one-level FLUME plotfile read into arrays. |
| `tests/test_prepare_gauges.py` | 107 tests of the gauges and the scores on synthetic records and plotfiles, with `scale=` and `lag=` of an inflow. No network. |
| `tests/test_gauge_datums.py` | 53 tests of the tidal datums and of a tidal site on synthetic station answers, with `lag=` and `scale=` of an inflow beside them. No network. |
| `tests/test_prepare_geoglows.py` | 62 tests of the GEOGLOWS inflows on synthetic records. No network. |
| `prepare_sewer.py` | The sewer command. Its options are in the table below. |
| `flume_prep/sewer.py` | The network: streets on the grid, manholes, the drainage tree, the areas, the pipe design and the SWMM file. |
| `flume_prep/osm.py` | OpenStreetMap streets through the Overpass API, and the record of each download. |
| `tests/test_prepare_sewer.py` | 81 tests of the network on synthetic streets and grids. No network. |
| `prepare_design_storm.py` | The design-storm command. Its options are in the table below. |
| `flume_prep/design_storm.py` | The PFDS and temporal files, the NEH 630.0407 curve, the extraction of a shorter duration and the downloads. |
| `flume_prep/areal.py` | The area-depth curves of TP-40 and the areal reduction factor of an area and a duration. |
| `tests/test_prepare_design_storm.py` | 172 tests of the design storms against the NEH worked examples and synthetic files, and of `--download` and `--sites` with a stand-in for the PFDS (the Rock Valley file and the PFDS answer for a point outside Atlas 14, as served on 4 December 2026). No network. |
| `prepare_unit_hydrograph.py` | The unit-hydrograph command. Its options and the values of a basin are in the tables below. |
| `flume_prep/unit_hydrograph.py` | The dimensionless curve of NEH 630 Table 16-2, the gamma curve, the unit hydrograph and its sum over the blocks, the two loss rules, the rain of each block, the GeoJSON rings and the area of a polygon in each rain cell. |
| `tests/test_prepare_unit_hydrograph.py` | 89 tests (one needs pyproj and is skipped without it) against the handbook's Example 16-1 and Table 16-5, closed forms of the losses and of one block of rain, polygons cut by a grid, and every check that must stop. No network. |
| `run_scenarios.py` | The scenario command: `write`, `run`, `gather` and `exceedance`. Its options are in the table below. |
| `flume_prep/scenarios.py` | The scenario table and its checks, the deck of each scenario, and the readers of `asset_levels.txt`, `water_balance.txt` and `run.out`. |
| `tests/test_run_scenarios.py` | 112 tests of the decks, the runs (with a stand-in for FLUME), `run_all.sh` and `run_array.sh` (run by `sh`), the sites and the tables, on hand-made output files; the weights and the exceedance fractions of the assets by hand (1 of 4 members: 0.25; with weights 4, 3, 2, 1 and the newest above: 0.4), each check of a weight, the four tables of before byte for byte, and what `exceedance` does with numpy alone: the share per cell in both precisions, the effective number of runs, and the options, names and weight sums that must stop. No network. |
| `flume_prep/exceedance.py` | The check of a weight, the weighted share of the runs above a threshold (one number and per cell), the weights by age, the checks of `--depth` and the GeoTIFF maps of `exceedance`. |
| `tests/test_exceedance.py` | 11 tests of the maps of `exceedance` on hand-made plotfiles of four members, each cell's share by hand, with and without weights, read back with rasterio; a single-precision run; the record against the file; sites; old maps removed; runs on different grids or of different lengths. Skipped without rasterio. No network. |
| `export_erad.py` | The ERAD command. Its options are in the table below. |
| `flume_prep/erad_export.py` | The gauge files and plotfiles at the asset cells, the cell polygons in lon/lat, the flood models, the GeoJSON and ERAD's HazardSystem. |
| `prepare_site.py` | The site command. Its options are in the table below. |
| `flume_prep/site.py` | The domain around a site, the flow direction of each reach from its links, the crossings of the domain edge, the inflow lines, the outflow segments and the screen. |
| `tests/test_prepare_site.py` | 49 tests of the layout on synthetic river networks with known crossings. No network. |
| `flume_prep/sitedata.py` | The downloads of the site command: the GEOGLOWS reaches at a domain, the HUC-8 of a site, and one depth raster out of an Iowa DNR zip by range requests. |
| `tests/test_site_downloads.py` | 27 tests of the downloads: a folder laid out as the GEOGLOWS bucket, a local web server that answers range requests, and a stand-in for the HUC-8 answer. No network. |
| `flume_prep/sitegauges.py` | The gauges of the site command: the USGS discharge gauges and the GEOGLOWS reaches with their areas in a search box, the snap of a gauge to a reach, and the rule that picks a gauge for an inflow. |
| `tests/test_site_gauges.py` | 54 tests of the rule on a synthetic network with known areas, each condition alone, the distance along the river by hand, the faulty rows left out with notes, the refetch of a stale record, the lag of `--gauge-celerity` for a gauge upstream and one downstream, the downloads with a stand-in for the USGS API and a folder laid out as the GEOGLOWS bucket, and the options. No network. |
| `export_flood_maps.py` | The GeoTIFF command. Its options are in the table below. |
| `flume_prep/flood_maps.py` | The rasters.txt record, the plotfile grid (`MapGrid`) and its check, the maps with their no-data, and the GeoTIFF files written together. |
| `tests/test_export_flood_maps.py` | 17 tests of the maps on hand-made plotfiles, each cell its own value. No network. |
| `prepare_burn.py` | The burn severity command. Its options are in the table below. |
| `flume_prep/burn.py` | The MTBS codes, the class map, the dNBR thresholds, the fraction consumed of a FLARE run, and the classes on the grid. |
| `tests/test_prepare_burn_flare.py` | 32 tests of `--source flare` on hand-made FLARE fire plotfiles, each grid cell's class written out by hand: the fraction of each cell, a fraction on each threshold, cells with no fuel, the centre rule and the class of the largest area, cells longer in y than in x, strips longer than a grid cell in one direction (the class of the largest area), only `fire_fuel_load` kept in memory, another VisMF header version, `--offset`, a fire grid away from its origin, boxes in 4-byte reals, and every check that must stop (a load that grew, negative or not finite, no `fire_fuel_load`, two fire grids, plotfiles out of order, the options). No network. |
| `tests/test_prepare_burn.py` | 60 tests of the classes on hand-made rasters, each grid cell's class written out by hand: the centre rule, the class of the largest area (a grid moved 0.1 m, a tie), thresholds at their edges (float32 too), refused codes under and beside the grid, cells past the raster's edge, a mosaic in another coordinate system (a refused cell found across it, finer or coarser measured where the grid lies), NetCDF codes, no-data tags, the options, and failures while writing and renaming. No network. |
| `prepare_moisture.py` | The starting-moisture command. Its options are in the table below. |
| `flume_prep/moisture.py` | NWM land files: the archive URLs and times, the download, the layer weights, `SOIL_M` at the cell centres, the porosity and the deficit. |
| `tests/test_prepare_moisture.py` | 18 tests on synthetic NWM land files in the layout of the real ones, the deficit of every cell worked out from the file's GeoTransform with pyproj: the layer weights, the archive URLs and times, depths of 0.1 to 2.0 m on a UTM grid, a grid on the NWM cells, float32 coordinates across 2^21 m, a uniform file, the porosity as a value, a grid and a table, cells wetter than their porosity, no-data in a layer below and above `--depth`, the units, the layers and the times of the file, the options, a file reused from `--data` and its valid time, moisture outside 0 to 1 (a lost `scale_factor` or `_FillValue`), each mistake that must stop before a download (the porosity, a grid outside CONUS, a time in the future), a download cut short by a local server, and a failure while writing. No network; skipped without netCDF4. |
| `prepare_soil_start.py` | The command for the starting water of the soil stores. Its options are in the table below. |
| `flume_prep/soilstart.py` | The two soil stores stepped over the rain grids, the reader of a rain index, and the grids on the run's cells by FLUME's rules: the cell that holds the centre, or the area mean. |
| `tests/test_prepare_soil_start.py` | 112 tests against closed forms and hand-worked days: a made year with a wet winter and a dry summer, two starts that meet after two years and not after one, rain and draining, a full layer, no layer, the infiltration limit, evaporation in each of its three branches, a table of rates averaged over each step, a missing day of rain or evaporation, the deep loss, the headers FLUME reads, centres on and near raster edges, rain averaged over a cell, a layer written no higher than its capacity, a rain that is too short, the difference between the two starts, a directory that cannot take the files, a failure between the renames, and every option, index line and grid that must stop. No network. |
| `tests/test_export_erad.py` | 22 tests of the export on hand-made gauge files and plotfiles; `test_erad_reads_the_hazard_system` needs the erad package (Python 3.10 or later) and is skipped without it. No network. |

Needs Python 3.9 or later with numpy, scipy, rasterio (on GDAL 3.5 or
later), pyproj, shapely 2, geopandas and pandas. A NetCDF bed or land
cover also needs netCDF4, and so does `prepare_moisture.py`. The tests also need pytest.
`prepare_design_storm.py` needs numpy only, and so does
`run_scenarios.py` when a row has a storm (the standard library
otherwise). `prepare_unit_hydrograph.py` needs numpy only, and pyproj
with `--basin-crs`.

### What each step does

| Option | Writes | How a grid cell gets its value |
| --- | --- | --- |
| `--bed 3dep` or `--bed FILE` | `bed.asc` (m) | The mean of the DEM cells inside it, when the DEM is on the run's coordinate system and its cells tile the grid cell. Otherwise GDAL's area-weighted average, or, when the DEM is coarser than the grid, GDAL's bilinear interpolation (an average would copy one DEM cell onto several grid cells and make steps). A cell that touches missing data stops the script. |
| `--buildings FILE` | `buildings.asc` | A building when its centre is inside a footprint or on its edge, and not inside a hole. With `--height-field`, the height (m) above the ground of the tallest footprint there; without it, a mask of 0 and 1 for `flume.buildings.height`. In mask mode `rasters.inputs` sets that key to `SET_BUILDING_HEIGHT`, which FLUME cannot read as a number, so the run stops until you set it. |
| `--landcover nlcd` or `--landcover FILE` | `landcover.asc` (class) | The class of the raster cell that holds its centre, when the grid is finer than the raster; a centre on a raster edge takes the cell east or north of it, as FLUME does. Otherwise the class that covers the largest part of the cell (each class's area fraction from GDAL's average of a 0/1 mask; a tie goes to the lowest class). A cell that covers any no-data, or reaches past the raster's edge, stops the script; across coordinate systems the no-data is first widened by one raster cell, since GDAL's footprint of a cell is approximate there. Whether the grid is finer is measured on the raster's cells where the grid lies. |
| `--manning-table CSV` | `manning.asc` (s/m^(1/3)) | The `manning` value of its class. |
| `--canopy-table CSV` | `canopy.asc` (mm) | The `capacity` value of its class; with `--buildings`, 0 in the building cells, whose roofs have no canopy (`rasters.txt` counts the cells this changes), so the value of a developed class is that of its ground between the buildings. `rasters.inputs` names it as `flume.interception.capacity_file`, which needs rain. |
| `--stream-area KM2` | `streams.asc` (0 or 1) | 1 where at least `KM2` of the grid drains through the cell. The drainage is that of the bed as `bed.asc` holds it (4 decimals), through the four faces of a cell, as FLUME moves water: a priority flood from the edge of the grid (Barnes, Lehman and Mulla 2014) raises each hollow to its spill level, and a cell drains to the steepest of the face neighbours the flood reached before it. Inside a filled hollow the flood takes the lowest bed first, so the stream crosses a hollow along its low cells; row and column decide only between cells of the same bed level. Only cells of the grid count towards the area. On 1000 x 540 cells the drainage takes about 8 s and 170 MB, twice the time with `--breach-streams`; the time and the memory grow with the number of cells (about 8 GB at 5000 x 5000, an estimate). |
| `--breach-streams` | `bed.asc` | Going down every stream, a stream cell higher than the stream cell that drains to it is lowered to that cell's level (where streams join, to the lowest of them). This is a running minimum: one low cell sets the level of the stream after it until the bed falls below it, so a hollow of 5 m on a slope of 0.02 leaves a level reach of about 250 m. Only stream cells change, only downward, and each takes a level the bed already had. `rasters.txt` gives the number of cells lowered, the deepest cut, the volume cut, and the volume between the bed and its spill levels before (whole grid, and on the stream cells) and after. |
| `--stream-manning N` | `manning.asc` | `N` on the stream cells, in place of the value of their land cover. |
| `--stream-slopes` | `stream_slopes.asc` | -n in the nth stream cell (by rows, from the south), n in every cell whose water meets that stream cell first, 0 where it leaves the grid without meeting one. For `flume.soil_water.stream_file`, which `rasters.inputs` names in a comment. A building cell of `--buildings` is not a stream cell here (it takes no water): its slope goes on to the next stream cell below. Stops where no stream cell is left. The file is for this grid; a run on another domain or cell size needs its own. |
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
by default any such value under the rain grid stops the script, with the
number of MRMS and rain cells; no missing value is taken as 0 (see Missing
values for `--missing`). A file that is not
there stops it, with a list of the times. A damaged or empty file stops it,
with its name. The grids are written into `rain.part`, which replaces
`rain` only at the end, and the old `rain.inputs` and `rain.txt` are
removed first, so a run that stops leaves no index that mixes two runs.
A run that stops also leaves the `rain` folder of an earlier run in `--out`
as it was, without `rain.txt`: those grids are of the earlier run and its
options (with `--missing zero` or `previous`, they may hold filled
values), not of the run that stopped.

**Missing values.** `--missing` says what a missing MRMS value under the
rain grid does:

| `--missing` | Effect |
| --- | --- |
| `stop` (default) | The script stops, as above. The files written are those of a run without the option. |
| `zero` | A missing MRMS cell takes 0. |
| `previous` | A missing MRMS cell takes the value the same cell had in the file before. A value that was itself filled is carried on, for as many files as the cell stays missing. A missing value in the first file stops the script: there is no file before it. Start one step later, or give `zero`. |

The fill is made on the MRMS cells, before the area weights: a rain cell
cut by an MRMS edge mixes filled and read values. A missing value outside
the rain grid is neither filled nor counted. A fill is rain that was not
measured, so it is never silent. The script prints one line for each file
with a fill, and `rain.txt` gains these lines after `mrms_window` (here
for `--missing previous` on three 15-minute files, two of them with gaps):

    missing previous (a missing MRMS value under the rain grid takes the value of the same MRMS cell in the file before)
    missing_filled_files 2 of 3
    missing_filled_file MRMS_RadarOnly_QPE_15M_00.00_20230929-123000.grib2.gz mrms_cells 1 rain_cells 6
    missing_filled_file MRMS_RadarOnly_QPE_15M_00.00_20230929-124500.grib2.gz mrms_cells 2 rain_cells 7
    missing_filled_mrms_cells 3
    missing_filled_rain_cells 13
    missing_previous_longest_run 2 files (1800 s)

`rain_cells` counts the rain cells that share area with a filled MRMS cell.
The two sums are over the files: a cell filled in two files counts twice.
`missing_previous_longest_run` is written with `previous` only: the largest
number of files in a row over which one MRMS cell was filled, and that
number times the product's step. The oldest value used was read that long
before the interval it stands in for; a cell that is read again starts
from 0. The script prints the same line at the end when it is not 0.
With `zero` or `previous` and no gap, the lines are there with counts of 0
and the grids are those of a run without the option. With `stop`, or
without the option, `rain.txt` has none of these lines. A file that is not
there still stops the script with every value of `--missing`.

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

**Suction and deficit** (`prepare_rasters.py`). FLUME's Green-Ampt model
also needs `flume.infiltration.green_ampt.suction` and `.deficit`. The tool
leaves them as one value each in the deck; `rasters.inputs` says so in a
comment.

### Options

| Option | Default | Allowed values and effect |
| --- | --- | --- |
| `--crs` | required | A projected coordinate system in metres, such as `EPSG:26918`. Downloads need an EPSG code. |
| `--lower X0 Y0` | required | The lower left corner of the grid (m). Finite. |
| `--cells NX NY` | required | Whole numbers from 1 to 2^30. |
| `--cell DX` | required | The cell size (m). Finite, above 0. |
| `--out DIR` | required | Where the grids, `rasters.inputs` and `rasters.txt` go. All are written as `.part` files and renamed at the end, `rasters.txt` last: a run that stops leaves `--out` as it was. |
| `--data DIR` | none | With `--bed 3dep`, `--landcover nlcd` or `--soil ssurgo`, and required there: where downloads go and are read from. Not allowed without them. |
| `--download` | off | With `--data`: fetch `dem_3dep.tif`, `nlcd_<year>.tif` and `ssurgo.geojson` into `--data` before reading them, each with a `.request.json` record of the grid and the request. Each file is written under a temporary name of the run's own (`part.<pid>.<id>.<name>`) and renamed when complete; a download that fails, or is stopped with Ctrl-C, leaves the old file and its record as they were and no temporary file (a process that is killed can leave one; it is never read). Without it, they must already be there, downloaded for the same grid, DEM cell and year; otherwise the script stops. |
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
| `--canopy-table` | none | With `--landcover`: a CSV with the header `class,capacity`, the storage capacity of the canopy in mm of water over the whole cell. Values finite, at least 0. Every class on the grid must have a row. The values are yours; none is built in, and none is derived from leaf area. |
| `--stream-area` | none | With `--bed`: the drainage area (km2) from which a cell is a stream cell. Finite, at least one cell (`DX`^2); a value no cell of the grid reaches stops the script. Writes `streams.asc`. Without it no file changes. |
| `--breach-streams` | off | With `--stream-area`: lower the stream cells of `bed.asc` that stand above the stream cell upstream of them. |
| `--stream-manning` | none | With `--stream-area` and `--manning-table`: Manning's n of the stream cells. Finite, above 0, at most 1. |
| `--stream-slopes` | off | With `--stream-area`: write `stream_slopes.asc`, the stream cell each cell drains to. At most 16777216 stream cells. |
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

### What FLASH showed over an area

FLASH (Flooded Locations and Simulated Hydrographs) is NOAA's flash-flood
system: it runs over the conterminous US on cells of 0.01 degree, starts
every ten minutes, and takes MRMS radar rain. `read_flash.py` writes what
its files held over a small area, as a table to set beside a FLUME run:

```bash
python3 tools/read_flash.py --box -73.99 40.67 -73.97 40.68 \
    --start 2021-09-01T21:00 --end 2021-09-02T07:00 --data flash --download \
    --out flash.csv --products CREST_UNITQ SAC_UNITQ HP_UNITQ ARI01H ARI03H FFG01H
```

`--out` receives one line for each time and, for each product, the highest
and the lowest value over the cells that touch the box and the number of
cells with a missing value (below 0). A value is empty when every cell is
missing, and all three are empty when the bucket has no file of that time;
the screen names each such time. The first two lines give the cells and the
units.

| `--products` | Every | What it is |
| --- | --- | --- |
| `CREST_UNITQ`, `SAC_UNITQ`, `HP_UNITQ` | 10 min | `MAXUNITSTREAMFLOW`: the highest flow from 30 min before the run of the model to 12 h after it, over the drained area, m3/s/km2, with the CREST, SAC and HP water balances. HP lets nothing soak in |
| `CREST_Q`, `SAC_Q`, `HP_Q` | 10 min | `MAXSTREAMFLOW`: the same as a flow, m3/s |
| `ARI30M`, `ARI01H`, `ARI03H`, `ARI06H`, `ARI12H`, `ARI24H` | 2 min | `QPE_ARI`: the return period of the rain of the last 30 min to 24 h, years. Values stay at 200 in the files read |
| `FFG01H`, `FFG03H`, `FFG06H` | 2 min | `QPE_FFG`: the rain of the last 1, 3 or 6 h over the flash flood guidance. The files call the unit "non-dim"; the values (up to 175 in Brooklyn on 2 September 2021) are taken as percent |

What to keep in mind. A flow is the highest over a window, 30 min before the
model runs to 12 h after (product guide of NOAA's Warning Decision Training
Division, <https://vlab.noaa.gov/web/wdtd/-/maximum-unit-streamflow>, read
on 28 December 2026). It is mostly what the model expects from the rain so
far, not the flow at the time of the file, and the file does not say when in
the window it falls. The time
is the file's valid time; the archive does not say when a forecaster could
see it. A cell is about 1 km, so the flow is of the model's drainage at
that scale, not of a street. A flow over several cells is that of the cell
with the most, often one that drains ground outside the box: draw the box on
the cells that hold the place, not around it. The files are
of the whole country (0.1 to 2 MB each in the case above); they are kept in `--data` and
not fetched twice. Reading takes about half a second a file.

| Option | Default | Allowed values and effect |
| --- | --- | --- |
| `--box LON0 LAT0 LON1 LAT1` | required | degrees, west and south negative; `LON0 < LON1`, `LAT0 < LAT1`, inside the FLASH grid (-130 to -60, 20 to 55); at most 10000 cells. A cell that only shares an edge with the box is not read. |
| `--start`, `--end` | required | UTC, `YYYY-MM-DDTHH:MM`, both read. `--start` on the step of every product asked for; from 14 October 2020, the start of the bucket. `--end` a whole number of `--every` after `--start`. At most 50000 files over all products. |
| `--every MIN` | 10 | whole minutes, 1 or more, a whole multiple of the step of every product asked for. |
| `--products NAME ...` | `CREST_UNITQ SAC_UNITQ HP_UNITQ ARI01H FFG01H` | names of the table above, none twice. |
| `--data DIR` | required | the files are in `DIR/<product>/` under their names in the bucket. |
| `--download` | off | fetches the files that are not in `DIR`. Without it a file that is not there stops the script. |
| `--out FILE` | required | the table; an earlier one is removed first, so a script that stops leaves none. A directory stops. |

### Forecast rain from HRRR

`--hrrr CYCLE` takes the rain from a forecast of the High-Resolution Rapid
Refresh (HRRR), the 3 km model of NOAA over the conterminous US, started
every hour. For example, four forecasts of the storm of 13 February 2025
over the basin of `Tests/EatonLasFlores`:

```bash
python3 tools/prepare_rain.py --crs EPSG:26911 \
    --lower 395900 3784950 --cells 180 490 --cell 5 --rain-cell 100 \
    --start 2025-02-13T18:00Z --end 2025-02-14T03:00Z \
    --hrrr 2025-02-13T12:00Z --members 4 --data data --download --out hrrr
```

**What is read.** The total precipitation (APCP, kg m-2 = mm) of each
interval of the cycle over `--start` to `--end`: with `--hrrr-step 60`
(the default) the message `{h-1}-{h} hour acc fcst` of the file of
forecast hour h (`hrrr.tCCz.wrfsfcfHH.grib2`), with `--hrrr-step 15` the
message `{m-15}-{m} min acc fcst` of the sub-hourly file
(`wrfsubhfHH.grib2`), which holds it from 2 December 2020 on. A depth D of
S minutes becomes the rate D 60/S mm/h, held over its interval. The run's
`--start` must be at or after the cycle and both times on the steps of the
cycle; the forecast must reach `--end`. HRRR runs to 18 h every hour (15 h
in 2014-2016), and to 48 h at 00, 06, 12 and 18 UTC since December 2020
(36 h from July 2018); its 15-minute files go to 18 h. The script stops
beyond 48 h, or 18 h for 15-minute rain, at once. Within that, the length
depends on the cycle, and the bucket lacks some files (12 UTC on
12 July 2018 has none past 14 h): before it fetches anything, the script
reads the index of each member's last file, and stops with its address if
the bucket does not hold it. Without `--download`, every member's messages
must be in `DIR/hrrr/` before anything is written.

**Files.** Each message is kept in `DIR/hrrr/` as
`hrrr.<YYYYMMDD>.t<HH>z.apcp<step>m.m<minute>.grib2`, the minute that ends
its interval. With `--download` only the rain message of each file is
fetched, by the byte range its `.idx` file gives: about 0.5 MB in place of
about 130 MB. The index must hold exactly one such message, and the bytes
received must be one whole GRIB2 message of the length it states, or the
script stops. A message already in `DIR/hrrr/` is not fetched again.

**Checks.** Each message must be APCP in kg m-2, its reference time the
cycle, its interval the one asked for (GDAL's `GRIB_FORECAST_SECONDS` the
start and `GRIB_VALID_TIME` the end), on HRRR's Lambert conformal grid of
3 km cells, and every message on the grid of the first. The area weights
are those of MRMS, with the HRRR cells drawn in the run's system. A value
below 0 or not finite under the rain grid stops the script.

**Members.** `--members N` (1 to 24) takes the cycles CYCLE, CYCLE - 1 h,
..., CYCLE - (N-1) h: a time-lagged ensemble, each forecast of the same
period made from older data. Every member must cover the period; the
script checks them all, as above, before it fetches anything. With N > 1 each member
is written to `OUT/hrrr_t<YYYYMMDDHH>/` (its `rain/`, `rain.inputs` and
`rain.txt`), and `OUT/members.txt` lists each member's depths and the
spread of the mean depth. `OUT/members.csv` is written last, a scenario
table for `run_scenarios.py` (group `hrrr`, the member's `rain.inputs` as
its file, and as tags its cycle and `first_lead_h`, the forecast hour of
the file that holds its first interval):

```text
name,group,files,tag_cycle,tag_first_lead_h
hrrr_t2025021312,hrrr,hrrr_t2025021312/rain.inputs,2025-02-13T12:00Z,7
hrrr_t2025021311,hrrr,hrrr_t2025021311/rain.inputs,2025-02-13T11:00Z,8
```

Add the columns of your run (such as `flume.stop_time`) to it, or give its
rows with the `files` of your own table. `run_scenarios.py` then runs one
case per member and gathers the spread of the results. By default the
members are weighted equally; HRRR gives no weight or probability to a
member. `--member-weights age` adds a last column `weight` to
`members.csv` (and to `members.txt`, with a line that states the law):
`2^(-a / H)` for a member whose cycle is `a` hours before `--hrrr`, `H`
the hours of `--weight-half-life`. With `--members 3 --member-weights age
--weight-half-life 2` the weights are 1.0, 0.7071067811865476 and 0.5.
The reason for a weight by age is that an older cycle covers the same
window with a longer lead. The law and `H` are a choice of the user, not a
calibrated weighting; `--weight-half-life` has no default. Unequal weights
lower the effective number of members, (sum w)^2 / sum w^2, which
`members.txt` states on its weight line: 24 members with `H` = 2 h count
as about 5.8 and the newest holds 0.29 of the weight; with `H` = 0.5 h
they count as about 1.7. `run_scenarios.py` uses the column
in its exceedance fractions (see Exceedance fractions). With `equal`, or
without the option, `members.csv` and `members.txt` are byte for byte
those of the earlier version. A
run into an `--out` of an earlier run removes the outputs of the other
layout: the members, `members.csv` and `members.txt` for one member, the
top-level `rain/`, `rain.inputs` and `rain.txt` for several, and the
members an earlier run had beyond this one's. Other files are kept.

`depth_mean_mm` is the mean, over the run's domain, of the rain FLUME
applies: a rain cell larger than the run's cells that reaches past the
domain counts only its part inside. It is not the mean of the HRRR cells
over the domain; the two differ where the rain cells overhang it.

### Rain from AORC

`--aorc` takes the hourly rain of the Analysis of Record for Calibration
(AORC) of the NOAA Office of Water Prediction, version 1.1: an analysis of
surface weather over the conterminous US on a longitude-latitude grid of
0.008333 degree (about 1 km), every hour from February 1979 on. It is the
rain that forces the retrospective runs of the National Water Model, and
it covers the storms before MRMS (October 2020 on the bucket) and HRRR
(2014). For example, the storm of September 2013 over Bear Creek
(`Tests/BearCreek`):

```bash
python3 tools/prepare_rain.py --crs EPSG:26913 \
    --lower 443390 4377660 --cells 927 505 --cell 30 --rain-cell 120 \
    --start 2013-09-12T18:00Z --end 2013-09-14T12:00Z \
    --aorc --data data --download --out rain
```

**What is read.** `APCP_surface`, the total precipitation of one hour
(kg m-2 = mm), of each hour from `--start` to `--end`, which must both be
on whole hours. Its depth is the rate in mm/h, held over the hour. The
time of a value is the end of its hour. Checked against the hourly gauge
of the U.S. Climate Reference Network at Boulder 14 W (whose times are the
ends of the hours) for 9 to 17 September 2013: the correlation of the
hourly rain is 0.88 with the times as read, 0.64 with AORC an hour
earlier and 0.58 an hour later. The store of a year holds the hours that
end in it, from 00:00 on 1 January; a period across the new year reads two
stores, which must be on the same grid.

**Files.** The bucket holds one Zarr store per year,
`https://noaa-nws-aorc-v1-1-1km.s3.amazonaws.com/<year>.zarr/`. With
`--download` the script copies into `DIR/aorc/<year>.zarr/` the metadata
of the store, its coordinate arrays (about 100 small files) and only the
chunks of `APCP_surface` under the rain grid in the hours asked for. A
chunk is a block of hours (144 in 2013) by 128 x 256 cells, 0.1 to 2 MB.
The Bear Creek example fetches 139 files. A file already there is not
fetched again. Without `--download` every chunk needed must be there: GDAL
would fill a missing chunk with the fill value, so the script stops
instead. GDAL's Zarr driver (through rasterio) reads the local copy.

**Checks.** The variable must have the axes time, latitude, longitude,
units `kg/m^2`, 16-bit integers with a scale factor, and evenly spaced
latitudes and longitudes 0.008333 degree apart; each hour must be in the
time axis, and no cell read may hold the missing value. The area weights
are those of MRMS, with the AORC cells drawn in the run's system. A rain
grid that reaches outside the AORC cells stops the script.

AORC is an analysis, made from gauges, radar (Stage IV from 2002) and
other analyses; in steep terrain away from gauges it can differ from the
rain that fell. For 9 to 17 September 2013 at Boulder 14 W it gives 262 mm
against the gauge's 212 mm.

### Options of prepare_rain.py

`--crs`, `--lower`, `--cells` and `--cell` are those of
`prepare_rasters.py`.

| Option | Default | Allowed values and effect |
| --- | --- | --- |
| `--start` | required | Time 0 of the run, UTC: `YYYY-MM-DDTHH:MM`, with `:SS`, `Z` or `+00:00` if you like. Another offset stops. For MRMS, a whole multiple of the product's step past midnight. |
| `--end` | required | The end of the rain, as `--start`. After `--start`. For MRMS, a whole multiple of the step past midnight, and at most 50000 files from `--start`. |
| `--rain-cell` | the run cell | The rain grid's cell (m). A whole multiple of `--cell`. |
| `--data DIR` | none | MRMS rain: the files are read from `DIR/<product>/` under their MRMS names, `MRMS_<product>_00.00_<YYYYMMDD>-<HHMMSS>.grib2.gz` or the same without `.gz` (not both). With `--hrrr`, the messages are read from `DIR/hrrr/`; with `--aorc`, the stores from `DIR/aorc/<year>.zarr/`. Exactly one of `--data` and `--netcdf` is required. |
| `--product` | `MultiSensor_QPE_01H_Pass2` | With `--data`: `MultiSensor_QPE_01H_Pass2`, `RadarOnly_QPE_15M` or `PrecipRate`. Not allowed with `--netcdf`, `--hrrr` or `--aorc`. |
| `--missing` | `stop` | MRMS rain only: `stop`, `zero` or `previous`, what a missing MRMS value under the rain grid does (see Rain from MRMS, Missing values). Any other value stops the script. Not allowed with `--netcdf`, `--hrrr` or `--aorc`. |
| `--download` | off | With `--data`: fetch each file not yet in `DIR/<product>/` from the NOAA bucket on AWS, which starts on 14 October 2020. A file that is not there, or is not gzip, stops the script. With `--hrrr`: fetch the rain message of each interval not yet in `DIR/hrrr/` from the HRRR bucket, which starts on 30 July 2014. With `--aorc`: fetch the metadata of each year's store and the chunks under the grid not yet in `DIR/aorc/`. Not allowed with `--netcdf`. |
| `--aorc` | off | AORC hourly rain, with `--data`: `--start` and `--end` on whole hours, from 1 February 1979 00:00 UTC and not in the future. Not allowed with `--netcdf`, `--hrrr`, `--hrrr-step`, `--members` or `--product`. |
| `--hrrr CYCLE` | none | HRRR forecast rain, with `--data`: the cycle, UTC, on a whole hour, from 30 July 2014 and not in the future; at or before `--start`. |
| `--hrrr-step` | `60` | With `--hrrr`: `60` or `15`, the minutes of each rain interval. 15 needs cycles from 2 December 2020 on. `--start` and `--end` must be whole steps from each cycle, and `--end` at most 48 h after it (18 h with 15), and within the forecast the bucket holds. |
| `--members` | `1` | With `--hrrr`: from 1 to 24, the number of cycles, each one hour before the last. Above 1, one folder per member and `members.csv` (see above). |
| `--member-weights` | `equal` | With `--members` of 2 or more: `equal` (no column `weight` in `members.csv`) or `age` (a column `weight`, `2^(-a / H)`, `a` the hours of the member's cycle before `--hrrr`). Given with one member, or without `--hrrr`, it stops the script. |
| `--weight-half-life H` | none | With `--member-weights age`, and required there: `H` in hours, finite and above 0, and long enough that the weight of the oldest member is above 0 in double precision. Given without `age`, it stops the script. |
| `--netcdf FILE` | none | NetCDF rain: a CF NetCDF file (NetCDF-3, or NetCDF-4 named `.nc`, `.nc4`, `.cdf` or `.netcdf`). |
| `--rain-var` | none | With `--netcdf`: the rain variable. Not empty; must be a variable of the file. Required when the file has more than one candidate. Not allowed with `--data` or `--hrrr`. |
| `--time-label` | none | With `--netcdf`, a file without time bounds, and required there: `end` or `start`, the end or the start of the interval each value holds over. Not allowed with time bounds, with `--data` or with `--hrrr`. |
| `--out DIR` | required | With `--members` above 1, one folder per member, `hrrr_t<YYYYMMDDHH>/`, holding what follows, and `members.txt` and `members.csv` (see Forecast rain from HRRR). Otherwise: where `rain/index.txt`, the grids `rain/rain_<interval start>.asc`, `rain.inputs` and `rain.txt` go. `rain.txt` records the grid, the source and its date (for MRMS the product, for HRRR the cycle, step and leads, for AORC the hours and chunks, for NetCDF the variable, its units and intervals), the times, the mean depth over the domain (`depth_mean_mm`), the largest depth and the largest rate. |

### Wind and pressure from a NetCDF file

`prepare_surge.py --netcdf FILE` reads the wind and the air pressure of a
CF NetCDF file with netCDF4, as a NetCDF bed is read. Each variable has one
time dimension, whose coordinate has units `<unit> since <date>`, and two
dimensions in x and y; any other dimension must have one value. Its grid,
coordinate system, packing and fill values are read as for a NetCDF bed,
its times (calendar, units, rounding of large numbers) as for NetCDF rain.

**Variables.** Without options, the wind in x is the one variable whose
`standard_name` is `eastward_wind`, `x_wind` or `grid_eastward_wind`, the
wind in y the one with `northward_wind`, `y_wind` or
`grid_northward_wind`, and the pressure the one with
`air_pressure_at_mean_sea_level` or `air_pressure_at_sea_level`. None, or
more than one, stops the script and asks for `--wind-vars U V` or
`--pressure-var NAME`. `--fields` picks what is written.

**Units.**

| Field | `units` | m/s or Pa in one unit |
| --- | --- | --- |
| wind | `m/s`, `m s-1`, `m/sec`, `meter/second`, `metre/second`, `meters/second`, `metres/second` | 1 |
| wind | `km/h`, `km h-1`, `km/hr`, `km hr-1` | 1/3.6 |
| wind | `kt`, `kts`, `knot`, `knots` | 1852/3600 |
| wind | `mph`, `mi/h`, `mi h-1` | 0.44704 |
| pressure | `Pa`, `pascal`, `pascals` | 1 |
| pressure | `hPa`, `mbar`, `millibar`, `millibars`, `mb` | 100 |
| pressure | `kPa` | 1000 |

Spelling is free of case, `**` and `^`, as for rain. Other units, or none,
stop the script.

**What is refused.** A pressure whose `standard_name` is
`surface_air_pressure` or `air_pressure`: the pressure at the ground falls
with the height of the ground, about 12 Pa per m, so its gradient would
push the water uphill, towards the lower pressure on high ground, where the
air at rest does not. FLUME's pressure is that at its datum,
taken here as mean sea level. A pressure with no `standard_name` is taken
as the pressure at mean sea level, and `surge.txt` says so. A wind whose
coordinate with `standard_name` `height` is not 10 m (FLUME's wind is at
10 m above the water); with no such coordinate the wind is taken as at
10 m, and `surge.txt` says so. A variable whose `cell_methods` give its
time dimension a method other than `point` (as `time: mean`): FLUME runs
between values at points in time, and a mean over an hour has no one time;
taken at the end of its hour it would be half an hour late, about 9 km for
a storm moving at 5 m/s. A variable with no `cell_methods` (as in many
reanalysis files) is taken as values at points in time, and `surge.txt`
says so.

**Direction of the wind.** The two components are turned onto the x and y
axes of the run. The frame they are in comes from their `standard_name`:
`eastward_wind` and `northward_wind` are east and north, `x_wind`,
`y_wind`, `grid_eastward_wind` and `grid_northward_wind` the x and y axes
of the file's grid. Without a `standard_name`, a file in longitude and
latitude has east and north as its axes; a projected file stops the script
and asks for `--wind-frame earth` or `grid`. On longitude and latitude axes
the two frames are the same, and either `--wind-frame` is taken. On a
projected file `--wind-frame` wins over the `standard_name`, and
`surge.txt` says so. Two components in different frames, or given in the
wrong order, stop the script. At each output cell the
unit vectors of the frame's two directions are found in the run's system by
central differences through the projection, and the wind is
`u e1 + v e2`. In UTM east and north are turned by the meridian
convergence (about 0.65 degrees at 74 degrees west and 40.6 north in UTM
zone 18). The speed is kept where the two directions are at right angles:
in any conformal projection (UTM, Lambert conformal, polar stereographic,
Mercator) and for east and north in most conic projections. A model grid on
a sphere taken into a run on WGS84 is about 0.1 degree off a right angle;
`surge.txt` records the turn and how far the two directions are from a
right angle.

Models on a Lambert conformal or polar stereographic grid (HRRR or WRF, for example)
often store the wind along the grid, and some converters still label it
`eastward_wind`. Over New York the two frames of such a grid differ by
about 15 degrees, and the file cannot show which one it holds. Check the
model's documentation; for winds along the grid give `--wind-vars` and
`--wind-frame grid`.

**Grids.** The output grid has cells of `--surge-cell` m from one cell west
and south of the run's corner, over the run and one cell more on each side,
so FLUME's own interpolation near the edge reads values of the file. Its
default is a quarter of the file's spacing near the centre of the run (the
smaller of the two spacings of the wind in x, or of the pressure when only
the pressure is written), in whole metres and at least `--cell`. FLUME
interpolates these grids once more to its cells; with cells of a quarter of
the file's spacing that second step smooths little. With cells as coarse as
the file it lowers the peak pressure gradient of a hurricane on a 0.25
degree file by about 15% more. A `--surge-cell` coarser than the file's
spacing stops the script, as it would skip cells of the file. Each output value is the bilinear mean of the four
file values around its centre, found in the file's system. A centre outside
the file's centres, or a fill value with a weight above 0, stops the script
with the variable, the time index and the output cell. Every wind in x and
in y must be from -200 to 200 m/s, and every pressure from 80000 to 110000
Pa, as FLUME checks; a value outside stops the script with its time and
cell. With wind and pressure both, they share the output grid; each may
have its own times. A run that crosses the seam of the file's longitudes
(longitude 0 in a file from 0 to 360, or 180 in one from -180 to 180) stops
with the coverage message: roll the file's longitudes first.

**Times.** The times written are those of the file, from the last at or
before `--start` to the first at or after `--end`; the file must cover
`--start` to `--end`. A time before `--start` is written as a negative
number of seconds, which FLUME takes. The grids are written with 6
significant digits for the wind and 10 for the pressure (0.0001 Pa), so the
rounding adds little to the gradient over small cells. `surge.inputs` sets `flume.surge.interpolation = linear`, as each grid is a value at its
time. It does not set `flume.surge.drag_coefficient`, which
`flume.surge.wind_grids` needs: choose it for the site. A run with
`flume.surge.pressure_grids` cannot have weirs or bridges, and FLUME
stops if the head of the pressure rises from cell to cell by less than 100
times the rounding of the largest bed elevation (lower the datum of the bed,
or use a double-precision build; see `flume.surge.pressure_grids` in the
inputs).

Each field is written to `wind.part` or `pressure.part` and renamed only
when every grid of every field is written. A run that stops removes its
`.part` folders and leaves no index. A run first removes `surge.inputs`,
`surge.txt`, `wind/`, `pressure/` and any `.part` folder in `--out`, so a
run with only one field leaves no folder of the other behind; put the
outputs of two files in two `--out` folders.

### Options of prepare_surge.py

`--crs`, `--lower`, `--cells` and `--cell` are those of
`prepare_rasters.py`; `--start` and `--end` those of `prepare_rain.py`
without the MRMS step.

| Option | Default | Allowed values and effect |
| --- | --- | --- |
| `--netcdf FILE` | required | A CF NetCDF file (NetCDF-3, or NetCDF-4 named `.nc`, `.nc4`, `.cdf` or `.netcdf`). |
| `--fields` | `wind pressure` | `wind`, `pressure` or both: what is written. |
| `--wind-vars U V` | by `standard_name` | The variables of the wind in x (east) and in y (north). Not empty, two different variables of the file. Only with `wind` in `--fields`. |
| `--wind-frame` | from `standard_name` | `earth` (east and north) or `grid` (the file's x and y). Required for a projected file whose components have no wind `standard_name`; wins over the `standard_name` on a projected file (for winds along a model grid labelled `eastward_wind`). Either value on a longitude-latitude file. Only with `wind` in `--fields`. |
| `--pressure-var` | by `standard_name` | The variable of the pressure at mean sea level. Not empty; a variable of the file; not one whose `standard_name` is `surface_air_pressure` or `air_pressure`. Only with `pressure` in `--fields`. |
| `--surge-cell` | a quarter of the file's spacing, whole m, at least `--cell` | The cell of the output grids (m). Finite, above 0, not coarser than the file's spacing at the run's centre, at most 2^26 cells per grid. |
| `--out DIR` | required | Where `wind/index.txt` with `wind_x_<time>.asc` and `wind_y_<time>.asc`, `pressure/index.txt` with `pressure_<time>.asc`, `surge.inputs` and `surge.txt` go. `surge.txt` records the grid, the file, the times, the output grid and where its cell came from, the variables, their units, the frame and turn of the wind, its height, the `cell_methods` of each variable, the number of entries, the largest speed and the range of the pressure. |

### Gauges and high-water marks

USGS stream gauges give the discharge (parameter `00060`, ft^3/s) and the
gage height (`00065`, ft) every 5 to 15 minutes. `prepare_gauges.py` reads
the instantaneous values (statistic `00011`) of [`--start`, `--end`] from
the USGS Water Data API, <https://api.waterdata.usgs.gov/ogcapi/v1>. A river
with no gauge can take its discharge from the GEOGLOWS Hydrological Model
Version 2 instead (see *GEOGLOWS reaches* below). The script writes:

| File | Holds |
| --- | --- |
| `inflow_<name>.txt` | time (s from `--start`) and discharge (m^3/s), for `flume.inflows`; the header names the source |
| `stage_<name>.txt` | time (s) and the observed water-surface elevation (m) |
| `marks.txt` | with `--marks`: each mark in the domain, its x, y, elevation (m) and cell (i, j) |
| `gauges.inputs` | the FLUME keys: `flume.inflows.*`, with `interpolation = linear` for a USGS gauge and `step` for a GEOGLOWS reach, and `flume.gauges.*` |
| `gauges.txt` | the grid, the period, the source, the credit of GEOGLOWS when used, and for each site the number of values, the span, the largest gap, the values not yet approved, the qualifiers, the peak and the volume (inflow) or the datum and the cell (stage) |

**Sites file.** One site a line; `#` starts a comment.

```
# name     site            use     where (m, on --crs)
bronx_q    USGS-01302020   inflow  point 594800 4524500
bronx      USGS-01302020   stage
bronx_up   USGS-01302025   stage   at 594900 4524300 datum=12.5
harbor     USGS-0XXXXXXX   stage   at 594600 4523700 datum=MLLW@8518750  # a placeholder id
trib       GEOGLOWS-760021611  inflow  line 594500 4523700 594500 4523900
```

| Field | Allowed values and effect |
| --- | --- |
| name | Letters, digits and `_`. Names of the same use may not differ only in case. It names the files and the FLUME inflow or gauge. |
| site | A USGS monitoring location id, `USGS-` and the site number, such as `USGS-01302020`; or a GEOGLOWS reach, `GEOGLOWS-` and its 9-digit river id (first digit not 0), such as `GEOGLOWS-760021611`, inflow only. |
| use | `inflow` writes the discharge as an inflow; `stage` writes a gauge and the observed stage. |
| `point X Y` or `line X0 Y0 X1 Y1` | Inflow only, one of them required: where FLUME adds the water. Inside the domain or on its edge; the two ends of a line must differ. |
| `at X Y` | Stage only, optional: where FLUME reads the stage. Without it, the site's own position from the API. Either must be inside the domain. |
| `datum=M` | Stage only, optional: the gauge datum (m) on the datum of the bed, in place of the USGS altitude. A finite number. |
| `datum=NAME@STATION` | Stage only, optional, in place of `datum=M` (at most one `datum=` a line; a second one stops the script and is named): the gauge datum is the tidal datum NAME (`MHHW`, `MHW`, `DTL`, `MTL`, `MSL`, `MLW` or `MLLW`) of the NOAA CO-OPS tide station STATION (7 digits), put on NAVD88 with the station's published datums. Any other name or id stops the script. |
| `scale=F` | Inflow only, optional, after the place: the discharge is multiplied by F, above 0 and at most 10. `prepare_site.py --gauges-source usgs` writes it as the ratio of the drainage areas of the inflow and the gauge. `gauges.txt` and the table's header record it. |
| `lag=S` | Inflow from a USGS gauge only, optional, after the place, before or after `scale=`: s, finite, within 30 days (2592000 s) of 0. The gauge's value of time T is written at T + S, so S above 0 is for a gauge upstream of the inflow and S below 0 for one downstream. The record read is that of [`--start` - S, `--end` - S], moved outward to whole seconds, with 1 h more at each end. `prepare_site.py --gauge-celerity` writes it as the distance along the river over the celerity. `gauges.txt` and the table's header record it. Not for a GEOGLOWS reach. |

**Units and datum.** 1 ft = 0.3048 m exactly, so 1 ft^3/s =
0.028316846592 m^3/s. The stage is the gauge datum plus the gage height.
The gauge datum is the altitude of the site in the API (ft) when its
vertical datum is NAVD88, the datum of 3DEP; another datum stops the script
unless the line gives `datum=M` or `datum=NAME@STATION`.

**A gauge on a tidal datum.** With `datum=NAME@STATION` the gage height is
taken as a height above the tidal datum NAME of the CO-OPS station, and

$$z = h + \Delta, \qquad \Delta = D - N$$

where $z$ is the water-surface elevation on NAVD88 (m), $h$ the gage height
(m), and $D$ and $N$ the heights of the tidal datum and of NAVD88 in m
above the station datum, from
`https://api.tidesandcurrents.noaa.gov/mdapi/prod/webapi/stations/<id>/datums.json?units=metric`.
The station's own zero cancels in the difference. At The Battery, New York
(8518750, epoch 1983-2001) MLLW is 1.002 m and NAVD88 1.848 m, so
$\Delta = -0.846$ m: 1 m above MLLW is 0.154 m on NAVD88. The USGS altitude
is not used, as with `datum=M`. The answer is kept in
`DIR/coops/datums_<station>.json`; the header of the stage table and
`gauges.txt` record the station, $D$, $N$, the tidal epoch NOAA reports and
the day of the download. The script stops when the station has no NAVD88
value (Hawaii, the Pacific islands, Puerto Rico and the Virgin Islands,
which are on PRVD02 and VIVD09, part of Alaska, some Gulf Coast stations)
or its orthometric datum is not NAVD88, when it has no datum of
that name (a Great Lakes station holds a low water datum, `GL_LWD`, and no
tidal datum) or more than one, when the answer is not in metres, when a value
is not a finite number, and when $|\Delta|$ is above 20 m. The ranges and
intervals in the same answer (`GT`, `MN`, `DHQ`, `DLQ`, `HWI`, `LWI`) are
not levels and are not accepted as NAME. NAME is in upper case; a
`datum=` value that is not a number is read as NAME@STATION.
$\Delta$ holds only if the gauge's datum is the same tidal datum, of the
same epoch, as the one the station publishes. Most stations are on the
epoch 1983-2001, not all: Grand Isle, Louisiana (8761724) answered a
modified epoch, 2012-2016, on 22 December 2026. NOAA's values change when
it updates the epoch or the vertical datum; the record in `DIR/coops/`,
with its day, keeps a run reproducible and is not fetched again until it
is deleted. The datums hold at the station: a
gauge away from it has another tide, so $\Delta$ is an estimate there.
The Battery (8518750) and Kings Point, New York (8516945), about 24 km
apart, have MLLW at -0.846 m and -1.282 m on NAVD88, 0.44 m apart, and MSL
at -0.063 m and -0.096 m, 0.033 m apart: the low- and high-water datums
move with the tide range, MSL much less.
For a gauge whose zero is a known height above a tidal datum, add that
height to the $\Delta$ of `gauges.txt` and give the sum as `datum=M`.

**Checks.** Every record is read and checked, and every table made,
before any file is written; the tables, `marks.txt`, `gauges.inputs` and
`gauges.txt` of an earlier run in `--out` are then removed, so none is left
to mix with the new ones. Each value must be a finite number with the unit
of its parameter, at a time with an offset from UTC. The values are put in
time order, and two at the same time stop the script. A negative
discharge (a tidal site) stops the script, since FLUME's inflows take
discharges of at least 0; the message gives the number of negative values
and the lowest, counted over the values the table would hold (with `lag=`,
those kept after the move). A tidal site serves as a `stage`: its `stage_<name>.txt`
is in the format of a level file and can be the `flume.bc.<name>.file` of
a `stage` boundary segment, which takes levels below 0. A record that does not span [`--start`,
`--end`] is noted in `gauges.txt`; FLUME holds the end values beyond it.
For an inflow with `lag=S` the record is that of the period moved by the
lag, with 1 h more at each end, so that a lag that is no multiple of the
sampling interval still has values on both sides of the run. The table
keeps the values from the last at or before time 0 to the first at or
after the end of the run, so its first time can be below 0; FLUME takes
such a table. The moved values must reach time 0 and the end of the run
to within the median interval between them (an outage inside the record
does not loosen this), and the record must hold at least two values; if
not, the script stops and names the period it needs. A gap at an end
within that bound is noted as above. This rule holds for any `lag=`, 0
included: with `lag=0` (which `prepare_site.py` writes for a gauge at the
crossing) a record that starts inside the run stops the script, while
without `lag=` it is written with the note. A downstream gauge needs its
record up to `--end` plus the travel time, so a run that ends near the
present stops until the record is out.
Values not yet approved (provisional) and qualifiers (such as ice) are
counted, not left out.

**GEOGLOWS reaches.** GEOGLOWS (Hales et al. 2025, see *Data and
acknowledgements*) routes ECMWF runoff down a global river network of
millions of reaches (a modified TDX-Hydro) with RAPID. Its discharge is a model, not a
measurement, for rivers with no gauge. The river id of a reach is on the
GEOGLOWS map, <https://hydroviewer.geoglows.org>, or in the TDX-Hydro
streams files (`LINKNO`). The script reads two products as CSV through the
REST API, <https://geoglows.ecmwf.int/api/v2>, with no key:

| `--geoglows` | Product | Values |
| --- | --- | --- |
| `retrospective` | `retrospectivehourly` | The hourly mean discharge from ERA5 runoff, from 1940 to about a week before today. A time marks the start of its hour. |
| `forecast` | `forecastensemble` of `--forecast-date`, issued at 00 UTC | Members 1 to 51 every 3 h for 15 days; member 52, at a higher resolution, every hour for 10 days. A time marks the start of its step, as in the retrospective, so the first line, at the issue time, is the first step and the last values (21:00 of day 15, 23:00 of day 10) end the 15 and 10 days. |

The forecast page of training.geoglows.org speaks of the flow "during the
previous 3 hours". The answers read the other way: each 3-h value of
members 1 to 51 equals, to 0.25 m^3/s over the first day, the mean of member 52 over the three
hours that *start* at its time (the forecasts issued on 28 and
29 November 2026, river 760021611), and is 38 m^3/s off the three hours
that end there. The script follows the answers.

Each value is thus the mean discharge of an interval (`t0`, `t1`). The
table holds it at `t0` and `gauges.inputs` sets `interpolation = step`, so
FLUME adds exactly the volume GEOGLOWS gives over each interval. The first
time is cut to 0 when its interval begins before `--start`. A record that
does not cover all of [`--start`, `--end`] stops the script, since FLUME
would hold its first or last value over what is missing; so `gauges.txt`
gives the volume FLUME adds inside the period. For a statistic of the
ensemble (`mean`, `median`, `min`, `max`), it is taken over members 1 to 51
at each 3-h step; the median of 51 values is the 26th. Only the `mean`
keeps the volume of the members (its volume is the mean of theirs). The
others are not forecasts of their own: the median, min or max at each step
is not the discharge of any one member; the volume of the max is no smaller
than any member's, and that of the min no larger.

The checks are those of the USGS records, plus: the header must be that of
the product and reach; the hourly times must be whole hours, one hour
apart; the forecast must start at its issue time, its values must be 3 h
apart (1 h for member 52), and at each line members 1 to 51 must be all
given or all empty. A gap in the period stops the script. The record of
each request is kept in `DIR/geoglows/`, named after the reach, the product
and its dates. The API answers with what it holds, so a retrospective asked
for before its last days are published (about a week) is short: the script
stops and names the file, which you delete to fetch it again later.

**What the model does not do.** The paper describing the service notes
that the model is not fully calibrated, that its bias in size varies with
the season and the place, and that the peaks of short storms are missed or
smoothed by the 3-h steps and coarse runoff. The script makes no bias
correction, and the reaches are larger than most urban streams: check a
reach against a gauge nearby before trusting its peak.

**High-water marks** come from your own CSV with a header row.
`--mark-columns` names the x, y and elevation columns and, if you like, an
id column; without one, the id is the line number. A mark outside the
domain is left out and counted. The USGS Short-Term Network (STN), which
holds the marks of past floods, returned HTTP 403 to every request on
30 November 2026, so the tools do not download marks; export them from STN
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
| `--data DIR` | required | The records are read from `DIR/usgs/`, one JSON file a site and parameter, named after the site, the parameter and the period, from `DIR/geoglows/`, one a reach and request, and from `DIR/coops/`, one a tide station of a `datum=NAME@STATION`. A record written for another request stops the script. |
| `--download` | off | Fetch each record not yet in `DIR/usgs/`, `DIR/geoglows/` or `DIR/coops/`; a record already there is kept, and one written for another request stops the script: delete it to fetch it again. An API key in the environment variable `API_USGS_PAT` is sent with each USGS request; without one, the API allows fewer requests an hour. GEOGLOWS needs no key; an error answer of its API (HTTP 400, for an unknown river id or a forecast date it does not hold) stops the script with the API's reason and writes no record. |
| `--out DIR` | required | Where the files above go. The old `gauges.inputs`, `gauges.txt`, `marks.txt`, `inflow_*.txt` and `stage_*.txt` are removed first, once every check has passed. A path with a double quote stops the script, since it cannot go in a FLUME deck. The deck holds absolute paths: write it again if the directory moves. |
| `--marks CSV` | none | The high-water marks. |
| `--mark-columns X Y Z [ID]` | none | With `--marks`, and required there: 3 or 4 different column names. This and the two options below stop the script without `--marks`. |
| `--mark-crs` | `EPSG:4326` | With `--marks`: the coordinate system of X and Y (longitude and latitude for `EPSG:4326`). |
| `--mark-z-scale` | `1` | With `--marks`: multiplies the elevations, for example `0.3048` for feet. Finite, above 0. The elevations must be on the datum of the bed. |
| `--geoglows` | `retrospective` | `retrospective` or `forecast`: the product of every GEOGLOWS reach. This and the two options below stop the script when `--sites` has no `GEOGLOWS-` site. |
| `--forecast-date` | none | With `--geoglows forecast`, and required there: the issue day, `YYYYMMDD`, a real date. The forecast is issued at 00 UTC of that day. |
| `--member` | `mean` | With `--geoglows forecast`: a member from 1 to 52 (no leading 0), or `mean`, `median`, `min` or `max` of members 1 to 51. |

### Options of compare_gauges.py

| Option | Default | Allowed values and effect |
| --- | --- | --- |
| `--prep DIR` | required | The `--out` directory of `prepare_gauges.py`. |
| `--run DIR` | required | The directory the run was started in, which holds `gauge_<name>.txt` (written when `flume.log_int` > 0). |
| `--plotfile PLT` | none | Required when `--prep` holds `marks.txt`, and not allowed without it. A plotfile of the run with `max_depth` and `bed_elevation`, on the grid of `gauges.txt`; the last plotfile holds the largest depth of the whole run. |
| `--wet-depth` | `1e-6` | The depth (m) a cell's largest depth must exceed for its mark to count: give the run's `flume.dry_depth` (default `1e-6`). Finite, at least 0. |
| `--out FILE` | `<run>/compare.txt` | Where the scores go; they are also printed. |

### A synthetic sewer network

`prepare_sewer.py` builds the network in five steps (`flume_prep/sewer.py`):

1. **Streets.** The lines of `--streets` (any vector file geopandas reads,
   with a coordinate system), or the OpenStreetMap ways of `--data` (below).
   In a file with a `highway` field, a line whose value is not one of
   `--highways`, or that has no value, is left out. A bridge or a tunnel is
   left out too (a `bridge` or `tunnel` value other than empty, `no`, `0`
   or `false`). A file without these fields keeps every line, and
   `--highways` does not apply to it. The lines are clipped to the domain
   and cut where they cross or meet. Their points are rounded to 1 cm
   first, so a street that ends within half a centimetre of another one
   meets it. A filter that keeps no line stops the script.
2. **Manholes.** One at each crossing and each street end, and more along
   each street so that the pieces between them are equal and at most
   `--max-pipe-length` long. A closed loop gets 3 pieces at least. Each
   manhole sits at the centre of its cell, and two in one cell are one
   manhole. A link between two manholes is the length along the street, or
   the distance between the two cell centres if that is longer; two links
   between one pair keep the shorter.
3. **Drainage tree.** In each connected street network the outfall is the
   manhole of lowest bed on the edge of the domain, or of all its manholes
   when none is on the edge. Every other manhole drains along the shortest
   street path to it. A street that closes a loop carries no pipe. SWMM's
   dynamic wave allows one pipe into an outfall: an outfall that two or
   more manholes drain into becomes a junction, and a pipe of one cell's
   length, sized as the others, takes the water to a new outfall in the
   same cell.
4. **Areas.** Each cell drains to the nearest manhole that takes water: a
   junction not in a building cell (`--building-grid` above 0). A tie goes
   to the manhole first in the order of rows from the south, then columns
   from the west. An outfall and a junction in a building cell drain no
   area.
5. **Pipes,** from the leaves down. The design flow is the rational
   $Q = C\,i\,A/3.6\times10^6$ m^3/s, with $C$ = `--runoff`, $i$ =
   `--intensity` (mm/h) and $A$ the area upstream (m^2). Each pipe is the
   smallest diameter of `--diameters`, and not smaller than any pipe into
   it, whose Manning capacity flowing full,
   $Q_f = \frac{1}{n} \frac{\pi d^2}{4} \left(\frac{d}{4}\right)^{2/3} S^{1/2}$,
   carries $Q$. Its crown is `--cover` below the bed at its upper end, or
   lower to match the lowest crown of the pipes into it. Its lower end is
   `--min-slope` lower, or lower still to keep `--cover` at the downstream
   manhole. A flow too large for the largest diameter takes more barrels
   of it, so the number of barrels can fall downstream where the slope is
   steeper. The invert of a manhole is the lowest pipe end at it. The
   slope does not change with the diameter, so the first diameter that
   carries $Q$ is the smallest one that can. SWMM takes the drop over the
   length as its slope too; a drop under 0.3 mm or above the length gives
   a SWMM warning (WARN04, WARN08) and a capacity no smaller than the
   design.

The files, in `--out`:

| File | Holds |
| --- | --- |
| `network.inp` | The EPA SWMM 5 network in CMS units with depth offsets: a junction for each manhole (invert, and depth to the bed), a FREE outfall for each network, a circular conduit for each pipe. With `--exchange head`, also an outfall `<J>T` at the rim of each junction of `nodes.txt` and an orifice `M<n>` from the junction to it (`flume.sewer.exchange = head`). The orifice crest is at the bed; the outfall is at the bed rounded up to a single-precision number (at most 1.2e-7 of the bed above it), so that FLUME's check of an outfall below the bed passes in both precisions. |
| `nodes.txt` | `flume.sewer.nodes_file`: each junction that takes water at its cell centre (and its `<J>T` with head). Outfalls and junctions in building cells are not listed: FLUME stops on a node in a building cell. |
| `pipes.csv` | Each conduit: from, to, length, diameter, barrels, slope, inverts, area upstream, design flow and full-flow capacity. |
| `sewer.inputs` | The FLUME keys: `flume.sewer.inp_file`, `nodes_file` and `exchange`, and one inlet `flume.drains.<J>` a listed junction, at its cell centre, tied to it with `node`. |
| `sewer.txt` | The grid, the period, the source of the streets, the design inputs and the counts: lines, links, pipes, nodes, diameters, barrels, junction depths, the area drained, the networks with an outfall away from the domain edge, the outlet pipes, and each outfall. |

The SWMM run lasts from `--start` to `--end`; FLUME stops when the SWMM
run ends before `flume.stop_time`. Add `sewer.inputs` to the deck. It sets
`flume.drains.names`, and ParmParse keeps the last value of a key: to keep
inlets of your own, add their names to that line of `sewer.inputs`. No
other inlet of the deck may sit in a node's cell.

**OpenStreetMap.** With `--data DIR` the streets are read from
`DIR/osm/streets.json`, the answer of one Overpass query for the ways with
one of the `--highways` values over the domain and 50 m around it. With
`--download` the file is fetched when it is missing or was written for
another grid or list; otherwise such a file stops the script. An answer
that the server cut short (a `remark` of a timeout or a memory limit) stops
the script. The public Overpass instance asks for fair use: one download a
place is enough, and the file is reused.

### Options of prepare_sewer.py

`--crs`, `--lower`, `--cells` and `--cell` are those of
`prepare_rasters.py`.

| Option | Default | Allowed values and effect |
| --- | --- | --- |
| `--start`, `--end` | required | The SWMM run, UTC, as for `prepare_gauges.py`. Whole minutes; `--end` after `--start`. |
| `--bed FILE` | required | The bed of `prepare_rasters.py` on this grid. Every value must be a number: a `NODATA_value` line or a NaN stops the script. |
| `--building-grid FILE` | none | Building heights or a mask on this grid; a cell above 0 is a building. A value below 0 stops the script. |
| `--streets FILE` | | A vector file of lines. Give this or `--data`, not both. |
| `--data DIR` | | The OpenStreetMap file is `DIR/osm/streets.json`. |
| `--download` | off | With `--data`: fetch the file from Overpass when it is missing or for another request. |
| `--highways VALUE ...` | `motorway` to `living_street` (13 values, see `--help`) | The `highway` values kept, in any order. ASCII letters, digits and `_` only. |
| `--out DIR` | required | Where the files above go. The old ones are removed first, once every check has passed. A path with a double quote stops the script. The deck holds absolute paths. |
| `--max-pipe-length` | `100` | The longest piece of street between manholes (m). Finite, at least the cell size. |
| `--runoff` | required | $C$. Above 0 and at most 1. |
| `--intensity` | required | $i$ (mm/h). Finite, above 0. |
| `--cover` | required | The least depth of soil over a crown (m). Finite, at least 0. |
| `--min-slope` | required | The least pipe slope. Above 0 and below 1. |
| `--roughness` | required | Manning's $n$ of the pipes (s/m^(1/3)), also written to `network.inp`. Above 0 and below 1. |
| `--diameters M ...` | US nominal 12 to 96 in (0.3048 to 2.4384 m) | The diameters to choose from (m), from the smallest up, none twice, each finite and above 0. |
| `--inlet-type` | `weir_orifice` | `weir_orifice` or `approach_flow`: `flume.drains.<J>.type`. |
| `--inlet-area` | required | `flume.drains.<J>.area` (m^2). Above 0 and at most the area of a cell. |
| `--inlet-perimeter` | none | `flume.drains.<J>.perimeter` (m). Above 0. Required with `weir_orifice`, not allowed with `approach_flow`. |
| `--exchange` | `overflow` | `overflow` or `head`: `flume.sewer.exchange`. `head` needs `--routing DYNWAVE`. |
| `--manhole-diameter` | none | With `head` only, and required there: the orifice diameter (m). Above 0. |
| `--manhole-coefficient` | none | With `head` only, and required there: the orifice discharge coefficient. Above 0 and at most 1. |
| `--surcharge-depth` | `0` with `overflow`; required with `head` | SWMM's surcharge depth of each junction (m): how far its head may rise above the bed before it floods. Finite; at least 0 with `overflow`, above 0 with `head`. With `head` the orifice crest is at the bed, so with 0 the head never rises above it and the opening could only take water in. |
| `--routing` | `DYNWAVE` | `DYNWAVE` or `KINWAVE`. |
| `--routing-step` | `1` | SWMM's routing step (s). Above 0 and at most 3600. |
| `--report-step` | `300` | SWMM's report, wet and dry steps (s). Whole seconds, at least 1 and at most 86400. |

### A design storm

`prepare_design_storm.py` reads the point CSV file of the NOAA Atlas 14
Precipitation Frequency Data Server (PFDS): precipitation depth,
partial-duration series, in inches (`--pfds`). The metric file is refused
because it rounds the depths to whole millimetres. `--ari` picks the
return period, one of the file's columns (1 to 1000 years). The storm
lasts `--duration` hours and holds the Atlas 14 depth of that duration and
return period: the depth of the hyetograph, each rate held to the next
time, equals it to round-off.

Two patterns (`--pattern`):

- **`nrcs`** (the default). The 24-hour distribution of NEH 630.0407,
  built from the 5-minute to 24-hour depths of the one return period, at
  0.1 h. Each shorter duration, 5 minutes to 12 hours, is nested about
  12 h: the window of 1 to 12 hours centred on 12 h holds the Atlas 14
  depth of that duration exactly, and the 6 minutes after 12.0 h the
  6-minute depth. Other windows are not held to it: a window shorter than
  an hour may hold a few percent less on the 0.1-hour steps, and a window
  away from the centre may hold more (up to 9 % in the data the review
  tried, where the parabolas join at 9 h).
  A duration of 1, 2, 3, 6 or 12 hours is the middle of the 24-hour curve,
  from 12 - d/2 to 12 + d/2 h, scaled to run from 0 to 1 (NEH Example 4-5);
  its depth is the Atlas 14 depth of that duration, since the curve keeps
  the nested ratios. Three misprints of the NEH text are read as the
  worked example's tables require (`flume_prep/design_storm.py` lists
  them).
- **`atlas14`**. A temporal distribution of NOAA Atlas 14 (appendix A.5 of
  each volume): `--temporal` is the PFDS CSV file of one area and
  duration, 6, 12, 24 or 96 hours; `--quartile` picks the cases (first,
  second, third or fourth quartile, or all) and `--percent` the decile: the
  cumulative percentage reached by each time in that percent of the cases
  (a case may hold parts of one or more storms). The cumulative
  percentages are divided by their last value, 100 to within 0.01.

NEH 630.0406 smooths the depths over the durations before the curve is
built, with an optimization of WinTR-20 that the text outlines but does not
give in full. This tool does not smooth. Where the incremental intensity
(the depth added from one duration to the next over the time added) rises
with the duration, `design_storm.txt` holds a note naming the duration;
the NEH applies its procedure to unsmoothed data as well, and its own
worked example rises once, at 6 hours. Where the curve would fall, so that
a rate would be below 0, the tool stops and names the piece of the curve
that falls; the NEH gives no rule for it. This happens on real Atlas 14
data at some arid western sites: the review found it at Las Vegas for every
return period, at Salt Lake City from 50 years and at Albuquerque from 100
years, mostly in the parabola from 0 to 9 h, where the 6- to 12-hour depth
is large against the 12- to 24-hour depth. Smoothing does not always cure
it. Use `--pattern atlas14` there.

`--step` is the step of the hyetograph: a multiple of 360 s (`nrcs`) or of
the step of the temporal file (1800 s; 3600 s for 96 hours), that divides
the duration; a step within 1e-9 of a multiple is taken as the multiple. A
coarser step keeps the curve at its own times, so each rate is the mean of
the finer ones. `--start` puts the start of the storm at that time of the
run (s, 0 to 1e9); before it the rate is 0.

`--areal-reduction KM2` multiplies every rate by the ratio of the mean
depth over an area of KM2 square kilometres to the point depth, for the
duration of the storm. Without it every cell gets the point depth, which
is more than the mean over a large area. KM2 is the area on which the rain
falls and drains to the place of interest: the basin above it, not a
domain that reaches past the basin. The factors are read from figure 15 of
Weather Bureau Technical Paper No. 40 (TP-40, Hershfield 1961), which the
paper gives as curves only:

| Area | 1 h | 2 h | 3 h | 6 h | 12 h | 24 h |
| --- | --- | --- | --- | --- | --- | --- |
| 10 km2 | 0.977 | 0.986 | 0.990 | 0.992 | 0.993 | 0.994 |
| 50 km2 | 0.897 | 0.936 | 0.952 | 0.964 | 0.969 | 0.973 |
| 129.5 km2 | 0.800 | 0.869 | 0.898 | 0.926 | 0.940 | 0.951 |
| 259 km2 | 0.721 | 0.808 | 0.846 | 0.891 | 0.915 | 0.933 |
| 518 km2 | 0.668 | 0.757 | 0.798 | 0.852 | 0.890 | 0.918 |
| 776 km2 | 0.653 | 0.743 | 0.785 | 0.837 | 0.880 | 0.912 |

- Each curve was traced from the scan that NOAA serves
  (`flume_prep/areal.py` holds the values at up to 18 areas, straight lines
  between them). The table is within 0.3 percentage points of the traced
  lines; how well the lines hold the data of 1961 is not known.
- 2 and 12 hours have no curve: the reduction (1 less the factor) is a
  power of the duration between the curves on either side. Leaving the 3-
  or the 6-hour curve out and finding it again this way gives a factor up
  to 0.8 percentage points too low and 0.5 too high.
- It stops outside the curves: above 776.99 km2 (300 square miles) for 1 and
  2 h, 906.49 km2 (350) for 3 h and 1035.99 km2 (400) for 6 to 24 h, and for
  96 hours, which TP-40 does not cover.
- One factor for the whole storm. The mean depth over the area is right for
  the duration of the storm, not for the shorter bursts inside it. With
  `nrcs`, which nests the point depth of every shorter duration, the bursts
  stay too heavy for the area: in a 24-hour storm over 129.5 km2 every rate is
  multiplied by 0.951, and the curve of 1 hour gives 0.800, so the wettest
  hour holds 1.19 times the depth of TP-40. An `atlas14` pattern does not nest
  those depths; its wettest hour is in most cases below that depth already
  (0.17 to 1.09 times it in nine patterns of the 25-year storm of Rock
  Valley, IA), and the factor lowers it further. Use the duration near the
  response time of the basin where the peak matters.
- The curves are means over 20 dense gauge networks of the United States up
  to 400 square miles. The paper found no regional pattern. It takes it
  tentatively that the return period does not matter, as no network had a
  long enough record to test it, and calls the curves most reliable for the
  longer durations, so the factors of 1 and 2 hours are the least certain.
  Later work gives
  other factors for some regions; none is used here.

`hyetograph.txt` and `rain.inputs` then name the factor in their first
lines, and `design_storm.txt` has `areal_area_km2`, `areal_factor`,
`areal_depth_mm` (the depth of the storm) and `areal_method`; `depth_in` and
`depth_mm` stay the point depth of Atlas 14. The rain is still the same in
every cell. With `--sites` one area serves every site, and `sites.csv` has
the first three as columns at its end.

`--download` fetches `--pfds` for `--lat` and `--lon`, and with
`--pattern atlas14` the temporal file of `--area` (1 to 4, the temporal
areas of Atlas 14 Volume 8, Midwestern States; the area of a place is on
the maps of the volume and in the PFDS shapefiles). A file already there is
kept if the record beside it (`<file>.request.json`) shows the same
request, and the run stops if it shows another one or none. A download is
read before it is kept: an answer that is not the file (an error page) is
removed, so the next run downloads again. A PFDS file must also be of the
point sent: the latitude and longitude of its header must be the values of
the request (`--lat` and `--lon` to 4 decimals), however the header writes
them. For a point outside every Atlas 14 project
area the PFDS answers (with HTTP 200) `Error 3.0: Selected location is not
within a project area`; the tool stops with that message and keeps nothing
(checked on 4 December 2026 at 47.6 N, 122.3 W and at 30 N, 60 W). The
temporal file is fetched only when the PFDS file is of Volume 8. Without
`--download` the files are read as given, from any volume in the same
layout, and the two must be of the same volume.

A fresh download of the same point is not byte for byte the file of an
earlier one: the PFDS writes the time of the answer and its run time
(`Date/time (GMT)` and `pyRunTime`) at the end. The depths are the same;
the file of `Tests/DesignStorm` and a download of 4 December 2026 differ
in those two lines and in the blank lines removed from the committed file.

`--sites FILE` (with `--download`) makes the storm of every site of a CSV
file. Its header holds `name`, `lon` and `lat` (degrees, WGS 84), as
`export_erad.py --assets` does, and with `--pattern atlas14` an optional
column `area` (1 to 4) that takes the place of `--area` for that site; an
area on a row with `--pattern nrcs` stops the script, and so does an `area`
column that means something else (a footprint area, say). With
`--pattern atlas14` every site must be in Volume 8, since the temporal
files are fetched for Volume 8 only. A name is 1 to 64 letters, digits,
`_`, `-` and `.`, begins with a letter or a digit, does not end with `.`,
is not `temporal`, `sites.csv` or a device name of Windows (`CON`, `PRN`,
`AUX`, `NUL`, `COM1` to `COM9`, `LPT1` to `LPT9`, with or without an
extension), and differs from every other name in more than case. These
rules are stricter than those of `export_erad.py --assets` (which takes any
name that is not empty) because the name is a folder name: an assets file
with spaces in its names, or names that differ only in case, is refused
here. The list of sites cannot be `DIR/sites.csv`, the table the run
writes. Error messages give the line of the file (for a row that runs over
several lines, its last). A UTF-8 byte-order mark and
spaces around the column names are taken. Every row is checked before the
first download, and so are the options shared by all sites, except `--ari`
and `--step`, which need the PFDS file and are checked once the first site's
is read (that file is kept). Each site gets the folder `DIR/<name>/` with `pfds.csv`,
its record and the three files below; the temporal files go in
`DIR/temporal/`, one per area and duration, shared by the sites of that
area. The storm of a site is the storm of a run with `--pfds` on the same
file. The run stops at the first site that fails, naming the line and the
site; what it downloaded before is kept with its records, so running it
again fetches only the sites still missing. A failed download leaves no
folder for its site. `DIR/sites.csv` is written at the end, one row per
site in the order of the file:

| Column | What it holds |
| --- | --- |
| `name`, `lon`, `lat` | The site; lon and lat as sent to the PFDS, to 4 decimals. |
| `area` | The temporal area with `atlas14`, empty with `nrcs`. |
| `atlas` | The title of the PFDS file, such as `NOAA Atlas 14 Volume 8 Version 2`. Sites may be of different volumes. |
| `ari_years`, `duration_h` | The return period and duration. |
| `depth_in`, `depth_mm` | The Atlas 14 depth of the duration, at a point. |
| `rate_max_mm_h` | The largest rate of the hyetograph, to 6 significant digits (as in `design_storm.txt`). |
| `pfds_source` | `downloaded` or `kept` (a file of an earlier run with the same request). |
| `folder` | The absolute path of the site's folder. |
| `areal_area_km2`, `areal_factor`, `areal_depth_mm` | With `--areal-reduction` only: the area, the factor and the depth of the storm (`depth_mm` times the factor). |

The out directory receives:

- `hyetograph.txt`: lines of a time (s) and a rate (mm/h), held until the
  next time (`Docs/sphinx_doc/InputFiles.rst`, hyetograph files), ending
  with a rate of 0 at the end of the storm;
- `rain.inputs`: `flume.rain.type = hyetograph`, the file and
  `flume.rain.interpolation = step`;
- `design_storm.txt`: the files, the place, the return period, the
  duration, the depth in inches and mm, the pattern, the step, the start,
  the end, the peak rate and its time, and any note.

### Options of prepare_design_storm.py

| Option | Default | Allowed values and effect |
| --- | --- | --- |
| `--pfds FILE` | required without `--sites` | The PFDS depths, partial duration, inches. With `--download`, where the file is written. Not with `--sites`. |
| `--sites FILE` | none | A CSV file of sites (`name`, `lon`, `lat`, optional `area`): the storm of each. Needs `--download`; not with `--pfds`, `--lat`, `--lon` or `--temporal`. |
| `--ari` | required | The return period (years), one of the file's columns. |
| `--duration` | `24` | Hours: 1, 2, 3, 6, 12 or 24 with `nrcs`; 6, 12, 24 or 96 with `atlas14`. |
| `--pattern` | `nrcs` | `nrcs` or `atlas14`. |
| `--temporal FILE` | none | With `atlas14` only, and required there without `--sites`: the temporal file of the duration. With `--download`, where the file is written. |
| `--quartile` | none | With `atlas14` only, and required there: `first`, `second`, `third`, `fourth` or `all`. |
| `--percent` | `50` | With `atlas14` only: 10, 20, ..., 90. |
| `--step` | `360` (`nrcs`), the file's step (`atlas14`) | Seconds: a multiple of that step that divides the duration. |
| `--start` | `0` | The time of the run at which the storm begins (s). From 0 to 1e9. |
| `--areal-reduction KM2` | none (the point depth) | Multiply the storm by the areal reduction factor of KM2 square kilometres (TP-40). Above 0; at most 776.99 for 1 and 2 h, 906.49 for 3 h, 1035.99 for 6, 12 and 24 h; not with 96 h. |
| `--download` | off | Fetch the missing files from the PFDS. |
| `--lat`, `--lon` | none | With `--download` only, and required there without `--sites`: degrees, -90 to 90 and -180 to 180, sent to 4 decimals. |
| `--area` | none | With `--download` only; required with `atlas14` (with `--sites`, for every row without an `area`): 1, 2, 3 or 4. |
| `--out DIR` | required | Where the three files go; with `--sites`, the folder of the site folders, `temporal/` and `sites.csv`. A path with a double quote stops the script. The deck holds an absolute path. |

### Inflow of a basin outside the domain: a unit hydrograph

`prepare_unit_hydrograph.py` is for a stream that enters the domain from a
basin outside it, with no gauge, in a storm of hours: it turns the rain on
the basin into a discharge at the place where the stream enters. The
method is the dimensionless unit hydrograph of the USDA NRCS *National
Engineering Handbook*, Part 630, Chapter 16 (2007); the equations are in
`Docs/sphinx_doc/Preprocessing.rst`. The other route, rain on the whole
catchment inside the domain, needs no tool and is the reference where the
run can afford the catchment.

The basins file lists one basin per line: a name, the place of the inflow
in the run, then values as `key=value`:

```text
# name   where              values
north    point 120 990      basin=north.geojson tc_h=1.5 cn=75
west     line 0 400 0 460   basin=west.geojson tc_h=2.3 conductivity=3.3 suction=88.9 deficit=0.3 prf=400
```

| Value | Default | Allowed values and effect |
| --- | --- | --- |
| name | required | Letters, digits and `_`; each once, regardless of case. The inflow is `flume.inflows.<name>` and its water-balance column `inflow_<name>`. |
| `point X Y` or `line X0 Y0 X1 Y1` | required | Where the inflow enters, m, on the coordinates of the run; written to `flume.inflows.<name>.location` or `.line` as given. Finite; the two ends of a line differ. FLUME checks that it is inside the domain. |
| `basin=FILE` | required with `--rain` | A GeoJSON file of the basin: a Polygon or MultiPolygon, a Feature of one, or a FeatureCollection; holes are left out. In a FeatureCollection a feature that is not a polygon (an outlet point beside the basin) is left out and counted in `unit_hydrograph.txt`. The areas of all polygons are summed, so they must not overlap (a basin and one of its sub-basins in one file count twice). A path relative to the basins file. Not with `--hyetograph`. |
| `area_km2=A` | required with `--hyetograph` | The area of the basin, km2, above 0. Not with `--rain`, where the area is that of the polygon. |
| `tc_h=T` | required | The time of concentration, hours, above 0 and at most 1000. |
| `cn=N` | one of `cn` and Green-Ampt | Runoff curve number, above 0 and at most 100; 100 is no loss. |
| `ia_ratio=R` | `0.2` | Initial abstraction over the retention S, at least 0 and below 1. Only with `cn`; the curve number must match it, as for `flume.infiltration.cn.ia_ratio`. |
| `conductivity=K`, `suction=P`, `deficit=D` | one of `cn` and Green-Ampt | Green-Ampt: mm/h, at least 0; mm, at least 0; 0 to 1. All three or none. |
| `prf=F` | the standard curve | Peak rate factor, 100 to 600: the gamma curve of the handbook's Eq. 16-1 in place of its Table 16-2 (peak rate factor 484). |
| `step_s=S` | 2/15 of the time of concentration | The block of time, s, above 0 and at most 0.25 Tp, which is 0.1714 of the time of concentration. |

A value out of its range, a key given twice, an unknown key or a missing
one stops the script with the line of the file, before anything is
written. So does a block so short that the rain has over a million
blocks, the unit hydrograph over a million ordinates, or the two counts a
product over 1e10.

**The rain.** `--rain DIR` is the out directory of a `prepare_rain.py` run
(MRMS, HRRR, AORC or NetCDF) whose grid holds every basin; it is a second
rain, apart from the rain of the run's own domain, made with the same
`--start`: time 0 of the inflow is the `start` of its `rain.txt`. The rain
of a basin at each time is the mean of the grid over its polygon, each rain
cell weighted by its area inside, exact for straight edges. A basin with
any part outside the rain grid stops the script, and the message gives
the extent of the basin on the coordinate system of the rain, from which
the `--lower`, `--cells` and `--cell` of that `prepare_rain.py` run
follow. The polygon is on the coordinate system of the rain unless
`--basin-crs` names its own (for example `EPSG:4326` for longitude and
latitude, the usual system of a GeoJSON file). `--hyetograph FILE` is one rain for every basin, as
`flume.rain.file` reads it (the `hyetograph.txt` of
`prepare_design_storm.py`); its last rate must be 0.

**The losses.** The curve number acts on the accumulated rain of the
blocks, as in the handbook's Example 16-1. Green-Ampt takes the mean rate
of each block: the soil takes all the rain until its capacity
K (1 + suction x deficit / F) falls to the rain rate, then follows the
ponded law exactly to the end of the block; water above the capacity
runs off at once. Neither recovers in a dry spell.

**The unit hydrograph.** Tp = step/2 + 0.6 Tc, peak (PRF / 645.33) A / Tp
per unit of excess, ordinates from the curve at the multiples of the step.
The ordinates are then scaled by one factor so that they hold the unit
volume exactly; `unit_hydrograph.txt` gives the factor: 0.99953 for the
standard curve at the default step, 0.997 to 1.001 over the steps
allowed, up to 1.011 for the gamma curve at peak rate factors of 100 to
150. The handbook's own ordinates for Example 16-1, read off a plot, hold
the volume to 0.2 %. With the default step Tp is 5 steps, so the peak of
the curve is one of the ordinates; with a `step_s` for which Tp / step is
not whole, the largest ordinate is up to 2 % (standard curve) or about 3 %
(peak rate factor 600) below that peak and up to 0.11 Tp from Tp. The exponent
of the gamma curve is found from the area under it; the handbook's tables
for peak rate factors of 300 and below fit it to a sum at 0.2 Tp, and the
ordinates differ from those tables by up to 0.005.

The out directory receives:

- `inflow_<name>.txt`: lines of a time (s) and a discharge (m3/s), at the
  multiples of the step, from 0 to 0. The values are at instants:
  `interpolation = linear`.
- `basin_<name>.txt`: the start of each block (s), its rain (mm) and its
  rain excess (mm).
- `unit_hydrograph.inputs`: `flume.inflows.names` and, for each basin, the
  place, the file (an absolute path) and `interpolation = linear`. A run
  takes one `flume.inflows.names`: with the inflows of `gauges.inputs`,
  write one line with all the names in the run's own deck and take the
  line out of both written files (each is written again by its script, so
  the edit is repeated then). A basin and a gauge inflow must not share a
  name.
- `unit_hydrograph.txt`: the source of the rain, time 0, and for each
  basin the area, the block, Tp, the curve, the peak of the unit
  hydrograph, the volume factor, the losses, the rain and the rain excess
  (mm), the peak and its time, the volume and the last time; with `--rain`
  the number of polygons, of rain cells under them and of features left
  out; a note for a basin above 20 square miles, and one for a basin with
  no rain excess.

Use `flume.stop_time` at or before the last time of interest; after its
last time each inflow is 0.

### Options of prepare_unit_hydrograph.py

| Option | Default | Allowed values and effect |
| --- | --- | --- |
| `--basins FILE` | required | The basins file (above). |
| `--rain DIR` | one of `--rain` and `--hyetograph` | The out directory of `prepare_rain.py`: `rain/index.txt`, its grids and `rain.txt`. |
| `--hyetograph FILE` | one of `--rain` and `--hyetograph` | Lines of a time (s) and a rate (mm/h), held to the next time, the last rate 0. |
| `--basin-crs CRS` | the coordinate system of the rain | The coordinate system of the polygons. Only with `--rain`; needs pyproj. |
| `--out DIR` | required | A folder of this script's own: empty or new, or one it wrote before (it holds `unit_hydrograph.txt`), whose `inflow_*.txt`, `basin_*.txt` and two reports are removed first. Any other folder that is not empty stops the script: `prepare_gauges.py` writes `inflow_*.txt` too, and each script removes those of its folder. A path with a double quote stops the script. |

### Scenario runs

`run_scenarios.py write` reads a scenario table (`--scenarios`), a CSV file
with one row per run. Lines that start with `#` and blank lines are left
out. The columns:

| Column | Required | What it holds |
| --- | --- | --- |
| `name` | yes | The folder of the run under `--out`: letters, digits, `_` and `-`; each name once, regardless of case (`Run1` and `run1` would share a folder on macOS and Windows). |
| `group` | no | The runs whose results are spread together, for example one return period. Empty or absent: `all`. |
| `tag_<word>` | no | A label carried to `assets.csv` and `balance.csv`, for example `tag_ari` or `tag_sample`. |
| `storm_ari` | for a storm | A design storm of `prepare_design_storm.py` for the row, written from `--pfds`, with this return period. |
| `storm_duration`, `storm_pattern`, `storm_quartile`, `storm_percent`, `storm_step`, `storm_start`, `storm_areal_reduction` | no | The options `--duration`, `--pattern`, `--quartile`, `--percent`, `--step`, `--start` and `--areal-reduction` of the storm; empty: the default of `prepare_design_storm.py`. |
| `storm_temporal` | no | The temporal file of an `atlas14` storm, relative to the table; it must exist, and `prepare_design_storm.py` refuses it with `nrcs`. `--temporal` gives it for the `atlas14` rows without one. |
| `files` | no | Inputs files of the row, separated by spaces, relative to the table; each must exist. |
| `flume.*`, `amrex.*` | no | A FLUME key of the row, with its cell as the value, written as it is; an empty cell gives nothing. |
| `site` | no | With `--sites` only: the site of the row (a name of the sites table, regardless of case). Empty or absent: the row runs at every site. A value without `--sites` stops `write`. |
| `weight` | no | The weight of the run in the exceedance fractions of its group (see Exceedance fractions): a finite number above 0 in every row; an empty cell stops `write`. Without the column every run weighs 1. It is kept in `scenarios.json` and is not an input of FLUME. |

A value is written into the deck as it is given, in the table and in
`--set`: values separated by spaces are several values of the key
(`3600 7200`), a value from `#` on is a comment, and a path is read from
the folder of the run. Give paths in values as absolute paths (the case of
`Tests/ScenarioRuns` uses `$PWD`), or put them in an inputs file of
`files` or `--include`.

Each run gets `scenario.inputs` in its folder, with in order: a
`FILE =` line for each `--include`, the `--set` keys, the storm's
`rain.inputs`, a `FILE =` line for each of the row's files and the row's
keys. FLUME stops on a key it does not use, so a misspelt column stops the
run that has it. A key given by both `--set` and the table stops `write`,
and so does a storm with a `flume.rain.*` key, or `--set` with no value.
Every storm is first written into a scratch directory, so a bad storm in
any row (an option, a return period or duration not in the PFDS file)
stops `write` before anything is written under `--out`. The folder of a
storm row also holds `storm/` (the three files of
`prepare_design_storm.py`), and every folder `inputs.hash`, a hash of what
the run will read: the deck, `scenario.inputs`, every file it includes
and the storm's hyetograph.

`write` also writes `run_all.sh`, the same runs as a shell script for a
batch job: `NP` (ranks, a whole number; 0 runs without a launcher),
`FLUME` (the executable, absolute or relative to where the script starts)
and `LAUNCHER` (default `mpiexec -n $NP`, split at spaces) come from the
environment. And `scenarios.json`, which `run` and `gather` read; a
`write` into an `--out` that holds one replaces it.

`run` runs the scenarios one after another, each in its folder, as
`LAUNCHER FLUME DECK FILE=scenario.inputs`, its output in `run.out`. A run
that ends with FLUME's last line (`FLUME: N step(s), time T s`) records
the hash of its inputs in `run.hash` (`run_all.sh` copies `inputs.hash`).
A scenario is skipped when it finished and its `run.hash` matches its
inputs as they are now; after a new `write` with a changed row, deck or
included file it runs again. `--again` runs every scenario. A scenario
that fails does not stop the others; `run` names them at the end and exits
with an error.

`write` also writes `run_array.sh`, the same runs as a Slurm job array,
one run per task, tasks 1 to N (N is in its header): submit it with the
options of the cluster, as in `sbatch --array=1-N --nodes=1 --ntasks=NP
--time=HH:MM:SS --account=ACCOUNT run_array.sh`. Task `SLURM_ARRAY_TASK_ID`
runs the run of that line of `run_all.sh` in its folder, as `LAUNCHER FLUME
DECK FILE=scenario.inputs`, and copies `inputs.hash` to `run.hash` when
FLUME returns 0. `FLUME` (default `flume`; a path with a `/` is taken
from the folder `sbatch` ran in, a bare name is looked up in `PATH`) and `LAUNCHER` (default `srun`, which takes the
ranks of the task; set it empty to run without one) come from the
environment. A task number out of range, or no `SLURM_ARRAY_TASK_ID`,
stops it. The script is plain Slurm and has no settings of a particular
cluster; it was run here with a stand-in for `srun`, not on a cluster.
Slurm refuses an array larger than its `MaxArraySize` (1001 by default);
with many sites, submit it in parts (`--array=1-1000`, then
`--array=1001-N`) or limit the tasks that run at once with
`--array=1-N%K`.
`gather` then reads the folders as after `run`.

#### Sites

`write --sites FILE` runs the scenario table at every site of a sites
table, a CSV file with one row per site; lines that start with `#` and
blank lines are left out. It takes the place of `--deck`, `--pfds` and
`--temporal`, which then stop `write`. The columns:

| Column | Required | What it holds |
| --- | --- | --- |
| `name` | yes | The folder of the site under `--out`: letters, digits, `_` and `-`; each name once, regardless of case. Stricter than the names of `prepare_design_storm.py --sites`, which may hold `.`. |
| `deck` | yes | The deck of the site's runs, relative to the sites table; it must exist. |
| `pfds` | for a storm | The PFDS depths of the site's storms, relative to the table; for example `<name>/pfds.csv` of `prepare_design_storm.py --sites`. A storm at a site without one stops `write`. |
| `temporal` | no | The temporal file of the site's `atlas14` storms that do not give `storm_temporal`. |
| `files` | no | Inputs files of every run of the site, separated by spaces, relative to the table; each must exist. |
| `tag_<word>` | no | A label of the site carried to the result tables; a tag of the site and of a scenario may not share a name. |

Each run goes in `--out/<site>/<name>`; every scenario runs at every site,
or at its own site with the column `site`. A name may be used once per
site: at two sites, or as one row with no site; a row with no site and a
row with a site may not share a name. The `scenario.inputs` of a run holds
the `--include` files, the `--set` keys, the site's `files`, the storm,
then the row's files and keys. A key given twice is taken from the last:
a key in a site's file replaces the same `--set` key, and a key of the row
replaces it again. Only `--set` and the row's own keys are checked against
each other; keys inside files are not. `run_all.sh`, `run_array.sh` and
`run` use the deck of each site, and messages name a run as
`<site>/<name>`. `gather` writes the same four tables with a column `site`
first, and spreads per site and group (a group of one site is not spread
with the same group of another). Without `--sites` nothing changes: the
folders, decks, hashes, `scenarios.json` and tables are byte for byte those
of the earlier version, and so is `run_all.sh` but for the line that makes
a relative `FLUME` absolute: a folder that is not there now stops the
script (before, `FLUME=nodir/flume` became `/flume`), and `CDPATH` is not
used.

`gather` stops if a scenario has not finished, or if its inputs changed
since it ran (its results would belong to another deck), and names it.
Otherwise it writes in `--out`:

- `assets.csv`: one row per scenario and asset of `asset_levels.txt`
  (`Docs/sphinx_doc/Running.rst`, asset levels): the scenario, its group
  and tags, the asset, `critical_elevation`, `flooded` (1 when the asset
  was ever above its critical level, `first_above` 0 or more), and the
  columns `above_now`, `first_above`, `last_above`, `time_above`,
  `times_above`, `max_surface_elevation`, `max_time`, `max_over_level` and
  `max_depth` of the file. `time_above` stops at the end of the run: an
  asset still above its level then (`above_now` 1, `last_above` the end
  time) may stay flooded for longer than the run shows. Without
  `flume.gauges.<name>.critical_elevation` there is no `asset_levels.txt`,
  and `gather` stops.
- `balance.csv`: one row per scenario, the last line of its
  `water_balance.txt` (cumulative volumes, m3); a column a run does not
  have is empty.
- `spread_assets.csv`: per group and asset, the runs, the runs flooded,
  the runs still above the level at their end, and the minimum, median, mean and maximum of `time_above`,
  `max_over_level` and `max_surface_elevation` over the runs, and of
  `first_above` over the runs flooded (its minimum and median).
- `spread_balance.csv`: per group and column of the balance, the number
  of runs and the minimum, median, mean and maximum.

The numbers are written in full (Python's shortest repr). The tool does
not decide what a flood is: a gauge on a pad reads the film of rain on the
pad, so set the critical level a margin above the top of the pad
(`Tests/ScenarioRuns` adds 0.01 m; there the film is 1 to 4 mm deep). An
asset is spread over the runs of its group that have it: runs with
different gauges give different counts in `runs`.

#### Exceedance fractions

The runs of a group can be members of an ensemble, such as the HRRR
members of `prepare_rain.py --members`. For a group of N runs with weights
w_i (the column `weight`, or 1), the exceedance fraction is the weighted
share of the runs in which a value x_i was above a threshold c:

```text
F = sum(w_i e_i) / sum(w_i),   e_i = 1 if x_i > c, else 0
```

Only the ratios of the weights of one group matter. When all weights of a
group are equal, F is written as the one division k / N, k the number of
runs above the threshold. A new `write` with other weights changes only
`scenarios.json`: the runs keep their hashes and are not run again; run
`gather` and `exceedance` again after it.

`gather` writes `exceedance_assets.csv`, per group and asset (per site,
group and asset with sites): `runs`, `weight_sum`, `exceeded_runs` (the
runs in which the asset was ever above its critical level, `flooded` 1 in
`assets.csv`) and `exceeded_fraction`, their F. With `--time-above S` it
adds `time_above_s` (S), `longer_runs` (the runs whose `time_above` is
longer than S seconds) and `longer_fraction`. `time_above` is the total
time above the level over all spells, not the longest single spell: two
spells of 400 s count as longer than S = 600. As in the spreads, an asset
is counted over the runs of its group that have it. For four members with
the asset above its level in the newest only:

| Weights (newest first) | `weight_sum` | `exceeded_runs` | `exceeded_fraction` |
| --- | --- | --- | --- |
| none, or all equal | 4 | 1 | 0.25 |
| 4, 3, 2, 1 | 10 | 1 | 0.4 |
| 1, 2, 3, 4 | 10 | 1 | 0.1 |

`exceedance --depth H [H ...]` writes the same share per cell, for the
largest depth of each run: it reads `max_depth` of the last plotfile of
every run (`<PREFIX><last step>`, the step of the last line of `run.out`;
FLUME writes a plotfile at the end of every run) and writes, per group,
`--out/exceedance/<group>/depth_above_<H>m.tif` (with sites
`--out/exceedance/<site>/<group>/`): single band, float32, north up, on
the run's grid, each cell the share of the runs whose `max_depth` is above
H m, from 0 to 1; no cell is no-data. The tags hold the depth, the group,
the number of runs and the sum of their weights. `exceedance.txt` beside
them records the grid, the sum of the weights, `effective_runs`
((sum w)^2 / sum w^2), each run with its weight, its share of the sum, its
plotfile (relative to `--out`) and time, and for each map the cells above
0, the cells at 1 and the largest value, counted on the float32 values of
the file. The maps of an earlier run in the folder are removed first.
After every group is written, the maps of groups (or sites) that are no
longer in the table are removed: under `--out/exceedance/`, in each folder
that holds an `exceedance.txt` and was not written by this run, that file
and its `depth_above_*m.tif` go, and the folder if that leaves it empty.
No other file is touched.

What stops the two commands:

- a run that did not finish, or whose inputs changed since it ran, as in
  `gather` before. A run without a result is never counted as below the
  threshold, and the fractions are not renormalised over the rest;
- a weight in `scenarios.json` that is not a finite number above 0, or
  the weights of a group that do not sum to a finite number (1e308 and
  1.5e308); the message names the column `weight` and the group;
- `exceedance`: runs of one group on different grids, or that ended at
  different times (beyond 1e-6 of the time: the largest depths of runs of
  different lengths are not compared); two groups of a site whose names
  differ only in case (`G` and `g` would share a folder on macOS and
  Windows); a `--plot-file` that is an absolute path or holds `..` (every
  run would read one plotfile); a plotfile of the
  last step that is not there (give `--plot-file`), has no `max_depth`
  (run with `flume.flood_maps = 1`) or a value that is not finite; a group
  whose name is not letters, digits, `_` and `-` (it is a folder), or a
  scenario (a site, with sites) named `exceedance`; `--rasters` with
  sites, or a `--rasters` grid that is not the plotfile's.

Limits:

- **Not a calibrated probability.** F is a share of the runs. Time-lagged
  HRRR members are successive cycles of one model: they are not
  independent, and their spread is not calibrated against observed rain.
  Weights by age do not change that.
- **`time_above`** stops at the end of the run, so `longer_fraction` is a
  lower bound where runs end with the asset still above its level
  (`above_at_end_runs` of `spread_assets.csv`).
- **Step ends.** `max_depth` follows the state at step ends, as in the
  flood maps.
- **A depth at the threshold** is not above it. A single-precision run
  holds `max_depth` as 4-byte reals; for it H is rounded to a 4-byte real
  before the comparison, so a cell that holds H itself is not above H in
  either precision (float32(0.3) is above the double 0.3).
- **Steps of 1/N.** With equal weights F moves in steps of 1/N. F = 0
  means that no member exceeded the threshold, not that it cannot happen;
  if the members were independent draws, F would estimate a probability
  only as well as N runs can.
- **Effective number of runs.** Unequal weights lower it: (sum w)^2 /
  sum w^2, `effective_runs` in `exceedance.txt`.
- **Rounding.** With very unequal weights a fraction can round to 1 (or
  0) while `exceeded_runs` shows not all (or some) runs above; the integer
  columns are the exact record.
- **Permanent water.** A cell of a lake or river deeper than H has F = 1
  in every group.
- **float32 maps.** The fractions are written as float32, as the other
  maps.

### Options of run_scenarios.py

| Mode and option | Default | Allowed values and effect |
| --- | --- | --- |
| `write --scenarios FILE` | required | The scenario table (columns above). |
| `write --deck FILE` | required without `--sites` | The deck every run starts from. Not with `--sites`. |
| `write --sites FILE` | none | The sites table (columns above): every scenario at every site. Not with `--deck`, `--pfds` or `--temporal`. |
| `write --out DIR` | required | Where the folders, `run_all.sh`, `run_array.sh` and `scenarios.json` go. A path with a double quote stops the script. |
| `write --set KEY=VALUE` | none | A key of every run, `flume.*` or `amrex.*`; repeat for more, each key once. |
| `write --include FILE` | none | An inputs file of every run; repeat for more. |
| `write --pfds FILE` | none | The PFDS depths of the storms; required when a row has a storm. Not with `--sites` (column `pfds`). |
| `write --temporal FILE` | none | The temporal file of the `atlas14` storms that do not give `storm_temporal`. Not with `--sites` (column `temporal`). |
| `run --out DIR` | required | The `--out` of `write`. |
| `run --flume EXE` | required | The FLUME executable. |
| `run --np N` | `1` | Ranks of each run; 0 runs without a launcher. 0 or more. |
| `run --launcher CMD` | `mpiexec -n {np}` | The launcher and its options, split as a shell would (quote a word with spaces), `{np}` replaced by `--np`; must hold `{np}` when `--np` is above 0. A launcher that cannot be started stops `run`. |
| `run --again` | off | Run every scenario, including those finished with their present inputs. |
| `gather --out DIR` | required | The `--out` of `write`, after `run`. |
| `gather --time-above S` | not written | s, finite, 0 or more: adds to `exceedance_assets.csv` the runs whose `time_above` (the total over all spells, not the longest spell) is longer than S, and their weighted share. |
| `exceedance --out DIR` | required | The `--out` of `write`, after `run`. The maps go in `DIR/exceedance/`. |
| `exceedance --depth H [H ...]` | required | m, each finite and above 0; one map per depth. Two depths that would share a file name (`%g` of the depth) stop the script. |
| `exceedance --crs` | none | The run's coordinate system, a projected system in metres. Exactly one of `--crs` and `--rasters`. |
| `exceedance --rasters FILE` | none | The `rasters.txt` of `prepare_rasters.py` for the runs: its `crs` gives the system and its grid must be the plotfiles'. Not with sites. |
| `exceedance --plot-file PREFIX` | `plt` | The `flume.plot_file` of the runs, read inside each run's folder; not empty, not an absolute path, no `..` part. |

### Output for ERAD

ERAD (NLR-Distribution-Suite/erad, BSD-3-Clause) takes a flood as a list of
`FloodModel`s, one per time, each a list of `FloodModelArea`s: a polygon in
longitude and latitude with one water elevation and one water speed. For an
asset inside a polygon ERAD takes the depth as that water elevation less
the asset's ground elevation and its height, and the speed as it is, and
maps both to a failure probability with its fragility curves.

`export_erad.py` writes one area per FLUME cell that holds an asset:

- with `--run DIR`, the cell of each gauge `gauge_<name>.txt` of the run
  (`flume.gauges.*`, `Docs/sphinx_doc/Running.rst`), one record per line
  of the file, that is per line of the water-balance log;
- with `--plotfiles` and `--assets`, the cell that holds each asset of the
  CSV file (columns `name`, `lon`, `lat` in degrees, WGS 84; other columns
  are left out), by FLUME's gauge rule (a point within rounding of a face
  reads the cell above it, one on the high edge the last cell), one record
  per plotfile, in time order.

Each area is the cell as a polygon (its four corners taken to lon/lat),
the cell's `surface_elevation` as the water elevation, in m on the run's
vertical datum, and $\sqrt{u^2 + v^2}$ as the speed, in m/s. Assets in
one cell share one area. A cell whose depth is not above `--wet-depth` at
a time is left out of that time, so ERAD finds no flood at its assets
then (ERAD's Python path gives them depth -9999 m; its DuckDB engine gives
them no row). With `--peak` there is one model, stamped at the last
record, with each cell at the largest surface elevation and the largest
speed of its wet records, each at its own time (both times are in the
GeoJSON; `depth_m` and `bed_m` are those at the largest surface). The
timestamp of a record is `--start` plus its time. ERAD's engine stores
timestamps without a time zone, so a `--start` with an offset is written
in UTC without the offset, and one without an offset as given; give every
hazard of one ERAD system in the same convention (UTC is safest, and an
offset-free local time does not follow a change to or from daylight
saving time).

`--out` is a GeoJSON FeatureCollection, one Feature per area and time,
which GIS software opens; each Feature holds `timestamp`, `time_s`,
`assets`, `cell`, `water_elevation_m`, `water_velocity_mps`, `depth_m`
and `bed_m`. The member `flume_erad` holds the source, the coordinate
system, `--start`, the list of every timestamp (a time with no wet cell
has no Feature) and `assets_on_a_cell_edge`. `--hazard-system FILE` also
writes ERAD's own `HazardSystem` JSON with ERAD's classes, which
`HazardSystem.from_json` reads; it needs the erad package
(`pip install NREL-erad`, Python 3.10 or later; with pint 0.24.4, see
Tests) and stops without it,
before anything is written. The HazardSystem is written first, so a
failure there leaves no new GeoJSON. A value that is not finite in a
plotfile cell of an asset stops the script, naming the plotfile and the
cell.

Things to know before use:

- **Ground.** ERAD takes the ground elevation of each asset from its own
  elevation service (the pyhigh package), not from FLUME's bed. Where the
  two differ, ERAD's depth differs from FLUME's by that amount. `bed_m`
  and `depth_m` are in the GeoJSON to compare; agree the ground and the
  vertical datum (FLUME's bed from 3DEP is on NAVD88) with the ERAD user
  before reading depths there.
  If pyhigh fails for an asset, ERAD takes its ground as 999 m with only
  a log warning, and the asset then shows no flood.
- **ERAD's assets must lie in the cells.** An area is one cell (for
  example 4 m) around the gauge or asset point. ERAD's own point for the
  asset must fall in it, or ERAD finds no flood there and gives no
  warning; with `--run`, put each gauge at the asset's point. With
  `--assets`, give the lon/lat ERAD holds for each asset.
- **How ERAD reads the times.** ERAD's DuckDB engine (its default) takes
  each asset at its worst record, so the series and `--peak` give the
  same failure probability there, with the failure dated at the worst
  record (with `--peak`, the last record). ERAD's legacy engine draws one
  failure trial per timestamp, so with a series its result depends on how
  many records there are (one per gauge line): use `--peak` with that
  engine, or plotfiles at a spacing you choose. ERAD's fast path for more
  than 50,000 assets builds a full asset by time table and is not checked
  with dry cells left out.
- **What ERAD does not use.** ERAD's fragility curves take depth and
  speed, not the time above a level; `asset_levels.txt` and
  `run_scenarios.py gather` hold that.
- **Thin water.** The speed of a record is that of its cell when wet, so
  the largest speed of `--peak` can come from a shallow wetting front
  rather than the deep peak. A larger `--wet-depth` leaves such films out,
  and with them every record shallower than it. Gauge files hold a speed
  of 0 at or below `flume.dry_depth`; the plotfile path computes the speed
  down to `--wet-depth`, so give the run's `flume.dry_depth` or more.
- **Size.** Every gauge line is one flood model, so a long run with a
  small `flume.log_int` gives a large file. Each plotfile is read whole
  (every variable, in double precision) for the few cells of the assets.
  Give plotfiles in time order: a shell glob puts `plt100000` before
  `plt10050`, and the script stops there.
- **Single precision.** A FLUME built in single precision holds its corner
  and gauge points rounded to float32 (at UTM coordinates, to 0.25 to
  0.5 m). The gauge cell and plotfile grid checks accept either the double
  or the float32-rounded grid of `--lower`.
- **Restarts.** FLUME rewinds the gauge files on a restart, so their times
  stay in order. A gauge added or dropped on a restart leaves a file of
  other times, which stops the script; name the gauges with `--gauges`. A
  last line cut short by a run that stopped while writing it stops the
  script, and the message says so.
- **Between records.** Gauge lines come at `flume.log_int` and plotfiles
  at `flume.plot_int`; `--peak` is the largest of the records, so a peak
  between two records is missed. `asset_levels.txt` holds the largest
  surface of every step.
- **Edges.** ERAD tests whether the asset's point is strictly inside the
  polygon. A point on the edge of its cell (in lon/lat after the
  transform) may be found in neither area. Such assets are printed and
  listed in `assets_on_a_cell_edge`.
- **Channels.** In a cell of a sub-grid channel the surface is that of the
  floodplain (the gauge file's `surface_elevation`), not of the channel.

### Options of export_erad.py

| Option | Default | Allowed values and effect |
| --- | --- | --- |
| `--crs`, `--lower X0 Y0`, `--cells NX NY`, `--cell DX` | required | The run's grid, as for `prepare_rasters.py`: a projected system in metres, the corner, the number of cells and the cell. A gauge whose point is not in its cell, or a plotfile on another grid, stops the script. |
| `--start` | required | Date and time of time 0 of the run, ISO 8601, with an offset (`Z`, `+00:00`, `-05:00`; written in UTC without it) or without one (written as given). On Python 3.9 and 3.10 fractions of a second need 3 or 6 digits. |
| `--out FILE` | required | The GeoJSON file; its directory must exist. Not the file of `--hazard-system`. |
| `--run DIR` | none | The run directory with the gauge files. Exactly one of `--run` and `--plotfiles`. |
| `--gauges NAME ...` | every `gauge_*.txt` | With `--run`: only these gauges, each once. Every gauge must have the same times. |
| `--plotfiles PLT ...` | none | One-level FLUME plotfiles of the run, in time order (times strictly increasing); each needs `depth`, `surface_elevation`, `discharge_x` and `discharge_y`. Needs `--assets`. |
| `--assets FILE` | none | With `--plotfiles`: CSV (UTF-8, a byte-order mark allowed) with a header holding `name`, `lon`, `lat`; names unique and not empty, each point inside the domain. |
| `--peak` | off | One model with the largest surface and speed of each cell's wet records. |
| `--wet-depth H` | `1e-6` | m, finite, 0 or more: a cell is wet when its depth is above it. Give the run's `flume.dry_depth` (default 1e-6). |
| `--label NAME` | `flume` | Not empty: the start of the names of the flood models and areas in the HazardSystem. |
| `--hazard-system FILE` | none | Also write ERAD's HazardSystem JSON (needs erad, Python 3.10 or later); its directory must exist. |

### Flood maps as GeoTIFF

With `flume.flood_maps = 1` every plotfile holds, per cell, the largest
depth, speed and depth times speed up to its time and the time the depth
first rose above `flume.flood_maps.arrival_depth` (`Docs/sphinx_doc/Running.rst`,
Flood maps), so the last plotfile holds the whole run. `export_flood_maps.py`
writes them as GeoTIFF files, the format of most published inundation
maps, so that a run can be laid over such a map in GIS:

```bash
python3 tools/export_flood_maps.py run/plt12000 --rasters rasters/rasters.txt --out maps
```

`--out` gets five single-band files, float32, north up, on the run's grid
(the corners and cell counts of the plotfile header; cells may be longer
in x than in y, as FLUME allows), with no-data -9999:

| File | Unit | Value | No-data where |
| --- | --- | --- | --- |
| `max_depth.tif` | m | `max_depth` | never (0, or a film of at most `flume.dry_depth`, where the cell stayed dry) |
| `max_surface_elevation.tif` | m, the run's vertical datum | `bed_elevation` + `max_depth`, the highest water level | `max_depth` is not above `--wet-depth` |
| `max_speed.tif` | m/s | `max_speed` | never (0 where dry) |
| `max_depth_speed.tif` | m^2/s | `max_depth_speed` | never (0 where dry) |
| `arrival_time.tif` | s, on the run's clock (that of the plotfile time) | `arrival_time` | water never arrived (-1 in the plotfile) |
| `channel_depth.tif` (only with `--channel-depth`) | m, over the channel bed | `channel_depth` at the time of the plotfile, not the largest of the run | `channel_depth` is not above `--wet-depth`: no channel in the cell, or no water in it |

and `flood_maps.txt`: the plotfile and its time, the grid, `--wet-depth`,
the counts of wet and arrived cells, the wet area, the largest depth and
speed and the last arrival. Each GeoTIFF carries the plotfile, its time and
its map as tags. With `--buildings` the building cells are no-data in every
file as well; `flood_maps.txt` names the file and
counts its building cells, which the other counts, the area and the largest
values leave out. With `--rasters`, the `bed_vertical_datum` line of
`rasters.txt` goes into the tags and `flood_maps.txt` too. All files
are written as `.part` files first. The old `flood_maps.txt` is removed and
the parts renamed only once all are written, so a failure while writing
leaves the files in `--out` as they were, and a failure while renaming
(a file held open by GIS, for example) stops with the names of the files
it replaced and no `flood_maps.txt`. No `.part` file is left either way.
A `channel_depth.tif` in `--out` is removed by an export without
`--channel-depth`, so that the files are of one plotfile.

A plotfile carries no coordinate system. Give it with `--crs`, or with
`--rasters`, the `rasters.txt` that `prepare_rasters.py` wrote for the run;
with `--rasters` the plotfile must be on its grid: the cell counts, and
each corner within round-off, or, for a plotfile of 4-byte reals (a FLUME
built in single precision), within float32 rounding of each corner. The
script stops otherwise, and without either option.

Things to know before use:

- **The highest water level** is the bed plus the largest depth. FLUME
  does not change the bed during a run, so this is the largest surface
  of the cell.
- **Buildings.** With `flume.buildings.*` the bed of a building cell is its
  roof, so a roof wet with rain has a water level at roof height. Give the
  run's `flume.buildings.file` (the `buildings.asc` of `prepare_rasters.py`)
  as `--buildings` to leave these cells out; without it the maps hold them
  as they are, since a plotfile does not name its building cells.
- **Sub-grid channels.** The flood maps hold the water above the bank. A
  channel that stays within its banks has `max_depth` 0 and no water
  level or arrival time, though it carries water. `--channel-depth` writes
  the plot field `channel_depth` (Running.rst) for it. FLUME keeps no
  largest value of that field, so the file holds the depth at the time of
  the plotfile; for the flood peak, export a plotfile near the peak. A drained channel
  keeps a thin film (1.7e-6 to 4.6e-5 m in one run) that counts as water
  above `--wet-depth`. Above the bank the level is
  that of the channel and floodplain together.
- **Step ends.** The maps follow the state at the end of each step, so an
  arrival time is up to one step late and a largest depth or speed may
  miss a peak inside a step (Running.rst, Flood maps).
- **`--wet-depth`.** A plotfile does not hold `flume.dry_depth`; give it
  as `--wet-depth` if the run changed it, or water levels appear in cells
  FLUME holds as dry.
- **A comparison.** The maps are on FLUME's cells. A published map on
  another grid or datum is resampled in GIS; agree the vertical datum
  (3DEP is NAVD88) before comparing water levels.
- **One level.** The plotfile is read as one level, as by the other tools.

### Options of export_flood_maps.py

| Option | Default | Allowed values and effect |
| --- | --- | --- |
| `PLOTFILE` | required | A one-level FLUME plotfile with `bed_elevation`, `max_depth`, `max_speed`, `max_depth_speed` and `arrival_time`, every value finite and within the float32 range. |
| `--crs` | none | The run's coordinate system, a projected system in metres. Exactly one of `--crs` and `--rasters`. |
| `--rasters FILE` | none | The `rasters.txt` of `prepare_rasters.py` for the run: its `crs` gives the system, its `x0`, `y0`, `nx`, `ny` and `cell` must be the plotfile's grid, and its `bed_vertical_datum`, if any, is copied. |
| `--out DIR` | required | The directory of the files; made if missing. Not an existing file. Files of the same names are replaced. |
| `--wet-depth H` | `1e-6` | m, finite, 0 or more: the highest water level is written where `max_depth` is above it, and `channel_depth.tif` where `channel_depth` is. Give the run's `flume.dry_depth` (default 1e-6). |
| `--buildings FILE` | none | The run's `flume.buildings.file`: an ESRI ASCII grid with a header FLUME reads (such as the `buildings.asc` of `prepare_rasters.py`), on the plotfile's grid (cell counts and corners); every value finite, 0 or more and not `NODATA_value`, not all above 0. FLUME itself also takes a raster on another grid; put it on the run's grid first. Cells above 0 are no-data in every file. |
| `--channel-depth` | off | Also write `channel_depth.tif`; without it a file of that name in `--out` is removed. Needs the plot field `channel_depth` (a run with `flume.channels.names`), every value finite and within the float32 range. With `--buildings`, a channel cell with water that is a building cell stops the script, since FLUME allows none. |

### Burn severity from an observed map or a FLARE run

FLUME takes burn severity as a class per cell, 0 unburned, 1 low,
2 moderate, 3 high, read from `flume.burn.severity_file`
(`Docs/sphinx_doc/Inputs.rst`, Burn severity). `prepare_burn.py` writes
that grid from a severity map the user already has, or from the fire
plotfiles of a FLARE run (`--source flare`, below):

```bash
python3 tools/prepare_burn.py --crs EPSG:26911 \
    --lower 384000 3780000 --cells 400 300 --cell 10 \
    --severity my_fire/my_fire_dnbr6.tif \
    --source mtbs --out burn
```

`--out` gets `burn_severity.asc`, `burn.inputs` (the
`flume.burn.severity_file` line, and `flume.burn.table = SET_BURN_TABLE`,
which FLUME stops on until the line names a table) and `burn.txt` (the
grid, the source, how it was read, the codes or thresholds, the raster
cells inside the domain of each code (mtbs, barc) or class (dnbr), and
the grid cells of each class; for `flare`, the two plotfiles, their
times, the fire grid, the offset, the fire cells with no fuel over the
whole fire grid, and the fire cells of each class whose centre lies inside
the domain). The three are written as `.part` files
first, so a run that stops before they are all written changes no file
of `--out`. The old `burn.txt` is then removed and the parts renamed,
`burn.txt` last: a `burn.txt` is there only beside a complete set.

Four kinds of source:

| `--source` | Raster | Classes |
| --- | --- | --- |
| `mtbs` | The MTBS thematic burn severity: the `_dnbr6.tif` of a fire bundle, or a state or national mosaic, which use the same codes (FAQ). Whole numbers. | By the codes of the MTBS FAQ (<https://www.mtbs.gov/faqs>): 0 Background/No Data (outside the burned area boundary) and 1 Unburned to Low go to class 0; 2 Low to 1; 3 Moderate to 2; 4 High to 3; 5 Increased Greenness to 0. A grid cell on code 6 (Non-Processing Mask: clouds, smoke, shadow, snow, sensor problems) stops the run, since its severity is unknown, and so does a code outside 0 to 6. Code 0 is class 0 even when the file tags it as no data: a domain wider than the fire holds it. Any other no-data tag stops where a grid cell reads it. |
| `barc` | Whole-number codes of any thematic map, BARC4 among them. | By `--class-map`, a CSV `code,class` with classes 0 to 3. The BAER pages (<https://burnseverity.cr.usgs.gov/baer/>) name the four BARC classes but not their pixel values, so none are built in: read them from the attribute table of the file. A code with a row is read even where the file tags it as no data; a grid cell on a code with no row, or on a no-data tag with no row, stops. |
| `dnbr` | A continuous index: dNBR, RdNBR, BARC256 or any other, integer or float. | By `--thresholds T1 T2 T3`, in the raster's own units: below T1 class 0, from T1 to below T2 class 1, from T2 to below T3 class 2, from T3 class 3. A value on a threshold takes the higher class; a float raster is compared in its own type, so a float32 value written as 0.7 is on a threshold of 0.7. None are built in: the thresholds of a fire are chosen for that fire. |
| `flare` | Two fire plotfiles of one FLARE run (`erf.fire.plot_file`): `--severity` the last, `--initial` an earlier one: the step-0 plotfile of the first segment of the run (a restarted run writes no step-0 plotfile). | Each fire cell's fraction of fuel consumed, f = 1 - w_end / w_0, from the variable `fire_fuel_load` (kg/m²) of the two plotfiles (f = 0 where w_0 = 0: rock, road, a non-burnable cell, structures burned or not, masked firebreaks), by `--thresholds T1 T2 T3` with 0 < T1 < T2 < T3 < 1, as for `dnbr`. f is computed in double precision from the plotfile's reals. None are built in. Read the limits below: f says how long ago a cell burned more than how severely. |

Each raster cell is turned into a class first, and the classes are then
put on the grid with the rule of the land cover of `prepare_rasters.py`:
on a grid finer than the raster (its cell measured where the grid lies),
each cell takes the class of the raster cell that holds its centre, with
FLUME's rule for a centre on a raster edge (the cell east or north of it);
on a grid as coarse or coarser, the class that covers the largest part of
the cell, a tie going to the lower class. The class is taken before the
areas, so codes 1 and 5 of MTBS count together as class 0. The raster may
be in any projected system in metres (a national mosaic in an Albers
projection, for example); it is read where it covers the grid. A grid
cell outside the raster, on its no-data value or on a refused code stops
the run with the number of such cells (for `flare`, a grid cell outside
the fire grid); a coarse cell stops if it covers
any of them or reaches past the raster's edge. Across coordinate systems
GDAL's footprint of a cell is approximate, so the refused and no-data
cells are first widened by one raster cell: a cell next to one may stop,
none on one is let through. A refused code beside the grid, where no grid
cell reads it, does not stop.

For `flare` the fire grid stands in for the raster. A FLARE plotfile is in
FLARE's model frame (metres from the atmosphere's lower corner; a fire
grid on a refined level starts at that level's region), with no
coordinate system. `--offset OX OY` gives where FLARE's origin lies in
`--crs`: the fire cell centred at (x, y) in FLARE is at (x + OX, y + OY)
in the run's grid. With both runs in one frame, as inside ERF, the offset
is `0 0`. The fire cells may be longer in one direction than the other.
The tool stops when the two plotfiles are not on one fire grid, when
`--initial` is not earlier than `--severity`, when `fire_fuel_load` is
missing, negative or not finite, or when a cell's load is higher at the
end than at the start (FLARE only takes fuel away, so the two are not
from one run).

```bash
python3 tools/prepare_burn.py --crs EPSG:26911 \
    --lower 384000 3780000 --cells 64 32 --cell 5 \
    --severity flare_run/plt_fire_00480 --initial flare_run/plt_fire_00000 \
    --source flare --offset 384000 3780000 --thresholds 0.5 0.9 0.99 --out burn
```

Things to know before use:

- **The table.** The factors of each class are the user's
  (`flume.burn.table`, `Docs/sphinx_doc/InputFiles.rst`); this tool writes
  only the classes.
- **Classes, not physics.** An MTBS or BARC class is a measure of the
  change seen from space. How a class changes the soil, the roughness and
  the canopy of a site is the table's, not this tool's.
- **Unburned to Low.** MTBS code 1 is "Unburned to Low"; it is class 0
  here. A study that wants it as low severity gives the codes as a
  thematic map with `--source barc` and its own `--class-map` (for
  example `0,0` `1,1` `2,1` `3,2` `4,3` `5,0`; a code 0 tagged as no data
  is then read by its row).
- **Coarse grids lose scattered classes.** On a grid coarser than the
  raster each cell takes one class, so a class that is scattered or split
  among others is under-counted. In synthetic tests on a 30 m raster the
  burned fraction (classes 1 to 3) fell by 1 to 7 points for patchy fires
  and by 4 to 9 points for rings of severity at cells of 60 to 150 m, and
  high severity scattered over 10 % of the area almost vanished at 60 m.
  `burn.txt` gives the raster cells of each code or class inside the
  domain, to set beside the grid cells of each class. Where the burned
  area matters, use a grid as fine as the raster.
- **Single precision.** FLUME built in single precision places the
  corners of the run in float32. With corners on whole metres the grid is
  read cell for cell; otherwise the cells should be 0.5 m or more at
  northings of 2 to 4 million metres (1 m above that).
- **Only local files.** Nothing is downloaded; get the MTBS bundle or
  mosaic, or the BAER files, from their sites.
- **FLARE: a clock, not a grade.** FLARE takes fuel away only by
  burnout, w = w_0 exp(-age / tau), age being the time since the front
  reached the cell and tau its residence time (about 7 s for grass, 100 to
  180 s for brush, 900 s for timber with WRF-SFIRE burn times). Every
  burned cell goes towards f = 1, so the low and moderate classes are the
  cells still burning at the `--severity` time. In the FLARE run below
  (thresholds 0.5, 0.9, 0.99) they were the ring about 5 to 30 s behind the
  front. The same fire gives other classes at another `--severity` time,
  and with a mixed fuel map timber reads as less burned than grass that
  burned at the same moment. Taken long after the last arrival (age much
  longer than tau), the grid is a burned/unburned mask: unburned and the
  top class. f never reaches 1 (a residual load is left; FLARE itself
  counts a cell as burned out below 1 % of w_0), so T3 must be below 1.
  The class is a stand-in, as an MTBS class is; how hot the soil got is
  not in a FLARE plotfile.
- **FLARE: what is not counted.** Crown fuel (`fire_crown_load`) is not
  counted. FLARE writes no initial-load field, so fuel taken before
  `--initial` is not counted: a polygon ignition with
  `erf.fire.ignition.polygon_interior_ros` above 0 and a polygon time of 0
  or less burns down the fuel inside its polygon at start-up, before the
  plotfile of step 0 (with a later polygon time, or the default 0 for
  `polygon_interior_ros`, it is counted). Structures and masked firebreaks
  hold no fuel and are class 0, burned or not. On a coarser grid a tie
  between two classes goes to the lower one, the side of less runoff.

### Options of prepare_burn.py

| Option | Default | Allowed values and effect |
| --- | --- | --- |
| `--crs` | required | The run's coordinate system, a projected system in metres. |
| `--lower X0 Y0` | required | m: the lower left corner of the grid, `flume.prob_lo`. |
| `--cells NX NY` | required | The cells of the grid, `flume.n_cell`; each at least 1. |
| `--cell DX` | required | m, above 0: the cell size. |
| `--out DIR` | required | The directory of the three files; made if missing. Not an existing file, and no double quote in its path (it goes in `burn.inputs`). Files of the same names are replaced. |
| `--severity FILE` | required | A raster GDAL reads (GeoTIFF and others) or a CF NetCDF file, in a projected system in metres, over the whole grid; north up when the grid is finer than the raster. Whole numbers (not uint64) for `mtbs` and `barc`, with a whole-number no-data value if any. For `flare`, the directory of the last FLARE fire plotfile, with `fire_fuel_load`. |
| `--source` | required | `mtbs`, `barc`, `dnbr` or `flare` (table above). |
| `--class-map CSV` | none | Only with, and needed by, `--source barc`: lines `code,class` after the header `code,class`; whole-number codes, each once; classes 0, 1, 2 or 3. Lines starting with `#` are skipped. |
| `--thresholds T1 T2 T3` | none | Only with, and needed by, `--source dnbr` and `flare`: finite, T1 < T2 < T3, in the raster's units; for `flare` fractions with 0 < T1 and T3 < 1. |
| `--var V` | none | For a NetCDF file that holds more than one variable: its name, not empty. Not with `flare`. |
| `--initial PLOTFILE` | none | Only with, and needed by, `--source flare`: the directory of an earlier fire plotfile of the same run, on the same fire grid, not `--severity` itself. |
| `--offset OX OY` | none | Only with, and needed by, `--source flare`: m, finite: the position of FLARE's model origin in `--crs`. |

### Starting soil moisture from the National Water Model

Green-Ampt starts each cell with the moisture deficit theta_d = porosity -
theta_i (Rossman and Huber 2016, section 4.4.1), read per cell from
`flume.infiltration.green_ampt.deficit_file`
(`Docs/sphinx_doc/Inputs.rst`). `prepare_moisture.py` writes that grid
with theta_i from the soil moisture of the National Water Model (NWM) of
the NOAA Office of Water Prediction:

```bash
python3 tools/prepare_moisture.py --crs EPSG:26913 \
    --lower 470000 4425000 --cells 100 80 --cell 50 \
    --download --data nwm --source retrospective --time 2013-09-12T00:00Z \
    --porosity 0.463 --depth 0.4 --out moisture
```

theta_i is `SOIL_M` of an NWM land file: the volumetric soil moisture
(m3/m3) of the Noah-MP land model on 1 km cells, in 4 layers of 0.1, 0.3,
0.6 and 1.0 m. It is the mean over the top `--depth` metres (default 0.1,
the top layer), each layer weighted by its part above that depth; a layer
below it is not read. Each grid cell takes the NWM cell that holds its
centre. The porosity is yours: `--porosity` (one value), `--porosity-file`
(an ESRI ASCII grid on the run's grid) or `--porosity-table` (a CSV
`key,porosity`) over the `soil.asc` and `soil_keys.txt` that
`prepare_rasters.py --soil` wrote in `--soil DIR`. None is built in;
Table 4-7 of Rossman and Huber (2016), after Rawls et al. (1983), gives
porosities by soil class.

`--out` gets `deficit.asc`, `moisture.inputs` (`flume.infiltration.type =
green_ampt` and the `deficit_file` line; the conductivity and suction stay
yours) and `moisture.txt` (the grid, the file, its valid time and NWM
version, the NWM cells under the grid, the layer weights and the range of
every layer read, the porosity, the minimum, mean and maximum of the
moisture, porosity and deficit, and the cells wetter than their
porosity). The three are written as `.part` files and renamed at the end,
`moisture.txt` last.

`--download` takes the file valid at `--time` (UTC, with its offset, on a
whole hour) from one of two public archives on NOAA's Open Data
Dissemination buckets, with no login:

| `--source` | Times | File |
| --- | --- | --- |
| `operational` | hourly; from 2025-01-01 when read on 10 December 2026 (the AWS registry calls the bucket a rolling four-week archive) | `noaa-nwm-pds`: `nwm.<date>/analysis_assim/nwm.t<HH>z.analysis_assim.land.tm00.conus.nc` |
| `retrospective` | every 3 h, 1979-02-01 to 2023-02-01 | `noaa-nwm-retrospective-3-0-pds`: `CONUS/netcdf/LDASOUT/<year>/<date><HH>00.LDASOUT_DOMAIN1` |

A file is 130 to 180 MB and is written whole into `--data` as
`nwm_<source>_land_<YYYYMMDDHH>.nc`. A file of that name already there is
read again, after its valid time is checked against `--time`.
`--moisture FILE` takes a land file of your own instead (for 2023 and
2024, which neither archive holds, or an operational file the bucket no
longer keeps).

The porosity is read, and with `--download` the grid checked to lie inside
the NWM CONUS grid, before anything is downloaded. A download shorter than
its `Content-Length` is not kept. The run stops on: a grid cell outside the
file or on NWM's no-data (water, outside the domain) in a layer that is
read; a moisture outside 0 to 1 (a file whose `_FillValue` or
`scale_factor` was lost); `SOIL_M` not in m3 m-3, with no layer dimension
of 4, or with more than one time; a porosity not above 0
and at most 1, a porosity grid on another grid, a soil key with no row; a
cell whose moisture is above its porosity, unless `--wet-as-saturated`,
which starts it saturated (deficit 0) and counts it in `moisture.txt`.

The NWM x and y are float32 values stored as float64; on the file of
2025-02-13 12 UTC they were up to 0.074 m off the 1 km grid of its
`GeoTransform`. They are fitted by least squares and taken up to 2e-4 of a
cell off the fit (`moisture.COORD_TOL`; the other NetCDF readers take
1e-6). On that file (60 x 60 cells of 50 m at Altadena, California) and
on the retrospective file of 2013-09-12 00 UTC (100 x 80 cells of 50 m at
Boulder, Colorado), the deficit of every cell matched a reading through
the `GeoTransform` to 1e-8, the float32 rounding of `SOIL_M`.

What it does not do: the NWM moisture is a model state, not a measurement.
The operational analysis assimilates streamflow, not soil moisture; the
retrospective assimilates nothing. It is stored to 0.01 m3/m3; half a step
is 9 % of a deficit of 0.053, so wet cells are the most uncertain. The
wetting front reaches F / theta_d, deepest on wet soil (0.36 m in an hour
in the wet half of `Tests/SoilMoisture`); take `--depth` about that depth.
A 1 km cell
is large next to FLUME's cells, so the grid is blocky. `SOIL_M` includes
ice, and Green-Ampt is not valid on frozen soil. Only the `conus` files are
read. The layer thicknesses are those of the Noah-MP namelist of WRF-Hydro
(`soil_thick_input`), the code of the NWM; the files do not hold them, and
the NWM output page gives the top two layers as 0.4 m, which agrees.

### Options of prepare_moisture.py

| Option | Default | Allowed values and effect |
| --- | --- | --- |
| `--crs` | required | The run's coordinate system, a projected system in metres. |
| `--lower X0 Y0` | required | m: the lower left corner of the grid, `flume.prob_lo`. |
| `--cells NX NY` | required | The cells of the grid, `flume.n_cell`; each at least 1. |
| `--cell DX` | required | m, above 0: the cell size. |
| `--out DIR` | required | The directory of the three files; made if missing. Not an existing file, and no double quote in its path (it goes in `moisture.inputs`). |
| `--moisture FILE` | none | An NWM land file (operational `analysis_assim` land or retrospective `LDASOUT`). Not with `--download`; one of the two is needed. |
| `--download` | off | Fetch the file valid at `--time`; needs `--data`, `--source` and `--time`. |
| `--data DIR` | none | Only with `--download`: where the file is written or found. Not an existing file. |
| `--source` | none | Only with `--download`: `operational` or `retrospective` (table above). |
| `--time T` | none | Only with `--download`: ISO 8601 with its offset (Z for UTC), on a whole hour, not in the future; in the archive's range, and on 00, 03, ... 21 UTC for `retrospective`. |
| `--porosity P` | none | Above 0 and at most 1: the porosity of every cell. One of `--porosity`, `--porosity-file` and `--porosity-table` is needed. |
| `--porosity-file ASC` | none | An ESRI ASCII grid on the run's grid, each value above 0 and at most 1. |
| `--porosity-table CSV` | none | Lines `key,porosity` after that header, with `--soil`; each key on the grid needs a row; every row's value above 0 and at most 1. |
| `--soil DIR` | none | With `--porosity-table`: the `--out` of `prepare_rasters.py --soil`, holding `soil.asc` on the run's grid and `soil_keys.txt`. |
| `--depth D` | 0.1 | m, above 0 and at most 2.0: the soil whose mean moisture is taken. |
| `--wet-as-saturated` | off | A cell wetter than its porosity starts saturated (deficit 0) instead of stopping the run. |

### Starting soil water from the rain before a storm

With `flume.soil_water` a run starts with the water you give its two stores,
and both are empty by default. `prepare_soil_start.py` works that water out
from the rain of the weeks before, by the same rule for every storm:

```bash
python3 tools/prepare_rain.py --crs EPSG:26913 --lower 443000 4377000 \
    --cells 500 270 --cell 60 --aorc --data aorc --download --rain-cell 960 \
    --start 2015-03-14T00:00 --end 2015-06-12T00:00 --out rain_before
python3 tools/prepare_soil_start.py --crs EPSG:26913 --lower 443000 4377000 \
    --cells 500 270 --cell 60 --rain rain_before/rain/index.txt \
    --capacity soil_capacity.asc --percolation 2 --return-time 240 \
    --deep-fraction 0 --step 3600 --out soil_start
```

`--out` gets `soil_initial.asc` and `soil_lower_initial.asc` (mm);
`soil_capacity.asc` when `--capacity` is a grid, the capacity as used here,
on the run's cells; `soil_start.inputs`, the `flume.soil_water` lines that
name them; and `soil_start.txt` (the options, the rain, the runoff,
evaporation and loss, both starting levels, the error of the water balance
and how much of the unknown start is left). They are written as temporary
files and renamed at the end, `soil_start.txt` last. Give
`FILE=soil_start.inputs` after the deck's own soil lines: where two lines
set the same key, FLUME takes the last. Leave `flume.soil_water.initial` out
of the deck; FLUME stops on both forms of a key.

Each cell is stepped on its own by the equations of `flume.soil_water.type =
column`: rain soaks in where the layer has room, the rest runs off; the
layer drains to the lower store and that one drains in the return time; the
soil dries by evaporation if you give a rate and a depletion fraction. Give
the capacity, percolation, return time and deep fraction of the storm run.
Rain is averaged over each run cell and the soil grids are read at its
centre, as FLUME does. Each rain grid holds until the next
(`flume.rain.interpolation = step`).

The water at the start of the weeks is not known. The tool steps two starts
side by side: both stores empty, and full, with the layer at its capacity
and the lower store at the largest capacity of the grid. Any start between
them ends between them. It writes the empty one, and stops where the two
still differ by more than `--tolerance`: start the rain earlier. With a
return time of 240 h, 60 days leave up to 5.5 mm on the Bear Creek grid
(capacity up to 412 mm), so take about 90 days. A layer with no percolation
and no evaporation never forgets its start.

**A warm-up of a year or more.** A long return time needs a long warm-up:
with 1604 h on the Bear Creek grid, a lower store of 0 to 412 mm at the start still makes up to
3.4 mm of difference after one year and 0.01 mm after two. That says the start is
forgotten, not that the stores are right to 1 mm: the last months count most.
Give the evaporation as a table, since one rate for the year dries the
winter too much and the summer too little (on Bear Creek it lowers the mean
of the lower store from 153 to 139 mm):

```bash
OPENBLAS_NUM_THREADS=1 python3 tools/prepare_soil_start.py --crs EPSG:26913 --lower 443000 4377000 \
    --cells 500 270 --cell 60 --rain rain_two_years/rain/index.txt \
    --capacity soil_capacity.asc --percolation 2 --return-time 1604 \
    --deep-fraction 0.9116 --evaporation-file evaporation.txt \
    --depletion-fraction 1 --longest-hold 86400 --step 3600 --out soil_start
```

The levels it writes with `--returned leaves` do not depend on the deep fraction, but the run after it does: on Bear
Creek the creek then has 0.05 of its water with 0.9116 and 0.51 with 0.47, a value fitted there for such a start
(`Tests/BearCreek/README.md`).

The table is the one `flume.evaporation.file` reads (`step`): a time in
seconds and a rate in mm/h on each line, with `#` for comments. A step takes the
mean of the rates inside it. `--longest-hold 86400` stops the tool
where a grid or a rate holds for more than a day: each one holds until the
next, so a missing day would otherwise repeat the hour or the rate before it.
It acts on the rain and on the table alike, so with a daily table a gap of less than a day
in the rain is not seen. Spreading a day's evaporation evenly, and the step of an hour,
change the mean of the lower store by less than 1 mm there. Two years of hourly rain on 500 x 270 cells
take about 2.5 minutes with `OPENBLAS_NUM_THREADS=1`; without it numpy may use many
threads on these small products and take longer. There is no snow: where winter brings snow the
precipitation enters the soil on the day it falls, not when it melts.

The steps are first order: rain enters at the start of a step and drains
through all of it, and a step takes no more than the room there is. Keep
`--step` well below capacity / percolation; `step_times_drain_max` in
`soil_start.txt` is the largest ratio of the two. On Bear Creek, steps of
3600 s are within 0.8 mm of steps of 60 s where the layer holds 36 mm or
more; layers of a few mm that fill need much shorter steps.

What it does not do. No water moves between cells, over the ground or
through the soil, so a `lateral` run starts without the wetter valley soils
that flow downslope would give. `--returned leaves` takes returned water off
the ground at once, while a `column` run lets it soak in again where the
soil has room. The choice matters: before September 2013 on Bear Creek the
two stores start with 3 and 25 mm with `leaves`, and with 35 and 139 mm with
`soaks`, whose runs from empty and from full are then still about 400 mm
apart. The rain is taken as rain: there is no snow. The stores hold water
above field capacity only, so soil drier than that starts as empty. Nine storms rerun from the levels of 90 days of rain
with gridMET evaporation (60 m) change little: the efficiency on the whole flow
rises in seven, is level in June 2015 and falls from 0.82 to 0.81 in September
2013, and stays below -2 in the seven storms where it was.

The stores are written for every cell of the grid. In a case that keeps the
rain off the cells outside its basin (as `Tests/BearCreek` does with its
canopy capacity), no water may start there: it would flow out through the
sides of the domain, and could be counted in the discharge at the gauge. Give a
`--capacity` grid that is 0 in those cells: with no layer, both stores stay empty.
`Tests/BearCreek/prepare_warm_up.py` writes one.

### Options of prepare_soil_start.py

| Option | Default | Allowed values and effect |
| --- | --- | --- |
| `--crs` | required | The run's coordinate system, a projected system in metres. |
| `--lower X0 Y0` | required | m: the lower left corner of the grid, `flume.prob_lo`. |
| `--cells NX NY` | required | The cells of the grid, `flume.n_cell`; each at least 1. |
| `--cell DX` | required | m, above 0: the cell size. |
| `--rain INDEX` | required | A rain index of FLUME (`rain/index.txt` of `prepare_rain.py`): times (s) from 0, rising, and grids in mm/h, none below 0, that cover the grid. Averaged over each run cell. |
| `--stop-time S` | last time of the index | s, above 0: the end of the rain, the start of the storm run. The last grid holds until then. Needed when the index has one time. |
| `--out DIR` | required | The directory of the files; made if missing. No double quote in its path. It stops when a file of the same name there is an input or not from this tool. |
| `--capacity V` | required | mm, at least 0: a value or an ESRI ASCII grid that covers the grid. 0 is a cell with no soil layer. |
| `--percolation V` | required | mm/h, at least 0: a value or a grid. |
| `--return-time V` | required | h, above 0: a value or a grid. |
| `--deep-fraction V` | required | 0 to 1: a value or a grid. |
| `--returned` | `leaves` | `leaves`: water the lower store returns goes to the creek. `soaks`: it stays on its cell, evaporates or soaks in again. |
| `--evaporation E` | 0 | mm/h, at least 0. With `leaves` it needs `--depletion-fraction`. Not with `--evaporation-file`. |
| `--evaporation-file FILE` | none | Times (s, on the clock of the rain, rising) and rates (mm/h, at least 0), each held until the next, as `flume.evaporation.file`. The first time is at most 0 and the last at or after the end of the rain. With `leaves` it needs `--depletion-fraction`. |
| `--longest-hold S` | none | s, above 0: stops where a rain grid, or a rate of `--evaporation-file`, acts for longer than this. |
| `--depletion-fraction P` | none | 0 to 1, with `--evaporation` above 0 or `--evaporation-file`: the soil layer dries, as `flume.soil_water.depletion_fraction`. |
| `--max-infiltration V` | none | mm/h, at least 0: the most water the ground takes; a value or a grid. Without it only a full layer sheds rain. |
| `--step S` | 900 | s, above 0, at most 10^7 steps in all: the longest step. |
| `--tolerance MM` | 1 | mm, at least 0: the largest difference between the runs from empty and from full stores. |

### A site: domain and river boundaries

Running FLUME for many sites needs each run laid out without hand work.
`prepare_site.py` takes a site and writes the grid and the river
boundaries that the other commands and FLUME read:

```bash
python3 tools/prepare_site.py --crs EPSG:26914 --cell 4 --margin 800 \
    --site-lonlat -96.30 43.20 --rivers streams.gpkg \
    --outflow-slope 0.0008 --screen-depth depth_100yr.tif --out site
```

With `--data DIR --download` the command fetches the two files itself
(Downloads for a site, below):

```bash
python3 tools/prepare_site.py --crs EPSG:26914 --cell 4 --margin 800 \
    --site-lonlat -96.2936 43.2053 --rivers-source geoglows \
    --outflow-slope 0.0008 --screen-source iowa-dnr --screen-event 01pct \
    --screen-buffer 400 --data data --download --out site
```

**The domain.** The site is a point (`--site` on `--crs`, or
`--site-lonlat` in degrees on WGS 84) or the features of a vector file
(`--footprint`, their bounding box). The domain is that box with `--margin`
on every side, its corners moved outward to whole multiples of `--cell`,
so two sites on the same cell size share cell lines.

**The rivers.** `--rivers` is a vector file of reaches as lines, each with
its id and the id of the reach downstream, as the streams files of the
GEOGLOWS Hydrological Model Version 2 hold them (`LINKNO`, a 9-digit river
id, and `DSLINKNO`). The flow direction of a reach comes from those links:
its downstream end is the end that touches its downstream reach (within
`--snap`), or, when that reach is not in the file, the end away from the
reaches that drain into it. The order of the vertices is not used, since
the GEOGLOWS documents do not state it. Walking each reach downstream:

- where it passes from outside the domain to inside, an **inflow**: a line
  of `--inflow-width` along the crossed side, half a cell inside it,
  centred on the crossing. `sites.txt` gives it the reach's own river id
  (`GEOGLOWS-<id>`), so `prepare_gauges.py --sites sites.txt` writes its
  discharge for a past period or a forecast;
- where it passes from inside to outside, an **outflow**: a `normal_depth`
  segment of slope `--outflow-slope` in `site.inputs`. Without
  `--outflow-width` the whole of each side a river leaves through is one
  segment; with it, each crossing gets a segment of that width, on cell
  lines, and those that overlap are joined.

A reach that rises or ends inside the domain gives no crossing there. A
reach that leaves and comes back gives an outflow and an inflow, with a
note in `site.txt`. A reach that crosses itself, or links that come back
to the same reach, stop the script when the reach is in the domain.

A junction that lies on the edge is one point of the network. It is an
inflow when the reach below it runs inside and the reaches above it come
from outside, an outflow the other way round, and no crossing when both
run inside. When one reach above comes from outside and another from
inside, the inflow carries the outside reach's own id, with a note. A
reach that starts or ends on the edge with no neighbour in the file (a
network cut at the domain) gives a note and no crossing. Two linked
reaches whose ends are apart (within `--snap`) with the edge between them
stop the script.

Only the reaches with a part in the domain are examined, so a fault
elsewhere in the file does not stop a site. The whole file is read and
put on `--crs` for every site; for many sites, cut a large file to the
region first.

**The screen.** `--screen-depth` is a raster of flood depths, in any
coordinate system: a published flood map, such as the statewide depth
grids that Iowa DNR publishes by HUC-8 (`--screen-source iowa-dnr` fetches
one; Downloads for a site, below). If no cell that
the site (grown by `--screen-buffer`) touches holds a depth above
`--screen-min-depth`, the site is dry: `site.txt` holds the line
`screen dry` and nothing else is written, the files of an earlier run in
`--out` are removed, and the exit status is 0. The river options are not
read for a dry site, so a fault in them shows only at a wet one. A batch
tells a dry site by that line or by the absence of `site.inputs`.

The raster must have one band. A cell of no-data holds no flood, as in
depth grids that hold values only where the map is flooded. A site
outside the mapped area of such a raster, but inside its rectangle, reads
the same way; `site.txt` then gives `screen_cells_with_a_value 0` and a
note. A raster without a no-data value has every cell read as a depth.

**Downloads for a site.** `--data DIR` is a folder of downloaded files
that many sites share. A run reads the files it finds there; with
`--download` it fetches those that are missing. Each file has a record
beside it (`<file>.request.json`: what was asked for, the address, the
date, the credit and the checksum of the file). A file without a record,
with a record of another request, or with another checksum stops the run;
with `--download` it is fetched again. A file is written under a name of
the run's own and renamed, its record first, so two runs that fetch the
same file do not write into each other. `site.txt` carries the source,
the address, the date and the credit. A run without `--download` makes no
folder and asks no service.

`--rivers-source geoglows` takes the place of `--rivers`. It reads, by
range requests on the public bucket of the GEOGLOWS Hydrological Model
Version 2, the reaches whose lines meet the domain (grown by `--snap`, or
one cell if that is more) and the reaches linked to them, and writes them
to `DIR/geoglows-streams/streams_<grid>.gpkg` on the coordinate system of
the bucket (EPSG:3857). A neighbour is also looked for in the file of the
next VPU. The file is of one request: another site, cell, margin, `--crs`
or `--snap` gets its own. It was 0.15 MB and took about 15 s for the site
above on 4 December 2026. When the model holds no reach at the domain the
file is empty, and `site.txt` says so; the domain is then a closed box.
The columns are those of the bucket, so `--id-field`, `--down-field` and
`--order-field` are not taken with this source.

Some GEOGLOWS reaches are drawn as several lines. Parts that join end to
end are one line. A reach that forks (two headwater branches under one
id, as reach 760408249 near Rock Valley) is cut to one line:

- the longest path from the end that touches the next reach downstream;
- when that reach is not read, the longest path from an end that a reach
  draining into it touches. The far end of that path can be a headwater
  and not the outlet;
- with no linked reach read, the longest path of all.

"Longest" is a choice by length; it is not the branch with the larger
catchment. `site.txt` names each such reach in a note. A second note
names those whose left-out branch meets the domain. GEOGLOWS gives one
discharge for the reach, both branches together: the inflow where the
kept line crosses the edge carries all of it, and when only the left-out
branch crosses, the reach gives no inflow. A reach drawn in pieces that
do not join, or with a loop, stops the download; edit the network and
give it with `--rivers`. The same holds for a reach that crosses the edge
with no neighbour in the model: `--min-order` can leave it out.

`--screen-source iowa-dnr --screen-event E` takes the place of
`--screen-depth`. The site's HUC-8 is asked of the USGS Watershed Boundary
Dataset (the site grown by `--screen-buffer`; a site on two HUC-8s, or on
none, stops the run), or given with `--screen-huc`, which an offline run
needs. With `--download` a HUC-8 given is checked against that answer.
Without it the HUC-8 is not checked, and `site.txt` says so: a raster of
the wrong HUC-8 whose rectangle holds the site reads dry there, since
these rasters hold 0, not no-data, outside their own basin. The raster of
the event is read out of the zip of that HUC-8 by
range requests, so the other members are not downloaded: 106 MB of the
1.45 GB zip of HUC 10170204 for the 1 % event, in about 25 s on
4 December 2026. A request that fails is asked three times. It is kept as
`DIR/iowa-dnr/<HUC>_DraftBLE_Depth_<E>.jp2` and serves every site of the
HUC-8. The events are `10pct`, `04pct`, `02pct`, `01pct`, `01plus` and
`0_2pct`, the annual chances as the file names give them.

Four things to know about these rasters:

- **A draft.** Iowa DNR calls them draft, not for regulatory use, usable
  as best available data.
- **The unit is inferred.** The DNR page says the depth is in feet; the
  file holds whole numbers (16 bits, 0 where dry) and names no unit or
  scale. Over the level flood surface at Rock Valley the number falls by
  325 per metre of 3DEP ground (quartiles 317 to 328); hundredths of a
  foot would give 328, tenths of an inch 394, millimetres 1000. A fall a
  little under 328 fits a flood surface that rises slightly with the
  ground. The range of the values alone (largest 2170, median of the wet
  cells 338) would also fit tenths of an inch. So `--screen-depth-scale`
  defaults to 0.003048 with this source, and `site.txt` notes that the
  value is inferred. It was checked on one raster (HUC 10170204, 1 %,
  4 December 2026), not on other HUC-8s or events; give the option to
  override it.
- **Little water under about 1 ft.** In that raster 98 % of the wet cells
  hold 100 or more (1 ft); smaller values are rare and lie at the wet
  edge. Dry on the screen therefore means under about 0.3 m in the draft
  grid, not no water. With the default `--screen-min-depth 0` one cell of
  value 1 (3 mm) makes a site wet.
- **Not the DNR map service.** The flood layers of the DNR ArcGIS service
  (`SurfaceWaters`, `FloodRisk100yr`) were 0.45 to 1.0 m deeper than this
  raster at 24 wet points near Rock Valley, with the scale above. They
  appear to be another surface; this command does not read them.

`--out` gets:

| File | Holds |
| --- | --- |
| `site.txt` | the record: the grid (the lines `crs`, `x0`, `y0`, `nx`, `ny`, `cell`, as in `rasters.txt`), the site, each crossing with its reach, side and point, each outflow segment, the notes and the screen |
| `site.inputs` | the FLUME keys of the domain and of the outflow segments |
| `sites.txt` | the sites file of `prepare_gauges.py`, when a river enters |
| `site.geojson` | the domain, the site, the crossings and the inflow lines in longitude and latitude, to look at in GIS |
| `commands.txt` | the grid options (`--crs --lower --cells --cell`) to give `prepare_rasters.py`, `prepare_rain.py`, `prepare_gauges.py` and the others |

All are written as `.part` files and then renamed one after the other,
`site.txt` last. A run that stops with an error removes these five files
of an earlier run from `--out`, so `--out` never holds a layout that is
not of the last run; test the exit status all the same.

Things to know before use:

- **The discharge is the reach's.** GEOGLOWS gives one discharge per
  reach, at its outlet. The inflow at a crossing part-way along a reach
  takes that discharge, so it includes the part of the reach's own
  catchment below the crossing. GEOGLOWS also misses or smooths the peaks
  of short storms and small streams (Gauges and high-water marks, above).
- **The inflow is a line of sources, not a river through the side.**
  The water is added along the line with no momentum, and the side behind
  it is a wall. The depth is raised at the line and settles within a few
  cells downstream; keep the site and any gauge more than about five
  cells from an inflow line. The line is centred on the GEOGLOWS reach,
  which can lie beside the channel of the DEM. A river that enters with
  its momentum is a `discharge` boundary segment, which this command does
  not write.
- **The slope is yours.** `--outflow-slope` is the slope of the friction
  line where the river leaves; the bed slope of the reach there is the
  usual choice. The tools do not read it from the terrain. One slope
  serves every outflow segment of the run.
- **The slope reaches upstream.** A slope that differs from the river's
  changes the depth over a backwater length of about the depth divided by
  the slope (1 m and 0.0008 give about 1.2 km). A margin shorter than
  that puts the site inside it; run two slopes to see the effect. The
  boundary is one-way: backwater from below the domain (a confluence, a
  bridge) is not in the run.
- **`normal_depth` needs friction.** FLUME stops unless Manning's n is
  above 0 in every cell of an outflow segment. A land-cover table that
  gives water a value of 0 does that where the river leaves.
- **Sides without a river are walls.** Only the sides, or with
  `--outflow-width` the parts of sides, where a river leaves are open.
  Rain runoff and floodplain water pond against the rest. Ground that
  falls towards a closed side fills there: look at the terrain in
  `site.geojson` before the run. When rivers enter and none leaves, or
  without `--rivers` and `--rivers-source`, the domain is a closed box;
  `site.txt` says so.
- **The whole side as outflow** lets floodplain water leave beside the
  river, and drains water at rest against that side. It cannot be used
  when a river also enters through that side: the script stops and asks
  for `--outflow-width`. An inflow line that reaches the corner cell of
  an outflow segment on the next side stops the script too.
- **Rivers the file does not hold.** A stream too small for the network
  crosses the edge unseen; its water comes only from rain in the domain.
  `--min-order` leaves the small reaches out on purpose.
- **A reach alone in the file** that crosses the edge has no link to tell
  its direction, and the script stops; give a file that also holds its
  neighbour. With `--rivers-source` there is no such file: leave the
  reach out with `--min-order`, or edit the downloaded file and give it
  with `--rivers`.
- **Check the layout.** Open `site.geojson` over a map. The margin decides
  how much of the river the run holds; no rule sets it here.
- **The screen is a first look.** A site that a published map shows dry
  can still flood from rain inside the town, a blocked drain or a larger
  flood than the map's.

#### USGS gauges for the inflows

`--gauges-source usgs` (with `--rivers` or `--rivers-source`, and
`--data`) looks for a USGS stream gauge on the river of each inflow, and
where one qualifies writes the inflow from its discharge record in place
of the GEOGLOWS model. The rule, for each inflow crossing:

1. **Gauges.** Every monitoring location with a series of instantaneous
   discharge (parameter 00060, statistic 00011) in the domain grown by
   `--gauge-search` (default 30 km), with its USGS drainage area. With
   `--gauge-period START END` the series must cover the period.
2. **Snap.** Each gauge goes on the reach, within `--gauge-snap` (default
   500 m), whose GEOGLOWS contributing area at the point nearest the gauge
   is closest, as a ratio, to the gauge's USGS drainage area. That ratio
   must lie within 1/R to R, R = `--gauge-ratio` (default 1.25). A gauge
   with no such reach is left out, with the reason in `site.txt`: its
   position is off, or the reaches near it are of another river.
3. **Same river.** The gauge's reach is the inflow reach, a reach upstream
   of it by the downstream links, or, for a gauge inside the domain, a
   reach downstream of it. On the inflow reach itself, the order along the
   reach decides the side.
4. **Area window.** A_in / A_g, the GEOGLOWS areas at the crossing and at
   the gauge, lies within 1/R to R, so no large tributary joins between
   them.
5. **Choice.** Of the gauges that pass, the one whose A_in / A_g is
   closest to 1, as a ratio; on a tie, the first id in text order.
   `sites.txt` gets the gauge with `scale=` A_in / A_g, and keeps the
   GEOGLOWS line below it as a comment. An inflow with no gauge keeps its
   GEOGLOWS line. Its `gauge_choice` line in `site.txt` names the gauges
   on its river that failed steps 3 and 4 and why; a gauge on another
   river is not named there, only in its own `gauge` line.
6. **Lag**, only with `--gauge-celerity c` (m/s). With L the distance (m)
   along the river between the gauge and the crossing, the travel time of
   the flood wave is L / c. A gauge upstream of the crossing sees the
   wave first: its record is written L / c later (`lag=` +L / c in
   `sites.txt`). A gauge downstream sees it last: its record is written
   L / c earlier (`lag=` -L / c). A gauge then passes only if L is known
   (the directions of its reach and of the inflow reach), if L / c is at
   most 30 days, and, with `--gauge-period`, if its series covers the
   period moved by the lag, [START - lag, END - lag], in place of the
   period itself. `site.txt` gets a `gauge_lag` line with L, c and the
   lag in s and h, and `sites.txt` a comment with the same.

The window of step 4 bounds the change in area between the gauge and the
crossing, not the distance between them. The distance is bounded only by
the search box: a gauge more than `--gauge-search` beyond the domain is
not seen. Each `gauge_choice` line gives the distance along the river
from the crossing to the chosen gauge, so that the travel time can be
judged (step 6 and the limits below). A gauge that passes for an inflow and lies
inside the domain also gets a stage line, when it has a gage-height
series (00065) over `--gauge-period` and a gauge datum on NAVD88, so that
`compare_gauges.py` can score the run there. When that gauge also drives
the inflow, its stage is not an independent check of the inflow: it
checks the routing and the channel between the edge and the gauge.

The areas are the columns `USContArea` and `DSContArea` (m^2) of the
GEOGLOWS streams, the areas at the upstream and the downstream end of a
reach, taken as linear in the distance along it. Both areas of A_in / A_g
come from GEOGLOWS. A relative bias of the GEOGLOWS areas that is the
same at the crossing and at the gauge cancels in the ratio; a bias that
differs between them does not. The USGS drainage area serves only the
snap. The two windows stack: A_in / A_usgs can lie anywhere from 1/R^2
to R^2 (0.64 to 1.5625 for R = 1.25).

With `--rivers` the file must have the two area columns; a reach whose
areas are missing, not above 0, or falling downstream is left out with a
note. With `--rivers-source geoglows` the reaches of the search box, with
their areas, are read by range requests into
`DIR/geoglows-network/network_<grid>_s<search>_<hash>.gpkg`, beside the
file of the reaches at the domain. The gauges are asked of the USGS Water
Data APIs in three requests (the series of 00060 and of 00065 in the
box, and the monitoring locations of the discharge gauges), kept in
`DIR/usgs-gauges/gauges_<grid>_s<search>_<hash>.json`. Both files are
named by the grid (`x0_y0_nxXny_cell`) and `--gauge-search`, so the
same options find them again on any machine. A faulty row of the gauge
record (a series with no span, a location twice) leaves that gauge out
with a note.

The list of series says when each series ended on the day of the
download. If `--gauge-period` ends more than a day after that day, a
series that has gone on since reads as ended. With `--download` the list
is then fetched again; without it, `site.txt` gets a note. Without
`--gauge-period` a gauge is chosen whatever the span of its record, and
`prepare_gauges.py` stops later if the record does not reach the run.
With no inflow crossing, or a site dry on the screen, no gauge is looked
for and `site.txt` says so.

Limits:

- **Travel time only with `--gauge-celerity`.** Without the option the
  gauge's record is used at its own times. A gauge upstream leads the
  flow at the edge, and one below the inflow lags it, by the travel time
  between them. At 20 km along the river that is 2.8 h (10000 s) at
  2 m/s, about 1.9 h at 3 m/s and 5.6 h at 1 m/s.
- **The lag is a pure translation.** With `--gauge-celerity` the record
  is moved in time and nothing else: the wave does not flatten on the
  way (no attenuation), and no tributary or local inflow joins between
  the gauge and the edge. One celerity serves every inflow and the whole
  hydrograph, though the celerity of a real wave changes with the
  discharge.
- **The celerity is the user's.** It is the speed of the flood wave, not
  of the water. A guide for flow within the banks: for a kinematic wave
  in a wide channel with Manning friction, q = h^(5/3) S^(1/2) / n per
  unit width, so c = dq/dh = (5/3) U with U = q / h the mean speed. A
  finite width lowers it: in a rectangular channel of width B and depth
  h, c / U = 5/3 - (4/3) h / (B + 2 h), 1.56 for B = 10 h. Once the
  river is out of bank, the storage on the floodplain lowers the
  celerity, and it can fall below the water speed in the channel. Where
  two gauges on the river exist, the time between their peaks over the
  distance between them gives a better value. The tool does not compute
  a celerity, from the record or otherwise.
- **Linear scaling.** The discharge is scaled by A_in / A_g with an
  exponent of 1. If the flow at a site scales as A^b instead, the scaled
  flow is off by a factor R^(1-b): for a ratio of 1.25 that is 4.6 % at
  b = 0.8 and 9.3 % at b = 0.6. The tools do not estimate b.
- **Area along a reach.** The area between the two ends of a reach is
  taken as linear in the distance. A reach whose direction the network
  does not tell gets the mean of its two areas, and a gauge on the inflow
  reach itself is then not used.
- **What the record holds.** The series list says only that a series
  exists over its span; gaps inside it and provisional values are
  reported by `prepare_gauges.py` in `gauges.txt`.

### Options of prepare_site.py

| Option | Default | Allowed values and effect |
| --- | --- | --- |
| `--crs` | required | The run's coordinate system, a projected system in metres. |
| `--cell DX` | required | m, finite, above 0. |
| `--margin M` | required | m, finite, at least two cells: the distance kept from the site to every side. |
| `--site X Y`, `--site-lonlat LON LAT`, `--footprint FILE` | exactly one | The site: a point on `--crs`; a point in degrees (longitude -180 to 180, latitude -90 to 90); or a vector file with a coordinate system and at least one geometry. |
| `--out DIR` | required | Made if missing; not an existing file. |
| `--rivers FILE` | none | A vector file of reaches with a coordinate system: one line each (the parts of a multi-line must join), ids whole numbers of 9 digits, each once. Without it and `--rivers-source` the domain has no inflow and every side is a wall. |
| `--id-field`, `--down-field` | `LINKNO`, `DSLINKNO` | The columns of the reach id and the downstream id. Only with `--rivers`. |
| `--min-order N` | none | A whole number, at least 1: reaches of an order below N give no crossing; they still tell the flow direction of their neighbours. Only with `--rivers` or `--rivers-source`. |
| `--order-field` | `strmOrder` | The column of the order, whole numbers. Only with `--min-order`, and only with `--rivers`. |
| `--snap M` | `1` | m, finite, 0 or more: how far apart the ends of two linked reaches may be. Only with `--rivers` or `--rivers-source`. |
| `--inflow-width W` | 5 cells | m, finite, at least one cell. Cut at half a cell from the ends of the side; a crossing within a cell of a corner stops the script. Only with `--rivers` or `--rivers-source`. |
| `--outflow-slope S` | none | m/m, above 0 and at most 1. Required when a river leaves the domain. Only with `--rivers` or `--rivers-source`. |
| `--outflow-width W` | the whole side | m, finite, at least two cells. The segment is centred on the crossing, on cell lines, cut at the ends of the side and never less than two cells; the rest of the side is a wall. An inflow line that overlaps an outflow segment stops the script. Only with `--rivers` or `--rivers-source`. |
| `--screen-depth FILE` | none | A raster of flood depths with a coordinate system and one band; the site with its buffer must be inside it. |
| `--screen-depth-scale F` | `1`; `0.003048` with `--screen-source` | Finite, above 0: multiplies the raster to give m (0.3048 for feet). Only with `--screen-depth` or `--screen-source`. |
| `--screen-min-depth H` | `0` | m, finite, 0 or more: the site is wet when a depth is above it. Only with `--screen-depth` or `--screen-source`. |
| `--screen-buffer B` | `0` | m, finite, 0 or more: grows the site before the screen. Only with `--screen-depth` or `--screen-source`. |
| `--rivers-source` | none | `geoglows`: the reaches of the GEOGLOWS model at the domain, from `--data`. Not with `--rivers`. |
| `--screen-source` | none | `iowa-dnr`: the Iowa DNR draft depth raster of the site's HUC-8, from `--data`. Not with `--screen-depth`. |
| `--screen-event E` | required with `--screen-source` | One of `10pct`, `04pct`, `02pct`, `01pct`, `01plus`, `0_2pct`. Only with `--screen-source`. |
| `--screen-huc HUC` | asked of the USGS WBD | 8 digits: the HUC-8 of the site. Required with `--screen-source` when `--download` is not given, and then not checked against the site; with `--download` it must be one of the site's HUC-8s. Only with `--screen-source`. |
| `--gauges-source` | none | `usgs`: an inflow takes its discharge from a USGS gauge on the same river where one passes the rule above, from `--data`. Needs `--rivers` (with `USContArea` and `DSContArea`) or `--rivers-source`. |
| `--gauge-ratio R` | `1.25` | Above 1 and at most 4: the window 1/R to R of the area ratios, for the snap and between the inflow and the gauge. Only with `--gauges-source`. |
| `--gauge-snap M` | `500` | m, finite, above 0: how far a gauge may be from its reach. Only with `--gauges-source`. |
| `--gauge-search M` | `30000` | m, finite, 0 or more: the domain grown by this is the box where gauges and reaches are read. Only with `--gauges-source`. |
| `--gauge-period START END` | none | Two times `YYYY-MM-DDTHH:MM[:SS]` in UTC, END after START: a gauge's discharge series must cover them. Only with `--gauges-source`. |
| `--gauge-celerity C` | none (no lag) | m/s, finite, above 0: the celerity of the flood wave. The record of a gauge used for an inflow is moved by L / C, L the distance (m) along the river between the gauge and the crossing: later for a gauge upstream, earlier for one downstream (`lag=` in `sites.txt`, s). A gauge whose L is unknown, whose lag is above 30 days, or whose series does not cover `--gauge-period` moved by the lag is not used. Only with `--gauges-source`. |
| `--data DIR` | required with a source | The folder of downloaded files; made if missing, not an existing file. Only with `--rivers-source`, `--screen-source` or `--gauges-source`. |
| `--download` | off | Fetch the files that `--data` does not hold whole and with their record. Only with `--rivers-source`, `--screen-source` or `--gauges-source`. |

### What the grids do not hold

- The bed is a cell average. A wall or levee narrower than a cell is
  lowered (1 m wide and 2 m high on a 5 m cell becomes 0.4 m), and a narrow
  channel is partly filled. The tools have no rules that keep crests.
- 3DEP is bare earth and hydro-flattened: a water body is at its water
  surface, with no bathymetry (the Gowanus Canal is one). Culverts under
  embankments are absent.
- Building heights are heights above the ground. A field that holds the
  roof elevation, or a DEM that is a surface model with the buildings in
  it, counts the buildings twice.
- The bed keeps the vertical datum of its source; `rasters.txt` records it
  (NAVD88 for 3DEP). Tide, boundary and sewer invert levels must use the
  same datum.
- On a grid coarser than the land cover, a cell takes the class of the
  largest area, so smaller classes do not count in its Manning's n or its
  canopy capacity. The capacity of a cell is then not the area mean: with a
  forest of 2.5 mm on ground of 0 mm, a cell that is 20 % forest gets 0,
  not 0.5 mm, and one that is 80 % forest 2.5, not 2 mm. Until
  PF-02 it took GDAL's mode, which counts every raster cell a grid cell
  touches once, however small the overlap: a cell moved 0.1 m off the
  raster could take a class that covers 0.7 % of it.
- MRMS rain is on cells of about 1 km. A rain cell finer than that does not
  add detail: it splits the depth of one MRMS cell, or of the few it meets.
- `--missing zero` and `--missing previous` put rain that was not measured
  into the grids: `zero` can only lower the depth, and `previous` repeats
  the rain of an earlier interval for as long as a cell stays missing, with
  no limit on the number of files. Read the counts and
  `missing_previous_longest_run` in `rain.txt` before using the rain. A whole MRMS file that is not there still stops the
  script.
- `MultiSensor_QPE_01H_Pass2` is out about 2 hours after the hour and the
  radar-only products a few minutes after their time, so the script serves
  past events, not forecasts.
- A stage gauge reads one cell. A gauge on a channel narrower than a cell
  reads a cell whose bed is the cell mean, so the modelled stage is
  smoothed there.
- Datums other than NAVD88 are not converted (the tools do not use VDatum):
  give `datum=M` and marks already on the datum of the bed. The one
  exception is a stage gauge on a tidal datum, `datum=NAME@STATION`, whose
  offset holds at the tide station and is an estimate away from it.
- An inflow adds water inside the domain and nothing else: it gives no
  momentum, and FLUME does not take water out at a negative discharge.
- The synthetic network is a design, not a survey. Its catchments are the
  cells nearest each manhole, not the paths water takes over the surface.
  It is sized for one rain intensity, with one runoff coefficient, and
  every outfall is FREE: no tide or river stage at the outfall.
- A street that closes a loop carries no pipe. A bridge or a tunnel is
  left out, and a street that passes over another one meets it at a
  manhole as if they crossed.
- An outfall has no inlet. A junction in a building cell keeps its pipes
  but has no inlet and drains no area; if it floods, its water leaves the
  model (FLUME counts it as lost).
- One intensity sizes every pipe, with no reduction for a longer time of
  concentration downstream, so the larger pipes are conservative.
- A unit-hydrograph inflow is lumped and linear: one area, one time of
  concentration, one loss rule and the mean rain of the basin; twice the
  rain excess gives twice the discharge at every time. No base flow, no
  routing along the channel, no snow, no recovery of the soil between
  bursts. The time of concentration, the curve number and the peak rate
  factor are the user's and set the answer: on a plane under a short burst
  the standard factor of 484 gave a peak 1.59 times that of rain on the
  grid, and 300 one 1.04 times it (`Tests/UnitHydrograph`). The handbook
  suggests subareas of at most 20 square miles; the script notes a larger
  one and goes on. The area of a polygon is that of its projection, so
  the map scale of the coordinate system enters (under 0.1 % within a UTM
  zone).
- A design storm is the same in every cell. Without `--areal-reduction` it
  has the point depth of Atlas 14, which over a large area is more than the
  mean depth of that return period; with it, one factor holds for the whole
  storm (above). The return period is that of the rain, not of the flood.
- The depths are not smoothed (NEH 630.0406, above), and the annual-maximum
  series is not read. `--download` of a temporal file serves Volume 8 only.
  The NRCS pattern stops at sites where its curve falls (some arid western
  sites, above).

## Data and acknowledgements

Nothing is redistributed in `tools/`. `--download` fetches the files
from the services below. They are live services, so a later download can
differ; `rasters.txt`, `rain.txt`, `gauges.txt`, `sewer.txt` and
`design_storm.txt`, and `site.txt` for the two site downloads, record the
date and the address. All were read on 30 November 2026, NOAA Atlas 14 on
3 December 2026, and the three sources of the site command on
4 December 2026. `Tests/DesignStorm`
holds two NOAA Atlas 14 files of one place (its README).

| Data | Source | Terms, as read on that day |
| --- | --- | --- |
| Terrain, bare earth, NAVD88 | U.S. Geological Survey, *3D Elevation Program (3DEP)*, dynamic elevation service of The National Map, <https://elevation.nationalmap.gov/arcgis/rest/services/3DEPElevation/ImageServer> | USGS data are in the U.S. public domain |
| Land cover | J. Dewitz (2023), *National Land Cover Database (NLCD) 2021 Products* (ver. 2.0, June 2026), U.S. Geological Survey data release, <https://doi.org/10.5066/P9JZ7AO3>; served by the Multi-Resolution Land Characteristics Consortium, <https://www.mrlc.gov/geoserver/mrlc_download/wcs>. The earlier years are on the same service. | USGS data are in the U.S. public domain |
| Soil map units and surface texture | Soil Survey Staff, Natural Resources Conservation Service, U.S. Department of Agriculture, *Soil Survey Geographic (SSURGO) Database*, through Soil Data Access, <https://sdmdataaccess.sc.egov.usda.gov> | USDA data are in the U.S. public domain |
| Radar rain | NOAA *Multi-Radar/Multi-Sensor System (MRMS)*, NOAA Open Data Dissemination (NODD) on AWS, <https://registry.opendata.aws/noaa-mrms-pds>; product tables of the NOAA National Severe Storms Laboratory, <https://www.nssl.noaa.gov/projects/mrms/operational/tables.php>. Suggested citation: "NOAA Multi-Radar/Multi-Sensor System (MRMS) was accessed on [date] from https://registry.opendata.aws/noaa-mrms-pds.", with the date of `rain.txt`. | Open to the public, may be used as desired; NOAA asks for attribution, that no NOAA endorsement be implied, and that modified data not be presented as the original. The grids written here are modified: regridded and turned into rates |
| FLASH products | NOAA *Flooded Locations and Simulated Hydrographs (FLASH)*, NOAA National Severe Storms Laboratory and the University of Oklahoma, in the MRMS bucket of the line above; method in Flamig, Vergara and Gourley (2020), <https://doi.org/10.5194/gmd-13-4943-2020> (read on 28 December 2026) | As for MRMS. Nothing is redistributed; the tests use synthetic files |
| Forecast rain | NOAA *High-Resolution Rapid Refresh (HRRR)*, NOAA Global Systems Laboratory and NCEP Environmental Modeling Center, NOAA Open Data Dissemination (NODD) on AWS, <https://registry.opendata.aws/noaa-hrrr-pds/> (read on 10 December 2026). Cite as "NOAA High-Resolution Rapid Refresh (HRRR) was accessed on [date] from https://registry.opendata.aws/noaa-hrrr-pds.", with the date of `rain.txt`. | As for MRMS: open to the public; NOAA asks for attribution, that no NOAA endorsement be implied, and that modified data not be presented as the original. The grids written here are modified: regridded and turned into rates. Nothing is redistributed; the tests use synthetic messages |
| Hourly rain analysis | NOAA Office of Water Prediction, *Analysis of Record for Calibration (AORC)* version 1.1, NOAA Open Data Dissemination (NODD) on AWS, <https://registry.opendata.aws/noaa-nws-aorc/>, bucket `noaa-nws-aorc-v1-1-1km` (read on 10 December 2026). Cite as "NOAA Analysis of Record for Calibration (AORC) was accessed on [date] from https://registry.opendata.aws/noaa-nws-aorc.", with the date of `rain.txt`. The gauge check used the hourly data of the *U.S. Climate Reference Network* (NOAA National Centers for Environmental Information), station Boulder 14 W, <https://www.ncei.noaa.gov/pub/data/uscrn/products/hourly02/>. | As for MRMS: open to the public; NOAA asks for attribution, that no NOAA endorsement be implied, and that modified data not be presented as the original. The grids written here are modified: regridded. Nothing is redistributed; the tests use synthetic stores |
| Stream discharge and gage height | U.S. Geological Survey, *USGS Water Data for the Nation*, Water Data APIs (OGC API), <https://api.waterdata.usgs.gov/ogcapi/v1>; the collections `monitoring-locations` and `continuous`, and for `prepare_site.py --gauges-source usgs` `time-series-metadata` (read on 4 December 2026) | USGS data are in the U.S. public domain. Recent values are provisional and may be revised; `gauges.txt` counts them |
| Tidal datums of tide stations (`datum=NAME@STATION`) | Center for Operational Oceanographic Products and Services (CO-OPS), NOAA National Ocean Service, *Tides and Currents*, <https://tidesandcurrents.noaa.gov>; station datums through the CO-OPS Metadata API, <https://api.tidesandcurrents.noaa.gov/mdapi/prod/> (read on 22 December 2026) | A work of the U.S. Government in the public domain, free to use; NOAA asks for attribution (<https://tidesandcurrents.noaa.gov/disclaimers.html>). `gauges.txt` carries the credit and the day of the download. Nothing is redistributed; the tests use synthetic answers |
| River discharge of ungauged rivers | *GEOGLOWS Hydrological Model Version 2*, GEOGLOWS and the European Centre for Medium-Range Weather Forecasts (ECMWF), through the REST API <https://geoglows.ecmwf.int/api/v2>; registry <https://registry.opendata.aws/geoglows-v2>. Described in R. C. Hales, E. J. Nelson, M. Souffront, A. L. Gutierrez, C. Prudhomme, S. Kopp, D. P. Ames, G. P. Williams and N. L. Jones (2025), Advancing global hydrologic modeling with the GEOGloWS ECMWF streamflow service, *Journal of Flood Risk Management* 18(1), e12859, <https://doi.org/10.1111/jfr3.12859> (the paper describes version 1). Citation asked for: "GEOGLOWS Hydrological Model Version 2 was accessed on [date] from https://registry.opendata.aws/geoglows-v2.", with the date of each download, which the credit line of `gauges.txt` carries; each table's header carries the licence. | Creative Commons Attribution 4.0 (CC BY 4.0). The runoff is © 2023 ECMWF, source <https://www.ecmwf.int>, under CC BY 4.0; ECMWF does not accept any liability whatsoever for any error or omission in the data, their availability, or for any loss or damage arising from their use. The tables written here are modified: cut to the period, and for a statistic, combined over the members. The river network derives from TDX-Hydro, under CC BY-SA 4.0. Nothing is redistributed; the tests use synthetic records |
| River network (`prepare_site.py --rivers-source geoglows`) | The streams files of the *GEOGLOWS Hydrological Model Version 2*, bucket `geoglows-v2` on AWS, <https://registry.opendata.aws/geoglows-v2>: `hydrography-global/vpu-boundaries.gpkg` and `hydrography/vpu=<VPU>/streams_<VPU>.gpkg`. The network derives from TDX-Hydro of the U.S. National Geospatial-Intelligence Agency. Read on 4 December 2026. | The AWS registry and the bucket's licence file give CC BY 4.0, with the TDX-Hydro lines under CC BY-SA 4.0; the GEOGLOWS catalog page gave CC BY-NC-SA 4.0 on the same day. Check before passing a streams file on. The file written is modified: cut to the reaches at the domain, forked reaches cut to one line. With `--gauges-source usgs` a second file holds the reaches of the search box with their contributing areas (`USContArea`, `DSContArea`), not modified. Nothing is redistributed |
| Flood depth for the screen (`--screen-source iowa-dnr`) | Iowa Department of Natural Resources, with the Iowa Flood Center, *Draft Flood Depth of the 2-Dimensional Base Level Engineering Modeled Annual Chance Flood Events*, <https://geodata.iowa.gov/pages/8789521879b141f284e3c1d4c44a78b3>; one zip per HUC-8 at `https://iowageodata2.s3.us-east-2.amazonaws.com/inlandWaters/floodplains/flood_depth2/depth_<HUC>.zip`. Read on 4 December 2026. | The page names no licence. It says the 2D BLE information is free to the citizens of Iowa, the project partners and other professionals, and that the grids are a draft, not for regulatory use, usable as best available data. With no licence named, nothing is redistributed and no raster is committed; the tests use synthetic rasters |
| HUC-8 of a site | U.S. Geological Survey, *Watershed Boundary Dataset (WBD)*, map service of The National Map, <https://hydro.nationalmap.gov/arcgis/rest/services/wbd/MapServer> (layer 4, HUC-8) | USGS data are in the U.S. public domain |
| High-water marks | Your own file. The USGS Short-Term Network (STN), <https://stn.wim.usgs.gov>, holds the marks of past floods; it returned HTTP 403 on that day, so nothing is downloaded from it | As given by the source of your file |
| Street centrelines | © OpenStreetMap contributors, <https://www.openstreetmap.org>, through the Overpass API of <https://overpass-api.de> | Open Database License 1.0, <https://www.openstreetmap.org/copyright>: credit "OpenStreetMap contributors" and keep the data under the ODbL. `sewer.txt` and the title of `network.inp` carry the credit. The public Overpass instance asks for fair use |
| Precipitation-frequency depths and temporal distributions | NOAA Atlas 14, Precipitation Frequency Data Server (PFDS) of the NOAA National Weather Service, Office of Water Prediction, Hydrometeorological Design Studies Center, <https://hdsc.nws.noaa.gov/pfds/>: depths through `https://hdsc.nws.noaa.gov/cgi-bin/new/fe_text_mean.csv`, temporal distributions of Volume 8 under `https://hdsc.nws.noaa.gov/pub/hdsc/data/mw/`. Volume 8: S. Perica, D. Martin, S. Pavlovic, I. Roy, M. St. Laurent, C. Trypaluk, D. Unruh, M. Yekta and G. Bonnin (2013), *NOAA Atlas 14 Volume 8 Version 2, Precipitation-Frequency Atlas of the United States, Midwestern States*, NOAA, National Weather Service, Silver Spring, MD; the other volumes are cited in the same way. | Information on NWS web pages is in the public domain unless noted otherwise, <https://www.weather.gov/disclaimer>; do not claim it as your own, imply an NWS endorsement, or modify it and present it as official. The hyetographs written here are derived from it, not NOAA products |
| Flood input format of ERAD | ERAD, *Energy Resilience Analysis for electric Distribution systems*, National Laboratory of the Rockies, <https://github.com/NLR-Distribution-Suite/erad> (read at commit bf6d6a5, 4 November 2026: `erad/models/hazard/flood.py`, `erad/models/asset.py`, `erad/engine/hazard_calcs.py`); docs <https://nlr-distribution-suite.github.io/erad/> | BSD 3-Clause. Only the field names, units and the depth rule are followed; no ERAD code is copied, and erad is not needed except for `--hazard-system` |
| Unit-hydrograph method | USDA Natural Resources Conservation Service, *National Engineering Handbook, Part 630 Hydrology, Chapter 16: Hydrographs*, 210-VI-NEH, March 2007 | A U.S. Government publication. Only the method is used; Table 16-2 is in the code, and the numbers of Example 16-1 and Table 16-5 are pinned in the tests |
| Design-storm method | W. H. Merkel, H. F. Moody and Q. D. Quan, *National Engineering Handbook, Part 630 Hydrology, Chapter 4: Storm Rainfall Depth and Distribution*, 210-630-H, Amend. 88, USDA Natural Resources Conservation Service, August 2019, sections 630.0405 to 630.0407 | A U.S. Government publication. Only the method is used; the worked-example tables are pinned in the tests |
| Areal reduction factors | D. M. Hershfield, *Rainfall Frequency Atlas of the United States for Durations from 30 Minutes to 24 Hours and Return Periods from 1 to 100 Years*, Technical Paper No. 40, U.S. Weather Bureau, Washington, D.C., May 1961, figure 15; scan served by the NOAA National Weather Service, <https://www.weather.gov/media/owp/oh/hdsc/docs/TechnicalPaper_No40.pdf>, read on 23 December 2026 | A U.S. Government publication. Only values traced from the figure are in the code; the paper is not redistributed |
| Building footprints (the example below) | City of New York, Office of Technology and Innovation, *Building Footprints*, NYC Open Data, <https://data.cityofnewyork.us/d/5zhs-2jue> | NYC Open Data terms of use. The catalog record names no licence, so no file is committed |
| Soil moisture (`prepare_moisture.py`) | NOAA Office of Water Prediction, *National Water Model*: operational output on the NOAA Open Data Dissemination (NODD) bucket `noaa-nwm-pds`, <https://registry.opendata.aws/noaa-nwm-pds/>, and the *NOAA National Water Model CONUS Retrospective Dataset* v3.0, bucket `noaa-nwm-retrospective-3-0-pds`, <https://registry.opendata.aws/nwm-archive/>; about the model <https://water.noaa.gov/about/nwm>. Layer thicknesses from the Noah-MP namelist template of WRF-Hydro, <https://github.com/NCAR/wrf_hydro_nwm_public>. Read on 10 December 2026. | NOAA data disseminated through NODD are open to the public and can be used as desired; NOAA asks for attribution, that no NOAA endorsement or affiliation be implied, and that modified data not be presented as original. The deficit grids written here are modified (sampled, averaged over layers and subtracted from a porosity). Nothing is redistributed; the tests use synthetic files |
| Burn severity codes (`prepare_burn.py --source mtbs`) | The class definitions of the *Monitoring Trends in Burn Severity (MTBS)* program of the U.S. Geological Survey and the USDA Forest Service, FAQ "What are the MTBS thematic burn severity data class descriptions?", <https://www.mtbs.gov/faqs>; the BARC classes of the USGS BAER Imagery Support program, <https://burnseverity.cr.usgs.gov/baer/>. Both read on 5 December 2026. | Only the code definitions are used; nothing is downloaded or redistributed. The tests use synthetic rasters |

Thanks to NOAA and the National Severe Storms Laboratory for MRMS and its
tables, to the NOAA Global Systems Laboratory and the NCEP Environmental
Modeling Center for HRRR and its open forecasts, to the NOAA Office of
Water Prediction for AORC and to NCEI for the Climate Reference Network,
and to the NOAA Open Data
Dissemination program and Amazon Web Services for hosting them. Thanks to
the U.S. Geological Survey for the 3DEP
elevation and the NLCD, to the Multi-Resolution Land Characteristics Consortium for serving the
NLCD, to the Natural Resources Conservation Service for SSURGO and Soil
Data Access, and to the City of New York for its open building footprints.
Thanks to the U.S. Geological Survey and its Water Resources Mission Area
for the stream gauges and the Water Data APIs, and to the people who keep
the gauges running through floods. Thanks to the Center for Operational
Oceanographic Products and Services (CO-OPS) of the NOAA National Ocean
Service for the tide stations, their published datums and the Metadata
API. Thanks to the OpenStreetMap
contributors for the streets, and to the operators of the Overpass API for
serving them. Thanks to the GEOGLOWS team at Brigham Young University and
its partners, and to ECMWF, for the GEOGLOWS Hydrological Model and its
open data service, and to Amazon Web Services for hosting it. Thanks to the
Hydrometeorological Design Studies Center of the NOAA National Weather
Service and the authors of NOAA Atlas 14 for the precipitation-frequency
estimates and the PFDS, and to the authors of NEH 630 chapter 4 and NRCS
for a design-storm procedure documented in enough detail to reproduce.
Thanks to D. M. Hershfield and the U.S. Weather Bureau for the area-depth
curves of Technical Paper No. 40, and to the NOAA National Weather Service
for keeping the paper online.
Thanks to the authors of NEH 630 chapter 16 and to NRCS for the
dimensionless unit hydrograph and a worked example with every number
printed.
Thanks to the Iowa Department of Natural Resources and the Iowa Flood
Center for the statewide 2D Base Level Engineering depth grids and for
publishing them by HUC-8, and to the U.S. Geological Survey for the
Watershed Boundary Dataset. Thanks to the Monitoring Trends in Burn
Severity program (U.S. Geological Survey and USDA Forest Service) and the
USGS BAER Imagery Support program for burn severity maps of every large US
fire and for documenting their classes.
Thanks to the NOAA Office of Water Prediction for the National Water Model
and its open operational and retrospective output, to the WRF-Hydro team
at NCAR for the model code and its documented namelists, and to the NOAA
Open Data Dissemination program and Amazon Web Services for hosting the
files.
Thanks to the ERAD developers at the National Laboratory of the Rockies
(A. Latif, K. Duwadi, K. Sedzro, S. A. Abraham, B. Palmintier) for ERAD
and its open flood model. The sewer coupling runs EPA SWMM 5.2 of the U.S.
Environmental Protection Agency.

The column names of the river network (`LINKNO`, `DSLINKNO`, `strmOrder`)
are those of the streams files of the GEOGLOWS Hydrological Model Version
2, as its Hydrography page describes them
(<http://training.geoglows.org/rfs/datasets/hydrography/>, read on
4 December 2026); the network derives from TDX-Hydro of the U.S. National
Geospatial-Intelligence Agency. Thanks to the GEOGLOWS team for a river
network whose ids are also the keys of its discharge. On that day the AWS
registry gave the licence as CC BY 4.0 and the GEOGLOWS catalog page as
CC BY-NC-SA 4.0; check it before passing on a streams file. No streams
file or depth grid is redistributed here: the tests use synthetic
networks and rasters.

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

Wind and pressure of a NetCDF file `storm.nc` over the Brooklyn rain grid
above, from 12:00 to 18:00 UTC:

```bash
python3 tools/prepare_surge.py --crs EPSG:32618 \
    --lower 583000 4500000 --cells 400 300 --cell 25 \
    --start 2023-09-29T12:00 --end 2023-09-29T18:00 \
    --netcdf storm.nc --out brooklyn_surge
```

Add `brooklyn_surge/surge.inputs` to the deck with
`flume.surge.drag_coefficient`.

A synthetic sewer under the streets of the Gowanus square, with the bed
and buildings of `prepare_rasters.py` above, for a 10-year rain of 100 mm/h
(an example: take the design rain and runoff of your place):

```bash
python3 tools/prepare_sewer.py --crs EPSG:26918 \
    --lower 585400 4502900 --cells 500 500 --cell 2 \
    --start 2023-09-29T11:00 --end 2023-09-29T13:00 \
    --bed gowanus_rasters/bed.asc --building-grid gowanus_rasters/buildings.asc \
    --data gowanus_data --download --out gowanus_sewer \
    --runoff 0.9 --intensity 100 --cover 1 --min-slope 0.001 --roughness 0.013 \
    --inlet-area 0.5 --inlet-perimeter 3
```

Add `gowanus_sewer/sewer.inputs` to the deck, and build FLUME with
`-DFLUME_WITH_SWMM=ON`.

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

The CTest `sewer_prep` (`Tests/SewerPrep`) lays a network under two
synthetic streets and checks every pipe against values worked out by hand;
`sewer_prep_overflow` and `sewer_prep_head` run FLUME on the files it
writes, in both exchange modes, and close the water balance
(`Tests/SewerPrep/README.md`).

The footprints are a live service: the 1861 footprints of the Gowanus
README were 1854 on 30 November 2026. These results need the network, so
no test or CTest repeats them.

## Tests

```bash
python3 -m pytest tools/tests
```

or, from a build directory where pytest and the packages import,
`ctest -L tools` (the test `tools_pytest` runs every test file; it
is not registered when they do not import, and where only pytest and numpy
import, `tools_prepare_design_storm`, `tools_run_scenarios`,
`tools_prepare_unit_hydrograph` and `tools_streams` run the tests that need
no more). The tests use synthetic rasters and polygons with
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

The burn severity tests (`tests/test_prepare_burn.py`) build each raster
by hand with the class of every grid cell written out: MTBS codes on the
centre rule, a code 6 under the grid and beside it, codes 1 and 5 against
code 2 under one coarse cell (the class is taken before the areas), a
coarse cell moved 0.1 m (GDAL's mode gave the class of 0.7 % of it), a
mosaic in CONUS Albers around a UTM grid, dNBR on each threshold and on
the next float below it, and every option that must stop. 30 one-line
changes to the code were each caught by at least one test. The CTests
`burn_prep_mtbs` and `burn_prep_dnbr` (`Tests/BurnPrep`) run FLUME on the
grid the tool writes.

The FLARE tests (`tests/test_prepare_burn_flare.py`) write each fire
plotfile by hand in the layout of FLARE's `WriteFirePlotfile`, with loads
whose fraction consumed is exact in binary (2 kg/m² and 2 (1 - f)), so each
cell's class is known. 30 one-line changes to the code were each caught.
`burn_prep_flare` (`Tests/BurnPrep`) runs FLUME on a grid written from two
such plotfiles. The tool was also run on the plotfiles of a real FLARE run
(FLARE 7cab28c, `Exec/RegTests/FireBurnout/inputs_base`, 60 s of grass
fire on 1.25 m fire cells): the fraction was above 0 in exactly the 926
fire cells whose `fire_arrival_time` was 0 or more, and 0 in every other. Across those cells f = 1 - exp(-age / tau) with tau 6.3 to 6.6 s.

The soil moisture tests (`tests/test_prepare_moisture.py`) write NWM land
files with netCDF4 in the layout of the real ones (checked on the
operational file of 2025-02-13 12 UTC and the retrospective file of
2013-09-12 00 UTC) and work out each cell's deficit from the file's
`GeoTransform` with pyproj and floor(), not with the tool's reader. 15
one-line changes to the code (the weights not divided by the depth, the
sign of the deficit, always the top layer, the 3-hour check, the wet-cell
stop, the coordinate tolerance, the valid-time check of a reused file,
reading the layers below `--depth`, and after the review the 0-to-1 check,
the length check of a download, the table row check, the coverage check
and its call, the future-time check and the porosity read before the
download) were each caught. The CTests
`moisture_prep_uniform` and `moisture_prep_half_wet` (`Tests/SoilMoisture`)
run FLUME on the grid the tool writes; a change in FLUME that gives every
cell the largest deficit fails `moisture_prep_half_wet`.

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

The `--missing` tests use three 15-minute files of 4 x 5 MRMS cells on the
plate carree projection and a rain grid of 2 x 4 cells of half an MRMS
cell, a quarter cell off the MRMS edges, so each rate is known by hand.
One MRMS cell is missing in the second and third files and another in the
third. They pin the grids of `zero` and of `previous` (a fill carried on
into the third file, and a cell that takes the second file's value, not
the first's), the counts and the mean depth in `rain.txt`, the lines
printed, the stop in the first file with `previous`, missing values
outside the rain grid, `rain.txt` of a run without the option against the
text written before the option existed, the same bytes with `stop`, and
each stop of the option. They also pin the longest run of fills (2 files
in the case above; 1 file in a case of four files where a cell is missing,
read, and missing again), a second pass over the files against the first,
and the next fill after the caller changes the arrays it gave and got. 25
one-line changes to the new code (among them a zero fill left out,
`previous` filled with 0 or with the first file, each count off, a fill
not printed, 0 taken as missing, the option accepted with another source,
the run length not started again or off by one, no reset before a second
pass, and the file before kept without a copy) were each caught by at
least one test.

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

The NetCDF wind and pressure tests write CF NetCDF files with netCDF4.
Planes in x and y on the run's own system come back as the plane at each
output centre (bilinear interpolation is exact on a plane), with the
output grid, its ring, the index and the deck checked. Winds of 10 m/s to
the east, to the north and at a slant on a longitude-latitude file must
come out in UTM zone 18 turned by the meridian convergence
`atan(tan(lon - lon0) sin(lat))`, worked out on the sphere without pyproj
(within 2e-5 m/s, or 6e-5 m/s above 10 m/s where 6 digits are written),
with their speed kept; `x_wind` on cells of UTM zone 17 must turn by the
difference of the two convergences (within 2e-5 rad; the sphere and the
ellipsoid differ by 2.6e-6 rad there), and `x_wind` on a longitude-latitude
file as east. The tests also cover every unit factor of the table but the
spellings, the times from the last at or before `--start` to the first at
or after `--end` (a negative time and one that is not whole seconds), the
default cell on a projected and a longitude-latitude file, the 10 digits of
the pressure, fill values read with a weight of 0 and above 0, `time:
point`, `--wind-frame` over the `standard_name`, and every check that must
stop (the pressure at the ground by `standard_name`, `air_pressure` and by
`--pressure-var`, a height of 100 m, too little coverage on each side,
unknown units, components swapped or in two frames, the same variable
twice, an empty or unknown variable, an unknown frame, `time: mean` and
other methods after other names, a pressure above and below its range and
a wind of either sign out of range, a file that does not reach the ring, a
`--surge-cell` coarser than the file or too fine, options of a field not
written, two candidates, components on different times, a missing file and
`--end` before `--start`). 37 one-line changes to the code were each
caught by at least one test: the turn of the wind, its sign, the turn of
its north part and e2 taken as e1 mirrored; the first entry; the half-cell
offset of the sampling; the hPa, knot, mph and km/h factors; the ring and
the cap of 2^26 cells; the height check; the cell-method check, its parse
of names before the method, `time: point` taken, and the note of a missing
`cell_methods`; the ground-pressure check and `air_pressure` in it; the
weight-0 rule; the coverage check, on the east and on the south; the frame
choice and `--wind-frame` over the `standard_name`; the range checks of the
wind (both signs) and of the pressure (both ends); the time checks of the
file and of `--start` and `--end`; the empty name; the default cell (its
quarter and its floor at `--cell`); the refusal of a coarse
`--surge-cell`; and the digits of the pressure. One change survives and
gives the same answer: on a longitude-latitude file the grid frame turned
through the file's own system instead of WGS84, which there are the same.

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

The tidal-datum tests (`tests/test_gauge_datums.py`) write answers of the
CO-OPS Metadata API in its layout and replace the download, so none needs
the network. They pin the offset by hand (MLLW 1.000 m and NAVD88 1.250 m
above the station datum: 0.5 m above MLLW is 0.25 m on NAVD88), the
offsets of The Battery, New York (8518750: MLLW -0.846 m, MSL -0.063 m,
MHHW 0.695 m, typed in from the API's answer of 22 December 2026), each
check that must stop (no NAVD88 value, no datum of the name, feet, a value
that is not finite, two values, an empty list, another orthometric datum,
NAVD88 named with no height of it, a range in place of a datum, the bound
of 20 m at and past its edge), the sites-file field and its faults with
the whole text of the message, the request, the record and a record of
another station, one download a station, the header with the day of the
record and the `gauges.txt` lines, and the
files of a run without the field, character for character as the script
wrote them before it. A tidal site is tested both ways: its discharge
stops an inflow with the count of negative values and the lowest, and its
stage, below 0 too, is written. With `lag=` the count and the lowest
value are those of the values kept, not of the whole record, and a line
with `datum=` beside `lag=` or `scale=` stops on the use that does not
take it. 28 one-line changes to the code (among
them the sign of the offset, the request in feet, the units check, the
row read, NAVD88 replaced by the station datum, the count of negative
discharges and the datum read and ignored) were each caught by at least
one test.

The sewer tests pin the pipe capacity and the rational flow against their
formulas, a street pipe by hand from the bed to the inverts, the cut into
equal pieces, the shorter of two streets between one pair of manholes, a
closed loop, the order of the manholes, the outfall on each edge and away
from them, the ties of the areas (three or more manholes at one distance),
the diameter that never shrinks, crowns matched below the cover, the
outfall invert, extra barrels, the bed read north side first, the bridge
and tunnel fields, the building cells, the files and keys written in both
exchange modes, the outlet pipe of an outfall that takes two pipes (every
outfall ends one link, on three layouts), a street end that misses
another street by rounding, the rim outfall above the bed in both
precisions, the Overpass record and its remark, and every check that must
stop. 41 one-line changes to the code (among them the capacity, the
rational factor, the piece count, the link length, the manhole order, the
edge test, the outfall choice, the tie rule, the no-shrink rule, the crown
match, the cover at the lower end, the barrels, the outfall invert, the
loop, the outlet pipe, the snapping, the float32 rounding of the rim
outfall, the bounding box order, the bridge field, the row order of the bed,
the surcharge depth of head mode and the grid checks) were each caught by
at least one test.

The unit-hydrograph tests pin the method to Example 16-1 of NEH 630
chapter 16 (4.6 square miles, time of concentration 2.3 h, curve number
85): the accumulated runoff of Table 16-3 to its two decimals (one entry,
2.54 in at 4.8 h, is 2.529 by the equation), the sum over the blocks of
the handbook's own ordinates and increments against all 46 values of
Table 16-4 (peak 2356 ft3/s at 6.3 h), the computed unit hydrograph within
6 ft3/s of the ordinates the handbook read off its plot, and the computed
flood peak at 6.3 h, 2352 ft3/s before the volume factor and 2349 as the
tool writes it. The exponents of the gamma curve are
pinned to Table 16-5. Closed forms pin the rest: the volume to round-off
for five peak rate factors and three steps, the peak of one block at Tp,
Green-Ampt under steady rain with any number of blocks, and polygons with
holes and concave rings cut by the rain cells. 48 one-line changes of the
two files were each caught by at least one test.

The design-storm tests pin the NRCS curve to the worked example of NEH
630.0407 (Columbus, OH, 25-year): all 241 values of figures 4-65 to 4-69
to their 4 printed decimals, the value at 12.0 h to the 5 of step 8, and
the preliminary points of figure 4-64. The extraction of a shorter
duration is pinned to Example 4-5 (figure 4-35). The 24-hour storm, read
back from `hyetograph.txt`, gives the NEH curve again; each duration holds
its Atlas 14 depth to 1e-9 and has its peak 6 minutes at 12.0 h of the
24-hour curve. Further tests cover the rise of incremental intensity of
the NEH example (at 6 hours), a curve that falls in step 3 and in step 5, a
coarser step and a step snapped to its multiple, the start time and its
range, the Atlas 14 pattern of each quartile and decile, 96 hours from the
4-day row, the PFDS and temporal file checks (a return period twice, a
NaN, a byte-order mark, volumes that differ), a download that is an error
page, the download record and every option check. 22 one-line changes to
the code (the misprinted c3 of step 5, the Factor(11.7) constant, step 8,
the mirror of step 7, the rise test, the rate over the step, the inch
factor, the falling-curve stop and the piece it names, the unit and series
checks of the PFDS file, the row of the duration, the quote check, the two
volume checks, the start range, the step snap, the NaN check, the check of
a download, the repeated return period and the byte-order mark) were each
caught by at least one test. The CTests of
`Tests/DesignStorm` run FLUME with three storms of a real place.

The scenario tests check `scenario.inputs` line by line, every check of
the table and of `--set` (each must stop `write`), a bad storm in a later
row (an option, a return period, a duration) that must leave nothing
written, a comment line with a quote, the storm of a row against the
Atlas 14 depth of Rock Valley, `run_all.sh` run with a stand-in for FLUME
and for the launcher (the record of a finished run, a relative `FLUME`, a
bad `NP`), the commands of `run` (with a stand-in runner), the skip of a
finished run, the run again after a changed row and after a changed
included file (and `gather` refusing both until then), a launcher that
cannot start, the names of the failed runs, and the four tables against
three hand-made runs whose spreads are worked out by hand (an asset first
above its level at 0 s counts as flooded; one is above at the end). 35
one-line changes to the code were each caught by at least one test: the
flooded rule, the first_above spread, the order and content of the deck,
the finished-line pattern, the overlap checks, the skip, the failure test,
the unfinished stop, the step column, the median, the duplicate name and
its case, the NaN check, the row length, the storm_ari rule, the comment
lines read before the CSV, the --np check, the two storm pre-checks, the
exit status of `run_all.sh`, the balance columns, the files check, the
empty `--set`, the inputs hash and the included files in it, the stale
stop, the record of `run_all.sh`, its `NP` and `FLUME` handling, the row's
temporal file and the launcher error. The CTests of `Tests/ScenarioRuns`
run FLUME on four scenarios of the substation and check the tables against
the files FLUME wrote.

The ERAD tests check each area against hand-made gauge files and
plotfiles: the water elevation, depth, bed and speed of every wet record,
the dry records left out (and `--wet-depth` at its edge), the timestamps
(an offset turned into UTC), the polygon against the cell corners taken
back to UTM within 1 mm, two gauges or assets in one cell sharing one
area, the peak with its largest surface and largest speed at different
times and a fast film below `--wet-depth` left out of it, the cell of an
asset by FLUME's rule (a face and a hair below it, the high edge, floor in
x and y), a single-precision gauge and plotfile, an asset on a cell corner
and one on an edge whose round trip through UTM would hide it, a NaN in a
plotfile, a CSV with a byte-order mark, the output paths, a gauge file cut
short, and every check that must stop. `test_erad_reads_the_hazard_system`
reads the HazardSystem back with ERAD and has ERAD compute the depth at
an asset; it needs erad (Python 3.10 or later) and is skipped where erad
is not installed, so it is not in the CI. It was run on 3 December 2026
with erad at commit bf6d6a5 installed from GitHub on Python 3.13: all 22
tests pass. There ERAD's own flood example does not read back with pint
0.26.2 (a `DimensionalityError` in its default fragility curves, before
any flood is read) and does with pint 0.24.4, so install
`pint==0.24.4` beside erad until ERAD pins it. 35 one-line changes to
the code were tried and 34 were caught by at least one test
(among them the face rule, the high-edge cell, the wet rule, the speed,
the time unit and zone, the peak time and speed, the corner order, the
plotfile index order, the gauge cell check in double and single
precision, the plotfile grid check in both, the NaN check, the time order
of gauges and plotfiles, the shared times, the edge note and its point,
the byte-order mark and the output checks; the HazardSystem left
unwritten is caught by the ERAD test only). One survives: the peak
surface taken over every record instead of the wet ones, which is
equivalent while the bed does not change in time (a shallower record has
a lower surface). The CTest `erad_export` (`Tests/ERADExport`) runs
FLUME and checks the export of its gauge files and plotfiles against the
closed form of a still basin.

The flood-map tests write plotfiles whose every cell has its own value,
and read each GeoTIFF back: the values north up, the coordinate system,
the transform, the no-data of the water level (a film below `--wet-depth`
and a depth of 0 left out at `--wet-depth 0`) and of the arrival time (an
arrival at time 0 kept), the tags, a point read at its place,
`flood_maps.txt`, cells of 4 m by 6 m, `--rasters` from a `rasters.txt`
that `prepare_rasters.py` writes (with its datum) and its grid check (the
cells, the corner, the cell size, single-precision corners each rounded on
its own, and a double plotfile 0.2 m off), every check that must stop (no
coordinate system, a bad one checked before the plotfile is read, no flood
maps, a NaN, a value beyond float32, `--out` a file), a failed write that
leaves the old files as they were and a failed rename that is reported.
34 one-line changes to the code were tried and 32 were caught by at
least one test; the two that survive drop the cell-count and the low-x
corner comparison of the grid check, which the other corners already
make. The CTest `flood_map_geotiff` (`Tests/FloodMapGeoTIFF`) runs FLUME
and checks the GeoTIFF files of its last plotfile against the closed form
of a lake at rest.

The site tests build small river networks whose crossings of the domain
edge are known by construction, and run each with the vertices of its
reaches stored either way: a river through the domain, a tributary that
joins inside, a reach that rises inside and one that ends inside, a bend
that leaves and comes back, a junction on the edge (from outside, to
outside, both inside, a touch), a gap between linked reaches against
`--snap`, a reach alone in the file, the outflow segments (the whole side,
a width on cell lines, two joined, one cut at a corner), an inflow on a
side that is all outflow, the inflow line on each side and at a corner,
`--min-order`, other column names, the checks of the rivers file, the
domain from a point, from degrees and from a footprint, the sites file
read back by `prepare_gauges.py`'s own reader, the screen (wet, dry, a
buffer at its edge, a threshold, feet, no-data, a footprint, a raster in
degrees, a site outside it, a raster stored south up, two bands, no
coordinate system, all no-data, a large footprint tested in blocks), the
files of an earlier run removed for a dry site and after a run that
stops, and the option checks (each option that needs another, and each
range). Junctions on the edge are also tested with several reaches: two
from inside, one from inside and one from outside, a network cut at the
edge, a gap between linked reaches that holds the edge. So are a reach
that crosses itself, links that come back, a reach linked to itself, a
fault far from the domain, cells of 0.1 to 2.5 m at UTM coordinates, an
outflow at a corner and an inflow beside one. 85 one-line changes to the
code were tried; 82 were caught, and the tests were sharpened until the
other three were. The CTests `site_builder_prep` and `site_builder`,
`site_builder_width_prep` and `site_builder_width`, and
`site_builder_gauge_prep` and `site_builder_gauge` (`Tests/SiteBuilder`),
run the site command, the gauges command on the sites file it writes,
and FLUME on the keys of both.

The gauge rule is tested in `tests/test_site_gauges.py` on a synthetic
network whose areas are known: the choice among seven gauges (one on an
upstream reach, one too far up, one inside the domain below the inflow,
one below it outside, one by a junction that snaps to the tributary, one
with no reach near, one whose area does not match), then each condition
alone, ties, the period, two series of one gauge, the stage line, the
area along a reach in both vertex orders, the downloads with stand-ins,
and every option. 31 one-line changes to the new code were tried; 24
were caught at first, and the tests were sharpened until the other seven
were.

The lag of `--gauge-celerity` is tested in the same file on one straight
river: 20000 m at 2 m/s is 10000 s, later for a gauge upstream and
earlier for one downstream; `--gauge-period` moved by the lag, each way;
a gauge on a reach of unknown direction and a lag above 30 days left
out; the lines of `sites.txt` and `site.txt`; and a run without the
option, whose files hold no lag. `tests/test_prepare_gauges.py` tests
`lag=` of the sites file: a triangular hydrograph whose peak moves from
900 s to 10900 s with no value changed, the period of the record read
(the run moved by the lag, with 1 h more at each end), the values kept
around the run, the stops (no record of that period, values short of an
end by more than their median interval, an outage inside the record, one
value), `lag=0`, and the whole text of a table without `lag=`. 36
one-line changes to the new code were tried; all were caught.
