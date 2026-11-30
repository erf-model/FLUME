"""Preprocessing for FLUME: rasters on the grid of a run from public US data.

The modules write the ESRI ASCII grids that FLUME reads
(Docs/sphinx_doc/InputFiles.rst, Raster files):

- grid: the grid of the run and the ESRI ASCII writer;
- fetch: downloads from USGS 3DEP, MRLC (NLCD) and NRCS Soil Data Access;
- terrain: the bed from a GeoTIFF;
- buildings: building heights or a mask from footprint polygons;
- landcover: land-cover classes and a Manning map from a table;
- soil: soil keys from SSURGO map units and a conductivity map from a table.

tools/prepare_rasters.py is the command line. Every check that fails raises
PrepError with a message that names the option or the file.
"""
from .grid import Grid, PrepError, read_asc, write_asc  # noqa: F401
