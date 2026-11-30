.. _sec:Preprocessing:

Preprocessing: rasters from public US data
==========================================

``tools/prepare_rasters.py`` writes the ESRI ASCII grids of a run
(:ref:`sec:RasterFiles`) for a place in the United States. Every grid is on
the grid of the run itself: the corner, the cell and the number of cells of
``flume.prob_lo`` and ``flume.n_cell``. FLUME then reads each value at its
own cell centre.

.. list-table::
   :header-rows: 1
   :widths: 22 22 56

   * - Grid
     - FLUME key
     - Source and rule
   * - ``bed.asc``
     - ``flume.bed.file``
     - USGS 3D Elevation Program (3DEP), or a GeoTIFF. The mean of the DEM
       cells inside each grid cell; GDAL's area-weighted average when the
       DEM is not aligned with the grid; GDAL's bilinear interpolation when
       the DEM is coarser than the grid. A DEM in feet needs
       ``--bed-z-scale``.
   * - ``buildings.asc``
     - ``flume.buildings.file``
     - Footprint polygons (GeoJSON, shapefile, GeoPackage). A cell whose
       centre is inside a footprint or on its edge is a building, with the
       height of the tallest footprint there, or 1 in a mask for
       ``flume.buildings.height``. In mask mode ``rasters.inputs`` holds a
       placeholder for that key, so FLUME stops until it is set.
   * - ``manning.asc``
     - ``flume.friction.manning_file``
     - NLCD land cover, or a class raster, and the user's table of Manning's
       n for each class. On a grid finer than the raster, the class of the
       raster cell that holds the centre (FLUME's rule for a centre on an
       edge); on a coarser grid, the most common class.
   * - ``conductivity.asc``
     - ``flume.infiltration.green_ampt.conductivity_file``
     - SSURGO map units through Soil Data Access, or polygons with a key,
       and the user's table of conductivity (mm/h) for each key. The
       SSURGO key is the surface texture of the dominant component.

No Manning or soil table is built in: each value comes from the user's own
CSV, and a class or key on the grid with no row stops the script. The
script also writes ``rasters.inputs``, the keys above with the domain, and
``rasters.txt``, the sources, the date and the counts. Green-Ampt suction and
deficit stay one value each in the deck.

``tools/README.md`` lists every option with its default and allowed values,
the rules in full, how to run the script on the Gowanus square of
:ref:`sec:GowanusExample`, the data sources and their terms, and the tests.
On that square the bed agrees with ``Tests/Gowanus/prepare_gowanus.py`` to
its 3 decimals, and the buildings agree cell for cell with
``--gap-close-at-edge``. Each download keeps a record of its grid and
request, and a file downloaded for another grid stops the script.

What the grids do not hold:

- The bed is a cell average. A wall or levee narrower than a cell is
  lowered, and a narrow channel is partly filled.
- 3DEP is bare earth and hydro-flattened: a water body is at its water
  surface, with no bathymetry. Culverts under embankments are absent.
- Building heights are heights above the ground. A field that holds the
  roof elevation, or a DEM that is a surface model with the buildings in
  it, counts the buildings twice.
- The bed keeps the vertical datum of its source (NAVD88 for 3DEP).
  Tide, boundary and sewer invert levels must use the same datum.

The data are from the U.S. Geological Survey (3DEP, and the NLCD of
J. Dewitz, 2023, https://doi.org/10.5066/P9JZ7AO3, served by the
Multi-Resolution Land Characteristics Consortium) and the Natural
Resources Conservation Service (SSURGO, Soil Data Access); all are in the
U.S. public domain. Nothing is redistributed in the repository.
