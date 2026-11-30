.. _sec:Preprocessing:

Preprocessing: rasters and rain from public US data
===================================================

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

Gridded rain from MRMS
----------------------

``tools/prepare_rain.py`` writes the gridded rain of a run
(:ref:`sec:RainIndexFiles`) from NOAA MRMS (Multi-Radar/Multi-Sensor
System) radar rain, on cells of 0.01 degree over the conterminous US. It
writes an index file, one ESRI ASCII grid of the rate (mm/h) per MRMS file,
and ``rain.inputs`` with ``flume.rain.type = gridded``, ``flume.rain.file``
and ``flume.rain.interpolation = step``.

.. list-table::
   :header-rows: 1
   :widths: 34 12 54

   * - ``--product``
     - Every
     - A file at time :math:`T` holds
   * - ``MultiSensor_QPE_01H_Pass2`` (default)
     - 1 h
     - The depth of :math:`(T - 1\,\mathrm{h}, T]`, radar corrected with
       gauges.
   * - ``RadarOnly_QPE_15M``
     - 15 min
     - The depth of :math:`(T - 15\,\mathrm{min}, T]`, radar only.
   * - ``PrecipRate``
     - 2 min
     - The rate at :math:`T`, held over :math:`(T - 2\,\mathrm{min}, T]`.

Time 0 of the run is ``--start`` (UTC). A file at :math:`T` is the index
entry at :math:`T - \Delta t - t_\mathrm{start}`, where :math:`\Delta t` is
the product's step, and a depth :math:`d` (mm) becomes the rate
:math:`3600\,d/\Delta t` (mm/h). A grid of 0 at ``--end`` closes the index.

The rain grid starts at the run's corner, with cells of ``--rain-cell`` m,
a whole multiple of the run cell (by default the run cell). The rate of a
rain cell :math:`i` is

.. math::

   r_i = \sum_j \frac{|C_i \cap M_j|}{|C_i|}\, m_j,

where :math:`C_i` is the rain cell, :math:`M_j` an MRMS cell drawn in the
run's coordinate system (8 points on each edge, shared with its
neighbours), :math:`m_j` its rate and :math:`|\cdot|` an area. **Why:** the
rain volume over the rain grid is then that of MRMS over the same area; on
data of 29 September 2023 it agrees within 6.2e-9 with an independent
reference, where GDAL's average resampling differs by 1.3e-4. The shares
of each rain cell must sum to 1 within 1e-6. Any missing MRMS value (below
0) under the rain grid stops the script; none is taken as 0.

``tools/README.md`` lists the options, the checks, the sizes of the
files, the check of the time of each product against the others, and the
tests. MRMS is from NOAA, through the NOAA Open Data Dissemination program
on AWS (https://registry.opendata.aws/noaa-mrms-pds); it is open to the
public, and NOAA asks for attribution. Nothing is redistributed in the
repository.
