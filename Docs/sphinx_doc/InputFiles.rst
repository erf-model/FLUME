Input files
===========

A relative file name is taken from the directory the run starts in. A name
with spaces goes in double quotes. Each message about a file names the key,
the file and the position of the fault. Numbers in these files are decimal:
a hexadecimal number such as ``0x10`` stops the run. A token that is not a
number is shown in the message, cut after 40 characters. Both also hold for
the lists of inlets (``flume.drains.<name>.file``) and of nodes
(``flume.sewer.nodes_file``).

.. _sec:RasterFiles:

Raster files
------------

``flume.bed.file``, ``flume.buildings.file``,
``flume.friction.manning_file`` and the per-cell maps
(``flume.infiltration.*_file``, ``flume.interception.capacity_file``) name
ESRI ASCII grids (``.asc``), which QGIS and ArcGIS write:

.. code-block:: text

   ncols         4
   nrows         3
   xllcorner     500000.0
   yllcorner     4100000.0
   cellsize      10.0
   NODATA_value  -9999
   12.1 12.4 12.9 13.3
   11.8 12.0 12.5 12.8
   11.6 11.7 12.1 12.4

.. list-table:: Header keywords (any case, any order, each once)
   :header-rows: 1
   :widths: 34 66

   * - Keyword
     - Meaning
   * - ``ncols``, ``nrows``
     - Whole numbers from 1 to 2\ :sup:`30`.
   * - ``xllcorner``, ``yllcorner``
     - Lower left corner; or ``xllcenter``, ``yllcenter``, the centre of
       the lower left cell.
   * - ``cellsize``
     - Cell size, greater than 0; or ``dx`` and ``dy`` for cells that are
       not square.
   * - ``NODATA_value``
     - Optional marker of missing data.

Rules:

* The values follow, ``ncols`` per row, the northern row first: exactly
  ``ncols`` times ``nrows`` finite decimal numbers.
* The raster is on the coordinates of the run, in metres, and holds the
  whole domain. FLUME does not reproject or change units.
* A cell that reads a ``NODATA_value`` cell stops the run.
* The bed is interpolated bilinearly between raster cell centres
  (:ref:`sec:BedRaster`). Buildings and the Manning coefficient take the
  raster cell that holds the cell centre; a centre on a raster cell edge
  takes the cell above it.
* On a periodic domain the raster is not wrapped.
* The file may be much larger than the domain: only the part over the
  domain is kept. One rank reads the file, so it must fit in the memory of
  one rank.

.. _sec:HyetographFiles:

Hyetograph files
----------------

``flume.rain.file`` holds lines of a time in s and a rain rate in mm/h:

.. code-block:: text

   # time (s)  rate (mm/h)
   0      36
   600    72   # the rate doubles
   1200   0

Rules:

* ``#`` starts a comment. Blank lines are skipped.
* Each line holds two finite decimal numbers; the rate is at least 0; the
  times increase strictly. At least one line. Times may be negative: an
  entry before the run starts sets its first rate (with ``linear``, the rate
  interpolated between it and the next entry).
* Before the first time the rate is the first one, and after the last time
  the last one. A storm that starts after the run starts needs a first line
  of rate 0; a storm that ends needs a last line of rate 0. The run prints a
  note when the first time is after 0 with a rate above 0.

.. _sec:BurnTable:

Burn severity tables
--------------------

``flume.burn.table`` holds one line for each burn severity class 1, 2 and 3
(:ref:`sec:BurnSeverity`): the class, then the factors on the Green-Ampt
conductivity, the Manning coefficient and the canopy capacity:

.. code-block:: text

   # class  conductivity  manning  canopy
   1        0.8           0.9      0.7
   2        0.5           0.75     0.4
   3        0.25          0.6      0.1

The numbers above show the layout only; they are not values for use.

Rules:

* ``#`` starts a comment. Blank lines are skipped.
* Each line holds four finite decimal numbers.
* The class is 1, 2 or 3, each on exactly one line, in any order. Class 0
  (unburned) has no line: it keeps every parameter.
* Each factor is above 0 and at most 1, and not below the smallest normal
  number of the build's precision (about 2.2e-308 in double, 1.2e-38 in
  single). A factor of 1 leaves the parameter as it was.
* A message names the line of a fault in the numbers, or the entry (the
  count of lines with numbers) of a fault in a class or a factor.

.. _sec:BurnRecoveryTable:

Burn recovery tables
--------------------

``flume.burn.recovery_table`` holds one line for each burn severity class 1, 2
and 3 (:ref:`burn recovery <sec:BurnRecovery>`): the class, then the recovery
times, in days, of the factors on the Green-Ampt conductivity, the Manning
coefficient and the canopy capacity:

.. code-block:: text

   # class  conductivity  manning  canopy
   1        200           400      600
   2        300           500      700
   3        350           550      800

The numbers above show the layout only; they are not values for use.

Rules:

* ``#`` starts a comment. Blank lines are skipped.
* Each line holds four finite decimal numbers.
* The class is 1, 2 or 3, each on exactly one line, in any order. Class 0
  (unburned) has no line: it has nothing to recover.
* Each time is above 0.
* A message names the line of a fault in the numbers, or the entry of a
  fault in a class or a time.

.. _sec:HydrographFiles:

Hydrograph files
----------------

``flume.bc.<name>.file`` of a ``discharge`` segment holds lines of a time
in s and a discharge in m\ :sup:`3`/s, for the whole segment:

.. code-block:: text

   # time (s)  discharge (m3/s)
   0      0
   60     2    # the peak
   200    0

The rules are those of the hyetograph files above, with the discharge in
place of the rate: the same reader takes both. The run prints the number of
entries, the interpolation, the largest discharge and the width of the
segment, and a note when the first time is after 0 with a discharge above
0. A hydrograph that ends needs a last line of discharge 0.

.. _sec:LevelFiles:

Level files
-----------

``flume.bc.<name>.file`` of a ``stage`` segment holds lines of a time in s
and a water surface elevation in m, on the datum of the bed:

.. code-block:: text

   # time (s)  level (m)
   0       0.20
   3600    0.85   # high water
   7200    0.10

The format and the checks of the lines are those of the hyetograph files
above, with two differences: the level may be below 0, and no note is printed
for a first time after 0. Before the first time the level is the first one,
after the last the last. The run prints the number of entries, the
interpolation, the lowest and the highest level and the side.

.. _sec:SurgeFiles:

Wind and pressure files
-----------------------

``flume.surge.file`` holds lines of five numbers: a time in s, the wind in
x and in y in m/s, and the gradient of the air pressure in x and in y in
Pa/m (:ref:`sec:Surge`):

.. code-block:: text

   # time (s)  wind x, y (m/s)  pressure gradient x, y (Pa/m)
   0        0.0   0.0    0.000  0.000
   3600    18.0  -6.0    0.004  0.000   # the storm arrives
   7200    25.0   4.0    0.010 -0.002
   14400    5.0   0.0    0.000  0.000

Comments, blank lines and the times are as in the hyetograph files above.
Every value must be a finite decimal number, each wind component from -200 to 200 m/s and
each gradient component from -100 to 100 Pa/m; a line with another number of items stops the run with
the key, the file and the line. Before the first time the first line holds,
after the last the last, and no note is printed for a first time after 0.
The run prints the interpolation, the largest wind speed and the largest
size of the pressure gradient. With ``linear`` the wind stress, which goes
with the square of the speed, runs linearly between the lines, not the
wind: give lines close in time while the wind changes fast.

.. _sec:RatingFiles:

Rating-curve files
------------------

``flume.bc.<name>.file`` of a ``rating_curve`` segment holds lines of a
water surface elevation in m, on the datum of the bed, and the discharge in
m\ :sup:`3`/s that the whole segment passes at that level:

.. code-block:: text

   # level (m)  discharge (m3/s)
   12.40    0.0    # no flow at and below this level
   12.90    3.5
   13.60   14.0
   15.00   52.0

``#`` starts a comment and blank lines are skipped. The checks, each of
which stops the run with a message naming the key and the file:

* every line holds two finite numbers;
* at least two lines;
* the elevations rise from line to line and are from -1e5 to 1e5 m;
* the first discharge is 0: its elevation is the level at and below which
  no water leaves;
* no discharge is below 0 or below that of the line before, and the last
  is above 0.

Between lines the discharge is linear in the elevation
(:ref:`sec:RatingCurve`). The file must reach the highest level of the run:
the run stops when the level at which the curve is read at a face (the level
it holds, or the critical level where it asks for more than the critical
flow) is above the last elevation at the start of a step. Within a step the
curve goes on with the slope of its last two lines.
The run prints the number of entries, the range of the elevations, the
largest discharge, the side and the lowest and highest bed of the boundary
cells of the segment.

.. _sec:PumpCurveFiles:

Pump curve files
----------------

``flume.pumps.<name>.file`` holds lines of a level difference in m, the
surface elevation of the outlet cell minus that of the intake cell, and the
discharge in m\ :sup:`3`/s the pump moves against it:

.. code-block:: text

   # level difference (m)  discharge (m3/s)
   0.0    0.050
   2.0    0.040
   4.0    0.020
   5.0    0.0     # shut-off head

``#`` starts a comment and blank lines are skipped. The checks, each of
which stops the run with a message naming the key and the file:

* every line holds two finite numbers;
* at least one line;
* the level differences rise from line to line (they may be below 0);
* no discharge is below 0 or above that of the line before.

Between lines the discharge is linear in the level difference
(:ref:`sec:Pumps`). Below the first level difference the pump moves the
first discharge, and above the last one the last discharge: a curve that
should stop the pump at its shut-off head ends with a discharge of 0. The
run prints the number of entries and the largest discharge.

.. _sec:RainIndexFiles:

Gridded rain index files
------------------------

With ``flume.rain.type = gridded``, ``flume.rain.file`` holds lines of a
time in s and the path of an ESRI ASCII grid of the rain rate in mm/h (a
run inside ERF writes one with ``flume.rain.replay_file``,
:ref:`sec:RainReplay`):

.. code-block:: text

   # time (s)  grid of the rate (mm/h)
   0      radar_0000.asc
   300    radar_0300.asc   # five minutes later
   600    radar_0600.asc

Rules:

* ``#`` starts a comment. Blank lines are skipped. Each line holds exactly
  two items, so a grid path holds no space and no ``#``. The times are
  finite and increase strictly. At least one line.
* A relative grid path is taken from the directory of the index file.
* Each grid has its own cells. It must hold the whole domain, hold no
  ``NODATA_value`` in a cell that shares area with the domain, and hold no
  rate below 0 in the raster columns and rows that hold the domain, with one
  more on each side where there is one (values beyond them are not read).
  Every grid is read and checked at start-up; a
  failed check names the key, the index file, the entry and the time.
* Before the first time the first grid holds, and after the last time the
  last one.
* During the run a grid is read again when a step needs it. The grids a
  later step can use are kept (one with ``step``, two with ``linear``); a
  grid only the current step uses is read and freed at once. A grid of no
  rain is not read again. The files must not change during the run.

.. _sec:SurgeGrids:

Wind and pressure grid index files
----------------------------------

``flume.surge.wind_grids`` holds lines of a time in s and the paths of two
ESRI ASCII grids, of the wind in x and of the wind in y in m/s, at 10 m
above the water. ``flume.surge.pressure_grids`` holds lines of a time in s
and the path of one grid of the air pressure at the surface in Pa:

.. code-block:: text

   # time (s)  wind in x (m/s)   wind in y (m/s)
   0      u10_0000.asc  v10_0000.asc
   3600   u10_3600.asc  v10_3600.asc   # one hour later

.. code-block:: text

   # time (s)  air pressure (Pa)
   0      msl_0000.asc
   3600   msl_3600.asc

Rules:

* Comments, blank lines, the times and relative paths are as in a gridded
  rain index (:ref:`sec:RainIndexFiles`). Each line of a wind index holds
  exactly three items and each line of a pressure index exactly two.
* Each grid has its own cells, and the two grids of a wind entry need not
  share them. The values are mapped to the solver's cells by bilinear
  interpolation between the centres of the grid's cells; within half a
  grid cell of the grid's edge the edge cells hold. Each grid must hold the
  whole domain, and a cell must not read a ``NODATA_value``.
* A grid is kept over the cells the domain reads and one more on each
  side. Every value kept must be finite: a wind from -200 to 200 m/s in x
  and in y, or a pressure from 80000 to 110000 Pa (a grid in hPa stops the
  run), also in the extra ring of cells. Every grid is read and checked at
  start-up; a failed check names the key, the index file, the entry, the
  time and the grid, and for a value out of range the grid cell.
* Before the first time the first entry holds, and after the last time the
  last one. ``flume.surge.interpolation`` (default ``linear``) holds each
  entry to the next or runs linearly between them: the wind stress and the
  pressure head of each cell run in time, not the wind.
* During the run an entry is read again when a step needs it, and the
  entries a later step can use are kept, as for gridded rain. An entry of
  no wind is not read again. The files must not change during the run.
* The run prints the number of entries, the interpolation and the largest
  wind speed, or the lowest and highest pressure, of any cell at any entry.

.. _sec:Precision:

Single precision and large coordinates
--------------------------------------

The domain corners are stored in the precision of the build. In single
precision a corner at UTM-size coordinates is rounded to the nearest
representable number, 0.5 m apart at 4.4e6 m, and the cell size changes with
it. Use double precision, or corners near the origin, when this matters.

Raster files are read in double precision, and the position of each cell in
the raster is formed from differences of corners in double precision, so map
coordinates cost no digits in the sampling.

An elevation :math:`z` is held to about :math:`6 \times 10^{-8}\,|z|` in
single precision (0.24 mm at 4000 m). A depth taken as the difference of two
elevations is no finer than that.
