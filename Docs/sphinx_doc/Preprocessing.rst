.. _sec:Preprocessing:

Preprocessing: rasters, rain, gauges, inflows, a sewer network and design storms
================================================================================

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
     - USGS 3D Elevation Program (3DEP), a GeoTIFF or other GDAL raster,
       or a CF NetCDF file (read with netCDF4; ``--bed-var`` names the
       variable). The mean of the DEM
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
     - NLCD land cover, or a class raster (GDAL or CF NetCDF, with
       ``--landcover-var``), and the user's table of Manning's
       n for each class. On a grid finer than the raster, the class of the
       raster cell that holds the centre (FLUME's rule for a centre on an
       edge); on a coarser grid, the class that covers the largest part of
       the cell (a tie to the lowest class).
   * - ``canopy.asc``
     - ``flume.interception.capacity_file``
     - The same classes, and the user's table (``--canopy-table``,
       ``class,capacity``) of the storage capacity of the canopy for each
       class, mm of water over the whole cell. With ``--buildings`` the
       building cells get 0, so the value of a developed class is that of
       its ground between the buildings. On a coarser grid a cell takes the
       capacity of its largest class, not the area mean. FLUME needs rain
       with this key.
   * - ``conductivity.asc``
     - ``flume.infiltration.green_ampt.conductivity_file``
     - SSURGO map units through Soil Data Access, or polygons with a key,
       and the user's table of conductivity (mm/h) for each key. The
       SSURGO key is the surface texture of the dominant component.

No Manning, canopy or soil table is built in: each value comes from the user's own
CSV, and a class or key on the grid with no row stops the script. The
script also writes ``rasters.inputs``, the keys above with the domain, and
``rasters.txt``, the sources, the date and the counts. Green-Ampt suction and
deficit stay one value each in the deck.

**Streams on a coarse bed.** On cells of tens of metres a stream is often
crossed by cells higher than the bed upstream of them (a road fill, a
bridge deck, a canyon narrower than a cell), and a run must fill the hollow
behind before the water goes on; and a Manning value from land cover gives
a creek the roughness of the ground beside it. Four options, off by
default, act on the stream cells. ``--stream-area KM2`` marks the cells
that at least that area of the grid drains through, on the drainage of the
bed through the four faces of a cell after a priority flood from the edge
of the grid (Barnes, Lehman and Mulla 2014), and writes them to
``streams.asc``; across a filled hollow the stream follows the low cells.
``--breach-streams`` lowers each stream cell that stands above the stream
cell upstream of it to that cell's level (where streams join, the lowest),
so every stream runs downhill or level. It is a running minimum: one low
cell sets the level of the stream after it until the bed falls below it. ``--stream-manning N`` gives the stream cells
Manning's n = N. ``--stream-slopes`` writes ``stream_slopes.asc`` for
``flume.soil_water.stream_file`` (:ref:`sec:SoilStream`): the stream cells
are numbered, and every other cell has the number of the first stream cell
its water meets, or 0 where it leaves the grid without meeting one. Building
cells of ``--buildings`` are not stream cells there, so their slopes go on to
the next stream cell below; elsewhere the slopes pass through buildings,
which the run treats as walls. The file is for this grid: a run on another
domain or cell size needs its own. A slope can lie across the edge of a
basin found by other means, so set both soil stores to 0 outside the basin.
The slopes are those of the bed before the cuts of ``--breach-streams``.
Without ``--stream-area`` every file is as before.
``rasters.txt`` records the cells lowered, the deepest cut and the volume of
the hollows before and after. :ref:`sec:BearCreek` uses the first three.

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
- With ``--breach-streams`` a stream is cut one cell wide, to the lowest
  level upstream of it on the stream: a real pond, lake or reservoir on a
  stream is cut too, and a low cell that is an error of the elevation
  model, or the bed of a real pool, sets the level of the reach after it.
  A hollow whose lowest cell is off the stream line keeps its part below
  that line, and hollows off the streams stay. The cut has walls of up to
  the depth of the hollow beside it.
- The stream cells are whole cells. A creek of a few metres is as wide as
  a cell in the run, so for the same discharge and Manning value it is
  shallower and slower than the real one (by about the ratio of the widths
  to the power 0.4), and ``--stream-manning`` is one value for every
  stream: a value for the cell, not a measured channel value. A stream
  that runs across the grid goes from face to face, up to 41 % longer than
  the diagonal. The stream area counts
  only cells of the grid, so a stream that enters through the edge is
  found only once enough of the grid drains to it.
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
of each rain cell must sum to 1 within 1e-6.

MRMS marks missing data with values below 0 (-1 missing, -3 no coverage).
``--missing`` says what such a value under the rain grid does. By default
it stops the script, and none is taken as 0.

.. list-table::
   :header-rows: 1
   :widths: 22 14 64

   * - ``--missing``
     - Default
     - Effect
   * - ``stop``
     - yes
     - A missing MRMS value under the rain grid stops the script, with the
       number of MRMS and rain cells. The files written are those of a run
       without the option.
   * - ``zero``
     - no
     - A missing MRMS cell takes 0.
   * - ``previous``
     - no
     - A missing MRMS cell takes the value the same cell had in the file
       before. A value that was itself filled is carried on, for as many
       files as the cell stays missing. A missing value in the first file
       stops the script: there is no file before it.

The fill is made on the MRMS cells, before the area weights, so a rain cell
cut by an MRMS edge mixes filled and read values. A fill is rain that was
not measured: ``zero`` can only lower the depth, and ``previous`` repeats
the rain of an earlier interval. The script prints one line for each file
with a fill, and ``rain.txt`` records the option (``missing``), the number
of files with a fill (``missing_filled_files``), one line per such file
with its MRMS cells and rain cells (``missing_filled_file``), and the sums
over the files (``missing_filled_mrms_cells``,
``missing_filled_rain_cells``). With ``previous`` it also records the
largest number of files in a row over which one MRMS cell was filled, and
that number times the product's step
(``missing_previous_longest_run N files (S s)``): the oldest value used
was read that long before the interval it stands in for. A cell that is
read again starts from 0. A missing value outside the rain grid is
neither filled nor counted. Any other value of ``--missing`` stops the
script, as does ``--missing`` with ``--hrrr``, ``--aorc`` or ``--netcdf``.
A file that is not there still stops the script with every value of the
option.

``tools/README.md`` lists the options, the checks, the sizes of the
files, the check of the time of each product against the others, and the
tests. MRMS is from NOAA, through the NOAA Open Data Dissemination program
on AWS (https://registry.opendata.aws/noaa-mrms-pds); it is open to the
public, and NOAA asks for attribution. Nothing is redistributed in the
repository.

.. _sec:ReadFlash:

What FLASH showed over an area
------------------------------

FLASH (Flooded Locations and Simulated Hydrographs) is NOAA's flash-flood
system. It runs over the conterminous US on cells of 0.01 degree, starts
every ten minutes and takes MRMS radar rain (Flamig et al., 2020;
:doc:`References`). ``tools/read_flash.py`` reads its archived files
over a small area (``--box``) between two times and writes one line for each
time: the highest and the lowest value over the cells the area touches, and
the number of cells with a missing value.

.. list-table::
   :header-rows: 1
   :widths: 34 12 54

   * - ``--products``
     - Every
     - What it is
   * - ``CREST_UNITQ``, ``SAC_UNITQ``, ``HP_UNITQ``
     - 10 min
     - The highest flow from 30 min before the run of the model to 12 h
       after it, over the drained area, m\ :sup:`3`/s/km\ :sup:`2`, with each of three water balances.
   * - ``CREST_Q``, ``SAC_Q``, ``HP_Q``
     - 10 min
     - The same as a flow, m\ :sup:`3`/s.
   * - ``ARI30M``, ``ARI01H`` to ``ARI24H``
     - 2 min
     - The return period of the rain of the last 30 min to 24 h, years.
   * - ``FFG01H``, ``FFG03H``, ``FFG06H``
     - 2 min
     - The rain of the last hours over the flash flood guidance, percent.

The table is for setting beside a FLUME run: FLASH covers the country and
says where flow is high on cells of 1 km, and FLUME gives depth on the
cells of one place. It is not an input of FLUME. The flow is mostly what the
model expects in the next hours, not the flow at the time of the file (NOAA's
`product guide <https://vlab.noaa.gov/web/wdtd/-/maximum-unit-streamflow>`_).
The time of a file is its valid time, not the time at which a forecaster
could see it. :doc:`BrooklynExample` uses
it for Hurricane Ida, and :ref:`sec:BearCreekFlash` for three storms on a mountain
basin. ``tools/README.md`` lists the options and their checks.
FLASH is from NOAA and the University of Oklahoma, in the MRMS bucket.

.. _sec:HrrrRain:

Forecast rain from HRRR
-----------------------

``tools/prepare_rain.py --hrrr CYCLE`` takes the rain from a forecast of
the High-Resolution Rapid Refresh (HRRR), NOAA's 3 km model over the
conterminous US, started every hour. It reads the total precipitation
(APCP) of each hour of the cycle, or of each 15 minutes
(``--hrrr-step 15``, in the files from 2 December 2020 on), over the run's
period. A depth :math:`D` (mm) over :math:`S` minutes is the rate

.. math::

   r = D \, \frac{60}{S} \quad (\mathrm{mm/h}),

held over its interval. **Why the one-interval messages:** each HRRR file
also holds the total since the cycle started. A difference of two totals
carries the packing error of both; in a real file the total to 2 h and the
two hourly messages differ by up to 0.005 mm in a cell. The one-interval
message carries only its own. With ``--download`` only
the rain message of each file is fetched, by the byte range of the file's
``.idx`` index: about 0.5 MB of a file of about 130 MB. The index of each
member's last file is read before anything is fetched, so a forecast that
does not reach the run's end stops the script at once. Each message must
be APCP in kg m\ :sup:`-2`, of the cycle and the interval asked for, on 3 km
cells; the area weights are those of MRMS above.

``--members N`` takes N cycles, each one hour before the last: a
time-lagged ensemble, N forecasts of the same period. Each member is
written to its own folder, and ``members.csv`` is a scenario table for
``tools/run_scenarios.py`` (:ref:`sec:ScenarioRuns`), one case per member.
By default the members are weighted equally. ``--member-weights age``
adds a column ``weight`` to ``members.csv``: for member :math:`i`, whose
cycle is :math:`a_i` hours before ``--hrrr``,

.. math::

   w_i = 2^{-a_i / H},

with :math:`H` the half-life in hours, given by ``--weight-half-life``
(above 0, required with ``age``; no default). The newest member has
:math:`w = 1` and a member :math:`H` hours older has half of it.
**Why a weight by age:** an older cycle covers the same window with a
longer lead. **What it is:** a choice of the user. HRRR gives no weight to
a cycle, and the law and :math:`H` are not fitted to any record of
forecasts. Unequal weights lower the effective number of members,
:math:`(\sum_i w_i)^2 / \sum_i w_i^2`, which ``members.txt`` states: 24
members with :math:`H = 2` h count as about 5.8, and the newest holds 0.29
of the weight; with :math:`H = 0.5` h they count as about 1.7.
``run_scenarios.py`` uses the weights in its exceedance fractions
(:ref:`sec:ExceedanceFractions`).

For the storm of 13 February 2025 over the Las Flores Canyon basin
(``Tests/EatonLasFlores``), from 18 UTC to 03 UTC, the cycles of 09 to
12 UTC give 52.6 to 62.1 mm over its domain, against 46.4 mm of MRMS
(``Tests/HrrrRain/README.md``). ``tools/README.md`` lists the options, the
checks and the tests. HRRR is from the NOAA Global Systems Laboratory and
the NCEP Environmental Modeling Center, through the NOAA Open Data
Dissemination program on AWS (https://registry.opendata.aws/noaa-hrrr-pds);
it is open to the public, and NOAA asks for attribution. Nothing is
redistributed in the repository.

.. _sec:AorcRain:

Rain from AORC
--------------

``tools/prepare_rain.py --aorc`` takes the hourly rain of the Analysis of
Record for Calibration (AORC) of the NOAA Office of Water Prediction,
version 1.1: an analysis over the conterminous US on a longitude-latitude
grid of 0.008333 degree (about 1 km), every hour from February 1979 on. It
forces the retrospective runs of the National Water Model and covers the
storms before MRMS and HRRR. The depth of each hour (mm) is the rate in
mm/h, held over the hour; the time of a value is the end of its hour.
**Why the end:** against the hourly gauge of the U.S. Climate Reference
Network at Boulder 14 W, 9 to 17 September 2013, the correlation is 0.88
with that reading and 0.64 or 0.58 with the hours shifted by one.

The bucket holds one Zarr store per year. With ``--download`` only the
metadata, the coordinate arrays and the chunks of ``APCP_surface`` under
the rain grid in the hours asked for are fetched (139 files for the
Bear Creek case, :ref:`sec:BearCreek`), and GDAL's Zarr driver reads the
local copy. A chunk that is not there stops the script, as does a missing
value under the grid. The area weights are those of MRMS above.
``tools/README.md`` lists the options, the checks and the tests. AORC is
from the NOAA Office of Water Prediction, through the NOAA Open Data
Dissemination program on AWS (https://registry.opendata.aws/noaa-nws-aorc);
it is open to the public, and NOAA asks for attribution. Nothing is
redistributed in the repository.

Gridded rain from a NetCDF file
-------------------------------

``tools/prepare_rain.py --netcdf FILE`` takes the rain from a CF NetCDF
file instead of MRMS, read with netCDF4 (not GDAL). The rain variable
(``--rain-var``) has a CF time dimension and two dimensions in x and y; its
grid, coordinate system, packing and fill values are read as for a NetCDF
bed. Its ``units`` say whether it is a rate (such as ``mm/h``, ``mm/s`` or
``kg m-2 s-1``) or a depth over an interval (such as ``mm`` or ``kg m-2``).

Each value holds over an interval :math:`[t_0, t_1]`, from the CF time
bounds of the file or, without them, from ``--time-label end`` (the step
that ends at the value's time) or ``start`` (the step that begins there). A
depth :math:`d` (mm) becomes the rate

.. math::

   r = \frac{3600\, d}{t_1 - t_0} \quad (\mathrm{mm/h}),

with :math:`t_0` and :math:`t_1` in seconds. **Why:** the depth of each
interval is then kept whatever its length. The intervals must follow one
another with no gap and no overlap and cover ``--start`` to ``--end``. The
area weights are those of MRMS above, with the NetCDF cells drawn in the
run's coordinate system, so the rain volume is that of the file over the
same area. A fill value or a value below 0 under the rain grid stops the
script. ``tools/README.md`` lists the units, the time rules, the options
and the tests.

Wind and air pressure from a NetCDF file
----------------------------------------

``tools/prepare_surge.py --netcdf FILE`` writes the index files of
``flume.surge.wind_grids`` and ``flume.surge.pressure_grids``
(:ref:`sec:SurgeGrids`) from a CF NetCDF file read with netCDF4. The wind
at 10 m in x and in y and the air pressure at mean sea level are found by
their ``standard_name`` or named with ``--wind-vars`` and
``--pressure-var``; each has a CF time dimension and two dimensions in x
and y, read as for a NetCDF bed. The wind may be in m/s, km/h, knots or
mph, the pressure in Pa, hPa (mbar) or kPa.

The output grids cover the run and one cell more on each side, on cells of
``--surge-cell`` m (by default a quarter of the file's spacing near the
run, at least the run cell; never coarser than the file). Each value is the
bilinear mean of the four file values around the output centre, found in
the file's coordinate system, as FLUME itself interpolates a grid.
**Why:** a field that is linear in space comes through unchanged, and no
step appears at the edges of the file's cells. **Why a quarter:** FLUME
interpolates these grids once more; on cells as coarse as the file that
second step lowers the peak pressure gradient of a hurricane on a 0.25
degree file by about 15% more, and on cells of a quarter it adds little.

The two components :math:`(u, v)` of the wind are turned onto the run's
axes:

.. math::

   \mathbf{W} = u\,\hat{\mathbf{e}}_1 + v\,\hat{\mathbf{e}}_2,

where :math:`\hat{\mathbf{e}}_1` and :math:`\hat{\mathbf{e}}_2` are the unit
vectors, in the run's x and y, of the directions of the file's
components: east and north for ``eastward_wind`` and ``northward_wind``,
the file's own x and y for ``x_wind`` and ``y_wind``. They are found at each
output cell by central differences through the projection. **What:** in
UTM, east and north are turned by the meridian convergence
:math:`\gamma \approx \arctan(\tan(\lambda - \lambda_0) \sin\varphi)`, with
:math:`\lambda` the longitude, :math:`\lambda_0` that of the zone's central
meridian and :math:`\varphi` the latitude; about 0.65 degrees over
Brooklyn. The speed is kept where :math:`\hat{\mathbf{e}}_1` and
:math:`\hat{\mathbf{e}}_2` are at right angles: in any conformal projection,
and within about 0.1 degree for a model grid on a sphere taken into a run on
WGS84. ``--wind-frame`` names the frame of the file's components and wins
over their ``standard_name``: models on Lambert conformal grids often store
the wind along the grid, and some converters label it ``eastward_wind``.

A pressure at the ground (``surface_air_pressure`` or ``air_pressure``) is
refused: it falls with the height of the ground, about 12 Pa per m, and its
gradient would push the water uphill, towards the lower pressure on high
ground. Also refused are a wind at a height other than
10 m, a mean over an interval of time (``cell_methods`` ``time: mean``), a
fill value read by an output cell and a wind or a pressure outside the
ranges FLUME takes. The times written are those of the file, from the last
at or before ``--start`` to the first at or after ``--end``, and
``flume.surge.interpolation = linear`` runs between them.
``tools/README.md`` lists the units, the rules, the options and the tests.

Gauges and high-water marks
---------------------------

``tools/prepare_gauges.py`` writes the river inflows and the stage gauges
of a run from USGS stream gauges, read from the USGS Water Data API
(https://api.waterdata.usgs.gov/ogcapi/v1): the instantaneous discharge
(parameter ``00060``) and gage height (``00065``) of a period. A sites file
names each gauge, its use and its place on the grid:

.. code-block:: text

   # name     site            use     where (m)
   bronx_q    USGS-01302020   inflow  point 594800 4524500
   bronx      USGS-01302020   stage

An ``inflow`` becomes a table of time (s) and discharge
(m\ :sup:`3`/s) for ``flume.inflows`` (:ref:`sec:InflowSource`), read with
``interpolation = linear``. A ``stage`` becomes a FLUME gauge
(``flume.gauges``, :ref:`sec:Gauges`) and a table of the observed water-surface elevation:
the gauge datum, the site's altitude in NAVD88 or ``datum=M`` of the sites
file, plus the gage height. ``scale=F`` after the place of an inflow
multiplies its discharge by F (above 0, at most 10); the site command writes
it for a gauge whose drainage area differs from that of the inflow.
``lag=S`` there (s, finite, within 30 days of 0) writes the value that a
USGS gauge gives at time T at T + S. The record read is that of
[``--start`` - S, ``--end`` - S] with 1 h more at each end, and the table
keeps the values from the last at or before time 0 to the first at or
after the end of the run. The site command writes ``lag=`` with
``--gauge-celerity`` (:ref:`sec:SiteBuilder`). If the moved values stop
short of either end of the run by more than the median interval between
them, or the record holds one value, the script stops. This holds for any
``lag=``, 0 included; an inflow without ``lag=`` is written with a note
instead. The
script also writes ``gauges.inputs`` with
the keys, and ``gauges.txt`` with the source, the counts, the gaps, the
values not yet approved and the cell of each gauge. Every record is checked
for its unit, its times and finite values before any file is written; a
negative discharge, as at a tidal site, stops the script.

**A gauge on a tidal datum.** Many coastal gauges give their gage height
above a tidal datum, such as mean lower low water (MLLW) or mean sea level
(MSL), not above a point with a NAVD88 altitude. ``datum=NAME@STATION`` on a
stage line gives the gauge datum as the tidal datum ``NAME`` of the NOAA
CO-OPS tide station ``STATION``:

.. code-block:: text

   # name     site            use     where (m)
   harbor     USGS-0XXXXXXX   stage   at 583900 4506200 datum=MLLW@8518750

(the site id is a placeholder). The script reads the station's published datums and writes

.. math::

   z = h + \Delta, \qquad \Delta = D - N,

where :math:`z` is the water-surface elevation on NAVD88 (m), :math:`h`
the gage height above the tidal datum (m), :math:`D` the height of the
tidal datum and :math:`N` the height of NAVD88, both in m above the
station datum of the tide station. **Why the difference:** the station
gives every datum above its own zero, so that zero cancels. At The Battery,
New York (station 8518750, epoch 1983-2001), :math:`D = 1.002` m for MLLW
and :math:`N = 1.848` m, so :math:`\Delta = -0.846` m: MLLW lies 0.846 m
below NAVD88, and 1 m above MLLW is 0.154 m on NAVD88.

.. list-table::
   :header-rows: 1
   :widths: 24 12 64

   * - Sites-file field
     - Default
     - Allowed values and effect
   * - ``datum=NAME@STATION``
     - none
     - Stage only, at most one ``datum=`` a line. ``NAME`` is ``MHHW``,
       ``MHW``, ``DTL``, ``MTL``, ``MSL``, ``MLW`` or ``MLLW``; ``STATION``
       is the 7 digits of a CO-OPS station. The gauge datum is
       :math:`\Delta` in m, in place of the USGS altitude. Anything else
       stops the script and names the field.

The datums are read from ``DIR/coops/datums_<station>.json`` of ``--data``;
``--download`` fetches a file not yet there. The script stops, and does not
guess, when the station has no NAVD88 value (Hawaii, the Pacific islands,
Puerto Rico and the Virgin Islands, which are on PRVD02 and VIVD09, part of
Alaska and some Gulf Coast stations), when it has no datum of that
name (a Great Lakes station holds a low water datum, ``GL_LWD``, and no
tidal datum), when the answer is not in metres, when a value is not a
finite number, or when :math:`|\Delta|` is above 20 m. ``NAME`` is in upper
case. The header of the stage
table and ``gauges.txt`` record the station, the two heights, the tidal
epoch that NOAA reports and the day of the download. Without this field
every file is written as before.

**The tidal epoch.** :math:`\Delta` holds only if the gauge's datum is the
same tidal datum, of the same epoch, as the one the station publishes. Most
stations are on the epoch 1983-2001, not all: Grand Isle, Louisiana
(8761724) answered a modified epoch, 2012-2016, on 22 December 2026. NOAA's
values change when it updates the epoch or the vertical datum. The record
in ``DIR/coops/``, with its day, keeps a run reproducible; it is not
fetched again until it is deleted.

**A station near the gauge.** The datums hold at the tide station: a
gauge away from it has another tide, so choose a station near the gauge
and treat :math:`\Delta` as an estimate. The Battery (8518750) and Kings
Point, New York (8516945), about 24 km apart, have MLLW at -0.846 m and
-1.282 m on NAVD88, 0.44 m apart, and MSL at -0.063 m and -0.096 m, 0.033 m
apart. The low- and high-water datums move with the tide range; MSL moves
much less. A gauge on NGVD29 or a local
datum still needs ``datum=M``; the tools do not use VDatum.

**A tidal site.** At a tidal site the discharge is negative on the flood
tide. FLUME's inflows and ``discharge`` segments take discharges of at
least 0, so such a site stops the script as an ``inflow``; the message
gives the number of negative values and the lowest. As a ``stage`` it
works: the table ``stage_<name>.txt`` holds times and water-surface
elevations, which may be below 0, in the format of a level file
(:ref:`sec:LevelFiles`), and can be the ``flume.bc.<name>.file`` of a
``stage`` segment (:ref:`sec:Stage`). The script does not write that key:
the side and the range of the segment are the user's choice.

A river with no gauge can take its discharge from the GEOGLOWS
Hydrological Model Version 2 (GEOGLOWS and ECMWF; Hales et al., *J. Flood
Risk Manag.* 18(1) e12859, https://doi.org/10.1111/jfr3.12859): a sites line
``trib GEOGLOWS-760021611 inflow point X Y`` names the 9-digit river id of a
reach. ``--geoglows retrospective`` (the default) reads its hourly mean
discharge from 1940 to about a week ago; ``--geoglows forecast`` with
``--forecast-date YYYYMMDD`` reads the 15-day ensemble issued at 00 UTC that
day, one member (``--member 1`` to ``52``) or the ``mean``, ``median``,
``min`` or ``max`` of members 1 to 51 (default ``mean``).

**Why step:** each GEOGLOWS value is the mean discharge of an interval
that starts at its time, in both products (for the forecast, as its
answers show; ``tools/README.md`` gives the check). The table holds each
mean at the start of its interval and ``gauges.inputs`` sets
``interpolation = step``: FLUME then adds exactly the volume GEOGLOWS
gives. A record that does not cover the whole period stops the script,
since FLUME would hold its end values over the rest. **What it is not:** a model, not a measurement.
The paper notes that the model is not fully calibrated, that its bias
varies with the season and the place, and that the peaks of short storms
are missed or smoothed; no bias correction is made. The data are under
CC BY 4.0, and ``gauges.txt`` carries the citation GEOGLOWS asks for;
nothing is redistributed in the repository.

High-water marks come from the user's own CSV. The USGS Short-Term Network,
which holds the marks of past floods, refused every request on
30 November 2026, so the script does not download them.

``tools/compare_gauges.py`` scores a run. For each stage gauge it reads
``gauge_<name>.txt`` of the run and gives

.. math::

   \mathrm{NSE} = 1 - \frac{\sum_{k=1}^{n} (m_k - o_k)^2}{\sum_{k=1}^{n} (o_k - \bar o)^2},
   \qquad
   \mathrm{RMSE} = \sqrt{\frac{1}{n}\sum_{k=1}^{n} (m_k - o_k)^2},
   \qquad
   \mathrm{bias} = \frac{1}{n}\sum_{k=1}^{n} (m_k - o_k),

where :math:`o_k` is the observed stage at time :math:`t_k`, :math:`m_k` the
modelled stage read linearly in time at :math:`t_k`, :math:`n` the number of
observed times inside the run and :math:`\bar o` the mean of the
:math:`o_k`. **What:** NSE is 1 for a perfect model and 0 for a model no
better than the observed mean; it is not given when the observed stage is
constant. The script also gives the observed and modelled peaks and the lag
between them. For each high-water mark it takes the largest water surface
of the mark's cell, ``bed_elevation`` plus ``max_depth`` of a plotfile of a
run with ``flume.flood_maps = 1``, and gives the mean absolute error, the
mean error and the largest error; a mark in a cell whose largest depth is
not above ``--wet-depth`` (default :math:`10^{-6}` m, the default of
``flume.dry_depth``) is counted as dry. Each observed time weighs the same.
The script also prints the bed of each gauge's and each mark's cell, and
the number of observations and marks below it, which point to a datum or a
cell that does not match. FLUME must be built in double precision for the
gauge cells of the script to match those of the run. The CTest
``gauge_scores`` (``Tests/GaugeScores``) runs the scripts and FLUME on a
lake at rest on a sloped bed and checks the scores against their closed
forms.

``tools/README.md`` lists the sites-file fields, the options, the checks, a
run for the Bronx River during the remnants of Hurricane Ida (2021) and the
tests. The gauge data are from the U.S. Geological Survey and are in the
U.S. public domain. The station datums are from the Center for Operational
Oceanographic Products and Services (CO-OPS) of the NOAA National Ocean
Service, https://tidesandcurrents.noaa.gov, through its Metadata API,
https://api.tidesandcurrents.noaa.gov/mdapi/prod/; they are a work of the
U.S. Government in the public domain, and NOAA asks for attribution. We
thank CO-OPS for the tide stations and their datums. Nothing is
redistributed in the repository; the tests use synthetic answers.

A synthetic sewer network
-------------------------

``tools/prepare_sewer.py`` writes a storm-sewer network for FLUME's
drainage coupling (:ref:`sec:Sewer`, :ref:`sec:SewerFiles`) where the real
network is not at hand. The streets come from a vector file of lines or,
with ``--download``, from OpenStreetMap through the Overpass API. Bridges
and tunnels are left out. A manhole goes at each crossing and street end,
and along each street at most ``--max-pipe-length`` apart, at the centre of
its cell. In each connected street network the outfall is the lowest
manhole on the domain edge (or the lowest of all when none is on the
edge), and every other manhole drains along the shortest street path to
it. An outfall that two or more manholes drain into becomes a junction
with one pipe to a new outfall in its cell, since SWMM's dynamic wave
allows one link at an outfall. Each cell drains to the nearest manhole that
takes water (not an outfall, not in a building cell). Each pipe is sized
for the rational flow of the area upstream,

.. math::

   Q = \frac{C\, i\, A}{3.6\times10^{6}}, \qquad
   Q_f = \frac{1}{n}\,\frac{\pi d^2}{4}\left(\frac{d}{4}\right)^{2/3} S^{1/2} \ge Q,

where :math:`Q` is the design flow (m\ :sup:`3`/s), :math:`C` the runoff
coefficient, :math:`i` the design intensity (mm/h), :math:`A` the area
upstream (m\ :sup:`2`), :math:`Q_f` Manning's capacity of a round pipe
flowing full, :math:`n` Manning's coefficient, :math:`d` the diameter (m)
and :math:`S` the pipe slope. **What:** each pipe takes the smallest
diameter of a list that carries :math:`Q`, and not smaller than the pipes
into it. Its crown is at least ``--cover`` below the bed at both ends and
matched to the lowest crown into it, and its slope is at least
``--min-slope``. The script writes ``network.inp`` (EPA SWMM 5), the nodes
file, ``sewer.inputs`` with one inlet a manhole, and, with
``--exchange head``, a manhole orifice for each junction (which needs a
``--surcharge-depth`` above 0, so that the head can rise above the crest).

**Why:** the network is a design for one rain, not a survey; its
catchments are the cells nearest each manhole, not the paths water takes
over the surface. The CTest ``sewer_prep`` (``Tests/SewerPrep``) checks
each pipe against values worked out by hand, and ``sewer_prep_overflow``
and ``sewer_prep_head`` run FLUME on the files it writes. ``tools/README.md``
lists the options and their checks, the limits and the tests. The streets
are © OpenStreetMap contributors, under the Open Database License
(https://www.openstreetmap.org/copyright); nothing is redistributed in the
repository.

A design storm
--------------

``tools/prepare_design_storm.py`` writes the hyetograph of a design storm
(:ref:`sec:HyetographFiles`, ``flume.rain.type = hyetograph``) from the
NOAA Atlas 14 precipitation-frequency depths of a place, as the Precipitation
Frequency Data Server (PFDS) gives them: partial-duration series, in
inches. One return period and one duration make one storm, and the storm
holds the Atlas 14 depth of that duration.

With ``--pattern nrcs`` the storm is the 24-hour distribution of the NRCS
National Engineering Handbook, part 630, chapter 4, section 630.0407. The
depth of every duration :math:`d` from 5 minutes to 12 hours is centred on
12 h, which gives the cumulative rain ratio

.. math::

   \mathrm{CRR}\!\left(12 \mp \tfrac{d}{2}\right) = \tfrac12 \mp \tfrac12\,\frac{P_d}{P_{24}},

where :math:`P_d` is the Atlas 14 depth of duration :math:`d` and
:math:`P_{24}` that of 24 hours. Parabolas join these points from 0 to
11.5 h, four rules fill 11.6 to 11.9 h, the curve after 12 h mirrors the
curve before it, and the 6 minutes after 12.0 h hold the 6-minute depth,
all at 0.1 h. A storm of 1 to 12 hours is the middle of that curve, so it
holds the Atlas 14 depth of its duration. **Why:** one storm then holds the
largest rain of every duration, so the peak is right whatever the time of
concentration of the area. **What:** the tests pin the curve to the NEH
worked example, all 241 values to the 4 decimals printed.

With ``--pattern atlas14`` the storm follows an Atlas 14 temporal
distribution of 6, 12, 24 or 96 hours: the quartile of the storms (first to
fourth, or all) and the decile picked. ``--download`` fetches the PFDS
files for a latitude and longitude and records the request beside each; a
point outside every Atlas 14 project area stops it with the message of the
PFDS. ``--sites`` takes a CSV file of sites (``name``, ``lon``, ``lat``)
and writes the storm of each in its own folder, with one table
(``sites.csv``) of every site's depth and peak rate.

An Atlas 14 depth is that of a point. The mean depth over an area of the
same return period is smaller, and more so for a large area and a short
storm. ``--areal-reduction A`` multiplies every rate by a factor
:math:`F(A, d)` for the area :math:`A` (km\ :sup:`2`) and the duration
:math:`d` of the storm, read from the curves of 1, 3, 6 and 24 hours in
figure 15 of Weather Bureau Technical Paper No. 40 (Hershfield 1961). For 2
and 12 hours, with a curve at :math:`d_1` below and :math:`d_2` above,

.. math::

   1 - F(A, d) = \bigl(1 - F(A, d_1)\bigr)^{1-w} \bigl(1 - F(A, d_2)\bigr)^{w},
   \qquad w = \frac{\ln (d / d_1)}{\ln (d_2 / d_1)}.

**Why:** without it a large basin gets the point depth in every cell, more
rain than the return period stands for. **What:** the storm holds
:math:`F` times the Atlas 14 depth; the paper's example, 3 hours over 200
square miles, has a ratio of 0.8, and the tool gives 0.798. One factor
serves the whole storm, so the shorter bursts inside it are reduced less
than the curves would reduce them: over 129.5 km\ :sup:`2` a 24-hour storm is
multiplied by 0.951, and the curve of 1 hour gives 0.800. With ``nrcs``,
which nests the depth of every duration, the wettest hour is then 1.19
times the depth for the area; an ``atlas14`` pattern does not nest those
depths, and its wettest hour is in most cases below it. The tool stops
beyond the end of the curves (776.99 km\ :sup:`2` for 1 and 2 hours, 906.49 for
3 hours, 1035.99 for 6 to 24 hours) and for 96 hours.

The CTests ``design_storm_*`` (``Tests/DesignStorm``) run FLUME with three
storms of Rock Valley, Iowa, one with ``--areal-reduction``, and check ``--sites`` on two sites.
``tools/README.md`` lists the options, the
checks, the limits (no smoothing of the depths, and a
curve that falls at some arid western sites, where the tool stops and
``--pattern atlas14`` is the choice) and the tests. NOAA Atlas 14 data are
in the public domain (https://www.weather.gov/disclaimer); cite the volume
of the place, for the Midwest S. Perica et al. (2013), *NOAA Atlas 14
Volume 8 Version 2*. The hyetographs written from them are derived data,
not NOAA products, and must not be presented as official.

.. _sec:UnitHydrographInflow:

Inflow of a basin outside the domain: a unit hydrograph
-------------------------------------------------------

A stream often enters the domain from a basin that is not in it, with no
gauge upstream, and GEOGLOWS misses or smooths the peaks of short storms
(above). ``tools/prepare_unit_hydrograph.py`` turns the rain on such a
basin into the discharge at the place where its stream enters the domain,
by the dimensionless unit hydrograph of the USDA NRCS *National Engineering
Handbook*, Part 630, Chapter 16 (2007). It writes one hydrograph file per
basin (:ref:`sec:HydrographFiles`) and the keys of an inflow inside the
domain (``flume.inflows.*``, :ref:`sec:InflowSource`).

The basin is one area :math:`A` with a time of concentration :math:`T_c`,
both from the user. Time is cut into blocks of :math:`\Delta D` (by
default :math:`2 T_c / 15`, the handbook's :math:`0.133\,T_c`). The rain
of block :math:`i` is the mean over the basin, each rain cell weighted by
its area inside the basin's polygon, or one hyetograph for every basin.
Its rain excess :math:`P_i` (m) is what the losses leave: the runoff curve
number on the accumulated rain :math:`P`,

.. math::

   Q = \frac{(P - I_a)^2}{P - I_a + S}\quad (P > I_a),\qquad
   S = \frac{25400}{CN} - 254\ \mathrm{mm},\qquad I_a = \lambda S,

with :math:`Q` the accumulated excess, :math:`CN` the curve number and
:math:`\lambda` the initial abstraction ratio (0.2 by default), as in
:ref:`sec:Infiltration`; or Green-Ampt at the mean rain rate of each
block, with the capacity :math:`K(1 + \psi\,\Delta\theta / F)` at the
infiltrated depth :math:`F`, where water above the capacity runs off at
once. A block of excess gives the unit hydrograph

.. math::

   u_k = \frac{\mathrm{PRF}}{645.33}\,\frac{A}{T_p}\;
         r\!\left(\frac{k\,\Delta D}{T_p}\right),\qquad
   T_p = \frac{\Delta D}{2} + 0.6\,T_c,

where :math:`u_k` is the discharge per unit of excess at :math:`k\,\Delta D`
after the block starts, :math:`T_p` the time to peak, PRF the peak rate
factor (645.33 is one inch on one square mile in ft\ :sup:`3`/s over one
hour, so :math:`\mathrm{PRF}/645.33` has no units) and :math:`r` the
dimensionless curve: the handbook's Table 16-2 with PRF = 484, or, with
``prf=`` given, its gamma curve :math:`r(x) = e^m x^m e^{-m x}` with
:math:`m` from :math:`\mathrm{PRF} = 645.33\,m^{m+1} / (e^m\,\Gamma(m+1))`.
The inflow at :math:`n\,\Delta D` is

.. math::

   Q_n = c \sum_i P_i\,u_{n-i},\qquad
   c = \frac{A}{\Delta D \sum_k u_k},

read by FLUME linear in time (``interpolation = linear``).

**Why the factor** :math:`c`: the sampled curve does not hold the unit
volume exactly (the handbook's own hand-read ordinates held it to 0.2 %).
With :math:`c` the inflow holds :math:`A \sum_i P_i` to round-off.
:math:`c` is written in ``unit_hydrograph.txt``: 0.99953 for the standard
curve at the default block, 0.997 to 1.001 over the blocks allowed, and up
to 1.011 for the gamma curve at peak rate factors of 100 to 150. **What
the peak rate factor does:** it sets the peak for a given volume. The
handbook gives 484 as the standard, and about 600 in steep terrain to 100
or less in flat, swampy country; the tool takes 100 to 600.

Two things follow from reading the curve at the multiples of
:math:`\Delta D`. With the default block :math:`T_p = 5\,\Delta D`, so
the peak of the curve is one of the ordinates. With a block for which
:math:`T_p/\Delta D` is not whole, the largest ordinate is up to 2 %
(standard curve) or about 3 % (peak rate factor 600) below
:math:`c\,(\mathrm{PRF}/645.33)\,A/T_p` and up to :math:`0.11\,T_p`
from :math:`T_p`. And :math:`m` is found from the area under the gamma
curve, while the handbook's tables for peak rate factors of 300 and below
fit it to a sum at :math:`0.2\,T_p`: the ordinates differ from those
tables by up to 0.005 (within 0.00014 for 350 to 600).

The unit tests pin the method to the handbook's Example 16-1: the curve
number runoff of Table 16-3, the unit hydrograph within 6 ft\ :sup:`3`/s
of the ordinates the handbook read off its plot, and the flood peak at
6.3 h: 2352 ft\ :sup:`3`/s before the factor :math:`c` and 2349 as the
tool writes it, against 2356. The CTests ``unit_hydrograph_*``
(``Tests/UnitHydrograph``) check one block of rain against the closed form
(peak at :math:`T_p`, volume to round-off), run FLUME on the keys the tool
writes, and set the method beside rain on the grid for an impermeable
plane under a burst of half its time of concentration: the standard curve
gives a peak 1.59 times that of the run, and a peak rate factor of 300 one
1.04 times it. A plane is not the natural watershed the standard curve
was drawn from; the difference shows how much the choice of the peak rate
factor matters.

What it is not: the method is linear (twice the excess gives twice the
discharge at every time), with no base flow, no channel routing and no
snow; the handbook suggests subareas of at most 20 square miles. The time
of concentration and the curve number are the user's; neither is derived
here. Rain on the whole catchment inside the domain needs none of this and
is the reference where the catchment can be afforded. A run takes one
``flume.inflows.names``: with the inflows of ``gauges.inputs`` too, write
one line with all the names in the run's own deck and take the line out of
the two written files. ``tools/README.md`` lists the options, the checks
and the tests.

.. _sec:ScenarioRuns:

Scenario runs
-------------

``tools/run_scenarios.py`` runs FLUME over a table of scenarios and gathers
the results into one table. A flood study of a site runs many events:
return periods, samples of each, a pump out of service, a wall overtopped.
The table is a CSV file with one row per run: its name, its group (the
runs whose results are spread together), labels (``tag_<word>``), a design
storm of ``prepare_design_storm.py`` (``storm_ari``, ``storm_duration``,
...), inputs files (``files``) and any FLUME key as a column
(``flume.pumps.sump.outage``, ...). It works in three steps:

- ``write`` makes one folder per row, with ``scenario.inputs``: the files
  and keys common to every run (``--include``, ``--set``), then the row's
  storm, files and keys. FLUME stops on a key it does not use, so a
  misspelt column stops the run that has it. It also writes
  ``run_all.sh``, the same runs as a shell script for a batch job, and
  ``run_array.sh``, the same runs as a Slurm job array, one run per task.
- ``run`` runs the decks one after another with ``--np`` ranks and the
  launcher of ``--launcher`` (default ``mpiexec -n {np}``). A run that
  has finished is not run again.
- ``gather`` reads ``asset_levels.txt`` (:ref:`sec:AssetLevels`) and
  ``water_balance.txt`` of every run and writes ``assets.csv`` (one row
  per scenario and asset), ``balance.csv`` (one row per scenario), and
  ``spread_assets.csv`` and ``spread_balance.csv``: per group, the
  minimum, median, mean and maximum. It also writes
  ``exceedance_assets.csv``, and ``exceedance`` writes maps: the share of
  the runs of a group above a threshold
  (:ref:`sec:ExceedanceFractions`).

**Why:** the time each asset stands flooded, and how much water stands
over it, across many events, is the input of a fragility or cost study.
Krishnamoorthy et al. (2026) (:doc:`References`) run floods of 2- to
500-year return periods, 10 samples each. **What:** the numbers in the
tables are those of FLUME's files, not processed further; the tests check
them against the files.

``write --sites FILE`` runs the table at every site of a sites table, a
CSV file with one row per site: its name, its deck, its PFDS depths
(``pfds``, for example the ``pfds.csv`` that ``prepare_design_storm.py
--sites`` writes for each site), its temporal file, inputs files of every
run of the site (``files``) and labels. Each run goes in
``<out>/<site>/<scenario>``; a row of the scenario table with a ``site``
runs only at that site. ``gather`` then writes one ``assets.csv`` across
every site, with a column ``site``, and spreads per site and group.

``run`` records a hash of what each run read (the deck, its inputs files
and its storm), so a scenario is run again, and ``gather`` refuses its old
results, after a change to its row or to a file it includes.
``time_above`` stops at the end of the run; ``above_now`` and the count of
runs still above the level at their end show where that cuts a flood
short.

The CTests ``scenario_runs_*`` (``Tests/ScenarioRuns``) run four
scenarios of the substation of :ref:`sec:SubstationExample` with the
25-year 1-hour storm of Rock Valley, Iowa: the design flood with the sump
pump in service and out of service for 1 h, and the river 0.1 m under the
wall crest and 0.3 m over it. A sweep of eight runs, four river peaks with
the 10-year and the 100-year storm, gives the figure below. Below the wall
crest (2.3 m) no asset floods. Over it every asset floods from about 1 h
and is still flooded when the run ends at 3 h, and the storm changes the
highest water by less than 0.1 mm; below it the storm changes the water at
the door by up to 0.03 m. The river peaks are synthetic levels, not return
periods. ``scenario_runs_sites_*`` run the design flood at two sites, one
with the pump taken out by its own file, and check that each equals the
one-site run it repeats. ``tools/README.md`` lists the
columns, the options and the tests.

.. figure:: figures/scenario_runs.png
   :alt: Left: water level at the lowest pad against time for river peaks
         of 1.7, 2.2, 2.4 and 2.6 m. Middle: time each asset stood above
         its critical level by the end of the 3 h run, for each peak. Right: the highest water over each critical level,
         median and range over two storms, for each peak.
   :width: 100%

   The sweep of ``Tests/ScenarioRuns/sweep.csv``, drawn by
   ``plot_scenario_runs.py`` from ``assets.csv`` and
   ``spread_assets.csv``.

.. figure:: figures/scenario_runs_movie.gif
   :alt: Animation of the depth over the site with the river peak at 2.6 m:
         the river rises, goes over the wall and fills the yard; beside it
         the water level at the lowest pad against time.
   :width: 100%

   Depth over the site in the run with the river peak at 2.6 m, one frame
   per plotfile, and the water level at the lowest pad (breaker_1).

.. _sec:ExceedanceFractions:

Exceedance fractions of a group of runs
---------------------------------------

The runs of a group can be read as members of an ensemble, for example
the time-lagged HRRR members of :ref:`sec:HrrrRain`. ``run_scenarios.py``
writes, per group, the share of the runs in which a value was above a
threshold. With :math:`N` runs in the group, run :math:`i` of weight
:math:`w_i > 0`, its value :math:`x_i` and the threshold :math:`c`,

.. math::

   F = \frac{\sum_{i=1}^{N} w_i \, e_i}{\sum_{i=1}^{N} w_i},
   \qquad
   e_i = \begin{cases} 1 & x_i > c \\ 0 & \text{otherwise.} \end{cases}

The weights come from the optional column ``weight`` of the scenario
table: a finite number above 0 in every row, or ``write`` stops. Without
the column every :math:`w_i = 1`. Only the ratios of the weights of one
group matter. When all weights of a group are equal, :math:`F` is written
as the one division :math:`k / N`, with :math:`k` the number of runs above
the threshold. The weight is not an input of FLUME: a new ``write`` with
other weights does not make a finished run run again; run ``gather`` and
``exceedance`` again after it. The weights of a group must sum to a finite
number, or both commands stop.

.. list-table::
   :header-rows: 1
   :widths: 30 14 56

   * - Input
     - Default
     - Effect
   * - column ``weight`` of ``--scenarios``
     - 1 in every row
     - :math:`w_i`; finite and above 0 in every row.
   * - ``gather --time-above S``
     - not written
     - s, finite, 0 or more: adds the share of the runs whose
       ``time_above``, the total over all spells, is longer than
       :math:`S`.
   * - ``exceedance --depth H [H ...]``
     - required
     - m, each finite and above 0, each once: one map per depth.
   * - ``exceedance --crs`` or ``--rasters``
     - one is required
     - The run's coordinate system, as for ``export_flood_maps.py``;
       ``--rasters`` also checks the grid, and is refused with sites.
   * - ``exceedance --plot-file PREFIX``
     - ``plt``
     - The run's ``flume.plot_file``; not empty, not an absolute path and
       without ``..``.

**Per asset.** ``gather`` writes ``exceedance_assets.csv``: per group and
asset, the runs, the sum of their weights, the runs in which the asset was
ever above its critical level (``first_above`` 0 or more in
``asset_levels.txt``, :ref:`sec:AssetLevels`) and their share :math:`F`.
With ``--time-above S`` it adds the runs whose ``time_above`` is longer
than :math:`S` seconds, and their share. ``time_above`` is the total time
above the level over all spells, not the longest single spell: two spells
of 400 s count as longer than :math:`S = 600`. The other tables of
``gather`` are as before.

**Per cell.** ``run_scenarios.py exceedance --depth H`` reads
``max_depth`` (:ref:`sec:FloodMaps`, a run with ``flume.flood_maps = 1``)
from the last plotfile of every run, and writes for each depth :math:`H`
the map of :math:`F` with :math:`x_i` the largest depth of run :math:`i`
in the cell and :math:`c = H`:
``<out>/exceedance/<group>/depth_above_<H>m.tif``, a GeoTIFF on the run's
grid as those of :ref:`sec:FloodMapGeoTIFF`, values from 0 to 1, with
``exceedance.txt`` (the runs, their weights and plotfiles, the grid and a
summary of each map). Every run of a group must be on the same grid and
end at the same time, or the script stops. With sites the maps go in
``<out>/exceedance/<site>/<group>/``. Two groups whose names differ only
in case stop it, since they would share a folder on macOS and Windows.
The maps of a group that is no longer in the table are removed. A
single-precision run holds ``max_depth`` as 4-byte reals; for it
:math:`H` is rounded to a 4-byte real before the comparison, so a cell
that holds :math:`H` itself is not above :math:`H` in either precision. A
cell of permanent water deeper than :math:`H` has :math:`F = 1` in every
group.

A run that did not finish, or whose inputs changed since it ran, stops
both commands and is named, as in ``gather`` before: a run without a
result is not counted as below the threshold.

**What the fraction is not.** :math:`F` is a share of the runs. It
estimates a probability only if the runs are independent, equally likely
draws of what can happen, and then only as well as :math:`N` runs can.
Time-lagged cycles of one model are not such draws: they share the model
and most of their data, and their spread is not calibrated against
observed rain. ``--member-weights age`` does not change that. With equal
weights :math:`F` moves in steps of :math:`1/N`, and :math:`F = 0` means
that no member exceeded the threshold, not that it cannot happen. Unequal
weights lower the effective number of runs,
:math:`(\sum_i w_i)^2 / \sum_i w_i^2`, which ``exceedance.txt`` records
as ``effective_runs``. With very unequal weights a fraction can round to
1 (or 0) while not all (or some) runs are above; the integer columns
``exceeded_runs`` and ``longer_runs`` are the exact record.
``time_above`` stops at the end of the run, and the maps follow the state
at step ends (:ref:`sec:FloodMapGeoTIFF`). The work continues PR #119 (the
HRRR members) and uses the runner of PRs #84 and #88.

.. _sec:ERADExport:

Output for ERAD
---------------

``tools/export_erad.py`` writes the water level and speed at the assets of
a run as the flood input of ERAD, the open-source distribution-grid
resilience tool of the National Laboratory of the Rockies
(:doc:`References`). ERAD takes a flood as one ``FloodModel`` per time,
each a list of ``FloodModelArea``: a polygon in longitude and latitude with
one water elevation and one water speed. For an asset inside a polygon,
ERAD takes the depth as that water elevation less the asset's ground
elevation and height, and maps depth and speed to a failure probability
with its fragility curves.

Each area is one FLUME cell that holds an asset: the cell of a gauge
(``gauge_<name>.txt``, :ref:`sec:Gauges`), one record per gauge line, or
the cell of each asset of a CSV list (``name``, ``lon``, ``lat``), read
from each plotfile. The water elevation is the cell's surface elevation on
the run's vertical datum, the speed :math:`\sqrt{u^2 + v^2}`. A cell that
is not wet at a time is left out of that time, so ERAD finds no flood
there. ``--peak`` writes one model with the largest surface and the largest
speed of each cell's wet records, each at its own time. The output is a
GeoJSON file, one Feature per area and time, with the cell's depth and bed
beside the ERAD fields; ``--hazard-system`` also writes ERAD's own
``HazardSystem`` JSON when the erad package is installed.

**Why:** Krishnamoorthy et al. (2026) (:doc:`References`) ran ERAD on
static depth grids, with no timing and no walls or pumps. FLUME gives the
level and speed at each asset through the event, with the site's walls,
pumps and gates. **What:** one small polygon per asset rather than a
contour of wet cells, since ERAD takes one level per polygon; the numbers
are those of FLUME's files, not processed further.

Limits stated in ``tools/README.md``: ERAD takes the ground of each asset
from its own elevation service, not from FLUME's bed, so its depth differs
from FLUME's where the two grounds differ; ERAD's own point for each asset
must fall in its cell; ERAD's DuckDB engine takes each asset at its worst
record, while its legacy engine draws one trial per timestamp, so with
that engine ``--peak`` is the choice that does not depend on how many
records there are; ERAD's fragility does not use the time above a level
(``asset_levels.txt`` holds it); ``--peak`` is the largest of the records
written, not of every step; timestamps are written without a time zone
(an offset is turned into UTC); ``--hazard-system`` needs Python 3.10 or
later. The CTest
``erad_export`` (``Tests/ERADExport``) runs FLUME on a still basin and
checks the export of its gauge files and plotfiles against the gauge
files, the plotfiles and the closed form of the surface.

.. _sec:FloodMapGeoTIFF:

Flood maps as GeoTIFF
---------------------

``tools/export_flood_maps.py`` writes the flood maps of a plotfile
(:ref:`sec:FloodMaps`, a run with ``flume.flood_maps = 1``) as GeoTIFF
files on the run's grid (cells may be longer in x than in y), so that a run can be laid over a published
inundation map in GIS. The last plotfile holds the whole run.

.. list-table::
   :header-rows: 1
   :widths: 30 18 52

   * - File
     - Unit
     - Value; no-data (-9999) where
   * - ``max_depth.tif``
     - m
     - ``max_depth``; never.
   * - ``max_surface_elevation.tif``
     - m, the run's datum
     - :math:`z_b + h_{max}`, the highest water level; ``max_depth`` not
       above ``--wet-depth``.
   * - ``max_speed.tif``
     - m/s
     - ``max_speed``; never.
   * - ``max_depth_speed.tif``
     - m\ :sup:`2`/s
     - ``max_depth_speed``; never.
   * - ``arrival_time.tif``
     - s
     - ``arrival_time``; water never arrived (-1 in the plotfile).
   * - ``channel_depth.tif``, with ``--channel-depth``
     - m
     - ``channel_depth`` at the time of the plotfile, over the bed of the
       sub-grid channel; not above ``--wet-depth`` (no channel, or no water
       in it).

Each file is single band, float32, north up, with the plotfile, its time
and its map as tags; ``flood_maps.txt`` records the plotfile, the grid and
a summary. A plotfile carries no coordinate system: ``--crs`` gives it, or
``--rasters`` the ``rasters.txt`` of ``prepare_rasters.py`` for the run,
whose grid the plotfile must then be on (within float32 rounding of each
corner for a single-precision run). Without either the script stops.
``--wet-depth`` (m, default :math:`10^{-6}`) is the depth a cell must
exceed to have a water level; give the run's ``flume.dry_depth``.

``--buildings`` takes the run's ``flume.buildings.file``, on the grid of the
plotfile, and makes every building cell (a value above 0) no-data in every
file; the counts and largest values of ``flood_maps.txt`` leave these cells
out. ``--channel-depth`` adds ``channel_depth.tif``; it stops when the
plotfile has no ``channel_depth``, and without it a ``channel_depth.tif``
already in ``--out`` is removed. Both are off by default.

**Why:** published inundation maps are mostly rasters in a projected
system; GeoTIFF is the form GIS reads with its georeference. **What:** the
values of FLUME's cells as they are, with no resampling; the highest water
level is :math:`z_b + h_{max}`, the largest surface, since FLUME does not
change the bed :math:`z_b` during a run.

Limits stated in ``tools/README.md``: the maps follow the state at step
ends, so an arrival time is up to one step late and a peak inside a step
is missed; a building cell's bed is its roof, so without ``--buildings`` a
wet roof has a level; a sub-grid channel within its banks has no depth in
the flood maps, and ``channel_depth.tif`` holds the depth at the time of the
plotfile, not the largest of the run; a map
on another grid or vertical datum is resampled in GIS. The CTest
``flood_map_geotiff`` (``Tests/FloodMapGeoTIFF``) runs FLUME on a lake at
rest on a sloped bed and checks every cell of the five files, the grid and
the coordinate system against the closed form, then two building cells
left out with ``--buildings``.

.. _sec:BurnPrep:

Burn severity from an observed map or a FLARE run
-------------------------------------------------

``tools/prepare_burn.py`` writes ``burn_severity.asc``, the class of every
cell of the run's grid for ``flume.burn.severity_file``
(:ref:`sec:BurnSeverity`): 0 unburned, 1 low, 2 moderate, 3 high. It reads
a severity map the user has, or two fire plotfiles of a FLARE run; nothing
is downloaded.

.. list-table::
   :header-rows: 1
   :widths: 14 30 56

   * - ``--source``
     - Raster
     - Classes
   * - ``mtbs``
     - MTBS thematic burn severity (``_dnbr6.tif`` of a fire bundle, or a
       state or national mosaic).
     - Codes of the MTBS FAQ (https://www.mtbs.gov/faqs): 0 (background,
       outside the burned area boundary), 1 (unburned to low) and
       5 (increased greenness) to class 0; 2, 3 and 4 (low, moderate,
       high) to 1, 2 and 3. Code 6 (non-processing mask) and any code
       outside 0 to 6 stop the run where a grid cell reads them. Treating
       code 1 as unburned is a choice; ``--source barc`` with a class map
       changes it.
   * - ``barc``
     - Whole-number codes of any thematic map, BARC4 among them.
     - ``--class-map``, a CSV ``code,class``. The BAER pages name the BARC
       classes but not their pixel values, so none are built in. A code
       with a row is read even where the file tags it as no data; a code
       with no row stops the run.
   * - ``dnbr``
     - A continuous index: dNBR, RdNBR, BARC256.
     - ``--thresholds T1 T2 T3`` in the raster's units: below
       :math:`T_1` class 0, below :math:`T_2` class 1, below :math:`T_3`
       class 2, else 3; a value on a threshold takes the higher class (a
       float raster is compared in its own type). None are built in.
   * - ``flare``
     - Two fire plotfiles of one FLARE run (``erf.fire.plot_file``):
       ``--severity`` the last, ``--initial`` an earlier one (as a rule
       step 0).
     - The fraction of fuel consumed of each fire cell, :math:`f = 1 -
       w_{end}/w_0`, with :math:`w_0` and :math:`w_{end}` the variable
       ``fire_fuel_load`` (kg/m²) of ``--initial`` and ``--severity``
       (:math:`f = 0` where :math:`w_0 = 0`), classed by ``--thresholds``
       as for ``dnbr``, with :math:`0 < T_1 < T_2 < T_3 < 1`, compared in
       double precision. None are built in.

Each raster cell is classed first; the classes are then put on the grid by
the rule of the land cover above: on a finer grid the class of the raster
cell that holds the centre, on a coarser one the class that covers the
largest part of the cell. The raster may be in any projected system in
metres. A grid cell outside the raster, on no data or on a refused code
stops the run; a coarse cell stops if it covers one or reaches past the
raster's edge. On a coarser grid a class that is scattered among others is
under-counted: in synthetic tests on a 30 m raster the burned fraction fell
by 1 to 9 points at cells of 60 to 150 m, and scattered high severity
almost vanished; use a grid as fine as the raster where the burned area
matters.
``burn.inputs`` names the grid and leaves ``flume.burn.table`` to set;
``burn.txt`` records the source, the codes or thresholds and the cells of
each class.

For ``flare`` the fire grid takes the place of the raster. A FLARE
plotfile is in FLARE's model frame and has no coordinate system;
``--offset OX OY`` (m) is where FLARE's origin lies in ``--crs`` (``0 0``
when both runs share one frame, as inside ERF). The tool stops when the two
plotfiles are not on one fire grid or not in time order, when
``fire_fuel_load`` is missing, negative or not finite, or when a cell holds
more fuel at the end than at the start (FLARE only takes fuel away).

FLARE burns fuel out as :math:`w = w_0\,e^{-a/\tau}`, with :math:`a` the
time since the front reached the cell and :math:`\tau` its residence time.
So :math:`f` says how long ago a cell burned more than how severely: every
burned cell goes towards 1, and the low and moderate classes are the cells
still burning at the ``--severity`` time. Taken long after the last arrival
the grid is a burned/unburned mask. :math:`f` never reaches 1, so
:math:`T_3 < 1`. Crown fuel is not counted; structures and masked firebreaks
hold no fuel and are class 0; fuel taken before ``--initial`` (the inside of
a polygon ignition burned down at start-up) is not counted, since FLARE
writes no initial-load field. ``--initial`` is the step-0 plotfile of the
first segment of the run.

.. figure:: figures/flare_burn.png
   :alt: Left: fraction of fuel consumed on the 1.25 m fire grid of a FLARE
         grass fire after 60 s. Middle: the fraction of each burned fire cell
         against the time since the front reached it, on the curve
         1 - exp(-age / 6.58 s). Right: the classes on a 2.5 m FLUME grid.
   :width: 100%

   A FLARE grass fire (``Exec/RegTests/FireBurnout/inputs_base`` of FLARE
   7cab28c, 60 s) read with thresholds 0.5, 0.9 and 0.99 onto a 2.5 m grid.
   The fraction follows :math:`1 - e^{-a/\tau}` with :math:`\tau` = 6.58 s,
   so the low and moderate cells (12 and 22) are the ring still burning at
   60 s; 180 cells are high. Made with ``Tests/BurnPrep/plot_flare_burn.py``.

**Why:** a proof of concept on a real scar can start from the maps of past
fires before a fire model has written a severity field, and a FLARE run of
a planned or past fire then gives a grid of the same form. **What:** the classes
only; the factors of each class stay the user's table. FLARE hands FLUME
this one field and nothing comes back.

The CTests ``burn_prep_mtbs``, ``burn_prep_dnbr`` and ``burn_prep_flare``
(``Tests/BurnPrep``) write a synthetic MTBS raster, a synthetic dNBR raster
and two synthetic FLARE fire plotfiles, run the tool, check the grid
against classes written by hand, and run FLUME on it (on 4, 3 and 2 ranks;
without MPI only the ``_prep`` tests run). The options and limits are in
``tools/README.md`` (Burn severity from an observed map or a FLARE run).

.. _sec:SoilMoisturePrep:

Starting soil moisture from the National Water Model
----------------------------------------------------

The same storm floods very differently on wet and on dry soil. Green-Ampt
starts each cell with the moisture deficit :math:`\theta_d = \theta_s -
\theta_i`, the porosity less the starting moisture content (Rossman and
Huber, 2016, section 4.4.1), read per cell from
``flume.infiltration.green_ampt.deficit_file``. ``tools/prepare_moisture.py``
writes that grid from the soil moisture of the National Water Model (NWM)
of the NOAA Office of Water Prediction:

.. code-block:: bash

   python3 tools/prepare_moisture.py --crs EPSG:26913 \
       --lower 470000 4425000 --cells 100 80 --cell 50 \
       --download --data nwm --source retrospective --time 2013-09-12T00:00Z \
       --porosity 0.463 --depth 0.4 --out moisture

:math:`\theta_i` is ``SOIL_M`` of an NWM land file, the volumetric soil
moisture (m³/m³) of the Noah-MP land model on 1 km cells, in four layers
of 0.1, 0.3, 0.6 and 1.0 m. It is the mean over the top ``--depth`` metres
(default 0.1, the top layer), each layer weighted by its part above that
depth:

.. math::

   \theta_i = \frac{1}{D} \sum_{k=1}^{4} \max\bigl(0, \min(D, z_k) - z_{k-1}\bigr)\, \theta_k ,

with :math:`D` the depth, :math:`z_k` the bottom of layer :math:`k`
(:math:`z_0 = 0`) and :math:`\theta_k` its moisture. A layer below
:math:`D` is not read. Each grid cell takes the NWM cell that holds its
centre, FLUME's rule. The porosity :math:`\theta_s` is the user's: one
value, a grid on the run's grid, or a table by soil key over the
``soil.asc`` that ``prepare_rasters.py --soil`` writes. The tool holds no
porosity. Rossman and Huber (2016, Table 4-7, after Rawls et al. 1983) give
porosities by soil class.

**Why the mean over a depth:** the wetting front of a storm reaches
:math:`F/\theta_d`, deepest on wet soil: in the CTest below the wet half
reaches 0.36 m in an hour (19 mm over 0.053), the dry half 0.10 m. Take
``--depth`` about the depth the front is expected to reach.
**What it does not do:** it does not change FLUME. The grid is the deficit
of the existing key.

Two archives are public, with no login, on NOAA's Open Data Dissemination
buckets on AWS. ``--download`` takes the file valid at ``--time`` (UTC):

.. list-table::
   :header-rows: 1
   :widths: 18 30 52

   * - ``--source``
     - Times
     - File
   * - ``operational``
     - hourly; from 2025-01-01 when read on 10 December 2026 (the AWS
       registry calls the bucket a rolling four-week archive)
     - ``noaa-nwm-pds``: ``nwm.<date>/analysis_assim/nwm.t<HH>z.analysis_assim.land.tm00.conus.nc`` (NWM v3.1 when read)
   * - ``retrospective``
     - every 3 h, 1979-02-01 to 2023-02-01
     - ``noaa-nwm-retrospective-3-0-pds``: ``CONUS/netcdf/LDASOUT/<year>/<date><HH>00.LDASOUT_DOMAIN1`` (NWM v3.0)

A file is 130 to 180 MB. One already in ``--data`` is used again once its
valid time has been checked. ``--moisture FILE`` reads a land file of the
user's own instead, for example one of 2023 or 2024, which neither archive
holds, or an operational file the bucket no longer keeps. ``moisture.txt`` records the file, its valid time, the NWM cells
under the grid, the weights and the range of every field.

A cell whose NWM moisture is above its porosity stops the run. The NWM
porosity of a cell comes from its own soil data, not from SSURGO or
Table 4-7, so after rain the two can disagree. ``--wet-as-saturated``
starts such cells saturated (deficit 0) and counts them in
``moisture.txt``. A cell on NWM's no-data (water, outside the domain), or
a moisture outside 0 to 1, stops. The porosity is read, and the grid
checked to lie inside the NWM grid, before anything is downloaded.

The NWM x and y are float32 values stored as float64: on 2025-02-13 they
lay up to 0.074 m off the 1 km grid of the file's ``GeoTransform``. The
tool fits the grid to them by least squares and takes them up to 0.2 m off
it (the shared NetCDF reader takes 1e-6 of a cell). On an operational
file of 2025-02-13 (Altadena, California) and a retrospective file of
2013-09-12 (Boulder, Colorado) the deficit of every cell matched a reading
through the ``GeoTransform`` to 1e-8, the float32 rounding of ``SOIL_M``.

Limits: the NWM moisture is a model state, not a measurement. The
operational analysis assimilates streamflow, not soil moisture, and the
retrospective assimilates nothing. It is stored to 0.01 m³/m³; half a
step is 9 % of a deficit of 0.053, so wet cells are the most uncertain. A 1 km cell is
large next to FLUME's cells, so the grid is blocky. ``SOIL_M`` includes
ice, and Green-Ampt is not valid on frozen soil. Only the lower 48 states
are read here (``conus``). The layer thicknesses are those of the Noah-MP
namelist of WRF-Hydro, the code of the NWM; the files do not hold them.
The NWM output page gives the top two layers as 0.4 m, which agrees.

The CTests ``moisture_prep_uniform`` and ``moisture_prep_half_wet``
(``Tests/SoilMoisture``, its README) write a synthetic
NWM file in the layout of the real ones, run the tool, check the grid
against the deficit written by hand, and run FLUME on it. A uniform grid
equals the run with ``deficit = 0.3`` to the bit. With a wet half and a
dry half, each cell's infiltrated depth follows its own closed form to
2.4e-17 m. The options and limits are in ``tools/README.md`` (Starting
soil moisture from the National Water Model).

.. _sec:SoilStartPrep:

Starting soil water from the rain before a storm
------------------------------------------------

With ``flume.soil_water`` (:ref:`sec:SoilWater`) a run starts from the water
in the soil layer and in the lower store, both empty unless the user gives
them. ``tools/prepare_soil_start.py`` works them out from the rain of the
weeks before, by one rule for every storm, and writes
``flume.soil_water.initial_file`` and ``flume.soil_water.lower_initial_file``.
Give the ``soil_start.inputs`` it writes to FLUME after the deck's own soil
keys:

.. code-block:: bash

   python3 tools/prepare_soil_start.py --crs EPSG:26913 \
       --lower 443000 4377000 --cells 500 270 --cell 60 \
       --rain rain_before/rain/index.txt \
       --capacity soil_capacity.asc --percolation 2 --return-time 240 \
       --deep-fraction 0 --step 3600 --out soil_start

The rain is the index that ``tools/prepare_rain.py`` writes, with its end at
the start of the storm run, averaged over each run cell as FLUME does. Every cell is stepped on its own by the
equations of ``type = column``. Rain that finds no room in the layer runs
off. Water that the lower store returns leaves the cell (``--returned
leaves``, the default) or stays on it (``soaks``). With ``--evaporation``
and ``--depletion-fraction`` the soil dries between rains.

The water at the start of those weeks is unknown, so the tool steps empty
and full stores (the lower one at the largest capacity of the grid) and
stops where they still differ by more than ``--tolerance`` (1 mm) at the
end: the rain must then start earlier.

A long return time needs a warm-up of a year or more. Over that time the
evaporation changes with the season: ``--evaporation-file`` takes the table
that ``flume.evaporation.file`` reads. ``--longest-hold 86400`` stops the
tool where a day of rain or of evaporation is missing. On Bear Creek with a
return time of 1604 h, a lower store of 0 to 412 mm at the start still makes up to
3.4 mm of difference after one year and 0.01 mm after two. What two years of warm-up change in a run of 90 days is
in :ref:`sec:BearCreekWarmUp`; a deep
fraction fitted there for such a start, and its limits, are in :ref:`sec:BearCreekFreeRun`;
a store of snow and other laws for the loss, tried and not taken, in
:ref:`sec:BearCreekSnowLoss`.

On Bear Creek (:ref:`sec:BearCreek`), with 60 days of AORC rain before each
of nine storms, no evaporation and ``--tolerance 10``, the mean soil layer
starts with 1 to 36 mm and the lower store with 6 to 47 mm. The lower store
then returns to the surface 1.4 to 6.5 times the flow the gauge had at the
start in eight storms, and 0.82 times in June 2015. That is an upper bound
on the flow it gives the creek, since returned water soaks in again where
the soil has room (:ref:`sec:SoilWater`). With an assumed evaporation of
3 mm a day and a depletion fraction of 1, the strongest drying, the factor
is 0.28 to 2.4; with a depletion fraction of 0.5 it is
5.7 instead of 2.1 for September 2013. Nine storms rerun from the levels of 90 days of rain
with gridMET evaporation (60 m) change little: the efficiency on the whole flow
rises in seven, is level in June 2015 and falls from 0.82 to 0.81 in September
2013, and stays below -2 in the seven storms where it was.

Limits: no water moves between cells, so the valley soils do not start
wetter than the slopes; there is no snow, so winter precipitation enters the
soil on the day it falls; the stores hold water above field
capacity only; and a ``column`` run lets returned water soak in again, which
``leaves`` does not (before September 2013 the stores start with 3 and
25 mm with ``leaves``, 35 and 139 mm with ``soaks``).
The steps are first order; keep ``--step`` well below capacity / percolation.

The stores are written for every cell of the grid. In a case that keeps the
rain off the cells outside its basin, as :ref:`sec:BearCreek` does, give a
``--capacity`` grid that is 0 in those cells: both stores then stay empty
there. Water there would flow out through the sides of the domain, and could
be counted in the discharge at the gauge.

The CTests ``soil_start_quarters``, ``soil_start_film``, ``soil_start_table`` and
``soil_start_used`` (``Tests/SoilStart``) compare the tool with FLUME under
the same two days of rain: both stores agree within 2e-6 mm. The
options are in ``tools/README.md``.

.. _sec:SiteBuilder:

A site: domain and river boundaries
-----------------------------------

``tools/prepare_site.py`` lays out a run around a site, such as a
substation, so that many sites can be run without hand work. The domain is
the site (a point or the bounding box of a footprint) with ``--margin`` on
every side, its corners on whole multiples of the cell.

``--rivers`` is a vector file of river reaches, each with its id and the id
of the reach downstream of it, as the streams files of the GEOGLOWS
Hydrological Model Version 2 hold them (``LINKNO``, ``DSLINKNO``; the
model of the gauges section above). The script walks each reach downstream. Where it enters
the domain it writes an inflow line with the reach's own GEOGLOWS river
id, for ``tools/prepare_gauges.py`` (:ref:`sec:Gauges`); where it leaves,
a ``normal_depth`` segment of slope ``--outflow-slope``
(:ref:`sec:RatingCurve`), the whole side or ``--outflow-width`` about the
crossing.

**Why the links give the direction:** the GEOGLOWS documents name the
columns but not the order of a line's vertices. The downstream end of a
reach is the end that touches its downstream reach; the script stops when
the file cannot tell. **What a crossing is:** a passage of a reach, walked
downstream, from outside the domain to inside (inflow) or from inside to
outside (outflow). A junction that lies on the edge is an inflow when
the reach below it runs inside and the reaches above it come from
outside, an outflow the other way round, and no crossing when both run
inside. Only the reaches with a part in the domain are examined.

``--screen-depth`` is a raster of flood depths from a published flood map,
in one band. A site where no cell that it touches, grown by
``--screen-buffer``, holds a depth above ``--screen-min-depth`` is
recorded as dry in ``site.txt``, and nothing else is written; the exit
status is 0. A cell of no-data holds no flood.

With ``--data DIR --download`` the script fetches what it needs itself
(with ``--gauges-source usgs``, the USGS gauge lists too, and with
``--rivers-source geoglows`` also the reaches of the gauge search box).
``--rivers-source geoglows`` reads, from the public bucket of the GEOGLOWS
model, the reaches that meet the domain and those linked to them, into a
file of that request. A reach that forks is cut to one line, the longest
path from its end at a linked reach, with a note in ``site.txt``; the
discharge of the whole reach then enters on that line.
``--screen-source iowa-dnr``
with ``--screen-event`` reads one depth raster out of the Iowa DNR zip of
the site's HUC-8 (asked of the USGS Watershed Boundary Dataset, or given
with ``--screen-huc``); the raster serves every site of that HUC-8. Each
file has a record of its request and its checksum beside it, and a run
without ``--download`` reads only what ``--data`` holds.

**Why the depth scale is 0.003048 with this source:** the Iowa DNR page
gives the depth in feet, and the file holds whole numbers without a unit.
Over a level flood surface at Rock Valley the number falls by 325 per
metre of ground, against 328 for hundredths of a foot. The scale is
inferred from that one raster; ``--screen-depth-scale`` overrides it. The
rasters are a draft and not for regulatory use, in the words of their
publisher, and hold little water under about 1 ft, so dry on the screen
means under about 0.3 m in the draft grid.

``--gauges-source usgs`` gives an inflow the discharge of a USGS stream
gauge on the same river, in place of the GEOGLOWS model, where one
qualifies. Each gauge with an instantaneous discharge series within
``--gauge-search`` of the domain is placed on the reach, within
``--gauge-snap``, whose contributing area there matches the gauge's USGS
drainage area best. The gauge qualifies for an inflow when its reach is
the inflow reach, upstream of it, or downstream of it inside the domain,
and when

.. math::

   \frac{1}{R} \le \frac{A_\mathrm{in}}{A_g} \le R ,

where :math:`A_\mathrm{in}` is the GEOGLOWS contributing area at the
crossing, :math:`A_g` that at the gauge, and :math:`R` is
``--gauge-ratio`` (default 1.25; the same window holds for the snap,
against the USGS area). Of the gauges that qualify, the one whose ratio is
closest to 1 is used, and its discharge is multiplied by
:math:`A_\mathrm{in}/A_g` (``scale=`` in ``sites.txt``). **Why the window
and not a distance:** a large tributary between the gauge and the edge
changes the area, and so the flow, much more than distance does; the
window leaves such gauges out. **Why both areas are from GEOGLOWS:** a relative
bias of the model's areas that is the same at the crossing and at the gauge
cancels in the ratio. The area along a reach is taken as linear between its
two ends. A gauge that qualifies and lies inside the domain also gets a
stage line; when the same gauge drives the inflow, that stage checks the
channel between the edge and the gauge, not the inflow. ``site.txt`` gives
the distance along the river for each gauge used. The rule and its limits
are in ``tools/README.md``.

Without ``--gauge-celerity`` the gauge's record is used at its own times,
with no lag for the travel time between gauge and edge. With
``--gauge-celerity`` :math:`c` (m/s, finite and above 0, no default) the
record is moved by the travel time of the flood wave,

.. math::

   \tau = \frac{L}{c} , \qquad
   Q_\mathrm{in}(t) = \frac{A_\mathrm{in}}{A_g}\, Q_g(t - \sigma\,\tau) ,

where :math:`L` (m) is the distance along the river between the gauge and
the crossing, :math:`Q_g` the gauge's discharge, :math:`Q_\mathrm{in}` the
inflow, and :math:`\sigma = +1` for a gauge upstream of the crossing and
:math:`-1` for one downstream. A gauge upstream sees the wave first, so
its record is written later; a gauge downstream sees it last, so its
record is written earlier. At 20 km, :math:`\tau` is 10000 s (2.8 h) at
2 m/s, 1.9 h at 3 m/s and 5.6 h at 1 m/s. ``sites.txt`` carries
:math:`\sigma\,\tau` as ``lag=``, and ``site.txt`` records :math:`L`,
:math:`c` and the lag in a ``gauge_lag`` line. With the option a gauge
qualifies only when :math:`L` is known, when :math:`\tau` is at most 30
days, and when its series covers ``--gauge-period`` moved by the lag.
**What the shift leaves out:** it is a pure translation. The wave does not
flatten between the gauge and the edge, and no tributary or local inflow
joins. **Why the celerity is not the water speed:** the wave is a change
of discharge, and it moves at :math:`\mathrm{d}Q/\mathrm{d}A`, not at
:math:`Q/A`. A guide for flow within the banks: for a kinematic wave in a
wide channel with Manning friction the discharge per unit width is
:math:`q = h^{5/3} S^{1/2} / n` (depth :math:`h`, bed slope :math:`S`,
Manning coefficient :math:`n`), the mean speed is :math:`U = q / h`, and

.. math::

   c = \frac{\mathrm{d} q}{\mathrm{d} h} = \frac{5}{3}\, U .

A finite width lowers it: in a rectangular channel of width :math:`B`,

.. math::

   \frac{c}{U} = \frac{5}{3} - \frac{4}{3}\, \frac{h}{B + 2 h} ,

1.56 for :math:`B = 10 h`. Once the river is out of bank, the storage on
the floodplain lowers the celerity, and it can fall below the water speed
in the channel. Where two gauges on the river exist, the time between
their peaks over the distance between them gives a better value. The tool
does not compute :math:`c`.

The river network is that of the GEOGLOWS Hydrological Model Version 2
(from TDX-Hydro), the depth rasters are the draft 2D Base Level
Engineering grids of the Iowa Department of Natural Resources with the
Iowa Flood Center, and the HUC-8 comes from the Watershed Boundary
Dataset and the gauges from the Water Data APIs of the U.S. Geological
Survey; thanks to all of them. Their terms,
as read on 4 December 2026, are in ``tools/README.md`` (the Iowa DNR page
names no licence, so no raster is redistributed).

The script writes ``site.inputs`` (the domain and the outflow segments),
``sites.txt`` (the inflows), ``commands.txt`` (the grid options for the
other tools), ``site.geojson`` (the layout, for GIS) and ``site.txt`` (the
record).

Limits stated in ``tools/README.md``:

* A GEOGLOWS discharge is that of the reach's outlet, taken at the
  crossing.
* An inflow is a line of sources half a cell inside a wall, with no
  momentum (:ref:`sec:Gauges`). The depth is raised at the line and
  settles within a few cells; keep the site more than about five cells
  away.
* ``--outflow-slope`` is given, not read from the terrain, and one slope
  serves every segment. It changes the depth over a backwater length of
  about the depth divided by the slope, so the margin should be longer
  than that. The boundary is one-way (:ref:`sec:RatingCurve`).
* ``normal_depth`` needs Manning's n above 0 in every cell of a segment.
* The sides, or parts of sides, where no river leaves are walls: water
  ponds against them.
* A stream the file does not hold crosses unseen; the margin is the
  user's choice; the screen is a first look, not a finding that a site
  cannot flood.

The CTests ``site_builder_prep`` and ``site_builder``, and
``site_builder_width_prep`` and ``site_builder_width`` with
``--outflow-width`` (``Tests/SiteBuilder``), run the site and gauges
commands on a synthetic network and FLUME on the keys they write: the
crossings at their known places, the inflow volumes, the steady outflow
and the volume stored then. ``site_builder_gauge_prep`` and
``site_builder_gauge`` take the inflow of one river from a synthetic USGS
gauge inside the domain, scaled by the area ratio 0.9, and check the same
volumes and the gauge's stage line. The downloads are tested in
``tools/tests/test_site_downloads.py`` and ``tools/tests/test_site_gauges.py``
without a network.
