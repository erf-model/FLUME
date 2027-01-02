.. _sec:BearCreek:

A mountain basin under a gauged storm: Bear Creek, September 2013
=================================================================

This case runs FLUME on a steep, forested, unburned basin of 266
km\ :sup:`2` and compares the discharge with a stream gauge. From 9 to
16 September 2013 heavy rain fell over the Colorado Front Range foothills,
locally more than 450 mm (Gochis et al. 2015). Bear Creek above Evergreen
(USGS gauge 06710385) reached 38.2 m\ :sup:`3`/s (1350 ft\ :sup:`3`/s) on
13 September, the peak of its record. The gauge recorded every 15 minutes
through the storm. The case runs 42 hours, from 18:00 UTC on 12 September,
with the hourly rain of AORC (:ref:`sec:AorcRain`), every input built from
open US data. The files are in ``Tests/BearCreek``; its ``README.md``
gives the details, the sources and how to run it.

The result of the 42-hour runs is a limit of Green-Ampt alone, not a match. With Green-Ampt soil from
SSURGO, the soil takes almost all the rain and the flow at the gauge stays
near zero, while the creek rose from 10.5 to 38 m\ :sup:`3`/s. The hourly
rain is below the soil's conductivity in 89 % of the wet cell-hours, and
Green-Ampt keeps taking water at the conductivity once a soil is
saturated: the soil has no depth, so it never fills (no saturation
excess), and the water it takes never returns to the creek (no flow
through the soil). Even with no infiltration below the conductivity, the
rain above it gives at most 6.1 mm of runoff over the basin, less than
the 8.7 mm the gauge passed above its starting flow (:doc:`Limitations`).
A second run with no infiltration gives the upper bound: all the basin's
rain on the surface.

Both runs are with ``flume.soil_water.type = none``, the default. Two
more runs, over the whole storm, give the soil a capacity
(:ref:`sec:SoilWater`) and then flow down the slope
(:ref:`sec:SoilLateral`); they are in `The whole storm with soil water`_
below. A third repeats the second on a bed whose streams are cut through
its depressions, with a channel Manning value on the stream cells
(`The storm with streams cut and a channel Manning value`_). A fourth
repeats the third with the Green-Ampt conductivity from SSURGO's own
values (`The storm with SSURGO's conductivity`_).

The basin
---------

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - Item
     - Value
   * - Grid
     - 927 x 505 cells of 30 m in UTM zone 13N, ending on the east face of
       the gauge's column, so the water that leaves across the east side
       is the discharge at the gauge; bed from the USGS 3DEP 10 m DEM.
   * - Basin
     - The cells that drain to the gauge after a priority flood on D8
       directions: 265.9 km\ :sup:`2` (USGS 103 mi\ :sup:`2`,
       266.8 km\ :sup:`2`), relief 2182 m. A canopy store of
       :math:`10^5` mm on every cell outside it keeps the rain there off
       the ground.
   * - Rain
     - AORC v1.1, hourly, 0.008333 degree, on 120 m rain cells with exact
       area weights.
   * - Soil
     - Green-Ampt from SSURGO, at the first mineral horizon below the
       forest litter, with the conductivity and suction of each texture
       from Rawls et al. (1983) in the EPA SWMM manual and the porosity of
       the whole soil from its bulk density and coarse fragments; rock takes
       no water. Basin mean conductivity 8.41 mm/h.
   * - Starting moisture
     - The National Water Model retrospective v3.0 over the top 0.4 m at
       the start (``tools/prepare_moisture.py``), against the whole-soil
       porosity of SSURGO: 68 % of the cells with soil start saturated,
       partly because that porosity excludes coarse fragments and the
       model's does not. Basin mean deficit 0.007.
   * - Friction
     - Manning n of each NLCD 2013 class (SWMM manual, Table 3-5); forest,
       most of the basin and its channels, 0.40.

Results
-------

.. figure:: figures/bear_creek.png
   :alt: Above, the hourly rain on the basin. Below, the observed discharge
         at the gauge, the observed flow less its starting flow, and the
         discharge of the Green-Ampt run (near zero) and of the run with no
         infiltration (a peak of 303 cubic metres per second at 15.5 hours).
   :width: 100%

   Above: the rain on the basin, 59.1 mm in 42 hours. Below: the discharge
   at USGS gauge 06710385, observed and less its starting 10.5
   m\ :sup:`3`/s, and of the two runs (mean over 900 s).

.. list-table::
   :header-rows: 1
   :widths: 22 14 16 14 12 12

   * - Run
     - Infiltrated, mm
     - Volume at the gauge, m\ :sup:`3`
     - Peak, m\ :sup:`3`/s
     - Peak at, h
     - NSE of the event flow
   * - Green-Ampt
     - 57.5
     - 298
     - 0.011
     - 28.75
     - -2.8
   * - No infiltration
     - 0
     - 13274550
     - 303.1
     - 15.50
     - -131.8
   * - Observed, less the starting flow
     -
     - 2323070
     - **27.7**
     - **18.50**
     -

The two runs bracket the record. With Green-Ampt the soil takes 97 % of
the rain on the basin. With no infiltration 84.5 % of the rain passes the
gauge: the peak is 11 times the observed event peak and comes 3 hours
early, and the volume is 5.7 times the event volume. The observed flood is
low and broad, above 30 m\ :sup:`3`/s for 18 hours: the shape of water that
passed through the soil. The water-balance residual is at most
:math:`4.1 \times 10^{-15}` of the rain in both runs. With no infiltration
0.07 % of the rain crosses the D8 divide on the ground and leaves through
the other sides of the domain.

The whole storm with soil water
-------------------------------

Two runs cover 00:00 UTC on 9 September to 12:00 UTC on 16 September, the
180 hours Woolridge (2019) modelled: 187.3 mm of AORC rain on the basin.
The creek carried 1.14 m\ :sup:`3`/s at the start. Both keep Green-Ampt
and add a soil layer:

- Its capacity is the drainable water of SSURGO: the porosity less the
  water at 1/3 bar, times the depth to a restrictive layer; basin mean
  117.8 mm. It starts empty. These are not fitted.
- Percolation 2 mm/h, return time 240 h, deep fraction 0: values that a
  screen of the two stores, without a FLUME run, scored second of 18
  combinations against this record (``screen_soil_water.py``; NSE 0.756).
  The screen leaves out water that soaks in again, and its score did not
  carry over to FLUME (the ``column`` row below).
- ``lateral`` adds a transmissivity of 1 m\ :sup:`2`/h: one value, chosen
  once by judgement (for a soil 1 m deep, a lateral conductivity of
  1 m/h; the soils here average about 0.64 m, which makes it 1.6 m/h).

.. figure:: figures/bear_creek_storm.png
   :alt: Above, the hourly rain on the basin over 180 hours. Below, the
         observed discharge at the gauge and the discharge of the two
         runs: near zero with the column model; with lateral flow no flow
         until 106 hours, when the observed flow is already 36 cubic
         metres per second, then a peak of 55 at 110.5 hours against the
         observed 38 at 108.5 hours, and three later rises close to the
         observed ones.
   :width: 100%

   Above: the rain on the basin, 187.3 mm in 180 hours. Below: the
   discharge at USGS gauge 06710385, observed and less its starting 1.1
   m\ :sup:`3`/s, and of the two runs (mean over 900 s).

.. list-table::
   :header-rows: 1
   :widths: 20 12 12 16 12 12 12

   * - Run
     - Infiltrated, mm
     - Kept by the soil, mm
     - Volume at the gauge, m\ :sup:`3`
     - Peak, m\ :sup:`3`/s
     - Peak at, h
     - NSE of the event flow
   * - ``column``
     - 218.8
     - 184.0
     - 16270
     - 1.10
     - 166.50
     - -1.47
   * - ``lateral``
     - 214.0
     - 152.9
     - 6502807
     - 54.6
     - 110.50
     - 0.52
   * - Observed, less the starting flow
     -
     -
     - 9462744
     - **37.1**
     - **108.50**
     -

The infiltrated depth is gross (water that returns and soaks in again
counts each time); the soil keeps that depth less the returned depth.

With ``column`` the lower store returns 34.8 mm, each cell to its own
surface. On the slopes the soil layer has room again, and the water soaks
back in: 0.06 mm reaches the gauge. With ``lateral`` the layers hand water
down the slope, those of the hollows and valley floors fill, and full
layers return the excess: 24.5 mm passes the gauge, 13 % of the rain, and
the record has 35.6 mm, 19 %. The peak is 2 hours after the observed one
and 47 % above the observed event peak, and the three later rises come at
about the right times.

The ``lateral`` run misses the rise of the creek. It has no flow at the
gauge before 106 h; the creek carried about 10 m\ :sup:`3`/s from 78 to
96 h and had reached 36.5 m\ :sup:`3`/s by 106 h. The run then arrives as
a front, from 0 to 22.5 m\ :sup:`3`/s in one hour. By 106 h the soil had
returned 18.4 mm and 13.4 mm was on the ground, on its way: the channels
start dry, the Manning values are those of overland flow, and the cells
are 30 m. Its recessions are faster than the record's, and 9.9 mm is
still on the ground at the end, which is part of the volume bias.

The checkpoints of the run show where that water was, and it is the
prepared case that holds it, not the soil model. The 30 m bed has
depressions: filling it to its spill levels takes 5.0 mm over the basin.
One is on the main stem about 3 km above the gauge, with 247 of the
266 km\ :sup:`2` behind it, up to 9.4 m deep and 267000 m\ :sup:`3`. It
was 38 % full at 100.5 h and full at 110.3 h, so the front at 106 h is
this pool spilling; what the barrier is was not checked. At the end 4.9 mm
sits below the spill levels. The Manning file comes from land cover alone,
so the creek has the value of the forest floor (median 0.40 on the main
stem) and flows at a median of 0.19 to 0.27 m/s, more than a day over its
32 km. The run of the next section changes both.

This is one fit on one storm at one gauge and one grid, not a validation.
The values were chosen with the record in hand and the transmissivity was
run once; other values may fit as well or better, and no run was made at
another cell size (the scheme of ``lateral`` is of first order and its
seepage faces are one cell wide). The capacity rests on the porosity from
the bulk density; with SSURGO's own water content at saturation it would
be about 0.6 of the 117.8 mm. Woolridge (2019) reports a Nash-Sutcliffe
coefficient of 0.83 for this storm at the Colorado DWR gauge Bear Creek at
Evergreen with HEC-HMS soil moisture accounting calibrated per basin and
other rain, and finds subsurface stormflow the dominant mechanism. The
runs here are consistent with that: in FLUME the water that passed through
the soil reached the creek only with ``lateral``. The water-balance
residual is at most :math:`7.0 \times 10^{-15}` of the rain on the run
domain in both runs.

The storm with streams cut and a channel Manning value
------------------------------------------------------

One more run, ``lateral_streams``, repeats ``lateral`` with the same soil
values on a case prepared with the stream options of
``prepare_rasters.py`` (:ref:`sec:Preprocessing`), which are off by
default:

- ``--stream-area 5``: the stream cells are those that at least
  5 km\ :sup:`2` drain through, 3844 cells of the basin (1.3 %).
- ``--breach-streams``: going down each stream, a cell above the lowest
  cell upstream of it is lowered to that level. 783 cells change, by up to
  9.37 m. The basin and the outlet cell stay the same.
- ``--stream-manning 0.08``: the stream cells take 0.08 in place of the
  value of their land cover (median 0.40). Jarrett (1985), Eq. 6, from 21
  stream sites in Colorado, gives
  :math:`n = 0.39\, S^{0.38} R^{-0.16}` with the friction slope
  :math:`S` and the hydraulic radius :math:`R` in feet, for slopes of
  0.002 to 0.04 and :math:`R` of 0.5 to 7 ft, with a standard error of
  28 %. The main stem below 50 km\ :sup:`2` of drainage falls 0.0206 over
  28 km; with :math:`R` = 2 ft the equation gives 0.080.

The three values were set before the run, from the bed and the equation.
The run was made once and no value was changed after it.

.. figure:: figures/bear_creek_storm_streams.png
   :alt: Above, the hourly rain on the basin over 180 hours. Below, the
         observed discharge at the gauge and two runs. The run with the
         stream options has flow from 63 hours, about 3 cubic metres per
         second until 100 hours, then a peak of 82 at 104.5 hours against
         the observed 38 at 108.5 hours, and two later rises higher and
         earlier than the observed ones. The run without them has no flow
         until 106 hours and a peak of 55 at 110.5 hours.
   :width: 100%

   The discharge at the gauge with (``lateral_streams``) and without
   (``lateral``) the stream options, and the record.

.. list-table::
   :header-rows: 1
   :widths: 20 14 10 10 10 10 12 12

   * - Run
     - Volume at the gauge, m\ :sup:`3`
     - Peak, m\ :sup:`3`/s
     - Peak at, h
     - NSE of the event flow
     - Volume bias
     - First hour above 1 m\ :sup:`3`/s
     - On the ground at the end, mm
   * - ``lateral``
     - 6502807
     - 54.6
     - 110.50
     - 0.516
     - -0.314
     - 106.0
     - 9.9
   * - ``lateral_streams``
     - 7782876
     - 82.0
     - 104.50
     - 0.533
     - -0.178
     - 62.8
     - 5.1
   * - Observed, less the starting flow
     - 9462744
     - **37.1**
     - **108.50**
     -
     -
     - 31.3
     -

The early flow and the volume move toward the record. The pool on the
main stem is gone and with it the front at 106 h: flow passes the gauge
from 63 h, about 3 m\ :sup:`3`/s from 70 to 96 h (the record: about 10),
and 7.5 mm has passed by the time of the observed peak (``lateral``:
1.0 mm; the record: 9.8 mm). The volume is 0.82 of the record's
(``lateral``: 0.69), and 5.1 mm is on the ground at the end.

The peak moves away from it. It is 82.0 m\ :sup:`3`/s, 2.2 times the
observed event peak, and 4 hours early (``lateral``: 1.47 times, 2 hours
late). The flow rises by 36 m\ :sup:`3`/s in one hour, and the record's
fastest hour is 4.8 m\ :sup:`3`/s. The two later rises are also higher
and earlier, and the recessions are still faster than the record's. The
efficiency moves from 0.516 to 0.533: the gain before the peak is offset
by the higher peak.

The soil part of the two runs is the same (61.0 mm returned, 26.7 mm
soaked in again), so the difference is the path on the surface. The
options remove an artefact of the prepared bed; the run suggests that the
peak of ``lateral`` was held down and delayed by that artefact, and that
with the creek open the return of soil water after the burst of 97 to
100 h arrives too fast. What would slow it was not tried, and no second
run was made.

The limits of this run: it is one run. The stream area and the breach are
judgements. 0.08 is one value for every stream cell, 20 to 28 % below the
equation on the steeper streams of 5 to 50 km\ :sup:`2` (slope near
0.037), and it is a value for a 30 m cell, not a calibrated channel
value: a creek a few metres wide is spread over the cell, and the path
through the four faces is up to 41 % longer than the stream line. The
breach cuts through whatever made the depression, a real pond or dam
included, and what the barrier on the main stem is was not checked.

We thank R. D. Jarrett and the U.S. Geological Survey for the roughness
report.

The storm with SSURGO's conductivity
------------------------------------

In the runs above the Green-Ampt conductivity of each soil component is
that of its texture class (basin mean 8.41 mm/h). In ``lateral``, 2.4 mm
of the 35.8 mm of rain between 88.4 and 100.5 h ran off soil that was not
full, because the rain beat that rate. Measurements on unburned forest
soil of the Front Range are far higher: 81.9 to 487 mm/h on 11 plots at
Sugarloaf, about 40 km north, with a geometric mean of 279 (Ebel et al.
2016, and its data release); 120 ± 130 mm/h on granitic soil under
ponderosa pine (Martin and Moody 2001); above 100 mm/h for long-unburned
conifer forest (Ebel et al. 2022). The simulation of the unburned slope
at Sugarloaf in this storm gave no surface runoff.

``prepare_bear_creek.py --conductivity ssurgo`` (off by default) takes,
for each soil component, SSURGO's saturated hydraulic conductivity of the
horizon the component is read at:

.. math::

   K_c = 3.6\, k_{\mathrm{sat}}, \qquad
   K = \frac{\sum_c p_c K_c}{\sum_c p_c}

with :math:`k_{\mathrm{sat}}` the ``chorizon.ksat_r`` of the horizon in
µm/s, :math:`K_c` the conductivity of component :math:`c` in mm/h
(0 for rock and for a component with no horizon), :math:`p_c` its
percentage of the map unit and :math:`K` the conductivity of the map
unit. The suction, the porosity and the deficit do not change. The basin
mean is 76.96 mm/h (median 76.19); the soil components have 10.15 to
360 mm/h. The value is the survey's representative value, the middle of
a permeability class, not a field measurement: 89 % of the soil area of
the basin has one of three values, each standing for a threefold range.
The measurements support their order, not the values.

One run, ``lateral_ksat``, repeats ``lateral_streams`` on that case, with
the same deck, stream options and soil-layer values. It was made once and
no value was changed after it.

.. figure:: figures/bear_creek_storm_ksat.png
   :alt: Above, the hourly rain on the basin over 180 hours. Below, the
         observed discharge at the gauge and three runs. The run with
         SSURGO's conductivity has flow from 79 hours, rises with the
         record to 32 cubic metres per second at 108.75 hours against the
         observed 38 at 108.5 hours, follows the second rise at 120
         hours, falls below the record between 125 and 160 hours, and
         reaches 43 at 166 hours where the record has 35 at 172 hours.
         The run with the stream options alone peaks at 82 at 104.5
         hours, and the run without them at 55 at 110.5 hours.
   :width: 100%

   The discharge at the gauge with SSURGO's conductivity
   (``lateral_ksat``), with the stream options alone
   (``lateral_streams``) and without them (``lateral``), and the record.

.. list-table::
   :header-rows: 1
   :widths: 18 13 10 9 10 9 10 10 11

   * - Run
     - Volume at the gauge, m\ :sup:`3`
     - Peak of the main rise, m\ :sup:`3`/s
     - at, h
     - Highest flow, m\ :sup:`3`/s
     - at, h
     - NSE of the event flow
     - Volume bias
     - First hour above 1 m\ :sup:`3`/s
   * - ``lateral``
     - 6502807
     - 54.6
     - 110.50
     - 54.6
     - 110.50
     - 0.516
     - -0.314
     - 106.0
   * - ``lateral_streams``
     - 7782876
     - 82.0
     - 104.50
     - 82.0
     - 104.50
     - 0.533
     - -0.178
     - 62.8
   * - ``lateral_ksat``
     - 6781940
     - 32.2
     - 108.75
     - 42.6
     - 166.00
     - 0.773
     - -0.284
     - 79.0
   * - record, less 1.14 m\ :sup:`3`/s
     - 9462744
     - 37.1
     - 108.50
     - 37.1
     - 108.50
     -
     -
     -

The main rise moves toward the record: 32.2 m\ :sup:`3`/s at 108.75 h,
13 % below the observed event peak and 15 minutes after it, with a
fastest rise of 6.6 m\ :sup:`3`/s in one hour (``lateral_streams``: 36;
the record: 4.8). The second rise is 26.8 m\ :sup:`3`/s at 120.2 h (the
record: 30.0 at 120.0 h). The efficiency is 0.773.

The volume moves away from it: 0.72 of the record's
(``lateral_streams``: 0.82). Flow passes 1 m\ :sup:`3`/s at 79 h, not
63 h, and before the main rise the run has about 4 m\ :sup:`3`/s where
the record has about 10. The last rise is still too high and too early
(42.6 m\ :sup:`3`/s at 166.0 h; the record: 34.0 at 171.8 h) and is now
the highest flow of the run, and the recessions are still faster than
the record's.

With these conductivities almost no rain runs off soil that is not full.
The surface flow comes from the 1.9 % of the basin with no soil, from
full soil layers and from the return of soil water (65.1 mm; 61.0
before), so the hydrograph follows the soil layer, whose values are those
fitted for ``lateral``, and is no longer sensitive to the conductivity
itself. The better peak is one run on one storm and one gauge, not a
calibration.

Woolridge (2019) reports for this storm an efficiency of 0.83, a peak
2.8 m\ :sup:`3`/s under the record and a mean flow 24 % over it; this run
has 0.773, a main peak 4.9 m\ :sup:`3`/s under and a volume 28 % under.
The largest infiltration rates of that study, 40 to 72 mm/h on Bear
Creek, are close to the 77 mm/h mean here. The two are not like for like.
Woolridge used HEC-HMS with sub-basins and a unit hydrograph, calibrated
the soil storage and the groundwater values on this storm, and used SPAS
rain and the Colorado DWR record. Here the soil-layer values were fitted
in ``lateral``, the conductivity was not fitted, the rain is AORC and the
record is the USGS one. The errors differ too: Woolridge reports too much
flow early and after the main peak, this run too little before the main
rise. One storm does not rank the two models.

The values of this run, unchanged, on a neighbouring basin of the same
storm give 4.2 times the recorded volume (:ref:`sec:NorthClearCreek`):
they are a fit for this basin, not general values. They are a fit for the
30 m grid as well: on cells of 60 m (``--coarsen 2``) the same values
give 0.31 of the recorded volume and an efficiency of -0.115, because
the water returned where a soil layer is full halves (15.3 mm against
34.0 mm). With ``flume.soil_water.valley_width = 10`` the two grids give
1.10 (30 m) and 0.98 (60 m) of the recorded volume and efficiencies of
0.733 and 0.832, with the other values not fitted again. A new fit with
the width, made at 60 m, gave 0.824 at 60 m and 0.645 at 30 m and,
like the present values, about half of the recorded volume from 180 to
300 h, so the values stay. That page has the
figure and the tables. No grid finer than 30 m was run.

The limits of this run: one conductivity stands for the whole column
(the litter above it is skipped, and the less permeable bedrock at 35 to
90 cm is in the run only through the capacity and the percolation rate of
the soil layer); the suction is still that of the texture table; rock
outcrop inside a map unit sheds no water, because the map unit's mean,
with rock as 0, is above the rain rate; the rain is hourly, and a
10-minute rate of 40 mm/h, as measured at Sugarloaf, would beat the
conductivity on 32 % of the basin; the measurements quoted are on plots
of a few centimetres outside the basin.

We thank B. A. Ebel, F. K. Rengers, G. E. Tucker, J. A. Moody, D. A.
Martin and the U.S. Geological Survey for the measurements and the data
release, and the USDA NRCS for SSURGO.

Other storms, values unchanged
------------------------------

``--start`` and ``--end`` (UTC) take any dates in place of
``--window``. The rule of ``find_storms.py`` chose the storms:

1. The rise at a time is the discharge less the lowest of the 48 hours
   before. Peaks are taken from the highest rise down, more than 7 days
   apart, over the record from October 1986.
2. The window is the 180 hours from 00:00 UTC four days before the day of
   the peak, that of September 2013.
3. A window is left out past the end of the National Water Model archive
   (1 February 2023), with a gap in the record above 1 hour, or with a
   basin-mean snow water equivalent above 1 mm at its start or end.
4. The next eight in rank below September 2013 are the storms.

Two peaks above them in rank are past the end of the archive: 25 June
2026 (a rise of 35.7 m\ :sup:`3`/s, above the 30.4 of September 2013; the gauge's
record marks it estimated and affected by regulation or diversion) and
22 June 2023 (6.9 m\ :sup:`3`/s). Eight more are left out for snow. The plan also
has the first three storms on cells of 30 m.

The rule and the settings were written down before any of these runs, and
the scores to report before any result was read.

The runs take the values of ``lateral_ksat`` with
``valley_width`` 10 m, on cells of 60 m, on the eight storms of the rule.
Nothing was changed after a run. Volumes are depths over the basin above
the flow at the start; the ratio is given where the record's is above
1 mm. Peaks are above the starting flow.

.. list-table::
   :header-rows: 1
   :widths: 18 8 9 9 10 10 10 9 9 8

   * - Window from
     - Rain, mm
     - Record, mm
     - FLUME, mm
     - Ratio
     - Record peak, m\ :sup:`3`/s
     - FLUME peak, m\ :sup:`3`/s
     - Record, h
     - FLUME, h
     - NSE
   * - 12 June 2015
     - 29.3
     - 3.05
     - 0.00
     - 0.00
     - 5.24
     - 0.00
     - 104.00
     - none
     - -1.26
   * - 1 August 1999
     - 50.4
     - 3.11
     - 1.17
     - 0.38
     - 4.50
     - 2.06
     - 108.25
     - 147.50
     - 0.15
   * - 26 June 1987
     - 39.2
     - 0.83
     - 0.78
     - not given
     - 4.50
     - 1.06
     - 97.00
     - 127.00
     - 0.12
   * - 7 August 1997
     - 20.7
     - -1.14
     - 0.00
     - not given
     - 3.71
     - 0.00
     - 118.25
     - none
     - -1.12
   * - 22 July 1998
     - 54.8
     - 3.30
     - 0.33
     - 0.10
     - 5.07
     - 0.76
     - 103.25
     - 135.25
     - -1.65
   * - 5 July 1990
     - 51.5
     - 2.35
     - 1.04
     - 0.44
     - 4.79
     - 1.78
     - 104.00
     - 126.00
     - -0.39
   * - 12 August 1990
     - 47.5
     - 1.40
     - 0.02
     - 0.02
     - 4.36
     - 0.07
     - 96.00
     - 149.00
     - -0.64
   * - 5 July 2006
     - 69.3
     - 3.74
     - 3.74
     - 1.00
     - 4.67
     - 5.45
     - 125.50
     - 111.50
     - 0.83

.. figure:: figures/bear_creek_storms.png
   :alt: Eight panels of discharge over 180 hours, the record less its
         starting flow and the run. The two agree in July 2006. In the
         other storms the run is lower and later than the record, and
         near zero in June 2015, August 1997 and August 1990.
   :width: 100%

   The event flow of the record and the flow of the run, cells of 60 m.

The first three storms on cells of 30 m, beside those of 60 m:

.. list-table::
   :header-rows: 1
   :widths: 18 9 9 9 9 10 9 9 9 9

   * - Window from
     - FLUME, mm, 60 m
     - 30 m
     - Peak, m\ :sup:`3`/s, 60 m
     - 30 m
     - Record peak, m\ :sup:`3`/s
     - Peak at, h, 60 m
     - 30 m
     - NSE, 60 m
     - 30 m
   * - 12 June 2015
     - 0.00
     - 0.00
     - 0.00
     - 0.01
     - 5.24
     - none
     - 1.00
     - -1.26
     - -1.26
   * - 1 August 1999
     - 1.17
     - 1.44
     - 2.06
     - 2.22
     - 4.50
     - 147.50
     - 142.75
     - 0.15
     - 0.29
   * - 26 June 1987
     - 0.78
     - 0.96
     - 1.06
     - 1.39
     - 4.50
     - 127.00
     - 119.00
     - 0.12
     - 0.08

The finer cells give 1.23 times the water of the coarser ones in the two
storms with flow, and peaks 5 to 8 hours earlier. That does not change the
result: the peaks stay at 0.49 and 0.31 of the record's and come 22 and
more hours after it. The other five storms were not run at 30 m.

With the same settings September 2013 has 187.3 mm of rain, a ratio of
0.98 and an efficiency of 0.83. The values carry over to one storm of the
eight, July 2006, which had the most rain of them. The run is too low in
the others: the peak in all seven, the volume in every one with a ratio.
June 1987 has close to the record's volume, 30 hours late and with 0.24
of its peak. The run of July 2006 is highest at the first of two near
equal peaks of the record, so its 14 hours early is less than it looks.

- The soil layer starts empty in every run. Its room is 101.4 mm in the
  mean (117.8 before ``valley_width`` narrows it in the 13.9 % of cells
  that are valleys), more than the rain of any of these storms. The
  valley cells have 23.6 mm in the mean and fill sooner. That the empty
  start is why the runs are low is likely, not shown; the check below
  bears on it.
- The records of June 1987, July 1990 and August 1990 are hourly, the
  others every 15 minutes. The land cover is that of 2013 in every storm.
- In the five low storms with flow in the run, its peak is 22 to 53 hours
  after the record's. The likely reason is the time to fill the soil
  layer and to pass through it: a half-full start cuts 32 hours to 9 in
  July 1998.
- In June 2015 a daily cycle of 1 to 3 m\ :sup:`3`/s, as of snowmelt, lies under a
  high flow (9.6 m\ :sup:`3`/s at the start), though the basin mean of the snow was
  0.4 mm, below the 1 mm of the rule. FLUME has no snow, so the volume is
  not a fair test. The highest peak follows 9 mm of rain in 6 hours, and
  the run has no flow for it.
- In August 1997 the creek was falling from earlier rain, so the record's
  volume above its starting flow is negative.

The starting water of the soil layer matters. This is a check outside the scored set,
asked for after the first five results: the layer half full at the start
(50.7 mm in the mean, 58.9 before the valley width;
``prepare_bear_creek.py --initial-saturation 0.5``), all else
unchanged.

.. list-table::
   :header-rows: 1
   :widths: 20 10 10 12 12 12 12 12

   * - Window from
     - Ratio, empty
     - Ratio, half full
     - Peak, empty, m\ :sup:`3`/s
     - Peak, half full, m\ :sup:`3`/s
     - Record peak, m\ :sup:`3`/s
     - NSE, empty
     - NSE, half full
   * - 12 June 2015
     - 0.00
     - 1.39
     - 0.00
     - 3.55
     - 5.24
     - -1.26
     - -0.76
   * - 22 July 1998
     - 0.10
     - 2.39
     - 0.76
     - 6.81
     - 5.07
     - -1.65
     - -5.39
   * - 9 September 2013
     - 0.98
     - 1.55
     - 49.0
     - 76.8
     - 37.1
     - 0.83
     - -0.07

Against the event flow, half full gives too much volume in all three. A
half-full layer also drains slowly, and so stands in for part of the flow
the creek already carried, which the event flow leaves out. Against the
whole flow of the record the ratios are 0.16 (June 2015), 1.16 (July
1998) and 1.44 (September 2013): June 2015 is below the whole flow, and
the other two are above it on both measures. The values were fitted to
September 2013 with an empty start. July 1998 needs a
wetter start than September 2013, and the flow at the start (1.4 and 1.1
m\ :sup:`3`/s) hardly tells the two apart. In July 1998 the half-full run stays
at 4 to 5 m\ :sup:`3`/s for about two days while the record's flow above its start
falls below 1: a wetter start raises the volume and does not give the
short rises of the record.

**Ninety days before the storm.** One storm, 1 August 1999, was also run
with the 90 days before it (3 May to 8 August 1999, cells of 60 m, stores
empty on 3 May), so that the model makes its own starting water. The
evaporation is one rate, 0.184 mm/h, from surface water and the soil layer
(``depletion_fraction = 1``), and none in the 7.5 days of the storm window. The
run was made twice: with the water of the lower store returned to its own
cell, and handed to the stream cells of its slope
(``flume.soil_water.stream_file``, :ref:`sec:SoilStream`; stream cells drain
at least 5 km\ :sup:`2`).
The rules were fixed before the runs, and no value was changed after them.

.. list-table::
   :header-rows: 1
   :widths: 40 14 23 23

   * -
     - Gauge
     - Returned to its own cell
     - Handed to the streams
   * - Mean flow, 90 days, m\ :sup:`3`/s
     - 4.28
     - 0.00
     - 1.37
   * - Water past the gauge, 90 days, mm
     - 125.1
     - 0.01
     - 40.0
   * - Daily NSE, 90 days
     -
     - -3.58
     - -1.74
   * - Flow at the start of the window, m\ :sup:`3`/s
     - 3.28
     - 0.32
     - 9.28
   * - Volume ratio, storm window, whole flow
     -
     - 1.06
     - 3.01
   * - Peak ratio, storm window, whole flow
     -
     - 1.59
     - 2.45
   * - Hour of the peak
     - 108.2
     - 112.5
     - 130.5
   * - NSE, storm window, whole flow
     -
     - -0.84
     - -34.55
   * - NSE, storm window, event flow
     -
     - -5.92
     - -63.14

With the streams the creek has water from the end of May on and rises after the rain
of late May and June. It passes 0.32 of the gauge's water in the 90 days, and
almost none before 27 May, when the gauge has already risen from about 3 to
12 m\ :sup:`3`/s. Without them almost no
water reaches the gauge: of 236.6 mm of rain, 71.2 mm evaporates from surface
water and 104.6 mm from the soil layer. With them the surface loses 13.8 mm
and the soil layer 122.1 mm.

The storm fits worse. The last five days of July have 67 mm of rain; the run
goes from 1.5 to 7.5 m\ :sup:`3`/s, the gauge from 1.8 to 3.5. The run then has three
times the gauge's water in the window. The volume ratio of 1.06 without the
streams is not a better model of the creek: that run has the storm's water
and almost none of the flow before it.

- One storm and one grid, with the soil values fitted to September 2013. The
  return time of 240 h was not fitted to a dry spell: from 19 June to 7 July
  the run falls from 3.2 to 0.4 m\ :sup:`3`/s, the gauge from 5.6 to 3.1.
- FLUME has no snow, and the stores were empty on 3 May. Either may be behind
  the missing water of May; neither was tested.
- The slopes were numbered on the bed with the streams cut in, those of
  ``prepare_bear_creek.py --stream-slopes`` on the bed before the cuts: the
  stream cells are the same, and 368 of the 73741 cells with a slope drain to
  another one.
- The run with the streams took 3463030 steps, about 4.3 hours on 4 processes.

The daily flow is the record of USGS gauge 06710385. The evaporation rate is
the basin mean of gridMET's daily grass reference evapotranspiration
(Abatzoglou, 2013) over the 90 days. We thank the U.S. Geological Survey
and John Abatzoglou for these data. Neither is in the repository.

**Values from dry weather.** In the runs above the lower store empties in
240 h, a value fitted to one storm, and loses nothing. Here its return time
and its deep fraction come from the flow of the gauge in dry weather
(``fit_dry_weather.py``), with the years of the nine storms left out. No storm
enters the fit. The rules were written down before the fit, and no value was
changed after a run; the stream cells were
sealed after the first storm (below).

.. list-table::
   :header-rows: 1
   :widths: 24 25 25 25

   * - Value
     - Before
     - From dry weather
     - Spread
   * - ``return_time``, h
     - 240
     - 1604
     - 1100 to 1994 (5 to 95 %, years resampled)
   * - ``deep_fraction``
     - 0
     - 0.9116
     - 0.72 to 1.07 with those return times

The return time is that of 36 dry spells (451 days in 21 years, July to
October). It is 1070 h for the spells that start high and 1994 h for those
that start low, 836 h in July and August and 1989 h in September and October:
one linear store is a rough fit. With a deep fraction of 0 the stores
would give 1.72 times the water of the gauge.

The deep fraction is not well determined: "about 0.9, and not to be told apart
from the return time" is all the record gives. Of the 811 mm that passed the gauge in
the 22 seasons, 667 mm is the water of the flow on 1 July and 87 mm runoff from cells
with no soil, so the fit rests on the 57 mm left, against 637 mm that leaves
the lower store. Other choices, each changed alone, give:

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - Choice
     - Deep fraction
   * - as fitted
     - 0.91
   * - start on 15 June, on 15 July, not 1 July
     - 0.98, 0.84
   * - percolation 0.5, 10 mm/h, not 2
     - 0.84, 0.94
   * - evaporation times 0.5, 1.5
     - 0.99, 0.76
   * - rain times 0.9, 1.1
     - 0.87, 0.94
   * - capacity of the soil layer times 0.5, 2
     - 0.98, 0.80
   * - depletion fraction 0.75, not 1 (evaporation at the full rate until the layer is empty)
     - 0.97
   * - years drawn again, return time fitted again (100 draws, 5 to 95 %)
     - 0.70 to 1.13

A value of 1 or more has no meaning, and the script stops on it. On made-up
records with the real rain and evaporation the fit reads high: 1635 h and 1.01 for a
true 1600 h and 0.9, and 1637 h and 0.35 for 1600 h and 0.3, since a
little water still enters the lower store in the spells. Year by year the water is 0.56 to 1.99
of the gauge's and the daily efficiency -3.20 to 0.75, below 0 in 11 of the
22 years. Six more years (1996, 2000, 2009, 2019 to 2021) are not in the balance: the
flow of 1 July or more than 5 % of the days was not measured. The rules
did not foresee that. The deep fraction takes up
all that the balance lacks (roots below the soil layer, evaporation along the
valley, errors of the rain and of the evaporation). It is not a measured loss
to deep ground.

The lower store hands its water to the stream cells
(``flume.soil_water.stream_file``, :ref:`sec:SoilStream`), and these have no soil layer
(``--seal-streams``): they take no water in. This was added when the
first storm of a set without it was read, and the rule written before any run with it. There the creek soaked in again: in the
first two days of August 1999 about 3 of the 3.9 mm handed to the streams went
back into the ground, where 91 % of it is lost. That set was
stopped after its second storm, with these scores on the whole flow:

.. list-table::
   :header-rows: 1
   :widths: 24 19 19 19 19

   * - Storm
     - Volume ratio, open
     - Sealed
     - NSE, open
     - Sealed
   * - 1 August 1999
     - 0.47
     - 0.87
     - -1.96
     - -0.26
   * - 9 September 2013
     - 0.75
     - 0.88
     - 0.77
     - 0.83

The fit is made on the basin with its soil layer whole. With the stream cells
sealed 4.4 % of the basin has no soil, not 1.9 %; their rain is then runoff, and
the same balance has no deep fraction below 1. The run and the fit differ in this.

*Nine storms.* Cells of 60 m, the other soil values as before. The soil layer
starts with the water of 90 days of rain and evaporation, and the lower store
with what gives the gauge's daily mean flow of the last whole day before the
window, :math:`Q k / (1 - d)` over the basin. So the level of the flow at the start
is taken from the gauge. The store this needs is 94 mm (July 2006) to 2556 mm
(June 2015): a way to set the flow, not water that is there. "Before" is the same storm with 240 h, 0,
no streams, and both stores from the 90 days. All scores are
on the whole flow, the starting flow included.

.. list-table::
   :header-rows: 1
   :widths: 24 9 9 9 9 9 9 9 9

   * - Window from
     - Volume ratio, before
     - Now
     - Peak ratio, before
     - Now
     - Peak at, h, record
     - Now
     - NSE, before
     - Now
   * - 9 September 2013
     - 0.94
     - 0.88
     - 1.33
     - 1.20
     - 108.5
     - 107.2
     - 0.81
     - 0.83
   * - 12 June 2015
     - 0.00
     - 0.81
     - 0.00
     - 0.85
     - 104.0
     - 105.8
     - -94.36
     - -9.57
   * - 1 August 1999
     - 0.43
     - 0.87
     - 0.78
     - 1.12
     - 108.2
     - 113.2
     - -2.53
     - -0.26
   * - 26 June 1987
     - 0.12
     - 1.05
     - 0.16
     - 1.24
     - 97.0
     - 97.0
     - -7.79
     - -1.95
   * - 7 August 1997
     - 0.01
     - 0.75
     - 0.06
     - 0.50
     - 118.2
     - 102.8
     - -47.94
     - -8.71
   * - 22 July 1998
     - 0.07
     - 0.78
     - 0.14
     - 0.65
     - 103.2
     - 112.8
     - -7.43
     - -0.55
   * - 5 July 1990
     - 0.26
     - 0.98
     - 0.37
     - 0.79
     - 104.0
     - 102.0
     - -2.31
     - -0.33
   * - 12 August 1990
     - 0.03
     - 0.84
     - 0.18
     - 0.49
     - 96.0
     - 147.0
     - -5.44
     - -0.20
   * - 5 July 2006
     - 0.86
     - 1.30
     - 1.22
     - 1.54
     - 125.5
     - 109.0
     - 0.69
     - 0.12

- The volume is between 0.75 and 1.30 of the gauge's in all nine storms; before,
  in two. The efficiency rises in eight and falls in July 2006, from 0.69 to
  0.12. It is above 0 in two storms only: the level of the flow is about right, its
  shape within the storm is not.
- On the flow above that at the start, the score of the tables above, seven of the
  nine get worse (August 1999 from 0.02 to -3.08, July 2006 from 0.68 to
  -0.38, June 2015 from -1.26 to -51.46); September 2013 goes from 0.81 to
  0.85 and July 1998 from -1.55 to -0.90. The run's creek
  starts dry and fills over the first days, so that score counts the base flow
  of the run as storm water while it takes the gauge's off.
- September 2013 is the storm the other soil values were fitted to.
- The storms do not test the deep fraction. The starting store is divided by
  1 - d and its outflow multiplied by it, so d acts only on the water that enters
  during the storm. The better volumes come for a large part from the gauge's flow
  at the start. The values, the start and the sealed streams were changed together and
  not told apart.

*Beside two simple references.* The National Water Model (NOAA,
retrospective v3.0, reach 188199, hourly) covers the same storms. It
is run for the whole country, is not fitted to this gauge here and does not use its flow in the
retrospective, while the runs here start from the gauge. For a closer
comparison its flow is also moved by a constant so that it equals the gauge at
the start (values below 0 set to 0). "Constant" is the gauge's first value held
for the whole window. Efficiencies on the whole flow:

.. list-table::
   :header-rows: 1
   :widths: 24 9 9 9 9 9 9 9 9

   * - Window from
     - FLUME
     - NWM
     - NWM, moved
     - Constant
     - Volume ratio, FLUME
     - NWM
     - NWM, moved
     - Constant
   * - 9 September 2013
     - 0.83
     - -1.07
     - -1.01
     - -1.48
     - 0.88
     - 0.18
     - 0.20
     - 0.07
   * - 12 June 2015
     - -9.57
     - -49.08
     - -1.54
     - -1.26
     - 0.81
     - 0.28
     - 0.87
     - 0.88
   * - 1 August 1999
     - -0.26
     - -2.31
     - -0.61
     - -0.66
     - 0.87
     - 0.47
     - 0.72
     - 0.72
   * - 26 June 1987
     - -1.95
     - -1.65
     - -0.31
     - -0.11
     - 1.05
     - 0.60
     - 0.84
     - 0.89
   * - 7 August 1997
     - -8.71
     - -15.25
     - -1.04
     - -1.12
     - 0.75
     - 0.44
     - 1.15
     - 1.15
   * - 22 July 1998
     - -0.55
     - -1.07
     - -2.00
     - -1.97
     - 0.78
     - 0.64
     - 0.51
     - 0.52
   * - 5 July 1990
     - -0.33
     - -0.95
     - -0.89
     - -0.90
     - 0.98
     - 0.51
     - 0.52
     - 0.52
   * - 12 August 1990
     - -0.20
     - -1.47
     - -0.69
     - -0.68
     - 0.84
     - 0.50
     - 0.66
     - 0.66
   * - 5 July 2006
     - 0.12
     - -0.84
     - -1.08
     - -0.99
     - 1.30
     - 0.35
     - 0.26
     - 0.29

The runs start from the gauge and use values fitted to this basin. How much of
the difference to the national model each explains was not tested: moving
the start raises that model's score in seven storms and lowers it in July 1998 and July 2006.
As it is, it scores above FLUME in June 1987. Against the moved flow and against the
constant one the runs score higher in the same six storms and lower in the
same three (June 1987, August 1997, June 2015), where the constant flow has 0.88 to
1.15 of the gauge's water. A national model and a
run of one basin with its gauge at hand answer different questions; the table
does not rank them.

*Ninety days before the storm, again.* The run from 3 May 1999 with empty
stores and nothing taken from the gauge, now with these values and sealed streams:

.. list-table::
   :header-rows: 1
   :widths: 24 25 25 25

   * -
     - Gauge
     - 240 h, 0, streams
     - 1604 h, 0.9116, sealed streams
   * - Mean flow, 90 days, m\ :sup:`3`/s
     - 4.28
     - 1.37
     - 0.11
   * - Water past the gauge, 90 days, mm
     - 125.1
     - 40.0
     - 3.2
   * - Daily NSE, 90 days
     -
     - -1.74
     - -3.31
   * - Flow at the start of the window, m\ :sup:`3`/s
     - 3.28
     - 9.28
     - 3.09
   * - Volume ratio, storm window, whole flow
     -
     - 3.01
     - 0.73
   * - Peak ratio, storm window, whole flow
     -
     - 2.45
     - 0.94
   * - Hour of the peak
     - 108.2
     - 130.5
     - 114.2
   * - NSE, storm window, whole flow
     -
     - -34.55
     - -0.18
   * - NSE, storm window, event flow
     -
     - -63.14
     - -1.22

- The creek is nearly dry for the 90 days: 0.03 of the gauge's water. That was
  expected before the run, since the stores start empty and the lower one
  loses 91 % of what enters it. The National Water Model has 0.98 of the
  gauge's water and a daily efficiency of 0.60 over the same days.
- The storm itself fits better than before, without the gauge's flow: 0.73 of
  the volume and 0.94 of the peak, 6 hours late. The flow at the start of the
  window is close to the gauge's because 67 mm of rain fell in the five days
  before it. One storm does not show that a dry creek does not matter.
- So a run with these values needs the gauge's flow at its start. A long
  run without it needs more: a longer start, a lower store in two parts, water that
  evaporates from it, and snow. None is in this case.

*Limits.* One gauge and one grid. The rain and the evaporation of the fit are
daily gridMET values, those of the storms AORC. Sealed streams assume that the
creek gains water everywhere; on a reach that loses water to the ground they
would be wrong. The channels start dry in every run. The nine storm runs took 21 to
48 minutes on 4 processes, June 2015 44, and the 90 days 4 hours.

The daily flows and the gridMET data of the fit are those acknowledged above.

We thank the U.S. Geological Survey for the record and the NOAA Office of
Water Prediction for AORC and the National Water Model.

.. _sec:BearCreekWarmUp:

A warm-up of two years
----------------------

The run above starts on 3 May 1999 with empty stores, while the lower one
takes 1604 h (67 days) to empty by a factor e. Here both start with the
water of a long warm-up, and nothing else is changed.
``tools/prepare_soil_start.py`` steps them over the AORC rain and gridMET's
daily evaporation of the years before; no flow of the gauge enters. The
rules were written before the warm-up: whole years, and the fewest for which
the runs from empty and from full stores end within 1 mm in every cell. One
year leaves up to 3.37 mm, two years 0.014 mm, so the warm-up is two years
(3 May 1997 to 3 May 1999).

.. list-table::
   :header-rows: 1
   :widths: 40 20 20 20

   * -
     - Gauge
     - Empty stores
     - After two years
   * - Lower store on 3 May, basin mean, mm
     -
     - 0
     - 152.8
   * - Soil layer on 3 May, basin mean, mm
     -
     - 0
     - 23.9
   * - Mean flow, 90 days, m\ :sup:`3`/s
     - 4.28
     - 0.11
     - 0.21
   * - Water past the gauge, 90 days, mm
     - 125.1
     - 3.2
     - 6.1
   * - Daily NSE, 90 days
     -
     - -3.31
     - -3.09
   * - Flow at the start of the window, m\ :sup:`3`/s
     - 3.28
     - 3.09
     - 3.28
   * - Volume ratio, storm window, whole flow
     -
     - 0.73
     - 0.77
   * - Peak ratio, storm window, whole flow
     -
     - 0.94
     - 0.97
   * - Hour of the peak
     - 108.2
     - 114.2
     - 114.2
   * - NSE, storm window, whole flow
     -
     - -0.18
     - -0.05
   * - NSE, storm window, event flow
     -
     - -1.22
     - -1.57

- **The creek stays nearly dry.** It passes 6.1 mm in the 90 days, 0.05 of the
  gauge's water, where the run from empty stores passes 3.2 mm. The storm of 1
  August changes little: 0.77 of the volume in place of 0.73. With these
  values a long warm-up alone does not replace the gauge's flow at the start.
- **Where the water of the start goes.** Against the run from empty stores,
  over the whole 97.5 days: 116.9 mm are lost deep, 39.9 are still in the
  lower store, 8.6 evaporate from the soil, and 15.2 return to the surface. Of
  those 15.2 only 3.4 pass the gauge. 6.6 soak in again, 5.9 of them on cells
  beside the stream cells, which keep their soil layer: the water does not
  stay on the stream cells on its way down the 60 m bed. 5.1 evaporate, 4.0 of
  them from the stream cells. These are 60 m wide, so at the full rate they
  evaporate 0.46 m\ :sup:`3`/s, much more than the creek would. The other 2.6 mm of the
  start are not in the run: a valley cell holds its layer in a strip of 10 m
  (``valley_width``).
- **The guess before the run was wrong.** It was about 10 mm more at the
  gauge, all that the lower store returns in 90 days if nothing falls. The
  store returned that much; the losses on the way were not counted.
- Two years of warm-up give the lower store 153 mm, which returns 0.62 m\ :sup:`3`/s to
  the stream cells on 3 May and, with nothing added, 10 mm in 90 days. The
  deep fraction sends the other 91 % of the store out of the basin: a store
  that gave the gauge's water by itself would need about 1900 mm, before any
  loss on the way.
- **One wet month sets the start.** Of the 1479 mm of the two years, 228 fell
  in April 1999. Without that month the stores start with 5.3 and 18.8 mm in
  place of 23.9 and 152.8: it gives 86 % of their water. Without all the
  precipitation from November to April (711 mm) and that of 1 and 2 May (13
  mm) they start with 0.0 and 1.9 mm. These two were looked at after the
  warm-up was made, and no FLUME run was made from them.
- **Snow.** FLUME and the tool take all precipitation as rain on the day it
  falls. What fell as snow in April may have
  reached the soil later (:ref:`sec:BearCreekSnowLoss`). That alone cannot close the gap: if all the 393 mm
  from 1 November 1998 to 2 May 1999 stood in the lower store on 3 May, the
  creek would get at most 26 mm in the 90 days, 0.21 of the gauge's. That is before
  any loss on the way.
- The 1 mm of the rule holds for a lower store of 0 to 412 mm on the first
  day, the range the tool steps. From the 2556 mm that one storm above starts
  with, 12.5 mm would be left after one year and 0.05 mm after two.
- In the two years 671 mm evaporate, 513 mm leave by the deep fraction, and 50
  mm reach the creek from the lower store, all basin means. 69 mm run off,
  nearly all of it from the 4.4 % of cells with no soil layer, the sealed
  streams among them.
- One storm, one grid and one gauge. The warm-up moves no water between cells.
  The run took 4 hours 52 minutes on 4 processes, the warm-up about 2.5 minutes on one.

.. _sec:BearCreekFreeRun:

A deep fraction for runs without a gauge start
----------------------------------------------

The deep fraction of 0.9116 comes from seasons whose lower store is set to the
gauge's flow on 1 July (``fit_dry_weather.py``). A run without a gauge start
has no such moment. With ``--free-run`` the script also steps the two stores
through 1987 to 2022 without a stop, and takes the deep fraction with which the
water of 1 April to 31 October is the gauge's. That gives 0.47: 0.52 from the
even years and 0.42 from the odd ones. The years of the nine storms give no
value to it, 1999 among them, nor does 2000, with less than half of the season
measured. The return time stays 1604 h; the value hardly depends on it (0.46 to
0.47 for 1100 to 1994 h), so the free run says nothing about it. Years drawn
again give 0.41 to 0.53 (5 to 95 %), and April to June alone 0.42, July to
October 0.52.

Each half scored with the value of the other, beside a constant flow (the mean
of the half that gave the value):

.. list-table::
   :header-rows: 1
   :widths: 50 25 25

   * -
     - Even years
     - Odd years
   * - Deep fraction from the other half
     - 0.42
     - 0.52
   * - Yearly volume, mean of abs(ln(model / gauge))
     - 0.325
     - 0.239
   * - the same, constant flow
     - 0.523
     - 0.350
   * - Daily NSE
     - 0.35
     - 0.36
   * - the same, constant flow
     - -0.35
     - -0.12

The 90-day run after the two years of warm-up was made once more with a deep
fraction of 0.47 and nothing else changed. The starting stores are the same,
since the deep fraction acts on the water that leaves the lower store. The rule
for it was written before the run: it helps if the 90-day volume and daily NSE
come nearer the gauge and the storm volume stays within 0.67 to 1.5 times the
gauge's. It does.

.. list-table::
   :header-rows: 1
   :widths: 40 20 20 20

   * -
     - Gauge
     - Deep fraction 0.9116
     - Deep fraction 0.47
   * - Mean flow, 90 days, m\ :sup:`3`/s
     - 4.28
     - 0.21
     - 2.20
   * - Water past the gauge, 90 days, mm
     - 125.1
     - 6.1
     - 64.4
   * - Daily NSE, 90 days
     -
     - -3.09
     - -0.55
   * - Flow at the start of the window, m\ :sup:`3`/s
     - 3.28
     - 3.28
     - 5.38
   * - Volume ratio, storm window, whole flow
     -
     - 0.77
     - 1.27
   * - Peak ratio, storm window, whole flow
     -
     - 0.97
     - 1.33
   * - Hour of the peak
     - 108.2
     - 114.2
     - 112.5
   * - NSE, storm window, whole flow
     -
     - -0.05
     - -0.29

- **The creek keeps flowing.** It passes 64.4 mm in the 90 days, 0.51 of the
  gauge's water, against 0.05. The daily NSE is still below 0: the mean of the
  gauge over the 90 days would score higher.
- **The storm fits worse.** The volume goes from 0.77 to 1.27 times the gauge's
  and the peak from 0.97 to 1.33, and the NSE falls. The excess is in the flow
  the storm starts from, 5.4 against 3.3 m\ :sup:`3`/s. With each flow less its
  own start the rise has about 0.3 of the gauge's volume (0.17 before): too
  little, not too much. The rows of the event flow in the tables above are left
  out here: they set the whole flow of the run against the gauge's flow less
  its start.
- **The largest gap is in late May.** From 23 May to 1 June the gauge has 9.1
  m\ :sup:`3`/s and the run 3.2: 19 of the 61 mm that are missing. Snow melting
  then is a likely part of it and is not in the run
  (:ref:`sec:BearCreekSnowLoss`).
- Over all 97.5 days 80 mm more return to the surface than with 0.9116: 64 mm
  more pass the gauge, 14 more soak in again and 1.6 more evaporate from the
  surface. Before the run 30 to 50 mm were expected at the gauge in 90 days;
  that was too low.
- The two stores of the fit (gridMET rain, from 1987 on) give 64 mm in those 90
  days as well, 4 of them runoff. They lose no water on the way and keep the
  soil of the stream cells, so the match is partly chance.
- **The fit and the run are not quite the same basin.** The fit has a soil
  layer on the stream cells. With them sealed, as in the run, it gives 0.53,
  and the daily NSE of the halves is 0.07 and 0.21 in place of 0.35 and 0.36.
  No run was made with 0.53.
- **Which value to take.** 0.9116 goes with a lower store set to the gauge's
  flow before a storm, 0.47 with stores that start from a long warm-up, for the
  water of a season. For the storm after it this one run fits worse than with
  0.9116. The nine storms were not run again with 0.47.
- **Why the two differ.** It is not the season: on the same days of July to
  October, in the same 22 years, the free run needs 0.51. There the gauge's
  flow of 1 July, falling with 1604 h, gives 668 of the 811 mm at the gauge, so
  little is left for the seasons' own recharge; the free store gives 415 mm on
  those days from the water it held before. Water of the spring still in the
  creek, or a return time too long for July (836 h in July and August), may be
  behind it. Which one was not shown.
- **Dry and wet years.** The free run gives 2.3 to 2.5 times the gauge's water
  in the driest years (2002, 2018, 2020) and 0.5 to 0.8 times it in the wettest
  (1995, 1998, 1999, 2007, 2015). One fraction for all years does not fit
  either end. The seven storm years, which give no value, have 0.69 of their
  water with it; fitted alone they would need 0.20.
- With a deep fraction of 0.47 the bound on snow above (26 mm at 0.9116, if all
  the precipitation of November to 2 May stood in the lower store) becomes
  about 155 mm. 60 of these are in the run already, from the store it starts
  with. The other 95 are more than the 61 missing, so this bound no longer
  rules snow out. Melt that runs off without soaking in is not in it.
- One basin, one grid and one 90-day run; the value is a fit to this gauge. The
  fit has no snow either, so it takes up that error. The run took 5 hours 56
  minutes on 4 processes.

Three changes of the model were tried on the same record before this, each
against a rule written first, two to take the place of the fixed loss and one
to change the store it acts on. None passed, and none is in the tools or the
solver. The scores are for the free run on the years left out of the value, the
odd and then the even ones; they keep the year 2000, so the present model has
0.36 and 0.34 here:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * -
     - Result
   * - Water held for roots below the soil layer (FAO-56, Eq. 84; the size from SSURGO)
     - fails: daily NSE -1.83 and 0.19; over all years 93 % of the rain evaporates, 6 % passes the roots, and the deep fraction that closes the volume is below 0 (-2.1)
   * - A lower store that drains faster when full (Kirchner 2009)
     - fails: daily NSE 0.26 and -0.10; its exponent is not determined (2.1, with 5 to 95 % at 0.5 to 2.35)
   * - Evaporation left over from the soil layer drawn from that store
     - fails: daily NSE -3.4 and -2.5

For the second, the method for the exponent was changed after a first look at
the record (the averaging of Kirchner's section 5 gives no usable line there)
and before any score was seen. With that store the two deep fractions come
closer, 0.56 and 0.45, but not in the fit of the even years.

Kirchner, J. W. (2009), Catchments as simple dynamical systems, Water Resources
Research 45, W02429, doi 10.1029/2008WR006912. Allen, R. G., et al. (1998),
Crop evapotranspiration, FAO Irrigation and Drainage Paper 56. We thank the
NRCS for the available water storage of SSURGO, the U.S. Geological Survey for
the record and the Climatology Lab for gridMET.

.. _sec:BearCreekSnowLoss:

Snow and a loss of a fixed amount: tried, not in FLUME
------------------------------------------------------

Two causes of the missing water were named above and not looked at: snow, and
one loss fraction for dry and wet years alike. Both were tried on the long
records of this creek and of North Clear Creek, outside FLUME, with
``compare_snow_and_loss.py``. **Neither is in FLUME or its tools:** no form met
the rules written for it on both creeks. The rules were written before the
results they judge; rows that were not part of a rule are named.

**Snow alone.** Precipitation of a day at or below 1.5 °C is snow, and the snow
melts by a fixed amount for each degree above 0 °C (NEH 630, Eq. 11-5; typical
values are 1.6 to 6.0 mm/°C/day, and 2.74 where nothing else is known). Driven
by gridMET, the store was held against the daily snow water of three SNOTEL
stations, water years 1999 to 2022. To pass at Echo Lake, inside the basin, each
half of the years, with the factor of the other half, needed an NSE of 0.7, a
mean peak within 25 % and a median error of the day the snow is gone of 10 days
at most. With 2.74 it fails and with 1.6, fitted there between 1.6 and 6.0, it
passes. The other two stations gave no value to it:

.. list-table::
   :header-rows: 1

   * - SNOTEL station
     - Melt factor, mm/°C/day
     - NSE, even and odd years
     - Mean peak over the measured
     - Error of the day the snow is gone, median size, days
   * - Echo Lake, 3249 m
     - 2.74
     - 0.48, 0.44
     - 0.95, 0.82
     - 12, 12
   * - Echo Lake
     - **1.6**
     - **0.75, 0.77**
     - 1.06, 0.93
     - 3, 7
   * - Jackwhacker Gulch, 3362 m
     - 1.6
     - 0.89, 0.91
     - 1.09, 0.98
     - 8, 10
   * - Michigan Creek, 3261 m
     - 1.6
     - 0.88, 0.83
     - 0.89, 0.81
     - 4, 3

Jackwhacker Gulch by itself gives 1.8 and 2.1. Its water years 2008 and 2009 are
left out: 59 and 228 days have no temperature there, and others are as low as
-58 °C. That was decided after a first run on the stations' own weather and
before any with gridMET. With them the snow is gone 11 days off in its odd
years, over the 10 days, and the NSE is 0.86 and 0.90.

**Three laws for the loss.** ``share`` is FLUME's: a part :math:`d` of what
leaves the lower store. ``amount`` takes the first :math:`L` mm of each day from
the outflow of each cell. ``leak`` takes :math:`L` from the store itself while
it holds water, :math:`dG/dt = R - G/k - L`, with :math:`G` the water held,
:math:`R` the recharge and :math:`k` = 1604 h. Each has one number, found as the
deep fraction of the free run is: the water of 1 April to 31 October is the
gauge's. The stores are those of the free run, but each cell takes the weather
of its nearest gridMET point instead of the mean of the points, which makes the
share 0.48 instead of 0.47. With snow the temperature goes by bands of 200 m of
height.

**Evaporation under snow matters as much as the snow.** With "snow" in the
tables no soil water evaporates on a day that ends with snow on the ground; with
"snow, evaporation on" it evaporates as if there were none. The truth is likely
between the two. The first was the trial. The share was also to be run with the
second and reported; ``amount`` and ``leak`` with it were run after all other
results were known, at the suggestion of a review, and decide nothing.

Bear Creek, 27 years: 1988 to 2022 without the storm years and 2000, which has
too few measured days. The halves are scored with the value of the other half,
the seven storm years with that of the 27 (the eighth, 1987, warms the stores
up). The yearly error is the mean of abs(ln(model / gauge)), and its change is
from FLUME's law without snow, the first row:

.. list-table::
   :header-rows: 1

   * - Snow
     - Law
     - Value from all years
     - Yearly error, even and odd years
     - Change over all years (5 to 95 %)
     - Yearly error, storm years
     - Daily NSE, even and odd years
     - Water over the gauge's, driest, middle and wettest third
   * - no
     - share (FLUME)
     - 0.48
     - 0.325, 0.243
     -
     - 0.385
     - 0.34, 0.34
     - 1.45, 1.09, 0.78
   * - no
     - amount
     - 0.34 mm a day
     - 0.203, 0.232
     - -0.069 (-0.146 to -0.002)
     - 0.186
     - 0.39, 0.47
     - 1.21, 1.10, 0.86
   * - no
     - leak
     - 0.36 mm a day
     - 0.224, 0.241
     - -0.053 (-0.118 to +0.007)
     - 0.202
     - 0.38, 0.45
     - 1.23, 1.10, 0.85
   * - snow
     - share
     - 0.74
     - 0.371, 0.233
     - +0.019 (-0.019 to +0.059)
     - 0.491
     - 0.41, 0.35
     - 1.54, 1.06, 0.76
   * - snow
     - amount
     - 1.38 mm a day
     - 0.259, 0.172
     - -0.068 (-0.162 to +0.023)
     - 0.319
     - 0.16, 0.43
     - 1.35, 0.98, 0.88
   * - snow
     - leak
     - 2.09 mm a day
     - 0.277, 0.175
     - -0.057 (-0.137 to +0.020)
     - 0.347
     - 0.14, 0.51
     - 1.41, 0.98, 0.86
   * - snow, evaporation on
     - share
     - 0.57
     - 0.341, 0.213
     - -0.006 (-0.037 to +0.025)
     - 0.431
     - 0.41, 0.37
     - 1.49, 1.05, 0.78
   * - snow, evaporation on
     - amount
     - 0.52 mm a day
     - 0.191, 0.142
     - -0.118 (-0.203 to -0.039)
     - 0.225
     - 0.43, 0.51
     - 1.27, 1.01, 0.89
   * - snow, evaporation on
     - leak
     - 0.72 mm a day
     - 0.245, 0.145
     - -0.089 (-0.162 to -0.017)
     - 0.258
     - 0.42, 0.56
     - 1.35, 1.00, 0.87

- **Snow with FLUME's law fails its rule.** The daily NSE had to rise in both
  halves, as it does, with the yearly error at most 5 % higher in either; in the
  even years it is 14 % higher. With evaporation on it is 4.9 % higher there,
  just inside. Over the 27 years both changes are within the noise.
- **Where the water goes.** Without evaporation under snow more water reaches
  the lower store, and the share has to take it away again: 0.74 in place of
  0.48. That is a deep loss of about 270 mm a year, 44 % of the precipitation,
  which is hard to believe. It more likely stands in for evaporation, or for
  snow lost to the air, that the columns do not have.
- **The spring of 1999.** In the 90 days from 1 May the gauge has 125 mm and the
  stores 63 without snow, 102 with snow and the share left at 0.484, and 55 with
  the share fitted again. So snow can supply much of what is missing there, but
  with that share the other years get 1.86 times their water.
- **Without snow a fixed amount nearly passes.** Against the share with the same
  snow, the yearly error had to fall by 10 % in both halves, the daily NSE not
  to fall, the error of the storm years not to rise, and the range of the change
  to lie below 0. ``amount`` misses the first: 4 % in the odd years. ``leak``
  misses that and the range.
- **With snow the answer turns on the evaporation.** Without it under snow,
  ``amount`` and ``leak`` fail on the daily NSE of the even years. With it both
  meet every line of this rule.

**The second creek.** ``amount`` without snow was then tried on North Clear
Creek, fitted there. This rule was written after the result on Bear Creek and
leaves out the 10 %, the one line ``amount`` had missed there, so Bear Creek
would have passed it. All 31 years, 1995 to 2025, are in the fit, the years of
large storms too:

.. list-table::
   :header-rows: 1

   * - Snow
     - Law
     - Value from all years
     - Yearly error, even and odd years
     - Change over all years (5 to 95 %)
     - Daily NSE, even and odd years
     - Water over the gauge's, driest, middle and wettest third
   * - no
     - share (FLUME)
     - 0.48
     - 0.313, 0.271
     -
     - 0.25, 0.32
     - 1.48, 1.13, 0.75
   * - no
     - **amount**, the trial
     - 0.34 mm a day
     - **0.484, 0.327**
     - +0.112 (+0.018 to +0.211)
     - 0.28, 0.41
     - 1.17, 1.16, 0.84
   * - no
     - leak
     - 0.37 mm a day
     - 0.366, 0.331
     - +0.057 (-0.020 to +0.132)
     - 0.26, 0.41
     - 1.21, 1.16, 0.83
   * - snow
     - share
     - 0.70
     - 0.335, 0.251
     - +0.000 (-0.048 to +0.052)
     - 0.41, 0.30
     - 1.50, 1.13, 0.74
   * - snow
     - amount
     - 1.08 mm a day
     - 0.225, 0.244
     - -0.057 (-0.122 to +0.004)
     - 0.57, 0.57
     - 1.09, 1.12, 0.89
   * - snow
     - leak
     - 1.52 mm a day
     - 0.197, 0.250
     - -0.067 (-0.129 to -0.008)
     - 0.61, 0.60
     - 1.13, 1.14, 0.86
   * - snow, evaporation on
     - share
     - 0.51
     - 0.295, 0.245
     - -0.022 (-0.052 to +0.009)
     - 0.30, 0.30
     - 1.44, 1.12, 0.77
   * - snow, evaporation on
     - amount
     - 0.41 mm a day
     - 0.301, 0.260
     - -0.012 (-0.092 to +0.074)
     - 0.40, 0.40
     - 1.08, 1.12, 0.89
   * - snow, evaporation on
     - leak
     - 0.54 mm a day
     - 0.229, 0.248
     - -0.053 (-0.123 to +0.020)
     - 0.46, 0.45
     - 1.13, 1.13, 0.88

- **The trial fails:** the yearly error is higher in both halves, though the
  daily flow is better. It is higher on average, not by a clear margin. It rests
  on a few very dry years: in 2002 the amount leaves 0.26 of the gauge's water.
  Without 2002 the change is +0.080 (-0.001 to +0.164), and with the six storm
  years of Bear Creek's list since 1995 left out of the fit here too, +0.066
  (-0.025 to +0.160). One amount for all years, 0.343, gives an error of 0.347
  against 0.291.
- The other rows were not part of the rule. With snow and the share, and with
  snow and ``amount``, they were to be reported only.

**What this leaves.** FLUME keeps the deep fraction, and with it the error of
the free run: too much water in dry years and too little in wet ones. A loss of
a fixed amount together with snow is the best lead. Against FLUME's law it
lowers the yearly error in both halves on both creeks, whichever way the
evaporation under snow is taken. But on North Clear Creek the range of the
change holds 0 in three of the four cases, and on Bear Creek the daily flow of
the even years is much worse without evaporation under snow. How much water
leaves a snow-covered basin to the air is the open question. It would have to be
settled from other data than these two records, which have now been used to
choose.

- The amounts without snow are alike on the two creeks (0.34 mm a day). That is
  partly chance: the halves give 0.29 and 0.39 on North Clear Creek. The return
  time from that creek's own dry weather, 1603 h, is as close to 1604 by chance,
  since its years drawn again give 1150 to 2117 h. The flow records are not the
  same one (correlation 0.73).
- Limits: two basins next to each other, columns that pass no water to each
  other, one melt factor for forest, open ground, all slopes and all seasons, no
  rain-on-snow melt (the handbook's equation is not meant for it), no water held
  in the snow. Chase Gulch Reservoir, and any water the towns on North Clear
  Creek take, are not in the columns. The volume of April to June and a melt
  factor of 6.0 were looked at too and are not given here.

The tables come from these commands. Each takes about half a minute after the
download: about 22 GB of yearly files for Bear Creek with the stations and 13 GB
for North Clear Creek, of which a few MB are kept. ``s2006jul`` and ``storm60``
are cases of 60 m (``--coarsen 2``) of the two basins with ``--soil-water`` and
without ``--seal-streams``:

.. code-block:: bash

   S="python3 <repo>/Tests/BearCreek/compare_snow_and_loss.py"
   B="--case s2006jul --data bear --download"
   N="--case storm60 --data north --download --first-year 1994 --last-year 2025"
   L="--leave-out 1987 1990 1997 1998 1999 2006 2013 2015 --window 1999-05-01 90"
   $S $B --stations                         # the factor of each station
   $S $B --stations --melt-factor 1.6       # the table; 2.74 for its first row
   $S $B $L
   $S $B $L --melt-factor 1.6 --also share 0.484
   $S $B $L --melt-factor 1.6 --evaporation-under-snow
   $S $N --also amount 0.343                # and with --leave-out 2002, or the six storm years
   $S $N --melt-factor 1.6
   $S $N --melt-factor 1.6 --evaporation-under-snow

The return time of 1603 h and its range, the correlation, the faults of the
Jackwhacker Gulch record, its scores with the two years, the 270 mm and the
single year 2002 were worked out once, not by this script.

USDA Natural Resources Conservation Service (2004), National Engineering
Handbook, Part 630, Chapter 11, Snowmelt. Anderson, E. A. (2006), Snow
Accumulation and Ablation Model - SNOW-17, NOAA National Weather Service, for
the temperature that parts snow from rain. We thank the NRCS for SNOTEL and the
handbook, the National Weather Service for SNOW-17, the U.S. Geological Survey
for 3DEP and the two flow records, and the Climatology Lab for gridMET.

.. _sec:BearCreekFlash:

Three storms of 2021 beside FLASH
---------------------------------

NOAA's FLASH (Flamig et al. 2020, :doc:`References`) runs every ten minutes
over the whole country on radar rain, on cells of about 1 km, and points to
where a flash flood is likely. A FLUME run takes one basin and adds its
terrain, its soil and its gauge. Here the two are set side by side to see what
that local detail adds and where it fails. It is not a contest: FLASH ran in real time
with values set beforehand for the whole country, while FLUME ran years
later on the rain that fell. Two of its values are fitted to this gauge's dry-weather flow,
two more were chosen with its flood of September 2013 in hand, and it started from
this gauge's flow. AORC is corrected with rain gauges; FLASH's rain is radar only.

The runs are those of the nine storms above with new dates. FLASH is read in
the gauge's cell with ``tools/read_flash.py`` (:ref:`sec:ReadFlash`); its archive has a
peak and no hydrograph. All flows include the starting flow.

.. figure:: figures/bear_creek_flash.png
   :alt: The flow at the gauge over 180 hours in three storms of 2021, on a
      logarithmic axis, with two FLUME runs and the CREST peak of FLASH. On
      24 July both models are far above the gauge.

   The gauge, FLUME with two sources of rain, and the peak of FLASH's CREST
   model. The creek of a run starts dry and fills in the first two to three days.

.. list-table::
   :header-rows: 1
   :widths: 40 20 20 20

   * - Peak, m\ :sup:`3`/s (over the gauge's)
     - 23 May 2021
     - 6 July 2021
     - 24 July 2021
   * - Gauge
     - 5.86
     - 5.78
     - 4.96
   * - FLUME, AORC rain
     - 6.32 (1.08)
     - 9.76 (1.69)
     - 53.9 (10.9)
   * - FLUME, radar rain
     - 4.70 (0.80)
     - 24.6 (4.25)
     - 78.5 (15.8)
   * - FLASH, CREST
     - 5.9 (1.01)
     - 82.8 (14.3)
     - 183.4 (37.0)
   * - FLASH, SAC
     - 0.3 (0.05)
     - 25.2 (4.36)
     - 96.0 (19.4)
   * - FLASH, HP (no infiltration)
     - 130.6 (22.3)
     - 356.6 (61.7)
     - 796.4 (161)
   * - Hours from the gauge's peak: FLUME, AORC rain
     - +4.0
     - +2.5
     - -2.8
   * - FLUME, radar rain
     - 0.0
     - -1.2
     - -3.2
   * - FLASH, CREST
     - -7.1
     - -7.9
     - -6.5
   * - NSE, whole flow: FLUME, AORC rain
     - -0.80
     - -3.55
     - -75.8
   * - FLUME, radar rain
     - -0.76
     - -14.7
     - -102

- FLUME's peak is closer to the gauge's than CREST's in the two July storms,
  with either rain; CREST's is closer in May. With radar rain, FLASH's source,
  FLUME on 6 July is level with SAC.
- 24 July is a miss for both: FLUME is 11 to 16 times too high and CREST 37 times, not a usable
  flow. The nine earlier storms had 0.49 to 1.54 of the gauge's peak.
- The hours say when the model's peak passes, not how early a warning came.
- May is not a clean test: snow went in the window (28 mm of water on the
  basin at its start and 13 mm at its end in the National Water Model) and FLUME has no snow.
- One dry spell of 2021 is in the fit of the return time.
- Three storms at one gauge show no general skill of either model.

*What was tried for 24 July.* A stream cell is 60 m wide and has no soil layer, so all its rain runs
off, and the hardest rain falls faster than the map's conductivity of the forest
soil. Both were tried after the first runs were read, as diagnoses of one storm:

.. list-table::
   :header-rows: 1
   :widths: 46 18 18 18

   * - 24 July 2021, AORC rain
     - Peak, m\ :sup:`3`/s
     - Over the gauge's
     - Volume ratio
   * - as above
     - 53.9
     - 10.9
     - 2.38
   * - rain on the stream cells cut to the creek's width, 8.1 m
     - 41.1
     - 8.3
     - 2.04
   * - forest soil at 120 mm/h
     - 30.6
     - 6.2
     - 2.25
   * - both
     - 23.1
     - 4.7
     - 1.92

The forest value is the steady infiltration Martin and Moody (2001) give for
unburned ponderosa forest about 25 km away, from three small plots. It was also run on all
twelve storms, with a rule set beforehand: recommend it only if 24 July gets
closer and the median error of the other eleven peaks does not grow. The median goes from
0.2405 to 0.2406, so it is not recommended, by a margin that means nothing in itself; it changes only the
storms with rain above the forest's conductivity. With both changes the peak is still 4.7 times the
gauge's. Most of the water too much then comes after the storm, from a soil layer that returns its water
faster than the gauge shows; why was not found. ``Tests/BearCreek/README.md`` has the commands of
the comparison, the rules and the limits.

We thank the NOAA National Severe Storms Laboratory and the University of
Oklahoma for MRMS and FLASH, the NOAA Office of Water Prediction for AORC and the
U.S. Geological Survey for the record and the channel measurements.

.. _sec:BearCreekEF5:

Nine older storms beside EF5
----------------------------

FLASH's archive starts in October 2020. Its model, EF5 (Flamig et al. 2020), is open and
can be run on any rain, so the nine storms above were run with it on the AORC
rain the FLUME runs had, a year of it before each storm, with the published maps and
settings. That takes most of the rain out of the comparison: what is left is the two models, their
values, their evaporation and their starts.

It is not a contest. EF5's values were set for the whole country without this gauge, and for radar rain every few
minutes, not hourly rain. Values of FLUME were fitted to this gauge's dry weather and to September 2013, and its lower
store is set from the gauge's flow. FLASH says where in the country to look; FLUME adds the detail of one basin.
FLUME's channels start dry: its flow is 0 at the start and takes 17 to 67 hours to reach half of the gauge's. These hours are in all scores.

The rules were written before the first run. The set-up was checked with radar rain against FLASH's
archive of 2021: CREST peaks at 163 m\ :sup:`3`/s on 24 July (archive 183) and 75.7 on 6 July (82.8),
inside the factor of 1.5 the rule set for these two storms. On 23 May, a small rise, it has 11.1 and the archive 5.9; the cause was not
looked for.

.. figure:: figures/bear_creek_ef5.png
   :alt: The flow at the gauge over 180 hours in nine storms, with FLUME and EF5's CREST.
      CREST rises and falls faster than the gauge and is below it between the peaks.

   The gauge, FLUME with sealed streams, and EF5's CREST model on the same rain.

The whole flow, over the gauge's (peak and volume), and the Nash-Sutcliffe efficiency:

.. list-table::
   :header-rows: 1
   :widths: 24 9 8 8 9 8 8 9 9 9

   * - Window from
     - Peak, FLUME
     - CREST
     - SAC
     - Volume, FLUME
     - CREST
     - SAC
     - NSE, FLUME
     - CREST
     - CREST, moved
   * - 9 September 2013
     - 1.20
     - 3.25
     - 5.55
     - 0.88
     - 1.09
     - 1.53
     - 0.83
     - -2.05
     - -2.07
   * - 12 June 2015
     - 0.85
     - 0.18
     - 0.02
     - 0.81
     - 0.07
     - 0.02
     - -9.57
     - -80.43
     - -0.15
   * - 1 August 1999
     - 1.12
     - 1.68
     - 0.15
     - 0.87
     - 0.51
     - 0.16
     - -0.26
     - -4.30
     - -7.29
   * - 26 June 1987
     - 1.24
     - 0.89
     - 0.05
     - 1.05
     - 0.27
     - 0.06
     - -1.95
     - -4.78
     - 0.57
   * - 7 August 1997
     - 0.50
     - 0.39
     - 0.07
     - 0.75
     - 0.23
     - 0.10
     - -8.71
     - -28.54
     - -13.50
   * - 22 July 1998
     - 0.65
     - 0.37
     - 0.02
     - 0.78
     - 0.26
     - 0.05
     - -0.55
     - -4.11
     - -0.72
   * - 5 July 1990
     - 0.79
     - 0.41
     - 0.03
     - 0.98
     - 0.35
     - 0.07
     - -0.33
     - -1.30
     - 0.03
   * - 12 August 1990
     - 0.49
     - 0.20
     - 0.02
     - 0.84
     - 0.28
     - 0.08
     - -0.20
     - -2.86
     - -0.12
   * - 5 July 2006
     - 1.54
     - 2.65
     - 0.27
     - 1.30
     - 0.91
     - 0.30
     - 0.12
     - -1.81
     - -1.80

"Moved" is CREST's flow shifted by a constant to the gauge's at the first hour, which FLUME does not
have. In how many of the nine storms FLUME is closer to the gauge:

.. list-table::
   :header-rows: 1
   :widths: 40 20 20 20

   * - FLUME against
     - Closer peak
     - Closer volume
     - Higher NSE
   * - CREST
     - 8
     - 7
     - 9
   * - CREST, moved
     - 8
     - 6
     - 5
   * - SAC
     - 9
     - 9
     - 9
   * - SAC, moved
     - 9
     - 7
     - 6
   * - the gauge's first value held
     - 9
     - 7
     - 6
   * - CREST, less evaporation
     - 6
     - 8
     - 8
   * - CREST, less evaporation, moved
     - 7
     - 7
     - 7

- As they ran, FLUME is closer to the gauge than CREST in the peak of eight storms (not
  June 1987), in the volume of seven (not September 2013 and July 2006), and has the higher
  efficiency in all nine.
- Two storms are not independent for FLUME: values were fitted to September 2013, and the sealed
  streams were added after a run of August 1999 was read. In the other seven the counts are six, six and
  seven; against CREST moved, six, four and three.
- Against CREST moved to the gauge's first value the efficiency is about even, five of nine. CREST's is then higher in
  June 2015, June 1987 and both storms of 1990.
- CREST answers the rain fast and then falls back: in September 2013 and July 2006 it
  peaks at 3.2 and 2.6 times the gauge's flow, 8.5 and 48 hours early. In six of the other seven it is below
  the gauge. FLUME's peaks are 0.49 to 1.54 of the gauge's.
- SAC is low in eight storms (0.02 to 0.27 of the peak) and at 5.5 times in September 2013.
- Neither shows the short peaks of 7 August 1997 and 12 August 1990. In August 1997 CREST's
  highest flow is the first value of the window, so no time is given.
- Most efficiencies are below 0 for all: apart from FLUME in September 2013, to which it was fitted,
  none of these runs gives a hydrograph to rely on.

The published evaporation maps give 16 to 17 mm a day on this basin in June and July and about
2700 mm a year; gridMET's reference evapotranspiration is 4.9 mm a day in July and about 1040 mm a year. EF5 reads
the maps as their unit says, so this is a property of the published set-up. CREST was therefore run again
with its evaporation factor ``ke`` at 0.45 in place of 1, which still leaves more than gridMET's ("less evaporation" in the table of counts).
Five of CREST's six low peaks then come up to 0.82 to 1.41 of the gauge's, the sixth to 2.32, and the three high ones rise further, to
4.4 to 4.8 times. So its low flows here come largely from the evaporation map. This run was added after the results were
read and is a check, not the main result.

On the three storms of 2021 with rain from the same source, FLUME's peak is closer than CREST's in all three,
and 24 July is a miss for both on either rain (AORC: 10.9 and 24.4 times the gauge's peak), so the rain
alone does not explain it.

One gauge shows no general skill of either model. EF5 ran without snow and with the maps published in 2020,
which may differ from those in use at NOAA. ``Tests/BearCreek/README.md`` has the commands (``prepare_ef5.py``, ``compare_ef5.py``), the
checks of the start, the time step and the evaporation, and the limits.

We thank Z. L. Flamig, H. Vergara, J. J. Gourley and the HyDROS Laboratory of the University of Oklahoma for
EF5 (https://github.com/HyDROSLab/EF5) and its parameter maps
(https://doi.org/10.5281/zenodo.4009759). Neither is part of this repository.

Run it
------

The case needs about 230 MB of downloads (``prepare_bear_creek.py
--download``) and is not a CTest. ``bear_creek_helpers`` checks the
helpers of its scripts against values worked by hand (registered only when
the Python that CMake finds has numpy); ``tools/tests/test_prepare_aorc.py``
and the ``aorc_prep_*`` tests check the AORC rain.

.. code-block:: bash

   cd <build>
   ctest -R "bear_creek|aorc_prep" --output-on-failure

The test catalogue (:doc:`TestCatalog`) lists what each test checks.
