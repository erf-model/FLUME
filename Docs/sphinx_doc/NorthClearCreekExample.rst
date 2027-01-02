.. _sec:NorthClearCreek:

A transfer test: North Clear Creek, September 2013
==================================================

The soil-water values of the Bear Creek case (:ref:`sec:BearCreek`) were
fitted with the record of its own gauge in hand, on one storm. This case
runs the same values, unchanged, on a neighbouring basin of the same
storm: North Clear Creek above its mouth near Black Hawk, Colorado (USGS
gauge 06718550, 155 km\ :sup:`2`). The gauges of the two basins are 13.9
km apart. The files are in ``Tests/NorthClearCreek``; its ``README.md``
gives the details, the sources and how to run it.

The values do not transfer. FLUME passes 4.2 times the recorded event
volume at the gauge, and the Nash-Sutcliffe efficiency of the event flow
is -28.4, against 0.72 of the volume and 0.773 on Bear Creek. The case
was prepared once and run once, and no value was changed after the run.

Two more runs, one per basin on cells of 60 m, show that the result
depends on the grid as much as on the basin: the water at the gauge
falls by a factor of 2.3 to 2.5. With four values fitted to its own
record and a valley width of 10 m, North Clear Creek passes 1.27 times its
recorded volume at 30 m, with an efficiency of -0.138 (0.439 at 60 m,
where they were fitted). Checks of the
inputs follow: the rain
against rain gauges, the gauge records over the 53 days after the start,
and what is known of regulation.

The case
--------

The prepare options, the deck values, the Manning table and the two run
keys are those of ``lateral_ksat``, the last Bear Creek run: the whole
storm (180 hours from 00:00 UTC on 9 September 2013), AORC rain
(:ref:`sec:AorcRain`), Green-Ampt with SSURGO's conductivity, the soil
layer with the drainable water of SSURGO, a percolation of 2 mm/h, a
return time of 240 h, ``flume.soil_water.type = lateral`` with a
transmissivity of 1 (:ref:`sec:SoilLateral`), and the streams above 5
km\ :sup:`2` cut through the depressions with a Manning value of 0.08
(:ref:`sec:Preprocessing`). A unit test compares the deck and the
Manning table with those of Bear Creek, value for value.

Only the site differs. The two prepare scripts now hold the site alone
(the grid, the gauge, the outlet side) and share the workflow in
``tools/flume_prep/gauged_basin.py``. The creek runs south-south-east at
this gauge, so the run domain starts on the south face of the outlet's
row and the discharge is the water that leaves across the south side
(the script stops if a cell it keeps drains through a cell it leaves
out); 22
basin cells (0.013 % of the basin) lie south of that face and are left
out.

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * -
     - Bear Creek
     - North Clear Creek
   * - Basin area, km\ :sup:`2`
     - 265.87
     - 155.35
   * - Relief, m
     - 2182
     - 1592
   * - Mean elevation, m
     - 2927
     - 2790
   * - Rain on the basin, mm
     - 187.34
     - 189.54
   * - Conductivity (SSURGO), basin mean, mm/h
     - 76.96
     - 92.06
   * - Capacity of the soil layer, basin mean, mm
     - 117.8
     - 141.7
   * - Cells with no soil, %
     - 21.8
     - 16.0

The basin has no fire perimeter of any year in the Interagency Fire
Perimeter History, and its gauge has a complete, approved 15-minute
record of the storm.

The result
----------

.. figure:: figures/north_clear_creek_storm.png
   :alt: Above, the hourly rain on the basin over 180 hours, with a
         highest hour of 15 millimetres near 98 hours. Below, the
         observed discharge at the gauge and the run. The record stays
         near 1 cubic metre per second until 99 hours, has a short peak
         of 11 at 100.75 hours, falls to about 6 and then to about 3, and
         has a last rise to 4.5 near 166 hours. The run has 2 to 4.5
         from 55 to 96 hours, rises from 98 hours to 37 at 103.5 hours,
         falls to 6 by 157 hours and rises again to 21 at 168 hours.
   :width: 100%

   The discharge at the gauge of North Clear Creek with the Bear Creek
   values (``transfer``) and the record.

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * -
     - Bear Creek
     - North Clear Creek
   * - Record: event volume, mm (share of the rain)
     - 35.6 (0.190)
     - 7.56 (0.040)
   * - FLUME: volume at the gauge, mm (share of the rain)
     - 25.5 (0.136)
     - 31.4 (0.166)
   * - FLUME volume over the record's
     - 0.72
     - 4.16
   * - Peak of the main rise, FLUME / record, m\ :sup:`3`/s
     - 32.2 / 37.1
     - 36.6 / 11.3
   * - at, h
     - 108.75 / 108.50
     - 103.50 / 100.75
   * - NSE of the event flow
     - 0.773
     - -28.41

FLUME has too much water through the whole storm: 2.7 times the record's
volume before 96 h, 4.8 times from 96 to 110 h, 4.6 times from 110 to
155 h and 3.9 times after. The times are close. The main rise comes
within about an hour of the record's (FLUME passes 6 m\ :sup:`3`/s at 98
h; the record rises from 99 h), and the last rise peaks 1.25 hours after
the record's. The record's peak is a spike of under an hour above a flow
near 6 m\ :sup:`3`/s; FLUME's is broad and 2.75 hours later.

The totals of the rain are alike on the two basins, the main burst is
not: from 96 to 110 h this basin has 65.9 mm (Bear Creek: 46.8 mm), and
its record passes 2.4 % of it in those hours (Bear Creek: 10 %).

Where the water comes from
--------------------------

The table is read from the files of the two runs, with no further run.
Depths are the totals of the run domain over the basin area, at the end.

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * -
     - Bear Creek
     - North Clear Creek
   * - Infiltrated (gross), mm
     - 221.7
     - 216.7
   * - Returned by the lower store, mm
     - 31.1
     - 28.1
   * - Returned where a soil layer is full, mm
     - 34.0
     - 39.2
   * - In the two stores at the end, mm
     - 156.7
     - 149.4
   * - On the ground at the end, mm
     - 5.2
     - 8.7
   * - Past the gauge, mm
     - 25.5
     - 31.4

The flow at the gauge is almost all returned soil water in both basins
(the hourly rain is above the conductivity for at most 0.16 mm here and
3.5 mm on Bear Creek), and the two basins look alike to the model:
similar rain totals, similar soils, similar returns, 14 % of the rain
past the gauge on Bear Creek and 17 % here. The records differ by a
factor of 4.8. Of the 67.3 mm returned here, 31.4 mm passes the gauge,
8.7 mm is on the ground at the end and 27.2 mm soaks in again. In the
real North Clear Creek basin about 182 of the 189.5 mm did not reach the
gauge within the 180 hours; the model keeps 149 mm in its two stores,
which have no outlet but the surface, and returns the rest.

The lower store alone returns too much for this basin. At the end it
holds 88.3 mm; with the return time of 240 h that is 15.9 m\ :sup:`3`/s,
5.5 times the record's 2.9. On Bear Creek the same sum gives 29.9
m\ :sup:`3`/s where the record has 30.9. So no change to the soil layer
alone would close the gap. The pace of the recession is not the main
cause: the recession times of the two records are of the same order as
the 240 h (below). The store holds too much water for this basin.

So the difference between the two basins lies in something the case does
not hold, and this run cannot say what: deeper storage with a slower
return, loss below the soil, less rain than AORC gives, water held or
diverted above the gauge, or an error of the gauge's rating in the flood. The percolation, the return time and the deep
fraction are values to fit for each basin, not properties FLUME can
derive from open data today (:doc:`Limitations`).

The same runs on cells of 60 m
------------------------------

``--coarsen 2`` of the two prepare scripts writes the same case on cells
of 60 m over the same area. One run per basin with the same values:

.. figure:: figures/north_clear_creek_grid.png
   :alt: The observed discharge at the North Clear Creek gauge and two
         runs with the same values. On cells of 30 metres the run peaks
         at 37 cubic metres per second at 103.5 hours; on cells of 60
         metres at 14 at 106 hours, with about half the flow through the
         rest of the storm. The record peaks at 11.
   :width: 100%

   North Clear Creek with the same values on cells of 30 m and 60 m, and
   the record.

.. figure:: figures/bear_creek_grid.png
   :alt: The observed discharge at the Bear Creek gauge and two runs with
         the same values. On cells of 30 metres the run follows the
         record's main rise to 32 cubic metres per second. On cells of 60
         metres it has no flow before 100 hours, reaches 12 in the main
         rise and 26 at 170 hours. The record peaks at 37.
   :width: 100%

   Bear Creek with the same values on cells of 30 m and 60 m, and the
   record.

.. list-table::
   :header-rows: 1
   :widths: 32 17 17 17 17

   * - 180 h, same values
     - Bear Creek 30 m
     - Bear Creek 60 m
     - North Clear Creek 30 m
     - North Clear Creek 60 m
   * - Volume at the gauge, mm (share of the rain)
     - 25.5 (0.136)
     - 11.1 (0.060)
     - 31.4 (0.166)
     - 12.7 (0.067)
   * - Record, mm (share)
     - 35.6 (0.190)
     - 35.6 (0.190)
     - 7.56 (0.040)
     - 7.56 (0.040)
   * - Highest flow, m\ :sup:`3`/s
     - 42.6
     - 25.6
     - 36.6
     - 14.0
   * - NSE of the event flow
     - 0.773
     - -0.115
     - -28.41
     - -1.25
   * - Returned by the lower store, mm
     - 31.1
     - 32.5
     - 28.1
     - 29.9
   * - Returned where a soil layer is full, mm
     - 34.0
     - 15.3
     - 39.2
     - 19.3
   * - On the ground at the end, mm
     - 5.2
     - 8.7
     - 8.7
     - 14.9

The grid changes the result as much as the basin does. From 30 m to 60 m
the water at the gauge falls by a factor of 2.3 on Bear Creek and 2.5 on
North Clear Creek, and the Bear Creek score of 0.773 becomes -0.115: the
fitted values are a fit to the 30 m grid as well as to that basin. On
either grid the two basins look alike to the model.

Two things change with the grid. The water returned where a soil layer
is full halves, from the same share of the basin (12.5 and 11.4 % of the
cells on Bear Creek, 14.2 and 14.0 % here); stream cells give 13 to 25 %
of it and hollows and valley floors on the slopes the rest. The main
reason: a layer fills along the lines where the bed gathers the slopes'
water, which are one cell wide on either grid, so a wider cell has twice
the room and twice the percolation for the same inflow
(:ref:`sec:SoilValley`; the runs with a valley width below bear it out).
And the 60 m bed
has more closed hollows (8.79 against 3.51 million m\ :sup:`3` on the
prepared grid here, 3.56 against 1.12 million on Bear Creek); the water
left on the ground rises by a third and a quarter of the fall at the
gauge. The return of the lower store changes little.

No grid finer than 30 m was run. The same reasoning points to more
returned water on a finer grid; how much is not known
(:doc:`Limitations`).

The same runs with a valley width of 10 m
-----------------------------------------

``flume.soil_water.valley_width = 10`` (:ref:`sec:SoilValley`) gives the
soil layer of a valley cell a width of 10 m on either grid. The 10 m is an
assumed width: it was not measured, and not fitted to either gauge. All
other values are those of the table above.

.. list-table::
   :header-rows: 1
   :widths: 32 17 17 17 17

   * - 180 h, valley width 10 m
     - Bear Creek 30 m
     - Bear Creek 60 m
     - North Clear Creek 30 m
     - North Clear Creek 60 m
   * - Volume at the gauge, mm (share of the rain)
     - 39.2 (0.209)
     - 35.0 (0.187)
     - 46.8 (0.247)
     - 36.7 (0.194)
   * - Record, mm (share)
     - 35.6 (0.190)
     - 35.6 (0.190)
     - 7.56 (0.040)
     - 7.56 (0.040)
   * - Highest flow, m\ :sup:`3`/s
     - 55.9
     - 49.0
     - 55.3
     - 43.6
   * - NSE of the event flow
     - 0.733
     - 0.832
     - -71.22
     - -42.45
   * - Returned by the lower store, mm
     - 29.1
     - 28.9
     - 25.8
     - 25.4
   * - Returned where a soil layer is full, mm
     - 52.6
     - 42.5
     - 56.2
     - 47.7
   * - On the ground at the end, mm
     - 5.7
     - 11.2
     - 9.5
     - 23.2

The two grids are closer: the volume at the gauge at 30 m is 1.12 times
that at 60 m on Bear Creek (2.3 without the width) and 1.27 times on North
Clear Creek (2.5 without). What is left goes with the water that stands on
the 60 m bed: the volume at the gauge and the water on the ground added up
are 3 % (Bear Creek) and 6 % (North Clear Creek) higher at 60 m than at
30 m.

What the width does not do:

* **It does not make the values fit better.** On Bear Creek at 30 m the
  efficiency goes from 0.773 to 0.733 and the volume from 0.72 to 1.10 of
  the record; the highest flow, 55.9 m\ :sup:`3`/s, is further above the
  record's 38.2 than the 42.6 without the width. The other values were
  fitted at 30 m without it, and would need a new fit with it (below).
* **The 0.832 at 60 m is not a reason to use 60 m.** Part of the agreement
  of the 60 m grid comes from errors that cancel (:ref:`sec:SoilValley`).
* **North Clear Creek moves away from its record**, to 6.2 times its
  volume at 30 m and 4.9 times at 60 m. The width changes how the result
  depends on the grid, not why the two basins look alike to the model.

Values fitted to this basin
---------------------------

The four soil-water values were then fitted to the record of this gauge,
with the valley width of 10 m kept, and the same was done for Bear Creek.

.. list-table::
   :header-rows: 1
   :widths: 34 22 22 22

   * -
     - Bear Creek values
     - North Clear Creek, own fit
     - Bear Creek, new fit (not adopted)
   * - ``percolation``, mm/h
     - 2
     - **10.5**
     - 3.64
   * - ``transmissivity``, m\ :sup:`2`/h
     - 1
     - **0.972**
     - 2.4
   * - ``return_time``, h
     - 240
     - **47.8**
     - 210
   * - ``deep_fraction``
     - 0
     - **0.0937**
     - 0.0205

**How they were chosen.** About 500 sets per basin were stepped in a
soil-only calculation of the ``lateral`` stores on the 60 m grid. Its
outflow was routed to the gauge through a ground store that fills first (12
mm on Bear Creek, 25 mm here), a delay and a linear reservoir, all fitted to
earlier FLUME runs. The sets were scored on the event flow of the 180 h. The
20 best per basin were then run on to 600 h, and 44 more were scored on the
recorded volumes from 180 to 300 h and from 300 to 600 h as well. One set
per basin, the first of its 44, went to FLUME, once at 60 m and once at 30
m, and no value was changed after those runs. The soil-only calculation is
not in the repository.

.. figure:: figures/north_clear_creek_fit.png
   :width: 90%

   Rain on the basin and discharge at the North Clear Creek gauge at 30 m
   with a valley width of 10 m: the Bear Creek values and the values
   fitted to this basin, with the record of USGS gauge 06718550.

.. list-table:: North Clear Creek, 180 h
   :header-rows: 1
   :widths: 30 14 14 14 14 14

   * -
     - Bear Creek values, 30 m
     - Own values, 30 m
     - Bear Creek values, 60 m
     - Own values, 60 m
     - Record
   * - Volume at the gauge, mm
     - 46.8
     - **9.6**
     - 36.7
     - 6.2
     - 7.56
   * - Highest flow, m\ :sup:`3`/s
     - 55.3
     - **13.1**
     - 43.6
     - 13.4
     - 11.3
   * - at, h
     - 103.5
     - **104.0**
     - 104.75
     - 168.0
     - 100.75
   * - NSE of the event flow
     - -71.22
     - **-0.138**
     - -42.45
     - 0.439
     -
   * - Returned by the lower store, mm
     - 25.8
     - 205.6
     - 25.4
     - 199.7
     -
   * - Left through the deep fraction, mm
     - 0
     - 21.3
     - 0
     - 20.6
     -

.. list-table:: Bear Creek, 180 h
   :header-rows: 1
   :widths: 30 14 14 14 14 14

   * -
     - Present values, 30 m
     - New fit, 30 m
     - Present values, 60 m
     - New fit, 60 m
     - Record
   * - Volume at the gauge, mm
     - 39.2
     - 42.0
     - 35.0
     - 37.0
     - 35.6
   * - Highest flow, m\ :sup:`3`/s
     - 55.9
     - 60.0
     - 49.0
     - 49.8
     - 37.1
   * - NSE of the event flow
     - 0.733
     - 0.645
     - 0.832
     - 0.824
     -

The weeks after, from runs of 600 h at 60 m. The runs have no rain after
180 h; rain that fell later is in the record and not in the runs.

.. list-table:: Volume at the gauge, mm
   :header-rows: 1
   :widths: 40 20 20 20

   * -
     - 0 to 180 h
     - 180 to 300 h
     - 300 to 600 h
   * - North Clear Creek, own values
     - 6.2
     - 6.6
     - 7.0
   * - Record
     - 7.6
     - 6.2
     - 6.5
   * - Bear Creek, present values
     - 35.0
     - 13.3
     - 17.1
   * - Bear Creek, new fit
     - 37.0
     - 12.8
     - 18.5
   * - Record
     - 35.6
     - 27.2
     - 20.1

* **North Clear Creek comes much closer to its record.** At 30 m the volume
  is 1.27 times the record's (6.2 times with the Bear Creek values) and the
  highest flow 13.1 m\ :sup:`3`/s against 11.3. At 60 m the volume is 0.82
  times the record's, but the highest flow is that of the last rise (13.4 m\
  :sup:`3`/s, where the record has 4.3); the main rise reaches 7.4 m\
  :sup:`3`/s at 103.5 h.
* **The course of the flow still differs.** An efficiency of -0.138 at 30 m
  means that the mean of the record is a slightly better guide to the flow
  at a given time than the run. The model passes less than 0.1 mm before 90
  h, where the record has 1.2 mm; the basin starts dry. At 30 m the flow
  stays above the record for about 30 hours after the main peak, and the
  last rise reaches 11.0 m\ :sup:`3`/s where the record has 4.3. That last
  rise is the largest part of the error.
* **The weeks after are close in volume on North Clear Creek**: within 8 %
  of the record from 180 to 300 h and from 300 to 600 h, at 60 m. Both
  volumes were used in the fit. The record has no value from 245.75 to 366
  h; the straight line across that gap makes up 2.4 of its 6.2 mm and 2.2 of
  its 6.5 mm.
* **The Bear Creek values stay as they are.** The new fit lowers the
  efficiency on both grids. Between 180 and 300 h both sets pass about half
  of the recorded volume (13.3 and 12.8 of 27.2 mm); from 300 to 600 h the
  new fit is closer (18.5 against 17.1, record 20.1 mm).
  Of the 44 sets scored on the later volumes, 9 gave 22 mm or more between
  180 and 300 h (record 27.2); their efficiency for the storm is 0.64 at
  most in the soil-only calculation, where the present values have 0.70.
* **The fit holds less well on the other grid.** It was made at 60 m. At 30
  m the volume is 1.55 times that at 60 m here (1.27 with the Bear Creek
  values) and 1.14 times on Bear Creek (1.12).
* **The values are a calibration, not soil properties.** Quite different
  sets score alike: on North Clear Creek the 6 sets within 0.05 of the best
  efficiency have percolations from 4.5 to 16 mm/h and return times from 31
  to 120 h; on Bear Creek 19 sets are that close.
* **With the North Clear Creek set the water circulates.** The lower store
  returns about 200 mm in the 180 h, more than the rain, and about nine
  tenths of the water returned soaks in again. At 180 h (30 m) 9.6 mm of the
  189.5 mm of rain has passed the gauge, 21 mm has left through the deep
  fraction, 7 mm is on the ground and 152 mm is still in the two stores. The
  deep fraction is taken on each pass through the lower store, so the loss
  grows: 84 mm, 45 % of the rain, by 600 h at 60 m. That the basin's water
  does this is not known.
* **This is a fit, not a test.** The storm and the volumes up to 600 h were
  both used to choose the values. No other storm was run, and the values are
  not shown to hold for a third basin.

The rain against rain gauges
----------------------------

``check_rain_gauges.py`` sets the case's rain beside the daily gauges of
GHCN-Daily on the rain grid, over the 8 dates of the storm; a gauge
counts when its reports cover each date once. Around Bear Creek, 14
gauges have a mean of 190.4 mm and AORC at them 183.0 mm (0.96). Around
North Clear Creek, 3 gauges have 174.3 mm and AORC 224.3 mm (1.29; 1.08,
1.38 and 1.48). Only one of the three is inside the basin, so this is a
weak number. With the rain lower by that ratio the record's share would
be about 5 % of the rain, not 4 %: the rain explains a small part of the
difference between the basins.

The weeks after the storm
-------------------------

``check_long_record.py`` adds up each gauge's record to 1 November (1272
h) and fits the recession.

.. list-table::
   :header-rows: 1
   :widths: 46 27 27

   * -
     - Bear Creek
     - North Clear Creek
   * - Volume less the flow at 0 h, to 180 h, mm (share of the case's rain)
     - 35.6 (0.190)
     - 7.6 (0.040)
   * - to 600 h
     - 83.0 (0.443)
     - 20.3 (0.107)
   * - to 1272 h
     - 91.9 (0.491)
     - 25.4 (0.134)
   * - Recession time of the whole flow, 180 to 300 h, h
     - 115
     - 225
   * - 300 to 600 h
     - 262
     - 321
   * - 600 to 1272 h
     - 675
     - 783

The North Clear Creek record has no value from 245.75 to 366 h: its
first fit holds values to 245.75 h only and its second from 366 h. On
those same hours Bear Creek gives 96 and 289 h.

In 53 days Bear Creek passed about half the rain and North Clear Creek
about an eighth. The recession times are of the same order in both and
bracket the 240 h of the runs; North Clear Creek is slower by a factor of
1.1 to 2.3, while the shares of the rain differ by 3.7 to 4.8. So the pace explains
little: what differs is how much water ever comes back to the creek.

These runs have no place for water that does not come back. With a deep
fraction of 0 and no evaporation, all the water in the two stores returns
to the surface in time. So the Bear Creek values, fitted on 180 h, would
also pass more than that basin's record over the 53 days. A deep
fraction above 0 lowers the amount without changing the pace;
evaporation over the weeks is not in these runs
(``flume.soil_water.depletion_fraction``, :ref:`sec:SoilEvaporation`, was
added later). The pace stays the same
only where the returned water does not soak in again; it does so with the
values fitted to this basin (above), which have a deep fraction of 0.0937.

The loss over 31 years
----------------------

The daily flow of 1995 to 2025 was used to try a loss of a fixed amount a day in
place of the deep fraction, without FLUME runs. Without snow it gives a
higher yearly error, 0.403 against 0.291, though a better daily flow. With a store
of snow the same loss does better. FLUME keeps the fraction
(:ref:`sec:BearCreekSnowLoss`).

Regulation and diversions
-------------------------

The USGS water-year summaries of the North Clear Creek gauge (2003 and
2012; the 2013 one could not be retrieved) state no regulation or
diversion; that of Bear Creek above Evergreen (2013) states small
diversions for irrigation. The September 2013 peaks of Kimbrough and
Holmes (2015), 402 ft\ :sup:`3`/s and 1350 ft\ :sup:`3`/s, carry no code
for regulation. The North Clear Creek basin holds Chase Gulch Reservoir
(about 600 acre-feet in normal use, from a secondary source that was not
checked; the storm's
recorded volume is 950 acre-feet) and a ditch right of 33
ft\ :sup:`3`/s. Whether they held or took water in the storm was not
found.

Limits
------

One storm on two basins shows that the Bear Creek values are not general;
it does not rank basins or models. The result depends on the grid, and no
grid finer than 30 m was run. Reservoirs and diversions are not modelled.
The rain is AORC as it is, about 30 % above three gauges here. The
stores of the first run lose no water: with a deep fraction of 0 and no
evaporation all of it returns in time. Closed
hollows off the streams hold 8.6 mm over the basin in the prepared 30 m
bed (Bear Creek: 1.7 mm); most of that water does not reach the gauge.

We thank the USGS, the USDA NRCS, the MRLC consortium, the NOAA Office of
Water Prediction, NOAA NCEI and the volunteer observers of CoCoRaHS, the
Colorado Water Conservation Board, the National Interagency Fire Center and the NOAA Open Data Dissemination
program for the data (``Tests/NorthClearCreek/README.md``).

Run it
------

The case needs about 200 MB of downloads and is not a CTest.
``north_clear_creek_helpers`` checks the shared values and the south
outlet with no download:

.. code-block:: bash

   cd <build>
   ctest -R "north_clear_creek|bear_creek" --output-on-failure
