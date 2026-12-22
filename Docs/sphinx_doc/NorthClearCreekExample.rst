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

The lower store alone is too fast for this basin. At the end it holds
88.3 mm; with the return time of 240 h that is 15.9 m\ :sup:`3`/s, 5.5
times the record's 2.9. On Bear Creek the same sum gives 29.9
m\ :sup:`3`/s where the record has 30.9. The return time fitted on Bear
Creek does not describe this basin's recession, so no change to the soil
layer alone would close the gap.

So the difference between the two basins lies in something the case does
not hold, and this run cannot say what: deeper storage with a slower
return, loss below the soil, less rain than AORC gives, water held or
diverted above the gauge, or an error of the gauge's rating in the flood. The percolation, the return time and the deep
fraction are values to fit for each basin, not properties FLUME can
derive from open data today (:doc:`Limitations`).

Limits
------

One run on one storm shows that the Bear Creek values are not general; it
does not rank basins or models. The basin holds the water supplies of
Black Hawk and Central City, a reservoir and old mine workings; the USGS
remarks on the 2013 record were not read, and the case accounts for none
of them. AORC over this basin was not compared with a rain gauge. Closed
hollows off the streams hold 8.6 mm over the basin in the prepared bed
(Bear Creek: 1.7 mm), water that never reaches the gauge.

We thank the USGS, the USDA NRCS, the MRLC consortium, the NOAA Office of
Water Prediction, the National Interagency Fire Center and the NOAA Open
Data Dissemination program for the data (``Tests/NorthClearCreek/README.md``).

Run it
------

The case needs about 200 MB of downloads and is not a CTest.
``north_clear_creek_helpers`` checks the shared values and the south
outlet with no download:

.. code-block:: bash

   cd <build>
   ctest -R "north_clear_creek|bear_creek" --output-on-failure
