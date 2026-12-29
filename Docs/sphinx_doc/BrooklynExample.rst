.. _sec:BrooklynExample:

Brooklyn: three storms against street-flood sensors
===================================================

This example compares FLUME with measured street flooding. It follows
Annis, Badas and Mascaro (2026) (:doc:`References`): their validation basin,
0.8 km2 around 4th Avenue in Gowanus, Brooklyn, is run from the files they
published, under the storms Ophelia (29 September 2023), Henri (21 August
2021) and Ida (1 September 2021), and the depth at the two FloodNet sensors
of the basin is compared with the measurements.

The case uses, together:

- gridded rain (``flume.rain.type = gridded``): the 5 min record of one
  gauge over the basin, none outside it, with the rain of each roof moved
  to the cells around the building;
- buildings as raised beds (``flume.buildings.file``) and a Manning grid
  (``flume.friction.manning_file``);
- Green-Ampt infiltration on grass and bare soil and an interception store
  under the tree canopy;
- a sink at each of the 185 stormwater inlets (``flume.drains``, type
  ``approach_flow``) with the coefficient the authors calibrated, 0.226;
- an open west side and walls on the others, first order in space.

The sewer is treated in the three ways of the paper: none, 44 mm/h taken
from the rain, and the inlets.

The runs are on 771 x 587 cells of 2 m. The paper's are on 1 m with
LISFLOOD-FP; ``prepare_brooklyn.py`` also writes the 1 m case, which has
not been run to its end.

.. figure:: figures/brooklyn.png
   :alt: Depth at the FloodNet sensors for Henri, Ida and Ophelia, measured
         and simulated with no sewer, with the design storm removed and
         with the inlets.
   :width: 100%

   The depth at the sensors, measured by FloodNet (grey) and simulated.
   Sensor 7 is 4th Av / Garfield Pl and sensor 8 is Carroll St / 4th Av.
   Drawn by ``Tests/Brooklyn/compare_brooklyn.py``.

What it shows
-------------

.. list-table::
   :header-rows: 1

   * - Storm
     - Sewer
     - Sensor
     - Measured peak, m
     - FLUME peak, m
     - CC
     - RMSE, m
     - MBE, m
   * - Ophelia
     - none
     - 8
     - 0.91
     - 1.05
     - 0.47
     - 0.659
     - +0.618
   * - Ophelia
     - design
     - 8
     - 0.91
     - 0.94
     - 0.39
     - 0.515
     - +0.422
   * - Ophelia
     - inlets
     - 8
     - 0.91
     - 0.72
     - 0.88
     - 0.112
     - -0.016
   * - Ophelia
     - inlets
     - 7
     - 0.42
     - 0.33
     - 0.86
     - 0.057
     - +0.034
   * - Henri
     - inlets
     - 8
     - 0.73
     - 0.62
     - 0.60
     - 0.127
     - -0.014
   * - Ida
     - inlets
     - 8
     - 0.90
     - 0.81
     - 0.94
     - 0.072
     - +0.001

- The order of the paper holds. Without a sewer, and with the design storm
  taken from the rain, water stands at the sensors for hours when none was
  measured. With the inlets the depth rises and falls with the measurement.
- With the inlets the peaks are 0.08 to 0.20 m low. For this basin the
  paper reports peak errors from -0.35 to -0.09 m, CC from 0.54 to 0.98
  and RMSE from 0.04 to 0.15 m.
- Henri has two measured events, 0.73 m and 0.68 m. FLUME gives 0.15 m and
  0.62 m: the first is missed. The paper reports the same for its own run,
  and gives the rain gauge, 3 km from the basin, as the most plausible
  cause.
- The metrics count the hours with no flood, where both depths are 0. Over
  the minutes of the events alone the correlations are lower (0.12 to
  0.70).
- The inlets take 117.6, 92.9 and 107.5 mm of Ophelia, Henri and Ida; the
  paper gives 121, 97 and 111 mm. Most of this is taken in shallow flow,
  where the volume depends on what reaches the inlet's cell more than on
  the coefficient, so the agreement is weak evidence for the coefficient.
- Every run closes its water balance to round-off.

Ida with radar rain, beside FLASH
---------------------------------

NOAA's FLASH (Flamig et al. 2020, :doc:`References`) runs every ten minutes
over the conterminous US on cells of about 1 km, with MRMS radar rain. It
says where a flash flood is likely, not how deep a street is. FLUME can take
the same radar rain onto the streets of one basin. For Ida the inlets run
was made with the 2 min radar rain (``tools/prepare_rain.py``) and again
with the gauge rain; only the rain differs. Each gauge depth is put in the
5 min before its time (``--gauge-label end``), as the New York State Mesonet
describes its data; the runs above have it in the 5 min after, as in the
authors' file. What FLASH showed was read with
``tools/read_flash.py`` (:ref:`sec:ReadFlash`). The two are shown beside
each other and not scored against each other.

.. figure:: figures/brooklyn_ida.png
   :alt: Left, over time, the rain of the two runs, the unit flow of FLASH
         over the basin and the depth at the sensor, measured and simulated.
         Right, a map of the largest depth in the run with radar rain.
   :width: 100%

   Hurricane Ida over the basin. Drawn by ``Tests/Brooklyn/plot_ida.py``.

.. list-table::
   :header-rows: 1

   * - Rain
     - Peak, m
     - CC
     - RMSE, m
     - Peak time error, min
     - Above 0.3 m from (EDT)
   * - measured
     - 0.90
     -
     -
     -
     - 21:31
   * - radar
     - 0.73
     - 0.97
     - 0.054
     - +17
     - 21:29
   * - gauge
     - 0.81
     - 0.97
     - 0.055
     - +2
     - 21:30

- With radar rain alone the depth follows the measurement as closely over the
  storm as with the gauge, 3 km away. Its peak is lower. The two rains have
  the same total; the radar has less in the hardest half hour (47 mm, the
  gauge 58 mm).
- The peak with radar rain has a flat top: 0.731 m at 21:49 and 0.735 m at
  22:06. The +17 min is the time of the second. The measured peak, about
  21:48, is known only to within several minutes.
- In the two FLASH cells with 98 % of the basin the unit flow (CREST) is
  3.3 m3/s/km2 in the file of 21:20, 6.9 in that of 21:30 and 11.9 in that
  of 21:40. The street passed 0.15 m between 21:27 and 21:32. The rain of
  1 h reached the flash flood guidance by the file of 21:40. The unit flow
  is the highest from 30 min before the run of the model to 12 h after it,
  so mostly what the model expects. The times are those of the archived
  files, not the times at which a forecaster saw them.
- This is one storm, one basin and one sensor, run after the storm with
  measured rain. It is not a forecast.

How far the numbers hold
------------------------

The effect of the 2 m cells on these depths has not been measured. Two
sensors and three storms are a small sample.

The case, its scripts, the differences from the paper, the data sources
and their acknowledgements, and all the numbers are in ``Tests/Brooklyn``
(``README.md``). The files are downloaded by the user; none is in the
repository, so the runs are not tests. The CTest ``brooklyn_helpers``
checks the scripts on made files.

Thanks to S. Annis, M. G. Badas and G. Mascaro for publishing the complete
set-up of their study on HydroShare under CC BY 4.0
(https://doi.org/10.4211/hs.6cf42a4b61404099a3732147689f54b6), to the New
York State Mesonet for the rain record, and to the FloodNet team and the
New York City Department of Environmental Protection for their open
street-flood measurements. Thanks to the NOAA National Severe Storms
Laboratory and the University of Oklahoma for MRMS and FLASH, and to the
NOAA Open Data Dissemination program for the archive.
