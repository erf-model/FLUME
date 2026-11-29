.. _sec:BrooklynExample:

Brooklyn example: three storms against street-flood sensors
===========================================================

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
  the minutes of the events alone the correlations are lower (0.16 to
  0.75).
- The inlets take 117.6, 92.9 and 107.5 mm of Ophelia, Henri and Ida; the
  paper gives 121, 97 and 111 mm. Most of this is taken in shallow flow,
  where the volume depends on what reaches the inlet's cell more than on
  the coefficient, so the agreement is weak evidence for the coefficient.
- Every run closes its water balance to round-off.

The effect of the 2 m cells on these depths has not been measured. Two
sensors and three storms are a small sample.

The case, its scripts, the differences from the paper, the data sources
and their acknowledgements, and all the numbers are in ``Tests/Brooklyn``
(``README.md``). The files are downloaded by the user; none is in the
repository, so the case has no CTest.

Thanks to S. Annis, M. G. Badas and G. Mascaro for publishing the complete
set-up of their study on HydroShare under CC BY 4.0
(https://doi.org/10.4211/hs.6cf42a4b61404099a3732147689f54b6), to the New
York State Mesonet for the rain record, and to the FloodNet team and the
New York City Department of Environmental Protection for their open
street-flood measurements.
