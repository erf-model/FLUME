.. _sec:BurnScarExample:

One storm on a burned catchment
===============================

This example runs one storm four times on a steep catchment: unburned,
burned at low severity, half burned, and burned at high severity. It shows
what the burn severity input (:ref:`sec:BurnSeverity`) does to a flood: the
peak outflow, when it comes, and how long a road and two assets below the
burned slopes stand in water. The catchment is synthetic and stands for no
real place. The files are in ``Tests/BurnScar``; its ``README.md`` gives
the details.

The water is clear water. A storm on a fresh burn scar carries ash, soil
and rock and can become a debris flow: deeper, faster and denser than
clear water. This example does not model it; the debris-flow friction
of :ref:`sec:DebrisFriction` is not used here. A debris flow could reach
the assets sooner and stand deeper on them than the clear water here.

The catchment
-------------

A valley 600 m long falls at 6 % to a road that crosses it on an
embankment 2 m high, with a box culvert of 0.45 x 0.45 m under it. Below
the road the valley opens onto a flat that falls at 2 %. The valley sides
rise at 30 % at the floor edge and steepen to 60 % towards ridges 63 m
above the floor edge.
The grid is 60 x 120 cells of 5 m.

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - Item
     - Value
   * - Assets
     - The road, overtopped when the water stands 0.02 m over its crest
       (4.3 m); a transformer pad on the floor above the road, flooded when
       the water reaches the transformer base 0.05 m over the pad
       (3.625 m); a power pole in the stream below the road, flooded at
       0.04 m of water (1.365 m). A gauge on each, with its critical level
       (:ref:`sec:AssetLevels`).
   * - Soil and cover
     - Sandy loam under Green-Ampt (:math:`K_s` = 10.922 mm/h), a canopy
       of 2 mm, Manning n = 0.06 (an illustration).
   * - Burned
     - The catchment above the road: class 1 (low) everywhere, class 3
       (high) everywhere, or class 3 east of the axis (half burned). The
       road and the flat below it stay unburned.
   * - Burn factors
     - Conductivity, Manning and canopy: 0.8, 0.9, 0.7 for class 1; 0.3,
       0.5, 0.1 for class 3. Synthetic: an illustration, not values for
       use.
   * - Rain
     - 6 mm/h for 30 min, a burst of 60 mm/h for 15 min, 6 mm/h for
       30 min: 21 mm.

Results
-------

.. figure:: figures/burn_scar.png
   :alt: Left: plan of the catchment with the highest depth of the
         high-severity run, the road, the pad and the pole. Middle: the
         rain, and the outflow of the four runs against time. Right: the
         time the road, the pad and the pole stood flooded in each run.
   :width: 100%

   (a) The highest depth of the high-severity run on the bed contours
   (every 5 m), with the road and the gauges. (b) The rain, and the
   outflow through the southern side of each run (mean over 60 s).
   (c) The time each asset stood above its critical level.

.. list-table::
   :header-rows: 1
   :widths: 16 14 12 14 14 14 14

   * - Run
     - Peak outflow, m\ :sup:`3`/s
     - Peak at, min
     - Volume out, m\ :sup:`3`
     - Road overtopped, min
     - Pad flooded, min
     - Pole flooded, min
   * - unburned
     - 0.033
     - 62.0
     - 51.1
     - 0
     - 0
     - 0
   * - low
     - 0.306
     - 55.5
     - 274.8
     - 0
     - 0
     - 16.9
   * - half burned
     - 0.572
     - 50.4
     - 636.3
     - 0
     - 12.0
     - 25.6
   * - **high**
     - **1.102**
     - **50.7**
     - **1225.2**
     - **5.9**
     - **23.9**
     - **33.9**

At high severity the peak is 33 times that of the unburned catchment
(23 times on cells of 2.5 m) and
comes 11 minutes sooner; the pond behind the road rises over the pad and
then over the road. Half burned gives about half the peak and the runoff
of the fully burned catchment.

**What is exact.** At every line of the water-balance log, in every run:
the rain and the canopy store against their closed forms (to
:math:`3 \times 10^{-12}` m\ :sup:`3`); no water on the surface until the
Green-Ampt ponding time of the scaled conductivity (2180.6 s unburned,
2041.4 s at low severity, 1800 s, the start of the burst, half burned and
at high), and
water one step later; and the infiltrated volume at least the Green-Ampt
loss of cells whose water runs off at once, so the runoff is at most the
rain less the canopy less that loss.

**The order of the sources on steep slopes.** That bound holds to
round-off with ``flume.sources_in_stages = 0``, where the rain is added
after the stages just before the infiltration, so a cell takes its new
rain into the soil before any of it moves. With the default (``1``) the
rain is added on the first stage and the stages move part of it downhill
before the infiltration acts: the unburned run falls short of the bound
by :math:`5.1 \times 10^{-5}` of it just after ponding. The default
converges in time here, to about 6 % at CFL 0.45. Unburned, its volume out is 51.1, 49.6, 49.0 and
48.7 m\ :sup:`3` at CFL 0.45, 0.2, 0.1 and 0.05; with ``0`` it is 282.7,
242.3, 203.8 and 166.0 m\ :sup:`3`. With ``0`` Manning friction also
acts only after the stages, so the thin film on the steep sides
accelerates through both stages with nothing to slow it.

**Grid.** On cells of 2.5 m the high run changes its peak outflow by
0.72 %, its volume out by 0.93 %, and the times over the road and the pad
by 0.08 % and 0.56 %. The pole, in a stream two cells wide on 5 m, stands
flooded 14 % longer (38.6 min). The unburned run, a thin film on the
sides, is more sensitive: 27 % more volume out and a 47 % higher peak on
2.5 m. Two grids are a consistency check, not an estimate of the error.

Run it
------

.. code-block:: bash

   cd <build>
   ctest -R burn_scar --output-on-failure

The tests need MPI and are not registered in Debug builds. Each run on
5 m takes 1.6 to 3.6 s, the run on 2.5 m 21 s, in Release on 4 ranks.
The test catalogue
(:doc:`TestCatalog`) lists what each test checks.
