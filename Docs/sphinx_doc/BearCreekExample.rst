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

The result is a limit of the model, not a match. With Green-Ampt soil from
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
