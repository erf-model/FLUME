.. _sec:LasFloresExample:

A burned basin under a real storm: Las Flores Canyon
====================================================

This example sets up a real burned basin from open US data and runs it
under a real storm. Las Flores Canyon drains the front of the San Gabriel
Mountains above Altadena, California, inside the scar of the Eaton Fire of
January 2025. The storm of 13 and 14 February 2025 was the first large one
on the scar. The case runs that storm, from two rain gauges and from
radar, and the 2-year 1-hour design storm, each with the burn severity
input (:ref:`sec:BurnSeverity`) and without it: eight runs. It reports the
discharge through the valley at a road crossing above the debris basin:
the runs start at the grid row of the crossing, so the water that leaves
across their south side is that discharge.
The files are in ``Tests/EatonLasFlores``; its ``README.md`` gives the
details, the sources and how to run it.

It is not a validation: no discharge was measured in the canyon during the
storm. The water is clear water. A storm on a fresh burn scar carries ash,
soil and rock and can turn into a debris flow, which this example does not
model (:ref:`sec:DebrisFriction` is not used here).
For this basin the Watershed Emergency Response Team (WERT) of CAL FIRE
and the California Geological Survey estimated a 2-year peak of
147 ft\ :sup:`3`/s of clear water and 1373 ft\ :sup:`3`/s of debris flow.

The basin
---------

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - Item
     - Value
   * - Grid
     - 180 x 490 cells of 5 m in UTM zone 11N; bed from the USGS 3DEP 1 m
       DEM (``tools/prepare_rasters.py``).
   * - Basin
     - The cells that drain to the Las Flores debris basin after a priority
       flood on D8 directions: 1.15 km\ :sup:`2` (WERT 0.43 mi\ :sup:`2`,
       1.11 km\ :sup:`2`), relief 804 m; 1.12 km\ :sup:`2` of it lies
       above the crossing, in the run domain of 180 x 429 cells. A canopy
       store of
       :math:`10^5` mm on every cell outside it keeps the rain there off the
       ground.
   * - Soil
     - Green-Ampt from SSURGO map units, with the conductivity and suction
       of each texture from Rawls et al. (1983) in the EPA SWMM manual;
       rock outcrop takes no water. 90 % of the basin is a rock outcrop and
       gravelly loam complex: basin mean conductivity 3.15 mm/h. The soil
       starts at field capacity, its porosity that of the whole soil
       (coarse fragments included); conductivity and deficit are means
       with rock as 0.
   * - Friction
     - Manning n of each NLCD 2021 class; shrub, most of the basin, 0.40.
   * - Burn
     - The BAER soil burn severity map (``tools/prepare_burn.py --source
       barc``): 82 % of the basin moderate, 15 % low. Conductivity factor
       0.75 on moderate and high severity, from the Los Angeles County
       Hydrology Manual (2006, Eq. 6.3.3) at the peak radar intensity;
       Manning and canopy factors 1, for want of a source.
   * - Rains
     - The 2-year 1-hour storm of NOAA Atlas 14 (29.2 mm, peak 15-minute
       intensity 56.8 mm/h); the Eaton Canyon and Devils Gate gauges of
       Los Angeles County (62 and 63 mm from 18:00 to 03:00 UTC, peak
       15-minute 31.2 and 42.3 mm/h); NOAA MRMS radar (31.6 mm, 9.55 mm/h).

Results
-------

.. figure:: figures/las_flores.png
   :alt: Four columns, one for each rain: the basin rain intensity above,
         the discharge at the road crossing burned and unburned below.
   :width: 100%

   Above: the rain on the basin. Below: the discharge at the road
   crossing (mean over 60 s), burned and unburned, with the peaks.

.. list-table::
   :header-rows: 1
   :widths: 22 14 14 12 14

   * - Run
     - Rain, mm
     - Peak, m\ :sup:`3`/s
     - Peak at, h
     - Volume, m\ :sup:`3`
   * - design, burned
     - 29.2
     - **10.52**
     - 1.00
     - 19892
   * - design, unburned
     - 29.2
     - 9.95
     - 1.02
     - 18589
   * - Eaton Canyon gauge, burned
     - 62.2
     - **5.58**
     - 7.53
     - 34337
   * - Eaton Canyon gauge, unburned
     - 62.2
     - 5.30
     - 7.54
     - 30070
   * - Devils Gate gauge, burned
     - 63.0
     - **8.12**
     - 7.41
     - 37119
   * - Devils Gate gauge, unburned
     - 63.0
     - 7.81
     - 7.41
     - 32793
   * - MRMS, burned
     - 31.6
     - **0.77**
     - 7.93
     - 2976
   * - MRMS, unburned
     - 31.6
     - 0.28
     - 8.38
     - 819

Under the gauge and design rains, 10 to 23 times the conductivity of the
soil, the burn raises the peak by 4 to 6 % and the volume by 7 to 14 %:
most of the rain runs off either way. Under the radar rain, close to the
conductivity, it gives 2.75 times the peak. The design peak, 10.52
m\ :sup:`3`/s (371 ft\ :sup:`3`/s), is 2.5 times the clear-water
estimate in the WERT report and close to its estimate of bulked flow
(341 ft\ :sup:`3`/s); these are estimates by different methods, not
measurements. The water-balance residual is at most
:math:`6.4 \times 10^{-15}` of the rain in every run.

Run it
------

The case needs about 1.5 GB of downloads (``prepare_las_flores.py
--download``) and is not a CTest. Two tests check its parts:
``las_flores_helpers`` checks the helpers of the preparation script
against values worked by hand (registered only when the Python that CMake
finds has numpy), and ``las_flores_basin_rain`` checks the
canopy store that keeps the rain on the basin only against its closed
form.

.. code-block:: bash

   cd <build>
   ctest -R las_flores --output-on-failure

The test catalogue (:doc:`TestCatalog`) lists what each test checks.
