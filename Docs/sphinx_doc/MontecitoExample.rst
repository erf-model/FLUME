.. _sec:MontecitoExample:

Montecito: debris flows against mapped inundation
=================================================

This case compares FLUME's debris-flow friction (:ref:`sec:DebrisFriction`)
with a mapped field event. On 9 January 2018 intense rain on the scar of
the Thomas Fire, three weeks old, sent debris flows more than 3 km down the
alluvial fans of Montecito, California. They killed 23 people and damaged
408 homes. Kean et al. (2019) mapped the inundation and the peak flow
depths and released them as a data set for runout models. Barnhart et al.
(2021) ran RAMMS, FLO-2D and D-Claw on three domains of the fans and scored
each run against those maps (:doc:`References`).

FLUME runs the same three domains with the same volumes, the same inflow
method and the same score. The files are in ``Tests/Montecito``; its
``README.md`` gives the details, the sources, the downloads and how to run
it.

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Item
     - Value
   * - Domains
     - Montecito Creek; San Ysidro and Oak Creeks; Romero and Buena Vista
       Creeks: the convex hull of each group's mapped inundation, grown by
       100 m (6.7, 6.1 and 7.8 km\ :sup:`2`; Barnhart 7.0, 5.7 and
       5.6 km\ :sup:`2`).
   * - Bed
     - 5 m cells from the USGS 1 m DEM of the survey of 11 January 2018,
       less an interpolated surface of the mapped deposit depths
       (757,000 m\ :sup:`3`). Cells the 1 m surveys leave empty take the
       10 m DEM on land and :math:`-2` m at sea; the sea is not scored.
       Barnhart's 2015 bed before the event is licensed.
   * - Inflows
     - A line across each channel where a burned basin enters its domain,
       from a priority-flood drainage of the USGS 10 m DEM; two per domain.
       Barnhart's volumes (531,000, 522,000 and 332,000 m\ :sup:`3`),
       split by the shares of Gartner et al. (2014, Eq. 3); a triangle
       hydrograph with the peak :math:`Q_p = 0.1 V^{5/6}` of Rickenmann
       (1999, Eq. 1) at mid-duration.
   * - Runs
     - Clear water at Manning :math:`n = 0.027` (A); quadratic friction
       with FLO-2D's expert values (B) and with the values of FLO-2D's best
       run in each domain (C); Voellmy friction with RAMMS's expert values
       (D) and best values (E). 7200 s, second order.

.. figure:: figures/montecito.png
   :alt: Three maps of the fans, one per domain: the cells inundated
         deeper than 0.5 m in run B and on the map, and the peak-depth
         points coloured by the depth error.
   :width: 100%

   Run B, after 2 h: cells deeper than 0.5 m in both the run and the map
   (blue), in the run only (orange) and on the map only (grey), and the
   peak-depth points coloured by model minus observed depth. Drawn by
   ``Tests/Montecito/plot_montecito.py``.

The score
---------

A cell is inundated where its peak depth is above 0.5 m.
:math:`\Omega_{Tm} = (FP + FN)/(TP + FP + FN)` is one minus the threat
score; :math:`\Delta_o` and :math:`\Delta_u` sum the depths the model gives
above and below the observed ones at the peak-depth points. The paper does
not agree with itself on two points, so the case prints both readings:

- Eq. 8 of the paper weights inundation and depth equally,
  :math:`C_m = (2\Omega_{Tm} + \Delta_o + \Delta_u)/4`. The 18 values of
  :math:`C_m` in its Table 2 all follow
  :math:`0.5\,\Omega_{Tm} + 0.125\,(\Delta_o + \Delta_u)` instead, to within
  0.0007, the rounding of the table; Eq. 8 gives 0.06 to 0.13 more. The
  table's weights are Eq. 8 with the depth term halved. The column "Cm Tab 2" uses the weights of the table and is the
  one to compare with it.
- The text divides :math:`\Delta_o` and :math:`\Delta_u` by the sum of all
  residuals, which would make them add to 1; the rows of Table 2 do not.
  The case divides them by the sum of the observed depths, our reading.

What it shows
-------------

Lower is better for every column but the threat score. Barnhart's rows are
the best overall simulation of each model in each domain, out of samples
of hundreds of runs.

.. list-table::
   :header-rows: 1

   * - Domain
     - Run
     - :math:`\Omega_{Tm}`
     - :math:`\Delta_o`
     - :math:`\Delta_u`
     - Cm Eq. 8
     - Cm Tab 2
     - Threat score
   * - Montecito
     - FLUME A
     - 0.476
     - 0.191
     - 0.311
     - 0.363
     - 0.301
     - 0.524
   * -
     - FLUME B
     - 0.395
     - 0.473
     - 0.122
     - 0.346
     - **0.272**
     - **0.605**
   * -
     - FLUME C
     - 0.408
     - 0.444
     - 0.125
     - 0.346
     - **0.275**
     - **0.592**
   * -
     - FLUME D
     - 0.668
     - 0.260
     - 0.486
     - 0.520
     - 0.427
     - 0.332
   * -
     - FLUME E
     - 0.411
     - 0.484
     - 0.114
     - 0.355
     - 0.280
     - **0.589**
   * -
     - best of Barnhart
     - 0.418 (FLO-2D)
     - 0.138 (D-Claw)
     - 0.202 (RAMMS)
     - 0.341 (FLO-2D)
     - 0.275 (FLO-2D)
     - 0.582 (FLO-2D)
   * - San Ysidro
     - FLUME A
     - 0.557
     - 0.212
     - 0.406
     - 0.433
     - 0.356
     - 0.443
   * -
     - FLUME B
     - 0.383
     - 0.923
     - 0.051
     - 0.435
     - **0.313**
     - **0.617**
   * -
     - FLUME C
     - 0.424
     - 0.489
     - 0.145
     - 0.370
     - **0.291**
     - **0.576**
   * -
     - FLUME D
     - 0.635
     - 0.561
     - 0.280
     - 0.528
     - 0.423
     - 0.365
   * -
     - FLUME E
     - 0.503
     - 0.375
     - 0.309
     - 0.422
     - 0.337
     - 0.497
   * -
     - best of Barnhart
     - 0.487 (D-Claw)
     - 0.281 (D-Claw)
     - 0.249 (FLO-2D)
     - 0.409 (D-Claw)
     - 0.327 (D-Claw)
     - 0.513 (D-Claw)
   * - Romero
     - FLUME A
     - 0.649
     - 0.189
     - 0.442
     - 0.482
     - 0.403
     - 0.351
   * -
     - FLUME B
     - 0.568
     - 0.562
     - 0.219
     - 0.479
     - **0.382**
     - **0.432**
   * -
     - FLUME C
     - 0.576
     - 0.355
     - 0.295
     - 0.450
     - **0.369**
     - **0.424**
   * -
     - FLUME D
     - 0.700
     - 0.312
     - 0.400
     - 0.528
     - 0.439
     - 0.300
   * -
     - FLUME E
     - 0.621
     - 0.449
     - 0.259
     - 0.487
     - 0.399
     - 0.379
   * -
     - best of Barnhart
     - 0.614 (D-Claw)
     - 0.312 (FLO-2D)
     - 0.398 (D-Claw)
     - 0.485 (D-Claw)
     - 0.396 (D-Claw)
     - 0.386 (D-Claw)

Bold, in the Cm Tab 2 and threat-score columns only: equal to or better
than the best of the three models. The "best of
Barnhart" row takes each column's best value over their three best runs,
so it is not one run.

- **Inundation.** FLUME's threat score is above the best of the three
  models in 7 of the 9 runs of B, C and E. The Voellmy run with the expert
  values (D) spreads too little on every domain; clear water (A) spreads
  less than the debris runs.
- **Depth.** FLUME runs deeper than observed: its :math:`\Delta_o` is the
  largest. On the Montecito domain, run B, the peak depth is close to the
  observed one on the lower fan and 1.9 m above it, on average, in the
  kilometre below the canyon mouth. A bed without the deposit subtraction,
  or inflow lines 200 m further up and twice as long, changes that by less
  than 0.1 m. The same volume at a quarter of the Rickenmann peak, four
  times as long, brings it to +0.5 m (median +0.2 m), with Cm Tab 2 0.248.
  The friction changes it too: the Voellmy runs D and E stand 0.7 to
  0.8 m lower than B. By continuity, the mapped sections in that
  kilometre (43 to 287 m wide, observed depths 1.45 m on average) carry
  about 250 to 1,700 m\ :sup:`3`/s at 4 m/s and 420 to
  2,800 m\ :sup:`3`/s at 6.8 m/s, the top of the speeds Kean et al. (2019)
  measured in the source basins, against the Rickenmann peak of about
  4,500 m\ :sup:`3`/s; a quarter of that peak lies within both ranges.
  The bound uses the mean of the point depths, so it is an estimate. The Rickenmann triangle puts each basin's volume
  through in about 3 minutes; Barnhart's models used the same triangle
  with a smaller :math:`\Delta_o`, so the peak is not the only cause. The
  peak test is a sensitivity test, not Barnhart's method; the table keeps
  the Rickenmann peak.
- **Combined.** With the weights of Table 2 FLUME's best run is at or
  below the best Cm of each domain: 0.272 against 0.275, 0.291 against
  0.327, 0.369 against 0.396. With Eq. 8 it is below the best on San
  Ysidro (0.370 against 0.409) and Romero (0.450 against 0.485) and
  0.005 above it on Montecito (0.346 against 0.341).
- **Mass.** The water-balance residual of every run is below
  :math:`4 \times 10^{-10}` m\ :sup:`3`.

Limits
------

- The bed after the event less an interpolated deposit is not Barnhart's
  bed before it.
- The inflow points come from the drainage; Barnhart shows theirs only on
  a map. The basins found are 7 to 23 % smaller than theirs.
- The concentration is fixed per domain; the flow does not deposit or
  erode, and buildings are not in the bed, as in Barnhart et al. (2021).
- The two readings of the score are questions for the authors.

Data and acknowledgements
-------------------------

The case uses the debris-flow inundation and damage data of Kean et al.
(2019, U.S. Geological Survey data release,
https://doi.org/10.5066/P9JQJU0E, public domain), the 1 m and 1/3
arc-second DEMs of the USGS 3D Elevation Program (public domain), and the
soil burn severity map of the Thomas Fire from the USDA Forest Service
BAER Imagery Support Program (CC BY 4.0). None of them is in the
repository; ``Tests/Montecito/README.md`` gives the downloads. We thank
Jason Kean, Dennis Staley and their co-authors at the USGS and the
California Geological Survey for mapping the event and releasing the
data; Katherine Barnhart and her co-authors for the multi-model study this
case follows; the USGS 3D Elevation Program; and the USDA Forest Service
and its BAER teams.

The case needs about 3.3 GB of downloads and is not a CTest;
``montecito_helpers`` checks its parts (:doc:`TestCatalog`). The numbers
are what the runs give in double precision.
