.. _sec:EATest4Example:

Benchmark: Environment Agency Test 4 against LISFLOOD-FP 8.0
============================================================

This example compares FLUME with another flood solver on a published
benchmark. Test 4 of the Environment Agency 2D benchmarks (Néelz and Pender
2013) floods a dry, flat floodplain through a breach. The set-up and the
LISFLOOD-FP 8.0 results are those that Shaw et al. (2021) published with
their paper, under CC BY 4.0 (:doc:`References`). The files are in
``Tests/EATest4``; its ``README.md`` gives the details.

The test
--------

A floodplain of 1000 x 2000 m, flat at 0 m, dry, with Manning n = 0.05.
Water enters through a 20 m breach in the middle of the west side
(y = 990 to 1010 m). The inflow is zero to 300 s, rises linearly to
20 m\ :sup:`3`/s at 1 h, is held to 4 h and falls to 0 at 5 h. The rest of
the west side is a wall; the other sides are free outflow. The run is 5 h.
Depth and speed are written at six points, and the depth along a line
through the breach at 1 h.

LISFLOOD-FP gives results at 5 m for three of its solvers: ACC (local
inertial), FV1 (first-order finite volume) and DG2 (second-order
discontinuous Galerkin). ``Tests/EATest4/prepare_ea4.py`` downloads the
set-up from Zenodo and fails if the FLUME deck differs from it in the run
time, n, the breach position, the inflow, which sides are free or the points.

Results
-------

.. figure:: figures/ea_test4.png
   :alt: Depth and speed at points 1, 3, 5 and 6 over 5 h and the depth
         along the line at 1 h, for LISFLOOD-FP ACC, FV1 and DG2 and FLUME,
         all at 5 m.
   :width: 100%

   Depth and speed at points 1, 3, 5 and 6 over 5 h (as in Fig. 6 of Shaw et
   al. 2021) and the depth along the line at 1 h (Fig. 7), at 5 m.

FLUME at 5 m less LISFLOOD-FP at 5 m, over the six points:

.. list-table::
   :header-rows: 1
   :widths: 22 20 20 18 20

   * - Against
     - RMS depth, mm
     - Peak depth, mm
     - Arrival, s
     - RMS speed, m/s
   * - ACC
     - 0.6 to 1.7
     - -0.3 to +1.5
     - -9 to +36
     - 0.001 to 0.032
   * - FV1
     - 2.4 to 5.0
     - +0.1 to +3.6
     - +55 to +273
     - 0.002 to 0.053
   * - **DG2**
     - **0.4 to 1.5**
     - **-0.1 to +1.7**
     - **-43 to -4**
     - **0.0015 to 0.009**
   * - ACC less DG2
     - 0.8 to 1.4
     - -0.2 to +0.6
     - -58 to -21
     - 0.002 to 0.023

The arrival is the time the depth reaches 0.01 m, interpolated between
samples (LISFLOOD-FP writes the points every 60 s). Along the line at 1 h
FLUME differs from DG2 by 6.1 mm RMS and its front is at 392.5 m, as in DG2
(ACC 397.5 m, FV1 422.5 m). Most of that RMS is in the first cells beside
the breach, where the depth depends on how each code brings the inflow in;
over x >= 50 m FLUME differs from DG2 by 1.2 mm (ACC 2.7 mm, FV1 9.8 mm).
The water balance closes to below 2e-10 m\ :sup:`3`. At 5 h FLUME holds
265,382 m\ :sup:`3`; DG2 holds 265,650 m\ :sup:`3`.

The full run at 5 m takes 193 s on 4 ranks; at 10 m, 18.5 s.

Tests
-----

Two CTest tests check FLUME against DG2 (:doc:`TestCatalog`): the six
points over 5 h at 10 m, and the line at 1 h at 5 m. Each fails for a run
with n = 0.045 instead of 0.05 or with first order. The points test also
fails when the same inflow enters through a 10 m or a 40 m breach.
