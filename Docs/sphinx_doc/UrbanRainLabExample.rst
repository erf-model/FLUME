.. _sec:UrbanRainLabExample:

Benchmark: rain on a laboratory board with cube buildings
=========================================================

This example compares FLUME with measurements of rain falling on streets
between buildings. Zhang et al. (2020) let constant rain fall on an
impervious board with no buildings, with 50 cubes in line, or with 50 cubes
staggered, and measured the runoff at the outlet (:doc:`References`). The
paper is open access under CC BY. The measured hydrographs are given
only as a figure, and the case uses points digitised from it. The files are
in ``Tests/UrbanRainLab``; its ``README.md`` gives the details.

The test
--------

A board of 2.96 x 1.48 m with a slope of 1 degree along its length. Walls
stand on three sides; the water falls freely over the downstream side. The
cubes are 0.148 m wide and 0.10 m high, one in each 0.296 m square of a
10 x 5 grid, so they cover 25 % of the board. Three runs are used: no
buildings with 77.43 mm/h of rain (B-77.43), cubes in line with 79.56 mm/h
(I-79.56) and cubes staggered with 73.35 mm/h (S-73.35). Manning n is 0.045
without buildings and 0.050 with them, the values the paper fitted.

FLUME raises the bed by 0.10 m in the cells of the cubes. Rain falls on the
roofs and runs off into the streets, so at steady state the outflow is the
rain rate times the whole board. The outlet is a ``stage`` segment with its
level below the bed, which gives critical flow out. The runs use
240 x 120 cells of 0.0123 m and last 500 s. Only 0 to 500 s is compared:
the figure leaves out 500 to 1500 s, and the end of the rain in it differs
by about 80 s between runs given the same duration in the text.

Results
-------

.. figure:: figures/urban_rain_lab.png
   :alt: Outlet runoff against time for the three runs, FLUME as lines and
         the measured values as stars, 0 to 500 s.
   :width: 80%

   Outlet runoff of FLUME at 240 x 120 (lines) and measured by Zhang et
   al. (2020) (stars, digitised from their Fig. 2).

.. list-table::
   :header-rows: 1
   :widths: 16 14 14 14 14 14 14

   * - Run
     - Rain x area, mL/s
     - FLUME plateau, mL/s
     - Measured plateau, mL/s
     - t50 FLUME, s
     - t50 measured, s
     - RMS of Q / plateau
   * - B-77.43
     - 94.22
     - 94.22
     - 101.14
     - 48.7
     - 41.1
     - 0.059
   * - I-79.56
     - 96.82
     - 96.82
     - 97.21
     - 51.3
     - 46.1
     - 0.070
   * - S-73.35
     - 89.26
     - 89.26
     - 88.01
     - 53.7
     - 57.7
     - 0.043

t50 is the time the runoff reaches half its plateau. The RMS compares the
two hydrographs each divided by its own plateau, at the measured times. The
measured plateau of B-77.43 is 7 % above the rain rate times the board
area; the other two are within 1.4 %. The paper gives no reason for the
difference. FLUME reaches the plateau sooner
than the measured runs with buildings, which rise slowly over their last
15 %. The measured t50 grows from B to I to S by 17 s; FLUME's grows by
5 s. The paper's own computed lines, like FLUME, level off by about
100 s.

From 80 x 40 to 480 x 240 cells t50 changes by at most 2.9 s and the
RMS by at most 0.012; from 240 x 120 to 480 x 240 by at most 0.4 s and
0.002. The runs at 240 x 120 take 100 to 120 s on 4 ranks.

Without buildings the board is a plane, and the rising limb can be checked
against the kinematic-wave solution. With :math:`Q_e` the rain rate
:math:`i` times the board, :math:`L` = 2.96 m and :math:`S` = tan 1 degree:

.. math::

   t_e = \left(\frac{n L}{\sqrt{S}\, i^{2/3}}\right)^{3/5}, \qquad
   \frac{Q}{Q_e} = \left(\frac{t}{t_e}\right)^{5/3} \quad (t \le t_e).

For B-77.43 with n = 0.045, :math:`t_e` = 74.0 s and the runoff reaches half
of :math:`Q_e` at 48.8 s. FLUME gives 48.7 to 48.8 s at all three grids,
with an RMS difference in :math:`Q/Q_e` of 0.008.

With the paper's n, the paper's own computed line for B-77.43 reaches half
its plateau sooner, at about 37 s read from the figure; the measured run at
41 s. The n fitted to the paper's model is not the n that best fits the
measurements in FLUME.

Tests
-----

Three CTest tests, one per run, at 80 x 40 cells, and a check of the masks
(:doc:`TestCatalog`). The run without buildings is also checked against the
kinematic wave, and fails for n = 0.040 or 0.050 instead of 0.045 or for
first order. The runs with buildings fail for n = 0.015 or 0.10, or rain
12 % less, and must report 800 raised cells. Against the measurements
alone, the values of n that pass are 0.025 to 0.045 for B-77.43, 0.040 to
0.060 for I-79.56 and 0.045 to 0.080 for S-73.35 (``README.md``). They do not tell the two layouts apart, nor cubes from no cubes
at the same n, nor the free outlet from an ``outflow`` one: the outlet
hydrograph is not sensitive enough for that.
