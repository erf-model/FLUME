.. _sec:ManholeExample:

Manhole example: flow out of a surcharged manhole in the laboratory
===================================================================

This example compares the exchange by head between the drainage network
and the surface (``flume.sewer.exchange = head``, :ref:`sec:Sewer`) with
laboratory measurements. The measurements are those of Brazier, Shucksmith
and Nichols on the 1:6 scale pipe, manhole and floodplain of the University
of Sheffield, published openly by the Co-UDlabs project (:doc:`References`).

A pump feeds the 75 mm pipe with Q3. A valve on the downstream pipe cuts
its flow to Q4. The pipe surcharges, and Qe = Q3 - Q4 leaves through the
0.24 m manhole onto an 8.2 m by 4 m floodplain. On some tests water also
flows over the floodplain (Q1). Every test is steady.

The rig is modelled whole:

- SWMM routes the pipe: a junction at the upstream transducer, the manhole
  junction and an outfall at the downstream transducer held at the
  measured pressure head;
- the manhole is a SWMM bottom orifice from the manhole junction to an
  outfall at the rim, listed in the nodes file, so that the outfall takes
  the level of the floodplain cell over the manhole as its stage;
- FLUME carries the floodplain on 41 x 20 cells of 0.2 m, with the surface
  inflow on the upstream side and the downstream side open.

The network has no inlets: with ``exchange = head`` an outfall in the nodes
file couples the network to the surface.

Fit, then predict
-----------------

Two coefficients are fitted on the 46 tests with no surface inflow
(NG_NSF) and held for the 12 tests with surface inflow (NG_SF):

- ``C``, the discharge coefficient of the orifice;
- ``K``, the entry loss of the downstream pipe (SWMM ``[LOSSES]``), which
  sets the head in the manhole above the downstream pressure.

A search on two grids gives ``C`` = 0.0725 and ``K`` = 0.25, with a root
mean square error in Qe of 0.340 l/s on NG_NSF. This ``C`` is inside the
point-wise range 0.062 to 0.074 that Rubinato et al. (2022) give for the
same manhole. The depth over the manhole is FLUME's own; it is not taken
from the measurements.

With these coefficients, Qe error is the model less the measurement:

.. list-table::
   :header-rows: 1

   * - Series
     - Tests
     - Mean error, l/s
     - RMS error, l/s
     - Within 0.35 l/s
   * - NG_NSF, Qe of 1 l/s or more (fit)
     - 39
     - +0.033
     - 0.321
     - 25
   * - NG_NSF, Qe below 1 l/s (fit)
     - 7
     - -0.409
     - 0.428
     - 1
   * - **NG_SF, Qe of 1 l/s or more (prediction)**
     - **6**
     - **+0.149**
     - **0.251**
     - **5**
   * - NG_SF, Qe below 1 l/s (prediction)
     - 6
     - -0.438
     - 0.443
     - 1

0.35 l/s is about the flow meters' 2.5 % of Q3 and Q4 carried to Qe as
independent errors (0.27 to 0.36 l/s over the tests).

The coefficients hold for cells of 0.2 m, about the area of the manhole.
The outflow enters one cell, and the depth over the manhole is a mound of
that size: on cells of 0.1 m it is about 40 % higher and Qe 4 to 17 %
lower with the same coefficients.

What the runs show:

- Where the manhole surcharges well, the prediction holds. For the six
  NG_SF tests with Qe from 1.7 to 2.7 l/s, FLUME is within -13 % to +16 %
  of the measurement. The surface inflow raises the depth over the manhole
  and lowers Qe; the model carries this through FLUME's surface depth, with
  no coefficient changed.
- Where Qe is below 1 l/s, no water leaves the manhole in the model. The
  head in the manhole, the downstream pressure head plus the entry loss and
  the friction of the downstream pipe, stays at or below the rim. In the rig, water leaves at 0.15 to 0.6 l/s. With surface inflow
  (NG_SF tests 8 to 13) the model instead takes 0.16 l/s from the surface
  into the manhole, by the weir law of SWMM's orifice.
- At the switch between the orifice and the weir law the flow jumps by
  about 20 %, and in five tests Qe alternates between the two every few
  SWMM steps; the mean lies between them.
- The head 0.35 m upstream of the manhole is within 0.07 m of the
  measurement in the tests with surface inflow, and up to 0.13 m above it
  in the tests with the largest Qe. In those tests the pressure recovers as
  the flow slows past the manhole; SWMM gives the junction one head, with
  no balance of velocity heads between its pipes, and cannot show this.

The case, its scripts, the reading of the data, the per-test numbers and
the checks are in ``Tests/Manhole`` (``README.md``). Four tests run in CTest
(``sewer_manhole_*``, :doc:`TestCatalog`), three of them predictions.

Thanks to K. Brazier, J. Shucksmith and A. Nichols for publishing these
measurements under CC BY 4.0 (https://doi.org/10.5281/zenodo.10683906), and
to the Co-UDlabs project, funded by the European Union's Horizon 2020
research and innovation programme under grant agreement 101008626. The pipe
is routed by EPA SWMM; thanks to its authors and to the U.S. Environmental
Protection Agency, whose use here does not imply endorsement.
