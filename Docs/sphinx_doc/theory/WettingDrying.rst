Wetting and drying
==================

Water can reach dry ground and leave it. Four rules keep the depth
non-negative and the velocity bounded in thin water. They use one input, the
dry depth :math:`h_{\mathrm{dry}}` (``flume.dry_depth``, default
10\ :sup:`-6` m).

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Rule
     - Statement
   * - Dry cell
     - A cell with :math:`h \le h_{\mathrm{dry}}` has zero velocity in the
       fluxes, and its discharges are set to zero after each step. Its
       water is kept.
   * - Dry face
     - A reconstructed depth :math:`h^{*} \le h_{\mathrm{dry}}`
       (:ref:`sec:HydrostaticReconstruction`) is replaced by zero. The cut
       is decided once per face and used by its flux and by the bed-slope
       terms of its two cells.
   * - Outflow limit
     - The fluxes leaving a cell are scaled so the cell loses no more water
       than it holds (below).
   * - Time step
     - Dry cells do not enter the CFL condition (:doc:`TimeStep`).

The dry-face cut acts on :math:`h^{*}`, which is the same on both sides of a
face under a level surface, so water at rest stays at rest for any
:math:`h_{\mathrm{dry}}`. Where the two values straddle
:math:`h_{\mathrm{dry}}` by round-off only (4 machine epsilons of the larger
cell depth), both are cut.

Outflow limit
-------------

With :math:`F^{h}`, :math:`G^{h}` the mass fluxes, the water that leaves
cell :math:`(i, j)` in a step is

.. math::

   o_{ij} = \frac{\Delta t}{\Delta x}\left[\max(F^{h}_{i+1/2,j}, 0)
            + \max(-F^{h}_{i-1/2,j}, 0)\right]
          + \frac{\Delta t}{\Delta y}\left[\max(G^{h}_{i,j+1/2}, 0)
            + \max(-G^{h}_{i,j-1/2}, 0)\right] ,
   \qquad
   \phi_{ij} = \min\left(1,\; \frac{h_{ij}}{o_{ij}}\right) .

The three components of the flux on a face are multiplied by the
:math:`\phi` of the cell the mass flux leaves. The new depth is then at
least :math:`h_{ij} - \phi_{ij}\, o_{ij} \ge 0` for any ``flume.cfl``. Each
face still has one flux, so mass is conserved. The bed-slope term is not
scaled, and water at rest is not limited.

Without the limit, still water of depth :math:`h` with dry cells on its four
sides would end a step with :math:`h\,(1 - 4C/3)` on square cells: negative
for a CFL number :math:`C > 0.75`.

.. _sec:SkipDryCells:

Dry cells in the step
---------------------

In a town much of the grid holds no water: roofs, and streets the water has
not reached. With ``flume.skip_dry_cells = 1`` (the default) the step leaves
out arithmetic whose result is known, for states that are finite. Call a
cell *empty* when
:math:`0 \le h \le h_{\mathrm{dry}}`.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Left out
     - Why the result is the same
   * - The flux of a face between two empty cells
     - Both reconstructed depths are cut to zero (the dry-face rule), and an
       empty cell is not reconstructed at second order, so the flux is zero.
       The zeros are written without the Riemann solver.
   * - The bed-slope term of an empty cell
     - Its two face depths are zero in each direction, and at second order
       the cell is not reconstructed, so its surface has no slope inside the
       cell: both parts of the term are zero.
   * - The product of a flux with :math:`\phi = 1`
     - It is the flux itself.
   * - The momentum update of a cell whose new depth is
       :math:`\le h_{\mathrm{dry}}`
     - The dry-cell rule sets its discharges to zero whatever the momentum
       fluxes are. The depth is updated first, from the four mass fluxes.

The depth of every cell is still updated from its four faces, so a cell
that gets wet in a step is not missed, and no list or mask of dry cells is
kept: a restart, the rank count and the boxes play no part. A film at or
below :math:`h_{\mathrm{dry}}` is empty by this rule; rain, inlets and the
other sources act on it as before, since they are applied after the step. A
depth that is negative or not finite does not make a face or a bed-slope
term skipped, and the new depth of every cell is computed in full, so the
check of the state stops the run as before. Where invalid operations trap
(``amrex.fpe_trap_invalid = 1``), a momentum flux that is not finite no
longer traps in a cell that ends the step dry; the check of the state still
sees every depth. Faces on a boundary follow the same rule with their ghost
cells.

``flume.skip_dry_cells = 0`` computes every face and cell of a step that
computes fluxes. A step in which no depth is above
:math:`h_{\mathrm{dry}}` computes no flux with either value, as before. The
tests of ``Tests/DryCells`` run each case both ways and compare the
plotfiles and the water-balance log byte for byte. They show that the two
give the same results, not that the skip is taken: a run that never skipped
would pass them. That the skipped branches are taken in these cases was
shown once with one-line changes to each branch, which fail the tests
(``Tests/DryCells/README.md``).

**What it saves.** Wall time of 200 steps on 1000 x 1000 cells, flat bed,
still water 0.3 m deep, on one laptop (medians of three runs; the 6-rank
times vary by a few percent from run to run). In the town 73 % of the cells
are roofs.

.. list-table::
   :header-rows: 1
   :widths: 28 12 12 16 16 16

   * - Case
     - Order
     - Ranks
     - 0 (s)
     - 1 (s)
     - Ratio
   * - Town, 73 % dry
     - 1
     - 1
     - 6.8
     - 4.6
     - 1.47
   * - Town, 73 % dry
     - 1
     - 6
     - 3.7
     - 2.9
     - 1.29
   * - Town, 73 % dry
     - 2
     - 1
     - 21.7
     - 15.8
     - 1.37
   * - Town, 73 % dry
     - 2
     - 6
     - 9.5
     - 7.8
     - 1.21
   * - No dry cell
     - 1
     - 1
     - 9.5
     - 9.7
     - 0.98
   * - No dry cell
     - 1
     - 6
     - 4.3
     - 4.5
     - 0.95
   * - No dry cell
     - 2
     - 1
     - 35.9
     - 36.3
     - 0.99
   * - No dry cell
     - 2
     - 6
     - 13.7
     - 14.3
     - 0.96

A run with no dry cell pays for the tests: 1 to 5 % here. The gain is less
than the share of dry cells, because a dry cell was already cheaper than a
wet one, the zeros are still written, and the fills of ghost cells, the
check of the state and the output still visit every cell. The time step is
not changed. Leaving boxes that are all building out of the grid is not
done. These numbers are not from a test, and the Brooklyn runs of
:doc:`../BrooklynExample` have not been timed with this option.

Limitations
-----------

* Where :math:`\phi < 1` the scheme is no longer the plain HLLC scheme in
  that cell for that step.
* The first-order scheme damps the motion of a moving shoreline; the
  second-order scheme damps it much less (:doc:`../Verification`).
* A retreating shore leaves a film at or below :math:`h_{\mathrm{dry}}` on
  the bed, which stays until water flows over it again.
* With ``flume.dry_depth = 0`` a front on a dry bed carries a trace of water
  ahead of it, one cell per step.
