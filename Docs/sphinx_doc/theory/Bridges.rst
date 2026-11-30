.. _sec:Bridges:

Bridges
=======

A bridge (``flume.bridges.*``) is a straight line of cell faces, along x or
along y, under a deck: a road or rail bridge over a channel or a street,
narrower than a cell. The deck spans from the low chord, its underside, to
the high chord, its top. While the water is below the low chord the bridge
changes nothing. Once the water reaches the deck the flux of each face is
blended with the law of the bridge: the discharge through the opening under
the deck plus the discharge over the deck.

.. math::

   q = q_O + q_W , \qquad
   q_O = C_O\, y \sqrt{2 g\, (H - \max(T, y))} , \qquad
   y = \min\!\left(\max\!\left(T,\ \tfrac{2}{3} H\right),\ D\right) ,

.. math::

   q_W = C_W\, y' \sqrt{2 g\, (H' - y')} , \qquad
   y' = \max\!\left(T',\ \tfrac{2}{3} H'\right) , \qquad
   H' = H - (z_h - z_f) , \quad T' = T - (z_h - z_f) ,

.. math::

   H = \max(\eta_L, \eta_R) - z_f , \quad
   T = \min(\eta_L, \eta_R) - z_f , \quad
   D = z_l - z_f , \quad
   z_f = \max(z_{b,L}, z_{b,R}) .

.. list-table:: Symbols
   :header-rows: 1
   :widths: 18 18 64

   * - Symbol
     - Unit
     - Meaning
   * - :math:`q`
     - m\ :sup:`2`/s
     - Discharge of the law per metre of face, from the cell with the
       higher surface to the other.
   * - :math:`q_O`, :math:`q_W`
     - m\ :sup:`2`/s
     - Discharge through the opening and over the deck. :math:`q_O` is 0
       when :math:`H \le 0` or :math:`T \ge H`, :math:`q_W` when
       :math:`H' \le 0`.
   * - :math:`\eta_L`, :math:`\eta_R`
     - m
     - Surface elevation, :math:`h + z_b`, of the two cells of the face.
   * - :math:`z_{b,L}`, :math:`z_{b,R}`
     - m
     - Bed elevation of the two cells of the face.
   * - :math:`z_f`
     - m
     - Bed of the face: the higher bed of its two cells.
   * - :math:`z_l`
     - m
     - Low chord, the underside of the deck (``flume.bridges.<name>.low_chord``).
   * - :math:`z_h`
     - m
     - High chord, the top of the deck (``flume.bridges.<name>.high_chord``).
   * - :math:`H`, :math:`T`
     - m
     - Head and tail water: the higher and the lower surface over the bed of
       the face.
   * - :math:`D`
     - m
     - Height of the opening: the low chord over the bed of the face. Above 0.
   * - :math:`y`
     - m
     - Depth of the water in the opening.
   * - :math:`H'`, :math:`T'`, :math:`y'`
     - m
     - Head, tail water and depth over the deck, from the high chord.
   * - :math:`C_O`
     - none
     - Coefficient of the opening (``flume.bridges.<name>.opening_coefficient``).
   * - :math:`C_W`
     - none
     - Coefficient of the deck (``flume.bridges.<name>.deck_coefficient``).
   * - :math:`w`
     - none
     - Weight of the law in the flux of the face (below).
   * - :math:`g`
     - m/s\ :sup:`2`
     - Gravity (``flume.gravity``).
   * - :math:`\Delta x_n`
     - m
     - Cell size across the bridge.
   * - :math:`\Delta t`
     - s
     - Time step of the stage.

**Why this form for the opening.** :math:`q_O` is the law of a culvert
(:ref:`sec:Culverts`) for a barrel 1 m wide and :math:`D` high, with no
length. Water that stands at the head :math:`H` and leaves with the depth
:math:`y` has, without losses, the velocity
:math:`\sqrt{2 g (H - \max(T, y))}`. Three cases follow:

.. math::

   q_O = C_O \left(\tfrac{2}{3}\right)^{3/2} \sqrt{g}\; H^{3/2}
   \qquad \left(T \le \tfrac{2}{3} H < D\right) ,

critical flow under the deck. The depth in the opening is below the low
chord, but the water upstream may be above it: :math:`D < H < 1.5\,D`. That
happens only while :math:`w < 1` (below), so the flux there is a blend;

.. math::

   q_O = C_O\, T \sqrt{2 g\, (H - T)}
   \qquad \left(\tfrac{2}{3} H < T < D\right) ,

an opening drowned from the outlet; and

.. math::

   q_O = C_O\, D \sqrt{2 g\, (H - \max(T, D))}
   \qquad \left(\max(T, \tfrac{2}{3} H) \ge D\right) ,

a full opening, flowing under pressure, free at the outlet
(:math:`T < D`) or drowned (:math:`T \ge D`). The forms meet where the
cases change, and the discharge falls to 0 as the two surfaces come level.
:math:`C_O` stands for what the energy equation leaves out: the losses at
the entrance and the exit, the contraction under the deck and between the
abutments. :math:`C_O = 1` is the opening without losses. The coefficient
has no default: it is above 0 and at most 1. The value is the user's.

**Why this form for the deck.** :math:`q_W` is the law of a weir
(:ref:`sec:Weirs`) with its crest at the high chord. :math:`C_W` has no
default: it is above 0 and at most 1.5, as for a weir.

**What the head is.** :math:`H` is the surface of the cell beside the
bridge over the bed of the face, not the energy level: the velocity head of
the water that approaches the bridge is left out, as for a weir.

The faces of a bridge
---------------------

A bridge is placed on the grid as a weir is (:ref:`sec:Weirs`): the two
points ``start`` and ``end`` share x or y, and the bridge lies on the grid
line nearest to the shared coordinate, on the faces of the cells whose
centre is between the two points or at one of them. The run prints the
faces of each bridge at the start. The same rules hold: the bridge lies
between two cells of the domain, not on its edge; no cell beside it is a
building cell; no face belongs to two bridges; and two bridges across the
same direction with one cell between them stop the run. The low chord is
above the bed of the cells on its two sides, so :math:`D > 0` on every face,
and the high chord is at or above the low chord.

A bridge and a weir (``flume.weirs.*``) may lie end to end on one grid line,
to give a road embankment with a bridge in it. Otherwise a cell is beside a
weir or a bridge, not both: a bridge and a weir that share a face, cross or
lie side by side stop the run.

The flux of a face
------------------

In every stage of the step, after the weirs, the flux of the scheme
:math:`F_s` on a face of a bridge (:doc:`Discretization`) is replaced,
before the outflow limit (:doc:`WettingDrying`):

.. math::

   F = (1 - w)\, F_s + w\, F_b , \qquad
   w = \min\!\left(\max\!\left(\frac{H - D}{D/2},\ 0\right),\ 1\right) ,

.. math::

   F_b^{h} = \pm q , \qquad
   F_b^{n} = \pm q\, u_n^{\mathrm{up}} + \tfrac{1}{2} g\, {h^{*}_{\mathrm{hi}}}^{2} , \qquad
   F_b^{t} = \pm q\, u_t^{\mathrm{up}} .

:math:`F^{h}`, :math:`F^{n}` and :math:`F^{t}` are the fluxes of mass and
of the discharges across and along the bridge; the sign is that of the
direction of the flow. :math:`u_n^{\mathrm{up}}` and
:math:`u_t^{\mathrm{up}}` are the velocity of the cell the water leaves.
:math:`h^{*}_{\mathrm{lo}}` and :math:`h^{*}_{\mathrm{hi}}` are the depths
the hydrostatic reconstruction gives the two sides of the face, at the
order of the run. The bed-slope term of the cell on the side of the lower
coordinate is corrected by

.. math::

   w\, \tfrac{1}{2} g \left({h^{*}_{\mathrm{hi}}}^{2} - {h^{*}_{\mathrm{lo}}}^{2}\right) ,

so in the law each cell has the pressure of its own side, as at a weir.

**Why a blend.** With :math:`w = 1` from the low chord on, the flux of a
face would jump from that of the scheme to that of the law when the water
touches the deck. :math:`w` rises from 0 at the low chord to 1 at half the
opening above it, so the flux is continuous in the depth. While
:math:`H \le D`, :math:`w = 0` and the face keeps the flux of the scheme,
bit for bit: a bridge that the water does not reach changes nothing
(``bridges_touch_np2``, ``bridges_high_deck_np3``). Between :math:`D` and
:math:`1.5 D` the flux is a mix of the two; it is a transition, not a law.

**What this does.** In the law the water carries the velocity of the cell
it leaves (``bridges_step_moving_x_np2``, ``_y_np2``), and the pressure of
each side acts on the deck and not on the
other side. With :math:`q = 0` each cell has the pressure flux that balances
its own bed-slope term, so water at rest stays at rest, also over the deck
and over a bed that steps at the bridge (``bridges_rest_*``).

:math:`\eta_L` and :math:`\eta_R` of the law and of the weight are the
values of the two cells at both orders, not the values reconstructed at the
face. A cell at or below ``flume.dry_depth`` gives no water.

The limit of a stage
--------------------

.. math::

   q \le \frac{(H - T)\, \Delta x_n}{4\, n\, \Delta t} ,

with :math:`n` the larger of the numbers of bridge faces of the two cells,
as for a weir (:ref:`sec:Weirs`, where the reason for a quarter and what it
costs are worked out). The drowned and the full opening have an unbounded
slope where the two surfaces come level; the limit keeps an explicit stage
from carrying the surfaces past each other. With :math:`C_O = 1`, cells of
1 m, :math:`H` = 2 m and :math:`T` = 1.9 m under a low chord at 1 m the
law gives 1.4007 m\ :sup:`2`/s and the limit 0.4429 m\ :sup:`2`/s
(``bridges_step_quarter_np1``). For an opening that is drowned, where
:math:`q = C_O\, y \sqrt{2 g\, \Delta H}` with :math:`\Delta H = H - T` and
:math:`y` = :math:`T` or :math:`D`, the limit acts while

.. math::

   \Delta H < 32\, g\, n^2 C_O^2\, y^2\, \frac{\Delta t^2}{\Delta x_n^2} :

1 m in that example, with :math:`\Delta t` = 0.05644 s, against
:math:`\Delta H` = 0.1 m.

A bridge adds nothing to the bound of the time step (:doc:`TimeStep`).

Water balance and restart
-------------------------

Each bridge counts the volume that crosses it, from the fluxes the update
uses, after the outflow limit, with a compensated sum: the blended flux, so
also the part of the scheme. The log has two columns per bridge
(:ref:`sec:WaterBalanceLog`): ``bridge_<name>_lo``, the volume the cells on
the side of the lower coordinate have gained through the bridge (below 0
for a loss), and ``bridge_<name>_hi``, that of the other side. The two sum
to 0, so a bridge leaves the stored water as it is. The checkpoint holds the
faces and the volume of each bridge; a restart with a bridge on other faces
stops (:ref:`sec:Restart`).

Limitations
-----------

* Below the low chord the bridge is not there: the piers and the abutments
  do not narrow the flow, and there is no loss. A pier that blocks part of
  the opening is not modelled.
* Between the low chord and half the opening above it the flux is a blend
  of the scheme and the law, not a law of a bridge.
* The head is the level of the cell beside the bridge, and the approach
  velocity is left out (as for a weir, :ref:`sec:Weirs`).
* The opening is a barrel with no length: there is no friction in it, and
  the inlet and the outlet are on the same face.
* Near equal levels the limit of a stage sets the discharge, not the law,
  and the discharge then depends on ``flume.cfl`` (:ref:`sec:Weirs`).
* A bridge follows the cell faces. A line oblique to the grid is given as
  pieces along x and along y.
* A bridge cannot be used with an air pressure that varies
  (``flume.surge.pressure_gradient``, a surge file with a gradient,
  ``flume.surge.pressure_grids``, #45, or ``flume.surge.erf_pressure = 1``):
  the run stops. The wind stress can
  be used.
* A bridge cannot lie on a side of the domain, also where the side is
  periodic.
* A bridge has one low chord, one high chord and two coefficients along its
  length; a deck that varies is given as several bridges.
