.. _sec:Weirs:

Weirs
=====

A weir (``flume.weirs.*``) is a straight line of cell faces, along x or
along y, with a crest elevation and a discharge coefficient: a levee, a
road embankment, a flood wall or a sill that is narrower than a cell.
Water crosses a face of the weir only over the crest, at the discharge of
the law below. Under the crest the face is a wall.

.. math::

   q = C\, y \sqrt{2 g\, (H - y)} , \qquad
   y = \max\!\left(T,\ \tfrac{2}{3} H\right) , \qquad
   H = \max(\eta_L, \eta_R) - z_c , \quad
   T = \min(\eta_L, \eta_R) - z_c .

.. list-table:: Symbols
   :header-rows: 1
   :widths: 18 18 64

   * - Symbol
     - Unit
     - Meaning
   * - :math:`q`
     - m\ :sup:`2`/s
     - Discharge over the weir per metre of crest, from the cell with the
       higher surface to the other. 0 when :math:`H \le 0`.
   * - :math:`\eta_L`, :math:`\eta_R`
     - m
     - Surface elevation, :math:`h + z_b`, of the two cells of the face.
   * - :math:`z_c`
     - m
     - Elevation of the crest (``flume.weirs.<name>.crest``).
   * - :math:`H`
     - m
     - Head: the higher surface over the crest.
   * - :math:`T`
     - m
     - Tail water: the lower surface over the crest. Below 0 when that
       surface is under the crest.
   * - :math:`y`
     - m
     - Depth of the water over the crest.
   * - :math:`C`
     - none
     - Discharge coefficient (``flume.weirs.<name>.discharge_coefficient``).
   * - :math:`g`
     - m/s\ :sup:`2`
     - Gravity (``flume.gravity``).
   * - :math:`\Delta x_n`
     - m
     - Cell size across the weir.
   * - :math:`\Delta t`
     - s
     - Time step.

**Why this form.** Water that stands at the head :math:`H` and passes the
crest with the depth :math:`y` has, without losses, the velocity
:math:`\sqrt{2 g (H - y)}`: the energy equation between the cell and the
crest. The discharge :math:`y \sqrt{2 g (H - y)}` is largest at
:math:`y = 2H/3`, the critical depth, and the water takes that depth when
the tail water leaves it free to:

.. math::

   q = C \left(\tfrac{2}{3}\right)^{3/2} \sqrt{g}\; H^{3/2}
   \qquad \left(T \le \tfrac{2}{3} H\right) ,

the broad-crested weir. A tail water above :math:`2H/3` sets the depth over
the crest, and the weir is drowned:

.. math::

   q = C\, T \sqrt{2 g\, (H - T)}
   \qquad \left(T > \tfrac{2}{3} H\right) .

The two forms meet at :math:`T = 2H/3`, and the discharge falls to 0 as the
two surfaces come level. :math:`C` stands for what the energy equation
leaves out: the losses and the shape of the crest. :math:`C = 1` is the
crest without losses, :math:`q = 1.705\, H^{3/2}` in SI units. The
coefficient has no default: it is above 0 and at most 1.5. A value above 1
is allowed because the form above takes the pressure over the crest as
hydrostatic; over a short or a sharp crest it is lower, and the discharge
is then above that of :math:`C = 1`. The value is the user's.

**What the head is.** :math:`H` is the surface of the cell beside the weir,
not the energy level: the velocity head of the water that approaches the
weir is left out.

The faces of a weir
-------------------

The two points ``start`` and ``end`` share x or y. The weir lies on the
grid line nearest to the shared coordinate, on the faces of the cells whose
centre is between the two points or at one of them. A shared coordinate
midway between two grid lines (within 1e-6 of a cell) stops the run: the
line would be chosen by round-off, and not the same one in single and in
double precision. The run prints the faces of each weir at the start. The
weir lies between two cells of the domain, not on its edge, also where the
side is periodic. The crest is at or above the bed of the cells on its two
sides, no cell beside it is a building cell, and no face belongs to two
weirs. Two weirs may cross, and a weir along x may meet a weir along y at a
corner. Two weirs across the same direction on neighbouring grid lines,
with one cell between them, stop the run: a cell has a weir on one of its
two sides in x, and on one of its two sides in y, at most. A wall thinner
than two cells is one weir.

The flux of a face
------------------

In every stage of the step the flux of the scheme on a face of a weir
(:doc:`Discretization`) is replaced, before the outflow limit
(:doc:`WettingDrying`):

.. math::

   F^{h} = \pm q , \qquad
   F^{n}_{\mathrm{hi}} = \pm q\, u_n^{\mathrm{up}} + \tfrac{1}{2} g\, {h^{*}_{\mathrm{hi}}}^{2} , \qquad
   F^{n}_{\mathrm{lo}} = \pm q\, u_n^{\mathrm{up}} + \tfrac{1}{2} g\, {h^{*}_{\mathrm{lo}}}^{2} , \qquad
   F^{t} = \pm q\, u_t^{\mathrm{up}} .

:math:`F^{h}`, :math:`F^{n}` and :math:`F^{t}` are the fluxes of mass and
of the discharges across and along the weir; the sign is that of the
direction of the flow. :math:`u_n^{\mathrm{up}}` and
:math:`u_t^{\mathrm{up}}` are the velocity of the cell the water leaves.
:math:`h^{*}_{\mathrm{lo}}` and :math:`h^{*}_{\mathrm{hi}}` are the depths
the hydrostatic reconstruction gives the two sides of the face, at the
order of the run: the cell on the side of the lower coordinate takes
:math:`F^{n}_{\mathrm{lo}}`, the other :math:`F^{n}_{\mathrm{hi}}`.

**What this does.** The water over the weir carries the velocity of the
cell it leaves, so that cell keeps its velocity. The pressure of each side
acts on the weir and not on the other side: each cell sees a wall. With
:math:`q = 0` each cell has the pressure flux that balances its own
bed-slope term, so water at rest stays at rest, with one level or with two
levels that the weir keeps apart, as it does at a wall.

:math:`\eta_L` and :math:`\eta_R` of the law are the values of the two
cells at both orders, not the values reconstructed at the face. A cell at
or below ``flume.dry_depth`` gives no water.

The limit of a stage
--------------------

.. math::

   q \le \frac{(H - T)\, \Delta x_n}{4\, n\, \Delta t} .

:math:`n` is the larger of the numbers of weir faces of the two cells: 1
along a weir, 2 for the four cells where two weirs cross and for the cell
inside a corner of a weir along x and a weir along y.

**Why.** The drowned form has an unbounded slope where the two surfaces
come level, so an explicit stage can carry the surfaces past each other.
With the limit a face moves at most a quarter of the level difference of
its two cells in a stage, and the weir faces of a cell together at most a
quarter of its largest difference to the cells across them.

**Why a quarter.** Half the difference brings the two cells level, and has
no margin: a level pattern +a, -a along the weir is then met by the faces
of the scheme along the weir, which move water the other way. With
``flume.cfl = 1`` the round-off of water at rest grew to 1e-2
m\ :sup:`2`/s along one weir, and with ``flume.cfl = 0.5`` to 4e-3
m\ :sup:`2`/s within 80 s around the crossing of two. A quarter is what a
face of the scheme moves in still water at the largest step,
:math:`\sqrt{g h}\, \Delta t / (2 \Delta x) = 1/4` of the difference at
``flume.cfl = 1``. With a quarter over :math:`n`, water at rest over one
weir, over two that cross and over a staircase of nine stays at rest to
round-off for 120 s at both orders and with ``flume.cfl`` up to 1
(``weirs_rest_cross_*``, ``weirs_rest_stair_*``). The outflow limit of the
scheme then acts on these fluxes as on all the others, so no depth falls
below 0.

**What it costs.** The limit acts when

.. math::

   H - T < 32\, g\, n^2 C^2 T^2 \frac{\Delta t^2}{\Delta x_n^2}
   \;=\; 8\, n^2 C^2 \nu^2\, \frac{T^2}{h} ,

the second form for the step of still water of depth :math:`h` (m),
:math:`\Delta t = \nu\, \Delta x / (2 \sqrt{g h})`, with :math:`\nu` the CFL
number (``flume.cfl``). There the discharge is that of the limit, not of
the law, and it depends on the step. A weir is drowned while
:math:`H - T < T/2`. So for a crest near the bed (:math:`T` close to
:math:`h`) the limit sets the discharge over the whole drowned range
unless :math:`n^2 C^2 \nu^2 < 1/16`; with :math:`C` = 0.8 and
:math:`\nu` = 0.5 it does. For a crest high above the bed
(:math:`T \ll h`) the limit acts only near equal levels. With cells of 1 m,
:math:`C` = 0.8, :math:`H` = 1 m and :math:`T` = 0.9 m over a crest at the
bed the law gives 1.009 m\ :sup:`2`/s and the limit 0.443 m\ :sup:`2`/s
(``weirs_step_quarter_np1``). Under the limit the level difference of the
two cells falls by half in a stage through this face. The exchange between
the two cells is then as fast as the grid allows, and the exchange between
two basins is set by the flow towards those cells, which the scheme
computes. The free form is not limited.

The free form needs no limit: in a stage it moves at most
:math:`0.55\, C\, \nu` of the water over the crest, with
:math:`\nu \le 1` and :math:`C \le 1.5`, and it does not depend on the
tail water.

A weir adds nothing to the bound of the time step (:doc:`TimeStep`).

Water balance and restart
-------------------------

Each weir counts the volume that crosses it, from the fluxes the update
uses, after the outflow limit, with a compensated sum. The log has two
columns per weir (:ref:`sec:WaterBalanceLog`): ``weir_<name>_lo``, the
volume the cells on the side of the lower coordinate have gained through
the weir (below 0 for a loss), and ``weir_<name>_hi``, that of the other
side. The two sum to 0, so a weir leaves the stored water as it is. The
checkpoint holds the faces and the volume of each weir; a restart with a
weir on other faces stops (:ref:`sec:Restart`).

Limitations
-----------

* A weir follows the cell faces. A line oblique to the grid is given as
  pieces along x and along y, and its crest is then longer than the line,
  by up to :math:`\sqrt{2}`: the discharge is larger in that ratio, unless
  the coefficient is reduced.
* The head is the level of the cell beside the weir, where the water of the
  weir holds a drawdown, and the approach velocity is left out. A basin of
  64 m\ :sup:`2` that drains over a weir 2 m long follows the closed form
  within 1.2e-3 of the first head at second order and 3.4e-3 at first
  order (:ref:`sec:VerifyWeirs`). The departure does not go to 0
  with the step.
* On a drowned weir the limit of a stage sets the discharge near equal
  levels, and over the whole drowned range for a crest near the bed
  (above). The discharge of the law is then not reached, and the discharge
  depends on ``flume.cfl``.
* The weir acts on the water that crosses it. The discharge across the
  weir that a cell beside it holds meets no wall: only the pressure of the
  cell's own side acts on the face. Two weirs with one cell between them
  would leave that cell no face to change this discharge, so they stop the
  run.
* The reconstruction of the second-order scheme in a cell beside a weir
  reads the cell across the weir, as it does without the weir. With two
  different levels at rest the limiter gives a slope of 0 there.
* A weir is closed under its crest: there is no gate. A culvert
  (:ref:`sec:Culverts`) between the cells of its two sides gives an opening
  of a fixed size, and a bridge (:ref:`sec:Bridges`) end to end with the
  weir on its grid line gives an opening under a deck.
* A weir cannot be used with an air pressure that varies
  (``flume.surge.pressure_gradient``, a surge file with a gradient,
  ``flume.surge.pressure_grids``, #45, or ``flume.surge.erf_pressure = 1``):
  the run stops. The wind stress can
  be used.
* A weir cannot lie on a side of the domain, also where the side is
  periodic.
* A weir has one crest elevation and one coefficient along its length; a
  crest that varies is given as several weirs.
