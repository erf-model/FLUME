Boundary conditions
===================

Each direction is periodic or not (``flume.periodic``). The state and the
bed carry one layer of ghost cells at first order and two at second order.

A side that is not periodic is made of segments (``flume.bc.segments``),
each a run of boundary cells with one type. A boundary cell belongs to a
segment when its centre is at the first coordinate of
``flume.bc.<name>.range`` or above, and below the second. Cells no segment
covers are walls.

.. list-table::
   :header-rows: 1
   :widths: 16 84

   * - Type
     - Ghost cells
   * - ``wall``
     - Mirror the cells inside: same depth, bed and tangential discharge;
       normal discharge with its sign changed. The mass flux through a wall
       is exactly zero.
   * - ``outflow``
     - Take the boundary cell next to them (zero gradient) where the
       discharge of that cell is zero or points out of the domain; mirror
       the cells inside, as a wall, where it points in. The surface is then
       kept over the continued bed (:ref:`sec:GhostBed`).
       Water leaves and does not enter (:ref:`sec:Outflow`).
   * - ``zero_gradient``
     - Take the boundary cell next to them, whatever the direction of the
       flow. Water leaves or enters, and nothing bounds
       what enters (:ref:`sec:ZeroGradient`).
   * - ``discharge``
     - Take the boundary cell next to them (zero gradient), as for
       ``zero_gradient``; the fluxes of the boundary faces are then replaced
       by those of the inflow hydrograph (:ref:`sec:Inflow`).
   * - ``stage``
     - Take the prescribed water level and a velocity that follows from the
       boundary cell. Water leaves or
       enters (:ref:`sec:Stage`).
   * - ``normal_depth``
     - Take the depth at which the flow of the boundary cell leaves as
       uniform flow on a given slope. Water leaves and does not enter (:ref:`sec:RatingCurve`).
   * - ``rating_curve``
     - Take the depth at which the segment passes the discharge of a curve
       of surface elevation against discharge. Water leaves and does not enter (:ref:`sec:RatingCurve`).
   * - periodic
     - Take the cell they cover.

.. _sec:GhostBed:

The bed outside the sides
-------------------------

Outside every segment but a wall or a ``zero_gradient`` segment the bed
continues the slope next to the side (``flume.bc.extrapolate_bed = 1``, the default). With :math:`z_b` the
bed of the boundary cell and :math:`z_1`, :math:`z_2` those of the next two
cells inward, ghost layer :math:`m` takes

.. math::

   z_m = z_b + m\, s , \qquad
   s = \operatorname{minmod}(z_b - z_1,\; z_1 - z_2) .

A plane goes on as a plane; a step or a spike of the bed at the side gives
:math:`s = 0`, the copy. A wall mirrors the bed. A domain fewer than three
cells long across the side keeps the copy.

The state outside then follows the type, where the ghost cell and the
boundary cell both hold water:

* ``zero_gradient`` and ``discharge``: the copy of the boundary cell, depth
  and discharge. A ``discharge`` segment, whose fluxes are prescribed, has
  the continued bed; a ``zero_gradient`` segment keeps the copy of the bed
  too, whatever ``flume.bc.extrapolate_bed``. Over a continued bed a copy
  of water that runs into the domain feeds itself: the plane below, open
  on four sides, would take in 124 m\ :sup:`3`/s, 220 times its rain,
  against 0.13 m\ :sup:`3`/s over the copied bed.
* ``stage``, ``normal_depth`` and ``rating_curve``: the level that the
  segment gives, over the continued bed,
  :math:`h_m = \max(h + z_b - z_m, 0)`. Where the bed falls outward
  (:math:`h_m \ge h`) the ghost cell keeps the discharge of the segment;
  where it rises outward it keeps the velocity, so a thin ghost layer
  carries no more than the side does; a dry one carries nothing. Kept
  discharge over a thin layer would draw water in and push it out in turn
  without end (``stage_rising_bed_order1``, ``_order2``). Where the
  flow climbs a bed toward a level below its critical depth, the continued
  bed acts as a sill: 0.02 m\ :sup:`2`/s up a slope of 0.05 to a level
  of 1.027 m holds the surface of the boundary cell at 1.067 m on 20 cells
  (1.031 m with the copied bed) and 1.043 m on 80 cells (1.035 m); the gap
  closes as the cells shrink.
* ``outflow``, where the water would enter (the mirror): the surface of the
  cell mirrored, with its velocity.
* ``outflow``, where the water leaves or is still: the surface goes on with
  the minmod slope of the surface, bounded by the slope of the bed and never
  rising outward,

  .. math::

     h_m = \max\!\left(h_b + m \left(\min(\operatorname{minmod}(s_\eta, s), 0) - s\right),\, 0\right),
     \quad
     s_\eta = \operatorname{minmod}(\eta_b - \eta_1,\; \eta_1 - \eta_2) ,

  with :math:`\eta = z + h`, :math:`s_\eta = 0` next to a dry cell, and the
  velocity of the boundary cell.
* Every type, where the water of the boundary cell leaves faster than a
  wave (:math:`q_n^2 \ge g h^3`): the ghost cells stay as the segment filled
  them, since no wave comes back in.

**Why.** With the bed of the boundary cell outside, the first and last
faces of a sloping channel see a level bed, and the hydrostatic
reconstruction gives them no bed-slope term. The cells next to the sides
then feel half the slope. With the continued bed every face sees the slope.
On the outflow side the surface rule keeps three states: still water stays
still (:math:`s_\eta = 0`, the ghost surface is level), uniform flow down a
plane stays uniform (:math:`s_\eta = s`, the ghost cell is the copy), and
on a level bed the ghost cell is the copy, as before.

**What it costs.** The outflow rule reads two cells inside the side, so the
depth and the bed are copied into a field with two more ghost layers once
per fill where an ``outflow`` segment exists. Water that leaves faster than
a wave is left as filled. With ``flume.bc.extrapolate_bed = 0`` every ghost
cell takes the bed of the boundary cell (or of the cell mirrored), and the
state is as the segment filled it, as before this option.

.. _sec:Outflow:

Outflow
-------

An ``outflow`` segment lets water leave and lets none in. Let
:math:`q_n` (m\ :sup:`2`/s) be the discharge of a boundary cell along the
normal that points into the domain, :math:`h` its depth, :math:`q_t` its
discharge along the side, and let the subscript :math:`m` mark the
:math:`m`-th cell inside the side. Ghost layer :math:`m` of that boundary
cell takes

.. math::

   (h, q_n, q_t)_{\text{ghost}} =
   \begin{cases}
   (h_1, \; q_{n,1}, \; q_{t,1}) & q_{n,1} \le 0 \quad \text{(zero gradient)} \\
   (h_m, \; -q_{n,m}, \; q_{t,m}) & q_{n,1} > 0 \quad \text{(wall)}
   \end{cases}

with the bed of the boundary cell (``flume.bc.extrapolate_bed = 0``). Over
the continued bed of the default the depth then keeps the surface
(:ref:`sec:GhostBed`).

**Why.** With the copy the two states of the boundary face are equal, so
the face passes the discharge of the boundary cell, which points out of the
domain or is zero. With the mirror the mass flux of the face is zero, as
through a wall. So the mass flux of an outflow face never points into the
domain, and the ``out_<segment>`` column of the water balance never falls
(to the rounding of one product per step, as for a wall).

**What it costs.** A cell whose flow turns towards the domain sees a wall
until it turns back: a wave that reaches the side while the flow there
points inward is reflected. The choice is made cell by cell and stage by
stage from the state alone, so it needs no memory and a restart repeats it.
Water from outside, such as a tide or a surge, cannot enter through an
``outflow`` segment; a prescribed level (``stage``, :ref:`sec:Stage`) lets
it in.

Where the flow leaving is supercritical the side sets nothing the flow
inside depends on. Where it is subcritical, zero gradient is an
approximation, with these limitations:

* A shock that leaves sends a weak wave back. In the dam-break test it
  changes the depth by 0.2 % and the velocity by 0.3 % at first order, and
  by 0.7 % and 2 % at second order. It does not shrink with the cell size.
* Still water next to an outflow side is not stable where the bed of the
  boundary cell is lower than that of the cell inside it: a disturbance
  grows from round-off over thousands of steps (up to 9 % per step over a
  rough bed in a 1-D model of the scheme). The disturbance can only drain
  the water: the pond empties through the side (197.8 of 200.8
  m\ :sup:`3` in an hour at first order, 197.5 at second, in the case of
  ``Tests/Outflow/inputs_step``, whose water starts at 10\ :sup:`-4` m/s;
  with no initial velocity the same pond loses less than
  10\ :sup:`-9` m\ :sup:`3` in 8 h). Water that should stay ponded against a side needs a wall
  there.

* On a sloping bed with ``flume.bc.extrapolate_bed = 0``, subcritical flow
  toward an outflow side backs up: the ghost cells copy the bed, so the
  boundary face passes the discharge of the cell, while the faces inside
  carry the bed-slope term as well. In a channel of slope 0.02 with
  :math:`n` = 0.1 s/m\ :sup:`1/3`, fed with 1 m\ :sup:`2`/s (normal depth
  0.8123 m, Froude number 0.44) in cells of 1 m, the depth at the outflow
  end at 1500 s is 1.28 m at first order and 1.88 m at second, and the
  backwater reaches 55 m and 91 m up the channel. Over the continued bed of
  the default the flow stays uniform up to the side: every cell holds the
  normal depth to 1e-12 at second order, and 0.6 % below it at first order
  (the first-order offset of uniform flow, :ref:`sec:Friction`). The tests
  ``outflow_backwater_*`` pin both.

.. _sec:ZeroGradient:

Zero gradient
-------------

A ``zero_gradient`` segment copies the boundary cell into its ghost cells
whatever the direction of the flow. It was the ``outflow`` type before the
one above, and gives the same result wherever no boundary cell has a
discharge that points into the domain. Where one has, water enters, and
nothing bounds how much:

* **A bed that falls into the domain.** The ghost cells hold the depth and
  the discharge of the boundary cell, as if the slope went on outside. Rain
  of 50 mm/h on a plane of 200 m by 200 m (cells of 2 m, :math:`n` = 0.015
  s/m\ :sup:`1/3`, 0.05 m of bed noise) that falls by 1 cm per metre in
  :math:`x` and 0.5 cm per metre in :math:`y`, open on four sides, draws
  0.13 m\ :sup:`3`/s through its upper side in :math:`x` once the flow is
  steady, 23 % of the 0.56 m\ :sup:`3`/s of rain.
* **A bed that steps down to the side under ponded water.** Let the bed of
  the boundary cell lie :math:`d` below that of the cell inside, under a
  level surface, with the water moving into the domain at the speed
  :math:`u`. The boundary face passes :math:`h u`, the discharge of the
  whole depth. The face inside passes :math:`(h - d) u`: the hydrostatic
  reconstruction gives it the depth above the higher bed. The boundary cell
  gains :math:`d u` per unit width and time, and

  .. math::

     \Delta x \, \frac{\partial (h u)}{\partial t} = d \, u^2 > 0 ,

  so its momentum is not opposed. Its depth rises, the ghost cells rise
  with it, and the inflow grows: no level outside holds it back. Still
  water 0.5 m deep over a step of 0.1 m, moving inward at
  10\ :sup:`-4` m/s, grows from 200.8 m\ :sup:`3` to 8974 m\ :sup:`3` in
  300 s (``Tests/Outflow/inputs_step``). Rain ponding against a wall
  between two ``zero_gradient`` sides takes in water through one side and
  passes it out of the other: after an hour the domain stores
  1.1 :math:`\times` 10\ :sup:`7` m\ :sup:`3` from 1000 m\ :sup:`3` of
  rain (``Tests/Outflow/inputs_pond``, run to 3600 s). The residual of the
  water balance stays at round-off, since the water that enters is counted
  as negative outflow; a falling ``out_<segment>`` column is the sign.

Use ``zero_gradient`` where the flow is known to leave over the whole
segment for the whole run, or to compare with ``outflow``.

.. _sec:Inflow:

Inflow hydrograph
-----------------

A ``discharge`` segment takes the discharge :math:`Q(t)` (m\ :sup:`3`/s)
of a file (``flume.bc.<name>.file``) and spreads it evenly over the width of
the segment. The faces of the segment carry fluxes set from it; the rest of
the scheme sees them like any other face fluxes.

.. math::

   q = \frac{Q}{W} , \qquad
   F_h = q , \qquad
   F_{n} = q \, u_b + \tfrac{1}{2} g h_b^2 , \qquad
   F_{t} = 0 ,

with :math:`W` the width of the segment (m), :math:`q` the discharge per
unit width (m\ :sup:`2`/s), :math:`F_h` the mass flux into the domain,
:math:`F_n` the flux of the momentum along the normal into the domain,
:math:`F_t` that of the momentum along the side, :math:`g` the gravity,
:math:`h_b` the depth at the face (m) and :math:`u_b = q / h_b` the speed at
the face (m/s).

**The depth at the face.** The cell inside the face has the depth :math:`h`
and the velocity :math:`u_n` along the normal into the domain; a cell at or
below ``flume.dry_depth`` counts as dry, :math:`h = u_n = 0`. Where the
inflow is subcritical one characteristic, of speed :math:`u_n - c`, leaves
the domain and brings the invariant :math:`R = u_n - 2c`,
:math:`c = \sqrt{g h}`, to the face. The face state keeps it:

.. math::

   \frac{q}{h_b} - 2 \sqrt{g h_b} = R .

The left side falls from :math:`+\infty` to :math:`-\infty` as
:math:`h_b` grows, so the root is unique. It is subcritical exactly when it
lies above the critical depth

.. math::

   h_c = \left( \frac{q}{\sqrt{g}} \right)^{2/3} ,

that is when :math:`R < -\sqrt{g h_c}`. Otherwise both characteristics
enter the domain and the face state comes from outside alone; FLUME then
takes :math:`h_b = h_c`, the depth at which a given discharge carries the
least energy. That covers inflow into a dry cell. The root is found by
Newton's method in :math:`s = \sqrt{h_b}` from :math:`\sqrt{h_c}`. With
:math:`q = 0` the face keeps :math:`R` with :math:`u_b = 0`, so
:math:`h_b = \max(-R/2, 0)^2 / g`, which is :math:`h` for still water: a
lake at rest next to a segment with no discharge stays at rest.

**Why the mass is exact.** Over a step from :math:`t_0` to :math:`t_1` both
stages of the update take the same flux,

.. math::

   q = \frac{I(t_1) - I(t_0)}{\Delta t \, W} , \qquad
   I(t) = \int_0^t Q(\tau) \, d\tau ,

with :math:`I` the integral of the hydrograph as interpolated (``step`` or
``linear``, ``flume.bc.<name>.interpolation``) and :math:`\Delta t` the
step. The water that enters over the run is therefore the integral of the
hydrograph, to round-off, whatever the steps. The water balance counts it in
the column ``in_<name>`` (:ref:`sec:WaterBalanceLog`).

**The time step.** The step is bounded by the wave rate of the face states
as well as by that of the cells: :math:`(u_b + c_b) / \Delta n +
c_b / \Delta s`, with :math:`c_b = \sqrt{g h_b}`, :math:`\Delta n` the
cell size along the normal and :math:`\Delta s` along the side, for the
largest discharge of the hydrograph from the current time to the end of the
longest step the cells and the stop time allow. Over a dry domain without a
stop time that is the rest of the hydrograph: a later peak then sets the
step from the start, which is safe but smaller than needed. Water entering
a dry domain therefore sets the step from the first one; a domain that is dry and
gets no rain and no more inflow still needs ``flume.stop_time``.

**Limitations.** The discharge is uniform across the segment; a segment
that should carry more water in its middle is split into several segments.
The water enters along the normal. Flow inside that moves toward the
segment (:math:`u_n < 0`) is met with the depth of the invariant, as if the
two states were joined by a rarefaction; the exact connection is a shock,
so the face depth is too high: by 0.7 % at a Froude number of 0.3 and 10 %
at 1.6 for 1 m of water, about as much as at a wall. The critical depth for supercritical
inflow is a choice: a hydrograph does not fix the depth at which water
enters a steep channel, and the flow a short distance inside is set by the
slope and the friction. The ghost cells continue the slope of the bed
(:ref:`sec:GhostBed`) and keep the copy of the boundary cell, so on a
sloping bed the face of the segment carries the bed-slope term. In the
subcritical MacDonald channel of SWASHES (1000 m falling about 7 m,
:doc:`../Verification`) the depth of the first cell is 9.5e-4, 3.9e-4 and
1.4e-4 too high at second order on 200, 400 and 800 cells, and that of the
second cell 7.9e-4, 3.6e-4 and 1.5e-4 too low. Over the bed of the boundary
cell (``flume.bc.extrapolate_bed = 0``), with friction after the stages,
the first cell was 11 %, 8.4 % and 6.3 % too high.


.. _sec:Stage:

Prescribed level
----------------

A ``stage`` segment holds the water surface at its faces at the elevation
:math:`\eta(t)` (m, on the datum of the bed): one value
(``flume.bc.<name>.level``) or a file of times and elevations
(``flume.bc.<name>.file``, :ref:`sec:LevelFiles`). Water leaves or enters as
the level and the flow inside decide: a tide or a river level at an outlet,
or a level downstream that backs water up into the domain. It needs no wind
and no pressure field; with them (:ref:`sec:Surge`) it is the sea side of a
coastal surge.

**The state outside.** Let :math:`z` be the bed of a boundary cell,
:math:`h` its depth, :math:`u_n` its velocity along the normal that points
out of the domain and :math:`u_t` its velocity along the side; a cell at or
below ``flume.dry_depth`` (:math:`h_{\text{dry}}`) counts as dry,
:math:`h = u_n = u_t = 0`. The state outside is built on the bed of that
boundary cell, with the depth of the level above it (the ghost cells then
keep that level over the continued bed, :ref:`sec:GhostBed`, as said
below),

.. math::

   h_g = \begin{cases} \eta - z & \eta - z > h_{\text{dry}} \\
                       0 & \text{otherwise.} \end{cases}

With :math:`g` the gravity, :math:`c = \sqrt{g h}` and
:math:`c_g = \sqrt{g h_g}`, the characteristic of speed :math:`u_n + c`
leaves the domain and carries the invariant :math:`u_n + 2c` to the side.
The state outside keeps it:

.. math::

   u_g = u_n + 2 \, (c - c_g) .

Two cases replace this state, with :math:`u_g` the velocity of the ghost
cells along the normal that points out of the domain:

.. list-table::
   :header-rows: 1
   :widths: 30 34 36

   * - Case
     - State outside
     - Meaning
   * - :math:`u_g > c_g`
     - :math:`c_s^2 / g`, :math:`c_s`, with :math:`c_s = (u_n + 2c) / 3`
     - The level is below the critical depth of the water that leaves and
       cannot hold it back. The state is the critical point of the
       rarefaction from the cell. A level at or below the bed is the case
       :math:`h_g = 0`: the water falls freely off the side.
   * - :math:`u_g < -c_g`, or a dry boundary cell
     - :math:`h_g`, :math:`-c_g`
     - The level would drive the water in faster than the waves. The level
       alone does not set such a flow; the velocity is kept at the critical
       speed of the prescribed depth.

Water that leaves faster than the waves (:math:`u_n \ge c`) passes any
level below its conjugate depth,
:math:`h_c = \tfrac{1}{2} h \left(\sqrt{1 + 8 u_n^2 / (g h)} - 1\right)`:
a jump to such a level would move out of the domain. For
:math:`h_g < h_c` the state outside is therefore the critical point above,
and the solver then takes the flux of the boundary cell: the level does not
act. Under a level above :math:`h_c` the state outside is
:math:`(h_g, u_g)`, and the solver sends a jump into the domain.

The discharge of the ghost cells along the side is their depth times
:math:`u_t` where
the water leaves (:math:`u_g \ge 0`) and zero where it enters: the water
outside is taken to have no velocity along the side. The fluxes of the
faces then come from the solver as for any other face.

**Why.** Still water under the level (:math:`u_n = 0`,
:math:`h = \eta - z`) gives :math:`h_g = h` and :math:`u_g = 0` exactly:
the two states of the face are equal, on the same bed, and a lake at rest
stays at rest. For the states above, the two-rarefaction estimate that the
solver uses for the depth between its two waves,
:math:`\left( \tfrac{1}{2}(c + c_g) + \tfrac{1}{4}(u_n - u_g) \right)^2 / g`,
is :math:`h_g`: the face holds the prescribed depth. The ghost cells then
keep the level over the continued bed (:ref:`sec:GhostBed`); on a level
bed, or with ``flume.bc.extrapolate_bed = 0``, they share the bed of the
boundary cell and the hydrostatic reconstruction changes nothing at the
face. Both statements are exact at first order; at
second order the face takes the reconstructed state of the cell, while the
state outside is built from its mean. Where the velocity is held at
:math:`-c_g` the depth between the waves is not :math:`h_g`.

**In time.** The first stage of a step takes the level at the start of the
step and the second stage, at second order, the level at its end. Nothing
but the time changes from step to step, so a checkpoint holds nothing for a
stage segment and a restart repeats the run.

**The time step.** The step is bounded by the wave rate of the states
outside as well as by that of the cells:
:math:`(|u_g| + c_g) / \Delta n + c_g / \Delta s`, with :math:`\Delta n` the
cell size along the normal and :math:`\Delta s` along the side, at the
lowest and at the highest level from the current time to the end of the
longest step the cells and the stop time allow. A level above the bed of a
dry domain therefore sets the first step. A domain that is dry, with every
level at or below the bed beside it (or above it by no more than
``flume.dry_depth``) and no rain or inflow, still needs
``flume.stop_time`` or ``flume.max_dt``.

**The water balance.** The faces of a stage segment are counted in the
column ``out_<name>`` (:ref:`sec:WaterBalanceLog`), which falls while water
enters and is below 0 when more has entered than left.

**Limitations.**

* The level is one value along the segment at each time; a level that
  varies along a side is given as several segments.
* The water that enters has no velocity along the side. Where a current
  runs along a stage side, the water exchanged through it, in either
  direction over time, slows the strip it reaches. With a current of 1 m/s
  along the side over a rough bed and the level at the surface, the mean
  speed in the boundary cells fell to 0.5 m/s in 200 s, against 0.88 m/s
  beside a wall; the momentum along the side of the whole domain differed
  by 0.5 %. Uniform flow along the side over a flat bed is kept exactly.
* At second order the domain needs at least two cells across the side of a
  stage segment; the run stops otherwise. With one cell, a wall on the far
  side would mirror ghost cells that the stage segment writes afterwards.
* A level that rises abruptly above the water inside sends a bore into the
  domain. The boundary cell overshoots while the bore forms, so too much
  water enters during the first steps. For still water 1 m deep in cells of
  1 m, the volume that has entered after 20 s is 0.5 % too large for a
  level 1.5 m above the bed, 1.4 % for 2 m and 3.6 % for 2.5 m (second order). The error
  falls with the cell size: 5.6 %, 2.5 % and 1.1 % for a level of 2.5 m
  in cells of 2 m, 0.5 m and 0.125 m. A level that rises over many steps,
  as a tide does, has no such start.
* Inflow close to the critical speed. Where the inflow behind the bore is
  near or above the critical speed, the state outside is held at the
  critical speed of the level, :math:`-c_g`, and too much water enters while
  it is held. For still water this starts at a level about 2.5 times the
  depth inside. In cells of 1 m the state is held for 5 to 20 s at a ratio
  of 2.8 and for 20 to 100 s at 3; the inflow is then 13 % and 6 % too
  large. After the release about 1 % remains. The time scales with the cell
  size. Water that already moves in lowers the ratio: at a Froude number of
  0.8 into the domain the state is held from a ratio of 1.5. For a level
  more than 3.21 times the depth of still water the exact inflow is
  supercritical, and a level alone does not set it; a ``discharge`` segment
  gives such an inflow. These numbers are from runs of the review, not from
  a test.
* Steady flow down a sloping bed toward a stage segment is compared with
  the SWASHES solutions (:doc:`../Verification`). Where the level sets the
  flow (a short channel with a jump) the last cell is within 6e-6 of the
  exact depth. In the long MacDonald channel, which ends at its normal
  depth, the depth of the last cell is 8.8e-4, 9.0e-4 and 8.3e-4 off at
  second order on 200, 400 and 800 cells, and does not fall with the cell;
  its discharge is 1.8 %, 0.74 % and 0.27 % off. Under rain the last cell
  is 1.7e-3 off on 200 cells. Over the bed of the boundary cell, with
  friction after the stages, the last two cells were 7.7 % and 3.4 % too
  high on 200 cells.

.. _sec:RatingCurve:

Normal depth and rating curve
-----------------------------

Through a ``normal_depth`` or a ``rating_curve`` segment the water leaves by
a law that ties the discharge to the depth at the side. Neither needs a
level from outside: the level at the side follows from the flow that
arrives. Both let water out and none in.

**The law.** Let :math:`h_s` be the depth at a face of the segment and
:math:`q(h_s)` (m\ :sup:`2`/s) the discharge per unit width that the law
passes at that depth.

* ``normal_depth``: uniform flow on the slope :math:`S`
  (``flume.bc.<name>.slope``) by Manning's law,

  .. math::

     q(h_s) = \frac{\sqrt{S}}{n} \, h_s^{5/3} ,

  with :math:`n` the Manning coefficient of the boundary cell
  (:ref:`sec:Friction`). :math:`S` is the slope of the friction line at the
  side. With the slope of the bed the channel runs out as if it went on
  without change; a steeper :math:`S` draws the surface down towards the
  side and a milder one backs it up. The run needs Manning friction, and
  every boundary cell of the segment a coefficient above 0; it stops
  otherwise.
* ``rating_curve``: the segment as a whole passes the discharge
  :math:`Q(e)` (m\ :sup:`3`/s) of its file (``flume.bc.<name>.file``,
  :ref:`sec:RatingFiles`) for the surface elevation :math:`e` (m, on the
  datum of the bed), linear between the lines of the file. A face whose
  boundary cell has the bed :math:`z` holds the level :math:`e = z + h_s`
  and passes

  .. math::

     q(h_s) = h_s \, \frac{Q(e)}{A(e)}, \qquad
     A(e) = \sum_{j} \Delta s \, \max(e - z_j, 0) ,

  with the sum over the boundary cells :math:`j` of the segment and
  :math:`\Delta s` the cell size along the side. :math:`A` is the wet
  section of the segment under the level :math:`e`, and :math:`Q / A` its
  mean velocity.

**Why this share.** Under one level :math:`e` along the segment the faces
sum to :math:`\sum_j \Delta s \, (e - z_j) \, Q / A = Q(e)`: the segment
passes the discharge of the curve. Each face takes the mean velocity of the
section, so a deep face passes more than a shallow one and a face whose bed
is above the level passes nothing. Where the level differs from face to
face, each face reads the curve at its own level. On a level bed the sum is
then between the values of the curve at the lowest and at the highest of
them; on a section with several bed levels it need not be.

**The state outside.** Let :math:`h` be the depth of a boundary cell,
:math:`u_n` its velocity along the normal that points out of the domain,
:math:`u_t` its velocity along the side, :math:`c = \sqrt{g h}` and
:math:`R = u_n + 2c`, which the characteristic of speed :math:`u_n + c`
carries to the side. The face state keeps :math:`R` and lies on the law:

.. math::

   u_s = R - 2 c_s, \qquad c_s = \sqrt{g h_s}, \qquad h_s \, u_s = q(h_s) .

Along :math:`R` the discharge :math:`h_s u_s` rises from 0 at
:math:`c_s = R / 2` to the critical discharge at :math:`c_s = R / 3`.
Where :math:`q` rises with the depth (``normal_depth``, and a rating curve
over a level bed) the two cross once for :math:`c_s` between :math:`R / 3`
and :math:`R / 2`, and bisection on :math:`c_s` finds the crossing, with
one halving for each bit of the mantissa. Where the share of a face falls
as the level rises (see the limitations) there can be more than one
crossing, and bisection finds one of them. The ghost cells then take the state of a ``stage`` segment whose
level is :math:`z + h_s` (:ref:`sec:Stage`), over the continued bed
(:ref:`sec:GhostBed`; the bed of the boundary cell with
``flume.bc.extrapolate_bed = 0``), with the discharge :math:`h_g u_t` along the side. Three cases
replace the crossing:

.. list-table::
   :header-rows: 1
   :widths: 34 26 40

   * - Case
     - State outside
     - Meaning
   * - :math:`q` above the critical discharge at :math:`c_s = R / 3`
     - :math:`c_s^2 / g`, :math:`c_s`, with :math:`c_s = R / 3`
     - The law would draw more than the critical flow of the water that
       arrives. The water falls freely off the side, as under a ``stage``
       level below the critical depth.
   * - :math:`q = 0` at :math:`c_s = R / 2`
     - :math:`h`, :math:`-u_n`
     - The level at which the water that arrives comes to rest,
       :math:`R^2 / (4 g)` above the bed, is at or below the first
       elevation of the curve: nothing leaves. Moving water whose surface
       is below the first elevation passes once that level is above it;
       water at rest is tested at its own depth. The ghost cells mirror the cells inside, layer by layer, as
       at a wall: the mass flux of the face is zero at both orders, and
       still water stays at rest to round-off.
   * - A dry boundary cell, or :math:`R \le 0`
     - dry
     - There is no water to pass, or it moves away from the side faster
       than twice its wave speed.

Water that leaves faster than the waves passes the side under the rule of
:ref:`sec:Stage`: the law does not act while :math:`h_s` is below the
conjugate depth of that flow, and above it a jump moves into the domain.

**One way.** The state outside lies on the invariant :math:`R` of the cell,
and its velocity is never into the domain. Where the law holds a depth far
above that of the cell (thin water that arrives faster than the law lets it
leave, as the front of a flood on a dry bed), the two states are joined by
a jump and not by the invariant, and the flux of the solver between them
can point in. On the faces of these segments a mass flux that points in is
therefore set to zero, with the flux of momentum along the side that it
carries; the flux of momentum along the normal stays. Without this, 4e-3
m\ :sup:`3` entered over 26 steps while a front of 1 m\ :sup:`2`/s reached
a dry ``normal_depth`` segment at second order.

The flux of a face is that of the solver between the cell and the state
outside. It is the discharge of the law where the two are close, as in the
steady states of :doc:`../Verification`. Where the depth held is far from
that of the cell the flux differs from the law: it is zero where it would
point in, and it is above the law while water draws back from the side.

**In time.** The law depends on the state alone. Every stage of a step
solves it again from the state of that stage, a checkpoint holds nothing
for these segments, and a restart repeats the run.

**The time step.** The step is bounded by the wave rate of the states
outside, :math:`(|u_g| + c_g) / \Delta n + c_g / \Delta s`, as for a
``stage`` segment. No water enters, so a dry domain with only these
segments still needs ``flume.stop_time`` or ``flume.max_dt``.

**Above the curve.** The run stops, with the level and the name of the
file, when the level at which a rating curve is read at a face is above the
last elevation of its file: the curve says nothing there. That level is the
one the curve holds or, where the curve asks for more than the critical
flow, the critical level of the water that arrives. The check is made once
a step, when the time step is computed. Within a step, and for that
check, the curve goes on above its last elevation with the slope of its
last two lines.

**The water balance.** The faces of both types are counted in the column
``out_<name>`` (:ref:`sec:WaterBalanceLog`), which never falls.

**Limitations.**

* No water enters. Where the level outside can rise above the level
  inside, a ``stage`` segment gives the backflow.
* The law sets the depth from the state of the boundary cell, whose
  centre is half a cell up the slope from the face, and the ghost cells
  keep that level (:ref:`sec:GhostBed`). On a sloping bed the level at the side
  is therefore :math:`S \Delta n / 2` too high, and a steady profile
  converges to that of the law at first order in the cell size, at both
  orders of the scheme. In uniform flow on a slope of 0.001 at a depth of
  0.97 m the largest departure of the depth is 1.8e-3, 8.9e-4, 4.4e-4 and
  2.2e-4 of the depth at first order and 1.5e-3, 7.7e-4, 3.9e-4 and 1.9e-4
  at second for cells of 2 m, 1 m, 0.5 m and 0.25 m. Over the bed of the
  boundary cell (``flume.bc.extrapolate_bed = 0``) it was 1.0e-3, 5.1e-4,
  2.6e-4 and 1.3e-4 at first order and 1.6e-3, 8.1e-4, 4.1e-4 and 2.0e-4 at
  second. At first order the continued bed adds the first-order error of
  the bed-slope term at the last face. The offset is that of the side: the same channel with
  periodic ends holds Manning's depth to 1e-15.
* At second order the face takes the reconstructed state of the cell while
  the law is solved from its mean. In a transient the discharge passed
  then differs from the curve by a term proportional to the cell size: for
  a basin of 20 m that drains through a curve the stored volume was off by
  0.46 %, 0.22 % and 0.11 % of the volume that left for cells of 2 m, 1 m
  and 0.5 m, against 0.07 %, 0.04 % and 0.02 % at first order. A uniform
  steady state is not affected.
* A rating curve is one relation for the whole segment, read at the level
  of each face. It describes a section whose level is nearly the same from
  face to face; a level that varies strongly along a side is given as
  several segments with their own curves.
* The share by the mean velocity of the section takes no account of the
  friction of each face. A curve from a gauge fixes the total discharge,
  not its distribution over the section.
* On a section with several bed levels the discharge of a face,
  :math:`(e - z) Q / A`, can fall as the level rises: where the level
  passes the bed of higher cells the wet section grows faster than the
  discharge of the curve, and the share of the faces below falls. The
  state at such a face is then not unique, and its outflow can alternate
  from step to step about the curve. The run prints a note at the start,
  with the range of levels and the number of bed levels this holds for.
  A curve whose discharge grows at least as fast as the wet section, or
  one segment with its own curve for each bed level, avoids it.
* In fast (supercritical) flow the law does not act, and the cell beside
  the side behaves as beside any other outflow type: at second order on a
  slope of 0.02 the depth departs by up to 2.3 % from that of the cells up
  the channel. Over the bed of the boundary cell
  (``flume.bc.extrapolate_bed = 0``) the last cell was 3.3 % deeper, as
  beside a ``stage`` segment (3.1 % beside an ``outflow`` or a
  ``zero_gradient`` segment). At first order every cell up to the side
  had one depth, 0.77 % above that of Manning's law, with each of the
  four types.
* A ``normal_depth`` slope so mild that its depth is above the conjugate
  depth of fast flow that arrives sends a jump into the domain. This is
  what the law asks for. Only the arrival of a front on a dry bed has been
  run (the face then passes nothing until the depth has risen); a steady
  jump held by the law has not been tested.
* In single precision the velocity outside, :math:`R - 2 c_s`, is the
  difference of two numbers that are close in slow flow, and the discharge
  of the state outside is good to about the machine epsilon over the Froude
  number: 4e-6 at a Froude number of 0.1 and 4e-4 at 0.001. The water
  balance still closes, since the fluxes come from the solver. A ``stage``
  segment has the same property. A rating curve is read at the level
  :math:`z + h_s`, which single precision resolves to 6e-5 m at an
  elevation of 1000 m: there the bed is best given on a datum near the
  site.
* At second order the domain needs at least two cells across the side of
  these segments, as for a ``stage`` segment; the run stops otherwise.

Periodic sides and a sloping bed
--------------------------------

By default the bed repeats across a periodic side, with a step of the slope
times the length of the domain. With ``flume.bed.continue_slope = 1`` the
ghost cells take the bed of the cell they cover plus the slope times the
distance between the two: an endless inclined channel. The depth and the
discharges still repeat. Only the plane is continued, not a bowl or a
raster.
