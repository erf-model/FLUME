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
     - Take the boundary cell next to them, the bed included (zero
       gradient), where the discharge of that cell is zero or points out of
       the domain; mirror the cells inside, as a wall, where it points in.
       Water leaves and does not enter (:ref:`sec:Outflow`).
   * - ``zero_gradient``
     - Take the boundary cell next to them, the bed included, whatever the
       direction of the flow. Water leaves or enters, and nothing bounds
       what enters (:ref:`sec:ZeroGradient`).
   * - ``discharge``
     - Take the boundary cell next to them (zero gradient), as for
       ``zero_gradient``; the fluxes of the boundary faces are then replaced
       by those of the inflow hydrograph (:ref:`sec:Inflow`).
   * - ``stage``
     - Take the prescribed water level and a velocity that follows from the
       boundary cell, with the bed of the boundary cell. Water leaves or
       enters (:ref:`sec:Stage`).
   * - periodic
     - Take the cell they cover.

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

and the bed of the boundary cell in both cases.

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

* On a sloping bed, subcritical flow toward an outflow side backs up. The
  ghost cells copy the bed, so the boundary face passes the discharge of the
  cell, while the faces inside carry the bed-slope term of the hydrostatic
  reconstruction as well. In a channel of slope 0.02 with
  :math:`n` = 0.1 s/m\ :sup:`1/3`, fed with 1 m\ :sup:`2`/s (normal depth
  0.812 m, Froude number 0.44) in cells of 0.5 m, the depth at the outflow
  end at 1500 s is 1.28 m at first order and 1.83 m at second, and the
  backwater reaches 55 m and 86 m up the channel. In a steep (supercritical)
  channel only the last few cells are bent.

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
slope and the friction. Because of the limitation of the outflow side
above, a subcritical channel on a slope is tested here only with a
supercritical (steep) slope.


.. _sec:Stage:

Prescribed level
----------------

A ``stage`` segment holds the water surface at its faces at the elevation
:math:`\eta(t)` (m, on the datum of the bed): one value
(``flume.bc.<name>.level``) or a file of times and elevations
(``flume.bc.<name>.file``, :ref:`sec:LevelFiles`). Water leaves or enters as
the level and the flow inside decide: a tide or a river level at an outlet,
or a level downstream that backs water up into the domain. It needs no wind
and no pressure field.

**The state outside.** Let :math:`z` be the bed of a boundary cell,
:math:`h` its depth, :math:`u_n` its velocity along the normal that points
out of the domain and :math:`u_t` its velocity along the side; a cell at or
below ``flume.dry_depth`` (:math:`h_{\text{dry}}`) counts as dry,
:math:`h = u_n = u_t = 0`. The ghost cells of that boundary cell take its
bed and the depth of the level above it,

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
is :math:`h_g`: the face holds the prescribed depth. Because the ghost
cells take the bed of the boundary cell, the hydrostatic reconstruction
changes nothing at the face. Both statements are exact at first order; at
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
* The ghost cells take the bed of the boundary cell, as for an ``outflow``
  segment. Steady flow down a sloping bed toward a stage segment has not
  been compared with a backwater curve.

Periodic sides and a sloping bed
--------------------------------

By default the bed repeats across a periodic side, with a step of the slope
times the length of the domain. With ``flume.bed.continue_slope = 1`` the
ghost cells take the bed of the cell they cover plus the slope times the
distance between the two: an endless inclined channel. The depth and the
discharges still repeat. Only the plane is continued, not a bowl or a
raster.
