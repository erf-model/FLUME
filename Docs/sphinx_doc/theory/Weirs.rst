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
     - Elevation of the crest (``flume.weirs.<name>.crest``), or the
       crest of the table ``flume.weirs.<name>.crest_file`` at the time of
       the stage (below).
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
:math:`C` = 0.8, :math:`H` = 1 m and :math:`T` = 0.9 m over a crest 1 m
above the bed (depths of 2 m and 1.9 m, :math:`\nu` = 0.5), the law gives
1.009 m\ :sup:`2`/s and the limit 0.443 m\ :sup:`2`/s
(``weirs_step_quarter_np1``); over a crest at the bed (depths of 1 m and
0.9 m) the step is longer and the limit 0.313 m\ :sup:`2`/s. Under the
limit the level difference of the two cells falls by half in a stage
through this face. The exchange between
the two cells is then as fast as the grid allows, and the exchange between
two basins is set by the flow towards those cells, which the scheme
computes. The free form is not limited.

The free form needs no limit: in a stage it moves at most
:math:`0.55\, C\, \nu` of the water over the crest, with
:math:`\nu \le 1` and :math:`C \le 1.5`, and it does not depend on the
tail water.

A weir adds nothing to the bound of the time step (:doc:`TimeStep`).

A crest in time
---------------

With ``flume.weirs.<name>.crest_file`` the crest is a table in time in
place of one elevation:

.. math::

   z_c(t) = z_k \quad (t_k \le t < t_{k+1}, \ \texttt{step}) , \qquad
   z_c(t) = z_k + \frac{t - t_k}{t_{k+1} - t_k}\, (z_{k+1} - z_k)
   \quad (\texttt{linear}) ,

with :math:`(t_k, z_k)` the lines of the file, :math:`z_c = z_0` before
:math:`t_0` and the last :math:`z_k` after the last line
(``flume.weirs.<name>.interpolation``, ``linear`` by default; the same
table as a hydrograph, :doc:`../Inputs`). Every :math:`z_k` is at or
above the bed of the cells beside the weir, so every crest between two
lines is too.

**When it is read.** In each stage of the step, before the law replaces
the fluxes, at the time of the stage: the start of the step in the first
stage and its end in the second, the times the stage segments take
(``flume.bc.<name>.type = stage``). At first order the step has one stage,
at its start. A crest that jumps at :math:`t_k` within a step of second
order acts in its second stage only.

**What it is for.** A gate in a wall that is shut or opened at a set time,
stop-logs put in one after the other, a temporary barrier (for example
filled-cell walls such as HESCO units) put up before the flood, or taken
down after it. Krishnamoorthy et al. (2026) (:doc:`../References`) report
temporary HESCO walls put in place by an Iowa utility before the March
2019 flood; the substation example (:ref:`sec:SubstationExample`) is the
setting.

**What does not change.** Only the crest: the law, the limit of a stage,
the water balance and the time step are as above. A crest at the bed is
still a weir, with the law in place of the flux of the scheme. It is not
an open face: the discharge is that of a broad crest at grade, and the
velocity of the approach is left out, so a basin drains through it more
slowly at first than through the same gap without a weir, and both end at
the same level. An opening that should carry the flux of the scheme is
left out of the weir instead.

Nothing of the table is in the checkpoint: the crest is a function of the
time, and a restart reads the table of its inputs (``weirs_crest_restart_*``).
A table changed between the checkpoint and the restart is used from the
restart time on without a check, as a changed ``.crest`` is.

A breach
--------

A weir with a fixed crest :math:`z_0` (``flume.weirs.<name>.crest``) may
breach (``flume.weirs.<name>.breach.*``). From the start time
:math:`t_b` the crest falls linearly to the base :math:`z_b` over the
duration :math:`D`:

.. math::

   z_c(t) = z_0 \quad (t < t_b) , \qquad
   z_c(t) = z_0 + \min\!\left(\frac{t - t_b}{D}, 1\right) (z_b - z_0)
   \quad (t \ge t_b) ,

with :math:`z_b < z_0` and :math:`z_b` at or above the bed of the cells
beside the weir. It is computed in double precision as a linear crest
table with the lines :math:`(t_b, z_0)` and :math:`(t_b + D, z_b)` reads
it (the fraction over the gap of the two times as doubles, which need not
be :math:`D` exactly), and it is read at the times of the stages as a
crest in time is (above).

**When it starts.** At :math:`t_b` = ``.breach.time``, or on overtopping:
with ``.breach.trigger_head`` = :math:`H_t`, at the end of the first step
at which

.. math::

   \max_{\text{cells beside the weir},\ h > h_\text{dry}}
   \left(h + z - z_0\right) \ \ge\ H_t ,

over the cells on both sides of the weir (one maximum over the ranks per
step while the breach has not started). :math:`h_\text{dry}` is
``flume.dry_depth``. The head is read at the end of each step only: a
head already above :math:`H_t` at the start starts the breach at the end
of step 1 (also inside ERF, whose start-up calls leave it alone). The
next step reads the falling crest. The start can be late by up to one
step, as a level read at the end of each step is; the run prints the time
and the step.  With ``.breach.time`` the time is that of the run (inside
ERF, ERF's time).

**Symbols.** :math:`z_0`: the crest of ``.crest``, m; :math:`z_b`: the
base, m (``.breach.base``); :math:`D`: the duration, s
(``.breach.duration``); :math:`t_b`: the start time, s; :math:`H_t`: the
trigger head over the crest, m; :math:`h` and :math:`z`: depth and bed of
a cell beside the weir, m.

**What it is for.** A wall or an embankment that fails at a known time, or
once the water overtops it by a given height. The whole weir breaches at
once: to breach a section of a wall, the wall is given as several weirs
and only the section has a breach.

**What does not change.** The law, the limit of a stage, the water balance
and the time step are as above; the crest only falls (a fall within a
step of second order acts as a crest in time does).

**Restart.** A breach at a time keeps nothing in the checkpoint: as a
crest table, it is a function of the time, so it may be added on a restart
(for example several breach scenarios from one spin-up checkpoint,
``weirs_breach_late_restart_np2``) or changed without a check. A breach on
a head keeps its start time, with the trigger head, crest, base and
duration it was found with: a restart after the start keeps it, and a
restart whose values differ from those of the checkpoint, or whose weir
has such a breach the checkpoint lacks, or lacks one the checkpoint has,
stops (``abort_weirs_breach_restart_*``).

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
* A weir is closed under its crest. A gate that rises or falls over the
  whole weir is a crest in time (above); a gate in part of a wall is a
  weir of its own on that part. A culvert (:ref:`sec:Culverts`) between the
  cells of its two sides gives an opening of a fixed size, and a bridge
  (:ref:`sec:Bridges`) end to end with the weir on its grid line gives an
  opening under a deck.
* A crest in time follows its table: it does not respond to the flow (no
  gate worked by a level). A breach responds once, to the head at its
  start; it then falls linearly. The opening does not widen with the
  flow (no erosion law, such as those of Froehlich type), and buildings
  and the bed do not breach.
* A breach acts on the whole weir. A section of a wall is a weir of its
  own.
* A crest that jumps within a step of second order acts in the second
  stage only: an error of the order of the step, once per jump. A crest
  that varies smoothly is read at the times of the two stages, which keeps
  the scheme second order in time.
* A weir cannot be used with an air pressure that varies
  (``flume.surge.pressure_gradient``, a surge file with a gradient,
  ``flume.surge.pressure_grids``, #45, or ``flume.surge.erf_pressure = 1``):
  the run stops. The wind stress can
  be used.
* A weir cannot lie on a side of the domain, also where the side is
  periodic.
* A weir has one crest elevation and one coefficient along its length; a
  crest that varies is given as several weirs.
