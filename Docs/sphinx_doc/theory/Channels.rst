.. _sec:Channels:

Sub-grid channels
=================

A sub-grid channel (``flume.channels.*``) is a river narrower than a cell. It
follows a path of cells, upstream first. Each cell holds a rectangular
channel of width :math:`w` below the cell size :math:`\Delta x` and a bed
:math:`z_c` below the bed :math:`z_b` of the cell, which is its bank. The
channel carries water along the path in one dimension. Above the bank the
water spreads over the whole cell and moves with the floodplain. The model
is that of Neal, Schumann and Bates (2012), with the scheme of the
floodplain (:doc:`Discretization`) applied along the channel.

Water in a channel cell
-----------------------

The water of a channel cell has one level.

.. math::

   V = w\, \Delta x\, D + \Delta x^2\, h , \qquad
   H = D + h , \qquad
   0 \le D \le d = z_b - z_c , \qquad
   h > 0 \ \Rightarrow\ D = d .

.. list-table:: Symbols
   :header-rows: 1
   :widths: 18 18 64

   * - Symbol
     - Unit
     - Meaning
   * - :math:`V`
     - m\ :sup:`3`
     - Water of the cell.
   * - :math:`w`
     - m
     - Width of the channel in the cell (the channel file), above 0 and
       below :math:`\Delta x`.
   * - :math:`z_c`, :math:`z_b`
     - m
     - Bed of the channel (the channel file) and bed of the cell (the bank).
   * - :math:`d`
     - m
     - Depth of the channel, bed to bank.
   * - :math:`D`
     - m
     - Depth of the water in the channel, up to the bank.
   * - :math:`h`
     - m
     - Depth of the water over the bank: the depth of the state
       (``depth`` in the plotfiles).
   * - :math:`H`
     - m
     - Flow depth of the channel, over its bed (``channel_depth``).
   * - :math:`Q`
     - m\ :sup:`3`/s
     - Discharge of the channel along the path, above 0 downstream
       (``channel_discharge``).
   * - :math:`\Delta x`
     - m
     - Cell size; the cells must be square.

**What moves where.** :math:`D` and :math:`Q` belong to the channel.
:math:`h`, :math:`hu` and :math:`hv` stay in the state, where the floodplain
scheme moves them. Water that reaches a cell whose channel is not full
(rain, a flux of the floodplain) first fills the channel. A cell that loses
water over the bank lowers its one level, so the channel stays full while
:math:`h > 0`.

Equations of the channel
------------------------

.. math::

   \frac{\partial A}{\partial t} + \frac{\partial Q}{\partial s} = 0 ,
   \qquad
   \frac{\partial Q}{\partial t}
   + \frac{\partial}{\partial s}\!\left(\frac{Q^2}{A} + \frac{g\, w H^2}{2}\right)
   = \frac{g H^2}{2} \frac{\partial w}{\partial s}
   - g\, w H \frac{\partial z_c}{\partial s}
   - \frac{g\, n^2\, |Q|\, Q}{A\, R^{4/3}} ,

.. math::

   A = w H , \qquad R = \frac{w H}{w + 2 H} .

:math:`s` is the distance along the path, :math:`g` gravity
(``flume.gravity``) and :math:`n` the Manning coefficient of the channel
(``flume.channels.<name>.manning``). Over the bank the mass equation is that
of the volume :math:`V` of the whole cell.

**Why the hydraulic radius of a rectangle.** The channel has a bed and two
walls, the wetted perimeter :math:`w + 2H`. Over the bank :math:`H` counts
the water above the bank too, so the perimeter stays :math:`w + 2H` (Neal et
al. 2012, Eq. 10); the water over the bank has the friction of the
floodplain.

Scheme
------

Each stage of the time step (:doc:`TimeStep`) takes the same steps as the
floodplain.

**Reconstruction.** At ``flume.order = 2`` each wet cell gets the
reconstruction of the floodplain cells along the path: van Albada
differences of the surface :math:`z_c + H`, of the bed (while the cell and
its two neighbours are wet) and of :math:`Q`. Where the depth must take its
own difference it is minmod, so that both sides keep a depth
:math:`\ge 0`. On a constant slope the beds of the two sides of a face meet
and a steady flow, one :math:`Q` along the path, presents that :math:`Q` on
every side. :math:`Q` is reconstructed rather than the velocity: the velocity
of a channel of varying width would leave the steady :math:`Q` of a cell off
by about :math:`\Delta w / (2 w)`. At ``flume.order = 1`` every side has the
values of its cell.

**Ends.** Each end cell has a neighbour beyond the end, so the end cells
are reconstructed as the others. Its bed continues the slope of the last two
cells, except at a wall (a closed upstream end or a ``wall`` outlet), where it
is the bed of the end cell. At an inflow it holds the depth of the end cell and the inflow; at a
``level`` outlet the surface that meets the outlet level at the edge; at a
``free`` outlet the depth and discharge of the end cell; at a ``wall`` the
depth of the end cell and the opposite discharge.

**Free outlet at first order.** A cell gets the force of the slope from the
steps of the bed at its two faces, half from each. The face of a ``free``
outlet takes the step of the bed of the ghost cell, so that the last cell
gets the whole force. In ``Tests/Channels/NormalDepth`` the depth is then
1.9e-3 below the normal depth in every cell, the first-order error of the
hydrostatic reconstruction on a slope. Without the step the last cells
filled until the outlet carried the inflow at a depth several times the
normal depth. At second order the reconstruction meets the ghost bed at
the face and the face has no step. The inflow face takes no step at first
order, so the first cell gets half the force of the slope; its depth and
discharge differ from those of the other cells by 3e-4 and 2.6e-3 of the
normal values.

**Faces.** A face between two cells :math:`a` and :math:`b` has the width

.. math::

   w_f = \tfrac{1}{2}\,(w_a + w_b) .

Each side presents the velocity :math:`Q / (w_f H)`, so the face carries the
discharge of the side it takes it from whatever :math:`w_f` is. The face
depths come from the hydrostatic reconstruction of the floodplain, with the
step of the bed across the face, and the flux is HLLC times :math:`w_f`.
The width term and the slope of the bed are the pressure each cell presents
to its faces, :math:`\tfrac{1}{2} g\, w_f H_f^2` on each side, and, at
second order, :math:`-g\, w H\, \Delta\eta` for the slope of the surface
inside the cell. Still water then stays still.

**Why the mean width.** With the smaller of the two widths the error in the
width was first order: the face of a channel that widens by
:math:`\Delta w` per cell is too narrow by :math:`\Delta w / 2`. The mean
is second order.

**Friction.** After the fluxes, Manning friction is solved exactly at the
new discharge, as on the floodplain (:doc:`SourceTerms`):

.. math::

   Q^{\ast} + \Delta t\, c\, |Q^{\ast}|\, Q^{\ast} = q , \qquad
   c = \frac{g\, n^2}{A\, R^{4/3}} , \qquad
   Q^{\ast} = \frac{2\, q}{1 + \sqrt{1 + 4\, \Delta t\, c\, |q|}} ,

with :math:`q` the discharge after the fluxes. A steady flow then balances
gravity and friction whatever the step. With the linearised form
:math:`q / (1 + \Delta t\, c\, |q|)` the steady state depended on the
step.

The floodplain over a channel
-----------------------------

On a face between two cells of a channel, the water of the floodplain
crosses :math:`\Delta x - w_f` and not :math:`\Delta x` (Neal et al. 2012,
Eq. 13). Its mass flux is scaled by

.. math::

   \psi = 1 - \frac{w_f}{\Delta x} .

The momentum fluxes and the slope of the bed stay those of a unit width,
so the unit discharge of the floodplain follows the same balance as
elsewhere and still water stays still. In uniform flow over the bank the
floodplain of the channel row then carries :math:`(\Delta x - w)\, q(h)`
and the channel :math:`Q(H)`: the split of Neal et al. (2012, Eqs. 12
to 14).

Coupling with the step
----------------------

In each stage of the step (``Flood::advance_stage``):

1. **Exchange.** The water over the bank of a cell whose channel is not
   full fills the channel.
2. **Channel fluxes** from the state at the start of the stage, the inflow
   being the mean discharge of the step.
3. **Floodplain fluxes**, then :math:`\psi` on the channel faces, before the
   outflow limiter.
4. **Limiter.** After the outflow limiter of the floodplain, a channel cell
   gives no more water than it holds less what its floodplain gives away.
5. **Update.** The new volume of each channel cell is shared again between
   channel and floodplain at one level, and :math:`Q` takes its fluxes and
   friction.

At ``flume.order = 2`` the channel takes the two stages and the mean of the
step, as the state does. The sources (rain, infiltration and the others)
act on the floodplain; the water they leave on a cell whose channel is not
full fills it at the end of the step.

**Time step.** Each wet channel cell :math:`k` bounds the step by

.. math::

   \frac{C}{\Delta t} \ge \left(\frac{|Q|}{w_{\min} H} + \sqrt{g H}\right)
   \frac{\max(w_k, w_{f,\mathrm{lo}}, w_{f,\mathrm{hi}})}{w_k}\, \frac{1}{\Delta x} ,

with :math:`C` the CFL number (``flume.cfl``), :math:`w_{\min}` the
narrowest of the cell and its neighbours and :math:`w_{f}` the widths of
its faces (the mean of the two cells; a cell at the end of a reach has one
face), and an inflow by the speed of its depth. **Why the width ratio.** The fluxes of a face are its width
times the flux per unit width, and they change the water of a cell of
width :math:`w_k`. A cell narrower than its faces then changes by
:math:`w_f / w_k` times as much in one step as a cell of the face width,
so its step must be that much shorter. Without the ratio a cell of 0.5 m
between cells of 9 m (``Tests/Channels/Contraction``) emptied at the CFL
numbers of the floodplain. Water still to enter a dry channel makes
the domain wet, as at a discharge segment.

**Ranks and GPUs.** The cells of all the channels are in one list, the same
on every rank. Each rank gathers the depth :math:`h` of the cells of its
boxes by a sum over the ranks, to which only the owner of each cell gives a
value, so the channels advance to the same bit on any number of ranks. Each
rank writes back the cells of its own boxes.

Water balance
-------------

Each channel adds three columns to ``water_balance.txt``
(:ref:`sec:WaterBalanceLog`): the water that entered at its upstream end, the water
that left at its downstream end, and the water its channel holds less that
at step 0. The water over the bank is part of ``stored``. A checkpoint
holds the cell, width, bed, :math:`D` and :math:`Q` of every row and the
three volumes, so a restart continues to the last bit; a restart with a row
in another cell, or of another width or bed, stops.

Limits
------

- The channel is a rectangle. A cross-section of another shape, or a
  channel whose width varies with the depth, is not modelled.
- The cells must be square, and two cells in a row of the path must share a
  face: a channel does not cross a cell corner.
- A channel cell is not a building cell, and a face between two cells of a
  channel is not the face of a weir or a bridge.
- Channels do not join: each has its own inflow and outlet.
- The channels do not take the pressure head of an air pressure that varies
  (``flume.surge.*``); the run stops when both are given.
- The scaling :math:`\psi` acts on the mass flux of the floodplain across
  a channel face, not on its momentum fluxes, which stay those of a unit
  width (see above). The water of the floodplain over a channel therefore
  takes the momentum of a full face while it moves the mass of
  :math:`\Delta x - w_f`; in uniform flow the two agree.
- A channel whose width changes sharply from one cell to the next is seen
  through faces of the mean width: a single narrow cell between wide ones
  passes the flow with a smaller fall of the surface than a contraction
  resolved by the grid (6 mm against 0.05 m in
  ``Tests/Channels/Contraction``).
- A channel starts from the level surface of ``flume.init.surface_elevation``
  or dry, at rest; the run stops when ``flume.init.velocity`` is not
  ``0 0``.

Verification
------------

``Tests/Channels`` (:doc:`../Verification`): the four MacDonald pseudo-2D
solutions of SWASHES (Delestre et al. 2013), the Manning normal depth in
bank and over the bank, still water at three levels over a channel that
turns twice, a channel that narrows in one cell, and a rebuild of the
second test of Neal et al. (2012) against a fine grid that resolves the
channel.
