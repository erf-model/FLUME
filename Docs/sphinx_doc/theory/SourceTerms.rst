Source terms
============

A source term changes the state in a cell without a flux between cells. Each
source is a class with a name and one step of :math:`\Delta t`
(``Source/FLUME_Source.H``). The active sources are printed at start-up and
act once per step, after all the explicit stages, in this order: rain (less
what the canopy intercepts), inflows inside the domain, infiltration,
the soil water (:ref:`sec:SoilWater`), storm-drain inlets, the drainage network (:ref:`sec:Sewer`), pumps, culverts, evaporation, the evaporation of the soil layer (:ref:`sec:SoilEvaporation`), the wind stress (:ref:`sec:Surge`), then
Manning friction. They act on a dry domain too. A weir (:ref:`sec:Weirs`)
is listed as two sources, ``weir_<name>_lo`` and ``weir_<name>_hi``, after
the culverts; they only hold its two columns of the water balance, and the
weir itself acts on the fluxes of each stage. A bridge (:ref:`sec:Bridges`)
is listed the same way, as ``bridge_<name>_lo`` and ``bridge_<name>_hi``,
after the weirs.

At second order three of them act inside the stages instead
(``flume.sources_in_stages = 1``, the default): the rain and the wind stress
on the first stage, and Manning friction in both (:ref:`sec:Friction`, at
second order). The others act after the step as above. With
``flume.sources_in_stages = 0`` all of them act after the step, as before
this option.

The bed-slope term is not one of these sources: it is part of each explicit
stage (:ref:`sec:HydrostaticReconstruction`).

.. _sec:Rain:

Rain
----

Rain is the same in every cell, with a rate :math:`r(t)` given by a table of
times :math:`t_0 < \dots < t_N` and rates :math:`r_0, \dots, r_N \ge 0`.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - ``flume.rain.type``
     - Rate
   * - ``constant``
     - :math:`r(t) = r_0` (``flume.rain.rate``).
   * - ``hyetograph``, ``step``
     - :math:`r_k` from :math:`t_k` to :math:`t_{k+1}`
       (``flume.rain.file``).
   * - ``hyetograph``, ``linear``
     - Linear in time between the entries.

Before :math:`t_0` the rate is :math:`r_0`; from :math:`t_N` on it is
:math:`r_N`.

**Step.** The step from :math:`t^n` to :math:`t^{n+1}` adds to every depth
the integral of the rate,

.. math::

   \Delta h = I(t^{n+1}) - I(t^{n}) , \qquad
   I(t) = \int_{t_0}^{t} r(\tau)\, d\tau ,

evaluated in closed form from the table. The discharges are not changed:
rain brings no horizontal momentum. Rain falls on every cell, wet or dry.

**Properties.**

* The depth added over a run is :math:`I(T) - I(0)` to round-off, whatever
  the steps: a change of rate inside a step is integrated exactly.
* Each cell keeps the part of the rain that the addition rounded away and
  adds it with the next step (a compensated sum). In single precision the
  rain of one step can be below the rounding of the depth; the sum keeps it.
  A negative carry (rain rounded up) waits while the cell holds less than
  it, so rain never takes the depth below 0, also in a cell that another
  source (infiltration) has just emptied.
* Rain is first order in time at both orders of the scheme. At second
  order it is added on the first stage (``flume.sources_in_stages = 1``),
  with the whole step, and the same depth is added to the state the mean
  is taken with, so it is counted once.

The solver asks a forcing provider (``Source/FLUME_Forcing.H``) for the depth
of rain over an interval and for the largest rate over an interval
(:ref:`sec:RainStep`). Rain that varies in space comes from two further
providers (:ref:`sec:RainSpace`).

.. _sec:RainSpace:

Rain that varies in space
-------------------------

Both providers give each cell the integral of the rate over the cell and
the step, divided by the cell area. The compensated sum and the step bound
are those of :ref:`sec:Rain`.

**Gridded rain** (``gridded``). Entry :math:`k` of the index file is a time
:math:`T_k` and a grid of rates :math:`g_{k,m}` (m/s) on cells :math:`A_m`.
On a solver cell :math:`\Omega_{ij}` of area :math:`|\Omega_{ij}|`,

.. math::

   M_{k,ij} = \frac{1}{|\Omega_{ij}|} \sum_m |\Omega_{ij} \cap A_m|\, g_{k,m} ,
   \qquad
   \Delta h_{ij} = \sum_k w_k\, M_{k,ij} , \qquad
   w_k = W_k(t^{n+1}) - W_k(t^{n}) ,

where :math:`W_k(t)` is the integral up to :math:`t` of the weight of entry
:math:`k` in the rate: 1 from :math:`T_k` to :math:`T_{k+1}` (``step``), or
the hat function that is 1 at :math:`T_k` and 0 at :math:`T_{k\pm1}`
(``linear``); the first weight is 1 before :math:`T_0` and the last after
:math:`T_N`.

* Cell edges are formed in grid units by one formula, so neighbouring cells
  share each edge to the last bit and the rain on the domain is the
  integral of the grid over it, to round-off.
* An edge within 16 epsilons of a whole grid unit is set to it, so a grid
  cell beyond it is not read through a sliver of round-off.
* The weights are differences of :math:`W_k`, so the weights of all steps
  add up to those of the run: the volume delivered is the integral of the
  input, whatever the steps.
* The step bound is the largest mapped rate of the grids an interval uses.

**Moving cell** (``moving_cell``). With peak rate :math:`P`, standard
deviation :math:`\sigma`, centre :math:`\mathbf{c}_0` at :math:`t = 0` and
velocity :math:`\mathbf{v}`,

.. math::

   r(\mathbf{x}, t) = P \exp\left(-\frac{|\mathbf{x} - \mathbf{c}(t)|^2}{2\sigma^2}\right),
   \qquad
   \mathbf{c}(t) = \mathbf{c}_0 + \mathbf{v}\, t .

The mean over a cell :math:`[x_a, x_b] \times [y_a, y_b]` at one time is
exact:

.. math::

   \frac{P}{|\Omega_{ij}|}\, \frac{\pi \sigma^2}{2}\,
   \left[\mathrm{erf}\,\frac{x_b - c_x}{\sqrt{2}\sigma} - \mathrm{erf}\,\frac{x_a - c_x}{\sqrt{2}\sigma}\right]
   \left[\mathrm{erf}\,\frac{y_b - c_y}{\sqrt{2}\sigma} - \mathrm{erf}\,\frac{y_a - c_y}{\sqrt{2}\sigma}\right] .

* Each difference is formed from :math:`\mathrm{erfc}` on the side away
  from the centre, so a cell far from the centre keeps its digits.
* In time: the 4-point Gauss-Legendre rule on
  :math:`n = \max(1, \lceil 4|\mathbf{v}|\,\Delta t/\sigma \rceil)`
  sub-intervals, so the centre moves at most :math:`\sigma/4` in each. A
  cell at rest is exact with one.
* A cell of peak 0 adds nothing and is not integrated. A step that needs
  more than :math:`10^4` sub-intervals stops the run.
* Centre positions are formed in double precision relative to
  ``flume.prob_lo``. The step bound is :math:`P`.

.. _sec:InflowSource:

Inflows inside the domain
-------------------------

An inflow (``flume.inflows.*``) adds the discharge :math:`Q(t)`,
m\ :sup:`3`/s, of a hydrograph file to the cell that holds a point, or to
the cells a line crosses: a river that enters away from the domain's sides,
a culvert outlet, a pumped discharge or a manhole that overflows. The file
and its interpolation are those of a discharge segment
(:ref:`sec:Inflow`).

**Cells of a line.** The line from :math:`(x_0, y_0)` to :math:`(x_1, y_1)`
is cut where it crosses the lines of the grid; each piece goes to the cell
that holds its middle. Cell :math:`c` takes the part

.. math::

   f_c = \frac{L_c}{L} , \qquad \sum_c f_c = 1 ,

with :math:`L_c` the length of the line inside it and :math:`L` the whole
length. A piece along a cell face, to rounding, goes to the cell above it
or to its right (as a point on a face does), and one on the upper edge of
the domain to the last cell. A piece shorter than :math:`10^{-12} L`, the
rounding where the line passes through a corner of the grid, is dropped,
so a cell the line only touches at a corner is not one of its cells. A point is one cell with :math:`f_c = 1`, the cell of a gauge
at that location (:ref:`sec:Gauges`).

**Step.** The step from :math:`t^n` to :math:`t^{n+1}` adds to the depth
of cell :math:`c`

.. math::

   \Delta h_c = \frac{f_c \left(I(t^{n+1}) - I(t^n)\right)}{\Delta x\, \Delta y} ,
   \qquad I(t) = \int_{t_0}^{t} Q(\tau)\, d\tau ,

with :math:`I` in closed form from the table, as for the rain. The
discharges are not changed: the water enters with no horizontal momentum,
and the bed and the pressure of the water around it set it moving.

**Properties.**

* The volume added over a run is :math:`I(T) - I(0)` to round-off, whatever
  the steps; the balance column ``inflow_<name>`` holds it
  (:doc:`WaterBalance`).
* Each cell keeps the part of the depth that the addition rounded away, as
  for the rain (a compensated sum), so a small discharge into deep water is
  not lost.
* The step bound of the rain covers the inflows (:ref:`sec:RainStep`).
* Inflows act after the rain and before the infiltration, so the soil and
  the drains see their water in the same step.

**Limitations.**

* No momentum: a jet that enters fast (a pipe outlet into a pool) has its
  speed set by the flow around it, not by the pipe. A river that enters
  through a side with its own momentum is a discharge segment
  (:ref:`sec:Inflow`). For the same reason a line across a stream that
  flows slows it there: the new water takes a share of the stream's
  momentum, as a drag of :math:`Q u / A` per unit area.
* The discharge is spread over the cells by length only, not by depth or
  conveyance.
* A cell of an inflow cannot be a building cell (``flume.buildings.file``);
  the run stops.
* The source is first order in time at both orders of the scheme, like the
  other sources.

.. _sec:Interception:

Canopy interception
-------------------

Leaves and branches hold part of the rain before any reaches the ground
(``flume.interception.capacity``). Each cell has a storage capacity
:math:`C \ge 0` (a depth: one value, or a map) and a store :math:`S` that
starts empty. With :math:`P(t)` the rain fallen on the cell since the start,

.. math::

   S(t) = \min\bigl(P(t),\, C\bigr) , \qquad
   T(t) = P(t) - S(t) ,

and :math:`T`, the throughfall, is the water that reaches the ground.

**Step.** With :math:`\Delta P` the rain of the step on the cell, the store
takes

.. math::

   \Delta S = \min\bigl(\Delta P,\; C - S\bigr)

and the depth of the cell rises by :math:`\Delta P - \Delta S`. The canopy
acts on the rain before it is added to the cell: the water it holds never
enters the state, so the depth and the discharges of the cell are not
touched.

**Properties.**

* :math:`S` depends on the rain fallen and not on the steps: a store that
  fills inside a step takes what it lacked, to one rounding of :math:`C`.
* :math:`S` is a compensated sum, like the rain's, so a run of many small
  steps keeps it in single precision. The rain of each step is split
  between the store and the ground without loss: each cell's depth plus
  :math:`S` stays the rain it got, to a few epsilons.
* The rain may come from any provider (:ref:`sec:Rain`,
  :ref:`sec:RainSpace`, or ERF's microphysics); the store of a cell fills
  from the rain of that cell.
* The curve-number infiltration (:ref:`sec:Infiltration`) takes its loss
  from the throughfall :math:`T`, not from :math:`P`.
* :math:`C = 0` is a cell with no canopy: its store stays at exactly 0.
* :math:`S` is written to the plotfiles as ``intercepted_depth`` and its
  sum is the ``intercepted`` column of the water-balance log
  (:doc:`WaterBalance`). The ``rain`` column counts all the rain,
  :math:`P`.

**Limitations.**

* One storm: the store does not drain to the ground and does not
  evaporate, so it does not empty between two bursts of rain.
* The capacity is an input. FLUME does not compute it from a leaf area index
  or a land-cover class; ``tools/prepare_rasters.py --canopy-table`` writes it
  from land cover and the user's table.
* Water that runs onto a cell from its neighbours is not intercepted.
* Rain from ERF's microphysics can be corrected below 0 in a step. The
  correction does not empty the store: it is taken from the later rain that
  reaches the ground. Until the store is full, :math:`S` can then be above
  :math:`\min(P, C)` by the correction, and a replayed run
  (:ref:`sec:RainReplay`), which holds the net rain, can differ from the
  coupled one by as much. The water balance closes in both.

.. _sec:Infiltration:

Infiltration
------------

Infiltration takes water from the surface into the soil
(``flume.infiltration.type``). Each step a loss model gives a depth
:math:`\Delta F` for each cell, which the cell loses, never more than the
water :math:`W` it holds after the rain of the step. The water that leaves
takes its share of the discharge: :math:`\mathbf{q}` is scaled by
:math:`(h - \Delta F)/h`, so the velocity does not change, and a cell left at
or below :math:`h_{\mathrm{dry}}` holds no discharge. The cumulative loss
:math:`F` of each cell is written to the plotfiles as ``infiltrated_depth``.
It adds the depth actually removed, :math:`h - h_{\mathrm{new}}` as stored
(the subtraction rounds), in a compensated sum like the rain's, so the depth
plus :math:`F` of each cell stays the water it got, to a few epsilons over
any number of steps. So the water balances: water on the surface plus :math:`F`, summed over
the cells, is the initial water plus the rain, less what leaves through the
sides. Building cells and cells with :math:`K_s = 0`, :math:`CN = 100` or
:math:`f_{\max} = 0` infiltrate nothing. ``sma``, a capacity that falls as
a soil layer fills, is in :ref:`sec:SmaInfiltration`.

**Green-Ampt** (``green_ampt``), as in Rossman and Huber (2016, section
4.4). With the saturated hydraulic conductivity :math:`K_s`, the suction
head at the wetting front :math:`\psi_s`, the initial moisture deficit
:math:`\theta_d` and :math:`M = \psi_s \theta_d`, the infiltration rate of a
saturated surface is

.. math::

   f = K_s \left(1 + \frac{M}{F}\right) .

With :math:`i = W/\Delta t`, the rate at which water is available in the
step:

* :math:`i \le K_s`: the cell loses :math:`W`.
* Otherwise the surface is saturated once :math:`F` reaches

  .. math::

     F_s = \frac{K_s M}{i - K_s}

  (their eq. 4-29). Below :math:`F_s` the cell loses :math:`W` if
  :math:`F + W < F_s`. Else :math:`F` rises to :math:`F_s` at the rate
  :math:`i`, after :math:`t_s = (F_s - F)/i`, and follows the integrated
  equation for the rest of the step (eq. 4-32):

  .. math::

     K_s \tau = (F_2 - F_1) - M \ln\frac{F_2 + M}{F_1 + M} ,

  with :math:`\tau = \Delta t - t_s` (or :math:`\Delta t` when already
  saturated), :math:`F_1` the cumulative loss at the start of
  :math:`\tau` and :math:`F_2` at its end.

**Why the integrated equation.** It is exact for any :math:`\tau`, so the
ponded infiltration does not depend on the step. :math:`F_2` is found by
Newton's method from the upper bound
:math:`F_1 + K_s\tau + \sqrt{2 M K_s \tau}`, in double precision, with a
series for :math:`u - \ln(1 + u)` when :math:`u = (F_2 - F_1)/(F_1 + M)` is
small. When the surface is saturated the rate is at most :math:`i`, so the
loss is at most :math:`W`.

Representative parameters by soil class are in Rossman and Huber (2016,
Table 4-7, after Rawls et al., 1983). Ponded water at :math:`t = 0` is taken
as rain of rate :math:`h/\Delta t` in the first step; the surface then
saturates when :math:`F` reaches :math:`F_s \approx K_s M \Delta t / h`,
after :math:`K_s M \Delta t^2 / h^2`, instead of at once. Exact ponding
reaches the same :math:`F_s` after half that time, so :math:`F` lags by
about :math:`K_s M \Delta t^2 / (2h^2)`: :math:`3.7 \times 10^{-6}` s in
the test of :ref:`sec:VerifyInfiltration`.

**Curve number** (``curve_number``), the NRCS runoff curve number used as a
loss on the rain (NRCS, 2004; Woodward et al., 2003). With :math:`P` the rain
fallen on the cell since the start, the potential retention :math:`S` and
the initial abstraction :math:`I_a = \lambda S`,

.. math::

   S = 25.4 \left(\frac{1000}{CN} - 10\right)\ \mathrm{mm} , \qquad
   Q = \frac{(P - I_a)^2}{P - I_a + S}\ \ (P > I_a), \quad Q = 0\ \ (P \le I_a),

and the cumulative loss is :math:`L(P) = P - Q`, computed as
:math:`I_a + (P - I_a) S / (P - I_a + S)` above :math:`I_a`. :math:`P` is a
compensated sum, like the rain's, so a run of many small steps keeps it in
single precision. Each step the
cell loses :math:`L(P_{n+1}) - L(P_n)`, which is at most the rain of the step
(:math:`dL/dP \le 1`). Water that runs onto a cell from its neighbours is
not infiltrated: the loss depends on the cell's own rain only. Under a
canopy (:ref:`sec:Interception`) :math:`P` is the throughfall of the cell.
The initial abstraction and the canopy store are then both taken: FLUME
does not reduce one for the other.

**Which CN.** The handbook tables of curve numbers assume
:math:`\lambda = 0.2`. FLUME does not convert: the curve number given must
match ``flume.infiltration.cn.ia_ratio``. For :math:`\lambda = 0.05`,
Woodward et al. (2003, eqs. 8 and 9) relate the retentions (in inches) and
the curve numbers by

.. math::

   S_{0.05} = 1.33\, S_{0.2}^{1.15} , \qquad
   CN_{0.05} = \frac{100}{1.879\,(100/CN_{0.2} - 1)^{1.15} + 1} .

For example :math:`CN_{0.2} = 75` gives :math:`CN_{0.05} = 65.31` (their
Table 4).

**Limitations.**

* By default a run is one storm: the soil does not recover between storms.
  ``flume.infiltration.green_ampt.recovery = swmm`` adds the recovery of
  Rossman and Huber (2016, section 4.4.2) to Green-Ampt
  (:ref:`sec:GreenAmptRecovery`). There a saturated soil takes
  :math:`75/\sqrt{K_s}` hours (:math:`K_s` in in/h) to recover fully: 106 h
  for :math:`K_s = 12.7` mm/h, much longer than a flood of a few hours. The
  curve number has no recovery.
* Green-Ampt leaves out the depth of the ponded water from the head that
  drives infiltration (Rossman and Huber, 2016, eq. 4-27, assume it small
  next to :math:`\psi_s`). Under deep ponding the loss is then low.
* The curve number does not infiltrate run-on water, and it has no rate:
  a cell's loss follows its rain, whatever the soil under ponded water.
* Infiltration is first order in time at both orders of the scheme, like
  the other sources.

.. _sec:GreenAmptRecovery:

Recovery of the infiltration capacity between storms
----------------------------------------------------

**Why.** Green-Ampt lowers the infiltration capacity of a cell as its
cumulative infiltration :math:`F` grows, and by default :math:`F` only
grows: a second storm after a dry spell meets soil as wet as at the end of
the first. With ``flume.infiltration.green_ampt.recovery = swmm`` the soil
of a cell with no water on it recovers. The routine is the empirical one of
SWMM (Rossman and Huber, 2016, sections 4.4.2 and 4.4.3). ``none``, the
default, keeps the run of one storm, to the bit.

**What.** Three constants come from the conductivity of the cell alone.
With :math:`s = \sqrt{K_s}`, :math:`K_s` in in/h (the :math:`K_s` the
infiltration uses, after the burn factors of :ref:`sec:BurnSeverity`):

.. math::

   L_u = 4 s \ \text{in} , \qquad
   k_r = \frac{s}{75} \ \text{h}^{-1} , \qquad
   T_r = \frac{4.5}{s} \ \text{h}

(their eqs. 4-33, 4-36 and 4-37). :math:`L_u` is the thickness of the upper
soil zone, :math:`k_r` the recovery constant and :math:`T_r` the shortest
dry time after which new rain is a new storm. For :math:`K_s = 0.5` and
0.1 in/h, :math:`L_u` is 2.83 in (71.8 mm) and 1.26 in (32.1 mm), as in the
manual; :math:`1/k_r` is 106 and 237 h and :math:`T_r` 6.4 and 14.2 h.

Each cell keeps four values beside the infiltrated depth of the run:

* :math:`F`, the infiltration of the storm in progress (m);
* :math:`D = L_u \theta_{du}`, the water the upper zone lacks (m), with
  :math:`\theta_{du}` the moisture deficit of the upper zone, between 0 and
  :math:`D_{\max} = L_u \theta_{d\max}`; :math:`\theta_{d\max}` is the
  ``deficit`` key;
* :math:`M = \psi_s \theta_d`, with :math:`\theta_d` the deficit at the
  start of the storm in progress (m);
* :math:`T`, the time left before a dry cell starts a new storm (s).

At the start :math:`F = 0`, :math:`D = D_{\max}`,
:math:`M = \psi_s \theta_{d\max}` and :math:`T = 0`. In a step of
:math:`\Delta t`, with :math:`W` the water the cell holds after the rain of
the step:

1. :math:`T \leftarrow \max(T - \Delta t, 0)`.
2. If :math:`W = 0` the cell recovers. With
   :math:`r = k_r D_{\max} \Delta t`,

   .. math::

      D \leftarrow \min(D + r, D_{\max}) , \qquad
      F \leftarrow \max(F - r, 0) .

   If :math:`T = 0` a new storm starts:
   :math:`M = \psi_s \theta_{d\max}\, D / D_{\max}` and :math:`F = 0`.
3. If :math:`W > 0` the cell infiltrates :math:`\Delta F` as in
   :ref:`sec:Infiltration`, with this :math:`F` and :math:`M`. If
   :math:`W/\Delta t > K_s`, :math:`T = T_r`. Then
   :math:`F \leftarrow F + \Delta F` and
   :math:`D \leftarrow \max(D - \Delta F, 0)`.

The recovery is linear in time, so away from the dry time :math:`T_r` it
depends little on the step: in the example below the third storm
infiltrates 19.126, 19.125 and 19.125 mm with steps of 5, 30 and 120 s. The
step that empties a cell and the step that starts a new storm are whole
steps, so a storm that comes within one step of :math:`T_r` after the last
one can be the same storm at one step size and a new storm at another
(see the limitations).
``infiltrated_depth`` and the ``infiltrated`` column of the water
balance stay the water removed since the start of the run: the recovery
changes the rate at which the soil takes water, not the water it has taken.

**Example** (``Tests/GreenAmptRecovery``): :math:`K_s = 1` in/h
(:math:`L_u = 101.6` mm, :math:`1/k_r = 75` h, :math:`T_r = 4.5` h),
:math:`\psi_s = 100` mm, :math:`\theta_{d\max} = 0.25`, four storms of
76.2 mm/h for 30 min (38.1 mm each) on a closed, flat domain:

.. list-table::
   :header-rows: 1
   :widths: 10 22 38 15 15

   * - Storm
     - Dry time before it
     - State at its start
     - Infiltrated while it rains, with recovery
     - The same, without
   * - 1
     - (start)
     - :math:`F = 0`, :math:`M = 25` mm
     - 31.11 mm
     - 31.11 mm
   * - 2
     - 3.3 h, below :math:`T_r`
     - same storm: :math:`F = 36.97` mm, :math:`M = 25` mm
     - 19.56 mm
     - 19.40 mm
   * - 3
     - 11.0 h, above :math:`T_r`
     - new storm: :math:`F = 0`, :math:`M = 3.66` mm
     - 19.12 mm
     - 16.47 mm
   * - 4
     - 103 h, above :math:`1/k_r`
     - recovered: :math:`F = 0`, :math:`M = 25` mm
     - 31.11 mm
     - 15.31 mm

**Fields and restart.** The plotfiles gain ``green_ampt_event_depth``
(:math:`F`), ``green_ampt_upper_deficit`` (:math:`D`),
``green_ampt_suction_storage`` (:math:`M`), all in m, and
``green_ampt_dry_time_left`` (:math:`T`, s). The four values are in the
checkpoint with :math:`K_s`, :math:`\psi_s \theta_{d\max}` and
:math:`D_{\max}`: a restart with another conductivity, suction, deficit or
burn factor in any cell stops, as does a restart with recovery from a
checkpoint written without it, or the reverse. In single precision
:math:`F`, :math:`D` and :math:`T` each keep the rounding of their value
beside it, so steps far below the recovery times lose nothing.

**Where FLUME differs.**

* From the manual: FLUME keeps :math:`D = L_u \theta_{du}` in place of
  :math:`\theta_{du}`, which is the same value in other units, and does not
  let :math:`F` fall below 0 (the manual gives no bound). :math:`T` is set
  to :math:`T_r` in the steps whose water is above :math:`K_s \Delta t`;
  the manual also sets it in the step that empties a saturated cell, a
  difference of at most one step in :math:`T`.
* From the code of SWMM 5.2.4 (``infil.c``): there a step of rain below
  :math:`K_s` with :math:`T \le 0` also starts a new storm, and an upper
  zone that has recovered fully starts one whatever :math:`T`. FLUME
  follows the scheme of the manual: a new storm starts only in a cell with
  no water and :math:`T = 0`. SWMM also adds the ponded depth to the
  suction head; FLUME does not (:ref:`sec:Infiltration`).

**Limitations.**

* The routine is empirical. It has no link to evaporation or to the weather
  between the storms (Rossman and Huber, 2016, say the same of it), and the
  three constants depend on :math:`K_s` only.
* The deficit recovers up to the ``deficit`` key and no further. A run that
  starts on wet soil (for example a deficit from
  :ref:`sec:SoilMoisturePrep`) never becomes drier than its start.
* A cell recovers only in steps where it holds no water at all after the
  rain of the step. A cell under ponded or flowing water does not, however
  thin the water. Nor does a cell whose rain all infiltrates or evaporates
  within the step: its depth is 0 in every plotfile, but it is wet in the
  sense of step 3. A cell emptied by evaporation, a drain or a pump
  recovers from the next step.
* Recovery can lower the infiltration of a storm. Rain below :math:`K_s`
  fills the upper zone and does not set :math:`T`, so the first dry step
  after it starts a new storm from the reduced deficit, where the run
  without recovery keeps the full :math:`M` (and its :math:`F`). For
  :math:`K_s = 2.54` mm/h, 2 mm/h for 2 h and then 30 mm/h for 2 h give
  18.8 mm infiltrated with recovery and 20.1 mm without. This is the
  scheme of the manual: the drizzle has wetted the soil.
* The capacity is not continuous at :math:`T_r`. A storm just before it
  goes on with the old :math:`F` and the full :math:`M`; a storm just after
  it starts with :math:`F = 0` and the :math:`M` of the recovered deficit,
  which can be small. In the example soil a second storm 3.3 h after the
  cell dried infiltrates 19.6 mm as the same storm; one step later, as a
  new storm with :math:`M = 1.5` mm, it infiltrates 16.3 mm. The table
  above shows the same: storm 3, after 11.0 dry hours, infiltrates less
  than storm 2 after 3.3. This is the scheme of the manual. Near
  :math:`T_r` the step size and the precision can decide which of the two
  a storm is.
* Rain at a rate equal to :math:`K_s` sets :math:`T` or not by rounding
  (the test is :math:`W/\Delta t > K_s`, as in the manual), and double and
  single precision can differ there: in one case with rain equal to
  :math:`K_s`, the next storm was the same storm in double and a new storm
  in single, 1.4 % apart in infiltrated volume.
* The key is not the recovery of the burn factors
  (``flume.burn.recovery``, :ref:`burn recovery <sec:BurnRecovery>`), which acts over days
  to years on the conductivity itself. The two can be on together; this
  routine takes the conductivity the burn factors give at the start.
* Coupled to ERF, the plotfile holds the flood fields of the coupling only,
  so the four fields are not written there (nor is ``infiltrated_depth``).
* With ``flume.soil_water.type = column`` or ``lateral``
  (:ref:`sec:SoilWater`) the two are not linked: the soil layer drains by its own law and the infiltration
  capacity recovers by this routine. FLUME does not check that they
  describe the same soil. A cell recovers only in steps in which it holds
  no water, and a lower store with water returns some in every step, so
  such a cell does not recover: with ``lower_initial`` above 0, from the
  first step on. With ``flume.soil_water.stream_file``
  (:ref:`sec:SoilStream`) the return goes to the stream cells, so the other
  cells of a slope dry and do recover.
* The canopy store (:ref:`sec:Interception`) and the curve number do not
  recover.

.. _sec:SoilWater:

Soil water
----------

With ``flume.soil_water.type = column`` (or ``lateral``, which adds
:ref:`sec:SoilLateral`) the water that Green-Ampt or SMA infiltration
(:ref:`sec:SmaInfiltration`) takes
stays in the soil below each cell, in two stores, and part of it comes back
(``none``, the default, keeps the loss of :ref:`sec:Infiltration`: the water
leaves the model). The stores follow the soil and groundwater layers of the
soil moisture accounting of HEC-HMS as Woolridge (2019) used it in the
Colorado Front Range, where flow through shallow soils carried most of the
flood of September 2013 (Woolridge and Niemann, 2018). FLUME takes their
structure. The percolation from the soil layer, :math:`P S / C`, is that
of HEC-HMS for a soil with no groundwater layer below (Hydrologic
Engineering Center, 2023, section 8.11, equation 32). With a groundwater
layer HEC-HMS multiplies it by the room left in that layer (its equation
30); FLUME's lower store has no capacity, so that factor is not here.
Neither are HEC-HMS's tension zone and its second groundwater layer. The
layer can lose water to evaporation, by another law than that of HEC-HMS
(:ref:`sec:SoilEvaporation`). The steps in time below are FLUME's.

* The **soil layer** holds :math:`S` up to its capacity :math:`C`, the
  porosity times the depth to a restrictive layer (``capacity``, mm).
  Green-Ampt adds its loss to :math:`S` and takes no more than the room
  :math:`C - S`: a full soil takes no water, so the rain runs off
  (saturation excess). SMA infiltration fills :math:`S` at a capacity
  that falls with the room. A cell with :math:`C = 0` (rock) takes no
  water.
* The soil drains to the **lower store** at the rate :math:`a S`, with
  :math:`a = P/C` and :math:`P` the percolation rate of a full layer
  (``percolation``, mm/h).
* The lower store holds :math:`G` and drains at the rate :math:`b G`, with
  :math:`b = 1/k` and :math:`k` the return time (``return_time``, h). A
  fraction :math:`d` of that outflow (``deep_fraction``) leaves to deep
  groundwater; the rest, :math:`(1 - d)\, b G`, returns to the surface water
  of the same cell (subsurface stormflow).

Between the infiltration of a step and the next, the stores obey

.. math::

   \frac{dS}{dt} = -a S , \qquad \frac{dG}{dt} = a S - b G ,

which over a step :math:`\Delta t` have the exact solution

.. math::

   S_1 = S_0 e^{-a\Delta t} , \qquad
   G_1 = G_0 e^{-b\Delta t} + a S_0 \Delta t\, e^{-\min(a,b)\Delta t}\,
         \psi\big(|b - a|\,\Delta t\big) , \qquad
   \psi(y) = \frac{1 - e^{-y}}{y} ,

and the outflow of the lower store over the step is
:math:`O = (S_0 - S_1) + (G_0 - G_1)`. The cell gets :math:`(1 - d)\,O`
as rain does (the depth added, the discharge kept), and
:math:`d\,O` leaves. The soil starts at :math:`S_0` (``initial``, mm, at
most :math:`C`) and the lower store at :math:`G_0` (``lower_initial``, mm;
default 0: empty).

**Why a starting level for the lower store.** A creek that already flows
when a storm begins is fed by water stored before it. A lower store that
starts empty has none of that water: its outflow builds up only as the soil
layer drains into it, under steady percolation over a time of order
:math:`k`. The part of the
outflow that comes from the start alone is

.. math::

   q(t) = (1 - d)\, b\, G_0\, e^{-b t} ,

a depth per time, so a basin of area :math:`A` with a uniform :math:`G_0`
returns the discharge :math:`Q_0 = (1 - d)\, G_0 A / k` at the start. The
other way round, :math:`G_0 = Q_0 k / ((1 - d) A)` gives the start that
returns a measured flow :math:`Q_0`. For example, 1.14 m\ :sup:`3`/s from
266 km\ :sup:`2` with :math:`k` = 240 h and :math:`d = 0` is
:math:`G_0` = 3.7 mm.
**What this start does not do.** :math:`Q_0` is the rate of return to the
surface, and an upper bound on what the start gives at the gauge. The key
puts no water in the channels: the water returns in every cell, also on the
slopes, and has to run to the channel. The 3.7 mm of the example return at
0.015 mm/h, far below the infiltration capacity of most soils, so in a cell
whose soil layer has room the water soaks in again and drains once more. On
a plane 600 m long with a slope of 0.2, layers of 100 mm that start empty
and these 3.7 mm, none of the 49 m\ :sup:`3` returned in 48 h reaches the
foot, with a conductivity from 0.005 to 100 mm/h; with a conductivity of 0,
91 % does. The start reaches a channel from cells whose layer is full or
that take no water. One value fills every cell of the domain: where the
domain is larger than the basin, a file (``lower_initial_file``) with 0
outside it keeps the water out of there.

**Why the exact solution.** The stores are linear with constant
coefficients, so the step is exact for any :math:`\Delta t`: the stores are
stable for any step, and the water of the soil adds up to round-off. The
coupling with the surface is not exact: infiltration enters the soil at the
start of a step and the return reaches the surface at its end, so the
error is of first order in :math:`\Delta t/k` and :math:`P\,\Delta t/C`.
For example, one flat cell with :math:`C = 5` mm, :math:`P = 100` mm/h,
:math:`k = 600` s and :math:`d = 0`, under 36 mm/h for 2 h on a soil with
:math:`K = 100` mm/h, ends with a depth 12.1 % too high with steps of
100 s, 3.5 % with 25 s, 1.4 % with 10 s and 0.15 % with 1 s. Where the soil
takes all the water, the depth at the end of a step is that step's return,
:math:`(1 - d)\, b G\, \Delta t`, which waits to infiltrate again: a film
proportional to the step (0.7 mm at 100 s in this example), which can flow
and enter the flood maps. Nothing limits the step by :math:`k` or
:math:`C/P`: keep it well below both with ``flume.max_dt``.
In single precision each store is held with the rounding of its value,
so small steps neither stall it nor create or lose water.
:math:`\psi` is computed with ``expm1``, and as :math:`1 - y/2` for
:math:`y < 10^{-8}`, so equal or close rates (:math:`a \approx b`) lose
nothing; the form with :math:`e^{-\min(a,b)\Delta t}` does not overflow for
any rates.

**What is written.** The plotfiles hold ``soil_storage`` (:math:`S`),
``lower_storage`` (:math:`G`), ``soil_returned_depth`` (the depth returned
since the start) and ``deep_loss_depth`` (the depth lost to deep
groundwater), in m. The water balance has the column ``soil_return``, the
water returned to the surface; the stores are not surface water, as the
infiltrated water was not before. So
:math:`F = S + G + \text{returned} + \text{deep} - S_0 - G_0` in each cell,
to round-off (with ``stream_file`` over a slope, :ref:`sec:SoilStream`); with ``depletion_fraction`` the sum also has
``soil_evaporated_depth`` (:ref:`sec:SoilEvaporation`). ``infiltrated_depth`` (:math:`F`) and the ``infiltrated`` column
are gross: returned water that infiltrates again is counted again, so they
can exceed the rain. The net loss to the soil is ``infiltrated`` less
``soil_return``; with water in the stores at the start it can be negative,
as that water returns without having infiltrated during the run. The loss of a step is taken from the depth as the depth
rounds it, so :math:`S` can end above :math:`C` by half the rounding of
the water depth; such a cell takes no more water. The checkpoint holds the stores and the parameters; a restart
whose inputs give other parameters aborts.

**Time step.** The returned water is a source of depth. Its largest rate at
the start of a step, :math:`\max (1 - d)(a S + b G)` over the cells, is
added to the rain rate of the rain-limited step (:ref:`sec:RainStep`). The
depth a cell gains in a step is at most its rain plus
:math:`(1 - d)(a S + b G)\,\Delta t`: water that infiltrates in the step
leaves the surface before any of it returns.

Building cells hold no soil water: both stores start empty and the soil
does not percolate. Soil water needs ``flume.infiltration.type = green_ampt`` or
``sma``.

**Limitations.**

* The water returns to the cell above it. It does not flow through the soil
  down the slope, so a hillslope returns its water where it fell, not at the
  foot of the slope or in the channel. ``flume.soil_water.type = lateral``
  (:ref:`sec:SoilLateral`) adds that flow for the soil layer, and
  ``flume.soil_water.stream_file`` (:ref:`sec:SoilStream`) sends the water of
  the lower store to a stream cell.
* Returned water can infiltrate again where the soil has room. Where the
  soil is full it runs off.
* One layer of soil, with one capacity, percolation rate and return time per
  cell. The rates are linear in the storage.
* By default the soil does not dry by evaporation: the evaporation of
  :ref:`sec:Evaporation` takes surface water only. ``depletion_fraction``
  (:ref:`sec:SoilEvaporation`) lets the soil layer evaporate; the lower
  store never does.
* The starting water of the soil layer (``initial``), that of the lower
  store (``lower_initial``) and the Green-Ampt moisture deficit are
  separate inputs; FLUME does not check that they describe the same soil,
  and does not work them out from the weather before the run
  (``tools/prepare_soil_start.py`` does, for the two stores:
  :ref:`sec:SoilStartPrep`).
* ``valley_width`` (:ref:`sec:SoilValley`) narrows the soil layer, not the
  lower store: :math:`G_0` is over the whole cell there too. A cell with no
  soil layer (:math:`C = 0`) can start with water in its lower store.
* All the water of the soil layer drains: there is no field capacity, no
  water the soil holds against gravity. ``capacity`` and ``initial`` should
  be the drainable water (above field capacity), not all the pore water;
  a layer started at its total moisture returns water the real soil would
  keep.
* The Green-Ampt infiltrated depth :math:`F` does not fall when the layer
  drains, so the infiltration rate does not recover as the soil empties.
  Returned water that infiltrates again adds to :math:`F` and so lowers the
  rate toward :math:`K`. ``flume.infiltration.green_ampt.recovery = swmm``
  (:ref:`sec:GreenAmptRecovery`) lets the rate recover in dry cells, by its
  own times, not by the water of the layer. With
  ``flume.infiltration.type = sma`` (:ref:`sec:SmaInfiltration`) the
  capacity follows the water of the layer and rises as it drains.
* Water that infiltrates takes its momentum with it and returned water
  brings none, as rain: on a full soil under flowing water this is a drag
  of about :math:`P/h` per second.
* The burn factors (:ref:`sec:BurnSeverity`) scale the Green-Ampt
  conductivity only, not the soil-water parameters.
* Five keys (``capacity``, ``initial``, ``percolation``, ``return_time``
  and ``deep_fraction``) are required, also where some have no effect
  (with a percolation rate of 0 and no ``lower_initial`` the lower store
  stays empty, so ``return_time`` and ``deep_fraction`` do nothing).

.. _sec:SoilLateral:

Lateral flow of soil water
--------------------------

With ``flume.soil_water.type = lateral`` the soil layer of
:ref:`sec:SoilWater` also hands water to the lower cells beside it, and a
layer that receives more than it can hold returns the excess to the surface
(exfiltration). A hillslope so returns its water at its foot and in the
hollows, not where the rain fell. The two stores, their keys and their
step are those of ``column``; ``lateral`` adds the transmissivity and,
optionally, the width of the soil in the valleys (:ref:`sec:SoilValley`).

**The flux.** The saturated part of a soil layer carries water down the
slope by Darcy's law. Per unit width, through the face between a cell and a
lower neighbour,

.. math::

   q = T\, \frac{S}{C}\, \frac{z - z_{nb}}{d} ,

with :math:`T` the transmissivity of the full layer of the higher cell
(``transmissivity``, m2/h: its lateral conductivity times its depth),
:math:`S/C` the part of that layer that is saturated, :math:`z` and
:math:`z_{nb}` the bed elevations of the two cells and :math:`d` the
distance between their centres. The gradient is the slope of the bed, not
that of the water table (a kinematic flow). The flux is linear in
:math:`S`: the water of the soil moves at the speed :math:`T s / C`, with
:math:`s` the slope, which is the lateral conductivity times the slope over
the drainable porosity. Only :math:`T/C` enters. With a lateral
conductivity that is :math:`m` times the Green-Ampt conductivity :math:`K`
and a soil depth :math:`D`, :math:`T = m K D`, with :math:`K` in m/h (the
Green-Ampt key is in mm/h) and :math:`D` in m.

**The step.** After the two stores have taken their step, each layer loses
water to its lower neighbours at the rate

.. math::

   \lambda S , \qquad
   \lambda = \frac{T}{C} \sum_{nb}
   \frac{\max(z - z_{nb},\, 0)}{d_{nb}^{2}} ,

the sum over the four neighbours. Over a step it loses
:math:`S\,(1 - e^{-\lambda \Delta t})`, the exact solution of
:math:`dS/dt = -\lambda S`, split between the lower neighbours in
proportion to their terms of the sum. Each neighbour gains what was handed
to it. Then a layer that received water and holds more than :math:`C`
returns the excess to the surface of its cell, as rain (the depth added,
the discharge kept).

**Why this form.** A layer never hands on more than it holds, for any step,
so the scheme is stable and no layer goes below zero, without a limit on
the step. (The parts are rounded one by one; a layer whose rounded parts
would add up to more than it holds, which happens only for the smallest
numbers the precision holds, hands nothing on that step.) Each part
is one number, taken from one layer and given to another, so the water of
the soil adds up to round-off, on any boxes and ranks. The scheme is a
donor-cell one, of first order in space and time:

* The water moves at :math:`(T s / C)\,(1 - e^{-\lambda\Delta t}) /
  (\lambda \Delta t)`, slower than Darcy's speed by at most the fraction
  :math:`\lambda \Delta t / 2`.
* A front spreads as it travels: after :math:`n` cells its standard
  deviation is about :math:`\sqrt{n}` cells.
* Infiltration enters at the start of a step and the layers hand water on
  at its end, as for the two stores.

On a plane, with equal steps, the scheme has a closed form: the water of
one cell is spread over the cells below it as a trinomial (binomial on a
slope in one direction). ``Tests/SoilLateral`` checks every cell against
it to round-off.

**Example.** Rain of :math:`R = 27` mm/h on a slope of 0.2, 60 m long in
cells of 5 m, with :math:`C = 100` mm, :math:`T = 3.6` m2/h and a soil
that takes the rain where it has room (``soil_lateral_hillslope``). In the
steady state the layer of column :math:`i` (from the top, :math:`i = 0`)
hands on the rain of the slope above its lower face,
:math:`S_i = R\, x_i\, C / (T s)`, up to the distance
:math:`T s / R = 26.7` m where that fills it. Below, the layers are full
and the rain runs off; the foot returns :math:`T s` per unit width.

.. list-table::
   :header-rows: 1
   :widths: 30 14 14 14 14 14

   * - Column
     - 0
     - 1
     - 2
     - 3
     - 4
   * - Closed form, mm
     - 18.75
     - 37.50
     - 56.25
     - 75.00
     - 93.75
   * - FLUME, first order, steps of 4.5 s, mm
     - 18.73
     - 37.50
     - 56.27
     - 75.03
     - 93.80

Columns 5 to 11 hold 100 mm (column 5 up to 0.011 mm less, between two
steps). The run is of first order (``flume.order = 1``); the lateral flow
sets the step (4.526 s; see Time step below). FLUME's values are the
closed form plus :math:`(i - 1) R \Delta t / 2`, the splitting error
named above. At second order, with the rain in the stages, about 0.4 % of
a cell's rain moves on the surface to the next cell before it infiltrates,
and column 0 holds 18.65 mm.

**What is written.** The plotfiles also hold ``soil_exfiltrated_depth``,
the depth each cell has had returned by a full layer since the start, m.
``soil_returned_depth`` stays the return of the lower store. The
``soil_return`` column of the water balance is the sum of the two. Summed
over the cells, the infiltrated depth plus the starting water equals
:math:`S + G` plus the returned, exfiltrated and deep-loss depths (and
``soil_evaporated_depth`` with ``depletion_fraction``), to
round-off; cell by cell it does not, since the water moves. The checkpoint
also holds the exfiltrated depth and :math:`T/C`; a restart with another
:math:`T/C` in any cell, or between ``lateral`` and ``column``, aborts.

**Time step.** Exfiltration is a source of depth. A cell returns no more
than it receives, and a layer hands at most :math:`r S \Delta t` across a
face whose term of :math:`\lambda` is :math:`r`. Four times the largest
:math:`r S` over the cells, at the start of the step, is added to the rate
of the rain-limited step (:ref:`sec:RainStep`). It does not count the room
the receiving layer has, so on a dry domain with moist soil on slopes it
sets the step though no water reaches the surface: for
:math:`T/C = 7\times10^{-4}` m/s, :math:`S = 0.2` m, a slope of 0.3 and
cells of 10 m, steps of about 30 s with ``flume.cfl = 0.5``. The bound is
not strict: :math:`S` is that of the start of the step, and the layers also
hand on part of what infiltrates in the step. A cell with no soil layer and
four donors, under rain :math:`R` that all infiltrates around it, gains up
to :math:`R\,\Delta t\,(1 + 4 (1 - e^{-\lambda\Delta t}))` against the
:math:`R\,\Delta t` plus the bound; for :math:`\lambda\Delta t` of
0.01 that is 4 % more depth.

A building cell hands nothing on and takes nothing. A cell with no soil
layer (:math:`C = 0`) hands nothing on and returns all it receives to the
surface: a seepage face, for example a rock outcrop or a channel bed. With
:math:`T = 0` everywhere the run is that of ``column``, to the bit.

**Limitations.**

* The flux takes the drop of the bed over the horizontal distance
  (:math:`\tan\theta`) and the vertical thickness of the layer. Darcy
  flow along a slope of angle :math:`\theta` under a layer of that
  thickness carries :math:`\cos^2\theta` of it: the flux here is high by
  the factor :math:`1 + s^2`, 4 % at a slope of 0.2, 9 % at 0.3 and 2 at
  45 degrees. On steep ground, lower :math:`T` by that factor.
* The gradient is the slope of the bed between cell centres. Water does not
  move on flat ground, a full layer does not hold back the layers above it,
  and water does not spread out of a hollow through the soil: it collects
  there and exfiltrates.
* Four neighbours: no flow across cell corners.
* On a periodic side the bed is the one FLUME uses there: with a slope that
  is not continued across the side (``flume.bed.continue_slope = 0``), the
  top cells hand water across the seam down the full drop of the domain.
* No soil water crosses a side of the domain that is not periodic, also
  where the side lets surface water out. It collects in the last cells,
  exfiltrates there and leaves as surface water where the side allows.
* The transmissivity is linear in the water of the layer; it does not fall
  off with depth, as in TOPMODEL.
* Without ``valley_width`` the water returned in the valleys falls with the
  size of the cells (:ref:`sec:SoilValley`).
* First order, with the spreading above. The speed is that of the higher
  cell (donor cell).
* Only the soil layer moves. Without ``stream_file``
  (:ref:`sec:SoilStream`) the lower store returns its water to the cell
  above it.
* Exfiltrated water lands on the surface of its cell. With sub-grid
  channels (:ref:`sec:Channels`) it does not enter the channel below
  the bank directly.
* The bed is that of the step: with a bed that changes
  (:ref:`sec:Sediment`) the slopes follow it.
* The limitations of :ref:`sec:SoilWater` hold: no field capacity,
  evaporation from the soil layer only with ``depletion_fraction``, one
  layer.
* Compared with two gauges in one storm (:ref:`sec:BearCreek`,
  :ref:`sec:NorthClearCreek`). The values of :math:`T` for a basin are a
  calibration, as :math:`P` and :math:`k` are.

.. _sec:SoilValley:

The width of the valley soil
----------------------------

**Why.** Slopes hand their water to valley lines. On a grid a valley line
is one cell wide, whatever the size :math:`d` of the cell. Per metre of
valley its soil layer then holds :math:`C d` and percolates :math:`P d`,
while the slopes hand it the same water on any grid. A wider cell so takes
longer to fill, percolates more and returns less. The water returned rises
as the cells shrink, and settles only on cells far narrower than the zone
that seeps.

**What.** With ``flume.soil_water.valley_width`` :math:`= w` (m) the soil
layer of a valley cell is a strip of width :math:`w` along the valley. A
cell is a valley across x where both its x neighbours are higher, by more
than the rounding of the bed, and across y where both its y neighbours are;
a neighbour in a building, or outside a side that is not periodic, is not
counted as higher. In such a cell

.. math::

   C \to \varphi\, C , \qquad S_0 \to \varphi\, S_0 , \qquad
   \varphi = \min\left(1, \frac{w}{d}\right) ,

with :math:`d` the cell size across the valley, :math:`C` the capacity and
:math:`S_0` the starting water, both in depth over the whole cell; the
smaller :math:`\varphi` where the cell is a valley both ways (a pit). The
rates :math:`P/C` and :math:`T/C` stay, so the percolation of the full
strip is :math:`\varphi P` and its flux down the valley
:math:`\varphi T s`: those of a strip :math:`w` wide.

**A closed form.** Two planes of slope :math:`s` meet in a level valley.
Every layer starts at :math:`S_0`, with no rain. With :math:`a = P/C` the
slopes hand :math:`q_0 e^{-a t}` to each metre of valley,
:math:`q_0 = 2\, T s\, S_0/C`, and the strip holds, in depth over its own
width,

.. math::

   e^{-a t}\left(S_0 + \frac{q_0 t}{w}\right) ,

until that is :math:`C`, at :math:`t_f`. From then on the valley has
returned, per metre,

.. math::

   X(t) = \frac{q_0}{a}\left(e^{-a t_f} - e^{-a t}\right)
          - a\, C\, w\, (t - t_f) .

With no rain, and the valley line through the cell centres, the cell size is
in neither. ``soil_lateral_valley_*`` checks cells of 15,
5 and 3 m against it: :math:`X` = 0.3611 m\ :sup:`2`, and FLUME gives
0.3606, 0.3605 and 0.3604. ``soil_lateral_valley_fall`` checks the flux
down a valley that falls along its axis.

**Limits.**

* Off by default: a run without the key is the same to the bit.
* The width is an input. It stands for the seepage zone along a valley
  line; FLUME does not derive it, and a value chosen for one basin is not
  shown to hold for another. It sets the level of the runoff: in a
  soil-only calculation of Bear Creek (:ref:`sec:BearCreek`) at 60 m,
  widths of 20, 10 and 5 m give 41, 47 and 51 mm. The key acts only on
  cells wider than :math:`w`, so agreement with a grid of cells of
  :math:`w` is no sign of a converged answer.
* The rain of the whole cell goes into the strip, at the full infiltration
  rate (:math:`K`, or :math:`f_{\max}`), and the strip has room for
  :math:`\varphi C`: rain fills it :math:`d/w` times sooner than the layer
  of a whole cell. Once it is full the rain on the cell runs off. On coarse
  cells the valley cells are a larger part of a basin, so this raises the
  runoff. In the same calculation with :math:`w` = 10 m, 23 mm of rain runs
  off full valley cells at 60 m and 9 mm at 20 m, some of it to soak in
  further down, which offsets a return that is still 22 % lower at 60 m.
  Where the soil returns little (a low :math:`T` or a high :math:`P`), the
  runoff is too high on coarse cells.
* It reduces the effect of the grid and does not remove it. In full runs
  with :math:`w` = 10 m the volume at the gauge at 30 m is 1.12 and 1.27
  times that at 60 m on two basins (2.3 and 2.5 without the key), and
  1.55 times on the second with the values fitted to it
  (:ref:`sec:NorthClearCreek`). Totals agree between grids better than
  places do.
* Any cell below both neighbours is a valley cell, also a dip of a rough
  bed. FLUME prints the number of valley cells and the storage they lose at
  the start; compare it with the valleys of the site.
* The rule sees valleys along x and y, and diagonal ones whose sides are
  steeper than the valley line; a steep valley head that runs diagonally
  can be missed, and then depends on the cells as without the key. At 45
  degrees the strip is :math:`w/\sqrt{2}` wide. Where the valley line lies
  off the cell centres, less water reaches the strip. A flat
  valley floor two or more cells wide is not a valley cell, and keeps its
  whole layer.
* The bed itself changes with the grid: a coarser bed has fewer and
  smoother valleys and more closed hollows, which the key does not change.
* The valley cells are those of the bed at the start, also with a bed that
  changes (:ref:`sec:Sediment`).

.. _sec:SoilStream:

Groundwater to the streams
--------------------------

By default the lower store of :ref:`sec:SoilWater` returns its water to the
cell above it. ``flume.soil_water.stream_file`` sends it to the stream cell
that the slope of the cell drains to. It works with ``column`` and with
``lateral``.

**Why.** Water that returns on a slope evaporates there, or soaks in again
where the soil has room, and little of it reaches a creek between storms
(:ref:`sec:SoilWater`, *What this start does not do*). Groundwater that
feeds a creek enters it at its bed and banks.

**What.** The file gives every cell a whole number. The cells with :math:`L`
and :math:`-L` form slope :math:`L`, and those with :math:`-L` are its
stream cells. Over a step, with :math:`O_i` the outflow of the lower store of
cell :math:`i`, :math:`d_i` its deep fraction, and :math:`N_L` the number of
stream cells of the slope, each stream cell gets the depth

.. math::

   r_L = \frac{1}{N_L} \sum_{i \in L} (1 - d_i)\, O_i ,

its own outflow included, and the other cells of the slope get none. All
cells have one area, so the volume is kept. A cell with 0 returns its water
to itself, as without the file. The stores, the deep loss and the soil layer
follow :ref:`sec:SoilWater` unchanged; the water that ``lateral`` returns
where a soil layer is full still falls on its own cell.

**The sum.** The cells of a slope can lie on several ranks. The depths are
counted in a unit :math:`u` that is a power of 2, set from the largest depth
of the step so that the largest slope stays below :math:`2^{61}` units, and
added as whole numbers. The part of a depth below :math:`u` stays in the
lower store of its cell. So a run gives the same values, to the bit, on any
boxes and ranks, and the sum loses no water.

**Time step.** A stream cell can receive the water of thousands of cells. A
bound on that rate,

.. math::

   \max_L \frac{1}{N_L} \sum_{i \in L} (1 - d_i)
   \left(\min(a_i, b_i)\, S_i + b_i G_i\right) ,

is added to the rate of the rain-limited step (:ref:`sec:RainStep`). It
holds for a step of any length: the part :math:`g_S` of the store that has
come from the soil layer gains at most :math:`a S` and loses
:math:`b g_S`, so it stays below :math:`a S/b`; it also stays below
:math:`S`, so :math:`b g_S \le \min(a, b)\, S`.

Water that infiltrates on a slope during the step can reach the stream cell
in the same step. The layer takes at most :math:`C`, and of that the mean
rate at the stream over a step of at most :math:`\tau` is at most

.. math::

   \max_L \frac{1}{N_L} \min\left(\sum_{i \in L} (1 - d_i) \min(a_i, b_i)\, C_i ,\;
   \frac{\tau}{2} \sum_{i \in L} (1 - d_i)\, a_i b_i\, C_i\right) ,

which is added too, where the domain holds water or some enters. For
:math:`\tau` FLUME takes the step without the rain bound. With
:math:`C` = 100 mm, :math:`P` = 2 mm/h, :math:`k` = 240 h, 1700 cells for
one stream cell and :math:`\tau` = 10 s it is 0.02 mm/h.

**What is written.** ``soil_returned_depth`` is the depth each cell receives:
in a stream cell that of its whole slope. The column ``soil_return`` holds
the same volume in total. The sum
:math:`S + G + \text{returned} + \text{deep} - S_0 - G_0 = F` holds over a
slope, not in each cell. The checkpoint holds the numbers; a restart with
others, or with the key on one side only, stops.

**What else changes.** The cells of a slope that are not stream cells get no
water from below, so they hold no film between storms. They then recover
their Green-Ampt capacity (:ref:`sec:GreenAmptRecovery`), and with
``depletion_fraction`` their soil layer meets the whole evaporation. Both
change what the next rain does.

**Limits.**

* Off by default: a run without the key is the same to the bit.
* The water reaches the stream cell on the step it leaves the store. The
  delay from the store to the stream is the return time :math:`k` alone, the
  same for a cell beside the stream and one far from it.
* It brings no momentum, as rain.
* The slopes and stream cells are an input, fixed for the run. FLUME does not
  derive them, and does not check that a slope drains to its stream cell.
  ``tools/prepare_rasters.py --stream-slopes`` writes them from the bed. The
  area from which a cell is a stream cell is a choice, and the first cell of
  each stream receives the whole slope above it at one point: with 5
  km\ :sup:`2` on a bed of Bear Creek with cells of 60 m, 26 of 2681 stream
  cells receive a third of the area.
* The numbers hold for the cells and the domain of the run. For another
  domain or cell size write the file again: a slope whose stream cell is cut
  off stops the run.
* A stream cell is a whole cell. Its water can soak in where its soil has
  room, and evaporates from the whole cell, also where the creek is narrower.
* The level of the stream does not act on the lower store. Stream water
  reaches the ground by infiltration only, and also where the layer of the
  stream cell is full: such a layer still takes the percolation rate
  :math:`P`, passes it to the lower store, and the water comes back after
  another :math:`k`, less the deep fraction once more. Stream cells of area
  :math:`A_s` can so take up to :math:`P A_s`. Where that is not small
  beside the flow of the groundwater, :math:`\sum G A/k`, little of it
  reaches the outlet. In a test valley with 64 of 4096 cells in the stream
  (:math:`P` = 2 mm/h, :math:`d` = 0), 58 % of the water returned in 5 days
  had soaked in again. A stream cell with a capacity of 0 takes no water in
  and returns all it receives. That suits a stream that gains water from the
  ground, not one that loses it. ``--seal-streams`` of the Bear Creek and North
  Clear Creek prepare scripts writes such a file (:ref:`sec:BearCreek`).
* Every step adds sums over all ranks, with one number per slope.

.. _sec:SmaInfiltration:

SMA infiltration
----------------

With ``flume.infiltration.type = sma`` the infiltration capacity falls as
the soil layer of :ref:`sec:SoilWater` fills. It is the linear law of the
soil moisture accounting of HEC-HMS (Hydrologic Engineering Center, 2023,
section 8.11, equation 29), the model Woolridge (2019) ran on Bear Creek:

.. math::

   f = f_{\max} \left(1 - \frac{S}{C}\right),

with :math:`S` the water of the soil layer, :math:`C` its capacity and
:math:`f_{\max}` the capacity of an empty layer
(``flume.infiltration.sma.max_rate``, mm/h, one value or a map). It needs
``flume.soil_water.type = column`` or ``lateral``: the layer it fills.

The law is that of HEC-HMS; two things differ.

* **The capacity.** In HEC-HMS the soil storage of the law includes the
  tension zone, water that does not drain. FLUME's :math:`C` is the
  water that can drain (:ref:`sec:SoilWater`), so a drained layer here
  has the capacity :math:`f_{\max}` and a drained HEC-HMS soil has less.
  The manual also notes that HEC-HMS applies the law only with a surface
  storage method; without one it infiltrates at the maximum rate.
* **The step in time.** HEC-HMS computes the potential infiltration of a
  time step from the water of the layer at the beginning of the step
  (read here as that rate times the step); the least of it, the water
  available and the room of the layer infiltrates. FLUME integrates the
  law over the step, as described below. The two agree as the step goes
  to zero, and the beginning-of-step rate never takes less. Where the
  capacity limits through a whole step it takes :math:`a R \Delta t`
  (at most :math:`R`) against :math:`R (1 - e^{-a \Delta t})`, with
  :math:`R` and :math:`a` as below: more by a fraction near
  :math:`a \Delta t / 2` while :math:`a \Delta t` is well below 1, and
  by 58 % at most, at :math:`a \Delta t = 1`. With steps of 1 s that is
  under 0.2 % (:math:`f_{\max}` up to 100 mm/h, :math:`C` from 10 mm);
  with :math:`f_{\max} = 30` mm/h and :math:`C = 150` mm it is 0.8 % on
  steps of 5 min and 10 % on steps of 1 h. These are figures for one
  step: the fuller layer takes less in the next, so the difference shows
  in the timing of runoff more than in the volume of an event.

**Why.** Green-Ampt lowers its rate with the depth infiltrated since the
start of the run, whatever the soil layer holds. Here the rate follows the
layer: it falls as the layer fills and rises again as the layer drains
(percolation, lateral flow, evaporation), so the soil recovers between storms by its own
water balance. With :math:`f_{\max}` from a field measurement and
:math:`C` from soil data it has two parameters per cell. Woolridge (2019)
lists maximum infiltration rates of 40 to 72 mm/h for Bear Creek.

**The step.** Let :math:`R = C - S` be the room of the layer and
:math:`a = f_{\max}/C`. Let :math:`W` be the water the cell holds at the
end of the step (rain of the step and ponded water), counted as arriving at
the steady rate :math:`i = W/\Delta t`, as Green-Ampt does. The layer
takes water at the smaller of the supply and the capacity:

.. math::

   \frac{dR}{dt} = -\min(i,\ a R) .

The loss of the step :math:`\Delta F` is the integral of the right side:

* :math:`i \le a (R - W)`: the capacity stays above the supply, and the
  cell loses all of :math:`W`;
* :math:`i \ge a R`: the capacity limits from the start,
  :math:`\Delta F = R \left(1 - e^{-a \Delta t}\right)`;
* otherwise the cell loses all the water until the room has fallen to
  :math:`R_s = i/a`, at :math:`t_s = (R - R_s)/i`, and the capacity limits
  after: :math:`\Delta F = R - R_s\, e^{-a (\Delta t - t_s)}`.

This is the exact solution for a steady supply, for any step. Under steady
rain :math:`i < a (C - S_0)` on a layer that starts at :math:`S_0`, water
first stays on the surface at

.. math::

   t_p = \frac{C - S_0 - i/a}{i}, \qquad
   S(t) = C - \frac{i}{a}\, e^{-a (t - t_p)} \quad (t \ge t_p),

and neither depends on the step. Under ponding from the start,
:math:`S(t) = C - (C - S_0)\, e^{-a t}`.

**What follows.**

* The layer never fills completely: the capacity falls to 0 with the room.
  In the limit of a large :math:`f_{\max}` the cell takes
  :math:`\min(W, R)`, which is saturation excess alone. Near
  :math:`W = R` the limit is approached as :math:`0.37 / (a \Delta t)`;
  with :math:`a` of :math:`10^{20}` 1/s or more the run is that of
  Green-Ampt with :math:`K_s` above the rain on the same layer, to the bit.
* The depth removed is added to :math:`S` with its rounding carried, as with
  Green-Ampt, so the water of the surface and of the soil adds up in both
  precisions.
* Building cells, cells with :math:`C = 0` and cells with
  :math:`f_{\max} = 0` take nothing. A cell whose :math:`a` is above
  :math:`10^{30}` 1/s stops the run at start-up.

**Limitations.**

* Infiltration acts before the two stores in a step, so infiltration and
  percolation together are of first order in the step. Under ponding the
  layer at the end of a step tends to :math:`S_e (1 - P \Delta t / 2C)`,
  with :math:`S_e = C f_{\max} / (f_{\max} + P)` the steady state of the
  two acting together. With :math:`f_{\max} = 36` mm/h, :math:`C = 100` mm
  and :math:`P = 18` mm/h the layer differs from the solution of the two
  acting together by :math:`4.4 \times 10^{-3}` mm at most over 2 h on
  steps of 4 s, and by half that on steps of 2 s; the difference at the
  steady state is :math:`6.7 \times 10^{-3}` mm on steps of 4 s. The layer
  stays between 0 and :math:`C` for any step.
* Water that runs onto a cell or already stands on it is counted as a
  steady supply over the step, as with Green-Ampt. For water that stands
  on the cell the loss of a step is then exact in the first two cases
  above. In the third the step takes less than standing water would give,
  never more: up to 9 % less in one step (at :math:`a \Delta t` near 3;
  under 0.2 % for :math:`a \Delta t` of 0.01 or less). The rest stays on
  the surface and is taken in the next step.
* No suction and no ponded head: the capacity depends on the water of the
  layer only. On a dry soil under a short, intense burst Green-Ampt gives
  a higher early rate.
* Only the infiltration law of the HEC-HMS method is here. That method
  also has canopy and surface-depression storage, a tension zone in the
  soil (water that only evapotranspiration removes, and that does not
  percolate), evapotranspiration, and up to two groundwater layers, each
  with a capacity (Hydrologic Engineering Center, 2023, section 8.11).
  FLUME has the two stores of :ref:`sec:SoilWater`. Its evaporation from
  the soil layer (:ref:`sec:SoilEvaporation`) and its canopy store
  (:ref:`sec:Interception`) are separate options.
* The burn factors (:ref:`sec:BurnSeverity`) have no factor for
  :math:`f_{\max}`: a conductivity factor other than 1 stops a run with
  ``sma``. Give burned cells their own :math:`f_{\max}` in the map.
* ``flume.infiltration.green_ampt.recovery`` is not read: the layer is the
  memory of the soil.
* The limitations of :ref:`sec:SoilWater` hold: no field capacity, one
  layer. Not yet compared with a gauge; :math:`f_{\max}` for a basin is a
  calibration unless measured.

.. _sec:Drains:

Storm-drain inlets
------------------

An inlet (``flume.drains.*``) takes water from the surface of the cell that
holds it. Without a drainage network (``flume.drains.<name>.node``,
:ref:`sec:Sewer`) the water leaves the model. Two capacity laws are available, chosen for
each name with ``flume.drains.<name>.type``: ``weir_orifice`` (the default),
from the depth alone, and ``approach_flow``, from the speed of the water
over the inlet.

**Weir and orifice.** The inlet is a grate in a sag (Brown et al.,
2009, HEC-22, inlets in sag locations). At the depth :math:`d` of its cell it takes the
smaller of the weir and the orifice capacity,

.. math::

   Q_w = C_w P d^{3/2}, \qquad Q_o = C_o A \sqrt{2 g d}, \qquad
   Q = \min(Q_w, Q_o),

with :math:`P` the perimeter of the grate (m), :math:`A` its open area
(m\ :sup:`2`), :math:`g` the gravity (m/s\ :sup:`2`), :math:`C_w` the weir
coefficient (1.66 in SI units) and :math:`C_o` the orifice coefficient
(0.67), the values of HEC-22. The two rates are equal at

.. math::

   d^* = \frac{C_o A \sqrt{2 g}}{C_w P} ;

the weir rate is the smaller below :math:`d^*` and the orifice rate above
it. :math:`d^*` is printed for each inlet at start-up.

**Step.** On a cell of area :math:`|\Omega| = \Delta x \, \Delta y` the
depth follows

.. math::

   \frac{dh}{dt} = -\min\left(a h^{3/2},\, b h^{1/2}\right), \qquad
   a = \frac{C_w P}{|\Omega|}, \qquad b = \frac{C_o A \sqrt{2g}}{|\Omega|} ,

with :math:`d^* = b/a`. The step integrates it exactly from the depth
:math:`h_0` the cell holds after the rain and the infiltration, for the time
:math:`\tau = \Delta t`. Above :math:`d^*` (orifice),

.. math::

   \sqrt{h(t)} = \sqrt{h_0} - \tfrac{1}{2} b t ,

which reaches :math:`d^*` at :math:`t_1 = 2(\sqrt{h_0} - \sqrt{d^*})/b`. At or
below :math:`d^*` (weir), from the depth :math:`h_s` it starts at
(:math:`h_0`, or :math:`d^*` after :math:`t_1`),

.. math::

   h(t) = \frac{h_s}{\left(1 + \tfrac{1}{2} a t \sqrt{h_s}\right)^2} .

The cell loses :math:`h_0 - h(\tau)`, in double precision. The water that
leaves takes its share of the discharge, as for infiltration, and the depth
removed is added to the cell's drained depth (``drained_depth``) by a
compensated sum. The balance column ``drained`` is the drained depth summed
over the cells times the cell area (:doc:`WaterBalance`).

**Why the exact solution.** An explicit step :math:`Q(h_0) \Delta t` can
take more water than the cell holds: a 1 mm film on a 1 m cell with
:math:`P = 100` m would lose 13 mm in the first step of the test, 2.5 s, at
the weir rate. The exact
solution never falls below 0 (the weir branch never empties a cell), so the
loss is at most the water of the cell without a cap, and it does not depend
on the step.

**Approach flow.** With ``type = approach_flow`` the inlet takes

.. math::

   Q = k \, u \, A \, \mathrm{Fr}^{\alpha}, \qquad
   \mathrm{Fr} = \frac{u}{\sqrt{g h}} ,

with :math:`u = \sqrt{(hu)^2 + (hv)^2} / h` the speed of the water of the
cell (m/s), :math:`h` its depth (m), :math:`A` the area of the grate of the
inlet (m\ :sup:`2`; the whole grate, bars and openings, not its open
area), :math:`k` a coefficient and :math:`\alpha` the exponent of the
Froude number. :math:`k` and :math:`\alpha` have no unit.

It is the unified formula of Xia et al. (2022, equation 8), who define a
drainage velocity :math:`U = Q / A` and fit :math:`U / u = k \,
\mathrm{Fr}^{\alpha}` to 78 laboratory runs with one grate (0.75 m by
0.45 m at full size, at the centre of a flume, draining freely): the
defaults :math:`k = 0.302` and :math:`\alpha = -0.816` are their values.
Their runs cover depths of 2.8 to 18.3 cm and Froude numbers of 0.05 to
0.89, with :math:`u` and :math:`h` measured 1 m upstream of the inlet.
Annis et al. (2026, equation 3) use the formula for Brooklyn and calibrated
:math:`k = 0.226` for inlets of 0.4 m\ :sup:`2`.

FLUME takes :math:`\alpha` between -1 and 0, so the capacity does not
decrease with the speed (it goes as :math:`u^{1+\alpha}`) or with the depth
(as :math:`h^{-\alpha/2}`): at :math:`\alpha = -1` it does not depend on the
speed, and at :math:`\alpha = 0` not on the depth.

**Step of the approach-flow law.** The water an inlet takes leaves with its
share of the discharge, so the speed of the cell does not change while it
drains. With :math:`u` fixed over the step,

.. math::

   \frac{dh}{dt} = -c \, h^{p}, \qquad
   c = \frac{k A g^{p} u^{1+\alpha}}{|\Omega|}, \qquad
   p = -\frac{\alpha}{2} ,

and, with :math:`q = 1 - p` (between 1/2 and 1),

.. math::

   h(t)^{q} = h_0^{q} - q \, c \, t ,

which reaches 0 at :math:`t_e = h_0^{q} / (q c)`: unlike the weir, this law
empties a cell in a finite time. With :math:`z = q c \tau / h_0^{q}` the
step takes :math:`h(\tau) = h_0 (1 - z)^{1/q}`, computed as
:math:`h_0 \exp(\ln(1 - z) / q)` with ``log1p``, so a small loss is not
the difference of two close powers. It takes 0 when :math:`z \ge 1`, so the
loss is at most the water of the cell, without a cap. A cell at or below
``flume.dry_depth`` is left as it is. The speed is that of the cell after
the rain, the inflows and the infiltration of the step, and before the
friction.

*The last film.* When :math:`h(\tau)` is above 0 but at or below
``flume.dry_depth``, the step takes all the water of the cell. A film at
that depth has no discharge, so the law could not take it later, and
whether it stayed would depend on where the steps land. The water taken
this way is at most the dry depth per cell, once per emptying, and it is
counted in the drained depth and the balance.

*What it means in still water.* With :math:`\alpha > -1` the capacity is 0
at :math:`u = 0`: an inlet under ponded, still water takes nothing. Only
:math:`u = 0` gives 0: a pond that moves a little, also at round-off
speeds, drains a little, as :math:`u^{1+\alpha}`. A pond that starts at
rest on a level surface stays at rest and keeps its water. At
:math:`\alpha = -1` the speed drops out, :math:`Q = k A \sqrt{g h}`, an
orifice law with :math:`C_o = k / \sqrt{2}`. :math:`k` has no upper limit,
so at :math:`\alpha = -1` a :math:`k` above :math:`\sqrt{2}` is an orifice
coefficient above 1.

**Inlets from a file.** With ``flume.drains.<name>.file`` a name stands for
all the inlets of a list, with one type and one set of parameters. A cell
that holds :math:`n` of them drains at :math:`n` times the rate of one (the
coefficients :math:`a`, :math:`b` and :math:`c` are multiplied by
:math:`n`).

**Limitations.**

* :math:`d` and :math:`u` are the depth and the speed of the cell, not
  those over the grate: an inlet smaller than the cell sees the means of
  the cell.
* A cell holds the inlets of one name. The ``weir_orifice`` capacity is
  that of a grate in a sag (no approach flow, no clogging factor, no curb
  opening); the ``approach_flow`` capacity is 0 in still water unless
  :math:`\alpha = -1`. The two are not combined in one cell.
* The ``approach_flow`` law is empirical; its coefficient is site-specific
  and is meant to be calibrated (Annis et al., 2026). Xia et al. (2022)
  note that it depends on where the inlet stands and on where the speed
  and the depth are taken.
* The law is used outside the range of its fit. The fit covers Froude
  numbers of 0.05 to 0.89; FLUME applies it at every speed. The capacity
  falls slowly with the speed: with the default exponent, as
  :math:`u^{0.184}`, so water at 1 mm/s drains at 28 % of the rate at 1 m/s.
* Exponents below -1 are not allowed. Xia et al. (2022, figure 5) fit
  other grates with exponents of -1.15 to -1.25 (data of other authors). With such an exponent the capacity grows without
  limit as the speed goes to 0, so these fits cannot be given to FLUME as
  they are.
* The inlets of Xia et al. drain freely. A sewer under pressure takes less.
* The ``approach_flow`` capacity does not depend on the width of the cell.
  On cells not much wider than the inlet it can be more than the discharge
  that crosses the cell; the cell then empties and the inlet takes what
  arrives.
* The sewer has no limit: an inlet takes its capacity whatever the state
  of the pipes below it. With a drainage network (:ref:`sec:Sewer`) the
  water an inlet takes goes to a node, and the water a full node cannot
  hold comes back to the surface; the inlet itself still takes its
  capacity.
* HEC-22 does not give the capacity between the depths where the weir and
  the orifice formulas hold; the smaller of the two is taken there.
* The water does not come back through the inlet: an inlet always drains
  while its cell is wet. Without ``flume.drains.<name>.node`` its water
  leaves the model.
* The source is first order in time at both orders of the scheme, like the
  other sources.

.. _sec:Sewer:

Drainage network
----------------

The pipes, manholes and outfalls of a SWMM input file (``flume.sewer.*``)
are routed by EPA SWMM 5.2, the Storm Water Management Model of the US
Environmental Protection Agency
(https://github.com/USEPA/Stormwater-Management-Model, release v5.2.4).
SWMM is public domain and provided "as is"; FLUME thanks its authors, and
its use here does not imply endorsement by the EPA. FLUME must be built
with ``-DFLUME_WITH_SWMM=ON`` (:doc:`../Building`).

Each node that takes part has a surface cell, given by a nodes file. The
inlets of a name with ``flume.drains.<name>.node`` (:ref:`sec:Drains`)
send the water they take to that node; the inlets of the other names still
take it out of the model. Water that a full node cannot hold returns to the
node's cell. With ``overflow`` an outfall in the nodes file that no inlet
names is not coupled: the water out of it leaves the model (or goes to the
subcatchment its Route-To names), as SWMM books it, and the run names such
outfalls at start-up.

**Time.** SWMM steps first and the surface follows. At the time
:math:`T` where the last SWMM step ended (or the start of the run), SWMM
takes its next routing step, to :math:`T + \Delta T`, with the inflow of each
coupled node

.. math::

   Q_\mathrm{in} = \frac{C - D}{\Delta T_\mathrm{route}} ,

where

* :math:`C` is the volume the node's inlets have taken since the start
  (m\ :sup:`3`), from their drained depth and its compensated sum;
* :math:`D` is the volume given to SWMM so far (m\ :sup:`3`);
* :math:`\Delta T_\mathrm{route}` is the routing step of the ``.inp`` (s).

SWMM books :math:`Q_\mathrm{in} \Delta T`, which is added to :math:`D`.
No SWMM step is longer than :math:`\Delta T_\mathrm{route}` (a variable
step of dynamic wave routing is at most it, and the last step is cut short),
so :math:`D` never passes :math:`C`: SWMM is never given more water than the
inlets took. With a fixed step, :math:`\Delta T = \Delta T_\mathrm{route}`
and the water of one step is given whole in the next; a shorter step gives a
part, and the rest waits in :math:`C - D`.
The surface then takes its steps from :math:`T` to :math:`T + \Delta T`,
and the last of them lands on :math:`T + \Delta T` (:doc:`TimeStep`).
SWMM's overflow rate of the node at the end of its step,
:math:`Q_\mathrm{ov}`, is returned to the node's cell over those steps: each
adds :math:`Q_\mathrm{ov} \, \Delta t`, and the last adds the rest, so the
cell gains :math:`Q_\mathrm{ov} \Delta T`, the volume SWMM books as flooding.
The water enters with no momentum, as at a pump outlet, through a
compensated sum of the depth.

**Why one step late.** The water the inlets take over a SWMM step is known
only at its end. Giving it in the next step keeps every volume: what the
inlets take is given to SWMM, and what SWMM gives up returns to the
surface. The cost is a lag of one SWMM step (1 to 30 s, against surface
steps of 0.1 to 1 s), or of the routing step when SWMM's step varies. For a node that overflows at a steady pipe flow
:math:`Q_\mathrm{full}`, the surface loses

.. math::

   -\frac{dV}{dt} = Q_\mathrm{full} + \Delta T \frac{dc}{dt} ,

with :math:`c` the rate its inlets take water at: :math:`\Delta T \, dc/dt` is
the lag, 7.8e-4 of :math:`Q_\mathrm{full}` in the test of
:doc:`../TestCatalog` (Drainage network).

**What SWMM zeroes.** An inflow below SWMM's ``FLOW_TOL`` (10\ :sup:`-5`
ft\ :sup:`3`/s, 2.83e-7 m\ :sup:`3`/s) would be dropped by SWMM; it is not
given and waits in :math:`C - D`. SWMM drops overflows below 2.83e-6
m\ :sup:`3`/s.

**Ranks.** SWMM runs on the I/O rank. Per SWMM step, the drained depths of
the coupled inlet cells are summed to the I/O rank, one value per cell from
the rank that holds it, so the sum does not depend on the ranks or the
boxes. The overflow rates are then sent to every rank.

**Balance.** The column ``sewer_return`` is the volume returned to the
surface (:doc:`WaterBalance`). The water the coupled inlets take stays in
``drained``. At the end the run prints the volume taken by the coupled
inlets, given to SWMM and not yet given; the largest volume given to SWMM
ahead of a node's inlets over the run (0 to rounding); the volume returned
and not yet returned; the overflow of nodes not in the nodes file (SWMM
books it as flooding, and it leaves the model); the length, inflow and
overflow of the last SWMM step; and SWMM's continuity error of the flow
routing. SWMM's report (``flume.sewer.report_file``) adds each step's flows
half at its end and half at the start of the next, so it counts the last
step by half; with a variable step those halves are of steps of other
lengths, and its totals differ from the volumes the run prints by about
one step of flow. When
the run stops before the end of the SWMM run, the summary says so: SWMM's
report and continuity error then cover only the part it ran.

**Restart.** SWMM can write its state only at the end of a run. The
checkpoint keeps the inflow of every node for every SWMM step taken (with
``exchange = head``, also the stage of each coupled outfall); a
restart runs SWMM again from its start with those inflows and stops unless
it reaches the same times and overflows to the bit. The inflows are kept
as text in the checkpoint's header, up to 17 digits a value, which every
rank reads: a network of 100 nodes with 1 s steps adds up to about 7 MB per
simulated hour, and the replay takes time in proportion to the steps. The
checkpoint also keeps a hash of the ``.inp`` file, the node cells and the
node of each inlet name, and a restart with others stops. The hash covers
the ``.inp`` file only, not the files it names (time series, rain files): a
change in those shows only where it changes SWMM's times or overflows in
the replay. A restart with a ``flume.stop_time`` after the end of the SWMM
run stops at once.

**Exchange by head.** With ``flume.sewer.exchange = head`` (dynamic wave
routing only), water also moves by the difference of levels between the
network and the surface:

* Each outfall in the nodes file takes the level of its cell as its stage.
  At the start of each SWMM step, FLUME sets it as a fixed stage
  (``swmm_setValue(swmm_NODE_HEAD)``) to

  .. math::

     \eta_o = z_o + h_o ,

  with :math:`z_o` the bed and :math:`h_o` the depth of the outfall's cell
  at time :math:`T`. SWMM then treats it as any fixed-stage outfall. The
  invert of such an outfall must not lie below the bed of its cell (within
  10\ :sup:`-6` m, as SWMM keeps elevations in feet); the run stops if it
  does, since a dry cell would then give the outfall a stage above its
  water. The run lists the coupled outfalls at start-up. Such an outfall
  couples the network to the surface by itself:
  with ``head`` the network may have no inlets, as long as the nodes file
  lists an outfall (:doc:`../ManholeExample`).
* After the step, the cell gains the net flow of the outfall's links,

  .. math::

     Q_x = \sum_{l} s_l \, Q_l ,

  where :math:`Q_l` is the flow of link :math:`l` at the end of the step
  (m\ :sup:`3`/s), :math:`s_l = +1` for a link whose ``To`` node in the
  ``.inp`` is the outfall and :math:`-1` for one whose ``From`` node is.
  :math:`Q_x < 0` takes water from the cell into the network. It is
  returned over the surface steps as the overflow is, and the cell gains
  :math:`(Q_\mathrm{ov} + Q_x) \Delta T`. The :math:`Q_x` of a SWMM step is
  applied over the surface steps of that same interval. A cell that holds
  less than it must give gives what it holds, and the rest waits for the
  next steps. Its discharges are not changed, and are set to 0 when the
  cell is left at or below ``flume.dry_depth``.
* An inlet drains its cell no lower than the head :math:`H` of its node at
  :math:`T`: the depth it leaves is at least :math:`H - z_s`, with
  :math:`z_s` the bed of the inlet cell, when :math:`H > z_s`. An inlet under
  a full node takes nothing, and the water stays on the street. No inlet
  may drain into an outfall.

**Manholes.** A manhole that can lose its lid, or an inlet whose grate can
pass water back to the street, is a link of the ``.inp`` from its junction
to an outfall at the rim, listed in the cell of the junction
(:ref:`sec:SewerFiles`). An ``ORIFICE`` of type ``BOTTOM`` gives

* ``Offset``: the rim less the junction invert (m);
* ``Qcoeff``: the discharge coefficient :math:`C_i`;
* ``XSECTIONS``: ``CIRCULAR`` with the diameter :math:`D_M` of the opening
  (m), so :math:`A_M = \pi D_M^2/4`.

SWMM's orifice (``link.c``) then passes

.. math::

   Q = C_i A_M \sqrt{2 g \, \Delta H} , \qquad
   \Delta H = H_\mathrm{up} - \max(H_\mathrm{down}, z_\mathrm{rim}) ,

from the higher head to the lower, when
:math:`\Delta H \ge (C_i/0.414)(D_M/4)`, and a weir law below it, with
SWMM's Villemonte correction when the lower side is above the crest, where

* :math:`H_\mathrm{up}` and :math:`H_\mathrm{down}` are the higher and the
  lower of the junction head :math:`H` and the outfall stage
  :math:`\eta_o` (m);
* :math:`z_\mathrm{rim}` is the crest of the orifice, the junction invert
  plus ``Offset`` (m);
* :math:`g` is gravity (m/s\ :sup:`2`).

**Why an orifice.** This is the orifice law of Chen et al. (2007), Eq. 5,
and of Rubinato et al. (2017), Eqs. 3 and 4, for flow out of a surcharged
manhole and back. Chen et al. give no values of the coefficient. For a
circular manhole of 0.240 m at 1:6 scale, Rubinato et al. (2017) give
:math:`C_i` = 0.167 (0.160 to 0.174) for flow out of the manhole; these are
slopes of lines fitted with an intercept, and the ratio of flow to
:math:`A_M \sqrt{2g\Delta H}` in their data is 0.05 to 0.10. Rubinato et al.
(2022) give 0.062 to 0.074 point by point for the same manhole under five
street layouts. The coefficient belongs to the ``.inp``, and FLUME has no
coefficient of its own. The test case uses 0.167. Fitted with FLUME's
surface depth to the measurements of Brazier, Shucksmith and Nichols on
the rig of Rubinato et al. (2017) with no grate, it is 0.0725
(:doc:`../ManholeExample`) on cells of 0.2 m: the outflow enters one
cell, and the coefficient fitted depends on the depth there.

**Step size.** The exchange is explicit over a SWMM step :math:`\Delta T`.
With :math:`k = dQ/d\Delta H` the slope of the orifice law and
:math:`A_c` the area of the cell, a step with :math:`k \Delta T / A_c > 1`
moves more than the difference of levels and overshoots. A cell can also
be asked for more than it holds when
:math:`C_i A_M \sqrt{2 g h} \, \Delta T > A_c h`; FLUME then gives what it
holds and the rest waits, as above. Both are avoided with a shorter
``ROUTING_STEP``. For a cell of 1 m\ :sup:`2`, :math:`k \Delta T / A_c`
reaches 1 at about 0.8 s for :math:`C_i` = 0.167 and :math:`D_M` = 0.6 m,
and at about 0.2 s for :math:`C_i` = 0.6 and :math:`D_M` = 1.0 m.

**Cells.** With head, nodes may share a cell: a junction and the outfall of
its manhole sit in one cell. Their water is added to the cell once per
surface step.

**Log.** Per SWMM step, ``sewer_exchange.txt`` in the run directory lists
the time :math:`T` at its start; for each node of the nodes file, its head,
the level and bed of its cell at :math:`T` and :math:`Q_x` (0 for a
junction); then the level of each coupled inlet cell at :math:`T`.
The run prints the net volume out of the outfalls onto their cells; it is
part of ``sewer_return``, and SWMM books it as outfall outflow (below 0:
inflow). It also prints the volume not yet added to the node cells at the
end of the run (below 0: taken by an outfall from a cell that did not hold
it, and waiting for the next steps).

**Restart.** The checkpoint keeps :math:`Q_x`, the inlet limits, the
volume waiting and the net volume. A restart keeps the exchange of its run:
it stops if ``flume.sewer.exchange`` differs from the run that wrote the
checkpoint. After SWMM is replayed, each outfall's :math:`Q_x` is compared
with the stored one, and the run stops if they differ. A restart in the
same directory keeps the lines of the log before its time; one in a new
directory starts a new log.

**SWMM's continuity error.** SWMM's continuity error with head can be large
in two cases, as in SWMM run alone on the same ``.inp``:

* A surcharged junction's storage (``MIN_SURFAREA`` times its depth) is used
  in its dynamics but not booked as volume. The error grows with
  ``MIN_SURFAREA``.
* An empty pipe that fills from both ends.

``SURCHARGE_METHOD SLOT`` in ``[OPTIONS]`` reduced the error of the test
case from 9.3 to 2.9 %. FLUME's own water balance is not affected: the
volumes it gives to SWMM and takes back are the ones it books.

**Limits.**

* With ``exchange = overflow`` (the default), water flows only from the
  surface into the network at the inlets, and back at the node cells when a
  node overflows. A node under pressure does not push water out of an
  inlet, and an outfall does not see the water over it. With
  ``exchange = head``, the exchange uses the levels at the start of each
  SWMM step: a cell that rises within the step is drained by its inlets to
  the head of that start.
* The network needs CMS flow units and ``ALLOW_PONDING NO``: a node that
  ponds would hold the water FLUME returns. SWMM's own street inlets
  (``[INLET_USAGE]``) are not allowed, since FLUME's inlets already take
  the water. Routing events (``[EVENTS]``) are not allowed either: between
  events SWMM does not route and keeps the node overflow of its last step,
  which FLUME would keep returning to the surface.
* SWMM's kinematic wave books a continuity error when a node overflows, and
  between :math:`Q_\mathrm{full}` and about 1.134 :math:`Q_\mathrm{full}`
  a pipe carries more than its full flow (``Tests/SWMM/README.md``). Dynamic
  wave routing avoids both.
* SWMM's subcatchments still run, apart from the FLUME surface; their
  count is printed at start-up, so rain counted twice can be seen.
* SWMM keeps its state in global variables: one network per run.

.. _sec:Pumps:

Pumps
-----

A pump (``flume.pumps.*``) takes water from the cell that holds its intake
and returns it to the cell that holds its outlet, or removes it from the
domain when it has no outlet: a pumping station behind a levee, a drained
underpass, a temporary pump that empties a basin.

**Discharge.** The discharge :math:`Q`, m\ :sup:`3`/s, is a fixed rate, or
the value of a curve at the level difference

.. math::

   H = (z + h)_{\mathrm{outlet}} - (z + h)_{\mathrm{intake}} ,

the height the pump lifts the water, with :math:`z` the bed and :math:`h`
the depth of the two cells at the start of the pump's step. The curve is a
table of level differences :math:`H_1 < \dots < H_N` and discharges
:math:`Q_1 \ge \dots \ge Q_N \ge 0` (:ref:`sec:PumpCurveFiles`):
:math:`Q(H)` is linear between the entries, :math:`Q_1` below :math:`H_1`
and :math:`Q_N` above :math:`H_N`. A curve whose last discharge is 0 has
its shut-off head at the first entry of discharge 0.

**On and off levels.** With ``on_level`` and ``off_level``,
:math:`\eta_{\mathrm{off}} < \eta_{\mathrm{on}}`, the pump starts when the
surface elevation :math:`\eta = z + h` of the intake cell is at or above
:math:`\eta_{\mathrm{on}}`, and stops when it is at or below
:math:`\eta_{\mathrm{off}}`. Between the two it stays as it is. It is off
at the start of a run. The run prints a line at each change, and the state
is in the checkpoint. The off level must be at or above the bed of the
intake cell: a level below it is never met, and the run stops.

**Out of service.** With ``outage``, pairs of times
:math:`[t_{s,k},\, t_{e,k}]`, the pump is out of service over each span: a
power failure, a flooded control panel, or a pump switched off by its
operator for part of the event. Over the step from :math:`t^n` to
:math:`t^{n+1}` the pump runs for the time in service

.. math::

   \Delta t_s = \Delta t - \sum_k \max\!\Big(0,\; \min(t^{n+1}, t_{e,k}) - \max(t^n, t_{s,k})\Big) ,

and :math:`\Delta t_s` takes the place of :math:`\Delta t` in the depth
below. A step that holds the start or the end of a span moves only the
water of its time in service, and while the intake holds the water and
the pump is on, the volume a fixed rate moves is :math:`Q` times the time
in service, wherever the steps fall. The on and
off levels still switch the pump while it is out of service, as a float
switch would: when a span ends, the pump runs if the level has reached
the on level. The run prints the spans at the start, a line when each
begins and ends, and, when the first step of the run or of a restart is
inside a span, a line that says so. A line that the switch turns the pump
on while it is out of service ends with the time the span ends. The spans are times, not a state, so nothing of them is
in the checkpoint, and a restart may give other spans. Without ``outage``
the arithmetic of the step is that of a pump always in service, to the
bit.

**Step.** Over the step :math:`\Delta t` the intake cell loses the depth

.. math::

   \Delta h = \min\!\left(\frac{Q\, \Delta t}{\Delta x\, \Delta y},\; h\right) ,

so the pump takes no more than the cell holds, as the inlets do. The
intake cell keeps its velocity: its discharges are multiplied by
:math:`(h - \Delta h) / h`, and are 0 when the cell is left at or below
``flume.dry_depth``. The outlet cell gains :math:`\Delta h` and its
discharges are not changed: the water arrives with no horizontal momentum,
as that of an inflow inside the domain (:ref:`sec:InflowSource`).

**Properties.**

* The volume added at the outlet is the volume taken at the intake, to
  round-off. The balance columns ``pumped_<name>`` and ``returned_<name>``
  hold the two (:doc:`WaterBalance`).
* No depth falls below 0, whatever the rate and the step.
* :math:`0 \le Q \le Q_1` for a curve, whatever the step, because the
  discharge is read from the table and not extrapolated.
* Both depths are changed with a compensated sum, so a small discharge
  into deep water is not lost.
* With an outlet, the largest discharge of the pump over the cell area is
  added to the rate of the step bound of the rain (:ref:`sec:RainStep`),
  whether the pump is on or off, in service or not. In the test cases this shortens the step
  by 2 to 13 %; a strong pump over shallow water costs more (1
  m\ :sup:`3`/s into water 0.2 m deep on 1 m cells: 42 %). On a dry domain
  the rate is left out (:ref:`sec:DryDomain`).
* The pumps act after the storm-drain inlets and before the evaporation,
  in the order of ``flume.pumps.names``. A pump sees the water the pumps
  before it have moved in the same step.
* The numbers of a pump are the same on every rank count and box layout.

**Limitations.**

* The intake and the outlet are one cell each. A line of cells is not
  available.
* The levels are those of the two cells, not of the water bodies around
  them. A running pump holds a drawdown in its intake cell and a mound in
  its outlet cell, so it reads a level difference larger than that of the
  two water bodies, and meets its off level early. In the test runs the
  drawdown is 0.15 to 0.3 of :math:`Q / (\sqrt{g h}\, \Delta x)`, a few
  millimetres for 0.05 m\ :sup:`3`/s in water 0.2 to 1 m deep on 1 m
  cells. It is linear in :math:`Q`, it does not go to 0 with the step, and
  it grows as the cells shrink: it is the answer of the scheme to a sink
  of one cell, about a hundred times the drawdown of a real intake of that
  size. A start adds a transient of the order of :math:`Q \Delta t /
  (\Delta x\, \Delta y)`. Curves and switch levels should be set with
  this offset in mind (:doc:`../Verification`).
* On and off levels closer together than this drawdown make the pump
  switch every step or two, with a line printed each time. The volume
  moved stays right. The band :math:`\eta_{\mathrm{on}} -
  \eta_{\mathrm{off}}` should be several times the drawdown.
* The level difference is that of the start of the step (explicit). The
  discharge of a step is bounded by the table, but a piece of the curve
  whose fall of discharge, :math:`(Q_n - Q_{n+1}) \Delta t / (\Delta x\,
  \Delta y)`, is above about its width :math:`H_{n+1} - H_n` can switch
  between its two ends from step to step. The balance still closes, and
  the water bodies can pass the shut-off head by about the drawdown.
* A fixed rate does not depend on the levels: the pump runs against any
  lift, and into an outlet cell however deep.
* No momentum at the outlet: a jet that enters fast has its speed set by
  the flow around it.
* A pump has no pipe: the water arrives in the step in which it is taken.
  There is no start-up or run-down time, no minimum run time, and no limit
  on the number of starts. An outage starts and ends at once, at the times
  given; a failure caused by the flood itself (a pump that stops when its
  own station floods) is not available.
* Gates and breaches are not pumps. Breaches and gates set by an
  operator (sluice gates) are not available; a culvert with a flap gate (:ref:`sec:Culverts`), a weir
  (:ref:`sec:Weirs`) and a bridge (:ref:`sec:Bridges`) are.
* The source is first order in time at both orders of the scheme, like the
  other sources.

.. _sec:Culverts:

Culverts
--------

A culvert (``flume.culverts.*``) joins two cells that need not be
neighbours: the cells at the two ends of a pipe or box under a road or rail
embankment. On a bare-earth terrain such an embankment is a dam, and the
culvert is the way through it. The water goes from the cell with the higher
surface to the cell with the lower one, in either direction.

**Barrel.** The barrel is a rectangle of width :math:`B` and height
:math:`D` with a level floor at the elevation :math:`z_c` (the invert).
With :math:`\eta = z + h` the surface elevation of a cell, the head and
the tail water over the floor are

.. math::

   H = \eta_{\mathrm{up}} - z_c , \qquad T = \eta_{\mathrm{down}} - z_c ,

where up is the end with the higher surface, at the start of the culvert's
step. :math:`T` is below 0 when the lower surface is under the floor.

**Discharge.** The energy equation between the upstream cell, taken as
still water, and the control section of the barrel, where the depth is
:math:`y` and the piezometric level over the floor is :math:`\max(T, y)`,
gives the speed :math:`\sqrt{2 g\, (H - \max(T, y))}`. With one discharge
coefficient :math:`C` for all the losses,

.. math::
   :label: eq:culvert

   Q = C\, B\, y\, \sqrt{2 g \left( H - \max(T, y) \right)} ,
   \qquad
   y = \min\!\left( \max\!\left( T,\; \tfrac{2}{3} H \right),\; D \right) ,

and :math:`Q = 0` when :math:`H \le 0`. The depth :math:`y` is the critical
depth :math:`\tfrac{2}{3} H`, the depth at which the discharge of a free
surface flow of head :math:`H` is largest, unless the tail water stands
above it, and no more than the barrel is high. This gives four cases:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Case
     - :math:`y`
     - :math:`Q`
   * - Free surface, tail water below the critical depth
       (:math:`T \le \tfrac{2}{3} H \le D`)
     - :math:`\tfrac{2}{3} H`
     - :math:`C B \left(\tfrac{2}{3}\right)^{3/2} \sqrt{g}\, H^{3/2}`, the
       broad-crested weir
   * - Free surface, tail water above the critical depth
       (:math:`\tfrac{2}{3} H < T \le D`)
     - :math:`T`
     - :math:`C B\, T \sqrt{2 g\, (H - T)}`, the drowned weir
   * - Full barrel, outlet above the tail water
       (:math:`T \le D < \tfrac{2}{3} H`)
     - :math:`D`
     - :math:`C B D \sqrt{2 g\, (H - D)}`
   * - Full barrel, both ends under water (:math:`T > D`)
     - :math:`D`
     - :math:`C B D \sqrt{2 g\, (\eta_{\mathrm{up}} - \eta_{\mathrm{down}})}`,
       the orifice

:math:`Q` is continuous from one case to the next, it does not fall when
the head rises or the tail water falls, and it is 0 at equal levels. No
reference is used for :eq:`eq:culvert`: it is the energy equation with
one coefficient, and the coefficient has no default
(``flume.culverts.<name>.discharge_coefficient``, above 0 and at most 1).
It stands for the entrance, barrel and exit losses of the culvert at hand:
for a barrel of length :math:`L`, hydraulic radius :math:`R` and Manning
coefficient :math:`n` that runs full, with entrance and exit loss
coefficients :math:`k_e` and :math:`k_o`, the same energy equation gives
:math:`C = (k_e + k_o + 2 g n^2 L / R^{4/3})^{-1/2}`. Here :math:`k_o`
counts the velocity head of the water that leaves the barrel, so
:math:`k_o = 1` at an outlet into still water and at a free outlet. In the
third case the piezometric level at the outlet is taken at the crown of
the barrel, :math:`D` over the floor, which keeps :math:`Q` continuous
with the cases on both sides.

**Step.** Over the step :math:`\Delta t` the upstream cell loses the depth

.. math::

   \Delta h = \min\!\left( \frac{Q\, \Delta t}{\Delta x\, \Delta y},\;
   H,\; \tfrac{1}{2} \left( \eta_{\mathrm{up}} - \eta_{\mathrm{down}}
   \right),\; h_{\mathrm{up}} \right) ,

and the downstream cell gains it. The limits are those of the water
that is there: the upstream surface does not fall below the floor of the
barrel, and the two surfaces do not pass each other. The last one, that the
cell gives no more than it holds, follows from the first, since the floor
is at or above the bed; it is kept as a guard against round-off. The
upstream cell keeps its velocity and the downstream
cell gets no momentum, as the two cells of a pump (:ref:`sec:Pumps`).

.. figure:: ../figures/culvert_flap_gate.png
   :width: 100%

   The basins of the flap-gate tests (``Tests/Culverts``): the culvert from
   ``end1`` in the low basin to ``end2`` in the high one, with its gate at
   ``end2`` (red). With the high basin above, the gate is shut; with the
   low basin above, the water passes as without the gate.

**Flap gate.** With ``flume.culverts.<name>.flap_gate = 1`` the culvert
has a flap gate at its second end (``end2``), as on an outfall into the
sea or a river: the water leaves the barrel there, and the gate shuts when
the water outside stands higher. In a step in which
:math:`\eta_2 > \eta_1`, with :math:`\eta_1` and :math:`\eta_2` the
surfaces of the cells of ``end1`` and ``end2``, the gate is shut and
:math:`\Delta h = 0`; otherwise the step is the one above. At equal levels
nothing moves with or without the gate. The gate opens and shuts at once,
adds no head loss of its own (the coefficient :math:`C` holds the losses
of the culvert with its gate) and does not leak. It has no state of its
own: a restart needs nothing more, and a ``flap_gate`` changed at a
restart acts from the restart on, as a changed width or coefficient does
(a depth of round-off size owed to the first end from before the restart
is then not delivered).
The gate reads the levels of the two
cells, not of the water bodies around them, so near equal levels it can
open and shut from step to step; small volumes then still pass from the
first end to the second, and none comes back.

**Properties.**

* The volume the downstream cell gains is the volume the upstream cell
  loses, to round-off. The balance columns ``culvert_<name>_end1`` and
  ``culvert_<name>_end2`` hold the volume each end cell has gained, below
  0 for a loss; their sum is 0 (:doc:`WaterBalance`).
* No depth falls below 0, and the flow does not reverse the order of the
  two levels within a step, to round-off, whatever the size of the barrel
  and the step.
* Both depths are changed with a compensated sum, so a small discharge
  into deep water is not lost.
* The culverts act after the pumps and before the evaporation, in the
  order of ``flume.culverts.names``. A culvert sees the water the culverts
  before it have moved in the same step.
* The numbers of a culvert are the same on every rank count and box
  layout.
* The culvert adds nothing to the bound of the time step
  (:ref:`sec:RainStep`): the limit of half the level difference bounds
  what a step moves for any step, and the next step is computed from the
  state the culvert leaves.

**Limitations.**

* One coefficient for every case. The entrance loss of a real culvert
  differs between a free surface entrance and a submerged one, and a long
  or steep barrel can be controlled at its outlet or run supercritical;
  none of that is modelled. The floor is level: the two ends have one
  invert.
* A rectangular barrel. A circular pipe has to be given as a rectangle,
  for example of the same area and height.
* The ends are one cell each, and the levels are those of the two cells,
  not of the water bodies around them. A flowing culvert holds a drawdown
  in its upstream cell and a mound in its downstream cell, as a pump does
  (:ref:`sec:Pumps`), so the level difference it reads is not that of the
  two water bodies. The departure grows with the discharge over the cell
  and depends on the step and the order of the scheme. Between two basins
  1 m apart in level, in cells of 1 m at second order with
  ``flume.cfl = 0.5``, a barrel 0.2 m wide and 0.1 m high leaves the level
  difference within 1e-3 m of the closed form, and barrels 1 m high and
  0.2, 0.5 and 1 m wide within 4.4e-3, 2.3e-2 and 5.6e-2 m, with less
  water moved than :eq:`eq:culvert` gives for the basins
  (:doc:`../Verification`). A barrel whose area is not small beside the
  depth times the width of its end cell is better spread over several
  culverts in neighbouring cells, or the cell made as wide as the water
  that feeds the barrel.
* The approach velocity is left out of the head: the upstream cell is
  taken as still water.
* A barrel wider than its cells can feed is limited by the cells: each
  step then leaves the two cells level, and the discharge is that of the
  flow towards the upstream cell, not :eq:`eq:culvert`.
* Near equal levels the last digits of the two depths can pass back and
  forth from step to step. The volume moved is of the size of round-off.
  In single precision the water bodies can come to rest a few last digits
  apart (1.4e-6 m in the two-basin test). The culvert then keeps levelling
  its two cells by a few last digits per step, and its columns grow by
  that volume, 4.8e-7 m\ :sup:`3` per step in that test, while the levels
  no longer change. The two columns still sum to 0. Double precision does
  not show this.
* No momentum at the outlet and no travel time in the barrel: the water
  arrives in the step in which it is taken. Without a flap gate it goes
  either way. A flap gate has no head loss of its own, no leak, no weight
  to open against and no time to shut; a gate on the first end, or a
  sluice gate set by an operator, is not available.
* Each culvert costs one reduction over the ranks and up to four passes
  over the boxes of a rank per step (two to read the depths of its cells,
  two to set them), and two columns of the water-balance log.
* A culvert has no deck to overtop. A weir on cell faces is in
  :ref:`sec:Weirs`, and an opening under a deck, with flow over the deck,
  in :ref:`sec:Bridges`.
* The source is first order in time at both orders of the scheme, like the
  other sources.

.. _sec:BurnSeverity:

Burn severity
-------------

FLUME can take the land surface after a fire as a static input
(``flume.burn.severity_file``, ``flume.burn.table``), read once at start-up.
Nothing in the run changes it. The model scales three parameters by
factors the user gives; it holds no values for them and makes no claim on
how a fire changes them.

Each cell has a severity class :math:`c \in \{0, 1, 2, 3\}`: unburned,
low, moderate and high. The table gives, for each class :math:`c \ge 1`,
three factors :math:`f_K(c)`, :math:`f_n(c)` and :math:`f_C(c)` in
:math:`(0, 1]`; class 0 has every factor equal to 1. With :math:`K`, :math:`n`
and :math:`C` the Green-Ampt conductivity (:ref:`sec:Infiltration`), the
Manning coefficient (:ref:`sec:Friction`) and the canopy capacity
(:ref:`sec:Interception`) of a cell, as their keys give them,

.. math::

   K' = f_K(c)\, K , \qquad n' = f_n(c)\, n , \qquad C' = f_C(c)\, C ,

and the run uses :math:`K'`, :math:`n'` and :math:`C'` in place of
:math:`K`, :math:`n` and :math:`C` in every step.

**Why factors on the inputs.** A factor keeps the run's own soil and
land-cover maps as the base, so a burned cell differs from the same cell
unburned by its factors only. The coding 0 to 3 is FLUME's own; a severity
product with another coding must be mapped to it before the run.

**What it changes, and what not.**

* The factors act on the fields the sources keep; the rest of each model is
  unchanged. A ``normal_depth`` boundary segment takes :math:`n'` of its
  cells, as it takes the friction field.
* The Green-Ampt suction and moisture deficit, and the coefficient of a
  sub-grid channel (:ref:`sec:Channels`), are not changed.
* A factor is at most 1: it can lower a parameter, not raise it. This is a
  choice of the model, not a physical statement.
* Curve-number infiltration has no factor; a run with it and a severity grid
  stops.
* Building cells keep :math:`K = 0`: the factor of their class has nothing
  to scale.

**Properties.** A factor of 1 multiplies by 1, so it leaves the value as it
was, to the bit: every factor 1, or every cell of class 0, gives the run
without the keys. The classes are written to the plotfiles as
``burn_severity``. The class grid and the factors are in the checkpoint; a
restart whose grid gives any cell another class, or whose table gives any
factor another value, stops, and so do a restart with the keys from a
checkpoint without them and the other way round.

.. _sec:BurnRecovery:

**Recovery.** With ``flume.burn.recovery``, ``flume.burn.recovery_table``
and ``flume.burn.time_since_fire`` each factor :math:`f_0` of the table
relaxes toward 1 with the time :math:`t` since the fire (days) and a
recovery time :math:`T` of its class and parameter (days, from the recovery
table, :ref:`sec:BurnRecoveryTable`):

.. math::

   f(t) = f_0 + (1 - f_0)\, r(t) , \qquad
   r(t) = \begin{cases}
     1 - e^{-t/T} & \text{exponential,} \\
     \min(t/T,\ 1) & \text{linear,}
   \end{cases}

and :math:`f(t)` takes the place of :math:`f_0` in :math:`K'`, :math:`n'`
and :math:`C'` above. Here :math:`r` is the recovered fraction of the gap
:math:`1 - f_0`.

*Why both laws.* An exponential law has no end and reaches half the gap at
:math:`t = T \ln 2`; a linear law closes the gap at :math:`t = T` and holds
1 after it. Which one fits a site, and its times, are for the user to
give; FLUME holds no values.

*What is computed.* :math:`r` is computed as :math:`-\mathrm{expm1}(-t/T)`
and :math:`f` in double precision, then rounded once to the precision of
the build. So:

* at :math:`t = 0`, :math:`r = 0` and :math:`f = f_0` to the bit: the run is
  the run without recovery;
* linear recovery gives :math:`f = 1` to the bit from :math:`t = T` on;
  exponential recovery gives 1 once :math:`e^{-t/T} \le 2^{-54}`, that is
  for :math:`t \ge \ln(2^{54})\,T \approx 37.43\,T` (a little sooner for
  :math:`f_0 \ge 0.5`). With
  every factor 1 the run is the unburned run, to the bit
  (:math:`f_0 + (1 - f_0)` is 1 exactly in binary floating point with
  rounding to nearest, for every :math:`f_0` in :math:`(0, 1]`).

The time since the fire is held for the whole run: the land surface does
not change during a storm of hours or days. A factor other than 1 in the
table still needs its process, also when it has recovered to 1. The run
prints each factor at the fire and after recovery. The law, the time since
the fire and the recovery times are in the checkpoint; a restart with any
of them changed, or added, or removed, stops.

**Limitations.**

* The factors are inputs. FLUME holds no values for them.
* The burn factors act on clear water. Ash is not modelled. Sediment
  (:ref:`sec:Sediment`) and debris-flow friction and bulking
  (:ref:`sec:DebrisFriction`) are separate models that a burn run can
  turn on; without them a debris flow could arrive sooner and stand deeper
  than the clear water computed.
  :ref:`sec:BurnScarExample` runs one storm on a steep catchment unburned
  and burned.
* Recovery is a relaxation of each factor toward 1 with times the user
  gives. Regrowth of vegetation, loss of water repellency and changes of
  the soil are not modelled, and the class grid does not change with time.

.. _sec:Evaporation:

Evaporation
-----------

Evaporation takes water from the surface at a prescribed rate
:math:`E(t) \ge 0`, the same in every cell (``flume.evaporation.rate``, or a
table of times and rates, ``flume.evaporation.file``, read like a
hyetograph: held from each entry to the next, or linear between them with
``flume.evaporation.interpolation``).

**Step.** The step from :math:`t^n` to :math:`t^{n+1}` asks every cell for
the depth

.. math::

   \Delta E = J(t^{n+1}) - J(t^{n}) , \qquad
   J(t) = \int_{t_0}^{t} E(\tau)\, d\tau ,

evaluated in closed form from the table, and a cell loses that or all the
water it holds, whichever is less:

.. math::

   h^{n+1} = \max\bigl(h - \Delta E,\; 0\bigr) ,

with :math:`h` the depth after the rain, the inflows, the infiltration, the
inlets, the drainage network, the pumps, the culverts and the structure
columns of the step. The water that leaves takes its share of the
discharge, as for infiltration: :math:`\mathbf{q}` is scaled by
:math:`h^{n+1}/h`, so the velocity does not change, and a cell left at or
below :math:`h_{\mathrm{dry}}` holds no discharge.

**Properties.**

* A cell with no water (:math:`h = 0`) loses nothing, and what it could
  not lose is not owed later. A film at or below :math:`h_{\mathrm{dry}}`
  does evaporate. A cell never loses more than the water it got.
* A change of rate inside a step is integrated exactly.
* The depth each cell has lost is written to the plotfiles as
  ``evaporated_depth``. It adds the depth actually removed, in a
  compensated sum, and the part of :math:`\Delta E` that the subtraction
  from :math:`h` rounded away is asked for again in the next step. So the
  loss of a wet cell stays :math:`J` to a few epsilons over any number of
  steps, also when :math:`\Delta E` is below the rounding of :math:`h`.
* The sum over the cells is the ``evaporated`` column of the water-balance
  log (:doc:`WaterBalance`).

**Limitations.**

* The rate is an input. It is not computed from the radiation, the wind or
  the humidity, and it does not vary in space. Evaporation from the
  surface fluxes of ERF is not part of this model.
* The canopy store (:ref:`sec:Interception`) does not evaporate. The water
  in the soil does only with ``flume.soil_water.depletion_fraction``
  (:ref:`sec:SoilEvaporation`).
* Evaporation is first order in time at both orders of the scheme, like the
  other sources.
* A cell that gets its first water inside a step loses the
  :math:`\Delta E` of the whole step, not of the part after the water
  came. A cell wet from :math:`t_w` on has then lost up to one step's
  :math:`\Delta E` more than :math:`J(t) - J(t_w)`: 5 :math:`\mu\mathrm{m}`
  for 3.6 mm/h and a step that starts 5 s before the rain. The excess is 0
  when a step ends at :math:`t_w`.

.. _sec:SoilEvaporation:

Evaporation from the soil layer
-------------------------------

With ``flume.soil_water.depletion_fraction`` the soil layer of
:ref:`sec:SoilWater` loses water to evaporation. The word stands here for
both evaporation from the ground and the water plants take up
(evapotranspiration).

**The law.** The demand is the rate :math:`E(t)` of :ref:`sec:Evaporation`.
The water on the surface meets it first. The soil layer meets the rest, at
the rate

.. math::

   \frac{dS}{dt} = -K_s\, E , \qquad
   K_s = \min\!\left(\frac{S}{(1 - p)\, C},\; 1\right) ,

with :math:`S` the water of the layer, :math:`C` its capacity and
:math:`p` the depletion fraction, from 0 to 1. :math:`K_s` is the water
stress coefficient of Allen et al. (1998, FAO Irrigation and Drainage
Paper 56, chapter 8, equation 84), written with the water left :math:`S`
in place of the depletion :math:`C - S`.

**Why this form.** Plants take water from a moist soil at the full rate.
Once a part :math:`p` of it is gone, what is left is held more tightly and
the rate falls, to 0 for an empty layer. With :math:`p = 0` the rate falls
from the start, and with :math:`p = 1` it is the full rate until the layer
is empty.

**The step.** With :math:`D` the part of the demand of the step,
:math:`\Delta E`, that the surface water did not meet, and
:math:`L = (1 - p)\, C`, the layer goes from :math:`S_0` to

.. math::

   S_1 = \begin{cases}
     S_0 - D , & D \le D_L , \\
     \min(S_0, L)\, e^{-(D - D_L)/L} , & D > D_L ,
   \end{cases} \qquad D_L = \max(S_0 - L,\, 0) .

**Why the exact solution.** :math:`K_s` depends on :math:`S` only, so with
the demand itself as the clock, :math:`dS/dD = -K_s`, the step is exact for
any size of step and any change of the rate within it, also in the step in
which the layer passes :math:`L`. The layer never loses more than it holds.
Percolation, lateral flow and infiltration act before it, one after the
other, so the split of the water between them is of first order in the
step. For :math:`C` = 100 mm, :math:`P` = 36 mm/h, :math:`E` = 36 mm/h and
:math:`p` = 0.4, from 80 mm, the evaporated depth is low by up to 0.21 % of
the starting water with steps of 90 s and by 0.023 % with 10 s, as
percolation acts first
(``soil_evaporation_percolation_limit``).

**Properties.**

* Surface and soil together lose no more than :math:`E`. What neither can
  give is not owed later.
* A cell without a soil layer (:math:`C = 0`) loses surface water only.
  Building cells hold no soil water, so they lose none.
* In a valley cell of ``flume.soil_water.valley_width`` the layer covers a
  strip of the cell, and only the demand on that strip acts on it. The
  strip so dries at the pace of a layer that covers its whole cell.
* The depth each cell has lost is written to the plotfiles as
  ``soil_evaporated_depth``. In each cell of a ``column`` run
  :math:`F = S + G + \text{returned} + \text{deep} +
  \text{soil evaporated} - S_0 - G_0`, to round-off. The stores are not
  surface water, so the water-balance log has no column for it; the
  ``evaporated`` column is surface water only.
* With SMA infiltration (:ref:`sec:SmaInfiltration`) the infiltration
  capacity rises as the layer dries. With Green-Ampt a dry layer has more room, but the
  infiltration rate does not recover with it
  (:ref:`sec:GreenAmptRecovery` is separate).

**Choosing** :math:`p` **and** :math:`E`. In the paper :math:`K_s` acts on
the water between the wilting point and field capacity, and a soil above
field capacity evaporates at the full rate. FLUME's layer holds the
drainable water, which is above field capacity. For a layer given that way
:math:`p = 1` is the reading closest to the paper. The values of its
Table 22 (:math:`p` of 0.3 to 0.7 for most plants at about 5 mm/d) fit a layer whose
capacity is counted from the wilting point; but such a layer also drains
all its water in FLUME, which a real soil does not. :math:`E` is the
evapotranspiration of the vegetation with ample water, in the terms of the
paper :math:`K_c\, ET_0`. FLUME computes neither factor.

**How much it matters.** Percolation takes :math:`P S/C` at the same time.
For :math:`C` = 118 mm, :math:`P` = 2 mm/h and :math:`E` = 3 mm/d
(0.125 mm/h), a layer of 20 mm loses 0.34 mm/h to percolation. It loses
0.125 mm/h to evaporation with :math:`p = 1`, and 0.042 mm/h with
:math:`p = 0.5`. With :math:`p = 1` evaporation is the larger loss below
7.4 mm of water.

**Limitations.**

* No water below field capacity: the layer cannot be drier than empty.
  After a long dry spell a real soil first refills the water that plants
  took below field capacity, and that water does not run off or drain.
  FLUME does not hold it back, so the first rain on a dried soil percolates
  too soon. Evaporation also stops early: a full layer of 118 mm with
  :math:`P` = 2 mm/h, :math:`E` = 3 mm/d and :math:`p = 1` is empty after
  167 h and has lost 20.9 mm to evaporation, of the 90 mm asked for in 30
  days (11.2 mm with :math:`p = 0.5`).
* One :math:`p` and one :math:`E(t)` for all cells: no map of vegetation.
* :math:`p` is held at the value given. The paper lowers it in hot, dry
  weather and raises it in cool weather (its section on :math:`p`).
* The water the lower store returns, and what a full layer exfiltrates,
  reaches the surface after the infiltration of the step and before the
  evaporation. So it evaporates at the full rate before it can soak in
  again: a cell with no other surface water loses the smaller of
  the return rate and :math:`E`, for any size of step. While
  :math:`(1 - d)\, G/k` is below :math:`E`, all the return of such a cell
  evaporates where it surfaces: with :math:`k` = 240 h, :math:`d = 0` and
  :math:`E` = 3 mm/d, while :math:`G` is below 30 mm. That takes away
  slow flow that lasts between storms. The surface evaporation of
  :ref:`sec:Evaporation` does this with or without this key. With
  ``flume.soil_water.stream_file`` (:ref:`sec:SoilStream`) that water
  surfaces in the stream cells only, so the soil layers of the other cells
  of a slope meet the evaporation it met there.
* :math:`K_s` acts on the whole rate, as in equation 81 of the paper. The
  paper also has a form that treats the drying of bare ground apart from
  the plants (its equation 80); that is not here.
* The lower store itself does not evaporate.
* The sum over the domain is not in the log; it can be formed from the
  plotfiles.

.. _sec:Friction:

Manning friction
----------------

With the Manning coefficient :math:`n` (``flume.friction.manning`` or
``flume.friction.manning_file``) and the discharge
:math:`\mathbf{q} = (hu, hv)`:

.. math::

   \mathbf{S}_f = -\frac{g\, n^2\, |\mathbf{q}|\, \mathbf{q}}{h^{7/3}} .

In uniform flow down a slope :math:`S` it balances gravity, which gives
Manning's normal discharge :math:`q_n = h^{5/3} S^{1/2} / n`.

**Implicit update.** With :math:`\mathbf{q}^*` and :math:`h` from the
explicit terms, the friction step is backward Euler in the discharge at
fixed depth:

.. math::

   \mathbf{q} + \Delta t\, \frac{g\, n^2\, |\mathbf{q}|}{h^{7/3}}\, \mathbf{q}
      = \mathbf{q}^* ,
   \qquad
   \mathbf{q} = r\, \mathbf{q}^* , \qquad
   r = \frac{2}{1 + \sqrt{1 + 4 a}} , \qquad
   a = \frac{\Delta t\, g\, n^2 |\mathbf{q}^*|}{h^{7/3}} .

Since :math:`0 < r \le 1`, friction never reverses the flow and sets no
limit on the time step. For uniform flow on a plane the steady state of the
update is Manning's balance for any :math:`\Delta t`. A cell at or below
:math:`h_{\mathrm{dry}}` is not touched.

**At second order** (``flume.sources_in_stages = 1``, the default)
friction acts in both stages. Let :math:`E` be the explicit stage (fluxes
and bed slope), :math:`R` the change that the rain and the wind stress give
over the step (they do not depend on the state), and :math:`F_\tau` the
friction step above with step :math:`\tau`:

.. math::

   U^* = F_{\Delta t}\!\left(E(U^n) + R\right), \quad
   M = \tfrac{1}{2}\left(U^n + R + E(U^*)\right), \quad
   U^{n+1} = F_{\Delta t/2}(M) .

The other sources then act after the step.

**Why.** A state :math:`U` that the explicit terms, the rain and friction
hold in balance, :math:`F_{\Delta t}(E(U) + R) = U`, gives
:math:`U^* = U`, then :math:`E(U^*) + R = E(U) + R`, whose friction step is
:math:`U` again. The steady state of the scheme then does not depend on the
step, and the second-order scheme keeps its order where the steady flow is
not uniform. The half step on the mean takes most of the excess discharge
of a stiff film, which the second stage starts from undamped.

**What it costs.** Friction is computed three times per step instead of
once. With ``flume.sources_in_stages = 0`` friction acts once, on the mean
of the two explicit stages,
:math:`U^{n+1} = F_{\Delta t}\!\left(\tfrac{1}{2}(U^n + E(E(U^n))) + R\right)`
(with the other sources between the rain and friction); the steady state then depends on the
step by an amount of the order of the cell size, and the second-order
scheme converges at first order in the MacDonald channels of SWASHES.

**Limitations.**

* Friction is first order in time at both orders.
* At first order the bed-slope term drives uniform flow on a plane with
  :math:`g S (h - S \Delta x / 2)` instead of :math:`g h S` (Delestre et
  al., 2012). The steady discharge is low by the fraction
  :math:`1 - \sqrt{1 - S \Delta x / (2 h)} \approx S \Delta x / (4 h)`.
* A film thinner than the drop of the bed over one cell
  (:math:`S \Delta x > h`) is driven with a fraction
  :math:`h / (2 S \Delta x)` of :math:`g h S` at first order. With
  ``flume.subcell_reconstruction = 1`` it is driven with a fraction
  :math:`1 - h / (2 S \Delta x)` (:ref:`sec:SubcellReconstruction`). The
  second-order reconstruction is exact on a plane.
* In a stiff film at second order the second stage starts from a discharge
  that friction has not damped; the outflow limit keeps the depth
  non-negative.

.. _sec:DebrisFriction:

Debris-flow friction and bulking
--------------------------------

``flume.friction.model`` picks the friction law. ``manning`` (the default)
is the law of :ref:`sec:Friction`, unchanged to the bit. The two other laws
add a yield: a mixture that the driving force cannot push past it stays at
rest. Both act on the momentum only, in the place of Manning friction. The
mass and momentum equations keep the density of water; the density of the
mixture :math:`\rho_m` enters only the friction slope.

**Quadratic law** (``quadratic``). O'Brien, Julien and Fullerton (1993,
Eq. 9) write the friction slope of a hyperconcentrated flow as the sum of a
yield slope, a viscous slope and a turbulent and dispersive slope:

.. math::

   g h S_f = Y + a |\mathbf{q}| + b |\mathbf{q}|^2 , \qquad
   Y = \frac{\tau_y}{\rho_m} , \quad
   a = \frac{K \eta}{8 \rho_m h^2} , \quad
   b = \frac{g n^2}{h^{7/3}} ,

with

- :math:`\tau_y = \alpha_2 e^{\beta_2 C}` the yield stress and
  :math:`\eta = \alpha_1 e^{\beta_1 C}` the viscosity (O'Brien and Julien
  1988, Eqs. 3 and 4; ``flume.friction.yield_stress`` and
  ``flume.friction.viscosity``);
- :math:`C` the volume concentration of solids:
  ``flume.debris.concentration``, or the concentration :math:`hc/h` of each
  cell when the sediment is on (:ref:`sec:Sediment`);
- :math:`\rho_m = 1000 (1 + s C)` kg/m\ :sup:`3`, with :math:`s`
  ``flume.debris.relative_density`` or ``flume.sediment.relative_density``;
- :math:`K` the laminar resistance (``flume.friction.laminar_resistance``,
  24 for a smooth wide channel), and :math:`n` the Manning coefficient of
  the cell (with the factor of its burn class, :ref:`sec:BurnSeverity`).

With :math:`K = 24` the viscous slope is the laminar Bingham term
:math:`3 \eta u / (\rho_m h)` of HEC-RAS (Gibson et al. 2022).

**Voellmy law** (``voellmy``). Christen, Kowalski and Bartelt (2010, Eq. 5,
as corrected in 2011) write the basal friction of RAMMS as

.. math::

   g h S_f = \mu g h + \frac{g |\mathbf{q}|^2}{\xi h^2} ,

so :math:`Y = \mu g h`, :math:`a = 0` and :math:`b = g / (\xi h^2)`
(``flume.friction.voellmy_mu`` and ``flume.friction.voellmy_xi``). The
normal force takes :math:`\cos\theta = 1`.

**Implicit update.** With :math:`\mathbf{q}^*` and :math:`h` from the
explicit terms, the step is backward Euler in :math:`|\mathbf{q}|` with the
direction of :math:`\mathbf{q}^*` held:

.. math::

   |\mathbf{q}| = 0 \ \text{ if } |\mathbf{q}^*| \le \Delta t\, Y ,
   \qquad \text{else} \qquad
   |\mathbf{q}| = \frac{2 e}{A + \sqrt{A^2 + 4 b \Delta t\, e}} , \quad
   e = |\mathbf{q}^*| - \Delta t\, Y , \quad A = 1 + a \Delta t .

**Why.** The yield is a force that does not depend on the speed. An
explicit step would reverse a slow flow; this one stops it, and a cell
whose driving force is below the yield stays at rest exactly. The form is
the root of the quadratic that avoids cancellation. As for Manning friction
(the case :math:`Y = a = 0`), :math:`|\mathbf{q}| \le |\mathbf{q}^*|`,
the step sets no limit on :math:`\Delta t`, and the steady state of uniform
flow on a plane is the balance :math:`g h S = Y + a q + b q^2` for any
:math:`\Delta t`. It acts in the stages as Manning friction does.

**The face lock.** The cell update alone cannot hold a deposit at rest. The
flux between two still cells of different depth moves water whatever
friction then does to the discharge, so a deposit would creep without end:
a Bingham dam break crept 30, 31, 32 and 33.3 m in 50, 100, 200 and 400 s
against a closed-form front of 29.3 m. FLUME therefore locks a face across
direction :math:`d` between cells L and R when

- both cells hold no discharge and at least one is wet, and
- the pressure force across the face is at most the yield of the face:

.. math::

   \frac{g\, |h_R^2 - h_L^2|}{2 \Delta x_d} \le Y_0 + \kappa\, \frac{h_L + h_R}{2} ,

with :math:`h_L, h_R` the depths the scheme presents to the face (those
of the fluxes, at either order),
:math:`Y_0` the smaller yield :math:`\tau_y/\rho_m` of the wet cells
(quadratic; 0 for Voellmy) and :math:`\kappa = \mu g` (Voellmy; 0 for
quadratic). A locked face passes no mass and no momentum along it; its
normal momentum flux is that of the scheme, which friction then holds. It
is set after the fluxes of the scheme and before the laws of boundary
segments and weirs, which replace the flux of their faces; a bridge blends
its law with the locked flux. A face where water moves is not changed. With
the lock the dam break stops at 29.5 m, within a cell of the closed form,
and stays there. The closed form is a lower bound of the run-out: near the
wall the deposit stands below the yield, so more of the volume lies
downstream.

**Bulking.** With ``flume.debris.concentration`` :math:`C`, every inflow
hydrograph (``discharge`` segments, ``flume.inflows`` and the inflows of
sub-grid channels) is multiplied by :math:`1/(1 - C)` once, when it is
read: the given discharge is that of the water, and the solids come with
it. The water balance counts the bulked volume.

**Limitations.**

* The quadratic law adds the yield and viscous slopes. For laminar uniform
  flow the exact Bingham law (Huang and Garcia 1998, Eq. 2.10 with
  :math:`n = 1`) gives a discharge smaller by the factor
  :math:`(1 - \tfrac32 \zeta + \tfrac12 \zeta^3)/(1 - \zeta)`, with
  :math:`\zeta = \tau_y / (\rho_m g h S)` the yield depth over the depth. The
  additive law is faster by 0.5 % at :math:`\zeta = 0.01`, 6 % at 0.1 and
  60 % at 0.5. The Manning slope narrows the gap where it is the larger
  term. FLUME does not solve the exact law.
* The density of the mixture is in the friction only. For a uniform
  mixture the pressure and gravity per unit mass do not depend on the
  density, so nothing is lost; where the concentration varies in space
  (sediment) the term of the density gradient is left out. The
  concentration does not change with the flow unless the sediment carries
  it.
* The Voellmy law takes :math:`\cos\theta = 1` and no curvature term. It
  has no Manning coefficient, so a burn table with a Manning factor other
  than 1 stops the run.
* **At first order** (``flume.order = 1``, the default) the bed drives a
  layer on a slope :math:`S` with :math:`g S (h - S \Delta x / 2)`, not
  :math:`g h S` (see :ref:`sec:Friction`). With a yield this decides whether
  a layer starts and where it stops. Voellmy, :math:`\mu = 0.2`, slope
  0.3, :math:`\Delta x` = 1 m, from rest: a layer 0.15 m deep stays at rest
  at first order and flows at second order, as the closed form does; at
  0.5 m the discharge at 5 s is 0.237 m\ :sup:`2`/s at first order and
  1.88 m\ :sup:`2`/s at second (closed form 1.884). Where
  :math:`S \Delta x / (2h)` approaches 1 the slope is not felt at all.
  The run prints a note; use ``flume.order = 2`` for these laws. The
  front of the dam break depends on the step at first order (29.5 to
  30.5 m for CFL numbers 0.25 to 0.9).
* **Next to a wall at second order** the limiter flattens the first cell,
  and the drive the scheme gives the cells there differs from
  :math:`g h S` by a fraction of the order of :math:`S \Delta x / h`. A layer
  on a slope against a wall within that fraction of its yield depth moves
  over a few cells before it stops: at 0.98 of the yield depth, slope
  0.02, :math:`\Delta x` = 1 m (:math:`S \Delta x / h` = 0.09), the depth
  near the wall ends 2 % off; at 0.8 every cell stays at rest. Away from
  walls, and on periodic or flat beds, a layer below its yield stays at
  rest exactly.
* With ``flume.subcell_reconstruction = 1`` a film thinner than the drop of
  the bed over a cell presents no depth to the lower side of a face, so the
  lock judges that face by :math:`g h^2 / (2 \Delta x)`; the cell can then
  start, and the face opens one stage later. No water is lost.
* A sub-grid channel keeps its own Manning law, and ``normal_depth`` and
  ``rating_curve`` segments use the clear-water Manning normal depth, with
  any of the three laws.
* Near a wall the deposit of a dam break stands below the yield: the flow
  carries water forward before it stops, and the lock then holds what is
  left. The lock holds only still cells; it does not model a plug that
  moves over a sheared layer.
* Rain is not bulked.
* On the debris flows of Montecito, 2018 (:ref:`sec:MontecitoExample`),
  the mapped inundation is matched as well as by the three models of
  Barnhart et al. (2021). On the Montecito domain, with the expert FLO-2D
  values and their inflow hydrographs, a triangle with the peak of
  Rickenmann (1999), the peak depth is 1.9 m above the observed one, on
  average, in the kilometre below the canyon mouth. A quarter of that peak
  brings it to 0.5 m; the Voellmy law with RAMMS values to 1.0 to 1.2 m.
  Both the inflow and the friction change that error.
