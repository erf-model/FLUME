.. _sec:Sediment:

Suspended sediment
==================

With the ``flume.sediment.*`` keys (:ref:`sec:InputsSediment`) the water
carries one class of sediment. Its state is :math:`hc`, the volume of
sediment per unit area of a cell; :math:`c` is the volumetric
concentration. The water erodes the bed and the sediment settles back on
it. Suspended load and bed load are one mode, as in Simpson and
Castelltort (2006) and Benkhaldoun, Sari and Seaid (2012). The bed can
change with the exchange or be held (``flume.sediment.bed_change``). The
momentum of the water is that of clear water.

Equations
---------

.. math::

   \partial_t (hc) + \nabla\cdot(hc\,\mathbf{u}) = E - D ,
   \qquad
   \partial_t h + \nabla\cdot(h\mathbf{u}) = \beta\,\frac{E - D}{1 - p} ,
   \qquad
   \partial_t z_b = -\beta\,\frac{E - D}{1 - p} ,

.. math::

   E = \begin{cases}
       \phi_E\,(\theta - \theta_c)\,|\mathbf{u}|\,d^{-0.2}/h & \theta > \theta_c \\
       0 & \theta \le \theta_c
       \end{cases} ,
   \qquad
   \theta = \frac{u_*^2}{s\,g\,d} ,
   \qquad
   u_*^2 = \frac{g\,n^2\,|\mathbf{u}|^2}{h^{1/3}} ,

.. math::

   D = \omega\,(1 - C_a)^m\,C_a ,
   \qquad
   C_a = \min(2c,\ 1 - p) .

The transport is Simpson and Castelltort (2006), Eq. 4; the mass and bed
terms are their Eqs. 1 and 5. The erosion is the Shields excess of
Benkhaldoun et al. (2012), Eq. 7; the deposition with hindered settling is
Simpson and Castelltort (2006), Eq. 10, written with
:math:`\alpha_c = \min(2, (1 - p)/c)`. With :math:`m = 0` it is the
deposition of Peng et al. (2026).

.. list-table:: Symbols
   :header-rows: 1
   :widths: 18 18 64

   * - Symbol
     - Unit
     - Meaning
   * - :math:`hc`
     - m
     - Sediment in the water of a cell, volume per unit area.
   * - :math:`c`
     - none
     - Volumetric concentration, :math:`hc / h` where the cell holds water.
   * - :math:`h`, :math:`\mathbf{u}`
     - m, m/s
     - Depth and velocity of the water.
   * - :math:`z_b`
     - m
     - Bed elevation.
   * - :math:`E`, :math:`D`
     - m/s
     - Erosion and deposition, volume of sediment per unit area and time.
   * - :math:`\beta`
     - none
     - 1 with ``flume.sediment.bed_change = 1``, 0 without.
   * - :math:`p`
     - none
     - Porosity of the bed (``flume.sediment.porosity``).
   * - :math:`\phi_E`
     - m\ :sup:`1.2`
     - Erosion coefficient (``flume.sediment.erosion_coefficient``),
       times the factor of the burn severity class of the cell
       (``flume.sediment.burn_erosion_factors``).
   * - :math:`\theta`, :math:`\theta_c`
     - none
     - Shields parameter, and its critical value
       (``flume.sediment.critical_shields``).
   * - :math:`d`
     - m
     - Grain diameter (``flume.sediment.grain_diameter``).
   * - :math:`s`
     - none
     - Submerged specific gravity :math:`\rho_s/\rho_w - 1`
       (``flume.sediment.relative_density``).
   * - :math:`u_*`
     - m/s
     - Friction velocity, from the Manning coefficient :math:`n` of the cell
       (:ref:`sec:Friction`).
   * - :math:`\omega`
     - m/s
     - Settling velocity (``flume.sediment.settling_velocity``).
   * - :math:`m`
     - none
     - Exponent of hindered settling (``flume.sediment.hindered_exponent``).
   * - :math:`C_a`
     - none
     - Concentration near the bed.

**Why the Manning friction velocity.** The papers take :math:`u_*` from a
Darcy factor that Benkhaldoun et al. (2012) do not give. FLUME takes it from
the bed shear of its own friction, :math:`\tau_b = \rho_w g n^2
|\mathbf{u}|^2 / h^{1/3}`, so the erosion and the friction see one stress.
Erosion above 0 needs Manning friction.

**What the bed change does to the water.** A deposit of volume :math:`X`
per area takes :math:`X/(1 - p)` from the depth, the sediment and the water
in its pores, and raises the bed by as much; erosion does the reverse. The
surface does not move in the exchange.

**What is left out.** The momentum has no term for the density of the
mixture or for the momentum the exchange carries (Simpson and Castelltort
2006, Eqs. 6 and 7): the discharge is held through the exchange. The settling velocity, the porosity and the erosion
coefficient are inputs; FLUME holds no formula for them.

Discretization
--------------

**Transport.** In each stage the sediment crosses a face with the mass flux
of the water on that face, after the outflow limit, times the concentration
of the cell the water leaves (Simpson and Castelltort 2006, Eq. 36):

.. math::

   F^{c}_{f} = F^{h}_{f}\, c_{\mathrm{up}} ,
   \qquad
   (hc)_i \leftarrow (hc)_i - \frac{\Delta t}{\Delta x}\sum_f \pm F^{c}_f .

So a uniform concentration stays uniform, and a cell never gives more
sediment than it holds. Water that enters across a side of the domain
carries none. At second order the concentration of the upwind cell is not
reconstructed: the transport is first order in space. The two stages are
averaged as the water is.

**Exchange.** Once per step, after the other sources, each cell with a
depth above ``flume.dry_depth`` exchanges sediment with the bed, with its
discharge held. At a given depth the entrainment :math:`E` is held, and
:math:`hc` follows :math:`\partial_t (hc) = E - D(hc)`. Above the cap,
:math:`2c > 1 - p`, the deposition :math:`\omega p^m (1 - p)` does not
depend on :math:`hc`, and :math:`hc` moves on a straight line until
:math:`2c = 1 - p`. Below the cap :math:`D = k\,hc` with
:math:`k = 2\omega(1 - 2c)^m/h`, taken where :math:`hc` enters that branch
and held, and :math:`hc` moves exactly along :math:`\partial_t (hc) = E -
k\,hc`:

.. math::

   (hc)^{n+1} = (hc)^n + \left(\frac{E}{k} - (hc)^n\right)
                \left(1 - e^{-k\Delta t}\right) ,
   \qquad
   (hc)^{n+1} = (hc)^n + E\,\Delta t \quad (k = 0) .

The update keeps :math:`hc \ge 0`, never steps past the equilibrium, and
needs no bound on the step. It is exact for :math:`m = 0` (unless :math:`E`
lifts :math:`c` above the cap), and first order in the step for
:math:`m > 0`.

*With the bed held* the depth does not change and the update is applied
once. The water then keeps no more sediment than :math:`(1 - p)\,h`: an
entrainment above the largest deposition would otherwise raise :math:`c`
without bound.

*With the bed changing* the depth gains :math:`X/(1 - p)`, and at a given
discharge :math:`E` goes as :math:`h^{-13/3}`: in a thin fast sheet it falls
many times over within a step. The step is cut into sub-steps in each of
which the depth changes by about 1 % at most (up to 1000), and :math:`E` and
the deposition are taken at the depth and concentration of the middle of
each, from a predictor at its start: second order in the sub-step. ``Tests/Sediment/inputs_sheet`` checks this against
an accurate integration; holding :math:`E` for the step misses its depth by
21 %.

The net exchange :math:`X = (hc)^{n+1} - (hc)^n` gives
:math:`\Delta z_b = -X/(1 - p)` and, with bed change, :math:`\Delta h =
X/(1 - p)`; a deposit is limited so that the depth stays at 0 or above (at
the limit it is set to 0), and a cell a deposit dries loses its discharge,
as any dry cell does. The discharge is otherwise held, so the velocity
changes with the depth: erosion slows the flow and deposition speeds it,
the clear-water limit of Simpson and Castelltort (2006), Eq. 7. The bed is
stored as the bed of the start plus the field ``bed_change``, so a restart
rebuilds it to the bit.

**Dry cells.** A cell at or below ``flume.dry_depth`` neither erodes nor
settles: its sediment moves on with its water, so a uniform concentration
stays uniform at a wet-dry front. Sediment above :math:`(1 - p)\,h`, all of
it once the cell is empty, is laid on the bed. This deposit raises the bed
without taking its pores from the depth, which is already at most
``flume.dry_depth``: the surface of such a cell rises by at most about
that depth.

**Water without sediment.** Rain and inflows inside the domain bring clear
water. Infiltration, evaporation and the canopy take water and leave its
sediment, so the concentration rises; once the cell is at or below
``flume.dry_depth`` the sediment it cannot hold is laid on the bed.

Output
------

The plotfiles add ``concentration`` (:math:`c`; 0 where the cell holds no
water) and ``bed_change`` (m, the net deposit since the start; below 0 where
the bed was eroded). It is the bed change whether or not
``flume.sediment.bed_change`` lets it move the bed. With
``flume.log_int`` above 0, ``sediment_balance.txt`` holds, per line, the
step, the time, the sediment in the water, the net sediment from the bed
into the water, the sediment that left across the sides of the domain
(m\ :sup:`3`), and the residual

.. math::

   R = V_s - V_{s,0} - V_{\mathrm{bed}} + V_{\mathrm{out}} ,

which is 0 to round-off. With bed change the water balance
(:doc:`WaterBalance`) has the column ``sediment_exchange``: the water the
exchange added to the depth.

Limits
------

- One class of sediment. No bed load formula, no armouring, no layers.
- Clear-water momentum: no density or exchange terms in the momentum.
- Not with culverts, pumps, storm-drain inlets, a drainage network or
  sub-grid channels: the water they move would leave its sediment behind.
- With bed change, not with weirs, bridges, buildings, gauges with critical
  levels, ``normal_depth`` or ``rating_curve`` segments, an air pressure or
  ERF's terrain: these keep the bed of the start.
- Erosion is a power of the velocity over a depth; in thin fast films it is
  large. :ref:`sec:CaoDamBreak` shows the coupled system on the case of Cao
  et al. (2004).
- With the bed changing, uniform flow is unstable to short ripples of the
  bed from just below a Froude number of 1 upward (antidunes), fastest near
  1, as the coupled equations are; only the numerical diffusion of the
  scheme limits their growth. In single precision the round-off can seed
  them (``Tests/Sediment/inputs_equilibrium`` runs at a Froude number of
  0.65).
- Burn severity raises erosion in two ways: its Manning factor scales
  :math:`n` and so :math:`\theta`, and ``flume.sediment.burn_erosion_factors``
  scales :math:`\phi_E`.
