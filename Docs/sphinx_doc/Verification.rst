Verification
============

Each case below is a CTest regression test that compares a run with a closed
form. The numbers are what the runs give in double precision; the tests bound
them slightly above. :doc:`TestCatalog` lists every test.

The pages that follow this one compare FLUME with another solver and with
measurements: :doc:`EATest4Example`, :doc:`UrbanRainLabExample`,
:doc:`ManholeExample`, :doc:`BrooklynExample`, :doc:`MontecitoExample`,
:doc:`BearCreekExample` and :doc:`NorthClearCreekExample`.

Lake at rest
------------

A level surface over a rough bed (a plane moved by up to 0.5 m in every
cell), between walls, for 50 steps (``Tests/LakeAtRest``). Depth and
discharges stay at their initial values within 16 machine epsilons of the
surface elevation, at both orders, with dry islands, with a dry depth of
0.05 m, with outflow segments, with Manning friction, and over raster
buildings. Without the bed-slope term of the hydrostatic reconstruction the
discharges reach 1 m\ :sup:`2`/s.

Dam break
---------

Still water 2 m deep on one side of a dam, on a flat bed, 400 cells of
0.25 m, compared at 5 s with the exact solutions of Delestre et al. (2013,
sections 4.1.1 and 4.1.2) (``Tests/DamBreak``).

**Wet bed** (1 m on the low side). The solution is a rarefaction, a constant
state :math:`(h_m, u_m)` and a shock of speed :math:`S`:

.. math::

   u_m = 2\,(c_1 - c_m) = (h_m - h_0)\sqrt{\frac{g\,(h_m + h_0)}{2\,h_m h_0}} ,
   \qquad S = \frac{h_m u_m}{h_m - h_0} ,

with :math:`h_1`, :math:`h_0` the deep and shallow depths. Here
:math:`h_m` = 1.4538 m, :math:`u_m` = 1.3058 m/s, :math:`S` = 4.1831 m/s.

**Dry bed.** Ritter's solution; the front has run 44.3 m at 5 s.

.. list-table:: Dam break: L1 errors
   :header-rows: 1
   :widths: 40 15 15 15 15

   * - Case
     - Depth, order 1
     - Discharge, order 1
     - Depth, order 2
     - Discharge, order 2
   * - Wet bed
     - 0.80 %
     - 1.59 %
     - 0.24 %
     - 0.50 %
   * - Dry bed
     - 0.46 %
     - 0.39 %
     - 0.13 %
     - 0.12 %
   * - Dry bed, outflow side, 9 s
     - 0.45 %
     - 0.30 %
     - 0.10 %
     - 0.07 %
   * - Wet bed, outflow side, 10 s
     - 0.67 %
     - 1.21 %
     - 0.20 %
     - 0.32 %

On the wet bed the constant state is within 0.19 % (order 1) and 0.03 %
(order 2), and the shock within 0.2 and 0.1 cell of its place. Mass is
conserved to 16 machine epsilons. On the dry bed no depth is negative and no
water lies beyond the exact front; the thin front of the first-order run
lags the exact one, the depth passing 1 mm about 7 m behind it.

The first step of the dry-bed run has a closed form, which pins the dry-bed
wave speeds: with ``flume.cfl`` = 0.5 the first dry cell ends 1/3 m deep and
the last wet cell 5/3 m deep, within 64 machine epsilons.

With the outflow side the dry-bed front leaves supercritical and Ritter's
solution still holds. On the wet bed the flow behind the shock is
subcritical, and the wave the side sends back (:doc:`theory/Boundaries`)
leaves the constant state 0.17 % low in depth and 0.28 % high in velocity at
first order, 0.68 % and 1.97 % at second order.

Thacker's solutions in a bowl
-----------------------------

Water in a paraboloid bowl (:math:`h_0` = 0.1 m, :math:`a` = 1 m) with a
shoreline moving over the dry bed, compared with the solutions of Delestre
et al. (2013, section 4.2.2) (``Tests/Bowl``). With :math:`X`, :math:`Y`
measured from the centre and :math:`z = -h_0 (1 - r^2 / a^2)`:

**Planar** (a plane surface that turns about the axis; :math:`\eta` = 0.5 m,
period 4.4857 s):

.. math::

   h = \max\left(\frac{\eta h_0}{a^2}\left(2 X \cos\omega t
       + 2 Y \sin\omega t - \eta\right) - z,\; 0\right) , \qquad
   (u, v) = \eta\,\omega\,(-\sin\omega t,\; \cos\omega t) , \qquad
   \omega = \frac{\sqrt{2 g h_0}}{a} .

**Radial** (a paraboloid surface that rises and falls; :math:`r_0` = 0.8 m,
period 2.2429 s), with :math:`A = (a^2 - r_0^2) / (a^2 + r_0^2)` and
:math:`D = 1 - A \cos\omega t`:

.. math::

   h = \max\left(h_0\left[\frac{\sqrt{1 - A^2}}{D} - 1
       - \frac{r^2}{a^2}\left(\frac{1 - A^2}{D^2} - 1\right)\right] - z,\; 0\right) ,
   \qquad
   (u, v) = \frac{\omega A \sin\omega t}{2 D}\,(X, Y) , \qquad
   \omega = \frac{\sqrt{8 g h_0}}{a} .

.. list-table:: Thacker's solutions: L1 errors over the wet cells, relative
                to the mean initial depth (and :math:`\sqrt{g h_0}`)
   :header-rows: 1
   :widths: 30 14 14 14 14 14

   * - Run
     - Cells
     - Depth, order 1
     - Discharge, order 1
     - Depth, order 2
     - Discharge, order 2
   * - Planar, half a period
     - 100 x 100
     - 13.5 %
     - 19.7 %
     - 1.71 %
     - 2.12 %
   * - Planar, half a period
     - 200 x 200
     - 7.3 %
     - 10.8 %
     - 0.61 %
     - 0.71 %
   * - Planar, three periods
     - 100 x 100
     - 56.5 %
     - 76.8 %
     - 3.67 %
     - 5.56 %
   * - Radial, half a period
     - 100 x 100
     - 4.2 %
     - 2.8 %
     - 1.02 %
     - 0.71 %
   * - Radial, half a period
     - 200 x 200
     - 2.2 %
     - 1.8 %
     - 0.29 %
     - 0.20 %
   * - Radial, three periods
     - 100 x 100
     - 20.7 %
     - 4.5 %
     - 3.80 %
     - 1.54 %

The first-order scheme damps the motion; its error halves with the cell
size. At second order the error falls by 2.8 (planar) and 3.5 (radial) when
the cell size is halved, rates of 1.5 and 1.8. In every run no depth is
negative and mass is conserved to 64 machine epsilons.

Simple wave: rate of convergence
--------------------------------

One sine wave of 0.1 m on water 1 m deep over a flat bed, 10 m long and
periodic, in water moving at (0.5, -0.3) m/s, compared at 1 s with the exact
solution (``Tests/Wave``). The depth at :math:`x` at time :math:`t` is the
initial depth at :math:`x_0`, where

.. math::

   x_0 + \bigl(u_0 + 3 c(x_0) - 2 c_H\bigr)\, t = x , \qquad
   c_H = \sqrt{g H} .

The solution is smooth until 3.2 s.

.. list-table:: Simple wave: mean error, relative to the amplitude
   :header-rows: 1
   :widths: 40 15 15 15 15

   * - Run
     - Cells along
     - Steps
     - Depth
     - Discharge
   * - Order 1, x
     - 100
     - 154
     - 0.0353
     - 0.0408
   * - Order 2, x
     - 100
     - 154
     - 0.00350
     - 0.00413
   * - Order 2, x
     - 200
     - 307
     - 0.00094
     - 0.00111
   * - Order 2, x
     - 400
     - 614
     - 0.00025
     - 0.00030
   * - Order 2, y
     - 100
     - 142
     - 0.00271
     - 0.00252
   * - Order 2, y
     - 200
     - 283
     - 0.00073
     - 0.00068
   * - Order 2, x, cells 250 m wide
     - 100
     - 82
     - 0.00364
     - 0.00428

The second-order error falls by 3.7 each time the cell size is halved, a
rate of 1.9; the minmod limiter keeps it below 2. The first-order run is ten
times further from the solution on the same cells.

Uniform flow with friction
--------------------------

Water 1 m deep starts at rest in an endless channel that falls by 1 mm per
metre, with :math:`n` = 0.03 s/m\ :sup:`1/3` (``Tests/Friction``). The depth
stays 1 m and the discharge follows

.. math::

   q(t) = q_n \tanh\left(\frac{t}{T_r}\right) , \qquad
   q_n = \frac{h^{5/3} S^{1/2}}{n} , \qquad T_r = \frac{q_n}{g h S} ,

with :math:`q_n` = 1.05409 m\ :sup:`2`/s and :math:`T_r` = 107.451 s.

.. list-table:: Friction channel: largest relative error of the discharge
   :header-rows: 1
   :widths: 60 20 20

   * - Run
     - Order 1
     - Order 2
   * - Transient, 100 s
     - 5.64e-4
     - 1.66e-4
   * - Transient, 100 s, half the step
     -
     - 8.31e-5
   * - Steady, 1500 s
     - 2.50e-4
     - 1.2e-13
   * - Thin film: 1 mm on a slope of 0.1, :math:`n` = 0.05, 10 s
     -
     - 1.1e-9
   * - Manning map, one coefficient per row (0.02 to 0.06)
     - 5.63e-4
     - 1.91e-4

The steady error at first order is the bias of the first-order bed-slope
term, :math:`1 - \sqrt{1 - S \Delta x / (2 h)}` = 2.50031e-4
(:ref:`sec:Friction`). The transient error halves with the step: friction is
first order in time. In the thin film the friction time is 0.0645 s and the
step about 2 s; an explicit friction term would reverse the discharge.

Rain on a plane: kinematic wave
-------------------------------

Rain of :math:`i` = 50 mm/h on a dry, impermeable plane 100 m long, falling
at :math:`S_0` = 0.01 to an outflow side, with :math:`n` = 0.01
s/m\ :sup:`1/3` (``Tests/Rain/inputs_plane``). With
:math:`\alpha = S_0^{1/2} / n` the kinematic-wave solution is

.. math::

   h(x, t) = \begin{cases} i\, t, & t < t_x \\
             (i\, x / \alpha)^{3/5}, & t \ge t_x \end{cases}
   \qquad
   q = \alpha\, h^{5/3} , \qquad
   t_x = \left(\frac{x}{\alpha\, i^{2/3}}\right)^{3/5} .

The plane reaches equilibrium at 349 s, with 4.8 mm at the outlet and a
Froude number of 1.3.

.. list-table:: Kinematic wave: largest error to 900 s
   :header-rows: 1
   :widths: 40 30 30

   * - Order, cell, CFL
     - Depth, L1
     - Outlet discharge
   * - 1, 0.2 m, 0.5
     - 10.2 %
     - 11.1 %
   * - **1, 0.1 m, 0.5 (test)**
     - **5.5 %**
     - **5.7 %**
   * - 2, 0.2 m, 0.5
     - 0.52 %
     - 1.8 %
   * - **2, 0.1 m, 0.5 (test)**
     - **0.52 %**
     - **0.61 %**
   * - 2, 0.1 m, 0.125
     - 0.52 %
     - 0.61 %
   * - 2, 0.05 m, 0.5
     - 0.52 % (at 900 s)
     -

At order 1 the error falls with the cell size and is largest at the upstream
end, where the film is thinner than the bed step of a cell
(:ref:`sec:HydrostaticReconstruction`). At order 2 the depth error is the
same on all three cell sizes and at every CFL number: it is the difference
between the shallow-water equations and the kinematic wave, which leaves out
the pressure and the inertia of the film, not an error of the scheme. With
friction and rain split from the stages (``flume.sources_in_stages = 0``)
the order-2 errors were 1.2 % and 3.0 % at CFL 0.5 and 0.22 % and 1.3 % at
CFL 0.125: a friction error that halves with the step offset part of that
difference. The test ``rain_plane_kinematic_wave_order2_split`` pins the
split scheme at CFL 0.5. At order 1 the outlet discharge at equilibrium equals
:math:`i L` to round-off.

A coarser set-up (1 m cells, :math:`n` = 0.03) is outside what the scheme
resolves: the bed falls by more than the film depth per cell (depth error
27 % at equilibrium) and the outflow is subcritical.

.. _sec:SteepPlanes:

Rain on steep planes
--------------------

The same kinematic-wave solution, on slopes where flash floods and
post-fire runoff start (``Tests/SteepSlopes``). Rain of :math:`i` = 100 mm/h
falls for 600 s on a dry, impermeable plane 100 m long, at 30, 45 or 60 %,
with :math:`n` = 0.06 s/m\ :sup:`1/3`. At 45 % it reaches equilibrium at
247 s, with 6.9 mm of water at the outlet and a Froude number of 1.6. The
checks compare the water stored on the plane at every step with the
closed form of the kinematic wave. The rain is exact, so the outflow
(shown in the figure) has the same error with the sign changed. Per metre
of width, with :math:`x_c = \min(L, \alpha i^{2/3} t^{5/3})`:

.. math::

   V(t) = \left(\frac{i}{\alpha}\right)^{3/5}\frac{x_c^{8/5}}{8/5}
          + i\,t\,(L - x_c) ,
   \qquad
   Q(t) = \tfrac{3}{8}\,\alpha\, i^{5/3}\, t^{8/3} \quad (t \le t_e) .

**What is measured.** The largest storage error is
:math:`\max_t |V_{\rm FLUME}(t) - V(t)|` over the storage at equilibrium.

.. list-table:: Largest storage error, 45 %
   :header-rows: 1
   :widths: 40 12 12 12 12 12

   * - Scheme
     - 5 m
     - 2.5 m
     - 1.25 m
     - 0.625 m
     - 0.3125 m
   * - **Order 2 (test on 2.5 m)**
     - 1.21 %
     - **0.38 %**
     - 0.13 %
     - 0.06 %
     - 0.04 %
   * - Order 1
     - 72 %
     - 67 %
     - 63 %
     - 60 %
     - 56 %
   * - Order 1, ``flume.subcell_reconstruction = 1``
     - 3.85 %
     - 2.02 %
     - 1.14 %
     - 0.79 %
     - 0.82 %
   * - Order 2, ``flume.sources_in_stages = 0``
     -
     - 57 %
     -
     -
     -

.. figure:: figures/steep_slopes.png
   :width: 100%

   Left: the largest storage error at 30, 45 and 60 % against the cell
   size, at order 1, at order 1 with the subcell term and at order 2.
   Right: the outflow at 45 % on cells of 2.5 m against the kinematic
   wave.

**Order 2** converges. The error falls 3.2 and 2.9 times per halving of
the cell from 5 to 1.25 m, and the outflow at equilibrium is :math:`iL` to
:math:`1.3 \times 10^{-7}`. At 30 and 60 % the errors are 0.32 and 0.43 % on
2.5 m. Below 1.25 m the error falls more slowly, for two reasons. The
kinematic wave is not the exact solution: a steady shallow-water solution,
computed in review, stores 0.02 to 0.03 % more water, mostly because the
rain lands with no momentum. And the largest error then comes near
:math:`t_e`, where it depends on the time step (0.043 % at CFL 0.5 and
0.031 % at CFL 0.25, on 0.3125 m). Two planes with a break in slope (30 % above 60 %, and the reverse)
store within 0.6 % of the equilibrium. The break is where the
reconstruction falls back to its step form.

**Order 1** (without the subcell term) does not converge on cells of 5 to
0.3 m. Across a cell the bed falls by :math:`S \Delta x` (1.1 m at 45 % on
2.5 m), far more than the depth (7 mm). The bed-slope term is then
:math:`g h^2 / (2 \Delta x)`, which holds no slope (:ref:`sec:Friction`,
Limitations).

- The runs at 30, 45 and 60 % are the same to the last bit, in depth and
  discharges. On cells of 2.5 m this holds for any slope from 0.48 to
  100 %.
- The film stores 38 to 87 % too much water, and the outlet speed is 70 to
  93 % low.
- The error falls by 6 to 7 % per halving of the cell. On 2 cm cells the
  plane at 30 % still stores 16 % too much.

**Order 1 with the subcell term** (``flume.subcell_reconstruction = 1``,
:ref:`sec:SubcellReconstruction`) drives the film with its slope. On
2.5 m it stores 2.05, 2.02 and 2.00 % too much at 30, 45 and 60 %, and
the outlet speed is 0.32 to 0.43 % high. From 5 to 1.25 m the error falls
1.91 and 1.77 times per halving at 45 %, close to the factor 2 of a
first-order scheme. On finer cells it stops falling: 0.79 and 0.82 % at 45 % on
0.625 and 0.3125 m, and at 30 % it grows from 0.95 to 1.17 %. There the
bed drop over a cell nears the depth, where the subcell term is half of
what it should be (Limitations). The runs take 382 to 406 steps on
2.5 m, against 284 at order 1 without the term and 383 to 407 at
order 2.

**Friction after the stages.** With ``flume.sources_in_stages = 0`` the film
runs off too fast. It stores 57 % too little, and the outflow overshoots
:math:`iL` by 22 %. This error depends on the time step as well as the
cell: at CFL 0.25 the film stores 70 % too little.

**Still water.** In a paraboloid bowl with a slope of 87 % at the
shore, still water stays at rest at both orders, and at order 1 with the
subcell term: discharges below
:math:`10^{-12}` m\ :sup:`2`/s after 50 steps.

The tests pin both known errors, the accuracy of order 2 and that of
order 1 with the subcell term, so a change to the scheme shows in them
(:doc:`TestCatalog`, Steep slopes).

Rain volume
-----------

Rain on a closed, flat, dry domain (``Tests/Rain/inputs_flat``): every cell
holds the rain fallen by the plotfile's time, equal to the last bit in
double precision, for a constant rate and for step and linear hyetographs.
On 1 m of still water, rain of 0.36 mm/h (1.6e-8 m per step) is kept in
single precision by the compensated sum. In a closed basin with moving
water the volume grows by the rain fallen (8.9e-13 of an added 6.4e-3).

Rain that varies in space (``Tests/RainField/inputs_flat``, 24 by 16 cells
of 2 m in 6 boxes), against a reference computed from the files:

.. list-table::
   :header-rows: 1
   :widths: 64 36

   * - Case
     - Largest difference
   * - Every cell, one step, grids of 3.7 by 2.9 m, linear in time
     - 9.9e-16 of the largest depth
   * - Every cell, one step, grid of 1.3 m
     - 4.3e-16
   * - Every cell, 1 m grid on solver edges, NODATA ring outside
     - 17 eps
   * - Water to 1200 s, three grids, step and linear
     - 7.1e-16 of the water (3 eps)
   * - Moving cell at rest, every cell
     - 5.8e-16
   * - Moving cell, 29 m in one step (20 sub-intervals)
     - 1.1e-13 (1.3e-2 with one)
   * - Moving cell leaving the domain, water to 1200 s
     - 1.4e-16

.. _sec:VerifyInfiltration:

Infiltration
------------

Closed, flat domains where every cell is the same, against the closed forms
of :ref:`sec:Infiltration` (``Tests/Infiltration``). Soil parameters from
Rossman and Huber (2016, Table 4-7).

.. list-table::
   :header-rows: 1
   :widths: 64 36

   * - Case
     - Largest difference
   * - Green-Ampt, 0.5 m ponded on silt loam, 6 h, 4506 steps
     - 2.9e-11 m (a time shift of 3.7e-6 s)
   * - Green-Ampt, 36 mm/h on dry sandy loam, 2 h
     - 7.6e-17 m
   * - Curve number 75, 36 mm/h, 2 h (72 mm, loss 50.30 mm)
     - 1.4e-17 m
   * - Curve number 65.31 with :math:`\lambda = 0.05`
     - 1.4e-17 m
   * - Curve-number map with flow and buildings, per cell
     - 3.5e-18 m

The ponded case differs only by a shift in time: the first step takes the
ponded water as rain and saturates the surface after
:math:`K_s M \Delta t^2/h^2 \approx 7.5 \times 10^{-6}` s, where exact
ponding takes half that, so :math:`F` lags by
:math:`K_s M \Delta t^2/(2h^2) \approx 3.7 \times 10^{-6}` s; from there
the integrated equation is exact. In every case with a closed form, the
depth plus the infiltrated depth of each cell is the water it got to 4
machine epsilons, also over the 279217 steps of a curve-number run on 2 cm
cells. On a sloped, walled
domain with a hyetograph, a conductivity map and buildings (second order, 3
ranks), the water on the surface plus the infiltrated water equals the rain
to :math:`5.7 \times 10^{-14}` of 28.8 m\ :sup:`3` per m\ :sup:`2` of cell.

.. _sec:VerifyInterception:

Canopy interception
-------------------

The store of every cell is checked against :math:`\min(P, C)` of
:ref:`sec:Interception`, with :math:`P` computed from the time of each
plotfile (``Tests/Interception``).

.. list-table::
   :header-rows: 1
   :widths: 64 36

   * - Case
     - Largest difference
   * - 36 mm/h for 1 h, :math:`C = 2` mm: full at 200 s, 34 mm on the ground
     - 0 (store); 0.8 epsilons of 36 mm (each cell's water)
   * - :math:`C = 50` mm: all 36 mm held, the ground dry
     - 0
   * - :math:`C = 0`: every store exactly 0
     - 0
   * - A pond of 0.5 m on 2 cm cells, 132934 steps, the store full after
       about 88600
     - 0 (0.8 epsilons of the rain in single precision)
   * - A map of eight capacities with flow, a storm of 18 mm, 4 ranks
     - 0.6 epsilons of the store, per cell
   * - Curve number 75 under :math:`C = 2` mm: the loss of 34 mm of
       throughfall, 31.14 mm
     - 0 (loss); 0.9 epsilons of 36 mm (each cell's water)

In double precision the store is exact in these runs: the rain of a step is
the difference of two values of the integral :math:`I`, so the sum
telescopes. The compensated sum matters in single precision, where the
many-step case fails without it. In the first case the log holds
230.4 m\ :sup:`3` of rain, 12.8 m\ :sup:`3` intercepted and
217.6 m\ :sup:`3` stored, to :math:`10^{-14}`. On the map the 1200 cells
with a capacity from 0.5 to 17.5 mm end full, the 200 with none hold
exactly 0, and the water on the surface plus the stores is the rain to
:math:`2 \times 10^{-14}` of 28.8 m\ :sup:`3`. A restart from a checkpoint
taken while the stores fill gives every plotfile of the run without a break
to the last bit.

.. _sec:VerifyEvaporation:

Evaporation
-----------

Closed, flat domains where every cell is the same, against the closed forms
of :ref:`sec:Evaporation`, with the integral of the rate computed from the
time of each plotfile (``Tests/Evaporation``).

.. list-table::
   :header-rows: 1
   :widths: 64 36

   * - Case
     - Largest difference
   * - A pond of 2 mm at 7.2 mm/h: dry at 1000 s, 2 mm lost at 1500 s
     - 0.2 epsilons of 2 mm; the loss is 2 mm to the last bit
   * - A pond of 20 mm moving at (0.5, 0.25) m/s, periodic: 3 mm lost, the
       velocity kept
     - 0.4 epsilons of 20 mm
   * - Dry for 600 s, then 36 mm/h, 3.6 mm/h of evaporation: 3 mm lost at
       1 h
     - 1.0 epsilon of 30 mm
   * - 1.8 mm/h for 600 s, then 36 mm/h, 3.6 mm/h of evaporation: 3.3 mm
       lost at 1 h
     - 1.3 epsilons of 30.3 mm
   * - A table of five entries over 5 h, held and linear: 9 mm lost
     - 0.4 epsilons of 20 mm
   * - A pond of 0.5 m on 2 cm cells, 265608 steps: 1.2 mm lost
     - 0.2 epsilons of 0.5 m

In the many-step case each step asks for :math:`9 \times 10^{-9}` of the
depth; without the demand carried from step to step the loss leaves the
bound, in both precisions. With a canopy of 2 mm, curve number 75 and
1.8 mm/h of evaporation under 36 mm/h for 1 h, the log holds one column per
loss: 230.4 m\ :sup:`3` of rain, 12.8 m\ :sup:`3` intercepted,
199.276 m\ :sup:`3` infiltrated (the curve-number loss of the 34 mm of
throughfall), 5.115 m\ :sup:`3` evaporated and 13.209 m\ :sup:`3` stored,
with a residual of :math:`8 \times 10^{-14}` m\ :sup:`3`. The evaporated
volume depends on the steps, since the ground is wet only from 2113 s: it
is 5.1139 m\ :sup:`3` in the limit of short steps, and the run is within
:math:`2 \times 10^{-4}` of that (the test allows :math:`10^{-3}`). The two
cases with rain have a step that ends at 600 s, when the rain starts or
rises; with steps of 7 s that do not, the late-rain case loses 19.232
m\ :sup:`3` and not 19.2 (:ref:`sec:Evaporation`). On the sloped domain of
the interception map with 20 mm/h of evaporation the evaporated volume is
6.840, 6.861 and 6.873 m\ :sup:`3` at CFL numbers of 0.5, 0.25 and 0.1:
first order in the step. A restart gives every plotfile of the run without
a break to the last bit.

.. _sec:VerifySurge:

Wind and air pressure
---------------------

The wind stress and the pressure gradient of :ref:`sec:Surge` against closed
forms (``Tests/Surge``). The drag coefficients of these tests are round
numbers, not taken from a publication.

.. list-table::
   :header-rows: 1
   :widths: 64 36

   * - Case
     - Largest difference
   * - Still water with a shore under a pressure gradient in x and y, the
       surface 0.5 m higher at one side than at the other, 200 steps; also
       with a stage segment and with a periodic direction
     - Depth :math:`2.3 \times 10^{-16}` m, discharge below
       :math:`4 \times 10^{-15}` m\ :sup:`2`/s, both orders; the stage
       segment passes :math:`2.9 \times 10^{-13}` of 848 m\ :sup:`3`
   * - Wind of 20 m/s against Manning friction, periodic channel 2 m deep:
       the discharge of the balance, 0.748 m\ :sup:`2`/s
     - :math:`1.4 \times 10^{-13}` of it, both orders
   * - A pressure that falls by 1 Pa/m against friction: the Manning
       discharge on the slope :math:`1/(\rho_w g)`
     - :math:`9.6 \times 10^{-5}` at first order,
       :math:`6.7 \times 10^{-14}` at second
   * - Wind and pressure against friction, :math:`g = 3.7`
       m/s\ :sup:`2`, air of 1.3 and water of 1025 kg/m\ :sup:`3`
     - :math:`1.3 \times 10^{-12}`
   * - A wind that turns, from a table, no friction: the discharge is the
       integral of the stress
     - Below :math:`10^{-15}`, held and linear
   * - Wind and a pressure gradient that changes sign, from a table, held
       and linear
     - :math:`3 \times 10^{-6}` at first order,
       :math:`5 \times 10^{-14}` at second
   * - Wind setup between walls, 1600 m of water 2 m deep, 20 m/s: the
       surface :math:`h^2 = C + 2 \tau x / g`, a rise of 7.99 cm
     - 0.09 % of the rise at first order, 0.08 % at second
   * - Still water with a shore under a low from a pressure grid, the
       surface 0.68 m lower at the centre than at the corners, 200 steps
     - Depth :math:`8.4 \times 10^{-16}` m, discharge below
       :math:`2 \times 10^{-16}` m\ :sup:`2`/s, both orders
   * - The pressure gradient above as a grid of 10 m cells offset from the
       solver's 2 m cells; also under a pressure that rises and falls in
       time
     - Depth :math:`9.0 \times 10^{-16}` m, discharge below
       :math:`2.5 \times 10^{-15}` m\ :sup:`2`/s, both orders, held and
       linear
   * - A wind grid that varies across a periodic channel against friction,
       from 4.5 to 19.5 m/s: each row holds its own balance, up to 0.73
       m\ :sup:`2`/s
     - :math:`5.6 \times 10^{-12}` of the largest, both orders
   * - Three frames of a wind grid that varies in y, no friction: each row
       gains the integral of its own stress
     - Below :math:`10^{-15}`, held and linear
   * - A plane of pressure whose gradient swings in time, as grids and as a
       table, water sloshing between walls
     - :math:`1.3 \times 10^{-14}` of the largest discharge, held and
       linear
   * - Both grids: a wind of 12 m/s along x and a pressure that tilts the
       surface by 0.8 m across the rows, against friction
     - :math:`4.8 \times 10^{-12}` of the largest discharge, both orders

The first-order difference of the pressure case is that of the bed-slope
term of the first-order scheme on a plane; a bed of the same slope gives the
same; the first-order difference of the table case is the same term. In
the setup case the stress rises over 3612 s, five periods of the longest
wave between the walls (722.5 s). A rise over 5.5 periods leaves a wave of
2 % of the rise, which the friction damps slowly at second order. A restart from
a checkpoint gives every plotfile of a run with wind and pressure from a
table, or from grids, to the last bit.

.. _sec:VerifyDrains:

Storm-drain inlets
------------------

The inlets of :ref:`sec:Drains` (``Tests/Drains``) are checked against the
exact solution of :math:`dh/dt = -\min(a h^{3/2}, b h^{1/2})`, which the
check evaluates through its inverse, the time to reach a depth. With level,
still water over an inlet in each of 4 cells of 100 m\ :sup:`2`
(:math:`P = 2` m, :math:`A = 0.5` m\ :sup:`2`), every cell holds that
solution at the time of each plotfile:

.. list-table::
   :header-rows: 1
   :widths: 64 36

   * - Case
     - Largest difference
   * - From 0.8 m: orifice to :math:`d^* = 0.4469` m at 30.4 s, then weir, to
       8.34 mm at 600 s
     - 0.8 epsilons of 0.8 m
   * - From 0.3 m, below :math:`d^*`: weir only, to 7.20 mm at 600 s
     - 1.0 epsilon of 0.3 m
   * - :math:`C_w = 1.5`, :math:`C_o = 0.6` (:math:`d^* = 0.4429` m)
     - 3.4 epsilons of 0.8 m
   * - Drained volume of the first case, 316.6641978 m\ :sup:`3`
     - 1e-15 relative

One inlet (:math:`P = 0.5` m, :math:`A = 0.05` m\ :sup:`2`) in a closed
basin of 256 m\ :sup:`2`, still water 0.3 m deep, drains 0.979 to 0.987
times the volume of the closed form for one cell of the basin's area over
20 min (0.976 to 0.984 at second order). The lumped form is an upper bound
while the inlet cell is the lowest point of the water, since the rate grows
with the depth; the check takes 0.95 as the lower bound, from the run. The run is the
same to the last bit on 3 ranks in 16 boxes, and after a restart from a
checkpoint on 2 ranks. A 1 mm film over an inlet of :math:`P = 100` m on a
1 m cell, which an explicit step at the weir rate would let take 13 mm,
keeps every depth at or above 0; the depth it drains in the first step is
that of the exact solution to 0.2 epsilons of 1 mm. In every plotfile of these runs the depth
plus the drained depth summed over the cells is that of the start to 8
epsilons; in the basin, where the water moves and every step rounds each
wet depth, to :math:`8 + \sqrt{n}` epsilons after :math:`n` steps (the
runs drift by 1 epsilon in double precision and 17 in single precision
over 6095 steps).

The approach-flow law is checked against the exact solution of
:math:`dh/dt = -c h^{p}`, through its inverse
:math:`t = (h_0^{q} - h^{q}) / (q c)`. Sixteen periodic cells of 25
m\ :sup:`2`, each with an inlet of 0.4 m\ :sup:`2` from a list file, hold
water 0.5 m deep that moves at (1.2, 0.5) m/s. The water stays level and
keeps its velocity, so every cell holds that solution at the time of each
plotfile, and its discharge is its depth times the velocity:

.. list-table::
   :header-rows: 1
   :widths: 64 36

   * - Case
     - Largest difference
   * - :math:`k = 0.302`, :math:`\alpha = -0.816`: to 69.43 mm at 60 s
     - 1.3 epsilons of 0.5 m
   * - :math:`k = 0.226`, :math:`\alpha = -0.5`: to 171.3 mm at 60 s
     - 2.9 epsilons of 0.5 m
   * - :math:`\alpha = 0`: to 123.1 mm at 60 s
     - 0.6 epsilons of 0.5 m
   * - To 120 s in 145 steps: every cell empty after :math:`t_e = 87.05` s,
       none before the closed form reaches the dry depth, no depth below 0
     - 1.6 epsilons of 0.5 m
   * - The same in 6492 steps (a CFL number of 0.011)
     - 11.6 epsilons of 0.5 m
   * - Still water, :math:`\alpha = -1`: to 64.05 mm at 60 s
     - 0.7 epsilons of 0.5 m
   * - Two lists with other :math:`k` and :math:`\alpha` in one run, first
       step: each cell the depth of its own inlet
     - 0.2 epsilons of 0.5 m
   * - Drained volume of the first case, 172.2272660 m\ :sup:`3`
     - 1e-12 relative (the bound of the check)

The checks take 64 epsilons: the powers of this closed form round more than
the square roots of the weir law, and the error grows with the number of
steps. In the run of 6492 steps a step lands in the last 0.04 s before
:math:`t_e`, where the closed form is at or below the dry depth; the step
takes that film and the cells end empty. With still water and the default exponent
no inlet takes water, and every depth stays that of the start to the last
bit. Two inlets of 0.2 m\ :sup:`2` in every cell give the plotfiles of the
first case to the last bit. One inlet of 0.2 m\ :sup:`2` in a closed basin
of 256 m\ :sup:`2`, in water 0.3 m deep that starts at (0.5, 0.2) m/s and
sloshes between the walls, drains 3.950 m\ :sup:`3` of 76.8 in 60 s (4.310
at second order), only from its cell; the run is the same to the last bit
on 3 ranks in 16 boxes with the inlet from a list file, and after a restart
on 2 ranks (the restart reads the list from a file with a byte-order mark
and line ends of CR and LF). This case has no closed form: 3.950 and 4.310
are the values of this grid at a CFL number of 0.5, and the first is kept
as a regression value. The weir and orifice law is as it
was: the basin above with ``type = weir_orifice`` given, with its inlet
from a list file, and with the inlet as two halves in one cell of a list
file, gives the same plotfiles to the last bit.

The approach-flow tests check the step against its own differential
equation. One published pair of numbers is checked: for their grate of
0.3375 m\ :sup:`2` in water 0.4 m deep, Xia et al. (2022, section 3.4)
give 0.1166 m\ :sup:`3`/s at 0.1 m/s and 0.1570 at 0.5 m/s; the rate of
the check script gives 0.1166 and 0.1567 (:math:`g = 9.81` m/s\ :sup:`2`),
and one step of FLUME with that grate at 0.5 m/s follows the closed form of
that rate to 64 epsilons. Otherwise the tests do not compare the law with
measurements: Annis et al.
(2026) calibrated it against street sensors, and Xia et al. (2022) against
laboratory runs.
The Brooklyn example (:doc:`BrooklynExample`) runs the law with the
coefficient of Annis et al. against two street sensors; its data are
downloaded, so it is not a test.

Water balance and flood maps
----------------------------

Every regression run that leaves a water-balance log has its residual
checked (:doc:`theory/WaterBalance`), and its residual is recomputed from
the columns. The largest change of the residual between two lines is 14.5
times :math:`\varepsilon n (V + M) + \varepsilon_d C` in double precision
(``rain_dry_start_discharge``) and 15.3 times in single precision
(``infiltration_green_ampt_rain``), against the bound of 64. The columns are pinned against closed forms
(``Tests/WaterBalance``):

.. list-table::
   :header-rows: 1
   :widths: 46 30 24

   * - Case
     - Closed form
     - Difference
   * - Rain on a closed basin, 36 mm/h for 600 s on 1536 m\ :sup:`2`
     - 9.216 m\ :sup:`3` rained and stored
     - 7.1e-15 m\ :sup:`3`
   * - Ponded Green-Ampt infiltration, 6 h on 102400 m\ :sup:`2`
     - 9395.3755 m\ :sup:`3` infiltrated
     - 1.1e-6 m\ :sup:`3`
   * - Uniform flow at 10 m/s, 1 m deep, out of a 20 m side for 2 s
     - 400 m\ :sup:`3` out
     - 4.5e-13 m\ :sup:`3`
   * - The same out of segments of 5 m and 15 m (second order)
     - 100 and 300 m\ :sup:`3`
     - 4.5e-13 m\ :sup:`3`
   * - Uniform flow in a periodic domain
     - 12288 m\ :sup:`3` stored
     - 0

The infiltration difference is the 3.7e-6 s lag of the first step
(Infiltration, above). With rain, infiltration and outflow
together on the kinematic-wave plane (second order, 5315 steps), the
residual ends at -5.6e-16 m\ :sup:`3`. The log without any one of its three
terms fails the check on at least 90 % of the pairs of lines between which
that term changes (in fact on all of them in double precision, and on all
but 4 of 5268 for the outflow in single precision), also with a line every
25 steps.

On the wet-bed dam break, with an arrival depth of 1.25 m between the two
depths, the arrival time of each cell behind the shock is within 0.024 s
(order 1) and 0.014 s (order 2) of :math:`(x - 50\,\mathrm{m})/S`, against
a cell crossing time of 0.060 s plus one step. The maximum depth is within 0.40 % and
0.027 % of :math:`h_m`, and the maximum speed and depth times speed within
1.5 % and 0.11 % of :math:`u_m` and :math:`h_m u_m`. On the rain basin every
cell's maximum depth is the rain fallen, its speeds are 0, and water arrives
one step after the time the closed form gives. On a sloped bed with water in
motion, three gauges in three boxes on 2 ranks hold exactly the values of
their cells in the plotfile of the same step.

Partial outflow
---------------

The dry-bed dam break on 200 by 40 cells, with the side ahead an outflow
over half its length and a wall over the rest. In the open rows the L1 error
against Ritter's solution is 0.75 % (order 1) and 0.20 % (order 2) of the
depth. In the wall rows the depth at the wall is within 4.3 % of the bore
depth from the jump conditions.

Inflow hydrograph
-----------------

A channel 200 m long and 4 m wide, two cells across and 0.5 m cells along
it (1 m in the uniform and normal-depth runs), flat and without friction
unless stated, fed through a discharge segment on one side
(:ref:`sec:Inflow`, ``Tests/Inflow``), with :math:`g` = 9.81 m/s\ :sup:`2`.

* **Uniform.** Water 1 m deep at 1 m/s, fed with 1 m\ :sup:`2`/s, is a
  steady state. After 300 s (3419 steps) on 4 ranks every cell holds it
  within 250 machine epsilons in the depth and 1030 in the discharge at
  both orders.
* **Rarefaction.** The same flow when the discharge drops to
  0.5 m\ :sup:`2`/s. The invariant :math:`u - 2\sqrt{g h}` is kept across
  the rarefaction, so next to the side
  :math:`0.5 / h_b - 2\sqrt{g h_b} = 1 - 2\sqrt{g}` and
  :math:`h_b` = 0.869019 m. The same on each of the four sides.
* **Dry fan.** 1 m\ :sup:`2`/s onto a dry bed. The face is at the critical
  depth :math:`h_c` = 0.467136 m and a rarefaction runs from it to the dry
  front, :math:`c = c_c - x / (3t)`, :math:`c_c = \sqrt{g h_c}`, compared
  at 30 s over the first 60 m.
* **Normal depth.** 1 m\ :sup:`2`/s down a slope of 0.02 with
  :math:`n` = 0.03 s/m\ :sup:`1/3`, 1 m cells, from dry to 600 s:
  :math:`h_n = (q n / \sqrt{S})^{3/5}` = 0.394424 m (Froude number 1.29),
  compared from 40 m to 190 m.

.. list-table:: Inflow channel: largest relative error
   :header-rows: 1
   :widths: 40 15 15 15 15

   * - Run
     - Depth, order 1
     - Discharge, order 1
     - Depth, order 2
     - Discharge, order 2
   * - Rarefaction, 20 s, first 50 m
     - 2.2e-4
     - 6.8e-4
     - 5.6e-5
     - 2.8e-4
   * - Dry fan, 30 s, first 60 m
     - 1.07e-2
     - 2.5e-3
     - 7.5e-3
     - 1.1e-3
   * - Normal depth, 600 s
     - 7.7e-3
     - 4.6e-13
     - 2.1e-3
     - 3.5e-3

The fan error is largest next to the side, where the fan starts at the
critical speed. The first-order normal depth is raised by the bias of the
first-order bed-slope term, :math:`g S (h - S \Delta x / 2)`: with 1 m
cells it gives :math:`h` = 0.397451 m, 0.767 % above :math:`h_n`; at second
order the depth error falls to 1.1e-3 and 6e-4 with cells of 0.5 m and
0.25 m.

On a closed basin of 40 by 40 m with 0.5 m of water and two segments, the
water that has entered by 300 s equals the integral of each hydrograph:

.. list-table:: Inflow basin: water entered and stored at 300 s, m\ :sup:`3`
   :header-rows: 1
   :widths: 40 15 15 15 15

   * - Run
     - Segment a
     - Segment b
     - Stored
     - Difference
   * - Triangle linear, steps held, 4 ranks
     - 200
     - 260
     - 1260
     - 2.3e-13
   * - Triangle held, steps linear
     - 280
     - 205
     - 1285
     - 0
   * - First entry at 50 s
     - 600
     - 0
     - 1400
     - 0

The difference is that of the stored water from 800 m\ :sup:`3` plus the
two integrals. The steps do not land on the times of the files.

Prescribed level
----------------

Stage segments (:ref:`sec:Stage`, ``Tests/Stage``), with :math:`g` = 9.81
m/s\ :sup:`2`, in double precision.

* **At rest.** A bed of 100 m by 60 m that rises by 1 cm per metre with
  0.05 m of noise, under a surface at 0.3 m, so partly dry, with three stage
  segments at 0.3 m (one of them on the dry side, above the level). After
  200 steps on 3 ranks the depth has changed by at most 5.6e-17 m and the
  largest discharge is 9.1e-16 m\ :sup:`2`/s at both orders; the segment
  columns of the water balance hold at most 1.7e-13 m\ :sup:`3`.
* **Fill.** A dry channel of 100 m by 16 m that rises by 0.5 cm per metre
  with 0.02 m of noise, :math:`n` = 0.1 s/m\ :sup:`1/3`, and a stage segment
  at 0.3 m on 8 m of the lower end. At 3000 s the water is level at 0.3 m
  wherever the bed is below it, :math:`\sum \max(\eta - z, 0) \, A` =
  144.3734 m\ :sup:`3`: the largest depth error is 8.5e-9 m at first order
  and 7.0e-8 m at second, and the water that entered equals the water
  stored. **Drain:** the same channel flat, with 0.5 m of water, drains to
  the level within 5.6e-7 m and 2.0e-5 m.
* **Riemann problems.** A flat channel of 200 m in cells of 1 m, without
  friction, with still water of depth :math:`h_0` = 1 m (:math:`c_0 =
  \sqrt{g h_0}`) and a level set at the start. The exact solution next to
  the side is a state of depth :math:`h_g` and velocity
  :math:`2 (c_0 - c_g)` out of the domain behind a rarefaction (level
  0.7 m); a state of depth :math:`h_g` behind a bore that satisfies the jump
  conditions (level 1.5 m); the critical point of the rarefaction,
  :math:`c_s = 2 c_0 / 3`, depth 4/9 m and discharge
  :math:`\tfrac{8}{27} h_0 c_0` = 0.928 m\ :sup:`2`/s, for a level below
  it (0.2 m and -1 m, a free overfall). Onto a dry bed (level 0.5 m) the
  side holds :math:`h_g` at its critical speed and a rarefaction runs to
  the dry front, :math:`c = c_g - x / (3 t)`. Compared at 20 s; the volume
  is that of the column ``out_sea`` against the integral of the exact
  discharge at the side.

.. list-table:: Stage channel at 20 s: largest relative error
   :header-rows: 1
   :widths: 28 12 12 12 12 12 12

   * - Run
     - Depth, order 1
     - Discharge, order 1
     - Volume, order 1
     - Depth, order 2
     - Discharge, order 2
     - Volume, order 2
   * - Rarefaction, first 20 m
     - 1.3e-3
     - 5.1e-3
     - 5.4e-3
     - 1.1e-4
     - 5.4e-4
     - 1.7e-3
   * - Bore, first 40 m
     - 5.6e-4
     - 2.8e-3
     - 1.0e-2
     - 1.4e-4
     - 6.5e-4
     - 5.1e-3
   * - Overfall, first 40 m
     - 1.36e-2
     - 2.14e-2
     - 4.2e-3
     - 2.4e-3
     - 4.2e-3
     - 2.6e-3
   * - Dry bed, first 100 m
     - 2.3e-2
     - 2.7e-2
     - 1e-15
     - 5.5e-3
     - 1.05e-2
     - 1e-15

The bore volume is too large by the start-up overshoot of
:ref:`sec:Stage`; the other three sides give the same numbers as the first.
Water that leaves at 6 m/s in 1 m of water (Froude number 1.9), fed from
the far end, stays uniform to round-off under a level below the bed and under levels
of 1.5 m and 2 m, both below its conjugate depth of 2.26 m, at both orders. Under a level of 2.5 m a jump runs up the
channel at 0.551 m/s with the depth of the level behind it; at 20 s, over
the first 8 m, the depth is within 1.3e-3, the discharge within 4.6e-3 and
the volume within 1.0e-2 at first order, and within 8.6e-3, 2.1e-2 and
5.8e-3 at second order, where the slow jump leaves ripples behind it.
With the water moving along the side at 1 m/s, the bore run keeps the depth
within 4.0e-4 and the discharge along the side behind the bore within 6.0e-4
m\ :sup:`2`/s of zero. A level that starts below the bed and steps to
0.5 m at 10 s (a file, held between entries) gives the dry-bed solution
20 s later within 6.1e-3 in the depth and 1.2e-2 in the discharge.

* **Tide.** A channel of 600 m, 10 m deep, flat and without friction,
  closed by a wall at its far end. The level at the open end is
  :math:`\eta = H + a \sin(2 \pi t / T)`, :math:`H` = 10 m, :math:`a` =
  1 mm, :math:`T` = 60 s, from a file with an entry each second. In the
  linear limit the wave travels at :math:`c = \sqrt{g H}` = 9.905 m/s
  (wavelength 594 m), is reflected by the wall and again by the level,
  with a change of sign there:

  .. math::

     \eta(x, t) - H = F\!\left(t - \frac{x}{c}\right)
                      + F\!\left(t - \frac{2D - x}{c}\right) , \qquad
     F(t) = \sum_{n \ge 0} (-1)^n f\!\left(t - \frac{2 n D}{c}\right) ,

  with :math:`D` the length of the channel, :math:`f(t) = a \sin(2 \pi t /
  T)` for :math:`t \ge 0` and 0 before. The surface at three gauges, at
  every step to 300 s (2.5 passages of the channel and back), is compared
  with it; the error is the root mean square over the run divided by
  :math:`a`. The time by which the computed surface is late, from a
  least-squares fit of a shift, is 2.1e-3 s at the middle gauge and
  5.1e-3 s at the wall (the step is 0.084 s). At the gauge in the first
  cell it is 0.077 s, most of a step: the boundary cell is first-order
  accurate, and that gauge is left out of the check of the time. The volume that entered is compared with :math:`W H
  \int_0^{t} (c / H) \left( F(\tau) - F(\tau - 2D/c) \right) d\tau`,
  :math:`W` the width.

.. list-table:: Tide in a closed channel at 300 s: error of the surface relative to the amplitude, and of the volume relative to :math:`W c a T / (2 \pi)`
   :header-rows: 1
   :widths: 32 17 17 17 17

   * - Run
     - Open end
     - Middle
     - Wall
     - Volume
   * - Order 2, cells of 2.5 m
     - 6.7e-3
     - 6.5e-3
     - 8.2e-3
     - 2.8e-3
   * - Order 2, cells of 5 m
     - 1.4e-2
     - 1.6e-2
     - 2.0e-2
     - 1.1e-2
   * - Order 1, cells of 2.5 m
     - 1.0e-2
     - 8.5e-2
     - 1.1e-1
     - 1.8e-1

At second order the error of the surface halves with the cell size: the boundary cell
is first-order accurate. The first-order scheme damps the wave as it
travels, so its error grows from the open end to the wall. A restart of the tide run at step 600, on
the same ranks and on another number, gives every plotfile to the last
bit.

Normal depth and rating curve
-----------------------------

Normal-depth and rating-curve segments (:ref:`sec:RatingCurve`,
``Tests/RatingCurve``), with :math:`g` = 9.81 m/s\ :sup:`2`, in double
precision.

* **Uniform flow.** A channel of 200 m in cells of 1 m that falls by 1 mm
  per metre, :math:`n` = 0.03 s/m\ :sup:`1/3`, fed with 1 m\ :sup:`2`/s.
  The depth of uniform flow is :math:`(q n / \sqrt{S})^{3/5}` = 0.968886 m.
  With a ``normal_depth`` segment of slope 0.001 at the lower end, the
  depth of every cell is within 8.9e-4 of it and the discharge within
  1.0e-3 at first order, 7.7e-4 and 7.2e-4 at second order and on each of
  the four sides, and the segment passes 2 m\ :sup:`3`/s. The offset is
  that of the side, which holds the depth of the law half a cell up the
  slope, and halves with the cell size (:ref:`sec:RatingCurve`). The same
  state is reached from a dry bed,
  and the segment column never falls while the front arrives.
* **Each cell its coefficient.** Two lanes between walls, with :math:`n` =
  0.03 and 0.06 and 1 and 0.5 m\ :sup:`2`/s, so both 0.968886 m deep,
  under one segment: the depth is within 8.6e-4 and the discharge of each
  lane within 3.5e-3.
* **Drawdown and backwater.** The same channel with an outlet slope of
  0.004 and of 0.00025. The depth at the face is that of uniform flow on
  the outlet slope, 0.6392 m and 1.4685 m, and up the channel it follows
  the equation of gradually varied flow,

  .. math::

     \frac{dh}{dx} = \frac{S_b - n^2 q^2 / h^{10/3}}{1 - q^2 / (g h^3)} ,

  with :math:`x` down the channel and :math:`S_b` the slope of the bed,
  integrated by the classical Runge-Kutta scheme in steps of 1/64 of a
  cell. The depth of every cell is within 2.3e-3 of it at 1200 s
  (drawdown) and within 4.0e-4 at 2400 s (backwater), at second order;
  neither changes in the fourth digit by 4800 s.
* **Fast flow.** On a slope of 0.02 the uniform flow of 1 m\ :sup:`2`/s is
  0.3944 m deep with a Froude number of 1.29, and the law does not act. Up
  to 150 m from the side the depth is within 1 % at first order (0.77 %
  above, in every cell) and 4 % at second (3.3 % in the last cell;
  :ref:`sec:RatingCurve`).
* **A section under its curve.** A channel two cells wide whose bed rises
  by 0.2 m across it and is level along it, without friction, with the
  surface at 1 m (depths 0.9 m and 0.7 m) and 1 m/s along it, so
  1.6 m\ :sup:`3`/s. The curve gives 1.6 m\ :sup:`3`/s at 1 m. The share
  by depth gives each face the velocity 1 m/s, and the state stays within
  2.2e-13 at both orders. From still water at 1.2 m, with the same inflow,
  the run reaches that state within 9e-8 by 1500 s.
* **A basin that drains.** A basin of 20 m by 20 m whose bed rises by
  5 cm per metre along the side, with still water at 1 m, drains through
  a curve of three pieces. The surface stays level, so the stored volume
  follows :math:`dV/dt = -Q(e(V))`. The largest departure of the stored
  volume over 600 s, relative to the volume that left, is 3.8e-4 at first
  order and 2.2e-3 at second in cells of 1 m, and 1.1e-3 at second order
  in cells of 0.5 m. The column ``out_out`` equals the volume lost to
  round-off.
* **Below the curve.** Still water at 1 m over a rough bed, under a curve
  whose first elevation is 2 m, stays at rest for 200 steps: the segment
  column holds at most 3e-16 m\ :sup:`3`. Water that runs towards such a
  segment at 1 m/s meets a wall: the column stays within 1e-19 of the
  stored volume. Under a curve that is nearly closed (1 l/s at 3 m) the
  same water is held at the level at which it comes to rest: 4e-5 of the
  stored volume leaves in 20 s, and the column, written every step, never
  falls.
* **The step.** Beside a curve that asks for more than the critical flow,
  the first step of 1 m of still water in cells of 1 m by 4 m is
  0.10642514 s, that of the critical point outside.

Pumps
-----

Pumps (:ref:`sec:Pumps`, ``Tests/Pumps``) between two basins of 72 and
40 m\ :sup:`2` in cells of 1 m, with beds at 0 and 1 m and still water at
2 m, in double precision.

* **A fixed rate.** 0.05 m\ :sup:`3`/s for 200 s moves 10 m\ :sup:`3`: the
  two columns and the two basins agree with that within 9e-14
  m\ :sup:`3` of 184, on 1 and 3 ranks and in either direction.
* **A curve.** With :math:`Q = Q_0 (1 - H / H_s)`, :math:`Q_0` = 0.05
  m\ :sup:`3`/s and :math:`H_s` = 1 m, the level difference of the two
  basins follows :math:`H(t) = H_s (1 - e^{-Q_0 k t / H_s})`, with
  :math:`k = 1/72 + 1/40` m\ :sup:`-2`. At five times to 1000 s the run
  is within 8.1e-4 m of that. With a curve that ends at 0.02 m\ :sup:`3`/s at 0.5 m
  the pump reaches the end of the curve at 392.7 s and has moved
  24.982 m\ :sup:`3` at 1000 s; the closed form is 25.003 m\ :sup:`3`.
* **On and off levels.** The low basin is fed at 0.004 m\ :sup:`3`/s and
  pumped at 0.01 m\ :sup:`3`/s between 2.0 and 2.05 m. The closed form has
  the pump on at 900 and 2400 s and off at 1500 and 3000 s; the run has
  900.1, 2395.4, 1498.3 and 2993.6 s.
* **The pump's own cells.** The departures of the last two items have one
  cause: the pump reads the levels of its two cells, where its own water
  holds a drawdown and a mound (:ref:`sec:Pumps`). A pump from a bed at
  1 m, on at 1.5 m and off at 1.2 m, stops after 31.79 m\ :sup:`3`, where
  the basin as a whole would give 32. The departure does not go to 0 with
  the step: with ``flume.cfl`` of 0.25 and 0.125 the pump stops after 31.77
  and 31.76 m\ :sup:`3`. At the stop the intake cell is 6 mm below the
  mean level of its basin, 0.17 of :math:`Q / (\sqrt{g h}\, \Delta x)`.
* **An intake that runs dry.** 0.5 m\ :sup:`3`/s from the low basin, which
  holds 144 m\ :sup:`3`: the column grows at 0.5 m\ :sup:`3`/s to round-off
  while the basin is deep, and holds 143.849 m\ :sup:`3` at 600 s. No
  depth is below 0, and the balance closes to round-off.
* **One step in a stream.** In water 1 m deep that moves at 1 m/s, one
  step of 0.5 m\ :sup:`3`/s leaves the intake cell with the velocity
  1 m/s and the outlet cell with the discharge 1 m\ :sup:`2`/s, each to
  the last digit, and the other cells unchanged. The step, 0.05989311 s,
  is the root of the cubic of :ref:`sec:RainStep` with the rate of the
  outlet, to 13 digits.

Culverts
--------

Culverts (:ref:`sec:Culverts`, ``Tests/Culverts``) between two basins of
72 and 40 m\ :sup:`2` in cells of 1 m, with beds at 0 and 1 m on the two
sides of a dry embankment, in double precision. The closed forms follow
from :eq:`eq:culvert` and the areas of the basins.

* **One step, case by case.** From still water at two levels, one step in
  each of the four cases of :eq:`eq:culvert`, and from the low basin to
  the high one: the higher cell has lost :math:`Q \Delta t / (\Delta x\,
  \Delta y)` and the lower one has gained it, to 1e-12, with :math:`Q`
  evaluated in the checking script. For a floor at 2.5 m between levels of
  2 and 3.1 m, :math:`Q` = 0.126778 m\ :sup:`3`/s.
* **The limits of a step.** A barrel 500 m wide between levels of 2 and
  3 m leaves both cells at 2.5 m; with its floor at 2.9 m it leaves the
  higher cell at 2.9 m. Levels under the floor, and equal levels, move
  nothing. With its floor on the bed of the higher cell, 5 cm deep, onto
  a dry bed, it leaves the higher cell dry and the lower one 5 cm deep.
* **Both ends under water.** A barrel 0.2 m wide and 0.1 m high,
  :math:`C` = 0.8, between levels of 2 and 3 m. With
  :math:`K = C B D \sqrt{2 g}\, (1/72 + 1/40)`, the level difference
  follows :math:`\sqrt{\Delta\eta(t)} = \sqrt{\Delta\eta(0)} - K t / 2`
  and is 0 from 725.66 s. At eight times to 800 s the run is within
  9.6e-4 m of that; from the low basin to the high one, from 0.5 m,
  within 6.7e-4 m. Two such culverts halve the time, within 9.6e-4 m. At
  the end the basins are level and the column of end 1 reads 25.714286
  m\ :sup:`3`, which is :math:`1 / (1/72 + 1/40)`.
* **A free outlet.** The floor at 2 m, the high basin at 2.2 m, a barrel
  0.1 m wide. With :math:`k = C B (2/3)^{3/2} \sqrt{g} / 40`, the head
  follows :math:`H(t) = (H(0)^{-1/2} + k t / 2)^{-2}`: 0.09415 m at
  600 s. The run has 0.09427 m onto water and 0.09426 m onto a dry bed,
  and is within 1.2e-4 m at every plotfile.
* **The culvert's own cells.** The departures of the last two items have
  one cause: the culvert reads the levels of its two cells, where its own
  water holds a drawdown and a mound (:ref:`sec:Culverts`). The departure
  grows with the discharge: with a height of 1 m and widths of 0.2, 0.5
  and 1 m between the same levels it is 4.4e-3, 2.3e-2 and 5.6e-2 m. It
  also depends on the step and the scheme: for the barrel 0.2 by 0.1 m it
  is 9.6e-4 m at ``flume.cfl = 0.5`` and 1.7e-3 m at 0.1, and at first
  order with ``flume.cfl = 1`` it is 1.9e-3 m of the other sign, with more
  water moved. The bounds of the tests hold for the step and the barrels
  of the tests.
* **Two culverts on one cell.** Two equal culverts that share their cell
  in the low basin, after a pump of rate 0: the level difference is within
  2.0e-3 m of the closed form for twice the barrel, the columns of each
  culvert sum to 0, and the columns follow the order of the names.
* **A small discharge.** A barrel 1e-14 m wide moves 1.8e-16 m of depth
  per step, less than half the last digit of the depth of its cell. After
  200 s the column reads 7.0877e-13 m\ :sup:`3`; :math:`Q t` is 7.0872e-13.
* **A barrel larger than its cells can feed.** 5 m wide and 2 m high
  between basins 1 m apart: no depth is below 0, the balance closes to
  round-off, and the basins end level.
* **Moving water.** Between water 2 m deep and water 1 m deep that both
  move at 1 m/s in x and 0.5 m/s in y, one step leaves the higher cell
  with that velocity and the lower cell with its discharges of 1 and
  0.5 m\ :sup:`2`/s, each to 1e-12.

.. _sec:VerifyWeirs:

Weirs
-----

Weirs (:ref:`sec:Weirs`, ``Tests/Weirs``) between two basins of 64
m\ :sup:`2` each in cells of 1 m, in double precision. The numbers the
runs are compared with follow from the law and the areas of the basins.

* **One step of the law.** Still water at two levels, first order. The
  cells on the higher side of the weir lose :math:`q\, \Delta t / \Delta x`
  and the others gain it, to 1e-12 m; every other cell is unchanged and no
  cell holds a discharge. With :math:`C` = 0.8: :math:`H` = 0.5 m over a
  tail water under the crest gives 0.482217102 m\ :sup:`2`/s; :math:`H` =
  0.1 m and :math:`T` = 0.08 m give 0.040090777 m\ :sup:`2`/s; a bed that
  steps by 0.5 m at the weir, :math:`H` = 0.4 m, gives 0.345046470
  m\ :sup:`2`/s. The same holds in both directions, onto a dry bed, for a
  weir across y on part of a grid line, and for a weir inside a box.
  :math:`H` = 1 m and :math:`T` = 0.9 m, where the law gives 1.0085
  m\ :sup:`2`/s, move the 0.443 m\ :sup:`2`/s of the limit: a quarter
  of the level difference. Where a second weir meets the cell at a corner
  the faces of that cell move half of it, 0.221 m\ :sup:`2`/s. Levels under the crest, equal levels and water under the dry
  depth move nothing.
* **One step in moving water.** Water 2 m deep moving at (-0.5, 0.25) m/s
  beside water 1 m deep moving at (1, 0.5) m/s, crest at 0.5 m: 2.505673562
  m\ :sup:`2`/s. After one step of 0.052035 s the cells of the deep side
  hold 1.921652 m with their velocity unchanged, and the cells of the
  other side 1.182418 m with the discharges 0.986844 and 0.558613
  m\ :sup:`2`/s: the water over the weir brings the velocity of the side
  it left, and no pressure crosses the weir. Each value agrees to 6e-12.
* **Water at rest.** On a rough bed with two weirs that cross, with one
  level over a crest under water and with two levels on the two sides of
  a crest above both, the depths change by at most 4e-16 m in 20 s and
  the discharges stay below 4e-15 m\ :sup:`2`/s, at both orders, on 1 and
  3 ranks. With both crossing weirs under water, where the four cells at
  the crossing have two weir faces each, and with nine weirs in a
  staircase from (6, 0) to (10, 8) m, the depths change by at most 3e-16 m
  and the discharges stay below 3e-15 m\ :sup:`2`/s over 120 s, at both
  orders and at first order with ``flume.cfl = 1``
  (``weirs_rest_cross_*``, ``weirs_rest_stair_*``): the limit of a stage is
  a quarter of the level difference over the number of weir faces of the
  cell (:ref:`sec:Weirs`). These runs show that round-off does not grow;
  they do not test a level difference.
* **A basin that drains.** Over a weir 2 m long with :math:`C` = 0.5, the
  head :math:`H_0` = 0.2 m falls as
  :math:`H(t) = (H_0^{-1/2} + k t / 2)^{-2}`, with
  :math:`k = C\, b\, (2/3)^{3/2} \sqrt{g} / A`, :math:`b` the length of the
  weir and :math:`A` the area of the basin. At 200 s the closed form gives
  0.04165 m and the run 0.04176 m. The largest departure is 1.2e-3 of
  :math:`H_0` at second order and 3.4e-3 at first order, and the same
  onto a dry bed. With ``flume.cfl`` of 0.25 and 0.125 it is 1.2e-3 as
  well: the weir reads the level of the cells beside it, which its own
  water draws down (:ref:`sec:Weirs`). The weir columns equal the loss of
  the basin within 2e-13 m\ :sup:`3` of 10.127.
* **Two basins that come level.** From 2 m and 1 m over a crest at 1.2 m,
  with Manning friction: at 2000 s each basin holds 96 m\ :sup:`3` within
  3e-13, and the column reads 32 m\ :sup:`3`. On the way the mean levels
  pass each other by 3.4e-6 m at the plotfiles, from the water in motion.
* **A weir with a culvert through it.** The same run with a culvert
  (:ref:`sec:Culverts`) 0.5 m wide and 0.2 m high between two cells on the
  two sides of the weir: each basin ends with 96 m\ :sup:`3` within 2e-14,
  30.309 m\ :sup:`3` have crossed the crest and 1.691 m\ :sup:`3` have
  passed through the barrel, 32 m\ :sup:`3` together within 2e-14. In
  single precision the two columns together end 0.017 m\ :sup:`3` short
  of 32 m\ :sup:`3`; the checks allow the water the rounding of the depths drops
  (:ref:`sec:VerifyBridges`).
* **A crest in time.** The draining basin with the crest from a table
  (``flume.weirs.<name>.crest_file``). The check integrates
  :math:`dV/dt = C\, b\, (2/3)^{3/2} \sqrt{g}\, \max(L_0 - V/A - z_c(t), 0)^{3/2}`
  with the crest of the table read on its own, and compares the weir
  column at every step. A gate that shuts at 50 s (step, 1.5 m to 10 m):
  5.1846 m\ :sup:`3` against 5.2007, largest departure 3.1e-3 of the
  volume, and the column does not change from 50 s on. A gate that opens
  at 50 s: the column is 0 before, gains on the step that holds 50 s about
  half of what a whole step moves (its second stage only), and ends at
  9.2208 m\ :sup:`3` against 9.2299 (largest departure over the run
  1.6e-3). A crest that rises from 1.5 m to 1.9 m over 100 s (linear): the
  flow stops at 41.3 s, the law gives 41.2 s, and the column ends at
  2.2449 m\ :sup:`3` against 2.2512 (largest departure 4.9e-3). The 0.01
  bound of the check belongs to this deck: it is the drawdown at the weir,
  which does not change with the step (4.87e-3 at ``flume.cfl`` 0.25 and
  0.5), and a faster rise departs further (1.3e-2 for 1.5 m to 1.9 m in
  20 s). A table of one line at 1.5 m gives the files
  of ``.crest = 1.5`` byte for byte, and a restart across the line at
  50 s gives the plotfiles to the last bit.
* **A breach.** At a time: the draining basin with the crest at 1.9 m,
  above the basin (1.7 m), breaching at 20 s to 1.5 m over 30 s. The
  plotfiles and the log are those of the linear table (0 s, 1.9 m), (20 s,
  1.9 m), (50 s, 1.5 m) byte for byte, and the weir column follows the law
  integrated with that crest: 9.3504 m\ :sup:`3` at 200 s against 9.3593,
  largest departure 1.6e-3 of the volume (the bound is 0.01, as for the
  crest tables). On overtopping: still water at 1.55 m beyond a weir of
  crest 1.5 m and 0.5 m before it, under rain at 1 mm/s, with a discharge
  coefficient of 1e-6 so that the surface beside the weir rises with the
  rain alone. A trigger head of 0.1 m is reached at :math:`t^* = (1.5 +
  0.1 - 1.55) / 0.001` = 50 s; the breach starts at the end of step 792,
  50.056 s, the first step to end at or after :math:`t^*`, on 1, 2, 3 and 4
  ranks, and with the two levels swapped. A head above the trigger at the
  start starts the breach at the end of step 1. Restarts before and after
  the start give the plotfiles to the last bit. With a discharge
  coefficient of 0.5 the trigger (0.03 m) is reached at 90.697 s, and the
  run is that of ``.breach.time`` set to this time, byte for byte: the
  crest falls from the start the trigger finds. A breach at 40 s added on
  a restart at 30.6 s from a checkpoint without it gives the run that had
  it from the start, to the last bit.

.. _sec:VerifyBridges:

Bridges
-------

Bridges (:ref:`sec:Bridges`, ``Tests/Bridges``) between the same two basins
of 64 m\ :sup:`2` each in cells of 1 m, in double precision. The numbers
the runs are compared with follow from the laws, the weight and the areas
of the basins.

* **One step of the blend.** Still water at two levels, first order, run
  with the bridge and without it. On each face the cells on the two sides
  change by :math:`1 - w` times their change without the bridge, plus or
  minus :math:`w\, q\, \Delta t / \Delta x`, and hold :math:`1 - w` times
  their discharges without the bridge, to 1e-12; every other cell is as
  without the bridge. On a flat bed with levels of 1 m and 2 m and a low
  chord at 1.6 m, :math:`w` = 0.5 and the law, critical flow under the
  deck with :math:`C_O` = 0.4, gives 1.928868407 m\ :sup:`2`/s. With the
  low chord at 1 m, :math:`w` = 1: a full opening with a free outlet gives
  1.771778767 m\ :sup:`2`/s in both directions; with a tail water of 1.6
  m and :math:`C_O` = 0.2, drowned, 0.560285641 m\ :sup:`2`/s; with the
  high chord at 1.5 m, :math:`C_O` = 0.3 and :math:`C_W` = 0.8, the
  opening and the deck give 1.328834 and 0.482217, together 1.811051177
  m\ :sup:`2`/s. A bed that steps by 0.5 m at the bridge, low chord at 1.5
  m, gives 1.252836781 m\ :sup:`2`/s. :math:`H` = 2 m and :math:`T` = 1.9 m
  under a low chord at 1 m with :math:`C_O` = 1, where the law gives
  1.4007 m\ :sup:`2`/s, move the 0.4429 m\ :sup:`2`/s of the limit: a
  quarter of the level difference, and half of it in the two cells that
  meet a second bridge at a corner. The cases at 1.6 m and with the deck
  give the same with the bridge across y.
* **One step with moving water.** The case at 1.6 m with 0.3 m/s across
  and 0.2 m/s along the bridge in the low basin, -0.4 and 0.25 m/s in the
  high one, across x and across y. Each basin is uniform, so the flux of
  the scheme on the line, the same in every row, follows from the change
  of a cell of the low basin without the bridge. From it and the law, with
  the velocity of the high basin and the pressure of the depth of each
  cell, every component of the cells of the line and the column are
  predicted, to 1e-12; the column reads -0.9556561782 m\ :sup:`3`. The
  check also pins the velocities of the two basins at the start.
* **A deck the water does not reach.** With the low chord at the higher
  level, one step, and with the low chord at 10 m, a dam break of 20 s at
  second order on 3 ranks: every plotfile is that of the run without the
  bridge, byte for byte.
* **Water at rest.** Water at 3 m over a bed that steps by 0.5 m at the
  bridge, above the deck from 1.5 m to 2.5 m: in 200 steps the depths
  change by at most 9e-16 m and the discharges stay below 5.4e-15
  m\ :sup:`2`/s, at both orders, on 1 and 3 ranks; the bridge columns stay
  below 2.3e-13 m\ :sup:`3`. With the water at 1.75 m, halfway up the
  blend (:math:`w` = 0.5), the depths do not change, the discharges stay
  below 2.2e-17 m\ :sup:`2`/s and the column below 3.7e-16 m\ :sup:`3`.
* **Two basins that come level.** From 2 m and 1 m under a deck from 1.2 m
  to 1.8 m, with Manning friction: at 2000 s each basin holds 96
  m\ :sup:`3` within 3e-13, and the column reads 32 m\ :sup:`3` within
  9e-12, on 2 and on 3 ranks. These runs check that the water is
  conserved and that the basins end level, not the law.
* **A bridge in a weir.** The same run with a weir (:ref:`sec:Weirs`) from
  y = 0 to 4 m, crest at 1.2 m, and the bridge from 4 to 8 m on the same
  grid line: 2.063 m\ :sup:`3` cross the weir and 29.937 m\ :sup:`3` the
  bridge, 32 m\ :sup:`3` together within 3e-13. The test pins the sum and
  that each carries water, not the split.
* **Single precision.** The column checks of the runs that come level allow,
  in single precision, for the water the rounding of the depths drops: once
  the basins are level, a change of a depth below its rounding is lost from
  the state but counted in the column. The allowance is the number of steps
  times the faces of the line times :math:`2^{-23}` times the largest depth
  times the cell area, one ulp per step: 0.059 m\ :sup:`3` in 30700 steps,
  against a drift of 0.012 to 0.017 m\ :sup:`3`. It is not a strict
  bound, since every cell of a basin rounds.

Sub-grid channels
-----------------

Sub-grid channels (:ref:`sec:Channels`, ``Tests/Channels``), each case in
its own folder with a README. The channel is narrower than a cell in every
case.

* **SWASHES pseudo-2D channels** (``Pseudo2D``). The four MacDonald
  solutions of Delestre et al. (2013, section 3.5): 20 m\ :sup:`3`/s in a
  channel that narrows from 10 m to 5 m and widens again, with Manning
  friction, subcritical, supercritical, subcritical to supercritical, and
  through a hydraulic jump. Relative L1 error of the depth at second
  order:

  .. list-table::
     :header-rows: 1
     :widths: 28 24 24 24

     * - Case
       - 20 cells
       - 200 cells
       - 200 cells, order 1
     * - subcritical
       - 5.53e-3
       - **1.90e-4**
       - 3.81e-3
     * - supercritical
       - 4.81e-3
       - **9.38e-5**
       - 8.30e-3
     * - transition
       - 5.84e-3
       - **5.87e-5**
       - 5.97e-3
     * - jump
       - 4.79e-3
       - **1.86e-4**
       - 5.07e-3

  For the jump the 15 m around it are left out. Away from the jump every
  run settles to about 1e-13 m.
* **Manning normal depth** (``NormalDepth``). Uniform flow on a constant
  slope. In bank, along x and along y on 10 m cells and on 500 m cells
  where the bed falls by a third of the depth per cell, the depth and
  discharge are the normal depth of :math:`R = wH/(w + 2H)` to 4e-15 and
  6e-14, with a dry floodplain. Over the bank the channel and the
  floodplain carry the split of Neal et al. (2012, Eqs. 12 to 14) to
  5.3e-4 (channel depth) and 1.8e-3 (floodplain unit discharge). A
  ``free`` outlet at first order holds the normal depth to 1.9e-3.
* **One-cell contraction** (``Contraction``). 1 m\ :sup:`3`/s through a
  9 m channel that narrows to 0.5 m in one cell. At CFL 0.9 (order 1) and
  0.5 (order 2) the run is steady, the narrow cell stays wet and the
  surface is within 1.2e-2 m of the outlet level. Without the width ratio
  of the time-step bound (:ref:`sec:Channels`) the narrow cell emptied.
* **Still water** (``StillWater``). A level surface over a channel that
  turns twice, with widths from 2 to 6 m and banks from 1 to 3 m, on a
  sloping floodplain: in the channel only, partly over the bank, and over
  the whole floodplain. After 200 steps every depth is level to 1.3e-15 m
  and every discharge below 9e-14, at both orders.
* **Neal et al. (2012) test 2, rebuilt** (``Neal``). A 100 m channel down
  a 10 km valley; a flood of 100 to 1600 m\ :sup:`3`/s over the bank and
  back. The sub-grid channel on 500 m cells against a fine grid of 100 m
  cells that resolves the channel: the peak levels at three control
  points agree within 0.09 m and 360 s, the levels within 0.06 to 0.22 m
  RMS, and the water balance closes to 2.6e-7 m\ :sup:`3` of
  5.7e7 m\ :sup:`3`. The same coarse grid without the channel misses the
  levels by 3.6 to 3.8 m. The full flood of the paper's supplement
  (5.4e6 s, not in CTest) gives the same agreement (README).
* **Restart and dry cells.** A restart of the Neal run over the bank gives
  every plotfile and gauge file to the last bit, also on another number
  of ranks. Leaving the dry cells out of the step
  (``flume.skip_dry_cells``) changes no byte.

SWASHES steady states
---------------------

Eight steady states of SWASHES (Delestre et al. 2013; ``Tests/SWASHES``), in
a channel two cells across with periodic sides, compared cell by cell with
the exact solution. Over a bump without friction (paper section 3.1;
:math:`z = 0.2 - 0.05 (x - 10)^2` on :math:`8 < x < 12` m, 25 m long) the
depth solves the Bernoulli relation

.. math::

   \frac{q^2}{2 g h^2} + h + z(x) = H ,

where :math:`q` is the discharge per unit width, :math:`h` the depth,
:math:`z` the bed and :math:`H` the head: subcritical (:math:`q` = 4.42
m\ :sup:`2`/s, 2 m downstream), transcritical (1.53 m\ :sup:`2`/s, critical
at the top) and with a jump (0.18 m\ :sup:`2`/s, 0.33 m downstream; the jump
is at 11.6656 m by the Rankine-Hugoniot relation). In the MacDonald channels
(sections 3.2 and 3.3) the depth :math:`h(x)` is chosen and the bed follows
from the steady momentum balance with Manning friction and rain :math:`R`,

.. math::

   \frac{dz}{dx} = \left(\frac{q^2}{g h^3} - 1\right) \frac{dh}{dx}
   - \frac{2 q R}{g h^2} - \frac{n^2 q |q|}{h^{10/3}} ,
   \qquad q(x) = q_0 + R x ,

integrated from :math:`z(L) = 0` by Gauss-Legendre quadrature: long channels
(1000 m) subcritical, subcritical to supercritical, and subcritical under
rain of 0.001 m/s; short channels (100 m) with a jump at 200/3 m and
subcritical to supercritical. Water enters at a ``discharge`` side; a
``stage`` side holds the level where the flow leaves subcritical and an
``outflow`` side takes it where it leaves supercritical.

.. list-table:: SWASHES steady states: relative L1 error of the depth, with
   the observed order between refinements
   :header-rows: 1
   :widths: 40 14 14 14 18

   * - Case
     - 200 cells
     - 400
     - 800
     - Order
   * - **``bump_subcritical``, order 2**
     - 6.35e-05
     - 1.64e-05
     - 4.29e-06
     - 1.96, 1.93
   * - ``bump_subcritical``, order 1
     - 7.38e-04
     - 3.71e-04
     - 1.86e-04
     - 0.99, 1.00
   * - **``bump_transcritical``, order 2**
     - 6.15e-04
     - 1.79e-04
     - 5.10e-05
     - 1.78, 1.81
   * - ``bump_transcritical``, order 1
     - 3.83e-03
     - 1.93e-03
     - 9.67e-04
     - 0.99, 1.00
   * - ``bump_shock``, order 2
     - 1.56e-03
     - 9.65e-04
     - 3.84e-04
     - 0.70, 1.33
   * - ``bump_shock``, order 1
     - 4.77e-03
     - 2.63e-03
     - 1.35e-03
     - 0.86, 0.97
   * - **``long_subcritical``, order 2**
     - 4.00e-05
     - 1.22e-05
     - 3.41e-06
     - 1.71, 1.84
   * - ``long_subcritical``, order 1
     - 4.36e-03
     - 2.19e-03
     - 1.10e-03
     - 0.99, 1.00
   * - **``long_transcritical``, order 2**
     - 1.46e-05
     - 3.65e-06
     - 9.13e-07
     - 2.00, 2.00
   * - ``long_transcritical``, order 1
     - 5.84e-03
     - 2.92e-03
     - 1.46e-03
     - 1.00, 1.00
   * - ``short_shock``, order 2
     - 9.35e-04
     - 5.07e-04
     - 2.23e-04
     - 0.88, 1.19
   * - ``short_shock``, order 1
     - 3.21e-03
     - 1.66e-03
     - 8.23e-04
     - 0.96, 1.01
   * - **``short_transcritical``, order 2**
     - 1.29e-05
     - 3.23e-06
     - 8.11e-07
     - 1.99, 2.00
   * - ``short_transcritical``, order 1
     - 2.29e-03
     - 1.14e-03
     - 5.72e-04
     - 1.00, 1.00
   * - **``rain_subcritical``, order 2**
     - 3.10e-05
     - 1.11e-05
     - 2.90e-06
     - 1.48, 1.94
   * - ``rain_subcritical``, order 1
     - 3.40e-03
     - 1.70e-03
     - 8.51e-04
     - 1.00, 1.00

The tests run on 200 cells (``Tests/SWASHES/README.md`` gives every bound).
What the table shows:

* **The scheme is second order where the flow is smooth.** The error
  falls by about four at each refinement over the bump and in the
  MacDonald channels with friction and rain (orders 1.5 to 2.0). The
  largest error is at the edge of the bump (subcritical, 1.5e-3 of the
  depth) or at the sonic point (transcritical, 1.5e-2 at x = 10.06 m). With
  a jump the scheme is first order.
* **Friction and rain act inside the stages** (``flume.sources_in_stages =
  1``, :ref:`sec:Friction`), so the steady state does not depend on the
  step. Split from the stages, as before that option, the second-order
  scheme converged at first order in the MacDonald channels: the L1 error
  of ``long_subcritical`` was 4.63e-3, 2.81e-3 and 2.04e-3 on 200, 400 and
  800 cells. The test ``swashes_long_subcritical_order2_old`` pins the old
  scheme (all three options at 0) to 4.63e-3.
* **The end cells.** The ghost cells continue the slope of the bed
  (:ref:`sec:GhostBed`), so the first and last faces of a sloping channel
  carry the bed-slope term. In ``long_subcritical`` at second order the
  first cell is 9.5e-4, 3.9e-4 and 1.4e-4 too deep on 200, 400 and 800
  cells (11 %, 8.4 % and 6.3 % with the old scheme). The
  depth of the last cell, beside the ``stage`` side, is 8.8e-4, 9.0e-4 and
  8.3e-4 off and does not fall with the cell; its discharge is 1.8 %,
  0.74 % and 0.27 % off (7.7 %, 5.5 % and 3.9 % too deep with the old
  scheme). Under rain the last cell is 1.7e-3, 2.0e-3 and
  1.2e-3 off.
* **The wet bed slope** (``flume.wet_bed_slope = 1``,
  :doc:`theory/Discretization`) costs at the sonic point of
  ``bump_transcritical``: 6.15e-4 on 200 cells against 4.29e-4 without it
  (``swashes_bump_transcritical_order2_old``).
* **The runs settle.** Every case but the two with a jump stops changing to
  1e-10 or better between the last two plotfiles on 200 cells (the bumps
  without friction to 1e-6 by 200 s). The jump of ``bump_shock`` moves back
  and forth within a cell (4e-4 of the depth), and that of ``short_shock``
  at second order by 7e-6. Before ``flume.sources_in_stages`` a wiggle two
  cells long stayed in the second-order friction cases: the depth of
  ``long_subcritical`` changed by 1.0e-3 of itself between plotfiles.
  On 400 and 800 cells at the CFL number 0.5 of the deck, the three
  second-order cases with a ``stage`` outlet keep a smaller oscillation:
  the depth changes by 4e-6 to 4e-5 of itself between plotfiles, with or
  without the three options, so the scheme had it before them. At 0.25
  they settle (to 1e-12, ``short_shock`` to 1e-6), and the table gives
  those runs for ``long_subcritical``, ``rain_subcritical`` and
  ``short_shock`` on 400 and 800 cells (at 0.5 their L1 errors differ by
  up to 6 %).

.. _sec:VerifySediment:

Suspended sediment
------------------

The sediment (:ref:`sec:Sediment`, ``Tests/Sediment``) is checked against
closed forms computed by ``check_sediment.py`` from the keys alone, in
double precision.

* **Settling in still water.** Water 1 m deep, no erosion. With
  :math:`m = 0`, :math:`c = c_0 e^{-2\omega t/h}`; the suspended volume of
  every log line and the concentration and ``bed_change`` of every cell
  agree within 64 machine epsilons per step. With :math:`m = 1` from
  :math:`c_0 = 0.2`, :math:`c/(1 - 2c) = c_0/(1 - 2c_0)\, e^{-2\omega t/h}`;
  the update holds the rate of a step and is first order there: the error,
  1.8e-5 at most, is a quarter of the bound :math:`\Delta t\, T
  \max|c''|`. From above the cap, :math:`c_0 = 0.5`, :math:`c` falls on a
  straight line to :math:`(1 - p)/2` and then exponentially, also exact.
  With :math:`c_0 = 1 - p` and fast settling over a changing bed the
  whole depth goes into the bed in one step and is left at 0, not at -1 ulp.
* **Equilibrium of uniform flow.** An endless channel 0.8 m deep on a slope
  of 0.4 % with :math:`n = 0.03` (Froude number 0.65, :math:`\theta
  \approx 0.48`). After 600 s the concentration of every cell is
  :math:`E/(2\omega)` for :math:`m = 0` and :math:`(1 - \sqrt{1 - 4E/\omega})/4`
  for :math:`m = 1`, with :math:`E` from the depth and discharge of the cell,
  to 2e-11, also with the bed changing (the approach to equilibrium is
  then slower, as the depth grows by the pores of the eroded bed). One burn severity class per
  row, with erosion factors 1, 1.5, 2.5 and 4, gives each row its own
  equilibrium. With the bed held and an erosion 1e5 times larger, the
  concentration stays at or below :math:`1 - p`.
* **An eroding sheet.** A uniform sheet 0.2 m deep at 3 m/s on a periodic
  flat bed, the bed changing: after 10 steps the depth, discharge,
  concentration and bed change of every cell agree with FLUME's friction
  and an RK4 integration of the exchange in each step to 3e-4 (7.7e-4,
  3.0e-4 and 6.4e-5 with sub-steps of 2, 1 and 0.5 % of the depth: second
  order). Holding the entrainment for the step misses the depth by 21 %.
* **A lake at rest over a bump.** The bed of Benkhaldoun et al. (2012,
  section 5.2), :math:`h = 10 - B`, with :math:`c_0 = 0.01` settling and the
  bed changing: in 3000 s up to 0.17 m of sediment settles, the surface stays
  at 10 m and the discharges at 0 within 64 epsilons per step, and each cell
  keeps :math:`hc + (1 - p)\,\Delta z_b = c_0 h_0`, at both orders.
* **A uniform concentration through a dam break.** Over an uneven bed with
  wet and dry cells, without erosion or settling, every wet cell keeps
  :math:`c_0 = 0.005` to 0.8 epsilons per step at both orders, across the
  fronts.
* **Clear water flushes a channel.** The 2 m\ :sup:`3` of sediment of the
  start leave across the open side, the sediment balance closes, and every
  cell keeps :math:`0 \le c \le c_0`.
* **The hydraulics are those of clear water.** With ``bed_change = 0`` the
  depth and discharges of the dam break are those of the run without the
  keys, to the bit, at both orders.
* **Conservation.** With erosion, settling and the bed changing, the
  sediment in the water plus :math:`(1 - p)` times the bed change is that of
  the start to round-off, and the water balance closes with the column
  ``sediment_exchange``. Restarts on the same and on other rank counts give
  every plotfile to the bit.

.. _sec:CaoDamBreak:

A dam break over an erodible bed
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The case of Cao et al. (2004), with the parameters of Benkhaldoun et al.
(2012, Table 1), is in ``Tests/CaoDamBreak`` (its ``README.md`` gives the
details). A channel 50 km long, water 40 m deep west of a dam at 25 km and
2 m east of it, carrying :math:`c = 0.001`, over a bed of grains of 4 or
8 mm. The settling velocity is that of Simpson and Castelltort (2006) with
:math:`s` in place of the :math:`\rho_s` of the printed formula, which gives
0.245 and 0.350 m/s; the hindered exponent is 2. FLUME takes the friction
velocity from the Manning coefficient 0.03; the papers take it from a Darcy
factor they do not give. The published answers are figures only, so this
is a comparison of two codes, made by eye. At 10 min, on 1000 cells of 50 m:

.. list-table::
   :header-rows: 1
   :widths: 30 23 23 24

   * - Feature
     - FLUME, d = 4 mm
     - FLUME, d = 8 mm
     - Benkhaldoun et al. (2012), Figs. 2 and 3, read by eye
   * - Front of the bore
     - 34.5 km
     - 34.5 km
     - about 35 km
   * - Highest concentration
     - 0.51
     - 0.43
     - about 0.5
   * - Deepest scour
     - 12.3 m
     - 5.3 m
     - about 16 m for both grains

FLUME's scour is shallower, by a quarter at 4 mm and two thirds at 8 mm. On
500 to 4000 cells these numbers change by 1 % or less, so the difference is
not the mesh. The model of the papers has terms FLUME leaves out (the
density of the mixture and the momentum of the exchange) and a friction
velocity from another law; either can account for it. The tests pin FLUME's
own front, scour, concentration and surface at the dam at 5, 10 and 15 min
(4 mm) and 10 min (8 mm), to 0.02 % or one cell.

.. _sec:VerifyDebris:

Debris-flow friction and bulking
--------------------------------

The friction laws of :ref:`sec:DebrisFriction` (``Tests/DebrisFlow``) are
checked against closed forms computed by ``check_debris.py`` from the keys
alone, in double precision. The quadratic law uses the Glenwood 1 sample of
O'Brien and Julien (1988, Table 2): :math:`\tau_y = 3.45 \times 10^{-3}
e^{20.1 C}` Pa and :math:`\eta = 2.83 \times 10^{-4} e^{23.0 C}` Pa s.

* **Uniform flow down a plane.** On an endless plane the depth stays
  :math:`H` and the discharge obeys
  :math:`dq/dt = g H S - Y - a q - b q^2`, a Riccati equation with a closed
  form. Quadratic law, :math:`C = 0.4`, from rest on a slope of 0.05: 1.4e-4
  relative at 20 s (the time error of the scheme), 1.4e-15 when steady. The
  same with :math:`C` from the transported sediment. Voellmy law,
  :math:`\mu = 0.1`, :math:`\xi = 500` m/s\ :sup:`2`, slope 0.15: 2.8e-3 at 5
  s, 1.9e-14 when steady.
* **The yield.** At 0.98 of the yield depth :math:`\tau_y / (\rho_m g S)`
  (Huang and Garcia 1998, Eq. 3.3) the mixture does not start: every cell
  stays at rest exactly. At 1.02 of it the mixture flows to the steady
  root. A Voellmy flow below :math:`\mu` slows along the tangent law
  (5.6e-3 at 2 s) and is at rest exactly after the closed-form stop at
  3.71 s.
* **The face lock.** A still step of depth across one face, its pressure
  force 0.99 of the yield of the face: every cell is unchanged to the bit
  at 5 s (quadratic, quadratic with the sediment, Voellmy). At 1.01 the step
  moves.
* **A dam break to a deposit.** 10 m of mixture 1 m deep at :math:`C = 0.5`
  on a flat bed stops by 200 s. The front is 29.50 m against the closed
  form 29.32 m (Huang and Garcia 1998, Eq. 4.47 with :math:`\theta = 0`),
  within one cell of 0.25 m. From :math:`x_f / 4` to :math:`x_f - 2 \Delta x`
  the surface stands at the yield, :math:`-d(h^2)/dx = 2 Y / g`, within
  0.21 %. The same with the concentration carried by the sediment, and a
  restart from step 2000 on 4 and on 3 ranks gives every plotfile to the
  bit.
* **First order.** Voellmy on a slope of 0.3 at first order follows the
  closed form with the drive :math:`g S (h - S \Delta x / 2)` to 9.3e-4, and
  a layer 0.15 m deep, which that drive cannot start, stays at rest
  exactly.
* **Bulking.** With :math:`C = 0.2` the basins of ``Tests/Inflow`` and
  ``Tests/InflowSource`` and a sub-grid channel (a constant inflow and a
  file) take 1.25 times the integrals of their hydrographs, to round-off.

Rasters
-------

A bed raster holding :math:`z = 2 + 0.03 x - 0.02 y + 0.001 x y` at the
centres of 5 m cells is reproduced on 1 m cells to 8.9e-16 m
(``Tests/Raster``). A dam break through streets between raster buildings 3
to 8 m high keeps every building cell dry and conserves mass to 64 machine
epsilons; with the buildings 0.3 m high the water goes over them and mass is
conserved.

Decomposition
-------------

Runs on 1, 2 and 4 ranks, in boxes down to one cell wide, give the same
cells. An outflow side given as one segment or as two that meet inside a box
gives plotfiles identical to the last bit.

Dry cells in the step
---------------------

``flume.skip_dry_cells`` (:ref:`sec:SkipDryCells`, ``Tests/DryCells``) is
checked by running each of five cases with 0 and with 1 on the same ranks
and boxes, at both orders: a dry town with a discharge, a stage and an
outflow segment (5 ranks, 9 boxes, and at second order also 1 rank and 1
box); the same town under rain with a film below the dry depth; the planar surface in a bowl for half a period (3 ranks); the dam
break through streets (2 ranks); and the draining column, where the outflow
limit acts (3 ranks). Every plotfile and the water-balance log are the same
byte for byte. At the end of the runs 16 to 79 % of the cells are dry, so
both the skipped and the computed branches are taken.

The whole boxes the same setting leaves out (``Tests/DryBoxes``) are
checked the same way: in boxes of 4 x 4 cells, a film below the dry depth
that starts moving, a dry bed whose initial discharges are -0, a sheet that
drains and dries between two open sides (with and without a pool at one
end, and a restart), and the dry town at both orders; in boxes of 16 x 2,
the dry channel fed through a discharge segment on its low side; in boxes
of 4 x 4, a bridge between a pool and a dry basin. Every plotfile and the
water-balance log are the same byte for byte, and the number of boxes left
out, from 2 to 57 % of the box-stages, is pinned. The
sheet with the pool pins the same number on 1 and 3 ranks.
