Discretization
==============

Finite-volume step
------------------

With :math:`U = (h, hu, hv)`, a first-order step (``flume.order = 1``, the
default) updates cell :math:`(i, j)` in one stage, without splitting the
directions:

.. math::

   U_{ij}^{n+1} = U_{ij}^{n}
     - \frac{\Delta t}{\Delta x}\left(F_{i+1/2,j} - F_{i-1/2,j}\right)
     - \frac{\Delta t}{\Delta y}\left(G_{i,j+1/2} - G_{i,j-1/2}\right)
     + \Delta t\, S_{ij} .

:math:`F` and :math:`G` are the face fluxes and :math:`S` the bed-slope
term. Each face has one flux, used by both of its cells. Rain and friction
act after the step (:doc:`SourceTerms`).

.. _sec:HydrostaticReconstruction:

Hydrostatic reconstruction
--------------------------

The bed is a step at each face. A cell with depth :math:`h` and bed
:math:`z_b` presents to a neighbour with bed :math:`z_b'` the depth
(Audusse et al., 2004)

.. math::

   h^{*} = \max\bigl(0,\; h - \max(0,\; z_b' - z_b)\bigr) ,

the part of its water above the higher of the two beds. The flux on the face
is computed from :math:`h^{*}` on each side and the velocities of the two
cells. With :math:`h^{*}_{E}`, :math:`h^{*}_{W}`, :math:`h^{*}_{N}`,
:math:`h^{*}_{S}` the depths a cell presents to its four faces, the bed-slope
term is

.. math::

   S^{hu}_{ij} = \frac{g}{2\,\Delta x}\left(h^{*2}_{E} - h^{*2}_{W}\right) ,
   \qquad
   S^{hv}_{ij} = \frac{g}{2\,\Delta y}\left(h^{*2}_{N} - h^{*2}_{S}\right) .

**Well balanced.** Under a level surface the two cells at a face present the
same :math:`h^{*}`: the mass flux is zero and :math:`S` cancels the
difference of the momentum fluxes. Water at rest stays at rest to round-off
over any bed.

**Limitation.** Where the bed rises at a face by at least the depth of the
lower cell, :math:`h^{*} = 0` and the face sees less of the bed step than
there is. Shallow water moving down a steep bed is then driven too weakly:
the velocity is low and the depth high (Delestre et al., 2012). The effect
falls only slowly with the cell size while :math:`S \Delta x` is above the
depth (:ref:`sec:SteepPlanes`). Water at rest is not affected.

.. _sec:SubcellReconstruction:

Subcell bed-slope term
----------------------

``flume.subcell_reconstruction = 1`` (first order only; default 0) adds the
bed-slope term of the subcell reconstruction of Chen and Noelle (2015,
Eqs. 2.15 to 2.18). A face is **partially wet** when the surface of the
lower cell is at or below the bed of the higher one. Along x, with the
higher cell :math:`i` (depth :math:`h_i`, bed :math:`z_i`) and the lower
cell :math:`j` (depth :math:`h_j`, bed :math:`z_j`):

.. math::

   h_j \le z_i - z_j .

Chen and Noelle put the bed of such a face at the surface of the lower
cell, :math:`z^{*} = z_j + h_j`, instead of the higher bed :math:`z_i`. The
depths on the face are those of the hydrostatic reconstruction above
(their Proposition 4.1): :math:`h^{*}_i = h_i` and :math:`h^{*}_j = 0`. So
the fluxes do not change, and neither does the term of the lower cell. The
higher cell takes the slope term of the bed it drops to :math:`z^{*}`,
:math:`-\frac{g}{\Delta x}\frac{h_i + h^{*}_i}{2}(z^{*} - z_i)`, where the
hydrostatic reconstruction gives it nothing. Over the four faces of a cell:

.. math::

   S^{hu}_{ij} \mathrel{+}= \frac{g}{\Delta x}
     \left(D_E - D_W\right) , \qquad
   D = h^{*}\,\max\bigl(0,\; (z_i - z_n) - h_n\bigr) ,

with :math:`n` the neighbour across the face, :math:`h^{*}` the depth the
cell presents to the face, and :math:`S^{hv}` alike with :math:`D_N` and
:math:`D_S`. :math:`D` is zero on a face that is wet on both sides
(:math:`h_n > z_i - z_n`) and on a face of a lower cell, and it is
continuous where :math:`h_n = z_i - z_n`.

**Why.** On a plane of slope :math:`S` with a film thinner than
:math:`S \Delta x`, every face is partially wet. The hydrostatic
reconstruction then drives the film with :math:`g h^2 / (2 \Delta x)`;
the subcell term adds :math:`g h (S \Delta x - h) / \Delta x`, so the
total is :math:`g h S - g h^2 / (2 \Delta x)`. Over the cell, that is the
exact weight of the water on the slope, :math:`g h S`, times
:math:`1 - \beta / 2` with :math:`\beta = h / (S \Delta x)` (their
Eq. 5.8): the thinner the film for its cell, the closer to exact. On a face
that is wet on both sides the hydrostatic reconstruction gives
:math:`1 - 1 / (2 \beta)` for flow down the slope (their Eq. 5.7), and the
subcell term is zero.

**What it keeps.** Water at rest stays at rest: under a level surface a
partially wet face has no water on the higher side, so :math:`D = 0`. A
cell at or below :math:`h_{\mathrm{dry}}` presents no depth and adds
nothing; there FLUME departs from Chen and Noelle, whose term would add
at most :math:`g\,h_{\mathrm{dry}}\,\Delta z / \Delta x`, to stay
consistent with the hydrostatic term, which such a cell does not get
either. Depth stays non-negative under the same CFL condition as before
(their Theorem 4.2): the fluxes do not change and the term acts on the
discharges only. Only differences of bed elevations enter.

**What it costs.** One more product per face and cell. The water moves
faster, so the time step is shorter: on the 45 % plane, 395 steps over
600 s on 2.5 m instead of 284 (382 and 406 at 30 and 60 %). At drops of
many metres next to thin films the time step can be far shorter
(:doc:`../Limitations`).

**Limits.**

* The error of a film is :math:`\beta / 2` of the slope term while
  :math:`\beta < 1` and :math:`1 / (2\beta)` above: largest, half the
  term, when the bed falls by the depth across one cell. Refining the cell
  from :math:`S \Delta x \gg h` towards :math:`S \Delta x = h` makes the
  error grow, not fall. On the 30 % plane (7.8 mm film at the outlet)
  :math:`\beta / 2` is about 0.2 % of the slope term on 5 m and 1 % on
  1.25 m. The storage error, 3.9 % on 5 m, 2.0 % on 2.5 m, 1.2 % on 1.25 m
  and 0.95 % on 0.625 m, falls first because the other first-order errors
  fall with the cell; on 0.3125 m it is 1.2 % again
  (:ref:`sec:SteepPlanes` gives the full table). The hydrostatic reconstruction alone has the
  same error at :math:`\beta = 1`.
* Chen and Noelle give the scheme in one dimension. FLUME applies it along
  x and along y, face by face, as it does the hydrostatic reconstruction.
  FLUME follows their 2015 preprint; the 2017 journal version
  (:doc:`../References`) was not compared with it.
* It is not used with ``flume.order = 2``, nor with weirs, bridges or
  discharge segments, whose faces count the bed-slope term of the
  hydrostatic reconstruction alone (the input aborts; with a discharge
  segment still water would move). Sub-grid channels keep their own
  scheme.
* At drops of many metres next to thin films (cliffs, buildings) the term
  gives speeds of about :math:`\sqrt{g\,\Delta z}` and short time steps
  (:doc:`../Limitations`). Chen and Noelle read such a drop as a ramp
  inside the cell (their Remark 5.1), which a wall is not.

.. _sec:HLLC:

HLLC flux
---------

At a face, let L and R be the low and high sides, :math:`u_n` and
:math:`u_t` the velocities normal to and along the face, and
:math:`c = \sqrt{g h^{*}}`. The wave speeds are estimated from the middle
state of two rarefactions (Satyaprasad et al., 2024, section 3.4):

.. math::

   s_L = \min(u_{n,L} - c_L,\; u^{\star} - c^{\star}) , \qquad
   s_R = \max(u_{n,R} + c_R,\; u^{\star} + c^{\star}) ,

.. math::

   u^{\star} = \tfrac{1}{2}(u_{n,L} + u_{n,R}) + c_L - c_R , \qquad
   c^{\star} = \max\bigl(0,\; \tfrac{1}{2}(c_L + c_R)
               + \tfrac{1}{4}(u_{n,L} - u_{n,R})\bigr) .

With one side dry the speeds are those of a front on a dry bed:
:math:`s_L = u_{n,L} - c_L`, :math:`s_R = u_{n,L} + 2 c_L` with the high
side dry, and :math:`s_L = u_{n,R} - 2 c_R`, :math:`s_R = u_{n,R} + c_R`
with the low side dry. A face dry on both sides has no flux.

With :math:`q = (h^{*},\; h^{*} u_n)` and
:math:`f = (h^{*} u_n,\; h^{*} u_n^2 + \tfrac{1}{2} g h^{*2})`:

.. math::

   f^{\mathrm{HLL}} =
   \begin{cases}
     f_L , & s_L \ge 0 , \\
     \dfrac{s_R f_L - s_L f_R + s_L s_R (q_R - q_L)}{s_R - s_L} ,
           & s_L < 0 < s_R , \\
     f_R , & s_R \le 0 .
   \end{cases}

The momentum along the face is carried by the mass flux from its upwind side
(Delestre et al., 2014, section 4.4):

.. math::

   f_{t} = f^{\mathrm{HLL}}_{h}\; \times
   \begin{cases} u_{t,L} , & f^{\mathrm{HLL}}_{h} \ge 0 , \\
                  u_{t,R} , & f^{\mathrm{HLL}}_{h} < 0 . \end{cases}

For the shallow-water equations the middle wave of the HLLC flux moves with
the sign of the HLL mass flux, so this is the HLLC flux written without the
speed of that wave.

**Limitation.** The speed estimates are exact for two rarefactions. For a
shock into much shallower water they are below the exact shock speed. For
still water next to a still layer the estimate is at most 1.5 times the
celerity of the deep side. The exact front moves at 1.5 times for a layer
of 1e-3 of the deep depth, 1.7 times for 1e-4 and 1.9 times for 1e-6. For
a layer above about 1e-3 of the deep depth the estimate is above the exact
speed.

.. _sec:SecondOrder:

Second order
------------

``flume.order = 2`` replaces the constant state of a cell by a linear one in
each direction and the single stage by two.

**Limited differences.** Along x (and y alike), with
:math:`\eta = h + z_b`:

.. math::

   \delta h_i = \mathrm{mm}(h_i - h_{i-1},\; h_{i+1} - h_i) , \qquad
   \delta \eta_i = \mathrm{mm}(\eta_i - \eta_{i-1},\; \eta_{i+1} - \eta_i) ,

and :math:`\delta u_i`, :math:`\delta v_i` alike, where
:math:`\mathrm{mm}(a, b)` is the minmod function: the smaller of :math:`a`
and :math:`b` in magnitude when they have the same sign, zero otherwise. A
dry cell is not reconstructed, and the velocity of a dry neighbour counts as
zero.

**Bed slope where the cell and both neighbours are wet**
(``flume.wet_bed_slope = 1``, the default at second order). The bed gets
its own limited difference and the depth the rest of the surface:

.. math::

   \delta z_i = \mathrm{mm}(z_{b,i} - z_{b,i-1},\; z_{b,i+1} - z_{b,i}) ,
   \qquad
   \delta h_i = \delta \eta_i - \delta z_i
   \quad \text{if } |\delta \eta_i - \delta z_i| \le h_i .

Next to a dry cell (depth at most :math:`h_{\mathrm{dry}}`), where
:math:`|\delta\eta_i - \delta z_i| > h_i` (a step of the bed larger than
the depth), or with ``flume.wet_bed_slope = 0``, :math:`\delta h_i` is the
minmod difference above. **Why:** with :math:`\delta h_i` from the depths,
the bed on the sides of a cell, :math:`(\delta\eta_i - \delta h_i)/2`,
changes with the state. On a sloping bed under a flow that is not uniform,
the minmod of the depth then switches between its two arguments from step
to step, and the steady state of the MacDonald channels of SWASHES never
settles (a wiggle of up to 1.2e-3 of the depth between plotfiles). With
the bed slope of the bed alone the side beds are fixed. **What it costs:**
at the crest of a bump the bed difference is cut to zero by the limiter, so
the error at the sonic point of the transcritical bump grows (see
:doc:`../Verification`). The bound :math:`|\delta h_i| \le h_i` keeps the
depth on both sides of the cell at least :math:`h_i/2`. The test
``reconstruct_unit`` (``Tests/Reconstruct``) checks each branch exactly.

**Sides of a cell.** The cell presents to its low-x face (W) and high-x face
(E)

.. math::

   h_{W,E} = h_i \mp \tfrac{1}{2}\delta h_i , \qquad
   z_{W,E} = z_{b,i} \mp \tfrac{1}{2}(\delta\eta_i - \delta h_i) , \qquad
   u_{W} = u_i - \frac{h_{E}}{2 h_i}\,\delta u_i , \qquad
   u_{E} = u_i + \frac{h_{W}}{2 h_i}\,\delta u_i ,

and :math:`v_W`, :math:`v_E` alike. The side depths are at least
:math:`h_i / 2`, the mean of the two side discharges is :math:`h_i u_i`, and
under a level surface the surface is level on both sides.

**Faces.** The hydrostatic reconstruction and the HLLC flux are applied to
the E side of cell :math:`i` and the W side of cell :math:`i+1`.

**Bed-slope term.** (Audusse et al., 2004)

.. math::

   S^{hu}_{i} = \frac{g}{2\,\Delta x}\left(h^{*2}_{E} - h^{*2}_{W}\right)
     - \frac{g}{\Delta x}\, h_i\,\delta\eta_i .

The first part is the first-order term with the depths of the sides; the
second is the weight of the water on the slope of the surface inside the
cell. Under a level surface :math:`\delta\eta_i = 0` and the scheme is well
balanced as at first order.

**Two stages.** With :math:`\mathcal{E}(U, \Delta t)` one first-order step
with the fluxes and bed-slope term above (Heun's method):

.. math::

   U^{(1)} = \mathcal{E}(U^{n}, \Delta t) , \qquad
   U^{(2)} = \mathcal{E}(U^{(1)}, \Delta t) , \qquad
   U^{n+1} = \tfrac{1}{2}\left(U^{n} + U^{(2)}\right) .

Rain, the wind stress and Manning friction act inside the stages
(``flume.sources_in_stages = 1``, the default at second order;
:ref:`sec:Friction`). The other sources act once per step after the mean.

:math:`\Delta t` is computed once, from :math:`U^{n}`. Each stage keeps the
depth non-negative and conserves mass, so the mean does.

**Limitations.** The minmod limiter is first order at a maximum or minimum
of a field, so the error of a smooth solution falls at a rate below 2. The
mean error of the simple wave falls at a rate of 1.9
(:doc:`../Verification`); the largest error is not measured. Next to a dry
cell the scheme is close to first order.
