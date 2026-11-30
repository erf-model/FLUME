.. _sec:Surge:

Wind and air pressure
=====================

A storm raises the sea in two ways: the wind drags the water along, and the
water rises where the air pressure is low. With a prescribed level at a side
(:ref:`sec:Stage`) these two give a coastal surge. Both are inputs
(``flume.surge.*``): the wind and the gradient of the air pressure, the same
in every cell, constant or from a table in time (:ref:`sec:SurgeFiles`).

.. math::

   \frac{\partial \mathbf{q}}{\partial t} + \dots
      = -g h \nabla z_b + \mathbf{S}_f
        + \boldsymbol{\tau} - \frac{h}{\rho_w} \mathbf{G} , \qquad
   \boldsymbol{\tau} = \frac{\rho_a}{\rho_w}\, C_d\, |\mathbf{W}|\, \mathbf{W} .

.. list-table:: Symbols
   :header-rows: 1
   :widths: 18 18 64

   * - Symbol
     - Unit
     - Meaning
   * - :math:`\mathbf{q}`
     - m\ :sup:`2`/s
     - Discharge per unit width, :math:`(hu, hv)`.
   * - :math:`\mathbf{W}`
     - m/s
     - Wind at 10 m above the water (``flume.surge.wind``, or the file).
   * - :math:`\mathbf{G}`
     - Pa/m
     - Gradient of the air pressure at the surface, :math:`\nabla p_a`
       (``flume.surge.pressure_gradient``, or the file).
   * - :math:`C_d`
     - none
     - Drag coefficient of the wind on the water
       (``flume.surge.drag_coefficient``).
   * - :math:`\rho_a`, :math:`\rho_w`
     - kg/m\ :sup:`3`
     - Density of the air and of the water (``flume.surge.air_density``,
       ``flume.surge.water_density``).
   * - :math:`\boldsymbol{\tau}`
     - m\ :sup:`2`/s\ :sup:`2`
     - Wind stress divided by :math:`\rho_w`.
   * - :math:`\mathbf{s}`
     - none
     - :math:`\mathbf{G} / (\rho_w g)`: the slope of the height of water
       that the air pressure equals.

Wind stress
-----------

**What.** The stress is a source on the discharge
(:doc:`SourceTerms`), named ``wind_stress`` in the list printed at start-up.
It acts after the sources that add or remove water and before Manning
friction.

**Step.** Over the step from :math:`t^n` to :math:`t^{n+1}` every cell
deeper than :math:`h_{\mathrm{dry}}` gains

.. math::

   \Delta \mathbf{q} = \mathbf{K}(t^{n+1}) - \mathbf{K}(t^{n}) , \qquad
   \mathbf{K}(t) = \int_{t_0}^{t} \boldsymbol{\tau}(s)\, ds .

:math:`\boldsymbol{\tau}` is computed at each entry of the table and runs
between the entries as ``flume.surge.interpolation`` says, so
:math:`\mathbf{K}` is a closed form. The implicit friction step
(:ref:`sec:Friction`) then starts from :math:`\mathbf{q} + \Delta\mathbf{q}`.

**Why before friction.** The two steps together are the backward Euler step
of :math:`d\mathbf{q}/dt = \boldsymbol{\tau} - g n^2 |\mathbf{q}| \mathbf{q}
/ h^{7/3}`. Its fixed point is the exact balance

.. math::

   |\mathbf{q}| = \sqrt{\frac{|\boldsymbol{\tau}|\, h^{7/3}}{g\, n^2}} ,

for any step, and the step needs no limit of its own.

Pressure gradient
-----------------

**What.** The pressure term is not a source. With
:math:`\Phi = \mathbf{s} \cdot (\mathbf{x} - \mathbf{x}_c)` and
:math:`\mathbf{x}_c` the centre of the domain,

.. math::

   -g h \nabla z_b - \frac{h}{\rho_w} \mathbf{G}
      = -g h \nabla \left( z_b + \Phi \right) ,

so the explicit stages take :math:`z_b + \Phi` in place of the bed, in the
hydrostatic reconstruction and in the bed-slope term
(:ref:`sec:HydrostaticReconstruction`). The state, the output, the gauges
and the boundary segments keep the bed itself.

**Why.** The scheme keeps still water over any bed at rest. With the
pressure in the bed term it also keeps the surface

.. math::

   \eta + \Phi = \text{constant}
   \quad\Longleftrightarrow\quad
   \nabla \eta = -\frac{\mathbf{G}}{\rho_w g}

at rest to round-off, with a shore: the water stands higher where the
pressure is lower, 1 cm per hPa for :math:`\rho_w g = 9810` Pa/m. A
separate source term would balance the surface slope only to the order of
the scheme.

**Step.** Each stage of the step from :math:`t^n` to :math:`t^{n+1}` takes
the mean of the table over the step,

.. math::

   \bar{\mathbf{s}} = \frac{1}{t^{n+1} - t^n}
      \int_{t^n}^{t^{n+1}} \mathbf{s}(t)\, dt ,

a closed form as :math:`\mathbf{K}` above. In water of one depth the
pressure then adds the integral of the table exactly, held or linear
between the lines, and the scheme keeps its second order. The ghost cells of :math:`z_b + \Phi`
are filled as those of the bed (:doc:`Boundaries`): the mirror cell beside
a wall, the boundary cell beside any other segment, and across a periodic
side the plane goes on, as with ``flume.bed.continue_slope``. A pressure
gradient along a periodic direction therefore drives the water as a bed of
slope :math:`\mathbf{s}` does.

Properties
----------

* Without a ``flume.surge`` key nothing of this page runs, and a run gives
  the same numbers as before.
* A gradient that is zero at every time builds nothing: the explicit stages
  take the bed. A wind that is given is in the list of sources, also when
  it is zero at every time.
* A dry cell gains no discharge from the wind, and the pressure moves no
  water over a dry bed.
* The tables depend on the time only, so a checkpoint holds nothing of
  them. A restart compares the list of sources: a checkpoint of a run with
  a wind restarts only with a wind (``flume.surge.wind`` or
  ``flume.surge.file``), and one without only without. The values of the
  wind and the pressure gradient are not compared: a restart with other
  values runs on with them.
* Inside ERF the keys act as in a stand-alone run. The wind and the surface
  pressure of ERF are not used.
* With a wind and no Manning friction the run prints a note (see the
  limits below).
* Wind and pressure add no water: the water balance has no column for them.

Limitations
-----------

* The wind and the pressure gradient are the same in every cell. Fields
  that vary in space, and the wind and surface pressure of ERF, are not
  part of this model.
* :math:`C_d` is one number. A coefficient that grows with the wind speed
  is not built in.
* The wind is not taken relative to the water, and buildings and terrain do
  not shelter the water.
* The stress acts on the whole depth of every wet cell. A film a little
  deeper than :math:`h_{\mathrm{dry}}` without friction gains speed without
  bound, as the equations say, and shortens the time step: a run with
  wind over a shore and no friction can come to a stop in time. Use Manning
  friction where the wind blows over shallow water. Still water under a
  steady wind holds a small discharge in each cell, of the order of
  :math:`|\boldsymbol{\tau}| \Delta x / \sqrt{g h}`; no water crosses the
  faces.
* The level of a ``stage`` segment is the level of the water at the side.
  It is not raised for the pressure there: add the rise to the level of the
  file. Under a gradient across the side the level holds at the centre of
  the boundary cell, :math:`s \Delta x / 2` from the level at the face. With a pressure gradient along a stage side the one level of the
  segment does not fit the tilted surface, and water moves; split the side
  into segments.
* A pressure gradient cannot be used with weirs (``flume.weirs.names``,
  :ref:`sec:Weirs`): the run stops. The wind stress can.
* Still water under a pressure gradient is exact where the surface can
  tilt. A basin that is periodic along the gradient has no such state.
* The stress is first order in time, as the other sources are. The pressure
  gradient has the order of the scheme; at first order the bed-slope term
  on a plane of slope :math:`s` is low by about
  :math:`s \Delta x / (2 h)` of itself, and in water thinner than
  :math:`s \Delta x` it is :math:`g h^2 / (2 \Delta x)`, as on a bed of
  that slope. Where the depth varies, the momentum that the pressure adds
  differs from :math:`-(h / \rho_w) \mathbf{G}` summed over the cells by
  the same order.
* The stress, not the wind, runs linearly between the lines of a table.
  Over a rise from 0 to 20 m/s between two lines it adds half more than a
  wind that rises linearly would: give lines close in time while the wind
  changes fast.
* The pressure head is added to the bed elevation in the precision of the
  build. A run stops at start-up when the largest rise of the head from
  cell to cell is below 100 times the rounding of the largest bed
  elevation (in single precision, :math:`1.2 \times 10^{-5}` of it): lower
  the datum, or use double precision.
* No Coriolis force and no wave setup.
