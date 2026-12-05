.. _sec:Surge:

Wind and air pressure
=====================

A storm raises the sea in two ways: the wind drags the water along, and the
water rises where the air pressure is low. With a prescribed level at a side
(:ref:`sec:Stage`) these two give a coastal surge. Both are inputs
(``flume.surge.*``): the wind and the gradient of the air pressure, the same
in every cell, constant or from a table in time (:ref:`sec:SurgeFiles`), or
a wind and an air pressure that vary in space, from grids in time
(:ref:`sec:SurgeGrids`, :ref:`sec:SurgeFields` below).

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
     - Wind at 10 m above the water (``flume.surge.wind``, the file or the
       grids).
   * - :math:`\mathbf{G}`
     - Pa/m
     - Gradient of the air pressure at the surface, :math:`\nabla p_a`
       (``flume.surge.pressure_gradient``, the file, or the gradient of the
       pressure :math:`p_a` of the grids).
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
a wall, the copy of the boundary cell beside a ``zero_gradient`` segment,
the continued slope beside any other segment (:ref:`sec:GhostBed`; the
boundary cell with ``flume.bc.extrapolate_bed = 0``), and across a periodic
side the plane goes on, as with ``flume.bed.continue_slope``. A pressure
gradient along a periodic direction therefore drives the water as a bed of
slope :math:`\mathbf{s}` does.

.. _sec:SurgeFields:

Wind and pressure from grids
----------------------------

**What.** ``flume.surge.wind_grids`` and ``flume.surge.pressure_grids``
give :math:`\mathbf{W}` and :math:`p_a` in each cell, from grids at given
times (:ref:`sec:SurgeGrids`). Each entry of an index is mapped to the
solver's cells once, by bilinear interpolation at the cell centres, into a
frame:

.. math::

   \boldsymbol{\tau}_{k,c} = \frac{\rho_a}{\rho_w} C_d
      |\mathbf{W}_{k,c}|\, \mathbf{W}_{k,c} , \qquad
   \Phi_{k,c} = \frac{p_{k,c} - p_\mathrm{ref}}{\rho_w g} ,

with :math:`\mathbf{W}_{k,c}` and :math:`p_{k,c}` the values of entry
:math:`k` interpolated at the centre of cell :math:`c`, and
:math:`p_\mathrm{ref} = 101325` Pa. :math:`\Phi` takes the place of
:math:`\mathbf{s} \cdot (\mathbf{x} - \mathbf{x}_c)` above: the explicit
stages take :math:`z_b + \Phi`, and

.. math::

   -g h \nabla \left( z_b + \Phi \right)
      = -g h \nabla z_b - \frac{h}{\rho_w} \nabla p_a .

**Why bilinear.** A weather grid is coarse next to the cells. The value of
the cell that holds a centre would put a step in the head at each edge of a
grid cell, and a step in :math:`\Phi` is a jump in the force. Bilinear
interpolation gives a head with no steps, and a plane of pressure on any
grid gives the plane of ``flume.surge.pressure_gradient`` to round-off.

**Why** :math:`p_\mathrm{ref}`. A pressure that is the same in every cell
moves no water, so :math:`p_\mathrm{ref}` changes the results by round-off
only. Without it the head would be about 10 m, and it would cost digits of
the bed it is added to. The reference is taken away from the grid values in
double precision, before interpolation.

**Step.** The frames run in time as the table of ``flume.surge.file``:
held or linear between the entries, with the same weights in every cell.
Over a step each cell gains :math:`\Delta \mathbf{q}` of the closed form
above, from its own :math:`\boldsymbol{\tau}_{k,c}`, and each stage takes
the mean of :math:`\Phi` over the step. The bed of the stages is built
again only when the weights of the entries change, so a held frame builds
it once.

**Ghost cells.** The ghost cells of :math:`z_b + \Phi` are filled as
those of the bed: the mirror cell beside a wall, the copy of the boundary
cell beside a ``zero_gradient`` segment and the continued slope beside any
other segment (:ref:`sec:GhostBed`; the boundary cell with
``flume.bc.extrapolate_bed = 0``). Across a periodic side the head of the other
side is copied: there is no plane to go on with.

.. _sec:SurgeERF:

Wind from ERF
-------------

**What.** Inside ERF, ``flume.surge.erf_wind = 1`` takes
:math:`\mathbf{W}` from ERF. After each ERF step the velocity at the
centre of the lowest cell of each column, :math:`\mathbf{u}_1` (the mean
of its two faces in x and of its two faces in y), is brought to 10 m by the
neutral log law,

.. math::

   \mathbf{W} = \frac{\ln (10 / z_0)}{\ln (z_1 / z_0)} \, \mathbf{u}_1 ,

with :math:`z_0` the roughness length (``flume.surge.roughness_length``,
m) and :math:`z_1` the height of the centre of the lowest cell above the
ground of its column, m: the centre's height less the mean height of the
four nodes at the bottom of the cell. The factor is computed once per
column, at the first ERF step, as the terrain does not move. Every flood
cell under the column takes the column's :math:`\mathbf{W}`, and the
stress of each cell is that of the grids,
:math:`\boldsymbol{\tau} = (\rho_a / \rho_w) C_d |\mathbf{W}| \mathbf{W}`,
held over the ERF step.

**Why the lowest cell.** It is the level of the atmosphere next to the
water, and it is the one the flood grid is mapped to for the rain. ERF's
cells are often thicker than 20 m near the ground; the log law brings the
wind to the 10 m height for which :math:`C_d` is given. With :math:`z_1`
above 10 m the factor is below 1.

**Why a tenth.** The factor grows without bound as :math:`z_1` comes down
to :math:`z_0` (it is about 114 at :math:`z_1 = 1.1 z_0` for :math:`z_0 = 0.0002` m), and the log law holds
only well above the roughness length. The run stops, naming
``flume.surge.roughness_length``, unless :math:`z_1 \ge 10 z_0` in every
column; the factor is then at most :math:`\ln (10 / z_0) / \ln 10`.

**Why neutral.** The log law without a stability correction needs no
surface fluxes. Over a sea that is warmer or colder than the air the wind
at 10 m differs from it (see the limits below).

**Step.** A flood step from :math:`t_0` to :math:`t_1` in the ERF step
from :math:`T_0` to :math:`T_1` gains :math:`\boldsymbol{\tau}` times the
length of their overlap. This is the weight a grid entry held from
:math:`T_0` to :math:`T_1` gets with ``flume.surge.interpolation = step``.

**Replay.** With ``flume.surge.wind_replay_file`` the run writes the wind
at 10 m of each ERF step, in x and in y, as ESRI ASCII grids on the flood
cells, with 17 significant digits, and an index of them for
``flume.surge.wind_grids`` (:ref:`sec:SurgeGrids`). Line :math:`n` holds
:math:`T_0` of step :math:`n` and its two grids; the index ends with a line
of two grids of zero at the end of the last step. A stand-alone run with
the same grid, ``flume.surge.interpolation = step`` and the same
``flume.surge.drag_coefficient``, ``.air_density`` and ``.water_density``
reads them back to the same values in every cell. It gives the coupled flood
to the bit when its flood steps end where the coupled ones do:
``flume.max_dt`` equal to ERF's step to the bit, and FLUME's own step not
shorter than that. In single precision ERF hands over its step as a float,
so the step must be exact in binary (such as 0.25 s). The checkpoint holds the state of the index,
so a restart cuts it back to what the run had written then and goes on; a
restart stops when the index does not hold that, and when the checkpoint
was written without ``flume.surge.wind_replay_file``.

.. _sec:SurgeERFPressure:

Pressure from ERF
-----------------

**What.** Inside ERF, ``flume.surge.erf_pressure = 1`` takes :math:`p_a`
from ERF. After each ERF step ERF hands over :math:`p_s`, the pressure at
the ground of each column: the pressure of its lowest cell plus
:math:`\rho g` times the height of that cell's centre above the ground, as
ERF's 2D plotfile field ``surf_pres``. FLUME brings it to its datum,
:math:`z = 0`, with the hydrostatic pressure of air of one density,

.. math::

   p_0 = p_s + \rho_a g z_g ,

with :math:`\rho_a` the air density (``flume.surge.air_density``,
kg/m\ :sup:`3`), :math:`g` = ``flume.gravity`` and :math:`z_g` the height of
the ground of the column, m: the mean height of the four nodes at the
bottom of its lowest cell, as for the wind. :math:`p_0` is then
interpolated bilinearly between the column centres to the centre of each
flood cell, and the head of each cell is that of the grids,
:math:`\Phi = (p - p_\mathrm{ref}) / (\rho_w g)`, taken in double
precision and held over the ERF step.

**Why the datum.** Over ground of varying height :math:`p_s` carries the
change of the hydrostatic pressure with height, about 12 Pa per m. As a
head that is 1.2 mm per m of relief: a force that drives water from low
ground to high ground, towards the lower pressure, under air at rest. Brought to one level, a pressure
at rest is the same in every column and moves no water.

**Why** :math:`\rho_a`. It is the density the wind stress takes, so a run
has one air density. The air near the ground can differ from 1.225
kg/m\ :sup:`3` by 0.1 kg/m\ :sup:`3` or more (warm, moist air is lighter);
each 0.05 kg/m\ :sup:`3` gives about 4.9 Pa (0.5 mm of head) per 10 m of
ground height. Against a hydrostatic reduction of a standard atmosphere
at 15 °C the error is under 1 mm of head up to 100 m of ground and about
14 mm at 500 m; at 30 °C or -5 °C it is about 7 to 9 mm at 100 m and 30
to 45 mm at 500 m. Set ``flume.surge.air_density`` to the density of the
air near the ground where the relief is large.

**Why bilinear.** As for the grids: the value of the column that holds a
centre would put a step in the head at each edge of a column. With an odd
``erf.flood.grid_ratio`` the flood cell at the centre of a column takes the
column's value, and with a ratio of 1 every cell does. Beyond an edge of the
flood region the columns are those across a periodic side where the region
spans a periodic domain, and otherwise the column at the edge, held. The
result does not depend on how the region is cut into boxes.

**Step.** Each flood step lies in one ERF step and takes the head of that
step. This is the head a grid held over the ERF step gives with
``flume.surge.interpolation = step``.

**Range.** The run stops, naming ``flume.surge.erf_pressure``, when
:math:`p_0` of a cell is not a number or is outside 80000 to 110000 Pa, the
range of the pressure grids.

**Replay.** With ``flume.surge.pressure_replay_file`` the run writes the
pressure :math:`p` of each ERF step, on the flood cells after the
interpolation, as ESRI ASCII grids with 17 significant digits, and an index
of them for ``flume.surge.pressure_grids`` (:ref:`sec:SurgeGrids`). Line
:math:`n` holds :math:`T_0` of step :math:`n` and its grid; the index ends
with a grid of :math:`p_\mathrm{ref}` (a head of 0) at the end of the last
step. A stand-alone run with the same grid, ``flume.surge.interpolation =
step`` and the same ``flume.surge.water_density`` gives each cell the same
head, and so the coupled flood to the bit, on the conditions of the wind
replay above (the flood steps end where the coupled ones do). In single
precision the replay can stop where the coupled run went on: the replay
checks the rise of the head of its grids (:ref:`sec:SurgeGrids`), which the
coupled run cannot check at start-up and only notes (Limitations). A checkpoint
and a restart treat the index as that of the wind.

**Finer level.** With the flood grid on a level below the finest level
at start-up (``erf.flood.anchor_level`` set below it), ERF hands over
the pressure of the flood grid's level before the finer level averages down
onto it. FLUME prints a note. In ``erf_flume_surge_pressure_note``'s
atmosphere with the flood on level 0 under the patch of level 1, the two
differ by up to 5.5 Pa (0.6 mm of head) over the first 10 s.

Properties
----------

* Without a ``flume.surge`` key nothing of this page runs, and a run gives
  the same numbers as before. The constant and the table give the same
  numbers as before the grids were added.
* Grids of a plane of pressure keep the surface of the same
  ``flume.surge.pressure_gradient`` at rest, and grids of a wind that is
  the same in every cell give the closed form of the same table.
* A gradient that is zero at every time builds nothing: the explicit stages
  take the bed. A wind that is given is in the list of sources, also when
  it is zero at every time.
* A dry cell gains no discharge from the wind, and the pressure moves no
  water over a dry bed.
* The tables depend on the time only, so a checkpoint holds nothing of
  them. A restart compares the list of sources: a checkpoint of a run with
  a wind restarts only with a wind (``flume.surge.wind``,
  ``flume.surge.file``, ``flume.surge.wind_grids`` or
  ``flume.surge.erf_wind``), and one without only without. The values of the wind and the pressure, and the grids, are not
  compared: a restart with others runs on with them.
* Inside ERF the keys act as in a stand-alone run. With
  ``flume.surge.erf_wind = 1`` the wind is ERF's, and with
  ``flume.surge.erf_pressure = 1`` the air pressure is ERF's.
* With ``flume.surge.erf_wind = 1`` over a uniform wind the factor of the
  log law and the steady discharge are those of the closed form
  (``erf_flume_surge_wind``), and its replay gives the coupled flood to the
  bit (``erf_flume_surge_wind_replay``).
* With ``flume.surge.erf_pressure = 1`` over a hill the pressure of each
  flood cell is ERF's ``surf_pres`` brought to the datum and interpolated,
  to :math:`10^{-12}` of itself, on a periodic level 0
  (``erf_flume_surge_pressure``) and on a refined patch whose edges hold
  (``erf_flume_surge_pressure_patch``); its replay gives the coupled flood
  to the bit, and a restart writes the same index and grids.
* With a wind and no Manning friction the run prints a note (see the
  limits below).
* Wind and pressure add no water: the water balance has no column for them.

Limitations
-----------

* The pressure from ERF is brought to the datum with one air density,
  ``flume.surge.air_density``, not ERF's own density of the air below the
  ground's height. The error grows with the height of the ground and with
  the gap between the two densities: about 0.5 mm of head per 10 m for
  each 0.05 kg/m\ :sup:`3` (Why :math:`\rho_a` above). The force of the air's weight on a sloping water surface,
  :math:`\rho_a g \nabla \eta`, about 1/800 of that of the water, is left
  out, as everywhere on this page.
* Under a finer level ERF hands over the pressure of the flood grid's level
  before the finer level averages down onto it; leave
  ``erf.flood.anchor_level`` unset to put the flood grid on the finest
  level.
* In single precision the rise check of the pressure head (below) cannot be
  made for ERF's pressure, which is not known at start-up; the run prints a
  note with the rise below which the head is not held.
* The wind from ERF is that of the lowest cell, brought to 10 m by the
  neutral log law with one roughness length. Stability, a roughness that
  grows with the waves (Charnock) and the drag of land are not built in.
  The wind of a column is the same in all the flood cells under it, so it
  changes in steps at the edges of ERF's columns.
* ``flume.surge.erf_wind`` and ``flume.surge.erf_pressure`` need terrain
  that does not move (``erf.terrain_type = None`` or ``StaticFittedMesh``).
* The log law holds in the surface layer, about the lowest tenth of the
  boundary layer. Over ERF cells much thicker near the ground (:math:`z_1`
  of 50 m or more) the wind at 10 m is a coarse estimate.
* When ERF runs its own surface layer (``erf.most.z0``),
  ``flume.surge.roughness_length`` should be the same, so that the wind at
  10 m follows ERF's own profile. FLUME does not read ``erf.most.z0``.
* The 10 m are above ERF's ground, not above FLUME's water surface; the two
  differ by the depth of the flood.
* With buildings in ERF (``erf.buildings_type = ImmersedForcing``) the lowest
  cell of a column can lie in a building, where the wind is near zero. FLUME
  does not check this.
* The grids are mapped to the cells by bilinear interpolation at the cell
  centres. Detail finer than a few cells of a grid is smoothed, and a
  grid's value is not conserved over a cell.
* Across a periodic side the head is copied from the other side. Still
  water with the surface :math:`L - \Phi` stays at rest also when the
  field does not match there, but water that moves feels a jump in the
  force at the seam. A plane of pressure along a periodic direction needs
  ``flume.surge.pressure_gradient``, which goes on across the side.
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
* A pressure that varies (a pressure gradient, pressure grids or
  ``flume.surge.erf_pressure = 1``) cannot be used with weirs
  (``flume.weirs.names``, :ref:`sec:Weirs`) or bridges
  (``flume.bridges.names``, :ref:`sec:Bridges`): the run stops. The wind
  stress can.
* Still water under a pressure gradient is exact where the surface can
  tilt. A basin that is periodic along a uniform gradient has no such
  state.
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
  the datum, or use double precision. With grids the check takes the
  largest rise of any cell at any entry, in x and in y; a smaller rise
  elsewhere in the field is held to that rounding.
* No Coriolis force and no wave setup.
