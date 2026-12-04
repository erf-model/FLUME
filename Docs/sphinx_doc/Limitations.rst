.. _sec:Limitations:

Limitations
===========

This page collects what a FLUME run requires, what it does not model, and
where results need care. Each section links to the page that gives the
detail; the lists there are complete, and this page keeps the items a user
is most likely to meet.

Run requirements
----------------

The run checks these at start-up and stops, naming the input, when one is
not met. :ref:`sec:InputChecks` lists the checks that apply to every key.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Requirement
     - Detail
   * - Known keys only
     - An unknown key in the ``flume`` namespace stops the run at start-up;
       an unused key in another namespace stops it at the end, after the
       output (:ref:`sec:InputChecks`).
   * - Scheme order and CFL
     - ``flume.order`` is 1 or 2. ``flume.cfl`` is in (0, 1], and at most
       0.5 at second order. ``flume.wet_bed_slope`` and
       ``flume.sources_in_stages`` need second order.
   * - Finite bed and state
     - The bed and the initial state must be finite in every cell; a raster
       cell that reads ``NODATA`` stops the run. Before every step the depth
       must be finite and not negative.
   * - A stop time for a dry start
     - A dry domain with ``flume.max_step`` alone and no rain ahead needs
       ``flume.stop_time`` (:ref:`sec:DryDomain`).
   * - Segments
     - A boundary segment may not lie on a periodic side. At second order a
       ``stage``, ``normal_depth`` or ``rating_curve`` segment needs at least
       two cells along its side. A ``normal_depth`` segment needs a Manning
       coefficient above 0 in every boundary cell.
   * - Structures on their own cells
     - The two ends of a pump or a culvert are in different cells, and none
       is a building cell; a culvert invert is at or above both beds. An
       inflow, an inlet, a channel cell and a sewer node are not in
       building cells. Two weirs with one cell between them stop the run. A weir or a
       bridge may not lie on a side of the domain.
   * - No air pressure that varies with weirs, bridges or channels
     - A pressure gradient, pressure grids or ``flume.surge.erf_pressure = 1``
       cannot be combined with weirs, bridges or sub-grid channels
       (:ref:`sec:Weirs`, :ref:`sec:Bridges`, :ref:`sec:Channels`). The wind
       stress can.
   * - Drainage network
     - A build with ``FLUME_WITH_SWMM=ON`` and SWMM 5.2. The ``.inp`` file
       uses CMS flow units and ``ALLOW_PONDING NO``, and has no
       ``[INLET_USAGE]`` and no ``[EVENTS]`` (:ref:`sec:Sewer`).
   * - Inside ERF
     - ERF sets the grid, the output, the restart and the stop time; FLUME's
       own keys for them stop the run. ERF's terrain must not move
       (``erf.terrain_type = None`` or ``StaticFittedMesh``)
       (:ref:`sec:InsideERF`).

Grid and scheme
---------------

See :doc:`theory/Discretization`, :doc:`theory/WettingDrying` and
:doc:`theory/TimeStep`.

- **One uniform grid.** FLUME has no mesh refinement of its own; every cell
  has the same size.
- **Sources are first order in time.** Rain, inflows, losses, inlets, pumps,
  culverts, evaporation and friction are first order in time at both orders
  of the scheme (:doc:`theory/SourceTerms`).
- **Shorelines.** The first-order scheme damps a moving shoreline; the
  second-order scheme much less. A retreating shore leaves a film at or
  below the dry depth, which stays until water flows over it again.
- **Thin flow down steep beds.** Where the bed steps up by at least the
  lower depth, the hydrostatic reconstruction drives a thin flow too weakly
  (:ref:`sec:HydrostaticReconstruction`).
- **Single precision.** Coordinates of the size of UTM eastings are held to
  about 0.5 m, and elevations to about :math:`6 \times 10^{-8}|z|`
  (:doc:`InputFiles`). Use shifted coordinates, or double precision.

Terrain and buildings
---------------------

See :doc:`theory/Terrain`, :doc:`InputFiles` and :doc:`Preprocessing`.

- **No porosity.** A building narrower than a cell is lost or widened to a
  cell. A wall or levee narrower than a cell is lowered in the cell-average
  bed; a weir along cell faces (:ref:`sec:Weirs`) keeps its crest.
- **Rasters are not reprojected.** A raster is on the coordinates of the
  run, in metres, and holds the whole domain. One rank reads it, so it
  must fit in the memory of one rank. On a periodic domain it is not
  wrapped.
- **One vertical datum.** The bed keeps the datum of its source (NAVD88 for
  3DEP). Tide, boundary, sewer invert and critical levels must use the same
  datum (:ref:`sec:Datum`).
- **Bare-earth terrain.** 3DEP is hydro-flattened: water bodies have no
  bathymetry, and culverts under embankments are absent.

Rain and losses
---------------

See :doc:`theory/SourceTerms`.

- **One storm.** Infiltration and the canopy store do not recover between
  storms: the soil does not drain and the leaves do not dry.
- **Green-Ampt** leaves the ponded depth out of the head, so its loss is low
  under deep ponding. The **curve number** does not infiltrate water that
  runs on from other cells.
- **Canopy capacity** is an input, not derived from leaf area or land
  cover. Water that runs on is not intercepted.
- **Evaporation** takes a prescribed rate from surface water only; it does
  not use radiation, wind, humidity or ERF's surface fluxes.
- **Gridded rain** files must not change during the run.

Inlets and the drainage network
-------------------------------

See :ref:`sec:Drains` and :ref:`sec:Sewer`.

- **Cell means.** An inlet sees the depth and speed of its cell, not those
  over the grate.
- **Sag grates only** for ``weir_orifice``: no approach flow, clogging
  factor or curb opening. The ``approach_flow`` law is empirical, meant to
  be calibrated, and used outside its fitted Froude range of 0.05–0.89.
- **No backflow through an inlet,** and no limit from the pipes below:
  an inlet takes its capacity while its cell is wet. With a network, what a
  full node cannot hold comes back at the node.
- **Exchange.** With ``exchange = overflow`` (the default) water returns
  only at overflowing nodes. With ``exchange = head`` the exchange uses the
  levels at the start of each SWMM step.
- **One network per run.** SWMM keeps its state in global variables.
  SWMM's subcatchments still run, so rain can be counted twice; their count
  is printed at start-up.

Pumps, culverts, weirs and bridges
----------------------------------

See :ref:`sec:Pumps`, :ref:`sec:Culverts`, :doc:`theory/Weirs` and
:doc:`theory/Bridges`.

- **One cell per end.** A pump or culvert reads the level of one cell,
  which holds the scheme's drawdown or mound: a pump meets its off level
  early, and an on/off band narrower than the drawdown makes it chatter.
- **No momentum, no travel time.** Water leaves a pump or culvert outlet at
  rest, at once.
- **Culverts** have one loss coefficient and a rectangular barrel, with no
  inlet or outlet control.
- **Along cell faces.** A weir or bridge oblique to the grid is given in
  pieces along x and y; an oblique weir's crest is then longer than the
  line, by up to :math:`\sqrt{2}`.
- **Heads from the cell beside.** Weirs and bridges take the head of the
  cell beside them and leave the approach velocity out. Near equal levels
  the discharge depends on ``flume.cfl``.
- **No erosion.** A breach falls linearly once started; it does not widen
  with the flow. Buildings and the bed do not breach.
- **Bridges** have no piers: below the low chord the opening does not
  narrow the flow.

Rivers
------

See :doc:`theory/Channels`.

- **Rectangular channels** on square cells, through cell faces, not
  corners. Channels do not join: each has its own inflow and outlet.
- A channel starts dry or from the level surface, at rest.

Boundaries
----------

See :doc:`theory/Boundaries`.

- **Cells no segment covers are walls.**
- **Outflow does not let water in.** A tide or surge needs a ``stage``
  segment.
- **One level, one discharge, one curve per segment.** A discharge enters
  uniformly across its segment, along the normal. A ``stage`` segment has
  one level along its length.
- **Normal depth and rating curves** let no water in and do not act on
  supercritical flow.
- **A zero_gradient side can draw water in;** the water balance counts it.

Surge
-----

See :doc:`theory/Surge`.

- **One drag coefficient,** and the wind is not taken relative to the
  water. Buildings and terrain do not shelter the water.
- **Wind over shallow water needs friction.** Without Manning friction a
  thin film under wind gains speed without bound and shortens the step.
- **Wind from ERF** is that of the lowest cell brought to 10 m by a neutral
  log law with one roughness length.

Inside ERF
----------

See :ref:`sec:CouplingLimits`.

- **One rectangle, one level.** The flood grid covers one rectangular region
  of one level, with static refinement.
- **One way.** ERF gives FLUME rain, wind, pressure and terrain; the flood
  does not change ERF's surface.
- **No snowpack.** Frozen precipitation becomes water in the step it falls.
- **ERF's buildings are not FLUME's.** ``erf.buildings_type`` is not taken
  into the bed; give ``flume.buildings.file``.

Output and restart
------------------

See :ref:`sec:Output` and :ref:`sec:Restart`.

- **Step-end maps.** Flood maps follow the state at the end of each step,
  so an arrival time is up to one step late and a peak inside a step is
  missed.
- **Gauges read the nearest cell,** with no interpolation.
- **Some changes are not checked on restart.** A restart stops when the
  grid, the sources or the structures change, but not when the CFL, a
  Manning value, rain, soil or a hydrograph file changes
  (:ref:`sec:Restart`).
- **Another rank count** on restart gives a water-balance log equal to
  round-off, not bit for bit; the state is the same to the last bit.

.. _sec:LimitsBuild:

Build, platforms and CI
-----------------------

See :doc:`Building` and :doc:`Testing`.

- **No OpenMP.** ``FLUME_OMP=ON`` stops the configure step. FLUME runs on
  MPI ranks and GPUs.
- **GPU builds are compiled, not run, in CI.** CUDA, HIP and SYCL compile
  and link only; the hosted runners have no GPU.
- **CI runs on Linux only.** macOS, Windows and MSVC are not tested.
- **Single precision is tested on one rank only,** without MPI.
- **SWMM is tested with GCC, MPI and double precision only.**
- **The preprocessing tools' tests do not run in CI;** they need Python
  packages the CI does not install.

Preprocessing tools
-------------------

See :doc:`Preprocessing`.

- **United States data.** The rasters come from 3DEP, NLCD and SSURGO; the
  design storms from NOAA Atlas 14; radar rain from MRMS.
- **No datum conversion.** The tools assume NAVD88 and do not convert.
- **No built-in Manning or soil tables.** The tables are inputs.
