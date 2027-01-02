.. _sec:Limitations:

Limitations
===========

This page collects what a FLUME run requires, what it does not model, and
where results need care. Each section links to the page that gives the
detail; the lists there are complete, and this page keeps the items a user
is most likely to meet.

Run requirements
----------------

The run checks these at start-up (or, where a row says so, during the run)
and stops with a message when one is not met. :ref:`sec:InputChecks`
lists the checks that apply to every key.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Requirement
     - Detail
   * - Known keys only
     - An unknown key in the ``flume`` namespace stops the run at start-up;
       in a stand-alone run, an unused key in another namespace stops it at
       the end, after the output (:ref:`sec:InputChecks`).
   * - Scheme order and CFL
     - ``flume.order`` is 1 or 2. ``flume.cfl`` is in (0, 1], and at most
       0.5 at second order. ``flume.wet_bed_slope`` and
       ``flume.sources_in_stages``, given at first order, stop the run.
       ``flume.subcell_reconstruction`` is 0 or 1; given at second order it
       stops the run, and 1 stops it with weirs, bridges or a discharge
       segment.
   * - Finite bed and state
     - The bed and the initial state must be finite in every cell; a cell
       that reads a ``NODATA`` raster cell stops the run. Before every step
       and every plotfile the depth must be finite and not negative.
   * - A stop time for a dry start
     - A dry domain with ``flume.max_step`` alone and no rain ahead needs
       ``flume.stop_time`` (:ref:`sec:DryDomain`).
   * - Segments
     - A boundary segment may not lie on a periodic side. At second order a
       ``stage``, ``normal_depth`` or ``rating_curve`` segment needs the domain
       to be at least two cells across, normal to its side. A
       ``normal_depth`` segment needs a Manning coefficient above 0 in every
       boundary cell.
   * - Structures on their own cells
     - The two ends of a pump or a culvert are in different cells, and none
       is a building cell. A culvert invert, a weir crest and a breach base
       are at or above the beds beside them; a bridge low chord is above
       them; a pump's off level is at or above its intake bed. An
       inflow, an inlet, a channel cell and a sewer node are not in
       building cells. A weir or a bridge may not lie on a side of the
       domain or beside a building cell. Two weirs or bridges with one cell
       between them, and a cell beside both a weir and a bridge (unless the
       two lie end to end on one grid line), stop the run.
   * - No air pressure that varies with weirs, bridges or channels
     - A pressure gradient other than 0 (``flume.surge.pressure_gradient``,
       or in the table of ``flume.surge.file``), pressure grids or
       ``flume.surge.erf_pressure = 1`` cannot be combined with weirs,
       bridges or sub-grid channels (:ref:`sec:Weirs`, :ref:`sec:Bridges`,
       :ref:`sec:Channels`). The wind stress can.
   * - Burn severity
     - A severity grid needs its table, every cell of class 0 to 3, and no
       curve-number infiltration. A factor other than 1 needs the process it
       acts on (:ref:`sec:BurnSeverity`). Recovery needs its law, its table and
       the time since the fire, all three (:ref:`burn recovery
       <sec:BurnRecovery>`).
   * - Suspended sediment
     - The seven physical keys together; erosion above 0 needs Manning
       friction. Not with culverts, pumps, storm-drain inlets, a drainage
       network or sub-grid channels; with the bed changing also not with
       weirs, bridges, buildings, gauges with critical levels,
       ``normal_depth`` or ``rating_curve`` segments, an air pressure or
       ERF's terrain (:ref:`sec:InputsSediment`).
   * - Debris-flow friction
     - ``flume.friction.model = quadratic`` needs its yield stress and
       viscosity laws, a Manning coefficient and a concentration;
       ``voellmy`` needs :math:`\mu` and :math:`\xi` and no Manning
       coefficient. ``flume.debris.concentration`` is not used with the
       sediment keys (:ref:`sec:InputsDebris`).
   * - Drainage network
     - A build with ``FLUME_WITH_SWMM=ON`` and SWMM 5.2. The ``.inp`` file
       uses CMS flow units and ``ALLOW_PONDING NO``, and has no
       ``[INLET_USAGE]`` and no ``[EVENTS]``.
       ``flume.sewer.exchange = head`` needs ``FLOW_ROUTING DYNWAVE``. The
       SWMM run must last to ``flume.stop_time``; the run stops at start-up
       otherwise, and during the run if it goes past the SWMM end
       (:ref:`sec:Sewer`).
   * - Inside ERF
     - ERF sets the grid, the output, the restart and the stop time; FLUME's
       own keys for them stop the run. With ``flume.bed.erf_terrain = 1``,
       ``flume.surge.erf_wind = 1`` or ``flume.surge.erf_pressure = 1``,
       ERF's terrain must not move (``erf.terrain_type = None`` or
       ``StaticFittedMesh``). The anchor region is one rectangle, its boxes
       are not split in z, and a level above 0 is not regridded.
       ``flume.rain.type = microphysics`` needs a moisture model with
       surface precipitation (:ref:`sec:InsideERF`,
       :ref:`sec:CouplingLimits`).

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
- **Thin flow down steep beds at first order.** Where the bed rises at a
  face by at least the depth of the lower cell, the hydrostatic
  reconstruction drives a thin flow too weakly
  (:ref:`sec:HydrostaticReconstruction`). The answer then does not depend
  on the slope. On planes of 30 to 60 % under 100 mm/h, ``flume.order = 1``
  (the default) stores 38 to 87 % too much water on cells of 5 to 0.3 m,
  and the error falls only slowly with the cell; order 2 is within 1.4 %
  on 5 m and 0.4 % on 2.5 m (:ref:`sec:SteepPlanes`).
  ``flume.subcell_reconstruction = 1`` brings order 1 to 3.9 % on 5 m and
  2.0 % on 2.5 m; it is off by default, so as not to change answers. See
  also **First-order friction on slopes** below.
- **The subcell term on fine cells.** With
  ``flume.subcell_reconstruction = 1`` the error of a thin film does not
  fall steadily with the cell: it falls while the bed drop over a cell is
  far above the depth, then grows towards the cell size at which the drop
  equals the depth, where the slope term is half what it should be, as it
  is without the option. On the 30 % plane the storage error is 1.2 % on
  1.25 m and grows below 0.6 m (:ref:`sec:SubcellReconstruction`). The
  option is not available at second order, nor with weirs, bridges or
  discharge segments.
- **The subcell term at large drops.** With
  ``flume.subcell_reconstruction = 1`` a thin film on a cell above a drop
  of many metres (a cliff, a wall, a building given as raised bed) is
  pushed over the edge with the full drop. Without friction the water
  leaves at about :math:`\sqrt{g\,\Delta z}` (17 m/s off a 30 m roof),
  and in its first step it can gain :math:`0.5\sqrt{g}\,\Delta z /
  \sqrt{h}`, far above free fall for a film of 0.1 mm. Depth stays
  non-negative and the run stays stable, but the time step falls with the
  speed: in a 1D check of rain on a 30 m roof on 0.5 m cells, at least 67
  times as many steps. Manning friction keeps the speeds below free fall
  (at most 0.63 of it with n = 0.05) but still costs up to 7 times the
  steps. Keep the option off for decks with buildings or cliffs, or check
  the time step.
- **Rain after the stages on steep slopes.** With
  ``flume.sources_in_stages = 0`` Manning friction acts only after the
  two stages, so a thin film on a steep slope accelerates through both
  stages with nothing to slow it. On the
  catchment of :ref:`sec:BurnScarExample` (slopes of 30 to 60 %) the
  unburned runoff is 5.5 times that of the default at CFL 0.45 and falls
  slowly as the step shrinks; keep the default ``1``.
- **First-order friction on slopes.** At first order, uniform flow down a
  plane of slope :math:`S` is low by about :math:`S \Delta x / (4h)`, and
  a film thinner than :math:`S \Delta x` is driven much too weakly. The
  second order is exact on a plane: use ``flume.order = 2`` for thin flow
  on steep ground (:ref:`sec:Friction`; numbers for slopes of 30 to 60 %
  under **Thin flow down steep beds at first order** above).
- **Single precision.** Coordinates of the size of UTM northings (4.4e6 m)
  are 0.5 m apart, and elevations are held to about
  :math:`6 \times 10^{-8}|z|` (:ref:`sec:Precision`). Use corners near
  the origin, or double precision.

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

- **Sinks under deep water in single precision.** Infiltration, the drain
  inlets and evaporation take their loss from the depth. A loss per step
  below half the rounding of the depth (about :math:`6 \times 10^{-8} h`)
  is not taken and is not carried to the next step. Under 37 m of water
  with a conductivity of 7 mm/h, 10000 s infiltrate 5.1 mm in single
  precision and 49.8 mm in double; a soil layer
  (``flume.soil_water.type = column`` or ``lateral``) under such water may not fill. The
  water balance still closes. Use double precision for sinks under deep
  water.
- **One storm.** By default infiltration and the canopy store do not
  recover between storms: the Green-Ampt infiltrated depth does not fall
  (also with ``flume.soil_water.type = column`` or ``lateral``, whose soil layer does
  drain) and the leaves do not dry.
  ``flume.infiltration.green_ampt.recovery = swmm``
  (:ref:`sec:GreenAmptRecovery`) lets the Green-Ampt capacity recover in
  cells with no water on them. It is an empirical routine with no link to
  evaporation, and the moisture deficit recovers no further than its
  starting value. With ``flume.infiltration.type = sma``
  (:ref:`sec:SmaInfiltration`) the capacity follows the water of the soil
  layer and rises as the layer drains. The curve number and the canopy
  have no recovery.
- **Soil water.** By default (``flume.soil_water.type = none``)
  infiltrated water leaves the model: the soil never fills, and nothing
  flows back to the channels. In basins whose flood comes from shallow
  soils that fill (saturation excess) or drain to the streams (subsurface
  stormflow), that run gives far too little flow; on Bear Creek in
  September 2013, Green-Ampt from SSURGO takes almost all the rain
  (:ref:`sec:BearCreek`). ``column`` (:ref:`sec:SoilWater`) gives the soil a
  capacity and returns water from a lower store, but to the cell above it:
  water does not flow through the soil down the slope. All the water of
  that layer drains (no field capacity), so its inputs should be the
  drainable water only. The lower store starts empty unless
  ``flume.soil_water.lower_initial`` gives its water. The channels start
  dry either way: with the key, water returns to every cell from the first
  step, but where the soil has room it soaks in again before it reaches a
  channel. ``flume.soil_water.stream_file`` (:ref:`sec:SoilStream`, off by
  default) hands the water of the lower store to stream cells instead, on
  the same step; the level of the stream does not act on that store, and
  stream water can soak in again. ``lateral`` (:ref:`sec:SoilLateral`) adds flow of
  the soil layer down the slope of the bed and returns water where a layer
  is full. It follows the bed, not the water table (no flow on flat
  ground, no backwater in the soil), is of first order and spreads a front
  as a donor-cell scheme does, and lets no soil water through the sides of
  the domain. On Bear Creek over the whole storm ``column`` gives almost
  no flow at the gauge (the returned water soaks in again on the slopes)
  and ``lateral`` gives 0.69 of the event volume with a Nash-Sutcliffe
  efficiency of 0.52 but no flow for the first 106 hours, with values
  chosen with that record in hand, one transmissivity run and one grid of
  30 m (:ref:`sec:BearCreek`): one fit on one storm, not a validation.
  Part of that delay is the prepared case: the bed keeps the depressions
  of the 30 m elevation model (one on the main stem fills before the flow
  arrives) and the creek cells have the Manning value of their land cover.
  With the streams cut through the depressions and a channel Manning
  value of 0.08 on them (``--breach-streams``, ``--stream-manning``,
  :ref:`sec:Preprocessing`), one more run has flow from 63 hours and 0.82
  of the event volume, but a peak 2.2 times the observed one, 4 hours
  early, and an efficiency of 0.53. With the Green-Ampt conductivity
  from SSURGO's own values as well (``--conductivity ssurgo`` of the
  case's prepare script, basin mean 77 mm/h in place of 8.4), one more
  run has the main peak 13 % below the observed one and 15 minutes after
  it and an efficiency of 0.77, with 0.72 of the event volume and a last
  rise still too high and too early. The Green-Ampt conductivity from a
  texture table can be several times below what forest soils take; the
  prepare tools have no general option for it, only the scripts of the
  two gauged-basin cases (``tools/flume_prep/gauged_basin.py``).
  The same values, unchanged, on North Clear Creek, 14 km away in the
  same storm, give 4.2 times the recorded event volume and an efficiency
  of -28 (:ref:`sec:NorthClearCreek`): the soil-water values are fitted
  for a basin and do not transfer to its neighbour. The model gives both
  basins about the same share of the rain as runoff (14 % on Bear Creek,
  17 % on North Clear Creek), where the records have 19 and 4 %.
  The result of ``lateral`` also depends on the grid: with the same
  values on cells of 60 m the water at the gauge falls by a factor of 2.3
  on Bear Creek and 2.5 on North Clear Creek, and the Bear Creek
  efficiency goes from 0.77 to -0.12. The water returned where a soil
  layer is full halves, and the 60 m beds have about three times the
  volume of closed hollows; the return of the lower store changes
  little. No grid finer than 30 m was run; the same reasoning points to
  more returned water on a finer grid. Fitted soil-water values hold for
  the grid they were fitted on. ``flume.soil_water.valley_width``
  (:ref:`sec:SoilValley`, off by default) reduces this: with 10 m the
  water at the gauge at 30 m is 1.12 (Bear Creek) and 1.27 (North Clear
  Creek) times that at 60 m. It does not remove it, and its width is one
  more value to choose. Four values fitted to North Clear Creek's own record
  with the width give 1.27 times its volume and an efficiency of -0.14 at
  30 m (0.44 at 60 m, where they were fitted); a new fit on Bear Creek
  lowered its efficiency. Such values are a calibration for one basin and one
  storm, quite different sets can score alike, and a basin without a
  gauge has no values to take.
  With a deep fraction of 0 the stores return all their water in time,
  while the two gauges passed 49 and 13 % of the rain in 53 days: the
  Bear Creek values, fitted on 180 h, do not hold for the weeks after.
  Nor do they hold for most other storms there: unchanged, on eight
  smaller storms chosen by a rule, on cells of 60 m, they give an
  efficiency of 0.83 in one and 0.15 or less in the others, with peaks too
  low in those seven (three of the seven also at 30 m: 0.29 or less). The
  layer starts empty unless the user gives its water, and a layer half
  full at the start gives more than the event volume in the three storms
  tried (0.16, 1.16 and 1.44 of the whole flow, starting flow included).
  ``tools/prepare_soil_start.py`` works that water out from the rain before
  and nine storms rerun from it
  change little, and the seven that fit badly still do
  (:ref:`sec:SoilStartPrep`).
  In one run of 90 days before a storm of 1999, ``stream_file`` gives the
  creek 0.32 of the gauge's water, where the run without it has almost none,
  and then three times the gauge's water in the storm: with these soil values
  it does not make the storm fit (:ref:`sec:BearCreek`).
  With the return time and the deep fraction from dry-weather flow (1604 h,
  0.91), stream cells without a soil layer and the lower store set to the
  gauge's flow before each of nine storms, the volume is within 0.75 to 1.30 of the
  gauge's, but the efficiency on the whole flow is above 0 in two only. The
  90-day run, which takes nothing from the gauge, has 0.03 of its water, and
  0.05 with stores warmed up over two years (:ref:`sec:BearCreekWarmUp`): a long
  run that makes its own base flow is not something these stores do with these
  values. With a deep fraction of 0.47, fitted to the same gauge over other years
  without setting the stores from it, the run has 0.51 of the water. Its daily
  efficiency is still below 0 (-0.55), and the storm after it fits worse: 1.27 times the
  volume in place of 0.77 (:ref:`sec:BearCreekFreeRun`). There
  is no snow: most of the water of that warm-up is the precipitation of April
  1999, taken as rain on the day it fell. A store of snow and a loss of a fixed
  amount a day were tried outside FLUME on two creeks; neither does better on both, and
  neither is in FLUME (:ref:`sec:BearCreekSnowLoss`). With the deep fraction a free run has
  too much water in dry years and too little in wet ones.
  The same set-up on three storms of 2021 gives 1.08, 1.69 and 10.9 times the
  gauge's peak with AORC rain and 0.80, 4.25 and 15.8 with radar rain
  (:ref:`sec:BearCreekFlash`). Two trials on the last, a short and hard storm, lower it
  from 10.9 to 4.7 times: less rain on stream cells, which are much wider than the creek,
  and a higher conductivity for forest soil. The rest is not explained.
- **SMA infiltration** (``flume.infiltration.type = sma``,
  :ref:`sec:SmaInfiltration`) is the linear capacity law
  :math:`f_{\max} (1 - S/C)` alone: no suction, no ponded head, no burn
  factor, and not the other parts of the HEC-HMS method it comes from
  (tension zone, surface storage, a capacity of the groundwater layer;
  evaporation from the soil layer is an option with another law,
  :ref:`sec:SoilEvaporation`). HEC-HMS steps it with the rate at the beginning of
  a time step; FLUME integrates it over the step.
  It acts before the stores of the soil in a step (first order in
  the step where both act), and has not been run against a gauge yet.
- **Green-Ampt** leaves the ponded depth out of the head, so its loss is low
  under deep ponding. The **curve number** does not infiltrate water that
  runs on from other cells.
- **Canopy capacity** is an input, not derived from leaf area.
  ``tools/prepare_rasters.py --canopy-table`` maps it from land cover with
  the user's own table. Water that runs on is not intercepted.
- **Evaporation** takes a prescribed rate from surface water, and from the
  soil layer with ``flume.soil_water.depletion_fraction``
  (:ref:`sec:SoilEvaporation`); it does not use radiation, wind, humidity
  or ERF's surface fluxes. The soil layer holds no water below field
  capacity, so a long dry spell leaves it empty and not drier than that.
- **Gridded rain** files must not change during the run.
- **Burn severity** scales the Green-Ampt conductivity, the Manning coefficient
  and the canopy capacity by input factors of at most 1; FLUME holds no values
  for them. It has no factor for the curve number, and no ash
  (:ref:`sec:BurnSeverity`); sediment and debris-flow friction are separate
  models (:ref:`sec:Sediment`, :ref:`sec:DebrisFriction`). Recovery with the time since the fire
  relaxes each factor toward 1 by a law and times the user gives; it holds no
  recovery times either (:ref:`burn recovery <sec:BurnRecovery>`). A storm on a
  fresh burn scar can become a debris flow, which could reach a site sooner and
  stand deeper than clear water (:ref:`sec:BurnScarExample`).
  :ref:`sec:MontecitoExample` compares the debris-flow laws with a mapped
  field event.
- **Suspended sediment** is one class carried with the water, with
  clear-water momentum: no density or exchange terms, no bed load formula,
  no grain-size mixture. The settling velocity, porosity and erosion
  coefficient are inputs; FLUME holds no values for them. The transport is
  first order in space at either order. On the dam break of Cao et al.
  (2004) FLUME's scour is shallower than the published one
  (:ref:`sec:CaoDamBreak`). Alone it is not a debris-flow model
  (:ref:`sec:Sediment`); with ``flume.friction.model = quadratic`` it gives
  the concentration of the friction law.
- **Debris-flow friction** (``quadratic``, ``voellmy``) changes only the
  friction slope: the pressure and inertia are those of water. The quadratic
  law adds the yield and viscous slopes; for laminar flow it runs faster
  than the exact Bingham law, by 6 % when the yield depth is a tenth of the
  depth and by 60 % when it is half. The Voellmy law takes
  :math:`\cos\theta = 1`. At first order (the default) the reduced drive on
  a slope decides whether a layer starts: use ``flume.order = 2``. A
  deposit is held by a lock on still faces; near a wall it stands below
  the yield, and at second order a layer against a wall within a few
  percent of its yield depth can move a few cells before it stops. Rain is
  not bulked; sub-grid channels keep their Manning law
  (:ref:`sec:DebrisFriction`). On the Montecito fans the inundation matches
  the map as well as the models of Barnhart et al. (2021), but on the
  Montecito domain, with the expert FLO-2D values and the inflow peak of
  Rickenmann (1999), the peak depth is 1.9 m too high, on average, in the
  kilometre below the canyon mouth (:ref:`sec:MontecitoExample`).
- **Burn factors from a manual.** :ref:`sec:LasFloresExample` takes its
  conductivity factor from the ratio of burned to unburned infiltration
  rates of the Los Angeles County method, applied to the Green-Ampt
  conductivity, and has no source for the Manning and canopy factors. Its
  burned and unburned runs differ by less than a burned and an unburned
  basin would.

Inlets and the drainage network
-------------------------------

See :ref:`sec:Drains` and :ref:`sec:Sewer`.

- **Cell means.** An inlet sees the depth and speed of its cell, not those
  over the grate.
- **Sag grates only** for ``weir_orifice``: no approach flow, clogging
  factor or curb opening. The ``approach_flow`` law is empirical, meant to
  be calibrated, and used outside its fitted Froude range of 0.05–0.89. It
  drains nothing from still water unless its exponent is -1.
- **No backflow through an inlet.** With
  ``flume.sewer.exchange = overflow`` (the default), or with no network, an
  inlet takes its capacity while its cell is wet, whatever the pipes below
  hold; what a full node cannot hold comes back at the node. With
  ``flume.sewer.exchange = head`` an inlet drains no lower than its node's
  head, and under a full node takes nothing; the exchange uses the levels
  at the start of each SWMM step.
- **Short paths.** SWMM keeps the folder of its ``.inp`` file in a buffer
  of 260 characters (:doc:`Building`).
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
  cell beside them and leave the approach velocity out. Near equal levels,
  and over the whole drowned range for a crest near the bed, the discharge
  depends on ``flume.cfl``.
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
- **A zero_gradient side can draw water in,** with no bound on what enters;
  the water balance counts it.
- **Gauge inflows moved by a travel time** (``tools/prepare_site.py
  --gauge-celerity``, :ref:`sec:SiteBuilder`) are a pure translation of the
  gauge's record: the wave does not flatten on the way, and no tributary
  or local inflow joins between the gauge and the edge. One celerity,
  chosen by the user, serves every inflow and the whole hydrograph. A
  gauge downstream of the edge needs its record up to the end of the run
  plus the travel time, so a run that ends near the present stops in
  ``tools/prepare_gauges.py``. Without the option there is no lag.

Surge
-----

See :doc:`theory/Surge`.

- **One drag coefficient,** and the wind is not taken relative to the
  water. Buildings and terrain do not shelter the water.
- **Wind over shallow water needs friction.** Without Manning friction a
  thin film under wind gains speed without bound and shortens the step.
- **Stage levels are not raised for the air pressure.** Add the rise to the
  level of a ``stage`` segment's file.
- **Wind from ERF** is that of the lowest cell brought to 10 m by a neutral
  log law with one roughness length. With ERF's buildings
  (``erf.buildings_type = ImmersedForcing``) that cell can lie in a
  building, where the wind is near zero; FLUME does not check this.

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
  grid, the bed, the list of sources, or the cells of a segment, gauge,
  inlet, inflow or structure change. It does not check the CFL, Manning
  values (between values above 0), rain, soil, a structure's rate, crest
  or size, a stage level or a hydrograph file: a change there changes the
  result from the checkpoint on (:ref:`sec:Restart`).
- **Another rank count** on restart gives a water-balance log that agrees
  with the run without a break to round-off, not to the bit. The state, the
  maps, the plotfiles and the gauges agree to the last bit.

.. _sec:LimitsBuild:

Build, platforms and CI
-----------------------

See :doc:`Building` and :doc:`Testing`.

- **No OpenMP.** ``FLUME_OMP=ON`` stops the configure step. FLUME runs on
  MPI ranks and GPUs.
- **GPU builds are compiled, not run, in CI.** CUDA, HIP and SYCL compile
  and link only; the hosted runners have no GPU.
- **CI runs on Linux and Windows.** macOS is not tested. Windows is tested
  with MSVC on one rank, without MPI; MSVC does not trap invalid
  floating-point operations.
- **Single precision is tested with GCC on Linux, in Release only.** The
  1-rank tests run in a build without MPI. The tests on 2 or more ranks,
  and the checks of their output, run in a build with MPI and AMReX's
  testing mode.
- **SWMM is tested with GCC and MSVC on CPUs only.**
- **The preprocessing tools are tested in CI on synthetic data only,** with
  Python 3.12 and the pinned packages of ``.github/ci-requirements.txt``. No
  download from a public server is tested there, and the test that needs the
  ``erad`` package is skipped.

Preprocessing tools
-------------------

See :doc:`Preprocessing`.

- **United States data for terrain and design storms.** The rasters come
  from 3DEP, NLCD and SSURGO, the design storms from NOAA Atlas 14, radar
  rain from MRMS, forecast rain from HRRR. Rain and wind can also come from
  any CF NetCDF file, and river discharge from GEOGLOWS, which is global.
- **A design storm is the same in every cell.** Without
  ``--areal-reduction``, ``tools/prepare_design_storm.py`` writes the point
  depth of Atlas 14, which over a large basin is more rain than the return
  period stands for. With it, one factor from curves of 1961 (TP-40, traced
  from a figure) holds for the whole storm. The short bursts inside a long
  ``nrcs`` storm then stay too heavy for the area; those of an ``atlas14``
  pattern are in most cases below the depth of their own duration.
- **Filled MRMS rain was not measured.** ``tools/prepare_rain.py``
  stops on a missing MRMS value under the rain grid unless ``--missing
  zero`` or ``--missing previous`` is given. ``zero`` can only lower the
  depth; ``previous`` repeats the rain of an earlier interval for as long
  as a cell stays missing. ``rain.txt`` counts the filled cells of each
  file and gives the longest run of files one cell was filled over. A whole MRMS file that is not there stops the script.
- **Unit-hydrograph inflows are lumped and linear.**
  ``tools/prepare_unit_hydrograph.py`` treats a basin outside the domain as
  one area with one time of concentration, one loss rule and the mean rain
  over it; no base flow, no channel routing, no snow, and no recovery of
  the soil between bursts. The time of concentration, the curve number and
  the peak rate factor are inputs. Polygons that overlap in one basin
  file are counted twice. On a plane under a short burst the
  standard factor of 484 gave a peak 1.59 times that of rain on the grid
  (:ref:`sec:UnitHydrographInflow`). The handbook suggests subareas of at
  most 20 square miles.
- **Datum conversion at tide stations only.** The tools assume NAVD88. A
  stage gauge on a tidal datum is put on NAVD88 with the datums of a NOAA
  CO-OPS tide station (``datum=NAME@STATION``), which hold at the station
  and need its tie to NAVD88. NGVD29 and local datums are not converted:
  the tools do not use VDatum.
- **No built-in Manning or soil tables.** The tables are inputs.
- **Starting soil moisture** comes from the National Water Model, a model
  state on 1 km cells stored to 0.01 m³/m³, over the lower 48 states only,
  with no file for February 2023 to December 2024 in the two public
  archives. No soil moisture is assimilated in either. It includes frozen
  water. The porosity is an input; a cell wetter than its
  porosity stops unless ``--wet-as-saturated`` (:ref:`sec:SoilMoisturePrep`).
- **Forecast rain** comes from HRRR alone, over the lower 48 states, from
  30 July 2014, at most 48 h ahead (18 h for most cycles, 15 h in
  2014-2016), on 3 km cells, hourly or (from December 2020) every 15
  minutes. Its ensemble is
  time-lagged: successive cycles of the one model, equally weighted or
  weighted by age with a half-life the user gives. The exceedance
  fractions of ``run_scenarios.py`` over its members are shares of the
  members, not calibrated probabilities
  (:ref:`sec:ExceedanceFractions`). The WPC forecasts and the GEFS and HREF
  ensembles are not read (:ref:`sec:HrrrRain`).
