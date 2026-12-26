Inputs
======

All of FLUME's keys are in the ``flume`` namespace. Every key has a range
check that stops the run with a message naming the key; no value is clamped.
An unknown key in the ``flume`` namespace stops the run at start-up. Lengths
are in metres, times in seconds, elevations on one vertical datum
(:ref:`sec:Datum`).

Grid
----

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.n_cell``
     - 2 integers
     - required
     - Cells in x and y. Each from 1 to 2\ :sup:`30`.
   * - ``flume.prob_lo``
     - 2 reals
     - ``0 0``
     - Lower corner of the domain. Finite.
   * - ``flume.prob_hi``
     - 2 reals
     - required
     - Upper corner. Finite and greater than ``flume.prob_lo``.
   * - ``flume.periodic``
     - 2 integers
     - ``0 0``
     - Periodic in x and in y. Each 0 or 1.
   * - ``flume.max_grid_size``
     - integer
     - ``64``
     - Largest box edge, in cells. From 1 to 2147483647.

In each direction the corners must be at most one eighth of the largest
floating-point number in magnitude, and the cell size must be a normal number
of at least machine epsilon times the larger corner (:ref:`sec:Precision`).

Inside ERF, ERF sets these keys and ``flume.stop_time``, ``flume.max_step``,
``flume.plot_file``, ``flume.plot_int``, ``flume.check_file``,
``flume.check_int`` and ``flume.restart``. Each of them stops the run if it
is given (:ref:`sec:InsideERF`).

Time loop and scheme
--------------------

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.stop_time``
     - real
     - none
     - Time at which the run stops. Finite, at least 0. Held in double
       precision in every build.
   * - ``flume.max_step``
     - integer
     - none
     - Largest number of steps. From 0 to 2147483647.
   * - ``flume.max_dt``
     - real
     - none
     - Longest time step, s. Finite, greater than 0. The step is the
       shortest of this, the CFL step and the step with rain
       (:doc:`theory/TimeStep`). A dry domain with no rain to come takes
       steps of this length. Held in double precision in every build.
       Inside ERF, with ERF's ``erf.fixed_dt`` equal to it, each ERF step
       is one FLUME step while the CFL step is not shorter
       (:ref:`sec:InsideERF`).
   * - ``flume.cfl``
     - real
     - ``0.5``
     - CFL number (:doc:`theory/TimeStep`). Greater than 0 and at most 1; at
       most 0.5 with ``flume.order = 2``.
   * - ``flume.order``
     - integer
     - ``1``
     - Order of the scheme in space and time, 1 or 2
       (:doc:`theory/Discretization`). Order 2 costs about twice the work
       per step. Use 2 for thin flow on steep ground: on planes of 30 to
       60 % (100 m long, 100 mm/h, n = 0.06, cells of 5 to 0.3 m) order 1
       stores 38 to 87 % too much water (:ref:`sec:SteepPlanes`), or 0.6 to
       3.9 % with ``flume.subcell_reconstruction = 1``.
   * - ``flume.wet_bed_slope``
     - integer
     - ``1``
     - Order 2 only. 1 gives the bed its own minmod slope in a cell whose
       two neighbours are wet, with the depth from the surface
       (:doc:`theory/Discretization`); 0 limits the depth and the surface
       as before this key. 0 or 1; set with ``flume.order = 1`` it stops
       the run.
   * - ``flume.sources_in_stages``
     - integer
     - ``1``
     - Order 2 only. 1 adds the rain and the wind stress on the first
       stage and applies Manning friction in both stages, so a steady
       balance does not depend on the step (:ref:`sec:Friction`); 0 applies
       every source once after the two stages, as before this key.
       Infiltration acts after the stages with either value. 0 or 1;
       set with ``flume.order = 1`` it stops the run.
   * - ``flume.subcell_reconstruction``
     - integer
     - ``0``
     - Order 1 only. 1 adds the bed-slope term of the subcell
       reconstruction of Chen and Noelle where the surface of a lower
       neighbour is at or below the bed of a cell
       (:ref:`sec:SubcellReconstruction`): thin flow down a steep bed is
       then driven by its slope. On planes of 30 to 60 % it stores 2.0 %
       too much water on 2.5 m cells instead of 48 to 82 %. 0 keeps the
       hydrostatic reconstruction alone; every answer is then as before
       this key. 0 or 1; set with ``flume.order = 2`` it stops the run. 1
       with ``flume.weirs.names``, ``flume.bridges.names`` or a segment of
       ``type = discharge`` stops the run. Steps of many metres next to
       thin films (cliffs, buildings) give speeds of about
       :math:`\sqrt{g\,\mathrm{step}}` and short time steps
       (:doc:`Limitations`).
   * - ``flume.gravity``
     - real
     - ``9.81``
     - Acceleration of gravity, m/s\ :sup:`2`. Finite, greater than 0.
   * - ``flume.dry_depth``
     - real
     - ``1e-6``
     - Depth at or below which water counts as dry
       (:doc:`theory/WettingDrying`). Finite, at least 0. In single
       precision raise it for beds above about 10 m, where the bed is
       rounded to more than the default.
   * - ``flume.skip_dry_cells``
     - integer
     - ``1``
     - 1 leaves out the arithmetic of faces and cells that hold no water,
       and whole boxes that hold none (:ref:`sec:SkipDryCells`); 0
       computes every face, cell and box. The results are the same to the
       last bit. 0 or 1.

Output
------

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.plot_file``
     - string
     - ``plt``
     - Plotfile name prefix. Not empty.
   * - ``flume.plot_int``
     - integer
     - ``0``
     - Steps between plotfiles, from 0 to 2147483647. The first and the last
       state are always written.
   * - ``flume.log_int``
     - integer
     - ``1``
     - Steps between lines of the water-balance log ``water_balance.txt``
       and of the gauge files, from 0 to 2147483647; 0 writes no log. With
       a log, the first and the last step are always written
       (:ref:`sec:WaterBalanceLog`). Each line adds a reduction over the
       ranks; with outflow, zero-gradient, discharge, stage, normal-depth or rating-curve segments, every stage
       of the time integration adds one
       reduction per segment; ``0`` adds none.
   * - ``flume.check_file``
     - string
     - ``chk``
     - Checkpoint name prefix. Not empty; needs ``flume.check_int > 0`` and
       must differ from ``flume.plot_file`` (:ref:`sec:Restart`).
   * - ``flume.check_int``
     - integer
     - ``0``
     - Steps between checkpoints, from 0 to 2147483647; 0 writes none. With
       checkpoints, the last step is always written (:ref:`sec:Restart`).
   * - ``flume.restart``
     - string
     - none
     - Checkpoint directory to continue from; one value, not empty. The
       grid, domain, periodic sides, sources, bed, water-balance columns,
       boundary segments other than walls, gauge cells, drain inlets,
       inflow points and lines, the cells of pumps, culverts, weirs, bridges
       and channels, weir breaches on a head, the drainage network, critical levels and precision must
       be those of the run that wrote it; with a log (``flume.log_int > 0``) it must have been
       written with a log, and with ``flume.flood_maps = 1`` it must hold
       maps made with the same ``flume.dry_depth`` and
       ``flume.flood_maps.arrival_depth`` (:ref:`sec:Restart`).
   * - ``flume.flood_maps``
     - integer
     - ``0``
     - 1 adds the flood maps to the plotfiles (:ref:`sec:FloodMaps`); 0 or
       1.
   * - ``flume.flood_maps.arrival_depth``
     - real
     - ``flume.dry_depth``
     - Depth, m, above which water has arrived in a cell. Finite and
       :math:`\ge` ``flume.dry_depth`` (a shallower cell is dry); needs
       ``flume.flood_maps = 1``.
   * - ``flume.gauges.names``
     - strings
     - none
     - Names of the gauges, each of letters, digits and ``_``, none twice
       and no two that differ only in case (their files
       ``gauge_<name>.txt`` would be one file on a case-insensitive file
       system). Needs ``flume.log_int > 0`` (:ref:`sec:Gauges`).
   * - ``flume.gauges.<name>.location``
     - 2 reals
     - none
     - x and y of the gauge, m, inside the domain or on its edge. Required
       for each name in ``flume.gauges.names``; a key for a name not listed
       is unknown.
   * - ``flume.gauges.<name>.critical_elevation``
     - real
     - none
     - Surface elevation, m, of an asset at the gauge (the floor of a
       building, the top of a transformer plinth). With it the gauge also
       records when and for how long the water at its cell stood above
       this level (:ref:`sec:AssetLevels`). Finite and not below the bed of
       the gauge's cell, else the run aborts naming the key. Optional per
       gauge. Put the gauge in an open cell, not inside a building
       footprint (its raised bed stays dry).

Boundaries
----------

A side of a direction that is not periodic is a wall, except where a segment
gives it another type (:doc:`theory/Boundaries`).

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.bc.segments``
     - strings
     - none
     - Names of the segments, each once; letters, digits and ``_``.
   * - ``flume.bc.extrapolate_bed``
     - integer
     - ``1``
     - 1 continues the slope of the bed outside every segment but a wall
       or a ``zero_gradient`` segment (the plain copy, bed included); the
       state over it follows the type of the segment
       (:ref:`sec:GhostBed`); no effect with no open side or under 3
       cells across; 0 gives the ghost cells the bed of the
       boundary cell, as before this key. 0 or 1.
   * - ``flume.bc.<name>.side``
     - string
     - required
     - ``xlo``, ``xhi``, ``ylo`` or ``yhi``; not a periodic side.
   * - ``flume.bc.<name>.type``
     - string
     - required
     - ``wall``; ``outflow`` (water leaves and does not enter,
       :ref:`sec:Outflow`); ``zero_gradient`` (water leaves or enters as
       the flow at the side carries it, with no bound on what enters,
       :ref:`sec:ZeroGradient`); ``discharge`` (an inflow hydrograph,
       :ref:`sec:Inflow`); ``stage`` (a prescribed water level,
       :ref:`sec:Stage`); ``normal_depth`` (water leaves as uniform flow
       on the slope ``flume.bc.<name>.slope``); or ``rating_curve`` (water
       leaves by the curve of surface elevation against discharge in
       ``flume.bc.<name>.file``; both :ref:`sec:RatingCurve`). Any other
       value stops the run. With ``flume.order = 2`` a ``stage``,
       ``normal_depth`` or ``rating_curve`` segment needs at least two
       cells across its side.
   * - ``flume.bc.<name>.range``
     - 2 reals
     - whole side
     - From and to along the side. Finite, ordered, inside the domain. The
       segment takes the boundary cells whose centre is at the first value
       or above and below the second: at least one, and no cell in two
       segments.
   * - ``flume.bc.<name>.level``
     - real
     - none
     - Water surface elevation of a ``stage`` segment, m, on the datum of
       the bed, for the whole run. From -1e5 to 1e5; a level at or
       below the bed lets the water fall freely off the side. Only with
       ``stage``, which needs this key or ``flume.bc.<name>.file``, not
       both.
   * - ``flume.bc.<name>.file``
     - string
     - required for ``discharge``
     - Hydrograph of a ``discharge`` segment: lines of a time in s and a
       discharge in m3/s (>= 0), the times strictly increasing; ``#``
       starts a comment (:ref:`sec:HydrographFiles`). The discharge is
       spread evenly over the width of the segment. Before the first time it is the first discharge, after
       the last the last. For a ``stage`` segment, in place of
       ``flume.bc.<name>.level``: lines of a time in s and a surface
       elevation in m, from -1e5 to 1e5, under the same rules
       (:ref:`sec:LevelFiles`). For a ``rating_curve`` segment, which
       requires it: lines of a surface elevation in m, rising and from
       -1e5 to 1e5, and a discharge in m3/s that is 0 on the first line,
       does not fall and is above 0 on the last; at least two lines
       (:ref:`sec:RatingFiles`). Only with ``discharge``, ``stage`` or
       ``rating_curve``; not empty.
   * - ``flume.bc.<name>.slope``
     - real
     - required for ``normal_depth``
     - Slope of the friction line at a ``normal_depth`` segment, m/m:
       above 0 and at most 1. The slope of the bed towards the side lets
       uniform flow leave without change. Needs Manning friction
       (``flume.friction.manning`` above 0 or
       ``flume.friction.manning_file``) with a coefficient above 0 in
       every boundary cell of the segment. Only with ``normal_depth``.
   * - ``flume.bc.<name>.interpolation``
     - string
     - ``linear``
     - ``linear`` interpolates the discharge or the level in time between
       the entries; ``step`` holds each value until the next time. Only
       with ``flume.bc.<name>.file``, so with ``discharge`` or with a
       ``stage`` segment that reads a file; not with ``rating_curve``,
       whose curve is always linear between its lines. The default differs from that of
       ``flume.rain.interpolation``: hydrographs are usually given as
       points of a continuous curve.

Bed and buildings
-----------------

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.bed.file``
     - string
     - none
     - ESRI ASCII grid of the bed elevation (:ref:`sec:RasterFiles`),
       interpolated bilinearly. Not with any other ``flume.bed`` key.
   * - ``flume.bed.erf_terrain``
     - integer
     - ``0``
     - ``1`` takes the bed from :ref:`ERF's terrain <sec:ERFTerrainBed>`.
       ``0`` or ``1``. ``1`` only inside ERF, with ``erf.terrain_type =
       None`` or ``StaticFittedMesh``, and not with ``flume.bed.file``,
       ``.elevation``, ``.slope``, ``.continue_slope``, ``.bowl_depth``,
       ``.bowl_radius`` or ``.noise``.
   * - ``flume.buildings.file``
     - string
     - none
     - ESRI ASCII grid of building heights above the bed, or a mask with
       ``flume.buildings.height``. Values at least 0; a cell above 0 is a
       building (:ref:`sec:Buildings`).
   * - ``flume.buildings.height``
     - real
     - none
     - Height given to every building cell of a mask. Finite, greater than
       0. Needs ``flume.buildings.file``.
   * - ``flume.bed.elevation``
     - real
     - ``0``
     - Bed elevation at the lower corner of the domain. Finite.
   * - ``flume.bed.slope``
     - 2 reals
     - ``0 0``
     - Slope of the plane bed in x and y (rise over run). Finite.
   * - ``flume.bed.continue_slope``
     - integer
     - ``0``
     - ``1`` continues the plane across periodic sides, an endless inclined
       channel; ``0`` repeats the bed. ``1`` needs a periodic direction with
       a slope.
   * - ``flume.bed.bowl_depth``
     - real
     - ``0``
     - Depth of a paraboloid bowl at the centre of the domain; negative for
       a mound. Finite. Needs ``flume.bed.bowl_radius``. For tests.
   * - ``flume.bed.bowl_radius``
     - real
     - none
     - Radius at which the bowl crosses the plane. Finite, greater than 0,
       with a square no smaller than the smallest normal number of the
       build's precision. Needs a
       ``flume.bed.bowl_depth`` that is not 0.
   * - ``flume.bed.noise``
     - real
     - ``0``
     - Amplitude of a fixed pseudo-random roughness of the bed. Finite, at
       least 0. For tests.

Friction
--------

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.friction.manning``
     - real
     - ``0``
     - Manning coefficient, s/m\ :sup:`1/3`, the same in every cell. Finite,
       at least 0; ``0`` is no friction. Typical: 0.01 to 0.02 smooth
       concrete, 0.03 natural channel, 0.05 to 0.1 vegetated floodplain.
   * - ``flume.friction.manning_file``
     - string
     - none
     - ESRI ASCII grid of the coefficient; each cell takes the raster cell
       that holds its centre. Values at least 0. Not with
       ``flume.friction.manning``.
   * - ``flume.friction.model``
     - string
     - ``manning``
     - The friction law (:ref:`sec:DebrisFriction`): ``manning``,
       ``quadratic`` (the yield, viscous and Manning slopes of a debris
       flow, O'Brien et al. 1993) or ``voellmy`` (Coulomb friction and a
       turbulent term, RAMMS). ``quadratic`` needs
       ``flume.friction.yield_stress``, ``flume.friction.viscosity``, a
       Manning coefficient above 0 (``flume.friction.manning`` or
       ``flume.friction.manning_file``) and a concentration
       (``flume.debris.concentration`` or the ``flume.sediment.*`` keys).
       ``voellmy`` needs ``flume.friction.voellmy_mu`` and
       ``flume.friction.voellmy_xi`` and takes no Manning coefficient.
       ``manning``, given, needs a Manning coefficient above 0 (without
       the key, no coefficient means no friction).
   * - ``flume.friction.yield_stress``
     - 2 reals
     - none
     - :math:`\alpha_2\ \beta_2` of the yield stress
       :math:`\tau_y = \alpha_2 e^{\beta_2 C}`: :math:`\alpha_2` in Pa, at
       least 0 and at most 1e5; :math:`\beta_2` at least 0 and at most 60.
       Read only with ``flume.friction.model = quadratic``. O'Brien and
       Julien (1988, Table 2) give :math:`\alpha` in dynes/cm\ :sup:`2`;
       divide by 10 for Pa.
   * - ``flume.friction.viscosity``
     - 2 reals
     - none
     - :math:`\alpha_1\ \beta_1` of the viscosity
       :math:`\eta = \alpha_1 e^{\beta_1 C}`: :math:`\alpha_1` in Pa s, at
       least 0 and at most 1e4; :math:`\beta_1` at least 0 and at most 60.
       Read only with ``flume.friction.model = quadratic``. Poise divided by
       10 is Pa s.
   * - ``flume.friction.laminar_resistance``
     - real
     - ``24``
     - The resistance parameter :math:`K` of the viscous slope, no unit. At
       least 24 (smooth, wide) and at most 1e5. Read only with
       ``flume.friction.model = quadratic``.
   * - ``flume.friction.voellmy_mu``
     - real
     - none
     - The Coulomb friction coefficient :math:`\mu`, no unit. At least 0 and
       at most 1. Read only with ``flume.friction.model = voellmy``.
   * - ``flume.friction.voellmy_xi``
     - real
     - none
     - The turbulent coefficient :math:`\xi`, m/s\ :sup:`2`. Above 0 and at
       most 1e5. Read only with ``flume.friction.model = voellmy``.

Rain
----

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.rain.type``
     - string
     - ``none``
     - ``none``, ``constant``, ``hyetograph`` (:ref:`sec:Rain`),
       ``gridded`` or ``moving_cell`` (:ref:`sec:RainSpace`), or, inside
       ERF only, ``microphysics``: the surface precipitation of ERF's
       microphysics, liquid and frozen as liquid water
       (:ref:`sec:InsideERF`). ``microphysics`` in a stand-alone run, and
       any other value, stop the run.
   * - ``flume.rain.rate``
     - real
     - required with ``constant``
     - Rain rate, mm/h. Finite, at least 0. Only with ``constant``.
   * - ``flume.rain.file``
     - string
     - required with ``hyetograph`` or ``gridded``
     - Hyetograph file (:ref:`sec:HyetographFiles`) or index of rain grids
       (:ref:`sec:RainIndexFiles`). Only with ``hyetograph`` or ``gridded``.
   * - ``flume.rain.interpolation``
     - string
     - ``step``
     - ``step`` holds each rate (or grid) until the next time; ``linear``
       interpolates in time. Only with ``hyetograph`` or ``gridded``.
   * - ``flume.rain.replay_file``
     - string
     - none
     - Inside ERF only, with ``microphysics``: the index file
       (:ref:`sec:RainIndexFiles`) to write ERF's rain to, for a
       stand-alone replay with ``gridded`` (:ref:`sec:RainReplay`). Not
       empty; the path ends in a file name with no blank and no ``#``.
       Only with ``microphysics``. Its directory is made; an existing index
       is replaced at the start of a run.
   * - ``flume.rain.cell.peak_rate``
     - real
     - required with ``moving_cell``
     - Rate at the centre of the cell, mm/h. Finite, at least 0.
   * - ``flume.rain.cell.sigma``
     - real
     - required with ``moving_cell``
     - Standard deviation of the Gaussian, m. Finite, above 0, and such
       that :math:`1 / (\sqrt{2}\,\sigma)` and
       :math:`\sigma \sqrt{\pi / 2} / \Delta x` (each direction) are finite
       in the precision of the build.
   * - ``flume.rain.cell.center``
     - 2 reals
     - required with ``moving_cell``
     - Centre at :math:`t = 0`, m, in the coordinates of ``flume.prob_lo``.
       Both finite.
   * - ``flume.rain.cell.velocity``
     - 2 reals
     - ``0 0``
     - Velocity of the centre, m/s. Both finite. A step over which the
       centre moves more than 2500 ``sigma`` stops the run. The step bound
       stays the peak rate after the cell has left the domain, so a dry run
       needs ``flume.stop_time`` or ``flume.max_step``.

Each ``flume.rain.cell.*`` key is allowed only with ``moving_cell``;
``flume.rain.file`` and ``flume.rain.interpolation`` are not allowed with
it.

Infiltration
------------

The models are in :ref:`sec:Infiltration`. Each soil parameter is one value
for every cell or an ESRI ASCII grid (``_file``; each cell takes the raster
cell that holds its centre, and every cell of the domain must take a value in
the range), not both. A parameter is required with its model and allowed
only with it. Building cells (``flume.buildings.file``) infiltrate nothing.

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.infiltration.type``
     - string
     - ``none``
     - ``none``, ``green_ampt``, ``curve_number`` or ``sma``.
       ``curve_number`` needs rain (``flume.rain.type``). ``sma`` needs
       ``flume.soil_water.type = column`` or ``lateral``. Any other value
       stops the run.
   * - ``flume.infiltration.green_ampt.conductivity``,
       ``flume.infiltration.green_ampt.conductivity_file``
     - real or string
     - required with ``green_ampt``
     - Saturated hydraulic conductivity :math:`K_s`, mm/h. Finite, at least
       0; 0 is impervious.
   * - ``flume.infiltration.green_ampt.suction``,
       ``flume.infiltration.green_ampt.suction_file``
     - real or string
     - required with ``green_ampt``
     - Suction head at the wetting front :math:`\psi_s`, mm. Finite, at
       least 0.
   * - ``flume.infiltration.green_ampt.deficit``,
       ``flume.infiltration.green_ampt.deficit_file``
     - real or string
     - required with ``green_ampt``
     - Initial moisture deficit :math:`\theta_d`, the porosity less the
       initial moisture content (a fraction). Finite, from 0 to 1.
       ``tools/prepare_moisture.py`` writes the file from National Water
       Model soil moisture (:ref:`sec:SoilMoisturePrep`).
   * - ``flume.infiltration.green_ampt.recovery``
     - string
     - ``none``
     - ``none`` or ``swmm``. ``none``: a run is one storm, and the
       infiltration capacity only falls. ``swmm``: the soil of a cell with
       no water on it recovers between storms, with the lengths and times
       that Rossman and Huber (2016, section 4.4.2) derive from
       :math:`K_s` (:ref:`sec:GreenAmptRecovery`); the moisture deficit
       recovers up to the value of the ``deficit`` key, not beyond. After
       rain below :math:`K_s` a later storm can infiltrate less than with
       ``none``. Not the recovery of the burn factors
       (``flume.burn.recovery``). Any other value stops the run. Read only with
       ``flume.infiltration.type = green_ampt``.
   * - ``flume.infiltration.sma.max_rate``,
       ``flume.infiltration.sma.max_rate_file``
     - real or string
     - required with ``sma``
     - Infiltration capacity of an empty soil layer :math:`f_{\max}`, mm/h:
       the capacity is :math:`f_{\max} (1 - S/C)`, with :math:`S` and
       :math:`C` the water and the capacity of the soil layer
       (``flume.soil_water.*``; :ref:`sec:SmaInfiltration`). One value, or
       an ESRI ASCII grid with a value for each cell (not both). Finite,
       0 or more; 0 is an impervious cell. A cell whose
       :math:`f_{\max}/C` is above :math:`10^{30}` 1/s stops the run. Read
       only with ``flume.infiltration.type = sma``.
   * - ``flume.infiltration.cn.number``,
       ``flume.infiltration.cn.number_file``
     - real or string
     - required with ``curve_number``
     - Runoff curve number :math:`CN`. Finite, above 0 and at most 100;
       100 is impervious. It must match ``ia_ratio`` (see below).
   * - ``flume.infiltration.cn.ia_ratio``
     - real
     - ``0.2``
     - Initial abstraction ratio :math:`\lambda = I_a / S`. Finite, at least
       0 and below 1. Only with ``curve_number``.

Soil water
----------

The model is in :ref:`sec:SoilWater`, :ref:`sec:SoilLateral` and
:ref:`sec:SoilStream`. Each
parameter is one value for every
cell or an ESRI ASCII grid (``_file``; each cell takes the raster cell that
holds its centre, and every cell of the domain must take a value in the
range), not both. ``capacity``, ``initial``, ``percolation``,
``return_time`` and ``deep_fraction`` are required with ``column`` and with
``lateral`` and allowed only with them; ``lower_initial`` is optional and
allowed only with them; ``transmissivity`` is required with
``lateral`` and allowed only with it. ``valley_width`` and
``depletion_fraction`` are optional and have no ``_file``; ``stream_file`` is
optional and is a file only. Building cells
(``flume.buildings.file``) hold no soil water.

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.soil_water.type``
     - string
     - ``none``
     - ``none`` (infiltrated water leaves the model), ``column`` (a soil
       layer and a lower store below each cell) or ``lateral`` (``column``,
       and the soil layers hand water to the lower cells beside them).
       ``column`` and ``lateral`` need
       ``flume.infiltration.type = green_ampt`` or ``sma``.
   * - ``flume.soil_water.capacity``,
       ``flume.soil_water.capacity_file``
     - real or string
     - required with ``column`` or ``lateral``
     - Water the soil layer holds when full :math:`C`, mm: its porosity
       times its depth. Finite, at least 0; 0 is a cell with no soil, which
       takes no water. All of it drains: give the drainable water (above
       field capacity).
   * - ``flume.soil_water.initial``,
       ``flume.soil_water.initial_file``
     - real or string
     - required with ``column`` or ``lateral``
     - Water in the soil layer at the start :math:`S_0`, mm. Finite, at
       least 0 and at most the capacity of the cell. A restart takes the
       water from the checkpoint, not from this key.
       ``tools/prepare_soil_start.py`` writes the file from the rain before
       the storm (:ref:`sec:SoilStartPrep`).
   * - ``flume.soil_water.lower_initial``,
       ``flume.soil_water.lower_initial_file``
     - real or string
     - 0: empty
     - Water in the lower store at the start :math:`G_0`, mm over the cell.
       Finite, at least 0; the store has no capacity. It returns to the
       surface from the first step at :math:`(1 - d)\,G_0/k`
       (:ref:`sec:SoilWater`), and soaks in again where the soil has room;
       with ``stream_file`` it enters the stream cells.
       One value fills every cell, also those outside the basin. Building
       cells start with none. A restart takes the water from the
       checkpoint, not from this key. Only with ``column`` or ``lateral``.
       ``tools/prepare_soil_start.py`` writes the file
       (:ref:`sec:SoilStartPrep`).
   * - ``flume.soil_water.percolation``,
       ``flume.soil_water.percolation_file``
     - real or string
     - required with ``column`` or ``lateral``
     - Percolation rate of a full soil layer to the lower store :math:`P`,
       mm/h. Finite, at least 0; 0 keeps the water in the soil layer.
   * - ``flume.soil_water.return_time``,
       ``flume.soil_water.return_time_file``
     - real or string
     - required with ``column`` or ``lateral``
     - Time constant of the lower store :math:`k`, h. Finite, above 0. The
       run also stops where :math:`P/C` or :math:`1/k` of a cell is above
       :math:`10^{30}` 1/s.
   * - ``flume.soil_water.deep_fraction``,
       ``flume.soil_water.deep_fraction_file``
     - real or string
     - required with ``column`` or ``lateral``
     - Fraction :math:`d` of the outflow of the lower store that leaves to
       deep groundwater; the rest returns to the surface. Finite, from 0 to 1.
   * - ``flume.soil_water.transmissivity``,
       ``flume.soil_water.transmissivity_file``
     - real or string
     - required with ``lateral``
     - Lateral transmissivity of a full soil layer :math:`T`, m2/h: its
       lateral conductivity (m/h) times its depth (m). Finite, at least 0;
       0 hands no water on (the ``column`` model). The run also stops where
       :math:`T/C` of a cell is above :math:`10^{30}` m/s. Only with
       ``lateral``.
   * - ``flume.soil_water.valley_width``
     - real
     - none: the layer covers the whole cell
     - Width :math:`w` of the soil layer in the valley cells, m
       (:ref:`sec:SoilValley`): a cell lower than both its x or both its y
       neighbours holds a strip of this width, so the water it returns
       depends less on the size of the cells. Finite, above 0; the cell
       size or more changes nothing. One value, no ``_file``. Only with
       ``lateral``.
   * - ``flume.soil_water.stream_file``
     - string
     - none: the lower store returns its water to its own cell
     - ESRI ASCII grid of the slopes whose lower stores drain to a stream
       cell (:ref:`sec:SoilStream`). Whole numbers from -16777216 to
       16777216: :math:`L` in the cells of a slope, :math:`-L` in its stream
       cells, which share the water in equal depths, and 0 in a cell of no
       slope. The run stops where a slope has no stream cell in the domain,
       where a stream cell is a building cell, and where every cell is 0.
       ``tools/prepare_rasters.py --stream-slopes`` writes it. The file is
       for the cells and the domain of one run: write it again for another
       domain or cell size. Only with ``column`` or ``lateral``.
   * - ``flume.soil_water.depletion_fraction``
     - real
     - none: the soil layer does not evaporate
     - Depletion fraction :math:`p` (:ref:`sec:SoilEvaporation`): the soil
       layer meets the evaporation that the surface water leaves, in full
       while it holds more than :math:`(1 - p)\, C` and in proportion to
       its water below that. Finite, from 0 to 1; 1 is the full rate until
       the layer is empty. With a capacity of drainable water, 1 is closest
       to the source of the law; the values of its Table 22 are for a
       capacity counted from the wilting point. One value, no ``_file``. Only with ``column`` or
       ``lateral``, and needs ``flume.evaporation.rate`` or
       ``flume.evaporation.file``. A restart may change the value, not add
       or remove the key.

Canopy interception
-------------------

The model is in :ref:`sec:Interception`. The capacity is one value for every
cell or an ESRI ASCII grid (``_file``; each cell takes the raster cell that
holds its centre, and every cell of the domain must take a value in the
range), not both. Without either key there is no canopy. With a key the
model is on, also when the capacity is 0 everywhere: the run then has the
``intercepted`` column and the ``intercepted_depth`` field, both 0, and its
checkpoints restart only inputs that have one of the two keys (otherwise
the restart stops on the list of sources). Building cells
(``flume.buildings.file``) take the capacity given for them like any other
cell; give 0 there for roofs without canopy.
``tools/prepare_rasters.py --canopy-table`` writes the grid from land cover
and a table of capacities (:doc:`Preprocessing`).

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.interception.capacity``,
       ``flume.interception.capacity_file``
     - real or string
     - none
     - Storage capacity of the canopy :math:`C`, mm. Finite, at least 0; 0 is
       a cell with no canopy. Needs rain (``flume.rain.type``).

Burn severity
-------------

The model is in :ref:`sec:BurnSeverity`. A grid of severity classes and a
table of factors, both or neither. Without them nothing changes. The
factors act once, at start-up, on the Green-Ampt conductivity, the Manning
coefficient and the canopy capacity that the keys above give; each cell's
value is multiplied by the factor of its class. Every factor of 1, or every
cell of class 0, gives the run without the keys, to the bit, with one more
plotfile field, ``burn_severity``. The table holds no built-in values: its
factors are inputs. ``tools/prepare_burn.py`` writes the grid from an
observed severity map (MTBS, BARC or dNBR) or from the fuel a FLARE run
consumed (:ref:`sec:BurnPrep`).

Recovery (:ref:`burn recovery <sec:BurnRecovery>`) is optional:
``flume.burn.recovery``, ``flume.burn.recovery_table`` and
``flume.burn.time_since_fire``, all three or none, each only with
``flume.burn.severity_file``. Each factor then relaxes toward 1 with the time
since the fire. At a time of 0 the run is the run without them, to the bit;
once every factor has recovered it is the unburned run, to the bit (every field
but ``burn_severity``). A table whose factors are all 1 with recovery stops the
run. The recovery times are inputs; FLUME holds no values for them.

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.burn.severity_file``
     - string
     - none
     - ESRI ASCII grid of severity classes. Each cell takes the raster cell
       that holds its centre (the grid must hold the domain), which must be
       0 (unburned), 1 (low),
       2 (moderate) or 3 (high); any other value, or ``NODATA``, stops the
       run. Needs ``flume.burn.table``. Not with
       ``flume.infiltration.type = curve_number``.
   * - ``flume.burn.table``
     - string
     - none
     - A table (:ref:`sec:BurnTable`) of one line for each of the classes 1,
       2 and 3: the class, then the factors on the Green-Ampt conductivity
       :math:`K`, the Manning coefficient :math:`n` and the canopy capacity
       :math:`C`. Each factor is above 0 and at most 1. A factor other than
       1 needs its process in the run: Green-Ampt infiltration, friction
       (``flume.friction.manning`` above 0 or a Manning map) or a canopy.
       With ``flume.infiltration.type = sma`` the conductivity factor must
       be 1: it has no factor for :math:`f_{\max}`.
       The check takes these factors, before recovery.
       Read only with ``flume.burn.severity_file``.
   * - ``flume.burn.recovery``
     - string
     - not given
     - ``exponential`` or ``linear``: the law by which each factor relaxes
       toward 1 with the time since the fire (:ref:`burn recovery
       <sec:BurnRecovery>`). Any other value stops the run, and so does
       recovery with a table whose factors are all 1. Needs
       ``flume.burn.recovery_table`` and ``flume.burn.time_since_fire``. Read
       only with ``flume.burn.severity_file``.
   * - ``flume.burn.recovery_table``
     - string
     - none
     - A table (:ref:`sec:BurnRecoveryTable`) of one line for each of the
       classes 1, 2 and 3: the class, then the recovery times, in days, of
       the conductivity, Manning and canopy factors. Each time is above 0.
       Needs ``flume.burn.recovery`` and ``flume.burn.time_since_fire``.
       Read only with ``flume.burn.severity_file``.
   * - ``flume.burn.time_since_fire``
     - real
     - none
     - Time since the fire, days. Finite, at least 0. Held for the whole
       run. Needs ``flume.burn.recovery`` and
       ``flume.burn.recovery_table``. Read only with
       ``flume.burn.severity_file``.

.. _sec:InputsSediment:

Suspended sediment
------------------

The model is in :ref:`sec:Sediment`. The seven physical keys, all or none;
without them the water is clear. With them the plotfiles add
``concentration`` and ``bed_change``, and ``sediment_balance.txt`` is written
with the other logs. With ``flume.sediment.bed_change = 0`` (the default)
the depth and the discharges are those of the run without the keys, to the
bit: the bed and the momentum do not see the sediment. FLUME holds no values
for the coefficients; ``Tests/CaoDamBreak`` shows one published set.

Not with culverts, pumps, storm-drain inlets, a drainage network or sub-grid
channels. With ``flume.sediment.bed_change = 1`` also not with weirs,
bridges, buildings, gauges with critical levels, ``normal_depth`` or
``rating_curve`` segments, an air pressure (``flume.surge.pressure_gradient``,
``.file``, ``.pressure_grids`` or ``.erf_pressure``) or
``flume.bed.erf_terrain = 1``. Each stops the run at start-up with a message
naming it.

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.sediment.erosion_coefficient``
     - real
     - none
     - Erosion coefficient :math:`\phi_E`, m\ :sup:`1.2`. At least 0 and at
       most 1e6. Above 0 it needs Manning friction (``flume.friction.manning``
       above 0 or ``flume.friction.manning_file``).
   * - ``flume.sediment.critical_shields``
     - real
     - none
     - Critical Shields parameter :math:`\theta_c`. Above 0 and at most 10.
   * - ``flume.sediment.grain_diameter``
     - real
     - none
     - Grain diameter :math:`d`, m. Above 0 and at most 1.
   * - ``flume.sediment.relative_density``
     - real
     - none
     - :math:`s = \rho_s / \rho_w - 1`. Above 0 and at most 20 (1.65 for
       quartz in water).
   * - ``flume.sediment.settling_velocity``
     - real
     - none
     - Settling velocity :math:`\omega`, m/s. At least 0 and at most 10.
   * - ``flume.sediment.hindered_exponent``
     - real
     - none
     - Exponent :math:`m` of :math:`(1 - C_a)^m`. At least 0 and at most 10;
       0 is settling without hindering.
   * - ``flume.sediment.porosity``
     - real
     - none
     - Porosity :math:`p` of the bed. At least 0 and below 1.
   * - ``flume.sediment.initial_concentration``
     - real
     - 0
     - Concentration at the start in every cell that holds water. At least 0
       and at most 1 - ``flume.sediment.porosity``. Read only with the seven
       keys above.
   * - ``flume.sediment.bed_change``
     - integer
     - 0
     - 1: erosion and deposition move the bed and the depth; 0: the bed is
       held and ``bed_change`` only records them. Read only with the seven
       keys above.
   * - ``flume.sediment.burn_erosion_factors``
     - 3 reals
     - none
     - Factors on :math:`\phi_E` for the burn severity classes 1, 2 and 3
       (class 0 keeps :math:`\phi_E`). Each above 0 and at most 1e6. Read
       only with the seven keys above, ``flume.burn.severity_file`` and
       ``flume.sediment.erosion_coefficient`` above 0. They do not recover
       with ``flume.burn.recovery``. The Manning factor of the burn table
       raises the erosion too, through :math:`\theta`.

.. _sec:InputsDebris:

Debris flow
-----------

A concentration of solids that is not transported, for the quadratic law
and for bulking (:ref:`sec:DebrisFriction`). Not with the
``flume.sediment.*`` keys: with them the quadratic law takes the
concentration of each cell from the sediment.

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.debris.concentration``
     - real
     - none
     - Volume concentration of solids :math:`C`, the same in every cell, no
       unit. Above 0 and at most 0.7. Read only with
       ``flume.friction.model = quadratic`` or with water that enters
       (a ``discharge`` segment, ``flume.inflows.names`` or
       ``flume.channels.<name>.inflow`` or ``.inflow_file``). Every inflow
       hydrograph is multiplied by :math:`1 / (1 - C)`: the water that
       enters carries its solids. Rain is not.
   * - ``flume.debris.relative_density``
     - real
     - ``1.65``
     - :math:`s = \rho_s / \rho_w - 1` of the solids, no unit, for the
       density of the mixture :math:`\rho_m = 1000 (1 + s C)` kg/m\ :sup:`3`.
       Above 0 and at most 20. Read only with
       ``flume.friction.model = quadratic`` and
       ``flume.debris.concentration``.

Evaporation
-----------

The model is in :ref:`sec:Evaporation`. The rate is one value or a table,
not both. Without either key nothing evaporates. With a key the model is
on, also when the rate is 0: the run then has the ``evaporated`` column and
the ``evaporated_depth`` field, and its checkpoints restart only inputs that
have a key (otherwise the restart stops on the list of sources). Water on
building cells (``flume.buildings.file``) evaporates by the same rule as on
any other cell; a roof drains, so it has little left to lose once the rain
has stopped. The rate acts on surface water only, unless
``flume.soil_water.depletion_fraction`` lets the soil layer meet the rest
of it (:ref:`sec:SoilEvaporation`).

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.evaporation.rate``
     - real
     - none
     - Evaporation rate :math:`E`, mm/h, the same at all times. Finite, at
       least 0. A rate of 3 mm per day is 0.125.
   * - ``flume.evaporation.file``
     - string
     - none
     - A table of times (s) and evaporation rates (mm/h), in the format of a
       hyetograph (:ref:`sec:HyetographFiles`): times increasing, rates
       finite and at least 0. The first rate acts before the first time and
       the last rate after the last; a first time above 0 with a rate above
       0 prints a note.
   * - ``flume.evaporation.interpolation``
     - string
     - ``step``
     - ``step`` (each rate held to the next entry) or ``linear``. Only with
       ``flume.evaporation.file``.

Wind and air pressure
---------------------

The model is in :ref:`sec:Surge`. The wind and the pressure gradient of
``flume.surge.wind``, ``.pressure_gradient`` and ``.file`` are the same in
every cell: two constants, or one table of both, not a table with a
constant. ``flume.surge.wind_grids`` and ``.pressure_grids`` give a wind
and an air pressure that vary in space, from grids
(:ref:`sec:SurgeGrids`); each takes the place of the constant or the table
of its own part, and the other part may come from a constant or from the
other grids. Inside ERF, ``flume.surge.erf_wind = 1`` takes the wind from
ERF instead (:ref:`sec:SurgeERF`), and ``flume.surge.erf_pressure = 1`` the
air pressure (:ref:`sec:SurgeERFPressure`). Without one of these seven keys
nothing acts, and the other keys of this table are then not allowed. A checkpoint of
a run with a wind (``flume.surge.wind``, ``.file``, ``.wind_grids`` or
``.erf_wind``) restarts only with one of the four keys, and a checkpoint
without only without; the values, the grids and the pressure may change at a
restart and are not checked.

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.surge.wind``
     - 2 reals
     - none
     - Wind at 10 m above the water in x and in y, m/s, the same at all
       times. Each finite, from -200 to 200. Not with ``flume.surge.file``,
       ``flume.surge.wind_grids`` or ``flume.surge.erf_wind``.
   * - ``flume.surge.pressure_gradient``
     - 2 reals
     - none
     - Gradient of the air pressure at the surface in x and in y, Pa/m (1
       hPa/km is 0.1 Pa/m), the same at all times. Each finite, from -100
       to 100. Not with ``flume.surge.file``, ``.pressure_grids`` or
       ``.erf_pressure``. A gradient that is not 0 cannot be used with weirs
       (``flume.weirs.names``), bridges (``flume.bridges.names``) or
       sub-grid channels (``flume.channels.names``). The head
       :math:`G \Delta x / (\rho_w g)` of one cell must be 100 times the
       rounding of the largest bed elevation or more (:ref:`sec:Surge`).
   * - ``flume.surge.file``
     - string
     - none
     - A table of times (s), the wind in x and y (m/s) and the pressure
       gradient in x and y (Pa/m), with the ranges above
       (:ref:`sec:SurgeFiles`). The first line acts before the first time
       and the last line after the last. Not with ``flume.surge.wind``,
       ``.pressure_gradient``, ``.wind_grids``, ``.pressure_grids`` or
       ``.erf_wind`` (nor with ``.erf_pressure``);
       needs ``flume.surge.drag_coefficient``. A table that holds a
       pressure gradient other than 0 cannot be used with weirs
       (``flume.weirs.names``), bridges (``flume.bridges.names``) or
       sub-grid channels (``flume.channels.names``).
   * - ``flume.surge.wind_grids``
     - string
     - none
     - An index of times (s) and two ESRI ASCII grids each, of the wind in
       x and in y (m/s) (:ref:`sec:SurgeGrids`). Every value of the part
       of a grid that is kept is from -200 to 200; each grid holds the domain. Not with
       ``flume.surge.wind``, ``flume.surge.file`` or
       ``flume.surge.erf_wind``; needs ``flume.surge.drag_coefficient``.
   * - ``flume.surge.erf_wind``
     - integer
     - 0
     - 1: the wind is ERF's, at the centre of its lowest cell, brought to
       10 m by the neutral log law and held over each ERF step
       (:ref:`sec:SurgeERF`). 0 or 1. Only inside ERF
       (``erf.flood.engine = flume``), with ``erf.terrain_type = None`` or
       ``StaticFittedMesh``; not with ``flume.surge.wind``, ``.file`` or
       ``.wind_grids``; needs ``flume.surge.drag_coefficient`` and
       ``flume.surge.roughness_length``. Each value of the wind at 10 m must
       be from -200 to 200 m/s in x and in y at every ERF step.
   * - ``flume.surge.roughness_length``
     - real
     - none
     - Roughness length :math:`z_0` of the log law, m (about 0.0002 over
       open water). Finite, above 0 and below 10, and at most a tenth of the
       height of the centre of ERF's lowest cell above the ground in every
       column.
       Required with ``flume.surge.erf_wind = 1`` and allowed only with it.
   * - ``flume.surge.wind_replay_file``
     - string
     - none
     - Index file to which the wind at 10 m that FLUME takes from ERF is
       written, for a stand-alone replay with ``flume.surge.wind_grids``
       and ``flume.surge.interpolation = step`` (:ref:`sec:SurgeERF`,
       :ref:`sec:WindReplay`). Not empty; it must end in a file name (not
       in ``/``), must not hold a blank or a ``#``, and must not be
       ``flume.rain.replay_file`` (nor ``flume.surge.pressure_replay_file``,
       below). Only with ``flume.surge.erf_wind = 1``.
   * - ``flume.surge.erf_pressure``
     - integer
     - 0
     - 1: the air pressure is ERF's, at the ground of each column, brought
       to FLUME's datum with ``flume.surge.air_density``, interpolated
       bilinearly between the column centres and held over each ERF step
       (:ref:`sec:SurgeERFPressure`). 0 or 1. Only inside ERF
       (``erf.flood.engine = flume``), with ``erf.terrain_type = None`` or
       ``StaticFittedMesh``; not with ``flume.surge.pressure_gradient``,
       ``.file`` or ``.pressure_grids``, and not with weirs
       (``flume.weirs.names``), bridges (``flume.bridges.names``) or
       sub-grid channels (``flume.channels.names``). The pressure at the
       datum must be from 80000 to 110000 Pa in every cell
       at every ERF step.
   * - ``flume.surge.pressure_replay_file``
     - string
     - none
     - Index file to which the air pressure at the datum that FLUME takes
       from ERF is written, on the flood cells, for a stand-alone replay with
       ``flume.surge.pressure_grids`` and ``flume.surge.interpolation =
       step`` (:ref:`sec:SurgeERFPressure`, :ref:`sec:PressureReplay`). Not
       empty; it must end in a file name (not in ``/``), must not hold a
       blank or a ``#``, and must not be ``flume.rain.replay_file`` or
       ``flume.surge.wind_replay_file``, nor have the directory and stem of
       either (the grids are named after them). Only with
       ``flume.surge.erf_pressure = 1``.
   * - ``flume.surge.pressure_grids``
     - string
     - none
     - An index of times (s) and one ESRI ASCII grid each, of the air
       pressure (Pa, not hPa) (:ref:`sec:SurgeGrids`). Every value of the part of a
       grid that is kept is from 80000 to 110000; each grid holds the domain. Not with
       ``flume.surge.pressure_gradient``, ``flume.surge.file`` or
       ``flume.surge.erf_pressure``, and not
       with weirs (``flume.weirs.names``), bridges
       (``flume.bridges.names``) or sub-grid channels
       (``flume.channels.names``). The largest rise of the head :math:`\Delta p / (\rho_w g)` from a cell
       to the next must be 100 times the rounding of the largest bed
       elevation or more (:ref:`sec:Surge`).
   * - ``flume.surge.interpolation``
     - string
     - ``linear``
     - ``linear`` or ``step`` (each line held to the next): how the wind
       stress and the pressure gradient run between the lines, or the
       stress and the head between the entries of the grids. Only with
       ``flume.surge.file``, ``.wind_grids`` or ``.pressure_grids``; one
       value for all of them. The default is not that of
       ``flume.rain.interpolation``.
   * - ``flume.surge.drag_coefficient``
     - real
     - none
     - Drag coefficient :math:`C_d` of the wind on the water, no unit.
       Required with ``flume.surge.wind``, ``.file``, ``.wind_grids`` or
       ``.erf_wind = 1`` (also when the wind is zero), and allowed only with
       one of them. Finite, above 0 and at most 0.1.
   * - ``flume.surge.air_density``
     - real
     - 1.225
     - Density of the air, kg/m\ :sup:`3`: of the wind stress, and with
       ``flume.surge.erf_pressure = 1`` of the air between ERF's ground and
       FLUME's datum. Finite, above 0 and at most 10. Only with
       ``flume.surge.wind``, ``.file``, ``.wind_grids``, ``.erf_wind = 1``
       or ``.erf_pressure = 1``.
   * - ``flume.surge.water_density``
     - real
     - 1000
     - Density of the water, kg/m\ :sup:`3`. Finite, from 500 to 2000. Only
       with one of the seven keys above.

Storm-drain inlets
------------------

The inlet model is in :ref:`sec:Drains`. A name stands for one inlet at a
``location``, or for all the inlets of a list ``file``, which share the
type and the parameters of the name. Each inlet sits in the cell that holds
its location, chosen as for a gauge (:ref:`sec:Gauges`). The inlets of one
file that fall in the same cell are added: the cell drains at the rate of
one inlet times their number, and their areas together must be at most the
area of a cell. A cell does not hold inlets of two names (merge two
``location`` inlets of the weir and orifice law into one with the sum of
their perimeters and areas, or list the inlets in one file), and a building
cell (``flume.buildings.file``) holds none: each aborts.

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.drains.names``
     - strings
     - none
     - Names of the inlets, each of letters, digits and ``_``, none twice.
   * - ``flume.drains.<name>.type``
     - string
     - ``weir_orifice``
     - ``weir_orifice``: a grate in a sag, the smaller of the weir and the
       orifice capacity at the depth of the cell. ``approach_flow``: the
       capacity from the speed and the Froude number of the water over the
       inlet. Any other value aborts.
   * - ``flume.drains.<name>.location``
     - 2 reals
     - one of ``location`` and ``file``
     - x and y of the inlet, m, inside the domain or on its edge. A point
       on a face is in the cell above it, and one on the upper edge in the
       last cell, also on a periodic side (as for the gauges).
   * - ``flume.drains.<name>.file``
     - string
     - one of ``location`` and ``file``
     - A text file with one inlet per line: its x and its y in m, two
       decimal numbers separated by blanks or tabs, finite and inside the
       domain or on its edge. ``#`` starts a comment; empty lines are
       skipped. A byte-order mark and line ends of CR and LF are accepted.
       At least one inlet. A path that is not absolute starts at the
       directory of the run. Giving both ``location`` and ``file``, or
       neither, aborts.
   * - ``flume.drains.<name>.area``
     - real
     - required
     - Area :math:`A` of one inlet, m\ :sup:`2`: the open area of the grate
       with ``weir_orifice``, the whole area of the grate (bars and
       openings) with ``approach_flow``. Finite, above 0 and at
       most the area of a cell; so is the sum of the areas of the inlets of
       a list in one cell.
   * - ``flume.drains.<name>.perimeter``
     - real
     - required with ``weir_orifice``
     - Perimeter :math:`P` of the grate that water spills over as a weir,
       m. Finite, above 0. Only with ``weir_orifice``.
   * - ``flume.drains.<name>.weir_coefficient``
     - real
     - ``1.66``
     - Weir coefficient :math:`C_w`, m\ :sup:`1/2`/s (SI). Finite, above 0.
       Only with ``weir_orifice``.
   * - ``flume.drains.<name>.orifice_coefficient``
     - real
     - ``0.67``
     - Orifice coefficient :math:`C_o`. Finite, above 0 and at most 1. Only
       with ``weir_orifice``.
   * - ``flume.drains.<name>.coefficient``
     - real
     - ``0.302``
     - Coefficient :math:`k` of the approach-flow law, no unit. Finite,
       above 0. Only with ``approach_flow``. A value so small that the rate
       of a cell rounds to 0 aborts.
   * - ``flume.drains.<name>.froude_exponent``
     - real
     - ``-0.816``
     - Exponent :math:`\alpha` of the Froude number in the approach-flow
       law, no unit. Finite, at least -1 and at most 0. Only with ``approach_flow``.
   * - ``flume.drains.<name>.node``
     - string
     - none
     - The node of the drainage network that takes the water of these
       inlets (Drainage network, below). Not empty, and listed in
       ``flume.sewer.nodes_file``; read only with ``flume.sewer.inp_file``.
       Without it the water leaves the model.

The keys of an inlet are required, or allowed, for each name in
``flume.drains.names``; a key for a name not listed is unknown. A key of
the other type (``perimeter`` with ``approach_flow``, ``coefficient``
without it) aborts. An example of a list of street inlets:

.. code-block:: none

   flume.drains.names                  = street
   flume.drains.street.type            = approach_flow
   flume.drains.street.file            = inlets.txt
   flume.drains.street.area            = 0.4
   flume.drains.street.coefficient     = 0.226

.. _sec:SewerFiles:

Drainage network
----------------

The model is in :ref:`sec:Sewer`: a pipe network routed by EPA SWMM 5.2,
in a build with ``-DFLUME_WITH_SWMM=ON``. The inlets of a name with
``flume.drains.<name>.node`` send their water to that node, and the water a
full node cannot hold returns to the node's cell.

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.sewer.inp_file``
     - string
     - none (no network)
     - The SWMM input file of the network. In a build without SWMM the run
       stops. The file must open, give ``FLOW_UNITS CMS`` and
       ``ALLOW_PONDING NO``, hold no data in ``[INLET_USAGE]`` and no
       ``[EVENTS]``, and give a
       routing step and a duration above 0; its run must last at least to
       ``flume.stop_time``, and the run stops if it goes past the end of
       the SWMM run. At least one inlet must name a node; with
       ``exchange = head``, an outfall listed in ``nodes_file`` may take
       its place. A path that is not absolute starts at the directory of
       the run.
   * - ``flume.sewer.nodes_file``
     - string
     - required with ``inp_file``
     - A text file with one node per line: its name in the network, its x
       and its y in m, finite and inside the domain or on its edge. ``#``
       starts a comment; empty lines are skipped. At least one node, none
       twice, each a node of the network, at most one per cell (with
       ``exchange = head``, any number) and none in a building cell
       (``flume.buildings.file``). The cell is chosen as for a gauge. Nodes
       not listed stay in the network, and their overflow leaves the model.
       With ``exchange = overflow`` an outfall listed that no inlet names
       is not coupled, and the run names it at start-up. Not the same file
       as ``inp_file``.
   * - ``flume.sewer.exchange``
     - string
     - ``overflow``
     - How water moves between the network and the surface
       (:ref:`sec:Sewer`). ``overflow``: inlets drain into their node, and
       the overflow of a node returns to its cell. ``head``: as well, each
       outfall in ``nodes_file`` takes the level of its cell as its stage
       and gives its cell the net flow of its links (below 0, takes it),
       and an inlet drains its cell no lower than the head of its node.
       With ``head`` the network needs no inlets when ``nodes_file`` lists
       an outfall; inlets that name no node then drain out of the model.
       ``overflow`` or ``head``; ``head`` needs ``FLOW_ROUTING DYNWAVE``
       in ``inp_file``; no inlet may name an outfall, and no outfall in
       ``nodes_file`` may have its invert below the bed of its cell. A
       restart keeps the value of its run. Read only with ``inp_file``.
   * - ``flume.sewer.report_file``
     - string
     - ``sewer.rpt``
     - SWMM's report, written at the end of the run. Read only with
       ``inp_file``; not the same file as ``inp_file``, ``nodes_file`` or
       ``output_file``.
   * - ``flume.sewer.output_file``
     - string
     - ``sewer.out``
     - SWMM's binary results. Read only with ``inp_file``; not the same
       file as ``inp_file``, ``nodes_file`` or ``report_file``.

An example, with the inlets of the list ``street`` draining into the node
``J1``:

.. code-block:: none

   flume.drains.street.node = J1
   flume.sewer.inp_file     = network.inp
   flume.sewer.nodes_file   = nodes.txt

and ``nodes.txt``:

.. code-block:: none

   # node  x      y
   J1      120.5  48.0

With ``flume.sewer.exchange = head``, a manhole that can empty onto the
street is an ``ORIFICE`` link of the ``.inp`` from its junction to an
outfall at the rim, listed in the cell of the junction (:ref:`sec:Sewer`):

.. code-block:: none

   [OUTFALLS]
   ;;Name  Elevation  Type  Gated
   J1T     0.0        FREE  NO

   [ORIFICES]
   ;;Name  From  To   Type    Offset  Qcoeff  Gated
   M1      J1    J1T  BOTTOM  2.0     0.167   NO

   [XSECTIONS]
   M1      CIRCULAR  0.5    0      0      0

.. code-block:: none

   # node  x      y
   J1      120.5  48.0
   J1T     120.5  48.0

Inflows inside the domain
-------------------------

The model is in :ref:`sec:InflowSource`. Each inflow is a point or a line
inside the domain (on its edge too) with a hydrograph file read as that of
a discharge segment (``flume.bc.<name>.file``). No cell of an inflow may be
a building cell (``flume.buildings.file``): the run stops. Two inflows may
share a cell.

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.inflows.names``
     - strings
     - none
     - Names of the inflows, each of letters, digits and ``_``, none twice
       and no two that differ only in case.
       The water-balance column of each is ``inflow_<name>``.
   * - ``flume.inflows.<name>.location``
     - 2 reals
     - one of ``location`` and ``line``
     - x and y of a point, m, finite, inside the domain or on its edge. The
       cell is chosen as for a gauge (:ref:`sec:Gauges`). Not with
       ``line``.
   * - ``flume.inflows.<name>.line``
     - 4 reals
     - one of ``location`` and ``line``
     - x0 y0 x1 y1 of a line, m, finite, both ends inside the domain or on
       its edge, the two ends not the same point. Each cell takes the part of
       the line's length inside it. Not with ``location``.
   * - ``flume.inflows.<name>.file``
     - string
     - required
     - Hydrograph file: lines of a time in s and a discharge in m\ :sup:`3`/s
       (finite, at least 0), the times strictly increasing; ``#`` starts a
       comment (:ref:`sec:HydrographFiles`).
       Before the first time the discharge is the first one (the run prints
       a note when that is above 0), after the last time the last one.
   * - ``flume.inflows.<name>.interpolation``
     - string
     - ``linear``
     - ``linear`` interpolates the discharge in time between the entries;
       ``step`` holds each discharge to the next time.

The keys of an inflow are required, or allowed, for each name in
``flume.inflows.names``; a key for a name not listed is unknown.

Pumps
-----

The model is in :ref:`sec:Pumps`. Each pump takes water from the cell of
its intake and returns it to the cell of its outlet, or removes it from the
domain without an outlet. Neither cell may be a building cell
(``flume.buildings.file``), and the two may not be one cell: the run stops.
Two pumps may share a cell.

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.pumps.names``
     - strings
     - none
     - Names of the pumps, each of letters, digits and ``_``, none twice
       and none that ends in ``_return``. The pumps act in this order.
       The water-balance columns of each are ``pumped_<name>`` and, with
       an outlet, ``returned_<name>``.
   * - ``flume.pumps.<name>.intake``
     - 2 reals
     - required
     - x and y of the point the pump takes water from, m, finite, inside
       the domain or on its edge. The cell is chosen as for a gauge
       (:ref:`sec:Gauges`).
   * - ``flume.pumps.<name>.outlet``
     - 2 reals
     - none
     - x and y of the point the water returns to, m, finite, inside the
       domain or on its edge, in another cell than the intake. Without it
       the water leaves the domain.
   * - ``flume.pumps.<name>.rate``
     - real
     - one of ``rate`` and ``file``
     - Fixed discharge, m\ :sup:`3`/s, finite, at least 0. Not with
       ``file``.
   * - ``flume.pumps.<name>.file``
     - string
     - one of ``rate`` and ``file``
     - Pump curve file: lines of a level difference in m (outlet minus
       intake, strictly increasing, of either sign) and a discharge in
       m\ :sup:`3`/s (finite, at least 0, never above that of the line
       before); ``#`` starts a comment (:ref:`sec:PumpCurveFiles`). Needs
       ``outlet``. Not with ``rate``.
   * - ``flume.pumps.<name>.on_level``
     - real
     - none
     - Surface elevation of the intake cell, m, finite, at or above which
       the pump starts. Given with ``off_level``, and above it. Without the
       two the pump always runs.
   * - ``flume.pumps.<name>.off_level``
     - real
     - none
     - Surface elevation of the intake cell, m, finite, at or below which
       the pump stops. Given with ``on_level``, and below it. At or above
       the bed of the intake cell (checked in the first step).
   * - ``flume.pumps.<name>.outage``
     - reals
     - none
     - Spans over which the pump is out of service (a failure or a
       shut-down), as pairs of a start and an end time, s: an even number
       of values, at least 2, each finite and at least 0, strictly
       increasing (``50 120`` or ``20 40 100 150``). Over each span the
       pump moves no water; the on and off levels still switch it. The
       times are those of the run, as ``flume.stop_time``; a span outside
       the run does nothing, and a restart may give other spans. Without
       it the pump is always in service.

The keys of a pump are required, or allowed, for each name in
``flume.pumps.names``; a key for a name not listed is unknown.

Culverts
--------

The model is in :ref:`sec:Culverts`. Each culvert joins the cells of its two
ends, and the water goes from the higher surface to the lower at the
discharge of a rectangular barrel. Neither cell may be a building cell
(``flume.buildings.file``), and the two may not be one cell: the run stops.
Two culverts may share a cell. Every key of a culvert is required except
``flap_gate``, which is 0 when not given.

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.culverts.names``
     - strings
     - none
     - Names of the culverts, each of letters, digits and ``_``, none twice
       and none that ends in ``_end1`` or ``_end2``. The culverts act in this order.
       The water-balance columns of each are ``culvert_<name>_end1`` and
       ``culvert_<name>_end2``.
   * - ``flume.culverts.<name>.end1``
     - 2 reals
     - required
     - x and y of one end of the culvert, m, finite, inside the domain or
       on its edge. The cell that holds the point is the end.
   * - ``flume.culverts.<name>.end2``
     - 2 reals
     - required
     - x and y of the other end, m, finite, inside the domain or on its
       edge, in another cell.
   * - ``flume.culverts.<name>.width``
     - real
     - required
     - Width of the barrel, m, finite, above 0. For several equal barrels
       side by side, the sum of their widths.
   * - ``flume.culverts.<name>.height``
     - real
     - required
     - Height of the barrel, m, finite, above 0.
   * - ``flume.culverts.<name>.invert``
     - real
     - required
     - Elevation of the floor of the barrel, m, in the datum of the bed,
       finite, the same at both ends. At or above the bed of both end
       cells: it is an elevation, not a depth. This is checked in the first
       step, so a run with ``flume.max_step = 0`` does not reach the check.
       For a barrel that slopes, give the floor at its highest point; where
       the bed of an end cell is above the surveyed floor, lower that cell
       of the bed or give the bed elevation.
   * - ``flume.culverts.<name>.discharge_coefficient``
     - real
     - required
     - Discharge coefficient :math:`C` of :ref:`sec:Culverts`, finite,
       above 0 and at most 1. It holds the entrance, barrel and exit
       losses, and is set from the culvert at hand.
   * - ``flume.culverts.<name>.flap_gate``
     - integer
     - 0
     - 0 or 1. 0: the water goes either way. 1: a flap gate at the second
       end (``end2``) lets the water out of the barrel there and shuts against water
       from that side, so the water goes only from ``end1`` to ``end2``.
       In a step in which the second cell is the higher, nothing moves.
       The gate adds no loss of its own and does not leak.

The keys of a culvert other than ``flap_gate`` are required for each name in
``flume.culverts.names``; a key for a name not listed is unknown.

Weirs
-----

The model is in :ref:`sec:Weirs`. Each weir is a line of cell faces along
x or along y, between two cells of the domain (not on a side, also a
periodic one). Water crosses it only over
its crest, at the discharge of the weir law. The run stops when a weir lies
on the edge of the domain, holds no cell face, shares a face with another
weir, lies on the grid line next to that of another weir across the same
direction with a cell between the two, has a building cell (``flume.buildings.file``) beside it or has its
crest (any entry of its crest table) below the bed of a cell beside it, and when weirs are given with a
gradient of the air pressure (``flume.surge.*``). Two weirs may cross or
meet at a corner.

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.weirs.names``
     - strings
     - none
     - Names of the weirs, each of letters, digits and ``_``, none twice
       and none that ends in ``_lo`` or ``_hi``. The water-balance columns
       of each are ``weir_<name>_lo`` and ``weir_<name>_hi``.
   * - ``flume.weirs.<name>.start``
     - 2 reals
     - required
     - x and y of one end of the weir, m, finite, inside the domain or on
       its edge. It shares x or y with ``end``, and is not the same point.
       The weir lies on the grid line nearest to the shared coordinate, on
       the faces of the cells whose centre is between the two ends or at
       one of them. The shared coordinate must not be midway between two
       grid lines (within 1e-6 of a cell): the run stops. Two weirs across
       the same direction are not on neighbouring grid lines with a cell
       between them: the run stops. The run prints the faces of each weir
       at the start.
   * - ``flume.weirs.<name>.end``
     - 2 reals
     - required
     - x and y of the other end, m, finite, inside the domain or on its
       edge.
   * - ``flume.weirs.<name>.crest``
     - real
     - required, or ``.crest_file``
     - Elevation of the crest, m, finite, at or above the bed of every
       cell beside the weir. Not with ``.crest_file``.
   * - ``flume.weirs.<name>.crest_file``
     - string
     - none
     - Crest in time: a time in s and a crest elevation in m per line, as
       for a discharge segment (``flume.bc.<name>.file``); the times
       strictly increasing, the elevations finite and of either sign, each
       at or above the bed of every cell beside the weir. Before the first
       line the crest is that of the first line, after the last that of the
       last. The crest is read at the time of each stage of the step. For a
       gate, stop-logs or a barrier put up or taken down during the event.
       Not with ``.crest``.
   * - ``flume.weirs.<name>.interpolation``
     - string
     - ``linear``
     - ``linear`` or ``step``: how the crest of ``.crest_file`` varies
       between two lines, as for ``flume.bc.<name>.interpolation``. Read
       only with ``.crest_file``.
   * - ``flume.weirs.<name>.discharge_coefficient``
     - real
     - required
     - Discharge coefficient :math:`C` of the weir law, above 0 and at
       most 1.5. 1 is the broad crest without losses.
   * - ``flume.weirs.<name>.breach.time``
     - real
     - none
     - Breach at a time: from this time, s, finite, at or above 0, the
       crest of ``.crest`` falls linearly to ``.breach.base`` over
       ``.breach.duration``. Not with ``.breach.trigger_head``, not with
       ``.crest_file``.
   * - ``flume.weirs.<name>.breach.trigger_head``
     - real
     - none
     - Breach on overtopping: the breach starts at the end of the first
       step at which the largest head over the crest, :math:`h + z - z_c`
       in the wet cells on either side of the weir, reaches this value, m,
       finite, above 0 (read at the end of each step: a head already
       above it at the start starts the breach at the end of step 1). The
       run prints the start time and step. Not with ``.breach.time``,
       not with ``.crest_file``.
   * - ``flume.weirs.<name>.breach.base``
     - real
     - required with ``.breach.time`` or ``.breach.trigger_head``
     - Crest at the end of the breach, m, finite, below ``.crest`` and at
       or above the bed of every cell beside the weir. Read only with one
       of the two keys above.
   * - ``flume.weirs.<name>.breach.duration``
     - real
     - required with ``.breach.time`` or ``.breach.trigger_head``
     - Time the crest takes to fall from ``.crest`` to ``.breach.base``,
       s, finite, above 0. Read only with one of the two keys above.

The keys of a weir other than ``crest_file``, ``interpolation`` and
``breach.*`` are required for each name in ``flume.weirs.names``, with
``crest_file`` in place of ``crest`` for a crest in time; a key for a name
not listed is unknown. A breach lowers the whole weir; a wall is split into
several weirs to breach a section of it.

Bridges
-------

The model is in :ref:`sec:Bridges`. Each bridge is a line of cell faces
along x or along y, between two cells of the domain (not on a side, also a
periodic one), under a deck from the low chord to the high chord. Below the
low chord the faces keep the flux of the scheme; above it the flux is
blended with the discharge through the opening and over the deck. A bridge
is placed on the grid as a weir is, and the run stops in the same cases
(above), and also when a bridge shares a face with a weir, or a cell is
beside a bridge and a weir that do not lie end to end on one grid line, and
when bridges are given with an air pressure that varies
(``flume.surge.*``).

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.bridges.names``
     - strings
     - none
     - Names of the bridges, each of letters, digits and ``_``, none twice
       and none that ends in ``_lo`` or ``_hi``. The water-balance columns
       of each are ``bridge_<name>_lo`` and ``bridge_<name>_hi``.
   * - ``flume.bridges.<name>.start``
     - 2 reals
     - required
     - x and y of one end of the bridge, m, finite, inside the domain or on
       its edge. It shares x or y with ``end``, and is not the same point.
       The faces are chosen as for ``flume.weirs.<name>.start``. Two
       bridges across the same direction are not on neighbouring grid
       lines with a cell between them: the run stops. The run prints the
       faces of each bridge at the start.
   * - ``flume.bridges.<name>.end``
     - 2 reals
     - required
     - x and y of the other end, m, finite, inside the domain or on its
       edge.
   * - ``flume.bridges.<name>.low_chord``
     - real
     - required
     - Elevation of the underside of the deck, m, finite, above the bed of
       every cell beside the bridge.
   * - ``flume.bridges.<name>.high_chord``
     - real
     - required
     - Elevation of the top of the deck, m, finite, at or above
       ``low_chord``. Water above it also crosses over the deck.
   * - ``flume.bridges.<name>.opening_coefficient``
     - real
     - required
     - Coefficient :math:`C_O` of the opening under the deck, finite, above
       0 and at most 1. 1 is the opening without losses.
   * - ``flume.bridges.<name>.deck_coefficient``
     - real
     - required
     - Coefficient :math:`C_W` of the flow over the deck, the weir law
       with its crest at the high chord, finite, above 0 and at most 1.5.

The keys of a bridge are required for each name in
``flume.bridges.names``; a key for a name not listed is unknown.

Sub-grid channels
-----------------

The model is in :ref:`sec:Channels`. Each channel is a path of cells,
upstream first, each holding a rectangular channel narrower than the cell
with its bed below the bed of the cell. The run stops when the cells are
not square, a row of the channel file is outside the domain or on a cell
edge, two rows in a row are not in cells that share a face, a cell is used
twice (in one channel or in two), a channel has fewer than 2 rows, a width
is not above 0 and below the cell size, a channel bed is not below the bed
of its cell, a cell is a building cell (``flume.buildings.file``), or a
face between two cells of a channel is the face of a weir or a bridge. It
also stops when channels are given with ``flume.init.dam_position``,
``flume.init.wave_amplitude``, ``flume.init.surface_slope`` or
``flume.init.surface_curvature``: a channel starts from the level surface
of ``flume.init.surface_elevation``, or dry, with no discharge. Channels
cannot be used with an air pressure that varies (``flume.surge.*``): the
channels do not take the pressure head.

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.channels.names``
     - strings
     - none
     - Names of the channels, each of letters, digits and ``_``, none twice
       and none that ends in ``_inflow``, ``_outflow`` or ``_storage``. The
       water-balance columns of each are ``channel_<name>_inflow``,
       ``channel_<name>_outflow`` and ``channel_<name>_storage``.
   * - ``flume.channels.<name>.file``
     - string
     - required
     - Text file of one row per cell, upstream first:
       ``x y width bed_elevation``, m. Lines starting with ``#`` are
       comments. The point ``x y`` is inside the cell, not on its edge (the
       centre is safest). The width is above 0 and below the cell size; the
       bed elevation is below the bed of the cell, which is the bank. At
       least 2 rows.
   * - ``flume.channels.<name>.manning``
     - real
     - required
     - Manning coefficient of the channel, s/m\ :sup:`1/3`, above 0 and at
       most 1. The floodplain over the channel keeps
       ``flume.friction.manning`` or ``.manning_file``.
   * - ``flume.channels.<name>.inflow``
     - real
     - none
     - Constant discharge into the upstream end, m\ :sup:`3`/s, from 0 to
       1e6. Not with ``.inflow_file``. Without either the upstream end is a
       wall.
   * - ``flume.channels.<name>.inflow_file``
     - string
     - none
     - Hydrograph into the upstream end: a time in s and a discharge in
       m\ :sup:`3`/s per line, as for a discharge segment
       (``flume.bc.<name>.file``); each discharge from 0 to 1e6. Not with
       ``.inflow``.
   * - ``flume.channels.<name>.interpolation``
     - string
     - ``linear``
     - ``linear`` or ``step``: how the discharge of ``.inflow_file``
       varies between two lines, as for ``flume.bc.<name>.interpolation``.
       Read only with ``.inflow_file``.
   * - ``flume.channels.<name>.inflow_depth``
     - real
     - none
     - Depth at the upstream face, m, above 0 and at most 1e3. Read only with ``.inflow``
       or ``.inflow_file``. Without it the inflow enters at the larger of
       the depth of the first cell and the critical depth of the inflow.
   * - ``flume.channels.<name>.outlet``
     - string
     - required
     - ``free`` (the water leaves as it arrives: the first cell beyond the
       end has the depth and discharge of the last cell), ``level`` (a
       water level outside the end, ``.outlet_level``) or ``wall`` (no
       water leaves).
   * - ``flume.channels.<name>.outlet_level``
     - real
     - none
     - Water level outside the downstream end, m, from -1e5 to 1e5.
       Required with ``.outlet = level``, read only then.

The keys of a channel are required for each name in
``flume.channels.names``; a key for a name not listed is unknown.

Initial state
-------------

Without ``flume.init.surface_elevation`` the domain starts dry
(:ref:`sec:InitialState`).

.. list-table::
   :header-rows: 1
   :widths: 26 12 12 50

   * - Key
     - Type
     - Default
     - Meaning and allowed values
   * - ``flume.init.surface_elevation``
     - real
     - none
     - Elevation of the initial level surface. Finite. Cells whose bed is at
       or above it start dry.
   * - ``flume.init.velocity``
     - 2 reals
     - ``0 0``
     - Initial velocity where there is water, m/s. Finite. Needs
       ``flume.init.surface_elevation``. Only ``0 0`` with
       ``flume.channels.names``.
   * - ``flume.init.dam_position``
     - real
     - none
     - Coordinate of a dam along ``flume.init.dam_direction``. Finite, with
       a cell centre on each side. Needs ``flume.init.surface_elevation``
       (the low side) and ``flume.init.dam_surface_elevation``.
   * - ``flume.init.dam_surface_elevation``
     - real
     - none
     - Surface elevation in the cells whose centre is at or above the dam
       position. Finite. Required with a dam.
   * - ``flume.init.dam_velocity``
     - 2 reals
     - ``flume.init.velocity``
     - Velocity on the high side of the dam, m/s. Finite. Needs a dam.
   * - ``flume.init.dam_direction``
     - ``x`` or ``y``
     - ``x``
     - Direction the dam position is measured along. Needs a dam.
   * - ``flume.init.surface_slope``
     - 2 reals
     - ``0 0``
     - Slope of the initial surface about the centre of the domain. Finite.
       Needs ``flume.init.surface_elevation``. Not with a dam. For tests.
   * - ``flume.init.surface_curvature``
     - real
     - ``0``
     - Curvature of the initial surface about the centre, 1/m. Finite.
       Needs ``flume.init.surface_elevation``. Not with a dam. For tests.
   * - ``flume.init.wave_amplitude``
     - real
     - ``0``
     - Amplitude of one sine wave of the surface, with the velocity of a
       simple wave. Finite. Needs ``flume.init.surface_elevation`` and a
       periodic direction along the wave; not with a dam, a surface slope
       or a curvature. For tests.
   * - ``flume.init.wave_direction``
     - ``x`` or ``y``
     - ``x``
     - Direction the wave varies along. Needs a wave.

.. _sec:InputChecks:

Checks
------

* A key given the wrong number of values stops the run.
* A value of the wrong type, or a key with no value, is stopped by AMReX's
  parser; its message may not name the key. The parser accepts expressions:
  ``1e3`` is a valid integer.
* A key in another namespace that nothing reads stops the run when it ends,
  after the output is written. The message lists each such key with its
  value, also with ``amrex.verbose = 0``. The ``flume`` executable turns this
  check on (``amrex.abort_on_unused_inputs``); ``= 0`` turns it off. A run
  coupled to ERF starts from ERF's executable, which leaves the check off.
  AMReX's own ``amrex.parmparse.verbose`` (or ``amrex.parmparse.v``) is read
  and is not such a key; give one of the two spellings, not both.
* The bed and the initial state must be finite in every cell.
* Before every step and every plotfile the depth must be finite and not
  negative.
* The time step must be finite, above zero and large enough to change the
  time.
* A dry domain with ``flume.max_step`` alone and no rain ahead stops with a
  message asking for ``flume.stop_time`` (:ref:`sec:DryDomain`).

The integer keys have no joint limit on the number of boxes: a very large
``flume.n_cell`` with a small ``flume.max_grid_size`` can ask for more boxes
than memory holds.
