FLUME: FLood and Urban inundation ModulE
=========================================

FLUME is an open two-dimensional shallow-water flood model for city streets,
river basins, coasts and burned hillsides, built on
`AMReX <https://github.com/AMReX-Codes/amrex>`__. It solves the full
shallow-water equations with a well-balanced finite-volume scheme, wetting and
drying, Manning friction and rain. It runs with MPI and compiles for CUDA, HIP
and SYCL. It is meant to add local detail to national flood guidance, not to
replace it.

FLUME runs on its own, using only AMReX, taken from the commit ERF pins. It
began as the flood component of the
`Energy Research and Forecasting (ERF) <https://github.com/erf-model/ERF>`__
atmospheric code and can still run inside it as its flood engine
(``FLUME_WITH_ERF``, :ref:`sec:InsideERF`), where its rain can be the surface
precipitation of ERF's microphysics (``flume.rain.type = microphysics``). The
expansion of the name is a draft.

.. grid:: 1 2 2 2
   :gutter: 3

   .. grid-item-card:: Getting started
      :link: GettingStarted
      :link-type: doc

      Build FLUME and run a first case, a dam break.

   .. grid-item-card:: Running a flood case
      :link: Running
      :link-type: doc

      Terrain, buildings, friction and rain; output, flood maps, gauges, restart; running inside ERF.

   .. grid-item-card:: Examples
      :link: Examples
      :link-type: doc

      A coupled storm, a town, Gowanus, a king tide, a substation, a burned catchment.

   .. grid-item-card:: Verification and validation
      :link: Verification
      :link-type: doc

      Closed-form solutions, a solver benchmark, laboratory and field data.

   .. grid-item-card:: Limitations
      :link: Limitations
      :link-type: doc

      What a run requires, what FLUME does not model, and where results need care.

.. rubric:: Capabilities

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - Area
     - Available
   * - Scheme
     - HLLC flux with hydrostatic reconstruction; first and second order
   * - Wet and dry ground
     - Moving shorelines, non-negative depth, mass conserved
   * - Boundaries
     - Walls, periodic sides, outflow and zero-gradient segments, discharge
       segments with a hydrograph, stage segments with a prescribed water
       level, outflow at normal depth or by a rating curve; inflows at a point or along a line inside
       the domain; pumps from one point to another or out of the domain,
       optionally out of service for part of the event
   * - Friction
     - Manning, one coefficient or a map
   * - Rain
     - Constant rate, hyetograph, gridded rain, moving storm cell; inside
       ERF, the surface precipitation of ERF's microphysics; a Python tool
       that writes design storms from NOAA Atlas 14 (:doc:`Preprocessing`)
   * - Ungauged inflow
     - A Python tool that turns the rain on a basin outside the domain
       into an inflow by the NRCS dimensionless unit hydrograph
       (:doc:`Preprocessing`)
   * - Terrain
     - Bed, buildings and Manning map from ESRI ASCII grids; a Python tool
       that writes them, and a conductivity map, from public US data
       (:doc:`Preprocessing`)
   * - Losses
     - Infiltration: Green-Ampt, with an optional recovery of the soil
       between storms, the runoff curve number, and a capacity that falls
       as a soil layer fills (SMA); storm-drain
       inlets (weir and orifice capacity, or capacity from the approach
       flow), one by one or from a list file; canopy interception (a storage
       capacity, one value or a map); evaporation at a prescribed rate,
       from the surface and, as an option, from the soil layer;
       burn severity classes that scale the Green-Ampt conductivity, the
       Manning coefficient and the canopy capacity by input factors
   * - Surge
     - Wind stress and a gradient of the air pressure, the same in every
       cell, constant or from a table in time; or a wind and an air
       pressure that vary in space, from a series of ESRI ASCII grids
   * - Structures
     - Culverts between two cells; weirs along cell faces, with a crest
       elevation and a discharge coefficient, free and drowned flow;
       bridges along cell faces, with an opening under a deck and flow over
       the deck
   * - Rivers
     - Sub-grid channels: rivers narrower than a cell, a rectangular
       channel in each cell of a path, with its own inflow, outlet and
       Manning coefficient, exchanging water with the floodplain over its
       bank
   * - Grid
     - One uniform grid; the full shallow-water equations on every cell
   * - Output
     - AMReX plotfiles, flood maps, water-balance log, gauge time series,
       checkpoint and restart
   * - Verification
     - Closed-form solutions; conservation, regression and decomposition
       checks (:doc:`Verification`)

.. toctree::
   :caption: User guide
   :maxdepth: 1
   :hidden:

   GettingStarted
   Building
   Running
   Inputs
   InputFiles
   Preprocessing
   Testing
   Limitations

.. toctree::
   :caption: Examples
   :maxdepth: 1
   :hidden:

   Examples
   CoupledExample
   TownExample
   GowanusExample
   TideRainExample
   SubstationExample
   BurnScarExample
   LasFloresExample

.. toctree::
   :caption: Theory
   :maxdepth: 1
   :hidden:

   theory/Equations
   theory/Terrain
   theory/Discretization
   theory/WettingDrying
   theory/SourceTerms
   theory/Boundaries
   theory/Surge
   theory/Weirs
   theory/Bridges
   theory/Channels
   theory/Sediment
   theory/WaterBalance
   theory/TimeStep

.. toctree::
   :caption: Verification and validation
   :maxdepth: 1
   :hidden:

   Verification
   EATest4Example
   UrbanRainLabExample
   ManholeExample
   BrooklynExample
   MontecitoExample
   BearCreekExample
   NorthClearCreekExample
   TestCatalog
   References
