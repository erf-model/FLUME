FLUME: FLood and Urban inundation ModulE
=========================================

FLUME is a two-dimensional shallow-water flood solver for the
`Energy Research and Forecasting (ERF) <https://github.com/erf-model/ERF>`__
atmospheric code, built on `AMReX <https://github.com/AMReX-Codes/amrex>`__.
It solves the full shallow-water equations over a fixed bed with a
well-balanced finite-volume scheme, wetting and drying, Manning friction and
prescribed rain. It runs with MPI and compiles for CUDA, HIP and SYCL.

FLUME runs stand-alone, using only AMReX, taken from the commit ERF pins, or
inside ERF as its flood engine (``FLUME_WITH_ERF``, :ref:`sec:InsideERF`),
where its rain can be the surface precipitation of ERF's microphysics
(``flume.rain.type = microphysics``). The expansion of the name is a draft.

.. list-table:: Capabilities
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
   * - Terrain
     - Bed, buildings and Manning map from ESRI ASCII grids; a Python tool
       that writes them, and a conductivity map, from public US data
       (:doc:`Preprocessing`)
   * - Losses
     - Infiltration: Green-Ampt and the runoff curve number; storm-drain
       inlets (weir and orifice capacity, or capacity from the approach
       flow), one by one or from a list file; canopy interception (a storage
       capacity, one value or a map); evaporation at a prescribed rate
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
   :caption: USER GUIDE
   :maxdepth: 1

   Building
   Running
   CoupledExample
   TownExample
   GowanusExample
   BrooklynExample
   ManholeExample
   EATest4Example
   UrbanRainLabExample
   TideRainExample
   SubstationExample
   Inputs
   InputFiles
   Preprocessing
   Testing

.. toctree::
   :caption: THEORY
   :maxdepth: 1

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
   theory/WaterBalance
   theory/TimeStep

.. toctree::
   :caption: VERIFICATION
   :maxdepth: 1

   Verification
   TestCatalog
   References
