Test catalogue
==============

Tests named ``*_np1``, ``*_np2``, ``*_np4`` run on 1, 2 and 4 MPI ranks.
Tests named ``*_second_order`` repeat a test with ``flume.order = 2``.
"eps" is the machine epsilon of the build.

Grid, output and time loop
--------------------------

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``skeleton_np*``, ``skeleton_defaults``
     - Plotfile headers and every cell against a closed form: names, step,
       time, domain, cell size, box coverage, one data file per rank. The
       defaults of the grid and output keys.
   * - ``test_timeout_scale``
     - Each test's time limit is the one set in ``Tests/`` times
       ``FLUME_TEST_TIMEOUT_SCALE``: pinned for four tests set in different
       places, and no limit below the smallest one (60 s) times the scale,
       which a test left unscaled would show.
   * - ``test_mpi_label``
     - The label ``mpi`` marks exactly the tests whose command starts the
       MPI launcher on 2 or more ranks, the tests that require a fixture
       set up by one of them (at any depth), and this test. Each test that
       starts 2 or more ranks has at least that many ``PROCESSORS``.
       Registered only with ``FLUME_MPI=ON``.
   * - ``skeleton_parmparse_*``
     - A run given ``amrex.parmparse.verbose`` (``= 1``, ``= 0``) or
       ``amrex.parmparse.v`` ends with exit code 0 and reports no unused
       key.
   * - ``uniform_np*``, ``uniform_channel_x``, ``_y``
     - A uniform flow in a periodic domain, or along a channel between
       walls, is unchanged in every plotfile; step count and times as
       computed by hand (step 0.0625 s, 16 steps).
   * - ``uniform_defaults``, ``uniform_gravity_default``,
       ``uniform_last_step_cut``, ``uniform_stop_time_roundoff``,
       ``uniform_max_step_first``, ``uniform_negative_u``, ``_v``,
       ``uniform_unequal_cells``, ``uniform_stop_time_zero``,
       ``uniform_max_step_zero``
     - Defaults of ``flume.cfl``, ``flume.plot_int`` and ``flume.gravity``;
       the last step shortened or lengthened onto the stop time; a step
       limit before the stop time; negative velocities; cells of 2 m by
       1 m; a stop time or step limit of zero.
   * - ``dry_stop_time``, ``dry_stop_time_huge``
     - A dry domain takes one step to the stop time, also for 10\ :sup:`308`
       s.
   * - ``max_dt_plane``
     - Rain of 50 mm/h on a sloping plane, 64 x 8 cells of 1 m, 600 steps
       of ``flume.max_dt = 0.25`` s on 2 ranks (``Tests/ERF``). Each
       plotfile is at step N and time 0.25 N exactly, so every step was
       ``flume.max_dt``. The stand-alone run of ``erf_flume_plane``.
   * - ``max_dt_dry_no_stop_time``
     - A dry domain with no rain and no stop time takes steps of
       ``flume.max_dt``: 3 steps of 2.5 s.
   * - ``abort_max_dt_zero``, ``abort_max_dt_negative``
     - ``flume.max_dt`` of 0 or below stops the run.

Initial state and water at rest
-------------------------------

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``sloping_bed_initial``, ``dam_initial_on_centre``, ``_y``,
       ``bowl_mound_initial``
     - Every cell of the initial state against its closed form; a cell
       centre on the dam belongs to the high side.
   * - ``sloping_bed_np*``
     - A lake at rest that does not cover its sloping bed, in 8 uneven
       boxes: every cell after three steps; the step is reduced over ranks
       that hold only dry boxes.
   * - ``lake_at_rest_np*``, ``lake_at_rest_islands``,
       ``lake_at_rest_islands_dry_depth``
     - Level surface over a rough bed, 50 steps: unchanged within 16 eps of
       the surface elevation; with dry islands; with a dry depth of 0.05 m.
   * - ``lake_at_rest_dry_depth_at_a_face``
     - The dry depth set to the depth one side of a face presents: the cut
       is decided once per face and the lake stays at rest (64 eps).
   * - ``lake_at_rest_segments``, ``_second_order``,
       ``lake_at_rest_islands_segments_second_order``
     - The lake with outflow and wall segments, every value a signalling
       NaN at the start; the one with islands at second order only.

Wetting and drying
------------------

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``draining_column_cfl_0.8``, ``_cfl_1.0``,
       ``draining_column_second_order``
     - One column of water between dry cells, to 5 s: no negative depth,
       mass within 16 eps, no discharge in dry cells; at second order on 2
       ranks with CFL 0.5, the mass only.
   * - ``draining_column_first_step``
     - The closed form of the first step at CFL 1: fluxes scaled by
       :math:`3 / (4 n)`, the column ends empty (64 eps).
   * - ``draining_column_round_off``
     - A depth the outflow limit leaves a rounding error below zero is set
       to zero.
   * - ``film_passes_no_water``, ``film_behind_a_bed_step``
     - A film below the dry depth passes no water on; the tolerance acts on
       the depth at the face, not on the depth of the cell.
   * - ``thin_film_time_step``
     - A fast film below the dry depth does not set the time step (2 steps;
       1130 with a dry depth of 0).

Dam break and shear
-------------------

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``dam_break_x_np*``, ``dam_break_y``
     - Wet-bed exact solution at 5 s: L1 errors, constant state, shock
       position, mass (:doc:`Verification`).
   * - ``dam_break_dry_x``, ``_y``, ``dam_break_dry_x_no_tolerance``
     - Ritter's solution: L1 errors, no negative depth, no water beyond the
       exact front; with a dry depth of 0, a trace below 10\ :sup:`-11` of
       the depth.
   * - ``dam_break_dry_first_step_x``, ``_y``
     - The closed form of the first step: pins the dry-bed wave speeds.
   * - ``dam_break_x_second_order_one_cell_wide``
     - Walls one cell apart, narrower than the two ghost layers.
   * - ``shear_x_np*``, ``shear_x_reversed``, ``shear_y``
     - A jump of the tangential velocity carried by a uniform flow: bounded,
       conserved, within one cell of its place; at most 10 cells wide at
       order 2.
   * - ``basin_mass_np*``, ``basin_mass_second_order_thin_boxes``,
       ``_one_cell_boxes``
     - A dam break over a rough bed between four walls, 20 s: mass within
       16 eps, also in boxes two cells and one cell wide.

Moving shoreline and convergence
--------------------------------

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``bowl_planar_half``, ``_half_fine``, ``bowl_planar``,
       ``bowl_radial_half``, ``_half_fine``, ``bowl_radial``
     - Thacker's planar and radial solutions on 100 and 200 cells, half a
       period and three periods: L1 errors, no negative depth, mass.
   * - ``wave_x_first_order``, ``wave_x_second_order``, ``_fine``,
       ``_finest``, ``wave_y_second_order``, ``_fine``,
       ``wave_x_second_order_wide_cells``, ``_one_cell_wide``
     - Simple wave at 1 s on 100, 200 and 400 cells: each bound is below
       half the error of the run on cells twice as large, so a first-order
       scheme fails.

Friction
--------

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``friction_channel``, ``_steady``, ``_second_order``,
       ``_second_order_half_step``, ``friction_channel_second_order_steady``,
       ``_diagonal``, ``_y``, ``_slowing``, ``_walls``, ``_gravity``
     - Discharge against :math:`q(t)` in an inclined periodic channel:
       transient and steady, slope along x, y and diagonal, starting above
       the normal discharge, between walls, with another gravity.
   * - ``friction_thin_film_second_order``,
       ``friction_film_uneven_second_order``
     - A stiff film: 5 steps of 2 s against a friction time of 0.0645 s; a
       film of uneven depth follows the local Manning discharge within
       3e-3.
   * - ``friction_lake_at_rest_islands_order1``, ``_order2``,
       ``friction_basin_mass_second_order``
     - Friction does not move still water or change the mass.

Boundaries
----------

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``dam_break_dry_x_outflow``, ``_y_outflow``
     - A dry-bed front leaves through an outflow side; Ritter's solution
       holds inside.
   * - ``dam_break_x_outflow``
     - A shock leaves through an outflow side; the reflected wave is
       bounded.
   * - ``outflow_whole_side``, ``outflow_split_side``
     - One segment and two that meet inside a box give identical plotfiles.
   * - ``partial_outflow``
     - A side that is half outflow, half wall: Ritter's solution in the
       open rows, the bore depth in the wall rows.
   * - ``outflow_boxes_one_box``, ``outflow_boxes_one_cell``
     - One box and boxes of one cell give the same cells.
   * - ``boundary_segment_cells``
     - A centre on the first coordinate of a range is in the segment; a
       centre on the second is not.

Outflow sides
-------------

Decks in ``Tests/Outflow``, checked by ``check_outflow.py`` from the
``out_<segment>`` columns of the water-balance log. Each case runs with
``outflow`` segments, which let no water in, and with ``zero_gradient``
segments, which do.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``outflow_step_no_inflow_order1``, ``_order2``
     - Still water over a bed that steps down by 0.1 m to an outflow side,
       moving inward at 10\ :sup:`-4` m/s: no ``out`` column falls or goes
       below zero (64 eps of the volume), and the domain stores no more
       than it held. At least 100 m\ :sup:`3` leave by 300 s, which a wall
       would not pass.
   * - ``outflow_step_zero_gradient_takes_in``
     - The same case with a ``zero_gradient`` segment takes water in: 200.8
       m\ :sup:`3` become 8974 m\ :sup:`3` in 300 s (at least 10 times is
       required).
   * - ``outflow_valley_keeps_rain_order1``, ``_order2``
     - Rain on a valley that falls away from two outflow sides, on 2 ranks:
       the stored water is the rain, 10/3 m\ :sup:`3`, to
       10\ :sup:`-12`, and nothing crosses either side.
   * - ``outflow_valley_zero_gradient_takes_in``
     - The same case with ``zero_gradient`` segments lets in
       2.0 :math:`\times` 10\ :sup:`-3` m\ :sup:`3` through each side (at
       least 1.001 times the rain stored is required).
   * - ``outflow_pond_no_inflow_order1``, ``_order2``
     - Rain on a rough plane ponds against a wall between two outflow
       sides, on 3 ranks and 8 boxes: no water enters, and the domain
       stores no more than the rain. At least 30 m\ :sup:`3` leave.
   * - ``outflow_pond_zero_gradient_takes_in``
     - The same case with ``zero_gradient`` segments stores 8069
       m\ :sup:`3` from 333 m\ :sup:`3` of rain at 1200 s (at least 5
       times the rain is required).
   * - ``outflow_backwater_uniform_order2``, ``_order1``
     - Uniform flow down a slope of 0.02 to an ``outflow`` side
       (``Tests/Outflow/inputs_backwater``): with the ghost bed that
       continues the slope, every cell holds the normal depth to
       1.2 :math:`\times` 10\ :sup:`-12` at second order, and within 2 %
       at first order (0.6 % low).
   * - ``outflow_backwater_copy_bed_order1``
     - The same with ``flume.bc.extrapolate_bed = 0``: the flow backs up
       and the last cell is 1.2812 m deep (within 1 %).

Inflow hydrographs
------------------

Decks in ``Tests/Inflow``, checked by ``check_inflow.py`` against closed
forms and by ``check_balance.py`` against the integral of the hydrograph.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``inflow_uniform_subcritical_order1``, ``_order2``
     - Uniform subcritical flow fed with its own discharge stays uniform for
       3419 steps on 4 ranks (4096 eps).
   * - ``inflow_rarefaction_{xlo,xhi,ylo,yhi}_order1``, ``_order2``
     - The discharge drops: the depth of the plateau next to each of the
       four sides follows from the invariant kept across the rarefaction.
   * - ``inflow_dry_fan_order1``, ``_order2``
     - Supercritical inflow onto a dry bed: the critical depth at the face
       and the rarefaction to the dry front.
   * - ``inflow_normal_depth_steep_order1``, ``_order2``
     - Steady inflow down a steep slope with friction reaches the normal
       depth.
   * - ``inflow_basin_volume_np4``, ``_swapped``, ``inflow_basin_late_start``
     - Two segments on a closed basin: each inflow column, and the stored
       water, equal the integral of the hydrograph (``linear``, ``step``,
       and a file that starts after 0 s) to round-off.
   * - ``inflow_basin_lake_at_rest``
     - Segments with no discharge keep still water still.
   * - ``inflow_dry_no_stop_time``
     - The hydrograph sets the step of a dry domain with no stop time.
   * - ``inflow_restart_reference``, ``inflow_restart_np2``,
       ``_np2_np1``
     - A restart while hydrograph ``a`` rises gives every plotfile to the
       last bit, and the log byte for byte on the same ranks.

Prescribed level
----------------

Decks in ``Tests/Stage``, checked by ``check_stage.py`` against closed
forms (:doc:`Verification`) and by ``check_balance.py``.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``stage_rest_order1``, ``_order2``
     - Still water under three stage segments at its level, over a rough,
       partly dry bed, stays at rest to round-off on 3 ranks.
   * - ``stage_fill_order1``, ``_order2``; ``stage_drain_order1``,
       ``_order2``
     - A dry sloping channel fills to the level, and a flat one drains to
       it: level surface, stored volume, and water entered equal to water
       stored. The water entered adds up some 10500 steps; in single
       precision it is allowed up to 1024 epsilons of the volume for the
       rounding of the depths.
   * - ``stage_rising_bed_order1``, ``_order2``
     - A bed that rises toward the stage side (``Tests/Stage/inputs_rise``),
       with the second ghost layer dry over the continued bed: the basin
       comes to rest at the level, every depth within 3e-13 m.
   * - ``stage_rarefaction_order1``, ``_order2``, ``_{xhi,ylo,yhi}``
     - A level below still water: the state behind the rarefaction, on
       each of the four sides.
   * - ``stage_bore_order1``, ``_order2``, ``_{xhi,ylo,yhi}``
     - A level above still water: the state behind the bore and its
       position, on each of the four sides.
   * - ``stage_overfall_order1``, ``_order2``;
       ``stage_below_critical_order2``
     - A level below the bed, and one below the critical depth: the
       critical point at the side.
   * - ``stage_dry_bed_order1``, ``_order2``; ``stage_dry_bed_late``
     - A level above a dry bed, from the start and from 10 s (a file):
       the fan to the dry front; the level sets the step of a dry domain.
   * - ``stage_fast_outflow_{low,high,below_conjugate}_order1``, ``_order2``;
       ``stage_jump_order1``, ``_order2``
     - Water that leaves faster than the waves: uniform to round-off under
       a level below the bed and under two levels below its conjugate depth; under a
       higher level, the jump that runs up the channel.
   * - ``stage_bore_along_side``
     - Water that moves along the side: the water that enters carries no
       momentum along it.
   * - ``stage_bore_file``, ``_file_step``, ``_file_linear_differs``
     - A level file of one entry, and one of two entries held between
       them, give the bore of the constant level; read linearly, the same
       file does not.
   * - ``stage_file_negative_level``
     - A level file may hold levels below 0.
   * - ``stage_step_dry_bed``, ``stage_step_level_drop``
     - The first step against its closed form where the state outside the
       segment bounds it: over a dry bed that rises along the side, and
       beside still water under a level that drops within the step.
   * - ``stage_level_time_order1``
     - At first order each step takes the level at its start: water under
       a level that rises at 10 s is at rest at 10 s.
   * - ``stage_one_cell_order1``
     - One cell across the side at first order: the water balance closes.
       At second order the run stops (``abort_stage_one_cell_order2``).
   * - ``stage_tide_order2``, ``_order2_coarse``, ``_order1``
     - A small tide in a closed frictionless channel against the linear
       closed form with its reflections, at three gauges, the time by
       which the surface is late, and the volume that entered. The wave
       is 10\ :sup:`-4` of the depth: in single precision the bounds add a
       number of roundings of the depth, and a surface late by one step
       is not detected there.
   * - ``stage_restart_reference``, ``stage_restart_np2``, ``_np2_np1``
     - A restart of the tide run gives every plotfile to the last bit,
       and the log byte for byte on the same ranks.

Dry cells in the step
---------------------

Decks in ``Tests/DryCells`` and of other folders. Each name is a pair:
``<name>_all`` runs with ``flume.skip_dry_cells = 0`` and is checked as the
test it is taken from; ``<name>`` runs with the default and is compared with
it by ``check_same.py``.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``dry_cells_town_order1``, ``_order2``
     - A dry town with a discharge, a stage and an outflow segment on 5
       ranks: plotfiles and log the same byte for byte, 40 m\ :sup:`3`
       entered, at least 400 dry and 400 wet cells at the end.
   * - ``dry_cells_town_one_box``
     - The same on one rank and one box, at second order.
   * - ``dry_cells_film_order1``, ``_order2``
     - Rain and a dry depth of 5 mm: at least 400 cells hold a film that
       counts as dry.
   * - ``dry_cells_bowl_order1``, ``_order2``
     - Half a period of the planar surface in the bowl on 3 ranks: a
       shoreline that moves in every step.
   * - ``dry_cells_streets_order1``, ``_order2``
     - The dam break through streets on 2 ranks.
   * - ``dry_cells_column_order1``, ``_order2``
     - The draining column on 3 ranks, where the outflow limit scales the
       fluxes.
   * - ``abort_skip_dry_cells_two``, ``_negative``, ``_two_values``
     - ``flume.skip_dry_cells`` other than 0 or 1, or with two values,
       stops the run.

Dry boxes in the step
---------------------

Decks in ``Tests/DryBoxes``, ``Tests/DryCells/inputs_town`` and
``Tests/RatingCurve/inputs_channel_dry``, in boxes of 4 x 4 cells (16 x 2
for the channel). Each name is a pair as above, compared by
``Tests/DryBoxes/check_same.py``; ``<name>`` must also print the pinned
number of boxes it left out, and ``<name>_all`` must not print it.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``dry_boxes_film_order1``, ``_order2``
     - A film below the dry depth that starts moving, beside a pool, on 3
       ranks: its boxes hold a discharge in the first stage, so they are
       computed then, and are left out from the second stage on until the
       wave of the pool reaches them. 3.968 m\ :sup:`3` stay.
   * - ``dry_boxes_film_signed_zero``
     - The same deck on a dry bed under a negative velocity: the initial
       discharges of the dry cells are -0, which the update writes as +0,
       so their boxes are computed in the first stage. 3.2 m\ :sup:`3`
       stay.
   * - ``dry_boxes_sheet``
     - A sheet that drains out of an outflow side and evaporates below the
       dry depth, with a dry end at the other outflow side, with
       ``amrex.init_snan=1``: fluxes of a box left out from the first stage.
   * - ``dry_boxes_sheet_pool``
     - The same with a pool at the other end: fluxes of a box left out
       after a stage with water leaving it. ``dry_boxes_sheet_pool_np1``
       pins the same number on 1 rank.
   * - ``dry_boxes_sheet_pool_restart``
     - The same run stopped at step 20, while the boxes at the west end
       are left out, and restarted: every plotfile and the log are those
       of ``dry_boxes_sheet_pool`` (``Tests/Restart/check_restart.py``).
   * - ``dry_boxes_town_order1``, ``_order2``
     - The dry town of ``dry_cells_town`` on 5 and 3 ranks in 100 boxes:
       the boxes of the discharge segment are always computed.
   * - ``dry_boxes_channel``
     - The dry channel of ``normal_depth_dry_start`` in boxes of 16 on 3
       ranks: a discharge segment on a low side.
   * - ``dry_boxes_bridge``
     - A bridge between a pool and a dry basin (``Tests/Bridges/inputs_basins``)
       on 3 ranks: the boxes beside the bridge are always computed (the
       pinned count is 50 instead of 42 without that).

Normal depth and rating curve
-----------------------------

Decks in ``Tests/RatingCurve``, checked by ``check_rating.py`` against
closed forms (:doc:`Verification`), by ``check_stage.py``, by
``check_balance.py`` and by ``check_shift.py``.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``normal_depth_uniform_order1``, ``_order2``, ``_{xlo,yhi,ylo}``
     - Uniform flow down a channel passes a segment of the bed slope
       without change: depth, discharge and outflow rate, on 3 ranks and on
       each of the four sides.
   * - ``normal_depth_dry_start``
     - The same state from a dry bed; the segment column never falls while
       the front arrives.
   * - ``normal_depth_supercritical_order1``, ``_order2``
     - Fast uniform flow leaves without the law acting.
   * - ``normal_depth_manning_map``
     - Two lanes with their own Manning coefficient under one segment:
       the law takes the coefficient of each boundary cell.
   * - ``normal_depth_drawdown``, ``normal_depth_backwater``
     - An outlet slope steeper or milder than the bed: the profile of
       gradually varied flow up the channel.
   * - ``rating_curve_section_order1``, ``_order2``, ``_serial``;
       ``rating_curve_section_settle``
     - A section with two depths under its curve: steady to round-off,
       each face with the mean velocity; the same state reached from still
       water at another level.
   * - ``rating_curve_pool_order1``, ``_order2``, ``_order2_fine``,
       ``_serial``
     - A basin that drains through a curve of three pieces: the stored
       volume in time against the closed form, and the segment column.
   * - ``rating_curve_rest_order1``, ``_order2``;
       ``rating_curve_closed_order1``, ``_order2``
     - Below the first elevation of the curve nothing leaves: still water
       over a rough bed stays at rest, and water that runs towards the
       segment meets a wall.
   * - ``rating_curve_nearly_closed_order1``, ``_order2``
     - Water that runs towards a curve that passes 1 l/s: the segment
       column, written every step, never falls.
   * - ``rating_curve_still_at_first_elevation``
     - Still water with its surface at the first elevation of the curve,
       0.5 m, second order: the segment column stays within 4 machine
       epsilons of the stored volume on every step (round-off motion lets
       2.2e-16 of it out on builds without fused multiply-adds).
   * - ``rating_curve_shear_reference``, ``rating_curve_shear``;
       ``rating_curve_front_reference_order1``, ``_order2``,
       ``rating_curve_front_order1``, ``_order2``
     - Pairs of runs, periodic across, that differ only in a velocity of
       1 m/s along the side: a shear layer that leaves through a curve,
       and a dry-bed dam break that reaches a nearly closed curve. The
       depth and the discharge normal to the side agree to the last bit
       and the discharge along the side differs by 1 m/s times the depth
       (to 4096 epsilons; to 10\ :sup:`-4` with the wet and dry front).
   * - ``rating_curve_falling_share``
     - A curve under which the discharge of a face falls as the level
       rises: the note at the start of the run.
   * - ``rating_curve_step``
     - The first step where the state outside the segment bounds it.
   * - ``rating_curve_restart_reference``, ``_np2``, ``_np2_np1``;
       ``normal_depth_restart_reference``, ``_np2_np1``
     - A restart gives every plotfile to the last bit, on the same ranks
       and on another number.
   * - ``rating_curve_restart_as_outflow``,
       ``normal_depth_restart_as_rating_curve``
     - A restart with the type of the segment changed starts, prints the
       new segment and closes its water balance.
   * - ``normal_depth_cells_with_friction``
     - Cells without friction outside the segment do not stop the run.
   * - ``dry_cells_normal_depth_order1``, ``_order2``;
       ``dry_cells_rating_curve_order1``, ``_order2``
     - With and without ``flume.skip_dry_cells``: a channel that fills
       towards a dry normal-depth side, and the basin whose cells fall dry
       beside the rating curve, give the same plotfiles and log byte for
       byte.

SWASHES steady states
---------------------

Decks in ``Tests/SWASHES``, checked by ``check_swashes.py`` against the exact
solutions of ``swashes.py`` (:doc:`Verification`). Each case runs at first
and second order (``swashes_<case>_order1``, ``_order2``) on 200 x 2 cells,
3 ranks and 4 boxes of uneven size. Each test checks the bed of the raster,
that both rows are the same and nothing crosses, the relative L1 error of
the depth between two bounds, the largest errors of the depth and the
discharge, and the change of the depth over the last steps.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``swashes_bump_subcritical_*``, ``swashes_bump_transcritical_*``
     - Flow over a bump without friction: the bed-slope term, a
       ``discharge`` side and a ``stage`` side, which the transcritical
       flow leaves supercritical and does not feel.
   * - ``swashes_bump_shock_*``
     - The same bump with a jump, held by the level downstream; three cells
       each side of the jump are left out of the largest errors.
   * - ``swashes_long_subcritical_*``, ``swashes_long_transcritical_*``
     - MacDonald channels of 1000 m with Manning friction, from dry: a
       ``stage`` side, and an ``outflow`` side behind supercritical flow.
   * - ``swashes_short_shock_*``, ``swashes_short_transcritical_*``
     - MacDonald channels of 100 m: a jump at 200/3 m set by the level, and
       flow that turns supercritical in the middle.
   * - ``swashes_rain_subcritical_*``
     - A MacDonald channel of 1000 m under rain of 3600 mm/h: the discharge
       grows along the channel.
   * - ``swashes_long_subcritical_order2_old``
     - ``flume.wet_bed_slope``, ``flume.sources_in_stages`` and
       ``flume.bc.extrapolate_bed`` at 0: the scheme before those options,
       pinned to its L1 error of 4.63 :math:`\times` 10\ :sup:`-3`.
   * - ``swashes_bump_transcritical_order2_old``
     - ``flume.wet_bed_slope = 0``, pinned to 4.29 :math:`\times`
       10\ :sup:`-4` (6.15 :math:`\times` 10\ :sup:`-4` with it).
   * - ``abort_wet_bed_slope_two``, ``abort_sources_in_stages_two``,
       ``abort_extrapolate_bed_two``, ``abort_extrapolate_bed_negative``
     - ``flume.wet_bed_slope``, ``flume.sources_in_stages`` or
       ``flume.bc.extrapolate_bed`` other than 0 or 1 stops the run.
   * - ``abort_wet_bed_slope_order1``, ``abort_sources_in_stages_order1``
     - Either second-order key given with ``flume.order = 1`` stops the
       run.
   * - ``reconstruct_unit``
     - The reconstruction of one cell (``Tests/Reconstruct``, a driver
       linked to the FLUME library), with and without the wet bed slope:
       the bed slope used on a smooth slope, refused at a bed step larger
       than the depth (no side below 0 deep), and not used next to a dry
       cell; every side exact.

Rasters
-------

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``raster_bed_plane``, ``raster_bed_coarse``,
       ``raster_bed_relative_path``
     - Bilinear interpolation reproduces a plane; edge values are held
       within half a raster cell of the sides.
   * - ``raster_streets``, ``_mask``, ``_small_boxes``,
       ``raster_streets_overtop``
     - A dam break through streets: 256 building cells stay dry, mass
       within 64 eps; heights and a mask give the same footprints; water
       goes over low buildings.
   * - ``raster_lake_at_rest_order_1``, ``_order_2``
     - Water at rest among and over buildings.
   * - ``raster_manning_rows``, ``raster_manning_uniform_*``,
       ``raster_manning_ties``
     - Each row follows :math:`q(t)` with its own coefficient; a uniform
       map equals the scalar key to the last bit; a centre on a raster edge
       takes the cell above.
   * - ``tools_pytest``
     - The pytest tests of ``tools/tests`` (the preprocessing tools, the
       exports, the site builder and the scenario runner) on synthetic
       data (``tools/README.md``). Label ``tools``; registered when pytest,
       numpy, scipy, rasterio, pyproj, shapely, geopandas and pandas
       import. Where only pytest and numpy import,
       ``tools_prepare_design_storm``, ``tools_run_scenarios`` and
       ``tools_prepare_unit_hydrograph`` run the tests of those three
       tools, and ``tools_streams`` those of the stream options of
       ``prepare_rasters.py`` (``test_streams.py``): the drainage areas,
       the stream cells, the breached bed and the depression volumes of a
       channel with a barrier worked by hand; a confluence; the threshold
       at an exact cell count; the running minimum along a reach; the
       stream line across a filled hollow, the same with the rows turned;
       on random beds, only stream cells change and only downward; the
       slopes of the stream cells of the channel, on a bed that is not
       symmetric and with a building on the stream; the ranges of the
       options.

Rain
----

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``rain_flat_constant_np*``, ``rain_flat_hyetograph_step``,
       ``_linear``, ``_step_file_linear``, ``_late_start``
     - Every cell of a flat, closed domain holds the rain fallen, at every
       plotfile time (4 eps per step); discharges exactly 0.
   * - ``rain_flat_deep_water``
     - Rain below the rounding of the depth is kept by the compensated sum.
   * - ``rain_flat_no_stop_time``, ``rain_dry_burst_no_stop_time``,
       ``rain_dry_tiny_rate``, ``rain_dry_start_discharge``
     - A dry domain under rain gets a finite step, also from a burst ahead
       and from a rate of 1e-300 mm/h; discharges of a dry domain are 0.
   * - ``rain_basin_volume``
     - The volume of a closed basin with moving water grows by the rain
       fallen.
   * - ``rain_plane_kinematic_wave``, ``_order2``
     - Depth and outlet discharge against the kinematic-wave solution to
       900 s.
   * - ``rain_plane_kinematic_wave_order2_split``
     - The second-order run with ``flume.sources_in_stages = 0``: the
       depth L1 error (1.19 %) must lie between 1.0 % and 1.3 %, which
       the in-stage rain (0.52 %) does not.
   * - ``design_storm_prep``, ``design_storm_nrcs``, ``design_storm_atlas14``,
       ``design_storm_areal``
     - ``tools/prepare_design_storm.py`` on the NOAA Atlas 14 files of Rock
       Valley, IA (``Tests/DesignStorm``): the 25-year 1-hour NRCS storm and
       the 100-year 24-hour first-quartile storm each hold the Atlas 14
       depth (64.262 mm, 167.386 mm) within 1e-9, read from the CSV file
       by the case script; the 25-year 3-hour NRCS storm with
       ``--areal-reduction`` of 200 square miles holds 0.798 times its
       depth (70.334 mm; the example of TP-40 has a ratio of 0.8). Then FLUME on the ``rain.inputs`` it writes (1,
       2 and 1 ranks), closed flat domain: the hyetograph line with its peak, every
       cell of every plotfile against the rain of the hyetograph, and the
       depth of the storm at its end (1e-6 in double precision, 1e-3 in
       single). Labels ``tools`` (``design_storm_prep``), ``tools`` and
       ``regression`` (the three runs); registered when numpy imports.
   * - ``design_storm_sites``
     - ``tools/prepare_design_storm.py --sites`` on two sites at the Rock
       Valley point, their PFDS files in place with the records a download
       leaves (no network): each 25-year 1-hour storm byte for byte the one
       of ``design_storm_prep``, each ``pfds.csv`` unchanged, and
       ``sites.csv`` with both sites, the depth read from the CSV file by
       the case script (2.53 in) and ``kept``. Label ``tools``.
   * - ``unit_hydrograph_prep``
     - ``tools/prepare_unit_hydrograph.py`` on the two cases of
       ``Tests/UnitHydrograph``, each table checked from its file. One
       block of 4 mm on 0.1 km\ :sup:`2` with a time of concentration of
       0.1 h: 400 m\ :sup:`3` within 1e-12, the peak at
       :math:`T_p` = 240 s, equal to 1.25 m\ :sup:`3`/s times the volume
       factor 0.99953, the last time 5 :math:`T_p`. The plane of
       ``inputs_plane`` as a basin, with the standard curve and with a peak
       rate factor of 300: 0.5 m\ :sup:`3` each. Label ``tools``;
       registered when numpy imports.
   * - ``unit_hydrograph_inflow``
     - FLUME on the ``unit_hydrograph.inputs`` of the block case, closed
       basin, 1 rank: the inflow line with 26 entries and the peak, and the
       ``inflow_up`` column ending at 400 m\ :sup:`3` (1e-9 in double
       precision, 1e-5 in single). Labels ``tools`` and ``regression``.
   * - ``unit_hydrograph_plane_rain``
     - Rain of 50 mm/h for 180 s on the impermeable plane (400 x 2 cells,
       order 2, 1 rank) beside the unit-hydrograph inflow of the same plane
       and rain. The run's peak is the kinematic-wave plateau
       :math:`\sqrt{S_0}/n\,(i D)^{5/3} W` = 9.210e-4 m\ :sup:`3`/s within
       1 % (9.235e-4); at most 6 % of the rain is left on the plane at
       1500 s (4.9 %). Stated differences, with bounds: the peak of the
       standard curve is 1.586 times the run's (1.55 to 1.62) and its
       centroid 65 s before that of the water that left by 1500 s (55 to
       75 s); with a peak rate factor of 300
       the peak is 1.041 times the run's (1.01 to 1.07). Labels ``tools``
       and ``regression``.
   * - ``scenario_runs_setup``, ``_write``, ``_run``, ``_gather``,
       ``_check``
     - ``tools/run_scenarios.py`` on four scenarios of the substation
       (``Tests/ScenarioRuns``, :ref:`sec:ScenarioRuns`), each with the
       25-year 1-hour storm of Rock Valley, IA: the design flood with the
       pump in service and out of service from 3600 to 7200 s, and the
       river 0.1 m under the wall crest and 0.3 m over it. Two ranks (no
       launcher without MPI), about 65 s in Release.
       ``check_scenario_runs.py`` reads FLUME's files with its own parser:
       every row of ``assets.csv`` and ``balance.csv`` equals them and
       every cell of the spread tables is worked out again; all six assets
       flood in the overtopped run and none in the other three; the rain
       column is 3855.72 m\ :sup:`3` within a relative 10\ :sup:`-9`
       (10\ :sup:`-5` in single precision); the pumped column stands still
       over the outage and grows after it, and grows over the same span
       with the pump in service. Labels ``tools`` and ``regression``
       (``scenario_runs_run``), ``tools`` (the others); registered when
       numpy imports, not in Debug builds.
   * - ``scenario_runs_sites_write``, ``_run``, ``_gather``, ``_check``
     - ``tools/run_scenarios.py write --sites`` on the design flood at two
       sites of the same substation, site B with the pump out of service
       from 3600 to 7200 s through its own inputs file.
       ``check_scenario_sites.py``: every column of ``assets.csv`` and
       ``balance.csv`` from ``asset`` on equals ``pump_on`` (site A) and
       ``pump_out`` (site B) of ``scenario_runs_gather``, cell for cell;
       the spreads are per site; only site B includes the outage file.
       Labels as ``scenario_runs_*``.

Rain that varies in space
-------------------------

Decks in ``Tests/RainField``, checked by ``check_rain_field.py``, which
computes the rain from the grid files or the cell's numbers independently of
the solver.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``rain_gridded_cells_linear_np1``, ``_np2``,
       ``rain_gridded_cells_fine``
     - One step on a closed, flat, dry domain: every cell holds the rain of
       its area, on grids that share no edge with the solver's (16 eps).
   * - ``rain_gridded_cells_aligned_nodata_ring``
     - Grid edges on solver edges, NODATA just outside the domain: no abort,
       every cell within 32 eps.
   * - ``rain_gridded_volume_step``, ``_volume_linear_shifted``
     - Water in the domain to 1200 s equals the integral of three grids,
       held and linear (4 eps per step).
   * - ``rain_gridded_dry_burst_no_stop_time``
     - A grid ahead of the run's time sets the step of a dry domain.
   * - ``rain_cell_at_rest_np*``, ``rain_cell_fast_step``,
       ``rain_cell_volume``
     - The moving cell against the closed form: at rest (16 eps), 29 m in
       one step (1e-11), leaving the domain over 1200 s (volume).
   * - ``rain_cell_zero_peak_long_step``
     - A cell of peak 0 takes one step of 1e7 s and adds no water.
   * - ``rain_replay_unit``
     - The writer of ``flume.rain.replay_file`` on its own
       (``Tests/RainReplay``, a driver linked to the FLUME library, 2
       ranks): four host steps with negative depths, a step of no rain and a
       step that starts 1e-8 s before the end of the last. The index to the
       byte and the grids to the bit against the rates computed by the
       check; restarts from the checkpoints after steps 2 and 3 write them
       again to the byte; a restart with an index that is not the run's, and
       a step that starts before the end of the last, stop.
   * - ``rain_carry_unit``
     - The rain source's addition (``add_rain_depth``) on its own
       (``Tests/Rain``, a driver linked to the FLUME library, 2 ranks):
       four cells, three steps with amounts below 0, as ERF's precipitation
       corrected down gives them. A step amount below 0 leaves the depth
       and is held in the carry; the next step of 0 or more adds the amount
       plus the carry when the cell holds enough (0.5 m to 0.375 m) and
       holds the sum otherwise. Depths, carries and discharges exact in
       both precisions.

Infiltration
------------

Decks in ``Tests/Infiltration``, checked by ``check_infiltration.py``, which
computes the closed forms independently of the solver (bisection for the
Green-Ampt equation), and by ``Tests/compare_plotfiles.py`` for the run
on smaller boxes.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``infiltration_green_ampt_ponded``
     - 0.5 m of still water on silt loam for 6 h: every cell against the
       implicit solution :math:`K_s t = F - M \ln(1 + F/M)`.
   * - ``infiltration_green_ampt_ponded_moving``
     - The same water moving on a periodic domain: the velocity is kept.
   * - ``infiltration_green_ampt_rain``
     - 36 mm/h on dry sandy loam: all rain infiltrates up to
       :math:`F_s` at 1437 s, then ponding (round-off).
   * - ``infiltration_curve_number_rain``, ``_ia_ratio``
     - CN 75 (:math:`\lambda = 0.2`) and CN 65.31 (:math:`\lambda = 0.05`)
       under constant rain: the cumulative loss against the formula.
   * - ``infiltration_curve_number_many_steps``
     - CN 75 on 2 cm cells, 279217 steps: the loss within a few epsilons,
       with a bound that does not grow with the steps (compensated sums).
   * - ``infiltration_curve_number_map``
     - A map of curve numbers with flow and buildings: each cell loses the
       loss of its own rain; buildings and CN 100 lose nothing.
   * - ``infiltration_green_ampt_balance``
     - A sloped, walled domain, second order, hyetograph, conductivity map
       and buildings: surface water plus infiltrated water equals the rain,
       to round-off.
   * - ``infiltration_green_ampt_balance_boxes``
     - The same run on 2 ranks in boxes of 8 and tiles of 4: every value
       of every cell, ``infiltrated_depth`` included, is that of the run on
       9 boxes.
   * - ``infiltration_green_ampt_cap``, ``_cap_moving``
     - A 1 mm film on a soil that could take 28 m in a step: the cell loses
       exactly its water and holds no discharge.
   * - ``infiltration_green_ampt_burst``
     - Rain in the first step only, on cells that infiltration empties: the
       rain's negative carry does not take a depth below 0 in the next,
       dry step, and the water balances.

Green-Ampt recovery between storms
----------------------------------

Decks in ``Tests/GreenAmptRecovery``, ``Tests/Infiltration``,
``Tests/SoilWater`` and ``Tests/Burn``, checked by
``check_green_ampt_recovery.py``, which computes the three constants of
Rossman and Huber (2016, eqs. 4-33, 4-36 and 4-37), the Green-Ampt closed
form of each storm from the state at its start, and the recovery of the dry
cells from the keys (:ref:`sec:GreenAmptRecovery`); by the checkers of the
infiltration and soil-water tests; and by ``Tests/compare_plotfiles.py`` for
the runs to the bit.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``green_ampt_recovery_storms``, ``_ranks``, ``_one_box``
     - Four storms on :math:`K_s = 1` in/h (:math:`L_u = 101.6` mm,
       :math:`1/k_r = 75` h, :math:`T_r = 4.5` h): every field of every
       plotfile against its closed form. Storm 2 comes before :math:`T_r`
       and goes on as the same storm; storm 3 after it, as a new storm with
       the recovered deficit; storm 4 after full recovery repeats storm 1.
       At the end of the rain of storm 4 the run has infiltrated at least
       15 mm more than the run without recovery. On 3 ranks and in one box,
       the same to the bit.
   * - ``green_ampt_recovery_none``
     - ``recovery = none`` on the same deck: prints no recovery line and
       the water balances. The old run of the comparison above.
   * - ``green_ampt_recovery_bounds``
     - A burst of one step, then 3 h dry: :math:`F` stops at 0 and
       :math:`D` at :math:`D_{\max}`.
   * - ``green_ampt_recovery_small_steps``
     - Steps of 0.5 s: in single precision a dry step moves :math:`D` by
       less than its rounding, and the closed forms still hold.
   * - ``green_ampt_recovery_two_soils``
     - :math:`K_s = 0.1` and 0.5 in/h under rain below both: the upper
       zones of 32.1 and 71.8 mm of the manual, and each cell's recovery
       with its own constants; with :math:`T = 0` the first dry step starts
       a new storm.
   * - ``green_ampt_recovery_one_storm``, ``_ponded``, ``_cap``
     - One storm with recovery follows the closed forms of the run without
       it (the rain and the ponded decks), and a cell never loses more
       water than it holds.
   * - ``green_ampt_recovery_none_is_default``
     - ``recovery = none`` gives every value of every cell of the run
       without the key, to the bit.
   * - ``green_ampt_recovery_burn``
     - A burn factor of 0.25 on :math:`K_s` halves :math:`L_u` and doubles
       the two times: the recovery takes the conductivity the infiltration
       uses.
   * - ``green_ampt_recovery_balance``, ``_boxes``
     - The sloped, walled domain with a conductivity map and buildings
       under two bursts with a dry spell: the water balances, and on other
       boxes and tiles every value is the same to the bit.
   * - ``green_ampt_recovery_soil_water_fill``, ``_soil_water``
     - With the soil water: the layer that fills follows its closed form,
       and with every store at work each cell's ledger closes.
   * - ``green_ampt_recovery_restart_np1_np1``, ``_np1_np3``, ``_moving``
     - Restarts in a dry spell, inside a storm that started from a
       recovered deficit, and while water runs: the plotfiles to the
       bit.
   * - ``abort_green_ampt_recovery_*``
     - A value other than ``none`` or ``swmm``, two values, the key without
       Green-Ampt, and restarts with recovery on one side only or with
       another conductivity, suction or deficit: each stops the run with a message
       naming the key.

Soil water
----------

Decks in ``Tests/SoilWater`` and ``Tests/Infiltration``, checked by
``check_soil_water.py``, which computes the layer that fills and the exact
solution of the two stores from the keys and compares each cell's ledger
of the solver's own fields, and by
``Tests/compare_plotfiles.py`` for the runs to the bit.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``soil_water_fill``
     - 36 mm/h on a layer of 30 mm holding 6 mm: all rain infiltrates up to
       2400 s and none after (saturation excess).
   * - ``soil_water_no_soil``
     - Capacity 0 with a percolation rate: nothing infiltrates, and no
       floating-point trap is raised (division by zero, invalid).
   * - ``soil_water_drain``, ``_equal_rates``, ``_close_rates``
     - No rain: the soil layer, the lower store, the returned water and the
       deep loss against the exact solution, for distinct, equal and
       nearly equal rates.
   * - ``soil_water_drain_files``
     - Every parameter from a file with two halves: each cell's stores
       against the exact solution of its own values; in one half
       :math:`P/C` is above :math:`1/k`.
   * - ``soil_water_drain_lower``, ``_lateral``, ``_alone``, ``_file``
     - The lower store starts with water: beside a draining layer (types
       ``column`` and ``lateral`` on a flat bed), alone in cells with no
       soil layer, where its return sets the first step on the dry domain,
       and from a file with two halves; each against the exact solution.
   * - ``soil_water_drain_small_steps``
     - Steps far below the store times: in single precision the stores keep
       their rounding, so each cell's ledger closes.
   * - ``soil_water_never_full``
     - A layer that never fills and does not percolate: every value of
       every cell, and every step, of ``infiltration_green_ampt_rain``.
   * - ``soil_water_balance``, ``_boxes``
     - The sloped, walled domain with a hyetograph, a conductivity map and
       buildings: the water balance with the ``soil_return`` column, each
       cell's infiltrated water equal to what its stores gained and lost,
       and buildings holding none; on other boxes and tiles, the same to
       the bit.
   * - ``soil_water_balance_lower``
     - The same domain with 3 mm in the lower store at the start: the water
       balance, each cell's ledger, and buildings holding none.
   * - ``soil_water_restart_np3_np3``, ``_np2_np4``
     - Restarts while water runs: the plotfiles to the bit.
   * - ``soil_water_restart_lower``
     - A restart whose inputs give another ``lower_initial``: the store
       comes from the checkpoint, and the run is that without a restart, to
       the bit.
   * - ``abort_soil_water_*``
     - Keys out of range, missing, given twice or without the type, files
       with a cell out of range, a start above the capacity, a rate above
       :math:`10^{30}` 1/s, and restarts with other parameters or with soil
       water on one side only: each stops the run with a message naming the
       key or the sources.

Lateral flow of soil water
--------------------------

Decks in ``Tests/SoilLateral``, ``Tests/Infiltration`` and
``Tests/SoilWater``, checked by
``check_soil_lateral.py``, which computes each closed form from the keys,
and by ``Tests/compare_plotfiles.py`` for the runs to the bit.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``soil_lateral_pulse``, ``_boxes``
     - A block of soil water on a plane that falls in x and y, cells of
       5 m by 4 m: every cell against the trinomial of the scheme at 8
       times, to round-off; the centre of the water against the Darcy
       speed; the total; on other boxes and tiles, the same to the bit.
   * - ``soil_lateral_pulse_west``, ``_y``
     - The bed rising in x (the water moves towards x-), and falling in y
       only.
   * - ``soil_lateral_pulse_periodic``, ``_periodic_y``
     - Periodic sides: the plane continued across them, the water going
       round the domain; and a repeated bed with periodic sides in y.
   * - ``soil_lateral_pulse_small_steps``
     - 20000 steps that each move less than the rounding of a
       single-precision layer: the layers keep their rounding.
   * - ``soil_lateral_foot``
     - A hillslope with no rain: no water on the surface until the foot
       layers are full, then the Darcy flux of the slope above; in every
       row the soil water plus the exfiltrated depth is what the row
       started with; the surface holds the exfiltrated water.
   * - ``soil_lateral_seep``
     - The same with no soil layer in the foot column: it returns all it
       receives, from the first step.
   * - ``soil_lateral_step_bound``
     - A dry domain with moist soil on a slope and no cap on the step: the
       first step is the rain-limited step for four times the most a layer
       hands across one face.
   * - ``soil_lateral_flat_ponded``
     - A flat bed under water: layers that Green-Ampt left above their
       capacity by the rounding of the depth return nothing.
   * - ``soil_lateral_rough_bed``, ``_seep``
     - A rough bed, with ridges, pits and cells with up to four lower
       neighbours: no layer below 0, also where a layer falls to the
       smallest numbers the precision holds and in cells with no soil
       layer and several donors; the water of the soil adds up.
   * - ``soil_lateral_hillslope``
     - Steady rain: each layer holds the rain of the slope above it up to
       the column where that fills it; the layers below are full, and the
       foot returns :math:`T |S|` per unit width.
   * - ``soil_lateral_balance``, ``_boxes``
     - The sloped, walled domain of ``soil_water_balance`` with lateral
       flow and low buildings: the water balance with the ``soil_return``
       column, the water of the soil added up over the cells, water
       exfiltrated in some cells, and buildings holding none; on other boxes and tiles, the same to the
       bit.
   * - ``soil_lateral_zero_is_column``
     - A transmissivity of 0: every value of every cell, and every step,
       of ``soil_water_balance`` (type ``column``).
   * - ``soil_lateral_restart_np3_np3``, ``_np2_np4``
     - Restarts while water runs: the plotfiles to the bit.
   * - ``soil_lateral_valley_21``, ``_63``, ``_105``, ``_y``
     - ``flume.soil_water.valley_width``: the water a V-shaped valley
       returns per metre, on cells of 15, 5 and 3 m, against the closed form
       of :ref:`sec:SoilValley` within 0.3 %; and a valley across y on
       cells of 5 m by 15 m, where the lower store starts with 10 mm in
       every cell, the valley cells too (``lower_initial``).
   * - ``soil_lateral_valley_fall``, ``_level``
     - A valley that falls along its axis: the water its upper end returns,
       against the closed form with the flux of the strip. And level rows
       read by interpolation: their rounding makes no valley cells.
   * - ``sma_lateral_valley``, ``abort_sma_restart_valley_width``
     - The strip with SMA infiltration: starting water, capacity and the
       water added up; a restart with another width stops.
   * - ``soil_lateral_valley_cells``, ``_buildings``, ``_boxes``
     - A rough bed: the starting water of every cell against the part the
       checker works out from the bed, without and with buildings; no layer
       above its strip; the same to the bit on other boxes and tiles.
   * - ``soil_lateral_valley_none``, ``_wide``
     - A strip wider than the cells gives the run without the key, to the bit.
   * - ``soil_lateral_valley_restart``
     - A restart with the key on other ranks: the plotfiles to the bit.
   * - ``abort_soil_lateral_*``
     - The transmissivity out of range, not finite, missing, given twice,
       with ``column`` or without a type, a file with a cell out of range,
       a speed above :math:`10^{30}` m/s, ``lateral`` without Green-Ampt or
       SMA infiltration,
       a valley width out of range, not finite or with ``column``,
       and restarts with another transmissivity, with another valley width
       or none, or from the other type: each stops the run with a message naming the key.

Groundwater to the streams
--------------------------

Decks and grids in ``Tests/SoilWater``, ``Tests/SoilStream`` and
``Tests/Infiltration``, checked by ``check_soil_stream.py``, which computes
the closed forms from the keys and the grids, and by
``Tests/compare_plotfiles.py`` for the runs to the bit.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Test
     - What it checks
   * - ``soil_stream_drain``, ``_boxes``
     - ``flume.soil_water.stream_file``: three slopes over boxes and ranks
       and cells of none, two sets of soil values. Every store follows its
       closed form, and each stream cell receives the outflow of its slope by
       the number of its stream cells; on one box the same to the bit.
   * - ``soil_stream_first_step``, ``_short``
     - Two slopes, the governing one with two stream cells: the first step on
       the dry domain is the rain-limited step of what a stream cell can
       receive, in a run of 4 h and in one of 10 min.
   * - ``soil_stream_balance``, ``_boxes``, ``soil_stream_lateral``
     - The domain of ``soil_water_balance`` with two slopes: the water
       balance, and over each slope the water infiltrated against the water
       of its stores; on other boxes and tiles the same to the bit; and with
       lateral flow.
   * - ``soil_stream_valley``
     - Slopes, lateral flow and ``valley_width`` together on a rough bed: the
       water of the soil adds up.
   * - ``soil_stream_restart_np3_np3``, ``_np2_np4``
     - Restarts while water runs: the plotfiles to the bit.
   * - ``abort_soil_stream_*``
     - A number that is not whole or too large, a slope with no stream cell,
       a stream cell in a building, a file of zeros, the key without a type,
       and restarts with other numbers or with the key on one side only.

SMA infiltration
----------------

Decks in ``Tests/SmaInfiltration`` and ``Tests/SoilWater``, checked by
``check_sma.py``, which computes each closed form from the keys, by the
ledgers of ``check_soil_water.py`` and ``check_soil_lateral.py``, and by
``Tests/compare_plotfiles.py`` for the runs to the bit.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Test
     - What it checks
   * - ``sma_ponded``, ``_small_steps``
     - Still water on a layer that does not percolate: the layer fills as
       :math:`C - (C - S_0) e^{-a t}`, on the solver's steps and on steps
       ten times shorter.
   * - ``sma_rain``, ``_steps_of_7s``
     - Steady rain below the capacity at the start: all the rain infiltrates
       to :math:`t_p` = 6000 s, and the layer follows its closed form after,
       on two sets of steps.
   * - ``sma_rain_ponds_at_once``, ``_full_layer``
     - Rain above the capacity at the start, and a layer that starts full
       (the depth is all the rain).
   * - ``sma_no_soil``, ``sma_zero_rate``
     - A capacity of 0 (with the traps on division by zero and on invalid
       operations) and a maximum rate of 0 take nothing.
   * - ``sma_percolation``, ``_half_step``
     - Infiltration and percolation together on steps of 4 and 2 s: every
       soil field follows the two repeated step by step, and the layer is
       within :math:`4.4 \times 10^{-3}` and :math:`2.2 \times 10^{-3}` mm
       of the solution of the two acting together (first order).
   * - ``sma_rain_small_steps``
     - Rain so slow that a step adds less than the rounding of a
       single-precision layer: each cell's ledger closes.
   * - ``sma_large_rate_is_green_ampt``
     - A very large maximum rate: every value of every cell, and every step,
       of the Green-Ampt run on the same layer
       (``sma_reference_green_ampt``).
   * - ``sma_balance``, ``_boxes``
     - A sloped, walled domain at second order with a burst of rain, a map
       of the maximum rate and buildings: the water balance with the
       ``soil_return`` column, each cell's ledger, the volumes infiltrated
       and returned, and buildings holding none; on other boxes and tiles,
       the same to the bit.
   * - ``sma_lateral_balance``
     - The same with lateral flow of the soil layer: the water of the soil
       added up over the cells, and water returned by full layers.
   * - ``sma_restart_np3_np3``, ``_np2_np4``
     - Restarts while water runs: the plotfiles to the bit.
   * - ``abort_sma_*``
     - The maximum rate out of range, not finite, missing, given twice,
       without ``sma`` or with ``green_ampt``, a file with a cell out of
       range, a rate above :math:`10^{30}` 1/s, ``sma`` without soil water,
       Green-Ampt keys with ``sma``, a burn conductivity factor, and
       restarts with another maximum rate or from a Green-Ampt checkpoint:
       each stops the run with a message naming the key.

Storm-drain inlets
------------------

Decks in ``Tests/Drains``, checked by ``check_drains.py``, which computes the
exact solution through its inverse (the time to reach a depth),
independently of the solver.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``drains_uniform``, ``_weir``, ``_coefficients``
     - Level, still water over an inlet in each of 4 cells: every cell
       against the exact solution, from above the switch depth (orifice,
       then weir), from below it (weir only), and with other coefficients
       (16 eps of the starting depth).
   * - ``balance_drains_uniform``
     - The ``drained`` and ``stored`` columns against the closed form.
   * - ``drains_basin``, ``_order2``
     - One inlet in a closed basin of 256 cells: the drained volume within
       0.95 and 1 times that of one cell of the basin's area, at both orders.
   * - ``drains_basin_boxes_4_np3``
     - The basin on 3 ranks in 16 boxes: the plotfiles to the last bit.
   * - ``drains_restart_np4_np2``
     - The basin continued from a checkpoint on 2 ranks: the plotfiles to
       the last bit, ``drained_depth`` among them.
   * - ``drains_film``
     - A 1 mm film over an inlet that an explicit step would let take 13 mm:
       no depth below 0, and the depth drained in the first step that of
       the exact solution (16 eps of 1 mm).
   * - ``abort_restart_drains_moved``, ``_coefficient``
     - A restart with the inlet in another cell, or with another weir
       coefficient, stops with a message naming the inlets.
   * - ``drains_approach_uniform``, ``_coefficients``
     - Approach-flow inlets from a list file in each of 16 periodic cells of
       moving water: every cell against the exact solution, and its
       discharge its depth times the velocity (64 eps of the starting
       depth), with the default and with another coefficient and exponent.
   * - ``drains_approach_merge``
     - Two inlets of half the area in every cell: the plotfiles of
       ``drains_approach_uniform`` to the last bit.
   * - ``drains_approach_empty``, ``_empty_small_steps``
     - To 120 s: no cell empty before the closed form reaches the dry
       depth, every cell empty after the closed-form time, no depth below
       0; in 145 steps and in 6492 steps.
   * - ``drains_approach_exponent_0``
     - An exponent of 0, the upper end of its range, against the exact
       solution.
   * - ``drains_approach_published``
     - The two discharges Xia et al. (2022) print for their grate, from the
       rate of the check script (0.5 %), and one step of FLUME with that
       grate against the closed form of that rate.
   * - ``drains_approach_two_names``
     - Two lists with other coefficients and exponents in one run: after
       the first step each cell holds the closed-form depth of its own
       inlet.
   * - ``drains_approach_still``, ``_exponent_minus_1``
     - Still water: nothing drains with the default exponent; with an
       exponent of -1 the cells follow :math:`Q = k A \sqrt{g h}`.
   * - ``balance_drains_approach``
     - The ``drained`` and ``stored`` columns against the closed form.
   * - ``drains_basin_type``, ``_file``, ``_file_halves``
     - The weir and orifice law as it was: ``drains_basin`` with the type
       given by name, with the inlet from a list file, and with the inlet
       as two halves in one cell: the plotfiles to the last bit.
   * - ``drains_approach_basin``, ``_order2``, ``_file``
     - One approach-flow inlet in sloshing water in a closed basin: only
       its cell drains, it drains more than 0, and the water is kept to
       round-off, at both orders.
   * - ``balance_drains_approach_basin``
     - The drained volume of that run, kept as a regression value (1e-6).
   * - ``drains_approach_basin_file_np3``
     - The same on 3 ranks in 16 boxes with the inlet from a list file: the
       plotfiles to the last bit.
   * - ``drains_approach_restart_np4_np2``
     - Continued from a checkpoint on 2 ranks, the inlet from a list file
       (in the restart a file of another name, with a byte-order mark and
       line ends of CR and LF): the plotfiles to the last bit.
   * - ``drains_approach_basin_counts``
     - Set-up of ``abort_restart_drains_file_counts``: three inlets from a
       list file in two cells, one with two inlets, and a checkpoint at
       step 50.
   * - ``abort_restart_drains_file_*``, ``_approach_coefficient``,
       ``_approach_exponent``, ``_law``
     - A restart with another list (more inlets, one inlet in another
       cell, or the same cells with other numbers of inlets), a location in
       place of the list, another coefficient or exponent, or the other law
       stops with a message naming the inlets.

Canopy interception
-------------------

Decks in ``Tests/Interception``, checked by ``check_interception.py``, which
computes the rain fallen and :math:`\min(P, C)` from the time of each
plotfile, independently of the solver.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``interception_rain``, ``interception_rain_columns``
     - 36 mm/h on a canopy of 2 mm: the store of every cell, the water on
       the ground, and the rain, intercepted and stored columns of the log.
   * - ``interception_never_full``, ``interception_capacity_zero``
     - A canopy the storm does not fill (the ground stays dry) and no
       canopy (every store exactly 0).
   * - ``interception_many_steps``
     - A pond on 2 cm cells, 132934 steps: the store within a few epsilons,
       with a bound that does not grow with the steps (compensated sum;
       needed in single precision).
   * - ``interception_map``
     - A map of capacities with flow, a hyetograph, 4 ranks in 9 boxes: each
       store is that of its own cell, and the water balances (to
       10\ :sup:`-12` plus 16 epsilons; 2.3 epsilons in single precision).
   * - ``interception_curve_number``
     - Curve-number infiltration under the canopy: the loss of the
       throughfall.
   * - ``interception_restart_reference``, ``interception_restart_np1``,
       ``_np2_np1_boxes_8``
     - A restart while the stores fill gives every plotfile (one every 5
       steps) to the last bit, on the same and on other ranks and boxes.

Burn severity
-------------

Decks in ``Tests/Burn`` (:ref:`sec:BurnSeverity`), checked by
``check_burn.py``, which reads the severity grid and the table on its own,
or by the checks of friction, restart and plotfile comparison. The tables
hold synthetic factors, each different from the others, so a factor taken
from the wrong class or the wrong column changes the answer.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``burn_canopy_mixed``, ``burn_canopy_mixed_columns``
     - A mixed map of the four classes, read from a raster of 4 m cells, on
       4 ranks in 9 boxes: ``burn_severity`` of every cell, the store of
       every cell against :math:`\min(P, f_C C)`, and the intercepted
       column of the log (7.04 m\ :sup:`3`).
   * - ``burn_green_ampt_class1``, ``_class2``, ``_class3``
     - One class everywhere under rain: the Green-Ampt closed form with
       :math:`f_K K` in every cell (ponding at 1057.5, 590.0 and 270.8 s).
   * - ``burn_green_ampt_unburned``, ``burn_class0_same_as_unburned``,
       ``burn_ones_same_as_unburned``
     - Every cell of class 0, and every factor 1 on the mixed map, give
       every field of the run without the keys, to the bit.
   * - ``burn_friction_rows``, ``burn_friction_rows_map``
     - One class per row of the friction channel: each row follows the
       closed form with :math:`f_n n`, for :math:`n` from
       ``flume.friction.manning`` and from a Manning map.
   * - ``burn_normal_depth``
     - Class 2 on the ``normal_depth`` channel: uniform flow at the normal
       depth of :math:`f_n n` up to the outflow, whose law takes the
       scaled coefficient.
   * - ``burn_restart_reference``, ``burn_restart_np4_np3``,
       ``_np2_np1_boxes_8``
     - A restart gives every plotfile to the last bit, on other ranks and
       boxes.
   * - ``abort_burn_restart_*``
     - A restart with another grid or table, without the keys, or with them
       from a checkpoint without them, stops.
   * - ``burn_recovery_canopy_linear``, ``_exponential``
     - The mixed map 300 days after the fire (:ref:`burn recovery
       <sec:BurnRecovery>`): the store of every cell against
       :math:`\min(P, f C)` with the recovered canopy factor of its class,
       computed by ``check_burn.py`` on its own.
   * - ``burn_recovery_green_ampt_linear``, ``_exponential``
     - Class 2 everywhere: the Green-Ampt closed form with the recovered
       conductivity factor (0.75 at 150 days, linear; 0.816060 at 300 days,
       exponential). On 1 rank, so that builds without MPI run them.
   * - ``burn_recovery_*_time0_same_as_burned``
     - At a time of 0 both laws give every field of ``burn_canopy_mixed``,
       to the bit.
   * - ``burn_canopy_unburned``, ``burn_recovery_*_recovered_same_as_unburned``,
       ``burn_recovery_*_recovered_canopy_same_as_unburned``
     - Past recovery (linear at the longest time, 800 days; exponential at
       40 times it) every field but ``burn_severity`` equals the run
       without the keys, to the bit, on the Green-Ampt and the canopy decks.
   * - ``burn_recovery_normal_depth``
     - Class 2 on the ``normal_depth`` channel, linear recovery at 250
       days: uniform flow at the normal depth of the recovered :math:`n'`
       (factor 0.875), so the Manning recovery time is checked before full
       recovery.
   * - ``burn_recovery_restart_reference``, ``burn_recovery_restart_np4_np3``
     - A restart with recovery gives every plotfile to the last bit.
   * - ``abort_burn_restart_recovery_*``
     - A restart with another law, time or recovery table, or with recovery
       added or removed, stops.
   * - ``abort_burn_*``
     - Each key and each rule of the grid, the table and the recovery table
       stops the run with its message.

Suspended sediment
------------------

Decks in ``Tests/Sediment`` (:ref:`sec:Sediment`, ``README.md``), checked
by ``check_sediment.py``, which computes each answer from the keys on its
own. Every check also closes ``sediment_balance.txt`` to 64 epsilons per
step.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``sediment_settling_m0``, ``_m1``
     - Settling in still water: :math:`c_0 e^{-2\omega t/h}` (exact) and the
       logistic closed form of :math:`m = 1` (first order in the step), in
       every log line and every cell, with ``bed_change``.
   * - ``sediment_settling_capped``
     - From :math:`c_0 = 0.5`, above the cap: a straight line, then the
       exponential, exact.
   * - ``sediment_settling_all``
     - :math:`c_0 = 1 - p` settles in one step with the bed changing: the
       depth is left at 0 (it rounded to -1.4e-17 and stopped the run),
       the surface and each cell's sediment held.
   * - ``sediment_equilibrium_m0``, ``_m1``
     - Uniform flow in an endless channel: the equilibrium concentration of
       each cell from its own depth and discharge.
   * - ``sediment_equilibrium_bed``, ``_bed_balance``
     - The same with the bed changing: the equilibrium, the sediment of the
       water and the bed held, and the water balance with
       ``sediment_exchange``.
   * - ``sediment_equilibrium_burn``
     - One burn class per row (``Tests/Burn/severity_rows.asc``): each row's
       equilibrium with its own erosion factor.
   * - ``sediment_equilibrium_held_cap``
     - With the bed held and erosion above the largest deposition the
       concentration stays at or below :math:`1 - p`.
   * - ``sediment_sheet``
     - A uniform eroding sheet, the bed changing: depth, discharge,
       concentration and bed change against an RK4 integration of the
       exchange, to 1e-3; holding the entrainment for the step misses the
       depth by 21 %.
   * - ``sediment_bump_order1``, ``_order2``
     - A lake at rest over the bump of Benkhaldoun et al. (2012) while its
       sediment settles with the bed changing: surface, zero discharge and
       the sediment of each cell held.
   * - ``sediment_dam_uniform_order1``, ``_order2``
     - A dam break with wet and dry cells, no exchange: :math:`c_0` in every
       wet cell, and conservation.
   * - ``sediment_flush_order1``, ``_order2``
     - Clear water enters a channel and flushes the sediment out:
       :math:`0 \le c \le c_0`, and the sediment leaves in the column
       ``out``.
   * - ``sediment_dam_clear_reference``, ``sediment_dam_clear_water``,
       and the same with ``_order2``
     - With ``bed_change = 0`` the depth and discharges equal those of the
       run without the keys, to the bit (on 2 and 4 ranks), at both orders.
   * - ``sediment_dam_bed_reference``, ``_balance``
     - Erosion, settling and the bed changing at second order: the
       sediment of the water and the bed held, and the water balance.
   * - ``sediment_restart_np4_np4``, ``_np2_np3``
     - Restarts at second order give every plotfile to the bit, and
       ``sediment_balance.txt`` byte for byte on the same ranks (after a
       rewind past a line cut short) or to round-off on others.
   * - ``abort_sediment_*``
     - Each range, the seven keys together, the keys read only with others,
       each feature that cannot go with the sediment or with the bed
       changing, and a restart with other parameters or without the
       sediment, stop the run with a message that names the key.

A dam break over an erodible bed
--------------------------------

Files in ``Tests/CaoDamBreak`` (:ref:`sec:CaoDamBreak`), checked by
``check_cao.py``: the settling velocity against Simpson's formula, the
sediment of the water and the bed held, and FLUME's own front, deepest
scour, highest concentration and surface at the dam pinned to 0.02 % or
one cell (the published answers are figures only). 1000 x 2 cells, under
2 s each.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``cao_dam_break_d4_t300``, ``_t600``, ``_t900``
     - Grains of 4 mm at 5, 10 and 15 min, on 4 ranks.
   * - ``cao_dam_break_d8_t600``
     - Grains of 8 mm at 10 min, on 1 rank, so that builds without MPI
       run it.

Debris-flow friction and bulking
--------------------------------

Decks in ``Tests/DebrisFlow`` (:ref:`sec:DebrisFriction`, ``README.md``),
checked by ``check_debris.py``, which computes each answer from the keys on
its own.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``debris_quadratic_uniform``, ``_steady``
     - Uniform flow down a plane with the quadratic law: the Riccati closed
       form at 20 s and when steady.
   * - ``debris_quadratic_sediment``
     - The same with :math:`C` from the transported sediment.
   * - ``debris_quadratic_below_yield``, ``_above_yield``
     - At 0.98 of the yield depth every cell stays at rest exactly; at 1.02
       the flow is the steady root.
   * - ``debris_voellmy_uniform``, ``_steady``
     - Uniform flow with the Voellmy law: accelerating and steady.
   * - ``debris_voellmy_slowing``, ``_stops``
     - Below :math:`\mu` the tangent law of slowing flow, then rest exactly.
   * - ``debris_lock_*``
     - A still step at 0.99 of the yield of its face stays to the bit
       (quadratic, sediment, Voellmy); at 1.01 it moves.
   * - ``debris_voellmy_order1``, ``_order1_held``
     - At first order: the closed form with the drive
       :math:`g S (h - S \Delta x / 2)`; a layer that drive cannot start stays
       at rest exactly.
   * - ``debris_deposit``, ``debris_deposit_sediment_reference``
     - A dam break stops: the front within a cell of the closed form, the
       surface at the yield within 0.5 %; :math:`C` fixed, or carried by the
       sediment.
   * - ``debris_restart_np4_np4``, ``_np4_np3``
     - A restart of the sediment run from step 2000 gives every plotfile of
       the reference to the bit.
   * - ``debris_bulking_boundary``, ``_source``, ``_channel``, ``_channel_file``
     - The water that enters is 1.25 times the hydrograph at :math:`C = 0.2`:
       boundary segments, inflows inside, sub-grid channels.
   * - ``debris_manning_named``
     - ``flume.friction.model = manning`` gives the plotfiles of the default
       byte for byte.
   * - ``abort_debris_*``
     - Each key and each rule between the keys stops the run with its
       message.

Evaporation
-----------

Decks in ``Tests/Evaporation``, checked by ``check_evaporation.py``, which
computes the integral of the rate and the depth of a cell from the time of
each plotfile, independently of the solver.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``evaporation_pond``, ``evaporation_pond_columns``
     - A pond of 2 mm at 7.2 mm/h: the depth falls in a straight line, the
       cells dry at 1000 s and lose exactly their water; the columns of the
       log.
   * - ``evaporation_pond_moving``
     - Moving water on a periodic domain: the velocity is kept.
   * - ``evaporation_late_rain``
     - Rain that starts at 600 s on a dry domain: the dry cells lose nothing
       and owe nothing.
   * - ``evaporation_light_rain``
     - Rain below the evaporation rate, then above it: a cell loses no more
       than its rain while it is dry, and the rest is not taken later.
   * - ``evaporation_table_step``, ``evaporation_table_linear``
     - The rate from a table, held and linear: the integral at every
       plotfile.
   * - ``evaporation_table_late_start``
     - A table whose first time is above 0: its first rate acts from the
       start of the run, and the log says so.
   * - ``evaporation_many_steps``
     - A pond of 0.5 m on 2 cm cells, 265608 steps: the loss within a few
       epsilons, with a bound that does not grow with the steps.
   * - ``evaporation_all_losses``
     - Canopy, curve number and evaporation at once: one column per loss,
       the log closes, and the rain, intercepted and infiltrated columns
       against closed forms.
   * - ``evaporation_all_losses_evaporated``
     - The evaporated and stored columns of that run against the closed
       form of short steps, to 1e-3.
   * - ``evaporation_restart_reference``, ``evaporation_restart_np1``,
       ``_np2_np1_boxes_8``
     - A restart gives every plotfile to the last bit, on the same and on
       other ranks and boxes.

Evaporation from the soil layer
-------------------------------

Decks in ``Tests/SoilEvaporation`` (and, for the balance and the restarts,
that of ``soil_water_balance``), checked by ``check_soil_evaporation.py``,
which computes the closed form of the layer from the keys, and by the
ledger of ``check_soil_water.py``. The model is in
:ref:`sec:SoilEvaporation`.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``soil_evaporation_dry``
     - A layer that dries through :math:`(1 - p)\, C`: the closed form in
       every cell to round-off, on 3 ranks.
   * - ``soil_evaporation_pond``
     - 7 mm on the surface goes first; the soil layer meets only the rest.
   * - ``soil_evaporation_table``
     - A rate from a table, linear in time.
   * - ``soil_evaporation_full_rate``, ``_no_soil``
     - :math:`p = 1`: the full rate to an empty layer, then none; a capacity
       of 0. No floating-point trap is raised.
   * - ``soil_evaporation_thin_layer``
     - Steps that ask for more than :math:`(1 - p)\, C` of a layer of 1 mm.
   * - ``soil_evaporation_percolation``, ``_percolation_limit``,
       ``_percolation_limit_10s``
     - Evaporation and percolation together against the closed form: exact
       for :math:`p = 0`; otherwise of first order, with the bound 9 times
       smaller for steps 9 times shorter.
   * - ``soil_evaporation_files``, ``_sma``, ``_valley``
     - Capacity and starting water from files; SMA infiltration; the strip
       of ``flume.soil_water.valley_width`` takes its part of the demand.
   * - ``soil_evaporation_small_steps``
     - Losses per step of about a tenth of the single-precision rounding of
       the layer.
   * - ``soil_evaporation_many_steps``
     - 40 of 50 mm lost in 1200 steps: the total does not drift.
   * - ``soil_evaporation_fao56_example``
     - Example 37 of Allen et al. (1998): the water left on each of 10 days
       within 1 mm of the published daily balance.
   * - ``soil_evaporation_balance``, ``_boxes``
     - Rain, runoff, buildings and both stores: the surface water balances,
       each cell's ledger closes with ``soil_evaporated_depth``, and
       building cells hold none; on other boxes and tiles, the same to the
       bit.
   * - ``soil_evaporation_lateral_balance``, ``_sma_balance``
     - The same with lateral flow of the soil layer (the water of the soil
       adds up over the cells) and with SMA infiltration (each cell's
       ledger; more water infiltrates than without evaporation).
   * - ``soil_evaporation_restart_other_fraction``
     - A restart with another depletion fraction runs, and the ledgers
       close.
   * - ``soil_evaporation_zero_rate``
     - A rate of 0: every value of ``soil_water_balance``, to the bit.
   * - ``soil_evaporation_restart_np3_np3``, ``_np2_np4``
     - Restarts while water runs: the plotfiles to the bit.
   * - ``abort_soil_evaporation_*``
     - The fraction out of range or not finite, without soil water or
       without an evaporation rate, and a restart that drops or adds the key: each
       stops the run with a message naming the key or the sources.

Wind and air pressure
---------------------

Decks in ``Tests/Surge``, checked by ``check_surge.py``, which computes the
closed form from the inputs and the time of the last plotfile,
independently of the solver. The tolerances below are those of a
double-precision build; the friction balances and the tables also allow a
number of machine epsilons of the build, set from the rounding of each case
(``--rtol-eps``, in ``Tests/Surge/SurgeTests.cmake``).

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``surge_rest_order1``, ``_order2``
     - Still water with a shore under a pressure gradient in x and y, walls:
       the tilted surface stays at rest to round-off.
   * - ``surge_rest_periodic_order1``, ``_order2``
     - The same, periodic across the gradient.
   * - ``surge_rest_stage_order1``, ``_order2``
     - The same with a stage segment at the level of its boundary cells:
       at rest, and no water through the segment.
   * - ``surge_dry``
     - A dry bed under wind and pressure: nothing moves.
   * - ``surge_limits_water_500``, ``_2000``
     - Every key at a limit of its range is accepted, and the line of the
       run gives the wind speed and the size of the gradient.
   * - ``surge_zero``
     - A wind of zero: the run says that nothing acts, and nothing moves.
   * - ``surge_wind_friction_order1``, ``_order2``, ``_densities``
     - Wind against Manning friction in a periodic channel: the steady
       discharge of the balance, to 1e-11, with the default and with other
       densities.
   * - ``surge_pressure_friction_order1``, ``_order2``
     - A pressure gradient against friction: the Manning discharge on the
       slope :math:`G / (\rho_w g)`, to 2e-4 at first order and 1e-11 at
       second.
   * - ``surge_wind_pressure_friction``
     - Both, with another gravity and other densities, to 1e-11.
   * - ``surge_table_wind_step``, ``_linear``, ``_default``
     - A wind from a table without friction: the discharge is the integral
       of the stress, to 1e-12, held and linear; linear is the default.
   * - ``surge_table_storm_step_order1``, ``_order2``,
       ``surge_table_storm_linear_order1``, ``_order2``
     - Wind and pressure from a table, held and linear: the integral of
       both, to 1e-5 at first order and 1e-11 at second.
   * - ``surge_setup_order1``, ``_order2``
     - Wind setup in a closed basin: the surface of the closed form to
       0.4 % of its rise, the water at rest.
   * - ``surge_restart_reference``, ``surge_restart_np1``,
       ``_np2_np1_boxes_8``
     - A restart gives every plotfile to the last bit, on the same and on
       other ranks and boxes.
   * - ``surge_restart_order2_reference``, ``_np2_np3``
     - The same at second order.
   * - ``surge_grid_rest_bowl_order1``, ``_order2``
     - Still water with a shore under a low over the centre from a
       pressure grid, :math:`p = p_0 + \rho_w g k r^2`: the curved surface
       stays at rest to round-off.
   * - ``surge_grid_rest_plane_order1``, ``_order2``
     - The gradient of ``surge_rest_order1`` as a grid of 10 m cells offset
       from the solver's: bilinear interpolation gives the plane, at rest.
   * - ``surge_grid_rest_drift_step``, ``_linear``
     - The same plane under a pressure that rises and falls in time, the
       same in every cell: still at rest, held and linear.
   * - ``surge_grid_swing_step``, ``_linear`` (with
       ``surge_grid_swing_table_step``, ``_linear``)
     - A plane of pressure whose gradient swings in time, as grids and as
       a table: the water sloshes between the walls, and the grids give the
       plotfile of the table to 1e-12, on other ranks.
   * - ``surge_grid_both_order1``, ``_order2``
     - Both grids: a wind along x and a pressure that tilts the surface in
       y, walls in y. Each row holds the friction balance of the wind in its
       own depth, to 1e-11.
   * - ``surge_grid_dry``
     - A dry bed under pressure and wind grids: nothing moves.
   * - ``surge_grid_shear_x_order1``, ``_order2``, ``_y_order1``,
       ``_order2``
     - A wind that varies across a periodic channel, in x and in y, against
       friction: each row holds the balance of its own stress, to 1e-11.
   * - ``surge_grid_frames_step``, ``_linear``
     - Three frames of a wind that varies in y, no friction: each row gains
       the integral of its stress, to 1e-12, held and linear.
   * - ``surge_grid_turn_step``, ``_linear``
     - The wind of ``surge_table_wind_*`` as grids: the closed form of the
       table.
   * - ``surge_grid_mixed``
     - A constant wind with a pressure grid that is the same everywhere:
       the balance of the wind alone.
   * - ``surge_grid_restart_reference``, ``_np1``, ``_np2_np3_boxes_8``
     - A restart under wind and pressure grids that vary in x, y and time
       gives every plotfile to the last bit, on the same and on other ranks
       and boxes.

Inflows inside the domain
-------------------------

Decks in ``Tests/InflowSource``. ``check_inflow_source.py`` checks the first
step from a dry domain against an exact clipping of the line to each cell
and the closed-form step, independently of the solver.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``inflow_source_line_first_step``, ``_line_reversed``,
       ``_line_edge_to_edge``, ``_point_first_step``
     - One step of 0.5 m\ :sup:`3`/s into a dry domain of 2 x 1 m cells: the
       step against the root of the rain-limited cubic with the inflow's
       fastest rise of a depth, and each cell's depth against its part of
       the line (or the point) times the volume of the step (1e-12), with no
       discharge. A line across 16 cells and 4 boxes, the same line the
       other way round, a line from edge to edge of the domain, and a point.
   * - ``inflow_source_line_on_face``, ``_line_through_corners``
     - A line along a cell face, where the position of the face rounds
       down, goes to the 2 cells to its right; a diagonal through a corner
       of the grid at every third cell has 60 cells, none it only touches.
   * - ``inflow_source_point_with_rain``
     - The point with rain of 0.1 m/s as well: the step against the root of
       the cubic with the sum of the two rates, and each depth.
   * - ``inflow_source_basin_volume_np4``, ``_swapped``, ``_late_start``,
       ``_with_rain``
     - A closed basin fed by a point and a line: the ``inflow_<name>``
       columns hold the integrals of the hydrographs and the basin the
       sum, to round-off, with both interpolations, a file that starts
       after the run (and its note), and with rain on the basin as well.
   * - ``inflow_source_deep_water``
     - 1e-15 m\ :sup:`3`/s into one cell of water 1 m deep for 20000 steps:
       each step's depth is below the rounding of the depth, and the cell
       holds 1 m plus the inflow within 4 eps (the compensated sum).
   * - ``inflow_source_basin_reference``, ``_boxes_4_np3``
     - The basin on 2 ranks in 9 boxes (the reference, and the checkpoint
       of the restarts), and on 3 ranks in 25 boxes: the plotfiles to the
       last bit.
   * - ``inflow_source_restart_np2``, ``_np2_np3``
     - The basin continued from a checkpoint on 2 and on 3 ranks: the
       plotfiles to the last bit, and the log byte for byte or to 1e-14.
   * - ``inflow_source_normal_depth_order1``, ``_order2``
     - A steep channel with Manning friction fed by a line across it: the
       normal depth from 40 m on, within 1 % and 0.5 %.
   * - ``abort_inflow_source_restart_moved``, ``_line``
     - A restart with the point in another cell, or with the line moved,
       stops with a message naming the inflow.

Pumps
-----

Decks in ``Tests/Pumps``. ``inputs_basins`` is two basins of 72 and
40 m\ :sup:`2` with beds at 0 and 1 m, apart from each other behind a dry
ridge, with still water at 2 m; ``inputs_stream`` is one step of a uniform
stream. ``check_pumps.py`` checks the volumes of the basins, the pump
columns of the balance and the cells of the stream against closed forms.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``pumps_fixed_np1``, ``_np3``, ``pumps_fixed_down_np2``
     - 0.05 m\ :sup:`3`/s for 200 s from one basin to the other, either
       way: 10 m\ :sup:`3` in each column and in each basin, within 1e-12.
   * - ``pumps_out_np1``, ``_np2``, ``pumps_rate_zero``,
       ``pumps_dry_intake``
     - Without an outlet the water leaves the domain and the balance has
       the column ``pumped_p`` alone; a rate of 0 and an intake on dry
       ground move nothing, and the columns read 0 on 1 and 2 ranks.
   * - ``pumps_chain_np1``, ``_np2``
     - Two pumps through one cell of the ridge: the second takes in the
       same step what the first brought, in the order of the names.
   * - ``pumps_curve_np4``, ``pumps_curve_floor_np1``, ``_np2``,
       ``pumps_curve_constant``
     - A curve that falls in a straight line to its shut-off head: the
       level difference against its exponential closed form. A curve that
       ends above 0: the last discharge is held above the last level
       difference. A curve of one entry: a constant discharge.
   * - ``pumps_switch_np1``, ``_np2``, ``pumps_switch_bed_np2``
     - A basin fed at 0.004 m\ :sup:`3`/s and pumped at 0.01
       m\ :sup:`3`/s between 2.0 and 2.05 m: the time from each switch to
       the next, over two cycles, against its closed form. An intake on a bed at 1 m: the
       levels are surface elevations, not depths.
   * - ``pumps_restart_np1``, ``_np2``, ``_np2_np3``,
       ``pumps_restart_off_np2``
     - A restart with the pump on, or off, and the level between the two
       switch levels gives every plotfile to the last bit, on the same and
       on another rank count.
   * - ``pumps_restart_levels``
     - A pump given on and off levels at the restart is off, and the
       restart says so.
   * - ``abort_pumps_restart_moved``, ``_outlet_moved``, ``_no_outlet``
     - A restart with the intake or the outlet in another cell, or without
       the outlet, stops.
   * - ``pumps_outage_np1``, ``_np3``, ``pumps_outage_start_np1``,
       ``pumps_outage_two_np2``
     - A pump out of service from 50 to 120 s, from the start to 50 s, and
       over two spans that do not fall on a step: at every line of the log the columns are the
       rate times the time in service, within 1e-12 of the water.
   * - ``pumps_outage_switch_np2``, ``pumps_outage_restart_np2``,
       ``_np2_np3``
     - A switched pump whose on level is met inside the span: it moves
       nothing until the span ends, then runs until the off level, near the
       closed form of 2000 s. A restart inside the span, with the switch
       on, gives every plotfile to the last bit on 2 and 3 ranks.
   * - ``abort_pumps_outage_*``
     - An odd count, a value that is not finite or below 0, an empty span
       and overlapping spans stop the run with a message naming the key.
   * - ``pumps_runs_dry_np1``, ``_np2``
     - A pump that asks for more than its basin holds: the full rate while
       the basin is deep, then what reaches its cell; no depth below 0.
   * - ``pumps_stream_np1``, ``_np2``, ``pumps_stream_empty_np1``, ``_np2``
     - One step in a uniform stream: the intake cell keeps its velocity,
       the outlet cell keeps its discharge, the other cells are unchanged,
       and the step is the root of the cubic of the rain-limited step. A
       cell emptied in one step holds no water and no discharge.

Culverts
--------

Decks in ``Tests/Culverts``. ``inputs_basins`` is two basins of 72 and
40 m\ :sup:`2` with beds at 0 and 1 m on the two sides of a dry
embankment, each with still water at its own level; ``inputs_stream`` is
one step of water 2 m deep beside water 1 m deep, all of it moving.
``check_culverts.py`` checks the cells of the culvert after one step
against the discharge law, and the levels of the basins against closed
forms.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``culverts_step_free_np1``, ``_np2``, ``_drowned_``, ``_full_free_``,
       ``_full_under_``, ``_up_``
     - One step in each case of the discharge law, and from the low basin
       to the high one: the higher cell has lost :math:`Q \Delta t / A`,
       the lower one has gained it, the other cells are unchanged, to
       1e-12, with :math:`Q` also pinned to a number worked out by hand.
   * - ``culverts_step_half_np1``, ``_np2``, ``_floor_``,
       ``culverts_step_empty_np1``, ``_np2``,
       ``culverts_step_under_floor_np1``, ``culverts_step_level_np1``
     - The limits of a step: a barrel that asks for more than half the
       level difference leaves the two cells level; one that asks for more
       than the head leaves the higher cell at the floor of the barrel,
       and dry when the floor is on its bed.
       Levels under the floor, and equal levels, move nothing.
   * - ``culverts_stream_np1``, ``_np3``, ``culverts_stream_up_np2``
     - One step in moving water: the higher cell keeps its velocity, the
       lower cell keeps its discharges, with either end given first.
   * - ``culverts_orifice_np1``, ``_np2``, ``_np3``,
       ``culverts_orifice_up_np2``, ``culverts_orifice_end_np2``
     - Both ends under water: the level difference of the basins against
       the closed form of the orifice at every plotfile, in either
       direction; at the end the basins are level and the columns hold the
       volume moved.
   * - ``culverts_pair_np1``, ``_np2``
     - Two equal culverts between other cells of the basins: twice the
       discharge.
   * - ``culverts_shared_np3``
     - Two culverts that share a cell, after a pump of rate 0: twice the
       discharge, the columns of each culvert sum to 0, the columns in the
       order the sources act.
   * - ``culverts_weir_np1``, ``_np2``, ``culverts_weir_dry_np1``, ``_np3``
     - A floor above the tail water: the head of the high basin against
       the closed form of the weir, onto water and onto a dry bed.
   * - ``culverts_small_np2``
     - A discharge below the last digit of the depth of its cell per step:
       the column grows at that discharge (double precision only).
   * - ``culverts_large_np2``
     - A barrel far larger than its cells can feed: no depth below 0, the
       water kept, the basins level at the end.
   * - ``culverts_gate_shut_np1``, ``_np2``, ``culverts_gate_open_np1``,
       ``_np2``
     - A flap gate at the second end, one step: shut when the second cell
       is the higher (no cell changes), open the other way at the discharge
       of the law, to 1e-12.
   * - ``culverts_gate_shut_run_np1``, ``_np2``,
       ``culverts_gate_open_run_np2``, ``culverts_gate_open_end_np3``
     - The flap gate over a whole run: shut, the basins keep their water;
       open, the orifice closed form and the volumes when the basins are
       level.
   * - ``culverts_restart_np1``, ``_np2``, ``_np2_np3``,
       ``culverts_gate_restart_np3``
     - A restart while the culvert flows, and one of the gated run after
       the levels meet: every plotfile to the last bit; the log byte for
       byte on the same ranks, to 1e-14 on others.
   * - ``abort_culverts_restart_moved``, ``_end2_moved``, ``_none``
     - A restart with an end in another cell, or without the culvert,
       stops.

Weirs
-----

Decks in ``Tests/Weirs``. ``inputs_basins`` is two basins of 64
m\ :sup:`2` with still water at two levels and a weir on the grid line
between them; ``inputs_stream`` is one step of two streams that meet at a
weir. ``check_weirs.py`` checks the cells beside the weir, the volumes of
the basins and the weir columns of the balance against the law and its
closed forms.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``weirs_step_free_np1``, ``_np2``, ``weirs_step_drowned_``,
       ``_up_``, ``_drowned_up_``, ``_dry_``, ``_step_``,
       ``_step_drowned_``
     - One step at first order against the law, to 1e-12, with the
       discharge pinned to a number worked out by hand: free and drowned,
       in both directions, onto a dry bed, on a bed that steps at the
       weir.
   * - ``weirs_step_quarter_np1``, ``_np2``, ``weirs_step_quarter_corner_np1``, ``_np2``
     - A drowned weir where the law asks for more than the limit of a
       stage: a quarter of the level difference moves, and an eighth in
       the two cells that meet a second weir at a corner.
   * - ``weirs_step_under_np1``, ``weirs_step_level_np1``,
       ``weirs_step_film_np1``
     - Both levels under the crest, equal levels over the bed step, water
       under the dry depth on a crest at the bed (double precision): nothing moves.
   * - ``weirs_step_y_np1``, ``_np3``, ``weirs_step_inside_np1``, ``_np2``,
       ``weirs_step_near_9_7_np1``, ``weirs_step_near_10_3_np1``,
       ``weirs_step_centre_np1``
     - A weir across y on part of a grid line, between two weirs with a
       high crest; a weir on a grid line inside the boxes; two points off
       the grid lines, which give the nearest line.
   * - ``weirs_stream_np1``, ``_np3``
     - One step between two streams: the water brings the velocity of the
       side it leaves, and the pressure of one side does not reach the
       other.
   * - ``weirs_rest_under_order1_np1`` ... ``weirs_rest_wall_order2_np3``
     - Still water on a rough bed with two weirs that cross, with a crest
       under water and with two levels a crest keeps apart: at rest to
       round-off at both orders.
   * - ``weirs_rest_cross_order1_np1`` ... ``_order2_np3``,
       ``weirs_rest_stair_order1_np1`` ... ``_order2_np3``,
       ``weirs_rest_cross_cfl1_np2``, ``weirs_rest_stair_cfl1_np2``
     - Cells with two weir faces, all under water, for 120 s: two weirs
       that cross, and nine weirs in a staircase oblique to the grid, at
       both orders and at first order with ``flume.cfl = 1``. At rest
       within 1e-12.
   * - ``weirs_drain_np1``, ``_np2``, ``_np3``, ``weirs_drain_order1_np2``
     - A basin that drains over a weir against the closed form, within
       0.002 of the first head at second order and 0.005 at first order.
   * - ``weirs_drain_dry_np3``, ``_np3_all``
     - The same onto a dry bed, with and without
       ``flume.skip_dry_cells``: the same files byte for byte.
   * - ``weirs_level_np2``
     - Two basins come level: the volumes of the basins and the column of
       the weir.
   * - ``weirs_culvert_level_np2``
     - The same with a culvert between the cells on the two sides of the
       weir: the volumes of the basins, and the columns of the weir and of
       the culvert, each and together.
   * - ``weirs_restart_np1``, ``_np2``, ``_np2_np3``
     - A restart while the weir flows gives the plotfiles to the last bit.
   * - ``weirs_crest_same_np2``
     - A crest table of one line gives the files of the fixed crest byte
       for byte.
   * - ``weirs_crest_close_np1``, ``_np3``, ``_order1_np2``, ``weirs_crest_open_np2``,
       ``weirs_crest_ramp_np2``
     - A crest in time: the weir column at every step against the law
       integrated with the table, within 0.01; no change after a gate
       shuts or the crest passes the level; 0 before a gate opens and
       water on the step that holds the opening.
   * - ``weirs_crest_restart_np2``, ``_np2_np3``
     - A restart before the gate opens gives the plotfiles to the last
       bit.
   * - ``weirs_breach_table_np2``, ``weirs_breach_time_np1``, ``_np2``, ``_np3``
     - A breach at a time: the weir column against the law integrated with
       the falling crest, within 0.01; on 2 ranks the files of the
       equivalent linear crest table byte for byte (double precision).
   * - ``weirs_breach_trigger_hi_np1``, ``_np2``, ``_np3``, ``_np4``,
       ``weirs_breach_trigger_lo_np2``, ``weirs_breach_trigger_at_start_np2``
     - A breach on overtopping under rain: the start on the first step that
       ends at or after the closed-form time, with the water on either
       side, the same start line on every rank count, and at the end of
       step 1 when the head is reached at the start.
   * - ``weirs_breach_trigger_flow_np2``
     - A breach on a head with a weir that moves water: the files of the
       same run with ``.breach.time`` at the printed start, byte for byte.
   * - ``weirs_breach_late_np2``, ``weirs_breach_late_restart_np2``
     - A breach at a time against the law; added on a restart from a
       checkpoint without it, the plotfiles of the run that had it, to
       the last bit.
   * - ``weirs_breach_restart_600_np2``, ``_600_np2_np3``, ``_900_np2``, ``_900_np2_np3``
     - A restart before and after the start of the breach gives the
       plotfiles to the last bit.
   * - ``abort_weirs_restart_moved``, ``_none``
     - A restart with a weir on other faces, or without the weirs, stops.
   * - ``abort_weirs_breach_restart_other``, ``_crest``, ``_none``, ``_new``
     - A restart with another trigger head or crest, without the breach on
       a head, or with one the checkpoint lacks, stops.
   * - ``abort_weirs_breach_*`` (11 tests)
     - Each breach key out of range, missing, read without its context,
       given with the other start key or with ``.crest_file``, and a base
       at or above the crest or below the bed, stops naming the key.

Bridges
-------

Decks in ``Tests/Bridges``. ``inputs_basins`` is two basins of 64
m\ :sup:`2` with still water at two levels and a bridge on the grid line
between them. Each one-step test runs twice, with the bridge and without it
(``<name>_ref``). ``check_bridges.py`` checks the cells beside the bridge
against the blend of the flux of the run without the bridge and the law,
the volumes of the basins and the bridge columns of the balance.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``bridges_step_blend_np1``, ``_np2``, ``bridges_step_pressure_``,
       ``_up_``, ``_drowned_``, ``_deck_``, ``_step_``
     - One step at first order against the blend, to 1e-12, with the
       discharge of the law and its weight pinned to numbers worked out by
       hand: the weight halfway with critical flow under the deck, a full
       opening with a free outlet in both directions, a drowned opening,
       water over the deck, a bed that steps at the bridge.
   * - ``bridges_step_blend_y_np2``, ``bridges_step_deck_y_np2``
     - The cases blend and deck with the basins and the bridge across y.
   * - ``bridges_step_moving_x_np2``, ``_y_np2``
     - The case blend with water that moves across and along the bridge in
       both basins: every component of the cells of the line, from the flux
       of the scheme the run without the bridge gives and the law with the
       velocity of the cell the water leaves.
   * - ``bridges_step_quarter_np1``, ``bridges_step_quarter_corner_np2``
     - A full opening where the law asks for more than the limit of a
       stage: a quarter of the level difference moves, and an eighth in
       the two cells that meet a second bridge at a corner.
   * - ``bridges_touch_np2``, ``bridges_high_deck_np3``
     - The water below the low chord, for one step and for a dam break of
       20 s at second order: the files are those of the run without the
       bridge, byte for byte.
   * - ``bridges_rest_order1_np1`` ... ``bridges_rest_order2_np3``
     - Still water above the deck over a bed that steps at the bridge: at
       rest within 1e-12 for 200 steps at both orders.
   * - ``bridges_rest_blend_order1_np3``, ``_order2_np3``
     - The same with the water halfway up the blend (:math:`w` = 0.5).
   * - ``bridges_level_np2``, ``_np3``
     - Two basins come level: the volumes of the basins and the column of
       the bridge. These tests check that the water is conserved and ends
       level, not the law.
   * - ``bridges_weir_level_np2``
     - The same with a weir and a bridge end to end on the grid line: each
       carries water, and the two columns together hold the volume that
       crosses. How the volume splits between the two is not pinned.
   * - ``bridges_restart_np2``, ``_np2_np3``
     - A restart while the bridge flows gives the plotfiles to the last bit.
   * - ``abort_bridges_restart_moved``, ``_none``
     - A restart with a bridge on other faces, or without the bridges,
       stops.

Sub-grid channels
-----------------

Files in ``Tests/Channels``, one folder per case with a README.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``channels_pseudo2d_<case>_b<beta>[_order1]_np<n>``
     - The four SWASHES pseudo-2D channels (subcritical, supercritical,
       transition, jump) at 20 and 200 cells and at both orders: relative
       L1 error of the depth, largest relative error of the discharge, and
       a steady state, against the exact solution (``check_pseudo2d.py``).
   * - ``channels_normal_<case>_np<n>``
     - Manning normal depth in bank (along x, along y, 500 m cells) to
       round-off, over the bank with the floodplain, and with a ``free``
       outlet at first order (``_inbank_x_free_order1``)
       (``check_normal.py``).
   * - ``channels_contraction_order<order>_np<n>``
     - A channel that narrows from 9 m to 0.5 m in one cell: steady
       discharge and surface and a wet narrow cell at the largest CFL
       number of each order (``contraction.py --check``).
   * - ``channels_still_<level>_order<order>_np<n>``
     - Still water at 3, 4 and 6 m over a channel that turns twice stays
       still (``still.py --check``).
   * - ``channels_neal_fine_np1``, ``channels_neal_subgrid_np1``, ``_np2``,
       ``channels_neal_nochannel_np1``
     - Neal et al. (2012) test 2, rebuilt: the normal depth after the
       flood, and the sub-grid peak levels, peak times and largest level
       difference against the fine grid, bounded at each control point
       (``check_neal.py``); ``channels_neal_nochannel_np1``: the same
       coarse grid without the channel misses the fine levels by at least
       3 m at each point.
   * - ``channels_restart_np2``, ``_np2_np3``
     - A restart of the sub-grid run over the bank gives the plotfiles and
       gauge files to the last bit, on 2 and on 3 ranks.
   * - ``channels_neal_skip_dry_all``, ``channels_neal_skip_dry``
     - ``flume.skip_dry_cells`` changes no byte of the plotfiles or the
       water balance log, with dry and wet floodplain cells.

Environment Agency Test 4
-------------------------

Files in ``Tests/EATest4`` (:ref:`sec:EATest4Example`), checked by
``compare_ea4.py`` against the LISFLOOD-FP 8.0 DG2 results at 5 m of Shaw et
al. (2021), kept in ``Tests/EATest4/reference``. Each test fails for a run
with n = 0.045 instead of 0.05 or with first order. Without MPI both run on
1 rank. They are not registered in Debug builds, where they take about 9 and
5 minutes.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``ea_test4_points_10m``
     - 5 h at 10 m, 32 boxes on 4 ranks: at each of the six points, the RMS
       depth difference below 3.5 mm, the peak depth within 3 mm, the
       arrival (depth of 0.01 m, interpolated in time) within 100 s and the
       RMS speed difference below 0.015 m/s. Fails for the same inflow
       through a 10 m or a 40 m breach.
   * - ``ea_test4_profile_5m``
     - 1 h at 5 m, 32 boxes on 3 ranks: along the line through the breach,
       the RMS depth difference below 7.5 mm, below 2 mm over x >= 50 m,
       and the front within 5 m.

Rain on a laboratory board with cube buildings
----------------------------------------------

Files in ``Tests/UrbanRainLab`` (:ref:`sec:UrbanRainLabExample`), checked by
``compare_urban_rain.py`` against the outlet runoff of Zhang et al. (2020)
digitised from Fig. 2 of the paper, kept in
``Tests/UrbanRainLab/measured_fig2.txt``. Each test runs one layout for
500 s at 80 x 40 cells in 8 boxes on 3 ranks (1 without MPI) and checks the
plateau, the mean outflow over 300 to 500 s, within 0.1 % of the rain
rate times the board, the time to half the plateau within 10 s of the
measured one, and the RMS difference of Q / plateau at the measured points
below 0.10. They fail for n = 0.015 or 0.10 with buildings, n = 0.020 or 0.050
without them, or rain of 70 instead of 79.56 mm/h. They do not tell the two
layouts apart, nor the free outlet from an ``outflow`` one. They are not
registered in Debug builds.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``urban_rain_blank``
     - Run B-77.43, no buildings, n = 0.045; also the kinematic-wave
       solution for the plane: t50 within 1 s, RMS of Q / Qe below 0.02.
       Fails for n = 0.040 or 0.050, or first order.
   * - ``urban_rain_inline``
     - Run I-79.56, cubes in line, n = 0.050; the run must report 800
       raised cells.
   * - ``urban_rain_staggered``
     - Run S-73.35, cubes staggered, n = 0.050; 800 raised cells.
   * - ``urban_rain_masks``
     - ``prepare_urban_rain.py --check``: the two masks are those the
       script writes.

A town on a tidal creek: king tide and rain
-------------------------------------------

Files in ``Tests/TideRain`` (:ref:`sec:TideRainExample`), checked by
``check_tide_rain.py``. A synthetic town drains through eight outfalls with
flap gates into a tidal creek. Each run lasts half a tide, 22356 s, at
100 x 80 cells of 10 m in 4 boxes on 3 ranks, 38000 to 46000 steps (30 to
90 s each in Release). The flooded area is the open lowland whose largest
depth is 0.15 m or more. The zero results are exact; the area and depth
bounds are regression bounds with a margin. The tests need MPI and are not
registered in Debug builds.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``tide_rain_setup``
     - ``prepare_tide_rain.py`` writes the bed, buildings, tides, rain,
       inflow and the two outfall decks.
   * - ``tide_rain_tide_only``
     - The king tide alone, with the gates: the creek reaches 1.55 m or
       more; no lowland cell is wet; no water passes an outfall on any log
       line.
   * - ``tide_rain_rain_only``
     - The rain at mean sea level: at most 5000 m\ :sup:`2` flooded; the
       outfalls take water from the town.
   * - ``tide_rain_compound``
     - The rain at the king tide. For each outfall, from gauges on its pit
       and its creek cell: between log lines at both of which the creek
       stands 0.01 m above the pit, no water passes it; at both of which the
       pit stands 0.01 m above the creek with water in it, water leaves the
       town; no water ever comes in. At least 60000 m\ :sup:`2` flooded;
       the lowland gauge at 0.4 m or more.
   * - ``tide_rain_no_gates``
     - As compound with the gates open: each outfall brings water into the
       town while the creek is above its pit; at least 90000 m\ :sup:`2`
       flooded.
   * - ``tide_rain_compare``
     - The compound area is larger than the tide-only and rain-only areas
       together, and the no-gates area larger than the compound one.

A substation on a river floodplain: wall, pump and gated outfall
----------------------------------------------------------------

Files in ``Tests/Substation`` (:ref:`sec:SubstationExample`), checked by
``check_substation.py``. A synthetic substation yard sits on a floodplain
beside a river given as a ``stage`` boundary. A flood wall (four weirs), a
sump pump and a culvert with a flap gate protect three transformer pads,
two breaker pads and a control house door, each with a gauge. An asset is
flooded when its gauge reads 0.01 m or more above its critical level. Each
run lasts 10800 s at 75 x 50 cells of 4 m in 6 boxes on 4 ranks, 32000 to
50000 steps (11 to 17 s each in Release). Every run checks the rain column
against the hyetograph integrated by hand, to 10\ :sup:`-6` of the total.
The tests need MPI and are not registered in Debug builds.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``substation_setup``
     - ``prepare_substation.py`` writes the bed, buildings, river levels,
       rain, pump curve and the decks of the wall, the pump and the outfall
       (gate shut and gate open).
   * - ``substation_baseline``
     - No works: from 5000 to 5400 s, with the river held at 1.7 m, every
       yard gauge reads 1.7 m to 5 mm; every asset is flooded by 0.1 m or
       more.
   * - ``substation_walled``
     - Wall, pump and gated outfall under the design flood. The weir
       columns are exactly 0 and the outside gauges stay below the crest.
       At every plotfile the water in the yard equals its share of the
       rain, less the pumped water, plus the outfall end in the yard, to
       10\ :sup:`-9` of the rain on the yard plus 512 epsilons of the most
       water the yard holds (the rounding of the depths; single precision
       closes to 111 epsilons; 1024 to 1536 in the other substation runs). The outfall never lets water
       in; it is shut for part of the run and open for part. The pump
       moves between 0 and 0.05 m\ :sup:`3`/s in each log interval, runs at
       the full rate for 50 intervals or more and moves 100 m\ :sup:`3` or
       more, at lifts below 1.5 m. No asset is flooded.
   * - ``substation_no_pump``
     - As walled without the pump: the same wall, volume and gate checks;
       no asset is flooded.
   * - ``substation_gate_open``
     - As walled with ``flap_gate = 0``: 50 m\ :sup:`3` or more comes in
       through the outfall while the ditch stands above the sump; the
       lowest pad (breaker_1) is flooded by 0.05 m or more.
   * - ``substation_overtopped``
     - The extreme flood, 0.3 m over the wall. The yard volume closes with
       the weir columns added. In each log interval the water over the wall
       is at most the free weir law (C = 1, 400 m of crest, head from the
       highest outside gauge plus 0.02 m); none crosses while every gauge,
       inside and outside, is 0.05 m or more below the crest. Every asset is flooded by
       0.5 m or more.

One storm on a burned catchment
-------------------------------

Files in ``Tests/BurnScar`` (:ref:`sec:BurnScarExample`), checked by
``check_burn_scar.py``. A steep synthetic valley drains to a road on an
embankment with a culvert; a pad above the road and a pole in the stream
below it carry gauges with critical levels. One storm (21 mm, a burst of
60 mm/h for 15 min) falls on it unburned, at low severity, half burned and
at high severity, the burn on the catchment above the road. Each run
lasts 7200 s at 60 x 120 cells of 5 m in 8 boxes on 4 ranks, with a line
of the log every step (1.6 to 3.6 s each in Release). Every run checks, at
every line, the rain column against the hyetograph and the intercepted
column against :math:`\min(P, fC)` of each class, to 64 epsilons of the
rain; the burn class of every cell in the last plotfile; no water on the
surface, no outflow and every drop not intercepted infiltrated until the
closed-form Green-Ampt ponding time of the scaled conductivity, and water
within two steps after it; and the infiltrated column at least the
Green-Ampt loss of cells whose water runs off at once (to
:math:`10^{-4}` of it, with the default ``flume.sources_in_stages``). The
runs on 5 m also hold peak outflow, volume out, volume through the
culvert and the times over the road and the pad within 5 % of the values
in the case README (a regression band). The
tests need MPI and are not registered in Debug builds.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``burn_scar_setup``, ``burn_scar_setup_fine``
     - ``prepare_burn_scar.py`` writes the bed, burn grids, table, rain and
       culvert on cells of 5 and 2.5 m.
   * - ``burn_scar_unburned``
     - Ponding at 2180.564 s; no asset flooded.
   * - ``burn_scar_low``
     - Ponding at 2041.433 s; the pole flooded, not the pad or the road.
   * - ``burn_scar_half``
     - Ponding at 1800 s (the burned half); the pole and the pad flooded,
       not the road.
   * - ``burn_scar_high``
     - Ponding at 1800 s; the road, the pole and the pad flooded.
   * - ``burn_scar_unburned_after``
     - The unburned run with ``flume.sources_in_stages = 0``: the loss
       bound to 64 epsilons of the rain at every line.
   * - ``burn_scar_high_fine``
     - The high run on 120 x 240 cells of 2.5 m: its checks, then peak
       outflow and volume out within 2 % of the run on 5 m, and the times
       over the road and the pad within 5 %.
   * - ``burn_scar_compare``
     - Peak outflow and volume out rise from unburned to low, half and
       high.

A burned basin under a real storm
---------------------------------

Files in ``Tests/EatonLasFlores`` (:ref:`sec:LasFloresExample`). The case
itself needs downloads and is not a test; these check its parts.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``las_flores_helpers``
     - ``test_las_flores.py``: the texture classes and the Rawls table; the
       Green-Ampt conductivity, suction and field-capacity deficit of map
       unit 465340 (40 % rock outcrop) against the values worked by hand;
       peak 15-minute intensities and hyetographs of a cumulative record
       against closed forms; the basin of a synthetic V-valley with walls,
       a notch and a pit, cell by cell. Needs numpy; not registered
       without it.
   * - ``las_flores_basin_rain_setup``, ``las_flores_basin_rain``
     - ``check_basin_rain.py``: a canopy capacity of :math:`10^5` mm outside
       an L-shaped basin of 64 cells and 0 inside, a flat pit 1 m below
       the rest, on 20 x 20 cells of 10 m in four boxes on 2 ranks, 36 mm/h
       for 600 s. At every line the rain, intercepted and stored columns
       against the closed form, and the depth in the foot of the L and at
       the cell its north-south mirror would hold, to 1000 epsilons.

A mountain basin under a gauged storm
-------------------------------------

Files in ``Tests/BearCreek`` (:ref:`sec:BearCreek`). The case itself
needs downloads and is not a test.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``bear_creek_helpers``
     - ``test_bear_creek.py``: the conductivity, suction, soil fraction and
       whole-soil porosity of two map units (gravelly sandy loam with
       bedrock, and rubble) and of a cell outside every map unit, worked
       by hand from Table 4-7 of the SWMM manual; with
       ``--conductivity ssurgo``, the ksat of the horizon a component is
       read at (28 um/s at 5 cm, 100.8 mm/h, not the 400 um/s of the
       litter above), the map units with a component the source does not
       hold or with no value above 0, the grids of two map units by hand,
       a map unit kept on the table, the line of ``case.txt``, and the
       source of the values (a folder, the stored answer, Soil Data
       Access asked once and stored only after the basin's check); a
       basin with no soil stops; the run domain and its two stops; the row order of the
       grids; the gauge discharge as the centred window mean of a
       cumulative outflow against a linear closed form; the Nash-Sutcliffe
       efficiency; the capacity of the soil layer of a map unit by hand,
       as porosity times depth and as drainable water (less the water at
       1/3 bar); the grids of the soil layer of three map units by hand;
       every soil option without ``--soil-water`` and out of its range;
       the two stores of ``screen_soil_water.py`` by hand; the
       depth the soil kept from a water-balance log; the stream options
       off by default, each without ``--stream-area`` and out of its
       range; a case of given dates and its refusals; the scores of a
       record with steps up to 1 h; the rule of ``find_storms.py`` on
       made-up records; the row of a storm in ``compare_storms.py``;
       the stream cells without a soil layer with ``--seal-streams``;
       ``fit_dry_weather.py`` on made-up records with a known return time
       and deep fraction, and its ``--free-run`` on a made record with
       years that must give no value; ``compare_flash.py`` on a made case, run and FLASH
       table: the peaks, their times and ratios, and its refusals;
       ``prepare_ef5.py`` on a made parameter archive (with pyproj) and
       ``compare_ef5.py`` on made cases and EF5 outputs;
       ``prepare_warm_up.py`` on made gridMET files over a new year, and its
       refusals, a missing day among them.
       Needs numpy; not
       registered without it.
   * - ``bear_creek_snow_and_loss``
     - ``test_snow_and_loss.py``, for ``compare_snow_and_loss.py``: the
       store of snow and the scores by hand; the store that leaks in closed
       form and against small steps; the three laws of the loss by hand; a
       made record with another loss in the even and the odd years; a made
       case whose loss it gives back, with and without snow; the files, the
       download and the refusals. Needs numpy; not registered without it.
       Parts need pyproj, netCDF4 or rasterio.

The same workflow on a second basin
-----------------------------------

Files in ``Tests/NorthClearCreek`` (:ref:`sec:NorthClearCreek`). The case
itself needs downloads and is not a test.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``north_clear_creek_helpers``
     - ``test_north_clear_creek.py``: the deck and the Manning table
       against those of ``Tests/BearCreek``, value for value; the site
       values, and a site with a missing or unknown key, an outlet side
       other than east or south, or a value out of its range refused; the
       run domain that starts on the south face of the outlet's row, the
       basin cells south of it left out and counted, the stop above
       the allowed count, and the stop when a cell kept drains through a
       cell left out; the outlet side and gauge name read from
       ``case.txt`` (east and ``evergreen`` for a case written before the
       line existed); the score on the water that leaves across the south
       side, the stop when water leaves through another side, and the
       gauge file name; ``--coarsen`` (1 by default, 0, 4 and a grid that
       does not divide refused, the stream area checked on the coarse
       cell); ``check_rain_gauges.py`` (a station line, storm totals with
       multi-day values that cover, miss or overlap a date or reach
       before the storm, a value with a quality flag, the case's rain as
       each grid times the hours it holds with the south row first, the
       cell of a point); ``check_long_record.py`` (the volume and the
       recession time of an exponential recession against the closed
       form; the volumes of a run across the side of the gauge, and a run
       too short or a side it does not have refused). Needs numpy; not registered without it.

Street flooding in Brooklyn
---------------------------

Files in ``Tests/Brooklyn`` (:ref:`sec:BrooklynExample`). The runs need
downloads and are not tests; this checks their scripts.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``brooklyn_helpers``
     - ``test_brooklyn.py``, against values worked by hand: rain that varies,
       shed from two roofs onto the cells around each, and the same as the
       factor of the gauge cases when it is uniform; the grids of
       ``tools/prepare_rain.py`` on the 1 m cells and each check of their
       record and index; a whole case on made files, with rain from grids of
       two lengths and from a gauge record with either time label, and with the
       design storm taken; nothing to run left by a case that stopped;
       the tables and the figure of ``compare_brooklyn.py`` and
       ``plot_ida.py`` on a made run and a made FLASH table. Needs numpy; the
       parts that need scipy, matplotlib, rasterio, pyshp or pyproj are left
       out, with a line, without them (so in CI).

Montecito debris flows
----------------------

Files in ``Tests/Montecito`` (:ref:`sec:MontecitoExample`). The case
itself needs downloads and is not a test; this checks its parts.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``montecito_helpers``
     - ``test_montecito.py``: the peak of Rickenmann (1999), its triangle's
       volume (also at a quarter of the peak) and the water part before
       the bulking; the shares of Gartner et al. (2014); the confusion
       counts on a grid with cells outside the scored area; the scores of
       Barnhart et al. (2021) worked by hand, and with the weights of their
       Table 2 against four rows of it to 8e-4; a priority-flood drainage
       of walled valleys with and without a pit and a corner outlet reached
       on a diagonal; the deposit surface, exact at its points and 0
       outside the mapped area. Needs numpy; not registered without it.

Steep slopes
------------

Files in ``Tests/SteepSlopes`` (:ref:`sec:SteepPlanes`), checked by
``check_steep_slopes.py``. Rain of 100 mm/h for 600 s on a dry plane 100 m
long, with Manning n = 0.06 and a line of the log every step, on 2 ranks
(0.1 to 0.3 s each in Release). Each plane run checks, against the
kinematic wave:

- the stored water at every line (the rain is exact, so this also
  checks the outflow);
- the outflow over the last 60 s against :math:`iL`;
- the depth and the outlet speed of the last plotfile;
- the bed of every cell against the plane.

A check fails on a missing or malformed file, a value that is not finite,
a log without a line every step, or a last plotfile not of the last step.

Bounds are about 1.3 times the errors the runs give.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``steep_plane_30``, ``_45``, ``_60``
     - Order 2 on 2.5 m. Storage at most 0.55 %, and 0.28 % up to
       :math:`t_e`; depth L1 0.55 %; outlet speed 0.2 %; equilibrium
       outflow :math:`iL` to :math:`10^{-6}` (:math:`10^{-5}` in single
       precision).
   * - ``steep_plane_45_cell5``, ``_cell1p25``, ``steep_plane_45_grids``
     - Order 2 on 5 and 1.25 m, storage at most 1.6 % and 0.17 %. The
       storage error falls at least 2.5 times per halving of the cell
       (3.15 and 2.91).
   * - ``steep_plane_45_order1``, ``_order1_cell5``, ``_order1_cell1p25``,
       ``steep_plane_45_order1_grids``
     - Order 1 with ``flume.subcell_reconstruction = 1`` on 5, 2.5 and
       1.25 m. Storage 3.85, 2.02 and 1.14 % too much (bounds 5, 2.7 and
       1.5 %); on 2.5 m storage 1.34 % up to :math:`t_e`, depth L1 2.00 %,
       outlet speed +0.39 % (bounds 1.8, 2.7 and 0.55 %). The storage error
       falls 1.91 and 1.77 times per halving (bound 1.6).
   * - ``steep_plane_30_order1``, ``steep_plane_60_order1``
     - The same on 2.5 m at 30 and 60 %: storage 2.05 and 2.00 % (bound
       2.7 %), outlet speed +0.32 and +0.43 % (bound 0.56 %).
   * - ``steep_plane_45_order1_flip_x``, ``_swap_xy``, ``_swap_flip``
     - The run of ``steep_plane_45_order1`` with the plane falling to
       x = 0, to y = 100 m and to y = 0: the last plotfile is that run's,
       mirrored, to :math:`10^{-9}` of each field (:math:`10^{-5}` in single precision; agree to
       :math:`5 \times 10^{-18}` m). Checks the subcell term on the other
       three faces of a cell.
   * - ``steep_plane_45_order1_audusse``, ``steep_plane_45_order1_default``
     - Order 1 with ``flume.subcell_reconstruction = 0``, a known error
       pinned: stored water at the end 60 to 75 % too much, outlet speed
       at least 80 % low. Without the key the plotfiles are the same, byte
       for byte.
   * - ``steep_plane_30_order1_audusse``, ``steep_plane_60_order1_audusse``
     - Order 1 with ``flume.subcell_reconstruction = 0``: depth and
       discharges of every plotfile equal to those of
       ``steep_plane_45_order1_audusse`` to the last bit, with the bed
       checked to be the plane of 30 or 60 %.
   * - ``friction_channel_subcell``
     - Uniform flow 1 m deep down 0.1 % with the subcell key: every face
       is wet on both sides, and the plotfiles are those of
       ``friction_channel``, byte for byte.
   * - ``abort_subcell_reconstruction_*``
     - The key is 0 or 1; it stops the run at order 2, and 1 stops it with
       weirs, bridges or a discharge segment.
   * - ``steep_plane_45_split``
     - ``flume.sources_in_stages = 0``, a known error pinned: stored water
       at the end 48 to 65 % too little (at the default CFL number).
   * - ``steep_break_30_60``, ``steep_break_60_30``
     - Two planes with a break at 50 m. Stored water and depth L1 within
       0.75 % of the equilibrium.
   * - ``steep_bowl_rest_order1``, ``_order1_subcell``, ``_order2``
     - Still water in a steep bowl, 3 ranks, 50 steps: depth unchanged and
       discharges zero within 64 epsilons.

Water balance, flood maps and gauges
------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - every regression test with a log
     - The residual of ``water_balance.txt`` within the bound of
       :doc:`theory/WaterBalance`, at every line, and equal to the residual
       recomputed from the columns.
   * - ``balance_rain_columns_np*``
     - Rain on a closed basin: the rain column and the stored water against
       the rain rate times the time and the area.
   * - ``balance_rain_gauges_np*``
     - The same basin on a raised bed, with maps and gauges: maximum depth,
       zero speeds and the arrival time in every cell; three gauges (on a
       face, on the high corner, on the low edge) read their cells, the
       rain fallen and the surface elevation at every line.
   * - ``gauge_face_rounding``
     - A gauge whose coordinates round just below two faces reads the cell
       above both.
   * - ``gauge_cells_sloped_bed``
     - Three gauges in three boxes on 2 ranks, on a sloped bed with water
       in motion, hold exactly the values of their cells in the plotfile.
   * - ``gauge_large_coordinates``
     - A gauge 500 km from the origin, inside a cell, stays in that cell in
       single precision.
   * - ``balance_green_ampt_ponded``
     - The infiltrated column of ponded Green-Ampt infiltration against the
       closed form.
   * - ``balance_outflow_side``, ``_two_segments``, ``_low_side``
     - Uniform supercritical flow: the water out of a whole high side, out
       of two segments at second order, and out of a low side, against the
       discharge times the length and the time.
   * - ``balance_periodic``
     - A periodic domain keeps its water exactly; no outflow column.
   * - ``balance_log_interval``
     - ``flume.log_int = 5``: lines at the multiples of 5 and at the last
       step.
   * - ``balance_log_on``, ``balance_log_off``
     - ``flume.log_int = 0`` writes no log, no gauge file and no summary
       line, and the plotfiles are byte for byte those of the run with a
       line every step.
   * - ``balance_every_term``, ``_log_interval``
     - Rain, infiltration and outflow at once, with a line every step and
       every 25 steps: the log without any one term fails the check on at
       least 90 % of the pairs of lines where that term changes.
   * - ``flood_maps_dam_break``, ``_second_order``
     - The flood maps and a gauge of the wet-bed dam break against the exact
       Riemann solution.
   * - ``gauge_scores_prep``, ``gauge_scores``
     - ``tools/prepare_gauges.py`` on a synthetic USGS stage record and
       high-water marks, then a lake at rest on a sloped bed on 3 ranks
       with its gauge keys: the NSE, RMSE, bias, peaks and cell bed of the
       gauge, and the errors, dry marks and cell beds of the marks that
       ``tools/compare_gauges.py`` reads from the gauge file and the flood
       maps, against their closed forms (``Tests/GaugeScores``). Registered
       when the packages of ``tools/`` import.
   * - ``erad_export``
     - ``tools/export_erad.py`` on a still, level basin on a sloped bed
       (3 ranks, UTM zone 14N) under rain and evaporation
       (``Tests/ERADExport``, :ref:`sec:ERADExport`): every gauge line, the
       peak, and 34 plotfiles at three asset points. Each area's water
       elevation equals the gauge file and the plotfile to the last digit
       and the closed-form surface within :math:`4 \epsilon \times 300.13`
       m, :math:`\epsilon` the machine epsilon of the build; depth and bed
       those of the cell; speed below :math:`4 \epsilon \times 1.08` m/s
       (the gravity-wave speed at the largest depth); the
       polygon is the cell within 1 mm and holds the point. Labels
       ``regression`` and ``tools``; registered when the packages of
       ``tools/`` import.
   * - ``flood_map_geotiff``
     - ``tools/export_flood_maps.py`` on the last plotfile of a lake at rest
       on a sloped bed (3 ranks, UTM zone 18N, ``flume.flood_maps = 1``,
       ``Tests/FloodMapGeoTIFF``, :ref:`sec:FloodMapGeoTIFF`), with
       ``--crs`` and with ``--rasters``: every cell of the depth, water
       level and arrival maps against the closed form of the lake (400
       wet cells, 361 above the arrival depth of 0.05 m), the speeds at
       rest, the coordinate system, the transform and a point read at
       its cell; without a coordinate system the tool stops; two building
       cells left out with ``--buildings``; ``--channel-depth`` stops on
       a run without a channel. Labels
       ``regression`` and ``tools``; registered when the packages of
       ``tools/`` import.
   * - ``burn_prep_mtbs_prep``, ``burn_prep_mtbs``, ``burn_prep_dnbr_prep``, ``burn_prep_dnbr``, ``burn_prep_flare_prep``, ``burn_prep_flare``
     - ``tools/prepare_burn.py`` on a synthetic MTBS raster of 20 m cells
       (codes 0 to 5 over the grid, a ring with code 6 beside it; the
       centre rule) and a synthetic dNBR raster of 5 m cells (values on the
       thresholds 100, 270, 660 and the next float below 100; the class of
       the largest area), and two synthetic FLARE fire plotfiles (4-byte
       reals in four boxes, 2.5 m fire cells placed by ``--offset``,
       fractions consumed on the thresholds 0.25, 0.5, 0.75 and cells with
       no fuel; the class of the largest area), in EPSG:26911 (``Tests/BurnPrep``, :ref:`sec:BurnPrep`): the
       grid against the class of every cell written by hand, then the
       canopy deck of ``Tests/Burn`` on it, on 4, 3 and 2 ranks:
       ``burn_severity`` of every cell and each cell's store against
       ``Tests/Burn/check_burn.py`` (MTBS 24, 16, 12, 12 cells of classes 0
       to 3; dNBR and FLARE 16 of each). Labels ``regression`` and ``tools``;
       registered when the packages of ``tools/`` import; without MPI only
       the ``_prep`` tests run.
   * - ``soil_start_quarters_prep``, ``soil_start_quarters``, ``soil_start_film_prep``, ``soil_start_film``, ``soil_start_table_prep``, ``soil_start_table``, ``soil_start_used``
     - ``tools/prepare_soil_start.py`` against FLUME (``Tests/SoilStart``,
       :ref:`sec:SoilStartPrep`): two days of rain on closed, flat cells;
       both stores of every cell equal the grids of the tool within 1e-5 mm.
       ``soil_start_quarters`` (2 ranks): rain, capacity and return time
       differ in the four quarters. ``soil_start_film``: uniform, with
       returned water left on the surface, counted in the lower store.
       ``soil_start_table``: the same with an evaporation that changes in time.
       ``soil_start_used``: a run started through ``soil_start.inputs``
       holds the grids at step 0. Labels ``regression`` and ``tools``, the
       ``_prep`` tests ``tools`` only; registered when the packages of
       ``tools/`` import.
   * - ``moisture_prep_uniform_prep``, ``moisture_prep_uniform``, ``moisture_prep_half_wet_prep``, ``moisture_prep_half_wet``, ``moisture_prep_half_wet_balance``
     - ``tools/prepare_moisture.py`` on a synthetic National Water Model
       land file (Lambert grid of 1 km on a sphere, float32 coordinates,
       ``SOIL_M`` packed by 0.01 in four layers; ``Tests/SoilMoisture``,
       :ref:`sec:SoilMoisturePrep`), onto 8 x 8 cells of 10 m in the same
       Lambert system: the deficit of every cell against the values written
       by hand. ``moisture_prep_uniform`` (3 ranks): 0.3 in every cell, and
       every value of every cell equal to ``infiltration_green_ampt_rain`` (4
       ranks) to the bit. ``moisture_prep_half_wet`` (2 ranks): deficit 0.053
       in the west half and 0.303 in the east half, standing 1 m higher;
       each cell's infiltrated depth against its own closed form (ponding at
       253.9 s and 1451.4 s; ``check_infiltration.py --deficit-map
       --loss-only``), within 2.4e-17 m; ``_balance``: the domain's water to
       round-off. Labels ``regression`` and ``tools``; registered when the
       packages of ``tools/`` and netCDF4 import; without MPI only the
       ``_prep`` tests run.
   * - ``hrrr_prep_hourly_prep``, ``hrrr_prep_hourly``, ``hrrr_prep_quarter_prep``, ``hrrr_prep_quarter``, ``hrrr_prep_members_prep``
     - ``tools/prepare_rain.py --hrrr`` on synthetic HRRR rain messages
       (GRIB2 template 4.8, APCP over one interval, HRRR's Lambert grid of
       3 km cells on a sphere; ``Tests/HrrrRain``, :ref:`sec:HrrrRain`),
       onto 24 x 16 cells of 2 m in EPSG:26911: every rain grid, its times
       and ``rain.inputs`` against the values written by hand.
       ``hrrr_prep_hourly`` (2 ranks): 36 mm in one hour, 36 mm/h;
       ``hrrr_prep_quarter`` (1 rank): 9 then 18 mm in two 15-minute
       intervals, 36 then 72 mm/h. On a closed, flat, dry domain every cell
       of every plotfile to 1200 s holds the rain fallen by its time
       (12 and 15 mm at the end; ``Tests/Rain/check_rain.py --uniform``),
       difference 0 m.
       ``hrrr_prep_members_prep``: three cycles, a folder each and
       ``members.csv`` as written by hand and as ``run_scenarios.py`` reads
       it. Labels ``regression`` and ``tools``; registered when the packages
       of ``tools/`` import; without MPI only the ``_prep`` tests run.
   * - ``aorc_prep_hourly_prep``, ``aorc_prep_hourly``, ``aorc_prep_two_hours_prep``, ``aorc_prep_two_hours``
     - ``tools/prepare_rain.py --aorc`` on a synthetic AORC Zarr store
       (``APCP_surface`` of 16-bit integers times 0.1, the hours labelled
       by their ends, 0.008333 degree cells; ``Tests/AorcRain``,
       :ref:`sec:AorcRain`) holding 99, 36, 72 and 5 mm in four hours,
       onto 24 x 16 cells of 2 m in EPSG:26911: every rain grid, its times
       and ``rain.inputs`` against the values written by hand (the hours
       before and after the run must not appear). ``aorc_prep_hourly``
       (2 ranks): 36 mm/h to 1200 s; ``aorc_prep_two_hours`` (1 rank):
       36 then 72 mm/h to 5400 s. On a closed, flat, dry domain every cell
       of every plotfile holds the rain fallen by its time
       (``Tests/Rain/check_rain.py --uniform``). Labels ``regression`` and
       ``tools``; registered when the packages of ``tools/`` import;
       without MPI only the ``_prep`` tests run.
   * - ``site_builder_prep``, ``site_builder``, ``site_builder_width_prep``, ``site_builder_width``, ``site_builder_gauge_prep``, ``site_builder_gauge``
     - ``tools/prepare_site.py`` on a synthetic river network (four
       reaches, two stored with their vertices running upstream), then
       ``tools/prepare_gauges.py`` on the sites file it writes and
       synthetic GEOGLOWS records, then FLUME on 3 ranks with the keys of
       both (``Tests/SiteBuilder``, :ref:`sec:SiteBuilder`): the two inflow
       crossings and the outflow crossing within 1 mm of their known
       places, 7200 and 3600 m\ :sup:`3` taken in, and 3 m\ :sup:`3`/s
       leaving through the east side once steady, within 0.5 %, with
       the volume stored then within 1 % of its regression value (the
       outflow slope sets it). The ``_width`` pair gives
       ``--outflow-width 60``, so FLUME reads the range the tool writes
       for the segment. The ``_gauge`` pair gives ``--gauges-source
       usgs``: the inflow of one river comes from a synthetic USGS gauge
       inside the domain, its discharge times the area ratio 0.9, with the
       same volumes, and the gauge gets a stage line. Labels
       ``regression`` and ``tools``; registered when the packages of
       ``tools/`` import.
   * - ``asset_levels_basin``, ``_np1_one_box``
     - A still basin raised by two bursts of rain and lowered by constant
       evaporation, so its surface is piecewise linear in time: the times
       three gauges go above and below their critical elevations (one
       crossed twice, one at the bed, one never reached) within
       :math:`10^{-9}` s of the closed form, the counts exactly, and the
       largest surface that of the gauge file (``Tests/AssetLevels``). The
       test fails with a crossing put at the end of its step.
   * - ``asset_levels_dry_film``
     - A film thinner than ``flume.dry_depth``, above one level and at
       another: neither gauge is ever above.
   * - ``asset_levels_restart_above``, ``_below``
     - The basin continued from a checkpoint while a gauge is above its
       level (on 2 ranks in one box, from 3 ranks in 4 boxes) and while it
       is below (on the same 3 ranks): ``asset_levels.txt`` byte for byte that of the run without a break.
   * - ``asset_levels_no_level_checkpoint``,
       ``asset_levels_level_checkpoint``, ``abort_asset_level_*``
     - A level that is not finite, has two values or is below the bed of
       its cell; a restart with another level, from a checkpoint without
       levels, or without the levels of the checkpoint (the two small runs
       write those checkpoints).

Checkpoint and restart
----------------------

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``restart_reference_np1``, ``_np2``, ``restart_boxes_8_np1``
     - A moving storm cell over a sloped bed with a bowl, second order,
       curve-number infiltration, an outflow segment, flood maps and two
       gauges: the run on 2 ranks, and on 1 rank in boxes of 8 cells, gives
       every value of every plotfile of the 1-rank run to the last bit.
   * - ``restart_first_order_reference``, ``restart_first_order_no_log``
     - A dam break with rain and Green-Ampt infiltration, first order:
       the plotfiles of the 2-rank run with the log, and of the 1-rank run
       in boxes of 8 cells without it, agree to the last bit.
   * - ``restart_np1_np1``, ``restart_np2_np2``
     - A run continued from a checkpoint on the same ranks and boxes gives
       the plotfiles to the last bit and the log and gauge files byte for
       byte; the first part logs past the checkpoint (the logs are cut
       back, and a line cut short at their end is removed), or stops at it
       (the checkpoint of the last step).
   * - ``restart_np1_np1_off_interval``
     - The same from the checkpoint of the first part's last step, 405, off
       the log interval: its log line is removed.
   * - ``restart_np1_np2``, ``restart_np2_np1_boxes_8``,
       ``restart_np2_np2_boxes_8``
     - The same on another rank count or other boxes: plotfiles and gauge
       files to the last bit, the log within :math:`10^{-14}` of the largest
       value of each column.
   * - ``restart_first_order_np2``
     - The same for Green-Ampt at first order.
   * - ``restart_maps_without_depths``
     - A checkpoint from which ``Tests/Restart/drop_checkpoint_key.py``
       removed the depths the maps were made with restarts with a note
       that takes them to be those of the inputs, and gives the plotfiles
       of the run without a break.
   * - ``restart_bad_checkpoints``, ``_write``
     - Set-up of the altered checkpoints below: a directory, then
       ``Tests/Restart/make_bad_checkpoints.py`` writes the copies.
   * - ``abort_restart_*``, ``abort_check_*``
     - Each check of the checkpoint keys, and a checkpoint that does not
       match the inputs: a plotfile, another grid, domain, bed, source
       list, set of periodic sides, water-balance columns, outflow or
       discharge segment or gauge cell, maps asked of a checkpoint without them, maps
       made with another ``flume.dry_depth`` or
       ``flume.flood_maps.arrival_depth``, and a log
       asked of a checkpoint without a balance. Copies of a checkpoint
       altered by ``Tests/Restart/make_bad_checkpoints.py``: another
       version, the other precision, a key given twice, a negative step, and a NaN in the state.

Input checks
------------

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``abort_*``
     - At least one test per check in :doc:`Inputs`: missing keys, wrong
       numbers of values, values out of range, unknown and unused keys,
       keys that need or exclude each other, fields that are not finite.
   * - ``abort_raster_*``
     - Each check of the raster reader, on files in ``Tests/Raster/bad``:
       among them a header value and a cell value in hexadecimal, and words
       of 200 characters, which the message cuts after 40.
   * - ``abort_rain_*``
     - Each check of the rain inputs and of the hyetograph reader, on files
       in ``Tests/Rain/bad``: among them a time and a rate in hexadecimal,
       and a word of 200 characters, which the message cuts after 40. Each
       message is matched whole, past the ``;`` it holds.
   * - ``abort_infiltration_*``
     - Each infiltration key: ranges, missing and excluded keys, a value
       with a file, the curve number without rain, and files with values
       out of range or NODATA cells.
   * - ``abort_interception_*``
     - The capacity: a value below 0 or not finite, two values, a value with
       a file, a canopy without rain, an empty or missing file name, and
       files with values below 0 or NODATA cells.
   * - ``abort_evaporation_*``
     - The rate: a value below 0 or not finite, two values, a rate with a
       table, the interpolation without a table or with an unknown name, and
       each check of the table reader, on files in ``Tests/Rain/bad``.
   * - ``abort_surge_*``
     - Each surge key: the number of values, ranges, values that are not
       finite, a table with a constant, the interpolation without a table
       or with an unknown name, the drag coefficient missing or without a
       wind, the densities without what they act on, a pressure head that
       the bed elevation does not resolve, and each check of the table
       reader, on files in ``Tests/Surge/bad``. For the grids: each key with
       the keys it replaces, the drag coefficient missing, an empty or
       missing index, an entry with the wrong number of grids, times that do
       not increase, a missing grid, a wind beyond -200 m/s in y and beyond
       200 m/s in x, a pressure in hPa (below the range) and one above
       it, a NODATA value that a cell reads in a pressure and in a wind
       grid, a grid that
       does not hold the domain, and a head the bed does not resolve, on
       files in ``Tests/Surge/grids/bad``.
   * - ``abort_drains_*``
     - Each drain key: names, missing keys, ranges, a location outside the
       domain, an unknown key, a key of a name not listed, two inlets in one
       cell and an inlet in a building cell; an unknown type, a key of the
       other type, a location with a file or neither; a list file that is
       missing, a directory, empty, or holds a line with another number of
       items, a word (also one of 200 characters, cut after 40), a
       hexadecimal or an infinite number, or a point
       outside the domain; inlets of a list whose areas exceed their cell,
       in the cell of another name (also at UTM coordinates, in double and
       single precision), or in a building cell; a coefficient so small
       that the rate of the cell is 0 (double precision).
   * - ``abort_pumps_*``
     - Each pump key: names (also one that ends in ``_return``), a missing
       intake, a missing rate, a rate and a file together, a rate below 0,
       a file without an outlet, the count of values, values not finite or
       outside the domain, one switch level without the other, an off
       level at or above the on level or below the bed of the intake
       cell (also by the last digit of the build's precision), the intake and the outlet in one
       cell or in a building cell, a curve file that is missing, has a
       discharge below 0 or one that rises, or a level difference given
       twice, or is empty, an unknown key, a key of a name not listed and
       a pump key without ``flume.pumps.names``; a dry domain with a pump
       and ``flume.max_step`` alone.
   * - ``abort_culverts_*``
     - Each culvert key: names (also one given twice and one that ends in
       ``_end1`` or ``_end2``), each of the six keys missing, the count of values,
       values not finite or outside the domain, a width or a height at or
       below 0, a coefficient of 0, below 0 or above 1, the two ends in one cell,
       an end in a building cell, an invert below the bed of either end
       cell, an unknown key, a key of a name not listed and a culvert key
       without ``flume.culverts.names``.
   * - ``abort_weirs_*``
     - Each weir key: names (also one that ends in ``_lo`` or ``_hi``), a
       missing start, end, crest or coefficient, the count of values,
       values not finite or outside the domain, the two ends at one point
       or sharing neither x nor y, a coefficient of 0, below 0 or above
       1.5; a weir on the edge of the domain, one midway between two
       grid lines, one that holds no cell face, two weirs on one face, two
       weirs with one cell between them, a building cell on either side, a
       crest below the bed, weirs with a gradient of the air pressure or
       with air-pressure grids; ``crest`` and ``crest_file`` together, an
       ``interpolation`` that is not ``step`` or ``linear``, given twice or
       without ``crest_file``, a crest table that is missing, whose times
       do not increase or with an entry below the bed; an
       unknown key, a key of a name not listed and a weir key without
       ``flume.weirs.names``.
   * - ``abort_bridges_*``
     - Each bridge key: names (also one given twice and one that ends in
       ``_lo`` or ``_hi``), each of the six keys missing, values not finite
       or outside the domain, the two ends at one point or sharing neither
       x nor y, a high chord below the low chord, a coefficient of 0 or
       above its bound; a bridge on the edge of the domain, one midway
       between two grid lines, one that holds no cell face, two bridges on
       one face, two bridges with one cell between them, a bridge and a
       weir on one face, crossing or side by side, a building cell beside
       it, a low chord at the bed, bridges with a gradient of the air
       pressure, a surge file whose pressure varies or air-pressure grids;
       an unknown key, a key of a name
       not listed and a bridge key without ``flume.bridges.names``.
   * - ``abort_channels_*``
     - Each channel key: names (also one given twice and one that ends in
       ``_inflow``, ``_outflow`` or ``_storage``), the file, Manning
       coefficient and outlet missing, a Manning coefficient of 0 or above
       1, an inflow below 0 or above 1e6 m\ :sup:`3`/s (also in a file),
       both inflow keys, an interpolation other than ``step`` or
       ``linear`` or without a file, an inflow depth of 0, above 1e3 m or
       without an inflow, an unknown outlet, an outlet level without
       ``level``, missing with it or beyond 1e5 m, channels with a dam
       break, a wave, a sloping or curved initial surface or an initial
       velocity, cells that are not square; a file of one row, a row outside
       the domain or on a cell edge, a width of the cell size, rows not
       beside each other, a cell used twice, a channel bed above the bank,
       two channels in one cell, a building cell, a weir or a bridge across
       the channel, channels with an air pressure that varies, and a
       restart with the channel on other cells (``_restart_moved``) or with a
       row of another width or bed (``_restart_widened``, ``_lowered``).
   * - ``abort_inflow_source_*``
     - Each inflow key: names (also two that differ only in case), missing
       keys, the count of values, a point and a line together,
       values not finite or outside the domain, a line of one point, the
       interpolation, the file, an unknown key, a key of a name not listed,
       a point or a line in a building cell, and a dry domain fed by an
       inflow of no discharge with no stop time.
   * - ``abort_log_*``, ``abort_flood_maps_*``, ``abort_arrival_depth_*``,
       ``abort_gauge_*``, ``abort_gauges_*``
     - Each check of the log, map and gauge keys: ranges, a non-finite
       arrival depth or one below the dry depth, keys that need another,
       gauge names (also two that differ only in case), missing and
       unlisted locations, and points outside the domain.
   * - ``abort_inflow_*``
     - Each key of a discharge segment (a missing or empty file, two
       values, a file or an interpolation with a wall or outflow segment,
       an unknown interpolation), each
       check of the hydrograph reader on the files of ``Tests/Rain/bad``, a
       dry domain without a stop time and with no more inflow, and a
       restart whose segment covers other faces.
   * - ``abort_normal_depth_*``
     - Each key of a normal-depth segment (no slope, a slope of 0, below 0,
       above 1 or not finite, two values, a slope with each other type
       (``abort_normal_depth_slope_with_*``), no
       Manning friction, a boundary cell with a coefficient of 0, a file or
       a level, one cell across the side at second order), and a dry domain
       without a stop time.
   * - ``abort_rating_curve_*``
     - Each key of a rating-curve segment (no file, a file that cannot be
       opened, a level or an interpolation, one cell across the
       side at second order), each check of the curve on the files of
       ``Tests/RatingCurve/bad``, a level that rises above the last
       elevation during the run, on the curve and at the critical point,
       and a restart whose segment covers other faces.
   * - ``abort_stage_*``
     - Each key of a stage segment (no level and no file, both, two
       values, a level that is not finite or beyond 1e5 m in size (as a value and in a
       file), one cell across the side at second order, a level with each other type,
       an interpolation with a level or with a wall, an unknown
       interpolation, a file with an outflow segment, an empty file name,
       a periodic side), five checks of the reader on files of
       ``Tests/Rain/bad``, and a dry domain under a level below the bed, or
       above it by less than ``flume.dry_depth``, without a stop time.
   * - ``abort_rain_gridded_*``, ``abort_rain_cell_*``
     - Each check of the index reader and the grids (files in
       ``Tests/RainField/bad``; among them a time in hexadecimal and one of
       200 characters), each cell key, cell keys with another type,
       and a step that needs more than :math:`10^4` sub-intervals.

Not repeated at second order: the closed forms of one first-order step, the
lower bound of ``dam_break_dry_x_no_tolerance``, and the draining columns at
CFL 0.8 and 1, which are above the 0.5 that ``flume.order = 2`` allows.

ERF built with FLUME
--------------------

Registered only with ``FLUME_WITH_ERF=ON`` (``Tests/ERF``, ``Tests/ERFRain``,
``Tests/ERFReplay``, ``Tests/ERFSurge``, ``Tests/ERFStorm``,
``Tests/ERFStormTown``, ``Tests/ERFTerrain``). FLUME runs as
ERF's flood engine (:ref:`sec:InsideERF`).

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``erf_flume_plane``
     - ``erf_exec`` with FLUME as its flood engine on the flood grid of
       ``max_dt_plane``
       (ERF's 32 x 4 columns refined by 2), ``erf.fixed_dt = 0.25``, 2 ranks.
       Every flood plotfile (every cell, time and step), the water balance
       and the two gauge files are those of the stand-alone run, to the last
       bit (``max_dt_plane``). Then ``erf.restart`` from ERF's checkpoint of step 300 writes
       the same files again, and cuts the logs back to that step. The
       ``flood_*`` fields of ERF's plotfile are the means of FLUME's cells
       over each column, within 4 machine epsilons.
   * - ``erf_flume_plane_substeps``
     - The same flood with ``erf.fixed_dt = 3`` and no cap on FLUME's step:
       FLUME takes its CFL steps (more than one in each ERF step), lands on
       the end of each ERF step, and the water balance closes to round-off.
   * - ``erf_flume_plane_short_steps``
     - No cap on FLUME's step and ``erf.fixed_dt = 0.25``, shorter than
       FLUME's own step (1.4 s or more): each ERF step is one FLUME step, and the
       plotfiles, water balance and gauges are those of ``max_dt_plane``, to
       the last bit. 2 ranks.
   * - ``erf_flume_plane_step_2.5``, ``_3.0``, ``_3.75``, ``_15``
     - No cap on FLUME's step, ERF's step 2.5, 3, 3.75 and 15 s to 150 s, 4
       ranks: each flood plotfile is at ERF's time, after more FLUME steps
       than ERF steps, and the water balance closes to round-off.
   * - ``flood_plane_dt_05``, ``flood_plane_dt_0125``, ``flood_plane_own_steps``
     - The stand-alone plane with every step 0.5 s, every step 0.125 s, and
       FLUME's own steps (74 to 150 s), 4 ranks: references of
       ``erf_flume_plane_step_lengths``.
   * - ``erf_flume_plane_step_lengths``
     - At 150 s, the depth and discharge of each ``erf_flume_plane_step_*``
       run against the time-converged flood :math:`2F_{0.125} - F_{0.25}`
       (Richardson extrapolation of ``flood_plane_dt_0125`` and
       ``max_dt_plane``). The time error is first order:
       :math:`|F_{0.5} - F_{0.25}| / |F_{0.25} - F_{0.125}|` is 2
       :math:`\pm` 0.1 (L1; measured 1.9981 for depth, 2.0087 for
       discharge). No run inside ERF is further from the time-converged
       flood than the run with FLUME's own steps, within 2 %, and each
       differs from that run by at most half of its time error (L1 and
       largest value). The 2 % margin is observed, not proven: before
       ``flume.bc.extrapolate_bed``, the stand-alone run with every step
       capped at 2 s was 1.0103 times further than FLUME's own steps in the
       largest depth difference (0.889 times now). Measured, depth L1 as
       ``check_step_lengths.py`` scales it: own steps 1.93 :math:`\times`
       10\ :sup:`-3`; ERF steps of 2.5, 3, 3.75 and 15 s 1.63, 1.71, 1.73
       and 1.89 :math:`\times` 10\ :sup:`-3`.
   * - ``erf_flume_plane_substeps_restart``
     - ``erf_flume_plane_step_3.0`` with a checkpoint at ERF step 17, after
       25 FLUME steps (the step in the checkpoint, and the step FLUME reports
       on restart): the plotfiles and logs are those of the
       run without it, to the last bit, and so are they after ``erf.restart``
       from ``chk00017``. 4 ranks.
   * - ``erf_flume_plane_ranks_restart``
     - ``erf_flume_plane_substeps_restart``, but ``erf.restart`` from
       ``chk00017`` on 3 ranks instead of 4 (the same 4 boxes, one rank
       with two). The flood plotfiles and gauge files are those of
       ``erf_flume_plane_step_3.0`` to the last bit. The sums of
       ``water_balance.txt`` are taken over the ranks in another order
       after the restart: the same steps and times, each value within
       10\ :sup:`-14` of its column's largest, the residual within
       10\ :sup:`-14` of the largest volume (measured 2.2 :math:`\times`
       10\ :sup:`-16`). The restart's output must report 3 MPI processes.
   * - ``erf_flume_start_without_flood``
     - ERF runs 37 steps of 2 s with ``erf.flood.enable = false`` and
       writes ``chk00037`` at 74 s, without FLUME state, then continues
       from it with the flood on to ``max_step = 75``, FLUME starting from
       a flat surface at 0.5 m. FLUME writes its summary at ERF's step 75;
       the water balance and gauges start at 74 s, at step 0; and the 112
       cells wet at the start (centres beyond x = 50 m on the bed falling
       1 cm per metre from 1 m) have arrival time 74 s, no other cell an
       earlier one. 4 ranks.
   * - ``abort_erf_flume_checkpoint_title``
     - FLUME reads the step of a restart from ERF's checkpoint ``Header``.
       ERF skips its title line, so a copy of that ``chk00037`` with
       another title (``erf_flume_retitle_checkpoint``) restarts in ERF,
       and FLUME stops with the message that names the header.
   * - ``abort_erf_flume_checkpoint_step``
     - ERF reads the component counts of its ``Header`` with ``>>``, which
       skips blank lines. A copy of the ``chk00017`` of
       ``erf_flume_plane_substeps_restart``, which holds the flood state,
       with a blank line after the second line (``erf_flume_blank_line_checkpoint``) restarts in ERF
       at step 17, while FLUME reads another number as the step: FLUME stops
       with the message that names both steps.
   * - ``flood_plane_ramp``, ``erf_flume_plane_ramp``
     - Rain from a hyetograph, linear between its entries, that falls from
       50 mm/h to 0 between 75.1 s and 75.2 s, inside one ERF step of 2 s
       and one FLUME step of 0.25 s. ERF with 8 FLUME steps per ERF step
       gives the flood plotfiles and logs of the stand-alone run with steps
       of 0.25 s, byte for byte.
   * - ``erf_flume_plane_stop_time``
     - ERF ends on ``stop_time = 52.2`` after 174 steps of 0.3 s, which sum
       to 1.4 :math:`\times` 10\ :sup:`-13` s less, with ``flume.max_dt``
       10\ :sup:`-8` s below ERF's step. FLUME takes one step in each ERF
       step and writes its summary after the 174th.
   * - ``abort_erf_flume_host_*``
     - Each of the 12 keys that ERF sets (:ref:`sec:InsideERF`) stops
       ``erf_exec`` with the message that names ERF's key.
   * - ``erf_flume_rain_cells``
     - ``flume.rain.type = microphysics`` (``Tests/ERFRain``): Kessler rain
       from ERF on 16 x 16 columns, each over 2 x 2 flood cells, 2 ranks.
       No water moves (``flume.dry_depth = 1``) and FLUME takes two steps
       in each ERF step. After 60 and 120 ERF steps every flood cell holds
       the accumulated precipitation of its column (ERF's
       ``precip_total_accum``) divided by 1000, within
       10\ :sup:`-12` of the largest; the precipitation varies 3.3-fold
       over the columns.
   * - ``erf_flume_rain_volume``
     - The same rain on a dam break of 0.1 m over a flat periodic bed: the
       water moves. The rain of the water balance is the precipitation
       ERF accumulated over the grid, within the rain each cell may still
       hold in its rounding carry (3.7 :math:`\times` 10\ :sup:`-13`
       m\ :sup:`3` of 0.63 m\ :sup:`3`). Then ``erf.restart`` from the
       checkpoint of step 60 writes the same flood plotfile of step 120 and
       water balance, to the last bit.
   * - ``erf_flume_rain_frozen``
     - WDM6 snow and graupel from ERF over ground below freezing, 2 ranks:
       every flood cell holds its column's precipitation, liquid and frozen,
       divided by 1000, and the frozen part is at least a fifth of the total
       (all of it here).
   * - ``abort_erf_flume_rain_no_moisture``
     - ``flume.rain.type = microphysics`` with no moisture model: ERF stops
       at the start with its message.
   * - ``abort_erf_flume_rain_rate``
     - ``flume.rain.rate`` with ``microphysics`` inside ERF stops the run
       with the message that names the key.
   * - ``erf_flume_rain_replay``
     - ``flume.rain.replay_file`` (``Tests/ERFReplay``): the dam break of
       ``erf_flume_rain_volume`` on 4 ranks, ``erf.fixed_dt = 0.25``, one
       FLUME step per ERF step, 120 steps. The index holds 119 grids of
       rain, closes at 30 s, and its grids hold the rain of the water
       balance. The stand-alone run that reads it back (16 boxes on 4
       ranks) gives every depth of the coupled flood at 15 s and 30 s to
       64 eps (h + R), with R the largest rain of a cell (largest
       difference 0.008 of the bound), and the same rain to
       1.6 :math:`\times` 10\ :sup:`-16` of it. Run on to 60 s, it adds no
       rain after 30 s while the water moves. ``erf.restart`` from step 60
       writes the same index and grids, to the byte; the restart without
       the index, with the index cut back to 7.5 s, or from a checkpoint
       without what the writer holds back, stops.
   * - ``erf_flume_rain_replay_late``
     - The same coupled rain, with the flood started at 15 s: ERF runs 60
       steps with ``erf.flood.enable = false``, then restarts from
       ``chk00060`` with the flood on, to 30 s. The index starts with the
       grid of no rain at 0 s, then 60 grids from 15 s, and holds the rain
       of the water balance. The replay from 0 s gives every depth at
       22.5 s and 30 s to 64 eps (h + R) (largest difference 0.006 of the
       bound) and the coupled rain to the bit.
   * - ``abort_erf_flume_rain_replay_directory``,
       ``abort_erf_flume_rain_replay_hash``
     - ``flume.rain.replay_file`` that does not end in a file name, or
       whose name holds a ``#``, stops the run.
   * - ``erf_flume_surge_wind``
     - ``flume.surge.erf_wind`` (``Tests/ERFSurge``): a uniform wind of
       (6, -8) m/s in ERF, 5 m above its ground at 3 m, over the periodic
       channel of ``Tests/Surge``, 2 ranks, 20000 ERF steps of 2 s. ERF's
       log line gives the factor ln(10 / 0.0002) / ln(5 / 0.0002) =
       1.068447954, and at 40000 s the discharge of every cell is the
       steady one of Manning friction under that wind at 10 m, to
       10\ :sup:`-6` of it (off by 1.8 :math:`\times` 10\ :sup:`-8`, the
       drift of ERF's wind).
   * - ``erf_flume_surge_wind_replay``
     - ``flume.surge.wind_replay_file``: the dam break of
       ``erf_flume_rain_volume`` without rain under the outflow of ERF's
       cold bubble, 4 ranks, 120 steps of 0.25 s. The index holds 120
       pairs of grids and closes at 30 s; the wind varies by 0.39 m/s over
       the cells and 0.065 m/s in time. The stand-alone run of
       ``Tests/ERFReplay/inputs_replay`` with ``flume.surge.wind_grids``
       gives the coupled flood at 15 s and 30 s to the bit.
       ``erf.restart`` from step 60 writes the same index and grids, to
       the byte, and the flood at 30 s of the first run, to the bit; the
       restart without the index, with the index cut short,
       or from a checkpoint without the state of the index, stops.
   * - ``erf_flume_surge_pressure``
     - ``flume.surge.erf_pressure`` and ``.pressure_replay_file``: the flood
       of ``erf_flume_surge_wind_replay`` under ERF's air pressure instead
       of its wind, with a radial hill 40 m high under ERF
       (``StaticFittedMesh``): the ground of the columns varies by 33 m and
       the pressure at the datum by 47 to 133 Pa over the cells. Line
       :math:`n` of the index is ERF's ``surf_pres`` of the 2D plotfile of
       step :math:`n` plus 1.225 :math:`\times` 9.81 times ``z_surf``,
       interpolated bilinearly (ratio 2, wrapped across the periodic
       sides), to 10\ :sup:`-12` of itself, at steps 20 to 120; the lines
       before and after differ by up to 21 to 101 Pa. The replay with
       ``flume.surge.pressure_grids`` gives the coupled flood at 15 s and
       30 s to the bit (the pressure drives a discharge in y of up to
       1.5 :math:`\times` 10\ :sup:`-4` m\ :sup:`2`/s, 0 without it);
       ``erf.restart`` from step 60 writes the same index and grids, to the
       byte, and the restart without the index, with the index cut short, or
       from a checkpoint without its state, stops.
   * - ``erf_flume_surge_pressure_patch``
     - The same atmosphere with a refined patch on level 1 (x 400 to 1200 m,
       y 500 to 1300 m), the flood grid on it, not periodic, and air of
       1.1 kg/m\ :sup:`3` (``flume.surge.air_density``): line
       :math:`2n` is level 1 of the 2D plotfile of step :math:`n`, with the
       columns at the patch's edges held beyond them, to 10\ :sup:`-12` of
       itself (wrapped instead, 2 :math:`\times` 10\ :sup:`-4`).
   * - ``erf_flume_surge_pressure_note``
     - The flood grid on level 0 under that patch
       (``erf.flood.anchor_level = 0``): FLUME's note that ERF hands over
       the pressure of level 0 before level 1 averages down onto it.
   * - ``abort_erf_flume_surge_*``, ``abort_surge_erf_wind_standalone``,
       ``abort_surge_erf_pressure_standalone``
     - ``flume.surge.erf_wind`` other than 0 or 1, or with
       ``flume.surge.wind``, ``.file``, ``.wind_grids`` or
       ``.interpolation``; ``flume.surge.drag_coefficient`` missing;
       ``flume.surge.roughness_length`` missing, 0, 10, above a tenth of the
       height of the centre of ERF's lowest cell, or without ``erf_wind``;
       ``flume.surge.wind_replay_file`` without ``erf_wind``, empty, not
       ending in a file name, with a ``#``, or the same as
       ``flume.rain.replay_file``; a wind above 200 m/s at 10 m; terrain that
       moves; and ``erf_wind`` in a stand-alone run. ``flume.surge.erf_pressure``
       other than 0 or 1, or with ``.pressure_gradient``, ``.file`` or
       ``.pressure_grids``; ``flume.surge.pressure_replay_file`` without
       ``erf_pressure``, empty, the same as ``flume.rain.replay_file`` or
       ``flume.surge.wind_replay_file``, or with the directory and stem of
       either; a pressure at the datum of
       70055.36 Pa (ERF's equation of state for 0.9 kg/m\ :sup:`3` at 300
       K, brought 5 m down to the ground and 3 m to the datum), below 80000 Pa; with a weir or a bridge;
       terrain that moves; and ``erf_pressure`` in a stand-alone run: each
       stops with the message that names the key.
   * - ``erf_flume_storm_catchment``, ``erf_flume_storm``
     - The coupled example (``Tests/ERFStorm``, :ref:`sec:CoupledExample`):
       a convective cell from ERF's Kessler microphysics over a catchment
       of 320 km\ :sup:`2`, 960 ERF steps of 5 s on 4 ranks, one FLUME step
       each. ERF's rain on the catchment, at each of the 17 plt2d
       plotfiles, is that of the hyetograph made from the rain FLUME wrote,
       to 10\ :sup:`-12` of the total. The stand-alone replay (8 h) gives
       the coupled flood at 40 and 80 min to 64 eps (h + R). The hyetograph
       run (8 h) closes its water balance (factor 256: every cell wet at
       once, all rain infiltrated from about 18 to 36 min) and rains the
       hyetograph's depth at every step. The replay's outlet peak is at
       least 3 times the hyetograph run's and at least 1 h earlier (86.0
       against 16.4 m\ :sup:`3`/s, 2.9 h, in one run). The fixture writes
       the rasters.
   * - ``erf_flume_town_setup``, ``erf_flume_town``
     - The town example (``Tests/ERFStormTown``, :ref:`sec:TownExample`):
       the storm's rain over the 1 km square and 1200 s of most rain in its
       town, 100 buildings, ERF on 10 m cells with immersed forcing
       (anelastic, 1600 steps of 0.75 s on 4 ranks), FLUME on 2.5 m cells,
       three steps in each ERF step. The coupled rain is that of the storm's
       grids over the square at every line, to 10\ :sup:`-12` of the total.
       ERF's solid columns are FLUME's building columns, heights within
       5 m (0.0035 m in one run); the speed in solid cells away from the air
       is below 0.05 of the domain's largest speed. FLUME alone gives the
       coupled flood to the bit; the run without buildings closes its
       balance and floods differently. Water balances with factor 1024
       (equal rain on 100 x 100 flood cells per storm cell). The setup
       picks the square from ``erf_flume_storm``'s rain (a fixture).
   * - ``erf_flume_terrain_twist``, ``erf_flume_terrain_patch``
     - The bed from ERF's terrain (``flume.bed.erf_terrain = 1``,
       ``Tests/ERFTerrain``) over the bilinear table
       z = 1 - 0.01 x + 0.005 y + 0.0005 xy: every flood cell's bed is the
       surface at its centre moved 1e-3 m in x and y (ERF reads the table
       that far past each node), to 10\ :sup:`-12` m (3.3e-16 m in one
       run). On level 0 refined by 2, 2 ranks, with the column means of
       ERF's plotfile; and on a level-1 patch from (8, 2) m refined by 3,
       4 ranks.
   * - ``erf_flume_terrain_flat``
     - ``erf.terrain_type = None``: the bed is 0 exactly, and FLUME
       reports taking it from ERF.
   * - ``erf_terrain_plane_standalone``, ``erf_flume_terrain_plane``
     - The rain on the plane of ``erf_flume_plane``, the bed from ERF's
       terrain-fitted mesh over the plane's table: bed, depth and
       discharges of every flood plotfile those of the stand-alone run with
       the plane 1e-5 m lower, to 10\ :sup:`-12` m and 10\ :sup:`-14`
       (1e-16 in one run); column means; ``erf.restart`` from step 300
       gives the first run's files to the bit (the fixture is the
       stand-alone run).
   * - ``erf_terrain_tables``
     - The tables in ``Tests/ERFTerrain`` are those ``make_tables.py``
       writes.
   * - ``abort_bed_erf_terrain_standalone``,
       ``abort_erf_flume_bed_erf_terrain_*``
     - ``flume.bed.erf_terrain`` other than 0 or 1; ``1`` in a stand-alone run, with
       ``flume.bed.elevation``, ``.slope``, ``.continue_slope``,
       ``.bowl_depth``, ``.file`` or ``.noise``, or with
       ``erf.terrain_type = MovingFittedMesh`` or ``ImmersedForcing``: each stops with the message
       that names the key.

EPA SWMM built with FLUME
-------------------------

Registered with ``-DFLUME_WITH_SWMM=ON`` only, label ``swmm``. Files in
``Tests/SWMM``: one circular pipe (D = 0.3 m, L = 100 m, n = 0.013, drop
1 m) from a junction to a free outfall, kinematic-wave routing, 5 s steps,
one hour. The inflow into the junction is more than the pipe carries, so
the junction overflows.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``swmm_toolkit``
     - Inflow 0.2 m\ :sup:`3`/s (2.07 times the full-pipe flow). The inflow
       set through the SWMM toolkit before every step
       (``swmm_setValue(swmm_NODE_LATFLOW)``) gives, at all 720 steps, the
       time, pipe flow, node overflow and node inflow of the same inflow
       given in the network file's ``[INFLOWS]``, to the bit. CMS units and
       5 s steps. The full-pipe flow against Manning's formula in SWMM's
       units and constants, 0.0967192447765544 m\ :sup:`3`/s, to 1e-12, and
       its gap to the SI form (1.6616e-4) to 1e-8. At the last step the
       pipe carries the full-pipe flow and the junction overflows the rest,
       to 1e-12. The toolkit inflow stays set until set again, so the test
       does not tell one call from a call before every step.
   * - ``swmm_toolkit_near_full``
     - The same with 0.1 m\ :sup:`3`/s (1.034 times the full-pipe flow).
       Here SWMM's kinematic wave lets the pipe carry
       0.4 Q\ :sub:`full` + 0.6 Q while the junction overflows
       Q - Q\ :sub:`full`, so flow plus overflow exceed the inflow by
       1.968e-3 m\ :sup:`3`/s. Both are pinned to 1e-12, as SWMM 5.2.4 gives
       them (``Tests/SWMM/README.md``).

Drainage network
----------------

Registered with ``-DFLUME_WITH_SWMM=ON`` only, labels ``swmm`` and
``regression`` or ``abort``. Decks in ``Tests/Sewer``, checked by
``check_sewer.py`` (``Tests/Sewer/README.md``). ``inputs_surcharge``: a
closed basin of 32 x 32 cells of 1 m, still water 1 m deep, one inlet into
junction J1 of ``pipe.inp`` (the pipe of ``Tests/SWMM``), 1800 s; the inlet
takes about 2.8 times the full-pipe flow, and J1's overflow returns to its
cell. ``inputs_tree``: the same basin with water 0.5 m deep over
``tree.inp``, two inlets into J1, whose water overflows at J2, a node not
on the surface; three inlets of a list file into J3, whose overflow
returns; one inlet with no node; 600 s. ``inputs_head_lake`` and
``inputs_head_geyser``: the basin with ``flume.sewer.exchange = head``; a
manhole of junction J1 is an orifice M1 (``BOTTOM``, ``Qcoeff`` 0.167,
``CIRCULAR`` 0.5 m) into an outfall J1T at the rim, in J1's cell.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Tests
     - What is checked
   * - ``sewer_surcharge``
     - The basin loses :math:`Q_\mathrm{full} + \Delta T \, dc/dt` over
       four windows from 600 s, to 1e-5 of :math:`Q_\mathrm{full}` (the run
       is within 1.3e-6; the lag term is 7.8e-4), with
       :math:`Q_\mathrm{full}` = 0.0967192447765544 m\ :sup:`3`/s from
       Manning's formula in SWMM's constants. The volumes the run prints
       against ``drained`` and ``sewer_return`` (to the 10 digits printed)
       and against SWMM's report, External Inflow and Flooding Loss (to its
       1 m\ :sup:`3`). Proven by mutants: the overflow not returned, the
       inflow over 2 :math:`\Delta T` (late), the given volume not booked.
   * - ``sewer_surcharge_boxes_8_np4``, ``sewer_tree_boxes_8_np4``
     - 4 ranks in boxes of 8: every plotfile that of the 1-rank run to the
       last bit. The second fails when the sum of the inlet cells to the I/O
       rank is left out.
   * - ``sewer_restart_np1_np3``
     - Continued on 3 ranks from the checkpoint of step 8000 of a 1-rank
       run: SWMM is replayed from its start, and the plotfiles are those of
       ``sewer_surcharge`` to the last bit. It fails when the replay leaves
       out the last SWMM step.
   * - ``sewer_tree``
     - The volumes the run prints against the water balance and SWMM's
       report, with water lost at J2 and ``drained`` above the water of the
       coupled inlets. No unused key with ``amrex.parmparse.verbose = 1``.
       Fails when the overflow of J2 is not counted.
   * - ``sewer_tree_dynwave``
     - The network of ``tree.inp`` by dynamic wave with a variable step
       (0.5 to 5 s, under a routing step of 5 s): SWMM is never given more
       water than the inlets of a node took (the largest volume given ahead,
       which the run prints, is 0 to rounding), and the volumes match the
       water balance. Fails when the inflow is the water waiting over the
       last SWMM step in place of the routing step.
   * - ``sewer_tree_slope_all``, ``sewer_tree_slope_dry_boxes``
     - The network of ``tree.inp`` on a bed rising to the north, so J3's
       cell and its boxes start dry and J3's overflow wets them, in boxes of
       4 with ``flume.skip_dry_cells`` 0 and 1: every plotfile and the water
       balance log are the same byte for byte, and the second run leaves dry
       boxes out. Fails when the dry boxes are marked only in the first
       stage, so the boxes the overflow wets stay left out.
   * - ``sewer_tree_restart_summary_np2``
     - Continued on 2 ranks from the checkpoint of step 2000 of
       ``sewer_tree`` to the end: the volumes the run prints, with those the
       checkpoint keeps, match the water balance and SWMM's report. Fails
       when the volume lost at J2 is not restored.
   * - ``sewer_surcharge_exchange_overflow``
     - ``flume.sewer.exchange = overflow`` given: every plotfile that of
       ``sewer_surcharge`` (the default) to the last bit.
   * - ``sewer_head_lake``
     - A lake 0.5 m deep at rest over a full network (``head_lake.inp``,
       outfall O1 at the bed with stage 0.5 m, 1200 s): every level and head within
       5e-4 m of 0.5 m (the run: 7e-5 m), at most 0.05 m\ :sup:`3` taken by
       the inlet or moved through the outfalls (the run: 0.016), the volumes
       the run prints against the water balance and the log
       ``sewer_exchange.txt``. No unused key with
       ``amrex.parmparse.verbose = 1``. Fails when the inlet is not limited
       by the head or the limit is lowered by 0.05 m, or when J1 and J1T,
       in one cell, write their depth one after the other.
   * - ``sewer_head_geyser``
     - SWMM's own inflow into J1 rises to 0.3 m\ :sup:`3`/s, its pipe is
       too small, and J1 empties onto its cell through M1 (600 s). The flow
       of J1T follows :math:`C_i A_M \sqrt{2 g \Delta H}` with SWMM's
       :math:`g` to 1 % over the steps where :math:`\Delta H > 0.6 D_M`
       (the run: 0.59 % over 296 steps); more than 10 m\ :sup:`3` reaches
       the cell; once J1's head stays 0.01 m above the inlet cell, the inlet
       takes nothing after one more SWMM step; the volumes against the water
       balance and the log. Fails when the outfall stage is not set, the sign
       of the link flow is turned, the inlet is not limited or its limit is
       lowered by 0.05 m, or J1 and J1T write their depth one after the
       other.
   * - ``sewer_head_geyser_boxes_8_np4``
     - 4 ranks in boxes of 8, with J1 and J1T in one cell: every plotfile
       that of ``sewer_head_geyser`` to the last bit.
   * - ``sewer_head_geyser_flood_np2``
     - ``head_geyser_flood.inp`` (``SurDepth`` 1 m), 2 ranks: J1 also
       overflows, and its overflow and the flow of J1T reach one cell
       together. The checks of ``sewer_head_geyser``, with more than
       1 m\ :sup:`3` returned by overflow.
   * - ``sewer_head_restart_np1_np3``, ``sewer_head_restart_log``,
       ``sewer_head_restart_summary_np2``
     - Continued from the checkpoint of step 2000 of ``sewer_head_geyser``:
       on 3 ranks, the plotfiles are those of the 1-rank run to the last
       bit, and the log ``sewer_exchange.txt`` is the same byte for byte; on
       2 ranks to the end, the volumes the run prints are the same to the
       digits printed. They fail when the checkpoint leaves out the outfall
       flows, the inlet limits or the net outfall volume, or the restart
       does not drop the log lines after the checkpoint.
   * - ``sewer_head_no_inlet``
     - The junction of ``sewer_head_geyser`` with no inlet
       (``inputs_head_no_inlet``): the outfall J1T alone couples the
       network, and the run lists it. The orifice law of
       ``sewer_head_geyser`` (the run: 0.60 % over 296 steps), nothing taken
       into the network and nothing drained, the volumes against the water
       balance and the log. No unused key with
       ``amrex.parmparse.verbose = 1``. Fails when the outfall flows are
       dropped for a network with no coupled inlet.
   * - ``sewer_head_no_inlet_restart_np1_np3``,
       ``sewer_head_no_inlet_restart_summary_np2``
     - Continued from the checkpoint of step 2000 of
       ``sewer_head_no_inlet``: on 3 ranks the plotfiles are those of the
       1-rank run to the last bit; on 2 ranks to the end the volumes the run
       prints are the same to the digits printed. They fail when the replay
       sets the outfall stages only for a network with coupled inlets, which
       the restart tests of ``sewer_head_geyser`` do not see.
   * - ``sewer_head_inlet_no_node``
     - That deck with an inlet that names no node: it drains its cell
       (69.58 m\ :sup:`3`), and the water leaves the model; no inlet cell is
       coupled, and the checks of ``sewer_head_no_inlet`` hold, the unused
       keys included. Fails as ``sewer_head_no_inlet``.
   * - ``sewer_surcharge_outfall_listed``
     - ``sewer_surcharge`` with the outfall O1 in the nodes file
       (``nodes_pipe_outfall.txt``): with ``overflow`` the run names O1 as
       not coupled, and every plotfile is that of ``sewer_surcharge`` to the
       last bit (SWMM gives an outfall no overflow, so the plotfiles hold by
       SWMM's design; the line printed is what the test adds).
   * - ``sewer_surcharge_inlet_into_outfall``
     - The same with the inlet into O1, 2000 steps: the run does not name
       O1 as not coupled, and the water balance closes.
   * - ``sewer_head_drain``
     - A lake 0.05 m deep over an empty network (``head_drain.inp``:
       ``Qcoeff`` 0.6, opening 1 m, SWMM step 5 s) drains through M1:
       more than 1 m\ :sup:`3` goes into the network through J1T. The
       outfall asks its cell for more than it holds, so the rest waits for
       the next steps; the volume waiting is in the balance. Fails when the
       volume waiting is dropped.
   * - ``sewer_head_first_step``
     - One step of that lake: the step equals the closed-form root of the
       rate-limited cubic with the outfall flow of the cell of J1 and J1T,
       0.2332 s (0.3570 s without it), to 1e-12. Fails when the outfall
       flows are left out of the limit or counted only when above 0.
   * - ``sewer_manhole_NG_2_SF``, ``_NG_3_SF``, ``_NG_6_SF``,
       ``_NG_42_NSF``
     - Tests of the CO-UDlabs manhole rig (``Tests/Manhole``,
       :doc:`ManholeExample`): a surcharged pipe in SWMM, a bottom orifice
       from the manhole to an outfall at the rim and the floodplain in
       FLUME, with no inlets. The orifice coefficient 0.0725 and the entry
       loss 0.25 are fitted on the tests with no surface inflow; the three
       ``SF`` tests, with surface inflow, are predictions. The mean flow out
       of the manhole over the last 30 s is within 0.35 l/s of the measured
       Q3 - Q4 (the flow meters' 2.5 %) and within 1 % of the value of the
       README. Fail with ``Qcoeff`` 0.095 (off both) or 0.055 (off the
       README value only), and when the network is not created without
       inlets.
   * - ``sewer_manhole_NG_3_SF_boxes_8_np3``
     - ``NG_3_SF`` on 3 ranks in 18 boxes of at most 8 cells: the surface
       inflow, the manhole cell and the open side are on different boxes.
       Same checks.
   * - ``sewer_manhole_inputs_current``
     - The networks of ``Tests/Manhole/ctest`` are those
       ``prepare_manhole.py`` writes from ``manhole_ng.csv`` with the
       fitted coefficients, byte for byte, and the keys the tests give
       (``mh_keys`` and ``mh_bc_keys`` of ``ManholeTests.cmake``) are those
       of the ``case.inputs`` it writes, with ``flume.stop_time`` of
       ``inputs_manhole``. Fails when either changes, or when a boundary
       key, its value or the stop time differs between the two.
   * - ``sewer_prep``, ``sewer_prep_overflow``, ``sewer_prep_head``
     - ``tools/prepare_sewer.py`` lays a network under two synthetic streets
       on a sloped bed with a building cell (``Tests/SewerPrep``): every
       pipe's length, diameter, inverts, area and design flow against
       values worked out by hand and the table of its README, and the cells
       and coordinates of ``nodes.txt`` and the inlets of ``sewer.inputs``. Then
       FLUME on the files it writes, 3 ranks, rain at the design intensity,
       in both exchange modes: each node coupled in its own cell and the
       building junction not, the water balance, SWMM's continuity within
       2 %, no flooding in overflow mode, and the head-mode exchange
       volume against ``sewer_exchange.txt`` and its size (-83 m\ :sup:`3`).
       Label ``tools`` (``sewer_prep``), ``tools`` and ``regression`` (the
       two runs); registered when FLUME is built with SWMM and the packages
       of ``tools/`` import.
   * - ``abort_restart_sewer_exchange_head``, ``_overflow``
     - A restart with another ``flume.sewer.exchange`` than the run that
       wrote the checkpoint stops, in both directions.
   * - ``abort_sewer_*``
     - Each check of the inputs stops the run with a message naming the
       key: the nodes file (missing, empty, a line of 2 items, a node twice,
       not finite, in hexadecimal, a word of 200 characters, outside the
       domain, two nodes in a cell (also at UTM
       coordinates, in double and single precision), a node not in
       the network or in a building cell, an inlet's node not listed); the
       ``.inp`` (missing, CFS units, ponding, ``[INLET_USAGE]``,
       ``[EVENTS]``, a SWMM error, a run shorter than ``flume.stop_time``, a run that goes past
       the end of SWMM's); two keys naming one file, also through ``.`` or
       ``..`` (on copies in the build tree), the nodes file among them;
       ``inp_file`` with no
       nodes file or no inlet with a node; ``node`` or a ``sewer`` key with
       no ``inp_file``; an empty ``node``; ``flume.sewer.exchange`` not
       ``overflow`` or ``head``, ``head`` with kinematic wave, ``head`` with
       an inlet into an outfall, ``head`` with an outfall on the surface
       below the bed of its cell, ``head`` with no inlet naming a node and
       no outfall in the nodes file, and ``exchange`` with no
       ``inp_file``.
   * - ``abort_restart_sewer_inp``, ``_node_moved``,
       ``_inlet_node_changed``, ``_stop_time``
     - A restart with another ``.inp``, a node in another cell or inlets
       sending their water to another node stops; so does one with a
       ``flume.stop_time`` after the end of the SWMM run, at once. The last
       two fail when the node of each inlet name is left out of the
       checkpoint, or the check of the stop time out of the restart.
