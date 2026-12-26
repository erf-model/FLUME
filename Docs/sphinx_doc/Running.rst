Running
=======

FLUME reads an AMReX inputs file, given as the first argument. Keys can be
added or overridden on the command line:

.. code-block:: bash

   mpiexec -n 4 ./flume inputs flume.max_grid_size=32

A flood case
------------

:doc:`GettingStarted` runs a dam break on a flat bed. A flood case adds a bed
raster, buildings, friction and rain:

.. code-block:: text

   flume.n_cell    = 400 300
   flume.prob_lo   = 500000 4100000
   flume.prob_hi   = 502000 4101500
   flume.stop_time = 3600
   flume.order     = 2
   flume.plot_int  = 500

   flume.bed.file                = bed.asc
   flume.buildings.file          = buildings.asc
   flume.friction.manning_file   = manning.asc

   flume.rain.type = hyetograph
   flume.rain.file = storm.txt

   flume.bc.segments   = outlet
   flume.bc.outlet.side = xhi
   flume.bc.outlet.type = outflow

:doc:`Inputs` lists every key and :doc:`InputFiles` the file formats.

How a run ends
--------------

The run stops at ``flume.stop_time`` or after ``flume.max_step`` steps,
whichever comes first. With neither key it writes the initial state and takes
no step. The last step ends exactly on ``flume.stop_time``.

The run stops with a message naming the input when a key is unknown, out of
range or inconsistent with another, and when a depth becomes negative or not
finite (:ref:`sec:InputChecks`).

.. _sec:Output:

Output
------

The run writes AMReX plotfiles named ``<prefix><step>``, with the step in at
least five digits: the initial state, every ``flume.plot_int`` steps, and the
last state. An existing plotfile of the same name is first renamed to
``<prefix><step>.old.<number>``.

.. list-table:: Plotfile variables
   :header-rows: 1
   :widths: 24 16 60

   * - Variable
     - Unit
     - Meaning
   * - ``depth``
     - m
     - Water depth, :math:`h`.
   * - ``discharge_x``
     - m\ :sup:`2`/s
     - Discharge per unit width in x, :math:`hu`.
   * - ``discharge_y``
     - m\ :sup:`2`/s
     - Discharge per unit width in y, :math:`hv`.
   * - ``bed_elevation``
     - m
     - Bed elevation on the vertical datum, :math:`z_b`, buildings included.
   * - ``surface_elevation``
     - m
     - Water-surface elevation, :math:`z_b + h`; the bed elevation in a dry
       cell.
   * - ``intercepted_depth``
     - m
     - Depth of rain the canopy of each cell holds
       (:ref:`sec:Interception`). Written only with
       ``flume.interception.capacity`` or ``flume.interception.capacity_file``.
   * - ``infiltrated_depth``
     - m
     - Depth of water each cell has lost to the soil since the start
       (:ref:`sec:Infiltration`). Written only with
       ``flume.infiltration.type`` other than ``none``.
   * - ``green_ampt_event_depth``, ``green_ampt_upper_deficit``,
       ``green_ampt_suction_storage``
     - m
     - Infiltration of the storm in progress, water the upper soil zone
       lacks, and suction head times the moisture deficit of the storm in
       progress (:ref:`sec:GreenAmptRecovery`). Written only with
       ``flume.infiltration.green_ampt.recovery = swmm``, as is the one
       below.
   * - ``green_ampt_dry_time_left``
     - s
     - Time left before a dry cell starts a new storm.
   * - ``soil_storage``, ``lower_storage``
     - m
     - Water in the soil layer and in the lower store below each cell
       (:ref:`sec:SoilWater`). Written only with
       ``flume.soil_water.type = column`` or ``lateral``, as are
       ``soil_returned_depth`` and ``deep_loss_depth``.
   * - ``soil_returned_depth``, ``deep_loss_depth``
     - m
     - Depth of water the lower store has returned to the surface of each
       cell since the start, and depth lost to deep groundwater. With
       ``flume.soil_water.stream_file`` a stream cell holds the depth it has
       received from its whole slope, and the other cells of the slope 0
       (:ref:`sec:SoilStream`).
   * - ``soil_exfiltrated_depth``
     - m
     - Depth of water a full soil layer has returned to the surface of each
       cell since the start, out of what the layers beside it handed to it
       (:ref:`sec:SoilLateral`). Written only with
       ``flume.soil_water.type = lateral``.
   * - ``soil_evaporated_depth``
     - m
     - Depth of water the soil layer of each cell has lost to evaporation
       since the start (:ref:`sec:SoilEvaporation`). Written only with
       ``flume.soil_water.depletion_fraction``. It is written after
       ``evaporated_depth``, which is surface water only.
   * - ``drained_depth``
     - m
     - Depth of water each cell has lost to a storm-drain inlet since the
       start (:ref:`sec:Drains`); 0 in a cell without an inlet. Written only
       with ``flume.drains.names``.
   * - ``evaporated_depth``
     - m
     - Depth of water each cell has lost to evaporation since the start
       (:ref:`sec:Evaporation`). Written only with
       ``flume.evaporation.rate`` or ``flume.evaporation.file``.
   * - ``channel_depth``
     - m
     - Flow depth of the sub-grid channel of each channel cell over its bed,
       :math:`H = D + h` (:ref:`sec:Channels`); 0 in a cell without a
       channel. Written only with ``flume.channels.names``.
   * - ``channel_discharge``
     - m\ :sup:`3`/s
     - Discharge of the channel along its path, above 0 downstream; 0 in a
       cell without a channel. Written only with ``flume.channels.names``.
   * - ``max_depth``, ``max_speed``, ``max_depth_speed``, ``arrival_time``
     - m, m/s, m\ :sup:`2`/s, s
     - The flood maps, written only with ``flume.flood_maps = 1``
       (:ref:`sec:FloodMaps`).
   * - ``burn_severity``
     - none
     - Burn severity class of each cell: 0 unburned, 1 low, 2 moderate,
       3 high (:ref:`sec:BurnSeverity`). Written only with
       ``flume.burn.severity_file``.

The plotfile is three-dimensional with one cell in z, from 0 to 1 m; the z
extent carries no meaning. ParaView, VisIt and yt read the format.

The log reports, at start-up, the boundary cells of each segment, the active
source terms, the rain, the infiltration parameters, each drain inlet with its cell and
the depth above which it flows as an orifice (or its area, coefficient and
Froude exponent; for a list file, the number of inlets, of cells and of
cells with more than one inlet), the range of the Manning map, the
number of building cells, and the cells of each burn severity class with
the factors of each class.

.. _sec:FloodMaps:

Flood maps
~~~~~~~~~~

With ``flume.flood_maps = 1`` every plotfile also holds, for each cell, what
the run has reached up to that plotfile:

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Variable
     - Unit
     - Meaning
   * - ``max_depth``
     - m
     - Largest depth.
   * - ``max_speed``
     - m/s
     - Largest speed, :math:`\sqrt{u^2 + v^2}`; 0 while the cell is dry.
   * - ``max_depth_speed``
     - m\ :sup:`2`/s
     - Largest depth times speed, the magnitude of the discharge
       :math:`\sqrt{(hu)^2 + (hv)^2}`; 0 while the cell is dry.
   * - ``arrival_time``
     - s
     - First time the depth was above ``flume.flood_maps.arrival_depth``;
       -1 where it has not been.

A cell is dry when its depth is at or below ``flume.dry_depth``. The maps
follow the state at the start and at the end of every step, not the stages
inside a step, so an arrival time is the end of a step, up to one step late.
A cell wet at the start has the start time as its arrival time (0, or
ERF's time when FLUME starts inside ERF from a checkpoint without flood
state) when its depth is above the arrival depth, which is at least
``flume.dry_depth``. The maximum of depth times speed is taken by itself: it need not come at the time of the largest
depth or speed. The maps are held in the precision of the state: in a
single-precision build an arrival time near :math:`10^6` s is rounded to
about 0.06 s.

``tools/export_flood_maps.py`` writes the maps of a plotfile, and the
highest water level, as GeoTIFF files for GIS (:ref:`sec:FloodMapGeoTIFF`).

.. _sec:WaterBalanceLog:

Water-balance log
~~~~~~~~~~~~~~~~~

Unless ``flume.log_int = 0``, the I/O rank writes ``water_balance.txt`` in
the working directory: one line at the start, one every ``flume.log_int``
steps, and one at the last step. An existing file of that name is
overwritten (plotfiles are renamed instead), except on a restart
(:ref:`sec:Restart`). At the end the run prints the
last line as ``FLUME: water balance (m3): ...``. Each line holds, in m\ :sup:`3` and summed from the start of the run,
the water on the surface, the water each source has added or removed, the
water that has left through each outflow, zero-gradient, stage, normal-depth or rating-curve segment, the water that has
entered through each discharge segment, and the residual of the
balance (:doc:`theory/WaterBalance`). The header names the columns:

.. code-block:: text

   # FLUME water balance: volumes in m3, cumulative from step 0
   # epsilon 2.2204460492503131e-16 (machine epsilon of the double-precision state)
   # residual = stored - stored at step 0 - (added) + (removed) + (out) - (in)
   # added: rain
   # removed: infiltrated
   # out: out_out
   # in: in_inlet
   # step time stored rain infiltrated out_out in_inlet residual
   0 0 0 0 0 0 0 0

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - Column
     - Meaning
   * - ``step``, ``time``
     - Step number and time, s.
   * - ``stored``
     - Water on the surface, :math:`V`.
   * - ``rain``
     - Rain fallen on the domain (with ``flume.rain.type`` other than
       ``none``), the part the canopy holds included.
   * - ``intercepted``
     - Rain held by the canopy, as a positive number (with
       ``flume.interception.capacity`` or
       ``flume.interception.capacity_file``).
   * - ``inflow_<name>``
     - Water added by inflow ``<name>`` inside the domain
       (``flume.inflows.names``): the integral of its hydrograph from the
       start, to round-off.
   * - ``infiltrated``
     - Water lost to the soil, as a positive number (with
       ``flume.infiltration.type`` other than ``none``).
   * - ``soil_return``
     - Water the soil has returned to the surface (with
       ``flume.soil_water.type = column`` or ``lateral``,
       :ref:`sec:SoilWater`; with ``lateral`` it includes the exfiltrated
       water, :ref:`sec:SoilLateral`; with
       ``flume.soil_water.stream_file`` it surfaces in the stream cells,
       :ref:`sec:SoilStream`). The water in the soil stores is not
       counted in ``stored``.
   * - ``drained``
     - Water taken by the storm-drain inlets, as a positive number (with
       ``flume.drains.names``).
   * - ``sewer_return``
     - Water the sewer network has returned to the surface
       (``flume.sewer.inp_file``, :ref:`sec:Sewer`). The water its inlets
       take is in ``drained``.
   * - ``pumped_<name>``
     - Water taken at the intake of pump ``<name>``, as a positive number
       (``flume.pumps.names``).
   * - ``returned_<name>``
     - Water pump ``<name>`` has added at its outlet (a pump with an
       outlet): equal to ``pumped_<name>`` to round-off.
   * - ``culvert_<name>_end1``, ``culvert_<name>_end2``
     - Water the cell of each end of culvert ``<name>`` has gained through
       the culvert, below 0 for a loss (``flume.culverts.names``). The two
       add up to 0 to round-off.
   * - ``weir_<name>_lo``, ``weir_<name>_hi``
     - Water the cells on the side of the lower coordinate of weir
       ``<name>``, and those of the other side, have gained through the
       weir, below 0 for a loss (``flume.weirs.names``). The two sum to 0
       to round-off.
   * - ``bridge_<name>_lo``, ``bridge_<name>_hi``
     - Water the cells on the side of the lower coordinate of bridge
       ``<name>``, and those of the other side, have gained through the
       bridge, below 0 for a loss (``flume.bridges.names``). The two sum to
       0 to round-off.
   * - ``channel_<name>_inflow``
     - Water that has entered sub-grid channel ``<name>`` at its upstream
       end (``flume.channels.names``): the integral of its inflow from the
       start, to round-off.
   * - ``channel_<name>_outflow``
     - Water that has left channel ``<name>`` at its downstream end, below 0
       where a ``level`` outlet has let more in than out.
   * - ``channel_<name>_storage``
     - Water channel ``<name>`` holds below its bank, less that at step 0.
       The water over the bank is part of ``stored``.
   * - ``evaporated``
     - Water lost to evaporation, as a positive number (with
       ``flume.evaporation.rate`` or ``flume.evaporation.file``).
   * - ``sediment_exchange``
     - Water the exchange with the bed has added to the depth (with
       ``flume.sediment.bed_change = 1``, :ref:`sec:Sediment`): the pores
       of the eroded bed, less those of the deposits. Below 0 where more
       has settled than been eroded.
   * - ``out_<segment>``
     - Water that has left through ``outflow``, ``zero_gradient``,
       ``stage``, ``normal_depth`` or ``rating_curve`` segment
       ``<segment>``. That of an ``outflow``, ``normal_depth`` or
       ``rating_curve`` segment never falls; that of a ``zero_gradient`` or
       ``stage`` segment falls while water enters, and is below 0 where more has come in than gone
       out.
   * - ``in_<segment>``
     - Water that has entered through discharge segment ``<segment>``: the
       integral of its hydrograph from the start, to round-off.
   * - ``residual``
     - Stored water minus that at step 0, minus the water added and in,
       plus the water removed and out; zero in exact arithmetic.

The ``# added:``, ``# removed:``, ``# out:`` and ``# in:`` lines list the columns that
enter the residual with each sign; ``# in:`` (and the ``- (in)`` of the
residual line) appear only with a discharge segment. With sub-grid channels
a ``# held at step 0:`` line gives, after each ``channel_<name>_storage``
column, the water that channel held below its bank at step 0, m\ :sup:`3`.
``# epsilon`` is the machine epsilon of the build.
A domain without outflow, zero-gradient, stage, normal-depth, rating-curve or discharge segments, rain,
interception, inflows inside the domain, infiltration, drain inlets, pumps,
culverts, weirs, bridges, channels, a sewer network, evaporation or a
sediment that moves the bed has only ``stored`` and ``residual``. The segment columns come
in the order of ``flume.bc.segments``, so an ``in_`` column can stand before
an ``out_`` column. ``Tests/check_balance.py`` checks a log against the bound
of :doc:`theory/WaterBalance`; the regression tests run it on every log.

With ``flume.sediment.*`` (:ref:`sec:Sediment`) the I/O rank also writes
``sediment_balance.txt``, at the same steps, overwritten and rewound on a
restart as ``water_balance.txt``:

.. code-block:: text

   # FLUME sediment balance: volumes of sediment in m3, cumulative from step 0
   # epsilon 2.2204460492503131e-16 (machine epsilon of the double-precision state)
   # residual = suspended - suspended at step 0 - from_bed + out
   # step time suspended from_bed out residual

``suspended`` is the sediment in the water, ``from_bed`` the net sediment
the bed has given the water (below 0 where more has settled than been
eroded), ``out`` the sediment that has left across the sides of the domain;
water that enters carries none.

.. _sec:SewerOutput:

Drainage network
~~~~~~~~~~~~~~~~

A run with a drainage network (``flume.sewer.inp_file``,
:ref:`sec:Sewer`) also writes SWMM's report (``flume.sewer.report_file``,
default ``sewer.rpt``) at the end of the run and SWMM's binary results
(``flume.sewer.output_file``, default ``sewer.out``). With
``flume.sewer.exchange = head`` it writes ``sewer_exchange.txt``: one line
per SWMM step, with the start time of the step, then for each node the
head at the start, the level and bed of its cell, and the flow onto the
cell over the step (outfalls only, 0 for the other nodes), then the level
of each coupled inlet cell at the start. A restart in the directory of the
first part keeps the lines of the SWMM steps before the checkpoint and
appends to them; elsewhere the file starts again at the checkpoint. In the
water-balance log the water the network returns to the surface is
``sewer_return`` (with ``head``, net of what the outfalls take, so it can
fall), and the water its inlets take is ``drained``.

.. _sec:Gauges:

Gauges
~~~~~~

Each gauge of ``flume.gauges.names`` writes ``gauge_<name>.txt`` in the
working directory (overwriting a file of that name, except on a restart) at
the lines of the
water-balance log:

.. code-block:: text

   # FLUME gauge face at x = 24 m, y = 7 m, cell (12, 3)
   # step time depth surface_elevation velocity_x velocity_y
   0 0 0 5 0 0

Depth and surface elevation are in m, the velocities in m/s. A gauge reads
the cell that holds its point; there is no interpolation. A point on a face
between two cells, within 4 machine epsilons of the largest coordinate
(and at most :math:`10^{-3}` of a cell), reads the cell above it in that
direction, and a point on the high edge of the domain
the last cell. The start-up log names the cell of each gauge. The velocity
is 0 in a dry cell. A gauge in a cell of a sub-grid channel
(``flume.channels.*``) adds two columns, ``channel_depth`` and
``channel_surface_elevation``: the flow depth of the channel over its bed and
its water level, which is that of the floodplain once the water is over the
bank. ``depth`` and ``surface_elevation`` stay those of the floodplain: 0 and
the bed while the water is below the bank. The values are printed with the digits that give back
the stored number.

A gauge may also watch a critical elevation, the level of an asset at its
point (:ref:`sec:AssetLevels`).

.. _sec:AssetLevels:

Critical levels at gauges
~~~~~~~~~~~~~~~~~~~~~~~~~

A gauge with ``flume.gauges.<name>.critical_elevation`` also records when
the water at its cell stood above that surface elevation, for example the
floor of a building or the height at which a piece of equipment fails. The
I/O rank writes ``asset_levels.txt`` at the lines of the water-balance log,
replacing the file each time, with one row per gauge that has a level:

.. code-block:: text

   # FLUME asset levels at step 5012, time 12000 s (flume.gauges.<name>.critical_elevation)
   # name i j bed critical_elevation above_now first_above last_above time_above times_above max_surface_elevation max_time max_over_level max_depth speed_at_max
   mid 3 3 0 0.11 0 1666.6666666666656 11000 5166.6666666666697 2 0.12159630995801944 3600.9225104951379 0.011596309958019441 0.12159630995801944 0

.. list-table::
   :header-rows: 1
   :widths: 24 10 66

   * - Column
     - Unit
     - Meaning
   * - ``name``
     - --
     - The gauge.
   * - ``i``, ``j``, ``bed``
     - --, m
     - The gauge's cell and its bed.
   * - ``critical_elevation``
     - m
     - The level.
   * - ``above_now``
     - --
     - 1 if the cell is above the level at this time, else 0.
   * - ``first_above``, ``last_above``
     - s
     - First and last time the cell was above the level; -1 if never. While
       it is above, ``last_above`` is the current time.
   * - ``time_above``
     - s
     - Total time above the level.
   * - ``times_above``
     - --
     - Number of times the cell went above the level (a start above counts
       once).
   * - ``max_surface_elevation``, ``max_time``
     - m, s
     - Largest surface elevation and its time.
   * - ``max_over_level``
     - m
     - Largest surface less the level; negative if the surface never
       reached the level. It may be positive for a cell never above the
       level, if the cell stayed dry (a film thinner than
       ``flume.dry_depth``).
   * - ``max_depth``, ``speed_at_max``
     - m, m/s
     - Depth and speed at the time of the largest surface.

The end of the run prints one line per gauge with the time above, the
number of times and the largest surface.

**What is above.** A cell is above the level when it is wet (depth above
``flume.dry_depth``) and its surface :math:`\eta = z_b + h` is above the
level :math:`z_c`. With the excess

.. math::

   e = \begin{cases} \eta - z_c & h > h_\text{dry} \\
                     \min(\eta - z_c,\, 0) & h \le h_\text{dry} \end{cases}

the cell is above when :math:`e > 0`. A film thinner than
``flume.dry_depth`` is never above the level. A surface that falls to the
level at a step end and rises again counts as two times above.

**When it crosses.** The excess is read from the state at the start of the
run and at the end of every step, not at the log interval. Between the end
of one step, :math:`t_0` with excess :math:`e_0`, and the end of the next,
:math:`t_1` with :math:`e_1`, the excess is taken as linear in time, so a
crossing is placed at

.. math::

   t_c = t_0 + (t_1 - t_0)\,\frac{e_0}{e_0 - e_1},

inside the step. A surface that rises or falls at a constant rate gives the
crossing to round-off; a surface that turns inside a step gives it to
within a step. The time above adds :math:`t_1 - t_0` for a step above at
both ends, :math:`t_1 - t_c` for a step that goes above and
:math:`t_c - t_0` for one that goes below.

The largest surface is taken at the step ends, as in the gauge files. The
depth and surface are those of the floodplain (the gauge's ``depth`` and
``surface_elevation`` columns): water inside the banks of a sub-grid channel
does not count. A gauge for an asset inside a building footprint
(``flume.buildings.*``) reads the raised bed of the footprint, which stays
dry; place it in an open cell beside the building.

Everything is in the checkpoint, so a restart writes the same file. A
restart with other levels, without the levels of the checkpoint, or from a
checkpoint written without them, aborts. In a run inside ERF the record
starts at ERF's start time, before ERF's checkpoint of step 0.

**Precision and cost.** The surface is taken in the precision of the build,
as in the gauge files: in single precision a crossing is good to about the
rounding of the surface divided by its rate of rise (about 5e-4 s in the
test of ``Tests/AssetLevels``; seconds for a surface near 1000 m rising a
few mm per hour). With a level set, every step reads the gauge cells and
sums them over the ranks once, a cost the gauges pay only at their log
lines. A run without a level does no more work than before.

.. _sec:Restart:

Checkpoint and restart
~~~~~~~~~~~~~~~~~~~~~~

With ``flume.check_int > 0`` the run writes a checkpoint directory
``<flume.check_file><step>`` (the step in at least five digits) every
``flume.check_int`` steps and at the last step. An existing directory of
that name is first renamed, as plotfiles are. A checkpoint holds the step
and the time, the state and the bed, the infiltrated depth (and, for the
curve number, the rain fallen on each cell; with the Green-Ampt recovery,
its state and soil parameters, :ref:`sec:GreenAmptRecovery`; with SMA
infiltration, :math:`f_{\max}/C`, :ref:`sec:SmaInfiltration`), the soil-water stores, totals
and parameters (:ref:`sec:SoilWater`; with lateral flow also the exfiltrated
depth and :math:`T/C`, :ref:`sec:SoilLateral`; with ``stream_file`` the
numbers of the slopes, :ref:`sec:SoilStream`), the store of the canopy, the
drained depth with the inlets it belongs to, the evaporated depth with the
demand still pending, the depth evaporated from the soil layer, the depth the
rain and the inflows inside the domain still carry in their compensated sums, the state and totals of the pumps,
culverts, weirs, bridges, sub-grid channels and sewer network, the state of
each replay index, the flood maps with the depths they were made with, the
cells of the gauges, the records of the asset levels (times above the
critical level, durations and maxima, :ref:`sec:AssetLevels`), the burn
severity class of each cell with the factors of the table
(:ref:`sec:BurnSeverity`), and the
water-balance totals with their compensation terms. The fields are AMReX ``VisMF`` files of the valid cells; ``Header``
is a text file of keys and values, with times and volumes written to 17
digits.

``flume.restart=<dir>`` continues the run from that checkpoint:

.. code-block:: bash

   mpiexec -n 2 ./flume inputs flume.check_int=400 flume.max_step=550
   mpiexec -n 1 ./flume inputs flume.check_int=400 flume.restart=chk00400

The restart reads the same inputs. ``flume.stop_time`` and
``flume.max_step`` count from the start of the run, not from the
checkpoint. A restart with a later ``flume.stop_time`` than the first part
continues the run, but the last step of the first part was shortened to end
at its ``flume.stop_time``, so the result differs from that of one run to
the later time.

The restart writes no plotfile, log line or checkpoint at the step it
starts from. ``water_balance.txt`` and the gauge files are cut back in
place: the lines of later steps are removed, and so is a line cut short by
a run that was stopped while writing it (a line with fewer fields than the
header names). The line of the checkpoint's step is kept when that step is
a multiple of ``flume.log_int``, as in the run without a break. A missing
file is started again with its header, from the checkpoint's step;
``Tests/check_balance.py``, which needs the line of step 0, does not accept
such a file. Plotfiles and checkpoints of later steps that the first part
wrote are not removed; the restart overwrites those of the steps it reaches
(the old ones are renamed), and a plotfile the first part wrote at its last
step, off the plot interval, stays. ``flume.check_file`` must differ from
``flume.plot_file``.

The run stops with a message naming ``flume.restart`` when the checkpoint
does not match the inputs: another grid, domain or set of periodic sides,
another list of sources, a bed that differs in any cell, other water-balance
columns (rain, interception, inflows, infiltration, drain inlets, pumps,
soil water, culverts, weirs, bridges, channels, evaporation, outflow, zero-gradient, stage, normal-depth, rating-curve and
discharge segments), such segments on other faces, gauges in other cells, drain inlets with another
name, cell, type, perimeter, area, coefficient or exponent (for a list
file: another number of inlets or of cells, or other cells or numbers of
inlets in them; the name of the file may change, but a ``location`` in
place of a ``file``, or the reverse, stops the restart), inflows inside the domain
(``flume.inflows.*``) with a point in another cell or a line with other
ends, soil water (``flume.soil_water.*``) with another capacity, percolation
rate, return time or deep fraction in any cell, or a
``flume.soil_water.valley_width`` that gives another capacity in any cell
(``initial`` and
``lower_initial`` may change, within their ranges: the stores continue
from the checkpoint), soil water of
type ``lateral`` from a checkpoint of type ``column`` or the reverse, or
with another transmissivity over capacity in any cell, or with a
``flume.soil_water.stream_file`` on one side only or with another number in
any cell,
the Green-Ampt recovery (``flume.infiltration.green_ampt.recovery``) on one
side only, or with another conductivity, suction, deficit or burn factor in
any cell, SMA infiltration (``flume.infiltration.sma.max_rate``) with
another maximum rate over capacity in any cell,
a pump (``flume.pumps.*``) with its intake or its outlet in another
cell (its rate, curve and levels may change; a pump given on and off
levels at the restart is off, and the restart prints the state of every
switched pump), a culvert (``flume.culverts.*``) with an end in another
cell (its width, height, invert and coefficient may change), a weir
(``flume.weirs.*``) on other faces (its crest and its coefficient may
change, except that a breach on a head, ``.breach.trigger_head``, may not be
added or removed and keeps its crest and ``.breach.*``), a bridge (``flume.bridges.*``) on other faces (its chords and its
coefficients may change), a channel (``flume.channels.*``) whose rows are
in other cells or have other widths or beds (its Manning coefficient,
inflow and outlet may change), a drainage network (``flume.sewer.*``)
with another ``inp_file`` (compared by its hash), other node cells,
another node for an inlet, or another ``flume.sewer.exchange``, or whose
SWMM run, replayed up to the checkpoint, does not end as it did there,
critical levels (``flume.gauges.<name>.critical_elevation``) on other
gauges, cells or elevations, a checkpoint with critical levels when no
gauge of the inputs has one, or one without them when a gauge has one, a
build of the other precision, a checkpoint
written with ``flume.log_int = 0`` when the restart keeps a log, or one
without maps when ``flume.flood_maps = 1``, or one whose maps were made
with another ``flume.dry_depth`` or ``flume.flood_maps.arrival_depth``
(the maps would mix two thresholds; a checkpoint written before the
depths were kept restarts with a note that takes them to be those of the
inputs). It also stops on a checkpoint of
another version, one with a key given twice, and a state that is not finite
in some cell. Other inputs, such as the CFL number, the Manning coefficient
(between values above 0; a change to or from 0 changes the list of sources),
``flume.bed.continue_slope`` (which sets the bed outside the domain), a
segment changed between ``outflow``, ``zero_gradient``, ``stage``,
``normal_depth`` and ``rating_curve`` (to ``normal_depth`` only where the
run that wrote the checkpoint had Manning friction, which that type needs),
the level, level file and interpolation of a stage segment, the slope of a
normal-depth segment and the curve of a rating-curve segment,
``flume.dry_depth`` (without flood maps), ``flume.skip_dry_cells`` (which changes no result),
the rain (its rate, its file, or one type in place of
another; only ``none`` changes the list of sources), the capacity of the
canopy, the soil parameters of the infiltration model (conductivity, suction
and deficit, or the curve number and ``flume.infiltration.cn.ia_ratio``),
each as a value or a map, the evaporation rate or table, the depletion
fraction of the soil layer, or the
hydrograph file and interpolation of a discharge segment or of an inflow
inside the domain, are not checked: a change there changes the result from
the checkpoint on. A canopy capacity below the store of the checkpoint
leaves that store as it is, above the capacity. A new curve number or
``ia_ratio`` applies to the rain after the checkpoint: the infiltrated depth
of the checkpoint is kept, and each later step adds the change of the new
curve over that step, so the total is not that of the new curve over the
whole storm.

The restart may use another rank count and other boxes. The state, the
infiltrated depth, the store of the canopy, the drained depth, the
evaporated depths, the depth the rain and the inflows
inside the domain still carry in their compensated sums, the maps, the
plotfiles and the gauge files are then
those of the run without a break, to the last bit. The water-balance totals
of the outflow, the discharge segments, the inflows inside the domain and
the rain are sums over the ranks: on another rank count
they are continued from their sum over the ranks, and the log agrees with
the run without a break to round-off (below :math:`10^{-14}` of the largest
value of a column in the tests), not to the bit. On the same rank count and
boxes the log is the same byte for byte.

.. _sec:InsideERF:

Inside ERF
----------

With ``-DFLUME_WITH_ERF=ON`` (:doc:`Building`) FLUME is compiled into
``erf_exec`` as a flood engine. ERF runs it with
``erf.flood.enable = true`` and ``erf.flood.engine = flume``:

.. code-block:: bash

   mpiexec -n 2 build-erf/ERF/Exec/erf_exec Tests/ERF/inputs_erf \
       FILE=Tests/ERF/flume_plane

ERF builds the flood grid. It covers the region of the anchor level
(``erf.flood.anchor_level``): the whole domain on level 0, or a finer level's
refined region, such as a catchment. That region is refined in x and y by
``erf.flood.grid_ratio``. The flood boxes are the anchor level's boxes,
refined, and each sits on the rank of the atmospheric columns above it.

FLUME reads its own ``flume.*`` keys as in a stand-alone run, except the keys
that ERF sets. Each of these stops the run with a message that names ERF's
key instead:

.. list-table::
   :header-rows: 1
   :widths: 44 56

   * - FLUME key
     - ERF sets it with
   * - ``flume.n_cell``, ``flume.prob_lo``, ``flume.prob_hi``,
       ``flume.periodic``, ``flume.max_grid_size``
     - ``geometry.prob_lo``, ``geometry.prob_hi`` (or
       ``geometry.prob_extent``), ``geometry.is_periodic``,
       ``amr.n_cell``, ``amr.max_grid_size``, ``erf.flood.grid_ratio``,
       ``erf.flood.anchor_level``
   * - ``flume.plot_file``, ``flume.plot_int``
     - ``erf.flood.plot_file``, ``erf.flood.plot_int``,
       ``erf.flood.plot_per``
   * - ``flume.check_file``, ``flume.check_int``
     - ``erf.check_file``, ``erf.check_int``, ``erf.check_per``
   * - ``flume.restart``
     - ``erf.restart``
   * - ``flume.stop_time``, ``flume.max_step``
     - ``stop_time``, ``max_step``

FLUME starts at ERF's start time, and its times (rain tables, hydrographs)
are on ERF's clock. In each ERF step of the anchor level it takes its own
steps, each set by its CFL number, the rain and ``flume.max_dt``, and lands
on the end of the ERF step. The rain is FLUME's own (``flume.rain.*``), or,
with ``flume.rain.type = microphysics``, ERF's:

- In each ERF step, ERF hands over the surface precipitation of each
  atmospheric column over the step, kg/m\ :sup:`2`: the liquid part (rain)
  and the frozen part (snow, graupel, hail). FLUME takes both, as liquid
  water: 1 kg/m\ :sup:`2` is a depth of 1 mm on every flood cell under the
  column. There is no snowpack: the frozen part becomes water on the flood
  grid at once, so the timing of snowmelt is not modelled.
- ERF's precipitation of a step can be negative in a column (a correction
  from a finer level, or rounding). FLUME does not lower the depth for it:
  the amount waits in the cell's carry and is taken from the next rain. The
  ``rain`` column of the water balance leaves it out until then.
- FLUME holds the rate constant over the ERF step. Each of its steps inside
  the ERF step gets the share of its length, so the steps of one ERF step
  together get the ERF step's precipitation. The rain-limited step
  (:ref:`sec:RainStep`) uses that rate.
- ERF stops the run at the start if its microphysics accumulates no surface
  precipitation (``erf.moisture_model`` such as ``Kessler``, ``SAM``,
  ``Morrison``, ``WSM6`` or ``WDM6`` does). Every other ``flume.rain.*``
  key (``rate``, ``file``, ``interpolation``, ``cell.*``) stops the run
  with ``microphysics``.
- ERF's checkpoint keeps its reference of the accumulated precipitation, so
  a restart continues with the same rain. From a checkpoint written without
  the flood, the reference is the accumulation ERF restores with its
  microphysics, so the rain also continues from there.

.. _sec:ERFTerrainBed:

The bed is FLUME's own (``flume.bed.*``) by default, not ERF's terrain, so
``flood_bed_elevation`` can differ from it. With ``flume.bed.erf_terrain =
1`` the bed is ERF's terrain instead. Each flood cell lies under one
atmospheric column. Its bed is the bilinear surface through the four
ground nodes of that column (``z_phys_nd`` at the lowest node level),
taken at the cell's centre. The mean of the cells over a column is then
the mean of its four ground nodes. A bilinear terrain is reproduced
exactly, at any ``erf.flood.grid_ratio`` and on any level. The flood grid
adds no terrain detail finer than ERF's cells, even from a finer terrain
table; a lake at rest on this bed stays at rest. ERF's terrain
must stand still under the mesh: ``erf.terrain_type = None`` (a flat bed
at height 0) or ``StaticFittedMesh``; ``MovingFittedMesh``, ``EB`` and
``ImmersedForcing`` stop the run. No other ``flume.bed`` key may be given;
``flume.buildings.*`` are added on top as in a stand-alone run; ERF's own
buildings (``erf.buildings_type``) are not taken into the bed. A restart
rebuilds the bed from the terrain ERF restores from its checkpoint, so a
changed ``erf.terrain_file_name`` has no effect on it; the run stops if the
rebuilt bed, with the buildings, differs from the checkpoint's bed. ERF reads a terrain table
(``erf.terrain_file_name``) 1e-3 m past each node in x and y, so its
nodes, and the flood bed, lie that far along the table
(``Tests/ERFTerrain``).

ERF writes the flood plotfiles: FLUME's plotfile (:ref:`sec:Output`), named
``<erf.flood.plot_file><ERF step>`` (``plt_flood_`` by default), with
FLUME's time and step in the header. Without ``erf.flood.plot_int`` and
``erf.flood.plot_per`` they follow ERF's ``erf.plot_int_1`` and
``erf.plot_per_1``. There is one at step 0 and one at each ERF plot interval; there is
none at the last step unless it falls on the interval. The ERF plotfile can
also carry ``flood_depth``, ``flood_discharge_x``, ``flood_discharge_y``,
``flood_bed_elevation`` and ``flood_surface_elevation``, averaged over each
atmospheric column. FLUME writes ``water_balance.txt`` and the gauge files
in the working directory, as in a stand-alone run, and the water-balance
summary at ERF's last step: the step ``max_step`` sets, or the one that
ends within 10\ :sup:`-6` of a step of ``stop_time``, as ERF stops.

ERF's checkpoints carry FLUME's, in ``<checkpoint>/Level_<lev>/FLUME``.
``erf.restart`` continues FLUME from there, and cuts the logs back as a
stand-alone restart does (:ref:`sec:Restart`), on the same or another
number of ranks. A checkpoint written without the flood
(``erf.flood.enable = false``) holds no FLUME state: FLUME then starts from
its initial state at ERF's time. Its logs and maps start at that time (the
arrival time of a cell wet at the start is ERF's time), and it counts its
steps on from ERF's, which it reads from the checkpoint's ``Header``, so
its summary is written at ``max_step`` as in a run from step 0.

FLUME's steps inside an ERF step are its own: each is the CFL, rain and
``flume.max_dt`` step, except the one that would pass the end of the ERF
step, which is shortened to end on it. An ERF step shorter than FLUME's own
step is one FLUME step. So no FLUME step is longer than those limits allow
(the step that lands can pass them by under 10\ :sup:`-6` of itself, as in a
stand-alone run on ``flume.stop_time``). In ``erf_flume_plane_step_lengths``
(ERF steps from 2.5 to 15 s) no run inside ERF is further from the
time-converged flood than the stand-alone run with FLUME's own steps, within
2 %, and each differs from that run by at most half of its time error. ERF
does not shorten its step for its plotfiles or checkpoints, so the flood
does not depend on where they fall: a run with a checkpoint at an ERF step
after several FLUME substeps, and the run continued from it, give the flood
of the run without one, to the last bit
(``erf_flume_plane_substeps_restart``). With a variable ERF step
(``erf.cfl``) the flood follows ERF's steps and is not the same to the last
bit as with another sequence of steps.

With ``erf.fixed_dt`` equal to ``flume.max_dt``, and a flood whose CFL and
rain steps are not shorter, each ERF step is one FLUME step. The flood is
then that of the stand-alone run with the same ``flume.max_dt``, to the last
bit: the plotfiles, the water balance and the gauge files. The test
``erf_flume_plane`` checks this (``Tests/ERF``). The anchor level's step
(``erf.fixed_dt`` over the substeps of the levels down to it) should be a
number that sums exactly in binary, such as 0.25 s, and the stand-alone
``flume.stop_time`` a whole number of steps. With a step such as 0.1 s the
two runs differ by round-off.

.. _sec:RainReplay:

Replay of ERF's rain
~~~~~~~~~~~~~~~~~~~~

With ``flume.rain.replay_file = <dir>/<stem>.txt`` and
``flume.rain.type = microphysics``, FLUME writes the rain it takes from ERF
as gridded rain (:ref:`sec:RainIndexFiles`). A stand-alone run of the same
flood with ``flume.rain.type = gridded`` and ``flume.rain.file`` set to that
index reads it back without the atmosphere. It gives the coupled flood to
round-off, and it can run on through the hours of recession after the rain
without advancing ERF.

- Each ERF step with rain from :math:`t_0` to :math:`t_1` adds the line
  ``t0 <stem>_<n>.asc`` to the index, where ``<n>`` counts the grids from
  ``000001``. The grid, in ``<dir>``, holds the rate of each flood cell in
  mm/h, :math:`D / (t_1 - t_0) \times 3.6 \times 10^6` for a depth
  :math:`D` in m, with 17 significant digits.
- The index always ends with ``t <stem>_zero.asc``, a grid of no rain at
  the end of the last step with rain (at the start, the start time). Read
  with ``flume.rain.interpolation = step`` (the default), the replay gets
  ERF's rain step by step and no rain after it. An ERF step of no rain adds
  no line.
- The index is written in place: a step with rain writes its line over the
  closing line before it and a new closing line after it. A run that stops
  between two steps leaves an index that ends with its closing line. At
  the start of a run the directory is made and an existing index is
  replaced (grids of an earlier, longer run stay in the directory, but the
  index does not name them).
- ERF's checkpoint holds the state of the index: its size, its closing line
  and the number of grids of rain in it. A restart cuts the index back to
  that state and goes on with the same names. The restart stops if the
  index is missing or does not hold what the run had written when it wrote
  the checkpoint (for example, the index of a run that went on from an older
  checkpoint and was stopped), or if the checkpoint was written without
  ``flume.rain.replay_file``.
- A negative depth of a step (a correction from a finer level) is not
  written in its step: it is taken from the rain the cell gets in the steps
  that follow, and the part still held goes into the checkpoint. The
  coupled run takes such a deficit from the depth at the next step whose
  amount is 0 or more (a step of no rain too), with the discharge of the
  cell kept, so its velocity grows in that step; a rate cannot be negative,
  so the replay takes it from the rain that follows only. The replay is deeper by up to the deficit until the rain has made it
  up; the totals agree.
- The stand-alone run sets the flood grid that ERF sets in the coupled run
  (``flume.n_cell``, ``flume.prob_lo``, ``flume.prob_hi``,
  ``flume.periodic``; ``Tests/ERFReplay/inputs_replay`` is an example),
  keeps ``flume.rain.interpolation = step``, and does not set
  ``flume.rain.replay_file``. The times of the index are ERF's: a flood
  that starts with ERF at a time :math:`T > 0` (a restart from a checkpoint
  written with ``erf.flood.enable = false``) has an index whose first line
  is the grid of zero at 0 s and whose second is at :math:`T`, so a replay
  from 0 s is dry until :math:`T` (gridded rain takes the first grid of an
  index before its time, :ref:`sec:RainIndexFiles`). An index that such a
  run wrote with an earlier build of FLUME has no line at 0 s, and a run
  continued from it does not add one; before a replay from 0 s, add by hand
  a first line at 0 s that names a grid of zero rain.
  To end the replay
  where the coupled run ended, set ``flume.stop_time`` to the time of the
  last line of the index, written with 17 digits.
- The replay runs on any boxes and ranks. With the same steps as the
  coupled run (``flume.max_dt`` equal to ERF's step, as in
  ``Tests/ERFReplay``), it gives the coupled depths to round-off: each
  step's rain comes back within 2 units of round-off, and the flow can carry
  that on, most in thin layers of water. With FLUME steps inside each ERF
  step, or stand-alone steps that do not land on the times of the index, the
  two runs agree to within the difference in their steps.
- The grids are ESRI ASCII text: about 20 bytes per flood cell with rain
  and 2 bytes per dry cell, per step with rain. Each step with rain gathers the whole flood grid on one rank
  to write it, and the stand-alone run reads every grid at its start; the
  grid numbers have six digits, so names sort in order up to 999999 grids.

.. _sec:WindReplay:

Replay of ERF's wind
~~~~~~~~~~~~~~~~~~~~

With ``flume.surge.erf_wind = 1`` (:ref:`sec:SurgeERF`) and
``flume.surge.wind_replay_file = <dir>/<stem>.txt``, FLUME writes the wind at
10 m it takes from ERF as wind grids (:ref:`sec:SurgeGrids`): for ERF step
:math:`n` the grids ``<stem>_<n>_x.asc`` and ``<stem>_<n>_y.asc``, and a
line of the index at the step's start. The index ends with a line of the
grid of zero, ``<stem>_zero.asc``, at the end of the last step. A
stand-alone run of the same flood with ``flume.surge.wind_grids`` set to
that index, ``flume.surge.interpolation = step``, the same
``flume.surge.drag_coefficient``, ``.air_density`` and ``.water_density``,
and ``flume.max_dt`` equal to ERF's step gives the coupled flood to the bit
(``erf_flume_surge_wind_replay``, ``Tests/ERFSurge``; in single precision
only with a step exact in binary, such as 0.25 s),
as long as FLUME's own step is not shorter than ERF's (:ref:`sec:SurgeERF`).
It writes one pair of grids per ERF step, about 40 bytes per flood cell, as
every step has a wind: a run of :math:`N` ERF steps writes :math:`2N + 1`
files, each gathered on one rank. A restart from ERF's checkpoint cuts the index back to what the run
had written then and goes on, as for the rain. As for the rain, a flood
that starts at a time :math:`T > 0` has an index that starts with the grid
of zero at 0 s, so a replay from 0 s has no wind until :math:`T`.

.. _sec:PressureReplay:

Replay of ERF's air pressure
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With ``flume.surge.erf_pressure = 1`` (:ref:`sec:SurgeERFPressure`) and
``flume.surge.pressure_replay_file = <dir>/<stem>.txt``, FLUME writes the
air pressure at its datum, on the flood cells, as pressure grids
(:ref:`sec:SurgeGrids`): for ERF step :math:`n` the grid
``<stem>_<n>.asc`` and a line of the index at the step's start. The index
ends with a line of the grid of 101325 Pa, ``<stem>_reference.asc``, at the
end of the last step. A stand-alone run of the same flood with
``flume.surge.pressure_grids`` set to that index,
``flume.surge.interpolation = step``, the same ``flume.surge.water_density``
and ``flume.max_dt`` equal to ERF's step gives the coupled flood to the bit
(``erf_flume_surge_pressure``, ``Tests/ERFSurge``), on the conditions of the
wind replay above; in single precision the replay can stop on the rise of
the head of its grids, which the coupled run only notes
(:ref:`sec:SurgeERFPressure`). It writes one grid per ERF step, about 20 bytes per
flood cell: a run of :math:`N` ERF steps writes :math:`N + 1` files, each
gathered on one rank. A restart from ERF's checkpoint cuts the index back
to what the run had written then and goes on.

.. _sec:CouplingLimits:

Limits of the coupling
~~~~~~~~~~~~~~~~~~~~~~

The coupling as it stands, with the coupled example
(:ref:`sec:CoupledExample`):

- **One rectangle.** The flood grid covers the anchor level's region, which
  must be one rectangle: the whole domain on level 0, or one refined region
  without holes. Each of the level's boxes must span the full height (no
  decomposition in z). ERF stops at the start otherwise. A catchment of another shape is set by its bed, its
  boundary segments and its rasters inside that rectangle.
- **One level.** FLUME has no refinement of its own: one grid, ERF's columns
  refined by ``erf.flood.grid_ratio``. ERF builds it once, at the start. An
  anchor level above 0 must keep its boxes (static refinement,
  ``erf.regrid_int`` not above 0); ERF stops at the start otherwise.
- **One way.** ERF gives FLUME its precipitation, its wind with
  ``flume.surge.erf_wind = 1`` and its surface pressure with
  ``flume.surge.erf_pressure = 1``, and its terrain at the start with
  ``flume.bed.erf_terrain = 1``. The flood does not change
  ERF's surface (moisture, roughness, fluxes); ERF's plotfile carries the
  flood fields, averaged over each column, for output only.
- **No snowpack.** Frozen precipitation becomes water on the flood grid in
  the step it falls.
- **FLUME's bed.** The bed is FLUME's own (``flume.bed.*``) by default;
  with ``flume.bed.erf_terrain = 1`` it is ERF's terrain, taken once at the
  start (:ref:`the bed from ERF's terrain <sec:ERFTerrainBed>`). FLUME's
  buildings (``flume.buildings.file``) are its own too, not ERF's (``erf.buildings_file_name``); :ref:`sec:TownExample` writes both
  from one description.
- **One way between runs.** A finer run under a coarser storm, as in
  :ref:`sec:TownExample`, takes the storm's rain through the files of
  ``flume.rain.replay_file``: piecewise constant in time and on the storm's
  cells, with no feedback from the town to the storm.
- **Replay size.** ``flume.rain.replay_file`` writes ESRI ASCII text, about
  20 bytes per flood cell with rain and 2 bytes per dry cell, per ERF step
  with rain: 190 MB for the 854 steps with rain of the example on 256 x 128
  cells.
