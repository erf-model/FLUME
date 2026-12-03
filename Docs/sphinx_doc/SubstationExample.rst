.. _sec:SubstationExample:

Example: flood protection of a substation
=========================================

This example is a flood study of an electrical substation on a river
floodplain. A river in flood rises around the site while rain falls on it.
A flood wall, a sump pump and an outfall with a flap gate protect the yard.
The equipment fails when the water reaches the top of its pad or the door
sill of the control house. The site is synthetic and stands for no real
substation. The files are in ``Tests/Substation``; its ``README.md`` gives
the details.

Krishnamoorthy et al. (2026) (:doc:`References`) found that substations in flood plains
are the largest single points of failure in Iowa's distribution grids, and
that walls, elevation and relocation of substations could not be modelled
there for lack of data on depth, timing and the works. This case shows how
FLUME gives those numbers for one site.

The case uses only features that FLUME already has. The time each asset
spends flooded is worked out by the check script from the gauges.

The site
--------

The domain is 300 m along the river by 200 m away from it, on 75 x 50
cells of 4 m, with elevations measured from the river bed (0 m). The river is outside the
domain: its level is a ``stage`` boundary on the side y = 0, as a nested
site model would take it from a regional run. The floodplain rises at 1 %
from the river. The yard, 120 x 80 m, falls gently to a sump in its low corner,
which is 0.4 m above the floodplain beside it.

.. list-table::
   :header-rows: 1
   :widths: 26 74

   * - Item
     - Value
   * - Equipment
     - Three transformer pads (top 0.3 m above the yard, 1.398 to
       1.454 m), two breaker pads (0.2 m, 1.330 and 1.386 m), and the
       control house (a building) with its door sill 0.4 m above the yard
       (1.558 m). A gauge on each.
   * - Flood wall
     - Four weirs (:ref:`sec:Weirs`) on the edges of the yard, crest
       2.3 m: the design level, 1.7 m, plus 0.6 m of freeboard.
   * - Pump
     - From the sump to the floodplain outside the wall
       (:ref:`sec:Pumps`); 0.05 m\ :sup:`3`/s up to a lift of 1.5 m,
       falling to 0 at 3 m; on at 0.8 m, off at 0.6 m.
   * - Outfall
     - A box culvert 0.6 x 0.6 m under the wall from the sump to a ditch
       (:ref:`sec:Culverts`), with a flap gate on the ditch end.
   * - River
     - Design flood: rising to 1.7 m at 1 h, held to 1.5 h, back to 0 m at
       2.5 h. Extreme flood: the same times, peak 2.6 m, 0.3 m over the
       wall.
   * - Rain
     - On the whole domain, a triangle peaking at 30 mm/h at 1 h, 37.5 mm
       in 2.5 h.

Five runs of 3 h: no works (baseline); the wall, pump and gated outfall
(walled); the same without the pump; the same with the gate left open;
and the walled site under the extreme flood (overtopped).

Results
-------

.. figure:: figures/substation.png
   :alt: Top: plan of the site with the wall, pads, control house, pump,
         outfall and gauges; the river levels and the rain against time.
         Bottom: water level at the lowest pad in the five runs; time each
         asset stood flooded in each run.
   :width: 100%

   The site and its floods. Top: the bed, the wall, the pads (T, B), the
   control house, the outfall and the pump, and the gauges; the river
   levels and the rain. Bottom: the water level at breaker_1, the lowest
   pad; the time each asset stood 0.01 m or more over its level.

.. list-table::
   :header-rows: 1
   :widths: 16 16 14 14 13 14 13

   * - Run
     - Assets flooded
     - Peak over B1, m
     - B1 flooded, h
     - Pumped, m\ :sup:`3`
     - Outfall net, m\ :sup:`3` (into / out of the yard)
     - Over the wall, m\ :sup:`3`
   * - baseline
     - all 6
     - 0.386
     - 0.92
     -
     -
     -
   * - **walled**
     - **none**
     - 0.000
     - 0
     - 267.0
     - 86.6 out
     - 0
   * - no pump
     - none
     - 0.000
     - 0
     -
     - 353.6 out
     - 0
   * - gate open
     - T1, B1, B2
     - 0.096
     - 0.72
     - 455.3
     - 156.8 in
     - 0
   * - overtopped
     - all 6
     - 1.313
     - 2.07 (to the end)
     - 422.9
     - 5411.3 out
     - 10682.7 in

An asset is flooded when the water stands 0.01 m or more above its
critical level; the rain alone leaves a film of about 1 mm on the pads.

- Without works the river floods the yard to its own level, and every
  asset is flooded for 0.66 to 0.92 h.
- The wall keeps the river out: no water crosses it. The pump and the
  outfall clear the rain that falls inside, and no asset is flooded. The
  gate is shut by the river from 0.33 to 2.13 h.
- Without the pump the outfall drains the rain once the river has fallen.
  The sump stands 0.07 m higher, and still no asset is flooded: for this
  rain the pump is not needed.
- With the gate left open the river comes in through the outfall, and the
  pads T1, B1 and B2 flood; T2 reaches its level but
  not 0.01 m over it.
- When the river overtops the wall the yard fills to the river level. Once
  the river falls, the wall holds the water in: at 3 h the yard still
  stands at 1.715 m and every asset is still flooded. Only the outfall and
  the pump drain it.

The checks are against numbers that do not come from the solver: the
river level in still water, the rain integrated by hand, the water in the
yard against the rain, the pump and the outfall (to round-off, which also
shows that the wall holds at its corners), the sign the flap gate allows,
the discharge of the pump curve and the free weir law. The water balance
of each run closes. The tests are in :doc:`TestCatalog`.

Not covered by this example: the access gate in the wall (the wall is
closed), a gate or stop-logs put up during the event (a crest in time,
``flume.weirs.<name>.crest_file``, :ref:`sec:Weirs`; not run here), a breach of the
wall (``flume.weirs.<name>.breach.*``, :ref:`sec:Weirs`; not run here), a pump outage for part of the event
(``flume.pumps.<name>.outage``, :ref:`sec:Pumps`; run on this site in the scenario runs of
:ref:`sec:ScenarioRuns`), loads on the wall, a built-in
count of the time each asset is flooded, and output that ERAD, the asset
fragility tool used by Krishnamoorthy et al. (2026), can read.
