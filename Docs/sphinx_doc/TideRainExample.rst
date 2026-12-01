.. _sec:TideRainExample:

Example: a king tide and rain on a coastal town
===============================================

This example shows compound coastal flooding: heavy rain that falls at the
top of a king tide. A low-lying town drains to a tidal creek through
outfalls with flap gates. At mean tide the outfalls carry the rain away. At
high tide the creek stands above the town's drains, the gates shut, and the
rain is held in the streets until the tide falls. The town is synthetic and
stands for no real place. The files are in ``Tests/TideRain``; its
``README.md`` gives the details.

The town
--------

The domain is 1000 m from the sea inland by 800 m, on 100 x 80 cells of
10 m, with elevations on mean sea level. A beach and a dune ridge at 2.5 m
front the sea. Behind them a lowland at 1.0 to 1.8 m, the old marsh, holds
the town, with buildings of 40 m on blocks of 80 m. An upland rises from
2.0 m at x = 400 m and sends its rain down into the town. A creek 20 m wide
crosses the town to the sea between banks at 2.0 m, 0.4 m above the highest
tide, so the tide can reach the town only through the drains.

Eight outfalls (:ref:`sec:Culverts`), 5 m wide and 1 m high, drain the
lowland through the banks. Each takes the water from an inlet pit with its
bed at 0.5 m and has a flap gate on its creek end
(``flume.culverts.<name>.flap_gate = 1``). The sea is a ``stage`` boundary
following half a tide of 12.42 h, from mean level (0.35 m) to 1.60 m at
3.1 h and back. The rain is a triangle peaking at 25 mm/h at high water,
75 mm in 6 h. The creek brings the runoff of the hills, 15 m\ :sup:`3`/s
at its peak, through a ``discharge`` boundary.

Four runs: the tide alone; the rain at mean sea level; the rain at the king
tide (compound); and the compound run with the gates left open.

Results
-------

.. figure:: figures/tide_rain.png
   :alt: Top: plan of the town with outfalls and gauges; sea, creek and rain
         against time; depth at the lowland gauge for the three runs with
         rain. Bottom: largest depth over each run with rain.
   :width: 100%

   The town and its floods. Top: the bed, buildings, outfalls and gauges;
   the sea levels, the creek in the compound run and the rain; the depth at
   the lowland gauge. Bottom: the largest depth over the runs with rain,
   0.15 m or more.

.. list-table::
   :header-rows: 1
   :widths: 20 20 20 20 20

   * - Run
     - Flooded area, m\ :sup:`2`
     - Lowland gauge peak, m
     - Largest depth, m
     - Net through outfalls, m\ :sup:`3`
   * - tide only
     - 0
     - 0
     - 0
     - 0
   * - rain only
     - 100
     - 0.097
     - 0.151
     - 48688 out
   * - **compound**
     - **83200**
     - **0.499**
     - **0.525**
     - 48689 out
   * - no gates
     - 108700
     - 0.591
     - 0.612
     - 48689 out

The flooded area is the open lowland whose largest depth is 0.15 m or more,
about a kerb height.

- The tide alone floods nothing: the gates shut on it and no water passes
  an outfall.
- The rain alone floods one cell to 0.15 m: the creek stays below the pits,
  so the outfalls drain the rain as it falls.
- Together they flood 83200 m\ :sup:`2`. The gates are shut from 0.2 h to
  3.8 h. The rain collects in the lowland until the falling creek drops
  below the water in the town, and the gauge peaks at 0.50 m at 3.9 h,
  after high water.
- With the gates open the tide also comes in through the outfalls, up to
  22660 m\ :sup:`3` net, and 31 % more area floods.
- In each run with rain the outfalls drain 48688 to 48689 m\ :sup:`3` by
  the end: the gates delay the drainage, they do not stop it.

The water balance of each run closes. The tests are in
:doc:`TestCatalog`.
