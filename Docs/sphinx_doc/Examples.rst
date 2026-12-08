.. _sec:Examples:

Examples
========

Each example is a complete case in ``Tests/``, with its inputs, the scripts
that prepare and plot it, and a ``README.md``. The examples show how the
pieces work together; the cases compared with measurements or with another
solver are under :doc:`Verification`.

.. grid:: 1 2 2 2
   :gutter: 3

   .. grid-item-card:: Coupled storm over a catchment
      :link: CoupledExample
      :link-type: doc

      FLUME inside ERF, with the rain of ERF's microphysics; coupled, replayed
      and hyetograph runs of the same storm.

   .. grid-item-card:: The storm's rain over buildings
      :link: TownExample
      :link-type: doc

      A chain of two runs: the storm on 250 m cells, then a town of 100
      buildings on 2.5 m cells.

   .. grid-item-card:: Gowanus: rain on real streets and buildings
      :link: GowanusExample
      :link-type: doc

      A square kilometre of Gowanus, Brooklyn, from lidar terrain and building
      footprints, with gauges at street-flood sensors.

   .. grid-item-card:: A king tide and rain on a coastal town
      :link: TideRainExample
      :link-type: doc

      Outfalls with flap gates that shut at high tide; compound coastal
      flooding.

   .. grid-item-card:: Flood protection of a substation
      :link: SubstationExample
      :link-type: doc

      A river in flood and rain on a site with a flood wall, a sump pump and a
      flap gate; how long each asset stands flooded in five runs.

   .. grid-item-card:: One storm on a burned catchment
      :link: BurnScarExample
      :link-type: doc

      A steep valley unburned, burned at low and high severity, and half
      burned; the peak outflow and how long a road and two assets flood.

   .. grid-item-card:: A burned basin under a real storm
      :link: LasFloresExample
      :link-type: doc

      Las Flores Canyon in the Eaton Fire scar, set up from open US data,
      under the storm of February 2025 and a 2-year storm, burned and not.
