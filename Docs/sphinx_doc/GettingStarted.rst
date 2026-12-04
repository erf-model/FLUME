.. _sec:GettingStarted:

Getting started
===============

This page builds FLUME on its own and runs a dam break. It needs CMake 3.25
or newer and a C++20 compiler. MPI is optional and on by default; the run
below uses ``mpiexec``. :doc:`Building` gives the other builds:
inside ERF, on GPUs, and with the EPA SWMM drainage network.

1. Clone
--------

.. code-block:: bash

   git clone https://github.com/erf-model/FLUME.git
   cd FLUME
   git submodule update --init Submodules/ERF
   git -C Submodules/ERF submodule update --init --depth 1 Submodules/AMReX

2. Build
--------

.. code-block:: bash

   cmake -S . -B build-rel -DCMAKE_BUILD_TYPE=Release
   cmake --build build-rel -j 8

The executable is ``build-rel/flume``.

3. Run a case
-------------

``Tests/DamBreak/inputs`` holds still water 2 m and 1 m deep on the two sides
of a dam, on a flat bed between walls:

.. code-block:: text

   flume.n_cell        = 400 4
   flume.prob_hi       = 100.0 1.0
   flume.max_grid_size = 64
   flume.plot_file     = dam
   flume.stop_time     = 5.0

   flume.init.surface_elevation     = 2.0
   flume.init.dam_position          = 50.0
   flume.init.dam_surface_elevation = 1.0

Run it in a folder of its own:

.. code-block:: bash

   mkdir run-dam && cd run-dam
   mpiexec -n 2 ../build-rel/flume ../Tests/DamBreak/inputs flume.order=2

It takes a few seconds: 5 s of a dam break on 400 cells.

4. Look at the output
---------------------

==========================  ==================================================
File                        Contents
==========================  ==================================================
``dam00000``                AMReX plotfile of the initial state
``dam00355``                AMReX plotfile of the last step, step 355
``water_balance.txt``       stored water, what each source and boundary added
                            or removed, and the residual, at the first and
                            last steps and every ``flume.log_int`` steps
                            (:ref:`sec:WaterBalanceLog`); here only the stored
                            water and the residual, as the case has no
                            sources and walls all round
==========================  ==================================================

After 355 steps the run prints a line such as
``FLUME: water balance (m3): stored 150 (at step 0 150), residual ...``.
:doc:`Verification` compares this case with its exact solution.

5. Next steps
-------------

- :doc:`Running` adds terrain, buildings, friction and rain, and describes
  the outputs: flood maps, gauges, checkpoints.
- :doc:`Inputs` lists every key and :doc:`InputFiles` the file formats.
- :doc:`Preprocessing` writes the terrain and design-storm files from public
  US data.
- :doc:`Examples` are complete cases to copy and change.
- :doc:`Testing` runs the regression tests with CTest.
