Testing
=======

Running the tests
-----------------

.. code-block:: bash

   ctest --test-dir build-rel --output-on-failure
   ctest --test-dir build-rel -L regression
   ctest --test-dir build-rel -R dam_break
   ctest --test-dir build-rel --output-on-failure --parallel 4

Every test runs in its own directory, ``<build>/Tests/run/<name>``, made
again at the start of the test, so tests can run in parallel
(``--parallel``). Each test counts its MPI ranks as its processors, and
``ctest`` starts no more at once than the level given. With Open MPI, also
pass ``--bind-to none`` in ``FLUME_MPIEXEC_PREFLAGS``, so that two runs are
not pinned to the same cores; the CI does both. Nothing is written into the
source tree.
Most tests have a time limit of 120 s. On a slow machine or in a Debug
build, configure with ``FLUME_TEST_TIMEOUT_SCALE`` (:doc:`Building`) to
multiply the limit of every FLUME test that sets one (the few with none
keep none); ``test_timeout_scale`` checks that it did.
``Tests/run_case.py`` runs the executable and then the check; the test fails
if either fails. A checked run that leaves ``water_balance.txt`` must also
keep its residual within the bound of :doc:`theory/WaterBalance`
(``Tests/check_balance.py``), and its log must hold a line after step 0,
unless the run stops at step 0 by design (it prints ``FLUME: 0 step(s)``).
A run that leaves no log says so in the test output. Without MPI only the
1-rank tests run: a 1-rank test that needs the output of a run on more ranks
is either registered as disabled (``ctest`` shows it as ``Not Run
(Disabled)``, for example ``abort_restart_version``) or not registered.

.. list-table::
   :header-rows: 1
   :widths: 18 82

   * - Label
     - Tests
   * - ``regression``
     - Runs whose output is checked against closed forms or pinned numbers.
   * - ``abort``
     - Runs that must stop with a non-zero exit code and a message naming
       the input.
   * - ``erf``
     - Runs of ``erf_exec``, registered only with ``FLUME_WITH_ERF=ON``
       (``Tests/ERF/ERFTests.cmake`` and the other ``Tests/ERF*`` folders),
       through ``Tests/run_case.py`` as for ``flume``. An ``erf`` test
       labelled ``abort`` must exit non-zero and print the message.
   * - ``swmm``
     - The EPA SWMM toolkit test (``Tests/SWMM``), the drainage network
       (``Tests/Sewer``) and the manhole rig (``Tests/Manhole``), registered
       only with ``FLUME_WITH_SWMM=ON``. They are also labelled
       ``regression`` or ``abort``. ``Tests/SewerPrep`` also needs SWMM.
   * - ``tools``
     - The Python tests of ``tools/tests`` (``tools_pytest``) and the cases
       that run FLUME on what the tools write. Most are registered only when
       ``pytest``, ``numpy``, ``scipy``, ``rasterio``, ``pyproj``,
       ``shapely``, ``geopandas`` and ``pandas`` import; the NetCDF tests
       also need ``netCDF4``; the design storms,
       the scenario runs and the unit-hydrograph inflows need ``numpy``
       only. CMake says which were left
       out.
   * - ``mpi``
     - The tests that run on 2 or more MPI ranks (``PROCESSORS`` of 2 or
       more), the tests that need one of them through a fixture (for
       example a 1-rank check of a 3-rank run's files), and
       ``test_mpi_label``; registered only with ``FLUME_MPI=ON``. The
       label is set at the end of ``Tests/CMakeLists.txt``.
       ``ctest -L '^mpi$'`` runs them, with the 1-rank set-up runs they
       need; the CI runs them in single precision.
   * - ``setup``
     - Some runs that only prepare the files of later tests (for example
       ``substation_setup``, ``erf_flume_town_setup``, and the altered ERF
       checkpoints of ``erf_flume_retitle_checkpoint`` and
       ``erf_flume_blank_line_checkpoint``); they check nothing of the
       solver. Other set-up runs carry ``regression`` or no label.

:doc:`Verification` gives the analytical cases and their errors;
:doc:`TestCatalog` lists every test.

Adding a test
-------------

``Tests/CMakeLists.txt`` has two helpers:

.. code-block:: cmake

   flume_add_regtest(<name> NPROCS <n> INPUTS <file> [ARGS <key=value>...]
                     [OUTPUT <regular expression>]
                     [NO_OUTPUT <regular expression>]
                     CHECK <command and its arguments>)

   flume_add_abort_test(<name> EXPECT <regular expression> ARGS <key=value>...)

The check command runs in the test's directory. With ``OUTPUT``, the output
of the run must also match the regular expression; with ``NO_OUTPUT`` it must
not match. Each takes one expression (join two with ``[\s\S]*``; a second
``OUTPUT`` replaces the first without a message); an argument a helper
does not take stops CMake. A new test is first shown
to fail against the defect it guards, or against a one-line change to the
code, and only then committed.

A case with its own files (decks, data, check script) lives in one folder
under ``Tests`` with a ``README.md``, as ``Tests/Rain`` and ``Tests/Raster``
do.

Continuous integration
----------------------

Three workflows run on every pull request to ``development``.

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Workflow
     - Jobs
   * - ``ci.yml``
     - GCC and Clang with MPI, and GCC Debug with AMReX's testing mode:
       build with warnings as errors, then every test. The Release rows
       run the tests in parallel; the Debug tests run one at a time, split
       in three parts on three runners (``ctest -I 1,,3``, ``-I 2,,3`` and
       ``-I 3,,3``),
       with every test's time limit multiplied by 3
       (``FLUME_TEST_TIMEOUT_SCALE=3``).
       The GCC rows also build EPA SWMM and run its test
       (``FLUME_WITH_SWMM=ON``); the Clang row builds the default
       configuration. No MPI with single
       precision: build and the 1-rank tests. MPI with single precision
       and AMReX's testing mode: build, then the tests labelled ``mpi``
       (``ctest -L '^mpi$'``). GCC with MPI and ERF built
       with FLUME (``FLUME_WITH_ERF=ON``): build, then every test. Windows
       with MSVC, no MPI, double precision and SWMM: build with warnings
       as errors, then the 1-rank tests. CUDA (Linux and Windows), HIP and
       SYCL: compile only. The jobs that run tests install Python 3.12 with
       ``numpy``, ``pytest``, ``netCDF4`` and the geospatial packages of
       ``tools_pytest`` at the versions pinned in
       ``.github/ci-requirements.txt``, so every ``tools`` test is
       registered there (``sewer_prep*`` only in the jobs with SWMM). They set ``FLUME_REQUIRE_PYTHON_TESTS=ON``: a
       package that does not import fails the job. The CI does not install
       the ``erad`` package, so the one test that needs it is skipped.
   * - ``style.yml``
     - ``codespell``, no tabs, no trailing whitespace, ``actionlint``.
   * - ``docs.yml``
     - This documentation, with warnings as errors.
