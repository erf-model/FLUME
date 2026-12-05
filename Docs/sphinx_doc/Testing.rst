Testing
=======

Running the tests
-----------------

.. code-block:: bash

   ctest --test-dir build-rel --output-on-failure
   ctest --test-dir build-rel -L regression
   ctest --test-dir build-rel -R dam_break

Every test runs in its own directory, ``<build>/Tests/run/<name>``, made
again at the start of the test. Nothing is written into the source tree.
``Tests/run_case.py`` runs the executable and then the check; the test fails
if either fails. A checked run that leaves ``water_balance.txt`` must also
keep its residual within the bound of :doc:`theory/WaterBalance`
(``Tests/check_balance.py``), and its log must hold a line after step 0,
unless the run stops at step 0 by design (it prints ``FLUME: 0 step(s)``).
A run that leaves no log says so in the test output. Without MPI only the
1-rank tests are registered.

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
       through ERF's CTest helpers (``Tests/ERFTestHelpers.cmake`` of
       ``FLUME_ERF_DIR``). An ``erf`` test labelled ``abort`` checks the
       message only, as ERF's helper does, not the exit code.
   * - ``swmm``
     - The EPA SWMM toolkit test (``Tests/SWMM``) and the drainage network
       (``Tests/Sewer``), registered only with ``FLUME_WITH_SWMM=ON``. They
       are also labelled ``regression`` or ``abort``.

:doc:`Verification` gives the analytical cases and their errors;
:doc:`TestCatalog` lists every test.

Adding a test
-------------

``Tests/CMakeLists.txt`` has two helpers:

.. code-block:: cmake

   flume_add_regtest(<name> NPROCS <n> INPUTS <file> [ARGS <key=value>...]
                     [OUTPUT <regular expression>]
                     CHECK <command and its arguments>)

   flume_add_abort_test(<name> EXPECT <regular expression> ARGS <key=value>...)

The check command runs in the test's directory. With ``OUTPUT``, the output
of the run must also match the regular expression. A new test is first shown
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
       build with warnings as errors, then every test. The two GCC rows
       also build EPA SWMM and run its test (``FLUME_WITH_SWMM=ON``); the
       Clang row builds the default configuration. No MPI with single
       precision: build and the 1-rank tests. GCC with MPI and ERF built
       with FLUME (``FLUME_WITH_ERF=ON``): build, then every test. CUDA, HIP
       and SYCL: compile only.
   * - ``style.yml``
     - ``codespell``, no tabs, no trailing whitespace, ``actionlint``.
   * - ``docs.yml``
     - This documentation, with warnings as errors.
