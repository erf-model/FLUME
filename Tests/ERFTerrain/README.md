# The bed from ERF's terrain

## Purpose

Check `flume.bed.erf_terrain = 1`: inside ERF, FLUME takes its bed from
ERF's terrain instead of `flume.bed.*`. ERF hands FLUME the heights of its
mesh nodes (`z_phys_nd`). Each flood cell lies under one atmospheric column
and takes the bilinear surface through the four ground nodes of that
column, at the cell's centre (`terrain_to_flood`,
`Source/ERFEngine/FLUME_ERFFloodEngine.cpp`). A bilinear terrain is then
reproduced exactly, whatever `erf.flood.grid_ratio` and wherever the flood
grid's columns start. The key is described in
`Docs/sphinx_doc/Running.rst` (FLUME inside ERF) and
`Docs/sphinx_doc/Inputs.rst`.

ERF reads a terrain table (`read_custom_terrain`, `ERF_ProbCommon.H`) at
1e-3 m past each node in x and in y, and holds the last value beyond the
table. So the nodes, and the flood bed, are the table's surface at
(x + 1e-3, y + 1e-3), and the tables here run one spacing past the domain.

## Files

| File | What it is |
| --- | --- |
| `make_tables.py` | Writes the two terrain tables in ERF's format (nx, ny, the x values, the y values, the heights with y varying fastest), points every 2 m from x = -2 to 66 m and y = -2 to 10 m. With `--check` it compares the files in the repository with what it would write. Python standard library only. |
| `plane.txt` | The plane z = 1 - 0.01 x of `Tests/ERF`. |
| `twist.txt` | The bilinear surface z = 1 - 0.01 x + 0.005 y + 0.0005 x y, which is not a plane. |
| `inputs_terrain` | `Tests/ERF/inputs_erf` with `erf.terrain_type = StaticFittedMesh` and `erf.terrain_poisson_solver = mlmg` (the anelastic projection on a terrain-fitted mesh; FLUME's ERF build has no FFT). |
| `flume_terrain` | `Tests/ERF/flume_plane` with `flume.bed.erf_terrain = 1` in place of the bed keys. |
| `check_terrain_bed.py` | Checks every flood plotfile's bed against z = a + b x + c y + d x y at (x + 1e-3, y + 1e-3) of each cell centre; optionally compares bed, depth and discharges with a reference run, copies the run's output for a restart check, and runs a further command (`check_coupled.py`). Its docstring gives each option. |
| `ERFTerrainTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

## Data and acknowledgements

No external data are used. Both terrain tables are synthetic and written by
`make_tables.py`.

## How to run

ERF must be built with FLUME (`-DFLUME_WITH_ERF=ON`). From the build
directory:

```bash
ctest -R "erf_terrain|erf_flume_terrain|bed_erf_terrain" --output-on-failure
```

By hand, from an empty directory:

```bash
mpiexec -n 2 <build>/ERF/Exec/erf_exec <repo>/Tests/ERFTerrain/inputs_terrain \
    FILE=<repo>/Tests/ERFTerrain/flume_terrain \
    erf.terrain_file_name=<repo>/Tests/ERFTerrain/twist.txt \
    "geometry.is_periodic=0 0 0" ylo.type=SlipWall yhi.type=SlipWall \
    max_step=8 erf.check_int=-1 erf.plot_int_1=8 erf.flood.plot_int=8
python3 <repo>/Tests/ERFTerrain/check_terrain_bed.py flood \
    --surface 1.0 -0.01 0.005 0.0005
```

## Expected Results

In double precision:

- **Bilinear terrain, level 0, ratio 2.** Every cell's bed is the twisted
  surface to 3.3e-16 m. The column means of ERF's plotfile match FLUME's
  cells to 2.2e-16 m.
- **Refined patch, level 1, ratio 3.** The flood grid covers x 8 to 24 m and
  y 2 to 6 m (48 x 12 cells), an odd ratio with columns that do not start
  at 0. The bed is the same surface to 3.3e-16 m.
- **Flat terrain** (`erf.terrain_type = None`). The bed is 0 exactly.
- **Rain on the plane.** The bed from `plane.txt` is the plane 1e-5 m
  lower (0.01 x 1e-3 m), to 2.2e-16 m. Over 600 steps, depth and
  discharges match the stand-alone run on that plane to 1e-16. The flood
  is not identical to the bit, because the bed differs from the plane's by
  round-off. A restart from step 300 gives the first run's files to the
  bit.

## CTest

Sixteen tests, in `ERFTerrainTests.cmake`, label `erf`; each takes under
2 s:

- `erf_terrain_tables`: the tables are those `make_tables.py` writes.
- `erf_flume_terrain_twist` (2 ranks), `erf_flume_terrain_patch`
  (4 ranks), `erf_flume_terrain_flat` (1 rank): the bed against the
  closed form, to 1e-12 m (0 for the flat terrain), and FLUME's report
  that it took the bed from ERF.
- `erf_terrain_plane_standalone` (fixture) and `erf_flume_terrain_plane`
  (2 ranks): bed to 1e-12 m, depth and discharges to 1e-14, column means,
  and the restart to the bit.
- `abort_bed_erf_terrain_standalone` and nine
  `abort_erf_flume_bed_erf_terrain_*` tests: a value other than 0 or 1,
  the key in a stand-alone run, with `flume.bed.elevation`, `.slope`,
  `.continue_slope`, `.bowl_depth`, `.file` or `.noise`, and with
  `erf.terrain_type = MovingFittedMesh` or `ImmersedForcing`. Each must
  stop with the message that names the key.

Each test of the bed was run against a one-line change of the source
before it was kept:

| Change | Tests that fail |
| --- | --- |
| Each cell given its column's mean (weights 1/2) | `twist`, `patch`, `plane` |
| Weights of x and y swapped in one term | `twist`, `patch`, `plane` |
| Column offset of the flood grid dropped | `patch` |
| Weight without the half cell (`2 (i - ic r)` for `2 (i - ic r) + 1`) | `twist`, `patch`, `plane` |
| One node of the second node level, not the ground | `flat`, `twist`, `patch`, `plane` |
| Bed set to 1 m instead of copied from ERF | `flat`, `twist`, `patch`, `plane` |
