# A network written by prepare_sewer.py, coupled to the surface

## Purpose

Check `tools/prepare_sewer.py` from the street lines to a coupled FLUME run.
The script lays a storm sewer under two streets, sizes it by the rational
method, and writes `network.inp`, `nodes.txt`, `pipes.csv` and
`sewer.inputs`. The check works out the layout by hand and the pipes again
from the rules of `tools/README.md`, without the code of
`tools/flume_prep/sewer.py`, and compares every pipe. FLUME then runs on
the files the script wrote, in both exchange modes, with rain at the
design intensity. The run must couple each manhole in its own cell, keep
the manhole under a building off the surface, and close its water balance.

The bed is a plane that falls to the west and to the south, and the
building stands on the manhole at the north end of the side street. A cell
read as (j, i), a grid read north side down, or a node half a cell off
changes a printed value. The tools are described in `tools/README.md`, and
the coupling of FLUME to EPA SWMM in `Docs/sphinx_doc/Inputs.rst`
(`flume.sewer.*`, `flume.drains.*`).

## Files

| File | What it is |
| --- | --- |
| `streets.geojson` | Two street centrelines in EPSG:26918 with `highway = residential`. `main` runs west to east along y = 22.5 m from x = -10 m to 210 m, past both ends of the domain. `cross` runs south to north along x = 102.5 m from y = -5 m to 50 m. Coordinates are metres from (500000, 4500000). |
| `prepare_sewer_case.py` | Writes `bed.asc` (the plane 10 + 0.01 (x - 500000) + 0.004 (y - 4500000) m at the cell centres, to 4 decimals) and `buildings.asc` (8 m in cell (20, 8), 0 elsewhere). Runs `prepare_sewer.py` for `--exchange overflow` and `--exchange head`, then checks each pipe of `pipes.csv` and the cells of `nodes.txt` against the values below. |
| `inputs` | 40 x 9 cells of 5 m from (500000, 4500000), boxes of 16 cells (3 boxes), closed on all sides. Rain of 180 mm/h for 1800 s, the length of the SWMM run. The tests give the two grids and `FILE=<prep>/<mode>/sewer.inputs`. |
| `check_sewer_prep.py` | Checks a run: the node lines FLUME prints, the water balance, SWMM's report and the volumes FLUME prints (below). |
| `SewerPrepTests.cmake` | The CTest definitions, included from the tools block of `Tests/CMakeLists.txt` when `FLUME_WITH_SWMM` is on. |

The layout by hand, with `--max-pipe-length 50`:

- `main` crosses `cross` at x = 102.5 m. West of the crossing, 102.5 m is
  cut into 3 pieces of 34.17 m; manholes go at x = 0, 34.17, 68.33 and
  102.5 m, in cells (0, 4), (6, 4), (13, 4) and (20, 4). East of it, 97.5 m
  is cut into 2 pieces of 48.75 m; manholes go in cells (20, 4), (30, 4) and
  (39, 4). `cross` gives 22.5 m to each side of the crossing; its manholes
  go in cells (20, 0), (20, 4) and (20, 8).
- A link is the longer of its street length and the distance between the
  two cell centres. The link from (20, 4) to (30, 4) is 50 m, and the link
  from (0, 4) to (6, 4) is 34.17 m.
- The outfall is the lowest manhole on the domain edge: (0, 4), at 10.115 m.
  Every other manhole drains along the street to it.
- The building cell (20, 8) keeps its junction in `network.inp`. It is
  not in `nodes.txt`, it has no inlet, and it drains no area. Its cells go
  to the next nearest manhole.

The pipes, from the leaves down, by the rules of `tools/README.md`
(C = 1, i = 180 mm/h, cover 1 m, least slope 0.001, n = 0.013):

| From | To | Length (m) | Area (m2) | Q (m3/s) | D (m) | Inverts (m) |
| --- | --- | --- | --- | --- | --- | --- |
| (39, 4) | (30, 4) | 48.75 | 1125 | 0.05625 | 0.3048 | 10.7602 to 10.3102 |
| (30, 4) | (20, 4) | 50 | 3150 | 0.1575 | 0.381 | 10.2340 to 9.7340 |
| (20, 0) | (20, 4) | 22.5 | 725 | 0.03625 | 0.381 | 9.6540 to 9.6315 |
| (20, 8) | (20, 4) | 22.5 | 0 | 0 | 0.3048 | 9.8902 to 9.8102 |
| (20, 4) | (13, 4) | 34.17 | 5225 | 0.26125 | 0.5334 | 9.4791 to 9.2316 |
| (13, 4) | (6, 4) | 35 | 6750 | 0.3375 | 0.5334 | 9.2316 to 8.8816 |
| (6, 4) | (0, 4) | 34.17 | 9000 | 0.45 | 0.6096 | 8.8054 to 8.5054 |

The pipe from (20, 0) is 0.381 m and not 0.3048 m. The bed rises from
(20, 0) to (20, 4), so the pipe runs at the least slope, 0.001. At that
slope 0.3048 m carries 0.0319 m3/s, less than its 0.03625 m3/s, and 0.381 m
carries 0.0578 m3/s. The pipe from (20, 4) has its crown at that of the
pipe from (20, 0), the lowest crown into it. All 9000 m2 of the domain
reach the outfall.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The two streets, the bed
and the building are synthetic, written for this test. For real places,
`tools/prepare_sewer.py --download` reads streets from OpenStreetMap
(© OpenStreetMap contributors, under the Open Database License,
<https://www.openstreetmap.org/copyright>) through the Overpass API; see
`tools/README.md`.

## How to run

From the build directory (the tests are registered when FLUME is built
with `-DFLUME_WITH_SWMM=ON` and the packages of `tools/` import):

```bash
ctest -R sewer_prep --output-on-failure
```

By hand, from an empty directory:

```bash
python3 <repo>/Tests/SewerPrep/prepare_sewer_case.py prep <repo>/tools
```

```bash
mpiexec -n 3 <build>/flume <repo>/Tests/SewerPrep/inputs flume.bed.file=prep/bed.asc flume.buildings.file=prep/buildings.asc FILE=prep/overflow/sewer.inputs
```

Then, in the directory of the run, with the output of the run saved as
`run.out`:

```bash
python3 <repo>/Tests/SewerPrep/check_sewer_prep.py overflow prep
```

For head mode, use `prep/head/sewer.inputs` and `head`.

## Expected Results

| Test | Result |
| --- | --- |
| `sewer_prep` | Both networks: the 7 pipes worked out again by the rules (lengths, diameters, inverts, areas to 1e-9; Q to 1e-12), 1 barrel each, and the same pipes against the literal table above (inverts to 5e-5, its 4 decimals); `nodes.txt` holds the 6 manholes that take water, not (20, 8), each at the centre of its cell, and `sewer.inputs` has an inlet at that centre for each. |
| `sewer_prep_overflow` | 6 junctions coupled in their cells, J7 (the building cell) not; 810 m3 of rain; water balance residual 2.0e-13 m3; 222.5 m3 taken by the inlets and none returned: no junction floods at the design rain. SWMM's External Inflow (222 m3) is the volume given less half the last step's inflow, to the 1 m3 of its report. 216 m3 leave by the outfall O1. |
| `sewer_prep_head` | The same coupling, and each junction's rim outfall in its cell. 181.5 m3 taken by the inlets; 83.2 m3 enter the network from ponded cells through the manhole orifices (net out of the rim outfalls -83.2 m3, equal to the sum of the rates of `sewer_exchange.txt`; the check asks for -90 to -75 m3). Residual 1.8e-13 m3. 257 m3 leave by O1. |

SWMM's own flow routing continuity error is -1.21 % in overflow mode and
-1.07 % in head mode, with dynamic wave routing at a 1 s step. The check
allows 2 %. FLUME's volumes are checked to 1e-9.

The run with one box per rank (`fabarray.mfiter_tile_size = 1024 1024
1024`) and the run with tiles of 8 x 4 give the same water balance to all
printed digits, with SNaN fills and invalid, zero and overflow traps.

Six one-line changes to `tools/` each fail `sewer_prep`: crown matching
dropped, the building grid ignored, the building grid read north side
down, the node x moved by half a cell, the rational flow halved, and the
link length taken as the centre distance only. Two changes to the files of
a run each fail the run tests, and so do the manhole orifices raised by 5 m in head mode (the net volume falls out of -90 to -75 m3). A network sized for 18 mm/h with small
pipes floods: 51 m3 are returned to the surface, and J7 overflows off the
surface. J7 written into `nodes.txt` stops FLUME: a node in a building
cell.

## CTest

`sewer_prep` (label `tools`), and `sewer_prep_overflow` and
`sewer_prep_head` (labels `regression` and `tools`, 3 ranks), which need
the first.
