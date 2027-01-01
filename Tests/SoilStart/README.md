# The starting soil water written by prepare_soil_start.py

## Purpose

Check `tools/prepare_soil_start.py` against FLUME. The tool steps the soil
layer and the lower store of `flume.soil_water` over the rain before a storm
and writes the grids of `flume.soil_water.initial_file` and
`flume.soil_water.lower_initial_file`. It is a second implementation, in
Python, of what FLUME does in C++. Here both get the same two days of rain
on closed, flat ground, and must end with the same water in every cell.

The tool is described in `tools/README.md` (Starting soil water from the
rain before a storm) and `Docs/sphinx_doc/Preprocessing.rst`.

## Files

| File | What it is |
| --- | --- |
| `run_soil_start_prep.py` | Writes the rain grids, the capacity and the return time of a case, and runs `prepare_soil_start.py` on them into `out/`. |
| `inputs_weeks` | 8 x 8 cells of 10 m, two days, steps of 60 s, a plotfile every day. |
| `check_soil_start.py` | Compares both stores of the first or last plotfile with the two grids, cell by cell. |
| `SoilStartTests.cmake` | The CTest definitions, included from the tools block of `Tests/CMakeLists.txt`. |

Three cases, `quarters`, `film` and `table`, all with a percolation of 2 mm/h, a deep
fraction of 0.25 and a depletion fraction of 0.3:

- **quarters:** the rain is on 2 x 2 cells of 40 m: 6 mm/h in the west and
  3 mm/h in the east for 6 h, none for 18 h, 2 and 8 mm/h for 3 h, none to
  the end. The capacity is 100 mm in the south half and 60 mm in the north,
  the return time 24 h in the west and 48 h in the east, so the four
  quarters differ. The evaporation, 0.5 mm/h, takes all the returned water.
- **film:** the rain and soil of the north-west quarter everywhere, with an
  evaporation of 0.1 mm/h, less than the return, so returned water stands on
  the ground and soaks in again in the next step.
- **table:** as `film`, with an evaporation that changes in time
  (`flume.evaporation.file` and `--evaporation-file`): 0.02, 0.25, 0 and
  0.05 mm/h, with each of the three changes inside a step of 60 s.

## Theory

The equations of the stores are in `Docs/sphinx_doc/theory/SourceTerms.rst`.
The two codes can agree only where FLUME moves no water between cells: the
ground is flat and closed, no soil layer fills, and the ground takes water
faster than it rains (conductivity 100000 mm/h). The tool runs with
`--returned soaks`, which keeps the returned water on its cell as FLUME does
here, and with FLUME's step of 60 s.

**Why a case of its own for the film:** a film that differs from cell to cell flows. With 0.1
mm/h of evaporation on the four quarters the stores next to a quarter's edge
move by 1e-4 mm, so the film is tested where it is uniform.

**Why the depth is added:** at the end of a step FLUME holds the water
returned in that step on the surface. The tool counts it with the lower
store, so none is lost at the start of the storm run; the check does the
same with the last plotfile, and in `film` it needs such water in every
cell.

## Data and acknowledgements

No data are downloaded; the rain and the soil are made up. The reduction of
the evaporation as the soil dries is Eq. 84 of Allen, R. G., Pereira, L. S.,
Raes, D. and Smith, M. (1998), *Crop evapotranspiration*, FAO Irrigation and
Drainage Paper 56, <https://www.fao.org/4/x0490e/x0490e00.htm>. Thanks to
the authors and to FAO for keeping it open to read. Nothing of it is
redistributed here.

## How to run

From the build directory:

```bash
ctest -R soil_start --output-on-failure
```

## Expected Results

- `soil_start_*_prep`: `PASS: the starting stores are written`.
- `soil_start_quarters`: 9.1 to 19.3 mm in the soil layer and 8.8 to 15.7 mm
  in the lower store; `soil_start_film`: 17.6 and 14.7 mm in every cell;
  `soil_start_table`: 17.2 and 14.1 mm. The
  largest difference of a cell is 1e-6 mm in double and 2e-6 mm in single
  precision (the grids have 6 decimals), against a tolerance of 1e-5 mm.
- `soil_start_used`: the grids of `quarters` in the stores of a new run at
  step 0.

## CTest

| Test | Ranks | Checks |
| --- | --- | --- |
| `soil_start_quarters_prep`, `soil_start_film_prep`, `soil_start_table_prep` | 1 | The tool runs and writes its five files. |
| `soil_start_quarters` | 2 | Both stores of FLUME after two days are the grids of the tool. |
| `soil_start_film` | 1 | The same, with returned water on the surface. |
| `soil_start_table` | 1 | The same as `soil_start_film`, with a table of evaporation rates. |
| `soil_start_used` | 1 | FLUME started through `soil_start.inputs` holds the grids at step 0. |

Labels `tools` (the `_prep` tests) and `regression` and `tools` (the others);
registered when the packages of `tools/` import.
