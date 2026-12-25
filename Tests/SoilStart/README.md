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
| `run_soil_start_prep.py` | Writes the rain grids, the capacity and the return time, and runs `prepare_soil_start.py` on them into `out/`. |
| `inputs_weeks` | 8 x 8 cells of 10 m, two days, steps of 60 s, a plotfile every day. |
| `check_soil_start.py` | Compares both stores of the first or last plotfile with the two grids, cell by cell. |
| `SoilStartTests.cmake` | The CTest definitions, included from the tools block of `Tests/CMakeLists.txt`. |

The rain is on 2 x 2 cells of 40 m: 6 mm/h in the west and 3 mm/h in the
east for 6 h, none for 18 h, 2 and 8 mm/h for 3 h, none to the end. The
capacity is 100 mm in the south half and 60 mm in the north, the return time
24 h in the west and 48 h in the east, so the four quarters differ. The
percolation is 2 mm/h, the deep fraction 0.25, the evaporation 0.5 mm/h with
a depletion fraction of 0.5.

## Theory

The equations of the stores are in `Docs/sphinx_doc/theory`. The two codes
can agree only where FLUME moves no water between cells, so the ground is
flat and closed, no soil layer fills, and the ground takes water faster than
it rains (conductivity 100000 mm/h). The tool runs with `--returned soaks`,
which keeps the returned water on its cell as FLUME does here, and with
FLUME's step of 60 s.

**Why the depth is added:** at the end of a step FLUME holds the water
returned in that step on the surface. The tool counts it with the lower
store, so none is lost at the start of the storm run; the check does the
same with the last plotfile.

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

- `soil_start_prep`: `PASS: the starting stores are written`.
- `soil_start_weeks`: 8.3 to 18.1 mm in the soil layer and 8.4 to 14.9 mm in
  the lower store; the largest difference of a cell is 1e-6 mm in double
  and 2e-6 mm in single precision (the grids have 6 decimals), against a
  tolerance of 1e-5 mm.
- `soil_start_used`: the same grids in the stores of a new run at step 0.

## CTest

| Test | Ranks | Checks |
| --- | --- | --- |
| `soil_start_prep` | 1 | The tool runs and writes its four files. |
| `soil_start_weeks` | 2 | Both stores of FLUME after two days are the grids of the tool. |
| `soil_start_used` | 1 | FLUME started from the grids holds them at step 0. |

Labels `tools` (the first) and `regression` and `tools` (the others);
registered when the packages of `tools/` import.
