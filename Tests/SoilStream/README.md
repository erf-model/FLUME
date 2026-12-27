# Groundwater-to-stream tests

## Purpose

Check the lower soil stores that drain to stream cells
(`flume.soil_water.stream_file`): the outflow of the lower store of every cell
of a slope enters the surface water of the stream cells of that slope, on the
same step. The stores and the water each stream cell receives are checked
against their closed forms, a run with rain, flow, a conductivity map and
buildings for its water balance and for the water of each slope, and runs on
other boxes, ranks and tiles and restarts for the same values to the bit.
Every malformed file or mismatched restart stops the run with a message naming
the key. The model is in `Docs/sphinx_doc/theory/SourceTerms.rst` (Groundwater
to the streams) and the input in `Docs/sphinx_doc/Inputs.rst`.

## Files

| File | What it is |
| --- | --- |
| `check_soil_stream.py` | Reads every plotfile of a run and checks it: the closed form of stores that drain with no rain, summed over each slope (`--drain`), the first step from a dry start (`--first-step`), and the water of each slope added up (`--ledger`; with `--lateral` that of the domain). The numbers of `--drain` and `--first-step` are computed from the keys and the grids, not from the solver; `--ledger` compares the solver's own fields. |
| `zone_slopes.asc` | 8 x 8 cells for the decks of `Tests/SoilWater`: slopes 3 (one stream cell), 7 (two) and 40 (one cell alone), and 23 cells of none. The numbers have gaps, and the slopes cross the boxes. |
| `two_slopes.asc` | The same grid with a slope of two stream cells, which sets the first step, and one of one. |
| `rough_slopes.asc` | 4 x 4 cells of 40 m for the rough bed of `soil_lateral_valley_cells`: two slopes and a corner of none. |
| `streets_slopes.asc` | 40 x 40 cells for `Tests/Infiltration/inputs_balance`: two slopes that drain to the cells along x = 0, and a corner of none. |
| `streets_slopes_other.asc` | The same with one more stream cell, for a restart that must stop. |
| `bad_not_whole.asc`, `bad_too_large.asc`, `bad_no_stream.asc`, `zero_slopes.asc`, `all_stream.asc` | Files that must stop the run. |
| `SoilStreamTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

The other inputs are the decks and `zone_*.asc` grids of `Tests/SoilWater` and
the deck, the conductivity map, the buildings and the hyetograph that
`soil_water_balance` uses (`Tests/SoilWater/README.md`), and
`Tests/SoilLateral/inputs_pulse`.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The grids are synthetic,
written for these tests.

## How to run

From the build directory:

```bash
ctest -R soil_stream --output-on-failure
```

By hand, from an empty directory:

```bash
Z=<repo>/Tests/SoilWater
mpiexec -n 3 <build>/flume $Z/inputs_drain_files \
    flume.soil_water.capacity_file=$Z/zone_capacity.asc \
    flume.soil_water.initial_file=$Z/zone_initial.asc \
    flume.soil_water.percolation_file=$Z/zone_percolation.asc \
    flume.soil_water.return_time_file=$Z/zone_return_time.asc \
    flume.soil_water.deep_fraction_file=$Z/zone_deep_fraction.asc \
    flume.soil_water.lower_initial_file=$Z/zone_lower_initial.asc \
    flume.soil_water.stream_file=<repo>/Tests/SoilStream/zone_slopes.asc
python3 <repo>/Tests/SoilStream/check_soil_stream.py swd \
    --slopes <repo>/Tests/SoilStream/zone_slopes.asc \
    --drain $Z/zone_capacity.asc $Z/zone_initial.asc $Z/zone_percolation.asc \
    $Z/zone_return_time.asc $Z/zone_deep_fraction.asc $Z/zone_lower_initial.asc
```

## Expected Results

| Test | Result |
| --- | --- |
| `soil_stream_drain` | every store on its closed form, and each stream cell with the outflow of its slope; worst error 0.06 of the tolerance |
| `soil_stream_first_step`, `_short` | the step of the root of the rain-limited step with the inflow of the stream cell |
| `soil_stream_balance`, `soil_stream_lateral` | the water balance closes to round-off, and the water of each slope (with `lateral`, of the domain) adds up; worst error 0.002 of the tolerance |
| `soil_stream_valley` | the water of the domain adds up with `valley_width` as well |
| `soil_stream_drain_boxes`, `soil_stream_balance_boxes` | every value of every cell that of the run on other boxes and ranks; without MPI, `soil_stream_drain_boxes` is held to the closed forms instead |
| `soil_stream_restart_np3_np3`, `_np2_np4` | the plotfiles of the run without a restart, to the bit |
| `abort_soil_stream_*` | the run stops with the message that names the key |

The numbers are what the runs give in double precision, not the bounds the
checks use.

## CTest

`soil_stream_drain`, `soil_stream_drain_boxes`, `soil_stream_first_step`,
`soil_stream_first_step_short`, `soil_stream_balance`,
`soil_stream_balance_boxes`, `soil_stream_lateral`, `soil_stream_valley`,
`soil_stream_restart_np3_np3`, `soil_stream_restart_np2_np4` and the
`abort_soil_stream_*` tests. They run on 1 to 4 ranks.
