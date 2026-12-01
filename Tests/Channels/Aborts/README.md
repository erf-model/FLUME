# Sub-grid channel inputs that stop the run

## Purpose

Check that every key of `flume.channels.*` and every check of a channel
file stops the run with a message that names the key, or the file and the
row. Each test runs the still-water deck of `Tests/Channels/StillWater`
for one step with one fault and expects the message
(`flume_add_abort_test`). The restart tests in section "Restart" of
`ChannelsTests.cmake` use the files of `Tests/Channels/Neal`.

## Files

| File | What is wrong |
| --- | --- |
| `one_row.txt` | A single row: a channel needs at least 2. |
| `outside.txt` | The second point is outside the domain. |
| `edge.txt` | The second point is on a cell edge in x. |
| `width.txt` | The first width is the cell size, 10 m. |
| `apart.txt` | The second cell is not beside the first. |
| `twice.txt` | The third row is in the cell of the first. |
| `high_bed.txt` | The first bed is above the floodplain bed of its cell, 3.45 m. |
| `buildings_one.asc` | A building map with the first channel cell a building. |
| `inflow_high.txt` | A hydrograph whose second discharge is above 1e6 m³/s. |

The other tests give a faulty key on the command line: see
`ChannelsTests.cmake`, section "Aborts", and the row `abort_channels_*` of
the test catalogue (`Docs/sphinx_doc/TestCatalog.rst`).

## Data and acknowledgements

No external data; every file is written by hand for these tests, and
nothing needs to be downloaded.

## How to run

From the build directory:

```bash
ctest -R abort_channels --output-on-failure
```

## Expected Results

Each run stops before its first step, and its output holds the expected
message. A test fails when the run completes or stops with another
message.

## CTest

`ChannelsTests.cmake`, section "Aborts": `abort_channels_<fault>`; section
"Restart": `abort_channels_restart_moved`, `_widened` and `_lowered`.
