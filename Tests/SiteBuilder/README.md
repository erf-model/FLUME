# A run laid out by the site builder

## Purpose

Check `tools/prepare_site.py` through to a FLUME run. The tool lays out a
run around a site: the domain, the rivers that enter it as inflows of
their GEOGLOWS reach, and the side they leave through as a `normal_depth`
boundary. Here it reads a synthetic river network whose crossings of the
domain edge are known by construction;
`tools/prepare_gauges.py` then reads the sites file it wrote, on synthetic
GEOGLOWS records, and FLUME runs on the keys of both tools. No value
passes by hand from one tool to the next. The check compares the crossings
with their known places and the run with what must hold for any correct
layout: each inflow volume, and the steady outflow equal to the sum of
the inflows. Those hold for any outflow slope, so the volume stored at
the end, which the slope sets, is compared with a regression value. The
case runs three times: with the whole east side as outflow; with
`--outflow-width 60`, where FLUME reads the range the tool writes; and
with `--gauges-source usgs`, where the inflow of one river comes from a
synthetic USGS gauge, scaled by the ratio of the contributing areas. The
tool is described in `tools/README.md` (A site: domain
and river boundaries) and `Docs/sphinx_doc/Preprocessing.rst`.

## Files

| File | What it is |
| --- | --- |
| `rivers.geojson` | Four reaches in longitude and latitude with `LINKNO`, `DSLINKNO`, `strmOrder` and the contributing areas `USContArea` and `DSContArea` (m^2, the same at both ends of a reach: 90, 100, 100 and 10 km^2 for 760000001 to 760000004), written by `make_site_case.py`. On EPSG:26914: reach 760000001 runs east along y = 4787020 to (719980, 4787020); reach 760000004 comes south along x = 719960 and joins there; reach 760000002 takes both to (720300, 4786940); reach 760000003 carries on. Reaches 760000002 and 760000004 are stored with their vertices running upstream. |
| `data/geoglows/` | Two synthetic GEOGLOWS retrospective records, in the form `prepare_gauges.py` keeps a download: 2 m^3/s for reach 760000001 and 1 m^3/s for reach 760000004, every hour of 21 and 22 June 2024. |
| `data/usgs-gauges/` | A synthetic record of the USGS gauges of the search box, in the form `prepare_site.py --gauges-source usgs` keeps a download: one gauge, USGS-99000001, at (720050, 4787002.5) on reach 760000002 inside the domain, drainage area 38.61 mi^2 (100.0 km^2), with discharge and gage-height series over June 2024 and a gauge datum of 30 ft on NAVD88. |
| `data/usgs/` | Its two synthetic records for 22 June 2024 00:00 to 01:00, in the form `prepare_gauges.py` keeps a download: 2 / 0.9 m^3/s (in ft^3/s) and a gage height of 1 ft, every 15 minutes. |
| `make_site_case.py` | Writes the four above. They are in the repository; run it only to change the case. |
| `run_site_tools.py` | Runs `prepare_site.py` (site (720000, 4787000), cells of 5 m, margin 100 m, outflow slope 0.005), then `prepare_gauges.py` with the grid options of `commands.txt` and the `sites.txt` it wrote, for 22 June 2024 00:00 to 01:00, and joins `site.inputs` and `gauges.inputs` into `run.inputs`. A fourth argument is given to `--outflow-width`, or with `gauge` the gauge options: `--gauges-source usgs --gauge-search 0 --gauge-period` (the hour of the run) `--data data`. |
| `inputs` | The rest of the deck: a dry plane that falls 0.005 towards the east, Manning 0.03, to 3600 s, boxes of 16 cells. |
| `check_site_builder.py` | The checks (below). |
| `SiteBuilderTests.cmake` | The CTest definitions, included from the tools block of `Tests/CMakeLists.txt`. |

The layout that must come out: 40 x 40 cells of 5 m from (719900, 4786900).
Reach 760000001 enters through the west side at (719900, 4787020); reach
760000004 through the north side at (719960, 4787100); reach 760000002
leaves through the east side at

$$y = 4787020 - 80 \cdot \frac{720100 - 719980}{720300 - 719980} = 4786990.$$

The checks:

1. `site.txt`: the grid; the three crossings, each with its reach, its
   side and its point within 1 mm (the reaches pass through longitude and
   latitude); the east side one `normal_depth` segment of slope 0.005,
   in `site.txt` and as keys in `run.inputs`. With the width the segment
   is `out_760000002` with range 4786960 to 4787020, 60 m about the
   crossing on cell lines.
2. `sites.txt`: each inflow carries its reach's own GEOGLOWS id, as a line.
3. The run: `inflow_in_760000001` = 7200 m^3 and `inflow_in_760000004` =
   3600 m^3 at 3600 s, to round-off (each discharge held for the hour).
4. Steady state: over the last log interval the water leaving through the
   segment is 3 m^3/s within 0.5 %, the sum of the inflows; the water
   balance closes to round-off. Round-off is 1e-9 of the volume in double
   precision and 1000 machine epsilons in single (the epsilon is read
   from `water_balance.txt`).
5. The volume stored at 3600 s within 1 % of 1430.51 m^3 (whole side) or
   1914.92 m^3 (60 m segment). These are regression values of this code
   on this grid at `flume.order = 1`, not closed forms. Check 4 holds for
   any outflow slope; this one moves with it (table below).
6. The last plotfile is on the grid of `site.txt`; the cells at the two
   inflow lines and at the east side are wet, and the south-west corner,
   upstream of both, holds no stream.
7. With `gauge`, in place of check 2: the gauge lies on reach 760000002,
   below the inflow of reach 760000001, inside the domain. The area ratio
   is 90 / 100 = 0.9, inside the window 0.8 to 1.25, so `sites.txt` takes
   the inflow `in_760000001` from USGS-99000001 with `scale=0.9`; its
   discharge, 2 / 0.9 m^3/s, then gives the same 2 m^3/s, and checks 3 to
   6 hold with the same numbers. For reach 760000004 the ratio is
   10 / 100 = 0.1, so it keeps its GEOGLOWS inflow, and `site.txt` says
   why. The gauge gets a stage line and a FLUME gauge `usgs_99000001`.

The run has no closed form for its depths: the water spreads over a plane
that is level across the flow. The checks are those that mass conservation
gives, the places of the water, and the stored volume as a regression
value. The outflow law itself is tested in `Tests/RatingCurve`, not here.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The river network and the
discharge records are synthetic. Their form follows the streams files and
the REST API of the GEOGLOWS Hydrological Model Version 2 (GEOGLOWS and
ECMWF; column names from <http://training.geoglows.org/rfs/datasets/hydrography/>,
read on 4 December 2026). Thanks to the GEOGLOWS team for a river network
whose ids are also the keys of its discharge. The river ids here are made
up and name no real river. The gauge records follow the form of the USGS
Water Data APIs (<https://api.waterdata.usgs.gov/ogcapi/v1>); the gauge
USGS-99000001 is made up and names no real gauge.

## How to run

From the build directory (the tests are registered when the packages of
`tools/` import):

```bash
ctest -R site_builder --output-on-failure
```

By hand, from an empty directory, with `FLUME` the source tree:

```bash
python3 $FLUME/Tests/SiteBuilder/run_site_tools.py $FLUME/tools $FLUME/Tests/SiteBuilder prep
```

```bash
mpiexec -n 3 /path/to/flume $FLUME/Tests/SiteBuilder/inputs FILE=prep/run.inputs
```

```bash
python3 $FLUME/Tests/SiteBuilder/check_site_builder.py prep $FLUME/tools
```

For the second run add `60` to the first command and `width` to the last.

## Expected Results

On 4 December 2026 (Release, double precision, 3 ranks, about 2 s):

| Check | Result |
| --- | --- |
| Crossings | (719900, 4787020), (719960, 4787100) and (720100, 4786990), each within 1e-8 m (the check allows 1 mm) |
| Inflow volumes | 7200 and 3600 m^3 |
| Outflow over the last 3.94 s | 3.00000 m^3/s |
| Water balance residual | -1.8e-12 m^3 of 10800 m^3 |
| Stored at 3600 s, whole side | 1430.51 m^3 |
| Stored at 3600 s, 60 m segment | 1914.92 m^3, with 3.00000 m^3/s leaving |
| Gauge mode | `in_760000001` from USGS-99000001 with `scale=0.9`; 7200 and 3600 m^3 in, 3.00000 m^3/s out, residual -1.8e-12 m^3, 1430.51 m^3 stored, as in the whole-side run |

The outflow slope changes the stored volume and not the steady outflow
(whole side, the slope key changed on the command line):

| `slope` | Outflow, m^3/s | Stored, m^3 | Against 0.005 |
| --- | --- | --- | --- |
| 0.0005 | 3.00000 | 1539.64 | +7.6 % |
| **0.005** (the case) | 3.00000 | 1430.51 | |
| 0.05 | 3.00000 | 1408.27 | -1.6 % |

With the bed falling to the west instead (`flume.bed.slope = 0.005 0`, to
14400 s) the water ponds against the closed west side: 22824 m^3 stored,
and still 3.00000 m^3/s leaving. A layout is sound only where the ground
falls towards an open side; no check here or in the tool tests that.

One-line changes to the tool that this test catches (each checked): the
downstream end of a reach taken as its upstream end, the distance along a
side taken on the other axis, an entry counted as an exit, the west inflow
line put on the east side, the outflow segment put on the west side, both
inflows given the first reach's id, the domain moved by one cell, the
slope key written ten times larger, and the range of the 60 m segment
made one cell longer. In the gauge mode: the lower bound of the area
window dropped (the gauge then also feeds reach 760000004), and the
search of the gauge request grown by 1 m (the record is then not found).

## CTest

`site_builder_prep`, `site_builder_width_prep` and
`site_builder_gauge_prep` (label `tools`), `site_builder`,
`site_builder_width` and `site_builder_gauge` (labels `regression` and
`tools`), in `SiteBuilderTests.cmake`.
