# A Green-Ampt deficit grid written by prepare_moisture.py

## Purpose

Check `tools/prepare_moisture.py` through to a FLUME run. The tool writes
the grid of `flume.infiltration.green_ampt.deficit_file`, the starting
moisture deficit theta_d = porosity - theta_i of every cell, with theta_i
from the soil moisture (`SOIL_M`) of a National Water Model (NWM) land
file. Here it reads a synthetic NWM file whose moisture under every cell of
the run's grid is known by construction. The grid it writes is compared
with the deficit written by hand, and FLUME then runs on it:

- **uniform:** 0.3 in every cell. The run must equal
  `infiltration_green_ampt_rain` (`Tests/Infiltration`, the same deck with
  `deficit = 0.3`) to the last bit in every value of every cell.
- **half_wet:** 0.053 in the west half (wet soil) and 0.303 in the east
  half (dry soil). No earlier test reads a deficit that varies in space.
  Each cell's infiltrated depth must follow its own closed form.

The tool is described in `tools/README.md` (Starting soil moisture from
the National Water Model) and `Docs/sphinx_doc/Preprocessing.rst`.

## Files

| File | What it is |
| --- | --- |
| `run_moisture_prep.py` | Writes the synthetic NWM file `land.nc` of a mode (`uniform` or `half_wet`) with netCDF4 alone, and for `half_wet` the bed `bed.asc`; runs `prepare_moisture.py` on it into `out/`; checks `out/deficit.asc`, its header and `out/moisture.txt` against the values written in the script, without `tools/flume_prep`. |
| `inputs_uniform` | `Tests/Infiltration/inputs_rain_green_ampt` moved to the grid's place, without `.deficit` (the file takes its place). |
| `inputs_half_wet` | 36 mm/h on sandy loam over the stepped bed, plotfiles every 50 steps to 3600 s. |
| `SoilMoistureTests.cmake` | The CTest definitions, included from the tools block of `Tests/CMakeLists.txt`. |

The NWM file has the layout of the real land files (checked on the
operational file of 2025-02-13 12 UTC and the retrospective file of
2013-09-12 00 UTC): the Lambert conformal grid of 1 km on a sphere of
6370 km (GeoTransform -2303999.17655 1000 0 1919999.66329 0 -1000), x and
y float32 values stored as float64, `SOIL_M` int32 in (time, y,
soil_layers_stag, x) packed by 0.01 with `_FillValue` -999900, time in
minutes since 1970. It covers 4 x 3 NWM cells, columns 1614 to 1617 and
rows 1953 to 1955 from the south (near Boulder, Colorado), valid
2013-07-26 00 UTC. The layers below the top hold 0.05; at `--depth 0.1`
they must not be read, and `moisture.txt` must list layer 1 only.

The grid: 8 x 8 cells of 10 m from (-688039, 34400) in that same Lambert
system, given to `--crs` as its PROJ string, so the grid lies on NWM
cells exactly. The edge between NWM columns 1615 and 1616 is 39.82 m east
of x0, between the centres of grid columns 3 and 4; the grid lies 400 to
480 m north of the south edge of NWM row 1954.

- **uniform:** top layer 0.15 everywhere, `--porosity 0.45`: deficit
  `0.300000` in every cell.
- **half_wet:** top layer 0.40 in columns 1614 and 1615 and 0.15 in 1616
  and 1617, `--porosity 0.453` (sandy loam, Rossman and Huber 2016,
  Table 4-7): deficit `0.053000` in the west 4 columns and `0.303000` in
  the east 4. `bed.asc` is 0 m in the west half and 1 m in the east half.

## Theory

Green-Ampt under constant rain R above the conductivity K (Rossman and
Huber 2016, section 4.4): all the rain infiltrates until the cumulative
infiltration F reaches

$$F_s = \frac{K\,\psi_s\,\theta_d}{R - K},$$

at $t_p = F_s / R$ (their eq. 4-29). Then the surface is saturated and

$$K\,(t - t_p) = (F - F_s) - M \ln\frac{F + M}{F_s + M}, \qquad M = \psi_s\,\theta_d.$$

With R = 36 mm/h, K = 10.922 mm/h and psi_s = 109.982 mm (sandy loam,
Table 4-7), the west half (theta_d = 0.053) ponds at F_s = 2.539 mm,
t_p = 253.9 s, and the east half (0.303) at 14.514 mm, 1451.4 s.

**Why the step:** water that ponds in the west half stays there, so the
east half gets only rain until it ponds itself. Its water then runs down
into the west half, which is saturated by then: once a cell is saturated
its rate is K (1 + M/F), whatever depth stands on it (FLUME leaves the
ponded depth out of the head, as eq. 4-27 does). So each cell's F follows
its own closed form for the whole run, while the depths do not; the check
reads F only (`check_infiltration.py --loss-only --deficit-map`).
This holds here because no cell gets run-on before its own ponding time:
the east cells first hold water at 1595 s, after their 1451 s, and the
west water (20 mm at most) never climbs the 1 m step. A cell that gets
run-on earlier saturates early and leaves the rain-only closed form, as
Green-Ampt should. It also needs `flume.order = 1` (the default), where
rain and infiltration act after the fluxes in the same step.

## Data and acknowledgements

No data are downloaded, and nothing needs to be. The NWM file and the bed
are synthetic, written by `run_moisture_prep.py`. Their layout is that of
the land files of the National Water Model of the NOAA Office of Water
Prediction, as served on the NOAA Open Data Dissemination buckets
`noaa-nwm-pds` (<https://registry.opendata.aws/noaa-nwm-pds/>) and
`noaa-nwm-retrospective-3-0-pds`
(<https://registry.opendata.aws/nwm-archive/>), read on 10 December 2026.
NOAA data disseminated through NODD are open to the public; NOAA asks for
attribution and that modified data not be presented as original. No NWM
file is used or redistributed here. Thanks to the NOAA Office of Water
Prediction for the National Water Model and its open output, and to the
NODD program and Amazon Web Services for hosting it.

The soil parameters are the sandy loam values of Table 4-7 of L. A.
Rossman and W. C. Huber (2016), *Storm Water Management Model Reference
Manual, Volume I: Hydrology (Revised)*, EPA/600/R-15/162A, U.S.
Environmental Protection Agency, a public document; the table gives the
values of W. J. Rawls, D. L. Brakensiek and N. Miller (1983), Green-Ampt
infiltration parameters from soils data, *Journal of Hydraulic
Engineering* 109(1), 62-70.

## How to run

From the build directory:

```bash
ctest -R moisture_prep --output-on-failure
```

By hand, from the repository:

```bash
python3 Tests/SoilMoisture/run_moisture_prep.py tools /tmp/sm half_wet
```

## Expected Results

- `moisture_prep_*_prep`: `0 cells differ from the deficit written by
  hand; header as the grid`, then `PASS`.
- `moisture_prep_uniform`: every value of every cell of every plotfile
  equal to that of `infiltration_green_ampt_rain`, and the same times and
  steps.
- `moisture_prep_half_wet`: each cell's infiltrated depth within
  2.4e-17 m of its closed form in 9 plotfiles to 3600 s (largest
  difference printed; F at 3600 s 19.04 mm in the west half and 30.79 mm
  in the east half).
- `moisture_prep_half_wet_balance`: rain = surface water + infiltrated
  water of the domain to round-off (depths summed over the 64 cells:
  about 1e-15 m against a tolerance of 3.2e-12 m at 3600 s).

## CTest

| Test | Ranks | Checks |
| --- | --- | --- |
| `moisture_prep_uniform_prep` | 1 | The deficit grid written by the tool. |
| `moisture_prep_half_wet_prep` | 1 | The same, half wet. |
| `moisture_prep_uniform` | 3 | Every value equal to the 4-rank `infiltration_green_ampt_rain`. |
| `moisture_prep_half_wet` | 2 | Each cell's F against its closed form. |
| `moisture_prep_half_wet_balance` | 2 | The domain's water balance. |

Labels `tools` (the `_prep` tests) and `regression` and `tools` (the
others); registered when the packages of `tools/` and netCDF4 import;
without MPI only the `_prep` tests run. A change in FLUME that gives every cell the largest
deficit fails `moisture_prep_half_wet` on the infiltrated depth of the
west cells; so does a check that reads one deficit for every cell.
`moisture_prep_half_wet_balance` checks conservation only: under that
change the balance still closes, and the test fails only because the run
takes fewer steps and writes fewer plotfiles.
