# Scenario runs of the substation: one table of asset results

## Purpose

Check `tools/run_scenarios.py` from a scenario table to one table of asset
results, on the substation of `Tests/Substation`. A flood study of a site
runs many events: return periods, samples, a pump out of service, a wall
overtopped. Krishnamoorthy et al. (2026) run floods of 2- to 500-year
return periods, 10 samples each. The tool writes one FLUME deck per row of
a CSV table, runs them one after another, and gathers the asset levels
(`asset_levels.txt`, `flume.gauges.<name>.critical_elevation`) and the
water balance of every run into five CSV tables:

- `assets.csv`: one row per scenario and asset;
- `balance.csv`: one row per scenario, the last line of its water balance;
- `spread_assets.csv` and `spread_balance.csv`: per group of runs, the
  minimum, median, mean and maximum;
- `exceedance_assets.csv`: per group and asset, the share of the runs in
  which the asset was above its critical level (`tools/README.md`,
  Exceedance fractions).

The storm of each row is written by `tools/prepare_design_storm.py`
(`Tests/DesignStorm`) from the NOAA Atlas 14 depths of Rock Valley, Iowa,
the town of the case of Krishnamoorthy et al. (2026). The site itself is
synthetic (`Tests/Substation/README.md`).

The CTest runs four scenarios, then the design flood at two sites with
`--sites`, each site with its own files. A larger sweep of eight runs gives the
figures; it is run by hand (How to run).

## Files

| File | What it is |
| --- | --- |
| `prepare_scenario_runs.py` | Writes the substation of `Tests/Substation/prepare_substation.py`, `assets.inputs` (the critical level of each asset: the top of its pad or the door sill + 0.01 m), a river level and `river_<peak>.inputs` for each peak of 1.7, 2.2, 2.4 and 2.6 m, and copies the two tables next to them. It also writes the two-site setup of `--sites`: `sites.csv` (sites A and B, both on the substation deck and the Rock Valley depths, B with `outage.inputs` and tags `on` and `out`), `outage.inputs` (the sump pump out from 3600 to 7200 s) and `site_scenarios.csv` (one scenario, `design`: river peak 1.7 m and the 25-year 1-hour storm from 3600 s). |
| `scenarios.csv` | The four scenarios of the CTest (Expected Results). |
| `sweep.csv` | The eight scenarios of the figures: four river peaks, each with the 10-year and the 100-year 1-hour storm. One group per peak. |
| `check_scenario_sites.py` | Checks the run with `--sites` against the four-scenario run: site A must equal `pump_on` and site B `pump_out`, cell for cell, with spreads per site. |
| `check_scenario_runs.py` | Reads the files FLUME wrote with its own parser and checks the four tables against them, the rain against the storm depth and the pump against its outage. |
| `plot_scenario_runs.py` | Draws `Docs/sphinx_doc/figures/scenario_runs.png` and `scenario_runs_movie.gif` from the sweep; `--mp4 FILE` writes the movie as MP4 too (needs ffmpeg). |
| `ScenarioRunsTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt` when numpy imports. |

The flood deck is `Tests/Substation/inputs_substation`, unchanged.

## Data and acknowledgements

The storms are written from `Tests/DesignStorm/rock_valley_ia_pds_inches.csv`,
the NOAA Atlas 14 partial-duration depths of Rock Valley, IA (43.2050 N,
96.2950 W), from the Precipitation Frequency Data Server of the NOAA
National Weather Service, Office of Water Prediction, Hydrometeorological
Design Studies Center. Citation: S. Perica, D. Martin, S. Pavlovic, I. Roy,
M. St. Laurent, C. Trypaluk, D. Unruh, M. Yekta and G. Bonnin (2013), *NOAA
Atlas 14 Volume 8 Version 2, Precipitation-Frequency Atlas of the United
States, Midwestern States*, NOAA, National Weather Service, Silver Spring,
MD. The file, its source URL and its terms (public domain) are described in
`Tests/DesignStorm/README.md`. No other file is used, and nothing new is
redistributed here. The hyetographs are derived data, not NOAA products.

The sweep of return periods follows G. Krishnamoorthy, R. Matsuda-Dunn,
W. Zhang, A. Latif, A. Poudyal and V. Westfallen, *Strategies for Flood
Resilience and Grid Investment Among Iowa's Electric Distribution
Utilities*, National Laboratory of the Rockies, NLR/TP-6A40-97408, 2026,
https://www.nlr.gov/docs/fy26osti/97408.pdf. No data from the report is
used. The river peaks of the sweep are synthetic levels, not return
periods.

Thanks to the Hydrometeorological Design Studies Center of the NOAA
National Weather Service and to the authors of NOAA Atlas 14 for the
precipitation-frequency estimates, and to Krishnamoorthy et al. for the
study that motivates the case.

## How to run

From the build directory (the tests are registered when numpy imports, and
not in Debug builds):

```bash
ctest -R scenario_runs --output-on-failure
```

By hand, from an empty directory, write the setup:

```bash
python3 <repo>/Tests/ScenarioRuns/prepare_scenario_runs.py --out setup
```

Then the decks of the sweep. The keys and files common to every run go on
the command line; each row of the table adds its own:

```bash
python3 <repo>/tools/run_scenarios.py write --scenarios setup/sweep.csv --deck <repo>/Tests/Substation/inputs_substation --out sweep --pfds <repo>/Tests/DesignStorm/rock_valley_ia_pds_inches.csv --include setup/walls.inputs --include setup/pump.inputs --include setup/outfall.inputs --include setup/assets.inputs --set flume.bed.file=$PWD/setup/bed.asc --set flume.buildings.file=$PWD/setup/buildings.asc --set flume.plot_int=400
```

Run them on 4 ranks (about 13 s each, 1 min 45 s in all, in Release),
and gather the tables:

```bash
python3 <repo>/tools/run_scenarios.py run --out sweep --flume <build>/flume --np 4
```

```bash
python3 <repo>/tools/run_scenarios.py gather --out sweep
```

`sweep/run_all.sh` runs the same decks without Python (`NP=4
FLUME=<build>/flume sh sweep/run_all.sh`), for example in a batch job.
`gather` reads the results of either. A second `run` skips the scenarios
that finished with the inputs they have now; after a change to the table
or a file it includes, `write` again and `run` reruns the changed ones.
The figures and the movie:

```bash
python3 <repo>/Tests/ScenarioRuns/plot_scenario_runs.py sweep --mp4 scenario_runs_movie.mp4
```

## Expected Results

### The CTest: `scenarios.csv`

Each scenario has the 25-year 1-hour storm of Rock Valley from 3600 s
(2.53 in = 64.262 mm, so 3855.72 m3 over the 300 x 200 m domain), and the
wall, the pump and the gated outfall of the substation.

| Scenario | Group | River peak | Pump | Assets flooded | Pumped (m3) | Sump peak (m) |
| --- | --- | --- | --- | --- | --- | --- |
| `pump_on` | design | 1.7 m | in service | 0 of 6 | 183.6 | 1.180 |
| `pump_out` | design | 1.7 m | out from 3600 to 7200 s | 0 of 6 | 60.7, all after 7200 s | 1.195 |
| `under_crest` | river | 2.2 m | in service | 0 of 6 | - | - |
| `overtopped` | river | 2.6 m | in service | 6 of 6, from 0.94 h to the end | - | - |

The design flood and the 2.2 m river stay under the wall crest (2.3 m),
and the yard drains through the outfall once the river falls, so no asset
floods, with or without the pump. Without the pump the sump stands
0.015 m higher. With the river at 2.6 m the water goes over the wall and
every asset stands 1.08 to 1.30 m over its critical level; all six are
still above it when the run ends at 3 h, so their `time_above` (2.05 to
2.06 h) is cut off by the end of the run (`above_now` 1). Group river
holds one flooded run and one dry run, so its `first_above` spread is
over the flooded run only. These figures are from the runs made for this
PR on 2 ranks, double precision; only the checks below are pinned.

### The sites: `sites.csv`

The same scenario, `design`, at two sites of one substation: at site A the
pump is in service, at site B the site's file `outage.inputs` takes it out
from 3600 to 7200 s. They are the runs `pump_on` and `pump_out` of the
four-scenario CTest written another way, so FLUME reads the same keys and
the tables must hold the same numbers, now with a column `site` and
spreads per site. `scenario_runs_sites_check` pins that equality; the
numbers themselves are those of the table above.

Each check was proven by a one-line change that makes
`scenario_runs_sites_check` fail: the site's files left out of
`scenario.inputs`, the column `site` left out of the tables, the
spreads of assets or of the balance taken over both sites, and a flood
count of `spread_assets.csv` changed by hand.

### The sweep: `sweep.csv`

![Scenario runs](../../Docs/sphinx_doc/figures/scenario_runs.png)

| River peak | Assets flooded (both storms) | Time above the level by the end (3 h), median | Highest water over the critical level |
| --- | --- | --- | --- |
| 1.7 m | 0 of 6 | 0 | -0.39 to -0.006 m |
| 2.2 m | 0 of 6 | 0 | -0.39 to -0.006 m |
| 2.4 m | 6 of 6, all still above at the end | 1.97 to 1.99 h | 0.85 to 1.07 m |
| 2.6 m | 6 of 6, all still above at the end | 2.05 to 2.06 h | 1.08 to 1.30 m |

The wall crest decides the result. Below it, no asset floods. Over it,
every asset floods from about 1 h and is still flooded when the run ends
at 3 h: the yard holds the water that came over the wall. The difference
between 1.97 and 2.06 h comes from the earlier overtopping of the higher
river, not from a longer flood; a longer run would show how long the yard
stays flooded. The storm changes the highest water by less than 0.1 mm
once the wall is overtopped, and by up to 0.03 m at the door below it.
The figures are not pinned.

The movie shows the depth over the site in `peak2_6_ari100`: the river
rises on the side y = 0, goes over the south wall at 0.9 h, fills the
yard, and falls back below the wall after 1.6 h, leaving the yard full.

![Depth over the site, river peak 2.6 m](../../Docs/sphinx_doc/figures/scenario_runs_movie.gif)

## CTest

| Test | What it checks |
| --- | --- |
| `scenario_runs_setup` | Writes the setup (fixture). |
| `scenario_runs_write` | `run_scenarios.py write` on `scenarios.csv`: the decks, the storms, `run_all.sh` and `scenarios.json` (fixture). It also passes `amrex.fpe_trap_invalid=1` and `amrex.the_arena_init_size=0` with `--set`, as every other test does. |
| `scenario_runs_run` | `run_scenarios.py run --again` on 2 ranks (without a launcher in a build without MPI), with the launcher and its flags of every other test (`flume_launcher`, passed as `--launcher`). About 65 s in Release. Labels `tools` and `regression`. |
| `scenario_runs_gather` | `run_scenarios.py gather`: the four tables. |
| `scenario_runs_sites_write` | `run_scenarios.py write --sites sites.csv` on `site_scenarios.csv`, with the same `--include` and `--set` as `scenario_runs_write` (fixture). |
| `scenario_runs_sites_run` | `run_scenarios.py run --again` of the two sites, with the ranks and launcher of `scenario_runs_run`. About 35 s in Release. Labels `tools` and `regression`. |
| `scenario_runs_sites_gather` | `run_scenarios.py gather` of the two sites. |
| `scenario_runs_sites_check` | `check_scenario_sites.py`: `assets.csv` has the columns `site`, `scenario`, `group`, `tag_pump`, then those of the one-site table; every column from `asset` on equals `pump_on` of `scenario_runs_gather` at site A and `pump_out` at site B, cell for cell, and so does every column of the water balance; `spread_assets.csv` and `spread_balance.csv` hold one site per row, each over its one run, every cell (flood counts and `first_above` too) that of the run, compared as text; `scenarios.json` names A/design and B/design on the one deck, and only B's `scenario.inputs` includes `outage.inputs`. |
| `scenario_runs_check` | `check_scenario_runs.py`: every row of `assets.csv` and `balance.csv` equals the files FLUME wrote; every cell of the two spread tables is worked out again, and they hold no other rows; every asset floods in `overtopped` and none in the other three runs; the rain column of each run is 3855.72 m3 within a relative 1e-9 (1e-5 in single precision); in `pump_out` the pumped column does not move from 3610 to 7200 s and grows again after it, while in `pump_on` it grows from 3610 to 7200 s; `pump_out` pumps less and its sump stands at least as high. |

Each check was proven by a one-line change, each of which makes
`scenario_runs_check` fail. In `tools/run_scenarios.py` or
`tools/flume_prep/scenarios.py`: the first line of the water balance taken
for the last, the last asset of each run left out, every asset counted as
flooded, the balance spread over every run instead of its group,
`flooded_runs` counting every run, a spread over one run of the group, the
`max_over_level` column left out, `first_above` spread over the dry runs
too, `max_depth` spread in place of `max_surface_elevation`, a balance
spread over one run, the storm left out of the deck, and the keys of the
row left out of the deck. In `scenarios.csv`: an outage to the end of the
run, which the restart check catches. `above_at_end_runs` counting the
flooded runs passes here, since every flooded asset of these runs is still
above its level at the end; the unit tests catch it.
