# FLUME as ERF's flood engine

## Purpose

Check FLUME run by ERF as its flood engine (`erf.flood.engine = flume`):
that ERF builds, starts, advances, checkpoints, restarts and plots it, and
that the flood it gives is the stand-alone run's, to the last bit, when each
ERF step is one FLUME step. With FLUME taking its own steps inside longer ERF
steps, check that the flood stays within FLUME's time error for ERF steps
from 2.5 to 15 s, and that a checkpoint at an ERF step after several FLUME
substeps changes nothing, and that rain which changes inside an ERF step
falls in each FLUME step as in the stand-alone run. Also check that the FLUME keys ERF sets stop the
run with a message naming ERF's key. The coupling is described in
`Docs/sphinx_doc/Running.rst` (Inside ERF).

## Files

| File | What it is |
| --- | --- |
| `flume_plane` | FLUME's half of the case, read by both runs (`FILE=<path>/flume_plane`): rain of 50 mm/h on a dry plane sloping 1 cm per metre towards an outflow side at x = 64 m, Manning n = 0.01, a wall at x = 0, `flume.max_dt = 0.25`, a log line every 64 steps (600 is not a multiple: the last line comes from the end of the run), gauges at mid-length and at the outlet. |
| `flume_plane_ramp` | `flume_plane` with the rain of `hyetograph_ramp.txt`, linear between its entries, in place of 50 mm/h. |
| `hyetograph_ramp.txt` | 0 to 50 mm/h over 40 s, held to 75.1 s, back to 0 by 75.2 s: the fall lies inside the ERF step from 74 s to 76 s and the FLUME step from 75 s to 75.25 s. |
| `inputs_standalone` | The keys of the stand-alone run (`max_dt_plane`, registered in `Tests/CMakeLists.txt` in every build) that ERF sets in the coupled run: 64 x 8 cells of 1 m in two boxes of 32 x 8, periodic in y, a plotfile every 200 steps, 150 s. |
| `inputs_erf` | ERF with FLUME: a still, uniform anelastic atmosphere over 64 x 8 x 64 m in 32 x 4 x 8 cells (boxes of 16 x 4 x 8), periodic in y, slip walls in x and z, `erf.fixed_dt = 0.25`, 600 steps, a checkpoint every 300 steps, `erf.flood.grid_ratio = 2`, a flood plotfile every 200 steps. |
| `check_step_lengths.py` | Checks that, at 150 s, no run inside ERF with another ERF step is further from the time-converged flood than the stand-alone run with FLUME's own steps (2 % margin, L1 and largest value, depth and discharge in x), and that each differs from that run by at most half of its time error. The time-converged flood is 2 F(0.125 s) - F(0.25 s). First, three stand-alone runs with steps of 0.5, 0.25 and 0.125 s must show a first-order time error: \|F(0.5) - F(0.25)\| / \|F(0.25) - F(0.125)\| within 2 +- 0.1. The 2 % margin is observed, not proven (the stand-alone run capped at 2 s is 0.889 times as far as FLUME's own steps in the largest depth difference; it was 1.0103 times further before `flume.bc.extrapolate_bed`, 2b6857d). |
| `check_coupled.py` | Checks that each flood plotfile `floodNNNNN` holds FLUME step N at time 0.25 N exactly; with `--reference`, that the plotfiles and logs are those of the other run (with `--reference-is-copy`, the reference is a copy of this run, `check_terrain_bed.py --copy-to`: it is compared after `--restart` only, which it needs); with `--column-mean`, that the flood fields of ERF's plotfile are the means of FLUME's cells over each column; with `--restart`, that ERF continued from its checkpoint gives them again; with `--substeps`, that FLUME landed on the end of every ERF step after more FLUME steps than ERF steps (also with `--reference` and `--restart`); with `--restart-balance-rtol r`, for a restart on another number of ranks, that `water_balance.txt` after the restart has the same steps and times as the other run's and each value within r of its column's largest magnitude, the residual within r of the largest volume (the plotfiles and gauge files still byte for byte); with `--restart-ranks n`, that the restart's output reports n MPI processes; with `--reference-every k` (with `--reference` and `--substeps`), that plotfile N here is plotfile k N of the reference. |
| `check_start_without_flood.py` | For ERF's restart, with the flood on, from a checkpoint written with `erf.flood.enable = false`: runs the restart and checks that ERF reports a checkpoint without flood state, that FLUME writes its summary at ERF's last step, that the water balance and gauge files start at ERF's time of the checkpoint (step 0) and the balance closes, and that in each flood plotfile the cells wet at the start (a flat surface above the bed) arrived at that time exactly, and no other cell earlier. |
| `retitle_checkpoint.py` | Copies an ERF checkpoint with another title line in its `Header`, for `abort_erf_flume_checkpoint_title`. |
| `blank_line_checkpoint.py` | Copies an ERF checkpoint with a blank line after the second line of its `Header`, for `abort_erf_flume_checkpoint_step`. |
| `ERFTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt` with `FLUME_WITH_ERF=ON`. |

## Why the two runs agree to the last bit

ERF refines its 32 x 4 columns by 2 into the flood grid: 64 x 8 cells of 1 m
on [0, 64] x [0, 8] m, in two boxes of 32 x 8 cells, which are the boxes
`flume.max_grid_size = 32` gives the stand-alone run. FLUME's step is the
shortest of `flume.max_dt`, the CFL step and the step with rain. On this
plane the CFL and rain steps stay above 1.38 s to the end (the last step,
to 150 s, is shortened to 0.38 s; in a run with `flume.max_dt=1000`), so every step of
the stand-alone run is 0.25 s, and so is every ERF step: each ERF step is one
FLUME step. The time sums exactly in binary (0.25 s), so FLUME lands on the
same times in both runs, and every operation is the same.

## Data and acknowledgements

Every input is synthetic, written for these tests. No external data are used
or redistributed, and nothing needs to be downloaded.

## How to run

From the build directory of a `-DFLUME_WITH_ERF=ON` build:

```bash
ctest -R erf_flume --output-on-failure
```

By hand, each run from its own empty directory:

```bash
mpiexec -n 2 <build>/flume <repo>/Tests/ERF/inputs_standalone FILE=<repo>/Tests/ERF/flume_plane
```

```bash
mpiexec -n 2 <build>/ERF/Exec/erf_exec <repo>/Tests/ERF/inputs_erf FILE=<repo>/Tests/ERF/flume_plane
python3 <repo>/Tests/ERF/check_coupled.py flood --dt 0.25 --reference <stand-alone directory> \
    --log water_balance.txt gauge_mid.txt gauge_outlet.txt
```

## Expected Results

| Test | Result |
| --- | --- |
| `max_dt_plane` (stand-alone) | plotfiles at steps 0, 200, 400, 600, at 0, 50, 100, 150 s |
| `erf_flume_plane` | the same four plotfiles, every cell, and the three logs, byte for byte; the flood fields of `plt00600` within 1.1e-16 of the column means; the same files again after the restart from `chk00300` |
| `erf_flume_plane_substeps` | more FLUME steps than ERF steps (98 in 50 ERF steps of 3 s); water balance residual 1.1e-16 m3 |
| `erf_flume_plane_short_steps` | ERF's step 0.25 s, no cap on FLUME's (1.4 s or more): 600 FLUME steps, plotfiles and logs those of `max_dt_plane`, byte for byte |
| `erf_flume_plane_step_2.5`, `_3.0`, `_3.75`, `_15` | 102, 98, 94 and 77 FLUME steps to 150 s (60, 50, 40 and 10 ERF steps); each plotfile at ERF's time |
| `flood_plane_dt_05`, `flood_plane_dt_0125`, `flood_plane_own_steps` | 300 steps of 0.5 s; 1200 steps of 0.125 s; 74 steps of FLUME's own |
| `erf_flume_plane_step_lengths` | first-order ratio 1.9981 (depth), 2.0087 (discharge); depth L1 error, scaled as `check_step_lengths.py` prints it, 1.63, 1.71, 1.73, 1.89 x 1e-3 for ERF steps of 2.5, 3, 3.75, 15 s, against 1.93 x 1e-3 with FLUME's own steps |
| `erf_flume_plane_substeps_restart` | with a checkpoint at ERF step 17 (FLUME step 25, read from the checkpoint), the plotfiles and logs of `erf_flume_plane_step_3.0`, byte for byte; again after the restart from `chk00017` |
| `erf_flume_plane_ranks_restart` | as `erf_flume_plane_substeps_restart`, but the restart from `chk00017` runs on 3 ranks (4 boxes): plotfiles and gauge files byte for byte; `water_balance.txt` within 3.5e-16 of each column's largest value, the residual of the largest volume (allowed 1e-14); the restart reports 3 MPI processes |
| `erf_flume_start_without_flood` | ERF writes `chk00037` at 74 s without the flood, then continues with it: `FLUME: 380 step(s), time 150 s` at ERF's step 75; logs and gauges from step 0 at 74 s; the 112 cells wet at the start arrived at 74 s; water balance residual -2.6e-15 m3 |
| `erf_flume_retitle_checkpoint`, `abort_erf_flume_checkpoint_title` | a copy of that `chk00037` with another title line (`retitle_checkpoint.py`) stops the run: FLUME reads the restart's step from ERF's `Header` |
| `erf_flume_blank_line_checkpoint`, `abort_erf_flume_checkpoint_step` | a copy of `chk00017` of `erf_flume_plane_substeps_restart` with a blank line after the second line of its `Header` (`blank_line_checkpoint.py`), on which ERF restarts at step 17: FLUME stops on the two steps that differ |
| `erf_flume_plane_stop_time` | `FLUME: 174 step(s), time 52.2 s`: 174 ERF steps of 0.3 s, 1.4e-13 s short of `stop_time = 52.2`, end the run; one FLUME step each with `flume.max_dt = 0.29999999` |
| `abort_erf_flume_host_*` | each of the 12 keys stops the run, with ERF's key in the message |
| `flood_plane_ramp` (stand-alone) | 600 steps of 0.25 s; 0.39217777 m3 of rain |
| `erf_flume_plane_ramp` | 75 ERF steps of 2 s, 8 FLUME steps each: the four flood plotfiles (every cell) and the three logs those of `flood_plane_ramp`, byte for byte; with the rain of each FLUME step taken to the end of the ERF step (a mutant), the depth of cell (0, 0) at 50 s is 8.5e-4 m against 2.7e-4 m |

## CTest

`max_dt_plane` (every build), `erf_flume_plane`, `erf_flume_plane_substeps`,
`erf_flume_plane_stop_time`, `erf_flume_plane_short_steps` (2 ranks each);
`flood_plane_ramp`, `erf_flume_plane_ramp` (2 ranks each);
`flood_plane_dt_05`, `flood_plane_dt_0125`, `flood_plane_own_steps`, `erf_flume_plane_step_*`,
`erf_flume_plane_substeps_restart`, `erf_flume_plane_ranks_restart` (restart on 3)
and `erf_flume_start_without_flood` (4 ranks each);
`erf_flume_plane_step_lengths` (a check of the runs of others, no run of its
own); `erf_flume_retitle_checkpoint` and `erf_flume_blank_line_checkpoint`
(no run, the copies of the checkpoint); and the `abort_erf_flume_host_*`,
`abort_erf_flume_checkpoint_title` and `abort_erf_flume_checkpoint_step`
tests (1 rank). Logs
(`water_balance.txt`) are compared byte for byte only between runs on the
same boxes and ranks: their sums differ in the last digits with the boxes,
and with the ranks (`erf_flume_plane_ranks_restart`). See
`Docs/sphinx_doc/TestCatalog.rst`.
