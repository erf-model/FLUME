# Suspended sediment: closed forms and conservation

## Purpose

These decks check FLUME's suspended sediment (`flume.sediment.*`,
`Docs/sphinx_doc/theory/Sediment.rst`) against closed forms and against the
rules the scheme must keep. The water carries one class of sediment, erodes
the bed by the Shields excess of Benkhaldoun, Sari and Seaid (2012, Eq. 7)
and lets it settle with the hindered settling of Simpson and Castelltort
(2006, Eq. 10). The bed can change with the exchange
(`flume.sediment.bed_change = 1`) or be held. Each answer is computed by
`check_sediment.py` from the keys alone, never from the run.

| Deck | What it holds | What is checked |
| --- | --- | --- |
| `inputs_settling` | still water 1 m deep, c0 = 0.01, no erosion | `c = c0 exp(-2 omega t / h)` (m = 0, exact); the logistic closed form of m = 1 (first order in the step) |
| `inputs_equilibrium` | an endless channel 0.8 m deep on a 0.4 % slope, n = 0.03 | the equilibrium `E / (2 omega)` (m = 0) or `(1 - sqrt(1 - 4E / omega)) / 4` (m = 1) in every cell |
| `inputs_bump` + `bump.asc` | a lake at rest over the bump of Benkhaldoun et al. (2012, section 5.2), sediment settling, bed changing | the surface stays at 10 m, the water at rest, each cell keeps its sediment |
| `inputs_dam` | a dam break over a sloped bed with a bowl and noise, wet and dry cells (the bed of `Tests/Restart/inputs_first_order`) | a uniform concentration stays uniform; with erosion and the bed changing, conservation and restarts |
| `inputs_flush` + `hydrograph_flush.txt` | clear water enters a channel at c0 = 0.01 and leaves at the far end | `0 <= c <= c0`, and the sediment leaves in the column `out` |
| `inputs_sheet` | a uniform sheet 0.2 m deep at 3 m/s on a periodic flat bed, eroding with the bed changing | depth, discharge, concentration and bed change against FLUME's friction and an RK4 integration of the exchange in each step |

## Files

| File | What it is |
| --- | --- |
| `inputs_settling`, `inputs_equilibrium`, `inputs_bump`, `inputs_dam`, `inputs_flush`, `inputs_sheet` | the decks; the tests add keys on the command line (`SedimentTests.cmake`) |
| `bump.asc` | the bed of the bump on 100 x 4 cells of 10 m, made by `make_bump.py` |
| `make_bump.py` | writes `bump.asc` byte for byte |
| `hydrograph_flush.txt` | 2 m3/s from t = 0, the inflow of `inputs_flush` |
| `check_sediment.py` | the checks: `--settling`, `--equilibrium`, `--sheet`, `--uniform`, `--still`, `--bounds`, `--expect-out`, `--conserve`; the sediment balance always |
| `SedimentTests.cmake` | the CTest registrations, included from `Tests/CMakeLists.txt` |

## Data and acknowledgements

The cases are synthetic. No data was downloaded and none is redistributed.
The bump is the bed of Benkhaldoun, Sari and Seaid (2012), section 5.2,
rebuilt from its formula. The laws are those of:

- G. Simpson and S. Castelltort (2006). Coupled model of surface water flow,
  sediment transport and morphological evolution. *Computers & Geosciences*
  32(10), 1600-1614. https://doi.org/10.1016/j.cageo.2006.02.020
- F. Benkhaldoun, S. Sari and M. Seaid (2012). A flux-limiter method for
  dam-break flows over erodible sediment beds. *Applied Mathematical
  Modelling* 36, 4847-4861. https://doi.org/10.1016/j.apm.2011.11.088
- Y. Peng, S. Yuan, J. Meng and P. Wang (2026). Discrete Boltzmann modeling
  of sediment transport in dam-break flows over erodible beds. *Water
  Resources Research* 62, e2025WR042529.
  https://doi.org/10.1029/2025WR042529 (CC BY)

Thanks to the authors of these papers for writing out their models in full.
The two Elsevier papers are cited only; nothing from them is copied here.

## How to run

From an empty directory, with `<repo>` the repository and `<build>` the
build:

```bash
mpiexec -n 2 <build>/flume <repo>/Tests/Sediment/inputs_settling flume.plot_int=150
python3 <repo>/Tests/Sediment/check_sediment.py sst --n-plotfiles 5 --settling 1 0.01 0.001 0 0.4
```

```bash
mpiexec -n 3 <build>/flume <repo>/Tests/Sediment/inputs_equilibrium
python3 <repo>/Tests/Sediment/check_sediment.py seq --manning 0.03 --equilibrium 0.05 0 1e-5 0.045 0.004 1.65 --rtol 1e-10
```

```bash
mpiexec -n 3 <build>/flume <repo>/Tests/Sediment/inputs_bump flume.bed.file=<repo>/Tests/Sediment/bump.asc
python3 <repo>/Tests/Sediment/check_sediment.py sbu --still 0.4 --conserve 0.4
```

`inputs_dam` holds the water only; `SedimentTests.cmake` lists the sediment
keys of its runs (`sed_dam_keys`).

## Expected Results

In double precision on 1 to 4 ranks:

| Check | Result |
| --- | --- |
| Settling, m = 0 | every log line and every cell on the closed form to round-off |
| Settling, m = 1, from c0 = 0.2 | largest error 1.8e-5, a quarter of the first-order bound |
| Settling from c0 = 0.5, above the cap | on the straight line, then the exponential, to round-off |
| All settles in one step, c0 = 1 - p, bed changing | depth 0, surface held at 0.11 m |
| Eroding sheet, bed changing | 3e-4 relative after 10 steps (sub-steps of 1 % of the depth, second order) |
| Bed held, erosion above the largest deposition | c at most 1 - p |
| Equilibrium, m = 0 and m = 1 | 2e-11 relative in every cell |
| Equilibrium with the bed changing | 2.2e-11 relative; 0.0128 m3 of pore water in `sediment_exchange` |
| Burn classes by row, factors 1, 1.5, 2.5, 4 | each row at its own equilibrium, 2e-11 |
| Lake at rest over the bump | surface and zero discharge within 64 eps per step; up to 0.17 m settles |
| Dam break, no exchange | c0 = 0.005 in every wet cell to 0.8 eps per step, both orders |
| Flushing | 2 m3 out of 2 m3, `0 <= c <= c0` |
| Sediment balance | residual at most 0.61 eps per step of the largest volume |

In single precision the same checks pass with their epsilon-scaled
tolerances. `inputs_equilibrium` keeps the flow at a Froude number of 0.65:
near 1 a bed that changes amplifies the smallest ripple, and in single
precision the round-off grows to ripples of 1e-3 m in 600 s.

## CTest

`ctest -R sediment` runs 60 tests (61 with `FLUME_WITH_SWMM`): the closed
forms, conservation, restarts at second order and the aborts. Tests on
more than one rank need MPI; builds without it run `sediment_settling_m1`,
`_capped`, `_all`, `sediment_equilibrium_m1`, `sediment_sheet`,
`sediment_flush_order1` and the aborts that need no checkpoint.
