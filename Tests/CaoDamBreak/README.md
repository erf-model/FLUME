# A dam break over an erodible bed

## Purpose

A dam breaks over a bed of loose sediment. The flood erodes the bed, carries
the sediment and lays some of it down again. This is the case of Cao et al.
(2004), run with the parameters Benkhaldoun, Sari and Seaid (2012, Table 1)
give for it. It shows FLUME's suspended sediment with the bed changing
(`flume.sediment.*`, `Docs/sphinx_doc/theory/Sediment.rst`) on a strong,
fast flow.

| Item | Value |
| --- | --- |
| Domain | a channel 50 km long, 1000 x 2 cells of 50 m, walls on all sides |
| Start | flat bed at 0; water 40 m deep west of x = 25 km and 2 m east of it, at rest, carrying c = 0.001 |
| Friction | Manning n = 0.03 |
| Sediment | porosity 0.4, theta_c = 0.045, phi_E = 0.015 m^1.2, s = 2650 / 1000 - 1 = 1.65, grains of 4 or 8 mm |
| Settling | omega = (sqrt((36 nu / d)^2 + 7.5 s g d) - 36 nu / d) / 2.8, nu = 1.2e-6 m2/s: 0.245 m/s (4 mm), 0.350 m/s (8 mm) |
| Hindered settling | exponent m = 2 (Simpson and Castelltort 2006) |
| Run | 5, 10 and 15 min, HLLC, first order (the default `flume.order`) |

Three choices are FLUME's own, and the README states them because they
change the answer:

- **Settling.** Simpson and Castelltort (2006) print the settling law with
  rho_s inside the square root. With rho_s = 2650 kg/m3 it gives 28 m/s for
  a 4 mm grain; with the relative density s = 1.65 it gives 0.245 m/s.
  FLUME takes s.
- **Friction velocity.** Benkhaldoun et al. (2012) take u* from a Darcy
  factor they do not give. FLUME takes it from the Manning coefficient,
  u*^2 = g n^2 |u|^2 / h^(1/3).
- **Momentum.** FLUME's momentum is that of clear water. The papers' model
  also has the density of the mixture and the momentum of the exchange.

## Files

| File | What it is |
| --- | --- |
| `inputs_cao` | the deck; the grain, its settling velocity and the stop time come on the command line |
| `check_cao.py` | checks the settling velocity against the formula and the conservation of sediment, then writes the front, deepest scour, highest concentration and surface at the dam to `cao_summary.txt` and compares them with `--pin` values |
| `plot_cao.py` | plots bed, surface and concentration of one or more runs; `--digitised` overlays curves a user has read from the published figures (none are in the repository) |
| `CaoDamBreakTests.cmake` | the CTest registrations, included from `Tests/CMakeLists.txt` |

## Data and acknowledgements

No data was downloaded and none is redistributed. The parameters are those
of Table 1 of Benkhaldoun, Sari and Seaid (2012). The published answers are
figures only (Benkhaldoun et al. 2012, Figs. 2 and 3; Cao et al. 2004),
under the publisher's copyright. No digitised curve is in the repository;
the comparison below is made by eye.

- F. Benkhaldoun, S. Sari and M. Seaid (2012). A flux-limiter method for
  dam-break flows over erodible sediment beds. *Applied Mathematical
  Modelling* 36, 4847-4861. https://doi.org/10.1016/j.apm.2011.11.088
- Z. Cao, G. Pender, S. Wallis and P. Carling (2004). Computational
  dam-break hydraulics over erodible sediment bed. *Journal of Hydraulic
  Engineering* 130(7), 689-703 (as cited by Benkhaldoun et al. 2012; not
  read for FLUME).
- G. Simpson and S. Castelltort (2006). Coupled model of surface water flow,
  sediment transport and morphological evolution. *Computers & Geosciences*
  32(10), 1600-1614. https://doi.org/10.1016/j.cageo.2006.02.020

Thanks to Benkhaldoun, Sari and Seaid for the full table of the case, and to
Cao, Pender, Wallis and Carling for the case itself.

## How to run

From an empty directory, with `<repo>` the repository and `<build>` the
build:

```bash
for t in 300 600 900; do
    mkdir d4_$t && cd d4_$t
    mpiexec -n 4 <build>/flume <repo>/Tests/CaoDamBreak/inputs_cao \
        flume.sediment.grain_diameter=0.004 \
        flume.sediment.settling_velocity=0.24504648368558643 flume.stop_time=$t \
        > run.out 2>&1
    python3 <repo>/Tests/CaoDamBreak/check_cao.py cao --grain 0.004
    cd ..
done
python3 <repo>/Tests/CaoDamBreak/plot_cao.py d4_300 d4_600 d4_900 --out cao.png
```

`check_cao.py` reads the settling velocity FLUME prints from `run.out`.
For 8 mm use `flume.sediment.grain_diameter=0.008` and
`flume.sediment.settling_velocity=0.35003732876342053`. Each run takes about
a second.

## Expected Results

At 10 min, on 1000 cells:

| Feature | FLUME, 4 mm | FLUME, 8 mm | Benkhaldoun et al. (2012), read by eye |
| --- | --- | --- | --- |
| Front of the bore | 34.5 km | 34.5 km | about 35 km |
| Highest concentration | 0.51 | 0.43 | about 0.5 |
| Deepest scour | 12.3 m | 5.3 m | about 16 m, both grains |
| Surface at the dam | 19.9 m | 20.4 m | not compared |

The front and the highest concentration agree. FLUME's scour is shallower,
by a quarter at 4 mm and by two thirds at 8 mm. On 500, 1000, 2000 and
4000 cells these numbers change by about 1 %, so the gap is not the mesh. The three
choices above can each account for it; this case does not tell them apart.
A hydraulic jump stands over the upstream end of the scour; it sharpens,
and does not grow, as the mesh is refined.

## CTest

`ctest -R cao_dam_break` runs four tests (4 mm at 5, 10 and 15 min, 8 mm at
10 min). Each pins FLUME's own numbers to 0.02 % or one cell; they are a
regression band, not published values. The 4 mm runs are on 4 ranks and
need MPI; the 8 mm run is on 1 rank.
