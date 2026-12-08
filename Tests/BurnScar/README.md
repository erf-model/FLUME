# One storm on a steep catchment, burned and unburned

## Purpose

Rain on a recently burned slope runs off much faster than on the same
slope unburned: the soil takes less water, the litter and plants that held
the rain and slowed the flow are gone. This case shows what FLUME's burn
severity input (`flume.burn.severity_file`, `flume.burn.table`) does to a
flood. One storm falls four times on one steep synthetic catchment:
unburned, burned at low severity, half burned (its east half at high
severity), and burned at high severity. The catchment drains to a road on
an embankment with a culvert under it. A transformer pad stands on the
valley floor just above the road, and a power pole in the stream below
it. The case reports the peak outflow, the time it comes, and how long
the road is overtopped and each asset stands in water.

The water is clear water. A real storm on a fresh burn scar carries ash,
soil and rock, and can turn into a debris flow: deeper, faster and denser
than clear water. FLUME does not model it. A debris flow could reach the
assets sooner and stand deeper on them than the clear water here.

The catchment:

| Item | Value |
| --- | --- |
| Domain | 300 m (x, across the valley) by 600 m (y, up the valley), 60 x 120 cells of 5 m; datum at the outlet of the valley axis |
| Valley axis | x = 150 m, falling at 6 % towards y = 0 above the road, at 2 % below it |
| Valley floor | half-width 10 m above the road, 40 m on the flat below it (y < 90 m), linear between; rising 1 % across from the axis above the road, 3 % below it |
| Valley sides | slope 30 % at the floor edge, rising linearly to 60 % 140 m from it; the ridges are 63 m above the floor edge |
| Road | an embankment on 100 <= y < 110 m, crest 4.3 m, 2 m above the axis there; it ends where the side rises above it |
| Culvert | a box of 0.45 x 0.45 m under the road from (151, 111) m to (151, 99) m, invert 2.8 m, coefficient 0.8 (`flume.culverts`) |
| Pad | 5 x 10 m on the floor above the road, 155 <= x < 160 m, 115 <= y < 125 m, top 0.3 m above its ground (3.575 m) |
| Gauges | road: crest 4.3 m, overtopped at 4.32 m; pad: transformer base 0.05 m over the pad, 3.625 m; pole: in the stream at (151, 61) m, 0.04 m of water, 1.365 m; upstream: on the axis above the road, no level |
| Soil | sandy loam, Green-Ampt K = 10.922 mm/h, suction 109.982 mm, deficit 0.3 (as `Tests/Infiltration`) |
| Canopy | 2 mm |
| Friction | Manning n = 0.06, uniform; an illustration, lower than is usual for overland flow on a vegetated slope |
| Rain | 6 mm/h for 30 min, 60 mm/h for 15 min, 6 mm/h for 30 min, then none; 21 mm, 3780 m3 on the domain |
| Burned | the catchment above the road (y >= 110 m); the road and the flat below it stay unburned in every run, so the ground at the pole is the same in all four |
| Run | 7200 s, HLLC second order, CFL 0.45; water leaves across the side y = 0, the ridges are walls; the catchment starts dry |

The burn factors (`burn_table`), on the conductivity, the Manning
coefficient and the canopy capacity:

| Class | Conductivity | Manning | Canopy |
| --- | --- | --- | --- |
| 1 (low) | 0.8 | 0.9 | 0.7 |
| 2 (moderate, not used) | 0.55 | 0.75 | 0.4 |
| 3 (high) | 0.3 | 0.5 | 0.1 |

They are an illustration. They fall with the class, but they are not taken
from a publication and are not values for use. FLUME holds no burn
factors of its own.

## Files

| File | What it is |
| --- | --- |
| `prepare_burn_scar.py` | writes `bed.asc` (on cells of `--cell`, default 5 m), `severity_low.asc`, `severity_high.asc`, `severity_half.asc`, `burn_table`, `rain.txt` and `culvert.inputs`; prints the critical level of each gauge on that grid |
| `inputs_burn_scar` | the deck shared by all runs: grid, soil, canopy, friction, outlet, gauges, flood maps. The bed, rain, culvert and burn keys come on the command line |
| `check_burn_scar.py` | the checks of each run, the grid comparison and the comparison of the four runs; writes `burn_scar_summary.txt` in each run |
| `plot_burn_scar.py` | draws `Docs/sphinx_doc/figures/burn_scar.png` from the four runs (needs numpy and matplotlib) |
| `BurnScarTests.cmake` | the CTest tests |

## Data and acknowledgements

The case is synthetic. No data was downloaded and none is redistributed.
The catchment, storm, road and assets are made up to show the method; they
stand for no real place or event. The sandy loam parameters are those of
`Tests/Infiltration/inputs_rain_green_ampt`, where their source is named.

## How to run

From an empty directory, with `<repo>` the repository and `<build>` the
build, the four runs on 5 m, each in a directory of its own name:

```bash
python3 <repo>/Tests/BurnScar/prepare_burn_scar.py --out setup
for kind in unburned low half high; do
    mkdir $kind && cd $kind
    burn="flume.burn.table=../setup/burn_table flume.burn.severity_file=../setup/severity_$kind.asc"
    [ $kind = unburned ] && burn=
    mpiexec -n 4 <build>/flume <repo>/Tests/BurnScar/inputs_burn_scar \
        flume.bed.file=../setup/bed.asc flume.rain.file=../setup/rain.txt \
        FILE=../setup/culvert.inputs flume.log_int=1 $burn
    python3 <repo>/Tests/BurnScar/check_burn_scar.py $kind
    cd ..
done
python3 <repo>/Tests/BurnScar/plot_burn_scar.py --runs unburned low half high --out burn_scar.png
```

Without `--out` the plot overwrites `Docs/sphinx_doc/figures/burn_scar.png`
in `<repo>`. On cells of 2.5 m, write the inputs with `--cell 2.5` and
add `"flume.n_cell=120 240" flume.gauges.pole.critical_elevation=1.3025`.

## Expected Results

| Run | Peak outflow, m3/s | Peak at, min | Volume out, m3 | Road overtopped, min | Pad flooded, min | Pole flooded, min |
| --- | --- | --- | --- | --- | --- | --- |
| unburned | 0.033 | 62.0 | 51.1 | 0 | 0 | 0 |
| low | 0.306 | 55.5 | 274.8 | 0 | 0 | 16.9 |
| half burned | 0.572 | 50.4 | 636.3 | 0 | 12.0 | 25.6 |
| high | 1.102 | 50.7 | 1225.2 | 5.9 | 23.9 | 33.9 |

The peak outflow is the largest mean discharge over 60 s through the side
y = 0. At high severity the peak is 33 times that of the unburned
catchment on 5 m (23 times on 2.5 m, Grid below), the pond behind the road rises over the pad and then over the
road, and the pole stands in water for 34 minutes. Half burned gives about
half the peak and the runoff of the fully burned catchment.

What is exact, checked at every line of the water-balance log:

| Check | Result |
| --- | --- |
| rain column against the hyetograph | within 2.7e-12 m3 in every run |
| canopy store against min(P, f C) of each class | within 2.7e-12 m3 in every run |
| water on the surface before the closed-form ponding time | none in any run; first water one step after it: unburned 2180.564 s (wet at 2193.6 s), low 2041.433 s (2060.1 s), half and high 1800 s, the start of the burst (1812.1 s); the dry steps are 19 s |
| infiltrated against the Green-Ampt loss with runoff at once | at least that loss, so the runoff is at most rain less canopy less that loss: 52 <= 385, 276 <= 605, 638 <= 913, 1227 <= 1442 m3 |

The ponding times follow from the canopy and the scaled conductivity
alone. With K the conductivity (10.922 mm/h), M the suction times the
deficit (33.0 mm), i the rain on the ground (60 mm/h in the burst) and F
the depth infiltrated, the soil ponds once F reaches K M / (i - K)
(`Docs/sphinx_doc/theory/SourceTerms.rst`, Green-Ampt). Unburned: the
canopy holds the first 2 mm (full at 1200 s), 1 mm reaches the ground by
1800 s, and the burst ponds the soil once F = 7.343 mm. At high severity
the conductivity is K' = 0.3 K = 3.277 mm/h and the canopy holds 0.2 mm;
2.8 mm reaches the ground by 1800 s, above K' M / (i - K') = 1.906 mm,
so the burst ponds the soil at once. Half burned ponds at 1800 s on its
burned half.

**The loss bound and the order of the sources.** Water that runs onto a
cell can only add to what it infiltrates, so the loss of every cell is at
least that of a cell whose water runs off at once. Step by step this
holds: the Green-Ampt step of FLUME is monotone in the water a cell
holds. Over many steps it also needs the throughfall rate not to fall
inside a step while the capacity of the soil changes fast; here the rate
falls only at 2700 s and 4500 s, where the capacity barely changes within
a step. The infiltration acts
after the two stages of a step with either value of
`flume.sources_in_stages`. With `0`, the rain is added there too, just
before the infiltration, so a cell takes its new rain into the soil
before any of it moves: `burn_scar_unburned_after` checks the bound to
round-off. With the default (`1`), the rain is added on the first stage,
so the stages move part of a cell's new rain downhill before the
infiltration acts. A ridge cell then infiltrates up to 0.4 % less than the
closed form in the step after ponding, and the unburned run falls 0.072 m3
(5.1e-5) short of the bound 32 s after ponding; the half-burned and
high-severity runs do not fall short. The default runs are checked to
1e-4 of the bound, twice the shortfall seen: a regression limit, not a
bound.

The default also converges in time on this catchment. Unburned, the
volume out with each order against the CFL number:

| CFL | 0.45 | 0.2 | 0.1 | 0.05 |
| --- | --- | --- | --- | --- |
| `sources_in_stages = 1` (default), m3 | 51.1 | 49.6 | 49.0 | 48.7 |
| `sources_in_stages = 0`, m3 | 282.7 | 242.3 | 203.8 | 166.0 |

The two values also differ in friction. With `1` Manning friction acts,
implicitly, in both stages; with `0` it acts once, after them. The thin
film on the 30 to 60 % sides then accelerates through both stages with
no friction to slow it, and runs downhill faster than friction allows.
With `1` the volume out changes by 1.5, 0.6 and 0.3 m3 at each halving
of the CFL number, first order in time towards about 48.4 m3, so CFL 0.45
is within about 6 % of its limit. With `0` it changes by 40, 39 and 38 m3
and shows no sign of converging over this range. This is convergence in
time only: on 2.5 m the unburned run gives 65.1 m3 out and a peak of
0.0484 m3/s (Grid below). At high severity the two differ by
9 % (1225.2 and 1337.7 m3), since most of the rain runs off either way.

**Grid.** The high run on cells of 2.5 m (19854 steps against 8453):

| | 5 m | 2.5 m | Change |
| --- | --- | --- | --- |
| Peak outflow, m3/s | 1.102 | 1.110 | 0.72 % |
| Volume out, m3 | 1225.2 | 1236.7 | 0.93 % |
| Road overtopped, s | 356.0 | 355.7 | 0.08 % |
| Pad flooded, s | 1433.8 | 1441.8 | 0.56 % |
| Pole flooded, s | 2036 | 2314 | 14 % |

The pole stands in a stream two cells wide on 5 m and four on 2.5 m, and
its critical level is 0.04 m over the bed of its cell (1.365 m on 5 m,
1.3025 m on 2.5 m), so its time is the most sensitive to the grid. A
pole is not harmed by 4 cm of water; the level stands for any asset low
in the stream.

The unburned run is more sensitive to the grid, since its runoff is a
thin film on the sides: on 2.5 m the volume out is 65.1 m3 (51.1 on
5 m, +27 %) and the peak 0.0484 m3/s (0.0329, +47 %). With two grids
the order of convergence cannot be estimated; the 2 % and 5 % limits of
`burn_scar_high_fine` are a consistency check between the grids, not a
measure of the error. The ordering of the four runs holds on both.

The numbers are what the runs give in double precision, not the bounds
the checks use. Single precision passes the same checks.

## CTest

| Test | What is checked |
| --- | --- |
| `burn_scar_setup`, `burn_scar_setup_fine` | `prepare_burn_scar.py` writes the inputs on cells of 5 and 2.5 m |
| `burn_scar_unburned`, `burn_scar_low`, `burn_scar_half`, `burn_scar_high` | the four runs on 5 m: burn class of every cell, rain and canopy columns, ponding time, loss bound (to 1e-4 of it), the assets that flood (none; pole; pole and pad; road, pole and pad); peak outflow, volume out, volume through the culvert and time above at the road and the pad within 5 % of the values above (a regression band, not a closed form) |
| `burn_scar_unburned_after` | the unburned run with `flume.sources_in_stages = 0`: the loss bound to round-off |
| `burn_scar_high_fine` | the high run on 2.5 m: the checks of high, then peak outflow and volume out within 2 % of 5 m, time above the road and the pad within 5 % |
| `burn_scar_compare` | peak outflow and volume out rise from unburned to low, half and high |

Each run on 5 m takes 1.6 to 3.6 s, the run on 2.5 m 21 s, in Release on
4 ranks. The tests need MPI and are not registered in Debug builds.

Failing runs. These one-line changes to FLUME each make tests fail:

| Change | Tests that fail |
| --- | --- |
| the conductivity takes the canopy factor | low, half, high, compare |
| the canopy takes the conductivity factor | low, half, high, compare |
| the Manning factor is not applied | high (the road is not overtopped), compare |
| no ponded step after the soil saturates inside a step | all four runs, unburned_after, compare |
| the canopy store fills without counting what it holds | all four runs, unburned_after, compare |
| every cell takes the factors of class 3 | low, half, high, compare |
| the culvert left out of the runs (no `FILE=`) | low, half, high |

One change survives: an infiltrated depth at ponding of K M / i instead
of K M / (i - K).
The loss of a step is the smaller of the ponded loss and the water the cell
holds, so an early switch to the ponded branch still infiltrates all the
water until the capacity falls below the rain; the result moves by less
than a step. The strict bound of `burn_scar_unburned_after` fails on the
default unburned run.
