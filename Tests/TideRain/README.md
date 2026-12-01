# A town on a tidal creek: king tide and rain together

## Purpose

An idealised case of compound coastal flooding: heavy rain that falls at
the top of a king tide. The rain drains from a low-lying town to a tidal
creek through outfalls with flap gates. At low or mean tide the outfalls
carry the rain away. At high tide the creek stands above the town's
drains, the gates shut, and the rain is held in the streets until the
tide falls. Neither the tide alone nor the rain alone floods the town;
together they do. This is the situation of coastal towns where storm drains
back up at high tide.

The case is built from FLUME's own features: a stage boundary for the sea,
a discharge boundary for the creek, a hyetograph for the rain, buildings,
culverts with flap gates (`flume.culverts.<name>.flap_gate`) for the
outfalls, and the flood maps (`flume.flood_maps`). It checks that the
gates hold the tide out, that the outfalls drain the rain when the creek
is low, and that the compound flood is larger than the two floods alone.

The town:

| Item | Value |
| --- | --- |
| Domain | 1000 m (x, from the sea inland) by 800 m (y), 100 x 80 cells of 10 m |
| Datum | mean sea level, 0 m |
| Beach and dune | beach from -1.0 m at x = 0 to 2.5 m at x = 60 m; ridge at 2.5 m to x = 100 m |
| Lowland | 100 <= x < 400 m: floor at 1.0 m beside the creek banks, rising at 0.2 % away from the creek to 1.76 m at the sides |
| Upland | 400 <= x <= 1000 m: from 2.0 m at 3 %, to 20 m; the rain on it runs down into the town |
| Creek | 20 m wide along y = 400 m; bed from -1.0 m at the shore at 1 in 1000; banks 10 m wide at 2.0 m through the lowland |
| Buildings | 40 x 40 m, 8 m high, on 80 m blocks with 20 m streets; none within 30 m of the creek |
| Outfalls | 8 culverts, 5 m wide, 1 m high, coefficient 0.8, at x = 145, 225, 305, 385 m on both sides; from an inlet pit (bed 0.5 m, 25 m from the creek centre) to the creek (5 m from it) |
| Flap gates | on the creek end of each outfall (`outfalls.inputs`); `gates_open.inputs` leaves them open |
| Tide | half a period of one constituent, T = 12.42 h, mean 0.35 m, amplitude 1.25 m: from mean level to 1.60 m at T / 4 = 3.1 h and back |
| Rain | a triangle on the whole domain: 0 at 0.1 h, 25 mm/h at 3.1 h, 0 at 6.1 h; 75 mm in all |
| Creek inflow | at x = 1000 m, a triangle of the same times, 15 m3/s at its peak, 162000 m3 |
| Friction | Manning n = 0.03 |
| Run | 22356 s (T / 2), HLLC second order, CFL 0.45 |

The rain peaks with high water, the worst case for the outfalls. The banks
stand 0.4 m above high water, so the creek does not overtop them in any
run: the tide can reach the town only through the outfalls.

Four runs:

| Run | Sea | Rain | Gates |
| --- | --- | --- | --- |
| tide only | king tide (`tide_high.txt`) | none | shut on the tide |
| rain only | mean sea (`tide_mean.txt`) | yes | yes |
| compound | king tide | yes | yes |
| no gates | king tide | yes | open |

## Files

| File | What it is |
| --- | --- |
| `prepare_tide_rain.py` | writes `bed.asc`, `buildings.asc`, `tide_high.txt`, `tide_low.txt`, `tide_mean.txt`, `rain.txt`, `inflow.txt`, `outfalls.inputs` and `gates_open.inputs`; prints the areas and volumes of the town |
| `inputs_town` | the deck shared by all runs: grid, boundaries, gauges, buildings height, friction, flood maps. The bed, buildings, outfalls, tide and rain come on the command line |
| `check_tide_rain.py` | the checks of each run, and the comparison of the four |
| `plot_tide_rain.py` | draws `Docs/sphinx_doc/figures/tide_rain.png` from the four runs |
| `TideRainTests.cmake` | the CTest tests |

`tide_low.txt` (low water at 3.1 h) is not used by the tests; it is there
to try the rain at low tide.

## Data and acknowledgements

The case is synthetic. No data was downloaded and none is redistributed.
The town, tide, rain and inflow are made up to show the mechanism; they do
not stand for any real place or event.

## How to run

From an empty directory, with an MPI build, write the inputs:

```bash
python3 <repo>/Tests/TideRain/prepare_tide_rain.py --out setup
```

Then the compound run, and its check:

```bash
mkdir compound && cd compound && mpiexec -n 3 <build>/flume <repo>/Tests/TideRain/inputs_town flume.bed.file=../setup/bed.asc flume.buildings.file=../setup/buildings.asc FILE=../setup/outfalls.inputs flume.bc.sea.file=../setup/tide_high.txt flume.bc.creek.file=../setup/inflow.txt flume.rain.type=hyetograph flume.rain.file=../setup/rain.txt flume.rain.interpolation=linear && cd ..
```

```bash
cd compound && python3 <repo>/Tests/TideRain/check_tide_rain.py compound --min-area 60000 --min-gauge 0.4 && cd ..
```

The other runs, each in its own directory: `tide_only` without the three
`flume.rain.*` keys; `rain_only` with `tide_mean.txt` in place of
`tide_high.txt`; `no_gates` with `FILE=../setup/gates_open.inputs`. Each
run takes 38000 to 46000 steps, 30 to 90 s on 3 ranks. Then draw the
figure from the four:

```bash
python3 <repo>/Tests/TideRain/plot_tide_rain.py setup tide_only rain_only compound no_gates tide_rain.png
```

## Expected Results

Flooded area is the open lowland (no building, no pit) whose largest depth
in the run is 0.15 m or more, about a kerb height. The lowland gauge is at
x = 275 m, y = 365 m, a street beside the outfalls.

| Run | Flooded area, m2 | Lowland gauge peak, m | at, h | Largest depth, m | Net through outfalls, m3 |
| --- | --- | --- | --- | --- | --- |
| tide only | 0 | 0 | | 0 (all lowland dry) | 0 |
| rain only | 100 | 0.097 | 3.5 | 0.151 | 48688 out |
| **compound** | **83200** | **0.499** | **3.9** | **0.525** | 48689 out |
| no gates | 108700 | 0.591 | 3.3 | 0.612 | 48689 out; 22660 in at most |

(100 x 80 cells, 3 ranks, 30 November 2026.)

- **Tide only.** The creek follows the sea to 1.61 m at creek_low. No water
  passes an outfall: the gates shut on the tide. The lowland stays dry.
- **Rain only.** The creek stays below the pits (0.5 m), so the gates stay
  open and the outfalls carry the rain away as it falls. One cell reaches
  0.15 m.
- **Compound.** The creek rises above the pits (0.5 m) at 0.2 h, before
  the rain has filled them, and the gates stay shut until 3.8 h: no water
  leaves the town. The rain collects in the lowland. At 3.8 h the falling
  creek drops below the water in the town (about 1.5 m), the gates open,
  and the depth at the gauge peaks at 0.50 m at 3.9 h, after high water.
  Each outfall has a gauge on its pit and one on its creek cell. Between
  log lines at both of which the creek stands 0.01 m above the pit, no
  water passes the outfall: 535 to 545 log intervals per outfall, from
  0.24 to 3.79 h, the whole time the gates are shut. Between lines at
  both of which the pit stands 0.01 m above the creek, with water in it,
  water leaves the town: 37 to 58 intervals per outfall.
- **No gates.** The tide comes into the town through the outfalls (up to
  22660 m3 net) on top of the rain; the pits follow the creek to within
  0.01 m: 31 % more area floods, and the gauge peaks earlier, with high
  water.
- By the end of each run with rain, the outfalls have drained 48688 to
  48689 m3 from the town: the gates delay the drainage, they do not stop it.

The water balance of each run closes (`run_case.py` checks it).

The bounds in the checks (at most 5000 m2 for rain only; at least 60000 m2
and 0.4 m for compound; at least 90000 m2 for no gates) are regression
bounds with a margin, not closed-form values. The zero results (tide only:
no wet lowland cell, no flow through an outfall; compound: no water into
the town, no flow while the creek is above the pit) are exact. The rain-only run floods one cell, at
0.1506 m against the 0.15 m kerb; the bound of 5000 m2 leaves room for a
general rise of a few centimetres.

Failing runs, checked on 30 November 2026:

- each mode of `check_tide_rain.py` on the runs of the other modes: tide
  only on the compound run (lowland wet), rain only on the compound run
  (area), compound on the no-gates run (water comes in through o1s at
  838 s), no gates on the compound run (no water in);
- the compare test with the compound and rain-only runs swapped;
- the flap gate never shut (in `Source/FLUME_Culverts.cpp`, the return
  that stops the flow from end2 to end1 made dead): tide only fails (1350
  lowland cells wet) and compound fails (water comes into the town through
  o1s at 838 s);
- banks at 1.4 m instead of 2.0 m, below high water: tide only fails (the
  tide overtops the banks);
- tide only with `gates_open.inputs`: fails (1350 lowland cells wet).

## CTest

```bash
ctest -R tide_rain
```

| Test | What it checks |
| --- | --- |
| `tide_rain_setup` | writes the inputs into `Tests/run/tide_rain_setup` |
| `tide_rain_tide_only` | creek_low reaches 1.55 m or more; no lowland cell wet; every outfall column 0 on every log line |
| `tide_rain_rain_only` | at most 5000 m2 flooded; the outfalls take water from the town |
| `tide_rain_compound` | per outfall: no flow while the creek is 0.01 m above the pit, water out while the pit is 0.01 m above the creek; at least 60000 m2 flooded; lowland gauge at 0.4 m or more |
| `tide_rain_no_gates` | each outfall brings water into the town while the creek is above its pit; at least 90000 m2 flooded |
| `tide_rain_compare` | compound area > tide only + rain only; no gates > compound |

The runs use 3 ranks (an uneven split of the 4 boxes of 50 x 40 cells) and
need MPI. Both ends of each outfall are in one box. On 1 and 4 ranks the
compound run gives the same checked numbers. They
are not run in Debug builds.
