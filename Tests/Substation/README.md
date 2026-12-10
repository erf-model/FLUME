# A substation on a river floodplain: wall, pump and gated outfall

## Purpose

An idealised flood study of an electrical substation. A river in flood
rises around the site while rain falls on it. The yard is protected by a
flood wall, a sump pump and an outfall culvert with a flap gate. The
equipment (transformers, breakers, the control house) fails when the water
reaches the top of its pad or the door sill. The case asks the questions of
such a study: does the wall keep the river out, do the pump and the outfall
clear the rain from inside the wall, what happens when the gate is left
open, and what happens when the river overtops the wall.

A study of Iowa's electric distribution utilities by Krishnamoorthy et al.
(2026) found that substations in flood plains are the largest single points
of failure, and that walls, elevation and relocation of substations could not
be modelled there for lack of data on depth, timing and the works. This case
shows how FLUME gives those numbers for one site.

The case is built from FLUME's own features: a stage boundary for the
river, a hyetograph for the rain, a raised bed for the pads, a building for
the control house, weirs (`flume.weirs.*`) for the wall, a pump with a
curve and on/off levels (`flume.pumps.*`), a culvert with a flap gate
(`flume.culverts.*`) and gauges. It needs no change to the solver. It is
the first of four planned pieces of work on substation studies. The time
each asset spends flooded is worked out here by the check script from the
gauges; the later pieces would add it to the code, with walls that change
in time and breach. Not here: output that ERAD, the asset fragility tool
used by Krishnamoorthy et al. (2026), can read.

The site:

| Item | Value |
| --- | --- |
| Domain | 300 m (x, along the river) by 200 m (y, away from it), 75 x 50 cells of 4 m |
| Datum | the river bed, 0 m |
| River | outside the domain: its level is a stage boundary on the side y = 0 |
| Floodplain | z = 0.01 y, from 0 m at the river side to 2.0 m at y = 200 m |
| Yard | 120 x 80 m, 88 <= x < 208 m, 60 <= y < 140 m; z = 1.0 + 0.002 (y - 60) + 0.001 (x - 88), falling to its corner at (88, 60), 0.4 m above the floodplain there |
| Sump | one 4 m cell, 88 <= x < 92 m, 60 <= y < 64 m, bed 0.5 m |
| Transformer pads | T1, T2, T3: 12 x 12 m at y = 88 to 100 m, x from 112, 140 and 168 m; top 0.3 m above the yard at their centre (1.398, 1.426, 1.454 m) |
| Breaker pads | B1, B2: 12 x 4 m at y = 108 to 112 m, x from 112 and 168 m; top 0.2 m above the yard (1.330, 1.386 m) |
| Control house | 20 x 16 m, 136 <= x < 156 m, 112 <= y < 128 m, a building 4 m high; door sill 0.4 m above the yard in front of it (1.558 m) |
| Flood wall | four weirs on the yard edges, crest 2.3 m (design level 1.7 m plus 0.6 m freeboard), coefficient 1.0 (`walls.inputs`) |
| Pump | intake in the sump, outlet on the floodplain at (82, 62) m; 0.05 m3/s up to a lift of 1.5 m, falling to 0 at 3 m; on at 0.8 m, off at 0.6 m (`pump.inputs`, `pump_curve.txt`) |
| Outfall | box culvert 0.6 x 0.6 m, floor 0.5 m, coefficient 0.8, from the sump to a ditch cell at (90, 54) m with bed 0.4 m; flap gate on the ditch end (`outfall.inputs`); `outfall_open.inputs` leaves it open |
| Design flood | river 0 m at the start, rising to 1.7 m at 1 h, held to 1.5 h, back to 0 m at 2.5 h (`stage_design.txt`) |
| Extreme flood | the same times, peak 2.6 m, 0.3 m over the wall (`stage_extreme.txt`) |
| Rain | on the whole domain, 0 at the start, 30 mm/h at 1 h, 0 at 2.5 h; 37.5 mm in all |
| Friction | Manning n = 0.035 |
| Run | 10800 s, HLLC second order, CFL 0.45; the domain starts dry |

Five runs:

| Run | River | Wall | Pump | Outfall gate |
| --- | --- | --- | --- | --- |
| baseline | design | none | none | no outfall |
| walled | design | yes | yes | shut against the river |
| no pump | design | yes | none | shut against the river |
| gate open | design | yes | yes | open (`flap_gate = 0`) |
| overtopped | extreme | yes | yes | shut against the river |

## Files

| File | What it is |
| --- | --- |
| `prepare_substation.py` | writes `bed.asc`, `buildings.asc`, `stage_design.txt`, `stage_extreme.txt`, `rain.txt`, `pump_curve.txt`, `walls.inputs`, `pump.inputs`, `outfall.inputs` and `outfall_open.inputs`; prints the yard area and the critical level of each asset |
| `inputs_substation` | the deck shared by all runs: grid, river boundary, gauges, building height, friction, flood maps. The bed, buildings, rain, river level and works come on the command line |
| `check_substation.py` | the checks of each run |
| `plot_substation.py` | draws `Docs/sphinx_doc/figures/substation.png` from the five runs (needs matplotlib) |
| `SubstationTests.cmake` | the CTest tests |

## Data and acknowledgements

The case is synthetic. No data was downloaded and none is redistributed.
The site, river, rain and works are made up to show the method; they do
not stand for any real substation or event.

The reason for the case comes from G. Krishnamoorthy, R. Matsuda-Dunn,
W. Zhang, A. Latif, A. Poudyal and V. Westfallen, *Strategies for Flood
Resilience and Grid Investment Among Iowa's Electric Distribution
Utilities*, National Laboratory of the Rockies, NLR/TP-6A40-97408, 2026,
https://www.nlr.gov/docs/fy26osti/97408.pdf. We thank the authors. No
data from the report is used.

## How to run

From an empty directory, with an MPI build, write the inputs:

```bash
python3 <repo>/Tests/Substation/prepare_substation.py --out setup
```

Then the walled run, and its check:

```bash
mkdir walled && cd walled && mpiexec -n 4 <build>/flume <repo>/Tests/Substation/inputs_substation flume.bed.file=../setup/bed.asc flume.buildings.file=../setup/buildings.asc flume.rain.type=hyetograph flume.rain.file=../setup/rain.txt flume.rain.interpolation=linear flume.plot_int=2000 flume.bc.river.file=../setup/stage_design.txt FILE=../setup/walls.inputs FILE=../setup/pump.inputs FILE=../setup/outfall.inputs && cd ..
```

```bash
cd walled && python3 <repo>/Tests/Substation/check_substation.py walled && cd ..
```

The other runs, each in its own directory with its mode of the check:
`baseline` without the three `FILE=` keys; `no_pump` without
`FILE=../setup/pump.inputs`; `gate_open` with
`FILE=../setup/outfall_open.inputs` in place of `outfall.inputs`;
`overtopped` with `stage_extreme.txt` in place of `stage_design.txt`. Each
run takes 32000 to 50000 steps, 11 to 17 s on 4 ranks. Then draw the
figure from the five:

```bash
python3 <repo>/Tests/Substation/plot_substation.py setup baseline walled no_pump gate_open overtopped substation.png
```

## Expected Results

An asset is flooded when the water stands 0.01 m or more above its
critical level. The rain alone leaves a film of about 1 mm on the pads,
which does not count.

| Run | Assets flooded | Peak over B1, m | B1 flooded, h | Pumped, m3 | Outfall net, m3 | Over the wall, m3 |
| --- | --- | --- | --- | --- | --- | --- |
| baseline | all 6 | 0.386 | 0.92 | | | |
| **walled** | **none** | 0.000 | 0 | 267.0 | 86.6 out | 0 |
| no pump | none | 0.000 | 0 | | 353.6 out | 0 |
| gate open | T1, B1, B2 | 0.096 | 0.72 | 455.3 | 156.8 in | 0 |
| overtopped | all 6 | 1.313 | 2.07 (to the end) | 422.9 | 5411.3 out | 10682.7 in |

(75 x 50 cells, 4 ranks, 1 December 2026.)

- **Baseline.** The river floods the yard to its own level. Every asset is
  flooded, by 0.16 m (door) to 0.39 m (B1), for 0.66 to 0.92 h. At the end
  of the hold the yard gauges read the river level, 1.7 m, to 3.1 mm: the
  end of the rise starts a slosh of the closed floodplain, 17 mm at 1 h,
  that has not quite died out by 1.5 h.
- **Walled.** No water crosses the wall. The rain that falls inside it
  (360 m3) runs to the sump. The pump starts at 0.55 h and stops for the
  last time at 2.13 h, after four starts; it moves 267 m3, always at the
  0.05 m3/s of its curve (the lift is at most 0.94 m). The outfall's gate is shut by
  the river from 0.33 h to 2.13 h; the outfall drains 86.6 m3, almost all
  of it once the river has fallen. The sump peaks at 1.09 m; no asset is flooded.
- **No pump.** The outfall alone drains 353.6 m3, after the river falls.
  The sump peaks at 1.16 m, 0.07 m higher than with the pump, and still no
  asset is flooded: for this rain the pump is not needed.
- **Gate open.** The river comes in through the outfall while it stands
  above the sump: 2453 m3 in all over those intervals, 156.8 m3 net over
  the run, with the pump working against it. The three lowest pads (B1,
  B2, T1) flood, B1 by 0.10 m for 0.72 h; T2 reaches its level but not
  0.01 m over it.
- **Overtopped.** The river passes the crest at 0.89 h and 10683 m3 come
  over the wall. The yard fills to the river level. Once the river falls
  below the crest the wall holds the water in: at 3 h the yard still stands
  at 1.715 m and every asset is still flooded, after more than 2 h. Only the
  outfall and the pump drain it.

The water balance of each run closes (`run_case.py` checks it).

The checks, against numbers that do not come from the solver:

- **Rain.** The rain column equals the hyetograph integrated by hand over
  the domain (60000 m2), checked to 1e-6 of the total; the runs agree to 9e-13 m3.
- **Still water.** In the baseline the yard gauges read the river level
  of the stage file to 5 mm from 5000 to 5400 s; every asset is flooded by
  0.1 m or more at 5400 s.
- **Wall.** With the design flood every weir column is exactly 0 on every
  line of the log.
- **Yard volume.** At every plotfile the water in the yard (depth times
  cell area over the 600 cells inside the wall) equals the rain on the yard
  (9600 / 60000 of the rain column), less the pumped column, plus the
  outfall's end1 column (plus the yard side of the weir columns when the
  wall is overtopped), to 1e-9 of the rain on the yard plus a number of epsilons
  (of the state, from the header of `water_balance.txt`) of the most water
  the yard holds at a plotfile. The epsilons are for the rounding of the
  depths, which every step leaves in the state. The runs close to 3e-13 m3
  (2.5e-11 m3 overtopped); in epsilons of the most water in the yard:

  | Run | Most water in the yard | Double | Single | Allowed (`YARD_EPS`) |
  | --- | --- | --- | --- | --- |
  | walled | 110.8 m3 | 11 | 111 | 512 |
  | no_pump | 315.7 m3 | 3.2 | 370 | 1536 |
  | gate_open | 2519 m3 | 4.9 | 207 | 1024 |
  | overtopped | 13550 m3 | 8.5 | 204 | 1024 |

  Each allowance is 4.1 to 5.0 times what single precision needs. With no other way in or out, this also
  shows that the wall holds at its four corners.
- **Gate.** The end1 column never rises. Between log lines at both of
  which the ditch stands 0.01 m or more above the sump, it does not change
  (457 intervals walled); between lines at which the sump stands 0.01 m
  above the ditch and the floor of the barrel, it falls (107 intervals).
- **Pump.** Between log lines the pumped column rises by at most 0.05 m3/s
  times the time; in 441 intervals (walled) it rises by exactly that, to
  1e-9 plus 64 epsilons of it: the curve is flat below a lift of 1.5 m,
  and the lift (outlet gauge minus sump gauge) stays below it. A
  single-precision run rounds the depth of the sump cell at every step and
  stays within 14 epsilons.
- **Gate open.** At least 50 m3 come in while the ditch stands above the
  sump, and B1 is flooded by at least 0.05 m.
- **Overtopped.** In every log interval the water over the wall is at most
  that of the free broad-crested weir law with a coefficient of 1 along the
  whole wall (400 m), with the head the highest outside gauge over the
  crest plus 0.02 m (at most 0.82 of it). The 0.02 m is a margin from the
  run: the highest wet cell outside the wall stays within 0.4 mm of the
  highest outside gauge. The drowned branch of the law is never above the
  free one, so this check does not test it. None crosses while every gauge is
  0.05 m or more below the crest; every asset is flooded by 0.5 m or more.

The bounds of 5 mm (still water), 0.05 m (B1 with the gate open) and
0.5 m (overtopped) are regression bounds with a margin. The zero results
(no water over the wall, none through the shut gate) and the yard volume
are exact to round-off.

Failing runs, checked on 1 December 2026 (each fails its check):

- wall crest 1.6 m, below the design flood: walled fails (water crosses the
  west wall at 3392 s);
- the north wall 8 m short of the corner (`wall_north.end = 200 140`):
  walled fails (the yard holds 12.08 m3 at 1037 s, the balance gives
  11.90 m3);
- each weir one face short at its end (in `Source/FLUME_FaceLine.cpp`,
  `last` less 1), which opens a gap at three corners of the yard: walled
  fails (yard volume at 1037 s);
- `outfall_open.inputs` in the walled run: walled fails (water comes in
  through the gate at 1171 s);
- pump curve times 0.9: walled fails (no interval at 0.05 m3/s);
- rain times 0.95: walled fails (rain column 113 m3 off the hyetograph);
- design flood at 1.6 m: baseline fails (1.602 m at 5000 s);
- the gated outfall checked as gate open: fails (no water comes in);
- weir coefficient 1.5 in the overtopped run: overtopped fails (339 m3 over
  the wall in 9 s against 334 m3 for the free weir law);
- each mode of `check_substation.py` on the runs of the other four modes.

## CTest

```bash
ctest -R substation
```

| Test | What it checks |
| --- | --- |
| `substation_setup` | writes the inputs into `Tests/run/substation_setup` |
| `substation_baseline` | rain; still water at the river level to 5 mm; every asset flooded by 0.1 m |
| `substation_walled` | rain; weir columns 0; yard volume to 1e-9 plus 512 epsilons of the most water in the yard; gate never lets water in, shut and open intervals; pump at exactly its curve; no asset flooded |
| `substation_no_pump` | as walled, without the pump |
| `substation_gate_open` | rain; weir columns 0; yard volume; 50 m3 in through the open outfall; B1 flooded by 0.05 m |
| `substation_overtopped` | rain; yard volume with the weirs; water over the wall under the free weir law; every asset flooded by 0.5 m |

The runs use 4 ranks (an uneven split of the 6 boxes of 25 x 25 cells) and
need MPI. The box seams lie at x = 100 and 200 m and at y = 100 m, so
every wall crosses a seam. The walled run gives the same
numbers to the last bit on 1, 3 and 4 ranks, with one box per rank and
with tiles of 8 x 8, with `amrex.init_snan=1`, `fab.do_initval=1` and
`amrex.fpe_trap_invalid=1`. They are not run in Debug builds.
