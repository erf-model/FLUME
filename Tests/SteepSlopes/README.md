# Steep-slope verification

## Purpose

Check sheet flow on slopes of 30 to 60 %, where flash floods and post-fire
runoff start, against closed forms. Rain falls on a steep, dry,
impermeable plane, and the run is compared with the kinematic-wave
solution:

- the water stored on the plane;
- the outflow;
- the outflow at equilibrium;
- the depth;
- the speed at the outlet.

Three slopes are run at order 2 and at order 1 with the subcell term
(`flume.subcell_reconstruction = 1`), and one slope on three grids. Two
planes with a break in slope test the place where the second-order
reconstruction falls back to its step form. Still water in a steep bowl
tests the shoreline.

Two known errors are pinned, so that any change to them is seen:

- **The first-order scheme without the subcell term (`flume.order = 1`,
  the default of the key, with `flume.subcell_reconstruction = 0`, the
  default).** When the bed falls by more than the film depth across a
  cell, the hydrostatic reconstruction drives the film too weakly.
- **`flume.sources_in_stages = 0`.** Friction acts after the stages.

The theory is in `Docs/sphinx_doc/theory/Discretization.rst`
(Hydrostatic reconstruction, Subcell bed-slope term) and
`theory/SourceTerms.rst` (Friction). The
verification page is `Docs/sphinx_doc/Verification.rst` (Rain on steep
planes).

## Files

| File | What it is |
| --- | --- |
| `inputs_steep_plane` | 40 x 2 cells of 2.5 m in 4 boxes, a plane falling at 45 % to an outflow side at x = 100 m, Manning n = 0.06, rain of 100 mm/h for 600 s, order 2, a line of the log every step. The CTests set the slope, the cells, the order and the splitting. |
| `inputs_steep_break` | The same deck with the bed from `flume.bed.file` instead of a plane. |
| `bed_break_30_60.asc`, `bed_break_60_30.asc` | 30 % above 60 %, and the reverse, with the break at x = 50 m on a cell face. Raster cells on the solver's cells of 2.5 m, written by `prepare_steep_slopes.py`. |
| `inputs_steep_bowl` | 60 x 60 cells of 4 m, a paraboloid bowl 50 m deep with a radius of 100 m. Still water at -12.5 m, wet out to r = 86.6 m, where the bed has a slope of 87 %. 50 steps. |
| `prepare_steep_slopes.py` | Writes the two bed files (`--cell` for other cell sizes, `--out` for another folder). |
| `check_steep_slopes.py` | Checks a run against the closed form (modes `plane`, `grids`, `rest`, `same` and `mirror`). |
| `plot_steep_slopes.py` | Runs the sweep of the figure: 3 slopes x 5 cell sizes x 3 schemes (order 1, order 1 with the subcell term, order 2), plus one split run. It writes `Docs/sphinx_doc/figures/steep_slopes.png` and a CSV of the errors. |
| `SteepSlopesTests.cmake` | The CTest definitions, included from `Tests/CMakeLists.txt`. |

## Data and acknowledgements

Every bed, rate and coefficient is synthetic, written for these tests. No
external data are used or redistributed, and nothing needs to be
downloaded. The rain (100 mm/h) and Manning n (0.06, as on the unburned
catchment of `Tests/BurnScar`) are round numbers, not values for a site.

## How to run

From the build directory:

```bash
ctest -R steep_ --output-on-failure
```

By hand, from an empty directory:

```bash
mpiexec -n 2 <build>/flume <repo>/Tests/SteepSlopes/inputs_steep_plane
python3 <repo>/Tests/SteepSlopes/check_steep_slopes.py plane \
    --deck <repo>/Tests/SteepSlopes/inputs_steep_plane --slope 0.45 \
    --storage-max 0.0055 --rise-max 0.0028 --depth-l1-max 0.0055 \
    --speed-max 0.002 --equilibrium-rtol 1e-6
```

The check prints each error before PASS or FAIL. The order-1 run at 30 %
on cells of 2 cm (below) takes 44132 steps, a few minutes on 4 ranks:

```bash
mpiexec -n 4 <build>/flume <repo>/Tests/SteepSlopes/inputs_steep_plane \
    flume.order=1 "flume.n_cell=5120 2" "flume.prob_hi=100 0.0390625" \
    flume.max_grid_size=1280 flume.plot_int=0 flume.bed.elevation=30 \
    "flume.bed.slope=-0.30 0"
python3 <repo>/Tests/SteepSlopes/check_steep_slopes.py plane \
    --deck <repo>/Tests/SteepSlopes/inputs_steep_plane --slope 0.30 \
    --storage-max 1 --speed-max 1
```

The figure and the full sweep take about 4 min on 4 ranks. `--work` must
be a new folder:

```bash
python3 <repo>/Tests/SteepSlopes/plot_steep_slopes.py --flume <build>/flume \
    --work steep_runs --out steep_slopes.png
```

Without `--out` the script overwrites the tracked figure
`Docs/sphinx_doc/figures/steep_slopes.png`.

## Expected Results

### Closed form

The kinematic wave on a plane of length L and slope S, with Manning n and
rain rate i (m/s). Let α = S^(1/2) / n. Per metre of width:

| Quantity | Closed form |
| --- | --- |
| depth | h = i t before t_x = (x / (α i^(2/3)))^(3/5); (i x / α)^(3/5) after |
| time to equilibrium | t_e = t_L |
| stored water | V(t) = (i / α)^(3/5) x_c^(8/5) / (8/5) + i t (L - x_c), with x_c = min(L, α i^(2/3) t^(5/3)) |
| outflow volume | Q(t) = (3/8) α i^(5/3) t^(8/3) until t_e, then Q(t_e) + i L (t - t_e) |

At 45 % the plane reaches equilibrium at t_e = 247.4 s. The outlet then
holds 6.9 mm of water moving at 0.404 m/s (Froude number 1.6). At 30 % and
60 %, t_e is 279.4 s and 227.0 s. Across a break in slope the discharge i x
is continuous, and the equilibrium depth is (i x / α)^(3/5), with α of the
plane at x.

The kinematic wave leaves out the pressure and the inertia of the film,
so it is not the exact solution of the shallow-water equations. On these
slopes the difference is 0.02 to 0.03 % of the stored water (see below).

### The largest storage error

The table gives the largest storage error over the run, as a share of the
storage at equilibrium. Rain on a plane for 600 s, 2 ranks, Release, double
precision:

| Scheme | Slope | 5 m | 2.5 m | 1.25 m | 0.625 m | 0.3125 m |
| --- | --- | --- | --- | --- | --- | --- |
| **order 2** | 30 % | 0.99 % | 0.32 % | 0.11 % | 0.06 % | 0.04 % |
| **order 2** | 45 % | 1.21 % | 0.38 % | 0.13 % | 0.06 % | 0.04 % |
| **order 2** | 60 % | 1.37 % | 0.43 % | 0.15 % | 0.07 % | 0.04 % |
| order 1 | 30 % | 52 % | 48 % | 45 % | 42 % | 38 % |
| order 1 | 45 % | 72 % | 67 % | 63 % | 60 % | 56 % |
| order 1 | 60 % | 87 % | 82 % | 78 % | 74 % | 70 % |
| order 1, subcell | 30 % | 3.86 % | 2.05 % | 1.20 % | 0.95 % | 1.17 % |
| order 1, subcell | 45 % | 3.85 % | 2.02 % | 1.14 % | 0.79 % | 0.82 % |
| order 1, subcell | 60 % | 3.83 % | 2.00 % | 1.09 % | 0.70 % | 0.64 % |
| order 2, `sources_in_stages = 0` | 30 % | 59 % | | 60 % | | 46 % |

The split row is at 30 %. At 45 % on 2.5 m the split run stores 57 % too
little water at the end (below).

### What the numbers show

- **Order 2 converges.** From 5 m to 1.25 m the error falls 3.2 and 2.9
  times per halving of the cell. On cells of 2.5 m the storage error up to
  t_e is 0.17, 0.19 and 0.21 % at 30, 45 and 60 %. The outflow at
  equilibrium is i L to 1.3e-7 or better, and the outlet speed is within
  0.13 %. The rain is exact, so the outflow error is the storage error with
  the sign changed and is not checked apart.
- **Below 1.25 m the error falls more slowly**, to 0.04 % at 0.3125 m. Two
  things set this floor:
  - The kinematic wave is not the exact solution. A steady shallow-water
    solution, computed in review and not part of this case, stores 0.02
    to 0.03 % more water than the kinematic wave at 30 to 60 %. Most of
    the difference comes from the rain, which lands with no momentum.
    Against that solution, order 2 converges at about order 1.7 down to
    0.3125 m.
  - The largest error then comes near t_e and depends on the time step.
    At 0.3125 m it is 0.043 % at the default CFL number (0.5) and 0.031 %
    at 0.25.
- **Order 1 does not converge on cells of 5 to 0.3 m.** The run is the
  same at 30, 45 and 60 % to the last bit, in depth and both discharges,
  in every cell of every plotfile. On cells of 2.5 m this holds for any
  slope from 0.48 to 100 %; at 0.47 % the run first differs. The reason is
  the bed step across a cell, S Δx (1.1 m at 45 % on 2.5 m), which is far
  above the depth (7 mm). Then the bed-slope term is g h² / (2 Δx), with no
  slope in it (`theory/SourceTerms.rst`, Friction, and
  `Docs/sphinx_doc/Limitations.rst`).
  - The film stores 38 to 87 % too much water. The outlet speed is 70 to
    93 % too low.
  - The error falls by only 6 to 7 % per halving of the cell from 5 to
    1.25 m, and faster on finer cells. On 2 cm cells, where S Δx = 6 mm
    is below the depth near the outlet (7.7 mm), the plane at 30 % still
    stores 16 % too much. Its outlet speed is 12 % low.
  - The outflow approaches i L, because mass is conserved (within 7e-4 of
    it at 600 s, 45 %, 2.5 m). The outlet cell's discharge h u is 83 %
    low. The flux through the outlet face is the Riemann flux between a
    wet cell and the dry part of the step, not h u.
- **Order 1 with the subcell term converges on coarse cells.** With
  `flume.subcell_reconstruction = 1` the higher cell of a face whose low
  side is dry on the step gets the slope term of the bed it drops to
  (Chen and Noelle 2015). The film is then driven with g h S (1 - β/2),
  β = h / (S Δx), in place of g h² / (2 Δx).
  - On 2.5 m the film stores 2.05, 2.02 and 2.00 % too much at 30, 45 and
    60 %, against 48 to 82 % without the term. The outlet speed is 0.32 to
    0.43 % high.
  - From 5 to 1.25 m the error falls 1.91 and 1.77 times per halving at
    45 %.
  - On finer cells it stops falling, and at 30 % it grows from 0.95 % on
    0.625 m to 1.17 % on 0.3125 m. There the bed drop over a cell nears
    the depth, where the term is half what it should be, with or without
    the option (`Docs/sphinx_doc/Limitations.rst`).
  - The plane falling to x = 0, to y = 100 m and to y = 0 gives the same
    run, mirrored, to 5e-18 m: the term acts the same on all four faces.
- **Friction after the stages.** With `sources_in_stages = 0` (order 2)
  the film runs off too fast. It stores 57 % too little water at 45 % on
  2.5 m, and its outflow overshoots i L by 22 % at 155 s. This is the error
  found in `Tests/BurnScar`, on a plane. It depends on the time step as
  well as the cell: at CFL 0.25 the same run stores 70 % too little. The
  CTest band holds for the default CFL number (0.5) only.
- **Slope breaks.** At order 2 the break costs little. The stored water
  is within 0.60 % (30 % above 60 %) and 0.52 % (the reverse) of the
  equilibrium. Depth L1 is 0.58 and 0.59 %.
- **Steep bowl.** Still water stays at rest. The largest discharge after
  50 steps is 1.2e-13 m²/s at order 1 (with and without the subcell
  term) and 6.1e-13 m²/s at order 2, below 1e-12 in double precision. The depth change is at most 7e-15 m.

### Recommendation

For thin flow on steep ground, use `flume.order = 2` with the default
`flume.sources_in_stages = 1`. Where order 1 is wanted (it costs about
half the work per step), set `flume.subcell_reconstruction = 1`: within
4 % on 5 m and 2 % on 2.5 m here. It is off by default so that existing
answers do not change. Keep it off with buildings or cliffs next to thin
films, where it gives speeds of about √(g Δz) and short time steps
(`Docs/sphinx_doc/Limitations.rst`).

### Time steps

At order 2 on 2.5 m, 600 s takes 383, 396 and 407 steps at 30, 45 and 60 %.
The steeper slope costs 6 % more steps, through the faster flow. The count
doubles with each halving of the cell (195 to 2971 steps at 30 %, 5 m to
0.3125 m). At order 1 the count is 144 to 2301 steps, the same at every
slope. With the subcell term the count on 2.5 m is 382, 395 and 406 at
30, 45 and 60 %, against 284 without it. These counts give the cost of a
run on steep terrain.

The numbers are what the runs give, not the bounds the checks use
(`SteepSlopesTests.cmake`).

## CTest

| Test | What is checked | Result |
| --- | --- | --- |
| `steep_plane_30`, `_45`, `_60` | Order 2 on 2.5 m. Storage at every line ≤ 0.55 %, and ≤ 0.28 % up to t_e; outflow at equilibrium i L to 1e-6; depth L1 ≤ 0.55 %; outlet speed within 0.2 % | storage 0.32, 0.38, 0.43 %; up to t_e 0.17, 0.19, 0.21 %; 383, 396, 407 steps |
| `steep_plane_45_cell5`, `_cell1p25` | Order 2 on 5 and 1.25 m, storage ≤ 1.6 % and ≤ 0.17 % | 1.21 %, 0.13 % |
| `steep_plane_45_grids` | From 5 to 2.5 to 1.25 m the storage error falls at least 2.5 times per halving, and is ≤ 0.17 % on 1.25 m | 3.15, 2.91; 0.13 % |
| `steep_plane_45_order1` | Order 1 with the subcell term on 2.5 m. Storage ≤ 2.7 %, ≤ 1.8 % up to t_e; depth L1 ≤ 2.7 %; outlet speed within 0.55 %; outflow at equilibrium i L to 1e-6 | 2.02 %; 1.34 %; 2.00 %; +0.39 % |
| `steep_plane_45_order1_cell5`, `_order1_cell1p25` | The same on 5 and 1.25 m, storage ≤ 5 % and ≤ 1.5 % | 3.85 %, 1.14 % |
| `steep_plane_45_order1_grids` | From 5 to 2.5 to 1.25 m the storage error falls at least 1.6 times per halving, and is ≤ 1.5 % on 1.25 m | 1.91, 1.77; 1.14 % |
| `steep_plane_30_order1`, `_60_order1` | The subcell term on 2.5 m at 30 and 60 %, bounds as at 45 %, outlet speed within 0.56 % | 2.05, 2.00 %; +0.32, +0.43 % |
| `steep_plane_45_order1_flip_x`, `_swap_xy`, `_swap_flip` | The plane falling to x = 0, to y = 100 m and to y = 0: the last plotfile equals that of `steep_plane_45_order1`, mirrored, to 1e-9 of each field (1e-5 in single precision) | 5e-18 m |
| `steep_plane_45_order1_audusse` | Order 1 with `subcell_reconstruction = 0`: stored water at the end between +60 and +75 %, outlet speed at least 80 % low | +67 %, -90 % |
| `steep_plane_45_order1_default` | Order 1 without the key: plotfiles equal to those of `_audusse`, byte for byte | identical |
| `steep_plane_30_order1_audusse`, `_60_order1_audusse` | Order 1 with `subcell_reconstruction = 0`: depth and discharges of all plotfiles equal to those at 45 % to the last bit; the bed is the plane of 30 or 60 % | 0 cells differ |
| `friction_channel_subcell` | Uniform flow 1 m deep with the subcell term: plotfiles equal to those of `friction_channel`, byte for byte (no face is partially wet) | identical |
| `abort_subcell_reconstruction_two`, `_order2`, `_weirs`, `_bridges`, `_discharge` | The key is 0 or 1; any value at order 2 stops the run, and 1 with weirs, bridges or a discharge segment | 5 aborts |
| `steep_plane_45_split` | `sources_in_stages = 0`: stored water at the end between -65 and -48 % | -57 % |
| `steep_break_30_60`, `steep_break_60_30` | Stored water ≤ 0.75 % from the equilibrium, depth L1 ≤ 0.75 %, outlet speed within 0.2 %, outflow at equilibrium i L to 1e-6 | 0.60, 0.52 % |
| `steep_bowl_rest_order1`, `_order1_subcell`, `_order2` | 3 ranks, 50 steps. Depth unchanged and discharges zero within 64 epsilons of the scale (1.6e-11 m²/s) | 1.2e-13, 1.2e-13, 6.1e-13 m²/s |

Every plane check also requires the bed of every cell to be the plane (or
the two planes) within 8 epsilons of max(1 m, the highest bed). A run with
the wrong bed file or slope fails there. A check fails as well on a
missing or malformed file, a value that is not finite, a log without a
line every step, or a last plotfile that is not of the last step.

All 27 steep tests take about 4 s on 2 ranks. They also pass, with the
7 subcell, friction-channel and abort tests:

- in single precision without MPI, with the outflow at equilibrium to
  1e-5 and the mirror tests to 1e-5;
- in a build with AMReX testing (SNaN fills, invalid-operation traps,
  empty arena), with one tile per box and with tiles of 8.

Failing runs: check_steep_slopes.py must fail on each.

| Change | Fails |
| --- | --- |
| Manning n 2 % high | `steep_plane_45` (storage, depth, speed) |
| Rain 1 % high | `steep_plane_45` (storage, outflow at equilibrium) |
| The two bed files swapped | `steep_break_30_60` (bed 14.6 m off) |
| Order 2 under the band of order 1 without the subcell term, and the default under the split band | `steep_plane_45_order1_audusse`, `steep_plane_45_split` |
| Order-1 runs without the subcell term under the order-1 grid check, and order-1 runs with it under the order-2 grid check | `steep_plane_45_order1_grids` (1.07), `steep_plane_45_grids` (1.91) |
| An order-2 run at 60 % against the order-1 run at 45 % | `steep_plane_60_order1_audusse` |
| The order-1 run at 30 % with its slope key lost | `steep_plane_30_order1_audusse` (bed) |
| A NaN in the log, or the last plotfile removed | `steep_plane_45` |
| Friction with h^(5/2) in place of h^(7/3) (`FLUME_Friction.cpp`) | the 3 order-2 planes, both grids, both breaks |
| No in-cell slope term at order 2 (`FLUME_Advance.cpp`) | the same, and `steep_plane_45_split` |
| No reconstruction cut on the low side of a face (`FLUME_Riemann.H`) | `steep_bowl_rest_order1`, `_order2` |
| Subcell term on the west face with the wrong sign (`FLUME_Advance.cpp`) | `steep_plane_45_order1_flip_x` |
| Subcell term on the south face with the wrong sign | `steep_plane_45_order1_swap_flip` |
| North face given the south face's depth | `steep_plane_45_order1_swap_xy` |
| Subcell term without its `max(0, ·)` (`FLUME_Riemann.H`) | `friction_channel_subcell`, `steep_bowl_rest_order1_subcell` |
| Subcell term never on | the 6 subcell planes, the grid check and the 3 mirrors |
| Subcell term always on | `steep_plane_45_order1_audusse`, `_default`, `steep_plane_30_order1_audusse`, `_60_order1_audusse` |
| No abort with a discharge segment (`FLUME_Inputs.cpp`) | `abort_subcell_reconstruction_discharge` |
