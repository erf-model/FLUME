#!/usr/bin/env python3
"""Check a run of the burned-catchment case (inputs_burn_scar, README.md).

    check_burn_scar.py unburned|low|half|high [--cell DX] [--split stages|after]
    check_burn_scar.py fine --coarse DIR
    check_burn_scar.py compare --runs DIR DIR DIR DIR

Run in the directory of the run. Reads water_balance.txt (the CTests write
a line every step, flume.log_int = 1), asset_levels.txt and the last
plotfile, and writes burn_scar_summary.txt, which compare, fine and
plot_burn_scar.py read.

Each check of a run is against a number that does not come from the
solver: the rain of rain.txt, the canopy store min(P, f C) of each class,
and the Green-Ampt closed form with the scaled conductivity. The burn
class of every cell comes from prepare_burn_scar.py, the table from its
TABLE. Tolerances are a number of machine epsilons of the build (the
'# epsilon' line of the log) times the rain on the domain.

Checks of a run (unburned, low, half, high):

  * classes: burn_severity of the last plotfile is the class
    prepare_burn_scar.py gives each cell (the unburned run has no field).
  * rain: the rain column is the domain area times the rain of rain.txt
    fallen by the time of the line, at every line.
  * canopy: the intercepted column is the sum over the classes of their
    area times min(P, f C), at every line.
  * ponding: until the earliest closed-form ponding time t_p of the
    classes in the run, no cell holds water. At every line with a time up
    to t_p, stored is 0, every culvert and outflow column is 0, and the
    infiltrated column is the rain less the intercepted column. The first
    line with water on the surface comes after t_p and at most two steps
    after it (the step that holds t_p, and one more where a step straddles
    a change of the rain rate, whose mean rate sets the ponding depth
    of that step).
  * bound: at every line the infiltrated column is at least the sum over
    the classes of their area times F0, the Green-Ampt loss of a cell
    whose water runs off as soon as it is not infiltrated. Run-on from
    other cells can only add to a cell's supply, so it can only add to its
    loss; equality would need no water to run on anywhere. (The step is
    monotone in the water a cell holds; over many steps the comparison
    also needs the throughfall rate not to fall inside a step while the
    soil capacity changes fast, which holds for this hyetograph.) So the water
    that runs off (out + stored) is at most the rain less the canopy and
    that closed form. This holds when the rain and the infiltration act
    together after the explicit stages (flume.sources_in_stages = 0,
    --split after): then it is checked to the tolerance below. With the
    default, the rain is added on the first stage at second order and
    the stages can move part of a cell's new rain to its neighbours
    before the infiltration acts, so a cell on a ridge can infiltrate less
    than the closed form. The runs on 5 m fall short by at most 5.1e-5 of
    the closed form (0.072 m3, the unburned run, 32 s after ponding,
    while the steps are still those of the dry catchment, 19 s; the half
    and high runs not at all); with --split stages (the default) the bound
    is checked to BOUND_STAGES = 1e-4 of the closed form, twice the
    shortfall seen: a regression limit, not a bound.
  * assets: the gauges whose water stood above their critical level are
    those this case was laid out to show: none unburned; the pole at low
    severity; the pole and the pad half burned; the road, the pole and the
    pad at high severity. Not with --split after, which changes the
    runoff (README.md).

fine (the high run on cells of 2.5 m): the checks of high on its grid,
then, against the high run on cells of 5 m (--coarse), the peak outflow
and the runoff volume within 2 % and the times above the road and the
pad within 5 %. The pole, in a channel two cells wide on 5 m, is not
compared; README.md gives its change.

compare (the four runs on 5 m, in the order unburned, low, half, high):
the peak outflow and the runoff volume rise from each run to the next.

The peak outflow is the largest mean discharge through the southern side
over a window of WINDOW = 60 s, from the out_outlet column.
"""
import argparse
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import check_plotfile as cp  # noqa: E402
import prepare_burn_scar as case  # noqa: E402


def deck_value(key):
    """The value of KEY in inputs_burn_scar, the deck every run reads."""
    for line in (HERE / "inputs_burn_scar").read_text().splitlines():
        f = line.split("#")[0].split("=")
        if len(f) == 2 and f[0].strip() == key:
            return float(f[1])
    sys.exit(f"check_burn_scar: FAIL: no {key} in inputs_burn_scar")


CONDUCTIVITY = deck_value("flume.infiltration.green_ampt.conductivity") / 3.6e6   # m/s
SUCTION = deck_value("flume.infiltration.green_ampt.suction") / 1e3               # m
DEFICIT = deck_value("flume.infiltration.green_ampt.deficit")
CANOPY = deck_value("flume.interception.capacity") / 1e3                          # m
WINDOW = 60.0                      # s
TOL_EPS = 64                       # machine epsilons of the rain on the domain
BOUND_STAGES = 1e-4                # of the closed form, with --split stages
EXPECT_FLOODED = {"unburned": set(), "low": {"pole"}, "half": {"pole", "pad"},
                  "high": {"road", "pole", "pad"}}
# Regression band on the 5 m runs with flume.sources_in_stages = 1: peak outflow (m3/s),
# volume out (m3), volume through the culvert (m3) and time above the critical level at the
# road and the pad (s). Not a closed form: it catches a lost culvert or a changed burn table.
PINNED = {"unburned": (0.0329, 51.1, 53.7, 0.0, 0.0),
          "low": (0.3057, 274.8, 276.9, 0.0, 0.0),
          "half": (0.5725, 636.3, 633.7, 0.0, 722.0),
          "high": (1.1019, 1225.2, 1136.4, 356.0, 1434.0)}
PIN_BAND = 0.05
SUMMARY = "burn_scar_summary.txt"


def fail(msg):
    sys.exit(f"check_burn_scar: FAIL: {msg}")


def factors(cls):
    """Conductivity and canopy factors of class CLS (1 for class 0)."""
    for c, k, _, f in case.TABLE:
        if c == cls:
            return k, f
    return 1.0, 1.0


def cell_classes(kind, dx):
    """{class: number of cells} on cells of DX m."""
    nx, ny = round(case.LX / dx), round(case.LY / dx)
    counts = {}
    for j in range(ny):
        for i in range(nx):
            c = 0 if kind == "unburned" else case.severity(kind, (i + 0.5) * dx, (j + 0.5) * dx)
            counts[c] = counts.get(c, 0) + 1
    return counts


def throughfall_pieces(cap):
    """Pieces (t0, t1, rate m/s) of the rain reaching the ground under a
    canopy of capacity CAP m: none until the rain fallen reaches CAP, then
    all of it."""
    times = [t for t, _ in case.RAIN]
    rates = [r / 3.6e6 for _, r in case.RAIN]
    t_full = None
    if cap <= 0.0:
        t_full = times[0]
    else:
        for (t0, r), t1 in zip(zip(times, rates), times[1:]):
            if r > 0.0 and case.rain_depth(t1) >= cap:
                t_full = t0 + (cap - case.rain_depth(t0)) / r
                break
    pieces = []
    for k in range(len(times)):
        t0 = times[k]
        t1 = times[k + 1] if k + 1 < len(times) else math.inf
        r = rates[k]
        if t_full is None or t1 <= t_full:
            pieces.append((t0, t1, 0.0))
        elif t0 >= t_full:
            pieces.append((t0, t1, r))
        else:
            pieces.append((t0, t_full, 0.0))
            pieces.append((t_full, t1, r))
    return pieces


def ponded_step(f1, k, m, tau):
    """F2 of the integrated Green-Ampt equation k tau = (F2 - F1) - m ln((F2 + m) / (F1 + m))."""
    f2 = f1 + k * tau + math.sqrt(2.0 * m * k * tau)   # an upper bound
    for _ in range(100):
        g = (f2 - f1) - m * math.log((f2 + m) / (f1 + m)) - k * tau
        dg = 1.0 - m / (f2 + m)
        step = g / dg
        f2 -= step
        if abs(step) <= 1e-15 * (f2 + m):
            break
    return f2


class GreenAmpt:
    """The Green-Ampt loss of one cell of a class with runoff at once: the
    rate is min(i, K (1 + M / F)) with i the throughfall rate."""

    def __init__(self, k_factor, canopy_factor):
        self.k = CONDUCTIVITY * k_factor
        self.m = SUCTION * DEFICIT
        self.pieces = throughfall_pieces(CANOPY * canopy_factor)
        self.t_pond = None
        f = 0.0
        for t0, t1, i in self.pieces:
            if i > self.k:
                fs = self.k * self.m / (i - self.k)
                if f >= fs:
                    self.t_pond = t0
                    break
                if f + i * (t1 - t0) > fs:
                    self.t_pond = t0 + (fs - f) / i
                    break
            f += i * (min(t1, 1e30) - t0) if i > 0.0 else 0.0

    def loss(self, t):
        f = 0.0
        for t0, t1, i in self.pieces:
            if t <= t0:
                break
            tau = min(t, t1) - t0
            if i <= self.k:
                f += i * tau
                continue
            fs = self.k * self.m / (i - self.k)
            if f < fs:
                t_s = (fs - f) / i
                if tau <= t_s:
                    f += i * tau
                    continue
                f, tau = fs, tau - t_s
            f = ponded_step(f, self.k, self.m, tau)
        return f


def read_log(path="water_balance.txt"):
    text = Path(path).read_text().splitlines()
    eps = None
    cols = None
    rows = []
    for line in text:
        if line.startswith("# epsilon"):
            eps = float(line.split()[2])
        elif line.startswith("# step"):
            cols = line[2:].split()
        elif line and not line.startswith("#"):
            rows.append([float(v) for v in line.split()])
    if eps is None or cols is None or len(rows) < 2:
        fail(f"{path}: no epsilon line, header or lines")
    return eps, {c: [r[k] for r in rows] for k, c in enumerate(cols)}


def peak_outflow(log):
    """Largest mean discharge over WINDOW s through the southern side, and
    the middle of its window."""
    t, v = log["time"], log["out_outlet"]
    best, when = 0.0, 0.0
    j = 0
    for k in range(len(t)):
        while t[k] - t[j] > WINDOW:
            j += 1
        # the volume at t[k] - WINDOW, interpolated in the log
        a = t[k] - WINDOW
        if a < t[0]:
            continue
        jj = max(j - 1, 0)
        while t[jj + 1] < a:
            jj += 1
        va = v[jj] + (v[jj + 1] - v[jj]) * (a - t[jj]) / (t[jj + 1] - t[jj])
        q = (v[k] - va) / WINDOW
        if q > best:
            best, when = q, t[k] - 0.5 * WINDOW
    return best, when


def read_assets(path="asset_levels.txt"):
    out = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        out[f[0]] = {"first_above": float(f[6]), "time_above": float(f[8]),
                     "max_over_level": float(f[12])}
    return out


def check_classes(kind, dx):
    plt = cp.last_plotfile("plt")
    names = cp.read_header(plt / "Header")["vars"]
    h, cells, _ = cp.read_plotfile(plt, names)
    if kind == "unburned":
        if "burn_severity" in names:
            fail("the unburned run has a burn_severity field")
        return
    nx, ny = h["domain_hi"][0] + 1, h["domain_hi"][1] + 1
    if (nx, ny) != (round(case.LX / dx), round(case.LY / dx)):
        fail(f"plotfile has {nx} x {ny} cells, not those of --cell {dx}")
    k = names.index("burn_severity")
    bad = sum(1 for (i, j), v in cells.items()
              if v[k] != case.severity(kind, (i + 0.5) * dx, (j + 0.5) * dx))
    if bad:
        fail(f"burn_severity differs from prepare_burn_scar.py in {bad} cell(s)")
    print(f"  classes: burn_severity of all {nx * ny} cells as prepare_burn_scar.py")


def check_run(kind, dx, split="stages"):
    eps, log = read_log()
    counts = cell_classes(kind, dx)
    area = dx * dx
    a_dom = case.LX * case.LY
    tol = TOL_EPS * eps * a_dom * case.rain_depth(case.RAIN[-1][0])
    models = {c: GreenAmpt(*factors(c)) for c in counts}
    caps = {c: CANOPY * factors(c)[1] for c in counts}
    check_classes(kind, dx)

    t = log["time"]
    worst_rain = worst_canopy = 0.0
    for k, tk in enumerate(t):
        p = case.rain_depth(tk)
        worst_rain = max(worst_rain, abs(log["rain"][k] - a_dom * p))
        s = sum(n * area * min(p, caps[c]) for c, n in counts.items())
        worst_canopy = max(worst_canopy, abs(log["intercepted"][k] - s))
    if worst_rain > tol:
        fail(f"rain column off the hyetograph by {worst_rain:.3e} m3 (tolerance {tol:.3e})")
    if worst_canopy > tol:
        fail(f"intercepted column off min(P, f C) by {worst_canopy:.3e} m3 (tolerance {tol:.3e})")
    print(f"  rain and canopy: within {max(worst_rain, worst_canopy):.2e} m3 of the closed form "
          f"at all {len(t)} lines (tolerance {tol:.2e})")

    ponds = [m.t_pond for m in models.values() if m.t_pond is not None]
    if not ponds:
        fail("no class ponds under rain.txt: the ponding check needs one")
    t_p = min(ponds)
    zero_cols = [c for c in log if c.startswith(("out_", "culvert_"))]
    first_wet = None
    for k, tk in enumerate(t):
        if log["stored"][k] > 0.0:
            first_wet = k
            break
        if tk <= t_p:
            for c in zero_cols:
                if log[c][k] != 0.0:
                    fail(f"{c} is {log[c][k]!r} at {tk!r} s, before ponding at {t_p:.3f} s")
            d = log["infiltrated"][k] - (log["rain"][k] - log["intercepted"][k])
            if abs(d) > tol:
                fail(f"before ponding, infiltrated differs from rain less canopy by {d:.3e} m3 at {tk!r} s")
    if first_wet is None:
        fail("no water ever stood on the surface")
    k = first_wet
    if k == 0:
        fail("water on the surface at the first line of the log")
    step = (t[k] - t[k - 1]) / (log["step"][k] - log["step"][k - 1])
    if not (t_p < t[k] <= t_p + 2.0 * step + 1e-9 * t_p):
        fail(f"first water on the surface at {t[k]!r} s; closed-form ponding at {t_p!r} s, "
             f"step {step:.4g} s")
    print(f"  ponding: dry until {t[k - 1]:.3f} s, wet at {t[k]:.3f} s; closed form {t_p:.3f} s "
          f"(classes {', '.join(f'{c}: {m.t_pond:.3f} s' for c, m in sorted(models.items()) if m.t_pond)})")

    worst = math.inf
    for k, tk in enumerate(t):
        f0 = sum(n * area * models[c].loss(tk) for c, n in counts.items())
        worst = min(worst, log["infiltrated"][k] - f0)
        allow = tol if split == "after" else tol + BOUND_STAGES * f0
        if log["infiltrated"][k] < f0 - allow:
            fail(f"infiltrated {log['infiltrated'][k]!r} m3 below the runoff-at-once "
                 f"closed form {f0!r} m3 at {tk!r} s")
    f_end = sum(n * area * models[c].loss(t[-1]) for c, n in counts.items())
    runoff = log["out_outlet"][-1] + log["stored"][-1]
    bound = log["rain"][-1] - log["intercepted"][-1] - f_end
    print(f"  bound ({split}): infiltrated at least the closed form at every line (smallest "
          f"margin {worst:.3e} m3); runoff {runoff:.2f} m3 <= {bound:.2f} m3")

    assets = read_assets()
    flooded = {n for n, a in assets.items() if a["time_above"] > 0.0}
    if split == "stages" and flooded != EXPECT_FLOODED[kind]:
        fail(f"assets flooded {sorted(flooded)}, expected {sorted(EXPECT_FLOODED[kind])}")
    q, tq = peak_outflow(log)
    if "culvert_road_end2" not in log:
        fail("no culvert_road_end2 column in water_balance.txt: the culvert is missing")
    through = log["culvert_road_end2"][-1]
    if split == "stages" and dx == 5.0:
        check_pinned(kind, (q, log["out_outlet"][-1], through,
                            assets["road"]["time_above"], assets["pad"]["time_above"]))
    lines = [f"run {kind}", f"cell {dx!r}", f"peak_outflow {q!r}", f"peak_time {tq!r}",
             f"runoff_volume {log['out_outlet'][-1]!r}", f"culvert_volume {through!r}",
             f"ponding_time {t_p!r}"]
    for n in ("road", "pole", "pad"):
        a = assets[n]
        lines.append(f"{n} {a['time_above']!r} {a['first_above']!r} {a['max_over_level']!r}")
    Path(SUMMARY).write_text("\n".join(lines) + "\n")
    print(f"  peak outflow {q:.4f} m3/s at {tq:.0f} s; volume out {log['out_outlet'][-1]:.1f} m3; "
          f"flooded: {', '.join(sorted(flooded)) or 'none'}")
    for n in ("road", "pole", "pad"):
        print(f"    {n}: above for {assets[n]['time_above']:.0f} s")


def check_pinned(kind, got):
    names = ("peak outflow", "volume out", "culvert volume", "time above at the road",
             "time above at the pad")
    for n, want, v in zip(names, PINNED[kind], got):
        if want is None:
            continue
        if want == 0.0:
            if v != 0.0:
                fail(f"{n} {v!r}, expected 0")
        elif rel(v, want) > PIN_BAND:
            fail(f"{n} {v:.5g} against {want:.5g}: more than {PIN_BAND:.0%}")
    print(f"  pinned: peak, volume out, culvert volume and road and pad times within "
          f"{PIN_BAND:.0%} of the {kind} values in README.md")


def read_summary(d, kind=None, dx=None):
    """burn_scar_summary.txt of the run in D; with KIND and DX, also that
    it is that run on that grid."""
    path = Path(d) / SUMMARY
    if not path.is_file():
        fail(f"no {path}: run the check of that run first")
    out = {}
    for line in path.read_text().splitlines():
        f = line.split()
        out[f[0]] = f[1] if len(f) == 2 else [float(v) for v in f[1:]]
    keys = ("peak_outflow", "runoff_volume", "culvert_volume")
    missing = [k for k in ("run", "cell") + keys + ("road", "pole", "pad") if k not in out]
    if missing:
        fail(f"{path} has no {', '.join(missing)}: rerun the check of that run")
    for k in keys:
        out[k] = float(out[k])
    if kind is not None and out["run"] != kind:
        fail(f"{path} is of the {out['run']} run, not {kind}")
    if dx is not None and float(out["cell"]) != dx:
        fail(f"{path} is on cells of {out['cell']} m, not {dx!r}")
    return out


def rel(a, b):
    return abs(a - b) / abs(b)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("mode", choices=["unburned", "low", "half", "high", "fine", "compare"])
    p.add_argument("--cell", type=float, default=None, help="cell size, m (5; fine: 2.5)")
    p.add_argument("--coarse", type=Path, help="fine: the directory of the high run on 5 m")
    p.add_argument("--runs", type=Path, nargs=4, help="compare: unburned, low, half, high")
    p.add_argument("--split", choices=["stages", "after"], default="stages",
                   help="flume.sources_in_stages of the run: 1 (stages, default) or 0 (after)")
    a = p.parse_args()
    if a.mode == "compare":
        if not a.runs:
            fail("compare needs --runs")
        s = [read_summary(d, k, 5.0) for d, k in zip(a.runs, ("unburned", "low", "half", "high"))]
        for key in ("peak_outflow", "runoff_volume"):
            vals = [x[key] for x in s]
            if not all(u < v for u, v in zip(vals, vals[1:])):
                fail(f"{key} does not rise from unburned to high: {vals}")
            print(f"  {key}: " + " < ".join(f"{v:.4g}" for v in vals))
        return
    if a.mode == "fine":
        if not a.coarse:
            fail("fine needs --coarse")
        check_run("high", a.cell or 2.5)
        f, c = read_summary(".", "high", a.cell or 2.5), read_summary(a.coarse, "high", 5.0)
        for key, lim in (("peak_outflow", 0.02), ("runoff_volume", 0.02)):
            if rel(f[key], c[key]) > lim:
                fail(f"{key} {f[key]:.5g} on 2.5 m against {c[key]:.5g} on 5 m: more than {lim:.0%}")
            print(f"  grid: {key} {c[key]:.5g} on 5 m, {f[key]:.5g} on 2.5 m ({rel(f[key], c[key]):.2%})")
        for n in ("road", "pad"):
            if rel(f[n][0], c[n][0]) > 0.05:
                fail(f"time above at {n}: {f[n][0]:.1f} s on 2.5 m against {c[n][0]:.1f} s on 5 m")
            print(f"  grid: {n} above {c[n][0]:.0f} s on 5 m, {f[n][0]:.0f} s on 2.5 m "
                  f"({rel(f[n][0], c[n][0]):.2%})")
        print(f"  grid: pole above {c['pole'][0]:.0f} s on 5 m, {f['pole'][0]:.0f} s on 2.5 m (not checked)")
        return
    check_run(a.mode, a.cell or 5.0, a.split)


if __name__ == "__main__":
    main()
