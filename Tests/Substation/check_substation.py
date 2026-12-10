#!/usr/bin/env python3
"""Check a run of the substation case (inputs_substation, README.md).

    check_substation.py baseline
    check_substation.py walled
    check_substation.py no_pump
    check_substation.py gate_open
    check_substation.py overtopped

Run in the directory of the run. Reads water_balance.txt, the gauge files
and the plotfiles (plt?????; the CTests write one every 2000 steps). The
yard is the 30 x 20 cells inside the wall, 88 <= x < 208 m,
60 <= y < 140 m. Each check is against a number that does not come from
the solver: the river level of the stage file, the rain of the hyetograph
integrated by hand, the discharge of the pump curve, the levels of the
equipment from the bed geometry, or the sign the flap gate allows.

An asset is flooded when the water stands at least FLOOD_MARGIN = 0.01 m
above its critical level (the top of a pad, the door sill): the rain
alone leaves a film of about 1 mm on the pads.

Checks of every mode:

  * rain: the rain column is the rain of rain.txt over the domain,
    60000 m2 x the integral of the triangle, to 1e-6 of the total.

baseline (no wall, no pump, no outfall): still water. At every log line
from 5000 s to 5400 s (the last 400 s of the river's hold at 1.7 m), every
yard gauge reads the river level to within STILL_TOL = 5 mm, and every
asset is flooded by at least 0.1 m at 5400 s. The end of the rise starts a
slosh of the closed floodplain, 17 mm at 3600 s, that decays to about
3 mm by the end of the hold.

walled (wall, pump, gated outfall):
  * wall: every weir column is exactly 0 on every line (the river, 1.7 m,
    stays below the crest, 2.3 m; so does the yard).
  * yard volume: at every plotfile, the water in the yard (the sum of
    depth x cell area) is the rain on the yard (9600 / 60000 of the rain
    column) less the pumped column plus the outfall's end1 column, to
    1e-9 of the rain on the yard plus YARD_EPS epsilons (of the state,
    from the header of water_balance.txt; 512 walled, 1536 no_pump, 1024
    gate_open and overtopped) of the most water the yard holds at a
    plotfile. No other path leads in or out, so this
    also checks that the wall holds at its corners. The epsilons are the
    rounding of the depths, which every step leaves in the state: 3 to 11
    epsilons in double precision, 111 to 370 in single (README).
  * gate: the end1 column never rises (no water comes in). Between two log
    lines at which the ditch gauge stands at least GATE_MARGIN = 0.01 m
    above the sump gauge, the column does not change; between two at which
    the sump stands at least 0.01 m above the ditch and above the floor of
    the barrel, the column falls. Both kinds of interval occur.
  * pump: between two log lines the pumped column rises by at most
    0.05 m3/s x the time (the first discharge of the curve), and the lift
    of this run (outlet gauge minus sump gauge, below 1.5 m at every
    line) keeps the curve at 0.05 m3/s, so in an
    interval in which the pump runs throughout it rises by exactly that,
    to 1e-9 plus PUMP_EPS = 64 epsilons of it (a single-precision run
    rounds the depth of the sump cell at every step: within 14 epsilons
    of 0.05 m3/s x the time). At least 50 such intervals occur, and the
    pump has moved at least 100 m3.
  * assets: none is flooded at any log line.

no_pump: as walled without the pump (no pumped column).

gate_open (flap_gate = 0): the wall holds and the yard volume closes as in
walled; the outfall brings the river in (its end1 column rises by at least
50 m3 over intervals in which the ditch stands above the sump at both
lines), and breaker_1, the lowest pad, is flooded by at least 0.05 m.

overtopped (river peak 2.6 m, 0.3 m over the wall): the yard volume closes
with the weir columns of the yard side added; the water over the wall, in
every interval, is no more than that of the free broad-crested weir law
with the coefficient of the deck (1), q = C (2/3)^1.5 sqrt(g) H^1.5 per
metre, along the whole wall (400 m), with H the highest of the outside
gauges over the crest at either line plus 0.02 m. The 0.02 m is a margin
from the run, not derived: the highest wet cell along the outside of the
wall stays within 0.4 mm of the highest outside gauge. The drowned branch
of the law is never above the free one, so it is not tested here; no water
crosses the wall while every gauge, inside and outside, stands 0.05 m or
more below the crest at both lines; every asset is flooded.

Needs only Python 3 and Tests/check_plotfile.py.
"""
import argparse
import math
import sys
from pathlib import Path

sys.dont_write_bytecode = True  # no __pycache__ in the source tree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
import check_balance as cb  # noqa: E402
import check_plotfile as cp  # noqa: E402
from flume_test_io import read_table  # noqa: E402
import prepare_substation as site  # noqa: E402

FLOOD_MARGIN = 0.01    # m above the critical level that counts as flooded
GATE_MARGIN = 0.01     # m of head across the outfall that counts
STILL_TOL = 0.005      # m, the yard against the river at the end of the hold
STILL_FROM = 5000.0    # s
END_TIME = 10800.0     # s, flume.stop_time of inputs_substation
G = 9.81               # m/s2, flume.gravity default
# Epsilons of the most water in the yard (yard volume), per mode: four
# times or more of what a single-precision run needs (README).
YARD_EPS = {"walled": 512, "no_pump": 1536, "gate_open": 1024, "overtopped": 1024}
PUMP_EPS = 64          # epsilons of the volume of a full-rate interval (pump)
WALLS = ("west", "east", "south", "north")
# The side of each weir that is the yard: lo is the side of the lower x or y.
YARD_SIDE = {"west": "hi", "east": "lo", "south": "hi", "north": "lo"}
OUTSIDE_GAUGES = [n for n, _ in site.OUTSIDE]
ASSETS = site.critical_levels()
YARD_GAUGES = [n for n, _, _ in ASSETS] + ["sump"]


def fail(msg):
    sys.exit(f"FAIL: {msg}")


class Log:
    """water_balance.txt as columns, and the gauges on the same lines."""

    def __init__(self):
        names, rows = read_table("water_balance.txt")
        self.eps = cb.read_log("water_balance.txt")[0]
        self.cols = {n: [r[k] for r in rows] for k, n in enumerate(names)}
        self.step = [round(s) for s in self.cols["step"]]
        self.t = self.cols["time"]
        self.n = len(rows)
        self.eta = {}
        for g in YARD_GAUGES + ["ditch", "outlet"] + OUTSIDE_GAUGES:
            gn, gr = read_table(f"gauge_{g}.txt")
            if [round(r[0]) for r in gr] != self.step:
                fail(f"gauge_{g}.txt: not on the steps of water_balance.txt")
            self.eta[g] = [r[gn.index("surface_elevation")] for r in gr]

    def has(self, name):
        return name in self.cols

    def col(self, name):
        if name not in self.cols:
            fail(f"water_balance.txt: no column {name}")
        return self.cols[name]


def check_rain(log):
    area = site.LX * site.LY
    total = area * site.rain_depth(site.RAIN_TIMES[-1])
    worst = max(abs(r - area * site.rain_depth(t)) for r, t in zip(log.col("rain"), log.t))
    if worst > 1e-6 * total:
        fail(f"rain column off the hyetograph by {worst:.3g} m3 (total {total:g} m3)")
    print(f"rain: column = hyetograph x {area:g} m2 to {worst:.2g} m3")


def yard_cells(dx):
    x0, x1, y0, y1 = site.YARD
    return {(i, j) for i in range(round(x0 / dx), round(x1 / dx))
            for j in range(round(y0 / dx), round(y1 / dx))}


def plotfiles():
    plts = sorted(p for p in Path(".").glob("plt[0-9][0-9][0-9][0-9][0-9]*") if p.is_dir())
    if len(plts) < 3:
        fail(f"{len(plts)} plotfiles in {Path('.').resolve()}; the checks need 3 or more")
    return plts


def yard_volume(plt):
    """Step, time and water in the yard, m3, of one plotfile."""
    head = cp.read_header(plt / "Header")
    if "depth" not in head["vars"]:
        fail(f"{plt}: no depth")
    k = head["vars"].index("depth")
    _, fabs = cp.read_cell_h(plt / "Level_0" / "Cell_H")
    cells, _ = cp.read_cell_data(plt / "Level_0", fabs)
    dx, dy = head["dx"][0], head["dx"][1]
    if abs(dx - dy) > 1e-12 or len(cells) != round(site.LX / dx) * round(site.LY / dy):
        fail(f"{plt}: {len(cells)} cells of {dx} x {dy} m, not the site's grid")
    v = 0.0
    for ij in yard_cells(dx):
        h = cells[ij][k]
        if not (math.isfinite(h) and h >= 0.0):
            fail(f"{plt}: depth {h!r} in cell {ij}")
        v += h * dx * dy
    step = int(plt.name[3:])
    return step, head["time"], v


def check_yard_volume(log, with_weirs, mode):
    """Water in the yard = rain on it - pumped + outfall end1 (+ weirs)."""
    x0, x1, y0, y1 = site.YARD
    share = (x1 - x0) * (y1 - y0) / (site.LX * site.LY)
    rain_yard = share * site.LX * site.LY * site.rain_depth(site.RAIN_TIMES[-1])
    rows = []
    for plt in plotfiles():
        step, t, v = yard_volume(plt)
        if step not in log.step:
            fail(f"{plt}: step {step} is not a line of water_balance.txt (flume.plot_int "
                 "must be a multiple of flume.log_int)")
        k = log.step.index(step)
        expect = share * log.col("rain")[k] + log.col("culvert_outfall_end1")[k]
        if log.has("pumped_sump"):
            expect -= log.col("pumped_sump")[k]
        if with_weirs:
            expect += sum(log.col(f"weir_wall_{w}_{YARD_SIDE[w]}")[k] for w in WALLS)
        rows.append((plt, t, v, expect))
    held = max(v for _, _, v, _ in rows)
    tol = 1e-9 * rain_yard + YARD_EPS[mode] * log.eps * held
    worst = 0.0
    for plt, t, v, expect in rows:
        worst = max(worst, abs(v - expect))
        if abs(v - expect) > tol:
            fail(f"{plt} ({t:.1f} s): {v:.9g} m3 in the yard, the balance gives {expect:.9g} m3"
                 f" (allowed {tol:.3g} m3)")
    print(f"yard volume: closes at every plotfile to {worst:.2g} m3 = "
          f"{worst / (log.eps * held):.3g} eps of the most water in the yard, {held:.4g} m3 "
          f"(allowed {tol:.3g} m3; rain on the yard {rain_yard:g} m3)")


def check_wall_shut(log):
    for w in WALLS:
        for side in ("lo", "hi"):
            c = log.col(f"weir_wall_{w}_{side}")
            if any(v != 0.0 for v in c):
                k = next(k for k, v in enumerate(c) if v != 0.0)
                fail(f"weir_wall_{w}_{side} = {c[k]!r} at {log.t[k]:.1f} s: water crossed the wall")
    peak = max(max(log.eta[g]) for g in OUTSIDE_GAUGES)
    if not peak < site.WALL_CREST:
        fail(f"outside gauges reach {peak:.3f} m, not below the crest {site.WALL_CREST} m")
    print(f"wall: every weir column 0 on all {log.n} lines; outside peak {peak:.3f} m "
          f"< crest {site.WALL_CREST} m")


def check_gate(log):
    c = log.col("culvert_outfall_end1")
    scale = max(1.0, max(abs(v) for v in c))
    shut = opened = 0
    for k in range(log.n - 1):
        d = c[k + 1] - c[k]
        if d > 1e-12 * scale:
            fail(f"outfall end1 column rises by {d:.3g} m3 at {log.t[k + 1]:.1f} s: "
                 "water came in through the gate")
        s0, s1 = log.eta["sump"][k], log.eta["sump"][k + 1]
        d0, d1 = log.eta["ditch"][k], log.eta["ditch"][k + 1]
        if d0 >= s0 + GATE_MARGIN and d1 >= s1 + GATE_MARGIN:
            shut += 1
            if abs(d) > 1e-12 * scale:
                fail(f"outfall moved {d:.3g} m3 from {log.t[k]:.1f} s to {log.t[k + 1]:.1f} s "
                     "with the ditch above the sump: the gate did not shut")
        inv = site.CULVERT_INVERT + GATE_MARGIN
        if s0 >= d0 + GATE_MARGIN and s1 >= d1 + GATE_MARGIN and min(s0, s1) >= inv:
            opened += 1
            if not d < 0.0:
                fail(f"outfall moved nothing from {log.t[k]:.1f} s to {log.t[k + 1]:.1f} s "
                     "with the sump above the ditch and the floor")
    if shut == 0 or opened == 0:
        fail(f"gate: {shut} shut and {opened} open intervals; both kinds are needed")
    print(f"gate: {shut} intervals shut (column constant), {opened} open (column falls); "
          f"never rises; {-c[-1]:.1f} m3 out")


def check_pump(log):
    q1 = site.PUMP_CURVE[0][1]
    lift = max(o - s for o, s in zip(log.eta["outlet"], log.eta["sump"]))
    p = log.col("pumped_sump")
    full = 0
    rtol = 1e-9 + PUMP_EPS * log.eps
    for k in range(log.n - 1):
        dt = log.t[k + 1] - log.t[k]
        d = p[k + 1] - p[k]
        if d < -1e-12 * max(1.0, p[-1]) or d > q1 * dt * (1.0 + rtol):
            fail(f"pump moved {d:.6g} m3 in {dt:.4g} s at {log.t[k + 1]:.1f} s; the curve allows "
                 f"0 to {q1 * dt:.6g}")
        if abs(d - q1 * dt) <= rtol * q1 * dt:
            full += 1
    if full < 50 or p[-1] < 100.0:
        fail(f"pump: {full} intervals at the full rate, {p[-1]:.1f} m3 moved; "
             "50 intervals and 100 m3 at least")
    if not lift < site.PUMP_CURVE[0][0]:
        fail(f"lift up to {lift:.3f} m, past the flat part of the curve")
    print(f"pump: {full} intervals at exactly {q1} m3/s, never above; {p[-1]:.1f} m3 moved; "
          f"lift at most {lift:.3f} m at the log lines")


def check_assets(log, flooded, at_least=FLOOD_MARGIN, only=None):
    for name, _, level in ASSETS:
        if only is not None and name not in only:
            continue
        top = max(range(log.n), key=lambda k: log.eta[name][k])
        over = log.eta[name][top] - level
        # Time flooded (printed, not checked): an interval counts when the
        # level at its end is over the margin.
        above = sum(log.t[k + 1] - log.t[k] for k in range(log.n - 1)
                    if log.eta[name][k + 1] - level >= FLOOD_MARGIN)
        if flooded and over < at_least:
            fail(f"{name}: peak {over:+.3f} m on its level {level:.3f} m; "
                 f"{at_least} m at least was expected")
        if not flooded and over >= FLOOD_MARGIN:
            fail(f"{name}: {over:.3f} m over its level {level:.3f} m at {log.t[top]:.1f} s")
        print(f"{name:14s} level {level:.3f} m: peak {over:+.3f} m at {log.t[top]:7.1f} s, "
              f"flooded {above:7.1f} s")


def mode_baseline(log):
    rows = [k for k in range(log.n) if STILL_FROM <= log.t[k] <= site.STAGE_TIMES[2]]
    if len(rows) < 10:
        fail(f"{len(rows)} log lines from {STILL_FROM:g} to {site.STAGE_TIMES[2]:g} s")
    worst = 0.0
    for g in YARD_GAUGES:
        for k in rows:
            e = log.eta[g][k] - site.DESIGN_LEVEL
            worst = max(worst, abs(e))
            if abs(e) > STILL_TOL:
                fail(f"{g} at {log.t[k]:.1f} s: {log.eta[g][k]:.4f} m, not the river "
                     f"{site.DESIGN_LEVEL} m within {1000 * STILL_TOL:g} mm")
    print(f"still water: yard gauges at the river level to {1000 * worst:.2f} mm "
          f"over {len(rows)} lines")
    k = rows[-1]
    for name, _, level in ASSETS:
        if log.eta[name][k] - level < 0.1:
            fail(f"{name}: {log.eta[name][k] - level:.3f} m over its level at {log.t[k]:.1f} s")
    check_assets(log, flooded=True, at_least=0.1)


def mode_walled(log):
    check_wall_shut(log)
    check_yard_volume(log, with_weirs=False, mode="walled")
    check_gate(log)
    check_pump(log)
    check_assets(log, flooded=False)


def mode_no_pump(log):
    if log.has("pumped_sump"):
        fail("a pumped_sump column in a run without the pump")
    check_wall_shut(log)
    check_yard_volume(log, with_weirs=False, mode="no_pump")
    check_gate(log)
    check_assets(log, flooded=False)


def mode_gate_open(log):
    check_wall_shut(log)
    check_yard_volume(log, with_weirs=False, mode="gate_open")
    c = log.col("culvert_outfall_end1")
    came_in = 0.0
    for k in range(log.n - 1):
        if (log.eta["ditch"][k] > log.eta["sump"][k]
                and log.eta["ditch"][k + 1] > log.eta["sump"][k + 1]):
            came_in += max(0.0, c[k + 1] - c[k])
    if came_in < 50.0:
        fail(f"open outfall: {came_in:.1f} m3 came in with the ditch above the sump; "
             "50 m3 at least")
    print(f"open outfall: {came_in:.1f} m3 came in while the ditch stood above the sump")
    check_assets(log, flooded=True, at_least=0.05, only=("breaker_1",))


def mode_overtopped(log):
    check_yard_volume(log, with_weirs=True, mode="overtopped")
    perim = 2.0 * ((site.YARD[1] - site.YARD[0]) + (site.YARD[3] - site.YARD[2]))
    law = site.WALL_COEFF * (2.0 / 3.0) ** 1.5 * math.sqrt(G)
    yard_in = [sum(log.col(f"weir_wall_{w}_{YARD_SIDE[w]}")[k] for w in WALLS)
               for k in range(log.n)]
    gauges = YARD_GAUGES + OUTSIDE_GAUGES
    worst = 0.0
    quiet = 0
    for k in range(log.n - 1):
        dt = log.t[k + 1] - log.t[k]
        d = yard_in[k + 1] - yard_in[k]
        h = max(max(log.eta[g][k], log.eta[g][k + 1]) for g in OUTSIDE_GAUGES) \
            - site.WALL_CREST + 0.02
        bound = law * perim * max(h, 0.0) ** 1.5 * dt
        worst = max(worst, d / bound if bound > 0.0 else 0.0)
        if d > bound * (1.0 + 1e-9) + 1e-12:
            fail(f"{d:.4g} m3 over the wall from {log.t[k]:.1f} to {log.t[k + 1]:.1f} s, "
                 f"above the free weir law {bound:.4g} m3")
        low = all(max(log.eta[g][k], log.eta[g][k + 1]) <= site.WALL_CREST - 0.05 for g in gauges)
        quiet += low
        if low and d != 0.0:
            fail(f"{d:.3g} m3 crossed the wall from {log.t[k]:.1f} s with every gauge "
                 "0.05 m below the crest")
    if quiet < 50:
        fail(f"only {quiet} intervals with every gauge 0.05 m below the crest; 50 at least")
    print(f"wall: {yard_in[-1]:.1f} m3 net into the yard over the crest; "
          f"at most {worst:.3f} of the free weir law in any interval; none in {quiet} "
          "intervals with every gauge 0.05 m below the crest")
    check_assets(log, flooded=True, at_least=0.5)


def main():
    modes = {"baseline": mode_baseline, "walled": mode_walled, "no_pump": mode_no_pump,
             "gate_open": mode_gate_open, "overtopped": mode_overtopped}
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("mode", choices=modes)
    a = p.parse_args()
    log = Log()
    if abs(log.t[-1] - END_TIME) > 1e-6:
        fail(f"water_balance.txt ends at {log.t[-1]} s, not at {END_TIME:g} s")
    check_rain(log)
    modes[a.mode](log)
    print(f"PASS: substation {a.mode}")


if __name__ == "__main__":
    main()
