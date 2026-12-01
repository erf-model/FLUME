#!/usr/bin/env python3
"""Compare a FLUME run of Environment Agency Test 4 with LISFLOOD-FP 8.0.

    compare_ea4.py --ref DIR [--gauges RUN] [--profile RUN]
        [--against SOLVER] [--max-rms-depth M] [--max-peak-depth M]
        [--max-arrival S] [--max-rms-speed V] [--max-profile-rms M]
        [--max-profile-rms-far M] [--max-front M] [--plot FILE]

--ref is the directory of the LISFLOOD-FP results (Tests/EATest4/reference,
or the one prepare_ea4.py writes): one subdirectory per solver (acc, fv1,
dg2), each with ea4.stage (depth at the six points against time),
ea4.velocity (speed at the same points) and ea4-0001.wd.sampleline (depth
along one row of cells after 1 h: y = 997.5 m on cells of 5 m), all on cells
of 5 m (prepare_ea4.py --resolution 1m writes those of 1 m, at y = 999.5 m). These
are the files of Shaw et al. (2021), Zenodo 10.5281/zenodo.4661888, CC BY 4.0.

--gauges is a FLUME run to 18000 s with the gauges p1 to p6 of inputs_ea4:
its gauge_p<k>.txt files are read. For each point and each LISFLOOD-FP
solver the script prints, with the FLUME series interpolated linearly in time
onto the LISFLOOD-FP times:

  * rms depth: the root mean square of the depth difference over the run, m;
  * peak depth: FLUME's largest depth minus the solver's, m;
  * arrival: the time the depth first reaches 0.01 m, interpolated
    linearly between the two samples around it in each series, FLUME minus
    the solver, s (LISFLOOD-FP writes every 60 s, to 0.1 mm);
  * rms speed: the root mean square of the speed difference, m/s, over the
    times when both depths are at least 0.01 m (the speed of a film is not
    compared).

--profile is a FLUME run that stopped at 3600 s: its last plotfile plt<step>
is read. The depth of the row of cells whose centre is nearest to the y of the
sample line
is interpolated linearly in x onto the LISFLOOD-FP cell centres. Printed:
the rms of the depth difference over the cells where either depth is at
least 0.01 m; the same over those cells at x >= 50 m (rms far), which leaves
out the cells beside the breach, where the way each code brings the inflow
in sets the depth; and the wave front (the largest x whose depth is at least
0.01 m), FLUME minus the solver, m. By the symmetry of the test about
y = 1000 m, the row at 997.5 m and the one at 1002.5 m hold the same depths.

The same numbers between pairs of LISFLOOD-FP solvers are printed for
comparison: the three solvers do not agree with each other exactly either.

Each --max-* bound is checked against the solver of --against (default
dg2, the second-order shallow-water solver, which FLUME's scheme is closest
to) at every point: the absolute value of each number must be at most the
bound. The script exits with 1 if any bound is broken, if a file is missing,
if the gauge run did not reach 18000 s or the profile run did not stop at
3600 s, or if a depth is negative or not finite.

--plot FILE draws the hydrographs and the profile (needs matplotlib). The
rest of the script needs only Python 3.
"""
import argparse
import bisect
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import check_dam_break as cd  # noqa: E402

SOLVERS = ("acc", "fv1", "dg2")
POINTS = ((50.0, 1000.0), (100.0, 1000.0), (200.0, 1000.0),
          (300.0, 1000.0), (400.0, 1000.0), (300.0, 1300.0))
WET = 0.01          # m, the depth of arrival and of the front
END = 18000.0       # s
PROFILE_TIME = 3600.0
FAR_X = 50.0        # m, the start of the far part of the profile


def fail(msg):
    sys.exit(f"FAIL: {msg}")


def finite_depth(what, h):
    if not math.isfinite(h) or h < 0.0:
        fail(f"{what}: depth {h}")


def read_table(path, ncol):
    if not path.is_file():
        fail(f"{path} does not exist")
    rows = []
    for line in path.read_text().splitlines():
        line = line.split("#", 1)[0].split()
        if not line:
            continue
        if len(line) != ncol:
            fail(f"{path}: {len(line)} columns, expected {ncol}: {line}")
        rows.append([float(v) for v in line])
    if len(rows) < 2:
        fail(f"{path}: fewer than two lines")
    return rows


def is_number(word):
    try:
        float(word)
        return True
    except ValueError:
        return False


def read_lisflood_series(path):
    """Rows of time and six values of a LISFLOOD-FP .stage or .velocity file.

    The DG2 files start with a header: text lines, and one line per point of
    its number, x, y and bed elevation, which must be those of POINTS. The
    ACC and FV1 files of the archive have no header."""
    if not path.is_file():
        fail(f"{path} does not exist")
    rows = []
    for line in path.read_text().splitlines():
        w = line.split()
        if not w or not is_number(w[0]):
            continue
        if len(w) == 4 and not rows:
            k, x, y = int(w[0]), float(w[1]), float(w[2])
            if not (1 <= k <= 6 and (x, y) == POINTS[k - 1]):
                fail(f"{path}: point {w[0]} at ({w[1]}, {w[2]}), expected {POINTS[k - 1] if 1 <= k <= 6 else 'points 1 to 6'}")
            continue
        if len(w) != 7 or not all(is_number(v) for v in w):
            fail(f"{path}: cannot read the line {line!r}")
        rows.append([float(v) for v in w])
        if not all(math.isfinite(v) for v in rows[-1]):
            fail(f"{path}: a value is not finite: {line!r}")
    if len(rows) < 2:
        fail(f"{path}: fewer than two lines")
    increasing(path, [r[0] for r in rows])
    return rows


def increasing(what, t):
    if any(b <= a for a, b in zip(t, t[1:])):
        fail(f"{what}: the times do not increase")


def read_lisflood(ref):
    """{solver: (times, depth[point][k], speed[point][k], (x list, h list))}."""
    out = {}
    for s in SOLVERS:
        st = read_lisflood_series(ref / s / "ea4.stage")
        ve = read_lisflood_series(ref / s / "ea4.velocity")
        if [r[0] for r in st] != [r[0] for r in ve]:
            fail(f"{ref / s}: ea4.stage and ea4.velocity have different times")
        t = [r[0] for r in st]
        depth = [[r[p + 1] for r in st] for p in range(6)]
        speed = [[r[p + 1] for r in ve] for p in range(6)]
        for p in range(6):
            for h in depth[p]:
                finite_depth(f"{s} point {p + 1}", h)
        sl = read_table(ref / s / "ea4-0001.wd.sampleline", 5)
        if any(abs(r[3] - sl[0][3]) > 1e-9 for r in sl) or not 990.0 < sl[0][3] < 1010.0:
            fail(f"{ref / s}: the sample line is not one row of cells across the breach")
        out[s] = (t, depth, speed, ([r[2] for r in sl], [r[4] for r in sl]), sl[0][3])
    return out


def read_gauges(run):
    """(times, depth[point][k], speed[point][k]) of gauge_p1 ... gauge_p6."""
    t0 = None
    depth, speed = [], []
    for p in range(6):
        path = run / f"gauge_p{p + 1}.txt"
        rows = read_table(path, 6)
        head = path.read_text().splitlines()[0]
        m = re.search(r"x = (\S+) m, y = (\S+) m", head)
        if not m or (float(m.group(1)), float(m.group(2))) != POINTS[p]:
            fail(f"{path}: gauge not at {POINTS[p]}: {head}")
        t = [r[1] for r in rows]
        if t0 is None:
            t0 = t
        elif t != t0:
            fail(f"{path}: times differ from those of gauge_p1.txt")
        increasing(path, t)
        for r in rows:
            finite_depth(str(path), r[2])
            if not (math.isfinite(r[4]) and math.isfinite(r[5])):
                fail(f"{path}: a velocity is not finite at {r[1]} s")
        depth.append([r[2] for r in rows])
        speed.append([math.hypot(r[4], r[5]) for r in rows])
    if abs(t0[-1] - END) > 1e-6 * END:
        fail(f"{run}: the gauges end at {t0[-1]} s, not {END} s")
    return t0, depth, speed


def interp(xs, ys, x):
    """Linear in xs (increasing); held beyond the ends."""
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    k = bisect.bisect_right(xs, x)
    x0, x1 = xs[k - 1], xs[k]
    w = (x - x0) / (x1 - x0)
    return (1.0 - w) * ys[k - 1] + w * ys[k]


def arrival(t, h):
    """The time h first reaches WET, linear between the samples around it."""
    for k, (ti, hi) in enumerate(zip(t, h)):
        if hi >= WET:
            if k == 0:
                return ti
            return t[k - 1] + (WET - h[k - 1]) / (hi - h[k - 1]) * (ti - t[k - 1])
    return math.inf


def front(x, h):
    wet = [xi for xi, hi in zip(x, h) if hi >= WET]
    return max(wet) if wet else -math.inf


def series_metrics(ta, ha, sa, tb, hb, sb):
    """Numbers of series a against series b, both brought to the times tb."""
    ha_b = [interp(ta, ha, t) for t in tb]
    sa_b = [interp(ta, sa, t) for t in tb]
    rms_h = math.sqrt(sum((x - y) ** 2 for x, y in zip(ha_b, hb)) / len(tb))
    pairs = [(x, y) for x, y, p, q in zip(sa_b, sb, ha_b, hb) if p >= WET and q >= WET]
    rms_s = math.sqrt(sum((x - y) ** 2 for x, y in pairs) / len(pairs)) if pairs else math.inf
    return {"rms_depth": rms_h,
            "peak_depth": max(ha) - max(hb),
            "arrival": arrival(ta, ha) - arrival(tb, hb),
            "rms_speed": rms_s}


def profile_metrics(xa, ha, xb, hb):
    ha_b = [interp(xa, ha, x) for x in xb]
    d = [(x, (p - q) ** 2) for x, p, q in zip(xb, ha_b, hb) if p >= WET or q >= WET]
    far = [e for x, e in d if x >= FAR_X]
    return {"profile_rms": math.sqrt(sum(e for _, e in d) / len(d)) if d else math.inf,
            "profile_rms_far": math.sqrt(sum(far) / len(far)) if far else math.inf,
            # Each front on its own cells: a 10 m run is not moved onto 5 m.
            "front": front(xa, ha) - front(xb, hb)}


def read_profile(run, y_line):
    plts = sorted((p for p in run.glob("plt*") if re.fullmatch(r"plt\d{5,}", p.name)),
                  key=lambda p: int(p.name[3:]))
    if not plts:
        fail(f"{run}: no plotfile")
    h, cells, _ = cd.read(plts[-1])
    if abs(h["time"] - PROFILE_TIME) > 1e-6 * PROFILE_TIME:
        fail(f"{plts[-1]}: time {h['time']} s, not {PROFILE_TIME} s")
    nx = h["domain_hi"][0] + 1
    dx = (h["prob_hi"][0] - h["prob_lo"][0]) / nx
    dy = (h["prob_hi"][1] - h["prob_lo"][1]) / (h["domain_hi"][1] + 1)
    j = int(round((y_line - h["prob_lo"][1]) / dy - 0.5))
    if not 0 <= j <= h["domain_hi"][1]:
        fail(f"{plts[-1]}: no row of cells at y = {y_line} m")
    x = [h["prob_lo"][0] + (i + 0.5) * dx for i in range(nx)]
    d = [cells[(i, j)][0] for i in range(nx)]
    for v in d:
        finite_depth(f"{plts[-1]} row {j}", v)
    return plts[-1], h["prob_lo"][1] + (j + 0.5) * dy, x, d


def fmt(v):
    return f"{v:9.4f}" if math.isfinite(v) else f"{v:>9}"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--ref", type=Path, required=True)
    ap.add_argument("--gauges", type=Path)
    ap.add_argument("--profile", type=Path)
    ap.add_argument("--against", choices=SOLVERS, default="dg2")
    for k in ("rms-depth", "peak-depth", "arrival", "rms-speed", "profile-rms", "profile-rms-far", "front"):
        ap.add_argument(f"--max-{k}", type=float)
    ap.add_argument("--plot", type=Path)
    a = ap.parse_args()
    if not a.gauges and not a.profile:
        ap.error("give --gauges, --profile or both")
    bounds = {k.replace("-", "_"): getattr(a, "max_" + k.replace("-", "_"))
              for k in ("rms-depth", "peak-depth", "arrival", "rms-speed", "profile-rms", "profile-rms-far", "front")}
    for k, v in bounds.items():
        if v is not None and not (math.isfinite(v) and v >= 0.0):
            ap.error(f"--max-{k.replace('_', '-')} must be finite and >= 0, got {v}")
    gauge_keys = ("rms_depth", "peak_depth", "arrival", "rms_speed")
    if not a.gauges and any(bounds[k] is not None for k in gauge_keys):
        ap.error("a gauge bound needs --gauges")
    if not a.profile and any(bounds[k] is not None for k in ("profile_rms", "profile_rms_far", "front")):
        ap.error("a profile bound needs --profile")

    ref = read_lisflood(a.ref)
    errors = []

    def check(where, m):
        for k, v in m.items():
            b = bounds.get(k)
            if b is not None and not abs(v) <= b:
                errors.append(f"{where}: {k} {v:.4g} against {a.against}, bound {b:g}")

    g = None
    if a.gauges:
        g = read_gauges(a.gauges)
        print("Gauges, FLUME minus LISFLOOD-FP (and solver pairs):")
        print(f"{'point':>5} {'against':>9} {'rms depth':>9} {'peak':>9} {'arrival':>9} {'rms speed':>9}")
        for p in range(6):
            for s in SOLVERS:
                t, dep, spd = ref[s][:3]
                m = series_metrics(g[0], g[1][p], g[2][p], t, dep[p], spd[p])
                print(f"{p + 1:>5} {s:>9} " + " ".join(fmt(m[k]) for k in gauge_keys))
                if s == a.against:
                    check(f"point {p + 1}", m)
            for s1, s2 in (("acc", "dg2"), ("fv1", "dg2")):
                t1, d1, v1 = ref[s1][:3]
                t2, d2, v2 = ref[s2][:3]
                m = series_metrics(t1, d1[p], v1[p], t2, d2[p], v2[p])
                print(f"{p + 1:>5} {s1 + '-' + s2:>9} " + " ".join(fmt(m[k]) for k in gauge_keys))

    prof = None
    if a.profile:
        ys = {ref[s][4] for s in SOLVERS}
        if len(ys) != 1:
            fail(f"the sample lines of the solvers are at different y: {sorted(ys)}")
        plt_path, yrow, x, d = read_profile(a.profile, ys.pop())
        prof = (x, d)
        print(f"Profile at 1 h from {plt_path.name}, cells at y = {yrow} m:")
        print(f"{'against':>9} {'rms depth':>9} {'rms far':>9} {'front':>9}")
        for s in SOLVERS:
            xs, hs = ref[s][3]
            m = profile_metrics(x, d, xs, hs)
            print(f"{s:>9} {fmt(m['profile_rms'])} {fmt(m['profile_rms_far'])} {fmt(m['front'])}")
            if s == a.against:
                check("profile", m)
        for s1, s2 in (("acc", "dg2"), ("fv1", "dg2")):
            m = profile_metrics(*ref[s1][3], *ref[s2][3])
            print(f"{s1 + '-' + s2:>9} {fmt(m['profile_rms'])} {fmt(m['profile_rms_far'])} {fmt(m['front'])}")
        print(f"FLUME front at {front(x, d):.1f} m; LISFLOOD-FP "
              + ", ".join(f"{s} {front(*ref[s][3]):.1f} m" for s in SOLVERS))

    if a.plot:
        draw(a.plot, ref, g, prof)

    if errors:
        for e in errors:
            print("FAIL:", e)
        sys.exit(1)
    print("PASS" if any(v is not None for v in bounds.values()) else "No bound given")


def draw(path, ref, g, prof):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colours = {"acc": "#1b9e77", "fv1": "#7570b3", "dg2": "#d95f02"}
    fig, ax = plt.subplots(3, 4, figsize=(15, 9), constrained_layout=True)
    for col, p in enumerate((0, 2, 4, 5)):
        for s in SOLVERS:
            t, dep, spd = ref[s][:3]
            ax[0, col].plot([x / 60 for x in t], dep[p], color=colours[s], lw=1, label=s.upper())
            ax[1, col].plot([x / 60 for x in t], spd[p], color=colours[s], lw=1)
        if g:
            ax[0, col].plot([x / 60 for x in g[0]], g[1][p], "k--", lw=1, label="FLUME")
            ax[1, col].plot([x / 60 for x in g[0]], g[2][p], "k--", lw=1)
        ax[0, col].set_title(f"Point {p + 1}")
        ax[1, col].set_xlabel("Time (min)")
    ax[0, 0].set_ylabel("Water depth (m)")
    ax[1, 0].set_ylabel("Speed (m/s)")
    ax[0, 0].legend()
    gs = ax[2, 0].get_gridspec()
    for a_ in ax[2, :]:
        a_.remove()
    big = fig.add_subplot(gs[2, :])
    for s in SOLVERS:
        big.plot(*ref[s][3], color=colours[s], lw=1, label=s.upper())
    if prof:
        big.plot(*prof, "k--", lw=1, label="FLUME")
    big.set_xlim(0, 600)
    big.set_xlabel("x (m)")
    big.set_ylabel("Depth at 1 h (m)")
    big.legend()
    fig.savefig(path, dpi=120)
    print(f"Wrote {path}")


if __name__ == "__main__":
    main()
