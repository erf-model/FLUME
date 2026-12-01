#!/usr/bin/env python3
"""Compare FLUME outlet hydrographs with Fig. 2 of Zhang et al. (2020).

    compare_urban_rain.py RUN=DIR [RUN=DIR ...] [--measured FILE]
                          [--max-plateau-error F] [--max-rms F] [--max-dt S]
                          [--kinematic N] [--max-kw-dt S] [--max-kw-rms F]
                          [--plot FILE]

RUN is B-77.43, I-79.56 or S-73.35 and DIR the directory of the FLUME run
of that layout (inputs_blank, inputs_inline or inputs_staggered), which
holds water_balance.txt. The outlet discharge Q(t) is the time derivative
of the cumulative volume out_outlet of that file, taken between log lines.

For each run the script prints and checks:

  * the model plateau, the mean Q over 300 to 500 s, against the rain rate
    times the area of the board (2.96 x 1.48 m): mass balance at steady
    state (--max-plateau-error, default 0.001, relative);
  * the time at which Q reaches 50 % of its plateau, model and measured;
    the measured time is interpolated between the stars and taken relative
    to the measured plateau, the mean of the stars after 150 s, with
    runoff 0 at t = 0 (--max-dt,
    default 10 s). The time to 90 % is printed but not checked: the
    measured I-79.56 and S-73.35 creep up the last 15 % of the plateau over
    90 to 250 s, so their 90 % crossing falls on a flat stretch and moves by
    tens of seconds with the level;
  * the RMS difference of Q / plateau at the times of the stars, model and
    measured each divided by its own plateau (--max-rms, default 0.10).

With --kinematic N, each run is also checked against the kinematic-wave
solution for rain of the run's rate on a plane 2.96 m long at slope
tan(1 deg) with Manning n = N: Q / Qe = (t / t_eq)^(5/3) up to the time of
equilibrium t_eq = (N L / (sqrt(S) i^(2/3)))^(3/5) and 1 after it, Qe the
rain rate times the board. The time to half of Qe must be within
--max-kw-dt (default 1 s) of 0.5^(3/5) t_eq, and the RMS difference of Q / Qe
over 0 to 2 t_eq within --max-kw-rms (default 0.02). This is a check of the
board without buildings (B-77.43 with N = 0.045).

The shapes are compared relative to each plateau because the measured
plateaus differ from rain x area by up to 7 % (B-77.43 is 7 % above it);
the paper gives no reason. The absolute values are printed as well. Only 0
to 500 s is compared: Fig. 2 leaves out 500 to 1500 s, and its recession
does not match the 1680 s of rain given in the text for all runs (see
README.md). Exits non-zero if any check fails. Needs only Python 3; --plot
needs matplotlib.
"""
import argparse
import bisect
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
AREA = 2.96 * 1.48  # m2
RAIN = {"B-77.43": 77.43, "I-79.56": 79.56, "S-73.35": 73.35}  # mm/h
LENGTH, SLOPE = 2.96, math.tan(math.radians(1.0))  # m, rise over run


def model_q(d):
    f = Path(d) / "water_balance.txt"
    if not f.is_file():
        sys.exit(f"FAIL: no {f}")
    names = None
    rows = []
    for line in f.read_text().splitlines():
        if line.startswith("# step"):
            names = line[1:].split()
        elif line and not line.startswith("#"):
            rows.append([float(v) for v in line.split()])
    if names is None or "out_outlet" not in names:
        sys.exit(f"FAIL: {f} has no out_outlet column")
    it, iv = names.index("time"), names.index("out_outlet")
    if len(rows) < 2:
        sys.exit(f"FAIL: {f} has fewer than two log lines")
    tm, q = [], []
    for r0, r1 in zip(rows, rows[1:]):
        if not r1[it] > r0[it]:
            sys.exit(f"FAIL: {f}: time {r1[it]} after {r0[it]}")
        tm.append(0.5 * (r0[it] + r1[it]))
        q.append((r1[iv] - r0[iv]) / (r1[it] - r0[it]) * 1e6)  # mL/s
    return tm, q, rows[-1][it]


def measured(path):
    pts = {}
    for line in Path(path).read_text().splitlines():
        if line and not line.startswith("#"):
            r, t, q = line.split()
            pts.setdefault(r, []).append((float(t), float(q)))
    return {r: ([t for t, _ in sorted(p)], [q for _, q in sorted(p)]) for r, p in pts.items()}


def kinematic(n, rain_mm_h):
    """Time of equilibrium t_eq (s) and Q / Qe at time t of the kinematic wave on the plane."""
    i = rain_mm_h / 3.6e6
    t_eq = (n * LENGTH / (math.sqrt(SLOPE) * i ** (2.0 / 3.0))) ** 0.6
    return t_eq, lambda t: min(t / t_eq, 1.0) ** (5.0 / 3.0)


def mean(v):
    return sum(v) / len(v)


def interp(x, xs, ys):
    """Linear interpolation in increasing xs, held at the ends."""
    k = bisect.bisect_left(xs, x)
    if k == 0:
        return ys[0]
    if k == len(xs):
        return ys[-1]
    return ys[k - 1] + (x - xs[k - 1]) * (ys[k] - ys[k - 1]) / (xs[k] - xs[k - 1])


def crossing(t, q, level):
    """First time q reaches level, linear between samples."""
    k = next((i for i, v in enumerate(q) if v >= level), None)
    if k is None:
        return math.nan
    if k == 0:
        return t[0]
    return t[k - 1] + (level - q[k - 1]) * (t[k] - t[k - 1]) / (q[k] - q[k - 1])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("runs", nargs="+", metavar="RUN=DIR")
    ap.add_argument("--measured", default=HERE / "measured_fig2.txt")
    ap.add_argument("--max-plateau-error", type=float, default=0.001)
    ap.add_argument("--max-rms", type=float, default=0.10)
    ap.add_argument("--max-dt", type=float, default=10.0)
    ap.add_argument("--kinematic", type=float, metavar="N")
    ap.add_argument("--max-kw-dt", type=float, default=1.0)
    ap.add_argument("--max-kw-rms", type=float, default=0.02)
    ap.add_argument("--plot")
    a = ap.parse_args()
    if a.kinematic is not None and not a.kinematic > 0:
        sys.exit(f"FAIL: --kinematic must be > 0; it is {a.kinematic}")
    meas = measured(a.measured)
    bad = []
    curves = []
    print(f"{'run':8s} {'rain x A':>8s} {'model':>7s} {'meas':>7s}   "
          f"{'t50 mod':>7s} {'t50 me':>6s} {'t90 mod':>7s} {'t90 me':>6s}   {'RMS':>5s}")
    for spec in a.runs:
        run, _, d = spec.partition("=")
        if run not in RAIN or not d:
            sys.exit(f"FAIL: '{spec}' is not RUN=DIR with RUN one of {', '.join(RAIN)}")
        t, q, t_end = model_q(d)
        if t_end < 500.0 - 1e-6:
            sys.exit(f"FAIL: {run}: {d} stops at {t_end:.1f} s, before 500 s")
        target = RAIN[run] / 3.6e6 * AREA * 1e6  # mL/s
        pm = mean([v for x, v in zip(t, q) if 300 <= x <= 500])
        if run not in meas:
            sys.exit(f"FAIL: {a.measured} has no points of {run}")
        tm_, qm = meas[run]
        pe = mean([v for x, v in zip(tm_, qm) if x >= 150])
        t50m, t90m = crossing(t, q, 0.5 * pm), crossing(t, q, 0.9 * pm)
        # No runoff at t = 0: a first star above the level is then crossed after 0 s.
        t50e, t90e = (crossing([0.0] + tm_, [0.0] + qm, f * pe) for f in (0.5, 0.9))
        rms = math.sqrt(mean([(interp(x, t, q) / pm - v / pe) ** 2 for x, v in zip(tm_, qm)]))
        print(f"{run:8s} {target:8.2f} {pm:7.2f} {pe:7.2f}   "
              f"{t50m:7.1f} {t50e:6.1f} {t90m:7.1f} {t90e:6.1f}   {rms:5.3f}")
        if not abs(pm / target - 1) <= a.max_plateau_error:
            bad.append(f"{run}: model plateau {pm:.2f} mL/s is {pm / target - 1:+.1%} from rain x area")
        if not abs(t50m - t50e) <= a.max_dt:
            bad.append(f"{run}: t50 {t50m:.1f} s, measured {t50e:.1f} s")
        if not rms <= a.max_rms:
            bad.append(f"{run}: RMS of Q / plateau {rms:.3f} > {a.max_rms}")
        if a.kinematic is not None:
            t_eq, shape = kinematic(a.kinematic, RAIN[run])
            t50k, t50f = 0.5 ** 0.6 * t_eq, crossing(t, q, 0.5 * target)
            kw = [(v / target - shape(x)) ** 2 for x, v in zip(t, q) if x <= 2 * t_eq]
            kw_rms = math.sqrt(mean(kw))
            print(f"{run:8s} kinematic wave, n = {a.kinematic}: t_eq {t_eq:.1f} s, "
                  f"t50 {t50k:.1f} s (FLUME {t50f:.1f} s), RMS of Q / Qe {kw_rms:.4f}")
            if not abs(t50f - t50k) <= a.max_kw_dt:
                bad.append(f"{run}: t50 {t50f:.1f} s, kinematic wave {t50k:.1f} s")
            if not kw_rms <= a.max_kw_rms:
                bad.append(f"{run}: RMS of Q / Qe against the kinematic wave {kw_rms:.4f} > {a.max_kw_rms}")
        curves.append((run, t, q, pm, tm_, qm, pe))
    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6.4, 4.0))
        for (run, t, q, pm, tm_, qm, pe), c in zip(curves, ("k", "tab:red", "tab:blue")):
            ax.plot(t, q, color=c, label=f"{run} FLUME")
            ax.plot(tm_, qm, "*", color=c, ms=6, label=f"{run} measured")
        ax.set_xlim(0, 500)
        ax.set_ylim(0, 120)
        ax.set_xlabel("time (s)")
        ax.set_ylabel("outlet runoff (mL/s)")
        ax.legend(fontsize=7, ncol=2, loc="lower right")
        fig.tight_layout()
        fig.savefig(a.plot, dpi=150)
        print(f"Wrote {a.plot}")
    for b in bad:
        print("FAIL:", b)
    if bad:
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
