#!/usr/bin/env python3
"""Check a run of the Neal test 2 rebuild (neal.py) from its gauge files.

    check_neal.py fine --normal <bound>
    check_neal.py subgrid --fine <dir> --normal <bound> --peak <bound>...
                  --peak-time <bound>... --max <bound>...
    check_neal.py nochannel --fine <dir> --at-least <m>

All read gauge_cp1.txt to gauge_cp3.txt of the run directory. --peak,
--peak-time and --max take one bound for the three control points or one
for each.

  --normal     at the end of the run (120 000 s, 40 000 s after the flood,
               100 m3/s again) the depth over the channel bed at control
               points 1 and 2 (and 3 on the sub-grid) must be the Manning
               normal depth of 100 m3/s, |H / H_n - 1| below the bound:
               on the fine grid that of a wide channel,
               H_n = (n Q / (W S^(1/2)))^(3/5), as a 2D cell has no side
               walls; on the sub-grid that of FLUME's rectangular channel,
               R = W H / (W + 2 H) (Tests/Channels/NormalDepth/normal.py).
               Control point 3 of the fine grid is left out: it is 250 m
               from the normal-depth boundary, which lowers it by about 2 cm.
  --fine       the directory of the fine run: the sub-grid levels are
               compared with its levels at the same points, every 500 s
               from 20 000 s (the start of the rise) to the end:
  --peak       |peak level of the sub-grid - peak level of the fine grid|,
               m, at each control point;
  --peak-time  |time of the sub-grid peak - time of the fine peak|, s;
  --max        the largest |level difference| at any of the times, m.
  --at-least   for the 500 m grid without the channel (inputs_nochannel):
               the largest |level difference| against the fine run must
               be at least this, m, at every control point, so that the
               channel is what brings the sub-grid run to the fine one.

The numbers are printed, so that the measured values can be read from the
test log.
"""
import argparse
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import neal  # noqa: E402

Q_BASE = 100.0


def read(folder, cp):
    rows = []
    with open(Path(folder) / f"gauge_cp{cp}.txt") as f:
        cols = None
        for line in f:
            if line.startswith("# step"):
                cols = line[1:].split()
                continue
            if line.startswith("#") or not line.strip():
                continue
            rows.append(dict(zip(cols, (float(v) for v in line.split()))))
    if not rows:
        sys.exit(f"check_neal: gauge_cp{cp}.txt in {folder} holds no line")
    return rows


def level(row):
    return row.get("channel_surface_elevation", row["surface_elevation"])


def depth(row):
    return row.get("channel_depth", row["depth"])


def interp(rows, t):
    for a, b in zip(rows, rows[1:]):
        if a["time"] <= t <= b["time"]:
            f = (t - a["time"]) / (b["time"] - a["time"]) if b["time"] > a["time"] else 0.0
            return level(a) + f * (level(b) - level(a))
    sys.exit(f"check_neal: no gauge line around time {t}")


def normal_wide():
    return (neal.N_MANNING * Q_BASE / (neal.W * math.sqrt(neal.S))) ** 0.6


def normal_channel():
    w, s, n = neal.W, neal.S, neal.N_MANNING
    lo, hi = 0.0, neal.D
    for _ in range(200):
        h = 0.5 * (lo + hi)
        q = w * h * (w * h / (w + 2.0 * h)) ** (2.0 / 3.0) * math.sqrt(s) / n
        lo, hi = (h, hi) if q < Q_BASE else (lo, h)
    return 0.5 * (lo + hi)


def compare(runs, fine_dir, cp):
    """Peak level and time differences and the largest and RMS level
    differences of a run against the fine run at control point cp."""
    fine = read(fine_dir, cp)
    pf = max(fine, key=level)
    ps = max(runs[cp], key=level)
    dp, dt = level(ps) - level(pf), ps["time"] - pf["time"]
    t, diff, sq, k = 20000.0, 0.0, 0.0, 0
    while t <= runs[cp][-1]["time"] and t <= fine[-1]["time"]:
        d = interp(runs[cp], t) - interp(fine, t)
        diff, sq, k = max(diff, abs(d)), sq + d * d, k + 1
        t += 500.0
    print(f"check_neal: control point {cp}: peak level fine {level(pf):.4f} m at"
          f" {pf['time']:.0f} s, run {level(ps):.4f} m at {ps['time']:.0f} s:"
          f" difference {dp:+.4f} m, {dt:+.0f} s; level difference largest {diff:.4f} m,"
          f" root mean square {math.sqrt(sq / max(k, 1)):.4f} m")
    return dp, dt, diff


def per_point(name, values):
    if values is None:
        return None
    if len(values) == 1:
        return values * 3
    if len(values) == 3:
        return values
    sys.exit(f"check_neal: {name} takes 1 or 3 values; it has {len(values)}")


def main():
    a = argparse.ArgumentParser()
    a.add_argument("grid", choices=("fine", "subgrid", "nochannel"))
    a.add_argument("--normal", type=float)
    a.add_argument("--fine")
    a.add_argument("--peak", type=float, nargs="+")
    a.add_argument("--peak-time", type=float, nargs="+")
    a.add_argument("--max", type=float, nargs="+")
    a.add_argument("--at-least", type=float)
    args = a.parse_args()
    sub = args.grid == "subgrid"
    extra = (args.fine, args.peak, args.peak_time, args.max)
    if args.grid == "nochannel":
        if args.fine is None or args.at_least is None or any(
                v is not None for v in (args.normal, args.peak, args.peak_time, args.max)):
            sys.exit("check_neal: nochannel takes --fine and --at-least only")
    elif args.normal is None or args.at_least is not None or sub != all(
            v is not None for v in extra) or (not sub and any(v is not None for v in extra)):
        sys.exit("check_neal: --normal goes with fine and subgrid; --fine, --peak,"
                 " --peak-time and --max with subgrid, and only then")
    peak = per_point("--peak", args.peak)
    peak_time = per_point("--peak-time", args.peak_time)
    largest = per_point("--max", args.max)
    bad = []
    runs = {cp: read(".", cp) for cp in (1, 2, 3)}
    for cp, rows in runs.items():
        for r in rows:
            if not all(math.isfinite(v) for v in r.values()):
                sys.exit(f"check_neal: control point {cp} holds {r}")
    if args.grid == "nochannel":
        for cp in (1, 2, 3):
            _, _, diff = compare(runs, args.fine, cp)
            if not diff >= args.at_least:
                bad.append(f"control point {cp}: largest level difference {diff:.4f} m below"
                           f" {args.at_least:g}")
        if bad:
            sys.exit("check_neal: " + "; ".join(bad))
        print("check_neal: OK")
        return
    if sub and "channel_depth" not in runs[1][0]:
        sys.exit("check_neal: the sub-grid gauges have no channel columns")
    Hn = normal_channel() if sub else normal_wide()
    for cp in ((1, 2, 3) if sub else (1, 2)):
        last = runs[cp][-1]
        e = abs(depth(last) / Hn - 1.0)
        print(f"check_neal: control point {cp}: depth {depth(last):.6f} m at {last['time']:g} s,"
              f" normal depth {Hn:.6f} m, error {e:.3e} (bound {args.normal:g})")
        if not e <= args.normal:
            bad.append(f"control point {cp}: normal-depth error {e:.3e} above {args.normal:g}")
    if sub:
        for cp in (1, 2, 3):
            dp, dt, diff = compare(runs, args.fine, cp)
            i = cp - 1
            if not abs(dp) <= peak[i]:
                bad.append(f"control point {cp}: peak level difference {dp:+.4f} m above {peak[i]:g}")
            if not abs(dt) <= peak_time[i]:
                bad.append(f"control point {cp}: peak time difference {dt:+.0f} s above"
                           f" {peak_time[i]:g}")
            if not diff <= largest[i]:
                bad.append(f"control point {cp}: level difference {diff:.4f} m above {largest[i]:g}")
    if bad:
        sys.exit("check_neal: " + "; ".join(bad))
    print("check_neal: OK")


if __name__ == "__main__":
    main()
