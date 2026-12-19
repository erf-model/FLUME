#!/usr/bin/env python3
"""Set the outflow of a rain-on-grid run beside a unit-hydrograph inflow.

    check_unit_hydrograph.py TABLE --rain-volume V --run-peak Q RTOL
                             --peak-ratio LO HI --centroid-delay LO HI
                             --left-max F [--also TABLE LO HI] [--log FILE]

Run in the directory of a FLUME run with one outflow segment `out` and rain
(Tests/UnitHydrograph/inputs_plane). The discharge of the run is the change
of the column out_out of water_balance.txt from one line to the next over
the time between them, set at the middle of the two times. TABLE is the
inflow_<name>.txt of tools/prepare_unit_hydrograph.py for the same area and
rain.

Checked: the rain of the run is V m3 (within 1e-9 of it) and so is the
volume of the table (linear between its times); the water still on the
grid at the end is at most the part F of the rain; the peak of the run is
Q m3/s within RTOL of it (a closed form of the run, given by the test);
the peak of the table over the peak of the run is between LO and HI; and
the time of the centroid of the table less that of the run's discharge is
between LO and HI s (the run's peak is a plateau, so the time of its
largest value says little). --also gives a second table, for another peak
rate factor, and the bounds of its peak over the run's. The bounds of the
two ratios and of the delay are those of the difference between the two
methods, which the test states; they are not an accuracy of either.
"""
import argparse
import math
import sys
from pathlib import Path


def read_log(path):
    names, rows = None, []
    for line in path.read_text().splitlines():
        if line.startswith("# step "):
            names = line[2:].split()
        elif line.strip() and not line.startswith("#"):
            rows.append([float(w) for w in line.split()])
    if names is None or len(rows) < 3:
        sys.exit(f"FAIL: {path}: no header or fewer than 3 lines")
    return {n: [r[k] for r in rows] for k, n in enumerate(names)}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("table", type=Path)
    p.add_argument("--log", type=Path, default=Path("water_balance.txt"))
    p.add_argument("--rain-volume", type=float, required=True)
    p.add_argument("--peak-ratio", type=float, nargs=2, required=True)
    p.add_argument("--centroid-delay", type=float, nargs=2, required=True)
    p.add_argument("--run-peak", type=float, nargs=2, required=True)
    p.add_argument("--also", nargs=3)
    p.add_argument("--left-max", type=float, required=True)
    a = p.parse_args()
    log = read_log(a.log)
    for name in ("time", "rain", "out_out", "stored"):
        if name not in log:
            sys.exit(f"FAIL: {a.log}: no column {name}")
    t, out = log["time"], log["out_out"]
    mid = [0.5 * (t[k] + t[k + 1]) for k in range(len(t) - 1)]
    q = [(out[k + 1] - out[k]) / (t[k + 1] - t[k]) for k in range(len(t) - 1)]
    k = max(range(len(q)), key=q.__getitem__)
    dt = [t[i + 1] - t[i] for i in range(len(q))]
    run_centroid = (math.fsum(q[i] * mid[i] * dt[i] for i in range(len(q)))
                    / math.fsum(q[i] * dt[i] for i in range(len(q))))

    def table(path):
        rows = [line.split() for line in path.read_text().splitlines()
                if line.strip() and not line.startswith("#")]
        tt, tq = [float(r[0]) for r in rows], [float(r[1]) for r in rows]
        seg = range(len(tt) - 1)
        vol = math.fsum(0.5 * (tq[i] + tq[i + 1]) * (tt[i + 1] - tt[i]) for i in seg)
        # centroid of a table linear between its times
        mom = math.fsum((tt[i + 1] - tt[i]) * (tq[i] * (2.0 * tt[i] + tt[i + 1])
                                               + tq[i + 1] * (tt[i] + 2.0 * tt[i + 1])) / 6.0
                        for i in seg)
        j = max(range(len(tq)), key=tq.__getitem__)
        return vol, tq[j], tt[j], mom / vol

    vol, peak, t_peak, centroid = table(a.table)
    rain, left = log["rain"][-1], log["stored"][-1] / log["rain"][-1]
    ratio, delay = peak / q[k], centroid - run_centroid
    print(f"run:   rain {rain:.6g} m3, out {out[-1]:.6g} m3, left on the grid "
          f"{100.0 * left:.3g} %; peak {q[k]:.6g} m3/s at {mid[k]:.6g} s, centroid of the "
          f"discharge at {run_centroid:.6g} s")
    print(f"table: volume {vol:.6g} m3; peak {peak:.6g} m3/s at {t_peak:.6g} s, centroid at "
          f"{centroid:.6g} s")
    print(f"table over run: peak {ratio:.4f}, centroid {delay:+.4g} s")
    fails = []
    if abs(rain - a.rain_volume) > 1e-9 * a.rain_volume:
        fails.append(f"rain {rain!r} m3 is not {a.rain_volume!r}")
    if abs(vol - a.rain_volume) > 1e-9 * a.rain_volume:
        fails.append(f"volume of the table {vol!r} m3 is not {a.rain_volume!r}")
    if not 0.0 <= left <= a.left_max:
        fails.append(f"{left:.4g} of the rain is still on the grid (at most {a.left_max:g})")
    if abs(q[k] - a.run_peak[0]) > a.run_peak[1] * a.run_peak[0]:
        fails.append(f"peak of the run {q[k]:.6g} m3/s is not {a.run_peak[0]:.6g} within "
                     f"{a.run_peak[1]:g}")
    if not a.peak_ratio[0] <= ratio <= a.peak_ratio[1]:
        fails.append(f"peak ratio {ratio:.4f} outside {a.peak_ratio[0]:g} to {a.peak_ratio[1]:g}")
    if not a.centroid_delay[0] <= delay <= a.centroid_delay[1]:
        fails.append(f"centroid delay {delay:.4g} s outside {a.centroid_delay[0]:g} to "
                     f"{a.centroid_delay[1]:g}")
    if a.also is not None:
        vol2, peak2, t2, c2 = table(Path(a.also[0]))
        lo, hi = float(a.also[1]), float(a.also[2])
        print(f"also:  volume {vol2:.6g} m3; peak {peak2:.6g} m3/s at {t2:.6g} s, centroid at "
              f"{c2:.6g} s; peak over the run's {peak2 / q[k]:.4f}")
        if abs(vol2 - a.rain_volume) > 1e-9 * a.rain_volume:
            fails.append(f"volume of the second table {vol2!r} m3 is not {a.rain_volume!r}")
        if not lo <= peak2 / q[k] <= hi:
            fails.append(f"second peak ratio {peak2 / q[k]:.4f} outside {lo:g} to {hi:g}")
    if fails:
        sys.exit("FAIL: " + "; ".join(fails))
    print("PASS")


if __name__ == "__main__":
    main()
