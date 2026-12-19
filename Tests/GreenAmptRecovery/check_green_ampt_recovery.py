#!/usr/bin/env python3
"""Check a FLUME run with the recovery of the Green-Ampt infiltration
capacity (flume.infiltration.green_ampt.recovery = swmm) against closed
forms computed from the keys.

    check_green_ampt_recovery.py <prefix> --soil K PSI THETA --dt DT
        --storm START DURATION RATE [--storm ...] [options]

The run is a closed, flat domain in which every cell is the same, under
storms of constant rain RATE (mm/h) that start at START (s) and last
DURATION (s), with no rain between them; every step is DT (flume.max_dt), so
a plotfile of step n is at n DT. K is in mm/h, PSI in mm. Every plotfile
<prefix><step> in the directory is read (at least N with --n-plotfiles).

From K alone, with s = sqrt(K / 25.4) (K in in/h), Rossman and Huber (2016)
give L_u = 4 s in (eq. 4-33), k_r = s / 75 1/h (eq. 4-36) and
T_r = 4.5 / s h (eq. 4-37). D_max = L_u THETA and M_max = PSI THETA.

Each storm is checked from the state the plotfile at its START holds (the
depth must be 0 there): F0 = green_ampt_event_depth, M0 =
green_ampt_suction_storage, D0 = green_ampt_upper_deficit and I0 =
infiltrated_depth. Up to the next storm, at each plotfile time t:

  - while the cell holds water, the infiltration dF(t) since START is the
    closed form of Green-Ampt from F0 with M0 (all the rain until
    F_s = K M0 / (RATE - K), eq. 4-29, then the integrated equation 4-32;
    after the rain the ponded water goes on infiltrating by eq. 4-32) and
    depth = rain - dF, infiltrated_depth = I0 + dF, F = F0 + dF,
    D = max(D0 - dF, 0), M = M0 and, with RATE > K, T = T_r;
  - the cell holds no water from t_e, where dF reaches the rain of the storm:
    K (t_e - t_1) = (F_e - F_1) - M0 ln((F_e + M0) / (F_1 + M0)) in closed
    form. The step that empties it ends at t_d = DT ceil(t_e / DT); from
    there D = min(D(t_d) + k_r D_max (t - t_d), D_max), F falls by the same
    depth, not below 0, and T = max(T_r - (t - t_w), 0), t_w the end of the
    last step that began with more water than K DT (with RATE <= K no step
    does, and T goes on falling from its value at START);
  - once T = 0 a new storm has started: F = 0 and M = M_max D / D_max. The
    plotfiles within half a step of the end of T are not checked for F and
    M: the rounding of T decides which step starts the new storm.

--repeat TA TB SPAN: the storms that start at TA and TB give the same depth
and the same infiltration since their start at every plotfile time up to
SPAN after it (a soil that has recovered fully).

--more-than OTHER TIME MM: at the plotfile of the time TIME the infiltrated
depth is at least MM mm larger in every cell than in the plotfile of the
same name in the directory OTHER (the same run without recovery).

--conductivity-file FILE: K of each cell from an ESRI ASCII grid (the K of
--soil is not used). The cells of each K are checked with their own L_u,
k_r and T_r. No storm may be above the least K, so no water ponds or flows.

A value v is compared with its closed form x within
TOL = eps (|x| + scale) K (1 + sqrt(n)), eps the machine epsilon of the
plotfile's reals, scale the largest value of the kind (depth or time), K
--tol-eps and n the steps since the start of the storm: each step is exact,
so the error is the rounding of the steps. Fails on a value that is not
finite.
"""
import argparse
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import check_plotfile as cp  # noqa: E402
from flume_test_io import read_asc  # noqa: E402

MM = 1.0e-3
FIELDS = ("depth", "discharge_x", "discharge_y", "infiltrated_depth", "green_ampt_event_depth",
          "green_ampt_upper_deficit", "green_ampt_suction_storage", "green_ampt_dry_time_left")


def bisect(fun, lo, hi):
    """The root of the increasing fun in [lo, hi], to the last bit."""
    for _ in range(400):
        mid = 0.5 * (lo + hi)
        if mid <= lo or mid >= hi:
            break
        if fun(mid) > 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def ponded(f1, k, m, tau):
    """F_2 - F_1 under ponding for the time tau, from F_1 (eq. 4-32)."""
    if tau <= 0.0:
        return 0.0
    if m == 0.0:
        return k * tau
    a = f1 + m
    hi = k * tau + math.sqrt(2.0 * m * k * tau) * 1.01 + 1e-300
    return bisect(lambda x: x - m * math.log1p(x / a) - k * tau, 0.0, hi)


def ponded_time(f1, f2, k, m):
    """The time ponded infiltration takes from F_1 to F_2 (eq. 4-32)."""
    if m == 0.0:
        return (f2 - f1) / k
    return ((f2 - f1) - m * math.log((f2 + m) / (f1 + m))) / k


class Storm:
    """One storm on one cell, from the state at its start."""

    def __init__(self, start, duration, rate, k, f0, m0):
        self.start, self.duration, self.rate, self.k = start, duration, rate, k
        self.f0, self.m0 = f0, m0
        self.total = rate * duration
        # The time, from the start, after which the surface is saturated.
        if rate <= k:
            self.t_sat = math.inf
        else:
            fs = k * m0 / (rate - k)
            self.t_sat = 0.0 if f0 >= fs else (fs - f0) / rate
        end = self.during(duration)
        if end >= self.total:
            # Never ponds: empty when the rain stops.
            self.t_empty = start + duration
        else:
            self.t_empty = start + duration + ponded_time(f0 + end, f0 + self.total, k, m0)

    def during(self, tau):
        """dF at tau <= duration from the start, the rain falling."""
        if tau <= self.t_sat:
            return self.rate * tau
        at_sat = self.rate * self.t_sat
        return at_sat + ponded(self.f0 + at_sat, self.k, self.m0, tau - self.t_sat)

    def infiltrated(self, t):
        """dF at the time t >= start."""
        tau = t - self.start
        if tau <= self.duration:
            return min(self.during(tau), self.rate * tau)
        end = self.during(self.duration)
        return min(end + ponded(self.f0 + end, self.k, self.m0, tau - self.duration), self.total)

    def rain(self, t):
        return self.rate * min(t - self.start, self.duration)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("prefix")
    p.add_argument("--soil", nargs=3, type=float, required=True, metavar=("K", "PSI", "THETA"))
    p.add_argument("--conductivity-file")
    p.add_argument("--dt", type=float, required=True)
    p.add_argument("--storm", nargs=3, type=float, action="append", required=True,
                   metavar=("START", "DURATION", "RATE"))
    p.add_argument("--repeat", nargs=3, type=float, action="append", default=[],
                   metavar=("TA", "TB", "SPAN"))
    p.add_argument("--more-than", nargs=3, metavar=("OTHER", "TIME", "MM"))
    p.add_argument("--n-plotfiles", type=int, default=2)
    p.add_argument("--tol-eps", type=float, default=64.0)
    a = p.parse_args()

    storms = sorted(a.storm)
    found = sorted(d for d in Path(".").iterdir()
                   if d.is_dir() and re.fullmatch(re.escape(a.prefix) + r"\d{5,}", d.name))
    if len(found) < a.n_plotfiles:
        sys.exit(f"FAIL: {len(found)} plotfile(s) {a.prefix}NNNNN, expected at least "
                 f"{a.n_plotfiles}")
    names = cp.read_header(found[0] / "Header")["vars"]
    for f in FIELDS:
        if f not in names:
            sys.exit(f"FAIL: {found[0]}: no field {f} in {names}")
    ix = {n: names.index(n) for n in names}

    files = []
    for f in found:
        head, cells, size = cp.read_plotfile(f, names)
        if abs(head["time"] - head["step"] * a.dt) > 1e-9 * max(head["time"], a.dt):
            sys.exit(f"FAIL: {f.name}: time {head['time']!r} is not step {head['step']} x "
                     f"{a.dt}")
        files.append((head["time"], f.name, cells, 2.0 ** -52 if size == 8 else 2.0 ** -23))
    at = {t: (name, cells) for t, name, cells, _ in files}

    # The cells of each conductivity, mm/h: one group without a file.
    groups = {}
    if a.conductivity_file:
        hd, grid = read_asc(a.conductivity_file)
        for i, j in files[0][2]:
            x = (i + 0.5) * head["dx"][0] + head["prob_lo"][0]
            y = (j + 0.5) * head["dx"][1] + head["prob_lo"][1]
            value = grid[(hd["ny"] - 1 - int((y - hd["y0"]) // hd["dy"])) * hd["nx"]
                         + int((x - hd["x0"]) // hd["dx"])]
            groups.setdefault(value, []).append((i, j))
        if any(s[2] > min(groups) for s in storms):
            sys.exit("FAIL: with --conductivity-file no storm may be above the least K: "
                     "ponded water would flow between the cells")
    else:
        groups[a.soil[0]] = list(files[0][2])

    errors = []
    worst = 0.0

    def compare(name, cell, field, v, x, eps, scale, steps):
        nonlocal worst
        tol = eps * (abs(x) + scale) * a.tol_eps * (1.0 + math.sqrt(steps))
        err = abs(v - x)
        worst = max(worst, err / tol)
        if not err <= tol and len(errors) < 20:
            errors.append(f"{name} {cell} {field} = {v!r}, expected {x!r} (error {err:.3g}, "
                          f"tolerance {tol:.3g})")

    summary = []
    for k_mm, members in sorted(groups.items()):
        k = k_mm * MM / 3600.0
        m_max = a.soil[1] * MM * a.soil[2]
        root = math.sqrt(k_mm / 25.4)
        zone = 4.0 * 0.0254 * root
        d_max = zone * a.soil[2]
        recover = root / 75.0 / 3600.0 * d_max  # k_r D_max, m/s
        t_r = 4.5 * 3600.0 / root
        summary.append(f"K {k_mm:.6g} mm/h: upper zone {zone / MM:.6g} mm, recovery "
                       f"{recover / MM * 3600.0:.6g} mm/h, least dry time {t_r / 3600.0:.6g} h")
        depth_scale = max(m_max, d_max, max(s[2] * MM / 3600.0 * s[1] for s in storms))
        first = members[0]
        for n, (start, duration, rate_mm) in enumerate(storms):
            stop = storms[n + 1][0] if n + 1 < len(storms) else math.inf
            if start not in at:
                sys.exit(f"FAIL: no plotfile at the start of the storm at {start} s")
            name0, cells0 = at[start]
            # Every cell of the group must agree with the closed form, so the
            # state at the start of a storm is read from its first cell.
            v0 = cells0[first]
            if v0[ix["depth"]] != 0.0:
                sys.exit(f"FAIL: {name0}: the storm at {start} s starts with water on the cell")
            f0 = v0[ix["green_ampt_event_depth"]]
            m0 = v0[ix["green_ampt_suction_storage"]]
            d0 = v0[ix["green_ampt_upper_deficit"]]
            i0 = v0[ix["infiltrated_depth"]]
            t0 = v0[ix["green_ampt_dry_time_left"]]
            if start == 0.0:
                # The start of the run, from the keys: no storm yet, the
                # upper zone at its largest deficit, and no dry time to wait.
                for cell in members:
                    v = cells0[cell]
                    for field, x in (("green_ampt_event_depth", 0.0),
                                     ("green_ampt_upper_deficit", d_max),
                                     ("green_ampt_suction_storage", m_max),
                                     ("green_ampt_dry_time_left", 0.0),
                                     ("infiltrated_depth", 0.0)):
                        compare(name0, cell, field, v[ix[field]], x, files[0][3], depth_scale, 0)
            storm = Storm(start, duration, rate_mm * MM / 3600.0, k, f0, m0)
            t_dry = a.dt * math.ceil(storm.t_empty / a.dt)
            if abs(storm.t_empty / a.dt - round(storm.t_empty / a.dt)) < 1e-6 \
                    and storm.t_empty > start + duration:
                sys.exit(f"FAIL: the storm at {start} s empties at {storm.t_empty!r} s, on a "
                         "step: the check cannot tell which step empties the cell")
            # The end of the last step that began with more water than K DT.
            t_wait = None
            if storm.rate > k:
                step = t_dry
                while step > start:
                    begin = step - a.dt
                    if storm.rain(step) - storm.infiltrated(begin) > k * a.dt:
                        t_wait = step
                        break
                    step = begin
            df_dry = storm.total
            for t, name, cells, eps in files:
                if not start <= t < stop:
                    continue
                x = {"discharge_x": 0.0, "discharge_y": 0.0}
                if t < t_dry:
                    df = storm.infiltrated(t)
                    x.update({"depth": storm.rain(t) - df, "infiltrated_depth": i0 + df,
                              "green_ampt_event_depth": f0 + df,
                              "green_ampt_upper_deficit": max(d0 - df, 0.0),
                              "green_ampt_suction_storage": m0})
                    if t_wait is not None and start < t <= t_wait:
                        x["green_ampt_dry_time_left"] = t_r
                else:
                    gain = recover * (t - t_dry)
                    d = min(max(d0 - df_dry, 0.0) + gain, d_max)
                    if t_wait is None:
                        # No step of this storm had more water than K DT: T
                        # goes on falling from its value at the start.
                        expired = t0 - (t - start)
                    else:
                        expired = t_r - (t - t_wait)
                    x.update({"depth": 0.0, "infiltrated_depth": i0 + df_dry,
                              "green_ampt_upper_deficit": d,
                              "green_ampt_dry_time_left": max(expired, 0.0)})
                    # A step short of or past the end of T is left out: its
                    # rounding decides which step starts the new storm.
                    if expired > 0.5 * a.dt:
                        x["green_ampt_event_depth"] = max(f0 + df_dry - gain, 0.0)
                        x["green_ampt_suction_storage"] = m0
                    elif expired < -0.5 * a.dt and t - t_dry >= a.dt:
                        x["green_ampt_event_depth"] = 0.0
                        x["green_ampt_suction_storage"] = m_max * (d / d_max)
                for cell in members:
                    v = cells[cell]
                    bad = [f for f in FIELDS if not math.isfinite(v[ix[f]])]
                    if bad:
                        if len(errors) < 20:
                            errors.append(f"{name} {cell}: {', '.join(bad)} not finite")
                        continue
                    for field, value in x.items():
                        scale = t_r if field == "green_ampt_dry_time_left" else depth_scale
                        compare(name, cell, field, v[ix[field]], value, eps, scale,
                                (t - start) / a.dt)

        for ta, tb, span in a.repeat:
            for t, name, cells, eps in files:
                if not tb <= t <= tb + span:
                    continue
                if ta + (t - tb) not in at or ta not in at or tb not in at:
                    sys.exit(f"FAIL: --repeat: no plotfile at {ta + (t - tb)} s to compare "
                             f"{name}")
                before = at[ta + (t - tb)][1]
                for cell in members:
                    v = cells[cell]
                    steps = (t - tb) / a.dt
                    compare(name, cell, "depth (repeat)", v[ix["depth"]],
                            before[cell][ix["depth"]], eps, depth_scale, steps)
                    gain = v[ix["infiltrated_depth"]] - at[tb][1][cell][ix["infiltrated_depth"]]
                    ref = (before[cell][ix["infiltrated_depth"]]
                           - at[ta][1][cell][ix["infiltrated_depth"]])
                    compare(name, cell, "infiltration of the storm (repeat)", gain, ref, eps,
                            depth_scale, steps)

    if a.more_than:
        when, least = float(a.more_than[1]), float(a.more_than[2])
        if when not in at:
            sys.exit(f"FAIL: --more-than: no plotfile at {when} s")
        name, cells = at[when]
        other = Path(a.more_than[0]) / name
        if not other.is_dir():
            sys.exit(f"FAIL: --more-than: no plotfile {other}")
        o_names = cp.read_header(other / "Header")["vars"]
        o_head, o_cells, _ = cp.read_plotfile(other, o_names)
        if o_head["time"] != when:
            sys.exit(f"FAIL: {other} is at {o_head['time']} s, {name} at {when} s")
        oi = o_names.index("infiltrated_depth")
        for cell, v in cells.items():
            more = v[ix["infiltrated_depth"]] - o_cells[cell][oi]
            if not more >= least * MM and len(errors) < 20:
                errors.append(f"{name} {cell}: infiltrated {more / MM:.6g} mm more than "
                              f"{other}, expected at least {least} mm")

    if errors:
        print("\n".join(errors))
        sys.exit(f"FAIL: {len(errors)} value(s) off the closed form (worst error "
                 f"{worst:.3g} tolerances)")
    print(f"PASS: {len(files)} plotfile(s), {len(storms)} storm(s); " + "; ".join(summary)
          + f"; worst error {worst:.3g} tolerances")


if __name__ == "__main__":
    main()
