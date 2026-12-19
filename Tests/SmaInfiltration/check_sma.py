#!/usr/bin/env python3
"""Check FLUME runs with SMA infiltration (flume.infiltration.type = sma)
against closed forms computed from the keys.

    check_sma.py <prefix> MODE [options]

Every plotfile <prefix><step> in the directory is read (at least N with
--n-plotfiles). Rates are in mm/h, depths in mm, times in h and DT in s, as
in the inputs. With a = FMAX / C, a value v is compared with its closed form
x within TOL = K eps (|x| + scale) max(step, 1), eps the machine epsilon of
the plotfile's reals, scale the capacity plus the largest depth and K
--tol-eps: each step is exact, so the error is the rounding of the steps.

Modes:

--ponded FMAX C S0 H0
    Still water H0 (mm) deep on a closed, flat domain, no rain and no
    percolation: the layer fills as S = C - (C - S0) e^(-a t); the
    infiltrated depth is S - S0 and the depth H0 less that; no discharge,
    and nothing in the lower store.

--rain R FMAX C S0
    A closed, flat, dry domain under rain R from t = 0, no percolation. With
    R below the capacity at the start, a (C - S0), all the rain infiltrates
    until S = C - R / a at t_p = (C - S0 - R / a) / R; from then on
    S = C - (R / a) e^(-a (t - t_p)). With R at or above it, t_p = 0 and
    S = C - (C - S0) e^(-a t). The depth is R t - (S - S0); no discharge.

--split FMAX C S0 P K D H0 DT
    The run of --ponded with percolation P, a lower store of K hours and a
    deep fraction D, on steps of exactly DT seconds. A step is the
    infiltration under ponding, then the exact step of the two stores
    (S' = -p S, G' = p S - G / k, p = P / C); the check repeats the two for
    every step and compares every soil field and the depth. It also compares
    soil_storage with the solution of the two acting together,
    S = S_e + (S0 - S_e) e^(-(a + p) t), S_e = C a / (a + p): the largest
    difference over the plotfiles, in mm, must be at most --together-max and
    at least --together-min (the splitting error is first order in DT, not 0).

Every mode fails on a value that is not finite.
"""
import argparse
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import check_plotfile as cp  # noqa: E402

MM = 1.0e-3
FIELDS = ("infiltrated_depth", "soil_storage", "lower_storage", "soil_returned_depth",
          "deep_loss_depth")


def two_stores(s, g, p, b, dt):
    """One exact step of S' = -p S, G' = p S - b G; returns S, G, outflow."""
    s1 = s * math.exp(-p * dt)
    if b == p:
        gain = p * s * dt * math.exp(-p * dt)
    else:
        gain = p * s * math.exp(-p * dt) * -math.expm1(-(b - p) * dt) / (b - p)
    g1 = g * math.exp(-b * dt) + gain
    return s1, g1, (s - s1) + (g - g1)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("prefix")
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--ponded", nargs=4, type=float, metavar=("FMAX", "C", "S0", "H0"))
    g.add_argument("--rain", nargs=4, type=float, metavar=("R", "FMAX", "C", "S0"))
    g.add_argument("--split", nargs=8, type=float,
                   metavar=("FMAX", "C", "S0", "P", "K", "D", "H0", "DT"))
    p.add_argument("--together-max", type=float, metavar="MM")
    p.add_argument("--together-min", type=float, metavar="MM")
    p.add_argument("--n-plotfiles", type=int, default=2)
    p.add_argument("--tol-eps", type=float, default=8.0)
    a = p.parse_args()

    found = sorted(d for d in Path(".").iterdir()
                   if d.is_dir() and re.fullmatch(re.escape(a.prefix) + r"\d{5,}", d.name))
    if len(found) < a.n_plotfiles:
        sys.exit(f"FAIL: {len(found)} plotfile(s) {a.prefix}NNNNN, expected at least "
                 f"{a.n_plotfiles}")
    names = cp.read_header(found[0] / "Header")["vars"]
    for f in ("depth", "discharge_x", "discharge_y") + FIELDS:
        if f not in names:
            sys.exit(f"FAIL: {found[0]}: no field {f} in {names}")
    ix = {n: names.index(n) for n in names}

    if a.ponded:
        fmax, cap, s0, h0 = (v * MM for v in a.ponded)
        rate = None
    elif a.rain:
        rate, fmax, cap, s0 = (v * MM for v in a.rain)
        rate /= 3600.0
        h0 = 0.0
    else:
        fmax, cap, s0, perc = (v * MM for v in a.split[:4])
        kb = 1.0 / (a.split[4] * 3600.0)
        deep = a.split[5]
        h0 = a.split[6] * MM
        dt = a.split[7]
        kp = perc / 3600.0 / cap
        rate = None
    ka = fmax / 3600.0 / cap
    scale = cap + h0 + (rate * 14400.0 if rate else 0.0)

    errors = []
    worst = 0.0
    together = 0.0
    # --split: the stores after `done` steps.
    done, s_n, g_n, back, lost = 0, s0, 0.0, 0.0, 0.0
    for f in found:
        head, cells, size = cp.read_plotfile(f, names)
        eps = 2.0 ** -52 if size == 8 else 2.0 ** -23
        t, step = head["time"], head["step"]
        zero = {"lower_storage": 0.0, "soil_returned_depth": 0.0, "deep_loss_depth": 0.0,
                "discharge_x": 0.0, "discharge_y": 0.0}
        if a.ponded:
            s = cap + (s0 - cap) * math.exp(-ka * t)
            expect = dict(zero, soil_storage=s, infiltrated_depth=s - s0, depth=h0 - (s - s0))
        elif a.rain:
            if rate < ka * (cap - s0):
                t_p = (cap - s0 - rate / ka) / rate
                s = s0 + rate * t if t <= t_p else cap - rate / ka * math.exp(-ka * (t - t_p))
            else:
                s = cap + (s0 - cap) * math.exp(-ka * t)
            expect = dict(zero, soil_storage=s, infiltrated_depth=s - s0,
                          depth=rate * t - (s - s0))
        else:
            if abs(t - step * dt) > 1.0e-9 * max(t, dt):
                sys.exit(f"FAIL: {f.name}: time {t!r} is not {step} steps of {dt!r} s")
            while done < step:
                s_n = cap + (s_n - cap) * math.exp(-ka * dt)
                s_n, g_n, out = two_stores(s_n, g_n, kp, kb, dt)
                back += (1.0 - deep) * out
                lost += deep * out
                done += 1
            inf = (s_n - s0) + g_n + back + lost
            expect = {"soil_storage": s_n, "lower_storage": g_n, "soil_returned_depth": back,
                      "deep_loss_depth": lost, "infiltrated_depth": inf,
                      "depth": h0 - inf + back, "discharge_x": 0.0, "discharge_y": 0.0}
            s_e = cap * ka / (ka + kp)
            s_c = s_e + (s0 - s_e) * math.exp(-(ka + kp) * t)
        grow = max(step, 1)
        for (i, j), v in cells.items():
            bad = [n for n in names if not math.isfinite(v[ix[n]])]
            if bad:
                if len(errors) < 20:
                    errors.append(f"{f.name} ({i}, {j}): {', '.join(bad)} not finite")
                continue
            if a.split:
                together = max(together, abs(v[ix["soil_storage"]] - s_c))
            for n, x in expect.items():
                tol = a.tol_eps * eps * (abs(x) + scale) * grow
                err = abs(v[ix[n]] - x)
                worst = max(worst, err / tol)
                if not err <= tol and len(errors) < 20:
                    errors.append(f"{f.name} t={t:.6g} ({i}, {j}): {n} {v[ix[n]]!r}, "
                                  f"expected {x!r} (tol {tol:.3g})")
    if a.split:
        mm = together / MM
        print(f"largest difference from the two acting together: {mm:.6g} mm")
        if a.together_max is not None and not mm <= a.together_max:
            errors.append(f"difference from the two acting together {mm:.6g} mm, above "
                          f"{a.together_max!r}")
        if a.together_min is not None and not mm >= a.together_min:
            errors.append(f"difference from the two acting together {mm:.6g} mm, below "
                          f"{a.together_min!r}")
    if errors:
        for e in errors:
            print("FAIL:", e)
        sys.exit(1)
    print(f"PASS: {len(found)} plotfiles, worst error {worst:.3g} of the tolerance")


if __name__ == "__main__":
    main()
