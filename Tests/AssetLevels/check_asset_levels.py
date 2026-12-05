#!/usr/bin/env python3
"""Check asset_levels.txt of a still, level basin against the closed form.

    check_asset_levels.py --h0 H0 --rain FILE --evaporation E --stop T
                          --level NAME=Z [--level NAME=Z ...] [--bed ZB]

Run in the directory of a run of inputs_basin (or a variant): a flat closed
basin at bed ZB (default 0) with still water H0 deep, rain from the
hyetograph FILE (mm/h, held between entries), evaporation E (mm/h, constant)
and no flow. The water stays level, so the surface at every gauge is

    S(t) = ZB + H0 + R(t) - E t,

R the rain depth to t, a straight line between the entries of FILE. The
script finds, for each level Z, from S alone:

- the times S crosses Z (the roots on each straight piece), and so the
  first and last time above, the time above to T and the number of times
  it went above (a start above counts once);
- the highest S, at an entry of FILE or at 0 or T.

asset_levels.txt must hold, per gauge NAME: level Z, bed ZB, the counts
exactly, the times within tol_t, the largest surface no higher than the
highest S and no lower than it less what S changes in the longest step,
and that largest surface and its time exactly the largest of the
surface_elevation column of gauge_<NAME>.txt (logged every step), with
speed 0. tol_t is the largest gap between S and the logged surfaces of all
gauges (the round-off of the run) divided by the slowest rate of S other
than 0 (a level piece holds no crossing), plus
1e-9 s. In double precision it is about 1e-9 s; a crossing put at the end
of its step is wrong by up to the step (seconds here).

    check_asset_levels.py --never NAME [NAME ...]

checks only that each named gauge of asset_levels.txt was never above its
level: count and above_now 0, first and last -1, time above 0 (a thin film
below flume.dry_depth, inputs_film). The film is still, so its largest
surface must be the one at the start, at time 0: a record never started
from the initial state would give the end of the first step.

The evaporation never empties the basin in these runs (checked: S - ZB
stays above 0.01 m), so it is the closed form above.
"""
import argparse
import math
import sys
from pathlib import Path


def fail(msg):
    sys.exit(f"FAIL: {msg}")


def read_table(path):
    rows = []
    for ln in Path(path).read_text().splitlines():
        ln = ln.split("#", 1)[0].strip()
        if ln:
            t, r = ln.split()
            rows.append((float(t), float(r) / 3.6e6))  # mm/h -> m/s
    return rows


def surface_pieces(zb, h0, rain, evap, stop):
    """S(t) as (t0, t1, S0, rate) on each straight piece up to stop."""
    times = sorted({0.0, stop} | {t for t, _ in rain if 0.0 < t < stop})
    pieces = []
    s = zb + h0
    for t0, t1 in zip(times[:-1], times[1:]):
        r = 0.0
        for tt, rr in rain:
            if tt <= t0:
                r = rr
        rate = r - evap
        pieces.append((t0, t1, s, rate))
        s += rate * (t1 - t0)
    return pieces


def S(pieces, t):
    for t0, t1, s0, rate in pieces:
        if t0 <= t <= t1:
            return s0 + rate * (t - t0)
    fail(f"time {t} outside the run")


def closed_form(pieces, z, stop):
    above0 = pieces[0][2] > z
    first = 0.0 if above0 else -1.0
    last = 0.0 if above0 else -1.0
    count = 1 if above0 else 0
    duration = 0.0
    for t0, t1, s0, rate in pieces:
        s1 = s0 + rate * (t1 - t0)
        a0, a1 = s0 > z, s1 > z
        if a0 and a1:
            duration += t1 - t0
        elif a1:
            tc = t0 + (z - s0) / rate
            duration += t1 - tc
            first = tc if first < 0 else first
            count += 1
        elif a0:
            tc = t0 + (s0 - z) / -rate
            duration += tc - t0
            last = tc
        if a1:
            last = t1
    return dict(first=first, last=last, duration=duration, count=count,
                above_now=1 if pieces[-1][2] + pieces[-1][3] * (stop - pieces[-1][0]) > z else 0)


def read_gauge(name):
    t, eta = [], []
    for ln in Path(f"gauge_{name}.txt").read_text().splitlines():
        if ln.startswith("#") or not ln.strip():
            continue
        c = ln.split()
        t.append(float(c[1]))
        eta.append(float(c[3]))
    return t, eta


def check_never(names):
    lines = Path("asset_levels.txt").read_text().splitlines()
    rows = {ln.split()[0]: ln.split() for ln in lines[2:] if ln.strip()}
    for name in names:
        if name not in rows:
            fail(f"asset_levels.txt has no gauge {name}")
        r = rows[name]
        got = (int(r[5]), float(r[6]), float(r[7]), float(r[8]), int(r[9]))
        print(f"{name}: above_now, first, last, time above, times above: {got}")
        if got != (0, -1.0, -1.0, 0.0, 0):
            fail(f"{name}: was above its level {r[4]} m; expected never")
        if float(r[11]) != 0.0:
            fail(f"{name}: largest surface {r[10]} at {r[11]} s; the still film has it at 0 s")
    print("PASS")


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--never":
        return check_never(sys.argv[2:])
    ap = argparse.ArgumentParser()
    ap.add_argument("--h0", type=float, required=True)
    ap.add_argument("--rain", required=True)
    ap.add_argument("--evaporation", type=float, required=True)
    ap.add_argument("--stop", type=float, required=True)
    ap.add_argument("--bed", type=float, default=0.0)
    ap.add_argument("--level", action="append", required=True)
    a = ap.parse_args()

    evap = a.evaporation / 3.6e6
    pieces = surface_pieces(a.bed, a.h0, read_table(a.rain), evap, a.stop)
    if min(min(p[2], p[2] + p[3] * (p[1] - p[0])) for p in pieces) - a.bed < 0.01:
        fail("the basin comes within 0.01 m of empty: the closed form does not hold")
    peak = max(max(p[2], p[2] + p[3] * (p[1] - p[0])) for p in pieces)
    # A piece where rain and evaporation balance holds no crossing.
    slowest = min(abs(p[3]) for p in pieces if p[3] != 0.0)
    fastest = max(abs(p[3]) for p in pieces)

    lines = Path("asset_levels.txt").read_text().splitlines()
    head = lines[0].split()
    if float(head[8]) != a.stop:
        fail(f"asset_levels.txt is at time {head[8]} s, not {a.stop}")
    rows = {ln.split()[0]: ln.split() for ln in lines[2:] if ln.strip()}
    levels = dict((kv.split("=")[0], float(kv.split("=")[1])) for kv in a.level)
    if set(rows) != set(levels):
        fail(f"asset_levels.txt has gauges {sorted(rows)}, expected {sorted(levels)}")

    # The round-off of the run: the largest gap between S and the surfaces
    # logged at every step, over all gauges.
    gap = 0.0
    longest = 0.0
    logs = {}
    for name in levels:
        t, eta = read_gauge(name)
        logs[name] = (t, eta)
        gap = max(gap, max(abs(e - S(pieces, tt)) for tt, e in zip(t, eta)))
        longest = max(longest, max(t1 - t0 for t0, t1 in zip(t[:-1], t[1:])))
    tol_t = gap / slowest + 1e-9
    print(f"largest gap to the closed form {gap:.3e} m, tol_t {tol_t:.3e} s, longest step "
          f"{longest:.3f} s")

    for name, z in levels.items():
        r = rows[name]
        bed, level, above_now, first, last, duration, count = (
            float(r[3]), float(r[4]), int(r[5]), float(r[6]), float(r[7]), float(r[8]), int(r[9]))
        max_s, max_t, over, max_h, speed = (float(r[10]), float(r[11]), float(r[12]),
                                            float(r[13]), float(r[14]))
        want = closed_form(pieces, z, a.stop)
        print(f"{name}: level {z}: first {first} (closed form {want['first']}), last {last} "
              f"({want['last']}), above {duration} s ({want['duration']}), {count} time(s) "
              f"({want['count']}), highest {max_s} at {max_t} s (peak {peak})")
        if bed != a.bed or not math.isclose(level, z, rel_tol=1e-6, abs_tol=1e-7):
            fail(f"{name}: bed {bed} and level {level}, expected {a.bed} and {z}")
        if count != want["count"] or above_now != want["above_now"]:
            fail(f"{name}: went above {count} time(s), above at the end {above_now}; the closed "
                 f"form gives {want['count']} and {want['above_now']}")
        for key, got in (("first", first), ("last", last), ("duration", duration)):
            if want[key] < 0 and got != -1.0:
                fail(f"{name}: {key} is {got}, but the level is never reached")
            if abs(got - want[key]) > tol_t:
                fail(f"{name}: {key} is {got} s, the closed form {want[key]} s "
                     f"(off by {got - want[key]:.3e}, more than {tol_t:.3e})")
        t, eta = logs[name]
        k = max(range(len(eta)), key=lambda i: (eta[i], -i))
        if max_s != eta[k] or max_t != t[k]:
            fail(f"{name}: highest {max_s} at {max_t} s; the gauge file has {eta[k]} at {t[k]} s")
        if not (peak - fastest * longest - gap <= max_s <= peak + gap):
            fail(f"{name}: highest {max_s}, not within one step of the peak {peak}")
        if not math.isclose(over, max_s - z, rel_tol=0, abs_tol=1e-6 * max(1.0, abs(z))):
            fail(f"{name}: max_over_level {over}, but highest - level is {max_s - z}")
        if not math.isclose(max_h, max_s - a.bed, rel_tol=0, abs_tol=1e-6) or speed != 0.0:
            fail(f"{name}: max_depth {max_h} and speed {speed}; expected {max_s - a.bed} and 0")
    print("PASS")


if __name__ == "__main__":
    main()
