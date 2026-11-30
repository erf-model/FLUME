#!/usr/bin/env python3
"""Check FLUME runs with the drainage network (flume.sewer.*, EPA SWMM 5.2).

    check_sewer.py surcharge [--windows T0 T1 ...] [--rtol R]   (then balance)
    check_sewer.py balance [--expect-lost | --no-lost] [--all-coupled] [--restarted]
                           [--variable-step]

Run in the directory of the run: it reads water_balance.txt, run.out (what
the run printed, kept by Tests/run_case.py) and the SWMM report sewer.rpt.
The routing step dT of the networks is 5 s (pipe.inp, tree.inp).

surcharge (Tests/Sewer/inputs_surcharge): a closed basin, one inlet into
junction J1, whose pipe C1 carries at most its full-pipe flow Q_full, the
rest returned to the surface. Per SWMM step k, the surface loses the volume
C_k its inlet takes and gains the overflow (I_k - Q_full) dT, where I_k dT =
C_(k-1) is the water taken in the step before (the inflow reaches SWMM one
step late). So the basin loses

    -dV/dt = Q_full + dT dc/dt,

c the rate the inlet takes water at (dc/dt from the column `drained`: the
change of its mean rate between the two halves of each window). The check
requires this to rtol of Q_full (the run is within 1.3e-6; without the
second term it is 7.8e-4 apart, as an inflow two steps late would be).
Q_full comes from Manning's formula with SWMM's own constants
(Tests/SWMM/check_toolkit.py):

    Q_full = (PHI / n) A R^(2/3) S^(1/2) * QCF,  PHI = 1.486, QCF = 0.02832,
    A = PI D^2 / 4, R = D / 4 (D in ft), S = dz / sqrt(L^2 - dz^2),

for C1: D = 0.3 m, L = 100 m, n = 0.013, dz = 1 m: 0.0967192447765544 m3/s,
the number Tests/SWMM pins. The inflow of J1
must stay above 1.134 Q_full, out of the band where SWMM's kinematic wave
carries more than Q_full (Tests/SWMM/README.md).

balance: the volumes the run prints at the end (run.out) against the water
balance and the SWMM report:

  * `sewer_return` of water_balance.txt is the volume returned, to the 10
    digits the run prints;
  * `drained` holds the volume the coupled inlets took (equal to it with
    --all-coupled; above it when an inlet has no node);
  * the volume not yet given is not below 0 (SWMM is never given more
    than the inlets took) and about what they take in one routing step;
  * the volume given to SWMM, less half the last step's inflow (SWMM's
    report adds each step's flows half at its end and half at the start of
    the next, so the last step counts half), is SWMM's External Inflow;
  * the volume returned plus the overflow of the nodes not on the surface,
    less half of the last step's overflow, is SWMM's Flooding Loss.

With --variable-step (SWMM's step varies) the two report checks are left
out: the report books each step's flows over halves of the steps around it,
so its totals are not the volumes above. With --restarted (a run restarted in a directory of its own) the log, which
starts at the checkpoint, is kept as water_balance_restarted.txt after the
checks. The last step's length is printed by the run. The report gives volumes to 1 m3 (0.001 x 10^6 ltr), converted from m3
with SWMM's constants (0.02832 m3/s per ft3/s, 2.4466 10^6 ltr/day per
ft3/s), so these two hold to 0.5 m3 plus 1e-9 of the volume.
"""

import argparse
import math
import re
import sys
from pathlib import Path

DT = 5.0
PHI, M_PER_FT, QCF, PI_SWMM = 1.486, 0.3048, 0.02832, 3.141592654
MLD_PER_CFS, SEC_PER_DAY = 2.4466, 86400.0


def q_full(d, length, n, drop):
    """Manning's full-pipe flow of a circular pipe, as SWMM computes it, m3/s."""
    d_ft = d / M_PER_FT
    s = drop / math.sqrt(length**2 - drop**2)  # link.c, conduit_getSlope
    return PHI / n * (PI_SWMM * d_ft**2 / 4) * (d_ft / 4) ** (2 / 3) * math.sqrt(s) * QCF


def read_balance(path="water_balance.txt"):
    """The columns of the water-balance log, by name."""
    names = None
    rows = []
    for line in Path(path).read_text().splitlines():
        if line.startswith("#"):
            words = line.lstrip("#").split()
            if words[:2] == ["step", "time"]:
                names = words
            continue
        if line.strip():
            rows.append([float(v) for v in line.split()])
    if not rows:
        fail(f"{path} holds no line")
    if names is None or len(names) != len(rows[0]):
        fail(f"{path} has no line of column names ('# step time ...') that fits its rows")
    return {k: [r[i] for r in rows] for i, k in enumerate(names)}


def nearest(t, x):
    return min(range(len(t)), key=lambda i: abs(t[i] - x))


def fail(msg):
    sys.exit("FAIL: " + msg)


def surcharge(args):
    b = read_balance()
    for k in ("time", "stored", "drained", "sewer_return"):
        if k not in b:
            fail(f"water_balance.txt has no column {k}")
    t, stored, drained, ret = b["time"], b["stored"], b["drained"], b["sewer_return"]
    qf = q_full(0.3, 100.0, 0.013, 1.0)
    if abs(qf / 0.0967192447765544 - 1) > 1e-14:
        fail(f"Q_full {qf!r} is not the 0.0967192447765544 m3/s of Tests/SWMM")
    print(f"Q_full of C1 = {qf!r} m3/s")
    w = args.windows
    if len(w) < 2:
        fail("--windows needs two times or more")
    worst = 0.0
    for a, z in zip(w[:-1], w[1:]):
        i, j = nearest(t, a), nearest(t, z)
        k = nearest(t, 0.5 * (t[i] + t[j]))
        if not (t[j] - t[i] > 50.0 and i < k < j):
            fail(f"the window {a} to {z} s holds too few lines of water_balance.txt")
        loss = -(stored[j] - stored[i]) / (t[j] - t[i])
        # The rate the inlet takes water at over each half of the window,
        # and its change (c is nearly linear in t over a window).
        c1 = (drained[k] - drained[i]) / (t[k] - t[i])
        c2 = (drained[j] - drained[k]) / (t[j] - t[k])
        dcdt = (c2 - c1) / (0.5 * (t[j] - t[i]))
        c = (drained[j] - drained[i]) / (t[j] - t[i])
        r = (ret[j] - ret[i]) / (t[j] - t[i])
        pred = qf + DT * dcdt
        rel = (loss - pred) / qf
        worst = max(worst, abs(rel))
        print(f"{t[i]:8.2f} to {t[j]:8.2f} s: loss {loss!r}, Q_full + dT dc/dt {pred!r}, "
              f"apart {rel:.3e} of Q_full; taken {c:.6g}, returned {r:.6g} m3/s")
        # The inflow of J1 is what the inlet takes, one step late.
        if not (c > 1.134 * qf * 1.05):
            fail(f"the inflow of J1, {c} m3/s, is not above 1.134 Q_full with a margin")
        if not (r > 0.0):
            fail("no water returns to the surface in this window")
        if not (abs(rel) <= args.rtol):
            fail(f"the basin loses {loss} m3/s, {rel:.3e} of Q_full from Q_full + dT dc/dt "
                 f"= {pred} (rtol {args.rtol})")
    print(f"PASS: the basin loses Q_full + dT dc/dt within {worst:.3e} of Q_full")
    balance(argparse.Namespace(expect_lost=False, no_lost=True, all_coupled=True, restarted=False,
                               variable_step=False))


NUM = r"(-?[0-9.]+(?:e[-+]?[0-9]+)?)"
SUMMARY = re.compile(
    r"FLUME: drainage network: " + NUM + r" m3 taken by the coupled inlets, " + NUM
    + r" m3 given to SWMM, " + NUM + r" m3 not yet given \(at most " + NUM
    + r" m3 given ahead of the inlets at a node\); " + NUM
    + r" m3 returned to the surface, " + NUM + r" m3 of the last SWMM step not yet returned; "
    + NUM + r" m3 overflowed at nodes not in flume\.sewer\.nodes_file .*?last SWMM step: " + NUM
    + r" s, inflow " + NUM + r" m3/s, overflow " + NUM + r" m3/s")


def report_volume(text, label):
    m = re.search(re.escape(label) + r" \.+\s+" + NUM + r"\s+" + NUM, text)
    if not m:
        fail(f"sewer.rpt has no line '{label}'")
    return float(m.group(2)) * 1000.0  # 10^6 ltr to m3


def balance(args):
    out = Path("run.out").read_text(encoding="utf-8", errors="replace")
    found = SUMMARY.findall(out)
    if len(found) != 1:
        fail(f"run.out holds {len(found)} network summaries, not 1")
    taken, given, held, ahead, returned, owed, lost, last_dt, last_in, last_over = map(float, found[0])
    print(f"taken {taken}, given {given}, not yet given {held}, returned {returned}, "
          f"not yet returned {owed}, lost {lost}, last step {last_dt} s, last inflow {last_in}, "
          f"last overflow {last_over}")
    b = read_balance()
    drained, ret = b["drained"][-1], b["sewer_return"][-1]

    def close(x, y, what):
        if not (abs(x - y) <= 1e-9 * max(abs(x), abs(y), 1.0)):  # 10 digits printed
            fail(f"{what}: {x} and {y} differ")

    close(ret, returned, "sewer_return of water_balance.txt and the volume returned")
    if args.all_coupled:
        close(drained, taken, "drained of water_balance.txt and the volume taken")
    elif not (drained > taken * (1 + 1e-9)):
        fail(f"drained ({drained}) must be above the volume the coupled inlets took ({taken})")
    # SWMM is never given more than the inlets took; what waits is about the
    # inflow over the routing step DT (SWMM is given what waits over DT; the
    # rate changes little over a step: 1.5 of it allowed).
    if not (held >= -1e-9 * taken and ahead <= 1e-9 * taken):
        fail(f"SWMM was given up to {max(ahead, -held)} m3 more than the inlets of a node took")
    if not (held <= 1.5 * last_in * DT + 1e-9 * taken):
        fail(f"{held} m3 waits to be given, more than the inlets take in a routing step"
             f" (about {last_in * DT} m3)")
    if not (owed == 0.0):
        fail(f"at the end of the run {owed} m3 of the last SWMM step is not returned")
    if not (given > 0.0 and returned > 0.0):
        fail("the network takes or returns no water")
    if args.expect_lost and not (lost > 0.0):
        fail("no water overflows at the nodes not on the surface")
    if args.no_lost and lost != 0.0:
        fail(f"{lost} m3 overflows at nodes not on the surface")

    if args.variable_step:
        # SWMM's report books each step's flows over halves of steps of
        # other lengths: the volumes above are not its totals.
        print("PASS: the network volumes match the water balance (variable step: no report check)")
        finish(args)
        return
    rpt = Path("sewer.rpt").read_text(encoding="utf-8", errors="replace")
    to_report = MLD_PER_CFS / SEC_PER_DAY / QCF * 1000.0  # m3 as SWMM reports them
    for label, ours in (("External Inflow", given - last_in * last_dt / 2),
                        ("Flooding Loss", returned + lost - last_over * last_dt / 2)):
        theirs = report_volume(rpt, label)
        mine = ours * to_report
        print(f"{label}: SWMM {theirs} m3, from the run {mine!r} m3")
        if not (abs(theirs - mine) <= 0.5 + 1e-9 * mine):
            fail(f"{label} of sewer.rpt, {theirs} m3, is not {mine} m3 to the 1 m3 of the report")
    print("PASS: the network volumes match the water balance and the SWMM report")
    finish(args)


def finish(args):
    if args.restarted:
        # The log of a run restarted in a directory of its own starts at the
        # checkpoint; Tests/run_case.py checks only logs from step 0, and
        # sewer_restart_np1_np3 checks the log across a restart.
        Path("water_balance.txt").rename("water_balance_restarted.txt")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="mode", required=True)
    s = sub.add_parser("surcharge")
    s.add_argument("--windows", type=float, nargs="+", default=[600, 900, 1200, 1500, 1790])
    s.add_argument("--rtol", type=float, default=1e-5)
    s = sub.add_parser("balance")
    g = s.add_mutually_exclusive_group()
    g.add_argument("--expect-lost", action="store_true")
    g.add_argument("--no-lost", action="store_true")
    s.add_argument("--all-coupled", action="store_true")
    s.add_argument("--restarted", action="store_true")
    s.add_argument("--variable-step", action="store_true")
    args = ap.parse_args()
    {"surcharge": surcharge, "balance": balance}[args.mode](args)


if __name__ == "__main__":
    main()
