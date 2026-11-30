#!/usr/bin/env python3
"""Check FLUME runs with the drainage network (flume.sewer.*, EPA SWMM 5.2).

    check_sewer.py surcharge [--windows T0 T1 ...] [--rtol R]   (then balance)
    check_sewer.py balance [--expect-lost | --no-lost] [--all-coupled] [--restarted]
                           [--variable-step]
    check_sewer.py head --rest ETA | --orifice C D [--flood] | --drain
    check_sewer.py head-restart REFERENCE
    check_sewer.py first-step H NODES_FILE [--cfl C] [--gravity G]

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

head (flume.sewer.exchange = head; Tests/Sewer/inputs_head_*): the volumes
the run prints against the water balance (taken, given, returned; nothing
given ahead, held below 0 or left owed; no overflow lost), the volume
returned plus the volume not added to the node cells equal to the net volume
out of the outfalls (with --flood, more than it by over 1 m3, the overflow
of J1), and the sum of q dt of the log
sewer_exchange.txt equal to that net volume (to 1e-9 of the volumes, or 64
float epsilons in single precision).
  * --rest ETA: every level and head of the log within 5e-4 m of ETA, and
    at most 0.05 m3 taken by the inlets or moved through the outfalls.
  * --orifice C D: the flow of J1T follows C A sqrt(2 g dH), A = pi D^2/4,
    g of SWMM (32.2 ft/s2), dH the head of J1 less the level of J1T's cell,
    to 1 % over the steps where dH > 0.6 D (above SWMM's switch to its weir
    law); more than 10 m3 out of J1T; and the inlet takes nothing once the
    head of J1 stays 0.01 m above the inlet cell, after one SWMM step more.

  * --drain: more than 1 m3 into the network through the outfalls.
  * --inlet none | no-node (Tests/Sewer/inputs_head_no_inlet): no inlet
    couples the network, so nothing is taken into it and the inlet check
    of --orifice is left out; with none nothing drains (`drained` 0), with
    no-node an inlet with no node drains more than 1 m3 of its cell.

head-restart REFERENCE: a run restarted from a checkpoint of the run in
REFERENCE prints the same taken, given, returned and net outfall volumes to
the digits printed; the log is then kept as water_balance_restarted.txt.

first-step H NODES_FILE: a run of one step from still water H deep on a flat
bed with flume.sewer.exchange = head and no overflow or rain: the length of
the step, the time of plt00001, against the largest dt with
dt (R0 + S sqrt(r dt)) <= cfl, R0 = sqrt(g H) (1/dx + 1/dy),
S = sqrt(g) (1/dx + 1/dy), r the largest |sum of q| over the nodes of a cell
(NODES_FILE gives their cells; q from the first line of sewer_exchange.txt)
over the cell area: the outfall flows of a cell bound the step as one rate.
The root y = sqrt(dt) of the cubic is found by bisection; to 1e-12 (1e-5 in
single precision).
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


def state_epsilon(path="water_balance.txt"):
    """The machine epsilon of the state, from the '# epsilon' header line."""
    for line in Path(path).read_text().splitlines():
        if line.startswith("# epsilon "):
            return float(line.split()[2])
    fail(f"{path} has no '# epsilon' line")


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


G_SWMM = 32.2 * 0.3048  # SWMM's GRAVITY, 32.2 ft/s2 (consts.h), in m/s2
HEAD_LINE = re.compile(r"FLUME: drainage network by head: " + NUM + r" m3 net out of the outfalls"
                       r".*? plus " + NUM + r" m3 not added to the node cells")


def read_exchange(path="sewer_exchange.txt"):
    """The columns of sewer_exchange.txt, by name."""
    names, rows = None, []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith("# time"):
            names = line[2:].split()
        elif line and not line.startswith("#"):
            rows.append([float(x) for x in line.split()])
    if names is None or not rows or any(len(r) != len(names) for r in rows):
        fail(f"{path} has no header line '# time ...' or a line of another length")
    return {n: [r[k] for r in rows] for k, n in enumerate(names)}


def head(args):
    out = Path("run.out").read_text(encoding="utf-8", errors="replace")
    found = SUMMARY.findall(out)
    by_head = HEAD_LINE.findall(out)
    if len(found) != 1 or len(by_head) != 1:
        fail("run.out does not hold one network summary and one line 'by head'")
    taken, given, held, ahead, returned, owed, lost, last_dt, _, last_over = map(float, found[0])
    net, waiting = map(float, by_head[0])
    b = read_balance()
    # A run with no inlet has no column `drained`: it drains nothing.
    if args.inlet == "none" and "drained" not in b:
        drained = [0.0] * len(b["time"])
    else:
        drained = b["drained"]
    ret = b["sewer_return"]
    scale = max(abs(taken), abs(returned), 1.0)
    # In single precision a node cell gains its depth in float: what one write
    # cannot add (under one ulp of the depth) waits in the cell's carry, so the
    # volumes agree to a few float epsilons, not to 1e-9.
    rtol = max(1e-9, 64.0 * state_epsilon())

    def close(x, y, what, tol=rtol):
        if not (abs(x - y) <= tol * scale):
            fail(f"{what}: {x} and {y} differ")

    close(ret[-1], returned, "sewer_return of water_balance.txt and the volume returned")
    if args.inlet == "node":
        close(drained[-1], taken, "drained of water_balance.txt and the volume taken")
    else:
        # No inlet couples the network: nothing is taken into it. With
        # no-node the inlet still drains its cell, and the water leaves.
        if taken != 0.0:
            fail(f"{taken} m3 taken by the coupled inlets; no inlet names a node")
        if args.inlet == "none" and drained[-1] != 0.0:
            fail(f"drained is {drained[-1]} m3 with no inlet")
        if args.inlet == "no-node" and not (drained[-1] > 1.0):
            fail(f"drained is {drained[-1]} m3: the inlet that names no node must drain its cell")
    if not (held >= -1e-9 * scale and ahead <= 1e-9 * scale and owed == 0.0):
        fail(f"given ahead {ahead}, not yet given {held}, not yet returned {owed} m3")
    if lost != 0.0:
        fail(f"{lost} m3 overflows at nodes not on the surface")
    if args.flood:
        # J1 also overflows onto the cell it shares with J1T.
        if not (returned + waiting - net > 1.0):
            fail(f"J1 returns {returned - net} m3 by overflow; it must overflow")
    else:
        if last_over != 0.0:
            fail("a node overflows: the head tests keep every junction below its rim + SurDepth")
        # No junction overflows: all that returns comes out of the outfalls,
        # less what waits to be added to (below 0: taken from) the node cells.
        close(returned + waiting, net,
              "the volume returned plus the volume waiting and the net volume out of the outfalls")
    x = read_exchange()
    t = x["time"]
    qs = [k for k in x if k.startswith("q_")]
    total = 0.0
    for k in range(len(t)):
        dt = (t[k + 1] - t[k]) if k + 1 < len(t) else last_dt
        for q in qs:
            total += x[q][k] * dt
    close(total, net, "the rates of sewer_exchange.txt over the steps and the net volume")
    print(f"taken {taken}, returned {returned} m3 ({net} out of the outfalls); log sums to {total!r}")
    levels = [k for k in x if k.startswith("level_") or k.startswith("inlet")]
    heads = [k for k in x if k.startswith("head_")]
    if args.rest is not None:
        # Lake at rest over a full network: every level and head stays at
        # the lake, and almost nothing moves through the network.
        dev = max(abs(v - args.rest) for k in levels + heads for v in x[k])
        print(f"largest departure of a level or head from {args.rest} m: {dev:.3e} m")
        if not (dev <= 5e-4):
            fail(f"a level or head departs {dev} m from the lake at rest (5e-4 m allowed)")
        if not (abs(taken) <= 0.05 and abs(net) <= 0.05):
            fail(f"{taken} m3 taken and {net} m3 out of the outfalls: the lake is not at rest")
        print("PASS: lake at rest over a full network")
        return
    if args.drain:
        # A lake that drains into the network through J1T: the cells give it
        # what they hold, and the volumes above (returned plus waiting equal
        # to the net) hold with the draws a cell could not meet.
        if not (net < -1.0):
            fail(f"{net} m3 out of the outfalls: the lake must drain into the network")
        print("PASS: a lake drains into the network through the outfall J1T")
        return
    # The manhole ORIFICE (Qcoeff C, CIRCULAR D) from J1 to the rim outfall
    # J1T: the flow onto the cell over a step is C A sqrt(2 g dH), dH the
    # head of J1 at the end of the step less the stage of J1T (the level of
    # its cell at the start), once dH is clear of the orifice's own height.
    c, d = args.orifice
    area = math.pi * d * d / 4.0
    worst, n = 0.0, 0
    for k in range(len(t) - 1):
        dh = x["head_J1"][k + 1] - x["level_J1T"][k]
        if dh > d * 0.6:
            want = c * area * math.sqrt(2.0 * G_SWMM * dh)
            worst = max(worst, abs(x["q_J1T"][k] - want) / want)
            n += 1
    print(f"{n} steps with dH above {0.6 * d} m: the orifice law holds within {worst:.3e}")
    if not (n >= 100 and worst <= 0.01):
        fail(f"the flow of J1T departs {worst} from C A sqrt(2 g dH) ({n} steps)")
    if not (net > 10.0):
        fail(f"only {net} m3 left the network onto the surface")
    if args.inlet != "node":
        print(f"PASS: exchange by head through the manhole orifice and the outfall stage, "
              f"no inlet into the network (drained {drained[-1]} m3)")
        return
    # The inlet drains into J1 while J1 is below the level of its cell, and
    # takes nothing once the head of J1 stays above it. The limit is the
    # head at the start of a step, so the margin keeps a cell that rises
    # within a step below it.
    inlet = next((k for k in x if k.startswith("inlet")), None)
    if inlet is None:
        fail("sewer_exchange.txt has no inlet column: give --inlet none or no-node")
    above = [x["head_J1"][k] > x[inlet][k] + 0.01 for k in range(len(t))]
    if all(above) or not above[-1]:
        fail("the head of J1 never stays above the level of the inlet cell")
    k0 = max(k for k in range(len(t)) if not above[k]) + 1
    t0 = t[k0] + 1.0  # the SWMM step after it, as the limit is set
    i0 = next(i for i, ti in enumerate(b["time"]) if ti >= t0)
    after = drained[-1] - drained[i0]
    print(f"the head of J1 stays above the inlet cell from {t[k0]} s; the inlet takes "
          f"{drained[i0]} m3 before {b['time'][i0]} s and {after!r} m3 after")
    if not (drained[i0] > 1.0 and abs(after) <= 1e-12 * scale):
        fail(f"the inlet takes {after} m3 while the head of J1 is above its cell")
    print("PASS: exchange by head through the manhole orifice and the outfall stage")


def head_restart(args):
    """A run restarted in a directory of its own against the run it was
    continued from (directory REFERENCE): the volumes taken, given and
    returned, and the net volume out of the outfalls, which the checkpoint
    carries, are those of the run that did not stop, to the digits printed."""
    def volumes(path):
        out = Path(path).read_text(encoding="utf-8", errors="replace")
        found, by_head = SUMMARY.findall(out), HEAD_LINE.findall(out)
        if len(found) != 1 or len(by_head) != 1:
            fail(f"{path} does not hold one network summary and one line 'by head'")
        f = found[0]
        return {"taken": f[0], "given": f[1], "returned": f[4], "net out of the outfalls": by_head[0][0],
                "not added to the node cells": by_head[0][1]}
    mine, ref = volumes("run.out"), volumes(Path(args.reference) / "run.out")
    for k in mine:
        print(f"{k}: {mine[k]} m3 (the run that did not stop: {ref[k]} m3)")
        if mine[k] != ref[k]:
            fail(f"the restarted run prints {mine[k]} m3 {k}, the run that did not stop {ref[k]}")
    print("PASS: the restarted run prints the volumes of the run that did not stop")
    finish(argparse.Namespace(restarted=True))


def finish(args):
    if args.restarted:
        # The log of a run restarted in a directory of its own starts at the
        # checkpoint; Tests/run_case.py checks only logs from step 0, and
        # sewer_restart_np1_np3 checks the log across a restart.
        Path("water_balance.txt").rename("water_balance_restarted.txt")


def first_step(args):
    lines = Path("plt00001/Header").read_text(encoding="utf-8").splitlines()
    nvar = int(lines[1])
    k = 2 + nvar + 1  # the time, after the version, the count, names, dim
    t = float(lines[k])
    hi = [float(x) for x in lines[k + 3].split()]
    lo = [float(x) for x in lines[k + 2].split()]
    box = re.findall(r"-?\d+", lines[k + 5])
    n = [int(box[3]) - int(box[0]) + 1, int(box[4]) - int(box[1]) + 1]
    dx, dy = (hi[0] - lo[0]) / n[0], (hi[1] - lo[1]) / n[1]
    x = read_exchange()
    cells = {}
    for line in Path(args.nodes_file).read_text(encoding="utf-8").splitlines():
        w = line.split("#")[0].split()
        if not w:
            continue
        c = (int((float(w[1]) - lo[0]) // dx), int((float(w[2]) - lo[1]) // dy))
        cells[c] = cells.get(c, 0.0) + x["q_" + w[0]][0]
    r = max(abs(q) for q in cells.values()) / (dx * dy)
    if not r > 0.0:
        fail("no outfall flow at the first step: the check needs one")
    inv = 1.0 / dx + 1.0 / dy
    s_ = math.sqrt(args.gravity) * inv
    r0 = math.sqrt(args.gravity * args.h) * inv
    f = lambda y: s_ * math.sqrt(r) * y ** 3 + r0 * y ** 2 - args.cfl  # noqa: E731
    a, b = 0.0, 1.0
    while f(b) < 0.0:
        b *= 2.0
    for _ in range(200):
        m = 0.5 * (a + b)
        a, b = (m, b) if f(m) < 0.0 else (a, m)
    dt = (0.5 * (a + b)) ** 2
    plain = (args.cfl / r0)
    rtol = 1e-12 if state_epsilon() < 1e-10 else 1e-5
    print(f"step {t!r} s; closed form {dt!r} s with r = {r!r} m/s ({plain!r} s without it)")
    if abs(t - dt) > rtol * dt:
        fail(f"the first step is {t!r} s, and the closed form with the outfall flows {dt!r} s")
    print("PASS: the outfall flows of a cell bound the first step")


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
    s = sub.add_parser("head")
    g = s.add_mutually_exclusive_group(required=True)
    g.add_argument("--rest", type=float, metavar="ETA")
    g.add_argument("--orifice", type=float, nargs=2, metavar=("C", "D"))
    g.add_argument("--drain", action="store_true")
    s.add_argument("--flood", action="store_true")
    s.add_argument("--inlet", choices=["node", "none", "no-node"], default="node")
    s = sub.add_parser("head-restart")
    s.add_argument("reference")
    s = sub.add_parser("first-step")
    s.add_argument("h", type=float)
    s.add_argument("nodes_file")
    s.add_argument("--cfl", type=float, default=0.5)
    s.add_argument("--gravity", type=float, default=9.81)
    args = ap.parse_args()
    {"surcharge": surcharge, "balance": balance, "head": head,
     "head-restart": head_restart, "first-step": first_step}[args.mode](args)


if __name__ == "__main__":
    main()
