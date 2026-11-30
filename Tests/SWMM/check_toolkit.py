#!/usr/bin/env python3
"""Check results.txt of swmm_toolkit_check (Tests/SWMM, README.md).

    check_toolkit.py [--rtol R]

The network of pipe_api.inp and pipe_inflows.inp: junction J1 (invert
10 m) drains through the circular conduit C1 (D = 0.3 m, L = 100 m,
Manning n = 0.013) to the free outfall O1 (invert 9 m), with kinematic-wave
routing, 5 s routing steps and one hour of simulation. J1 receives Q
(results.txt): 0.2 m3/s in pipe_inflows.inp, 0.1 m3/s in
pipe_inflows_near_full.inp, both more than C1 can carry.

1. Version, units and steps. SWMM 5.2.4 (swmm_getVersion = 52004). Both
   runs report CMS (swmm_CMS = 3) and a routing step of 5 s. All 720 steps
   are recorded, the last ending at 3600 s (swmm_step returns an elapsed
   time of 0 for it, so swmm_toolkit_check counts the steps).

2. The toolkit inflow. In the run "api" Q is set before every step with
   swmm_setValue(swmm_NODE_LATFLOW); in the run "inflows" it is a constant
   baseline in [INFLOWS]. (The toolkit inflow stays set until set again,
   so setting it once after swmm_start gives the same run; the test does
   not tell the two apart.) Both runs must give the same time, conduit flow,
   node overflow and node inflow at every step, to the bit, and the node
   inflow must be Q from the first step on. The two paths convert Q to
   ft3/s differently: the toolkit as Q / QCF (swmm5.c, setNodeLatFlow),
   [INFLOWS] as Q * (1 / QCF) (inflow.c). Those round to the same double
   for some Q only (0.2 and 0.1 among them; not 0.07), and a difference of
   one ulp grows to 0.3 % in the flow of C1. The check first requires the
   two to be equal, so a Q that breaks this fails with that reason.

3. The full-pipe flow. SWMM computes in feet and converts flows to CMS with
   its own factor (swmm5.c, Qcf):

       S      = dz / sqrt(L^2 - dz^2)                     (link.c, conduit_getSlope)
       Q_full = (PHI / n) A R^(2/3) S^(1/2) * QCF         (link.c, xsect.c)
       A      = PI D^2 / 4,  R = D / 4,  D in feet = D_m / 0.3048
       PHI    = 1.486,  QCF = 0.02832 m3/s per ft3/s,  PI = 3.141592654

   Q_full must match swmm_getValue(swmm_LINK_FULLFLOW) to R (default 1e-12)
   and the number 0.0967192447765544 m3/s worked out from it (SWMM gives
   0.0967192447765545). The SI form (1/n) A R^(2/3) S^(1/2), lengths in m
   and pi exact, is 1.66e-4 lower: PHI = 1.486 and 1/0.3048^(1/3) =
   1.485918 differ by 5.5e-5 relative, QCF and 0.3048^3 = 0.028316847 by 1.11e-4, and SWMM's PI and
   pi by 1.3e-10. That gap is checked to 1e-8, so a change of SWMM's
   constants fails the test even if the script's constants follow it.

4. Steady state, at the last step, to R. Kinematic-wave routing
   (kinwave.c, SWMM 5.2.4) books Q - Q_full as overflow of J1 whenever
   Q > Q_full. What C1 carries depends on Q:
     Q < Q_full:                 flow Q, no overflow;
     Q_full < Q < 1.134 Q_full:  flow (1 - WX) Q_full + WX Q, WX = 0.6,
                                 more than Q_full: kinwave_execute builds
                                 its equation with the inflow before it caps
                                 it at Q_full. Flow plus overflow then
                                 exceeds Q by WX (Q - Q_full): SWMM makes
                                 water. Q = 0.1 m3/s (1.034 Q_full) pins it;
     Q > 1.134 Q_full:           flow Q_full (no root below the full area).
   The script takes Q < 0.99 Q_full, Q_full < Q < 1.1 Q_full or
   Q > 1.2 Q_full, and stops for a Q nearer a boundary.
"""
import argparse
import math
import sys

D, N_MANNING, LENGTH, DZ = 0.3, 0.013, 100.0, 1.0   # pipe_*.inp
PHI, M_PER_FT, QCF = 1.486, 0.3048, 0.02832          # SWMM consts.h, swmm5.c
PI_SWMM = 3.141592654                                # SWMM consts.h
Q_FULL_PINNED = 0.0967192447765544                   # m3/s, from the formula above
SI_GAP = 1.6616e-4                                   # Q_full / Q_SI - 1
SWMM_VERSION = 52004                                 # Submodules/SWMM, v5.2.4
WX = 0.6                                             # SWMM kinwave.c, distance weighting
STEPS = 720
ROUTE_STEP = 5.0


def read(path):
    values, steps = {}, []
    with open(path) as f:
        for line in f:
            w = line.split()
            if not w or w[0].startswith("#"):
                continue
            if w[0] == "step":
                steps.append([float(x) for x in w[2:]])
            else:
                values[w[0]] = float(w[1])
    return values, steps


def close(a, b, rtol):
    return abs(a - b) <= rtol * abs(b)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--rtol", type=float, default=1e-12)
    rtol = p.parse_args().rtol
    v, steps = read("results.txt")
    q = v["q"]
    errors = []

    # 1. Version, units and steps.
    if v.get("swmm_version") != SWMM_VERSION:
        errors.append(f"SWMM version {v.get('swmm_version')}, not {SWMM_VERSION}")
    for run in ("api", "inflows"):
        if v[f"{run}_flow_units"] != 3:
            errors.append(f"{run}: flow units {v[run + '_flow_units']:g}, not CMS (3)")
        if v[f"{run}_route_step"] != ROUTE_STEP:
            errors.append(f"{run}: routing step {v[run + '_route_step']:g} s, not {ROUTE_STEP:g}")
    if len(steps) != STEPS:
        errors.append(f"{len(steps)} steps, not {STEPS}")

    # 2. The toolkit inflow against [INFLOWS], to the bit.
    if q / QCF != q * (1 / QCF):
        errors.append(f"Q = {q!r}: Q / QCF and Q * (1 / QCF) differ, so the toolkit and "
                      "[INFLOWS] inflows are not the same double; choose another Q")
    names = ("time", "flow", "overflow", "inflow")
    for i, s in enumerate(steps, start=1):
        for k, name in enumerate(names):
            if s[2 * k] != s[2 * k + 1]:
                errors.append(f"step {i}: {name} {s[2 * k]!r} (api) != {s[2 * k + 1]!r} (inflows)")
        if s[6] != q:
            errors.append(f"step {i}: inflow of J1 {s[6]!r}, not Q = {q!r}")
        if not close(s[0], ROUTE_STEP * i, 1e-12):
            errors.append(f"step {i}: time {s[0]!r}, not {ROUTE_STEP * i:g} s")
    if len(errors) > 10:
        errors = errors[:10] + [f"... and {len(errors) - 10} more"]

    # 3. The full-pipe flow.
    slope = DZ / math.sqrt(LENGTH**2 - DZ**2)
    d_ft = D / M_PER_FT
    q_full = PHI / N_MANNING * (PI_SWMM * d_ft**2 / 4) * (d_ft / 4) ** (2 / 3) \
        * math.sqrt(slope) * QCF
    q_si = 1 / N_MANNING * (math.pi * D**2 / 4) * (D / 4) ** (2 / 3) * math.sqrt(slope)
    for run in ("api", "inflows"):
        if not close(v[f"{run}_slope"], slope, rtol):
            errors.append(f"{run}: slope {v[run + '_slope']!r}, not {slope!r}")
        if not close(v[f"{run}_full_flow"], q_full, rtol):
            errors.append(f"{run}: full flow {v[run + '_full_flow']!r}, not {q_full!r}")
    if not close(q_full, Q_FULL_PINNED, 1e-14):
        errors.append(f"closed form {q_full!r} is not the pinned {Q_FULL_PINNED!r}")
    if abs(v["api_full_flow"] / q_si - 1 - SI_GAP) > 1e-8:
        errors.append(f"full flow / SI form - 1 = {v['api_full_flow'] / q_si - 1:.6e}, "
                      f"not {SI_GAP:g}")

    # 4. Steady state at the last step.
    if q < 0.99 * q_full:
        regime, flow, overflow = "below full", q, 0.0
    elif q_full < q < 1.1 * q_full:
        regime, flow, overflow = "near full", (1 - WX) * q_full + WX * q, q - q_full
    elif q > 1.2 * q_full:
        regime, flow, overflow = "above full", q_full, q - q_full
    else:
        print(f"check_toolkit.py: Q = {q:g} is {q / q_full:.4f} Q_full, too near a "
              "boundary of the cases of item 4")
        return 1
    if steps:
        last = steps[-1]
        if not close(last[2], flow, rtol):
            errors.append(f"last step ({regime}): flow in C1 {last[2]!r}, not {flow!r}")
        if not math.isclose(last[4], overflow, rel_tol=rtol, abs_tol=0.0):
            errors.append(f"last step ({regime}): overflow of J1 {last[4]!r}, not {overflow!r}")

    print(f"Q = {q:g} m3/s = {q / q_full:.4f} Q_full, S = {slope:.15g}")
    print(f"Q_full: SWMM {v['api_full_flow']:.15g}, closed form {q_full:.15g}, "
          f"SI form {q_si:.15g} ({q_full / q_si - 1:.3e} above)")
    print(f"SWMM flow routing continuity error: api {v['api_flow_err']:g} %, "
          f"inflows {v['inflows_flow_err']:g} %")
    if errors:
        print("FAIL:\n  " + "\n  ".join(errors))
        return 1
    if steps:
        made = steps[-1][2] + steps[-1][4] - q
        print(f"Last step ({regime}): flow {steps[-1][2]:.15g}, overflow {steps[-1][4]:.15g}, "
              f"flow + overflow - Q = {made:.3e} m3/s")
    print(f"OK: {len(steps)} steps identical, full flow and steady state to {rtol:g}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
