#!/usr/bin/env python3
"""Steady one-dimensional shallow-water solutions of SWASHES (Delestre et al.,
"SWASHES: a compilation of shallow water analytic solutions for hydraulic and
environmental studies", International Journal for Numerical Methods in
Fluids 72 (2013) 269-300, arXiv:1110.0288v7), used by check_swashes.py and
to write the beds and hydrographs of Tests/SWASHES. Python standard library
only.

Every case is a channel along x from 0 to L with a discharge per unit width q
(m2/s) and a depth h (m). Sections of the paper:

  bump_subcritical     3.1.3  L = 25 m, bump 0.2 - 0.05 (x - 10)^2 on 8..12 m,
                              q = 4.42, h(L) = 2, no friction.
  bump_transcritical   3.1.4  the same bump, q = 1.53, h(L) = 0.66 while
                              the outflow is subcritical (it is not).
  bump_shock           3.1.5  the same bump, q = 0.18, h(L) = 0.33.
  long_subcritical     3.2.1  L = 1000 m, q = 2, n = 0.033, Eq. 12.
  long_transcritical   3.2.1  L = 1000 m, q = 2, n = 0.0218, the tanh profile.
  short_shock          3.2.2  L = 100 m, q = 2, n = 0.0328, a shock at 200/3 m.
  short_transcritical  3.2.2  L = 100 m, q = 2, n = 0.0328, the quadratic.
  rain_subcritical     3.3.1  L = 1000 m, q = 1 + 0.001 x, n = 0.033, Eq. 12.

The bump cases give h from the Bernoulli relation (paper Eq. 8) on a known
bed. The MacDonald cases (3.2, 3.3) give h and q and the bed follows from the
steady momentum balance (paper Eq. 11 and the rain form in 3.3),

    dz/dx = (q^2 / (g h^3) - 1) dh/dx - 2 q R / (g h^2) - n^2 q |q| / h^(10/3),

integrated here from z(L) = 0 by Gauss-Legendre quadrature, so that the bed
of each cell centre is exact to round-off (the paper's Remark 1).
"""
import math

G = 9.81  # m/s2, FLUME's default flume.gravity and the paper's value

# 8-point Gauss-Legendre nodes and weights on [-1, 1].
_GL = [
    (-0.9602898564975363, 0.1012285362903763),
    (-0.7966664774136267, 0.2223810344533745),
    (-0.5255324099163290, 0.3137066458778873),
    (-0.1834346424956498, 0.3626837833783620),
    (0.1834346424956498, 0.3626837833783620),
    (0.5255324099163290, 0.3137066458778873),
    (0.7966664774136267, 0.2223810344533745),
    (0.9602898564975363, 0.1012285362903763),
]


def _bisect(f, lo, hi, n=200):
    """The root of f in [lo, hi]; f(lo) and f(hi) have opposite signs."""
    flo = f(lo)
    for _ in range(n):
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        if (fm > 0.0) == (flo > 0.0):
            lo, flo = mid, fm
        else:
            hi = mid
        if hi - lo <= 1e-15 * max(1.0, abs(hi)):
            break
    return 0.5 * (lo + hi)


# --------------------------------------------------------------------------
# Bumps (section 3.1)
# --------------------------------------------------------------------------
BUMP_L = 25.0
BUMP_TOP = 10.0
BUMP_ZM = 0.2


def bump_bed(x):
    return 0.2 - 0.05 * (x - 10.0) ** 2 if 8.0 < x < 12.0 else 0.0


def bernoulli_depth(q, head, z, supercritical):
    """The depth h with q^2 / (2 g h^2) + h + z = head, on the subcritical
    branch (h above the critical depth (q^2/g)^(1/3)) or the supercritical
    one. This is the cubic of the paper, h^3 + (z - head) h^2 + q^2/(2g) = 0.
    At the critical point both branches give the critical depth."""
    hc = (q * q / G) ** (1.0 / 3.0)

    def f(h):
        return q * q / (2.0 * G * h * h) + h + z - head

    if f(hc) >= 0.0:  # the head is at (or, by round-off, below) its least value
        return hc
    if supercritical:
        return _bisect(f, 1e-6 * hc, hc)
    return _bisect(f, hc, head - z + hc)


BUMPS = {
    "bump_subcritical": {"q": 4.42, "h_out": 2.0},
    "bump_transcritical": {"q": 1.53, "h_out": 0.66},
    "bump_shock": {"q": 0.18, "h_out": 0.33},
}


def bump_head_critical(q):
    """The head of a flow that is critical at the top of the bump."""
    hc = (q * q / G) ** (1.0 / 3.0)
    return q * q / (2.0 * G * hc * hc) + hc + BUMP_ZM


def bump_shock_position(q, h_out):
    """x of the jump of section 3.1.5: the supercritical depth h1 of the
    critical head and the subcritical depth h2 of the downstream head meet
    the Rankine-Hugoniot relation q^2 (1/h1 - 1/h2) + g/2 (h1^2 - h2^2) = 0
    (paper Eq. 10). It lies on the lee side of the bump, where the downstream
    head can carry the discharge: z <= e2 - 3/2 h_c, h_c = (q^2/g)^(1/3).
    There h2 = h_c, and the momentum q^2/h + g h^2/2, least at h_c, is larger
    at h1: the relation is above 0. At x = 12 it must be below 0."""
    e1 = bump_head_critical(q)
    e2 = q * q / (2.0 * G * h_out * h_out) + h_out
    hc = (q * q / G) ** (1.0 / 3.0)
    z_lo = e2 - 1.5 * hc
    if not 0.0 < z_lo < BUMP_ZM:
        raise ValueError(f"no jump on the bump for q = {q}, h_out = {h_out}")
    x_lo = BUMP_TOP + math.sqrt((0.2 - z_lo) / 0.05)

    def rh(x):
        z = bump_bed(x)
        h1 = bernoulli_depth(q, e1, z, True)
        h2 = bernoulli_depth(q, e2, z, False)
        return q * q * (1.0 / h1 - 1.0 / h2) + 0.5 * G * (h1 * h1 - h2 * h2)

    if not (rh(x_lo) > 0.0 > rh(12.0)):
        raise ValueError(f"the jump for q = {q}, h_out = {h_out} is not on the bump")
    return _bisect(rh, x_lo, 12.0)


def bump_depth(case, x):
    c = BUMPS[case]
    q, h_out = c["q"], c["h_out"]
    z = bump_bed(x)
    if case == "bump_subcritical":
        return bernoulli_depth(q, q * q / (2.0 * G * h_out * h_out) + h_out, z, False)
    e1 = bump_head_critical(q)
    if x <= BUMP_TOP:
        return bernoulli_depth(q, e1, z, False)
    if case == "bump_transcritical" or x < bump_shock_position(q, h_out):
        return bernoulli_depth(q, e1, z, True)
    return bernoulli_depth(q, q * q / (2.0 * G * h_out * h_out) + h_out, z, False)


# --------------------------------------------------------------------------
# MacDonald profiles (sections 3.2 and 3.3)
# --------------------------------------------------------------------------
HC2 = (4.0 / G) ** (1.0 / 3.0)  # critical depth of q = 2 m2/s
A_SHOCK = (0.674202, 21.7112, 14.492, 1.4305)


def _h_long_sub(x):
    return HC2 * (1.0 + 0.5 * math.exp(-16.0 * (x / 1000.0 - 0.5) ** 2))


def _dh_long_sub(x):
    s = x / 1000.0 - 0.5
    return HC2 * 0.5 * math.exp(-16.0 * s * s) * (-32.0 * s) / 1000.0


def _h_long_trans(x):
    s = x / 1000.0 - 0.5
    if x <= 500.0:
        return HC2 * (1.0 - math.tanh(3.0 * s) / 3.0)
    return HC2 * (1.0 - math.tanh(6.0 * s) / 6.0)


def _dh_long_trans(x):
    s = x / 1000.0 - 0.5
    k = 3.0 if x <= 500.0 else 6.0
    return -HC2 / math.cosh(k * s) ** 2 / 1000.0


def _h_short_shock(x):
    s = x / 100.0 - 2.0 / 3.0
    if x <= 200.0 / 3.0:
        # Paper p. 13: only the first term carries (4/g)^(1/3).
        return HC2 * (4.0 / 3.0 - x / 100.0) - 9.0 * x / 1000.0 * s
    a1, a2, a3, a4 = A_SHOCK
    return HC2 * (a1 * s ** 4 + a1 * s ** 3 - a2 * s ** 2 + a3 * s + a4)


def _dh_short_shock(x):
    s = x / 100.0 - 2.0 / 3.0
    if x <= 200.0 / 3.0:
        # d/dx [HC2 (4/3 - x/100) - (9x/1000)(x/100 - 2/3)]
        return -0.01 * HC2 - 9.0 / 1000.0 * s - 9.0 * x / 1000.0 / 100.0
    a1, a2, a3, _ = A_SHOCK
    return HC2 * (4.0 * a1 * s ** 3 + 3.0 * a1 * s ** 2 - 2.0 * a2 * s + a3) / 100.0


def _h_short_trans(x):
    return HC2 * (1.0 - (x - 50.0) / 200.0 + (x - 50.0) ** 2 / 30000.0)


def _dh_short_trans(x):
    return HC2 * (-1.0 / 200.0 + 2.0 * (x - 50.0) / 30000.0)


# L (m), q0 (m2/s), rain R0 (m/s), Manning n, h, dh/dx, points where h or
# dh/dx is not smooth (the quadrature splits there), downstream: "stage" or
# "free".
MACDONALD = {
    "long_subcritical": dict(L=1000.0, q0=2.0, rain=0.0, n=0.033, h=_h_long_sub,
                             dh=_dh_long_sub, breaks=(), downstream="stage"),
    "long_transcritical": dict(L=1000.0, q0=2.0, rain=0.0, n=0.0218, h=_h_long_trans,
                               dh=_dh_long_trans, breaks=(500.0,), downstream="free"),
    "short_shock": dict(L=100.0, q0=2.0, rain=0.0, n=0.0328, h=_h_short_shock,
                        dh=_dh_short_shock, breaks=(200.0 / 3.0,), downstream="stage"),
    "short_transcritical": dict(L=100.0, q0=2.0, rain=0.0, n=0.0328, h=_h_short_trans,
                                dh=_dh_short_trans, breaks=(), downstream="free"),
    "rain_subcritical": dict(L=1000.0, q0=1.0, rain=0.001, n=0.033, h=_h_long_sub,
                             dh=_dh_long_sub, breaks=(), downstream="stage"),
}


def macdonald_discharge(case, x):
    c = MACDONALD[case]
    return c["q0"] + c["rain"] * x


def macdonald_slope(case, x):
    """dz/dx of the steady balance (paper Eq. 11, with the rain term of 3.3)."""
    c = MACDONALD[case]
    h = c["h"](x)
    q = macdonald_discharge(case, x)
    sf = c["n"] ** 2 * q * abs(q) / h ** (10.0 / 3.0)
    return (q * q / (G * h ** 3) - 1.0) * c["dh"](x) - 2.0 * q * c["rain"] / (G * h * h) - sf


def _integral(f, a, b, pieces):
    """Integral of f from a to b by 8-point Gauss-Legendre on `pieces` equal
    parts."""
    if a == b:
        return 0.0
    s = 0.0
    w = (b - a) / pieces
    for k in range(pieces):
        lo = a + k * w
        mid = lo + 0.5 * w
        for t, wt in _GL:
            s += wt * f(mid + 0.5 * w * t)
    return 0.5 * w * s


def macdonald_beds(case, xs):
    """The bed z at the points xs (increasing, in [0, L]) with z(L) = 0."""
    c = MACDONALD[case]
    knots = sorted(set(list(xs) + [p for p in c["breaks"]] + [c["L"]]))
    z = {c["L"]: 0.0}
    for k in range(len(knots) - 1, 0, -1):
        a, b = knots[k - 1], knots[k]
        z[a] = z[b] - _integral(lambda s: macdonald_slope(case, s), a, b, 4)
    return [z[x] for x in xs]


# --------------------------------------------------------------------------
# Common interface
# --------------------------------------------------------------------------
CASES = list(BUMPS) + list(MACDONALD)


def length(case):
    return BUMP_L if case in BUMPS else MACDONALD[case]["L"]


def depth(case, x):
    return bump_depth(case, x) if case in BUMPS else MACDONALD[case]["h"](x)


def discharge(case, x):
    return BUMPS[case]["q"] if case in BUMPS else macdonald_discharge(case, x)


def beds(case, xs):
    return [bump_bed(x) for x in xs] if case in BUMPS else macdonald_beds(case, xs)


def manning(case):
    return 0.0 if case in BUMPS else MACDONALD[case]["n"]


def rain(case):
    return 0.0 if case in BUMPS else MACDONALD[case]["rain"]


def downstream_level(case):
    """The surface elevation held at x = L (z(L) = 0), or None for a free
    outflow."""
    if case in BUMPS:
        return BUMPS[case]["h_out"]
    c = MACDONALD[case]
    return c["h"](c["L"]) if c["downstream"] == "stage" else None


def width(case):
    """The width of the channel (m): two cells across, each L/25 wide, so that
    the cells along x of the grids used (200 cells and finer) stay at most
    1/8 of the width of a cell and the step is bounded by the flow along x."""
    return 2.0 * length(case) / 25.0


def write_raster(path, values, ny, dx, dy):
    """An ESRI ASCII grid of len(values) columns of size dx and ny equal rows
    of size dy, its lower-left corner at (0, 0): the centre of column i is at
    (i + 1/2) dx, the centre of the FLUME cell i of the same size, so the
    bilinear sampling of flume.bed.file returns these values exactly."""
    with open(path, "w") as f:
        f.write(f"ncols {len(values)}\nnrows {ny}\nxllcorner 0\nyllcorner 0\n"
                f"dx {dx!r}\ndy {dy!r}\n")
        row = " ".join(repr(v) for v in values)
        for _ in range(ny):
            f.write(row + "\n")


def main():
    import argparse
    p = argparse.ArgumentParser(description="Write the bed of a SWASHES case on n cells"
                                " along x (bed_<case>.asc) and its inflow hydrograph"
                                " (hydrograph_<case>.txt), and print the profile.")
    p.add_argument("case", choices=CASES)
    p.add_argument("--n", type=int, default=200)
    p.add_argument("--out", default=".")
    a = p.parse_args()
    L, w = length(a.case), width(a.case)
    dx = L / a.n
    xs = [(i + 0.5) * dx for i in range(a.n)]
    write_raster(f"{a.out}/bed_{a.case}.asc", beds(a.case, xs), 2, dx, 0.5 * w)
    with open(f"{a.out}/hydrograph_{a.case}.txt", "w") as f:
        f.write(f"# SWASHES {a.case}: q = {discharge(a.case, 0.0)!r} m2/s over the"
                f" {w!r} m of the inflow side\n0 {discharge(a.case, 0.0) * w!r}\n")


if __name__ == "__main__":
    main()
