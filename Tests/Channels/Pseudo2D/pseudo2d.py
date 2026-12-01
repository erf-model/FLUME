#!/usr/bin/env python3
"""The MacDonald pseudo-2D channels of SWASHES (Delestre et al., "SWASHES: a
compilation of shallow water analytic solutions for hydraulic and
environmental studies", International Journal for Numerical Methods in
Fluids 72 (2013) 269-300, arXiv:1110.0288v7, section 3.5), cases 3.5.1 to
3.5.4, for the sub-grid channels of FLUME (flume.channels.*). Used by
check_pseudo2d.py and, run as a script, to write the channel file and the
bed of a case. Python standard library only.

Each case is a rectangular channel (Z = 0) of width

    B1(x) = 10 - 5 exp(-10 (x/200 - 1/2)^2),   0 <= x <= L = 200 m,

with Manning n = 0.03 and a discharge Q = 20 m3/s. The depth h(x) is chosen
and the bed follows from the steady balance of the pseudo-2D equations
(paper p. 18, with Z = 0):

    S0 = (1 - Q^2 / (g h^3 B^2)) h' + n^2 Q^2 (B + 2 h)^(4/3) / (h B)^(10/3)
         - Q^2 B' / (g h^2 B^3),          z(x) = integral of S0 from x to L,

integrated here by Gauss-Legendre quadrature (Tests/SWASHES/swashes.py), so
that the bed of each cell centre is exact to round-off.

  subcritical    3.5.1  h = 0.9 + 0.3 exp(-20 (x/200 - 1/2)^2); level held at L.
  supercritical  3.5.2  h = 0.5 + 0.5 exp(-20 (x/200 - 1/2)^2); depth held at 0.
  transition     3.5.3  h = 1 - 0.3 tanh(4 (x/200 - 1/3)); free at both ends.
  jump           3.5.4  h = 0.7 + 0.3 (exp(x/200) - 1) up to x* = 120 m, then
                        exp(-p (x - x*)) sum k_i ((x - x*)/(x** - x*))^i
                        + 1.5 exp(0.1 (x/200 - 1)); depth held at 0, level at L.

Table 2 of the paper lists h_out = 0.902921 m (3.5.1) and 1.215485 m
(3.5.4); the depth formulas give 0.902021 m and 1.499238 m at x = 200 m.
The bed comes from the formulas, so these cases hold the depth of the
formulas at the two ends.

A channel narrower than a cell needs cells wider than B1 (up to 9.59 m):
10 m cells give 20 cells over the 200 m. A finer grid along the channel
comes from stretching it by a factor beta: x' = beta x and n' = n /
sqrt(beta). Then S0' = S0 / beta at x', so z'(x') = z(x) and h'(x') = h(x):
the stretched channel has the same depth and bed at the same fraction of its
length, exactly. beta = 10 gives 200 cells of 10 m over 2000 m.
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "SWASHES"))
import swashes  # noqa: E402  (Gauss-Legendre quadrature and the raster writer)

G = swashes.G
L = 200.0
Q = 20.0
N = 0.03
DX = 10.0          # cell size of the unstretched channel, m
BANK = 5.0         # the bank above the channel bed, m: the water stays below it
Y_PATH = 15.0      # the channel runs along the middle of three rows

X_STAR = 120.0
X_STAR2 = 200.0
K = (-0.154375, -0.108189, -2.014310)
P = 0.1


def width(x):
    return 10.0 - 5.0 * math.exp(-10.0 * (x / L - 0.5) ** 2)


def dwidth(x):
    s = x / L - 0.5
    return 5.0 * math.exp(-10.0 * s * s) * 20.0 * s / L


def _phi(x):
    return 1.5 * math.exp(0.1 * (x / L - 1.0))


def _dphi(x):
    return _phi(x) * 0.1 / L


def _h_jump(x):
    if x <= X_STAR:
        return 0.7 + 0.3 * (math.exp(x / L) - 1.0)
    xi = (x - X_STAR) / (X_STAR2 - X_STAR)
    poly = sum(k * xi ** i for i, k in enumerate(K))
    return math.exp(-P * (x - X_STAR)) * poly + _phi(x)


def _dh_jump(x):
    if x <= X_STAR:
        return 0.3 * math.exp(x / L) / L
    span = X_STAR2 - X_STAR
    xi = (x - X_STAR) / span
    poly = sum(k * xi ** i for i, k in enumerate(K))
    dpoly = sum(i * k * xi ** (i - 1) for i, k in enumerate(K) if i > 0) / span
    e = math.exp(-P * (x - X_STAR))
    return e * (dpoly - P * poly) + _dphi(x)


CASES = {
    "subcritical": {
        "section": "3.5.1",
        "h": lambda x: 0.9 + 0.3 * math.exp(-20.0 * (x / L - 0.5) ** 2),
        "dh": lambda x: 0.3 * math.exp(-20.0 * (x / L - 0.5) ** 2) * (-40.0 * (x / L - 0.5) / L),
        "inflow_depth": False,
        "outlet": "level",
        "breaks": [],
    },
    "supercritical": {
        "section": "3.5.2",
        "h": lambda x: 0.5 + 0.5 * math.exp(-20.0 * (x / L - 0.5) ** 2),
        "dh": lambda x: 0.5 * math.exp(-20.0 * (x / L - 0.5) ** 2) * (-40.0 * (x / L - 0.5) / L),
        "inflow_depth": True,
        "outlet": "free",
        "breaks": [],
    },
    "transition": {
        "section": "3.5.3",
        "h": lambda x: 1.0 - 0.3 * math.tanh(4.0 * (x / L - 1.0 / 3.0)),
        "dh": lambda x: -0.3 * 4.0 / L / math.cosh(4.0 * (x / L - 1.0 / 3.0)) ** 2,
        "inflow_depth": False,
        "outlet": "free",
        "breaks": [],
    },
    "jump": {
        "section": "3.5.4",
        "h": _h_jump,
        "dh": _dh_jump,
        "inflow_depth": True,
        "outlet": "level",
        "breaks": [X_STAR],
    },
}


def depth(case, x):
    """The depth h at x of the unstretched channel, m. At the jump of 3.5.4
    (x = 120 m) the depth upstream of it."""
    return CASES[case]["h"](x)


def slope(case, x):
    """S0 = -dz/dx of the unstretched channel (paper p. 18, Z = 0)."""
    c = CASES[case]
    h = c["h"](x)
    b = width(x)
    fr2 = Q * Q / (G * h ** 3 * b * b)
    friction = N * N * Q * Q * (b + 2.0 * h) ** (4.0 / 3.0) / (h * b) ** (10.0 / 3.0)
    return (1.0 - fr2) * c["dh"](x) + friction - Q * Q * dwidth(x) / (G * h * h * b ** 3)


def beds(case, xs):
    """The bed z at the points xs (increasing, in [0, L]), z(L) = 0."""
    c = CASES[case]
    knots = sorted(set(list(xs) + c["breaks"] + [L]))
    z = {L: 0.0}
    for k in range(len(knots) - 1, 0, -1):
        a, b = knots[k - 1], knots[k]
        # dz/dx = -S0
        z[a] = z[b] + swashes._integral(lambda s: slope(case, s), a, b, 8)
    return [z[x] for x in xs]


def centres(beta):
    """The cell centres of the unstretched channel for the stretch beta."""
    n = int(round(beta * L / DX))
    return [(i + 0.5) * DX / beta for i in range(n)]


def outlet_level(case):
    """The surface elevation held beyond x = L: the depth there (z(L) = 0)."""
    return depth(case, L)


def inflow_depth(case):
    return depth(case, 0.0) if CASES[case]["inflow_depth"] else None


def write_case(case, beta, folder):
    """channel_<case>_b<beta>.txt (x, y, width, bed elevation of each cell,
    upstream first) and bed_<case>_b<beta>.asc (three rows: the bank, BANK m
    above the channel bed of each column)."""
    xs = centres(beta)
    zs = beds(case, xs)
    tag = f"{case}_b{beta}"
    with open(Path(folder) / f"channel_{tag}.txt", "w") as f:
        f.write(f"# SWASHES {CASES[case]['section']} pseudo-2D channel ({case}), stretched by"
                f" {beta}: written by pseudo2d.py\n# x (m), y (m), width (m), bed elevation (m)\n")
        for x, z in zip(xs, zs):
            f.write(f"{beta * x!r} {Y_PATH!r} {width(x)!r} {z!r}\n")
    swashes.write_raster(Path(folder) / f"bed_{tag}.asc", [z + BANK for z in zs], 3, DX, DX)


def main():
    import argparse
    p = argparse.ArgumentParser(description="Write the channel file and bed of a pseudo-2D case")
    p.add_argument("case", choices=list(CASES) + ["all"])
    p.add_argument("--beta", type=int, nargs="+", default=[1, 10])
    p.add_argument("--dir", default=str(Path(__file__).resolve().parent))
    a = p.parse_args()
    for case in (CASES if a.case == "all" else [a.case]):
        for beta in a.beta:
            write_case(case, beta, a.dir)
            print(f"{case} beta {beta}: inflow depth {inflow_depth(case)}, outlet level"
                  f" {outlet_level(case)!r} m, manning {N / math.sqrt(beta)!r}")


if __name__ == "__main__":
    main()
