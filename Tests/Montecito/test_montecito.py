#!/usr/bin/env python3
"""Unit tests of montecito_lib.py (CTest montecito_helpers), with no data.
Each value is worked by hand from the equation the helper cites. Exit 1 on
the first failure. Needs numpy.
"""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import montecito_lib as M  # noqa: E402


def check(ok, what):
    if not ok:
        print(f"test_montecito.py: FAIL: {what}")
        sys.exit(1)
    print(f"ok  {what}")


def fails(f, *args, **kw):
    try:
        f(*args, **kw)
    except SystemExit:
        return True
    return False


def close(a, b, rel=1e-12):
    return math.isclose(a, b, rel_tol=rel, abs_tol=0.0)


def test_rickenmann():
    # 1e6^(5/6) = 1e5, so Qp = 1e4 m3/s.
    check(close(M.rickenmann_peak(1e6), 1e4), "Qp(1e6 m3) = 1e4 m3/s")
    # 64^(5/6) = 2^5 = 32, so Qp = 3.2.
    check(close(M.rickenmann_peak(64.0), 3.2), "Qp(64 m3) = 3.2 m3/s")
    check(fails(M.rickenmann_peak, 0.0), "volume 0 stops")
    check(fails(M.rickenmann_peak, float("nan")), "volume NaN stops")


def test_triangle():
    h = M.triangle_hydrograph(1e6)
    check(len(h) == 3, "three lines")
    check(h[0] == (0.0, 0.0) and h[2][1] == 0.0, "zero at both ends")
    check(close(h[1][0], 100.0) and close(h[2][0], 200.0), "peak at 100 s, end at 200 s")
    check(close(h[1][1], 1e4), "peak 1e4 m3/s")
    check(close(M.hydrograph_volume(h), 1e6), "integral equals the volume")
    h = M.triangle_hydrograph(531000.0, start=60.0)
    check(close(M.hydrograph_volume(h), 531000.0), "integral exact for Montecito's 531,000 m3")
    check(h[0][0] == 60.0, "start time kept")
    check(fails(M.triangle_hydrograph, 1e6, start=-1.0), "start below 0 stops")
    h = M.triangle_hydrograph(1e6, peak_factor=0.25)
    check(close(h[1][1], 2500.0) and close(h[2][0], 800.0), "quarter peak: 2500 m3/s, 800 s long")
    check(close(M.hydrograph_volume(h), 1e6), "quarter peak keeps the volume")
    check(fails(M.triangle_hydrograph, 1e6, peak_factor=0.0), "peak factor 0 stops")
    check(fails(M.triangle_hydrograph, 1e6, peak_factor=1.5), "peak factor above 1 stops")


def test_water_part():
    h = M.water_part(M.triangle_hydrograph(1e6), 0.4)
    check(close(h[1][1], 6000.0), "peak times (1 - C) = 6000 m3/s")
    bulked = [(t, q / (1.0 - 0.4)) for t, q in h]
    check(close(M.hydrograph_volume(bulked), 1e6), "after FLUME's bulking the volume is the total")
    check(fails(M.water_part, h, 0.0), "C = 0 stops")
    check(fails(M.water_part, h, 0.71), "C above 0.7 stops")


def test_gartner():
    # Equal Bmh, relief 100 and 400 m: ln V differs by 0.13 (20 - 10) = 1.3.
    w = M.gartner_weights([1.0, 1.0], [100.0, 400.0])
    e = math.exp(1.3)
    check(close(w[0], 1.0 / (1.0 + e)) and close(w[1], e / (1.0 + e)),
          "relief 100 and 400 m: shares 1/(1+e^1.3), e^1.3/(1+e^1.3)")
    # Equal relief, Bmh 2 and 1 km2: ratio 2^0.36.
    w = M.gartner_weights([2.0, 1.0], [300.0, 300.0])
    r = 2.0 ** 0.36
    check(close(w[0], r / (1.0 + r)), "Bmh 2 and 1 km2: share 2^0.36/(1+2^0.36)")
    check(close(w.sum(), 1.0), "shares sum to 1")
    check(fails(M.gartner_weights, [0.0, 1.0], [1.0, 1.0]), "Bmh 0 stops")
    check(fails(M.gartner_weights, [1.0, 1.0], [1.0, -1.0]), "relief below 0 stops")
    check(fails(M.gartner_weights, [1.0], [1.0, 2.0]), "lengths that differ stop")


def test_confusion():
    # 3 x 3: depth exactly 0.5 is not inundated (strictly above 0.5).
    depth = np.array([[1.0, 0.6, 0.5],
                      [0.0, 2.0, 0.51],
                      [9.0, 0.0, 0.0]])
    obs = np.array([[True, True, True],
                    [True, False, False],
                    [True, False, False]])
    scored = np.ones((3, 3), bool)
    scored[2, 0] = False  # 9 m and observed, outside the scored area: not counted
    tp, fp, fn = M.confusion(depth, obs, scored)
    check((tp, fp, fn) == (2, 2, 2), "TP 2, FP 2, FN 2 (0.5 m is dry, the unscored cell left out)")
    check(fails(M.confusion, depth, obs[:2], scored), "shapes that differ stop")
    bad = depth.copy()
    bad[0, 0] = float("nan")
    check(fails(M.confusion, bad, obs, scored), "NaN in a scored cell stops")


def test_omega():
    # Omega_T = (6 - 4)/10 = 0.2; Omega_Tm = 0.4 = 1 - TS = 1 - 0.6.
    check(close(M.omega_tm(6, 2, 2), 0.4), "Omega_Tm(6, 2, 2) = 0.4")
    check(close(M.threat_score(6, 2, 2), 0.6), "threat score 0.6")
    check(close(M.omega_tm(5, 0, 0), 0.0), "perfect match: 0")
    check(close(M.omega_tm(0, 3, 4), 1.0), "no overlap: 1")
    check(fails(M.omega_tm, 0, 0, 0), "no inundation anywhere stops")


def test_deltas():
    o, u = M.depth_deltas([1.0, 2.0, 3.0], [2.0, 1.0, 3.0])
    check(close(o, 1.0 / 6.0) and close(u, 1.0 / 6.0), "one over and one under by 1 m of 6 m: 1/6 each")
    o, u = M.depth_deltas([1.0, 2.0, 3.0], [4.0, 2.0, 3.0])
    check(close(o, 0.5) and u == 0.0, "3 m over of 6 m: Delta_o 0.5, Delta_u 0")
    o, u = M.depth_deltas([2.0, 2.0], [0.0, 0.0])
    check(o == 0.0 and close(u, 1.0), "all dry: Delta_u = 1, its bound")
    o, u = M.depth_deltas([1.0], [3.0])
    check(close(o, 2.0), "Delta_o is not bounded: 2")
    check(o + u != 1.0, "Delta_o + Delta_u is not forced to 1")
    check(fails(M.depth_deltas, [0.0, 1.0], [1.0, 1.0]), "observed depth 0 stops")
    check(fails(M.depth_deltas, [1.0], [-0.1]), "modelled depth below 0 stops")


def test_cm():
    check(close(M.cm(0.4, 2.0, 0.1), (0.8 + 1.0 + 0.1) / 4.0), "Delta_o capped at 1: Cm 0.475")
    check(close(M.cm(0.4, 0.3, 0.1), (0.8 + 0.3 + 0.1) / 4.0), "below the cap: Cm 0.3")
    check(close(M.cm(0.0, 0.0, 0.0), 0.0), "perfect: 0")
    # Barnhart et al. (2021) Table 2: Omega_Tm, Delta_o, Delta_u, printed Cm
    for row, (om, do, du, c) in {"FLO-2D M": (0.418, 0.317, 0.209, 0.275),
                                 "RAMMS SY": (0.514, 0.299, 0.396, 0.344),
                                 "D-Claw R": (0.614, 0.313, 0.398, 0.396),
                                 "FLO-2D SY conditional": (0.522, 0.857, 0.181, 0.391)}.items():
        check(abs(M.cm_table2(om, do, du) - c) < 8e-4, f"Table 2 weights give Barnhart's printed Cm, {row}")
    check(close(M.cm_table2(0.4, 2.0, 0.1), 0.2 + 0.125 * 1.1), "Table 2 weights cap Delta_o at 1")


def valley(pit):
    # 7 x 7: the edge is a wall of 100 m except one outlet at (6, 3) at 0 m;
    # inside, a V valley falling south toward it. With pit, the centre
    # cell is a hole that must spill to the outlet.
    i, j = np.mgrid[0:7, 0:7]
    z = np.abs(j - 3) + (6 - i) + 1.0
    z[0, :] = z[-1, :] = z[:, 0] = z[:, -1] = 100.0
    z[6, 3] = 0.0
    if pit:
        z[3, 3] = -5.0
    return z


def test_drainage():
    for pit in (False, True):
        z = valley(pit)
        order, recv = M.drainage_tree(z)
        tag = "with a pit" if pit else "no pit"
        check(np.array_equal(np.sort(order), np.arange(49)), f"{tag}: every cell once in the order")
        acc = M.accumulation(order, recv)
        out = 6 * 7 + 3
        check(acc[out] == 26, f"{tag}: the 25 inner cells and the outlet drain through the outlet")
        inc = M.catchment(order, recv, out)
        check(inc.sum() == acc[out], f"{tag}: catchment size equals the accumulation")
        check(recv[3 * 7 + 3] >= 0, f"{tag}: the centre drains")
        pos = {k: n for n, k in enumerate(order)}
        check(all(recv[k] < 0 or pos[recv[k]] < pos[k] for k in range(49)),
              f"{tag}: each cell comes after the cell it drains to")
    # 4 x 4: the edge is a wall of 100 m except the corner (0, 0) at 0 m;
    # the inner cells are 50 m. Cell (1, 1) touches the outlet only on a
    # diagonal, so it must drain to it, and the other inner cells through it.
    z = np.full((4, 4), 100.0)
    z[1:3, 1:3] = 50.0
    z[0, 0] = 0.0
    order, recv = M.drainage_tree(z)
    check(recv[1 * 4 + 1] == 0, "a cell next to the outlet on a diagonal drains to it")
    check(M.accumulation(order, recv)[0] == 5, "the corner outlet drains the 4 inner cells")
    check(fails(M.drainage_tree, np.zeros(3)), "a 1-D DEM stops")


def test_idw():
    x = np.arange(5) * 5.0 + 2.5
    xc, yc = np.meshgrid(x, x)
    mask = np.zeros((5, 5), bool)
    mask[1:4, :] = True
    px = [2.5, 22.5]
    py = [12.5, 12.5]
    pv = [0.0, 2.0]
    s = M.idw_surface(xc, yc, mask, px, py, pv)
    check(s[2, 0] == 0.0 and s[2, 4] == 2.0, "exact at the points")
    check(close(s[2, 2], 1.0), "midpoint of 0 and 2: 1")
    check(np.all(s[~mask] == 0.0), "0 outside the polygon")
    check(np.all((s[mask] >= 0.0) & (s[mask] <= 2.0)), "between the smallest and largest point value")
    s2 = M.idw_surface(xc, yc, mask, px, py, pv, chunk=3)
    check(np.array_equal(s, s2), "the same in chunks of 3 cells")
    check(fails(M.idw_surface, xc, yc, mask, px, py, [0.0, -1.0]), "a depth below 0 stops")


def keys(text):
    """{key: value string} of a deck fragment."""
    out = {}
    for line in text.splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            k, v = line.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def test_decks():
    import prepare_montecito as P
    # Barnhart et al. (2021): Table 1 expert values (FLO-2D: mu_f 10 Pa s,
    # Ys 100 Pa, K 10^3.36, n 0.027; RAMMS: mu 0.05, xi 1000 m/s2), Section 2
    # volumes and concentrations, Table 2 best overall Vt and values.
    vols = {"Montecito": (531000, 0.435, 300000), "SanYsidro": (522000, 0.588, 215000),
            "Romero": (332000, 0.425, 191000)}
    best = {"Montecito": (5.59, 1.0, 0.150, 2.43, 0.15, 5.62, 0.00274, 232),
            "SanYsidro": (5.47, -0.437, 0.919, 2.55, 0.0774, 5.57, 0.00187, 1560),
            "Romero": (5.38, 1.130, -0.336, 2.99, 0.0282, 5.54, 0.01070, 707)}
    for name, (vt, c, water) in vols.items():
        runs = {r[0]: r for r in P.runs_for(name)}
        check(sorted(runs) == ["A", "B", "C", "D", "E"], f"{name}: runs A to E")
        a, b, cc, d, e = (keys(runs[x][3]) for x in "ABCDE")
        check(runs["A"][1] == water and runs["A"][2] is None, f"{name} A: water volume, no bulking")
        check(a == {"flume.friction.model": "manning", "flume.friction.manning": "0.027"},
              f"{name} A: Manning 0.027 only")
        check(runs["B"][1] == vt and runs["B"][2] == c, f"{name} B: total volume and C")
        check(b == {"flume.friction.model": "quadratic", "flume.friction.yield_stress": "100 0",
                    "flume.friction.viscosity": "10 0", "flume.friction.laminar_resistance": "2290.87",
                    "flume.friction.manning": "0.027", "flume.debris.concentration": f"{c:g}"},
              f"{name} B: FLO-2D expert values")
        lv, lmu, lys, lk, n, lve, mu, xi = best[name]
        check(close(runs["C"][1], 10 ** lv) and runs["C"][2] == c, f"{name} C: Table 2 Vt")
        check(close(float(cc["flume.friction.viscosity"].split()[0]), 10 ** lmu, 1e-5)
              and close(float(cc["flume.friction.yield_stress"].split()[0]), 10 ** lys, 1e-5)
              and close(float(cc["flume.friction.laminar_resistance"]), 10 ** lk, 1e-5)
              and close(float(cc["flume.friction.manning"]), n, 1e-5)
              and cc["flume.friction.viscosity"].split()[1] == "0"
              and cc["flume.friction.yield_stress"].split()[1] == "0", f"{name} C: Table 2 FLO-2D values")
        check(runs["D"][1] == vt and runs["D"][2] is None, f"{name} D: total volume, no bulking")
        check(d == {"flume.friction.model": "voellmy", "flume.friction.voellmy_mu": "0.05",
                    "flume.friction.voellmy_xi": "1000"}, f"{name} D: RAMMS expert values only")
        check(close(runs["E"][1], 10 ** lve) and runs["E"][2] is None, f"{name} E: Table 2 Vt")
        check(e == {"flume.friction.model": "voellmy", "flume.friction.voellmy_mu": f"{mu:g}",
                    "flume.friction.voellmy_xi": f"{xi:g}"}, f"{name} E: Table 2 RAMMS values only")


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_") and callable(f):
            f()
    print("test_montecito.py: all passed")
