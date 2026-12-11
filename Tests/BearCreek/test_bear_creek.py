#!/usr/bin/env python3
"""Unit tests of the helpers of prepare_bear_creek.py and compare_bear_creek.py,
with no download (CTest bear_creek_helpers). Each test is against a value
worked by hand from Table 4-7 of the SWMM manual, or against a closed
form. Exit 1 on the first failure. Needs numpy.
"""
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import compare_bear_creek as C  # noqa: E402
import prepare_bear_creek as P  # noqa: E402

INCH = 25.4


def check(ok, what):
    if not ok:
        print(f"test_bear_creek.py: FAIL: {what}")
        sys.exit(1)
    print(f"ok  {what}")


def fails(f, *args):
    try:
        f(*args)
    except SystemExit:
        return True
    return False


def comp(pct, tex, db=None, frag=0.0):
    return dict(pct=pct, texdesc=tex, db=db, w3=None, frag=frag)


def test_soil_grids():
    # unit 1: 70 % gravelly sandy loam (bulk density 1.5, 10 % fragments) and
    # 30 % bedrock; unit 2: rubble only; 0: no map unit
    units = {1: [comp(70, "Gravelly sandy loam", db=1.5, frag=10.0),
                 comp(30, "Unweathered bedrock")],
             2: [comp(100, "Boulders")]}
    mukey = np.array([[1, 1, 2], [1, 0, 2]])
    basin = np.array([[True, True, True], [True, False, True]])
    cond, suction, frac, poro, psi_b, phi_b, in_basin = P.soil_grids(mukey, [1, 2], units, basin)
    k1 = 0.70 * 0.43 * INCH
    p1 = (1.0 - 1.5 / 2.65) * 0.90
    check(np.allclose(cond, [[k1, k1, 0.0], [k1, 0.0, 0.0]], rtol=1e-14, atol=0),
          f"conductivity: {k1:.4f} mm/h on unit 1 (rock as 0), 0 on rubble and outside")
    check(np.allclose(suction, 4.33 * INCH, rtol=1e-14, atol=0),
          "suction: sandy loam 4.33 in everywhere (rubble and outside take the basin mean)")
    check(np.allclose(frac, [[0.7, 0.7, 0.0], [0.7, 0.0, 0.0]], rtol=1e-14, atol=0),
          "soil fraction 0.7 on unit 1, 0 on rubble and outside")
    check(np.allclose(poro, p1, rtol=1e-14, atol=0),
          f"porosity {p1:.5f} (whole soil) everywhere, from unit 1")
    check(in_basin == {1: 3, 2: 2}, "basin cells counted per map unit")
    check(fails(P.soil_grids, mukey, [1, 2], {1: [comp(100, "Bedrock")], 2: units[2]}, basin),
          "a basin with no soil stops")


def test_run_domain():
    basin = np.zeros((40, 30), bool)
    basin[10:20, 8:25] = True
    j0, j1, i0 = P.run_domain(basin, 24)
    check((j0, j1, i0) == (10 - P.MARGIN, 20 + P.MARGIN, 8 - P.MARGIN),
          "domain: the basin with its margin west, south and north, to the outlet's column")
    check(fails(P.run_domain, basin, 23), "a basin cell east of the outlet's column stops")
    b2 = basin.copy()
    b2[2, 10] = True
    check(fails(P.run_domain, b2, 24), "a basin within the margin of the edge stops")


def test_asc_round_trip():
    with tempfile.TemporaryDirectory() as d:
        a = np.arange(P.NY * P.NX, dtype=float).reshape(P.NY, P.NX)   # row 0 = south
        path = Path(d) / "a.asc"
        P.write_asc(path, a, "%.1f")
        first = path.read_text().splitlines()[5].split()
        check(float(first[0]) == a[-1, 0], "the first row of the file is the north row")
        check(np.array_equal(P.read_asc(path), a), "read_asc gives back row 0 = south")


def test_gauge_discharge():
    # cumulative out_east of Q(t) = 2 + 0.001 t: the mean over a window
    # centred on t is Q(t) exactly
    t = np.linspace(0.0, 20000.0, 4001)
    log = {"time": t, "out_east": 2.0 * t + 0.0005 * t * t}
    times = np.arange(0.0, 20001.0, 900.0)
    tt, q, keep = C.gauge_discharge(log, times)
    check(tt[0] == 900.0 and tt[-1] == 18900.0 and keep.sum() == tt.size,
          "windows outside the run are dropped (0 s and 19800 s)")
    check(np.allclose(q, 2.0 + 0.001 * tt, rtol=1e-12, atol=0), "window mean of a linear Q is Q")
    obs = np.array([1.0, 3.0, 2.0, 5.0])
    check(C.nse(obs, obs) == 1.0 and abs(C.nse(np.full(4, obs.mean()), obs)) < 1e-15,
          "NSE: 1 for a perfect run, 0 for the observed mean")


def main():
    for f in (test_soil_grids, test_run_domain,
              test_asc_round_trip, test_gauge_discharge):
        f()
    print("test_bear_creek.py: all passed")


if __name__ == "__main__":
    main()
