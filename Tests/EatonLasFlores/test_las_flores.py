#!/usr/bin/env python3
"""Unit tests of the helpers of prepare_las_flores.py, with no download
(CTest las_flores_helpers). Each test is against a value worked by hand
from the tables the script cites, or against a closed form. Exit 1 on the
first failure. Needs numpy.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import prepare_las_flores as P  # noqa: E402
from flume_prep import greenampt as G  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402

INCH = 25.4


def check(ok, what):
    if not ok:
        print(f"test_las_flores.py: FAIL: {what}")
        sys.exit(1)
    print(f"ok  {what}")


def fails(f, *args):
    try:
        f(*args)
    except (SystemExit, PrepError):
        return True
    return False


def test_texture():
    check(G.texture_class("Gravelly loam") == "loam", "gravelly loam is loam")
    check(G.texture_class("Very cobbly loam") == "loam", "very cobbly loam is loam")
    check(G.texture_class("Gravelly loamy sand") == "loamy sand", "gravelly loamy sand is loamy sand")
    check(G.texture_class("Cobbly sandy loam") == "sandy loam", "cobbly sandy loam is sandy loam")
    check(G.texture_class("Fine sandy loam") == "sandy loam", "fine sandy loam is sandy loam")
    check(G.texture_class("Silt loam") == "silt loam", "silt loam stays silt loam")
    check(G.texture_class(None) is None, "no texture is no soil")
    check(fails(G.texture_class, "Muck"), "a texture outside Table 4-7 stops")


def test_rawls_table():
    # Table 4-7 of the SWMM manual, the rows the case uses.
    check(G.RAWLS["loam"] == (3.50, 0.13), "loam: 3.50 in, 0.13 in/h")
    check(G.RAWLS["sandy loam"] == (4.33, 0.43), "sandy loam: 4.33 in, 0.43 in/h")
    check(G.RAWLS["loamy sand"] == (2.41, 1.18), "loamy sand: 2.41 in, 1.18 in/h")


def test_map_unit():
    # Map unit 465340 (Rock outcrop-Chilao family-Haploxerolls), the
    # components and surface horizons of Soil Data Access read 8 Dec 2026.
    comps = [
        dict(pct=40, texdesc=None, db=None, w3=None, frag=0),                 # Rock outcrop
        dict(pct=35, texdesc="Gravelly loam", db=1.46, w3=20.8, frag=20),     # Chilao family
        dict(pct=15, texdesc="Gravelly loam", db=1.46, w3=19.1, frag=27),     # Haploxerolls
        dict(pct=2, texdesc="Gravelly loamy sand", db=1.66, w3=10.2, frag=20),  # Shortcut family
        dict(pct=2, texdesc="Sandy loam", db=1.54, w3=18.4, frag=10),         # Exchequer family
        dict(pct=2, texdesc="Sandy loam", db=1.54, w3=18.6, frag=5),          # Hanford family
        dict(pct=2, texdesc="Gravelly loam", db=1.46, w3=20.9, frag=27),      # Lodo family
        dict(pct=1, texdesc="Cobbly sandy loam", db=1.54, w3=15.5, frag=25),  # Modjeska family
        dict(pct=1, texdesc="Sandy loam", db=1.54, w3=18.4, frag=5),          # Vista family
    ]
    k, s, d = G.map_unit_soil(comps)
    # By hand: loam 52 %, loamy sand 2 %, sandy loam 6 %, rock 40 % of 100.
    # Chilao: porosity (1 - 1.46/2.65)(1 - 0.20) = 0.35925, less 0.208.
    k_hand = (52 * 0.13 + 2 * 1.18 + 6 * 0.43) * INCH / 100
    s_hand = (52 * 3.50 + 2 * 2.41 + 6 * 4.33) * INCH / 60
    d_hand = sum(c["pct"] * ((1 - c["db"] / 2.65) * (1 - c["frag"] / 100) - c["w3"] / 100)
                 for c in comps if c["db"]) / 100
    check(abs(k - k_hand) < 1e-12 and abs(k - 2.97180) < 1e-5,
          f"conductivity of 465340 {k:.5f} mm/h = hand {k_hand:.5f}")
    check(abs(s - s_hand) < 1e-12, f"suction of 465340 {s:.3f} mm = hand {s_hand:.3f}")
    check(abs(d - d_hand) < 1e-12 and abs(d - 0.09160) < 1e-5,
          f"deficit of 465340 {d:.5f} = hand {d_hand:.5f}, rock as 0, whole-soil porosity")
    check(G.map_unit_soil([dict(pct=100, texdesc=None, db=None, w3=None, frag=0)]) == (0.0, None, None),
          "a map unit of rock alone takes no water")
    check(fails(G.map_unit_soil, [dict(pct=50, texdesc="Loam", db=None, w3=20.0, frag=0)]),
          "a soil component with no bulk density stops")


def test_window_peak():
    # 10 mm between 0 and 900 s, none after: peak 15 min 40 mm/h, 30 min 20 mm/h.
    t, c = [0, 900, 3600], [0, 10, 10]
    check(abs(P.window_peak(t, c, 900)[0] - 40) < 1e-12, "I15 of 10 mm in 15 min is 40 mm/h")
    check(abs(P.window_peak(t, c, 1800)[0] - 20) < 1e-12, "I30 of it is 20 mm/h")
    # A burst between two sparse records, its window placed on a record.
    t, c = [0, 600, 1200, 7200], [0, 1, 13, 14]
    check(abs(P.window_peak(t, c, 900)[0] - (12 + 0.5) * 4) < 1e-12,
          "I15 over a 10-minute burst of 12 mm and half of the next 10 minutes")


def test_hyetograph():
    t, c = [300, 600, 900, 2700], [5, 6, 10, 10]
    lines = P.hyetograph(t, c, 3600)
    dep = sum(r * (b[0] - a[0]) / 3600 for a, b in zip(lines, lines[1:]) for r in [a[1]])
    check(lines[0] == (0.0, 0.0), "rain before the first record is not counted")
    check(abs(dep - 5) < 1e-12, f"depth kept: {dep} mm between the first and last records")
    check(lines[-1][1] == 0.0, "no rain after the last record")
    check(abs(lines[1][1] - 12) < 1e-12, "1 mm in 300 s is 12 mm/h")


def test_basin():
    # A V-valley tilted south (0.1 along, 0.3 across), its axis at column
    # 10 of 21, closed by walls 100 m high on all four edges except a notch
    # 1 m deep at (row 0, col 10), with a pit (a closed hollow) at (row 12,
    # col 4). Across the valley (0.3) is steeper than the diagonal
    # ((0.3 + 0.1) / sqrt 2 = 0.28), so a cell drains to the axis and then
    # down it; the flood fills the pit, which then drains with the rest; the
    # walls drain inward. The cells of row 1 drop to the notch along the
    # diagonal ((0.4 + 1) / sqrt 2 = 0.99 against 0.3 to the axis), so the
    # basin of the axis cell (row 1, col 10) is that cell and rows 2 to 24.
    # Without the pit fill only the paths inside the pit change, not the
    # basin: that one-line mutant passes this test, by design.
    ny, nx = 25, 21
    j, i = np.mgrid[0:ny, 0:nx]
    z = 0.1 * j + 0.3 * np.abs(i - 10)
    z[12, 4] -= 2.0
    z[[0, -1], :] = 100.0
    z[:, [0, -1]] = 100.0
    z[0, 10] = -1.0
    basin, (oj, oi), acc = P.priority_flood_basin(z, 1.0, (2, 11), 1)
    check((oj, oi) == (1, 10), "outlet (2, 11) snapped to the axis cell (1, 10)")
    want = np.zeros_like(basin)
    want[2:, :] = True
    want[1, 10] = True
    check(np.array_equal(basin, want), f"basin is the axis cell and rows 2 to 24, {want.sum()} cells")
    check(acc[1, 10] == want.sum(), "drainage area of the outlet is the basin")
    check(acc[0, 10] == ny * nx, "every cell drains out through the notch")


def main():
    for f in (test_texture, test_rawls_table, test_map_unit, test_window_peak, test_hyetograph,
              test_basin):
        f()
    print("test_las_flores.py: all passed")


if __name__ == "__main__":
    main()
