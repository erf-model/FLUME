#!/usr/bin/env python3
"""Unit tests of the North Clear Creek case, with no download (CTest
north_clear_creek_helpers): what the case shares with Tests/BearCreek (the
deck and the Manning table, value for value), the site, the run domain
that starts on the south face of the gauge's row, and the scores on the
water that leaves across the south side. Each value is worked by hand.
Exit 1 on the first failure. Needs numpy.
"""
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BEAR = HERE.parent / "BearCreek"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(BEAR))
sys.path.insert(0, str(HERE.parents[1] / "tools"))
import prepare_bear_creek  # noqa: E402
import prepare_north_clear_creek  # noqa: E402
from flume_prep import basin_scores as C  # noqa: E402
from flume_prep import gauged_basin as P  # noqa: E402

SITE = prepare_north_clear_creek.SITE


def check(ok, what):
    if not ok:
        print(f"test_north_clear_creek.py: FAIL: {what}")
        sys.exit(1)
    print(f"ok  {what}")


def stops(f, *args):
    try:
        f(*args)
    except SystemExit:
        return True
    return False


def refused(site):
    try:
        P.configure(site)
    except ValueError as e:
        return str(e)
    return None


def values(path):
    """The lines of a deck that are not comments or blank."""
    return [ln.strip() for ln in Path(path).read_text().splitlines()
            if ln.strip() and not ln.lstrip().startswith("#")]


def test_same_values_as_bear_creek():
    check(values(HERE / "inputs_north_clear_creek") == values(BEAR / "inputs_bear_creek")
          and len(values(HERE / "inputs_north_clear_creek")) == 15,
          "the deck holds the 15 values of the Bear Creek deck")
    check((HERE / "manning_nlcd.csv").read_bytes() == (BEAR / "manning_nlcd.csv").read_bytes(),
          "the Manning table is that of Bear Creek, byte for byte")
    b = prepare_bear_creek.SITE
    check(SITE["crs"] == b["crs"] and SITE["cell"] == b["cell"] == 30.0,
          "the same projection and the same cell of 30 m")
    check(SITE["site"] == "USGS-06718550" and SITE["outlet"] == "south"
          and SITE["gauge"] == "black_hawk" and SITE["usgs_area_mi2"] == 60.0
          and SITE["max_cut_cells"] == 25,
          "the site: gauge 06718550, 60 mi2, outlet on the south side, 25 cells at most cut")
    # the gauge (465802.7, 4399963.1 in UTM 13N) inside the grid, 60 cells
    # or more from its south side and from its east side
    gi = (465802.7 - SITE["x0"]) / SITE["cell"]
    gj = (4399963.1 - SITE["y0"]) / SITE["cell"]
    check(60 <= gi <= SITE["nx"] - 60 and 60 <= gj <= SITE["ny"] - 60,
          "the gauge is inside the grid, away from its sides")


def test_site():
    check(refused(SITE) is None and P.OUTLET == "south" and P.GAUGE == "black_hawk"
          and P.MAX_CUT_CELLS == 25 and (P.NX, P.NY, P.X0, P.Y0) == (880, 550, 442100.0,
                                                                     4398100.0),
          "configure sets the site")
    check(refused(prepare_bear_creek.SITE) is None and P.MAX_CUT_CELLS == 0
          and P.OUTLET == "east",
          "a site with no max_cut_cells allows none (Bear Creek)")
    for change, word in ((dict(outlet="north"), "outlet"), (dict(gauge="black hawk"), "gauge"),
                         (dict(nx=0), "nx"), (dict(ny=5.5), "ny"), (dict(cell=0.0), "cell"),
                         (dict(cell=float("nan")), "cell"),
                         (dict(min_basin_km2=float("inf")), "min_basin"),
                         (dict(max_cut_cells=-1), "max_cut"),
                         (dict(max_cut_cells=2.5), "max_cut"), (dict(usgs_area_mi2=0), "usgs"),
                         (dict(min_basin_km2=-1.0), "min_basin"), (dict(depth=1), "not known"),
                         (dict(nx=True), "nx"), (dict(max_cut_cells=True), "max_cut"),
                         (dict(x0=float("nan")), "x0"), (dict(y0=float("inf")), "y0"),
                         (dict(cell="30"), "cell"), (dict(usgs_area_mi2="60"), "usgs"),
                         (dict(crs=None), "crs"), (dict(crs="26913"), "crs"),
                         (dict(site="06718550"), "site site"), (dict(prog=""), "prog"),
                         (dict(manning_table=None), "manning_table"),
                         (dict(manning_table=HERE / "no_such.csv"), "no such file")):
        msg = refused({**SITE, **change})
        check(msg is not None and word in msg, f"site {change} is refused: {word}")
    # a refused site leaves the one before it in place, whole
    P.configure(prepare_bear_creek.SITE)
    refused({**SITE, "x0": float("nan")})
    check(P.OUTLET == "east" and P.GAUGE == "evergreen" and P.PROG == "prepare_bear_creek.py",
          "a refused site sets nothing")
    short = {k: v for k, v in SITE.items() if k != "manning_table"}
    check("manning_table" in (refused(short) or ""), "a site with a key missing is refused")
    P.configure(SITE)


def test_run_domain_south():
    P.configure(SITE)
    basin = np.zeros((40, 50), bool)
    basin[12:30, 8:25] = True          # rows 12 to 29, columns 8 to 24
    basin[10:12, 9:11] = True          # four cells south of the outlet's row
    box, kept, cut = P.run_domain(basin, 12, 20)
    check(box == (12, 30 + P.MARGIN, 8 - P.MARGIN, 25 + P.MARGIN),
          "south outlet: from the outlet's row, with the margin west, east and north")
    check(cut == 4 and kept.sum() == basin.sum() - 4 and not kept[:12].any()
          and (kept[12:] == basin[12:]).all(),
          "the 4 basin cells south of the outlet's row are left out, the rest kept")
    P.MAX_CUT_CELLS = 3
    check(stops(P.run_domain, basin, 12, 20), "more cells south of the row than allowed stops")
    P.MAX_CUT_CELLS = 4
    check(not stops(P.run_domain, basin, 12, 20), "as many as allowed does not")
    b2 = basin.copy()
    b2[20, 47] = True
    check(stops(P.run_domain, b2, 12, 20), "a basin within the margin of the east edge stops")
    P.configure(SITE)
    # the box is that of the cells kept: a cell left out, 3 columns west of
    # the rest, does not widen it
    b3 = basin.copy()
    b3[11, 5] = True
    P.MAX_CUT_CELLS = 5
    box, kept, cut = P.run_domain(b3, 12, 20)
    check(cut == 5 and box == (12, 30 + P.MARGIN, 8 - P.MARGIN, 25 + P.MARGIN),
          "a cell left out does not widen the run domain")
    # receivers: every cell drains south to row 12, then east to the outlet;
    # the cells left out drain north into row 12. Nothing kept drains
    # through them.
    order = [(12, i) for i in range(20, -1, -1)] + [(12, i) for i in range(21, 50)]
    order += [(j, i) for j in range(13, 40) for i in range(50)]
    order += [(j, i) for j in range(11, -1, -1) for i in range(50)]
    rec = {(12, i): (12, i + 1) for i in range(20)}
    rec.update({(12, i): (12, i - 1) for i in range(21, 50)})
    rec.update({(j, i): (j - 1, i) for j in range(13, 40) for i in range(50)})
    rec.update({(j, i): (j + 1, i) for j in range(12) for i in range(50)})
    P.MAX_CUT_CELLS = 4
    check(not stops(P.run_domain, basin, 12, 20, order, rec),
          "cells left out that drain into the kept basin do not stop")
    # now the kept cell (12, 9) drains through the cell left out (11, 9)
    rec2 = dict(rec)
    rec2[(12, 9)] = (11, 9)
    rec2[(11, 9)] = (12, 10)
    order2 = [c for c in order if c not in ((12, 9), (11, 9))]
    k = order2.index((12, 10))
    order2[k + 1:k + 1] = [(11, 9), (12, 9)]
    check(stops(P.run_domain, basin, 12, 20, order2, rec2),
          "a kept cell that drains through a cell left out stops")
    P.configure(SITE)
    # east outlet with cells allowed beyond the face
    P.configure({**prepare_bear_creek.SITE, "max_cut_cells": 2})
    b4 = basin.copy()
    b4[20, 25:27] = True               # two cells east of the outlet's column 24
    box, kept, cut = P.run_domain(b4, 12, 24)
    check(cut == 2 and box[3] == 25 and not kept[:, 25:].any(),
          "east outlet: 2 cells east of the column left out when the site allows 2")
    b4[21, 25] = True
    check(stops(P.run_domain, b4, 12, 24), "and 3 stop")
    # east outlet on the same basin: the four cells are inside, none cut
    P.configure(prepare_bear_creek.SITE)
    box, kept, cut = P.run_domain(basin, 12, 24)
    check(box == (10 - P.MARGIN, 30 + P.MARGIN, 8 - P.MARGIN, 25) and cut == 0
          and (kept == basin).all(), "east outlet on the same basin cuts nothing")
    P.configure(SITE)


def test_scores_south():
    check(C.outlet_of({}) == ("east", "evergreen"),
          "a case with no outlet_side line is an east case with the gauge evergreen")
    check(C.outlet_of({"outlet_side": "south gauge_name black_hawk "
                                      "basin_cells_beyond_the_face 22"})
          == ("south", "black_hawk"), "outlet_side south gauge_name black_hawk")
    check(stops(C.outlet_of, {"outlet_side": "north gauge_name x"})
          and stops(C.outlet_of, {"outlet_side": "south"})
          and stops(C.outlet_of, {"outlet_side": "south gauge_name ../x"}),
          "another side, no name or a name that is not letters, digits and _ stops")
    kv = {"basin_area_km2": "0.001", "outlet_side": "south gauge_name black_hawk"}
    cols = "step time stored rain intercepted infiltrated out_south out_north out_west out_east residual"
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        (d / "case.inputs").write_text("flume.stop_time = 1800.0\n")

        def log(east, north=0.0, west=0.0):
            rows = ["0 0 0 0 0 0 0 0 0 0 0",
                    f"1 900 0 500 0 300 90 {north / 2} {west / 2} {east / 2} 0",
                    f"2 1800 0 1000 0 700 270 {north} {west} {east} 0"]
            (d / "water_balance.txt").write_text("# " + cols + "\n" + "\n".join(rows) + "\n")
        log(0.5)
        (d / "gauge_black_hawk.txt").write_text("0 0 0.3 0 0.2 0\n")
        obs_t, obs_q = np.array([0.0, 900.0, 1800.0]), np.array([0.05, 0.2, 0.3])
        with np.errstate(divide="ignore"):       # one window: the NSE has no variance
            r = C.score(d, d, kv, obs_t, obs_q)
        # window 450 to 1350 s: out_south 45 to 180 m3, 135 m3 in 900 s
        check(r["volume_m3"] == 270.0 and abs(r["q_peak"] - 0.15) < 1e-12
              and abs(r["other_rel"] - 5e-4) < 1e-15 and r["h_max"] == 0.3,
              "south case: volume 270 m3 and 0.15 m3/s from out_south, 5e-4 through the others")
        t, q, _ = C.gauge_discharge(C.read_log(d / "water_balance.txt"), obs_t, "east")
        check(abs(q[0] - (0.375 - 0.125) / 900.0) < 1e-15,
              "gauge_discharge reads the side it is given")
        try:
            C.gauge_discharge(C.read_log(d / "water_balance.txt"), obs_t)
            needs = False
        except TypeError:
            needs = True
        check(needs, "gauge_discharge has no side by default")
        for sides in ((1.5, 0.0, 0.0), (0.0, 1.5, 0.0), (0.0, 0.0, 1.5), (0.5, 0.5, 0.5)):
            log(*sides)
            check(stops(C.score, d, d, kv, obs_t, obs_q),
                  f"1.5e-3 of the rain through the east, north, west sides {sides} stops")
        log(0.5)
        (d / "gauge_black_hawk.txt").rename(d / "gauge_evergreen.txt")
        try:
            C.score(d, d, kv, obs_t, obs_q)
            found = True
        except (OSError, SystemExit):
            found = False
        check(not found, "the gauge file is the one of the case's gauge name")


def main():
    for f in (test_same_values_as_bear_creek, test_site, test_run_domain_south,
              test_scores_south):
        f()
    print("test_north_clear_creek.py: all passed")


if __name__ == "__main__":
    main()
