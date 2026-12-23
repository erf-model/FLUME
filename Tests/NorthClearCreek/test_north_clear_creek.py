#!/usr/bin/env python3
"""Unit tests of the North Clear Creek case, with no download (CTest
north_clear_creek_helpers): what the case shares with Tests/BearCreek (the
deck and the Manning table, value for value), the site, the run domain
that starts on the south face of the gauge's row, the scores on the
water that leaves across the south side, and the helpers of
check_rain_gauges.py and check_long_record.py. Each value is worked by hand.
Exit 1 on the first failure. Needs numpy.
"""
import contextlib
import io
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BEAR = HERE.parent / "BearCreek"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(BEAR))
sys.path.insert(0, str(HERE.parents[1] / "tools"))
import check_long_record as L  # noqa: E402
import check_rain_gauges as R  # noqa: E402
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


def test_coarsen():
    P.configure(SITE)
    o = ["--data", "d", "--out", "o"]
    check(P.options(o).coarsen == 1, "--coarsen is 1 by default")
    check(P.options(o + ["--coarsen", "2"]).coarsen == 2 and (P.NX, P.NY, P.CELL) == (880, 550, 30.0),
          "--coarsen 2 is read; the options do not change the site")
    for n in ("0", "-1", "4"):
        check(stops(P.options, o + ["--coarsen", n]), f"--coarsen {n} stops")
    check(stops(P.options, o + ["--coarsen", "3"]),
          "--coarsen 3 stops where the cells do not divide by 3 (880 x 550)")
    P.configure({**SITE, "nx": 882, "ny": 552})
    check(P.options(o + ["--coarsen", "3"]).coarsen == 3, "and is read where they do")
    P.configure({**SITE, "nx": 880, "ny": 552})
    check(stops(P.options, o + ["--coarsen", "4"]), "--coarsen 4 stops where the cells divide by 4")
    P.configure({**SITE, "nx": 880, "ny": 551})
    check(stops(P.options, o + ["--coarsen", "2"]), "--coarsen 2 stops where only the rows do not divide")
    # the stream area is checked against the coarse cell: 0.002 km2 is
    # above one cell of 30 m and below one of 60 m
    P.configure(SITE)
    s = o + ["--stream-area", "0.002", "--breach-streams"]
    check(not stops(P.options, s) and stops(P.options, s + ["--coarsen", "2"]),
          "--stream-area is checked on the coarse cell")
    check(P.coarsened(1) == (880, 550, 30.0) and P.coarsened(2) == (440, 275, 60.0),
          "the coarse grid: half the cells each way, twice the width")
    check(P.case_note(1) == [], "--coarsen 1 adds no line to case.txt")
    # cells of 45 m that divide (1760 x 1100 of 45 m) are above the 90 m snap at N = 3
    P.configure({**SITE, "nx": 882, "ny": 552, "cell": 45.0})
    check(not stops(P.options, o + ["--coarsen", "2"]) and stops(P.options, o + ["--coarsen", "3"]),
          "--coarsen stops where the coarse cell is above the snap distance")
    # cells of 20 m: N = 4 gives 80 m, inside the snap distance, and is above the range
    P.configure({**SITE, "nx": 880, "ny": 552, "cell": 20.0})
    check(not stops(P.options, o + ["--coarsen", "2"]) and stops(P.options, o + ["--coarsen", "4"]),
          "--coarsen 4 stops on cells of 20 m")
    P.configure(SITE)
    P.NX, P.NY, P.CELL = P.coarsened(2)
    check(P.case_note(2) == ["coarsen 2 site_cell 30 rain_cell 240"],
          "the line of case.txt on the coarse grid")
    P.configure(SITE)
    check((P.NX, P.NY, P.CELL) == (880, 550, 30.0), "configure sets the site's grid again")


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


def raises(f, *args):
    try:
        f(*args)
    except R.PrepError:
        return True
    return False


def test_rain_gauges():
    line = ("US1COGL0010  39.8382 -105.4783 2824.0 CO BLACK HAWK 2.9 NNE"
            "                                    ")
    check(R.station_of(line) == ("US1COGL0010", 39.8382, -105.4783, "BLACK HAWK 2.9 NNE"),
          "a line of ghcnd-stations.txt: id, latitude, longitude, name")
    check(raises(R.station_of, "US1COGL0010  north  -105.4783"), "a line with no latitude stops")
    def row(day, prcp="", mdpr="", dapr="", flags=",,N"):
        return {"DATE": f"2013-09-{day:02d}", "PRCP": prcp, "PRCP_ATTRIBUTES": flags if prcp else "",
                "MDPR": mdpr, "MDPR_ATTRIBUTES": ",,N" if mdpr else "",
                "DAPR": dapr, "DAPR_ATTRIBUTES": ",,N" if dapr else ""}

    # 5 daily values (12.7 + 0 + 50.8 + 25.4 + 3.3 mm) and a 3-day total of
    # 24.6 mm on the 15th for the 13th to the 15th; 30 mm on the 8th, a date
    # before the storm, is not counted
    daily = [row(8, "300"), row(9, "127"), row(10, "0"), row(11, "508"), row(12, "254"),
             row(16, "33")]
    days, total, clean = R.storm_total(daily + [row(15, mdpr="246", dapr="3")])
    check(days == 8 and abs(total - 116.8) < 1e-12 and clean and R.used(days, clean),
          "storm total: 5 daily values and a 3-day total cover the 8 dates, 116.8 mm")
    days, total, clean = R.storm_total(daily + [row(15, mdpr="246", dapr="2")])
    check(days == 7 and clean and not R.used(days, clean),
          "a 2-day total leaves a date without a report: the station is not used")
    days, total, clean = R.storm_total(daily + [row(15, mdpr="246", dapr="4")])
    check(days == 8 and not clean and not R.used(days, clean),
          "a total that covers a date with a daily value is not used")
    days, total, clean = R.storm_total([row(16, mdpr="2014", dapr="8")])
    check(days == 8 and abs(total - 201.4) < 1e-12 and clean,
          "one total of 8 days on the last date covers the storm")
    check(R.storm_total([row(16, mdpr="2014", dapr="9")])[2] is False
          and R.storm_total([row(16, mdpr="2014")])[2] is False
          and R.storm_total(daily[1:5] + [row(13, "10", "246", "1")] + daily[5:])[2] is False,
          "a total from before the storm, with no day count, or beside a daily value is not used")
    # a value with a quality flag is no report
    flagged = [row(d, "100") for d in range(9, 16)] + [row(16, "100", flags=",D,N")]
    check(R.storm_total(flagged)[:2] == (7, 70.0) and R.reported(flagged[-1], "PRCP") == ""
          and R.reported(flagged[0], "PRCP") == "100",
          "a value with a quality flag is not counted")
    check(raises(R.storm_total, [{"DATE": "2013-09-09", "PRCP": "T"}]),
          "a value that is not a number stops")
    check(not R.used(8, False) and not R.used(7, True) and R.used(8, True),
          "used: the 8 dates covered, each once")
    with tempfile.TemporaryDirectory() as d:
        folder = Path(d) / "rain" / "rain"
        folder.mkdir(parents=True)
        # three grids of 2 x 3 cells of 100 m, held 1 h and 2 h; the last
        # one ends the run. North row first in the files.
        head = "ncols 3\nnrows 2\nxllcorner 1000\nyllcorner 5000\ncellsize 100\n"
        for name, rows_ in (("a.asc", "1 2 3\n4 5 6\n"), ("b.asc", "10 10 10\n20 20 20\n"),
                            ("c.asc", "99 99 99\n99 99 99\n")):
            (folder / name).write_text(head + rows_)
        (folder / "index.txt").write_text("0 a.asc\n3600 b.asc  # second\n10800 c.asc\n")
        h, g = R.case_rain(d)
        # south row: 4 5 6 for 1 h and 20 for 2 h; north row: 1 2 3 and 10
        check((g == np.array([[44.0, 45.0, 46.0], [21.0, 22.0, 23.0]])).all(),
              "case rain: each grid times the hours it holds, the last not counted, south first")
        check(R.value_at(h, g, 1250.0, 5050.0) == 46.0 and R.value_at(h, g, 1000.0, 5199.0) == 21.0,
              "the cell of a point: column from the west, row from the south")
        check(R.value_at(h, g, 999.0, 5050.0) is None and R.value_at(h, g, 1100.0, 5200.0) is None,
              "a point west or north of the grid has no cell")


def test_long_record():
    # Q = 3 exp(-t / 200) m3/s on 10 km2, every 0.25 h from -10 to 400 h
    t = np.arange(-10.0, 400.01, 0.25)
    q = 3.0 * np.exp(-t / 200.0)
    exact = 3.0 * 200.0 * (1.0 - np.exp(-1.5)) * 3600.0 / 1.0e4      # mm, 0 to 300 h
    check(abs(L.volume_mm(t, q, 10.0, 300.0) - exact) < 2e-6 * exact,
          "volume of an exponential recession against its integral")
    check(abs(L.volume_mm(t, q, 10.0, 300.0, 1.0) - (exact - 300.0 * 3600.0 / 1.0e4)) < 2e-6 * exact,
          "less a base flow of 1 m3/s: 108 mm fewer")
    # a constant 2 m3/s for 180.1 h on 10 km2, ends between two values
    check(abs(L.volume_mm(t, np.full(t.size, 2.0), 10.0, 180.1) - 2.0 * 180.1 * 0.36) < 1e-9,
          "the ends of the window are interpolated")
    # 2 m3/s up to 100 h and 10 m3/s after: the flow after the window is not counted
    step = np.where(t <= 100.0, 2.0, 10.0)
    check(abs(L.volume_mm(t, step, 10.0, 100.0) - 2.0 * 100.0 * 0.36) < 1e-9,
          "values after the end of the window are left out")
    check(raises(L.volume_mm, t, q, 10.0, 500.0), "a window past the record stops")
    check(abs(L.recession_time(t, q, 180.0, 300.0) - 200.0) < 1e-6,
          "recession time of Q0 exp(-t / 200): 200 h")
    check(L.recession_time(t, 1.0 + 0.001 * t + 10.0, 0.0, 100.0) == float("inf"),
          "a rising flow has no recession time")
    # values every 0.25 h but none from 100.25 to 149.75 h
    holed = t[(t <= 100.0) | (t >= 150.0)]
    check(L.longest_gap(holed, 0.0, 300.0) == 50.0 and L.longest_gap(holed, 120.0, 300.0) == 30.0
          and L.longest_gap(holed, 160.0, 300.0) == 0.25 and L.longest_gap(holed, 110.0, 140.0) == 30.0,
          "the longest time without a value in a window, cut at its ends")
    check(raises(L.recession_time, t, q, 399.9, 400.0)
          and raises(L.recession_time, t, q * 0.0, 0.0, 100.0),
          "two values, or a flow of 0, stop")


def test_run_volumes():
    """check_long_record.py --runs: the volumes of a run beside the record."""
    # 2 m3/s across the south up to 200 h and 5 after, 1 m3/s across the
    # east; 10 km2; lines at 0, 200 and 400 h only
    def log_of(hours, south, east):
        return dict(time=np.array(hours) * 3600.0, out_south=np.array(south) * 3600.0,
                    out_east=np.array(east) * 3600.0)
    log = log_of([0.0, 200.0, 400.0], [0.0, 400.0, 1400.0], [0.0, 200.0, 400.0])
    want = [(0.0, 180.0, 0.36 * 360.0), (180.0, 300.0, 0.36 * (40.0 + 500.0))]
    got = L.run_volumes(log, "south", 10.0)
    check(len(got) == 2 and np.allclose(got, want, rtol=1e-12),
          "the water of a run across the south, 0 to 180 and 180 to 300 h; 600 h is not reached")
    turned = dict(log, out_east=log["out_south"], out_south=log["out_east"])
    check(np.allclose(L.run_volumes(turned, "east", 10.0), want), "and across the east")
    for end in (180.0, 180.0 * (1.0 - 1.0e-10)):
        got = L.run_volumes(log_of([0.0, end], [0.0, 360.0], [0.0, 0.0]), "south", 10.0)
        check(len(got) == 1 and abs(got[0][2] - 129.6) < 1e-6, "a run that ends at 180 h has that window")
    bad = {"a side the log does not have": (log, "north"),
           "more water through another side": (log, "east"),
           "a run shorter than 180 h": (log_of([0.0, 179.0], [0.0, 1.0], [0.0, 0.0]), "south"),
           "a log that starts at 200 h": (log_of([200.0, 400.0], [400.0, 1400.0], [0.0, 0.0]), "south"),
           "a value that is not finite": (log_of([0.0, 200.0, 400.0], [0.0, float("nan"), 9.0],
                                                 [0.0, 0.0, 0.0]), "south"),
           "times that go back": (log_of([0.0, 200.0, 190.0, 400.0], [0.0, 1.0, 2.0, 3.0],
                                         [0.0] * 4), "south")}
    for what, (lg, side) in bad.items():
        check(raises(L.run_volumes, lg, side, 10.0), f"{what} stops")

    # the whole script on a record of 1.5 m3/s at 0 h, then 3 m3/s from
    # 0.25 h to 180 h and 2.5 m3/s after: the record less 1.5 m3/s
    hours = np.arange(0.0, 1272.25, 0.25)
    rec = np.where(hours == 0.0, 1.5, np.where(hours <= 180.0, 3.0, 2.5))
    event = [0.36 * (1.5 * 180.0 - 0.5 * 1.5 * 0.25), 0.36 * (1.0 * 120.0 + 0.5 * 0.5 * 0.25)]
    keep = L.usgs.load, L.usgs.series
    L.usgs.load = lambda *a: None
    L.usgs.series = lambda *a: (list(hours * 3600.0), list(rec), 0, None)

    def said_by(*args):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            stopped = stops(L.main, base + list(args))
        return stopped, out.getvalue().splitlines()
    try:
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / L.usgs.record_name("USGS-06718550", L.usgs.DISCHARGE, L.FROM, L.TO)).write_text("")
            base = ["--site", "USGS-06718550", "--area-km2", "10", "--rain-mm", "100", "--data", str(tmp)]
            run = tmp / "run_a"
            for d in (run, tmp / "empty", tmp / "other" / "run_a"):
                d.mkdir(parents=True)
            head = "# step time out_south out_east\n"
            lines = [f"{k} {t:.17g} {v:.17g} {e:.17g}\n" for k, (t, v, e) in
                     enumerate(zip(log["time"], log["out_south"], log["out_east"]))]
            (run / "water_balance.txt").write_text(head + "".join(lines))
            stopped, out = said_by("--runs", str(run), "--side", "south")
            rows = [ln.split() for ln in out if ln.startswith("run_a ")]
            check(not stopped and len(rows) == 2 and all(
                r[1:3] == ["%.0f" % w[0], "%.0f" % w[1]] and abs(float(r[3]) - w[2]) <= 0.00501
                and abs(float(r[4]) - e) <= 0.00501 for r, w, e in zip(rows, want, event)),
                "the printed rows: the run, and the record less its flow at 0 h, by hand")
            before = said_by()
            check(not before[0] and before[1] == out[:len(before[1])] and len(out) == len(before[1]) + 3,
                  "without --runs the rest is the same")
            (tmp / "other" / "run_a" / "water_balance.txt").write_text(head + "".join(lines)[:-9])
            for args, text in ((["--runs", str(run)], "--runs and --side go together"),
                               (["--side", "south"], "--runs and --side go together"),
                               (["--runs", str(run), str(tmp / "other" / "run_a"), "--side", "south"],
                                "same folder name"),
                               (["--runs", str(tmp / "empty"), "--side", "south"], "is missing"),
                               (["--runs", str(run), "--side", "east"], "is --side right?"),
                               (["--runs", str(tmp / "other" / "run_a"), "--side", "south"],
                                "line 4 is not complete")):
                stopped, out = said_by(*args)
                check(stopped and out[-1].startswith("check_long_record.py: FAIL") and text in out[-1],
                      f"stops and says: {text}")
    finally:
        L.usgs.load, L.usgs.series = keep


def main():
    for f in (test_rain_gauges, test_long_record, test_run_volumes,
              test_same_values_as_bear_creek, test_site, test_coarsen, test_run_domain_south,
              test_scores_south):
        f()
    print("test_north_clear_creek.py: all passed")


if __name__ == "__main__":
    main()
