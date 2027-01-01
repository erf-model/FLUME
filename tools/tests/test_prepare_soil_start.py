"""Tests of tools/prepare_soil_start.py and tools/flume_prep/soilstart.py.

The expected stores are worked out here from closed forms of the two stores
or by hand, not with the tool's own step. No network.
Run from the repository: python3 -m pytest tools/tests
"""
import math
import sys
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

from flume_prep import soilstart  # noqa: E402
from flume_prep.grid import Grid, PrepError, read_asc  # noqa: E402

import prepare_soil_start  # noqa: E402

HEAD = "ncols {}\nnrows {}\nxllcorner {}\nyllcorner 4400000\ncellsize {}\n"
DAY = 86400


def rain(folder, grids, cell=20, x0=500000):
    """A rain index of [(time, text of the rows)], rasters of `cell` m."""
    lines = []
    for n, (t, rows) in enumerate(grids):
        r = rows.splitlines()
        (folder / f"r{n}.asc").write_text(HEAD.format(len(r[0].split()), len(r), x0, cell)
                                          + rows + "\n")
        lines.append(f"{t} r{n}.asc   # grid {n}\n")
    (folder / "index.txt").write_text("# time (s), grid (mm/h)\n" + "".join(lines))
    return folder / "index.txt"


def argv(index, out, *more, capacity="100", percolation="2", return_time="24", deep="0"):
    """Four cells in a row, of 10 m."""
    return ["--crs", "EPSG:26913", "--lower", "500000", "4400000", "--cells", "4", "1",
            "--cell", "10", "--rain", str(index), "--out", str(out), "--capacity", capacity,
            "--percolation", percolation, "--return-time", return_time, "--deep-fraction",
            deep, *more]


def go(tmp_path, grids, *more, rain_cell=20, **kw):
    out = prepare_soil_start.run(prepare_soil_start.parse(
        argv(rain(tmp_path, grids, rain_cell), tmp_path / "out", *more, **kw)))
    s, g = (read_asc(out / f)[1][0] for f in ("soil_initial.asc", "soil_lower_initial.asc"))
    rec = {}
    for line in (out / "soil_start.txt").read_text().splitlines():
        k, _, v = line.partition(" ")
        rec[k] = v
    return s, g, rec


def drained(s0, a, b, t):
    """S and G at t of the two stores started from S = s0, G = 0."""
    return s0 * math.exp(-a * t), a * s0 * (math.exp(-a * t) - math.exp(-b * t)) / (b - a)


@pytest.mark.parametrize("returned", ("leaves", "soaks"))
def test_a_day_of_rain_then_four_days_dry(tmp_path, returned):
    """Rain p for one day and then none; no evaporation. Leaving, the stores
    are the closed form of a constant input and then of draining."""
    p, t1, t2 = 1.0, DAY, 5 * DAY
    s, g, rec = go(tmp_path, [(0, "1 1"), (t1, "0 0"), (t2, "0 0")], "--step", "60",
                   "--returned", returned, "--tolerance", "1000")
    a, b = 2.0 / 100.0 / 3600.0, 1.0 / (24.0 * 3600.0)
    r = p / 3600.0
    s1 = r / a * (1.0 - math.exp(-a * t1))
    g1 = r / b * (1.0 - math.exp(-b * t1)) - r * (math.exp(-a * t1)
                                                  - math.exp(-b * t1)) / (b - a)
    dt = t2 - t1
    s2, g2 = drained(s1, a, b, dt)
    g2 += g1 * math.exp(-b * dt)
    if returned == "leaves":
        assert s == pytest.approx(s2, rel=1.0e-3)
        assert g == pytest.approx(g2, rel=1.0e-3)
        assert float(rec["left_mm_mean"]) == pytest.approx(24.0 - s2 - g2, rel=1.0e-3)
    else:
        # nothing leaves the cell: all the rain is still in the stores
        assert s + g == pytest.approx(24.0, abs=2.0e-6)
        assert float(rec["left_mm_max"]) == 0.0
    assert float(rec["water_error_mm"]) < 1.0e-9


def test_a_full_layer_sheds_the_rest(tmp_path):
    """No percolation, 20 mm of room, 30 mm of rain: 10 mm run off."""
    s, g, rec = go(tmp_path, [(0, "10 10"), (3 * 3600, "0 0")], capacity="20",
                   percolation="0", *("--tolerance", "1000"))
    assert s == pytest.approx(20.0, abs=1e-6) and (g == 0.0).all()
    assert float(rec["runoff_mm_mean"]) == pytest.approx(10.0)


def test_no_soil_layer_holds_nothing(tmp_path):
    s, g, rec = go(tmp_path, [(0, "10 10"), (7200, "0 0")], capacity="0")
    assert (s == 0.0).all() and (g == 0.0).all()
    assert float(rec["runoff_mm_mean"]) == pytest.approx(20.0)


def test_infiltration_limit(tmp_path):
    """8 mm/h on ground that takes 3 mm/h, 5 h: 15 mm in, 25 mm off."""
    s, _, rec = go(tmp_path, [(0, "8 8"), (5 * 3600, "0 0")], "--max-infiltration", "3",
                   "--tolerance", "1000", "--step", "600", percolation="0")
    assert s == pytest.approx(15.0, abs=1e-6)
    assert float(rec["runoff_mm_mean"]) == pytest.approx(25.0)


@pytest.mark.parametrize("p,want", ((None, 40.0), (1.0, 28.0), (0.0, 40.0 * math.exp(-0.12)),
                                    (0.65, 35.0 * math.exp(-7.0 / 35.0))))
def test_evaporation(tmp_path, p, want):
    """40 mm in an hour, then 24 h dry at 0.5 mm/h, no percolation, C = 100:
    the whole 12 mm at p = 1, e^(-12/100) at p = 0, 5 mm down to the limit
    of 35 mm and then e^(-7/35) at p = 0.65, and none without p."""
    grids = [(0, "40 40"), (3600, "0 0"), (25 * 3600, "0 0")]
    more = ["--evaporation", "0.5", "--tolerance", "1000", "--step", "3600"]
    more += ["--returned", "soaks"] if p is None else ["--depletion-fraction", str(p)]
    s, _, rec = go(tmp_path, grids, *more, percolation="0")
    if p is None:
        assert s == pytest.approx(40.0)
        return
    # the hour of rain also has its demand of 0.5 mm: from 40 mm on
    after = {1.0: 39.5, 0.0: 40.0 * math.exp(-0.005), 0.65: 39.5}[p]
    limit = (1.0 - p) * 100.0
    full = min(max(after - limit, 0.0), 12.0)
    exact = after - full if full == 12.0 else min(after, limit) * math.exp(
        -(12.0 - full) / limit)
    assert s == pytest.approx(exact, abs=2e-6)
    assert abs(exact - want) < 0.6
    assert float(rec["evaporated_mm_mean"]) == pytest.approx(40.0 - exact, abs=1e-4)


def test_returned_water_evaporates_first_when_it_soaks(tmp_path):
    """Return below the evaporation rate: with soaks all of it evaporates at
    the surface, and the soil layer (no depletion fraction) loses none."""
    _, g, rec = go(tmp_path, [(0, "5 5"), (3600, "0 0"), (4 * DAY, "0 0")], "--returned",
                   "soaks", "--evaporation", "5", "--tolerance", "1000", return_time="240")
    s0 = 5.0
    a, b = 2.0 / 100.0 / 3600.0, 1.0 / (240.0 * 3600.0)
    s, g_want = drained(s0, a, b, 4 * DAY - 1800)
    assert g == pytest.approx(g_want, rel=5e-3)
    assert float(rec["evaporated_mm_mean"]) == pytest.approx(s0 - s - g_want, rel=1e-2)


def table(tmp_path, *lines):
    path = tmp_path / "evaporation.txt"
    path.write_text("# time rate\n" + "".join(f"{t} {r}  # mm/h\n" for t, r in lines))
    return "--evaporation-file", str(path)


def test_a_year_by_hand(tmp_path):
    """A layer that does not drain, in mm a day. Winter, 120 days: rain 0.48, evaporation 0.24:
    +28.8. Summer, 120 days: no rain, 1.2: -144, so a layer of 100 is dry from any start.
    Autumn, 125 days: rain 0.72, evaporation 0.24: +60. The mean rate of the year (0.56) would
    leave 20."""
    year = [(0, "0.02 0.02"), (120 * DAY, "0 0"), (240 * DAY, "0.03 0.03"), (365 * DAY, "0 0")]
    dry = table(tmp_path, (0, 0.01), (120 * DAY, 0.05), (240 * DAY, 0.01), (365 * DAY, 0.01))
    s, g, rec = go(tmp_path, year, *dry, "--depletion-fraction", "0", "--step", "86400",
                   "--tolerance", "1000",
                   percolation="0", return_time="24")
    # With p = 0 the layer dries as exp(-demand / C) after the demand of each step.
    x = 0.0
    for day in range(365):
        r, e = (0.48, 0.24) if day < 120 else (0.0, 1.2) if day < 240 else (0.72, 0.24)
        x = (x + r) * math.exp(-e / 100.0)
    assert s == pytest.approx(x, abs=1e-5)
    s, g, rec = go(tmp_path, year, *dry, "--depletion-fraction", "1", "--step", "86400",
                   percolation="0", return_time="24")
    assert s == pytest.approx(60.0, abs=1e-6) and g == pytest.approx(0.0, abs=1e-6)
    assert float(rec["empty_to_full_max_mm"]) < 1e-9
    assert float(rec["evaporated_mm_mean"]) == pytest.approx(57.6 + 90.0 - 60.0, abs=1e-3)
    assert rec["evaporation"].split()[:2] == [f"{(120 * 0.01 + 120 * 0.05 + 125 * 0.01) / 365:.6g}",
                                              "mean_of"]


def test_two_starts_meet_after_two_years_not_one(tmp_path):
    """A return time of 1604 h and layers of 412 mm: the lower store forgets its start as
    exp(-t / k), so a year leaves more than 1 mm of it and two years do not."""
    for years, ok in ((1, False), (2, True)):
        grids = [(0, "0 0"), (years * 365 * DAY, "0 0")]
        kw = dict(capacity="412", percolation="2", return_time="1604", deep="0.9")
        a, b, t = 2.0 / 412.0, 1.0 / 1604.0, years * 8760.0
        left = 412.0 * math.exp(-b * t) * (1.0 + a / (a - b))
        if ok:
            _, g, rec = go(tmp_path, grids, "--step", "86400", **kw)
            assert float(rec["empty_to_full_max_mm"]) == pytest.approx(left, rel=1e-4)
        else:
            assert left > 1.0
            with pytest.raises(PrepError, match="still differ by up to"):
                go(tmp_path, grids, "--step", "86400", **kw)


def test_the_table_is_averaged_over_a_step(tmp_path):
    """Steps of 6 h over a table that changes inside them, from a time before 0."""
    dry = table(tmp_path, (-7200, 1), (3600, 3), (10800, 0), (21600, 2), (43200, 9))
    s, _, rec = go(tmp_path, [(0, "4 4"), (43200, "0 0")], *dry, "--depletion-fraction", "1",
                   "--step", "21600", "--tolerance", "1000", percolation="0")
    assert s == pytest.approx(48.0 - (1 + 6 + 0) - 12.0, abs=2e-6)
    assert float(rec["evaporation"].split()[0]) == pytest.approx(19.0 / 12.0, rel=1e-5)


def test_each_step_has_its_own_rate(tmp_path):
    """Two steps of 6 h in one rain grid of 4 mm/h: the first evaporates all it has, the
    second nothing. With the mean rate of the 12 h both would end dry."""
    dry = table(tmp_path, (0, 10), (21600, 0), (43200, 0))
    s, _, _ = go(tmp_path, [(0, "4 4"), (43200, "0 0")], *dry, "--depletion-fraction", "1",
                 "--step", "21600", "--tolerance", "1000", percolation="0")
    assert s == pytest.approx(24.0, abs=2e-6)


def test_a_table_of_one_rate_is_the_rate(tmp_path):
    grids, more = [(0, "3 1"), (DAY, "0 0"), (3 * DAY, "0 0")], ("--depletion-fraction", "0.4",
                                                               "--tolerance", "1000")
    one = go(tmp_path, grids, "--evaporation", "0.2", *more)[:2]
    two = go(tmp_path, grids, *table(tmp_path, (0, 0.2), (3 * DAY, 7)), *more)[:2]
    assert all((a == b).all() for a, b in zip(one, two)) and one[0].max() > 5.0


@pytest.mark.parametrize("lines,message", (
    ([(0, 1)], "do not cover the rain"),
    ([(0, 1), (DAY - 1, 1)], "its times, 0 to 86399 s, do not cover the rain, 0 to 86400 s"),
    ([(1, 1), (DAY, 1)], "do not cover"),
    ([(0, -1), (DAY, 1)], "line 2 is not a time"),
    ([(0, "nan"), (DAY, 1)], "line 2 is not a time"),
    ([(0, 1), (DAY, "inf")], "line 3 is not a time"),
    ([(0, 1), (DAY, "1 1")], "line 3 is not a time"),
    ([(0, 1), (0, 1)], "line 3: the times must rise"),
    ([], "no time and rate"),
))
def test_table_faults(tmp_path, lines, message):
    with pytest.raises(PrepError, match=message):
        go(tmp_path, [(0, "0 0"), (DAY, "0 0")], *table(tmp_path, *lines),
           "--depletion-fraction", "1", "--tolerance", "1000")


@pytest.mark.parametrize("text,times", (
    (b"0 1\r\n86400\t1e0\r\n", [0, DAY]), (b"  0 +1.\n\x0b86400 .5 # \xe9\n", [0, DAY]),
    (b"0 1 # a\r0 5\x0c0 6\xc2\x850 7\xe2\x80\xa80 8\n86400 1", [0, DAY]),
    (b"0 1\n86_400 1\n", None), (b"0 1\r86400 1\r", None), (b"0\xc2\xa01\n86400 1\n", None),
    (b"0 1\n\xd9\xa18 1\n", None), (b"\xef\xbb\xbf0 1\n86400 1\n", None), (b"0 1\n0x10 1\n", None),
))
def test_the_table_is_read_as_flume_reads_it(tmp_path, text, times):
    """Line ends, blanks, comments and numbers as parse_table of Source/FLUME_TimeTable.cpp."""
    (tmp_path / "e.txt").write_bytes(text)
    if times is None:
        with pytest.raises(PrepError, match="is not a time"):
            soilstart.Evaporation(path=tmp_path / "e.txt")
    else:
        assert soilstart.Evaporation(path=tmp_path / "e.txt").time == times


def test_the_table_is_not_replaced_and_not_given_twice(tmp_path):
    grids = [(0, "0 0"), (DAY, "0 0")]
    (tmp_path / "out").mkdir()
    path = tmp_path / "out" / "soil_start.txt"
    path.write_text(f"0 1\n{DAY} 1\n")
    with pytest.raises(PrepError, match="would replace the input"):
        go(tmp_path, grids, "--evaporation-file", str(path), "--depletion-fraction", "1")
    with pytest.raises(PrepError, match="gone: No such file"):
        go(tmp_path, grids, "--evaporation-file", "gone", "--depletion-fraction", "1")
    with pytest.raises(PrepError, match="--evaporation-file has nothing to act on"):
        go(tmp_path, grids, *table(tmp_path, (0, 1), (DAY, 1)))
    with pytest.raises(SystemExit):
        go(tmp_path, grids, *table(tmp_path, (0, 1), (DAY, 1)), "--evaporation", "1")


@pytest.mark.parametrize("days,rates,stop,message", (
    ((0, 1, 2, 3), (0, 1, 2, 3), 3, None),
    ((0, 1, 3), (0, 1, 2, 3), 3, "--rain .*the entry of 86400 s holds for 172800 s"),
    ((0, 1, 2), (0, 1, 2, 3), 3, None),
    ((0, 1, 2), (0, 1, 2, 4), 4, "--rain .*the entry of 172800 s holds for 172800 s"),
    ((0, 1, 2, 3), (0, 2, 3), 3, "--evaporation-file .*the entry of 0 s holds for 172800 s"),
    ((0, 1, 2, 9), (-5, 1, 2, 3), 3, None),
))
def test_a_missing_day_stops(tmp_path, days, rates, stop, message):
    """--longest-hold of a day: days of rain and of evaporation that are not there."""
    args = ([(d * DAY, "0 0") for d in days], *table(tmp_path, *((d * DAY, 1) for d in rates)),
            "--depletion-fraction", "1", "--longest-hold", str(DAY), "--stop-time",
            str(stop * DAY), "--tolerance", "1000")
    if message is None:
        assert go(tmp_path, *args)[2]["longest_hold"] == "86400.0"
    else:
        with pytest.raises(PrepError, match=message):
            go(tmp_path, *args)


def test_equal_rates_of_the_two_stores(tmp_path):
    """P / C = 1 / k: G = a S0 t e^(-a t) with the returned water leaving."""
    s, g, _ = go(tmp_path, [(0, "36000 36000"), (1, "0 0"), (DAY + 1, "0 0")], "--tolerance",
                 "1000", return_time="50")
    at = 24.0 / 50.0
    assert s == pytest.approx(10.0 * math.exp(-at), rel=1e-4)
    assert g == pytest.approx(10.0 * at * math.exp(-at), rel=1e-4)


def test_a_thin_layer_under_strong_evaporation(tmp_path):
    """A full layer of 1 mm, p = 0, a demand of 5 mm in one step: e^(-5) mm."""
    s, _, _ = go(tmp_path, [(0, "3600 3600"), (1, "0 0"), (3601, "0 0")], "--evaporation", "5",
                 "--depletion-fraction", "0", "--step", "3600", "--tolerance", "1000",
                 capacity="1", percolation="0")
    assert s == pytest.approx(math.exp(-5.0 * 3601.0 / 3600.0), abs=2e-6)


def test_returned_water_that_leaves_does_not_evaporate(tmp_path):
    """The soil layer meets the whole demand of 1 mm/h; the balance closes."""
    s, _, rec = go(tmp_path, [(0, "20 20"), (3600, "0 0"), (11 * 3600, "0 0")], "--tolerance",
                   "1000", "--evaporation", "1", "--depletion-fraction", "1", return_time="1")
    assert float(rec["evaporated_mm_mean"]) == pytest.approx(11.0, abs=1e-6)
    assert float(rec["left_mm_mean"]) > 1.0 and float(rec["water_error_mm"]) < 1e-9


def test_deep_loss(tmp_path):
    _, _, rec = go(tmp_path, [(0, "5 5"), (3600, "0 0"), (4 * DAY, "0 0")], "--tolerance",
                   "1000", deep="0.25")
    assert float(rec["deep_loss_mm_mean"]) == pytest.approx(
        float(rec["left_mm_mean"]) / 3.0, rel=1e-5)


def test_rain_cells_and_soil_grids_go_to_the_right_cells(tmp_path):
    """Rain cells of 20 m, the capacity on 10 m, a return time per cell."""
    (tmp_path / "c.asc").write_text(HEAD.format(4, 1, 500000, 10) + "0 50 50 5\n")
    s, _, _ = go(tmp_path, [(0, "10 2"), (3600, "0 0")], "--tolerance", "1000",
                 capacity=str(tmp_path / "c.asc"), percolation="0")
    assert s == pytest.approx([0.0, 10.0, 2.0, 2.0], abs=1e-6)


def raster(tmp_path, text):
    (tmp_path / "a.asc").write_text(text)
    return soilstart.Raster(tmp_path / "a.asc", "--capacity")


@pytest.mark.parametrize("corner", (
    "xllcorner 0\nyllcorner 0\ncellsize 10\n", "xllcenter 5\nyllcenter 5\ncellsize 10\n",
    "XLLCORNER 0\nyllcorner 0\ndx 10\ndy 10\nNODATA_value -9\n"))
def test_the_grids_flume_reads(tmp_path, corner):
    """Rows north first; corner or centre; dx and dy; values over any lines."""
    r = raster(tmp_path, "\nncols 2\nnrows 2\n" + corner + "1\n2 3\n4\n")
    grid = Grid("EPSG:26913", 0.0, 0.0, 2, 2, 10.0)
    assert r.held(grid).tolist() == [[1.0, 2.0], [3.0, 4.0]]
    assert r.mean(r.mean_weights(grid)).tolist() == [[1.0, 2.0], [3.0, 4.0]]


def test_a_centre_on_an_edge_takes_the_cell_above(tmp_path):
    """Raster cells of half the size: the centres are on their edges."""
    r = raster(tmp_path, "ncols 4\nnrows 2\nxllcorner 0\nyllcorner 0\ncellsize 5\n"
                         "1 2 3 4\n5 6 7 8\n")
    assert r.held(Grid("EPSG:26913", 0.0, 0.0, 2, 1, 10.0)).tolist() == [[2.0, 4.0]]


def test_a_centre_near_an_edge_and_one_off_it_by_rounding(tmp_path):
    """0.1 m below an edge is the cell below it. Centres of cells of 0.3 m
    that lie on the edges of a 0.15 m raster take the cell above, although the
    division gives some of them a last digit less."""
    text = "ncols {}\nnrows {}\nxllcorner {}\nyllcorner 0\ncellsize {}\n{}\n"
    r = raster(tmp_path, text.format(3, 1, -4.9, 10, "1 2 3"))
    assert r.held(Grid("EPSG:26913", 0.0, 0.0, 2, 1, 10.0)).tolist() == [[1.0, 2.0]]
    n = 300
    row = " ".join(map(str, range(2 * n)))
    r = raster(tmp_path, text.format(2 * n, 2, 0, 0.15, row + " 0" * 2 * n))
    got = r.held(Grid("EPSG:26913", 0.0, 0.0, n, 1, 0.3))
    assert got[0].tolist() == [2 * i + 1 for i in range(n)]


@pytest.mark.parametrize("cell,row,want", (
    (15, "0 12 0", [0.0, 60.0, 120.0, 0.0]),
    (5, "0 12 0 12 0 12 0 12\n0 12 0 12 0 12 0 12", [60.0] * 4),
    (40, "12", [120.0] * 4)))
def test_rain_is_averaged_over_the_cell(tmp_path, cell, row, want):
    """10 h at 12 mm/h on part of each cell; FLUME gives the same."""
    s, _, _ = go(tmp_path, [(0, row), (36000, row)], "--tolerance", "1000", rain_cell=cell,
                 capacity="1000", percolation="0")
    assert s == pytest.approx(want, abs=1e-6)


@pytest.mark.parametrize("text,message", (
    ("ncols 2\nnrows 1\nxllcorner nan\nyllcorner 0\ncellsize 10\n1 2\n",
     "no finite number"),
    ("ncols 2\nncols 2\nnrows 1\nxllcorner 0\nyllcorner 0\ncellsize 10\n1 2\n",
     "given twice"),
    ("ncols 2.5\nnrows 1\nxllcorner 0\nyllcorner 0\ncellsize 10\n1 2\n", "header needs"),
    ("ncols 2\nnrows 1\nyllcorner 0\ncellsize 10\n1 2\n", "header needs"),
    ("ncols 2\nnrows 1\nxllcorner 0\nyllcorner 0\ncellsize 0\n1 2\n", "header needs"),
    ("ncols 2\nnrows 1\nxllcorner 0\nyllcorner 0\ndx 10\n1 2\n", "header needs"),
    ("ncols 2\nnrows 1\nxllcorner 0\nyllcorner 0\ncellsize 10\n1 2 3\n", "3 values for"),
    ("ncols 2\nnrows 1\nxllcorner 0\nyllcorner 0\ncellsize 10\n1 x\n", "not an ESRI"),
    ("ncols", "no finite number"), ("", "header needs")))
def test_grid_faults(tmp_path, text, message):
    with pytest.raises(PrepError, match=message):
        raster(tmp_path, text)


@pytest.mark.parametrize("x0,y0", ((-1.0, 0.0), (1.0, 0.0), (0.0, -1.0), (0.0, 1.0)))
def test_a_raster_short_on_any_side_stops(tmp_path, x0, y0):
    r = raster(tmp_path, f"ncols 2\nnrows 2\nxllcorner {x0}\nyllcorner {y0}\ncellsize 10\n"
                         "1 2\n3 4\n")
    with pytest.raises(PrepError, match="does not cover"):
        r.held(Grid("EPSG:26913", 0.0, 0.0, 2, 2, 10.0))


@pytest.mark.parametrize("text", ("3.3333337", "304.21999999999997", "19.919999999999998",
                                  "565.4399999999999"))
def test_the_written_layer_never_holds_more_than_its_capacity(tmp_path, text):
    """Full layers; the last three are just below a number of six decimals."""
    s, _, _ = go(tmp_path, [(0, "1000 1000"), (7200, "0 0")], "--tolerance", "1000",
                 capacity=text, percolation="0")
    assert (s <= float(text)).all() and s == pytest.approx(float(text), abs=1.1e-6)


def test_too_short_a_rain_stops(tmp_path):
    """The full layer of 100 mm still holds e^(-a t) of it after a day."""
    index = rain(tmp_path, [(0, "0 0"), (DAY, "0 0")])
    with pytest.raises(PrepError, match="differ by up to 61.9 mm after 1 days.*too short"):
        prepare_soil_start.run(prepare_soil_start.parse(argv(index, tmp_path / "out")))
    assert not (tmp_path / "out").exists()


def test_the_unknown_lower_store_counts_in_the_difference(tmp_path):
    """No rain, 20 days, k = 1000 h: the full start has 100 mm in each store."""
    index = rain(tmp_path, [(0, "0 0"), (20 * DAY, "0 0")])
    a, b, t = 20.0 / 100.0 / 3600.0, 1.0 / (1000.0 * 3600.0), 20 * DAY
    want = drained(100.0, a, b, t)[1] + 100.0 * math.exp(-b * t)
    with pytest.raises(PrepError, match=f"still differ by up to {want:.3g} mm"):
        prepare_soil_start.run(prepare_soil_start.parse(
            argv(index, tmp_path / "out", return_time="1000", percolation="20")))


def test_a_cell_with_no_layer_still_has_a_lower_store(tmp_path):
    """The full start gives every cell the largest capacity of the grid."""
    (tmp_path / "c.asc").write_text(HEAD.format(4, 1, 500000, 10) + "0 0 0 50\n")
    (tmp_path / "k.asc").write_text(HEAD.format(4, 1, 500000, 10) + "1000 1000 1000 0.001\n")
    index = rain(tmp_path, [(0, "0 0"), (DAY, "0 0")])
    with pytest.raises(PrepError, match=f"up to {50.0 * math.exp(-0.024):.3g} mm"):
        prepare_soil_start.run(prepare_soil_start.parse(
            argv(index, tmp_path / "out", return_time=str(tmp_path / "k.asc"),
                 percolation="1000", capacity=str(tmp_path / "c.asc"))))


def test_the_index_is_read_beside_its_link(tmp_path):
    """A link to an index takes the grids beside the link, as FLUME does."""
    (tmp_path / "far").mkdir()
    rain(tmp_path / "far", [(0, "9 9"), (3600, "0 0")])
    rain(tmp_path, [(0, "4 4"), (3600, "0 0")])
    (tmp_path / "index.txt").unlink()
    (tmp_path / "index.txt").symlink_to(tmp_path / "far" / "index.txt")
    out = prepare_soil_start.run(prepare_soil_start.parse(
        argv(tmp_path / "index.txt", tmp_path / "out", "--tolerance", "1000", percolation="0")))
    assert read_asc(out / "soil_initial.asc")[1][0] == pytest.approx(4.0, abs=1e-6)


def test_the_capacity_used_is_written_and_named(tmp_path):
    """On the run's cells, every digit; only when --capacity is a grid."""
    (tmp_path / "c.asc").write_text(HEAD.format(2, 1, 500000, 20) + "304.21999999999997 5\n")
    go(tmp_path, [(0, "0 0"), (DAY, "0 0")], "--tolerance", "1000",
       capacity=str(tmp_path / "c.asc"))
    out = (tmp_path / "out").resolve()
    assert read_asc(out / "soil_capacity.asc")[1][0].tolist() == [304.21999999999997] * 2 + [5] * 2
    line = f'flume.soil_water.capacity_file = "{out / "soil_capacity.asc"}"\n'
    assert line in (out / "soil_start.inputs").read_text()
    go(tmp_path, [(0, "0 0"), (DAY, "0 0")], "--tolerance", "1000")
    assert "capacity_file" not in (out / "soil_start.inputs").read_text()
    assert not (out / "soil_capacity.asc").exists()


def test_out_that_cannot_take_the_files(tmp_path):
    index = rain(tmp_path, [(0, "0 0"), (DAY, "0 0")])

    def stops(out, message, **kw):
        with pytest.raises(PrepError, match=message):
            prepare_soil_start.run(prepare_soil_start.parse(argv(index, out, **kw)))
    (tmp_path / "file").write_text("")
    stops(tmp_path / "file", "an existing file")
    stops(tmp_path / "file" / "sub", "not a directory")
    stops(tmp_path / 'a"b', "double quote")
    case = tmp_path / "case"
    case.mkdir()
    (case / "soil_initial.asc").write_text(HEAD.format(4, 1, 500000, 10) + "5 5 5 5\n")
    stops(case, "would replace the input", capacity=str(case / "soil_initial.asc"))
    stops(case, "not a complete set")


def test_a_failure_between_the_renames_leaves_no_deck_and_no_record(tmp_path, monkeypatch):
    args = [(0, "0 0"), (DAY, "0 0")], "--tolerance", "1000"
    go(tmp_path, *args)
    replace, done = Path.replace, []

    def fails(self, to):
        done.append(to)
        if len(done) == 2:
            raise OSError("disk")
        return replace(self, to)
    monkeypatch.setattr(Path, "replace", fails)
    with pytest.raises(OSError):
        go(tmp_path, *args)
    assert sorted(p.name for p in (tmp_path / "out").iterdir()) == ["soil_initial.asc",
                                                                   "soil_lower_initial.asc"]


def test_stop_time_cuts_and_extends_the_rain(tmp_path):
    grids = [(0, "4 4"), (7200, "4 4")]
    more = ("--tolerance", "1000")
    for stop, want in (("3600", 4.0), ("10800", 12.0)):
        s, _, _ = go(tmp_path, grids, "--stop-time", stop, *more, percolation="0")
        assert s == pytest.approx(want, abs=1e-6)


def test_the_deck_names_the_files(tmp_path):
    go(tmp_path, [(0, "0 0"), (60 * DAY, "0 0")])
    deck = (tmp_path / "out" / "soil_start.inputs").read_text()
    out = (tmp_path / "out").resolve()
    assert f'flume.soil_water.initial_file = "{out / "soil_initial.asc"}"\n' in deck
    assert (f'flume.soil_water.lower_initial_file = "{out / "soil_lower_initial.asc"}"\n'
            in deck)
    assert sorted(p.name for p in out.iterdir()) == [
        "soil_initial.asc", "soil_lower_initial.asc", "soil_start.inputs", "soil_start.txt"]


@pytest.mark.parametrize("more,kw,message", (
    ((), {"capacity": "-1"}, "--capacity -1: must be finite, at least 0"),
    ((), {"capacity": "inf"}, "--capacity inf: must be finite"),
    ((), {"percolation": "-1"}, "--percolation -1: must be"),
    ((), {"return_time": "0"}, "--return-time 0: must be finite, above 0"),
    ((), {"deep": "1.5"}, "--deep-fraction 1.5: must be .* at most 1"),
    ((), {"capacity": " "}, "--capacity: neither a value nor a grid"),
    ((), {"capacity": "1e-9", "percolation": "1e33"}, "which FLUME refuses"),
    (("--step", "1e-320"), {}, "--step .*: more than"),
    ((), {"capacity": "none.asc"}, "--capacity none.asc: No such file"),
    (("--max-infiltration", "-2"), {}, "--max-infiltration -2: must be"),
    (("--evaporation", "-1"), {}, "--evaporation -1.0: must be"),
    (("--evaporation", "nan"), {}, "--evaporation nan: must be"),
    (("--depletion-fraction", "0.5"), {}, "needs --evaporation above 0"),
    (("--evaporation", "1", "--depletion-fraction", "1.1"), {}, "from 0 to 1"),
    (("--evaporation", "1"), {}, "--evaporation has nothing to act on"),
    (("--longest-hold", "0"), {}, "--longest-hold 0.0: must be"),
    (("--longest-hold", "nan"), {}, "--longest-hold nan: must be"),
    (("--step", "0"), {}, "--step 0.0: must be"),
    (("--stop-time", "0"), {}, "--stop-time 0.0: must be"),
    (("--tolerance", "-1"), {}, "--tolerance -1.0: must be"),
))
def test_options_out_of_range(tmp_path, more, kw, message):
    index = rain(tmp_path, [(0, "0 0"), (60 * DAY, "0 0")])
    with pytest.raises(PrepError, match=message):
        prepare_soil_start.run(prepare_soil_start.parse(
            argv(index, tmp_path / "out", *more, **kw)))


@pytest.mark.parametrize("text,message", (
    ("10 r0.asc\n", "the first time must be 0"),
    ("", "the first time must be 0"),
    ("0 r0.asc\n0 r0.asc\n", "line 2: the times must rise"),
    ("0 r0.asc\nx r0.asc\n", "line 2 is not a time"),
    ("0\n", "line 1 is not a time"),
    ("0 r0.asc\n", "give --stop-time"),
    ("0 gone.asc\n5 r0.asc\n", "No such file"),
))
def test_index_faults(tmp_path, text, message):
    rain(tmp_path, [(0, "1 1")])
    (tmp_path / "index.txt").write_text(text)
    with pytest.raises(PrepError, match=message):
        prepare_soil_start.run(prepare_soil_start.parse(
            argv(tmp_path / "index.txt", tmp_path / "out")))


@pytest.mark.parametrize("grid,message", (
    ("-1 0", "a rate below 0"), ("nan 0", "not a finite number"), ("1", "does not cover")))
def test_rain_grid_faults(tmp_path, grid, message):
    index = rain(tmp_path, [(0, grid), (DAY, "0 0")])
    with pytest.raises(PrepError, match=message):
        prepare_soil_start.run(prepare_soil_start.parse(argv(index, tmp_path / "out")))


def test_nodata_rain_stops_only_under_the_grid(tmp_path):
    for x0, bad in ((500000, True), (499960, False)):
        index = rain(tmp_path, [(0, "-9 1 1 1"), (DAY, "0 0 0 0")], x0=x0)
        f = tmp_path / "r0.asc"
        f.write_text(f.read_text().replace("-9 1", "NODATA_value -9\n-9 1"))
        run = prepare_soil_start.parse(argv(index, tmp_path / "out", "--tolerance", "1000"))
        if bad:
            with pytest.raises(PrepError, match="has no value"):
                prepare_soil_start.run(run)
        else:
            prepare_soil_start.run(run)


def test_nodata_under_the_grid_stops(tmp_path):
    index = rain(tmp_path, [(0, "0 0"), (DAY, "0 0")])
    (tmp_path / "c.asc").write_text(HEAD.format(4, 1, 500000, 10)
                                    + "NODATA_value -9999\n5 5 -9999 5\n")
    with pytest.raises(PrepError, match="has no value"):
        prepare_soil_start.run(prepare_soil_start.parse(
            argv(index, tmp_path / "out", capacity=str(tmp_path / "c.asc"))))
