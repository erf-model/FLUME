"""Tests of tools/prepare_soil_start.py and tools/flume_prep/soilstart.py.

The expected stores are worked out here from closed forms of the two stores
or by hand, not with the tool's own step. No network.
Run from the repository: python3 -m pytest tools/tests
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

from flume_prep import soilstart  # noqa: E402
from flume_prep.grid import PrepError, read_asc  # noqa: E402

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


def go(tmp_path, grids, *more, **kw):
    out = prepare_soil_start.run(prepare_soil_start.parse(
        argv(rain(tmp_path, grids), tmp_path / "out", *more, **kw)))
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
def test_a_day_of_rain_then_two_weeks_dry(tmp_path, returned):
    """Rain p for one day and then none; no evaporation. Leaving, the stores
    are the closed form of a constant input and then of draining."""
    p, t1, t2 = 1.0, DAY, 14 * DAY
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
    assert float(rec["lower_store_memory_max"]) == pytest.approx(math.exp(-14.0), rel=1.0e-4)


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
                   "--tolerance", "1000", percolation="0")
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


def test_rows_go_north_first():
    head = {"xllcorner": 0.0, "yllcorner": 0.0, "cellsize": 10.0}
    a = np.array([[1.0, 2.0], [3.0, 4.0]])
    x, y = np.array([5.0, 15.0, 5.0, 10.0]), np.array([15.0, 15.0, 5.0, 10.0 - 1e-9])
    assert soilstart.raster_on(head, a, x, y, "r").tolist() == [1.0, 2.0, 3.0, 2.0]


def test_the_written_layer_never_holds_more_than_its_capacity(tmp_path):
    s, _, _ = go(tmp_path, [(0, "10 10"), (7200, "0 0")], "--tolerance", "1000",
                 capacity="3.3333337", percolation="0")
    assert (s <= 3.3333337).all() and s == pytest.approx(3.333333, abs=1e-9)


def test_too_short_a_rain_stops(tmp_path):
    """The full layer of 100 mm still holds e^(-a t) of it after a day."""
    index = rain(tmp_path, [(0, "0 0"), (DAY, "0 0")])
    with pytest.raises(PrepError, match="differ by up to 61.9 mm after 1 days.*too short"):
        prepare_soil_start.run(prepare_soil_start.parse(argv(index, tmp_path / "out")))
    assert not (tmp_path / "out").exists()


def test_the_lower_store_counts_in_the_difference(tmp_path):
    """After 10 days the layers agree but the lower stores do not (k = 1000 h)."""
    index = rain(tmp_path, [(0, "0 0"), (20 * DAY, "0 0")])
    with pytest.raises(PrepError, match="still differ"):
        prepare_soil_start.run(prepare_soil_start.parse(
            argv(index, tmp_path / "out", return_time="1000", percolation="20")))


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
    ((), {"capacity": "none.asc"}, "--capacity none.asc: No such file"),
    (("--max-infiltration", "-2"), {}, "--max-infiltration -2: must be"),
    (("--evaporation", "-1"), {}, "--evaporation -1.0: must be"),
    (("--evaporation", "nan"), {}, "--evaporation nan: must be"),
    (("--depletion-fraction", "0.5"), {}, "needs --evaporation above 0"),
    (("--evaporation", "1", "--depletion-fraction", "1.1"), {}, "from 0 to 1"),
    (("--evaporation", "1"), {}, "--evaporation has nothing to act on"),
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
    ("-1 0", "a rate below 0"), ("nan 0", "has no value"), ("1", "does not cover")))
def test_rain_grid_faults(tmp_path, grid, message):
    index = rain(tmp_path, [(0, grid), (DAY, "0 0")])
    with pytest.raises(PrepError, match=message):
        prepare_soil_start.run(prepare_soil_start.parse(argv(index, tmp_path / "out")))


def test_nodata_under_the_grid_stops(tmp_path):
    index = rain(tmp_path, [(0, "0 0"), (DAY, "0 0")])
    (tmp_path / "c.asc").write_text(HEAD.format(4, 1, 500000, 10)
                                    + "NODATA_value -9999\n5 5 -9999 5\n")
    with pytest.raises(PrepError, match="has no value"):
        prepare_soil_start.run(prepare_soil_start.parse(
            argv(index, tmp_path / "out", capacity=str(tmp_path / "c.asc"))))
