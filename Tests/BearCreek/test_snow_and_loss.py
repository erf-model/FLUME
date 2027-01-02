#!/usr/bin/env python3
"""Unit tests of compare_snow_and_loss.py, with no download (CTest
bear_creek_snow_and_loss). Each is against values worked by hand, a closed form
or a record made with a known value. Exit 1 on the first failure. Needs numpy;
parts need pyproj, netCDF4 or rasterio and are skipped without them.
"""
import contextlib
import datetime as dt
import importlib.util
import io
import json
import math
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "tools")]
import compare_snow_and_loss as S  # noqa: E402

DAY = dt.timedelta(1)


def check(ok, what):
    if not ok:
        print(f"test_snow_and_loss.py: FAIL: {what}")
        sys.exit(1)
    print(f"ok  {what}")


def stops(f, *args):
    """The text of the PrepError of f(*args), or ''."""
    try:
        f(*args)
    except S.PrepError as e:
        return str(e)
    return ""


def has(module):
    found = importlib.util.find_spec(module) is not None
    if not found:
        print(f"skipped a part: needs {module}")
    return found


def run_main(*args):
    """(stopped, output)"""
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        try:
            S.main([str(x) for x in args])
        except SystemExit:
            return True, out.getvalue()
    return False, out.getvalue()


def test_snow_store():
    # snow at 1.5 C itself, which melts the same day; rain on snow; the last of it
    rain = np.array([10.0, 4.0, 3.0, 0.0, 0.0])
    warm = np.array([-2.0, 1.5, 2.0, 10.0, 10.0])
    water, passed = S.snow_store(rain[:, None], warm[:, None], 1.5, 2.0)
    check(np.allclose(water[:, 0], [10.0, 11.0, 7.0, 0.0, 0.0])
          and np.allclose(passed[:, 0], [0.0, 3.0, 7.0, 7.0, 0.0]), "the snow store by hand")
    two, _ = S.snow_store(np.stack([rain, rain], 1), np.stack([warm, warm - 20.0], 1), 1.5, 2.0)
    check(np.allclose(two[:, 0], water[:, 0]) and np.allclose(two[:, 1], rain.cumsum()),
          "columns on their own; no melt below 0 C")


def test_snow_scores():
    check(S.snow_gone(np.array([0.0, 9.0, 5.0, 2.54, 2.5, 8.0, 0.0])) == 4,
          "gone is the first day below 2.54 mm after the peak")
    check(S.snow_gone(np.array([0.0, 9.0, 5.0])) == 3, "snow that stays: the end of the record")
    wy = np.repeat([1999, 2000, 2001], 5)
    seen = np.array([0, 10, 20, 0, 0, 0, 10, 40, 10, 0, 7, 7, 7, 7, 7.0])
    model = np.array([0, 10, 30, 10, 0, 0, 10, 40, 0, 0, 0, 0, 0, 0, 0.0])
    season = np.ones(15, bool)
    season[[4, 9]] = False
    nse, peak, size, off = S.snow_scores(model, seen, wy, season, [1999, 2000])
    o = seen[[0, 1, 2, 3, 5, 6, 7, 8]]
    check(abs(nse - (1.0 - 300.0 / ((o - o.mean()) ** 2).sum())) < 1.0e-12
          and abs(peak - 35.0 / 30.0) < 1.0e-12 and (size, off) == (1.0, 0.0),
          "the scores of two years by hand, a third year not in them")


def test_lapse_rates():
    months = np.repeat(np.arange(1, 13), 2)
    z = np.array([2000.0, 2500.0, 3500.0])
    rate = -0.004 - 0.0002 * months
    t = 20.0 + rate[:, None] * z + np.tile([-1.0, 1.0], 12)[:, None]
    check(np.allclose(S.lapse_rates(months, t, z), -0.004 - 0.0002 * np.arange(1, 13)),
          "the lapse rate of each month")
    check("less than 100 m" in stops(S.lapse_rates, months, t, [2000.0, 2050.0, 2099.0]),
          "points of one height stop")


def test_leaking_store():
    # k = 24 h: day 1 fills, day 2 falls, on day 3 it is empty after ln(1 + G / L) days
    out = S.leaking_store(np.array([[10.0], [0.0], [0.0], [1.0]]), 2.0, 24.0)[:, 0]
    e = math.exp(-1.0)
    g1 = 8.0 * (1.0 - e)
    g2 = (g1 + 2.0) * e - 2.0
    check(np.allclose(out, [8.0 - g1, g1 - 2.0 - g2, g2 - 2.0 * math.log(1.0 + g2 / 2.0), 0.0],
                      atol=1.0e-12), "the store that leaks by hand, and no flow from less than "
                                     "the loss")
    rng = np.random.default_rng(3)
    recharge = np.where(rng.random((200, 3)) < 0.3, 6.0 * rng.random((200, 3)), 0.0)
    got = S.leaking_store(recharge, 0.7, 300.0)
    g, slow, n = np.zeros(3), np.zeros_like(recharge), 2000
    for i, r in enumerate(recharge):
        for _ in range(n):
            flow = g / 12.5
            slow[i] += flow / n
            g = np.maximum(g + (r - flow - 0.7) / n, 0.0)
    check((got == 0.0).any() and abs(got - slow).max() < 2.0e-3, "against small steps")


def test_laws():
    runoff, w = np.array([1.0, 0.0]), np.array([0.25, 0.75])
    out = np.array([[4.0, 0.4], [1.0, 2.0]])
    check(np.allclose(S.creek("share", 0.5, runoff, out, None, w, 24.0),
                      [1.0 + 0.5 * 1.3, 0.5 * 1.75])
          and np.allclose(S.creek("amount", 0.5, runoff, out, None, w, 24.0),
                          [1.0 + 0.25 * 3.5, 0.25 * 0.5 + 0.75 * 1.5]),
          "a share of all, and an amount from each cell by itself")
    # the recharge of step_stores feeds the same store: no loss, no difference
    rain = np.where(np.arange(900) % 9 == 0, 30.0, 0.0)[:, None] * np.ones(2)
    runoff, out, recharge = S.step_stores(rain, 0.0 * rain, np.array([0.0, 150.0]), w, 2.0, 1604.0)
    held = recharge.sum(0) - out.sum(0)
    check(held[0] == 0.0 and 1.0 < held[1] < 2.0 * 1604.0 and out[:, 0].max() == 0.0
          and abs(rain[:, 1].sum() - recharge[:, 1].sum()) < 150.0
          and abs(runoff.sum() - 0.25 * rain[:, 0].sum()) < 1.0e-6, "a cell with no layer sheds "
          "its rain, the other passes it down")
    demand = np.full_like(rain, 3.0)
    wet = S.step_stores(rain, demand, np.array([60.0, 150.0]), w, 2.0, 1604.0)
    check(np.allclose([wet[0], wet[1] @ w], S.dry.season_flow(
        rain[:, 0], demand[:, 0], 0, np.array([60.0, 150.0]), w, 2.0, 1604.0))
          and wet[1][:, 1].sum() < 0.9 * out[:, 1].sum(), "the columns are those of "
          "fit_dry_weather.py, with their evaporation")
    both = [S.creek(law, 0.0, runoff, out, recharge, w, 1604.0) for law in S.LAWS]
    check(np.allclose(both[0], both[1]) and abs(both[2] - both[0]).max() < 0.02 * both[0].max()
          and abs(both[2].sum() / both[0].sum() - 1.0) < 1.0e-4,
          "the three laws are one with no loss")


def made_record():
    """Flow of two columns over 2001 to 2009, with another loss in the even years."""
    days = S.days_of(2001, 2009)
    year, month = np.array([d.year for d in days]), np.array([d.month for d in days])
    rng = np.random.default_rng(5)
    base = 1.0 + 0.5 * np.sin(np.arange(len(days)) / 58.0) + 0.1 * (year - 2000)
    out = np.stack([base, 0.3 * base], 1) * (0.8 + 0.4 * rng.random((len(days), 1)))
    w, runoff = np.array([0.5, 0.5]), np.where(rng.random(len(days)) < 0.1, 0.5, 0.0)
    flows = {"share": lambda v: runoff + (1.0 - v) * (out @ w),
             "amount": lambda v: runoff + np.maximum(out - v, 0.0) @ w}
    return days, year, month, flows


def rows_of(lines):
    """{law: the words of its groups}"""
    return {line.split()[0]: [g.split() for g in line.split("|")] for line in lines
            if line.split()[0] in ("share", "amount", "share_given", "amount_given")}


def test_compare():
    days, year, month, flows = made_record()
    season = (month >= 4) & (month <= 10)
    even, odd = flows["amount"](0.4), flows["amount"](0.6)
    q = np.where(year % 2 == 0, even, odd)
    q[year == 2001] *= 5.0                     # the warm-up, not handed over
    q[year == 2004] *= 3.0                     # left out of the fit
    q[~season] *= 9.0
    q[(year == 2005) & (month < 8)] = np.nan   # 92 of 214 days
    q[(year == 2006) & (month == 5)] = np.nan
    fit = [y for y in range(2002, 2010) if y != 2004]
    lines = S.compare(days, q, fit, [2004], flows, [("amount", 0.5)], (dt.date(2002, 4, 1), 30))
    r = rows_of(lines)
    check(lines[0].startswith("year 2005 left out") and lines[1].startswith("years 6 "),
          "a year of few measured days gives no value")
    check([float(v) for v in r["amount"][0][1:3]] == [0.4, 0.6]
          and 0.4 < float(r["amount"][0][3]) < 0.6, "the amount of the even and the odd years")
    seen = season & np.isfinite(q)

    def error(model, years):
        return np.mean([abs(math.log(model[seen & (year == y)].sum() / q[seen & (year == y)].sum()))
                        for y in years])

    evens, odds = [2002, 2006, 2008], [2003, 2007, 2009]
    got = [float(v) for v in r["amount"][1]]
    every = float(r["amount"][0][3])
    want = [error(odd, evens), error(even, odds)]
    check(np.allclose(got[:2], want, atol=6.0e-4) and abs(got[2] - np.mean(want)) < 6.0e-4
          and abs(got[3] - error(flows["amount"](every), [2004])) < 2.0e-3 and got[3] > 0.9,
          "each half with the value of the other; the year left out with that of all")
    z = seen & np.isin(year, evens)
    nse = 1.0 - ((odd - q)[z] ** 2).sum() / ((q[z] - q[z].mean()) ** 2).sum()
    check(abs(float(r["amount"][2][0]) - nse) < 6.0e-4, "the daily NSE of the even years")
    s = [float(v) for v in r["share"][0][1:3]]
    share = [flows["share"](s[1]), flows["share"](s[0])]
    change = (error(odd, evens) + error(even, odds) - error(share[0], evens)
              - error(share[1], odds)) / 2.0
    lo, hi = (float(v) for v in r["amount"][4][1:3])
    check(abs(float(r["amount"][4][0]) - change) < 2.0e-3 and lo < change < hi
          and r["share"][4] == ["-"], "the change of the yearly error from the share's")
    k = days.index(dt.date(2002, 4, 1))
    model = flows["amount"](every)
    check(r["amount"][5] == ["window_mm", f"{model[k:k + 30].sum():.0f}", "gauge",
                             f"{q[k:k + 30].sum():.0f}", "measured_days", "30", "of", "30"],
          "the water of the window")
    k = days.index(dt.date(2006, 4, 21))
    late = rows_of(S.compare(days, q, fit, [2004], flows, window=(days[k], 20),
                             present=flows["amount"]))
    check(late["amount"][6] == ["window_mm", f"{model[k:k + 10].sum():.0f}", "gauge",
                                f"{q[k:k + 10].sum():.0f}", "measured_days", "10", "of", "20"],
          "a window over days with no flow: the measured ones on both sides")
    back = [float(v) for v in late["share"][5]]
    check(late["amount"][5][0] == "+0.000" and abs(back[0] + change) < 2.0e-3
          and back[1] < back[0] < back[2] and late["share"][4] == ["-"],
          "the change from the present law")
    order = sorted(evens + odds, key=lambda y: q[seen & (year == y)].sum())
    thirds = [seen & np.isin(year, order[n:n + 2]) for n in (0, 2, 4)]
    check(np.allclose([float(v) for v in r["amount"][3][:3]],
                      [model[t].sum() / q[t].sum() for t in thirds], atol=6.0e-3),
          "the driest, the middle and the wettest third")
    half = flows["amount"](0.5)
    t = seen & np.isin(year, evens + odds)
    check(float(r["amount_given"][2][1]) == round(half[t].sum() / q[t].sum(), 2)
          and abs(float(r["amount_given"][1][1]) - error(half, evens + odds)) < 6.0e-4,
          "a given value is scored as it is")
    check("fewer than 2 odd" in stops(S.compare, days, q, [2002, 2003, 2006], [], flows)
          .replace("2 even or 2 odd", "2 odd"), "one odd year stops")
    check("no loss closes it" in stops(S.compare, days, 0.001 * q, fit, [], flows),
          "less water than the runoff stops")
    r = rows_of(S.compare(days, 50.0 * q, fit, [], flows))
    check(r["amount"][0][1:4] == ["0.000"] * 3 and r["amount"][1][3] == "-",
          "more water than without a loss: 0; no year left out: -")


def test_resampled():
    lo, hi = S.resampled(np.full(9, 0.25))
    check(lo == hi == 0.25, "a change that is the same in every year has no range")
    lo, hi = S.resampled(np.random.default_rng(0).normal(0.0, 1.0, 400))
    check(abs((hi - lo) - 2 * 1.645 / 20.0) < 0.02, "the range of a mean of 400 draws")


def test_files():
    with tempfile.TemporaryDirectory() as tmp:
        t = Path(tmp)
        good = np.full((365, 2), 280.0)
        for name in ("tmmn", "tmmx", "pr"):
            np.save(S.weather_file(t, "0671", name, 2001), good + 10.0 * (name == "tmmx"))
        check(np.allclose(S.mean_temperature(t, "0671", 2001, 2001, 2), 11.85), "K to C, the mean "
              "of the lowest and the highest")
        check(np.allclose(S.read_weather(t, "0671", "pr", 2001, 2001, 2), 280.0), "mm as they are")
        check("365 of 3" in stops(S.read_weather, t, "0671", "pr", 2001, 2001, 3),
              "another number of points stops")
        check("run with --download" in stops(S.read_weather, t, "0671", "pr", 2001, 2002, 2),
              "a year that is missing stops")
        for bad in (np.nan, -1.0, 32767.0):
            v = good.copy()
            v[7, 1] = bad
            np.save(S.weather_file(t, "0671", "pr", 2001), v)
            check("a value is not" in stops(S.read_weather, t, "0671", "pr", 2001, 2001, 2),
                  f"{bad} mm stops")
        whole = S.weather_file(t, "0671", "tmmn", 2001).read_bytes()
        for part in (b"", whole[:-50]):
            S.weather_file(t, "0671", "pr", 2001).write_bytes(part)
            check("cannot be read" in stops(S.read_weather, t, "0671", "pr", 2001, 2001, 2),
                  f"a file of {len(part)} bytes stops, named")
        f = S.points_file(t, "0671")
        f.write_text("39.6 -105.4\n")
        check("a height" in stops(S.read_points, f), "a list with no heights stops")
        f.write_text("39.6000 -105.4000 2400.0\n")
        check(S.same_points(t, "0671", [(39.60000001, -105.4)]) == [(39.6, -105.4, 2400.0)]
              and "of other points" in stops(S.same_points, t, "0671", [(39.6, -105.5)]),
              "a list of other points stops")

        answer = [{"data": [{"stationElement": {"elementCode": "WTEQ", "storedUnitCode": "in"},
                             "values": [{"date": "2001-01-02", "value": 2.0},
                                        {"date": "2001-01-03", "value": None},
                                        {"date": "2002-06-01", "value": 1.0}]}]}]
        f = t / "s.json"
        f.write_text(json.dumps(answer))
        got = S.read_snow_water(f, S.days_of(2001, 2001)[:3])
        check(np.isnan(got[[0, 2]]).all() and got[1] == 50.8, "snow water, inches to mm")
        answer[0]["data"][0]["stationElement"]["storedUnitCode"] = "mm"
        f.write_text(json.dumps(answer))
        check("inches" in stops(S.read_snow_water, f, S.days_of(2001, 2001)), "another unit stops")
        f.write_text("[]")
        check("not an answer" in stops(S.read_snow_water, f, S.days_of(2001, 2001)),
              "an empty answer stops")


def test_yearly_file():
    if not has("netCDF4"):
        return
    import netCDF4
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp) / "pr_2001.nc"
        with netCDF4.Dataset(f, "w") as d:
            for name, v in (("day", np.arange(4.0)), ("lat", 49.4 - np.arange(6) / 24),
                            ("lon", -124.76667 + np.arange(5) / 24)):
                d.createDimension(name, v.size)
                d.createVariable(name, "f8", (name,))[:] = v
            v = d.createVariable("precipitation_amount", "u2", ("day", "lat", "lon"),
                                 fill_value=32767)
            v.scale_factor = 0.1
            d.set_auto_mask(True)
            v[:] = np.arange(4)[:, None, None] * 100.0 + np.arange(6)[:, None] * 10.0 + np.arange(5)
        points = [(49.4 - 4 / 24, -124.7667 + 1 / 24), (49.4 - 2 / 24, -124.7667 + 3 / 24)]
        got = S.take_points(f, "pr", points, 4)
        check(np.allclose(got, np.arange(4)[:, None] * 100.0 + [41.0, 23.0]),
              "the cells of two points, in the order of the points")
        check([S.nearest_cell(*p) for p in points] == [(4, 1), (2, 3)],
              "the same rows and columns for the heights")
        check("over 5 days" in stops(S.take_points, f, "pr", points, 5), "a short year stops")
        with netCDF4.Dataset(f, "a") as d:
            d["precipitation_amount"][2, 4, 1] = np.ma.masked
        check("no value on a day" in stops(S.take_points, f, "pr", points, 4),
              "a day with no value stops")
        check("no cell at" in stops(S.take_points, f, "pr", [(45.0, -124.0)], 4),
              "a point off the grid stops")


def test_heights():
    if not has("rasterio"):
        return
    import rasterio
    asked = []

    def fetch(url, path):
        asked.append(url)
        z = np.repeat(np.repeat(np.arange(6.0).reshape(2, 3) * 100.0, 60, 0), 60, 1)
        with rasterio.open(path, "w", driver="GTiff", width=180, height=120, count=1,
                           dtype="float32") as r:
            r.write(z.astype("float32"), 1)
    kept, S.dry.fetch = S.dry.fetch, fetch
    points = [(49.4 - 11 / 24, -124.76667 + 20 / 24), (49.4 - 10 / 24, -124.76667 + 22 / 24)]
    try:
        with tempfile.TemporaryDirectory() as tmp:
            check(S.cell_heights(points, Path(tmp)) == [300.0, 200.0], "the mean height of a cell")
    finally:
        S.dry.fetch = kept
    box = [float(v) for v in asked[0].split("bbox=")[1].split("&")[0].split(",")]
    check(np.allclose(box, [-124.76667 + 19.5 / 24, 49.4 - 11.5 / 24, -124.76667 + 22.5 / 24,
                            49.4 - 9.5 / 24]) and "size=180,120&" in asked[0],
          "the box of the cells is asked for")


def test_download():
    asked, points = [], [(39.6, -105.4), (39.64, -105.44)]
    kept = S.dry.fetch, S.cell_heights, S.take_points, S.importlib.util.find_spec
    most = []

    def fetch(url, path):
        asked.append(url.rsplit("/", 1)[1])
        if "2009" in url:
            raise OSError("gone")
        path.write_text("x")
        most.append(len(list(path.parent.iterdir())))
    S.importlib.util.find_spec = lambda name: name
    S.dry.fetch, S.cell_heights = fetch, lambda p, _: [2400.0, 2800.0]
    S.take_points = lambda path, v, p, n: np.full((n, len(p)), float(path.stem[-4:]))
    try:
        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp) / "new"
            S.download_weather(t, "0671", points, ("pr", "pet"), (2003, 2004))
            check(sorted(asked) == ["pet_2003.nc", "pet_2004.nc", "pr_2003.nc", "pr_2004.nc"]
                  and np.load(S.weather_file(t, "0671", "pet", 2004)).shape == (366, 2)
                  and np.load(S.weather_file(t, "0671", "pet", 2004))[0, 0] == 2004.0
                  and sorted(f.name for f in t.iterdir()) == sorted(
                      ["snow_points_0671.txt"] + [f"gridmet_0671_{v}_{y}.npy"
                                                  for v in ("pr", "pet") for y in (2003, 2004)]),
                  "one file for each variable and year, and nothing else left")
            check(max(most) <= 2, "the whole files of one year at most on the disk")
            error = stops(S.download_weather, t, "0671", points, ("pr",), (2009,))
            check("pr_2009.nc" in error and "gone" in error and len(list(t.iterdir())) == 5,
                  "a download that fails is named and leaves nothing")
            S.importlib.util.find_spec = lambda name: None
            asked.clear()
            check("needs netCDF4" in stops(S.download_weather, t, "0671", points, ("pr",), (2010,))
                  and not asked, "no netCDF4: nothing is fetched")
            S.importlib.util.find_spec = lambda name: name
            S.download_weather(t, "0671", points, ("pr", "tmmn"), (2004,))
            check(asked == ["tmmn_2004.nc"], "only what is not there is fetched")
            check("other points" in stops(S.download_weather, t, "0671", points[:1], ("pr",),
                                          (2004,)), "a folder of other points stops")
            S.points_file(t, "0671").unlink()
            check("without snow_points" in stops(S.download_weather, t, "0671", points, ("pr",),
                                                 (2004,)), "files without their list stop")
    finally:
        S.dry.fetch, S.cell_heights, S.take_points, S.importlib.util.find_spec = kept


def made_case(t):
    """A basin of 20 x 20 cells of 1 km, 2200 to 3340 m, and its weather at the
    gridMET points inside. Returns (points, arguments)."""
    from pyproj import Transformer
    x0, y0 = Transformer.from_crs("EPSG:4326", "EPSG:26913", always_xy=True).transform(-105.4, 39.6)
    (t / "case.txt").write_text(
        f"crs EPSG:26913\nx0 {x0}\ny0 {y0}\ncell 1000\ngauge USGS-0671 0 0\nbasin_area_km2 380\n"
        "soil_water capacity drainable percolation_mm_h 2.0 return_time_h 240.0\n")
    head = f"ncols 20\nnrows 20\nxllcorner {x0}\nyllcorner {y0}\ncellsize 1000\n"

    def grid(name, v):
        (t / name).write_text(head + "\n".join(" ".join(map(str, row)) for row in v) + "\n")
    canopy = np.zeros((20, 20))
    canopy[0] = 1.0e5                                        # the north row is outside
    grid("capacity.asc", canopy)
    grid("bed.asc", 2200.0 + 60.0 * np.arange(20)[::-1][:, None] * np.ones(20))
    grid("soil_capacity.asc", np.where(np.arange(20) < 10, 50.0, 150.0) * np.ones((20, 1)))
    _, points, site, inside = S.read_case(t)
    check(site == "0671" and inside.sum() == 380, "the case is read")
    z = [2200.0 + 60.0 * round((la - 39.6) * 111.0) for la, _ in points]
    S.points_file(t, site).write_text("".join(f"{la:.4f} {lo:.4f} {h:.1f}\n"
                                              for (la, lo), h in zip(points, z)))
    for y in range(2001, 2008):
        days = S.days_of(y, y)
        doy = np.arange(len(days))[:, None]
        wet = np.array([[(d.day % 6 == 0) * (8.0 + y % 3)] for d in days])
        warm = 273.15 + 12.0 - 15.0 * np.cos(doy / 58.1) - 0.006 * (np.array(z) - 2200.0)
        for name, v in (("pr", wet * np.linspace(0.8, 1.2, len(z))), ("tmmn", warm - 6.0),
                        ("tmmx", warm + 6.0), ("pet", 2.0 - 1.5 * np.cos(doy / 58.1)
                                               + np.zeros(len(z)))):
            np.save(S.weather_file(t, site, name, y), v)
    return points, ["--case", t, "--data", t, "--first-year", 2001, "--last-year", 2007]


def write_flow(t, mm):
    """The gauge file: `mm` a day from 380 km2."""
    days = S.days_of(2001, 2007)
    (t / "daily_0671_2001_2007.rdb").write_text(
        "agency_cd\tsite_no\tdatetime\t9_00060_00003\t9_00060_00003_cd\n"
        + "".join(f"USGS\t0671\t{d}\t{v * 380.0 / 86.4 / 0.3048 ** 3:.9f}\tA\n"
                  for d, v in zip(days, mm)))


def test_columns_and_main():
    if not has("pyproj"):
        return
    with tempfile.TemporaryDirectory() as tmp:
        t = Path(tmp)
        points, args = made_case(t)
        kv, _, site, inside = S.read_case(t)
        for bands in (False, True):
            at, height, soil, w = S.cells_to_columns(t, kv, inside, points, bands)
            check(abs(w.sum() - 1.0) < 1.0e-12 and abs((w * height).sum() - 2740.0) < 1.0e-6
                  and abs((w * soil).sum() - 100.0) < 1.0e-9,
                  f"the columns keep the mean height and layer, bands {bands}")
            if bands:
                check(len(set(zip(at, height))) > len(set(at)) and len(set(
                    S.cells_to_columns(t, kv, inside, points[:1], True)[1])) == 6,
                      "six bands of 200 m")
        # the nearest point, worked out on the sphere for the corner cells of the rows
        la = np.array([p[0] for p in points])
        south = S.cells_to_columns(t, kv, inside, points, True)
        check(la[south[0][south[1] < 2300.0]].max() < la.mean(),
              "the low cells, in the south, take southern points")

        # a creek made with a known amount, from weather written here as columns
        write_flow(t, np.ones(7 * 365 + 1))
        taken = {}
        real, snow = S.step_stores, S.snow_store

        def keep_snow(p, warm, *given):
            taken["warm"] = warm
            return snow(p, warm, *given)

        def keep(*given):
            taken["in"], taken["out"] = given, real(*given)
            return taken["out"]
        S.step_stores, S.snow_store = keep, keep_snow
        try:
            for melt in ([], ["--melt-factor", 2.5]):
                write_flow(t, np.ones(7 * 365 + 1))
                run_main(*args, *melt)
                runoff, out, recharge = taken["out"]
                rain, demand, _, w = taken["in"][:4]
                flow = S.creek("amount", 0.3, runoff, out, recharge, w, 1604.0)
                write_flow(t, flow)
                stopped, text = run_main(*args, *melt, "--table", t / "out.txt")
                row = rows_of(text.splitlines())["amount"]
                check(not stopped and row[0][1:4] == ["0.300"] * 3 and row[1][:3] == ["0.000"] * 3
                      and row[2] == ["1.000"] * 2 and (t / "out.txt").read_text() == text,
                      f"the amount of a made creek{' with snow' if melt else ''}")
                check("\nyears 6 " in text and "\nreturn_time_h 1604 percolation_mm_h 2\n" in text
                      and taken["in"][4:] == (2.0, 1604.0),
                      "the first year only warms up; the percolation of the case")
                if melt:
                    level = taken["warm"] + 0.006 * height
                    check(np.ptp(level, axis=1).max() < 1.0e-6,
                          "the temperature of a column falls with its height")
                    mean = rain @ w
                    check((demand[:20] == 0.0).any() and mean[:20].sum() < 0.8 * bare[:20].sum()
                          and abs(mean.sum() / bare.sum() - 1.0) < 0.03 and demand.max() > 1.0,
                          "snow holds the water of January back; it does not evaporate then")
                    top, low = height.argmax(), height.argmin()
                    check((demand[:120] == 0.0).sum(0)[top] > (demand[:120] == 0.0).sum(0)[low],
                          "the snow lies longer on the highest band")
                    check("evaporation_under_snow off" in text and "without_snow" in text,
                          "the output says so, and has the change from no snow")
                    text = run_main(*args, *melt, "--evaporation-under-snow")[1]
                    check(taken["in"][1].min() > 0.0 and np.allclose(taken["in"][0], rain)
                          and "evaporation_under_snow on" in text,
                          "--evaporation-under-snow: the same snow, evaporation as it is")
                else:
                    bare = rain @ w
                    check(demand.min() > 0.0, "no snow: evaporation as it is")
        finally:
            S.step_stores, S.snow_store = real, snow
        case = (t / "case.txt").read_text()
        for text, word in ((case + "stream_slopes cells sealed\n", "--seal-streams"),
                           (case.replace("gauge", "gage"), "has no line gauge"),
                           (case.replace("percolation_mm_h 2.0 ", ""), "give --percolation")):
            (t / "case.txt").write_text(text)
            stopped, out = run_main(*args)
            check(stopped and word in out, f"stops, named: {word}")
        (t / "case.txt").write_text(case)
        bed = (t / "bed.asc").read_text()
        (t / "bed.asc").write_text(bed[:-20])
        stopped, out = run_main(*args)
        check(stopped and "bed.asc: cannot be read" in out, "a grid cut short stops, named")
        (t / "bed.asc").write_text(bed)
        (t / "daily_0671_2001_2007.rdb").unlink()
        stopped, out = run_main(*args)
        check(stopped and "daily_0671" in out and "--download" in out, "no flow file stops")


def test_stations():
    """--stations on made weather: a station whose snow the store made itself."""
    days = S.days_of(1998, 2022)
    keep = np.array([S.SNOW_FROM <= d <= S.SNOW_TO for d in days])
    wy = np.array([d.year + (d.month >= 10) for d in days])
    n = np.arange(len(days))
    rain = np.where(n % 5 == 0, 10.0, 0.0)[:, None] * np.ones(3)
    warm = (3.0 - 12.0 * np.cos((n - 15) / 58.1))[:, None] * np.ones(3)
    kept = S.read_case, S.same_points, S.read_weather, S.mean_temperature, S.read_snow_water
    S.read_case = lambda case: ({}, [(39.6, -105.4)] * 2, "0671", None)
    S.same_points = lambda data, tag, points: (
        [(0, 0, 2000.0), (0, 0, 3000.0)] if tag == "0671" else [(0, 0, 3349.0)] * 3)
    S.read_weather = lambda *a: rain
    S.mean_temperature = lambda data, tag, *a: (
        np.stack([10.0 + 0 * n, 0.0 * n], 1) if tag == "0671" else warm)

    def snow(path, _):
        # Echo Lake is 100 m below its cell: 1 C warmer at 10 C per km
        lift = {"936": 1.0, "935": -0.13, "937": 0.88}[path.stem[-3:]]
        if "937" in path.stem:                       # another factor in the odd years
            even, odd = (S.snow_store(rain[:, 0], warm[:, 0] + lift, 1.5, m)[0] for m in (2.6, 3.0))
            water = np.where(wy % 2 == 0, even, odd)
        else:
            water = S.snow_store(rain[:, 0], warm[:, 0] + lift, 1.5, 2.6)[0]
        late = np.array([d.month == 9 and 9 < d.day < 20 for d in days])
        water = water + 30.0 * late                  # late snow is not scored
        if "935" in path.stem:                       # nor are the two years left out
            water[(wy == 2008) | (wy == 2009)] += 200.0
        if gap:
            water[(wy == 2006) & (n % 9 == 0)] = np.nan
        return water[keep]
    gap = []
    S.read_snow_water = snow
    try:
        rows = [line.split() for line in run_main("--stations", "--case", "c", "--data", "d")[1]
                .splitlines()]
        fixed = [line.split() for line in run_main("--stations", "--case", "c", "--data", "d",
                                                   "--melt-factor", "4")[1].splitlines()]
        gap.append(1)
        stopped, text = run_main("--stations", "--case", "c", "--data", "d")
        check(stopped and "snotel_936" in text and "2006" in text, "a year with gaps stops, named")
    finally:
        (S.read_case, S.same_points, S.read_weather, S.mean_temperature, S.read_snow_water) = kept
    check(rows[0][1:] == ["-10.0"] * 12 and len(rows) == 9
          and all(r[2:6] == ["2.60", "1.00", "1.00", "0.0"] for r in rows[3:7])
          and [r[2] for r in rows[7:]] == ["3.00", "2.60"],
          "the melt factor of three made stations, each at its own height")
    check([r[1] for r in rows[3:5]] == ["even_from_odd", "odd_from_even"]
          and all(r[2] == "4.00" and float(r[3]) < 0.99 and float(r[6]) < 0.0 for r in fixed[3:]),
          "a given factor is not fitted; one too high ends the snow early")


def test_options():
    for bad, word in ((["--first-year", 1978], "--first-year"),
                      (["--first-year", 2022], "--first-year"),
                      (["--first-year", 2018, "--last-year", 2021], "fewer than 2 even"),
                      (["--leave-out", *range(1988, 2022, 2)], "fewer than 2 even"),
                      (["--snow-temperature", 1], "--snow-temperature: not used without"),
                      (["--evaporation-under-snow"], "--evaporation-under-snow: not used without"),
                      (["--stations", "--leave-out", 1999], "--leave-out: not used with"),
                      (["--stations", "--also", "share", 0.2], "--also: not used with"),
                      (["--stations", "--window", "1999-05-01", 9], "--window: not used with"),
                      (["--stations", "--return-time", 5], "--return-time: not used with"),
                      (["--stations", "--percolation", 5], "--percolation: not used with"),
                      (["--stations", "--first-year", 1999], "--first-year: not used with"),
                      (["--return-time", 0], "--return-time"), (["--return-time", "nan"], "nan"),
                      (["--percolation", -1], "--percolation"), (["--melt-factor", 0], "--melt"),
                      (["--snow-temperature", 6, "--melt-factor", 2], "from -5 to 5"),
                      (["--leave-out", 1986], "--leave-out"), (["--also", "share", 1.1], "--also"),
                      (["--also", "gone", 0.1], "--also"), (["--also", "amount", "x"], "--also"),
                      (["--window", "1999-13-01", 9], "--window"),
                      (["--window", "2022-12-01", 32], "--window"),
                      (["--window", "1999-05-01", 0], "--window"),
                      (["--table", "/none/such/x"], "--table")):
        stopped, text = run_main("--case", "none", "--data", "none", *bad)
        check(stopped and word in text and "case.txt" not in text, f"stops, named: {bad}")
    stopped, text = run_main("--case", "none", "--data", "none", "--window", "2022-12-01", 31)
    check(stopped and "case.txt" in text, "a window to the last day is taken")


def main():
    for f in (test_snow_store, test_snow_scores, test_lapse_rates, test_leaking_store, test_laws,
              test_compare, test_resampled, test_files, test_yearly_file, test_heights,
              test_download, test_columns_and_main, test_stations, test_options):
        f()
    print("test_snow_and_loss.py: all passed")


if __name__ == "__main__":
    main()
