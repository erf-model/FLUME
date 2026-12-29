"""Tests of tools/prepare_gauges.py and tools/compare_gauges.py on synthetic records.

No network: the USGS records are written here in the layout of
flume_prep/usgs.py, and the download is replaced by a stand-in that serves
pages of the Water Data API's JSON. The FLUME files (gauge files and a
plotfile) are written here in FLUME's formats.
Run from the repository: python3 -m pytest tools/tests
"""
import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

from flume_prep import gauges, geoglows, plotfile, usgs  # noqa: E402
from flume_prep.grid import Grid, PrepError  # noqa: E402

import compare_gauges  # noqa: E402
import prepare_gauges  # noqa: E402

UTM = "EPSG:26918"
UTC = dt.timezone.utc
START = dt.datetime(2021, 9, 1, 18, tzinfo=UTC)
END = dt.datetime(2021, 9, 2, 0, tzinfo=UTC)
GRID = dict(crs=UTM, x0=594400.0, y0=4523600.0, nx=100, ny=50, cell=10.0)
SITE = "USGS-01302020"
LON, LAT = -73.8743888888889, 40.8623055555556    # in the domain of GRID


def grid():
    return Grid(**GRID)


def values(times_s, vals, unit, approval="Approved", qualifier=None, offset="+00:00"):
    out = []
    for s, v in zip(times_s, vals):
        t = START + dt.timedelta(seconds=float(s))
        if offset == "-04:00":
            t = t.astimezone(dt.timezone(dt.timedelta(hours=-4)))
        out.append([t.strftime("%Y-%m-%dT%H:%M:%S") + offset, str(v), unit, approval, qualifier])
    return out


def write_record(folder, site, param, vals, start=START, end=END, altitude=49.86,
                 datum="NAVD88", lon=LON, lat=LAT):
    folder.mkdir(parents=True, exist_ok=True)
    p = folder / usgs.record_name(site, param, start, end)
    p.write_text(json.dumps({
        "request": usgs.request_of(site, param, start, end), "api": usgs.API,
        "downloaded": "2026-11-30",
        "location": {"id": site, "name": "TEST", "lon": lon, "lat": lat,
                     "altitude_ft": altitude, "vertical_datum": datum},
        "values": vals}))
    return p


def sites_file(tmp_path, text):
    p = tmp_path / "sites.txt"
    p.write_text(text)
    return p


def cli(tmp_path, *extra, sites=None, start="2021-09-01T18:00", end="2021-09-02T00:00"):
    args = ["--crs", UTM, "--lower", str(GRID["x0"]), str(GRID["y0"]),
            "--cells", str(GRID["nx"]), str(GRID["ny"]), "--cell", str(GRID["cell"]),
            "--start", start, "--end", end, "--sites", str(sites),
            "--data", str(tmp_path / "data"), "--out", str(tmp_path / "out"), *extra]
    return prepare_gauges.run(prepare_gauges.parse(args), log=lambda *a, **k: None)


def table(path):
    return np.loadtxt(path, comments="#", ndmin=2)


# --- usgs.py ------------------------------------------------------------------

def test_series_converts_units_and_times():
    rec = {"request": usgs.request_of(SITE, usgs.DISCHARGE, START, END),
           "values": values([0, 900, 1800], [1, 10, 100], "ft^3/s", offset="-04:00")}
    t, v, prov, qual = usgs.series(rec, "r", START)
    assert t == [0.0, 900.0, 1800.0]
    assert v == [x * 0.028316846592 for x in (1, 10, 100)]
    assert (prov, qual) == (0, {})
    rec = {"request": usgs.request_of(SITE, usgs.GAGE_HEIGHT, START, END),
           "values": values([60], [2.5], "ft", approval="Provisional", qualifier="Ice")}
    t, v, prov, qual = usgs.series(rec, "r", START)
    assert (t, v, prov, qual) == ([60.0], [0.762], 1, {"Ice": 1})


@pytest.mark.parametrize("vals,match", [
    ([["2021-09-01T18:00:00+00:00", "1", "m3/s", "Approved", None]], "unit 'm3/s'"),
    ([["2021-09-01T18:00:00+00:00", "", "ft^3/s", "Approved", None]], "is not a number"),
    ([["2021-09-01T18:00:00+00:00", "nan", "ft^3/s", "Approved", None]], "not finite"),
    ([["2021-09-01T18:00:00", "1", "ft^3/s", "Approved", None]], "no offset from UTC"),
    ([["Sep 1", "1", "ft^3/s", "Approved", None]], "not an ISO 8601 time"),
    ([["2021-09-01T18:15:00+00:00", "1", "ft^3/s", "Approved", None],
      ["2021-09-01T18:15:00+00:00", "2", "ft^3/s", "Approved", None]], "two values at the time"),
    ([["2021-09-01T18:15:00+00:00", "1", "ft^3/s", "Approved", None],
      ["2021-09-01T14:15:00-04:00", "2", "ft^3/s", "Approved", None]], "two values at the time"),
    ([[None, "1", "ft^3/s", "Approved", None]], "not an ISO 8601 time"),
    ([], "no values"),
])
def test_series_checks(vals, match):
    rec = {"request": usgs.request_of(SITE, usgs.DISCHARGE, START, END), "values": vals}
    with pytest.raises(PrepError, match=match):
        usgs.series(rec, "r", START)


def test_datum():
    loc = {"id": SITE, "altitude_ft": 49.86, "vertical_datum": "NAVD88"}
    assert usgs.datum_m({"location": loc}, "r") == 49.86 * 0.3048
    with pytest.raises(PrepError, match="'NGVD29', not NAVD88"):
        usgs.datum_m({"location": dict(loc, vertical_datum="NGVD29")}, "r")
    for bad in (None, True, float("nan"), "49.86"):
        with pytest.raises(PrepError, match="no altitude"):
            usgs.datum_m({"location": dict(loc, altitude_ft=bad)}, "r")


def test_series_sorts_and_reads_z():
    vals = [["2021-09-01T18:30:00Z", "3", "ft", "Approved", None],
            ["2021-09-01T14:00:00-04:00", "1", "ft", "Approved", None],
            ["2021-09-01T18:15:00+00:00", "2", "ft", "Approved", None]]
    rec = {"request": usgs.request_of(SITE, usgs.GAGE_HEIGHT, START, END), "values": vals}
    t, v, _, _ = usgs.series(rec, "r", START)
    assert t == [0.0, 900.0, 1800.0] and v == [0.3048, 2 * 0.3048, 3 * 0.3048]


def test_site_ids():
    assert usgs.check_site_id("USGS-01302020", "w") == "USGS-01302020"
    for bad in ("01302020", "USGS 01302020", "USGS-0130/2020", "usgs-01302020"):
        with pytest.raises(PrepError, match="not a monitoring location id"):
            usgs.check_site_id(bad, "w")


def test_download_follows_pages_and_sends_the_key(tmp_path, monkeypatch):
    seen = []

    def fake_open(url, headers=None):
        seen.append((url, headers))
        if "monitoring-locations" in url:
            body = {"id": SITE, "type": "Feature",
                    "geometry": {"type": "Point", "coordinates": [LON, LAT]},
                    "properties": {"monitoring_location_name": "TEST", "altitude": 49.86,
                                   "vertical_datum": "NAVD88"}}
        elif "cursor" not in url:
            body = {"features": [{"properties": {"time": "2021-09-01T18:00:00+00:00",
                                                 "value": "1", "unit_of_measure": "ft^3/s",
                                                 "approval_status": "Approved"}}],
                    "links": [{"rel": "next", "href": usgs.API + "/collections/continuous/"
                                                         "items?cursor=abc"}]}
        else:
            body = {"features": [{"properties": {"time": "2021-09-01T18:15:00+00:00",
                                                 "value": "2", "unit_of_measure": "ft^3/s",
                                                 "approval_status": "Provisional",
                                                 "qualifier": "Eqp"}}],
                    "links": [{"rel": "self", "href": "x"}]}
        return json.dumps(body).encode()

    monkeypatch.setattr(usgs, "_open", fake_open)
    monkeypatch.setenv("API_USGS_PAT", "k123")
    p = tmp_path / "r.json"
    usgs.download(SITE, usgs.DISCHARGE, START, END, p, log=lambda *a: None)
    assert len(seen) == 3 and all(h == {"X-Api-Key": "k123"} for _, h in seen)
    assert "statistic_id=00011" in seen[1][0] and "parameter_code=00060" in seen[1][0]
    assert "time=2021-09-01T18%3A00%3A00Z%2F2021-09-02T00%3A00%3A00Z" in seen[1][0]
    rec = usgs.load(p, SITE, usgs.DISCHARGE, START, END)
    assert [v[1] for v in rec["values"]] == ["1", "2"]
    assert rec["location"]["altitude_ft"] == 49.86
    with pytest.raises(PrepError, match="written for .*delete it to fetch it again"):
        usgs.load(p, SITE, usgs.GAGE_HEIGHT, START, END)
    monkeypatch.delenv("API_USGS_PAT")
    seen.clear()
    usgs.download(SITE, usgs.DISCHARGE, START, END, p, log=lambda *a: None)
    assert all(h == {} for _, h in seen)


def location(coords=(LON, LAT)):
    return {"id": SITE, "type": "Feature", "geometry": {"type": "Point", "coordinates": coords},
            "properties": {"altitude": 49.86, "vertical_datum": "NAVD88"}}


@pytest.mark.parametrize("pages,match", [
    ([{"features": [], "links": []}], "reports no discharge"),
    ([{"features": [], "links": [{"rel": "next", "href": "SELF"}]}], "one already read"),
    ([{"features": [], "links": [{"rel": "next", "href": "https://example.org/x"}]}],
     "not on https://api.waterdata.usgs.gov"),
])
def test_download_page_checks(tmp_path, monkeypatch, pages, match):
    calls = []

    def fake_open(url, headers=None):
        calls.append(url)
        if "monitoring-locations" in url:
            return json.dumps(location()).encode()
        page = json.loads(json.dumps(pages[0]).replace("SELF", calls[1]))
        return json.dumps(page).encode()

    monkeypatch.setattr(usgs, "_open", fake_open)
    p = tmp_path / "r.json"
    with pytest.raises(PrepError, match=match):
        usgs.download(SITE, usgs.DISCHARGE, START, END, p, log=lambda *a: None)
    assert len(calls) <= 3 and not p.exists()


@pytest.mark.parametrize("coords", [None, [LON], [LON, None], [LON, float("nan")], "x"])
def test_download_checks_the_location(tmp_path, monkeypatch, coords):
    monkeypatch.setattr(usgs, "_open",
                        lambda url, headers=None: json.dumps(location(coords)).encode())
    with pytest.raises(PrepError, match="no longitude and latitude"):
        usgs.download(SITE, usgs.DISCHARGE, START, END, tmp_path / "r.json", log=print)


@pytest.mark.parametrize("change", [
    lambda r: r.update(values=[{"time": "2021-09-01T18:00:00+00:00", "value": "1"}]),
    lambda r: r.update(values=[["2021-09-01T18:00:00+00:00", "1", "ft^3/s", "Approved"]]),
    lambda r: r.update(values="x"),
    lambda r: r.pop("location"),
    lambda r: r.update(location=[LON, LAT]),
])
def test_load_checks_the_shape_of_a_record(tmp_path, change):
    p = write_record(tmp_path, SITE, usgs.DISCHARGE, values([0], [1], "ft^3/s"))
    rec = json.loads(p.read_text())
    change(rec)
    p.write_text(json.dumps(rec))
    with pytest.raises(PrepError, match="not a USGS record written by --download"):
        usgs.load(p, SITE, usgs.DISCHARGE, START, END)
    p.write_text("[1, 2]")
    with pytest.raises(PrepError, match="not a USGS record written by --download"):
        usgs.load(p, SITE, usgs.DISCHARGE, START, END)


def test_rate_limit_names_the_key(monkeypatch):
    def fake_open(url, headers=None):
        raise PrepError("download from x failed: HTTP Error 429: Too Many Requests")
    monkeypatch.setattr(usgs, "_open", fake_open)
    with pytest.raises(PrepError, match="API_USGS_PAT"):
        usgs._get("x")


def test_open_turns_bad_urls_into_messages():
    from flume_prep import fetch
    with pytest.raises(PrepError, match="failed"):
        fetch._open("no-scheme/at/all")


def test_download_stops_on_an_unknown_site(tmp_path, monkeypatch):
    monkeypatch.setattr(usgs, "_open", lambda url, headers=None: b'{"code": "NotFound"}')
    with pytest.raises(PrepError, match="no monitoring location"):
        usgs.download(SITE, usgs.DISCHARGE, START, END, tmp_path / "r.json", log=print)
    monkeypatch.setattr(usgs, "_open", lambda url, headers=None: b"<html>")
    with pytest.raises(PrepError, match="not JSON"):
        usgs.download(SITE, usgs.DISCHARGE, START, END, tmp_path / "r.json", log=print)


# --- gauges.py: sites, cells, marks --------------------------------------------

def test_read_sites(tmp_path):
    p = sites_file(tmp_path, "# a comment\n\n"
                   "q1 USGS-01302020 inflow point 594500 4523700  # trailing\n"
                   "q2 USGS-01302021 inflow line 594400 4523600 594400 4524100\n"
                   "s1 USGS-01302020 stage\n"
                   "s2 USGS-01302020 stage at 595000 4524000 datum=12.5\n"
                   "q1 USGS-01302020 stage datum=-1\n")
    s = gauges.read_sites(p, grid())
    assert [(x["name"], x["use"]) for x in s] == [("q1", "inflow"), ("q2", "inflow"),
                                                  ("s1", "stage"), ("s2", "stage"),
                                                  ("q1", "stage")]
    assert s[0]["where"] == ("point", [594500.0, 4523700.0])
    assert s[1]["where"] == ("line", [594400.0, 4523600.0, 594400.0, 4524100.0])
    assert (s[2]["at"], s[2]["datum"]) == (None, None)
    assert (s[3]["at"], s[3]["datum"]) == ((595000.0, 4524000.0), 12.5)
    assert s[4]["datum"] == -1.0


@pytest.mark.parametrize("line,match", [
    ("q1 USGS-01302020", "give a name, a site and a use"),
    ("q-1 USGS-01302020 stage", "letters, digits and _"),
    ("q1 01302020 stage", "not a monitoring location id"),
    ("q1 USGS-01302020 outflow", "must be inflow or stage"),
    ("q1 USGS-01302020 inflow", "needs 'point X Y' or 'line"),
    ("q1 USGS-01302020 inflow point 594500", "needs 'point X Y' or 'line"),
    ("q1 USGS-01302020 inflow point 594500 4523700 1", "needs 'point X Y' or 'line"),
    ("q1 USGS-01302020 inflow point 594399 4523700", "outside the domain"),
    ("q1 USGS-01302020 inflow line 594500 4523700 595500 4523700", "outside the domain"),
    ("q1 USGS-01302020 inflow line 594500 4523700 594500 4523700", "same point"),
    ("q1 USGS-01302020 inflow point 594500 inf", "not finite"),
    ("q1 USGS-01302020 stage at 594500", "not 'at X Y' or 'datum=M'"),
    ("q1 USGS-01302020 stage at 594500 4524101", "outside the domain"),
    ("q1 USGS-01302020 stage datum=x", "datum=x must be a number of metres, or NAME@STATION"),
    ("q1 USGS-01302020 stage datum=1 datum=2", "each at most once"),
    ("q1 USGS-01302020 stage at 594500 4523700 at 594500 4523700", "each at most once"),
    ("q1 USGS-01302020 stage high", "not 'at X Y' or 'datum=M'"),
])
def test_read_sites_checks(tmp_path, line, match):
    with pytest.raises(PrepError, match=match):
        gauges.read_sites(sites_file(tmp_path, line + "\n"), grid())


def test_read_sites_names(tmp_path):
    with pytest.raises(PrepError, match="also on line 1"):
        gauges.read_sites(sites_file(tmp_path, "Ab USGS-1 stage\nab USGS-2 stage\n"
                                     .replace("USGS-1", "USGS-01").replace("USGS-2", "USGS-02")),
                          grid())
    with pytest.raises(PrepError, match="no site listed"):
        gauges.read_sites(sites_file(tmp_path, "# nothing\n"), grid())


def test_cell_of_follows_the_gauge_rule():
    g = grid()
    assert gauges.cell_of(g, 594400.0, 4523600.0) == (0, 0)
    assert gauges.cell_of(g, 594409.999, 4523600.0) == (0, 0)
    assert gauges.cell_of(g, 594410.0, 4523610.0) == (1, 1)            # a face: the cell above
    assert gauges.cell_of(g, 594410.0 - 2e-10, 4523610.0 - 2e-9) == (1, 1)   # within 4 eps
    assert gauges.cell_of(g, 594410.0 - 1e-6, 4523610.0) == (0, 1)     # beyond: below
    assert gauges.cell_of(g, 595400.0, 4524100.0) == (99, 49)          # high edge
    assert gauges.cell_of(g, 595400.001, 4524000.0) is None
    assert gauges.cell_of(g, 594500.0, 4523599.999) is None


def test_cell_of_divides_as_flume_does():
    """A point 8.7e-10 of a cell below a face, against a tolerance of 9.0e-10:
    whether it reads the cell above depends on how the quotient is rounded.
    Source/FLUME_Gauges.cpp gauge_cell computes, in double,
        f   = (x - lo) / (hi - lo) * n
        big = max(|x|, |lo|, |hi|)
        tol = min(4 eps big / (hi - lo) * n, 1e-3)
        c   = |f - round(f)| <= tol ? round(f) : floor(f),  clamped to [0, n - 1]
    with hi = prob_hi, which Grid.deck writes as repr(x0 + nx cell). Dividing
    by the cell instead, (x - lo) / cell, gives a quotient 3.6e-11 nearer the
    face, within the tolerance, and the cell above (965)."""
    import math
    g = Grid("EPSG:26918", 101231.1543480265, 812821.7528498905, 1571, 773, 0.1)
    x, y = 101327.65434802641, g.y0 + 0.05
    lo, hi, n = g.x0, float(repr(g.x0 + g.nx * g.cell)), g.nx     # as in the deck
    eps = np.finfo(np.float64).eps
    f = (x - lo) / (hi - lo) * n
    tol = min(4.0 * eps * max(abs(x), abs(lo), abs(hi)) / (hi - lo) * n, 1e-3)
    want = round(f) if abs(f - round(f)) <= tol else math.floor(f)
    assert want == 964 and abs((x - lo) / g.cell - 965) <= tol      # the two ways disagree
    assert gauges.cell_of(g, x, y) == (964, 0)


def write_marks(tmp_path, rows, head="id,lon,lat,elev_ft"):
    p = tmp_path / "marks.csv"
    p.write_text(head + "\n" + "".join(",".join(map(str, r)) + "\n" for r in rows))
    return p


def test_read_marks_puts_them_on_the_grid(tmp_path):
    from pyproj import Transformer
    t = Transformer.from_crs("EPSG:4326", UTM, always_xy=True)
    p = write_marks(tmp_path, [("a", LON, LAT, 10.0), ("b", LON + 0.005, LAT, 20.0),
                               ("c", -74.5, LAT, 30.0)])
    marks, out = gauges.read_marks(p, ["lon", "lat", "elev_ft", "id"], "EPSG:4326", 0.3048,
                                   grid())
    x, y = t.transform(LON, LAT)
    assert out == 1 and len(marks) == 2
    assert marks[0][:4] == ("a", x, y, 10.0 * 0.3048)
    assert marks[0][4:] == gauges.cell_of(grid(), x, y)
    assert marks[1][0] == "b" and marks[1][3] == 20.0 * 0.3048
    # projected marks and no id column: the id is the line number
    p = write_marks(tmp_path, [(0, 594405.0, 4523615.0, 3.0)], head="n,x,y,z")
    marks, out = gauges.read_marks(p, ["x", "y", "z"], UTM, 1.0, grid())
    assert marks == [("2", 594405.0, 4523615.0, 3.0, 0, 1)] and out == 0


@pytest.mark.parametrize("rows,columns,scale,match", [
    ([("a", LON, LAT, 1)], ["lon", "lat", "elev"], 1.0, "no column 'elev'"),
    ([("a", LON, LAT, "")], ["lon", "lat", "elev_ft"], 1.0, "column elev_ft: '' is not a number"),
    ([("a", "x", LAT, 1)], ["lon", "lat", "elev_ft"], 1.0, "column lon: 'x' is not a number"),
    ([("a", LON, LAT, 1), ("a", LON, LAT, 2)], ["lon", "lat", "elev_ft", "id"], 1.0,
     "id 'a' given twice"),
    ([("", LON, LAT, 1)], ["lon", "lat", "elev_ft", "id"], 1.0, "empty or holds a space"),
    ([("a", LON, LAT, 1)], ["lon", "lat", "elev_ft"], 0.0, "--mark-z-scale must be"),
    ([("a", LON, LAT, 1)], ["lon", "lat", "elev_ft"], float("nan"), "--mark-z-scale must be"),
    ([], ["lon", "lat", "elev_ft"], 1.0, "no rows below the header"),
])
def test_read_marks_checks(tmp_path, rows, columns, scale, match):
    with pytest.raises(PrepError, match=match):
        gauges.read_marks(write_marks(tmp_path, rows), columns, "EPSG:4326", scale, grid())


# --- scores -----------------------------------------------------------------------

def test_stage_scores_closed_form():
    t = np.arange(0.0, 7200.0 + 1, 300.0)
    obs = 10.0 + np.sin(np.pi * t / 7200.0)           # peak 11 at 3600 s
    # the model 0.05 m high and 600 s late, on its own times, beyond the observations
    tm = np.arange(-600.0, 9000.0, 37.0)
    mod = 10.05 + np.sin(np.pi * (tm - 600.0) / 7200.0)
    sc = gauges.stage_scores(t, obs, tm, mod)
    m = np.interp(t, tm, mod)
    d = m - obs
    assert sc["n"] == t.size
    assert sc["bias"] == pytest.approx(d.mean(), abs=1e-15)
    assert sc["rmse"] == pytest.approx(np.sqrt((d * d).mean()), abs=1e-15)
    assert sc["nse"] == pytest.approx(1 - (d * d).sum() / ((obs - obs.mean()) ** 2).sum(),
                                      abs=1e-14)
    assert sc["peak_obs"] == 11.0 and sc["t_peak_obs"] == 3600.0
    # the largest model sample in [0, 7200] is at 4210 s (= -600 + 130 * 37)
    assert sc["t_peak_model"] == 4210.0 and sc["peak_lag"] == 610.0
    assert sc["peak_model"] == pytest.approx(10.05 + np.sin(np.pi * 3610.0 / 7200.0), abs=1e-15)
    assert sc["peak_at_end"] is False
    # the same model on the observed times: bias and RMSE 0.05 to round-off off the
    # shift, NSE 1 - 0.05^2 / var
    sc = gauges.stage_scores(t, obs, t, obs + 0.05)
    assert sc["bias"] == pytest.approx(0.05, abs=1e-14)
    assert sc["rmse"] == pytest.approx(0.05, abs=1e-14)
    assert sc["nse"] == pytest.approx(1 - 0.0025 / obs.var(), abs=1e-12)
    assert sc["peak_lag"] == 0.0


def test_stage_scores_by_hand():
    sc = gauges.stage_scores([0.0, 10.0, 20.0], [1.0, 2.0, 3.0], [0.0, 10.0, 20.0], [1.0, 2.0, 4.0])
    assert sc["nse"] == 0.5 and sc["bias"] == 1.0 / 3.0
    assert sc["rmse"] == pytest.approx(np.sqrt(1.0 / 3.0), abs=1e-16)
    assert (sc["peak_model"], sc["t_peak_model"], sc["peak_at_end"]) == (4.0, 20.0, True)
    # a model peak before the first observation is not the modelled peak
    sc = gauges.stage_scores([10.0, 20.0], [1.0, 2.0], [0.0, 5.0, 10.0, 20.0], [0.0, 9.0, 1.0, 2.0])
    assert (sc["peak_model"], sc["t_peak_model"]) == (2.0, 20.0)
    # a model peak between two observed times is found from the model's samples
    sc = gauges.stage_scores([0.0, 20.0], [1.0, 1.0 + 1e-3], [0.0, 7.0, 20.0], [1.0, 5.0, 1.0])
    assert (sc["peak_model"], sc["t_peak_model"], sc["peak_lag"]) == (5.0, 7.0, -13.0)


@pytest.mark.parametrize("tm,vm,match", [
    ([0.0, 0.0, 10.0], [1.0, 2.0, 3.0], "strictly increasing"),
    ([10.0, 0.0], [1.0, 2.0], "strictly increasing"),
    ([0.0, 10.0], [1.0, float("nan")], "finite"),
])
def test_stage_scores_checks_the_model(tm, vm, match):
    with pytest.raises(PrepError, match=match):
        gauges.stage_scores([0.0, 5.0], [1.0, 2.0], tm, vm)


@pytest.mark.parametrize("t_obs", [[0.0, float("nan")], [float("inf"), 5.0]])
def test_stage_scores_checks_the_observed_times(t_obs):
    with pytest.raises(PrepError, match="finite"):
        gauges.stage_scores(t_obs, [1.0, 2.0], [0.0, 10.0], [1.0, 2.0])


def test_stage_scores_only_inside_the_run():
    t = np.array([-300.0, 0.0, 300.0, 600.0, 900.0])
    obs = np.array([5.0, 1.0, 2.0, 3.0, 9.0])
    sc = gauges.stage_scores(t, obs, [0.0, 600.0], [1.0, 3.0])
    assert sc["n"] == 3 and sc["rmse"] == 0.0 and sc["nse"] == 1.0
    assert sc["peak_obs"] == 3.0
    assert gauges.stage_scores(t, obs, [1000.0, 2000.0], [1.0, 1.0]) == {"n": 0}
    assert gauges.stage_scores([0.0, 60.0], [2.0, 2.0], [0.0, 60.0], [2.0, 2.5])["nse"] is None


def test_mark_scores_closed_form():
    surface = np.array([[1.0, 2.0], [3.0, 4.0]])
    wet = np.array([[True, False], [True, True]])
    marks = [("a", 0, 0, 0.9, 0, 0), ("b", 0, 0, 2.5, 1, 0), ("c", 0, 0, 3.5, 0, 1),
             ("d", 0, 0, 3.0, 1, 1)]
    bed = np.array([[0.5, 2.0], [3.2, 1.0]])
    rows, sc = gauges.mark_scores(marks, surface, wet, bed)
    assert rows == [("a", 0.9, 1.0, 0.5), ("b", 2.5, None, 2.0), ("c", 3.5, 3.0, 3.2),
                    ("d", 3.0, 4.0, 1.0)]
    assert sc["n"] == 4 and sc["n_dry"] == 1 and sc["n_below_bed"] == 0
    assert sc["dry_short"] == 0.5
    assert sc["mae"] == pytest.approx((0.1 + 0.5 + 1.0) / 3, abs=1e-15)
    assert sc["mean_error"] == pytest.approx((0.1 - 0.5 + 1.0) / 3, abs=1e-15)
    assert sc["max_abs"] == 1.0
    rows, sc = gauges.mark_scores(marks[1:2], surface, wet, bed)
    assert sc == {"n": 1, "n_dry": 1, "n_below_bed": 0, "dry_short": 0.5}
    low = [("e", 0, 0, 3.0, 0, 1), ("f", 0, 0, 1.5, 1, 0)]   # below the beds 3.2 and 2.0
    rows, sc = gauges.mark_scores(low, surface, wet, bed)
    assert sc["n_below_bed"] == 2 and "dry_short" not in sc


# --- prepare_gauges.py ------------------------------------------------------------

def test_cli_writes_the_tables_and_the_deck(tmp_path):
    data = tmp_path / "data" / "usgs"
    write_record(data, SITE, usgs.DISCHARGE,
                 values([0, 900, 1800, 3600], [100, 200, 400, 0], "ft^3/s"))
    write_record(data, SITE, usgs.GAGE_HEIGHT,
                 values([0, 900, 1800, 3600], [1.0, 2.0, 3.0, 1.5], "ft"))
    sites = sites_file(tmp_path, f"bq {SITE} inflow line 594500 4523700 594500 4523800\n"
                                 f"bs {SITE} stage\n"
                                 f"bt {SITE} stage at 595000 4523900 datum=10\n")
    out = cli(tmp_path, sites=sites)
    q = table(out / "inflow_bq.txt")
    assert q[:, 0].tolist() == [0, 900, 1800, 3600]
    assert q[:, 1].tolist() == [v * 0.028316846592 for v in (100, 200, 400, 0)]
    z = table(out / "stage_bs.txt")
    assert z[:, 1].tolist() == [49.86 * 0.3048 + h * 0.3048 for h in (1.0, 2.0, 3.0, 1.5)]
    z = table(out / "stage_bt.txt")
    assert z[:, 1].tolist() == [10.0 + h * 0.3048 for h in (1.0, 2.0, 3.0, 1.5)]
    deck = (out / "gauges.inputs").read_text()
    from pyproj import Transformer
    x, y = Transformer.from_crs("EPSG:4326", UTM, always_xy=True).transform(LON, LAT)
    assert "flume.inflows.names = bq\n" in deck
    assert "flume.inflows.bq.line = 594500.0 4523700.0 594500.0 4523800.0\n" in deck
    assert f'flume.inflows.bq.file = "{out / "inflow_bq.txt"}"\n' in deck
    assert "flume.inflows.bq.interpolation = linear\n" in deck
    assert "flume.gauges.names = bs bt\n" in deck
    assert f"flume.gauges.bs.location = {x!r} {y!r}\n" in deck
    assert "flume.gauges.bt.location = 595000.0 4523900.0\n" in deck
    rec = (out / "gauges.txt").read_text()
    vol = 0.028316846592 * (150 * 900 + 300 * 900 + 200 * 1800)
    assert f"volume {vol:.6g} m3" in rec
    assert f"cell {gauges.cell_of(grid(), x, y)}" in rec
    assert "cell (60, 30)" in rec
    assert "does not span the whole period" in rec      # values to 3600 s of 21600
    assert "source local" in rec and "downloaded" not in rec


def test_cli_downloads_what_is_missing(tmp_path, monkeypatch):
    calls = []

    def fake(site, param, start, end, path, log):
        calls.append((site, param))
        write_record(path.parent, site, param, values([0, 21600], [1, 2],
                     "ft^3/s" if param == usgs.DISCHARGE else "ft"))

    monkeypatch.setattr(usgs, "download", fake)
    sites = sites_file(tmp_path, f"a {SITE} inflow point 594500 4523700\n"
                                 f"b {SITE} inflow point 594600 4523700\n"
                                 f"c {SITE} stage\n")
    with pytest.raises(PrepError, match="no record .*give --download"):
        cli(tmp_path, sites=sites)
    out = cli(tmp_path, "--download", sites=sites)
    assert calls == [(SITE, "00060"), (SITE, "00065")]
    assert "2 of 2 records downloaded" in (out / "gauges.txt").read_text()
    assert "does not span" not in (out / "gauges.txt").read_text()
    calls.clear()
    out = cli(tmp_path, "--download", sites=sites)
    assert calls == [] and "downloaded" not in (out / "gauges.txt").read_text()


def test_cli_checks(tmp_path):
    data = tmp_path / "data" / "usgs"
    write_record(data, SITE, usgs.DISCHARGE, values([0, 900], [5, -1], "ft^3/s"))
    write_record(data, SITE, usgs.GAGE_HEIGHT, values([0, 900], [1, 2], "ft"))
    s_in = sites_file(tmp_path, f"a {SITE} inflow point 594500 4523700\n")
    with pytest.raises(PrepError, match="below 0 at 900 s"):
        cli(tmp_path, sites=s_in)
    assert not (tmp_path / "out" / "inflow_a.txt").exists()
    with pytest.raises(PrepError, match="--end .* must be after --start"):
        cli(tmp_path, sites=s_in, end="2021-09-01T18:00")
    write_record(data, "USGS-01302021", usgs.GAGE_HEIGHT, values([0], [1], "ft"), lon=-74.5)
    with pytest.raises(PrepError, match="outside the domain; give 'at X Y'"):
        cli(tmp_path, sites=sites_file(tmp_path, "a USGS-01302021 stage\n"))
    write_record(data, "USGS-01302022", usgs.GAGE_HEIGHT, values([0], [1], "ft"),
                 datum="NGVD29")
    with pytest.raises(PrepError, match="NGVD29"):
        cli(tmp_path, sites=sites_file(tmp_path, "a USGS-01302022 stage\n"))
    out = cli(tmp_path, sites=sites_file(tmp_path, "a USGS-01302022 stage datum=3\n"))
    assert table(out / "stage_a.txt")[0, 1] == 3.0 + 0.3048
    s_st = sites_file(tmp_path, f"a {SITE} stage\n")
    with pytest.raises(PrepError, match="need --marks"):
        cli(tmp_path, "--mark-columns", "x", "y", "z", sites=s_st)
    with pytest.raises(PrepError, match="need --marks"):
        cli(tmp_path, "--mark-z-scale", "0.3048", sites=s_st)
    m = write_marks(tmp_path, [("a", -74.5, LAT, 1.0)])
    with pytest.raises(PrepError, match="3 or 4 different column names"):
        cli(tmp_path, "--marks", str(m), "--mark-columns", "lon", "lat", sites=s_st)
    with pytest.raises(PrepError, match="3 or 4 different column names"):
        cli(tmp_path, "--marks", str(m), "--mark-columns", "lon", "lat", "lat", sites=s_st)
    for opt in (["--mark-crs", "EPSG:4326"], ["--mark-z-scale", "1"]):
        with pytest.raises(PrepError, match="need --marks"):
            cli(tmp_path, *opt, sites=s_st)
    with pytest.raises(PrepError, match="no column 'elev'"):     # before any download
        cli(tmp_path, "--marks", str(m), "--mark-columns", "lon", "lat", "elev",
            sites=sites_file(tmp_path, "a USGS-09999999 stage\n"))
    with pytest.raises(PrepError, match="none of its 1 marks is in the domain"):
        cli(tmp_path, "--marks", str(m), "--mark-columns", "lon", "lat", "elev_ft",
            sites=s_st)


def test_cli_writes_nothing_when_a_check_fails(tmp_path):
    data = tmp_path / "data" / "usgs"
    write_record(data, SITE, usgs.DISCHARGE, values([0, 900], [5, 6], "ft^3/s"))
    write_record(data, SITE, usgs.GAGE_HEIGHT, values([0, 900], [1, 2], "ft"))
    write_record(data, "USGS-01302021", usgs.DISCHARGE, values([0, 900], [5, -1], "ft^3/s"))
    write_record(data, "USGS-01302022", usgs.GAGE_HEIGHT, values([0], [1], "ft"), datum="NGVD29")
    write_record(data, "USGS-01302023", usgs.GAGE_HEIGHT, values([0], [1], "ft"), lon=-74.5)
    out = cli(tmp_path, sites=sites_file(tmp_path, f"old {SITE} stage\n"))
    before = {q.name: q.read_text() for q in out.iterdir()}
    good = f"a {SITE} inflow point 594500 4523700\nb {SITE} stage\n"
    for bad, match in (("c USGS-01302021 inflow point 594500 4523700", "below 0"),
                       ("c USGS-01302022 stage", "NGVD29"),
                       ("c USGS-01302023 stage", "outside the domain")):
        with pytest.raises(PrepError, match=match):
            cli(tmp_path, sites=sites_file(tmp_path, good + bad + "\n"))
        assert {q.name: q.read_text() for q in out.iterdir()} == before
    # a run that succeeds removes the tables of sites no longer listed
    cli(tmp_path, sites=sites_file(tmp_path, good))
    assert sorted(q.name for q in out.iterdir()) == ["gauges.inputs", "gauges.txt",
                                                     "inflow_a.txt", "stage_b.txt"]


def test_cli_rejects_a_quote_in_out(tmp_path):
    write_record(tmp_path / "data" / "usgs", SITE, usgs.GAGE_HEIGHT, values([0], [1], "ft"))
    a = prepare_gauges.parse(["--crs", UTM, "--lower", "594400", "4523600", "--cells", "100", "50",
                              "--cell", "10", "--start", "2021-09-01T18:00",
                              "--end", "2021-09-02T00:00",
                              "--sites", str(sites_file(tmp_path, f"a {SITE} stage\n")),
                              "--data", str(tmp_path / "data"), "--out", str(tmp_path / 'o"x')])
    with pytest.raises(PrepError, match="double quote"):
        prepare_gauges.run(a, log=lambda *x, **k: None)


def test_cli_marks(tmp_path):
    write_record(tmp_path / "data" / "usgs", SITE, usgs.GAGE_HEIGHT,
                 values([0, 21600], [1, 2], "ft"))
    m = write_marks(tmp_path, [("m1", 594405.0, 4523615.0, 10.0),
                               ("m2", 594395.0, 4523615.0, 10.0)], head="id,x,y,elev_ft")
    out = cli(tmp_path, "--marks", str(m), "--mark-columns", "x", "y", "elev_ft", "id",
              "--mark-crs", UTM, "--mark-z-scale", "0.3048",
              sites=sites_file(tmp_path, f"a {SITE} stage\n"))
    lines = (out / "marks.txt").read_text().splitlines()
    assert lines[0].startswith("# 1 high-water marks") and "1 left out" in lines[0]
    assert lines[2] == f"m1 594405.0 4523615.0 {10.0 * 0.3048!r} 0 1"
    assert "flume.flood_maps = 1" in (out / "gauges.inputs").read_text()
    # a run without marks removes the marks of an earlier run
    cli(tmp_path, sites=sites_file(tmp_path, f"a {SITE} stage\n"))
    assert not (out / "marks.txt").exists()


def test_main_stops_with_a_message(tmp_path, capsys):
    with pytest.raises(SystemExit) as e:
        prepare_gauges.main(["--crs", UTM, "--lower", "0", "0", "--cells", "1", "1",
                             "--cell", "1", "--start", "2021-09-01T18:00",
                             "--end", "2021-09-02T00:00", "--sites", str(tmp_path / "none"),
                             "--data", str(tmp_path), "--out", str(tmp_path / "o")])
    assert str(e.value).startswith("prepare_gauges.py: --sites")


# --- compare_gauges.py and the plotfile -----------------------------------------

def write_plotfile(path, fields, time=3600.0, lo=(594400.0, 4523600.0), cell=10.0,
                   boxes=None, size=8, big=False, fields_on_disk=None):
    """A FLUME plotfile: {variable: array [j, i]} in boxes ((i0, j0), (i1, j1))."""
    names = list(fields)
    nj, ni = fields[names[0]].shape
    boxes = boxes or [((0, 0), (ni - 1, nj - 1))]
    (path / "Level_0").mkdir(parents=True)
    hi = (lo[0] + ni * cell, lo[1] + nj * cell)
    (path / "Header").write_text(
        "HyperCLaw-V1.1\n" + f"{len(names)}\n" + "".join(n + "\n" for n in names)
        + f"3\n{time!r}\n0\n{lo[0]!r} {lo[1]!r} 0\n{hi[0]!r} {hi[1]!r} 1\n\n"
        + f"((0,0,0) ({ni - 1},{nj - 1},0) (0,0,0))\n7\n{cell!r} {cell!r} 1\n0\n0\n")
    order = " ".join(map(str, range(1, size + 1) if big else range(size, 0, -1)))
    kind = (">" if big else "<") + ("f8" if size == 8 else "f4")
    raw, offsets = b"", []
    for (i0, j0), (i1, j1) in boxes:
        offsets.append(len(raw))
        raw += (f"FAB (({size}, (64 11 52 0 1 12 0 1023)),({size}, ({order})))"
                f"(({i0},{j0},0) ({i1},{j1},0) (0,0,0)) {len(names)}\n").encode()
        disk = fields_on_disk or fields
        raw += np.stack([disk[n][j0:j1 + 1, i0:i1 + 1] for n in names]).astype(kind).tobytes()
    (path / "Level_0" / "Cell_D_00000").write_bytes(raw)
    (path / "Level_0" / "Cell_H").write_text(
        f"1\n1\n{len(names)}\n0\n({len(boxes)} 0\n"
        + "".join(f"(({a[0]},{a[1]},0) ({b[0]},{b[1]},0) (0,0,0))\n" for a, b in boxes)
        + ")\n" + "".join(f"FabOnDisk: Cell_D_00000 {o}\n" for o in offsets))


def test_plotfile_read(tmp_path):
    rng = np.random.default_rng(3)
    f = {"depth": rng.random((5, 7)), "bed_elevation": rng.random((5, 7))}
    write_plotfile(tmp_path / "a", f, boxes=[((0, 0), (3, 4)), ((4, 0), (6, 2)),
                                             ((4, 3), (6, 4))])
    head, got = plotfile.read(tmp_path / "a")
    assert head["shape"] == (5, 7) and head["time"] == 3600.0
    assert all((got[k] == f[k]).all() for k in f)
    write_plotfile(tmp_path / "b", f, size=4, big=True)
    _, got = plotfile.read(tmp_path / "b")
    assert all((got[k] == f[k].astype(np.float32)).all() for k in f)
    write_plotfile(tmp_path / "c", f, boxes=[((0, 0), (3, 4))])
    with pytest.raises(PrepError, match=r"do not cover the domain once \(15 cells missed"):
        plotfile.read(tmp_path / "c")
    write_plotfile(tmp_path / "d", f, boxes=[((0, 0), (4, 4)), ((4, 0), (6, 4))])
    with pytest.raises(PrepError, match="5 read twice"):
        plotfile.read(tmp_path / "d")
    g = {k: np.pad(v, ((0, 0), (0, 1))) for k, v in f.items()}
    write_plotfile(tmp_path / "e", f, boxes=[((0, 0), (7, 4))], fields_on_disk=g)
    with pytest.raises(PrepError, match="not a box of cells inside the domain"):
        plotfile.read(tmp_path / "e")
    write_plotfile(tmp_path / "z", f)               # a domain two cells deep in z
    h = tmp_path / "z" / "Header"
    h.write_text(h.read_text().replace("(6,4,0) (0,0,0))", "(6,4,1) (0,0,0))", 1))
    with pytest.raises(PrepError, match="is not one cell in z"):
        plotfile.read(tmp_path / "z")
    f["depth"][2, 3] = np.nan                       # a NaN in the data is read as it is
    write_plotfile(tmp_path / "n", f)
    assert np.isnan(plotfile.read(tmp_path / "n")[1]["depth"][2, 3])
    with pytest.raises(PrepError, match="not a FLUME plotfile"):
        plotfile.read(tmp_path / "none")
    # a FAB file that is missing, and FabOnDisk lines that cannot be read
    (tmp_path / "a" / "Level_0" / "Cell_D_00000").unlink()
    with pytest.raises(PrepError, match="Cell_D_00000: cannot be read"):
        plotfile.read(tmp_path / "a")
    ch = tmp_path / "b" / "Level_0" / "Cell_H"
    text = ch.read_text()
    ch.write_text(text.replace("FabOnDisk: Cell_D_00000 0", "FabOnDisk: Cell_D_00000"))
    with pytest.raises(PrepError, match="a FabOnDisk line without a file and an offset"):
        plotfile.read(tmp_path / "b")
    ch.write_text(text.replace("FabOnDisk: Cell_D_00000 0", "FabOnDisk: Cell_D_00000 x"))
    with pytest.raises(PrepError, match="a FabOnDisk line without a file and an offset"):
        plotfile.read(tmp_path / "b")
    ch.write_text(text.replace("FabOnDisk: Cell_D_00000 0", "FabOnDisk: Cell_D_00000 -8"))
    with pytest.raises(PrepError, match="negative offset"):
        plotfile.read(tmp_path / "b")


def gauge_file(run, name, cell, t, z):
    run.mkdir(parents=True, exist_ok=True)
    with open(run / f"gauge_{name}.txt", "w") as f:
        f.write(f"# FLUME gauge {name} at x = 1 m, y = 1 m, cell {cell}\n"
                "# step time depth surface_elevation velocity_x velocity_y\n")
        for k, (a, b) in enumerate(zip(t, z)):
            f.write(f"{k} {float(a)!r} 0.5 {float(b)!r} 0 0\n")


def test_compare_scores_a_run(tmp_path):
    write_record(tmp_path / "data" / "usgs", SITE, usgs.GAGE_HEIGHT,
                 values(np.arange(0, 21601, 900), np.linspace(1.0, 3.0, 25), "ft"))
    m = write_marks(tmp_path, [("m1", 594405.0, 4523615.0, 10.0),
                               ("m2", 594415.0, 4523605.0, 20.0)], head="id,x,y,z")
    prep = cli(tmp_path, "--marks", str(m), "--mark-columns", "x", "y", "z", "id",
               "--mark-crs", UTM, sites=sites_file(tmp_path, f"s {SITE} stage at 594425 4523605\n"))
    obs = table(prep / "stage_s.txt")
    run = tmp_path / "run"
    gauge_file(run, "s", "(2, 0)", obs[:, 0], obs[:, 1] + 0.1)
    bed = np.full((50, 100), 9.0)
    depth = np.zeros((50, 100))
    depth[1, 0] = 1.25                          # m1: 10.25 against 10, m2's cell stays dry
    write_plotfile(run / "plt00010", {"max_depth": depth, "bed_elevation": bed})
    a = compare_gauges.parse(["--prep", str(prep), "--run", str(run),
                              "--plotfile", str(run / "plt00010")])
    dest = compare_gauges.run(a, log=lambda *x, **k: None)
    text = dest.read_text()
    assert dest == run / "compare.txt"
    nse = 1 - 0.01 / obs[:, 1].var()
    assert f"stage s: n 25, NSE {nse:.4f}, RMSE 0.1 m, bias +0.1 m" in text
    assert text.startswith("t = 0 at 2021-09-01T18:00:00Z")
    assert "(lag at least +0 s: the modelled peak is at the end); cell bed" in text
    assert "plotfile " + str(run / "plt00010") + " at 3600 s\n" in text
    assert "note: the gauge files go on to 21600 s" in text
    assert ("marks: n 2, dry 1, MAE 0.25 m, mean error +0.25 m, largest |error| 0.25 m; "
            "a dry mark is up to 11 m above its cell's bed\n") in text
    assert "  mark m1 10.0000 m, cell bed 9.0000 m: 10.2500 m (+0.2500)\n" in text
    assert "  mark m2 20.0000 m, cell bed 9.0000 m: dry\n" in text
    # --wet-depth above the depth makes m1 dry too
    a = compare_gauges.parse(["--prep", str(prep), "--run", str(run), "--plotfile",
                              str(run / "plt00010"), "--wet-depth", "1.25"])
    text = compare_gauges.run(a, log=lambda *x, **k: None).read_text()
    assert "marks: n 2, dry 2; a dry mark is up to 11 m above" in text
    assert "plotfile " + str(run / "plt00010") + " at 3600 s\n" in text   # also when all dry


def test_compare_checks(tmp_path):
    write_record(tmp_path / "data" / "usgs", SITE, usgs.GAGE_HEIGHT,
                 values([0, 21600], [1, 2], "ft"))
    sites = sites_file(tmp_path, f"s {SITE} stage at 594425 4523605\n")
    prep = cli(tmp_path, sites=sites)
    run = tmp_path / "run"

    def go(*extra):
        a = compare_gauges.parse(["--prep", str(prep), "--run", str(run), *extra])
        return compare_gauges.run(a, log=lambda *x, **k: None)

    with pytest.raises(PrepError, match="gauge_s.txt"):
        go()
    gauge_file(run, "s", "(3, 0)", [0.0, 21600.0], [1.0, 2.0])
    with pytest.raises(PrepError, match=r"reads cell cell \(3, 0\), prepare_gauges.py placed "
                                        r"it in cell \(2, 0\)"):
        go()
    gauge_file(run, "s", "(2, 0)", [30000.0, 40000.0], [1.0, 2.0])
    assert "0 observed values inside the run" in go().read_text()
    with pytest.raises(PrepError, match="--wet-depth must be"):
        go("--wet-depth", "-1")
    with pytest.raises(PrepError, match="has no marks.txt"):
        go("--plotfile", str(run / "plt"))
    m = write_marks(tmp_path, [("m1", 594405.0, 4523615.0, 10.0)], head="id,x,y,z")
    prep = cli(tmp_path, "--marks", str(m), "--mark-columns", "x", "y", "z", "--mark-crs", UTM,
               sites=sites)
    with pytest.raises(PrepError, match="give --plotfile"):
        go()
    write_plotfile(run / "p1", {"max_depth": np.zeros((50, 99)),
                                "bed_elevation": np.zeros((50, 99))})
    with pytest.raises(PrepError, match="not the grid of gauges.txt"):
        go("--plotfile", str(run / "p1"))
    write_plotfile(run / "p2", {"max_depth": np.zeros((50, 100)),
                                "bed_elevation": np.zeros((50, 100))}, lo=(594400.5, 4523600.0))
    with pytest.raises(PrepError, match="not the grid of gauges.txt"):
        go("--plotfile", str(run / "p2"))
    write_plotfile(run / "p4", {"max_depth": np.zeros((50, 100)),
                                "bed_elevation": np.zeros((50, 100))}, cell=10.001)
    with pytest.raises(PrepError, match="not the grid of gauges.txt"):
        go("--plotfile", str(run / "p4"))
    write_plotfile(run / "p3", {"depth": np.zeros((50, 100)),
                                "bed_elevation": np.zeros((50, 100))})
    with pytest.raises(PrepError, match="no max_depth"):
        go("--plotfile", str(run / "p3"))


# --- scale= of an inflow (written by prepare_site.py --gauges-source) ------------

@pytest.mark.parametrize("line,match", [
    ("q1 USGS-01302020 inflow point 594500 4523700 scale=0", "above 0 and at most 10"),
    ("q1 USGS-01302020 inflow point 594500 4523700 scale=-1", "above 0 and at most 10"),
    ("q1 USGS-01302020 inflow point 594500 4523700 scale=10.5", "above 0 and at most 10"),
    ("q1 USGS-01302020 inflow point 594500 4523700 scale=nan", "not finite"),
    ("q1 USGS-01302020 inflow point 594500 4523700 scale=x", "'x' is not a number"),
    ("q1 USGS-01302020 inflow scale=0.9 point 594500 4523700", "needs 'point X Y' or 'line"),
    ("q1 USGS-01302020 inflow point 594500 4523700 scale=1 scale=1",
     "'scale=1': scale= is given twice"),
    ("q1 USGS-01302020 stage scale=0.9", "not 'at X Y' or 'datum=M'"),
])
def test_read_sites_scale_checks(tmp_path, line, match):
    with pytest.raises(PrepError, match=match):
        gauges.read_sites(sites_file(tmp_path, line + "\n"), grid())


def test_cli_scales_an_inflow(tmp_path):
    data = tmp_path / "data" / "usgs"
    write_record(data, SITE, usgs.DISCHARGE,
                 values([0, 900, 1800, 3600], [100, 200, 400, 0], "ft^3/s"))
    sites = sites_file(tmp_path, f"a {SITE} inflow line 594500 4523700 594500 4523800 "
                                 f"scale=0.75\nb {SITE} inflow point 594600 4523700 scale=10\n"
                                 f"c {SITE} inflow point 594700 4523700\n")
    s = gauges.read_sites(sites, grid())
    assert [x["scale"] for x in s] == [0.75, 10.0, None]
    out = cli(tmp_path, sites=sites)
    plain = table(out / "inflow_c.txt")[:, 1]
    assert table(out / "inflow_a.txt")[:, 1].tolist() == (plain * 0.75).tolist()
    assert table(out / "inflow_b.txt")[:, 1].tolist() == (plain * 10.0).tolist()
    assert "# times 0.75 (scale=" in (out / "inflow_a.txt").read_text()
    rec = (out / "gauges.txt").read_text()
    vol = 0.028316846592 * (150 * 900 + 300 * 900 + 200 * 1800)
    assert f"times 0.75 (scale=); peak {400 * 0.028316846592 * 0.75:.6g} m3/s, volume " \
           f"{vol * 0.75:.6g} m3" in rec
    assert "inflow c USGS-01302020 (TEST): 4 values" in rec


def test_cli_scales_a_geoglows_inflow(tmp_path):
    rid = 760021611
    start = dt.datetime(2021, 9, 1, 18, tzinfo=UTC)
    req = geoglows.retro_request(rid, start, END)
    folder = tmp_path / "data" / "geoglows"
    folder.mkdir(parents=True)
    rows = [f"time,{rid}"] + [f"2021-09-01 {h:02d}:00:00+00:00,{4.0}" for h in range(24)]
    (folder / geoglows.record_name(req)).write_text(json.dumps(
        {"request": req, "api": geoglows.API, "downloaded": "2026-12-04",
         "csv": "\n".join(rows) + "\n"}))
    sites = sites_file(tmp_path, f"g GEOGLOWS-{rid} inflow point 594500 4523700 scale=0.5\n")
    out = cli(tmp_path, sites=sites)
    q = table(out / "inflow_g.txt")
    assert set(q[:, 1].tolist()) == {2.0}
    assert "times 0.5 (scale=)" in (out / "gauges.txt").read_text()
    assert f"volume {2.0 * 21600:.6g} m3" in (out / "gauges.txt").read_text()


# --- lag= of an inflow (written by prepare_site.py --gauge-celerity) -------------

CFS = 0.028316846592
LAG = 10000.0                                     # 20000 m at 2 m/s


def triangle(t):
    """A gauge's discharge (ft3/s) at t s after START: 400 at 900 s, 0 beyond 9000 s of it."""
    return max(0.0, 400.0 - abs(t - 900.0) * 400.0 / 9000.0)


def lag_record(tmp_path, lag, first, last, site=SITE):
    """The record of [START - lag, END - lag] with a value of the triangle each
    900 s from `first` to `last` (s after START)."""
    t = list(range(first, last + 1, 900))
    w0, w1 = prepare_gauges.lag_window(START, END, lag)
    return write_record(tmp_path / "data" / "usgs", site, usgs.DISCHARGE,
                        values(t, [triangle(x) for x in t], "ft^3/s"), start=w0, end=w1), t


@pytest.mark.parametrize("line,match", [
    ("q1 USGS-01302020 inflow point 594500 4523700 lag=nan", "not finite"),
    ("q1 USGS-01302020 inflow point 594500 4523700 lag=inf", "not finite"),
    ("q1 USGS-01302020 inflow point 594500 4523700 lag=x", "'x' is not a number"),
    ("q1 USGS-01302020 inflow point 594500 4523700 lag=2592001",
     "lag=2592001 must be within 2.592e\\+06 s \\(30 days\\) of 0"),
    ("q1 USGS-01302020 inflow point 594500 4523700 lag=-2592001", "must be within"),
    ("q1 USGS-01302020 inflow point 594500 4523700 lag=5 lag=6", "'lag=5': lag= is given twice"),
    ("q1 USGS-01302020 inflow point 594500 4523700 LAG=5", "needs 'point X Y' or 'line"),
    ("q1 USGS-01302020 inflow lag=1 point 594500 4523700", "needs 'point X Y' or 'line"),
    ("q1 USGS-01302020 stage lag=1", "not 'at X Y' or 'datum=M'"),
    ("q1 GEOGLOWS-760021611 inflow point 594500 4523700 lag=1",
     "lag= is for the record of a USGS gauge, not for a GEOGLOWS reach"),
])
def test_read_sites_lag_checks(tmp_path, line, match):
    with pytest.raises(PrepError, match=match):
        gauges.read_sites(sites_file(tmp_path, line + "\n"), grid())


def test_read_sites_lag(tmp_path):
    p = sites_file(tmp_path, "a USGS-01302020 inflow point 594500 4523700 scale=0.5 lag=10000\n"
                             "b USGS-01302020 inflow point 594500 4523700 lag=-360.5 scale=2\n"
                             "c USGS-01302020 inflow point 594500 4523700 lag=2592000\n"
                             "d USGS-01302020 inflow point 594500 4523700 lag=0\n"
                             "e USGS-01302020 inflow point 594500 4523700\n"
                             "f USGS-01302020 inflow point 594500 4523700 lag=-0\n")
    s = gauges.read_sites(p, grid())
    assert [(x["scale"], x["lag"]) for x in s] == [(0.5, 10000.0), (2.0, -360.5),
                                                   (None, 2592000.0), (None, 0.0), (None, None),
                                                   (None, 0.0)]
    assert repr(s[5]["lag"]) == "0.0"                 # -0 is written as 0


def test_lag_window_is_the_run_moved_back_by_the_lag_and_widened_by_an_hour():
    s = dt.timedelta(seconds=1)
    assert prepare_gauges.LAG_MARGIN == 3600
    assert prepare_gauges.lag_window(START, END, 10000.0) == (START - 13600 * s, END - 6400 * s)
    assert prepare_gauges.lag_window(START, END, -3600.0) == (START, END + 7200 * s)
    assert prepare_gauges.lag_window(START, END, 0.0) == (START - 3600 * s, END + 3600 * s)
    assert prepare_gauges.lag_window(START, END, 0.5) == (START - 3601 * s, END + 3600 * s)
    assert prepare_gauges.lag_window(START, END, -0.5) == (START - 3600 * s, END + 3601 * s)


def test_cli_lags_an_inflow_from_an_upstream_gauge(tmp_path):
    """20000 m at 2 m/s: the gauge's record is written 10000 s later. The
    record read is that of 14:13:20 to 22:13:20, values each 900 s from
    -13500 to 14400 s; the table keeps those from -10800 s (at -800 s, the
    last before 0) to 11700 s (at 21700 s, the first after 21600). The peak
    moves from 900 s to 10900 s; no value changes but for the scale."""
    lag_record(tmp_path, LAG, -13500, 14400)
    write_record(tmp_path / "data" / "usgs", SITE, usgs.DISCHARGE,
                 values(range(0, 21601, 900), [triangle(x) for x in range(0, 21601, 900)],
                        "ft^3/s"))
    sites = sites_file(tmp_path, f"up {SITE} inflow point 594500 4523700 scale=0.75 "
                                 f"lag={LAG!r}\nno {SITE} inflow point 594600 4523700\n")
    out = cli(tmp_path, sites=sites)
    q, plain = table(out / "inflow_up.txt"), table(out / "inflow_no.txt")
    t = list(range(-10800, 11701, 900))
    assert q[:, 0].tolist() == [x + 10000.0 for x in t]
    assert q[0, 0] == -800.0 and q[-1, 0] == 21700.0 and len(q) == 26
    assert q[:, 1].tolist() == [triangle(x) * CFS * 0.75 for x in t]
    k, kp = int(np.argmax(q[:, 1])), int(np.argmax(plain[:, 1]))
    assert (plain[kp, 0], q[k, 0]) == (900.0, 10900.0)
    assert q[k, 0] - plain[kp, 0] == 10000.0
    assert q[k, 1] == 400.0 * CFS * 0.75 and plain[kp, 1] == 400.0 * CFS
    head = (out / "inflow_up.txt").read_text().splitlines()[:4]
    assert head[1].startswith("# times 0.75 (scale=")
    assert head[2] == ("# lag 10000.0 s (2.77778 h) (lag= of the sites file: the gauge's value "
                       "of time T is written at T + lag,")
    assert head[3] == ("# the travel time between the gauge and the inflow; from the record "
                       "of 2021-09-01T14:13:20Z to 2021-09-01T22:13:20Z)")
    rec = (out / "gauges.txt").read_text()
    assert ("inflow up USGS-01302020 (TEST): 26 values from -800 to 21700 s, largest gap 900 s"
            in rec)
    assert ("; times 0.75 (scale=); lag 10000.0 s (2.77778 h) (lag=), the record of "
            "2021-09-01T14:13:20Z to 2021-09-01T22:13:20Z; peak") in rec
    assert "does not span the whole period" not in rec    # a lag that is no multiple of 900 s
    assert "source local" in rec and "2 of 2" not in rec


def test_cli_lags_an_inflow_from_a_downstream_gauge(tmp_path):
    """A gauge 1 h of travel below the edge: its record is written 3600 s
    earlier. The record read is that of 18:00 to 02:00; the table keeps
    19:00 to 01:00, at 0 to 21600 s. A value at 9000 s of the gauge is at
    5400 s of the table."""
    lag_record(tmp_path, -3600.0, 0, 28800)
    sites = sites_file(tmp_path, f"dn {SITE} inflow point 594500 4523700 lag=-3600\n")
    out = cli(tmp_path, sites=sites)
    q = table(out / "inflow_dn.txt")
    t = list(range(3600, 25201, 900))
    assert q[:, 0].tolist() == [x - 3600.0 for x in t] and q[0, 0] == 0.0 and q[-1, 0] == 21600.0
    assert q[:, 1].tolist() == [triangle(x) * CFS for x in t]
    assert q[6].tolist() == [5400.0, triangle(9000.0) * CFS] and triangle(9000.0) == 40.0
    text = (out / "inflow_dn.txt").read_text()
    assert "# lag -3600.0 s (-1 h) (lag= of the sites file" in text
    assert "from the record of 2021-09-01T18:00:00Z to 2021-09-02T02:00:00Z)" in text
    assert "does not span the whole period" not in (out / "gauges.txt").read_text()


def test_cli_lag_needs_a_record_that_covers_the_moved_period(tmp_path):
    sites = sites_file(tmp_path, f"up {SITE} inflow point 594500 4523700 lag={LAG!r}\n")
    need = ("lag=10000.0 of USGS-01302020 needs its record from 2021-09-01T14:13:20Z to "
            "2021-09-01T22:13:20Z \\(the run moved by the lag, and 3600 s more at each end\\), "
            "but ")
    # the record of the run itself is not the one read
    write_record(tmp_path / "data" / "usgs", SITE, usgs.DISCHARGE,
                 values([0, 900], [1, 2], "ft^3/s"))
    with pytest.raises(PrepError, match="no record USGS-01302020_00060_20210901T141320_"
                                        "20210901T221320.json \\(--sites line 1: lag=10000.0, "
                                        "so the record of 2021-09-01T14:13:20Z to "
                                        "2021-09-01T22:13:20Z\\); give --download"):
        cli(tmp_path, sites=sites)
    # values that stop 11600 s before the end of the run, each 900 s
    p, _ = lag_record(tmp_path, LAG, -13500, 0)
    with pytest.raises(PrepError, match=need + "with the lag its values go from -3500 to 10000 "
                                        "s of a run of 0 to 21600 s, short by more than the "
                                        "median interval between them, 900 s"):
        cli(tmp_path, sites=sites)
    assert not (tmp_path / "out").exists()
    # values that begin 10000 s after the start of the run
    lag_record(tmp_path, LAG, 0, 14400)
    with pytest.raises(PrepError, match="go from 10000 to 24400 s"):
        cli(tmp_path, sites=sites)
    # an outage of 12600 s inside the record does not loosen the ends: the values, each 900 s
    # but for the outage, stop 2600 s before the end of the run
    t = list(range(-13500, -8999, 900)) + list(range(3600, 9001, 900))
    assert max(np.diff(t)) == 12600 and np.median(np.diff(t)) == 900
    w0, w1 = prepare_gauges.lag_window(START, END, LAG)
    write_record(tmp_path / "data" / "usgs", SITE, usgs.DISCHARGE,
                 values(t, [5.0] * len(t), "ft^3/s"), start=w0, end=w1)
    with pytest.raises(PrepError, match="go from -3500 to 19000 s .* median interval between "
                                        "them, 900 s"):
        cli(tmp_path, sites=sites)
    # 1000 s short at the start is more than one interval; 100 s and 800 s at the ends pass,
    # with the note of the end values
    lag_record(tmp_path, LAG, -9000, 14400)
    with pytest.raises(PrepError, match="go from 1000 to 24400 s"):
        cli(tmp_path, sites=sites)
    lag_record(tmp_path, LAG, -9900, 10800)
    out = cli(tmp_path, sites=sites)
    q = table(out / "inflow_up.txt")
    assert (q[0, 0], q[-1, 0]) == (100.0, 20800.0)
    assert "does not span the whole period" in (out / "gauges.txt").read_text()
    # one value tells no interval
    lag_record(tmp_path, LAG, 900, 900)
    with pytest.raises(PrepError, match=need + "the record holds one value: its sampling "
                                        "interval is not known"):
        cli(tmp_path, sites=sites)


def test_cli_lag_0_reads_the_wider_record_and_checks_its_ends(tmp_path):
    """lag=0 is a lag: the record of 17:00 to 01:00 is read and must reach
    both ends of the run. Without lag= a record that starts inside the run
    is written with a note."""
    w0, w1 = prepare_gauges.lag_window(START, END, 0.0)
    write_record(tmp_path / "data" / "usgs", SITE, usgs.DISCHARGE,
                 values(range(3600, 25201, 900), [5.0] * 25, "ft^3/s"), start=w0, end=w1)
    write_record(tmp_path / "data" / "usgs", SITE, usgs.DISCHARGE,
                 values(range(3600, 21601, 900), [5.0] * 21, "ft^3/s"))
    with pytest.raises(PrepError, match="lag=0.0 of USGS-01302020 .* go from 3600 to 25200 s"):
        cli(tmp_path, sites=sites_file(tmp_path, f"z {SITE} inflow point 594500 4523700 "
                                                 f"lag=-0\n"))
    out = cli(tmp_path, sites=sites_file(tmp_path, f"z {SITE} inflow point 594500 4523700\n"))
    assert "does not span the whole period" in (out / "gauges.txt").read_text()
    write_record(tmp_path / "data" / "usgs", SITE, usgs.DISCHARGE,
                 values(range(-3600, 25201, 900), [5.0] * 33, "ft^3/s"), start=w0, end=w1)
    out = cli(tmp_path, sites=sites_file(tmp_path, f"z {SITE} inflow point 594500 4523700 "
                                                   f"lag=-0\n"))
    assert table(out / "inflow_z.txt")[:, 0].tolist() == list(range(0, 21601, 900))
    assert "# lag 0.0 s (0 h) (lag=" in (out / "inflow_z.txt").read_text()


def test_cli_downloads_the_record_of_the_moved_period(tmp_path, monkeypatch):
    asked = []

    def fake(site, param, w0, w1, path, log):
        asked.append((site, param, w0, w1))
        t = list(range(int((w0 - START).total_seconds()),
                       int((w1 - START).total_seconds()) + 1, 900))
        write_record(path.parent, site, param, values(t, [5.0] * len(t), "ft^3/s"),
                     start=w0, end=w1)
    monkeypatch.setattr(usgs, "download", fake)
    sites = sites_file(tmp_path, f"up {SITE} inflow point 594500 4523700 lag=7200\n"
                                 f"dn {SITE} inflow point 594600 4523700 lag=-7200\n"
                                 f"no {SITE} inflow point 594700 4523700\n"
                                 f"up2 {SITE} inflow point 594800 4523700 lag=7200\n")
    out = cli(tmp_path, "--download", sites=sites)
    h = dt.timedelta(hours=1)
    assert asked == [(SITE, usgs.DISCHARGE, START - 3 * h, END - h),
                     (SITE, usgs.DISCHARGE, START + h, END + 3 * h),
                     (SITE, usgs.DISCHARGE, START, END)]
    for name in ("up", "dn", "no", "up2"):
        assert table(out / f"inflow_{name}.txt")[:, 0].tolist() == list(range(0, 21601, 900))
    assert "3 of 3 records downloaded" in (out / "gauges.txt").read_text()


def test_cli_without_a_lag_writes_the_table_of_before(tmp_path):
    """The whole text of an inflow table and its line in gauges.txt, as the
    script wrote them before lag= was read."""
    write_record(tmp_path / "data" / "usgs", SITE, usgs.DISCHARGE,
                 values([0, 900, 1800, 21600], [100, 200, 400, 0], "ft^3/s"))
    sites = sites_file(tmp_path, f"a {SITE} inflow point 594500 4523700 scale=0.5\n"
                                 f"c {SITE} inflow point 594700 4523700\n")
    out = cli(tmp_path, sites=sites)
    assert (out / "inflow_c.txt").read_text() == (
        "# USGS USGS-01302020 discharge (00060) in m3/s, t = 0 at 2021-09-01T18:00:00 UTC\n"
        "# time (s)  discharge (m3/s)\n"
        "0 2.8316846592\n900 5.6633693184\n1800 11.3267386368\n21600 0\n")
    assert (out / "inflow_a.txt").read_text() == (
        "# USGS USGS-01302020 discharge (00060) in m3/s, t = 0 at 2021-09-01T18:00:00 UTC\n"
        "# times 0.5 (scale= of the sites file: the ratio of the drainage areas)\n"
        "# time (s)  discharge (m3/s)\n"
        "0 1.4158423296\n900 2.8316846592\n1800 5.6633693184\n21600 0\n")
    rec = (out / "gauges.txt").read_text()
    assert ("inflow c USGS-01302020 (TEST): 4 values from 0 to 21600 s, largest gap 19800 s, "
            "all approved; peak 11.3267 m3/s, volume 123603 m3 from the first to the last "
            "value\n") in rec
    assert "(lag=)" not in rec and "; lag " not in rec
