"""Tests of the GEOGLOWS inflows of tools/prepare_gauges.py on synthetic records.

No network: the records are written here in the layout of
flume_prep/geoglows.py (the CSV of the GEOGLOWS REST API inside JSON), and
the download is replaced by a stand-in that serves that CSV.
Run from the repository: python3 -m pytest tools/tests
"""
import datetime as dt
import io
import json
import math
import sys
from pathlib import Path

import urllib.error

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

from flume_prep import gauges, geoglows, usgs  # noqa: E402
from flume_prep.grid import Grid, PrepError  # noqa: E402

import prepare_gauges  # noqa: E402

UTM = "EPSG:26918"
UTC = dt.timezone.utc
GRID = dict(crs=UTM, x0=594400.0, y0=4523600.0, nx=100, ny=50, cell=10.0)
RID = 621054340
SITE = f"GEOGLOWS-{RID}"
H = dt.timedelta(hours=1)


def grid():
    return Grid(**GRID)


def stamp(t, sep=" "):
    return t.strftime(f"%Y-%m-%d{sep}%H:%M:%S") + "+00:00"


def retro_csv(first, values, rid=RID):
    lines = [f"time,{rid}"]
    for k, v in enumerate(values):
        lines.append(f"{stamp(first + k * H)},{v}")
    return "\n".join(lines) + "\n"


def ens_csv(issue, rows):
    """rows: (hours after issue, {column 1..52: value}); missing columns are empty."""
    head = "datetime," + ",".join(f"ensemble_{k:02d}" for k in range(1, 53))
    lines = [head]
    for h, vals in rows:
        lines.append(stamp(issue + h * H, "T") + ","
                     + ",".join(str(vals[k]) if k in vals else "" for k in range(1, 53)))
    return "\n".join(lines) + "\n"


def full(v):
    """Members 1 to 51 at v (a number or a function of the member)."""
    return {k: (v(k) if callable(v) else v) for k in range(1, 52)}


def write(folder, req, text):
    folder.mkdir(parents=True, exist_ok=True)
    p = folder / geoglows.record_name(req)
    p.write_text(json.dumps({"request": req, "api": geoglows.API, "downloaded": "2026-11-30",
                             "csv": text}))
    return p


def rec(req, text):
    return {"request": req, "csv": text}


def sites_file(tmp_path, text):
    p = tmp_path / "sites.txt"
    p.write_text(text)
    return p


def cli(tmp_path, *extra, sites=None, start="2026-11-20T05:30", end="2026-11-20T10:00"):
    args = ["--crs", UTM, "--lower", str(GRID["x0"]), str(GRID["y0"]),
            "--cells", str(GRID["nx"]), str(GRID["ny"]), "--cell", str(GRID["cell"]),
            "--start", start, "--end", end, "--sites", str(sites),
            "--data", str(tmp_path / "data"), "--out", str(tmp_path / "out"), *extra]
    return prepare_gauges.run(prepare_gauges.parse(args), log=lambda *a, **k: None)


def table(path):
    return np.loadtxt(path, comments="#", ndmin=2)


def step_volume(times, q, t_end):
    """What FLUME takes from a step table over [0, t_end]: each q held to the next time."""
    edges = list(times[1:]) + [t_end]
    return math.fsum(v * (b - a) for a, b, v in zip(times, edges, q))


START = dt.datetime(2026, 11, 20, 5, 30, tzinfo=UTC)
END = dt.datetime(2026, 11, 20, 10, 0, tzinfo=UTC)
ISSUE = dt.datetime(2026, 11, 20, tzinfo=UTC)


# --- ids, options and requests ----------------------------------------------------

@pytest.mark.parametrize("site", ["GEOGLOWS-62105434", "GEOGLOWS-0621054340",
                                  "GEOGLOWS-6210543400", "GEOGLOWS-62105434x",
                                  "GEOGLOWS-", "GEOGLOWS-012345678",
                                  "geoglows-621054340", "Geoglows-621054340"])
def test_river_id_checks(site):
    with pytest.raises(PrepError, match="9-digit river id"):
        geoglows.river_id(site, "w")


def test_river_id():
    assert geoglows.river_id(SITE, "w") == RID
    assert geoglows.is_geoglows(SITE) and not geoglows.is_geoglows("USGS-01302020")


def test_sites_file_takes_geoglows_inflows_only(tmp_path):
    s = gauges.read_sites(sites_file(tmp_path, f"r {SITE} inflow point 594800 4523800\n"),
                          grid())
    assert s[0]["site"] == SITE and s[0]["where"] == ("point", [594800.0, 4523800.0])
    with pytest.raises(PrepError, match="line 1: a GEOGLOWS reach gives a discharge only"):
        gauges.read_sites(sites_file(tmp_path, f"r {SITE} stage\n"), grid())
    for bad in ("GEOGLOWS-1234", "geoglows-621054340"):
        with pytest.raises(PrepError, match="9-digit river id"):
            gauges.read_sites(sites_file(tmp_path, f"r {bad} inflow point 594800 4523800\n"),
                              grid())


@pytest.mark.parametrize("text,want", [("1", 1), ("51", 51), ("52", 52), ("mean", "mean"),
                                       ("median", "median"), ("min", "min"), ("max", "max")])
def test_member(text, want):
    assert geoglows.parse_member(text) == want


@pytest.mark.parametrize("text", ["0", "53", "01", "1.0", "Mean", "avg", ""])
def test_member_checks(text):
    with pytest.raises(PrepError, match="--member"):
        geoglows.parse_member(text)


def test_date():
    assert geoglows.parse_date("20261120") == ISSUE
    for bad in ("2026-11-20", "20261320", "20261131", "2026112"):
        with pytest.raises(PrepError, match="--forecast-date"):
            geoglows.parse_date(bad)


def test_retro_request_covers_the_last_hour():
    # the API answers from 00:00 of start_date to 00:00 of end_date
    req = geoglows.retro_request(RID, START, END)
    assert (req["start_date"], req["end_date"]) == ("20261120", "20261121")
    req = geoglows.retro_request(RID, START, dt.datetime(2026, 11, 21, tzinfo=UTC))
    assert req["end_date"] == "20261122"
    assert geoglows.url_of(req) == (f"{geoglows.API}/retrospectivehourly/{RID}?format=csv&"
                                    "start_date=20261120&end_date=20261122")
    req = geoglows.request_of(RID, geoglows.ENSEMBLE, date=ISSUE)
    assert geoglows.url_of(req) == (f"{geoglows.API}/forecastensemble/{RID}?format=csv&"
                                    "date=20261120")


# --- retrospective -----------------------------------------------------------------

def test_retro_intervals_start_at_their_time():
    req = geoglows.retro_request(RID, START, END)
    ivs = geoglows.intervals(rec(req, retro_csv(ISSUE, [1, 2, 3])), "r")
    assert ivs == [(ISSUE, ISSUE + H, 1.0), (ISSUE + H, ISSUE + 2 * H, 2.0),
                   (ISSUE + 2 * H, ISSUE + 3 * H, 3.0)]


@pytest.mark.parametrize("text,match", [
    (retro_csv(ISSUE, [1, 2], rid=RID + 1), "header"),
    (f"time,{RID}\n{stamp(ISSUE)},1\n{stamp(ISSUE + 2 * H)},2\n", "is not one hour"),
    (f"time,{RID}\n{stamp(ISSUE)},1\n{stamp(ISSUE)},2\n", "is not one hour"),
    (retro_csv(ISSUE, [1, ""]), "is not a number"),
    (retro_csv(ISSUE, [1, "nan"]), "not finite"),
    (retro_csv(ISSUE, [1, -0.5]), "below 0"),
    (f"time,{RID}\n2026-11-20 00:00:00-04:00,1\n", "not in UTC"),
    (f"time,{RID}\nNov 20,1\n", "not an ISO 8601 time"),
    (f"time,{RID}\n{stamp(ISSUE)},1,2\n", "not a time and a discharge"),
    (f"time,{RID}\n", "no values"),
    (f"time,{RID}\n2026-11-20 00:30:00+00:00,1\n", "is not a whole hour"),
])
def test_retro_checks(text, match):
    req = geoglows.retro_request(RID, START, END)
    with pytest.raises(PrepError, match=match):
        geoglows.intervals(rec(req, text), "r")


def test_negative_zero_is_zero():
    req = geoglows.retro_request(RID, START, END)
    q = geoglows.intervals(rec(req, retro_csv(ISSUE, ["-0.0"])), "r")[0][2]
    assert q == 0.0 and math.copysign(1.0, q) == 1.0


# --- forecast ----------------------------------------------------------------------

def forecast_rows():
    # issue time: the initial state; members 1-51 every 3 h, member 52 every hour
    rows = [(0, {**full(10.0), 52: 10.0})]
    for h in range(1, 13):
        v = {52: 100.0 + h}
        if h % 3 == 0:
            v.update(full(lambda k, h=h: float(k + h)))
        rows.append((h, v))
    rows.append((15, full(7.0)))       # member 52 ends; the ensemble goes on
    return rows


def test_forecast_steps_start_at_their_time():
    # as in the retrospective: the value at t is the mean from t to t + step
    req = geoglows.request_of(RID, geoglows.ENSEMBLE, date=ISSUE)
    r = rec(req, ens_csv(ISSUE, forecast_rows()))
    ivs = geoglows.intervals(r, "r", member=5)
    assert ivs[0] == (ISSUE, ISSUE + 3 * H, 10.0)         # the issue time is the first step
    assert ivs[1] == (ISSUE + 3 * H, ISSUE + 6 * H, 8.0)
    assert [iv[2] for iv in ivs] == [10.0, 8.0, 11.0, 14.0, 17.0, 7.0]
    assert ivs[-1][:2] == (ISSUE + 15 * H, ISSUE + 18 * H)
    hr = geoglows.intervals(r, "r", member=52)
    assert len(hr) == 13 and hr[0] == (ISSUE, ISSUE + H, 10.0)
    assert hr[1] == (ISSUE + H, ISSUE + 2 * H, 101.0) and hr[-1][1] == ISSUE + 13 * H


def test_forecast_statistics():
    req = geoglows.request_of(RID, geoglows.ENSEMBLE, date=ISSUE)
    r = rec(req, ens_csv(ISSUE, forecast_rows()))
    # at 03:00 the members hold k + 3, k = 1..51: mean = median = 29, min 4, max 54
    assert geoglows.intervals(r, "r", member="mean")[1][2] == 29.0
    assert geoglows.intervals(r, "r", member="median")[1][2] == 29.0
    assert geoglows.intervals(r, "r", member="min")[1][2] == 4.0
    assert geoglows.intervals(r, "r", member="max")[1][2] == 54.0
    # a skewed ensemble: the median is not the mean
    rows = [(0, full(1.0)), (3, full(lambda k: 1.0 if k <= 25 else 1000.0))]
    r = rec(req, ens_csv(ISSUE, rows))
    assert geoglows.intervals(r, "r", member="median")[1][2] == 1000.0
    assert geoglows.intervals(r, "r", member="mean")[1][2] == pytest.approx(
        (25 + 26 * 1000.0) / 51, rel=1e-15)


def test_forecast_checks():
    req = geoglows.request_of(RID, geoglows.ENSEMBLE, date=ISSUE)
    part = dict(full(1.0))
    del part[17]
    for rows, member, match in [
        ([(1, full(1.0)), (3, full(1.0))], 1, "is not the issue time"),
        ([(0, full(1.0)), (3, part)], "mean", "are not all given"),
        ([(0, full(1.0)), (3, full(1.0)), (3, full(2.0))], 1, "is not after"),
        ([(0, full(1.0)), (3, full(-1.0))], 2, "below 0"),
        ([(0, {52: 1.0}), (3, full(1.0))], 1, "no value at the issue time"),
        ([(0, {52: 1.0})], 1, "no forecast value"),
        ([(0, full(1.0)), (3, full(1.0)), (9, full(1.0))], "max", "is not 3 h"),
        ([(0, {**full(1.0), 52: 1.0}), (2, {52: 1.0})], 52, "is not 1 h"),
    ]:
        with pytest.raises(PrepError, match=match):
            geoglows.intervals(rec(req, ens_csv(ISSUE, rows)), "r", member=member)
    with pytest.raises(PrepError, match="header"):
        geoglows.intervals(rec(req, "datetime,flow_median\n" + stamp(ISSUE, "T") + ",1\n"),
                           "r", member=1)
    short = ens_csv(ISSUE, [(0, full(1.0))]).splitlines()
    short[1] = short[1].rsplit(",", 1)[0]
    with pytest.raises(PrepError, match="has 52 fields, not 53"):
        geoglows.intervals(rec(req, "\n".join(short)), "r", member=1)


# --- the table FLUME reads -----------------------------------------------------------

def test_table_cuts_to_the_period_and_keeps_the_volume():
    ivs = [(ISSUE + k * H, ISSUE + (k + 1) * H, float(k + 1)) for k in range(24)]
    times, q, t_end, vol, peak = geoglows.table(ivs, START, END)
    # hours 05:00 to 09:00 overlap [05:30, 10:00]
    assert times == [0.0, 1800.0, 5400.0, 9000.0, 12600.0]
    assert q == [6.0, 7.0, 8.0, 9.0, 10.0] and peak == 10.0
    assert t_end == 16200.0
    # the volume inside the period: half of hour 05 and hours 06 to 09
    assert vol == 6.0 * 1800 + (7.0 + 8.0 + 9.0 + 10.0) * 3600
    assert step_volume(times, q, (END - START).total_seconds()) == vol


def test_table_checks():
    ivs = [(ISSUE, ISSUE + H, 1.0), (ISSUE + 2 * H, ISSUE + 3 * H, 1.0)]
    with pytest.raises(PrepError, match="gap from 2026-11-20T01:00Z to 2026-11-20T02:00Z"):
        geoglows.table(ivs, ISSUE, ISSUE + 3 * H)
    # FLUME would hold an end value over what the record does not cover
    for a, b in [(ISSUE + 5 * H, ISSUE + 6 * H), (ISSUE + 2 * H, ISSUE + 3 * H + 1e-3 * H),
                 (ISSUE - 60 * dt.timedelta(seconds=1), ISSUE + H)]:
        with pytest.raises(PrepError, match="not all of .*delete it to fetch it again"):
            geoglows.table(ivs, a, b)
    assert geoglows.table(ivs, ISSUE + 2 * H, ISSUE + 3 * H)[3] == 3600.0   # exactly covered


# --- the command ---------------------------------------------------------------------

def retro_case(tmp_path, values=None):
    req = geoglows.retro_request(RID, START, END)
    values = values if values is not None else [float(k + 1) for k in range(25)]
    write(tmp_path / "data" / "geoglows", req, retro_csv(ISSUE, values))
    return sites_file(tmp_path, f"trib {SITE} inflow line 594500 4523700 594500 4523900\n")


def test_retrospective_inflow(tmp_path):
    out = cli(tmp_path, sites=retro_case(tmp_path))
    t = table(out / "inflow_trib.txt")
    assert t[:, 0].tolist() == [0.0, 1800.0, 5400.0, 9000.0, 12600.0]
    assert t[:, 1].tolist() == [6.0, 7.0, 8.0, 9.0, 10.0]
    deck = (out / "gauges.inputs").read_text()
    assert "flume.inflows.trib.interpolation = step\n" in deck
    assert "flume.inflows.trib.line = 594500.0 4523700.0 594500.0 4523900.0\n" in deck
    head = (out / "inflow_trib.txt").read_text().splitlines()
    assert f"GEOGLOWS v2 river {RID}, retrospective hourly mean" in head[0]
    assert "CC BY 4.0" in head[1] and "10.1111/jfr3.12859" in head[1]
    txt = (out / "gauges.txt").read_text()
    assert "volume 133200 m3 inside the period" in txt
    assert ("credit GEOGLOWS Hydrological Model Version 2 was accessed on 2026-11-30 from "
            "https://registry.opendata.aws/geoglows-v2, through "
            "https://geoglows.ecmwf.int/api/v2;") in txt
    assert "CC BY 4.0" in txt and "10.1111/jfr3.12859" in txt


def test_short_record_stops(tmp_path):
    # the API answers with what it holds: a record made before the period was published
    sites = retro_case(tmp_path, [1.0] * 8)     # 00:00 to 08:00, the period ends at 10:00
    with pytest.raises(PrepError, match="spans 2026-11-20T00:00Z to 2026-11-20T08:00Z, not all "
                                        "of .*delete it"):
        cli(tmp_path, sites=sites)
    assert not (tmp_path / "out").exists()


def test_forecast_inflow_beside_a_usgs_inflow(tmp_path):
    req = geoglows.request_of(RID, geoglows.ENSEMBLE, date=ISSUE)
    write(tmp_path / "data" / "geoglows", req, ens_csv(ISSUE, forecast_rows()))
    start, end = ISSUE, ISSUE + 12 * H
    u = tmp_path / "data" / "usgs"
    u.mkdir(parents=True)
    usite = "USGS-01302020"
    (u / usgs.record_name(usite, usgs.DISCHARGE, start, end)).write_text(json.dumps({
        "request": usgs.request_of(usite, usgs.DISCHARGE, start, end), "api": usgs.API,
        "downloaded": "2026-11-30",
        "location": {"id": usite, "name": "T", "lon": -73.87, "lat": 40.86,
                     "altitude_ft": 1.0, "vertical_datum": "NAVD88"},
        "values": [[stamp(start + k * H, "T"), "100", "ft^3/s", "Approved", None]
                   for k in range(13)]}))
    sites = sites_file(tmp_path, f"trib {SITE} inflow point 594800 4523800\n"
                                 f"main {usite} inflow point 594900 4523800\n")
    out = cli(tmp_path, "--geoglows", "forecast", "--forecast-date", "20261120",
              "--member", "max", sites=sites, start="2026-11-20T00:00", end="2026-11-20T12:00")
    t = table(out / "inflow_trib.txt")
    assert t[:, 0].tolist() == [0.0, 10800.0, 21600.0, 32400.0]
    assert t[:, 1].tolist() == [10.0, 54.0, 57.0, 60.0]
    deck = (out / "gauges.inputs").read_text()
    assert "flume.inflows.names = trib main\n" in deck
    assert "flume.inflows.trib.interpolation = step\n" in deck
    assert "flume.inflows.main.interpolation = linear\n" in deck
    txt = (out / "gauges.txt").read_text()
    assert "forecast of 20261120 00 UTC, max of members 1 to 51" in txt
    assert "volume 1.9548e+06 m3 inside the period" in txt       # (10+54+57+60) * 10800


@pytest.mark.parametrize("extra,match", [
    (["--forecast-date", "20261120"], "need --geoglows forecast"),
    (["--member", "3"], "need --geoglows forecast"),
    (["--geoglows", "retrospective", "--member", "3"], "need --geoglows forecast"),
    (["--geoglows", "retrospective", "--forecast-date", "20261120"], "need --geoglows forecast"),
    (["--geoglows", "forecast"], "needs --forecast-date"),
    (["--geoglows", "forecast", "--forecast-date", "20261120", "--member", "53"], "--member"),
])
def test_option_checks(tmp_path, extra, match):
    with pytest.raises(PrepError, match=match):
        cli(tmp_path, *extra, sites=retro_case(tmp_path))


def test_geoglows_options_need_a_reach(tmp_path):
    sites = sites_file(tmp_path, "b USGS-01302020 inflow point 594800 4523800\n")
    for extra in (["--geoglows", "retrospective"], ["--member", "1"],
                  ["--forecast-date", "20261120"]):
        with pytest.raises(PrepError, match="need a GEOGLOWS- site"):
            cli(tmp_path, *extra, sites=sites)


def test_records_are_checked(tmp_path):
    sites = sites_file(tmp_path, f"trib {SITE} inflow point 594800 4523800\n")
    with pytest.raises(PrepError, match="no record GEOGLOWS-621054340_retrospectivehourly_"
                                        "20261120_20261121.json; give --download"):
        cli(tmp_path, sites=sites)
    other = geoglows.retro_request(RID, START, END + dt.timedelta(days=3))
    p = write(tmp_path / "data" / "geoglows", geoglows.retro_request(RID, START, END), "x")
    p.write_text(json.dumps({"request": other, "csv": "x", "downloaded": "2026-11-30"}))
    with pytest.raises(PrepError, match="written for .*delete it to fetch it again"):
        cli(tmp_path, sites=sites)
    p.write_text(json.dumps({"request": geoglows.retro_request(RID, START, END), "csv": "x"}))
    with pytest.raises(PrepError, match="no csv or no date"):
        cli(tmp_path, sites=sites)
    p.write_text("not json")
    with pytest.raises(PrepError, match="not a GEOGLOWS record"):
        cli(tmp_path, sites=sites)


def test_period_outside_the_record_names_the_file(tmp_path):
    sites = retro_case(tmp_path, [1.0, 2.0])         # 00:00 to 02:00 only
    with pytest.raises(PrepError, match=r"geoglows[/\\]GEOGLOWS-621054340_.*\.json: the record "
                                        r"spans"):
        cli(tmp_path, sites=sites)


class Answer(io.BytesIO):
    """A stand-in for the answer of urlopen."""

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def test_download(tmp_path, monkeypatch):
    seen = []

    def fake(req, timeout):
        seen.append(req.full_url)
        return Answer(b"\xef\xbb\xbf" + retro_csv(ISSUE, [2.0] * 25).encode())   # with a BOM
    monkeypatch.setattr(geoglows, "urlopen", fake)
    sites = sites_file(tmp_path, f"trib {SITE} inflow point 594800 4523800\n")
    out = cli(tmp_path, "--download", sites=sites)
    assert seen == [f"{geoglows.API}/retrospectivehourly/{RID}?format=csv&"
                    "start_date=20261120&end_date=20261121"]
    assert "1 of 1 records downloaded from https://geoglows.ecmwf.int/api/v2\n" in (
        out / "gauges.txt").read_text()
    cli(tmp_path, "--download", sites=sites)        # kept: no second request
    assert len(seen) == 1


@pytest.mark.parametrize("body,want", [
    (b'{"error":"Invalid request: Data not found for date 2026121500."}',
     "HTTP 400: Invalid request: Data not found for date 2026121500"),
    (b"<html>bad</html>", "HTTP 400: <html>bad</html>"),
    (b"", "HTTP 400: BAD REQUEST"),
])
def test_download_error_answer(tmp_path, monkeypatch, body, want):
    # the API answers a bad request with HTTP 400 and its reason in JSON
    def fake(req, timeout):
        raise urllib.error.HTTPError(req.full_url, 400, "BAD REQUEST", {}, io.BytesIO(body))
    monkeypatch.setattr(geoglows, "urlopen", fake)
    sites = sites_file(tmp_path, f"trib {SITE} inflow point 594800 4523800\n")
    with pytest.raises(PrepError, match=want):
        cli(tmp_path, "--download", sites=sites)
    assert not list((tmp_path / "data" / "geoglows").glob("*"))


def test_download_json_error_with_status_200(tmp_path, monkeypatch):
    monkeypatch.setattr(geoglows, "urlopen", lambda req, timeout: Answer(
        b'{"error": "river_id must be a 9 digit integer"}'))
    sites = sites_file(tmp_path, f"trib {SITE} inflow point 594800 4523800\n")
    with pytest.raises(PrepError, match="GEOGLOWS .*: river_id must be a 9 digit integer"):
        cli(tmp_path, "--download", sites=sites)


def test_forecast_member_defaults_to_the_mean(tmp_path):
    req = geoglows.request_of(RID, geoglows.ENSEMBLE, date=ISSUE)
    rows = [(0, full(1.0)), (3, full(lambda k: 1.0 if k <= 25 else 1000.0))]
    write(tmp_path / "data" / "geoglows", req, ens_csv(ISSUE, rows))
    sites = sites_file(tmp_path, f"trib {SITE} inflow point 594800 4523800\n")
    out = cli(tmp_path, "--geoglows", "forecast", "--forecast-date", "20261120", sites=sites,
              start="2026-11-20T03:00", end="2026-11-20T06:00")
    assert table(out / "inflow_trib.txt")[0, 1] == pytest.approx((25 + 26 * 1000.0) / 51,
                                                                 rel=1e-12)
    assert "mean of members 1 to 51" in (out / "gauges.txt").read_text()
