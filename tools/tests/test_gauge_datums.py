"""Tests of the tidal datums of prepare_gauges.py (flume_prep/coops.py) and of
its message for a tidal site.

No network: the answers of the NOAA CO-OPS Metadata API are written here in
its layout (units, epoch, OrthometricDatum and a list of datums), and the
download is replaced by a stand-in.
Run from the repository: python3 -m pytest tools/tests
"""
import copy
import json
import sys
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from flume_prep import coops, gauges, usgs  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402

from test_prepare_gauges import (END, SITE, START, cli, grid, sites_file,  # noqa: E402
                                 table, values, write_record)

STATION = "8599999"       # synthetic: no such station
DAY = "2026-12-20"        # the day of the download in the records written here


def answer(navd=1.250, **datums):
    """An answer in the layout of the API: heights in m above the station
    datum (STND), with the ranges and intervals it also lists."""
    levels = dict({"MHHW": 2.5, "MHW": 2.4, "DTL": 1.75, "MTL": 1.7, "MSL": 1.75, "MLW": 1.1,
                   "MLLW": 1.000}, **datums)
    rows = [{"name": "STND", "description": "Station Datum", "value": 0.0}]
    rows += [{"name": k, "description": k, "value": v} for k, v in levels.items()]
    rows += [{"name": "GT", "description": "Great Diurnal Range", "value": 1.5},
             {"name": "MN", "description": "Mean Range of Tide", "value": 1.3}]
    if navd is not None:
        rows.append({"name": "NAVD88", "description": "North American Vertical Datum of 1988",
                     "value": navd})
    return {"accepted": "Nov 19 2012", "superseded": "", "epoch": "1983-2001",
            "units": "meters", "OrthometricDatum": "NAVD88" if navd is not None else "Ortho",
            "datums": rows}


def record(body, station=STATION):
    return {"request": coops.request_of(station), "api": coops.API, "downloaded": DAY,
            "answer": body}


def write_datums(tmp_path, body, station=STATION):
    folder = tmp_path / "data" / "coops"
    folder.mkdir(parents=True, exist_ok=True)
    p = folder / coops.record_name(station)
    p.write_text(json.dumps(record(body, station)))
    return p


def stage_record(tmp_path, heights_ft=(0.0, 1.0), datum="NAVD88", altitude=49.86):
    write_record(tmp_path / "data" / "usgs", SITE, usgs.GAGE_HEIGHT,
                 values([0, 900], heights_ft, "ft"), datum=datum, altitude=altitude)


# --- coops.py -------------------------------------------------------------------

def test_offset_by_hand():
    # MLLW 1.000 m and NAVD88 1.250 m above the station datum: MLLW is 0.25 m
    # below NAVD88, so 0.5 m above MLLW is 0.25 m on NAVD88
    off, d, ref, epoch = coops.offset(record(answer()), "MLLW", "r")
    assert (off, d, ref, epoch) == (-0.25, 1.0, 1.25, "1983-2001")
    assert 0.5 + off == 0.25
    # each datum reads its own row: MHHW 2.5 - 1.25, MSL 1.75 - 1.25
    assert coops.offset(record(answer()), "MHHW", "r")[0] == 1.25
    assert coops.offset(record(answer()), "MSL", "r")[0] == 0.5
    assert coops.offset(record(answer(MTL=1.25)), "MTL", "r")[0] == 0.0


def test_offset_of_the_battery():
    # NOAA CO-OPS station 8518750, The Battery, NY, epoch 1983-2001, read on
    # 2026-12-22 from https://api.tidesandcurrents.noaa.gov/mdapi/prod/webapi/
    # stations/8518750/datums.json?units=metric
    # (m above the station datum): MHHW 2.543, MSL 1.785, MLLW 1.002, NAVD88 1.848
    rec = record(answer(navd=1.848, MHHW=2.543, MSL=1.785, MLLW=1.002), "8518750")
    assert coops.offset(rec, "MLLW", "r")[0] == pytest.approx(-0.846, abs=1e-12)
    assert coops.offset(rec, "MSL", "r")[0] == pytest.approx(-0.063, abs=1e-12)
    assert coops.offset(rec, "MHHW", "r")[0] == pytest.approx(0.695, abs=1e-12)
    # 1 m above MLLW is 0.154 m on NAVD88
    assert 1.0 + coops.offset(rec, "MLLW", "r")[0] == pytest.approx(0.154, abs=1e-12)


def change(body, **top):
    out = copy.deepcopy(body)
    out.update(top)
    return out


def with_row(body, name, value):
    out = copy.deepcopy(body)
    out["datums"] = [r for r in out["datums"] if r["name"] != name] + (
        [] if value is ... else [{"name": name, "value": value}])
    return out


@pytest.mark.parametrize("body,name,match", [
    (answer(navd=None), "MLLW", "has no NAVD88 value .its orthometric datum is 'Ortho'.*"
                                "datum=<m>"),
    # NAVD88 named, no height of it (Grand Isle, LA, 8761724, on 2026-12-22)
    (with_row(answer(), "NAVD88", ...), "MLLW",
     "has no NAVD88 value .NOAA names NAVD88 as its orthometric datum but publishes no "
     "height of it., so MLLW there"),
    (with_row(answer(), "MLLW", ...), "MLLW", "has no datum MLLW; it holds STND, MHHW"),
    (change(answer(), units="feet"), "MLLW", "units 'feet', not 'meters'"),
    (change(answer(), units=None), "MLLW", "units None, not 'meters'"),
    (with_row(answer(), "MLLW", float("nan")), "MLLW", "MLLW nan is not a finite number"),
    (with_row(answer(), "MLLW", None), "MLLW", "MLLW None is not a finite number"),
    (with_row(answer(), "MLLW", "1.0"), "MLLW", "MLLW '1.0' is not a finite number"),
    (with_row(answer(), "MLLW", True), "MLLW", "MLLW True is not a finite number"),
    (with_row(answer(), "NAVD88", float("inf")), "MLLW", "NAVD88 inf is not a finite number"),
    (change(answer(), datums=None), "MLLW", "no list of datums"),
    (change(answer(), datums=[1]), "MLLW", "no list of datums"),
    (change(answer(), datums=[]), "MLLW", "no list of datums"),
    (change(answer(), OrthometricDatum="NGVD29"), "MLLW",
     "orthometric datum is 'NGVD29', not NAVD88"),
    (answer(), "GT", "datum 'GT' is not one of MHHW"),
    (answer(), "STND", "datum 'STND' is not one of MHHW"),
    (answer(), "NAVD88", "datum 'NAVD88' is not one of MHHW"),
    (answer(navd=21.5), "MLLW", "MLLW 1.0 m - NAVD88 21.5 m is beyond 20 m"),
    (answer(navd=-19.5), "MLLW", "MLLW 1.0 m - NAVD88 -19.5 m is beyond 20 m"),
])
def test_offset_checks(body, name, match):
    with pytest.raises(PrepError, match=match):
        coops.offset(record(body), name, "r")


def test_offset_bound_and_epoch():
    assert coops.offset(record(answer(navd=21.0)), "MLLW", "r")[0] == -20.0     # at the bound
    assert coops.offset(record(answer(navd=-19.0)), "MLLW", "r")[0] == 20.0
    for epoch in (None, "", "  "):
        assert coops.offset(record(change(answer(), epoch=epoch)), "MLLW", "r")[3] == "not given"
    two = copy.deepcopy(answer())
    two["datums"].append({"name": "MLLW", "value": 1.1})
    with pytest.raises(PrepError, match="2 values of MLLW"):
        coops.offset(record(two), "MLLW", "r")


def test_parse_datum():
    assert coops.parse_datum("MLLW@8518750", "w") == ("MLLW", "8518750")
    for name in coops.TIDAL:
        assert coops.parse_datum(f"{name}@0000001", "w") == (name, "0000001")
    for bad in ("MLLW@", "@8518750", "MLLW@851875", "MLLW@85187500", "mllw@8518750",
                "GT@8518750", "NAVD88@8518750", "STND@8518750", "MLLW@8518750@1",
                "MLLW@85l8750", "MLLW", "x", ""):
        with pytest.raises(PrepError) as e:
            coops.parse_datum(bad, "w")
        assert str(e.value) == (
            f"w: datum={bad} must be a number of metres, or NAME@STATION with NAME one of "
            f"MHHW, MHW, DTL, MTL, MSL, MLW, MLLW (upper case) and STATION the 7 digits of a "
            f"NOAA CO-OPS tide station, such as MLLW@8518750")


def test_download_and_load(tmp_path, monkeypatch):
    seen = []

    def fake_open(url, **kw):
        seen.append((url, kw))
        return json.dumps(answer()).encode()

    monkeypatch.setattr(coops, "_open", fake_open)
    p = tmp_path / coops.record_name(STATION)
    coops.download(STATION, p, log=lambda *a: None)
    # the station and the units are all the request holds
    assert seen == [(coops.API + f"/stations/{STATION}/datums.json?units=metric", {})]
    rec = coops.load(p, STATION)
    assert rec["answer"] == answer() and rec["api"] == coops.API
    assert len(rec["downloaded"]) == 10
    assert coops.offset(rec, "MLLW", p)[0] == -0.25
    with pytest.raises(PrepError, match="written for .*delete it to fetch it again"):
        coops.load(p, "8518750")
    # an unknown station: the API answers with no list; an empty list is no datums
    q = tmp_path / "none.json"
    for body in (json.dumps(change(answer(), datums=None)).encode(), b"[]",
                 json.dumps(change(answer(), datums=[])).encode()):
        monkeypatch.setattr(coops, "_open", lambda url, body=body: body)
        with pytest.raises(PrepError, match="holds no datums of a station of that id"):
            coops.download(STATION, q, log=lambda *a: None)
    monkeypatch.setattr(coops, "_open", lambda url: b"<html>")
    with pytest.raises(PrepError, match="the answer is not JSON"):
        coops.download(STATION, q, log=lambda *a: None)
    assert not q.exists()
    q.write_text("{")
    with pytest.raises(PrepError, match="not a NOAA CO-OPS record"):
        coops.load(q, STATION)
    for part in ({"downloaded": DAY, "answer": []}, {"answer": answer()},
                 {"downloaded": None, "answer": answer()}):
        q.write_text(json.dumps(dict({"request": coops.request_of(STATION)}, **part)))
        with pytest.raises(PrepError, match="a request, the day of the download and an "
                                            "answer needed"):
            coops.load(q, STATION)
    with pytest.raises(PrepError, match="not a NOAA CO-OPS record"):
        coops.load(tmp_path / "absent.json", STATION)


# --- the sites file ---------------------------------------------------------------

def test_read_sites_tidal_datum(tmp_path):
    p = sites_file(tmp_path, f"a {SITE} stage datum=MLLW@8518750\n"
                             f"b {SITE} stage at 595000 4524000 datum=MSL@8516945\n"
                             f"c {SITE} stage datum=1.5\n"
                             f"d {SITE} stage\n")
    s = gauges.read_sites(p, grid())
    assert [(x["datum"], x["tidal_datum"]) for x in s] == [
        (None, ("MLLW", "8518750")), (None, ("MSL", "8516945")), (1.5, None), (None, None)]
    assert s[1]["at"] == (595000.0, 4524000.0)
    assert all(x["scale"] is None and x["lag"] is None for x in s)
    # an inflow with scale= and lag= beside a stage with a tidal datum
    p = sites_file(tmp_path, f"q {SITE} inflow point 594500 4523700 scale=0.5 lag=600\n"
                             f"a {SITE} stage datum=MLLW@8518750\n")
    s = gauges.read_sites(p, grid())
    assert [(x["scale"], x["lag"], x["datum"], x["tidal_datum"]) for x in s] == [
        (0.5, 600.0, None, None), (None, None, None, ("MLLW", "8518750"))]


@pytest.mark.parametrize("line,match", [
    ("a USGS-01302020 stage datum=MLLW@851875", "line 1: datum=MLLW@851875 must be"),
    ("a USGS-01302020 stage datum=LAT@8518750", "line 1: datum=LAT@8518750 must be"),
    ("a USGS-01302020 stage datum=@", "line 1: datum=@ must be"),
    ("a USGS-01302020 stage datum=MLLW", "line 1: datum=MLLW must be a number of metres, "
                                         "or NAME@STATION"),
    ("a USGS-01302020 stage datum=mllw@8518750", "line 1: datum=mllw@8518750 must be.*"
                                                 "upper case"),
    ("a USGS-01302020 stage datum=", "line 1: datum= must be a number of metres"),
    ("a USGS-01302020 stage datum=nan", "'nan' is not finite"),
    # a repeated datum= is named, as scale= and lag= of an inflow are (PR #132)
    ("a USGS-01302020 stage datum=MLLW@8518750 datum=1",
     "line 1: 'datum=1': datum= is given twice .*each at most once"),
    ("a USGS-01302020 stage datum=1 datum=MLLW@8518750",
     "line 1: 'datum=MLLW@8518750': datum= is given twice"),
    ("a USGS-01302020 stage datum=MLLW@8518750 datum=MSL@8518750",
     "line 1: 'datum=MSL@8518750': datum= is given twice"),
    ("a USGS-01302020 stage datum=1 datum=2", "line 1: 'datum=2': datum= is given twice"),
    # datum= is for a stage; scale= and lag= are for an inflow
    ("a USGS-01302020 inflow point 594500 4523700 datum=MLLW@8518750",
     "an inflow needs 'point X Y' or 'line X0 Y0 X1 Y1', then at most 'scale=F' and 'lag=S'"),
    ("a USGS-01302020 inflow point 594500 4523700 datum=MLLW@8518750 lag=5",
     "an inflow needs 'point X Y'"),
    ("a USGS-01302020 inflow point 594500 4523700 scale=2 datum=MLLW@8518750 lag=5",
     "an inflow needs 'point X Y'"),
    ("a USGS-01302020 inflow point 594500 4523700 lag=5 datum=1", "an inflow needs 'point X Y'"),
    ("a USGS-01302020 stage datum=MLLW@8518750 lag=5", "line 1: 'lag=5' is not 'at X Y' or "
                                                       "'datum=M'"),
    ("a USGS-01302020 stage lag=5 datum=MLLW@8518750", "line 1: 'lag=5' is not 'at X Y'"),
    ("a USGS-01302020 stage at 595000 4524000 datum=MLLW@8518750 scale=2",
     "line 1: 'scale=2' is not 'at X Y'"),
])
def test_read_sites_tidal_datum_checks(tmp_path, line, match):
    with pytest.raises(PrepError, match=match):
        gauges.read_sites(sites_file(tmp_path, line + "\n"), grid())


# --- prepare_gauges.py ------------------------------------------------------------

def test_cli_puts_a_tidal_gauge_on_navd88(tmp_path):
    # gage heights 0.5 m and -0.25 m above MLLW; the USGS altitude (on a local
    # datum here) is not used
    stage_record(tmp_path, [0.5 / 0.3048, -0.25 / 0.3048], datum="LMSL", altitude=7.0)
    p = write_datums(tmp_path, answer())
    out = cli(tmp_path, sites=sites_file(
        tmp_path, f"a {SITE} stage at 595000 4523900 datum=MLLW@{STATION}\n"))
    z = table(out / "stage_a.txt")
    assert z[:, 1].tolist() == pytest.approx([0.25, -0.5], abs=1e-15)
    how = (f"gauge datum -0.25 m (datum=MLLW@{STATION} of the sites file: MLLW 1.0 m - NAVD88 "
           f"1.25 m above the station datum of NOAA CO-OPS station {STATION}, epoch 1983-2001, "
           f"read on {DAY})")
    head = (out / "stage_a.txt").read_text().splitlines()
    assert head[0] == (f"# USGS {SITE} gage height (00065) + {how}, "
                       f"t = 0 at 2021-09-01T18:00:00 UTC")
    rec = (out / "gauges.txt").read_text().splitlines()
    assert rec[9] == f"source local {tmp_path / 'data' / 'usgs'}"
    assert rec[10] == (f"datums of NOAA CO-OPS station {STATION}: local {p.parent}, from "
                       f"{coops.API}, accessed on {DAY}; credit NOAA CO-OPS "
                       f"(https://tidesandcurrents.noaa.gov), a U.S. Government work in the "
                       f"public domain")
    assert rec[11].startswith(f"stage a {SITE} (TEST): 2 values")
    assert f"; {how}, at (595000.0, 4523900.0), cell (60, 30), peak 0.25 m" in rec[11]
    assert len(rec) == 12
    # compare_gauges.py still finds the cell of the gauge
    import compare_gauges
    assert compare_gauges.read_prep(out)[1] == {"a": (60, 30)}


def test_cli_two_stations_and_datums(tmp_path):
    stage_record(tmp_path, [1.0, 2.0])
    write_datums(tmp_path, answer())
    write_datums(tmp_path, answer(navd=1.848, MSL=1.785, MLLW=1.002), "8518750")
    out = cli(tmp_path, sites=sites_file(
        tmp_path, f"a {SITE} stage datum=MHHW@{STATION}\n"
                  f"b {SITE} stage datum=MSL@8518750\n"
                  f"c {SITE} stage datum=MLLW@8518750\n"
                  f"d {SITE} stage datum=2.5\n"
                  f"e {SITE} stage\n"))
    first = {n: table(out / f"stage_{n}.txt")[0, 1] for n in "abcde"}
    assert first["a"] == 1.25 + 0.3048
    assert first["b"] == (1.785 - 1.848) + 0.3048
    assert first["c"] == (1.002 - 1.848) + 0.3048
    assert first["d"] == 2.5 + 0.3048
    assert first["e"] == 49.86 * 0.3048 + 0.3048
    rec = (out / "gauges.txt").read_text()
    assert f"\ndatums of NOAA CO-OPS stations 8518750, {STATION}: local " in rec
    assert rec.count("datums of NOAA") == 1 and "downloaded" not in rec


def test_cli_downloads_the_datums_once(tmp_path, monkeypatch):
    stage_record(tmp_path)
    calls = []

    def fake_download(station, path, log):
        calls.append(station)
        path.write_text(json.dumps(record(answer(), station)))

    monkeypatch.setattr(coops, "download", fake_download)
    s = sites_file(tmp_path, f"a {SITE} stage datum=MLLW@{STATION}\n"
                             f"b {SITE} stage datum=MSL@{STATION}\n")
    with pytest.raises(PrepError, match=f"coops: no record datums_{STATION}.json; give "
                                        f"--download"):
        cli(tmp_path, sites=s)
    assert calls == [] and not (tmp_path / "out").exists()
    out = cli(tmp_path, "--download", sites=s)
    assert calls == [STATION]
    assert ", 1 of 1 records downloaded, from " in (out / "gauges.txt").read_text()
    out = cli(tmp_path, "--download", sites=s)          # kept, not fetched again
    assert calls == [STATION]
    assert "downloaded" not in (out / "gauges.txt").read_text()
    # no CO-OPS request without the option
    out = cli(tmp_path, "--download", sites=sites_file(tmp_path, f"a {SITE} stage\n"))
    assert calls == [STATION] and "NOAA" not in (out / "gauges.txt").read_text()


@pytest.mark.parametrize("body,match", [
    (answer(navd=None), "has no NAVD88 value"),
    (with_row(answer(), "MLLW", ...), "has no datum MLLW"),
    (change(answer(), units="feet"), "units 'feet', not 'meters'"),
    (with_row(answer(), "NAVD88", float("nan")), "NAVD88 nan is not a finite number"),
])
def test_cli_stops_on_the_datums_and_writes_nothing(tmp_path, body, match):
    stage_record(tmp_path)
    out = cli(tmp_path, sites=sites_file(tmp_path, f"old {SITE} stage\n"))
    before = {q.name: q.read_text() for q in out.iterdir()}
    p = write_datums(tmp_path, body)
    with pytest.raises(PrepError, match=f"{p.name}: NOAA CO-OPS station {STATION}.*{match}"):
        cli(tmp_path, sites=sites_file(tmp_path, f"a {SITE} stage datum=MLLW@{STATION}\n"))
    assert {q.name: q.read_text() for q in out.iterdir()} == before
    # a record of another station under this station's name
    p.write_text(json.dumps(record(answer(), "8518750")))
    with pytest.raises(PrepError, match="written for .*8518750"):
        cli(tmp_path, sites=sites_file(tmp_path, f"a {SITE} stage datum=MLLW@{STATION}\n"))


def test_cli_without_the_option_writes_what_it_wrote(tmp_path):
    """The files of a run with no tidal datum, character for character, as
    the script of PR #61 wrote them before the option (the text below is the
    output of the base branch; the volume is 0.028316846592 x (150 x 900 +
    100 x 900) m3)."""
    data = tmp_path / "data" / "usgs"
    write_record(data, SITE, usgs.DISCHARGE, values([0, 900, 1800], [100, 200, 0], "ft^3/s"))
    write_record(data, SITE, usgs.GAGE_HEIGHT, values([0, 900, 1800], [1.0, -2.0, 1.5], "ft"))
    out = cli(tmp_path, sites=sites_file(
        tmp_path, f"bq {SITE} inflow point 594500 4523700\n"
                  f"bs {SITE} stage at 595000 4523900\n"
                  f"bt {SITE} stage at 595000 4523900 datum=10\n"))
    stamp = "t = 0 at 2021-09-01T18:00:00 UTC"
    assert (out / "inflow_bq.txt").read_text() == (
        f"# USGS {SITE} discharge (00060) in m3/s, {stamp}\n"
        "# time (s)  discharge (m3/s)\n"
        "0 2.8316846592\n900 5.6633693184\n1800 0\n")
    assert (out / "stage_bs.txt").read_text() == (
        f"# USGS {SITE} gage height (00065) + gauge datum 15.1973 m (USGS altitude 49.86 ft "
        f"NAVD88), {stamp}\n# time (s)  water-surface elevation (m)\n"
        "0 15.502128000000001\n900 14.587728\n1800 15.654528000000001\n")
    assert (out / "stage_bt.txt").read_text() == (
        f"# USGS {SITE} gage height (00065) + gauge datum 10 m (datum= of the sites file), "
        f"{stamp}\n# time (s)  water-surface elevation (m)\n"
        "0 10.3048\n900 9.3903999999999996\n1800 10.4572\n")
    tail = "; does not span the whole period (FLUME holds the end values)"
    assert (out / "gauges.txt").read_text().splitlines()[1:] == [
        "crs EPSG:26918", "x0 594400.0", "y0 4523600.0", "nx 100", "ny 50", "cell 10.0",
        "start 2021-09-01T18:00:00Z", "end 2021-09-02T00:00:00Z", f"source local {data}",
        f"inflow bq {SITE} (TEST): 3 values from 0 to 1800 s, largest gap 900 s, all approved; "
        f"peak 5.66337 m3/s, volume 6371.29 m3 from the first to the last value" + tail,
        f"stage bs {SITE} (TEST): 3 values from 0 to 1800 s, largest gap 900 s, all approved; "
        f"gauge datum 15.1973 m (USGS altitude 49.86 ft NAVD88), at (595000.0, 4523900.0), "
        f"cell (60, 30), peak 15.6545 m" + tail,
        f"stage bt {SITE} (TEST): 3 values from 0 to 1800 s, largest gap 900 s, all approved; "
        f"gauge datum 10 m (datum= of the sites file), at (595000.0, 4523900.0), cell "
        f"(60, 30), peak 10.4572 m" + tail]
    assert (out / "gauges.inputs").read_text().splitlines()[1:] == [
        "# The file paths are absolute: write this again if the out directory moves.",
        "flume.inflows.names = bq", "flume.inflows.bq.location = 594500.0 4523700.0",
        f'flume.inflows.bq.file = "{out / "inflow_bq.txt"}"',
        "flume.inflows.bq.interpolation = linear",
        "# gauges write at the lines of the water-balance log: flume.log_int > 0",
        "flume.gauges.names = bs bt", "flume.gauges.bs.location = 595000.0 4523900.0",
        "flume.gauges.bt.location = 595000.0 4523900.0"]
    assert not (tmp_path / "data" / "coops").exists()


def test_cli_tidal_site(tmp_path):
    """A tidal site: its discharge, below 0 on the flood tide, stops an
    inflow with the count and the lowest value; its stage, below 0 too, is
    written."""
    data = tmp_path / "data" / "usgs"
    q = [50, -20, -300, 0, -5]                  # ft^3/s: 3 of 5 below 0, the lowest -300
    write_record(data, SITE, usgs.DISCHARGE, values([0, 900, 1800, 2700, 3600], q, "ft^3/s"))
    write_record(data, SITE, usgs.GAGE_HEIGHT,
                 values([0, 900, 1800, 2700, 3600], [1.0, -1.0, -2.0, 0.5, 2.0], "ft"))
    low = f"{-300 * 0.028316846592:g}"
    first = f"{-20 * 0.028316846592:g}"
    with pytest.raises(PrepError) as e:
        cli(tmp_path, sites=sites_file(tmp_path, f"a {SITE} inflow point 594500 4523700\n"))
    msg = str(e.value)
    assert f"discharge {first} m3/s below 0 at 900 s (3 of 5 values below 0, the lowest {low} " \
           f"m3/s; a tidal site?)" in msg
    assert "FLUME's inflows take discharges of at least 0. Use a tidal site as a stage" in msg
    assert "flume.bc.<name>.file" in msg
    assert not (tmp_path / "out").exists()
    write_datums(tmp_path, answer())
    out = cli(tmp_path, sites=sites_file(
        tmp_path, f"a {SITE} stage at 595000 4523900 datum=MSL@{STATION}\n"))
    z = table(out / "stage_a.txt")
    assert z[:, 1].tolist() == [0.5 + h * 0.3048 for h in (1.0, -1.0, -2.0, 0.5, 2.0)]
    assert z[2, 1] < 0.0


def test_cli_tidal_site_with_a_lag(tmp_path):
    """With lag= (PR #132) the table keeps the values from the last at or
    before time 0 to the first at or after the end of the run. The count and
    the lowest value of the message are those of the values kept: the
    record below has 5 values below 0, the lowest -900 ft3/s, and 2 of them,
    the lowest -40 ft3/s, among the 25 kept. The time is that of the table."""
    import prepare_gauges
    lag = 1800.0
    w0, w1 = prepare_gauges.lag_window(START, END, lag)
    t = list(range(-5400, 23401, 900))              # s after START, before the lag
    q = [10.0] * len(t)
    for at, v in ((-5400, -900), (-4500, -5), (-2700, -7),       # cut off before time 0
                  (2700, -40), (9000, -30)):                     # kept
        q[t.index(at)] = v
    write_record(tmp_path / "data" / "usgs", SITE, usgs.DISCHARGE, values(t, q, "ft^3/s"),
                 start=w0, end=w1)
    with pytest.raises(PrepError) as e:
        cli(tmp_path, sites=sites_file(
            tmp_path, f"a {SITE} inflow point 594500 4523700 lag={lag!r}\n"))
    cfs = 0.028316846592
    assert (f"discharge {-40 * cfs:g} m3/s below 0 at 4500 s (2 of 25 values below 0, the "
            f"lowest {-40 * cfs:g} m3/s; a tidal site?)") in str(e.value)
    # the same site as a stage with a tidal datum, beside an inflow with a lag
    q = [10.0] * len(t)
    write_record(tmp_path / "data" / "usgs", SITE, usgs.DISCHARGE, values(t, q, "ft^3/s"),
                 start=w0, end=w1)
    stage_record(tmp_path, [1.0, -3.0])
    write_datums(tmp_path, answer())
    out = cli(tmp_path, sites=sites_file(
        tmp_path, f"a {SITE} inflow point 594500 4523700 scale=0.5 lag={lag!r}\n"
                  f"b {SITE} stage at 595000 4523900 datum=MSL@{STATION}\n"))
    assert table(out / "inflow_a.txt")[:, 1].tolist() == [10.0 * cfs * 0.5] * 25
    assert table(out / "inflow_a.txt")[0, 0] == 0.0
    assert table(out / "stage_b.txt")[:, 1].tolist() == [0.5 + 0.3048, 0.5 - 3.0 * 0.3048]
    rec = (out / "gauges.txt").read_text()
    assert "lag 1800.0 s (0.5 h) (lag=)" in rec and f"datum=MSL@{STATION} of the sites" in rec
