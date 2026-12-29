"""Tests of the gauge choice of tools/prepare_site.py (flume_prep/sitegauges.py).

No network: the USGS Water Data APIs are a stand-in for the request, and
the GEOGLOWS bucket is a folder of GeoPackages laid out as the bucket is.

The network, on EPSG:26914, with areas in km2 at the upstream and the
downstream end of each reach (the domain of the default options is
719600..720400 x 4786600..4787400):

    U2 (50..60) --+
                  +-- A (90..100) -- B (100..110) -- E (118..120) -- C (120..125)
    T  (20..30) --+                                ^ D (5..8) joins at the start of E

B, E and C lie on one straight line y_b(x). B enters through the west side
at x = 719600, 0.6 of its length, so the GEOGLOWS area of its inflow is
106 km2; E leaves through the east side.
"""
import json
import math
import sys
from pathlib import Path

import geopandas as gpd
import pytest
from shapely.geometry import LineString, box

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import prepare_site  # noqa: E402
from flume_prep import sitedata  # noqa: E402
from flume_prep import sitegauges as sg  # noqa: E402
from flume_prep.grid import Grid, PrepError  # noqa: E402
from flume_prep.mrms import parse_time  # noqa: E402

CRS = "EPSG:26914"
SX, SY = 720000.0, 4787000.0
GRID = Grid(CRS, 719600.0, 4786600.0, 80, 80, 10.0)
U2, T, A, B, C, D, E = (760000010, 760000011, 760000001, 760000002, 760000003, 760000004,
                        760000005)


def y_b(x):
    """B, E and C run along one line, from (719000, 4787050) east."""
    return 4787050.0 - 100.0 * (x - 719000.0) / 2500.0


# id, downstream, vertices running downstream, areas (km2)
NET = [(U2, A, [(712000, 4787050), (715000, 4787050)], (50.0, 60.0)),
       (T, A, [(715000, 4795000), (715000, 4787050)], (20.0, 30.0)),
       (A, B, [(715000, 4787050), (719000, 4787050)], (90.0, 100.0)),
       (B, E, [(719000, 4787050), (720000, y_b(720000))], (100.0, 110.0)),
       (E, C, [(720000, y_b(720000)), (721500, y_b(721500))], (118.0, 120.0)),
       (C, -1, [(721500, y_b(721500)), (723000, y_b(723000))], (120.0, 125.0)),
       (D, E, [(720000, 4792000), (720000, y_b(720000))], (5.0, 8.0))]
A_IN = 106.0


def network(path, rows=NET, reverse=(), areas=True, file_crs="EPSG:4326"):
    data = {"LINKNO": [r[0] for r in rows], "DSLINKNO": [r[1] for r in rows],
            "strmOrder": [3] * len(rows)}
    if areas:
        data["USContArea"] = [r[3][0] * 1e6 for r in rows]
        data["DSContArea"] = [r[3][1] * 1e6 for r in rows]
    geoms = [LineString(r[2][::-1] if r[0] in reverse else r[2]) for r in rows]
    gpd.GeoDataFrame(data, geometry=geoms, crs=CRS).to_crs(file_crs).to_file(path, driver="GPKG")
    return path


def lonlat(x, y):
    from pyproj import Transformer
    return Transformer.from_crs(CRS, "EPSG:4326", always_xy=True).transform(x, y)


SPAN = ("2000-01-01T00:00:00+00:00", "2030-01-01T00:00:00+00:00")
# id: (x, y, USGS drainage area km2)
GAUGES = {"USGS-00000001": (717000.0, 4787050.0, 95.0),          # on A, upstream: 106/95
          "USGS-00000002": (713500.0, 4787050.0, 55.0),          # on U2: 106/55, too far
          "USGS-00000003": (719800.0, y_b(719800.0), 108.0),     # on B, in the domain: 106/108
          "USGS-00000004": (722000.0, y_b(722000.0), 121.6667),  # on C, outside, downstream
          "USGS-00000005": (715000.0, 4787100.0, 30.0),          # near the A-T junction, on T
          "USGS-00000006": (700000.0, 4700000.0, 10.0),          # no reach near
          "USGS-00000007": (720200.0, y_b(720200.0), 300.0)}     # on E, area off


def record(gauges=GAUGES, spans=None, h=None, datums=None, search=30000.0):
    """A record of the USGS gauges as download_gauges writes it."""
    spans, h, datums = spans or {}, h if h is not None else {}, datums or {}
    locs = []
    for sid, (x, y, area) in gauges.items():
        lon, lat = lonlat(x, y)
        locs.append({"id": sid, "name": f"gauge {sid[-1]}", "coordinates": [lon, lat],
                     "drainage_area_mi2": None if area is None else area / sg.MI2,
                     "altitude_ft": 1000.0, "vertical_datum": datums.get(sid, "NAVD88")})
    return {"request": sg.gauges_request(GRID, search), "api": sg.API,
            "downloaded": "2026-12-04", "credit": sg.USGS_CREDIT,
            "series": {sg.DISCHARGE: [[sid, *spans.get(sid, SPAN), sg.DISCHARGE, sg.INSTANT]
                                      for sid in gauges],
                       sg.GAGE_HEIGHT: [[sid, *h.get(sid, SPAN), sg.GAGE_HEIGHT, sg.INSTANT]
                                        for sid in gauges if h.get(sid, SPAN) is not None]},
            "locations": locs}


def gauges_of(rec, tmp_path):
    p = tmp_path / "g.json"
    p.write_text(json.dumps(rec))
    return sg.read_gauges(rec, p, CRS)


def crossings(tmp_path, reverse=(), rows=NET):
    """The inflow crossings of the network, and its reaches with areas."""
    from flume_prep import site as st
    path = network(tmp_path / "net.gpkg", rows=rows, reverse=reverse)
    a = prepare_site.parse(["--crs", CRS, "--cell", "10", "--margin", "400", "--out", "o",
                            "--site", repr(SX), repr(SY), "--rivers", str(path)])
    a.id_field, a.down_field, a.order_field, a.min_order = "LINKNO", "DSLINKNO", None, None
    found, _ = st.crossings(GRID, prepare_site.read_reaches(a), 1.0)
    return [c for c in found if c.kind == "inflow"], sg.read_network(path, CRS, "--rivers")[0]


# ---------------------------------------------------------------- the rule

@pytest.mark.parametrize("reverse", [(), (A, B, C, D)])
def test_the_rule_on_the_network(tmp_path, reverse):
    ins, reaches = crossings(tmp_path, reverse)
    assert [(c.reach, c.side) for c in ins] == [(B, "xlo"), (D, "yhi")]
    gauges, notes = gauges_of(record(), tmp_path)
    assert notes == []
    picks, stages, rec = sg.choose(GRID, ins, reaches, gauges, 1.25, 500.0)
    text = "\n".join(rec)
    # snaps: each gauge on the reach whose area there is closest to its USGS area
    assert "USGS-00000001 (gauge 1)" in text and f"on reach {A} at 0 m, GEOGLOWS area 95 km2" \
        in text
    assert "USGS-00000005 (gauge 5) at" in text and f"on reach {T} at 0 m" in text
    assert "USGS-00000006 (gauge 6)" in text and "left out, no reach within --gauge-snap 500" \
        in text
    assert "USGS-00000007 (gauge 7)" in text and f"the closest in area, {E} at 0 m, holds " \
        "118.267 km2 against the USGS 300 km2 (ratio 0.3942, outside 1/1.25 to 1.25)" in text
    # the inflow of B: gauge 3 (106/108) beats gauge 1 (106/95); 2, 4 and 5 fail
    pk = picks[f"in_{B}"]
    assert pk["gauge"].id == "USGS-00000003" and pk["where"] == "downstream"
    assert pk["area"] == pytest.approx(A_IN, rel=1e-12)
    assert pk["ratio"] == pytest.approx(A_IN / 108.0, rel=1e-12)
    line = [s for s in rec if s.startswith(f"gauge_choice in_{B}:")][0]
    assert "gauge USGS-00000003 downstream" in line and "also passing: USGS-00000001" in line
    # the inflow of D (under 8 km2): gauge 3 is on another river, gauge 4 below and outside
    assert f"in_{D}" not in picks
    line = [s for s in rec if s.startswith(f"gauge_choice in_{D}:")][0]
    assert ("no gauge passes (USGS-00000004 downstream and outside the domain)" in line
            and "GEOGLOWS inflow kept" in line)
    assert [g.id for g in stages] == ["USGS-00000003"]
    # the distance along the river from the inflow to the gauge, by hand
    slope = math.hypot(1.0, 100.0 / 2500.0)
    assert pk["along"] == pytest.approx(200.0 * slope, rel=1e-9)
    up = [s for s in rec if s.startswith(f"gauge_choice in_{B}:")][0]
    assert "gauge USGS-00000003 downstream, 0.2 km along the river," in up
    g1 = {g.id: g for g in gauges}["USGS-00000001"]
    by_id = {r.id: r for r in reaches}
    lines = sg.orient(reaches, 1.0)
    sn = sg.snap_gauge(g1, reaches, lines, 500.0, 1.25)
    _, s_in = sg.area_at(by_id[B], lines[B], ins[0].x, ins[0].y)
    assert sg.along(by_id, lines, A, sn.s, B, s_in) == pytest.approx(2000.0 + 600.0 * slope,
                                                                     rel=1e-9)


def test_each_condition_of_the_rule_alone(tmp_path):
    ins, reaches = crossings(tmp_path)
    b = [c for c in ins if c.reach == B]

    def pick(gauges, ratio=1.25, snap=500.0, period=None):
        gs, _ = gauges_of(record(gauges), tmp_path)
        picks, stages, rec = sg.choose(GRID, b, reaches, gs, ratio, snap, period)
        return picks.get(f"in_{B}"), stages, "\n".join(rec)

    up = {"USGS-00000001": GAUGES["USGS-00000001"]}
    pk, stages, _ = pick(up)
    assert pk["where"] == "upstream" and pk["ratio"] == pytest.approx(A_IN / 95.0, rel=1e-12)
    assert stages == []                                   # outside the domain
    # a window that leaves out 106/95 = 1.116
    pk, _, text = pick(up, ratio=1.1)
    assert pk is None and "USGS-00000001 upstream, area ratio 1.116 outside 1/1.1 to 1.1" \
        in text
    # downstream outside the domain
    pk, _, text = pick({"USGS-00000004": GAUGES["USGS-00000004"]})
    assert pk is None and "USGS-00000004 downstream and outside the domain" in text
    # on B itself, upstream of the crossing, outside the domain
    pk, _, _ = pick({"USGS-00000008": (719200.0, y_b(719200.0), 102.0)})
    assert pk["where"] == "upstream" and pk["ratio"] == pytest.approx(A_IN / 102.0, rel=1e-12)
    # and on B downstream of it, inside the domain
    pk, stages, _ = pick({"USGS-00000003": GAUGES["USGS-00000003"]})
    assert pk["where"] == "downstream" and [g.id for g in stages] == ["USGS-00000003"]
    # a tributary gauge (T) is upstream but fails the window: 106/30
    pk, _, text = pick({"USGS-00000005": GAUGES["USGS-00000005"]})
    assert pk is None and "area ratio 3.541 outside" in text      # 106 / 29.937
    # a snap of 1 m leaves the gauge 30 m off the line out
    pk, _, text = pick({"USGS-00000009": (717000.0, 4787080.0, 95.0)}, snap=1.0)
    assert pk is None and "no reach within --gauge-snap 1 m" in text
    pk, _, _ = pick({"USGS-00000009": (717000.0, 4787080.0, 95.0)}, snap=31.0)
    assert pk["gauge"].id == "USGS-00000009"


def test_ties_and_the_period(tmp_path):
    ins, reaches = crossings(tmp_path)
    b = [c for c in ins if c.reach == B]
    # two gauges at the same place: the lower id
    two = {"USGS-00000012": GAUGES["USGS-00000001"], "USGS-00000011": GAUGES["USGS-00000001"]}
    gs, _ = gauges_of(record(two), tmp_path)
    picks, _, _ = sg.choose(GRID, b, reaches, gs, 1.25, 500.0)
    assert picks[f"in_{B}"]["gauge"].id == "USGS-00000011"
    # a record that ends before the period is left out; one that covers it stays
    spans = {"USGS-00000003": ("2000-01-01T00:00:00Z", "2024-06-21T06:00:00Z")}
    gs, _ = gauges_of(record({k: GAUGES[k] for k in ("USGS-00000001", "USGS-00000003")},
                             spans=spans), tmp_path)
    period = (parse_time("2024-06-21T05:00", "s"), parse_time("2024-06-23T05:00", "e"))
    picks, stages, rec = sg.choose(GRID, b, reaches, gs, 1.25, 500.0, period)
    assert picks[f"in_{B}"]["gauge"].id == "USGS-00000001" and stages == []
    assert any("USGS-00000003" in s and "does not cover --gauge-period" for s in rec)
    period = (parse_time("2024-06-21T05:00", "s"), parse_time("2024-06-21T06:00", "e"))
    picks, _, _ = sg.choose(GRID, b, reaches, gs, 1.25, 500.0, period)
    assert picks[f"in_{B}"]["gauge"].id == "USGS-00000003"


def test_stage_lines_need_gage_height_and_navd88(tmp_path):
    ins, reaches = crossings(tmp_path)
    b = [c for c in ins if c.reach == B]
    one = {"USGS-00000003": GAUGES["USGS-00000003"]}
    for kw, why in (({"h": {"USGS-00000003": None}}, "no gage-height series"),
                    ({"datums": {"USGS-00000003": "NGVD29"}}, "not on NAVD88 ('NGVD29'")):
        gs, _ = gauges_of(record(one, **kw), tmp_path)
        picks, stages, rec = sg.choose(GRID, b, reaches, gs, 1.25, 500.0)
        assert picks[f"in_{B}"]["gauge"].id == "USGS-00000003" and stages == []
        assert any(why in s for s in rec), rec


def test_area_along_a_reach_and_its_direction(tmp_path):
    for rev in ((), (B,)):
        reaches, _ = sg.read_network(network(tmp_path / f"n{len(rev)}.gpkg", reverse=rev),
                                     CRS, "n")
        lines = sg.orient(reaches, 1.0)
        rb = [r for r in reaches if r.id == B][0]
        for f in (0.0, 0.25, 0.5, 1.0):
            x = 719000.0 + 1000.0 * f
            a, s = sg.area_at(rb, lines[B], x, y_b(x))
            assert a == pytest.approx(100.0 + 10.0 * f, abs=1e-6)
    # without a neighbour the direction is unknown: the mean of the two areas
    lone, _ = sg.read_network(network(tmp_path / "lone.gpkg", rows=[NET[3]]), CRS, "n")
    lines = sg.orient(lone, 1.0)
    assert lines[B] is None and sg.area_at(lone[0], None, 0, 0) == (105.0, None)


def test_read_gauges_and_record_checks(tmp_path):
    rec = record({"USGS-00000001": GAUGES["USGS-00000001"],
                  "USGS-00000002": (713500.0, 4787050.0, None)})
    gs, notes = gauges_of(rec, tmp_path)
    assert [g.id for g in gs] == ["USGS-00000001"]
    assert gs[0].area_usgs == pytest.approx(95.0, rel=1e-15)
    assert notes == ["gauge USGS-00000002 left out: no drainage area"]
    rec2 = record({"USGS-00000001": GAUGES["USGS-00000001"]})
    rec2["series"][sg.DISCHARGE].append(["USGS-00000099", *SPAN, sg.DISCHARGE, sg.INSTANT])
    assert gauges_of(rec2, tmp_path)[1] == ["gauge USGS-00000099 left out: no monitoring "
                                             "location in the record"]
    # a faulty series row leaves its gauge out with a note; the others stay
    two = {k: GAUGES[k] for k in ("USGS-00000001", "USGS-00000003")}
    for end in ("1999-01-01T00:00:00Z", "2030-01-01T00:00:00", "not a time"):
        bad = record(two)
        bad["series"][sg.DISCHARGE][0][2] = end
        gs, notes = gauges_of(bad, tmp_path)
        assert [g.id for g in gs] == ["USGS-00000003"]
        assert notes == [f"gauge USGS-00000001: the series of {sg.DISCHARGE} has no span "
                         f"('{SPAN[0]}' to '{end}'); left out"]
    bad = record(two)
    bad["series"][sg.DISCHARGE][1][3] = sg.GAGE_HEIGHT
    gs, notes = gauges_of(bad, tmp_path)
    assert [g.id for g in gs] == ["USGS-00000001"]
    assert notes[0] == (f"a series 'USGS-00000003' '{sg.GAGE_HEIGHT}' '{sg.INSTANT}' in the "
                        f"list of {sg.DISCHARGE} left out")
    # a location twice: the second is left out with a note
    dup = record(two)
    dup["locations"].append(dict(dup["locations"][0]))
    gs, notes = gauges_of(dup, tmp_path)
    assert [g.id for g in gs] == ["USGS-00000001", "USGS-00000003"]
    assert len(notes) == 1 and notes[0].startswith("location 'USGS-00000001' left out")
    # check_gauges: the request and the shape
    p = tmp_path / "rec.json"
    p.write_text(json.dumps(record()))
    assert sg.check_gauges(p, GRID, 30000.0)["downloaded"] == "2026-12-04"
    with pytest.raises(PrepError, match="written for .* run again with --download"):
        sg.check_gauges(p, GRID, 1000.0)
    r = record()
    del r["series"][sg.GAGE_HEIGHT]
    p.write_text(json.dumps(r))
    with pytest.raises(PrepError, match="not a record written by --download"):
        sg.check_gauges(p, GRID, 30000.0)
    p.write_text("{")
    with pytest.raises(PrepError, match="not a record written by --download"):
        sg.check_gauges(p, GRID, 30000.0)


def test_network_needs_areas_and_sane_values(tmp_path):
    with pytest.raises(PrepError, match="no column USContArea, DSContArea; --gauges-source"):
        sg.read_network(network(tmp_path / "a.gpkg", areas=False), CRS, "--rivers")
    rows = [NET[3][:3] + ((110.0, 100.0),), NET[2]]
    reaches, notes = sg.read_network(network(tmp_path / "b.gpkg", rows=rows), CRS, "--rivers")
    assert [r.id for r in reaches] == [NET[2][0]]
    assert notes == [f"reach {NET[3][0]} left out of the gauge network: areas 110000000.0 and "
                     f"100000000.0 (USContArea must be above 0 and at most DSContArea)"]
    rows = [NET[3][:3] + ((0.0, 100.0),), NET[3]]
    with pytest.raises(PrepError, match="is in the file twice"):
        sg.read_network(network(tmp_path / "d.gpkg", rows=rows), CRS, "--rivers")
    rows = [NET[3], NET[3]]
    with pytest.raises(PrepError, match="is in the file twice"):
        sg.read_network(network(tmp_path / "c.gpkg", rows=rows), CRS, "--rivers")


def test_a_loop_in_the_links_stops(tmp_path):
    rows = [(A, B, NET[2][2], NET[2][3]), (B, A, NET[3][2], NET[3][3])]
    reaches, _ = sg.read_network(network(tmp_path / "loop.gpkg", rows=rows), CRS, "n")
    by_id = {r.id: r for r in reaches}
    with pytest.raises(PrepError, match="come back to reach .*: a loop"):
        sg._below(by_id, A, C)


def test_search_box_is_rounded_outward():
    b = sg.search_box(GRID, 0.0)
    lon0, lat0 = lonlat(GRID.x0, GRID.y0)
    lon1, lat1 = lonlat(GRID.x1, GRID.y1)
    assert b[0] <= min(lon0, lonlat(GRID.x0, GRID.y1)[0]) and b[2] >= lon1
    assert b[1] <= lat0 and b[3] >= lat1
    assert all(abs(v * 1e4 - round(v * 1e4)) < 1e-6 for v in b)
    assert sg.search_box(GRID, 30000.0)[0] < b[0] - 0.3


# ---------------------------------------------------------------- downloads

class FakeUSGS:
    """Answers the three requests of download_gauges from a record."""

    def __init__(self, rec, split=False):
        self.rec, self.split, self.urls = rec, split, []

    def __call__(self, url, log):
        from urllib.parse import parse_qs, urlparse
        self.urls.append(url)
        u = urlparse(url)
        q = {k: v[0] for k, v in parse_qs(u.query).items()}
        if u.path.endswith("/time-series-metadata/items"):
            rows = self.rec["series"][q["parameter_code"]]
            feats = [{"properties": {"monitoring_location_id": r[0], "begin": r[1],
                                     "end": r[2], "parameter_code": r[3],
                                     "statistic_id": r[4]}} for r in rows]
            if self.split and "page" not in q and len(feats) > 1:
                nxt = url + "&page=2"
                return {"features": feats[:1], "links": [{"rel": "next", "href": nxt}]}
            if self.split and "page" in q:
                return {"features": feats[1:], "links": []}
            return {"features": feats, "links": []}
        if u.path.endswith("/monitoring-locations/items"):
            ids = q["id"].split(",")
            return {"features": [
                {"id": loc["id"], "geometry": {"type": "Point", "coordinates": loc["coordinates"]},
                 "properties": {"monitoring_location_name": loc["name"],
                                "drainage_area": loc["drainage_area_mi2"],
                                "altitude": loc["altitude_ft"],
                                "vertical_datum": loc["vertical_datum"]}}
                for loc in self.rec["locations"] if loc["id"] in ids]}
        raise AssertionError(url)


def test_download_gauges_pages_and_round_trip(tmp_path):
    want = record()
    fake = FakeUSGS(want, split=True)
    p = tmp_path / sg.gauges_name(GRID, 30000.0)
    sg.download_gauges(GRID, 30000.0, p, get=fake, log=lambda *a: None)
    assert len(fake.urls) == 5                    # two pages each for 00060 and 00065, one ids
    got = sg.check_gauges(p, GRID, 30000.0)
    assert got["series"] == want["series"]
    assert sorted(x["id"] for x in got["locations"]) == sorted(GAUGES)
    g1, _ = sg.read_gauges(got, p, CRS)
    g2, _ = gauges_of(want, tmp_path)
    assert [(g.id, g.x, g.y, g.area_usgs) for g in g1] == [(g.id, g.x, g.y, g.area_usgs)
                                                           for g in g2]

    def loop(url, log):
        return {"features": [], "links": [{"rel": "next", "href": url}]}
    with pytest.raises(PrepError, match="one already read"):
        sg.download_gauges(GRID, 30000.0, tmp_path / "x.json", get=loop, log=lambda *a: None)

    def away(url, log):
        return {"features": [], "links": [{"rel": "next", "href": "https://example.org/x"}]}
    with pytest.raises(PrepError, match="not on https://api.waterdata.usgs.gov"):
        sg.download_gauges(GRID, 30000.0, tmp_path / "x.json", get=away, log=lambda *a: None)


def bucket(root, rows=NET):
    """A folder laid out as the GEOGLOWS bucket, the streams on EPSG:3857."""
    (root / "hydrography-global").mkdir(parents=True)
    (root / "hydrography" / "vpu=714").mkdir(parents=True)
    gpd.GeoDataFrame({"VPU": ["714", "999"]}, geometry=[box(-100, 40, -90, 46),
                                                       box(10, 10, 20, 20)],
                     crs="EPSG:4326").to_file(root / "hydrography-global" / "vpu-boundaries.gpkg",
                                              driver="GPKG")
    network(root / "hydrography" / "vpu=714" / "streams_714.gpkg", rows=rows,
            file_crs="EPSG:3857")
    return str(root)


def test_download_network(tmp_path):
    base = bucket(tmp_path / "bucket")
    p = tmp_path / "data" / sg.network_name(GRID, 30000.0)
    p.parent.mkdir()
    n = sg.download_network(GRID, 30000.0, p, base=base, log=lambda *a: None)
    assert n == len(NET)
    rec = sg.check_network(p, GRID, 30000.0)
    assert rec["vpus"] == ["714"] and rec["reaches"] == len(NET)
    reaches, notes = sg.read_network(p, CRS, "GEOGLOWS network")
    assert notes == []
    assert sorted((r.id, r.us, r.ds) for r in reaches) == sorted(
        (r[0], r[3][0], r[3][1]) for r in NET)
    with pytest.raises(PrepError, match="downloaded for another search box"):
        sg.check_network(p, GRID, 1000.0)
    with open(p, "ab") as f:
        f.write(b"x")
    with pytest.raises(PrepError, match="checksum"):
        sg.check_network(p, GRID, 30000.0)


def test_download_network_stopped_leaves_no_temporary_file(tmp_path, monkeypatch):
    # an error or an interrupt while the GeoPackage is written: the file of
    # the run's own goes, and nothing is put in place
    base = bucket(tmp_path / "bucket")
    p = tmp_path / "data" / sg.network_name(GRID, 30000.0)
    p.parent.mkdir()
    for err in (OSError("disk full"), KeyboardInterrupt()):
        def to_file(self, path, **kw):
            Path(path).write_bytes(b"half")
            raise err
        monkeypatch.setattr(gpd.GeoDataFrame, "to_file", to_file)
        with pytest.raises(PrepError if isinstance(err, OSError) else KeyboardInterrupt):
            sg.download_network(GRID, 30000.0, p, base=base, log=lambda *a: None)
        assert list(p.parent.iterdir()) == []


# ---------------------------------------------------------------- prepare_site.py

def site(tmp_path, *extra, out="o"):
    argv = ["--crs", CRS, "--cell", "10", "--margin", "400", "--out", str(tmp_path / out),
            "--site", repr(SX), repr(SY), "--outflow-slope", "0.001", *extra]
    lines = []
    res = prepare_site.run(prepare_site.parse(argv), log=lines.append)
    res["log"] = lines
    return res


def put_record(data, rec, search):
    folder = data / "usgs-gauges"
    folder.mkdir(parents=True, exist_ok=True)
    rec["request"] = sg.gauges_request(GRID, search)
    (folder / sg.gauges_name(GRID, search)).write_text(json.dumps(rec))


def test_prepare_site_writes_the_gauge_inflow_and_stage_line(tmp_path):
    rivers = network(tmp_path / "net.gpkg")
    data = tmp_path / "data"
    put_record(data, record(), 2000.0)
    res = site(tmp_path, "--rivers", str(rivers), "--gauges-source", "usgs", "--gauge-search",
               "2000", "--data", str(data))
    assert list(res["picks"]) == [f"in_{B}"]
    sites = (tmp_path / "o" / "sites.txt").read_text().splitlines()
    body = [s for s in sites if not s.startswith("#")]
    ratio = res["picks"][f"in_{B}"]["ratio"]
    assert body[0].startswith(f"in_{B}  USGS-00000003  inflow  line ")
    assert body[0].endswith(f"  scale={ratio!r}")
    assert body[1].startswith(f"in_{D}  GEOGLOWS-{D}  inflow  line ")
    assert body[2] == "usgs_00000003  USGS-00000003  stage"
    geo = [s for s in sites if s.startswith("# without the gauge: ")]
    assert geo == ["# without the gauge: " + body[0].replace("USGS-00000003", f"GEOGLOWS-{B}")
                   .rsplit("  scale=", 1)[0]]
    rec = (tmp_path / "o" / "site.txt").read_text()
    assert "gauges_source usgs ratio 1.25 snap 500.0 search 2000.0 box " in rec
    assert "gauges 1 of 2 inflow(s) from a USGS gauge, 1 stage line(s)" in rec
    assert "1 from a USGS gauge" in res["log"][-1]
    gj = json.loads((tmp_path / "o" / "site.geojson").read_text())
    gauges = [f["properties"] for f in gj["features"] if f["properties"]["kind"] == "gauge"]
    assert {g["id"]: g["inflow"] for g in gauges} == {"USGS-00000003": f"in_{B}",
                                                      "USGS-00000007": ""}
    # the sites file reads back, with the scale
    from flume_prep import gauges as gg
    s = gg.read_sites(tmp_path / "o" / "sites.txt", GRID)
    assert [(x["name"], x["scale"]) for x in s] == [(f"in_{B}", ratio), (f"in_{D}", None),
                                                    ("usgs_00000003", None)]


def test_prepare_site_without_a_record_or_with_download(tmp_path, monkeypatch):
    rivers = network(tmp_path / "net.gpkg")
    data = tmp_path / "data"
    opts = ("--rivers", str(rivers), "--gauges-source", "usgs", "--data", str(data))
    with pytest.raises(PrepError, match="no gauges_.*give --download"):
        site(tmp_path, *opts)
    fake = FakeUSGS(record())
    monkeypatch.setattr(sg, "_usgs_get", fake)
    res = site(tmp_path, *opts, "--download")
    assert res["picks"][f"in_{B}"]["gauge"].id == "USGS-00000003" and len(fake.urls) == 3
    site(tmp_path, *opts)                         # read from --data, no request
    assert len(fake.urls) == 3


def test_prepare_site_geoglows_network_download(tmp_path, monkeypatch):
    base = bucket(tmp_path / "bucket")
    monkeypatch.setattr(sitedata, "GEOGLOWS", base)
    monkeypatch.setattr(sg, "_usgs_get", FakeUSGS(record(search=2000.0)))
    data = tmp_path / "data"
    res = site(tmp_path, "--rivers-source", "geoglows", "--gauges-source", "usgs",
               "--gauge-search", "2000", "--data", str(data), "--download")
    assert res["picks"][f"in_{B}"]["gauge"].id == "USGS-00000003"
    assert res["picks"][f"in_{B}"]["ratio"] == pytest.approx(A_IN / 108.0, rel=1e-9)
    rec = (tmp_path / "o" / "site.txt").read_text()
    assert "gauges_network geoglows vpu 714 downloaded" in rec
    assert len(list((data / "geoglows-network").glob("network_*.gpkg"))) == 1


def test_a_stopped_run_leaves_no_sites_file(tmp_path):
    rivers = network(tmp_path / "net.gpkg")
    site(tmp_path, "--rivers", str(rivers))
    assert (tmp_path / "o" / "sites.txt").exists()
    with pytest.raises(PrepError, match="no gauges_"):
        site(tmp_path, "--rivers", str(rivers), "--gauges-source", "usgs", "--data",
             str(tmp_path / "data"))
    assert not (tmp_path / "o" / "sites.txt").exists()


@pytest.mark.parametrize("opts,msg", [
    (("--gauge-ratio", "1.1"), "--gauge-ratio is only for --gauges-source"),
    (("--gauge-snap", "10"), "--gauge-snap is only for --gauges-source"),
    (("--gauge-search", "10"), "--gauge-search is only for --gauges-source"),
    (("--gauge-period", "2024-06-21T05:00", "2024-06-23T05:00"),
     "--gauge-period is only for --gauges-source"),
    (("--gauges-source", "usgs", "--gauge-ratio", "1"), "--gauge-ratio must be above 1"),
    (("--gauges-source", "usgs", "--gauge-ratio", "4.5"), "at most 4"),
    (("--gauges-source", "usgs", "--gauge-ratio", "nan"), "--gauge-ratio must be above 1"),
    (("--gauges-source", "usgs", "--gauge-snap", "0"), "--gauge-snap must be finite and "
                                                       "greater than 0"),
    (("--gauges-source", "usgs", "--gauge-snap", "inf"), "--gauge-snap must be finite"),
    (("--gauges-source", "usgs", "--gauge-search", "-1"), "--gauge-search must be finite and "
                                                          "at least 0"),
    (("--gauges-source", "usgs", "--gauge-period", "2024-06-23T05:00", "2024-06-21T05:00"),
     "END 2024-06-21T05:00 must be after START"),
    (("--gauges-source", "usgs", "--gauge-period", "June", "2024-06-21T05:00"),
     "--gauge-period START 'June' is not a time"),
    (("--gauge-celerity", "2"), "--gauge-celerity is only for --gauges-source"),
    (("--gauges-source", "usgs", "--gauge-celerity", "0"),
     "--gauge-celerity must be finite and greater than 0 \\(got 0.0\\)"),
    (("--gauges-source", "usgs", "--gauge-celerity", "-2"),
     "--gauge-celerity must be finite and greater than 0"),
    (("--gauges-source", "usgs", "--gauge-celerity", "nan"),
     "--gauge-celerity must be finite and greater than 0"),
    (("--gauges-source", "usgs", "--gauge-celerity", "inf"),
     "--gauge-celerity must be finite and greater than 0"),
])
def test_gauge_option_checks(tmp_path, opts, msg):
    rivers = network(tmp_path / "net.gpkg")
    with pytest.raises(PrepError, match=msg):
        site(tmp_path, "--rivers", str(rivers), "--data", str(tmp_path / "d"), *opts)


def test_gauges_source_needs_rivers_and_data(tmp_path):
    with pytest.raises(PrepError, match="--gauges-source needs --rivers or --rivers-source"):
        prepare_site.run(prepare_site.parse(
            ["--crs", CRS, "--cell", "10", "--margin", "400", "--out", str(tmp_path / "o"),
             "--site", repr(SX), repr(SY), "--gauges-source", "usgs", "--data",
             str(tmp_path / "d")]))
    rivers = network(tmp_path / "net.gpkg")
    with pytest.raises(PrepError, match="--gauges-source need --data"):
        site(tmp_path, "--rivers", str(rivers), "--gauges-source", "usgs")
    with pytest.raises(PrepError, match="--data is only for --rivers-source, --screen-source "
                                        "or --gauges-source"):
        site(tmp_path, "--rivers", str(rivers), "--data", str(tmp_path / "d"))
    with pytest.raises(PrepError, match="--gauges-source needs the contributing areas"):
        site(tmp_path, "--rivers", str(network(tmp_path / "na.gpkg", areas=False)),
             "--gauges-source", "usgs", "--data", str(tmp_path / "d"))


# ---------------------------------------------------------------- the mutants that tests above let live

def test_square_miles_are_pinned(tmp_path):
    rec = record({"USGS-00000001": GAUGES["USGS-00000001"]})
    rec["locations"][0]["drainage_area_mi2"] = 100.0
    gs, _ = gauges_of(rec, tmp_path)
    assert gs[0].area_usgs == pytest.approx(258.9988110336, rel=1e-15)   # 1 mi = 1.609344 km
    for bad in (0.0, -5.0):
        rec["locations"][0]["drainage_area_mi2"] = bad
        assert gauges_of(rec, tmp_path) == ([], ["gauge USGS-00000001 left out: no drainage "
                                                 "area"])


def test_the_snap_prefers_the_area_to_the_distance(tmp_path):
    ins, reaches = crossings(tmp_path)
    # 10 m from A (90 km2 there) and 30 m from T (30 km2): a gauge of T
    gs, _ = gauges_of(record({"USGS-00000005": (715030.0, 4787060.0, 30.0)}), tmp_path)
    sn = sg.snap_gauge(gs[0], reaches, sg.orient(reaches, 1.0), 500.0, 1.25)
    assert sn.reach == T and sn.distance == pytest.approx(30.0, abs=1e-6)


def test_two_series_of_one_gauge_join(tmp_path):
    ins, reaches = crossings(tmp_path)
    b = [c for c in ins if c.reach == B]
    rec = record({"USGS-00000003": GAUGES["USGS-00000003"]},
                 spans={"USGS-00000003": ("2000-01-01T00:00:00Z", "2024-06-22T00:00:00Z")})
    rec["series"][sg.DISCHARGE].append(["USGS-00000003", "2024-06-22T00:00:00Z",
                                        "2030-01-01T00:00:00Z", sg.DISCHARGE, sg.INSTANT])
    gs, _ = gauges_of(rec, tmp_path)
    period = (parse_time("2024-06-21T05:00", "s"), parse_time("2024-06-23T05:00", "e"))
    picks, _, _ = sg.choose(GRID, b, reaches, gs, 1.25, 500.0, period)
    assert picks[f"in_{B}"]["gauge"].id == "USGS-00000003"


def test_direction_from_the_reaches_above_and_from_a_far_neighbour(tmp_path):
    # B with A above it and no reach below it in the file: the end away from A is downstream
    for rev in ((), (B,)):
        reaches, _ = sg.read_network(network(tmp_path / f"u{len(rev)}.gpkg", rows=NET[2:4],
                                          reverse=rev), CRS, "n")
        lines = sg.orient(reaches, 1.0)
        rb = [r for r in reaches if r.id == B][0]
        assert sg.area_at(rb, lines[B], 719800.0, y_b(719800.0))[0] == pytest.approx(108.0)
    # a reach below that does not touch it within the snap tells nothing
    far = [NET[3], (E, C, [(725000, 4787000), (726000, 4787000)], (118.0, 120.0))]
    reaches, _ = sg.read_network(network(tmp_path / "far.gpkg", rows=far), CRS, "n")
    assert sg.orient(reaches, 1.0)[B] is None
    assert sg.orient(reaches, 1e5)[B] is not None


def test_the_window_is_symmetric_and_closed():
    for r in (1.25, 2.0, 4.0):
        assert sg.in_window(r, r) and sg.in_window(1.0 / r, r) and sg.in_window(1.0, r)
        assert not sg.in_window(r * (1 + 1e-9), r)
        assert not sg.in_window(1.0 / (r * (1 + 1e-9)), r)
    assert sg.in_window(0.8, 1.25) and not sg.in_window(0.7999, 1.25)


def test_a_gauge_ratio_of_4_is_taken(tmp_path):
    rivers = network(tmp_path / "net.gpkg")
    data = tmp_path / "data"
    put_record(data, record(), 2000.0)
    res = site(tmp_path, "--rivers", str(rivers), "--gauges-source", "usgs", "--gauge-search",
               "2000", "--gauge-ratio", "4", "--data", str(data))
    assert "gauges_source usgs ratio 4.0 " in (tmp_path / "o" / "site.txt").read_text()
    assert res["picks"][f"in_{B}"]["gauge"].id == "USGS-00000003"


def test_no_inflow_runs_no_gauge_search(tmp_path):
    rivers = network(tmp_path / "net.gpkg", rows=[NET[4], NET[5]])   # E and C: out only
    res = site(tmp_path, "--rivers", str(rivers), "--gauges-source", "usgs", "--data",
               str(tmp_path / "data"))                              # no record: not read
    rec = (tmp_path / "o" / "site.txt").read_text()
    assert "gauges_source usgs not run: no river enters the domain" in rec
    assert res["picks"] == {}


def test_a_record_older_than_the_period_is_fetched_again(tmp_path, monkeypatch):
    rivers = network(tmp_path / "net.gpkg")
    data = tmp_path / "data"
    old = record(search=2000.0)
    old["downloaded"] = "2020-01-01"
    put_record(data, old, 2000.0)
    opts = ("--rivers", str(rivers), "--gauges-source", "usgs", "--gauge-search", "2000",
            "--gauge-period", "2024-06-21T05:00", "2024-06-23T05:00", "--data", str(data))
    site(tmp_path, *opts)
    rec = (tmp_path / "o" / "site.txt").read_text()
    assert "downloaded 2020-01-01" in rec
    assert ("note the list of gauge series was downloaded on 2020-01-01, before the end of "
            "--gauge-period") in rec
    fake = FakeUSGS(record(search=2000.0))
    monkeypatch.setattr(sg, "_usgs_get", fake)
    site(tmp_path, *opts, "--download")
    assert len(fake.urls) == 3
    rec = (tmp_path / "o" / "site.txt").read_text()
    assert "downloaded 2020-01-01" not in rec and "before the end of --gauge-period" not in rec
    fake.urls.clear()
    site(tmp_path, *opts, "--download")              # fresh now: no request
    assert fake.urls == []


def test_a_period_of_no_length(tmp_path):
    rivers = network(tmp_path / "net.gpkg")
    with pytest.raises(PrepError, match="END 2024-06-21T05:00 must be after START"):
        site(tmp_path, "--rivers", str(rivers), "--data", str(tmp_path / "d"), "--gauges-source",
             "usgs", "--gauge-period", "2024-06-21T05:00", "2024-06-21T05:00")


def test_a_bad_row_leaves_out_a_gauge_with_good_rows(tmp_path):
    rec = record({"USGS-00000003": GAUGES["USGS-00000003"]})
    rec["series"][sg.DISCHARGE].append(["USGS-00000003", "2024-01-01T00:00:00Z", "bad",
                                        sg.DISCHARGE, sg.INSTANT])
    gs, notes = gauges_of(rec, tmp_path)
    assert gs == [] and len(notes) == 1 and "has no span" in notes[0]
    # a bad gage-height row: the gauge stays for its discharge, with no stage line
    ins, reaches = crossings(tmp_path)
    b = [c for c in ins if c.reach == B]
    rec = record({"USGS-00000003": GAUGES["USGS-00000003"]})
    rec["series"][sg.GAGE_HEIGHT].append(["USGS-00000003", "2024-01-01T00:00:00Z", "bad",
                                          sg.GAGE_HEIGHT, sg.INSTANT])
    gs, notes = gauges_of(rec, tmp_path)
    assert [g.id for g in gs] == ["USGS-00000003"] and gs[0].h is None
    picks, stages, _ = sg.choose(GRID, b, reaches, gs, 1.25, 500.0)
    assert picks[f"in_{B}"]["gauge"].id == "USGS-00000003" and stages == []


def test_the_distance_along_the_river_through_a_middle_reach(tmp_path):
    _, reaches = crossings(tmp_path)
    by_id = {r.id: r for r in reaches}
    lines = sg.orient(reaches, 1.0)
    slope = math.hypot(1.0, 100.0 / 2500.0)
    # from 2000 m along A, through all of B (1000 m east), to 300 m east along E
    assert sg.along(by_id, lines, A, 2000.0, E, 300.0 * slope) == pytest.approx(
        2000.0 + 1000.0 * slope + 300.0 * slope, rel=1e-11)   # coordinates near 5e6 m


def test_the_lines_given_override_a_reach_of_unknown_direction(tmp_path):
    ins, _ = crossings(tmp_path)
    b = [c for c in ins if c.reach == B]
    lone, _ = sg.read_network(network(tmp_path / "lone.gpkg", rows=[NET[3]]), CRS, "n")
    gs, _ = gauges_of(record({"USGS-00000003": GAUGES["USGS-00000003"]}), tmp_path)
    picks, _, rec = sg.choose(GRID, b, lone, gs, 1.25, 500.0)
    assert picks == {} and any("whose direction is unknown" in s for s in rec)
    picks, _, _ = sg.choose(GRID, b, lone, gs, 1.25, 500.0, lines={B: LineString(NET[3][2])})
    assert picks[f"in_{B}"]["where"] == "downstream"
    assert picks[f"in_{B}"]["area"] == pytest.approx(A_IN, rel=1e-12)


def test_prepare_site_gives_its_own_lines_for_a_forked_reach(tmp_path, monkeypatch):
    """In the GEOGLOWS network B forks (a spur west of the domain), so the
    network alone does not give its direction; the reach that prepare_site
    cut to one line does."""
    from shapely.geometry import MultiLineString
    base = bucket(tmp_path / "bucket")
    path = Path(base) / "hydrography" / "vpu=714" / "streams_714.gpkg"
    g = gpd.read_file(path).to_crs(CRS)
    k = list(g["LINKNO"]).index(B)
    xs = 719300.0
    g.loc[k, "geometry"] = MultiLineString([[(719000, 4787050), (xs, y_b(xs))],
                                            [(xs, y_b(xs)), (720000, y_b(720000))],
                                            [(xs, y_b(xs)), (xs, 4787300)]])
    g.to_crs("EPSG:3857").to_file(path, driver="GPKG")
    monkeypatch.setattr(sitedata, "GEOGLOWS", base)
    monkeypatch.setattr(sg, "_usgs_get", FakeUSGS(record(
        {"USGS-00000003": GAUGES["USGS-00000003"]}, search=2000.0)))
    res = site(tmp_path, "--rivers-source", "geoglows", "--gauges-source", "usgs",
               "--gauge-search", "2000", "--data", str(tmp_path / "data"), "--download")
    assert res["picks"][f"in_{B}"]["gauge"].id == "USGS-00000003"
    assert res["picks"][f"in_{B}"]["where"] == "downstream"


# ---------------------------------------------------------------- the lag of --gauge-celerity

R1, R2, LOOP = 760000021, 760000022, 760000023
# one straight river along y = 4787000: R1 enters through the west side at x = 719600,
# 20600 m along it; LOOP begins and ends at one point, so it has no direction
LAGNET = [(R1, R2, [(699000, 4787000), (720000, 4787000)], (100.0, 110.0)),
          (R2, -1, [(720000, 4787000), (723000, 4787000)], (110.0, 112.0)),
          (LOOP, R1, [(699000, 4787000), (698000, 4788000), (699000, 4787000)], (90.0, 100.0))]
G_UP = {"USGS-00000021": (699600.0, 4787000.0, 100.0 + 10.0 * 600.0 / 21000.0)}     # 20000 m above
G_DOWN = {"USGS-00000022": (719900.0, 4787000.0, 100.0 + 10.0 * 20900.0 / 21000.0)}  # 300 m below
G_LOOP = {"USGS-00000023": (698000.0, 4788000.0, 95.0)}


def test_lag_of_by_hand():
    # 20000 m at 2 m/s is 10000 s: later for a gauge upstream, earlier for one downstream
    assert sg.lag_of("upstream", 20000.0, 2.0) == 10000.0
    assert sg.lag_of("downstream", 20000.0, 2.0) == -10000.0
    assert sg.lag_of("upstream", 20000.0, 1.0) == 20000.0       # 5.6 h
    assert sg.lag_of("upstream", 300.0, 0.5) == 600.0
    zero = sg.lag_of("downstream", 0.0, 2.0)
    assert zero == 0.0 and math.copysign(1.0, zero) == 1.0


def lag_pick(tmp_path, gauges, celerity, period=None, spans=None):
    ins, reaches = crossings(tmp_path, rows=LAGNET)
    assert [(c.reach, c.side) for c in ins] == [(R1, "xlo")]
    gs, _ = gauges_of(record(gauges, spans=spans), tmp_path)
    picks, _, rec = sg.choose(GRID, ins, reaches, gs, 1.25, 500.0, period, celerity=celerity,
                              downloaded="2026-12-04")
    return picks.get(f"in_{R1}"), rec


def test_the_lag_of_a_gauge_upstream_and_of_one_downstream(tmp_path):
    pk, rec = lag_pick(tmp_path, G_UP, 2.0)
    assert pk["where"] == "upstream" and pk["along"] == pytest.approx(20000.0, abs=1e-4)
    assert pk["lag"] == pytest.approx(10000.0, abs=1e-4)
    assert pk["lag"] == pk["along"] / 2.0
    line = [s for s in rec if s.startswith(f"gauge_lag in_{R1}:")]
    assert len(line) == 1
    assert line[0] == (f"gauge_lag in_{R1}: gauge USGS-00000021 upstream, distance "
                       f"{pk['along']!r} m along the river, celerity 2.0 m/s (--gauge-celerity), "
                       f"lag {pk['lag']!r} s (2.77778 h): the gauge's record is written "
                       f"{pk['lag']!r} s later, with no attenuation and no inflow between the "
                       f"gauge and the edge")
    pk, rec = lag_pick(tmp_path, G_DOWN, 2.0)
    assert pk["where"] == "downstream" and pk["along"] == pytest.approx(300.0, abs=1e-4)
    assert pk["lag"] == pytest.approx(-150.0, abs=1e-4)
    line = [s for s in rec if s.startswith(f"gauge_lag in_{R1}:")][0]
    assert f"lag {pk['lag']!r} s (-0.0416667 h)" in line
    assert f"is written {-pk['lag']!r} s earlier" in line
    # 1 m/s: 5.6 h
    pk, _ = lag_pick(tmp_path, G_UP, 1.0)
    assert pk["lag"] == pytest.approx(20000.0, abs=1e-4)


def test_without_a_celerity_the_choice_and_its_record_are_those_of_before(tmp_path):
    pk, rec = lag_pick(tmp_path, {**G_UP, **G_DOWN}, None)
    assert set(pk) == {"gauge", "ratio", "where", "area", "along"}
    assert not any(s.startswith("gauge_lag") or "celerity" in s for s in rec)
    assert [s for s in rec if s.startswith("gauge_choice")] == [
        f"gauge_choice in_{R1}: GEOGLOWS area {pk['area']:.6g} km2; gauge USGS-00000022 "
        f"downstream, 0.3 km along the river, area ratio {pk['ratio']:.6g}, discharge times "
        f"{pk['ratio']!r}; also passing: USGS-00000021"]
    # with a celerity the choice is the same and its line too; one line more
    pk2, rec2 = lag_pick(tmp_path, {**G_UP, **G_DOWN}, 2.0)
    assert {k: pk2[k] for k in pk} == pk
    assert [s for s in rec2 if not s.startswith("gauge_lag")] == rec


def test_the_period_is_moved_by_the_lag(tmp_path):
    period = (parse_time("2024-06-21T05:00", "s"), parse_time("2024-06-22T05:00", "e"))
    # upstream, 10000 s = 2 h 46 min 40 s: the record of 02:13:20 to 02:13:20 is needed
    ends = {"USGS-00000021": ("2000-01-01T00:00:00Z", "2024-06-22T03:00:00Z")}
    pk, rec = lag_pick(tmp_path, G_UP, None, period, ends)
    assert pk is None and any("does not cover --gauge-period" in s for s in rec)
    pk, _ = lag_pick(tmp_path, G_UP, 2.0, period, ends)
    assert pk["gauge"].id == "USGS-00000021"
    begins = {"USGS-00000021": ("2024-06-21T03:00:00Z", "2030-01-01T00:00:00Z")}
    pk, _ = lag_pick(tmp_path, G_UP, None, period, begins)
    assert pk["gauge"].id == "USGS-00000021"
    pk, rec = lag_pick(tmp_path, G_UP, 2.0, period, begins)
    assert pk is None
    line = [s for s in rec if s.startswith("gauge_choice")][0]
    assert ("no gauge passes (USGS-00000021 upstream, its discharge (2024-06-21T03:00:00Z to "
            "2030-01-01T00:00:00Z) does not cover --gauge-period moved by the lag of ") in line
    assert "(the list of series was downloaded on 2026-12-04)); GEOGLOWS inflow kept" in line
    # downstream, 150 s: the record of 05:02:30 to 05:02:30 of the next day is needed
    ends = {"USGS-00000022": ("2000-01-01T00:00:00Z", "2024-06-22T05:00:00Z")}
    pk, _ = lag_pick(tmp_path, G_DOWN, None, period, ends)
    assert pk["gauge"].id == "USGS-00000022"
    pk, rec = lag_pick(tmp_path, G_DOWN, 2.0, period, ends)
    assert pk is None and any("moved by the lag of -1" in s for s in rec)
    begins = {"USGS-00000022": ("2024-06-21T05:02:00Z", "2030-01-01T00:00:00Z")}
    pk, _ = lag_pick(tmp_path, G_DOWN, None, period, begins)
    assert pk is None
    pk, _ = lag_pick(tmp_path, G_DOWN, 2.0, period, begins)
    assert pk["gauge"].id == "USGS-00000022"


def test_a_lag_needs_a_distance_and_at_most_30_days(tmp_path):
    # on the loop the gauge is upstream, by the links, but no distance can be measured
    pk, _ = lag_pick(tmp_path, G_LOOP, None)
    assert pk["where"] == "upstream" and pk["along"] is None
    pk, rec = lag_pick(tmp_path, G_LOOP, 2.0)
    assert pk is None
    assert any("no gauge passes (USGS-00000023 upstream, no distance along the river for "
               "--gauge-celerity (a reach of unknown direction)); GEOGLOWS inflow kept" in s
               for s in rec)
    # 20000 m at 0.0077 m/s is 30.06 days; at 0.0078 m/s 29.7 days
    pk, rec = lag_pick(tmp_path, G_UP, 0.0077)
    assert pk is None and any("m at --gauge-celerity 0.0077 m/s is a lag above 2.592e+06 s "
                              "(30 days)" in s for s in rec)
    pk, _ = lag_pick(tmp_path, G_UP, 0.0078)
    assert pk["lag"] == pytest.approx(20000.0 / 0.0078, rel=1e-8)


def test_prepare_site_writes_the_lag(tmp_path):
    rivers = network(tmp_path / "net.gpkg")
    data = tmp_path / "data"
    put_record(data, record(), 2000.0)
    opts = ("--rivers", str(rivers), "--gauges-source", "usgs", "--gauge-search", "2000",
            "--data", str(data))
    res = site(tmp_path, *opts, "--gauge-celerity", "2", out="with")
    pk = res["picks"][f"in_{B}"]
    # gauge 3 is 200 m east of the crossing, downstream, on a line of slope 100 / 2500
    slope = math.hypot(1.0, 100.0 / 2500.0)
    assert pk["where"] == "downstream" and pk["lag"] == pytest.approx(-100.0 * slope, rel=1e-9)
    sites = (tmp_path / "with" / "sites.txt").read_text().splitlines()
    body = [s for s in sites if not s.startswith("#")]
    assert body[0].startswith(f"in_{B}  USGS-00000003  inflow  line ")
    assert body[0].endswith(f"  scale={pk['ratio']!r}  lag={pk['lag']!r}")
    assert (f"# in_{B}: lag {pk['lag']!r} s (-0.0278 h) = -{pk['along']!r} m along the river "
            f"/ 2.0 m/s (--gauge-celerity): the gauge's value of time T is written at T + lag"
            ) in sites
    rec = (tmp_path / "with" / "site.txt").read_text()
    assert "gauges_source usgs ratio 1.25 snap 500.0 search 2000.0 box " in rec
    assert [s for s in rec.splitlines() if s.startswith("gauges_source")][0].endswith(
        " celerity 2.0")
    assert (f"gauge_lag in_{B}: gauge USGS-00000003 downstream, distance {pk['along']!r} m "
            f"along the river, celerity 2.0 m/s (--gauge-celerity), lag {pk['lag']!r} s "
            f"(-0.0278 h): the gauge's record is written {-pk['lag']!r} s earlier") in rec
    from flume_prep import gauges as gg
    s = gg.read_sites(tmp_path / "with" / "sites.txt", GRID)
    assert [(x["name"], x["scale"], x["lag"]) for x in s] == [
        (f"in_{B}", pk["ratio"], pk["lag"]), (f"in_{D}", None, None),
        ("usgs_00000003", None, None)]
    # without the option: no lag anywhere, and the files of the run with it but for its lines
    res = site(tmp_path, *opts, out="plain")
    assert "lag" not in res["picks"][f"in_{B}"]
    plain = {n: (tmp_path / "plain" / n).read_text() for n in prepare_site.FILES}
    assert "lag=" not in plain["sites.txt"] and ": lag " not in plain["sites.txt"]
    assert "gauge_lag" not in plain["site.txt"] and "celerity" not in plain["site.txt"]
    cut = [s.replace(f"  lag={pk['lag']!r}", "") for s in sites if ": lag " not in s]
    assert "\n".join(cut) + "\n" == plain["sites.txt"]
    cut = [s[:-len(" celerity 2.0")] if s.startswith("gauges_source") else s
           for s in rec.splitlines() if not s.startswith("gauge_lag")]
    assert "\n".join(cut) + "\n" == plain["site.txt"]
    for n in ("site.inputs", "site.geojson", "commands.txt"):
        assert (tmp_path / "with" / n).read_text() == plain[n]
