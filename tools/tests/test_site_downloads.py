"""Tests of the downloads of tools/prepare_site.py (flume_prep/sitedata.py).

No network: the GEOGLOWS bucket is a folder of GeoPackages laid out as the
bucket is, the Iowa DNR zip is served by a local web server that answers
range requests, and the answer of the USGS Watershed Boundary Dataset is
given by a stand-in for the request.
"""
import http.server
import json
import sys
import threading
import zipfile
from pathlib import Path

import geopandas as gpd
import numpy as np
import pytest
import rasterio
from rasterio.transform import from_origin
from shapely.geometry import LineString, MultiLineString, box

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import prepare_site  # noqa: E402
from flume_prep import files, sitedata  # noqa: E402
from flume_prep.grid import Grid, PrepError  # noqa: E402

CRS = "EPSG:26914"
SX, SY = 720000.0, 4787000.0
A, B, C, D, E = 760000001, 760000002, 760000003, 760000004, 760000005
HUC = "10170204"
# A runs east into the domain of margin 500 (about 719500..720500), B through it, C is
# beyond; D is a tributary from the north that joins B inside; E is far away and unlinked
REACHES = [(A, B, [(716000, 4787050), (719800, 4787050)], 3),
           (B, C, [(719800, 4787050), (723500, 4786950)], 3),
           (C, -1, [(723500, 4786950), (726000, 4786950)], 3),
           (D, B, [(719800, 4792000), (719800, 4787050)], 1),
           (E, -1, [(700000, 4700000), (701000, 4700000)], 1)]


def bucket(root, reaches=REACHES, vpu="714", columns=("LINKNO", "DSLINKNO", "strmOrder")):
    """A folder laid out as the GEOGLOWS bucket, the streams on EPSG:3857."""
    (root / "hydrography-global").mkdir(parents=True)
    (root / "hydrography" / f"vpu={vpu}").mkdir(parents=True)
    gpd.GeoDataFrame({"VPU": [vpu, "999"]},
                     geometry=[box(-100, 40, -90, 46), box(10, 10, 20, 20)],
                     crs="EPSG:4326").to_file(root / "hydrography-global" / "vpu-boundaries.gpkg",
                                              driver="GPKG")
    data = dict(zip(columns, ([r[0] for r in reaches], [r[1] for r in reaches],
                              [r[3] for r in reaches])))
    data["USContArea"] = [1.0] * len(reaches)
    gpd.GeoDataFrame(data, geometry=[r[2] if hasattr(r[2], "geom_type") else LineString(r[2])
                                     for r in reaches], crs=CRS).to_crs(
        "EPSG:3857").to_file(root / "hydrography" / f"vpu={vpu}" / f"streams_{vpu}.gpkg",
                             driver="GPKG")
    return str(root)


class Ranges(http.server.BaseHTTPRequestHandler):
    """Serves the files of `root` with HEAD and range requests; counts the bytes sent."""
    root, sent, ranges, fail, short, shift, head = None, 0, True, 0, False, 0, 200

    def log_message(self, *a):
        pass

    def _file(self):
        p = Path(self.root) / self.path.lstrip("/")
        if not p.is_file():
            self.send_error(404)
            return None
        return p.read_bytes()

    def do_HEAD(self):
        raw = self._file()
        if raw is not None and type(self).head != 200:
            self.send_error(type(self).head)
        elif raw is not None:
            self.send_response(200)
            self.send_header("Content-Length", str(len(raw)))
            self.end_headers()

    def do_GET(self):
        raw = self._file()
        if raw is None:
            return
        rng = self.headers.get("Range")
        cls = type(self)
        if rng and cls.fail > 0:                 # a passing fault of the server
            cls.fail -= 1
            self.send_error(500)
            return
        if rng and cls.ranges:
            a, b = (int(v) for v in rng.split("=")[1].split("-"))
            if a >= len(raw):                    # as a real server answers past the end
                self.send_error(416)
                return
            size, raw = len(raw), raw[a + cls.shift:b + 1 + cls.shift]
            self.send_response(206)
            self.send_header("Content-Range", f"bytes {a + cls.shift}-{b + cls.shift}/{size}")
        else:
            self.send_response(200)
        self.send_header("Content-Length", str(len(raw) + (10 if cls.short else 0)))
        self.end_headers()
        self.wfile.write(raw)
        type(self).sent += len(raw)


@pytest.fixture
def web(tmp_path):
    root = tmp_path / "web"
    root.mkdir()
    handler = type("H", (Ranges,), {"root": str(root)})
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    yield root, f"http://127.0.0.1:{srv.server_address[1]}", handler
    srv.shutdown()
    srv.server_close()


@pytest.fixture(autouse=True)
def no_network(monkeypatch):
    """No test reaches a service: every address is a stand-in, and none waits."""
    def closed(url, **kw):
        raise AssertionError(f"a test asked the network for {url}")
    monkeypatch.setattr(sitedata, "_open", closed)
    monkeypatch.setattr(sitedata, "GEOGLOWS", "/nowhere/geoglows")
    monkeypatch.setattr(sitedata, "DNR_ZIP", "/nowhere/depth_{huc}.zip")
    monkeypatch.setattr(sitedata, "RETRY_WAIT", 0.0)


def depth_bytes(tmp_path, wet_cell=True, name="d.tif"):
    """A depth raster as the DNR ones are: whole hundredths of a foot, no
    no-data value, cells of 10 m here, the site's cell 150 (1.5 ft)."""
    d = np.zeros((100, 100), dtype=np.uint16)
    if wet_cell:
        d[49, 50] = 150                        # x 720000-720010, y 4787000-4787010
    d[10, 10] = 40000                          # far from the site, to fill the file
    p = tmp_path / name
    with rasterio.open(p, "w", driver="GTiff", width=100, height=100, count=1, dtype="uint16",
                       crs=CRS, transform=from_origin(719500.0, 4787500.0, 10.0, 10.0)) as r:
        r.write(d, 1)
    return p.read_bytes()


def dnr_zip(root, tmp_path, huc=HUC, events=("01pct", "10pct"), filler=300000, **kw):
    """depth_<huc>.zip with a large member before the ones asked for."""
    rng = np.random.default_rng(1)
    with zipfile.ZipFile(root / f"depth_{huc}.zip", "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr(f"{huc}_RAW_01pct_StormWaterDepth.jp2", rng.bytes(filler))
        for e in events:
            z.writestr(sitedata.depth_member(huc, e), depth_bytes(tmp_path, **kw))


def wbd(monkeypatch, hucs=((HUC, "Rock"),), calls=None):
    def fake(url, **kw):
        assert url.startswith(sitedata.WBD + "?") and "esriGeometryEnvelope" in url
        if calls is not None:
            calls.append(url)
        return json.dumps({"features": [{"attributes": {"huc8": h, "name": n}}
                                        for h, n in hucs]}).encode()
    monkeypatch.setattr(sitedata, "_open", fake)


def run(tmp_path, *extra, site=("--site", repr(SX + 4.0), repr(SY + 4.0)), out="o"):
    argv = ["--crs", CRS, "--cell", "10", "--margin", "500", "--out", str(tmp_path / out),
            *site, *extra]
    lines = []
    res = prepare_site.run(prepare_site.parse(argv), log=lines.append)
    res["log"] = lines
    return res


def kinds(res):
    return [(c.kind, c.reach, c.side) for c in res["crossings"]]


# ------------------------------------------------------------------ the streams

SRC = ("--rivers-source", "geoglows", "--outflow-slope", "0.001")


def sfile(data):
    (f,) = (data / "geoglows-streams").glob("*.gpkg")
    return f


def record(f):
    return json.loads((f.parent / (f.name + ".request.json")).read_text())


def test_streams_at_the_domain_with_their_neighbours(tmp_path, monkeypatch):
    base = bucket(tmp_path / "b")
    monkeypatch.setattr(sitedata, "GEOGLOWS", base)
    data = tmp_path / "data"
    res = run(tmp_path, *SRC, "--data", str(data), "--download")
    assert kinds(res) == [("inflow", A, "xlo"), ("outflow", B, "xhi"), ("inflow", D, "yhi")]
    f = sfile(data)
    assert f.name.startswith("streams_719500.000_4786500.000_101x101_10_")
    got = gpd.read_file(f)
    # A, B and D meet the domain; C is linked to B; E is neither
    assert sorted(got["LINKNO"]) == [A, B, C, D] and str(got.crs.to_epsg()) == "3857"
    assert list(got.columns) == ["LINKNO", "DSLINKNO", "strmOrder", "VPU", "geometry"]
    rec = record(f)
    assert rec["vpus"] == ["714"] and rec["reaches"] == 4 and rec["source"] == base
    assert rec["request"]["grid"]["nx"] == 101 and rec["request"]["pad"] == 10.0
    assert rec["forked"] == rec["forked_free"] == rec["cut_at_domain"] == []
    assert rec["credit"] == sitedata.GEOGLOWS_CREDIT
    import zlib
    assert rec["crc"] == zlib.crc32(f.read_bytes())
    text = (tmp_path / "o" / "site.txt").read_text()
    assert (f"rivers_source geoglows vpu 714 downloaded {rec['downloaded']}\n"
            f"rivers_address {base}\n"
            f"rivers_credit river network of the GEOGLOWS Hydrological Model Version 2") in text
    assert f"rivers {f.resolve()}\nreaches 4\n" in text
    # a second run reads the file, asks the bucket nothing and writes the same record
    monkeypatch.setattr(sitedata, "GEOGLOWS", str(tmp_path / "gone"))
    res = run(tmp_path, *SRC, "--data", str(data))
    assert kinds(res) == [("inflow", A, "xlo"), ("outflow", B, "xhi"), ("inflow", D, "yhi")]
    assert (tmp_path / "o" / "site.txt").read_text() == text
    assert sorted(q.name for q in f.parent.iterdir()) == [f.name, f.name + ".request.json"]
    # the tributary of order 1 gives no crossing with --min-order 2
    res = run(tmp_path, *SRC, "--data", str(data), "--min-order", "2")
    assert kinds(res) == [("inflow", A, "xlo"), ("outflow", B, "xhi")]
    # the columns of a download are fixed
    for opt in ("--id-field", "--down-field", "--order-field"):
        with pytest.raises(PrepError, match=f"^{opt} is only for --rivers$"):
            run(tmp_path, *SRC, "--data", str(data), "--min-order", "1", opt, "LINKNO")


def test_main_stem_of_a_reach_drawn_as_several_lines():
    one = LineString([(0, 0), (5, 0)])
    assert sitedata.main_stem(one) == (one, None, None)
    assert sitedata.main_stem(None) == (None, None, None)
    # parts out of order that join end to end are one line
    line, rest, kind = sitedata.main_stem(MultiLineString([[(5, 0), (9, 0)], [(0, 0), (5, 0)]]))
    assert rest is None and kind is None and list(line.coords) == [(0, 0), (5, 0), (9, 0)]
    # a fork at (10, 0): outlet (0, 0), branches of 30 (north) and 50 (east, in two parts)
    fork = MultiLineString([[(10, 0), (0, 0)], [(10, 0), (10, 30)],
                            [(40, 0), (10, 0)], [(60, 0), (40, 0)], [(40, 0), (40, 5)]])
    line, rest, kind = sitedata.main_stem(fork, LineString([(0, 0), (-20, 0)]))
    assert list(line.coords) == [(0, 0), (10, 0), (40, 0), (60, 0)] and kind == "linked"
    assert rest.length == 35.0 and len(rest.geoms) == 2
    # the outlet is the free end at the next reach, also when a longer path does not use it
    line, rest, kind = sitedata.main_stem(fork, LineString([(10, 30), (10, 60)]))
    assert list(line.coords) == [(10, 30), (10, 0), (40, 0), (60, 0)] and rest.length == 15.0
    # within tol, at tol, beyond it
    for dy, first in ((0.5, (0, 0)), (1.0, (0, 0)), (1.5, None)):
        line, rest, kind = sitedata.main_stem(fork, LineString([(0, dy), (-20, dy)]))
        assert kind == ("linked" if first else "free") and (first is None
                                                            or line.coords[0] == first)
    line, _, kind = sitedata.main_stem(fork, LineString([(0, 2.5), (-20, 2.5)]), tol=3.0)
    assert kind == "linked" and line.coords[0] == (0, 0) and line.length == 60.0
    # two free ends near the next reach: the nearer one
    line, _, _ = sitedata.main_stem(fork, LineString([(40, 5.5), (0, 0.9)]))
    assert line.coords[0] == (40, 5)
    # no next reach: the path starts where a reach drains into it
    up = LineString([(40, 9), (40, 5)])
    line, rest, kind = sitedata.main_stem(fork, None, [None, up])
    assert kind == "linked" and line.coords[0] == (40, 5) and line.length == 65.0
    assert line.coords[-1] == (10, 30) and rest.length == 30.0
    # the next reach, when it touches a free end, decides before those that drain in
    line, _, _ = sitedata.main_stem(fork, LineString([(0, 0), (-20, 0)]), [up])
    assert line.coords[0] == (0, 0)
    for dy, kind_ in ((1.0, "linked"), (1.5, "free")):          # at tol, beyond it
        assert sitedata.main_stem(fork, None, [LineString([(40, 9), (40, 5 + dy)])])[2] == kind_
    # no neighbour at all: the longest path between two free ends
    for args in ((), (LineString([(0, 2), (-20, 2)]),), (None, [LineString([(0, 9), (5, 9)])])):
        line, rest, kind = sitedata.main_stem(fork, *args)
        assert kind == "free" and line.length == 80.0 and rest.length == 15.0
        assert sorted([line.coords[0], line.coords[-1]]) == [(10.0, 30.0), (60.0, 0.0)]
    # a branch that joins part-way along another part is cut in there
    tee = MultiLineString([[(0, 0), (10, 0), (20, 0)], [(10, 7), (10, 0)]])
    line, rest, kind = sitedata.main_stem(tee, LineString([(10, 7), (10, 20)]))
    assert kind == "linked" and line.length == 17.0 and rest.length == 10.0
    # a third coordinate is dropped
    z = MultiLineString([[(10, 0, 1), (0, 0, 1)], [(10, 0, 1), (10, 30, 1)],
                         [(10, 0, 1), (30, 0, 1)]])
    assert sitedata.main_stem(z)[0].length == 50.0
    # pieces that do not join, and loops, have no one line
    for bad, msg in ((MultiLineString([[(1000, 0), (0, 0)], [(-0.5, 0), (-1, 0)]]),
                      "reach 7 is drawn in pieces that do not join; give an edited file"),
                     (MultiLineString([[(0, 0), (10, 0)], [(10, 0), (10, 10), (0, 10), (10, 0)]]),
                      "reach 7 is drawn with a loop; give an edited file with --rivers"),
                     (MultiLineString([[(0, 0), (10, 0)], [(10, 0), (20, 5), (30, 0)],
                                       [(10, 0), (20, -5), (30, 0)], [(30, 0), (40, 0)],
                                       [(40, 0), (40, 9)], [(40, 0), (50, 0)]]),
                      "drawn with a loop")):
        with pytest.raises(PrepError, match=msg):
            sitedata.main_stem(bad, what="reach 7")


def test_main_stem_is_the_longest_path_of_random_trees():
    """Against every path between two free ends, on trees whose ends are
    shared exactly at coordinates as large as the bucket's: a spine with
    twigs up and down, some with a twig of their own, none crossing."""
    import itertools
    rng = np.random.default_rng(7)
    forks = 0
    for _ in range(80):
        ox, oy = -1.07e7, 5.34e6
        pts, edges, spine = [(ox, oy)], [], 0
        for k in range(1, int(rng.integers(2, 6))):
            pts.append((ox + 100.0 * k + float(rng.integers(0, 30)), oy))
            edges.append((len(pts) - 2 if k == 1 else spine, len(pts) - 1))
            spine = len(pts) - 1
            for sign in (1.0, -1.0):
                if rng.random() < 0.6:
                    x, y = pts[spine][0], oy + sign * float(rng.integers(5, 400))
                    pts.append((x, y))
                    edges.append((spine, len(pts) - 1))
                    if rng.random() < 0.4:
                        pts.append((x + float(rng.integers(5, 60)), y + sign * 7.0))
                        edges.append((len(pts) - 2, len(pts) - 1))
        parts = [[pts[a], pts[b]] if rng.random() < 0.5 else [pts[b], pts[a]] for a, b in edges]
        geom = MultiLineString([parts[k] for k in rng.permutation(len(parts))])
        leaves = [k for k in range(len(pts)) if sum(k in e for e in edges) == 1]
        if len(leaves) == 2:
            continue                              # a chain: no fork
        forks += 1

        def path_len(a, b):                       # the one path of a tree
            stack = [(a, -1, 0.0)]
            while stack:
                k, prev, far = stack.pop()
                if k == b:
                    return far
                for e in edges:
                    if k in e:
                        o = e[0] if e[1] == k else e[1]
                        if o != prev:
                            stack.append((o, k, far + LineString([pts[k], pts[o]]).length))

        line, rest, kind = sitedata.main_stem(geom)
        assert kind == "free" and line.is_simple
        assert line.length == pytest.approx(max(path_len(a, b) for a, b in
                                                itertools.combinations(leaves, 2)), rel=1e-12)
        assert line.length + rest.length == pytest.approx(geom.length, rel=1e-12)
        out = leaves[int(rng.integers(0, len(leaves)))]
        down = LineString([pts[out], (pts[out][0] - 5000.0, pts[out][1] + 0.5)])
        line, rest, kind = sitedata.main_stem(geom, down, tol=1e-6)
        assert kind == "linked" and line.coords[0] == pts[out] and line.is_simple
        assert line.length == pytest.approx(max(path_len(out, b) for b in leaves if b != out),
                                            rel=1e-12)
        assert line.length + rest.length == pytest.approx(geom.length, rel=1e-12)
    assert forks > 40


def test_forked_reach_keeps_its_main_stem(tmp_path, monkeypatch):
    # D forks at (719800, 4789000), outside the domain: 3000 m on north, 1500 m east
    forked = MultiLineString([[(719800, 4792000), (719800, 4789000)],
                              [(721300, 4789000), (719800, 4789000)],
                              [(719800, 4789000), (719800, 4787050)]])
    # C, below the domain, forks too; its own downstream reach is not in the model, so
    # its line starts where B drains into it
    c_fork = MultiLineString([[(726000, 4786950), (724500, 4786950)],
                              [(724500, 4786950), (723500, 4786950)],
                              [(724500, 4787250), (724500, 4786950)]])
    reaches = [(D, B, forked, 1) if r[0] == D else (C, -1, c_fork, 3) if r[0] == C else r
               for r in REACHES]
    monkeypatch.setattr(sitedata, "GEOGLOWS", bucket(tmp_path / "b", reaches))
    data = tmp_path / "data"
    args = (*SRC, "--data", str(data))
    res = run(tmp_path, *args, "--download")
    assert kinds(res) == [("inflow", A, "xlo"), ("outflow", B, "xhi"), ("inflow", D, "yhi")]
    f = sfile(data)
    got = gpd.read_file(f).set_index("LINKNO").to_crs(CRS)
    d = got.geometry[D]
    assert d.geom_type == "LineString" and d.length == pytest.approx(4950.0, abs=0.01)
    assert d.coords[0] == pytest.approx((719800, 4787050), abs=1e-3)     # the outlet first
    c = got.geometry[C]
    assert c.geom_type == "LineString" and c.length == pytest.approx(2500.0, abs=0.01)
    assert c.coords[0] == pytest.approx((723500, 4786950), abs=1e-3)
    rec = record(f)
    assert rec["forked"] == [C, D] and rec["cut_at_domain"] == [] and rec["forked_free"] == []
    text = (tmp_path / "o" / "site.txt").read_text()
    assert (f"note 2 GEOGLOWS reach(es) fork; the longest path from the end at a linked reach "
            f"is kept: {C} {D}\n") in text and "left out" not in text and "no linked" not in text
    # the same note from the file alone
    monkeypatch.setattr(sitedata, "GEOGLOWS", str(tmp_path / "gone"))
    run(tmp_path, *args)
    assert (tmp_path / "o" / "site.txt").read_text() == text
    # a record that lacks a field is of no use
    rp = f.parent / (f.name + ".request.json")
    for k, v, msg in (("forked", None, "has no list 'forked'"),
                      ("cut_at_domain", ["x"], "has no list 'cut_at_domain'"),
                      ("forked_free", [1.5], "has no list 'forked_free'"),
                      ("reaches", None, "no count of reaches"), ("reaches", -1, "no count of"),
                      ("reaches", True, "no count of"), ("vpus", [], "no VPU or no address"),
                      ("vpus", [714], "no VPU or no address"), ("vpus", None, "no VPU or no"),
                      ("vpus", ["714", 5], "no VPU or no address"),
                      ("source", None, "no VPU or no address"),
                      ("downloaded", None, "no day of download"), ("downloaded", "", "no day"),
                      ("crc", None, "its checksum"), ("crc", rec["crc"] + 1, "its checksum"),
                      ("crc", float(rec["crc"]), "its checksum")):
        rp.write_text(json.dumps(dict(rec, **{k: v})))
        with pytest.raises(PrepError, match=msg + ".*run again with --download"):
            run(tmp_path, *args)
    rp.write_text("[1]")
    with pytest.raises(PrepError, match="not a record of a download"):
        run(tmp_path, *args)


def test_branch_left_out_at_the_domain_is_noted(tmp_path, monkeypatch):
    # D forks inside the domain at (719800, 4787300); the short branch ends inside it.
    # F, linked to nothing, forks inside the domain too and crosses no edge
    forked = MultiLineString([[(719800, 4787300), (719800, 4787050)],
                              [(719800, 4792000), (719800, 4787300)],
                              [(720400, 4787400), (719800, 4787300)]])
    F = 760000006
    lone = MultiLineString([[(720100, 4786700), (720200, 4786700)],
                            [(720200, 4786700), (720300, 4786750)],
                            [(720200, 4786700), (720230, 4786680)]])
    reaches = [r if r[0] != D else (D, B, forked, 1) for r in REACHES] + [(F, -1, lone, 1)]
    monkeypatch.setattr(sitedata, "GEOGLOWS", bucket(tmp_path / "b", reaches))
    data = tmp_path / "data"
    res = run(tmp_path, *SRC, "--data", str(data), "--download")
    assert kinds(res) == [("inflow", A, "xlo"), ("outflow", B, "xhi"), ("inflow", D, "yhi")]
    rec = record(sfile(data))
    assert rec["forked"] == [D] and rec["forked_free"] == [F]
    assert rec["cut_at_domain"] == [D, F]
    text = (tmp_path / "o" / "site.txt").read_text()
    assert (f"note 1 GEOGLOWS reach(es) fork with no linked reach read; the longest path is "
            f"kept: {F}\n"
            f"note a branch that is left out of GEOGLOWS reach(es) {D} {F} meets the domain: "
            f"the reach's discharge enters on the kept line only, or not at all when that "
            f"line does not cross the edge\n") in text
    # a reach that no one line stands for stops the download, and nothing is kept
    loop = MultiLineString([[(720100, 4786700), (720200, 4786700)],
                            [(720200, 4786700), (720300, 4786750), (720250, 4786600),
                             (720200, 4786700)]])
    monkeypatch.setattr(sitedata, "GEOGLOWS",
                        bucket(tmp_path / "c", REACHES + [(F, -1, loop, 1)]))
    with pytest.raises(PrepError, match=f"GEOGLOWS reach {F} is drawn with a loop"):
        run(tmp_path, *SRC, "--data", str(tmp_path / "d2"), "--download")
    assert list((tmp_path / "d2" / "geoglows-streams").iterdir()) == []


def test_streams_file_of_another_request_missing_or_damaged(tmp_path, monkeypatch):
    monkeypatch.setattr(sitedata, "GEOGLOWS", bucket(tmp_path / "b"))
    data = tmp_path / "data"
    with pytest.raises(PrepError, match="geoglows-streams: no streams_719500.000_4786500.000_"
                                        "101x101_10_[0-9a-f]{8}.gpkg; give --download"):
        run(tmp_path, *SRC, "--data", str(data))
    assert not data.exists()                       # a run without --download makes no folder
    run(tmp_path, *SRC, "--data", str(data), "--download")
    f = sfile(data)
    # another --snap, another system or another site is another request with its own file
    run(tmp_path, *SRC, "--data", str(data), "--download", "--snap", "25")
    g = Grid(CRS, 719500.0, 4786500.0, 101, 101, 10.0)
    names = {sitedata.streams_name(g, 10.0), sitedata.streams_name(g, 25.0),
             sitedata.streams_name(Grid("EPSG:26915", 719500.0, 4786500.0, 101, 101, 10.0),
                                   10.0)}
    assert len(names) == 3 and f.name in names
    run(tmp_path, *SRC, "--data", str(data), "--download",
        site=("--site", repr(SX + 100.0), repr(SY)))
    assert len(list((data / "geoglows-streams").glob("*.gpkg"))) == 3
    # a record of another request under this name (a renamed file)
    rp = f.parent / (f.name + ".request.json")
    rec = record(f)
    rp.write_text(json.dumps(dict(rec, request=dict(rec["request"], pad=11.0))))
    with pytest.raises(PrepError, match="downloaded for another grid or --snap .*run again "
                                        "with --download"):
        run(tmp_path, *SRC, "--data", str(data))
    # no record, or a file that is not the one of its record: stop, or fetch with --download
    rp.unlink()
    with pytest.raises(PrepError, match="no record of its download .*run again with "
                                        "--download"):
        run(tmp_path, *SRC, "--data", str(data))
    run(tmp_path, *SRC, "--data", str(data), "--download")
    assert record(f)["request"] == rec["request"]
    whole = f.read_bytes()
    f.write_bytes(whole[:-1] + bytes([whole[-1] ^ 1]))
    with pytest.raises(PrepError, match="its checksum .* is not that of its record"):
        run(tmp_path, *SRC, "--data", str(data))
    res = run(tmp_path, *SRC, "--data", str(data), "--download")
    assert kinds(res)[0] == ("inflow", A, "xlo") and record(f)["crc"] != 0
    assert not list(f.parent.glob("part.*"))
    # two runs at once write under names of their own
    assert files.tmp_path(f) != files.tmp_path(f) and files.tmp_path(f).suffix == ".gpkg"
    assert files.tmp_path(f).parent == f.parent
    # a record that cannot be written leaves no file without one
    monkeypatch.setattr(sitedata, "record_path", lambda p: p.parent / "no" / "folder" / "r.json")
    with pytest.raises(PrepError, match="--data .*geoglows-streams: .*No such file"):
        sitedata.download_streams(g, 10.0, f.parent / "new.gpkg", log=lambda s: None)
    assert not (f.parent / "new.gpkg").exists() and not list(f.parent.glob("part.*"))


def test_no_reach_at_the_domain_and_faults_of_the_bucket(tmp_path, monkeypatch):
    monkeypatch.setattr(sitedata, "GEOGLOWS", bucket(tmp_path / "b"))
    data = tmp_path / "data"
    far = ("--site", "750000", "4850000")          # inside VPU 714, no reach near
    res = run(tmp_path, "--rivers-source", "geoglows", "--data", str(data), "--download",
              site=far)
    assert res["crossings"] == []
    f = sfile(data)
    assert f.stat().st_size == 0 and record(f)["reaches"] == 0 and record(f)["crc"] == 0
    text = (tmp_path / "o" / "site.txt").read_text()
    assert (f"rivers {f.resolve()}\nreaches 0\nsnap 1.0\ninflows 0\noutflows 0\n"
            f"note the GEOGLOWS model holds no reach at the domain\n") in text
    assert "flume.bc" not in (tmp_path / "o" / "site.inputs").read_text()
    assert not (tmp_path / "o" / "sites.txt").exists()
    res = run(tmp_path, "--rivers-source", "geoglows", "--data", str(data), site=far)
    assert res["crossings"] == []                  # read back from the empty file's record
    # one reach alone, inside the domain: a file of one reach is read
    one = [(E, -1, [(720100, 4787100), (720200, 4787100)], 1)]
    monkeypatch.setattr(sitedata, "GEOGLOWS", bucket(tmp_path / "b1", one))
    res = run(tmp_path, *SRC, "--data", str(tmp_path / "d1"), "--download")
    assert res["crossings"] == [] and "reaches 1\n" in (tmp_path / "o" / "site.txt").read_text()
    # outside every VPU
    g = Grid("EPSG:32631", 500000.0, 0.0, 10, 10, 10.0)
    monkeypatch.setattr(sitedata, "GEOGLOWS", bucket(tmp_path / "b2"))
    with pytest.raises(PrepError, match="no VPU of the model holds the domain"):
        sitedata.download_streams(g, 10.0, tmp_path / "x.gpkg", log=lambda s: None)
    assert not (tmp_path / "x.gpkg").exists()
    # files without a column or with ids that are not whole numbers, a bucket not there
    monkeypatch.setattr(sitedata, "GEOGLOWS",
                        bucket(tmp_path / "c", columns=("LINKNO", "NEXT", "strmOrder")))
    with pytest.raises(PrepError, match="streams_714.gpkg has no column DSLINKNO"):
        run(tmp_path, *SRC, "--data", str(tmp_path / "d2"), "--download")
    root = tmp_path / "c2"
    bucket(root)
    sp = root / "hydrography" / "vpu=714" / "streams_714.gpkg"
    bad = gpd.read_file(sp)
    bad["LINKNO"] = bad["LINKNO"].astype(float)
    bad.loc[0, "LINKNO"] = float("nan")
    sp.unlink()
    bad.to_file(sp, driver="GPKG")
    monkeypatch.setattr(sitedata, "GEOGLOWS", str(root))
    with pytest.raises(PrepError, match="LINKNO of .*streams_714.gpkg is not a column of whole"):
        run(tmp_path, *SRC, "--data", str(tmp_path / "d2"), "--download")
    vp = root / "hydrography-global" / "vpu-boundaries.gpkg"
    vp.unlink()
    gpd.GeoDataFrame({"NAME": ["714"]}, geometry=[box(-100, 40, -90, 46)],
                     crs="EPSG:4326").to_file(vp, driver="GPKG")
    with pytest.raises(PrepError, match="vpu-boundaries.gpkg has no column VPU"):
        run(tmp_path, *SRC, "--data", str(tmp_path / "d2"), "--download")
    monkeypatch.setattr(sitedata, "GEOGLOWS", str(tmp_path / "nowhere"))
    with pytest.raises(PrepError, match="GEOGLOWS streams: reading .*vpu-boundaries.gpkg "
                                        "failed"):
        run(tmp_path, *SRC, "--data", str(tmp_path / "d3"), "--download")
    assert list((tmp_path / "d3" / "geoglows-streams").iterdir()) == []
    # --data that cannot be made, and a file that cannot be written
    (tmp_path / "plain").write_text("x")
    monkeypatch.setattr(sitedata, "GEOGLOWS", bucket(tmp_path / "b3"))
    with pytest.raises(PrepError, match="--data .*plain"):
        run(tmp_path, *SRC, "--data", str(tmp_path / "plain" / "sub"), "--download")
    with pytest.raises(PrepError, match="--data .*: writing s.gpkg failed"):
        sitedata.download_streams(Grid(CRS, 719500.0, 4786500.0, 101, 101, 10.0), 10.0,
                                  tmp_path / "no" / "such" / "s.gpkg", log=lambda s: None)


def test_reaches_within_the_pad_of_the_domain(tmp_path, monkeypatch):
    """The domain 719500..720510 x 4786500..4787510 is read grown by the pad:
    --snap, or one cell if that is more."""
    def lone(k, x0, y0, x1, y1):
        return (760000100 + k, -1, [(x0, y0), (x1, y1)], 1)
    near = [lone(1, 719494, 4787000, 719494, 4787100), lone(2, 720516, 4787000, 720516, 4787100),
            lone(3, 720000, 4786494, 720100, 4786494), lone(4, 720000, 4787516, 720100, 4787516)]
    far = [lone(5, 719482, 4787000, 719482, 4787100), lone(6, 720528, 4787000, 720528, 4787100),
           lone(7, 720000, 4786482, 720100, 4786482), lone(8, 720000, 4787528, 720100, 4787528)]
    monkeypatch.setattr(sitedata, "GEOGLOWS", bucket(tmp_path / "b", near + far))
    data = tmp_path / "data"
    res = run(tmp_path, *SRC, "--data", str(data), "--download")
    assert res["crossings"] == [] and res["grid"].x1 == 720510.0 and res["grid"].y1 == 4787510.0
    assert sorted(gpd.read_file(sfile(data))["LINKNO"]) == [r[0] for r in near]
    run(tmp_path, *SRC, "--data", str(tmp_path / "d2"), "--download", "--snap", "20")
    assert sorted(gpd.read_file(sfile(tmp_path / "d2"))["LINKNO"]) == [r[0] for r in near + far]


def test_sides_of_a_large_domain_bend_on_the_streams_system(tmp_path, monkeypatch):
    """A 20 km side of a UTM box is up to 7 m from the straight line between
    its corners on EPSG:3857: reaches 1.5 m inside mid-side are still read."""
    x0, y0, n = 700000.0, 4770000.0, 2000
    mid = [(760000201, -1, [(x0 + 9990, y0 + 1.5), (x0 + 10010, y0 + 1.5)], 1),
           (760000202, -1, [(x0 + 9990, y0 + 19998.5), (x0 + 10010, y0 + 19998.5)], 1),
           (760000203, -1, [(x0 + 1.5, y0 + 9990), (x0 + 1.5, y0 + 10010)], 1),
           (760000204, -1, [(x0 + 19998.5, y0 + 9990), (x0 + 19998.5, y0 + 10010)], 1)]
    base = bucket(tmp_path / "b", mid)
    f = tmp_path / "s.gpkg"
    assert sitedata.download_streams(Grid(CRS, x0, y0, n, n, 10.0), 0.0, f, base,
                                     log=lambda s: None) == 4
    assert sorted(gpd.read_file(f)["LINKNO"]) == [r[0] for r in mid]


def test_domain_over_two_vpus(tmp_path, monkeypatch):
    """The reaches of both files are read; a link across the VPU line holds."""
    def two(root, west, east, line):
        bucket(root, reaches=west, vpu="714")
        (root / "hydrography" / "vpu=715").mkdir()
        gpd.GeoDataFrame({"LINKNO": [r[0] for r in east], "DSLINKNO": [r[1] for r in east],
                          "strmOrder": [3] * len(east)},
                         geometry=[LineString(r[2]) for r in east], crs=CRS).to_crs(
            "EPSG:3857").to_file(root / "hydrography" / "vpu=715" / "streams_715.gpkg",
                                 driver="GPKG")
        (root / "hydrography-global" / "vpu-boundaries.gpkg").unlink()
        gpd.GeoDataFrame({"VPU": ["715", "714"]},
                         geometry=[box(line[1], 40, -90, 46), box(-100, 40, line[0], 46)],
                         crs="EPSG:4326").to_file(
            root / "hydrography-global" / "vpu-boundaries.gpkg", driver="GPKG")
        return str(root)
    # the two VPUs overlap at the domain (about -96.297 to -96.285)
    monkeypatch.setattr(sitedata, "GEOGLOWS",
                        two(tmp_path / "b", REACHES[:1], REACHES[1:3], (-96.2, -96.4)))
    res = run(tmp_path, *SRC, "--data", str(tmp_path / "data"), "--download")
    assert kinds(res) == [("inflow", A, "xlo"), ("outflow", B, "xhi")]
    assert "rivers_source geoglows vpu 714 715 downloaded" in \
        (tmp_path / "o" / "site.txt").read_text()
    assert record(sfile(tmp_path / "data"))["vpus"] == ["714", "715"]
    # the domain in VPU 714 alone; B ends east of the line at -96.27, where C is in 715
    monkeypatch.setattr(sitedata, "GEOGLOWS",
                        two(tmp_path / "c", REACHES[:2] + REACHES[3:4], REACHES[2:3],
                            (-96.27, -96.27)))
    res = run(tmp_path, *SRC, "--data", str(tmp_path / "d2"), "--download")
    assert kinds(res) == [("inflow", A, "xlo"), ("outflow", B, "xhi"), ("inflow", D, "yhi")]
    got = gpd.read_file(sfile(tmp_path / "d2"))
    assert sorted(got["LINKNO"]) == [A, B, C, D]
    assert dict(zip(got["LINKNO"], got["VPU"]))[C] == "715"
    assert record(sfile(tmp_path / "d2"))["vpus"] == ["714", "715"]
    # the two files on two coordinate systems
    sp = tmp_path / "c" / "hydrography" / "vpu=715" / "streams_715.gpkg"
    other = gpd.read_file(sp).to_crs("EPSG:4326")
    sp.unlink()
    other.to_file(sp, driver="GPKG")
    with pytest.raises(PrepError, match="streams files of VPU 714, 715 are not on one "
                                        "coordinate system"):
        run(tmp_path, *SRC, "--data", str(tmp_path / "d3"), "--download")


# ------------------------------------------------------------------ the depth grids

def test_depth_grid_of_the_sites_huc(tmp_path, monkeypatch, web):
    root, url, handler = web
    dnr_zip(root, tmp_path)
    monkeypatch.setattr(sitedata, "DNR_ZIP", url + "/depth_{huc}.zip")
    calls = []
    wbd(monkeypatch, calls=calls)
    data = tmp_path / "data"
    res = run(tmp_path, "--screen-source", "iowa-dnr", "--screen-event", "01pct",
              "--data", str(data), "--download")
    f = data / "iowa-dnr" / f"{HUC}_DraftBLE_Depth_01pct.jp2"
    assert res["wet"] and f.read_bytes() == depth_bytes(tmp_path)
    # the member alone came, not the 300 kB before it; the lookup box is a point
    assert handler.sent < 100000 and len(calls) == 1 and "nan" not in calls[0].lower()
    rec = json.loads((f.parent / (f.name + ".request.json")).read_text())
    assert rec["request"] == {"source": "iowa-dnr-2d-ble", "huc8": HUC, "event": "01pct",
                              "zip": f"{url}/depth_{HUC}.zip", "member": f.name}
    import zlib
    assert rec["size"] == f.stat().st_size and rec["crc"] == zlib.crc32(f.read_bytes())
    assert rec["credit"] == sitedata.DNR_CREDIT
    text = (tmp_path / "o" / "site.txt").read_text()
    assert (f"screen_source iowa-dnr huc8 {HUC} event 01pct downloaded {rec['downloaded']}\n"
            f"screen_huc8_from USGS Watershed Boundary Dataset\n"
            f"screen_address {url}/depth_{HUC}.zip\n"
            f"screen_credit draft flood depth of the 2D Base Level Engineering of Iowa DNR "
            f"(with the Iowa Flood Center), {sitedata.DNR_PAGE}; a draft, not for regulatory "
            f"use\n"
            f"note screen_depth_scale 0.003048 is inferred for --screen-source iowa-dnr "
            f"(hundredths of a foot); the rasters name no unit\n") in text
    # 150 hundredths of a foot are 0.4572 m
    assert "screen_depth_scale 0.003048\n" in text
    top = float([s for s in text.splitlines() if s.startswith("screen_largest_depth")][0]
                .split()[1])
    assert top == pytest.approx(0.4572, abs=1e-12) and "screen wet\n" in text
    # the threshold is in metres
    assert not run(tmp_path, "--screen-source", "iowa-dnr", "--screen-event", "01pct",
                   "--data", str(data), "--download", "--screen-min-depth", "0.46")["wet"]
    assert run(tmp_path, "--screen-source", "iowa-dnr", "--screen-event", "01pct",
               "--data", str(data), "--download", "--screen-min-depth", "0.45")["wet"]
    # a scale given by hand is used, and is not called inferred
    run(tmp_path, "--screen-source", "iowa-dnr", "--screen-event", "01pct", "--data",
        str(data), "--download", "--screen-depth-scale", "0.3048")
    by_hand = (tmp_path / "o" / "site.txt").read_text()
    assert "screen_largest_depth 45.72\n" in by_hand and "inferred" not in by_hand
    # the file is there: nothing more is fetched; without --download no lookup is made
    sent, n = handler.sent, len(calls)
    res = run(tmp_path, "--screen-source", "iowa-dnr", "--screen-event", "01pct",
              "--data", str(data), "--screen-huc", HUC)
    assert res["wet"] and handler.sent == sent and len(calls) == n
    offline = (tmp_path / "o" / "site.txt").read_text()
    assert "screen_huc8_from --screen-huc, not checked against the site\n" in offline
    assert offline.replace("--screen-huc, not checked against the site",
                           "USGS Watershed Boundary Dataset") == text
    # with --download a HUC given is checked against the site
    run(tmp_path, "--screen-source", "iowa-dnr", "--screen-event", "01pct", "--data",
        str(data), "--download", "--screen-huc", HUC)
    assert len(calls) == n + 1 and handler.sent == sent
    assert ("screen_huc8_from --screen-huc, one of the site's in the USGS Watershed Boundary "
            "Dataset\n") in (tmp_path / "o" / "site.txt").read_text()
    with pytest.raises(PrepError, match=f"^--screen-huc 10170203: the site with its buffer "
                                        f"lies in {HUC} Rock \\(USGS"):
        run(tmp_path, "--screen-source", "iowa-dnr", "--screen-event", "01pct", "--data",
            str(data), "--download", "--screen-huc", "10170203")
    # another flood is another file
    run(tmp_path, "--screen-source", "iowa-dnr", "--screen-event", "10pct", "--data", str(data),
        "--download")
    assert sorted(p.name for p in (data / "iowa-dnr").glob("*.jp2")) == \
        [f"{HUC}_DraftBLE_Depth_01pct.jp2", f"{HUC}_DraftBLE_Depth_10pct.jp2"]
    # a site in a dry cell: only site.txt, and no streams are read for it
    monkeypatch.setattr(sitedata, "GEOGLOWS", str(tmp_path / "nowhere"))
    res = run(tmp_path, "--screen-source", "iowa-dnr", "--screen-event", "01pct",
              "--data", str(data), "--screen-huc", HUC, "--rivers-source", "geoglows",
              "--download", site=("--site", repr(SX + 34.0), repr(SY + 4.0)))
    assert not res["wet"] and sorted(p.name for p in (tmp_path / "o").iterdir()) == ["site.txt"]


def test_depth_grid_faults(tmp_path, monkeypatch, web):
    root, url, handler = web
    dnr_zip(root, tmp_path)
    monkeypatch.setattr(sitedata, "DNR_ZIP", url + "/depth_{huc}.zip")
    data = tmp_path / "data"
    args = ("--screen-source", "iowa-dnr", "--screen-event", "01pct", "--data", str(data))
    # the site in two subbasins, and in none
    wbd(monkeypatch, hucs=((HUC, "Rock"), ("10170203", "Lower Big Sioux")))
    with pytest.raises(PrepError, match="lies in 2 HUC-8 subbasins \\(10170203 Lower Big Sioux, "
                                        "10170204 Rock\\); .* --screen-huc"):
        run(tmp_path, *args, "--download")
    wbd(monkeypatch, hucs=())
    with pytest.raises(PrepError, match="lies in no HUC-8 subbasin"):
        run(tmp_path, *args, "--download")
    monkeypatch.setattr(sitedata, "_open", lambda url, **kw: b"<html>busy</html>")
    with pytest.raises(PrepError, match="Watershed Boundary Dataset: the answer has no list"):
        run(tmp_path, *args, "--download")
    monkeypatch.setattr(sitedata, "_open", lambda url, **kw: json.dumps(
        {"features": [{"attributes": {"huc8": "1017", "name": "x"}}]}).encode())
    with pytest.raises(PrepError, match="'1017' is not a HUC-8"):
        run(tmp_path, *args, "--download")
    # a HUC without a zip, a zip without the flood, no file and no --download
    wbd(monkeypatch, hucs=(("07010101", "x"), (HUC, "Rock")))
    with pytest.raises(PrepError, match="Iowa DNR publishes no depth grids for HUC 07010101: "
                                        "no file at .*HTTP 404"):
        run(tmp_path, *args, "--download", "--screen-huc", "07010101")
    with pytest.raises(PrepError, match=f"no {HUC}_DraftBLE_Depth_0_2pct.jp2 in .*; it holds "
                                        f"{HUC}_RAW_01pct_StormWaterDepth.jp2, "):
        run(tmp_path, "--screen-source", "iowa-dnr", "--screen-event", "0_2pct", "--data",
            str(data), "--download", "--screen-huc", HUC)
    with pytest.raises(PrepError, match=f"iowa-dnr: no {HUC}_DraftBLE_Depth_01pct.jp2; give "
                                        f"--download"):
        run(tmp_path, *args, "--screen-huc", HUC)
    assert list((data / "iowa-dnr").iterdir()) == []
    # a server that does not answer range requests, or answers another range
    handler.ranges = False
    with pytest.raises(PrepError, match="does not answer range requests"):
        run(tmp_path, *args, "--download", "--screen-huc", HUC)
    handler.ranges = True
    handler.shift = 3
    with pytest.raises(PrepError, match="asked for bytes [0-9]+-[0-9]+, the answer is 'bytes "):
        run(tmp_path, *args, "--download", "--screen-huc", HUC)
    handler.shift = 0
    # an answer cut short, three times; faults that pass are asked again
    handler.short = True
    with pytest.raises(PrepError, match="failed 3 times at byte [0-9]+: IncompleteRead"):
        run(tmp_path, *args, "--download", "--screen-huc", HUC)
    handler.short = False
    handler.fail = 3
    with pytest.raises(PrepError, match="failed 3 times at byte [0-9]+: HTTP Error 500"):
        run(tmp_path, *args, "--download", "--screen-huc", HUC)
    assert list((data / "iowa-dnr").iterdir()) == []
    handler.fail = 2
    assert run(tmp_path, *args, "--download", "--screen-huc", HUC)["wet"] and handler.fail == 0
    for q in (data / "iowa-dnr").iterdir():
        q.unlink()
    # a member cut short in the zip: the check sum fails and nothing is kept
    raw = bytearray((root / f"depth_{HUC}.zip").read_bytes())
    at = raw.find(f"{HUC}_DraftBLE_Depth_01pct.jp2".encode()) + 200
    raw[at:at + 40] = bytes(40)
    (root / "depth_10170299.zip").write_bytes(bytes(raw))
    (root / f"depth_{HUC}.zip").rename(root / "good.zip")
    (root / "depth_10170299.zip").rename(root / f"depth_{HUC}.zip")
    with pytest.raises(PrepError, match="did not read as a zip with a whole"):
        run(tmp_path, *args, "--download", "--screen-huc", HUC)
    assert list((data / "iowa-dnr").iterdir()) == []
    # a file whose size is not that of its record, and one of another request
    (root / f"depth_{HUC}.zip").unlink()
    (root / "good.zip").rename(root / f"depth_{HUC}.zip")
    run(tmp_path, *args, "--download", "--screen-huc", HUC)
    f = data / "iowa-dnr" / f"{HUC}_DraftBLE_Depth_01pct.jp2"
    whole = f.read_bytes()
    f.write_bytes(whole[:-10])
    with pytest.raises(PrepError, match="bytes, its record says .*run again with --download"):
        run(tmp_path, *args, "--screen-huc", HUC)
    # the same size with other bytes; --download fetches the file again
    f.write_bytes(whole[:-1] + bytes([whole[-1] ^ 1]))
    with pytest.raises(PrepError, match="its checksum .* is not that of its record"):
        run(tmp_path, *args, "--screen-huc", HUC)
    assert run(tmp_path, *args, "--screen-huc", HUC, "--download")["wet"]
    assert f.read_bytes() == whole and not list(f.parent.glob("part.*"))
    rp = f.parent / (f.name + ".request.json")
    rec = json.loads(rp.read_text())
    rp.write_text(json.dumps({k: v for k, v in rec.items() if k != "downloaded"}))
    with pytest.raises(PrepError, match="its record has no day of download"):
        run(tmp_path, *args, "--screen-huc", HUC)
    rp.unlink()
    with pytest.raises(PrepError, match="no record of its download"):
        run(tmp_path, *args, "--screen-huc", HUC)
    assert run(tmp_path, *args, "--screen-huc", HUC, "--download")["wet"] and rp.exists()
    monkeypatch.setattr(sitedata, "DNR_ZIP", url + "/other/depth_{huc}.zip")
    with pytest.raises(PrepError, match="downloaded for another request"):
        run(tmp_path, *args, "--screen-huc", HUC)
    # the reader of the zip: seeks from the start, the place and the end, none before 0
    monkeypatch.setattr(sitedata, "DNR_ZIP", url + "/depth_{huc}.zip")
    src = sitedata._RangeFile(f"{url}/depth_{HUC}.zip")
    zraw = (root / f"depth_{HUC}.zip").read_bytes()
    assert src.size == len(zraw) and src.seek(0) == 0 and src.read(2) == zraw[:2]
    assert src.seek(10) == 10 and src.seek(5, 1) == 15
    assert src.read(4) == zraw[15:19] and src.tell() == 19
    assert src.seek(-6, 2) == len(zraw) - 6 and src.read(100) == zraw[-6:]
    assert src.read(5) == b"" and src.seek(0, 2) == len(zraw) and src.read(1) == b""
    with pytest.raises(ValueError, match="seek before the start"):
        src.seek(-1)
    (root / "empty.zip").write_bytes(b"")
    with pytest.raises(PrepError, match="the server gives no length"):
        sitedata._RangeFile(f"{url}/empty.zip")
    with pytest.raises(PrepError, match="download from http://127.0.0.1:1/x failed"):
        sitedata._RangeFile("http://127.0.0.1:1/x")
    handler.head = 500
    with pytest.raises(PrepError, match=f"^download from {url}/depth_{HUC}.zip failed: HTTP "
                                        f"Error 500"):
        sitedata._RangeFile(f"{url}/depth_{HUC}.zip")


def test_huc_lookup_sends_the_buffered_site_in_degrees(tmp_path, monkeypatch, web):
    root, url, _ = web
    dnr_zip(root, tmp_path)
    monkeypatch.setattr(sitedata, "DNR_ZIP", url + "/depth_{huc}.zip")
    calls = []
    wbd(monkeypatch, calls=calls)
    run(tmp_path, "--screen-source", "iowa-dnr", "--screen-event", "01pct", "--data",
        str(tmp_path / "data"), "--download", "--screen-buffer", "0.5")
    lon0, lat0, lon1, lat1 = (float(v) for v in calls[0].split("geometry=")[1].split("&")[0]
                              .split("%2C"))
    assert 5e-6 < lon1 - lon0 < 2e-5 and 5e-6 < lat1 - lat0 < 2e-5     # 1 m, not a point
    del calls[:]
    run(tmp_path, "--screen-source", "iowa-dnr", "--screen-event", "01pct", "--data",
        str(tmp_path / "data"), "--download", "--screen-buffer", "100")
    from urllib.parse import parse_qs, urlparse
    from pyproj import Transformer
    q = parse_qs(urlparse(calls[0]).query)
    lon0, lat0, lon1, lat1 = (float(v) for v in q["geometry"][0].split(","))
    to = Transformer.from_crs("EPSG:4326", CRS, always_xy=True)
    x0, y0 = to.transform(lon0, lat0)
    x1, y1 = to.transform(lon1, lat1)
    # the box of a circle of 100 m about the site, to the metre (the box is in degrees)
    assert (x0, y0) == pytest.approx((SX + 4 - 100, SY + 4 - 100), abs=6.0)
    assert (x1, y1) == pytest.approx((SX + 4 + 100, SY + 4 + 100), abs=6.0)
    assert q["inSR"] == ["4326"] and q["outFields"] == ["huc8,name"]


# ------------------------------------------------------------------ the options

@pytest.mark.parametrize("extra,msg", [
    (("--rivers", "r.gpkg", "--rivers-source", "geoglows", "--data", "d"),
     "^give --rivers or --rivers-source, not both$"),
    (("--screen-depth", "x.tif", "--screen-source", "iowa-dnr", "--screen-event", "01pct",
      "--data", "d", "--download"), "^give --screen-depth or --screen-source, not both$"),
    (("--rivers-source", "geoglows"), "--rivers-source, --screen-source and --gauges-source need --data"),
    (("--screen-source", "iowa-dnr", "--screen-event", "01pct", "--download"),
     "--rivers-source, --screen-source and --gauges-source need --data"),
    (("--screen-source", "iowa-dnr", "--data", "d", "--download"),
     "--screen-source needs --screen-event, .* one of 10pct, 04pct, 02pct, 01pct, 01plus, "
     "0_2pct"),
    (("--screen-source", "iowa-dnr", "--screen-event", "01pct", "--data", "d"),
     "--screen-source without --download needs --screen-huc"),
    (("--screen-event", "01pct"), "^--screen-event is only for --screen-source$"),
    (("--screen-huc", "10170204"), "^--screen-huc is only for --screen-source$"),
    (("--data", "d"), "^--data is only for --rivers-source, --screen-source or --gauges-source$"),
    (("--download",), "^--download is only for --rivers-source, --screen-source or --gauges-source$"),
    (("--screen-source", "iowa-dnr", "--screen-event", "01pct", "--data", "d", "--screen-huc",
      "1017020"), "--screen-huc must be the 8 digits of a HUC-8 \\(got '1017020'\\)"),
    (("--screen-source", "iowa-dnr", "--screen-event", "01pct", "--data", "d", "--screen-huc",
      "1017020x"), "--screen-huc must be the 8 digits"),
    (("--screen-source", "iowa-dnr", "--screen-event", "01pct", "--data", "d", "--screen-huc",
      "１０１７０２０４"), "--screen-huc must be the 8 digits"),
])
def test_download_option_checks(tmp_path, extra, msg):
    with pytest.raises(PrepError, match=msg):
        run(tmp_path, *extra)


def test_data_must_be_a_directory_and_choices(tmp_path, capsys):
    (tmp_path / "file").write_text("x")
    with pytest.raises(PrepError, match="--data .*file: not a directory"):
        run(tmp_path, "--rivers-source", "geoglows", "--data", str(tmp_path / "file"))
    for bad in (("--rivers-source", "nhd"), ("--screen-source", "fema"),
                ("--screen-event", "50pct")):
        with pytest.raises(SystemExit):
            run(tmp_path, *bad)
        assert "invalid choice" in capsys.readouterr().err
    assert sitedata.DEPTH_SCALE == 0.003048        # hundredths of a foot; not 0.01 * 0.3048
