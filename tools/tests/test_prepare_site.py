"""Tests of tools/prepare_site.py and flume_prep/site.py.

The river networks are synthetic, with crossings of the domain edge known
by construction. Every network is also run with the vertices of each reach
stored in the other order: the flow direction comes from the links.
"""
import json
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pytest
import rasterio
from rasterio.transform import from_origin
from shapely.geometry import LineString, MultiLineString, Polygon, box

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import prepare_site  # noqa: E402
from flume_prep import gauges  # noqa: E402
from flume_prep import site as st  # noqa: E402
from flume_prep.grid import Grid, PrepError  # noqa: E402

CRS = "EPSG:26914"
# the site and the domain of the default options: 100 x 80 cells of 10 m
SX, SY = 720000.0, 4787000.0
X0, X1, Y0, Y1 = 719500.0, 720500.0, 4786600.0, 4787400.0
A, B, C, D, E = 760000001, 760000002, 760000003, 760000004, 760000005


def rivers(path, rows, crs=CRS, file_crs="EPSG:4326", reverse=(), extra=None, ids="LINKNO",
           down="DSLINKNO"):
    """rows: (id, downstream id, [(x, y), ...] running downstream[, order])."""
    geoms = [LineString(r[2][::-1] if r[0] in reverse else r[2])
             if not isinstance(r[2], MultiLineString) else r[2] for r in rows]
    data = {ids: [r[0] for r in rows], down: [r[1] for r in rows],
            "strmOrder": [r[3] if len(r) > 3 else 1 for r in rows]}
    data.update(extra or {})
    gpd.GeoDataFrame(data, geometry=geoms, crs=crs).to_crs(file_crs).to_file(path, driver="GPKG")
    return path


def run(tmp_path, *extra, site=("--site", repr(SX), repr(SY)), margin="400", out="o"):
    argv = ["--crs", CRS, "--cell", "10", "--margin", margin, "--out", str(tmp_path / out),
            *site, *extra]
    lines = []
    res = prepare_site.run(prepare_site.parse(argv), log=lines.append)
    res["log"] = lines
    return res


def kinds(res):
    return [(c.kind, c.reach, c.side) for c in res["crossings"]]


THROUGH = [(A, B, [(718000, 4787050), (719800, 4787050)]),
           (B, C, [(719800, 4787050), (721500, 4786950)]),
           (C, -1, [(721500, 4786950), (723000, 4786950)])]


def test_domain_is_the_site_with_its_margin_on_whole_cells(tmp_path):
    res = run(tmp_path, site=("--site", "720003", "4787004"), margin="395")
    g = res["grid"]
    # 720003 - 395 = 719608 -> 719600; 720003 + 395 = 720398 -> 720400
    assert (g.x0, g.x1, g.y0, g.y1) == (719600.0, 720400.0, 4786600.0, 4787400.0)
    assert (g.nx, g.ny, g.cell) == (80, 80, 10.0)
    assert st.domain(CRS, (10.0, 20.0, 10.0, 20.0), 20.0, 10.0).fields() == \
        Grid(CRS, -10.0, 0.0, 4, 4, 10.0).fields()
    # a footprint: its bounding box, then the margin
    gpd.GeoDataFrame(geometry=[box(SX - 30, SY - 13, SX + 55, SY + 22),
                               box(SX - 63, SY, SX - 50, SY + 5)], crs=CRS).to_crs(
        "EPSG:4326").to_file(tmp_path / "f.gpkg", driver="GPKG")
    g = run(tmp_path, site=("--footprint", str(tmp_path / "f.gpkg")), margin="100")["grid"]
    assert (g.x0, g.x1, g.y0, g.y1) == (SX - 170, SX + 160, SY - 120, SY + 130)
    # a point in degrees lands where pyproj puts it
    from pyproj import Transformer
    lon, lat = Transformer.from_crs(CRS, "EPSG:4326", always_xy=True).transform(SX + 3, SY + 4)
    g = run(tmp_path, site=("--site-lonlat", repr(lon), repr(lat)), margin="395")["grid"]
    assert (g.x0, g.x1, g.y0, g.y1) == (719600.0, 720400.0, 4786600.0, 4787400.0)
    text = (tmp_path / "o" / "site.inputs").read_text()
    assert ("flume.prob_lo = 719600.0 4786600.0\nflume.prob_hi = 720400.0 4787400.0\n"
            "flume.n_cell = 80 80\n") in text and "flume.bc" not in text
    assert not (tmp_path / "o" / "sites.txt").exists()
    assert "--crs EPSG:26914 --lower 719600.0 4786600.0 --cells 80 80 --cell 10.0\n" in \
        (tmp_path / "o" / "commands.txt").read_text()


@pytest.mark.parametrize("reverse", [(), (A,), (B,), (A, B, C)])
def test_river_through_the_domain(tmp_path, reverse):
    """In through xlo on reach A, out through xhi on reach B, whichever way
    the vertices are stored."""
    f = rivers(tmp_path / "r.gpkg", THROUGH, reverse=reverse)
    res = run(tmp_path, "--rivers", str(f), "--outflow-slope", "0.002", margin="500")
    assert kinds(res) == [("inflow", A, "xlo"), ("outflow", B, "xhi")]
    cin, cout = res["crossings"]
    assert (cin.x, cin.y) == pytest.approx((719500.0, 4787050.0), abs=1e-6)
    # B falls 100 m over 1700 m: at x = 720500 it is at 4787050 - 700 / 17
    assert (cout.x, cout.y) == pytest.approx((720500.0, 4787050.0 - 700.0 / 17.0), abs=1e-6)
    assert (cin.name, cout.name) == (f"in_{A}", f"out_{B}")
    # the inflow line: half a cell inside xlo, 5 cells long, centred on the crossing
    assert res["lines"][0] == pytest.approx((719505.0, 4787025.0, 719505.0, 4787075.0), abs=1e-6)
    assert res["segments"] == [("out_xhi", "xhi", None)]
    out = tmp_path / "o"
    deck = (out / "site.inputs").read_text()
    assert ("flume.bc.segments = out_xhi\nflume.bc.out_xhi.side = xhi\n"
            "flume.bc.out_xhi.type = normal_depth\nflume.bc.out_xhi.slope = 0.002\n") in deck
    assert "range" not in deck
    # prepare_gauges.py reads the sites file on this grid
    sites = gauges.read_sites(out / "sites.txt", res["grid"])
    assert [(s["name"], s["site"], s["use"], s["where"][0]) for s in sites] == \
        [(f"in_{A}", f"GEOGLOWS-{A}", "inflow", "line")]
    assert sites[0]["where"][1] == pytest.approx([719505.0, 4787025.0, 719505.0, 4787075.0])
    rec = (out / "site.txt").read_text()
    assert "inflows 1\noutflows 1\n" in rec and f"inflow in_{A} reach {A} side xlo at" in rec
    assert "segment out_xhi side xhi whole slope 0.002\n" in rec
    gj = json.loads((out / "site.geojson").read_text())
    got = {f["properties"]["kind"]: f["geometry"] for f in gj["features"]}
    assert set(got) == {"domain", "site", "inflow", "outflow", "inflow_line"}
    lon, lat = got["inflow"]["coordinates"]
    assert -100 < lon < -95 and 42 < lat < 45          # UTM 14N, in degrees


TRIB = THROUGH + [(D, B, [(720200, 4789000), (720200, 4787800), (719800, 4787050)]),
                  (E, B, [(719900, 4787200), (719800, 4787050)])]


@pytest.mark.parametrize("reverse", [(), (D, E), (B, D)])
def test_tributary_headwater_and_names(tmp_path, reverse):
    """D enters through yhi and joins inside; E rises inside: no inflow."""
    f = rivers(tmp_path / "r.gpkg", TRIB, reverse=reverse)
    res = run(tmp_path, "--rivers", str(f), "--outflow-slope", "0.001", "--outflow-width", "200",
              margin="500")
    assert kinds(res) == [("inflow", A, "xlo"), ("outflow", B, "xhi"), ("inflow", D, "yhi")]
    d = res["crossings"][2]
    # D runs from (720200, 4787800) to (719800, 4787050): at y = 4787500, x = 720200 - 400 * 300 / 750
    assert (d.x, d.y) == pytest.approx((720040.0, 4787500.0), abs=1e-6)
    assert res["lines"][1] == pytest.approx((720015.0, 4787495.0, 720065.0, 4787495.0), abs=1e-6)
    # the outflow, 200 m wide about y = 4787008.82, on cell lines outward
    assert res["segments"] == [(f"out_{B}", "xhi", (4786900.0, 4787110.0))]
    deck = (tmp_path / "o" / "site.inputs").read_text()
    assert f"flume.bc.out_{B}.range = 4786900.0 4787110.0\n" in deck
    names = [s["name"] for s in gauges.read_sites(tmp_path / "o" / "sites.txt", res["grid"])]
    assert names == [f"in_{A}", f"in_{D}"]


def test_river_that_ends_inside_needs_no_slope(tmp_path):
    f = rivers(tmp_path / "r.gpkg", [(A, B, [(718000, 4787050), (719800, 4787050)]),
                                     (B, -1, [(719800, 4787050), (720100, 4787000)])])
    res = run(tmp_path, "--rivers", str(f), margin="500")
    assert kinds(res) == [("inflow", A, "xlo")] and res["segments"] == []
    assert "flume.bc" not in (tmp_path / "o" / "site.inputs").read_text()


def test_bend_that_leaves_and_comes_back(tmp_path):
    """B leaves through yhi and comes back: two outflows and two inflows,
    named in the order of the flow, with a note."""
    rows = [(A, B, [(718000, 4787300), (719800, 4787300)]),
            (B, -1, [(719800, 4787300), (719900, 4787700), (720100, 4787700),
                     (720200, 4787300), (721000, 4787300)])]
    for rev in ((), (B,)):
        f = rivers(tmp_path / "r.gpkg", rows, reverse=rev)
        res = run(tmp_path, "--rivers", str(f), "--outflow-slope", "0.001", "--outflow-width", "40",
                  margin="500")
        assert kinds(res) == [("inflow", A, "xlo"), ("outflow", B, "yhi"), ("inflow", B, "yhi"),
                              ("outflow", B, "xhi")]
        assert [c.name for c in res["crossings"]] == [f"in_{A}", f"out_{B}", f"in_{B}",
                                                      f"out_{B}_2"]
        up, back = res["crossings"][1], res["crossings"][2]
        assert (up.x, back.x) == pytest.approx((719850.0, 720150.0), abs=1e-6)
        assert "note reach 760000002 leaves the domain and comes back: a larger --margin" in \
            (tmp_path / "o" / "site.txt").read_text()


def test_junction_on_the_edge(tmp_path):
    # A ends on xlo from outside, B goes on inside: the inflow is B's
    f = rivers(tmp_path / "r.gpkg", [(A, B, [(718000, 4787050), (X0, 4787050)]),
                                     (B, -1, [(X0, 4787050), (720000, 4787050)])])
    assert kinds(run(tmp_path, "--rivers", str(f), margin="500")) == [("inflow", B, "xlo")]
    # B ends on xhi from inside, C goes on outside: the outflow is B's
    f = rivers(tmp_path / "r.gpkg", [(B, C, [(720000, 4787050), (X1, 4787050)]),
                                     (C, -1, [(X1, 4787050), (722000, 4787050)])])
    res = run(tmp_path, "--rivers", str(f), "--outflow-slope", "0.001", margin="500")
    assert kinds(res) == [("outflow", B, "xhi")]
    # both inside, meeting on the edge: no crossing
    f = rivers(tmp_path / "r.gpkg", [(B, C, [(720000, 4787050), (X1, 4787100)]),
                                     (C, -1, [(X1, 4787100), (720100, 4787200)])])
    res = run(tmp_path, "--rivers", str(f), margin="500")
    assert kinds(res) == []
    assert "note no river crosses the domain edge\n" in (tmp_path / "o" / "site.txt").read_text()
    # a reach that only touches the edge from outside is no crossing
    f = rivers(tmp_path / "r.gpkg", [(A, B, [(719000, 4787000), (X0, 4787050)]),
                                     (B, -1, [(X0, 4787050), (719000, 4787100)])])
    assert kinds(run(tmp_path, "--rivers", str(f), margin="500")) == []


def test_flow_direction_that_cannot_be_told(tmp_path):
    # alone in the file and crossing the edge
    f = rivers(tmp_path / "r.gpkg", [(A, -1, [(718000, 4787050), (720000, 4787050)])])
    with pytest.raises(PrepError, match=f"reach {A} crosses the domain edge but the file holds "
                                        f"neither"):
        run(tmp_path, "--rivers", str(f), margin="500")
    # alone and all inside: nothing to tell
    f = rivers(tmp_path / "r.gpkg", [(A, -1, [(719900, 4787050), (720000, 4787050)])])
    assert kinds(run(tmp_path, "--rivers", str(f), margin="500")) == []
    # a gap of 5 m to the downstream reach, with --snap 1 and then 10
    rows = [(A, B, [(718000, 4787050), (719800, 4787050)]),
            (B, -1, [(719805, 4787050), (720000, 4787050)])]
    f = rivers(tmp_path / "r.gpkg", rows)
    with pytest.raises(PrepError, match=f"reach {A} does not touch its downstream reach {B} "
                                        r"\(nearest end 5 m away, --snap 1\)"):
        run(tmp_path, "--rivers", str(f), margin="500")
    assert kinds(run(tmp_path, "--rivers", str(f), "--snap", "10", margin="500")) == \
        [("inflow", A, "xlo")]
    # both ends on the downstream reach
    f = rivers(tmp_path / "r.gpkg", [(A, B, [(719800, 4787050), (719000, 4787500),
                                             (719900, 4787050)]),
                                     (B, -1, [(719800, 4787050), (720000, 4787050)])])
    with pytest.raises(PrepError, match=f"both ends of reach {A} touch its downstream reach"):
        run(tmp_path, "--rivers", str(f), "--snap", "150", margin="500")
    # the downstream reach is not in the file: the direction comes from upstream
    f = rivers(tmp_path / "r.gpkg", [(A, B, [(718000, 4787050), (719000, 4787050)]),
                                     (B, C, [(719000, 4787050), (722000, 4787050)])],
               reverse=(B,))
    res = run(tmp_path, "--rivers", str(f), "--outflow-slope", "0.001", margin="500")
    assert kinds(res) == [("inflow", B, "xlo"), ("outflow", B, "xhi")]


def test_outflow_segments_and_inflows_apart(tmp_path):
    # two rivers leave through xhi 150 m apart: 200 m segments join, 100 m ones do not
    rows = [(A, C, [(720000, 4787100), (721000, 4787100)]),
            (B, C, [(720000, 4786950), (721000, 4786950)]),
            (C, -1, [(721000, 4787100), (721000, 4786950), (722000, 4786950)])]
    f = rivers(tmp_path / "r.gpkg", rows)
    # A and B rise inside and both drain into C, which is outside
    res = run(tmp_path, "--rivers", str(f), "--outflow-slope", "0.001", "--outflow-width", "200",
              margin="500")
    assert kinds(res) == [("outflow", A, "xhi"), ("outflow", B, "xhi")]
    assert res["segments"] == [(f"out_{B}", "xhi", (4786850.0, 4787200.0))]
    res = run(tmp_path, "--rivers", str(f), "--outflow-slope", "0.001", "--outflow-width", "100",
              margin="500")
    assert res["segments"] == [(f"out_{B}", "xhi", (4786900.0, 4787000.0)),
                               (f"out_{A}", "xhi", (4787050.0, 4787150.0))]
    deck = (tmp_path / "o" / "site.inputs").read_text()
    assert f"flume.bc.segments = out_{B} out_{A}\n" in deck
    # a segment near the end of its side is cut there
    g = Grid(CRS, 0.0, 0.0, 10, 10, 10.0)
    c = st.Crossing("outflow", A, 100.0, 95.0, "xhi", 95.0, name="o")
    assert st.outflow_segments(g, [c], 40.0) == [("o", "xhi", (70.0, 100.0))]
    # in and out through the same side: the whole side cannot be outflow
    rows = [(A, B, [(719000, 4787200), (719800, 4787200)]),
            (B, C, [(719800, 4787200), (719800, 4786900), (719000, 4786900)]),
            (C, -1, [(719000, 4786900), (718000, 4786900)])]
    f = rivers(tmp_path / "u.gpkg", rows)
    with pytest.raises(PrepError, match=f"inflow in_{A} enters through side xlo, which is all "
                                        f"outflow"):
        run(tmp_path, "--rivers", str(f), "--outflow-slope", "0.001", margin="500")
    res = run(tmp_path, "--rivers", str(f), "--outflow-slope", "0.001", "--outflow-width", "100",
              margin="500")
    assert kinds(res) == [("inflow", A, "xlo"), ("outflow", B, "xlo")]
    with pytest.raises(PrepError, match=f"inflow in_{A} .* overlaps outflow segment out_{B}"):
        run(tmp_path, "--rivers", str(f), "--outflow-slope", "0.001", "--outflow-width", "560",
            margin="500")
    with pytest.raises(PrepError, match=r"1 river crossing\(s\) leave the domain \(reach "
                                        f"{B} first\\): give --outflow-slope"):
        run(tmp_path, "--rivers", str(f), margin="500")


def test_inflow_line_at_a_corner(tmp_path):
    g = Grid(CRS, 0.0, 0.0, 10, 10, 10.0)
    c = st.Crossing("inflow", A, 0.0, 30.0, "xlo", 30.0, name="in")
    assert st.inflow_line(g, c, 20.0) == (5.0, 20.0, 5.0, 40.0)
    # cut at half a cell from the corner
    assert st.inflow_line(g, c, 80.0) == (5.0, 5.0, 5.0, 70.0)
    for side, want in (("xhi", (95.0, 20.0, 95.0, 40.0)), ("ylo", (20.0, 5.0, 40.0, 5.0)),
                       ("yhi", (20.0, 95.0, 40.0, 95.0))):
        c = st.Crossing("inflow", A, 0.0, 0.0, side, 30.0, name="in")
        assert st.inflow_line(g, c, 20.0) == want
    c = st.Crossing("inflow", A, 0.0, 3.0, "xlo", 3.0, name="in")
    with pytest.raises(PrepError, match="inflow in: the crossing .* within a cell of a corner"):
        st.inflow_line(g, c, 10.0)
    assert st.side_of(g, 99.0, 50.0) == ("xhi", 50.0)
    assert st.side_of(g, 50.0, 2.0) == ("ylo", 50.0)


def test_min_order_and_fields(tmp_path):
    rows = [(A, B, [(718000, 4787050), (719800, 4787050)], 3),
            (B, C, [(719800, 4787050), (721500, 4786950)], 3),
            (C, -1, [(721500, 4786950), (723000, 4786950)], 3),
            (D, B, [(720200, 4789000), (719800, 4787050)], 1)]
    f = rivers(tmp_path / "r.gpkg", rows)
    res = run(tmp_path, "--rivers", str(f), "--outflow-slope", "0.001", "--outflow-width", "100",
              "--min-order", "2", margin="500")
    assert kinds(res) == [("inflow", A, "xlo"), ("outflow", B, "xhi")]
    assert "min_order 2\n" in (tmp_path / "o" / "site.txt").read_text()
    res = run(tmp_path, "--rivers", str(f), "--outflow-slope", "0.001", "--outflow-width", "100",
              "--min-order", "3", margin="500")                # a reach of the order itself stays
    assert kinds(res) == [("inflow", A, "xlo"), ("outflow", B, "xhi")]
    with pytest.raises(PrepError, match="no reach of order 4 or above"):
        run(tmp_path, "--rivers", str(f), "--min-order", "4", margin="500")
    f = rivers(tmp_path / "n.gpkg", THROUGH, ids="COMID", down="NextDown")
    with pytest.raises(PrepError, match=r"no column 'LINKNO' \(--id-field\); it has COMID"):
        run(tmp_path, "--rivers", str(f), margin="500")
    res = run(tmp_path, "--rivers", str(f), "--id-field", "COMID", "--down-field", "NextDown",
              "--outflow-slope", "0.001", margin="500")
    assert kinds(res) == [("inflow", A, "xlo"), ("outflow", B, "xhi")]


def test_rivers_file_checks(tmp_path):
    def bad(rows, msg, **kw):
        f = rivers(tmp_path / "b.gpkg", rows, **kw)
        with pytest.raises(PrepError, match=msg):
            run(tmp_path, "--rivers", str(f), margin="500")
    bad([(12345, -1, [(719000, 4787000), (720000, 4787000)])], "feature 1: .*9-digit river id")
    bad([(A, B, [(719000, 4787000), (720000, 4787000)]),
         (A, -1, [(720000, 4787000), (720100, 4787000)])], f"feature 2: reach {A} is in the file "
                                                           f"twice")
    bad([(A, -1, MultiLineString([[(719000, 4787000), (719100, 4787000)],
                                  [(719300, 4787000), (720000, 4787000)]]))],
        f"reach {A} is not one line")
    bad(THROUGH, "DSLINKNO 'x' must be whole numbers", extra={"DSLINKNO": ["x", "y", "z"]})
    # two parts that join are one line
    f = rivers(tmp_path / "m.gpkg",
               [(A, B, MultiLineString([[(718000, 4787050), (719000, 4787050)],
                                        [(719000, 4787050), (719800, 4787050)]])),
                (B, -1, [(719800, 4787050), (720000, 4787050)])])
    assert kinds(run(tmp_path, "--rivers", str(f), margin="500")) == [("inflow", A, "xlo")]
    (tmp_path / "junk.gpkg").write_text("not a file")
    with pytest.raises(PrepError, match="--rivers .*junk.gpkg: "):
        run(tmp_path, "--rivers", str(tmp_path / "junk.gpkg"), margin="500")


def depth_raster(path, depth, crs=CRS, cell=10.0, nodata=-9999.0, x0=X0, y1=4787500.0):
    with rasterio.open(path, "w", driver="GTiff", width=depth.shape[1], height=depth.shape[0],
                       count=1, dtype="float32", crs=crs, nodata=nodata,
                       transform=from_origin(x0, y1, cell, cell)) as d:
        d.write(depth.astype(np.float32), 1)
    return path


def test_screen_wet_dry_and_stale_files(tmp_path):
    out = tmp_path / "o"
    at = ("--site", repr(SX + 4.0), repr(SY + 4.0))    # inside the cell, off its lines
    f = rivers(tmp_path / "r.gpkg", THROUGH)
    d = np.zeros((100, 100))
    d[49, 50] = 0.4                                   # the site's cell: x 720000-720010, y 4787000-4787010
    wet = depth_raster(tmp_path / "wet.tif", d)
    res = run(tmp_path, "--rivers", str(f), "--outflow-slope", "0.001", "--screen-depth", str(wet),
              site=at, margin="500")
    assert res["wet"] and (out / "sites.txt").exists()
    rec = (out / "site.txt").read_text()
    assert "screen wet\n" in rec and "screen_cells 1\n" in rec
    assert f"screen_largest_depth {float(np.float32(0.4))!r}\n" in rec
    # the depth two cells away does not count without a buffer, and does with one
    d2 = np.zeros((100, 100))
    d2[49, 52] = 0.4                                  # 16 m east of the site at its nearest
    near = depth_raster(tmp_path / "near.tif", d2)
    res = run(tmp_path, "--rivers", str(f), "--outflow-slope", "0.001", "--screen-depth",
              str(near), site=at, margin="500")
    assert not res["wet"] and res["crossings"] == []
    assert sorted(p.name for p in out.iterdir()) == ["site.txt"]     # the wet run's files are gone
    rec = (out / "site.txt").read_text()
    assert "screen dry\n" in rec and "screen_largest_depth 0.0\n" in rec and "x0 719500.0" in rec
    assert "the site is dry" in res["log"][0]
    assert run(tmp_path, "--screen-depth", str(near), "--screen-buffer", "16.1", site=at, margin="500")["wet"]
    assert not run(tmp_path, "--screen-depth", str(near), "--screen-buffer", "15.9",
                   site=at, margin="500")["wet"]
    # a threshold, and a raster in feet
    assert not run(tmp_path, "--screen-depth", str(wet), "--screen-min-depth", "0.5",
                   site=at, margin="500")["wet"]
    assert run(tmp_path, "--screen-depth", str(wet), "--screen-min-depth", "0.5",
               "--screen-depth-scale", "1.3", site=at, margin="500")["wet"]
    assert not run(tmp_path, "--screen-depth", str(wet), "--screen-min-depth", "0.5",
                   "--screen-depth-scale", "1.2", site=at, margin="500")["wet"]
    # no-data at the site is no flood
    d3 = np.full((100, 100), -9999.0)
    res = run(tmp_path, "--screen-depth", str(depth_raster(tmp_path / "nodata.tif", d3)), site=at, margin="500")
    assert not res["wet"] and "screen_largest_depth none\n" in (out / "site.txt").read_text()
    # a footprint: every cell it touches
    gpd.GeoDataFrame(geometry=[box(SX - 5, SY + 1, SX + 21, SY + 6)], crs=CRS).to_file(
        tmp_path / "f.gpkg", driver="GPKG")
    res = run(tmp_path, "--screen-depth", str(near), site=("--footprint", str(tmp_path / "f.gpkg")),
              margin="500")
    assert res["wet"]


def test_screen_raster_in_degrees_and_outside(tmp_path):
    """A depth raster on EPSG:4326, wet at the site only."""
    from pyproj import Transformer
    lon, lat = Transformer.from_crs(CRS, "EPSG:4326", always_xy=True).transform(SX, SY)
    step = 1e-4
    d = np.zeros((200, 200))
    d[100, 100] = 2.0                                 # the cell from (lon, lat - step) to (lon + step, lat)
    f = depth_raster(tmp_path / "ll.tif", d, crs="EPSG:4326", cell=step, x0=lon - 100 * step,
                     y1=lat + 100 * step)
    site = ("--site", repr(SX + 2.0), repr(SY - 2.0))
    assert run(tmp_path, "--screen-depth", str(f), site=site, margin="500")["wet"]
    assert not run(tmp_path, "--screen-depth", str(f), margin="500",
                   site=("--site", repr(SX + 30.0), repr(SY - 2.0)))["wet"]
    with pytest.raises(PrepError, match="the site with its buffer is not all inside the raster"):
        run(tmp_path, "--screen-depth", str(f), site=("--site", repr(SX + 5000.0), repr(SY)),
            margin="500")
    with pytest.raises(PrepError, match="--screen-depth .*none.tif: "):
        run(tmp_path, "--screen-depth", str(tmp_path / "none.tif"), margin="500")


def test_option_checks(tmp_path):
    f = rivers(tmp_path / "r.gpkg", THROUGH)

    def bad(msg, *extra, **kw):
        with pytest.raises(PrepError, match=msg):
            run(tmp_path, *extra, **kw)
    bad("give exactly one of --site, --site-lonlat and --footprint", site=())
    bad("give exactly one of --site", "--site-lonlat", "-96", "43")
    bad("--site-lonlat must be a longitude from -180 to 180", site=("--site-lonlat", "43", "-96"))
    bad("--site must be two finite numbers", site=("--site", "nan", "1"))
    bad(r"--margin must be at least two cells \(20 m; got 19.0\)", margin="19")
    bad("--margin must be finite and greater than 0", margin="inf")
    bad("--snap is only for --rivers or", "--snap", "1")
    bad("--outflow-slope is only for --rivers or", "--outflow-slope", "0.1")
    bad("--screen-buffer is only for --screen-depth or", "--screen-buffer", "1")
    bad("--snap must be finite and at least 0", "--rivers", str(f), "--snap", "-1")
    bad("--min-order must be at least 1", "--rivers", str(f), "--min-order", "0")
    bad(r"--inflow-width must be at least one cell \(10 m", "--rivers", str(f),
        "--inflow-width", "9")
    for v in ("0", "1.5", "nan"):
        bad("--outflow-slope must be above 0 and at most 1", "--rivers", str(f),
            "--outflow-slope", v)
    bad(r"--outflow-width must be at least two cells \(20 m", "--rivers", str(f),
        "--outflow-width", "19")
    bad("--screen-depth-scale must be finite and greater than 0", "--screen-depth", "x.tif",
        "--screen-depth-scale", "0")
    bad("--screen-min-depth must be finite and at least 0", "--screen-depth", "x.tif",
        "--screen-min-depth", "-1")
    (tmp_path / "file").write_text("x")
    bad("--out .*file: not a directory", out="file")
    with pytest.raises(PrepError, match="--crs: 'EPSG:4326' is not a projected"):
        prepare_site.run(prepare_site.parse(["--crs", "EPSG:4326", "--cell", "10", "--margin",
                                             "100", "--out", str(tmp_path / "o"), "--site", "1",
                                             "2"]))
    with pytest.raises(SystemExit) as e:
        prepare_site.main(["--crs", CRS, "--cell", "0", "--margin", "100", "--out",
                           str(tmp_path / "o"), "--site", "1", "2"])
    assert str(e.value) == "prepare_site.py: --cell must be finite and greater than 0 (got 0.0)"
    # a slope at its upper bound is allowed
    res = run(tmp_path, "--rivers", str(f), "--outflow-slope", "1", margin="500")
    assert "slope = 1.0\n" in (tmp_path / "o" / "site.inputs").read_text() and res["wet"]


def test_footprint_checks(tmp_path):
    gpd.GeoDataFrame(geometry=[Polygon()], crs=CRS).to_file(tmp_path / "e.gpkg", driver="GPKG")
    with pytest.raises(PrepError, match="--footprint .*e.gpkg: no feature with a geometry"):
        run(tmp_path, site=("--footprint", str(tmp_path / "e.gpkg")))
    with pytest.raises(PrepError, match="--footprint .*none.gpkg: "):
        run(tmp_path, site=("--footprint", str(tmp_path / "none.gpkg")))


# ---- the network on a small grid: the domain is 0..200 in x and y, cells of 5 m

G = Grid(CRS, 0.0, 0.0, 40, 40, 5.0)


def cross(rows, snap=1.0, min_order=None):
    """rows: (id, downstream id, [(x, y), ...] running downstream[, order])."""
    reaches = [st.Reach(r[0], r[1], LineString(r[2]), r[3] if len(r) > 3 else None)
               for r in rows]
    found, notes = st.crossings(G, reaches, snap, min_order)
    return [(c.name, c.side, round(c.x, 6), round(c.y, 6)) for c in found], notes


def test_junctions_on_the_edge_with_several_reaches():
    # two reaches meet on xhi from inside and the reach below runs on inside: no crossing there
    got, notes = cross([(1, 3, [(100, 100), (200, 100)]), (2, 3, [(100, 150), (200, 100)]),
                        (3, 4, [(200, 100), (150, 50), (150, -50)]), (4, -1, [(150, -50), (150, -90)])])
    assert got == [("out_3", "ylo", 150.0, 0.0)] and notes == []
    # one comes from inside and one from outside: the inflow is the outside reach's own
    got, notes = cross([(1, 3, [(100, 100), (200, 100)]), (2, 3, [(300, 100), (200, 100)]),
                        (3, -1, [(200, 100), (150, 50), (150, 20)])])
    assert got == [("in_2", "xhi", 200.0, 100.0)]
    assert notes == ["reach 2 joins reach 3 on the domain edge from outside: its inflow carries "
                     "the id of reach 2"]
    # both from inside and the reach below runs outside: one outflow, not two
    got, notes = cross([(1, 3, [(100, 100), (200, 100)]), (2, 3, [(100, 150), (200, 100)]),
                        (3, -1, [(200, 100), (300, 100)])])
    assert got == [("out_1", "xhi", 200.0, 100.0)] and notes == []
    # the inflow at a junction comes before the reach's own crossings further down
    got, _ = cross([(1, 2, [(-50, 100), (0, 100)]), (2, 3, [(0, 100), (100, 250)]),
                    (3, -1, [(100, 250), (100, 300)])])
    assert [g[0] for g in got] == ["in_2", "out_2"]
    # the ends of a network cut at the domain edge: notes, no crossing
    got, notes = cross([(1, 2, [(0, 100), (100, 100)]), (2, 9, [(100, 100), (200, 100)])])
    assert got == []
    assert notes == ["reach 1 starts on the domain edge and no reach drains into it: no inflow "
                     "there", "reach 2 ends on the domain edge and its downstream reach is not "
                              "in the file: no outflow there"]


def test_leaving_and_coming_back_near_a_junction_is_two_crossings():
    """A reach ends 0.4 m outside and the next comes back in: both crossings
    are real, whatever --snap is."""
    rows = [(1, 2, [(100, 100), (200.4, 100)]), (2, -1, [(200.4, 100), (200.4, 120), (150, 150)])]
    for snap in (0.0, 1.0, 20.0):
        got, notes = cross(rows, snap=snap)
        assert [g[0] for g in got] == ["out_1", "in_2"]
        assert got[0][2:] == (200.0, 100.0) and got[1][1] == "xhi"
    # the gap between two reaches holds the edge: stop
    rows = [(1, 2, [(100, 100), (199.8, 100)]), (2, -1, [(200.3, 100), (300, 100)])]
    with pytest.raises(PrepError, match="reach 1 ends inside the domain and its downstream reach "
                                        "2 starts outside: the gap"):
        cross(rows)
    rows = [(1, 2, [(300, 100), (200.3, 100)]), (2, -1, [(199.8, 100), (100, 100)])]
    with pytest.raises(PrepError, match="reach 2 starts inside the domain and reach 1, which "
                                        "drains into it, ends outside: the gap"):
        cross(rows)


def test_reach_that_enters_through_its_neighbour_then_leaves_and_returns():
    """One outflow and one inflow of the same reach still get the note."""
    got, notes = cross([(1, 2, [(-50, 100), (50, 100)]),
                        (2, -1, [(50, 100), (50, 250), (100, 250), (100, 100)])])
    assert [g[0] for g in got] == ["in_1", "out_2", "in_2"]
    assert notes == ["reach 2 leaves the domain and comes back: a larger --margin may hold "
                     "its bend"]
    # a reach that passes straight through has an inflow and an outflow and no note
    got, notes = cross([(1, 2, [(-50, 100), (250, 100)]), (2, -1, [(250, 100), (300, 100)])])
    assert [g[0] for g in got] == ["in_1", "out_1"] and notes == []


def test_faults_in_the_links():
    # a reach that crosses itself inside the domain
    rows = [(1, 2, [(-50, 100), (100, 100), (100, 150), (50, 150), (50, 50), (300, 50)]),
            (2, -1, [(300, 50), (400, 50)])]
    with pytest.raises(PrepError, match="reach 1 crosses itself"):
        cross(rows)
    # a reach linked to itself is a reach without a downstream reach
    got, _ = cross([(1, 2, [(-50, 100), (100, 100)]), (2, 2, [(100, 100), (150, 100)])])
    assert [g[0] for g in got] == ["in_1"]
    with pytest.raises(PrepError, match="reach 1 crosses the domain edge but the file holds "
                                        "neither"):
        cross([(1, 1, [(-50, 100), (100, 100)])])
    # links that come back
    with pytest.raises(PrepError, match="the downstream links from reach 1 come back to reach 1"):
        cross([(1, 2, [(-50, 100), (100, 100)]), (2, 1, [(100, 100), (300, 100)])])
    # a fault far from the domain does not stop the run: reaches 8 and 9 do not touch
    got, _ = cross([(1, 2, [(-50, 100), (100, 100)]), (2, -1, [(100, 100), (150, 100)]),
                    (8, 9, [(5000, 0), (5100, 0)]), (9, -1, [(5200, 0), (5300, 0)])])
    assert [g[0] for g in got] == ["in_1"]
    with pytest.raises(PrepError, match="reach 8 does not touch its downstream reach 9"):
        reaches = [st.Reach(8, 9, LineString([(5000, 0), (5100, 0)])),
                   st.Reach(9, -1, LineString([(5200, 0), (5300, 0)]))]
        by_id, ups = st._links(reaches)
        st._orient(reaches[0], by_id, ups, 1.0)
    # a reach shorter than --snap: the nearer end is the downstream one
    got, _ = cross([(1, 2, [(-50, 100), (99.5, 100)]), (2, 3, [(99.5, 100), (100, 100)]),
                    (3, -1, [(100, 100), (150, 100)])])
    assert [g[0] for g in got] == ["in_1"]
    # a small tributary left out by --min-order still tells the direction of the main stem
    rows = [(1, 9, [(250, 100), (-50, 100)][::-1], 3), (5, 1, [(-50, 150), (-50, 100)], 1)]
    got, _ = cross(rows, min_order=2)
    assert [g[0] for g in got] == ["in_1", "out_1"]


def test_domain_round_off_and_small_cells():
    # a site on a cell line with the margin a multiple of the cell: no cell more
    for cell in (0.1, 0.2, 0.3, 0.7, 2.5):
        for k in (31791761, 7199003, 47869000):
            x = k * cell
            g = st.domain(CRS, (x, x, x, x), 221 * cell, cell)
            assert (g.nx, g.ny) == (442, 442), (cell, k)
            assert g.x0 == pytest.approx(x - 221 * cell, abs=1e-7)
    # off the line by a millimetre: a cell more on each side
    g = st.domain(CRS, (1000.001, 1000.001, 1000.001, 1000.001), 20.0, 10.0)
    assert (g.x0, g.x1, g.nx) == (980.0, 1030.0, 5)
    # an inflow line of one cell fits whatever the cell
    for cell in (0.1, 0.7):
        g = Grid(CRS, 719900.0, 4786900.0, 2000, 2000, cell)
        for along in (4786905.0, 4786913.37, 4786930.0):
            c = st.Crossing("inflow", A, g.x0, along, "xlo", along, name="in")
            ln = st.inflow_line(g, c, cell)
            assert ln[3] - ln[1] == pytest.approx(cell, abs=1e-8)


def test_outflow_at_a_corner_and_inflow_beside_it():
    g = Grid(CRS, 0.0, 0.0, 10, 10, 10.0)
    # an outflow at the very end of its side: two cells, not one
    for along, want in ((0.0, (0.0, 20.0)), (100.0, (80.0, 100.0))):
        c = st.Crossing("outflow", A, 100.0, along, "xhi", along, name="o")
        assert st.outflow_segments(g, [c], 20.0) == [("o", "xhi", want)]
    # an inflow line in the corner cell of a side that is all outflow
    cin = st.Crossing("inflow", A, 0.0, 12.0, "xlo", 12.0, name="in")
    ln = st.inflow_line(g, cin, 20.0)
    assert ln == (5.0, 5.0, 5.0, 22.0)
    with pytest.raises(PrepError, match="inflow in on side xlo reaches the corner cells of "
                                        "outflow segment out_ylo on side ylo"):
        st.check_apart(g, [cin], [ln], [("out_ylo", "ylo", None)])
    with pytest.raises(PrepError, match="corner cells of outflow segment s on side ylo"):
        st.check_apart(g, [cin], [ln], [("s", "ylo", (0.0, 30.0))])
    st.check_apart(g, [cin], [ln], [("s", "ylo", (10.0, 30.0))])     # not the corner cell
    st.check_apart(g, [cin], [ln], [("out_yhi", "yhi", None)])        # the far corner
    st.check_apart(g, [cin], [ln], [("out_xhi", "xhi", None)])        # the side across
    far = st.Crossing("inflow", A, 0.0, 30.0, "xlo", 30.0, name="in")
    st.check_apart(g, [far], [st.inflow_line(g, far, 20.0)], [("out_ylo", "ylo", None)])
    top = st.Crossing("inflow", A, 100.0, 88.0, "xhi", 88.0, name="in")
    lt = st.inflow_line(g, top, 20.0)
    with pytest.raises(PrepError, match="corner cells of outflow segment s on side yhi"):
        st.check_apart(g, [top], [lt], [("s", "yhi", (70.0, 100.0))])
    st.check_apart(g, [top], [lt], [("s", "yhi", (0.0, 90.0))])
    high = st.Crossing("inflow", A, 0.0, 88.0, "xlo", 88.0, name="in")
    st.check_apart(g, [high], [st.inflow_line(g, high, 20.0)], [("out_xhi", "xhi", None)])


def test_rivers_fields_and_numbers(tmp_path):
    def bad(msg, *opts, **kw):
        f = rivers(tmp_path / "b.gpkg", THROUGH, **kw)
        with pytest.raises(PrepError, match=msg):
            run(tmp_path, "--rivers", str(f), *opts, margin="500")
    bad("DSLINKNO 'inf' must be whole numbers", extra={"DSLINKNO": [float("inf"), 1.0, 2.0]})
    bad("LINKNO '760000001.5' and DSLINKNO", extra={"LINKNO": [A + 0.5, float(B), float(C)]})
    bad("strmOrder '2.7' is not a whole number", "--min-order", "2",
        extra={"strmOrder": [2.7, 3.0, 3.0]})
    bad("strmOrder 'inf' is not a whole number", "--min-order", "2",
        extra={"strmOrder": [float("inf"), 3.0, 3.0]})
    bad("--order-field is only for --min-order", "--order-field", "strmOrder")
    # ids as floats, and columns whose names are not Python names
    f = rivers(tmp_path / "f.gpkg", THROUGH, ids="LINK NO", down="class",
               extra={"LINK NO": [float(A), float(B), float(C)], "my order": [2, 2, 2]})
    res = run(tmp_path, "--rivers", str(f), "--id-field", "LINK NO", "--down-field", "class",
              "--order-field", "my order", "--min-order", "2", "--outflow-slope", "0.001",
              margin="500")
    assert kinds(res) == [("inflow", A, "xlo"), ("outflow", B, "xhi")]
    rec = (tmp_path / "o" / "site.txt").read_text()
    assert ("id_field LINK NO\ndown_field class\norder_field my order\nmin_order 2\nsnap 1.0\n"
            "inflow_width 50.0\noutflow_width none\noutflow_slope 0.001\n") in rec
    # a file without a coordinate system
    gpd.GeoDataFrame({"LINKNO": [A], "DSLINKNO": [-1]},
                     geometry=[LineString([(0, 0), (1, 1)])]).to_file(tmp_path / "n.shp")
    with pytest.raises(PrepError, match="--rivers .*n.shp: the file has no coordinate system"):
        run(tmp_path, "--rivers", str(tmp_path / "n.shp"), margin="500")
    with pytest.raises(PrepError, match="--footprint .*n.shp: the file has no coordinate"):
        run(tmp_path, site=("--footprint", str(tmp_path / "n.shp")))


def test_a_run_that_stops_leaves_no_earlier_layout(tmp_path):
    out = tmp_path / "o"
    f = rivers(tmp_path / "r.gpkg", THROUGH)
    run(tmp_path, "--rivers", str(f), "--outflow-slope", "0.002", margin="500")
    assert sorted(p.name for p in out.iterdir()) == sorted(prepare_site.FILES)
    (out / "mine.txt").write_text("kept")
    with pytest.raises(PrepError, match="give --outflow-slope"):
        run(tmp_path, "--rivers", str(f), margin="500")
    assert sorted(p.name for p in out.iterdir()) == ["mine.txt"]
    # a file that cannot be written: the .part files go and the error names --out
    run(tmp_path, "--rivers", str(f), "--outflow-slope", "0.002", margin="500")
    (out / "sites.txt").unlink()
    (out / "sites.txt").mkdir()
    with pytest.raises(PrepError, match="--out .*o: "):
        run(tmp_path, "--rivers", str(f), "--outflow-slope", "0.002", margin="500")
    assert sorted(p.name for p in out.iterdir()) == ["mine.txt", "sites.txt"]
    # the record is the last file renamed
    assert prepare_site.FILES[-1] == "site.txt"


def test_walls_notes_and_the_grid_options_line(tmp_path, monkeypatch):
    import shlex
    f = rivers(tmp_path / "r.gpkg", [(A, B, [(718000, 4787050), (719800, 4787050)]),
                                     (B, -1, [(719800, 4787050), (720100, 4787000)])])
    res = run(tmp_path, "--rivers", str(f), margin="500")
    out = tmp_path / "o"
    assert ("note 1 river(s) enter and none leaves: every side is a wall, so the water stays in "
            "the domain\n") in (out / "site.txt").read_text()
    assert "# no outflow segment: every side is a wall\n" in (out / "site.inputs").read_text()
    assert "719500" in res["log"][0] and "4786500" in res["log"][0] and "e+" not in res["log"][0]
    f = rivers(tmp_path / "t.gpkg", THROUGH)
    run(tmp_path, "--rivers", str(f), "--outflow-slope", "0.002", margin="500")
    assert "normal_depth needs Manning friction above 0" in (out / "site.inputs").read_text()
    # a coordinate system with spaces comes back whole from commands.txt
    proj = "+proj=utm +zone=14 +datum=NAD83 +units=m +no_defs"
    lines = []
    prepare_site.run(prepare_site.parse(["--crs", proj, "--cell", "10", "--margin", "400",
                                         "--out", str(out), "--site", repr(SX), repr(SY)]),
                     log=lines.append)
    line = [s for s in (out / "commands.txt").read_text().splitlines() if s[:5] == "--crs"][0]
    assert shlex.split(line) == ["--crs", proj, "--lower", "719600.0", "4786600.0", "--cells",
                                 "80", "80", "--cell", "10.0"]
    # the footprint is recorded with its whole path
    gpd.GeoDataFrame(geometry=[box(SX, SY, SX + 5, SY + 5)], crs=CRS).to_file(
        tmp_path / "f.gpkg", driver="GPKG")
    monkeypatch.chdir(tmp_path)
    run(tmp_path, site=("--footprint", "f.gpkg"))
    assert f"site footprint {(tmp_path / 'f.gpkg').resolve()} (1 features)\n" in \
        (out / "site.txt").read_text()


def test_screen_rasters_of_other_shapes(tmp_path, monkeypatch):
    out = tmp_path / "o"
    at = ("--site", repr(SX + 4.0), repr(SY + 4.0))
    d = np.zeros((100, 100))
    d[49, 50] = 0.4
    # stored south up: row 0 is the southern row
    with rasterio.open(tmp_path / "up.tif", "w", driver="GTiff", width=100, height=100, count=1,
                       dtype="float32", crs=CRS, nodata=-9999.0,
                       transform=rasterio.Affine(10.0, 0.0, X0, 0.0, 10.0, 4786500.0)) as r:
        r.write(d[::-1].astype(np.float32), 1)
    res = run(tmp_path, "--screen-depth", str(tmp_path / "up.tif"), site=at, margin="500")
    assert res["wet"] and "screen_cells 1\nscreen_cells_with_a_value 1\n" in \
        (out / "site.txt").read_text()
    assert not run(tmp_path, "--screen-depth", str(tmp_path / "up.tif"), margin="500",
                   site=("--site", repr(SX + 14.0), repr(SY + 4.0)))["wet"]
    # a footprint over many cells, tested a few cells at a time, is the same as in one go
    gpd.GeoDataFrame(geometry=[box(SX - 195, SY - 95, SX + 4, SY + 4)], crs=CRS).to_file(
        tmp_path / "f.gpkg", driver="GPKG")
    fp = ("--footprint", str(tmp_path / "f.gpkg"))
    wet = depth_raster(tmp_path / "wet.tif", d)
    res = run(tmp_path, "--screen-depth", str(wet), site=fp, margin="500")
    rec = (out / "site.txt").read_text()
    assert res["wet"] and "screen_cells 231\n" in rec          # 21 columns by 11 rows
    monkeypatch.setattr(st, "SCREEN_BLOCK", 50)
    res = run(tmp_path, "--screen-depth", str(wet), site=fp, margin="500")
    assert res["wet"] and (out / "site.txt").read_text() == rec
    monkeypatch.undo()
    # two bands, and no coordinate system
    with rasterio.open(tmp_path / "two.tif", "w", driver="GTiff", width=100, height=100, count=2,
                       dtype="float32", crs=CRS, transform=from_origin(X0, 4787500.0, 10, 10)) as r:
        r.write(d.astype(np.float32), 1)
        r.write(d.astype(np.float32), 2)
    with pytest.raises(PrepError, match="two.tif: the raster has 2 bands"):
        run(tmp_path, "--screen-depth", str(tmp_path / "two.tif"), site=at, margin="500")
    with rasterio.open(tmp_path / "nocrs.tif", "w", driver="GTiff", width=100, height=100,
                       count=1, dtype="float32",
                       transform=from_origin(X0, 4787500.0, 10, 10)) as r:
        r.write(d.astype(np.float32), 1)
    with pytest.raises(PrepError, match="nocrs.tif: the raster has no coordinate system"):
        run(tmp_path, "--screen-depth", str(tmp_path / "nocrs.tif"), site=at, margin="500")
    # all no-data at the site: dry, with a note
    res = run(tmp_path, "--screen-depth",
              str(depth_raster(tmp_path / "nodata.tif", np.full((100, 100), -9999.0))),
              site=at, margin="500")
    rec = (out / "site.txt").read_text()
    assert not res["wet"] and "screen_cells_with_a_value 0\n" in rec
    assert "note every cell of the screen raster at the site is no-data" in rec
    assert "every cell is no-data" in res["log"][0]


RIVER_ONLY = [("--id-field", "LINKNO"), ("--down-field", "DSLINKNO"), ("--min-order", "2"),
              ("--snap", "1"), ("--inflow-width", "50"), ("--outflow-slope", "0.1"),
              ("--outflow-width", "50")]
SCREEN_ONLY = [("--screen-depth-scale", "1"), ("--screen-min-depth", "0"),
               ("--screen-buffer", "1")]


@pytest.mark.parametrize("opt,value", RIVER_ONLY + SCREEN_ONLY)
def test_options_that_need_another(tmp_path, opt, value):
    other = "--rivers or --rivers-source" if (opt, value) in RIVER_ONLY else \
        "--screen-depth or --screen-source"
    with pytest.raises(PrepError, match=f"^{opt} is only for {other}$"):
        run(tmp_path, opt, value)


@pytest.mark.parametrize("opt,value,msg", [
    ("--snap", "nan", "--snap must be finite and at least 0"),
    ("--inflow-width", "nan", "--inflow-width must be finite and greater than 0"),
    ("--inflow-width", "inf", "--inflow-width must be finite and greater than 0"),
    ("--outflow-width", "nan", "--outflow-width must be finite and greater than 0"),
    ("--outflow-width", "inf", "--outflow-width must be finite and greater than 0"),
    ("--screen-buffer", "-1", "--screen-buffer must be finite and at least 0"),
    ("--screen-buffer", "nan", "--screen-buffer must be finite and at least 0"),
    ("--screen-min-depth", "nan", "--screen-min-depth must be finite and at least 0"),
    ("--screen-depth-scale", "inf", "--screen-depth-scale must be finite and greater than 0"),
])
def test_option_ranges(tmp_path, opt, value, msg):
    first = ("--screen-depth", "x.tif") if opt.startswith("--screen") else \
        ("--rivers", str(rivers(tmp_path / "r.gpkg", THROUGH)))
    with pytest.raises(PrepError, match=msg):
        run(tmp_path, *first, opt, value)
