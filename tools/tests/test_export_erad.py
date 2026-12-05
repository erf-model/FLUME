"""Tests of tools/export_erad.py and flume_prep/erad_export.py on synthetic runs.

Every expected value is set by hand: the gauge files and plotfiles are
written here with known numbers, and the polygons are checked against the
cell edges taken back to the run's system.
"""
import datetime as dt
import json
import math
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from pyproj import Transformer

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import export_erad  # noqa: E402
from flume_prep import erad_export as ex  # noqa: E402
from flume_prep.grid import Grid, PrepError  # noqa: E402
from test_prepare_gauges import write_plotfile  # noqa: E402

CRS = "EPSG:26914"                  # UTM 14N, NAD83: north-west Iowa
X0, Y0, DX = 720000.0, 4787000.0, 4.0
NX, NY = 10, 6
START = "2024-06-22T06:00:00"
TO_LL = Transformer.from_crs(CRS, "EPSG:4326", always_xy=True)
TO_RUN = Transformer.from_crs("EPSG:4326", CRS, always_xy=True)


def grid():
    return Grid(CRS, X0, Y0, NX, NY, DX)


def gauge(run, name, x, y, cell, rows):
    """rows: (time, depth, surface, u, v)."""
    run.mkdir(parents=True, exist_ok=True)
    with open(run / f"gauge_{name}.txt", "w") as f:
        f.write(f"# FLUME gauge {name} at x = {x!r} m, y = {y!r} m, cell ({cell[0]}, {cell[1]})\n"
                "# step time depth surface_elevation velocity_x velocity_y\n")
        for k, r in enumerate(rows):
            f.write(f"{k} " + " ".join(repr(float(v)) for v in r) + "\n")


def cli(*extra, out=None):
    return ["--crs", CRS, "--lower", str(X0), str(Y0), "--cells", str(NX), str(NY),
            "--cell", str(DX), "--start", START, "--out", str(out), *extra]


def run(argv):
    lines = []
    models = export_erad.run(export_erad.parse(argv), log=lines.append)
    return models, lines


ROWS_T1 = [(0.0, 0.0, 300.0, 0.0, 0.0),           # dry: bed 300 m
           (600.0, 0.25, 300.25, 0.3, 0.4),         # speed 0.5
           (1200.0, 0.75, 300.75, 0.6, -0.8),       # speed 1.0, highest surface
           (1800.0, 0.5, 300.5, 1.2, 1.6)]          # speed 2.0, highest speed


def test_gauges_one_area_per_wet_time(tmp_path):
    x, y = X0 + 3 * DX + 1.0, Y0 + 2 * DX + 2.5       # cell (3, 2)
    gauge(tmp_path / "r", "t1", x, y, (3, 2), ROWS_T1)
    out = tmp_path / "f.geojson"
    models, lines = run(cli("--run", str(tmp_path / "r"), out=out))
    assert [m[1] for m in models] == [0.0, 600.0, 1200.0, 1800.0]
    assert [len(m[2]) for m in models] == [0, 1, 1, 1]          # dry at 0 s: left out
    for (t, h, z, u, v), m in zip(ROWS_T1[1:], models[1:]):
        a = m[2][0]
        assert a["water_elevation_m"] == z and a["depth_m"] == h and a["bed_m"] == z - h
        assert a["water_velocity_mps"] == math.hypot(u, v)
        assert a["assets"] == ["t1"] and a["cell"] == [3, 2]
    assert models[2][0] == "2024-06-22T06:20:00"
    # the polygon is the cell: its corners taken back to UTM within 1 mm
    ring = models[1][2][0]["polygon"]
    assert ring[0] == ring[-1] and len(ring) == 5
    bx, by = TO_RUN.transform([p[0] for p in ring], [p[1] for p in ring])
    want_x = [X0 + 3 * DX, X0 + 4 * DX, X0 + 4 * DX, X0 + 3 * DX, X0 + 3 * DX]
    want_y = [Y0 + 2 * DX, Y0 + 2 * DX, Y0 + 3 * DX, Y0 + 3 * DX, Y0 + 2 * DX]
    assert np.allclose(bx, want_x, atol=1e-3, rtol=0) and np.allclose(by, want_y, atol=1e-3, rtol=0)
    # the GeoJSON holds the same, with every time listed
    g = json.loads(out.read_text())
    assert g["type"] == "FeatureCollection" and len(g["features"]) == 3
    assert g["flume_erad"]["timestamps"][0] == "2024-06-22T06:00:00"
    assert g["flume_erad"]["assets_on_a_cell_edge"] == []
    f = g["features"][1]
    assert f["geometry"] == {"type": "Polygon", "coordinates": [ring]}
    assert f["properties"]["water_elevation_m"] == 300.75
    assert f["properties"]["water_velocity_mps"] == 1.0
    assert f["properties"]["timestamp"] == "2024-06-22T06:20:00"
    assert "1 cell(s), 4 time(s), 3 wet area(s)" in lines[0]


def test_peak_takes_largest_surface_and_speed(tmp_path):
    gauge(tmp_path / "r", "t1", X0 + 3.5 * DX, Y0 + 2.5 * DX, (3, 2), ROWS_T1)
    gauge(tmp_path / "r", "dry", X0 + 0.5 * DX, Y0 + 0.5 * DX, (0, 0),
          [(r[0], 0.0, 299.0, 0.0, 0.0) for r in ROWS_T1])
    models, _ = run(cli("--run", str(tmp_path / "r"), "--peak", out=tmp_path / "f.geojson"))
    assert len(models) == 1 and models[0][1] == 1800.0
    (a,) = models[0][2]                                 # the dry gauge is left out
    assert a["assets"] == ["t1"]
    assert a["water_elevation_m"] == 300.75 and a["time_of_max_surface_s"] == 1200.0
    assert a["water_velocity_mps"] == 2.0 and a["time_of_max_speed_s"] == 1800.0
    assert a["depth_m"] == 0.75


def test_wet_depth_leaves_out_shallow_cells(tmp_path):
    gauge(tmp_path / "r", "t1", X0 + 3.5 * DX, Y0 + 2.5 * DX, (3, 2), ROWS_T1)
    models, _ = run(cli("--run", str(tmp_path / "r"), "--wet-depth", "0.5",
                        out=tmp_path / "f.geojson"))
    assert [len(m[2]) for m in models] == [0, 0, 1, 0]   # 0.5 is not above 0.5


def test_gauges_in_one_cell_share_an_area(tmp_path):
    gauge(tmp_path / "r", "a", X0 + 3.2 * DX, Y0 + 2.2 * DX, (3, 2), ROWS_T1)
    gauge(tmp_path / "r", "b", X0 + 3.8 * DX, Y0 + 2.8 * DX, (3, 2), ROWS_T1)
    gauge(tmp_path / "r", "c", X0 + 7.5 * DX, Y0 + 4.5 * DX, (7, 4), ROWS_T1)
    models, _ = run(cli("--run", str(tmp_path / "r"), out=tmp_path / "f.geojson"))
    assert [a["assets"] for a in models[1][2]] == [["a", "b"], ["c"]]
    models, _ = run(cli("--run", str(tmp_path / "r"), "--gauges", "c",
                        out=tmp_path / "f.geojson"))
    assert [a["assets"] for a in models[1][2]] == [["c"]]


def test_gauge_files_checked(tmp_path):
    r = tmp_path / "r"
    out = tmp_path / "f.geojson"
    gauge(r, "a", X0 + 3.5 * DX, Y0 + 2.5 * DX, (4, 2), ROWS_T1)       # wrong cell
    with pytest.raises(PrepError, match=r"gauge_a.txt: the gauge .* is not in that cell"):
        run(cli("--run", str(r), out=out))
    # a point on the face of its cell, or a hair below it, as FLUME's rule
    # gives the cell above, is accepted; 0.2 of a cell below is not (in
    # single precision too: float32 holds 720016 m to 0.0625 m)
    gauge(r, "a", X0 + 4 * DX, Y0 + 2.5 * DX, (4, 2), ROWS_T1)
    run(cli("--run", str(r), out=out))
    gauge(r, "a", X0 + 4 * DX - 1e-9, Y0 + 2.5 * DX, (4, 2), ROWS_T1)
    run(cli("--run", str(r), out=out))
    gauge(r, "a", X0 + 4 * DX - 0.2 * DX, Y0 + 2.5 * DX, (4, 2), ROWS_T1)
    with pytest.raises(PrepError, match="is not in that cell"):
        run(cli("--run", str(r), out=out))
    gauge(r, "a", X0 + 3.5 * DX, Y0 + 2.5 * DX, (3, 2), ROWS_T1[:2] + ROWS_T1[1:2])
    with pytest.raises(PrepError, match=r"line 5: time 600.0 s is not after 600.0 s"):
        run(cli("--run", str(r), out=out))
    gauge(r, "a", X0 + 3.5 * DX, Y0 + 2.5 * DX, (3, 2), [(0.0, 0.1, float("nan"), 0, 0)])
    with pytest.raises(PrepError, match="line 3: needs finite"):
        run(cli("--run", str(r), out=out))
    gauge(r, "a", X0 + 3.5 * DX, Y0 + 2.5 * DX, (3, 2), [])
    with pytest.raises(PrepError, match="no values"):
        run(cli("--run", str(r), out=out))
    (r / "gauge_a.txt").write_text("1 2 3\n")
    with pytest.raises(PrepError, match="not a FLUME gauge file"):
        run(cli("--run", str(r), out=out))
    gauge(r, "a", X0 + 3.5 * DX, Y0 + 2.5 * DX, (3, 2), ROWS_T1)
    gauge(r, "b", X0 + 5.5 * DX, Y0 + 2.5 * DX, (5, 2), ROWS_T1[:3])
    with pytest.raises(PrepError, match="gauge b: its times are not those of gauge a"):
        run(cli("--run", str(r), out=out))
    with pytest.raises(PrepError, match=r"--gauges: no .*gauge_zz.txt"):
        run(cli("--run", str(r), "--gauges", "zz", out=out))
    with pytest.raises(PrepError, match="--gauges names a gauge twice"):
        run(cli("--run", str(r), "--gauges", "a", "a", out=out))
    with pytest.raises(PrepError, match="no gauge_<name>.txt"):
        run(cli("--run", str(tmp_path), out=out))


def plot(path, t, depth, qx, qy, bed=300.0):
    write_plotfile(path, {"depth": depth, "discharge_x": qx, "discharge_y": qy,
                          "bed_elevation": np.full(depth.shape, bed),
                          "surface_elevation": bed + depth},
                   time=t, lo=(X0, Y0), cell=DX)


def assets_file(path, rows):
    path.write_text("name,lon,lat,kind\n" + "".join(f"{n},{lon!r},{lat!r},pole\n"
                                                   for n, lon, lat in rows))
    return path


def lonlat(x, y):
    return TO_LL.transform(x, y)


def test_plotfiles_sample_the_asset_cells(tmp_path):
    shape = (NY, NX)
    d1, d2 = np.zeros(shape), np.zeros(shape)
    d1[2, 3], d2[2, 3] = 0.4, 0.8                    # cell (3, 2): j = 2, i = 3
    d2[5, 9] = 0.2                                   # the last cell
    qx, qy = np.zeros(shape), np.zeros(shape)
    qx[2, 3], qy[2, 3] = 0.24, 0.32                  # |q| = 0.4
    qx[5, 9] = -0.1
    plot(tmp_path / "plt00000", 0.0, np.zeros(shape), np.zeros(shape), np.zeros(shape))
    plot(tmp_path / "plt00100", 900.0, d1, qx, qy)
    plot(tmp_path / "plt00200", 1800.0, d2, qx, qy)
    lo, la = lonlat(X0 + 3.5 * DX, Y0 + 2.5 * DX)
    lo2, la2 = lonlat(X0 + 3.8 * DX, Y0 + 2.9 * DX)     # floor, not round, in x and y
    lo3, la3 = lonlat(X0 + NX * DX - 0.3, Y0 + NY * DX - 0.3)
    f = assets_file(tmp_path / "assets.csv", [("pad1", lo, la), ("pad2", lo2, la2),
                                              ("pole9", lo3, la3)])
    plts = [str(tmp_path / p) for p in ("plt00000", "plt00100", "plt00200")]
    models, _ = run(cli("--plotfiles", *plts, "--assets", str(f), out=tmp_path / "f.geojson"))
    assert [m[1] for m in models] == [0.0, 900.0, 1800.0]
    assert [len(m[2]) for m in models] == [0, 1, 2]
    a = models[1][2][0]
    assert a["assets"] == ["pad1", "pad2"] and a["cell"] == [3, 2]
    assert a["water_elevation_m"] == 300.4 and a["depth_m"] == 0.4
    assert a["water_velocity_mps"] == pytest.approx(1.0, abs=1e-15)
    b = models[2][2]
    assert b[0]["water_velocity_mps"] == pytest.approx(0.5, abs=1e-15)
    assert b[1]["assets"] == ["pole9"] and b[1]["cell"] == [9, 5]
    assert b[1]["water_elevation_m"] == 300.2
    assert b[1]["water_velocity_mps"] == pytest.approx(0.5, abs=1e-15)
    models, _ = run(cli("--plotfiles", *plts, "--assets", str(f), "--peak",
                        out=tmp_path / "f.geojson"))
    assert [(a["assets"], a["water_elevation_m"]) for a in models[0][2]] == \
        [(["pad1", "pad2"], 300.8), (["pole9"], 300.2)]
    assert models[0][2][0]["time_of_max_speed_s"] == 900.0      # 1.0 m/s at 900 s


def test_cell_of_follows_the_gauge_rule():
    g = grid()
    assert ex.cell_of(g, X0, Y0) == (0, 0)
    assert ex.cell_of(g, X0 + 2 * DX, Y0 + DX) == (2, 1)           # a face: the cell above
    assert ex.cell_of(g, X0 + NX * DX, Y0 + NY * DX) == (NX - 1, NY - 1)   # the high edge
    assert ex.cell_of(g, X0 - 1e-6, Y0) is None
    assert ex.cell_of(g, X0, Y0 + NY * DX + 1e-6) is None


def test_asset_on_a_corner_is_noted(tmp_path):
    """A point on the edge of its cell polygon in lon/lat is listed: ERAD's
    point-in-polygon test leaves it out. A corner of the cell is exactly a
    vertex of the polygon."""
    t = np.array([0.0])
    corner = ex.Cell(2, 2, ["corner"], [lonlat(X0 + 2 * DX, Y0 + 2 * DX)], t=t, depth=t + 1,
                     surface=t + 1, speed=t)
    inside = ex.Cell(5, 2, ["inside"], [lonlat(X0 + 5.5 * DX, Y0 + 2.5 * DX)], t=t, depth=t + 1,
                     surface=t + 1, speed=t)
    models, on_edge = ex.areas([corner, inside], grid(), dt.datetime(2024, 1, 1), 1e-6, False)
    assert on_edge == ["corner"] and len(models[0][2]) == 2
    # the command line prints it
    gauge(tmp_path / "r", "g", X0 + 2 * DX, Y0 + 2 * DX, (2, 2), ROWS_T1)
    _, lines = run(cli("--run", str(tmp_path / "r"), out=tmp_path / "f.geojson"))
    assert "g on the edge of its cell" in lines[1]
    assert json.loads((tmp_path / "f.geojson").read_text())["flume_erad"][
        "assets_on_a_cell_edge"] == ["g"]


def test_plotfiles_checked(tmp_path):
    shape = (NY, NX)
    z = np.zeros(shape)
    plot(tmp_path / "p1", 600.0, z, z, z)
    plot(tmp_path / "p0", 0.0, z, z, z)
    lo, la = lonlat(X0 + 0.5 * DX, Y0 + 0.5 * DX)
    f = assets_file(tmp_path / "a.csv", [("a", lo, la)])
    out = tmp_path / "f.geojson"
    with pytest.raises(PrepError, match=r"p0: time 0.0 s is not after 600.0 s"):
        run(cli("--plotfiles", str(tmp_path / "p1"), str(tmp_path / "p0"), "--assets", str(f),
                out=out))
    write_plotfile(tmp_path / "small", {"depth": np.zeros((NY, NX - 1))}, lo=(X0, Y0), cell=DX)
    with pytest.raises(PrepError, match="not the grid of --lower"):
        run(cli("--plotfiles", str(tmp_path / "small"), "--assets", str(f), out=out))
    write_plotfile(tmp_path / "moved", {"depth": z}, lo=(X0 + 1.0, Y0), cell=DX)
    with pytest.raises(PrepError, match="moved: 10 x 6 cells from .* not the grid of --lower"):
        run(cli("--plotfiles", str(tmp_path / "moved"), "--assets", str(f), out=out))
    write_plotfile(tmp_path / "nodis", {"depth": z, "surface_elevation": z}, lo=(X0, Y0),
                   cell=DX)
    with pytest.raises(PrepError, match="nodis: no discharge_x"):
        run(cli("--plotfiles", str(tmp_path / "nodis"), "--assets", str(f), out=out))
    far = assets_file(tmp_path / "far.csv", [("far", *lonlat(X0 - 10.0, Y0))])
    with pytest.raises(PrepError, match="line 2: far at .* is outside the domain"):
        run(cli("--plotfiles", str(tmp_path / "p0"), "--assets", str(far), out=out))
    for text, msg in (("name,lon\na,1\n", "needs a header with name, lon and lat"),
                      ("name,lon,lat\n", "needs a header with name, lon and lat"),
                      ("name,lon,lat\na,x,1\n", "line 2: lon and lat must be numbers"),
                      ("name,lon,lat\na,-96,95\n", "line 2: lon -96.0, lat 95.0 out of range"),
                      (f"name,lon,lat\na,{lo},{la}\na,{lo},{la}\n", "line 3: the name 'a'"),
                      (f"name,lon,lat\n ,{lo},{la}\n", "line 2: the name '' is empty")):
        (tmp_path / "bad.csv").write_text(text)
        with pytest.raises(PrepError, match=msg):
            run(cli("--plotfiles", str(tmp_path / "p0"), "--assets", str(tmp_path / "bad.csv"),
                    out=out))


def test_options_checked(tmp_path):
    gauge(tmp_path / "r", "a", X0 + 0.5 * DX, Y0 + 0.5 * DX, (0, 0), ROWS_T1)
    out = tmp_path / "f.geojson"
    r = ("--run", str(tmp_path / "r"))
    for extra, msg in (((), "give exactly one of --run and --plotfiles"),
                       ((*r, "--plotfiles", "p"), "give exactly one of --run and --plotfiles"),
                       ((*r, "--assets", "a.csv"), "--assets goes with --plotfiles"),
                       (("--plotfiles", "p"), "--plotfiles needs --assets"),
                       (("--plotfiles", "p", "--gauges", "a"), "--gauges goes with --run"),
                       ((*r, "--wet-depth", "-1"), "--wet-depth must be finite and at least 0"),
                       ((*r, "--wet-depth", "nan"), "--wet-depth must be finite"),
                       ((*r, "--label", " "), "--label must not be empty")):
        with pytest.raises(PrepError, match=msg):
            run(cli(*extra, out=out))
    argv = cli(*r, out=out)
    argv[argv.index("--start") + 1] = "22/06/2024"
    with pytest.raises(PrepError, match="--start '22/06/2024' is not an ISO 8601"):
        run(argv)
    argv = cli(*r, out=out)
    argv[argv.index("--crs") + 1] = "EPSG:4326"
    with pytest.raises(PrepError, match="--crs: 'EPSG:4326' is not a projected system"):
        run(argv)
    # a start without an offset is kept as it is
    argv = cli(*r, out=out)
    argv[argv.index("--start") + 1] = "2024-06-22T06:00"
    models, _ = run(argv)
    assert models[1][0] == "2024-06-22T06:10:00"
    argv[argv.index("--start") + 1] = "2024-06-22T06:00Z"     # Z for UTC
    models, _ = run(argv)
    assert models[1][0] == "2024-06-22T06:10:00"
    # an offset is turned into UTC and dropped, as ERAD's engine stores times
    argv[argv.index("--start") + 1] = "2024-06-22T01:00:00-05:00"
    models, _ = run(argv)
    assert models[1][0] == "2024-06-22T06:10:00"


def test_main_reports_errors(tmp_path, capsys):
    with pytest.raises(SystemExit) as e:
        export_erad.main(cli(out=tmp_path / "f.geojson"))
    assert str(e.value).startswith("export_erad.py: give exactly one of --run and --plotfiles")


def test_hazard_system_needs_erad(tmp_path, monkeypatch):
    gauge(tmp_path / "r", "a", X0 + 0.5 * DX, Y0 + 0.5 * DX, (0, 0), ROWS_T1)
    monkeypatch.setitem(sys.modules, "erad", None)          # as if not installed
    out = tmp_path / "f.geojson"
    with pytest.raises(PrepError, match="--hazard-system needs ERAD"):
        run(cli("--run", str(tmp_path / "r"), "--hazard-system", str(tmp_path / "h.json"),
                out=out))
    assert not out.exists()                                 # nothing written


def test_erad_reads_the_hazard_system(tmp_path):
    """ERAD itself: the depth at an asset is our water elevation less its own
    ground and height. Runs only where the erad package is installed."""
    pytest.importorskip("erad")
    from gdm.quantities import Distance
    from shapely.geometry import Point
    from erad.models.asset import AssetState
    from erad.models.hazard import FloodModel
    from erad.systems import HazardSystem
    x, y = X0 + 3.5 * DX, Y0 + 2.5 * DX
    gauge(tmp_path / "r", "t1", x, y, (3, 2), ROWS_T1)
    h = tmp_path / "hazard.json"
    run(cli("--run", str(tmp_path / "r"), "--hazard-system", str(h),
            out=tmp_path / "f.geojson"))
    system = HazardSystem.from_json(h)
    floods = sorted(system.get_components(FloodModel), key=lambda m: m.timestamp)
    assert [len(m.affected_areas) for m in floods] == [0, 1, 1, 1]
    assert floods[2].timestamp == dt.datetime.fromisoformat("2024-06-22T06:20:00")
    area = floods[2].affected_areas[0]
    assert area.water_elevation.to("meter").magnitude == 300.75
    assert area.water_velocity.to("meter/second").magnitude == 1.0
    lon, lat = lonlat(x, y)
    assert area.affected_area.contains(Point(lon, lat))
    # ground 299.9 m, height 0.5 m: depth 300.75 - 300.4 = 0.35 m
    state = AssetState(timestamp=floods[2].timestamp)
    state.calculate_flood_vectors(Point(lon, lat), floods[2], Distance(300.4, "meter"))
    assert state.flood_depth.distance.to("meter").magnitude == pytest.approx(0.35, abs=1e-12)
    assert state.flood_velocity.speed.to("meter/second").magnitude == 1.0
    # an asset in the next cell is outside every area
    other = AssetState(timestamp=floods[2].timestamp)
    other.calculate_flood_vectors(Point(*lonlat(x + DX, y)), floods[2], Distance(0, "meter"))
    assert other.flood_depth.distance.to("meter").magnitude == -9999


def test_areas_timestamps_and_bed():
    """areas() stamps each record with the start plus its time, and gives the
    bed as the surface less the depth."""
    c = ex.Cell(1, 2, ["a"], [(0.0, 0.0)], t=np.array([0.0, 1.0]), depth=np.array([0.0, 1.0]),
                surface=np.array([5.0, 6.0]), speed=np.array([0.0, 0.0]))
    models, _ = ex.areas([c], grid(), dt.datetime(2024, 1, 1), 1e-6, False)
    assert [m[0] for m in models] == ["2024-01-01T00:00:00", "2024-01-01T00:00:01"]
    assert SimpleNamespace(**models[1][2][0]).bed_m == 5.0


def test_face_snap_as_flume():
    """A point a hair below a face reads the cell above it, as FLUME's
    gauge_cell; one 1e-3 of a cell below does not."""
    g = grid()
    x = math.nextafter(X0 + 3 * DX, 0.0)
    assert ex.cell_of(g, x, Y0 + 0.5 * DX) == (3, 0)
    assert ex.cell_of(g, X0 + 3 * DX - 2e-3 * DX, Y0 + 0.5 * DX) == (2, 0)


def test_peak_speed_only_from_wet_records(tmp_path):
    """A record FLUME calls wet (velocity written) but shallower than
    --wet-depth gives neither the surface nor the speed of the peak."""
    rows = [(0.0, 0.002, 300.002, 3.0, 4.0),        # 5 m/s in a film
            (600.0, 0.5, 300.5, 0.6, 0.8)]          # 1 m/s
    gauge(tmp_path / "r", "a", X0 + 0.5 * DX, Y0 + 0.5 * DX, (0, 0), rows)
    models, _ = run(cli("--run", str(tmp_path / "r"), "--peak", "--wet-depth", "0.01",
                        out=tmp_path / "f.geojson"))
    (a,) = models[0][2]
    assert a["water_velocity_mps"] == 1.0 and a["time_of_max_speed_s"] == 600.0


def test_single_precision_grid_accepted(tmp_path):
    """A run built in single precision holds its corner and gauge points
    rounded to float32: a corner of 4787000.2 m is 4787000.0."""
    y0 = 4787000.2
    g = ["--crs", CRS, "--lower", str(X0), str(y0), "--cells", str(NX), str(NY),
         "--cell", str(DX), "--start", START, "--out", str(tmp_path / "f.geojson")]
    # 4787040.2 m is 4787040.0 in float32: on the face of cell 4 of FLUME's
    # float32 grid, but in cell 3 of the double grid
    y32 = float(np.float32(y0 + 4 * DX))
    assert ex.cell_of(Grid(CRS, X0, y0, NX, NY, DX), X0 + 0.5 * DX, y32) == (0, 3)
    gauge(tmp_path / "r", "a", X0 + 0.5 * DX, y32, (0, 4), ROWS_T1)
    run(g + ["--run", str(tmp_path / "r")])
    shape = (NY, NX)
    write_plotfile(tmp_path / "p", {"depth": np.zeros(shape), "surface_elevation": np.zeros(shape),
                                    "discharge_x": np.zeros(shape),
                                    "discharge_y": np.zeros(shape)},
                   lo=(X0, float(np.float32(y0))), cell=DX)
    f = assets_file(tmp_path / "a.csv", [("a", *lonlat(X0 + 0.5 * DX, y0 + 0.5 * DX))])
    run(g + ["--plotfiles", str(tmp_path / "p"), "--assets", str(f)])
    # and a double-precision plotfile on the same grid, its corner exact
    write_plotfile(tmp_path / "p8", {"depth": np.zeros(shape),
                                     "surface_elevation": np.zeros(shape),
                                     "discharge_x": np.zeros(shape),
                                     "discharge_y": np.zeros(shape)}, lo=(X0, y0), cell=DX)
    run(g + ["--plotfiles", str(tmp_path / "p8"), "--assets", str(f)])


def test_plotfile_not_finite_stops(tmp_path):
    shape = (NY, NX)
    d = np.full(shape, 0.3)
    s = 300.0 + d
    s[2, 3] = np.nan
    write_plotfile(tmp_path / "p", {"depth": d, "surface_elevation": s,
                                    "discharge_x": np.zeros(shape),
                                    "discharge_y": np.zeros(shape)}, lo=(X0, Y0), cell=DX)
    f = assets_file(tmp_path / "a.csv", [("a", *lonlat(X0 + 3.5 * DX, Y0 + 2.5 * DX))])
    with pytest.raises(PrepError, match=r"cell \(3, 2\) holds a value that is not finite"):
        run(cli("--plotfiles", str(tmp_path / "p"), "--assets", str(f),
                out=tmp_path / "f.geojson"))


def test_asset_file_with_bom(tmp_path):
    shape = (NY, NX)
    plot(tmp_path / "p", 0.0, np.full(shape, 0.3), np.zeros(shape), np.zeros(shape))
    lo, la = lonlat(X0 + 0.5 * DX, Y0 + 0.5 * DX)
    (tmp_path / "a.csv").write_bytes(f"\ufeffname,lon,lat\na,{lo!r},{la!r}\n".encode("utf-8"))
    models, _ = run(cli("--plotfiles", str(tmp_path / "p"), "--assets", str(tmp_path / "a.csv"),
                        out=tmp_path / "f.geojson"))
    assert models[0][2][0]["assets"] == ["a"]


def test_edge_tested_on_the_given_lon_lat(tmp_path):
    """The edge note tests the asset's own lon/lat, the point ERAD tests,
    not the point taken to the run's system and back. A point on the edge
    of a cell polygon in lon/lat, taken to UTM and back, may fall inside the
    cell the tool picks while the given point is not, so the note would be
    missed."""
    from shapely.geometry import Point, Polygon
    shape = (NY, NX)
    plot(tmp_path / "p", 0.0, np.full(shape, 0.3), np.zeros(shape), np.zeros(shape))
    g = grid()
    found = None
    for i in range(1, NX):
        for j in range(1, NY):
            a, b = ex.polygon(g, ex.Cell(i, j, [], []), TO_LL)[:2]   # the south edge
            for w in np.linspace(0.05, 0.95, 19):
                lo, la = (float(a[0] + w * (b[0] - a[0])),
                          float(a[1] + w * (b[1] - a[1])))   # not np.float64 in the CSV
                if Polygon(ex.polygon(g, ex.Cell(i, j, [], []), TO_LL)).contains(
                        Point(lo, la)):
                    continue                        # inside by round-off: not on the edge
                x, y = TO_RUN.transform(lo, la)
                ci, cj = ex.cell_of(g, x, y)
                ring = ex.polygon(g, ex.Cell(ci, cj, [], []), TO_LL)
                if (Polygon(ring).contains(Point(*TO_LL.transform(x, y)))
                        and not Polygon(ring).contains(Point(lo, la))):
                    found = (lo, la)
    assert found, "no edge point whose round trip lands inside: pick another grid"
    lo, la = found
    f = assets_file(tmp_path / "a.csv", [("c", lo, la)])
    run(cli("--plotfiles", str(tmp_path / "p"), "--assets", str(f), out=tmp_path / "f.geojson"))
    assert json.loads((tmp_path / "f.geojson").read_text())["flume_erad"][
        "assets_on_a_cell_edge"] == ["c"]


def test_output_paths_checked(tmp_path):
    gauge(tmp_path / "r", "a", X0 + 0.5 * DX, Y0 + 0.5 * DX, (0, 0), ROWS_T1)
    r = ("--run", str(tmp_path / "r"))
    with pytest.raises(PrepError, match="its directory does not exist"):
        run(cli(*r, out=tmp_path / "none" / "f.geojson"))
    with pytest.raises(PrepError, match="--out .*: a directory"):
        run(cli(*r, out=tmp_path))
    with pytest.raises(PrepError, match="name the same file"):
        run(cli(*r, "--hazard-system", str(tmp_path / "f.geojson"), out=tmp_path / "f.geojson"))
    assert not list(tmp_path.glob("*.part")) + list(tmp_path.glob("part.*"))


def test_cut_last_line_named(tmp_path):
    gauge(tmp_path / "r", "a", X0 + 0.5 * DX, Y0 + 0.5 * DX, (0, 0), ROWS_T1)
    with open(tmp_path / "r" / "gauge_a.txt", "a") as fh:
        fh.write("4 2400.0 0.5")
    with pytest.raises(PrepError, match="line 7: .*the last line is cut short"):
        run(cli("--run", str(tmp_path / "r"), out=tmp_path / "f.geojson"))
