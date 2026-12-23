"""Tests of tools/export_flood_maps.py and flume_prep/flood_maps.py.

The plotfiles are written here with known fields, each cell its own value,
and every GeoTIFF is read back with rasterio: values, orientation, grid,
coordinate system and no-data.
"""
import sys
from pathlib import Path

import numpy as np
import pytest
import rasterio

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import export_flood_maps  # noqa: E402
from flume_prep import flood_maps as fm  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402
from test_prepare_gauges import write_plotfile  # noqa: E402

CRS = "EPSG:26914"
X0, Y0, DX, NX, NY = 720000.0, 4787000.0, 4.0, 7, 5


def fields(ny=NY, nx=NX):
    j, i = np.mgrid[0:ny, 0:nx].astype(float)
    bed = 300.0 + 0.1 * i + 0.01 * j                  # each cell its own bed
    depth = np.where(i >= 3, 0.05 * i + 0.002 * j, 0.0)
    depth[0, 0] = 5e-7                                # a film below 1e-6
    return {"depth": depth, "bed_elevation": bed, "max_depth": depth + 0.01 * (i >= 3),
            "max_speed": 0.5 + 0.1 * i + 0.01 * j, "max_depth_speed": 0.2 + i + 0.1 * j,
            "arrival_time": np.where(i >= 3, 60.0 * (i - 3) + j, -1.0)}   # 0 in cell (3, 0)


def plot(path, f=None, time=3600.0, lo=(X0, Y0), cell=DX, size=8):
    write_plotfile(path, f or fields(), time=time, lo=lo, cell=cell, size=size)
    return path


def run(argv):
    lines = []
    out = export_flood_maps.run(export_flood_maps.parse(argv), log=lines.append)
    return out, lines


def rasters_txt(path, crs=CRS, x0=X0, y0=Y0, nx=NX, ny=NY, cell=DX):
    path.write_text(f"date 2026-12-04\ncrs {crs}\nx0 {x0!r}\ny0 {y0!r}\nnx {nx}\nny {ny}\n"
                    f"cell {cell!r}\nbed_source a file\n")
    return path


class Meta:
    """What a closed GeoTIFF said about itself."""

    def __init__(self, r):
        self.crs, self.nodata, self.transform, self._tags = r.crs, r.nodata, r.transform, r.tags()

    def tags(self):
        return self._tags


def read(path):
    with rasterio.open(path) as r:
        return r.read(1), Meta(r)


def test_maps_written_north_up_with_values(tmp_path):
    f = fields()
    plt = plot(tmp_path / "plt01000", f)
    _, lines = run([str(plt), "--crs", CRS, "--out", str(tmp_path / "maps")])
    out = tmp_path / "maps"
    want = {"max_depth": f["max_depth"], "max_speed": f["max_speed"],
            "max_depth_speed": f["max_depth_speed"]}
    for name, a in want.items():
        got, r = read(out / f"{name}.tif")
        assert got.dtype == np.float32 and got.shape == (NY, NX)
        assert (got == np.flipud(a).astype(np.float32)).all(), name   # north first
        assert r.crs.to_epsg() == 26914 and r.nodata == -9999.0
        assert r.transform == rasterio.transform.from_origin(X0, Y0 + NY * DX, DX, DX)
        assert r.tags()["map"] == name and r.tags()["time_s"] == "3600.0"
    # the highest water level: bed + max_depth where wet, no-data elsewhere
    got, _ = read(out / "max_surface_elevation.tif")
    wet = f["max_depth"] > 1e-6
    want = np.where(wet, f["bed_elevation"] + f["max_depth"], -9999.0)
    assert (got == np.flipud(want).astype(np.float32)).all()
    assert got[NY - 1, 0] == -9999.0                  # the film of cell (0, 0)
    assert got[0, 6] == np.float32(f["bed_elevation"][NY - 1, 6] + f["max_depth"][NY - 1, 6])
    got, _ = read(out / "arrival_time.tif")
    assert (got == np.flipud(np.where(f["arrival_time"] >= 0, f["arrival_time"],
                                      -9999.0)).astype(np.float32)).all()
    # a cell's value at its place: cell (5, 1) is row NY - 1 - 1 from the north
    with rasterio.open(out / "max_speed.tif") as r:
        x, y = X0 + 5.5 * DX, Y0 + 1.5 * DX
        assert next(r.sample([(x, y)]))[0] == np.float32(0.5 + 0.5 + 0.01)
    rec = (out / "flood_maps.txt").read_text()
    assert f"wet_cells {int(wet.sum())}\n" in rec and "arrived_cells 20\n" in rec
    assert f"wet_area_m2 {float(wet.sum()) * 16.0!r}\n" in rec
    assert "dx 4.0\ndy 4.0\n" in rec and "x1 720028.0\n" in rec
    assert "last_arrival_s 184.0\n" in rec and "time_s 3600.0\n" in rec
    assert not list(out.glob("*.part"))
    assert "5 maps of" in lines[0] and "20 wet cells" in lines[0]


def test_wet_depth_sets_the_water_level_mask(tmp_path):
    plt = plot(tmp_path / "p")
    run([str(plt), "--crs", CRS, "--out", str(tmp_path / "m"), "--wet-depth", "0"])
    got, _ = read(tmp_path / "m" / "max_surface_elevation.tif")
    assert got[NY - 1, 0] != -9999.0                  # the film is above 0
    assert (got[:, 1:3] == -9999.0).all()             # a depth of 0 is not above 0
    got, _ = read(tmp_path / "m" / "arrival_time.tif")
    assert got[NY - 1, 3] == 0.0                      # arrival at time 0 is kept
    run([str(plt), "--crs", CRS, "--out", str(tmp_path / "m"), "--wet-depth", "0.255"])
    got, _ = read(tmp_path / "m" / "max_surface_elevation.tif")
    f = fields()
    assert ((got != -9999.0) == np.flipud(f["max_depth"] > 0.255)).all()
    assert (got != -9999.0).sum() == 10               # columns 5 and 6 only


def test_rasters_record_gives_the_crs_and_checks_the_grid(tmp_path):
    plt = plot(tmp_path / "p")
    run([str(plt), "--rasters", str(rasters_txt(tmp_path / "r.txt")),
         "--out", str(tmp_path / "m")])
    _, r = read(tmp_path / "m" / "max_depth.tif")
    assert r.crs.to_epsg() == 26914
    for kw, msg in (({"nx": NX + 1}, "not the grid of --rasters"),
                    ({"x0": X0 + 1.0}, "not the grid of --rasters"),
                    ({"cell": 2.0}, "not the grid of --rasters"),
                    ({"crs": "EPSG:4326"}, r"--rasters .*r.txt: crs: 'EPSG:4326' is not a projected")):
        with pytest.raises(PrepError, match=msg):
            run([str(plt), "--rasters", str(rasters_txt(tmp_path / "r.txt", **kw)),
                 "--out", str(tmp_path / "m")])
    # the first line of each key counts, as prepare_rasters.py writes them first
    r = rasters_txt(tmp_path / "r.txt")
    r.write_text(r.read_text() + "cell 2.0\nnx 9\n")
    run([str(plt), "--rasters", str(r), "--out", str(tmp_path / "m")])
    (tmp_path / "bad.txt").write_text("crs EPSG:26914\nx0 1\n")
    with pytest.raises(PrepError, match="not a rasters.txt of prepare_rasters.py"):
        run([str(plt), "--rasters", str(tmp_path / "bad.txt"), "--out", str(tmp_path / "m")])
    with pytest.raises(PrepError, match="--rasters .*none.txt"):
        run([str(plt), "--rasters", str(tmp_path / "none.txt"), "--out", str(tmp_path / "m")])


def test_record_of_prepare_rasters(tmp_path):
    """The rasters.txt that prepare_rasters.py writes (here from a local bed
    file) gives the coordinate system, the grid and the vertical datum."""
    import prepare_rasters
    from rasterio.transform import from_origin
    dem = tmp_path / "dem.tif"
    with rasterio.open(dem, "w", driver="GTiff", width=2 * NX, height=2 * NY, count=1,
                       dtype="float32", crs=CRS, transform=from_origin(X0, Y0 + NY * DX, 2.0, 2.0)) as d:
        d.write(np.full((2 * NY, 2 * NX), 300.0, dtype=np.float32), 1)
    prepare_rasters.run(prepare_rasters.parse(
        ["--crs", CRS, "--lower", repr(X0), repr(Y0), "--cells", str(NX), str(NY), "--cell", repr(DX),
         "--bed", str(dem), "--out", str(tmp_path / "rasters")]), log=lambda m: None)
    plt = plot(tmp_path / "p")
    run([str(plt), "--rasters", str(tmp_path / "rasters" / "rasters.txt"),
         "--out", str(tmp_path / "m")])
    _, r = read(tmp_path / "m" / "max_depth.tif")
    assert r.crs.to_epsg() == 26914 and r.tags()["bed_vertical_datum"] == "that of the file"
    assert "bed_vertical_datum that of the file\n" in (tmp_path / "m" / "flood_maps.txt").read_text()
    run([str(plt), "--crs", CRS, "--out", str(tmp_path / "c")])
    _, r = read(tmp_path / "c" / "max_depth.tif")
    assert "bed_vertical_datum" not in r.tags()


def test_single_precision_corner(tmp_path):
    """A single-precision run holds 4787000.2 m as 4787000.0 and writes
    4-byte reals; a double run must match the record to round-off."""
    y0 = float(np.float32(4787000.2))
    r = rasters_txt(tmp_path / "r.txt", y0=4787000.2)
    plt4 = plot(tmp_path / "p4", lo=(X0, y0), size=4)
    run([str(plt4), "--rasters", str(r), "--out", str(tmp_path / "m")])
    plot(tmp_path / "p8", lo=(X0, 4787000.2))
    run([str(tmp_path / "p8"), "--rasters", str(r), "--out", str(tmp_path / "m")])
    # FLUME writes each corner rounded on its own: hi 4787020.2 is 4787020.0 here
    plot(tmp_path / "p4b", lo=(X0, y0), size=4)
    h = tmp_path / "p4b" / "Header"
    hi = repr(y0 + NY * DX)
    assert h.read_text().count(hi) == 1
    h.write_text(h.read_text().replace(hi, repr(float(np.float32(4787000.2 + NY * DX)))))
    run([str(tmp_path / "p4b"), "--rasters", str(r), "--out", str(tmp_path / "m")])
    run([str(tmp_path / "p4b"), "--crs", CRS, "--out", str(tmp_path / "m")])
    plot(tmp_path / "p8r", lo=(X0, y0))                 # 0.2 m off in a double run
    with pytest.raises(PrepError, match="not the grid of --rasters"):
        run([str(tmp_path / "p8r"), "--rasters", str(r), "--out", str(tmp_path / "m")])


def test_checks(tmp_path):
    plt = plot(tmp_path / "p")
    out = str(tmp_path / "m")
    for extra, msg in (([], "give exactly one of --crs and --rasters"),
                       (["--crs", CRS, "--rasters", "r.txt"], "give exactly one"),
                       (["--crs", "EPSG:4326"], "--crs: 'EPSG:4326' is not a projected"),
                       (["--crs", CRS, "--wet-depth", "-1"], "--wet-depth must be finite"),
                       (["--crs", CRS, "--wet-depth", "inf"], "--wet-depth must be finite")):
        with pytest.raises(PrepError, match=msg):
            run([str(plt), *extra, "--out", out])
    with pytest.raises(PrepError, match="--crs: 'EPSG:4326'"):   # before the plotfile is read
        run([str(tmp_path / "none"), "--crs", "EPSG:4326", "--out", out])
    f = fields()
    del f["arrival_time"], f["max_speed"]
    plot(tmp_path / "nomaps", f)
    with pytest.raises(PrepError, match=r"no max_speed, arrival_time \(run with flume.flood_maps"):
        run([str(tmp_path / "nomaps"), "--crs", CRS, "--out", out])
    f = fields()
    f["max_depth"][2, 4] = np.nan
    plot(tmp_path / "nan", f)
    with pytest.raises(PrepError, match=r"nan: max_depth is not finite in cell \(4, 2\)"):
        run([str(tmp_path / "nan"), "--crs", CRS, "--out", out])
    f = fields()
    f["max_speed"][1, 5] = 1e39
    plot(tmp_path / "huge", f)
    with pytest.raises(PrepError, match=r"huge: max_speed is 1e\+39 in cell \(5, 1\), beyond float32"):
        run([str(tmp_path / "huge"), "--crs", CRS, "--out", out])
    (tmp_path / "file").write_text("x")
    with pytest.raises(PrepError, match="--out .*file: not a directory"):
        run([str(plt), "--crs", CRS, "--out", str(tmp_path / "file")])
    with pytest.raises(PrepError, match="not a FLUME plotfile"):
        run([str(tmp_path / "none"), "--crs", CRS, "--out", out])


def test_rectangular_cells(tmp_path):
    """FLUME allows cells of 4 m by 6 m; the GeoTIFF holds them as they are."""
    plt = plot(tmp_path / "p")
    h = plt / "Header"
    t = h.read_text()
    hi_y = repr(Y0 + NY * DX)
    assert t.count(hi_y) == 1
    h.write_text(t.replace(hi_y, repr(Y0 + NY * 6.0)))
    run([str(plt), "--crs", CRS, "--out", str(tmp_path / "m")])
    got, r = read(tmp_path / "m" / "max_speed.tif")
    assert r.transform == rasterio.transform.from_origin(X0, Y0 + NY * 6.0, DX, 6.0)
    with rasterio.open(tmp_path / "m" / "max_speed.tif") as d:
        assert next(d.sample([(X0 + 5.5 * DX, Y0 + 1.5 * 6.0)]))[0] == np.float32(1.01)
    assert "wet_area_m2 480.0\n" in (tmp_path / "m" / "flood_maps.txt").read_text()
    with pytest.raises(PrepError, match="not the grid of --rasters"):
        run([str(plt), "--rasters", str(rasters_txt(tmp_path / "r.txt")),
             "--out", str(tmp_path / "m")])


def test_main_reports_errors(tmp_path):
    with pytest.raises(SystemExit) as e:
        export_flood_maps.main([str(tmp_path / "p"), "--out", str(tmp_path / "m")])
    assert str(e.value).startswith("export_flood_maps.py: give exactly one of --crs")


def test_failed_write_leaves_the_old_files(tmp_path, monkeypatch):
    import rasterio as rio
    plt = plot(tmp_path / "p")
    old = plot(tmp_path / "old", time=1800.0)
    run([str(old), "--crs", CRS, "--out", str(tmp_path / "m")])
    before = {q.name: q.read_bytes() for q in (tmp_path / "m").iterdir()}
    real = rio.open
    n = {"k": 0}

    def flaky(path, *a, **k):
        n["k"] += 1
        if n["k"] == 3:
            raise OSError("disk full")
        return real(path, *a, **k)
    monkeypatch.setattr(rio, "open", flaky)
    with pytest.raises(PrepError, match=r"--out .*m: writing the maps failed \(disk full\); "
                                        r"the files there are as they were"):
        run([str(plt), "--crs", CRS, "--out", str(tmp_path / "m")])
    assert {q.name: q.read_bytes() for q in (tmp_path / "m").iterdir()} == before


def test_failed_rename_is_reported(tmp_path, monkeypatch):
    plt = plot(tmp_path / "p")
    run([str(plt), "--crs", CRS, "--out", str(tmp_path / "m")])
    real = Path.replace
    n = {"k": 0}

    def flaky(self, target):
        n["k"] += 1
        if n["k"] == 2:
            raise PermissionError("locked")
        return real(self, target)
    monkeypatch.setattr(Path, "replace", flaky)
    with pytest.raises(PrepError, match=r"renaming the new files failed .*locked.*replaced: "
                                        r"max_depth.tif; flood_maps.txt is not written"):
        run([str(plt), "--crs", CRS, "--out", str(tmp_path / "m")])
    names = sorted(q.name for q in (tmp_path / "m").iterdir())
    assert "flood_maps.txt" not in names and not [s for s in names if s.endswith(".part")]


def test_maps_unit():
    f = fields()
    out, wet = fm.maps(f, 1e-6)
    assert set(out) == set(fm.MAPS) and wet.sum() == 20
    assert out["max_surface_elevation"][0, 0] == fm.NODATA


def buildings_asc(path, cells=((4, 2, 6.5), (0, 0, 0.01)), x0=X0, y0=Y0, nx=NX, ny=NY, cell=DX):
    """An ESRI ASCII grid as write_asc writes it: heights at cells (i, j), 0 elsewhere."""
    a = np.zeros((ny, nx))
    for i, j, h in cells:
        a[ny - 1 - j, i] = h                          # north first
    path.write_text(f"ncols {nx}\nnrows {ny}\nxllcorner {x0!r}\nyllcorner {y0!r}\n"
                    f"cellsize {cell!r}\n" + "\n".join(" ".join(map(str, r)) for r in a) + "\n")
    return path


def test_buildings_are_nodata_in_every_map(tmp_path):
    f = fields()
    f["max_depth"][2, 4] = 50.0                       # the largest depth is on the roof
    f["max_speed"][2, 4] = 60.0
    f["arrival_time"][2, 4] = 3000.0
    plt = plot(tmp_path / "p", f)
    run([str(plt), "--crs", CRS, "--out", str(tmp_path / "all")])
    run([str(plt), "--crs", CRS, "--out", str(tmp_path / "m"),
         "--buildings", str(buildings_asc(tmp_path / "b.asc"))])
    roof = np.zeros((NY, NX), dtype=bool)
    roof[NY - 1 - 2, 4] = roof[NY - 1, 0] = True      # (4, 2) and (0, 0), north first
    for name in fm.MAPS:
        a, _ = read(tmp_path / "all" / f"{name}.tif")
        b, _ = read(tmp_path / "m" / f"{name}.tif")
        assert (b[roof] == -9999.0).all(), name
        assert (b[~roof] == a[~roof]).all(), name
    rec = (tmp_path / "m" / "flood_maps.txt").read_text()
    left = np.where(np.flipud(roof), 0.0, f["max_depth"])
    assert "building_cells 2\n" in rec and f"buildings {(tmp_path / 'b.asc').resolve()}\n" in rec
    assert "wet_cells 19\n" in rec and "wet_area_m2 304.0\n" in rec and "arrived_cells 19\n" in rec
    assert f"max_depth_m {float(left.max())!r}\n" in rec and "last_arrival_s 184.0\n" in rec
    assert "max_speed_mps 1.14" in rec
    assert "\nbuilding" not in (tmp_path / "all" / "flood_maps.txt").read_text()


def test_buildings_of_prepare_rasters(tmp_path):
    """The buildings.asc that prepare_rasters.py writes from a footprint."""
    import json
    import prepare_rasters
    x, y = X0 + 3 * DX, Y0 + 1 * DX                   # cells (3..4, 1)
    ring = [[x, y], [x + 2 * DX, y], [x + 2 * DX, y + DX], [x, y + DX], [x, y]]
    foot = tmp_path / "f.geojson"
    foot.write_text(json.dumps({
        "type": "FeatureCollection",
        "crs": {"type": "name", "properties": {"name": "urn:ogc:def:crs:EPSG::26914"}},
        "features": [{"type": "Feature", "properties": {},
                      "geometry": {"type": "Polygon", "coordinates": [ring]}}]}))
    prepare_rasters.run(prepare_rasters.parse(
        ["--crs", CRS, "--lower", repr(X0), repr(Y0), "--cells", str(NX), str(NY), "--cell", repr(DX),
         "--buildings", str(foot), "--out", str(tmp_path / "r")]), log=lambda m: None)
    run([str(plot(tmp_path / "p")), "--rasters", str(tmp_path / "r" / "rasters.txt"),
         "--buildings", str(tmp_path / "r" / "buildings.asc"), "--out", str(tmp_path / "m")])
    got = np.flipud(read(tmp_path / "m" / "max_depth.tif")[0])
    assert [tuple(c) for c in np.argwhere(got == -9999.0)] == [(1, 3), (1, 4)]


def test_buildings_checks(tmp_path):
    plt = plot(tmp_path / "p")
    b = tmp_path / "b.asc"

    def go():
        run([str(plt), "--crs", CRS, "--out", str(tmp_path / "m"), "--buildings", str(b)])
    for kw in ({"nx": NX + 1}, {"x0": X0 + 1.0}, {"y0": Y0 - DX}, {"cell": 2.0}):
        buildings_asc(b, **kw)
        with pytest.raises(PrepError, match=r"--buildings .*b.asc: .*not the plotfile's 7 x 5"):
            go()
    for h, msg in ((-1.0, r"-1.0 in cell \(4, 2\); every value"),
                   (np.nan, r"nan in cell \(4, 2\); every value")):
        buildings_asc(b, cells=((4, 2, h),))
        with pytest.raises(PrepError, match=msg):
            go()
    buildings_asc(b, cells=[(i, j, 1.0) for i in range(NX) for j in range(NY)])
    with pytest.raises(PrepError, match="every cell is a building cell"):
        go()
    t = buildings_asc(b).read_text()
    for old, new, msg in ((t, "", "needs one ncols, one nrows, one xllcorner"), (t, "x\n", "needs"),
                          ("ncols 7", "ncols inf", "finite"), ("ncols 7", "ncols 7.5", "7.5 x 5 cells"),
                          ("nrows 5", "nrows 4", "35 values for a header of 7 x 4"),
                          ("cellsize 4.0", "cellsize inf", "finite"),
                          ("cellsize 4.0", "cellsize 0", "cells of 0.0"),
                          ("cellsize 4.0", "dx 4.0", "needs one cellsize"),
                          ("cellsize 4.0", "cellsize 4.0\ndx 4 dy 4", "needs one cellsize"),
                          ("nrows 5", "nrows 5\nnrows 5", "once"),
                          ("yllcorner", "yllcenter 1\nyllcorner", "needs one yllcorner"),
                          ("6.5", "roof", "could not convert")):
        assert old in t
        b.write_text(t.replace(old, new))
        with pytest.raises(PrepError, match="--buildings .*b.asc: not an ESRI ASCII grid.*" + msg):
            go()
    b.write_text(t.replace("cellsize 4.0", "cellsize 4.0\nNODATA_value 6.5"))
    with pytest.raises(PrepError, match=r"6.5 in cell \(4, 2\); .*not NODATA_value"):
        go()
    b.unlink()
    with pytest.raises(PrepError, match="--buildings .*b.asc"):
        go()
    assert not (tmp_path / "m").exists()
    buildings_asc(b, cells=())                        # no building on the grid: nothing masked
    go()
    assert "building_cells 0\n" in (tmp_path / "m" / "flood_maps.txt").read_text()


def test_buildings_single_precision_corner(tmp_path):
    y0 = float(np.float32(4787000.2))
    b = buildings_asc(tmp_path / "b.asc", y0=4787000.2)
    run([str(plot(tmp_path / "p4", lo=(X0, y0), size=4)), "--crs", CRS, "--buildings", str(b),
         "--out", str(tmp_path / "m")])
    with pytest.raises(PrepError, match="not the plotfile's"):
        run([str(plot(tmp_path / "p8", lo=(X0, y0))), "--crs", CRS, "--buildings", str(b),
             "--out", str(tmp_path / "m")])


def test_channel_depth(tmp_path):
    f = fields()
    c = np.zeros((NY, NX))
    c[1, :3] = 0.5, 0.75, 1.25                        # within its banks: max_depth 0
    c[1, 4] = 2.0
    f["channel_depth"] = c
    plt = plot(tmp_path / "p", f)
    out = tmp_path / "m"
    _, lines = run([str(plt), "--crs", CRS, "--out", str(out), "--channel-depth"])
    got, r = read(out / "channel_depth.tif")
    assert (got == np.flipud(np.where(c > 0, c, -9999.0)).astype(np.float32)).all()
    assert r.nodata == -9999.0 and r.tags()["map"] == "channel_depth"
    assert r.tags()["note"] == "at time_s, not the largest of the run"
    assert "note" not in read(out / "max_depth.tif")[1].tags()
    rec = (out / "flood_maps.txt").read_text()
    assert "channel_cells_with_water 4\n" in rec and "channel_depth_at_time_max_m 2.0\n" in rec
    assert "arrival_time.tif channel_depth.tif\n" in rec and "6 maps of" in lines[0]
    c[1, 5] = 5e-7                                    # a film at most --wet-depth
    plot(tmp_path / "film", f)
    run([str(tmp_path / "film"), "--crs", CRS, "--out", str(out), "--channel-depth"])
    assert (read(out / "channel_depth.tif")[0] == got).all()
    assert "channel_cells_with_water 4\n" in (out / "flood_maps.txt").read_text()
    c[1, 5] = 0.0
    # an export without it leaves no channel_depth.tif of an earlier plotfile
    run([str(plt), "--crs", CRS, "--out", str(out)])
    assert sorted(q.name for q in out.iterdir()) == sorted(
        ["flood_maps.txt"] + [f"{n}.tif" for n in fm.MAPS])
    assert "\nchannel" not in (out / "flood_maps.txt").read_text()
    # a channel cell cannot be a building cell in FLUME: another run's buildings
    with pytest.raises(PrepError, match=r"p: cell \(4, 1\) holds a channel and a building"):
        run([str(plt), "--crs", CRS, "--out", str(out), "--channel-depth",
             "--buildings", str(buildings_asc(tmp_path / "b.asc", cells=((4, 1, 3.0),)))])
    c[3, 3] = np.nan
    plot(tmp_path / "nan", f)
    with pytest.raises(PrepError, match=r"channel_depth is not finite in cell \(3, 3\)"):
        run([str(tmp_path / "nan"), "--crs", CRS, "--out", str(out), "--channel-depth"])
    run([str(tmp_path / "nan"), "--crs", CRS, "--out", str(out)])   # not read without it
    with pytest.raises(PrepError, match="--channel-depth: .*has no channel_depth"):
        run([str(plot(tmp_path / "none")), "--crs", CRS, "--out", str(out), "--channel-depth"])


def test_buildings_headers_that_flume_reads(tmp_path):
    """NODATA_value with no such cell, cell centres, dx and dy, any case."""
    plt = plot(tmp_path / "p")
    t = buildings_asc(tmp_path / "b.asc").read_text()
    want = None
    for old, new in (("", ""), ("cellsize 4.0", "cellsize 4.0\nNODATA_value -9999"),
                     (f"xllcorner {X0!r}", f"XLLCENTER {X0 + 2!r}"),
                     (f"yllcorner {Y0!r}", f"yllcenter {Y0 + 2!r}"), ("cellsize 4.0", "dx 4\ndy 4")):
        (tmp_path / "b.asc").write_text(t.replace(old, new) if old else t)
        run([str(plt), "--crs", CRS, "--out", str(tmp_path / "m"),
             "--buildings", str(tmp_path / "b.asc")])
        got = read(tmp_path / "m" / "max_depth.tif")[0]
        want = got if want is None else want
        assert (got == want).all() and (got == -9999.0).sum() == 2
    # cells of 4 m by 6 m, as test_rectangular_cells
    h = plt / "Header"
    h.write_text(h.read_text().replace(repr(Y0 + NY * DX), repr(Y0 + NY * 6.0)))
    (tmp_path / "b.asc").write_text(t.replace("cellsize 4.0", "dx 4\ndy 6"))
    run([str(plt), "--crs", CRS, "--out", str(tmp_path / "m"), "--buildings", str(tmp_path / "b.asc")])
    assert (read(tmp_path / "m" / "max_depth.tif")[0] == want).all()
