"""Tests of tools/flume_prep and tools/prepare_rasters.py on synthetic data.

No network: every raster and polygon is made here, with values known in
closed form. Run from the repository: python3 -m pytest tools/tests
"""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

from flume_prep import buildings, fetch, files, landcover, soil, terrain  # noqa: E402
from flume_prep.grid import Grid, PrepError, read_asc, read_table, write_asc  # noqa: E402

import prepare_rasters  # noqa: E402

CRS = "EPSG:26918"


def geotiff(path, a, x0, y1, cell, crs=CRS, nodata=None):
    import rasterio
    from rasterio.transform import from_origin
    with rasterio.open(path, "w", driver="GTiff", width=a.shape[1], height=a.shape[0],
                       count=1, dtype=a.dtype, crs=crs, nodata=nodata,
                       transform=from_origin(x0, y1, cell, cell)) as w:
        w.write(a, 1)
    return path


def polygons(path, items, crs=CRS):
    """GeoJSON of (ring, properties) items, with a 'crs' member for non-WGS 84."""
    feats = [{"type": "Feature", "properties": p,
              "geometry": {"type": "Polygon", "coordinates": rings}} for rings, p in items]
    doc = {"type": "FeatureCollection", "features": feats}
    if crs != "EPSG:4326":
        doc["crs"] = {"type": "name",
                      "properties": {"name": "urn:ogc:def:crs:EPSG::" + crs.split(":")[1]}}
    Path(path).write_text(json.dumps(doc))
    return path


def square(x0, y0, x1, y1):
    return [[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]]


# ---------------------------------------------------------------- grid

def test_grid_checks():
    Grid(CRS, 0.0, 0.0, 4, 3, 2.0)
    for bad in (dict(cell=0.0), dict(cell=-1.0), dict(cell=float("nan")), dict(nx=0),
                dict(ny=2.5), dict(nx=True), dict(x0=float("inf"))):
        kw = dict(crs=CRS, x0=0.0, y0=0.0, nx=4, ny=3, cell=2.0)
        kw.update(bad)
        with pytest.raises(PrepError):
            Grid(**kw)
    with pytest.raises(PrepError, match="projected system in metres"):
        Grid("EPSG:4326", 0.0, 0.0, 4, 3, 2.0)
    with pytest.raises(PrepError, match="projected system in metres"):
        Grid("EPSG:2263", 0.0, 0.0, 4, 3, 2.0)   # New York Long Island, US feet


def test_write_asc_header_and_rows(tmp_path):
    g = Grid(CRS, 500000.0, 4100000.0, 3, 2, 10.0)
    a = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])   # north row first
    write_asc(tmp_path / "a.asc", a, g, "%g")
    text = (tmp_path / "a.asc").read_text().split("\n")
    assert text[:5] == ["ncols 3", "nrows 2", "xllcorner 500000.0", "yllcorner 4100000.0",
                        "cellsize 10.0"]
    assert text[5] == "1 2 3"
    head, b = read_asc(tmp_path / "a.asc")
    assert (b == a).all()
    with pytest.raises(PrepError, match="not finite"):
        write_asc(tmp_path / "b.asc", np.array([[1.0, np.nan, 3.0], [4, 5, 6]]), g, "%g")
    with pytest.raises(PrepError, match="values for a grid"):
        write_asc(tmp_path / "b.asc", a.T, g, "%g")


def test_read_table(tmp_path):
    p = tmp_path / "t.csv"
    p.write_text("# a comment\nclass,manning\n11, 0.03\n\n21,0.05\n")
    assert read_table(p, "class", "manning", int, 0.0, "t") == {11: 0.03, 21: 0.05}
    for body, msg in (("klass,manning\n11,0.03\n", "first line"),
                      ("class,manning\n11,0.03\n11,0.04\n", "given twice"),
                      ("class,manning\n11,-0.01\n", "at least 0"),
                      ("class,manning\n11,nan\n", "finite"),
                      ("class,manning\n11,x\n", "not a class"),
                      ("class,manning\n11,0.03,1\n", "3 columns"),
                      ("class,manning\n", "no rows")):
        p.write_text(body)
        with pytest.raises(PrepError, match=msg):
            read_table(p, "class", "manning", int, 0.0, "t")
    p.write_text("texture,conductivity\n Sandy Loam ,10\n")
    assert read_table(p, "texture", "conductivity", str, 0.0, "t") == {"sandy loam": 10.0}


# ---------------------------------------------------------------- terrain

def plane(x, y):
    return 2.0 + 0.03 * x - 0.02 * y


def test_bed_block_mean_of_a_plane(tmp_path):
    # 1 m raster from (100, 200) with 3 m around a grid of 4 x 3 cells of 2 m:
    # the mean of the 2 x 2 cells of a plane is the plane at the cell centre.
    g = Grid(CRS, 103.0, 203.0, 4, 3, 2.0)
    xs = 100.0 + np.arange(14) + 0.5
    ys = 200.0 + 12 - np.arange(12) - 0.5
    x, y = np.meshgrid(xs, ys)
    src = geotiff(tmp_path / "dem.tif", plane(x, y), 100.0, 212.0, 1.0)
    bed, how = terrain.bed_from_raster(g, src)
    cx, cy = g.centres()
    assert how == "mean of 2 x 2 raster cells"
    assert np.abs(bed - plane(cx, cy)).max() < 1e-12


def test_bed_block_mean_uses_the_right_cells(tmp_path):
    # one raster cell of 1 m holds 4.0: only the grid cell over it moves, by 1.
    g = Grid(CRS, 0.0, 0.0, 3, 2, 2.0)
    a = np.zeros((4, 6))
    a[1, 3] = 4.0          # row 1 from the north, column 3: grid cell row 0, column 1
    bed, _ = terrain.bed_from_raster(g, geotiff(tmp_path / "d.tif", a, 0.0, 4.0, 1.0))
    want = np.zeros((2, 3))
    want[0, 1] = 1.0
    assert (bed == want).all()


def test_bed_resampled_when_not_aligned(tmp_path):
    # a raster half a cell off the grid: area-weighted average of a plane is
    # still the plane at the centre (to the float32 of the raster)
    g = Grid(CRS, 103.0, 203.0, 4, 3, 2.0)
    xs = 100.5 + np.arange(14) + 0.5
    ys = 200.5 + 12 - np.arange(12) - 0.5
    x, y = np.meshgrid(xs, ys)
    src = geotiff(tmp_path / "dem.tif", plane(x, y).astype(np.float32), 100.5, 212.5, 1.0)
    bed, how = terrain.bed_from_raster(g, src)
    cx, cy = g.centres()
    assert how.startswith("area-weighted")
    assert np.abs(bed - plane(cx, cy)).max() < 1e-5


def test_bed_stops_on_missing_data(tmp_path):
    g = Grid(CRS, 0.0, 0.0, 3, 2, 2.0)
    a = np.zeros((4, 6), dtype=np.float32)
    a[3, 5] = -9999.0
    with pytest.raises(PrepError, match="1 grid cells have no elevation"):
        terrain.bed_from_raster(g, geotiff(tmp_path / "d.tif", a, 0.0, 4.0, 1.0, nodata=-9999.0))
    a[3, 5] = -3.4e38       # 3DEP's fill without a no-data tag
    with pytest.raises(PrepError, match="1 grid cells"):
        terrain.bed_from_raster(g, geotiff(tmp_path / "e.tif", a, 0.0, 4.0, 1.0))
    # misaligned path: the missing cell is still refused
    a[3, 5] = np.nan
    with pytest.raises(PrepError, match="grid cells have no elevation"):
        terrain.bed_from_raster(g, geotiff(tmp_path / "f.tif", a, 0.0, 4.5, 1.0))
    # a raster that does not hold the grid
    with pytest.raises(PrepError, match="hold the whole grid"):
        terrain.bed_from_raster(Grid(CRS, 0.0, 0.0, 4, 2, 2.0),
                                geotiff(tmp_path / "g.tif", np.zeros((4, 6), np.float32),
                                        0.0, 4.0, 1.0))


def test_bed_integer_raster_with_no_data(tmp_path):
    g = Grid(CRS, 0.0, 0.0, 3, 2, 2.0)
    a = np.arange(24, dtype=np.int16).reshape(4, 6)
    bed, _ = terrain.bed_from_raster(g, geotiff(tmp_path / "i.tif", a, 0.0, 4.0, 1.0,
                                                nodata=-32768))
    assert bed[0, 0] == pytest.approx((0 + 1 + 6 + 7) / 4.0)
    a[0, 0] = -32768
    with pytest.raises(PrepError, match="1 grid cells"):
        terrain.bed_from_raster(g, geotiff(tmp_path / "j.tif", a, 0.0, 4.0, 1.0,
                                           nodata=-32768))


def test_bed_in_feet_needs_a_scale(tmp_path):
    # a raster on New York Long Island state plane (US feet), values 100 (ft)
    from pyproj import Transformer
    g = Grid(CRS, 585400.0, 4502900.0, 3, 2, 10.0)
    t = Transformer.from_crs(CRS, "EPSG:2263", always_xy=True)
    x0, y0 = t.transform(585300.0, 4502800.0)
    a = np.full((200, 200), 100.0, np.float32)
    src = geotiff(tmp_path / "ft.tif", a, x0 - 50.0, y0 + 1000.0, 5.0, crs="EPSG:2263")
    with pytest.raises(PrepError, match="US survey foot.*give --bed-z-scale"):
        terrain.bed_from_raster(g, src)
    bed, _ = terrain.bed_from_raster(g, src, 0.3048)
    assert np.allclose(bed, 30.48)
    with pytest.raises(PrepError, match="--bed-z-scale must be"):
        terrain.bed_from_raster(g, src, 0.0)
    # metres on the map but feet in the band unit
    import rasterio
    m = geotiff(tmp_path / "u.tif", np.zeros((4, 6), np.float32), 585400.0, 4502920.0, 10.0)
    with rasterio.open(m, "r+") as w:
        w.units = ("ft",)
    with pytest.raises(PrepError, match="band unit is 'ft'"):
        terrain.bed_from_raster(g, m)


def test_bed_from_a_coarser_raster_is_bilinear(tmp_path):
    # 10 m cells of a plane under a grid of 2 m: bilinear is exact on a plane,
    # where an area-weighted average would copy each 10 m cell 5 times (steps)
    g = Grid(CRS, 20.0, 20.0, 25, 10, 2.0)
    xs = np.arange(10) * 10.0 + 5.0
    ys = 100.0 - np.arange(10) * 10.0 - 5.0
    x, y = np.meshgrid(xs, ys)
    src = geotiff(tmp_path / "c.tif", plane(x, y), 0.0, 100.0, 10.0)
    bed, how = terrain.bed_from_raster(g, src)
    cx, cy = g.centres()
    assert how.startswith("bilinear")
    assert np.abs(bed - plane(cx, cy)).max() < 1e-9
    a = plane(x, y)
    a[5, 4] = np.nan       # the cell 40-50 x 40-50: grid cells within 10 m of its centre use it
    with pytest.raises(PrepError, match="grid cells have no elevation"):
        terrain.bed_from_raster(g, geotiff(tmp_path / "h.tif", a, 0.0, 100.0, 10.0))


def test_tiles():
    assert fetch.tiles(10, 8000) == [(0, 10)]
    assert fetch.tiles(8000, 8000) == [(0, 8000)]
    t = fetch.tiles(16001, 8000)
    assert t == [(0, 8000), (8000, 8000), (16000, 1)]
    assert len(t) == 3 and sum(c for _, c in t) == 16001
    assert all(c <= 8000 for _, c in t)
    assert all(t[k][0] + t[k][1] == t[k + 1][0] for k in range(len(t) - 1))


# ---------------------------------------------------------------- buildings

def test_footprints_on_centres_heights_and_holes(tmp_path):
    # cells of 1 m from (0, 0), 10 x 10. Footprint A: 2.0 to 6.0 in x and y
    # (centres 2.5..5.5: 4 x 4 cells) with a hole 3.0 to 5.0 (2 x 2 cells),
    # 30 ft. Footprint B overlaps A's east column, 10 m. C has no height.
    g = Grid(CRS, 0.0, 0.0, 10, 10, 1.0)
    src = polygons(tmp_path / "b.geojson", [
        ([square(2, 2, 6, 6), square(3, 3, 5, 5)], {"h": 30.0}),
        ([square(5.2, 2, 8, 4)], {"h": 32.8084}),
        ([square(0.2, 8.2, 1.8, 9.8)], {"h": None}),
    ])
    geoms, h, no_height = buildings.read_footprints(src, g, "h", 0.3048, 3.0)
    assert no_height == 1
    assert np.allclose(sorted(h), [3.0, 9.144, 10.0])
    out, hit = buildings.rasterize(g, geoms, h)
    assert hit == 3
    north = out[::-1]           # [j, i] from the south
    a_cells = [(j, i) for j in range(2, 6) for i in range(2, 6) if not (3 <= j < 5 and 3 <= i < 5)]
    for j, i in a_cells:
        want = 10.0 if (i == 5 and j in (2, 3)) else 9.144
        assert north[j, i] == pytest.approx(want), (j, i)
    assert (north[3:5, 3:5] == 0).all()          # the hole
    assert north[8, 0] == pytest.approx(3.0) and north[9, 1] == pytest.approx(3.0)
    assert np.allclose(north[2:4, 6:8], 10.0, rtol=1e-6)
    assert int((out > 0).sum()) == 12 + 2 * 2 + 4   # A less hole, B's own cells, C


def test_footprints_from_longitude_latitude_and_mask(tmp_path):
    from pyproj import Transformer
    g = Grid(CRS, 585400.0, 4502900.0, 20, 20, 2.0)
    to_ll = Transformer.from_crs(CRS, 4326, always_xy=True)
    ring = [list(to_ll.transform(585400.0 + x, 4502900.0 + y))
            for x, y in square(10.1, 10.1, 17.9, 13.9)]
    src = polygons(tmp_path / "ll.geojson", [([ring], {})], crs="EPSG:4326")
    geoms, h, _ = buildings.read_footprints(src, g)
    out, hit = buildings.rasterize(g, geoms, h)
    assert hit == 1 and set(np.unique(out)) == {0.0, 1.0}
    assert int(out.sum()) == 4 * 2          # centres 11, 13, 15, 17 by 11, 13


def test_footprint_centre_on_an_edge_is_a_building(tmp_path):
    # cells of 10 m from (0, 0): centres 5, 15, 25. The square 5-15 has four
    # centres on its edges and none inside; all four are buildings, and the
    # footprint counts as holding a centre.
    g = Grid(CRS, 0.0, 0.0, 3, 3, 10.0)
    from shapely.geometry import box
    out, hit = buildings.rasterize(g, [box(5, 5, 15, 15)], np.array([1.0]))
    assert hit == 1
    assert out.tolist() == [[0, 0, 0], [1, 1, 0], [1, 1, 0]]
    out, hit = buildings.rasterize(g, [box(5.5, 5.5, 14.5, 14.5)], np.array([1.0]))
    assert hit == 0 and not out.any()


def test_footprints_none_over_the_grid(tmp_path):
    g = Grid(CRS, 0.0, 0.0, 4, 4, 1.0)
    far = polygons(tmp_path / "f.geojson", [([square(50, 50, 60, 60)], {"h": 5})])
    with pytest.raises(PrepError, match="no footprint over the grid"):
        buildings.read_footprints(far, g, "h")
    empty = polygons(tmp_path / "e.geojson", [])
    with pytest.raises(PrepError, match="no polygons in the file"):
        buildings.read_footprints(empty, g, "h")


def test_footprint_option_checks(tmp_path):
    g = Grid(CRS, 0.0, 0.0, 4, 4, 1.0)
    src = polygons(tmp_path / "b.geojson", [([square(1, 1, 3, 3)], {"h": 0})])
    with pytest.raises(PrepError, match="give --min-height"):
        buildings.read_footprints(src, g, "h")
    with pytest.raises(PrepError, match="not a field"):
        buildings.read_footprints(src, g, "height")
    with pytest.raises(PrepError, match="--height-scale"):
        buildings.read_footprints(src, g, "h", 0.0, 3.0)
    with pytest.raises(PrepError, match="--min-height"):
        buildings.read_footprints(src, g, "h", 1.0, -1.0)
    with pytest.raises(PrepError, match="needs --height-field"):
        buildings.read_footprints(src, g, None, 1.0, 3.0)


def test_fill_gaps():
    h = np.zeros((5, 7))
    h[:, 0:3] = 8.0
    h[:, 4:7] = 5.0
    h[0, 3] = 6.0        # the slit at column 3 is 4 cells, shut in except to the south edge
    out, closed = buildings.fill_gaps(h, 5)        # it touches the edge: left open
    assert closed == 0 and (out == h).all()
    out, closed = buildings.fill_gaps(h, 5, close_at_edge=True)
    assert closed == 4 and (out[1:, 3] == 5.0).all()
    out, closed = buildings.fill_gaps(h, 4, close_at_edge=True)   # 4 is not below 4
    assert closed == 0 and (out == h).all()
    inner = np.full((6, 7), 4.0)
    inner[2:4, 2:5] = 0.0                          # a court of 6 cells, inside
    inner[2, 1] = 2.5                              # the lowest building beside it
    out, closed = buildings.fill_gaps(inner, 7)
    assert closed == 6 and (out[2:4, 2:5] == 2.5).all()
    out, closed = buildings.fill_gaps(h, 0)
    assert closed == 0
    open_field = np.zeros((3, 3))
    assert buildings.fill_gaps(open_field, 100)[1] == 0      # no building beside it
    with pytest.raises(PrepError, match="--gap-cells"):
        buildings.fill_gaps(h, -1)


# ---------------------------------------------------------------- land cover

def test_classes_take_the_cell_that_holds_the_centre(tmp_path):
    # raster of 30 m from (0, 90): classes 11 21 / 22 23 / 41 42 by rows.
    a = np.array([[11, 21, 31], [22, 23, 24], [41, 42, 43]], dtype=np.uint8)
    src = geotiff(tmp_path / "lc.tif", a, 0.0, 90.0, 30.0, nodata=0)
    g = Grid(CRS, 0.0, 0.0, 9, 9, 10.0)
    cls, how = landcover.classes_on_grid(g, src)
    assert how == "cell that holds the centre"
    assert (cls == np.kron(a, np.ones((3, 3), dtype=int))).all()


def test_classes_centre_rule_when_cells_straddle(tmp_path):
    # cells of 20 m from x = 5 over classes of 30 m: the cell 25-45 is 5 m
    # over class 10 and 15 m over 20, its centre (35) in 20. GDAL's mode
    # gives 10 there; the centre rule of FLUME gives 20.
    src = geotiff(tmp_path / "lc.tif", np.array([[10, 20, 30]], np.uint8), 0.0, 30.0, 30.0,
                  nodata=0)
    cls, _ = landcover.classes_on_grid(Grid(CRS, 5.0, 5.0, 4, 1, 20.0), src)
    assert cls.tolist() == [[10, 20, 20, 30]]


def test_classes_centre_on_a_north_south_edge_goes_north(tmp_path):
    # cells of 20 m from y = 20 over classes of 30 m: the centre y = 30 lies
    # on the edge between class 2 (30-60) and class 3 (0-30); FLUME takes the
    # cell above, class 2.
    src = geotiff(tmp_path / "lc.tif", np.array([[1], [2], [3]], np.uint8), 0.0, 90.0, 30.0,
                  nodata=0)
    cls, _ = landcover.classes_on_grid(Grid(CRS, 10.0, 20.0, 1, 3, 20.0), src)
    assert cls.tolist() == [[1], [2], [2]]     # centres 70, 50, 30


def test_classes_mode_on_a_coarse_grid(tmp_path):
    a = np.array([[11, 11, 21, 21], [11, 22, 21, 21], [41, 41, 81, 82], [41, 42, 82, 82]],
                 dtype=np.uint8)
    src = geotiff(tmp_path / "lc.tif", a, 0.0, 120.0, 30.0, nodata=0)
    g = Grid(CRS, 0.0, 0.0, 2, 2, 60.0)
    cls, how = landcover.classes_on_grid(g, src)
    assert how.startswith("class of the largest area")
    assert (cls == np.array([[11, 21], [41, 82]])).all()


def test_classes_tie_goes_to_the_lowest(tmp_path):
    """Cells of 100 m on classes of 30 m: areas counted on cells of 10 m, whole
    numbers, so a tie is exact; GDAL's fractions of a tie differ by round-off."""
    kinds = np.array([11, 41, 81])
    k = np.random.default_rng(3).choice(kinds, size=(120, 120)).astype(np.uint8)
    src = geotiff(tmp_path / "lc.tif", k, 0.0, 3600.0, 30.0)
    cls, how = landcover.classes_on_grid(Grid(CRS, 0.0, 0.0, 36, 36, 100.0), src)
    assert how == "class of the largest area"
    fine = np.kron(k, np.ones((3, 3), int)).reshape(36, 10, 36, 10)
    area = np.stack([(fine == q).sum(axis=(1, 3)) for q in kinds])
    top = np.sort(area, axis=0)
    assert (top[-1] == top[-2]).sum() >= 10
    assert (cls == kinds[np.argmax(area, axis=0)]).all()


def test_classes_largest_area_on_a_grid_moved_off_the_raster(tmp_path):
    # 2 x 2 cells of 30 m moved 0.1 m north-west over a 2 x 2 block of
    # class 42 in class 11: each grid cell is 99.3 % (or more) class 42.
    # GDAL's mode, used until PF-02, counted each touched raster cell once
    # and gave [[11, 11], [11, 42]].
    a = np.full((6, 6), 11, np.uint8)
    a[1:3, 2:4] = 42
    src = geotiff(tmp_path / "lc.tif", a, 0.0, 180.0, 30.0, nodata=0)
    cls, how = landcover.classes_on_grid(Grid(CRS, 59.9, 90.1, 2, 2, 30.0), src)
    assert how == "class of the largest area"
    assert cls.tolist() == [[42, 42], [42, 42]]


def test_classes_stop_on_no_data_and_outside(tmp_path):
    a = np.array([[11, 0], [21, 22]], dtype=np.uint8)
    src = geotiff(tmp_path / "lc.tif", a, 0.0, 60.0, 30.0, nodata=0)
    with pytest.raises(PrepError, match="9 grid cells read no data"):
        landcover.classes_on_grid(Grid(CRS, 0.0, 0.0, 6, 6, 10.0), src)
    # a coarse cell that covers some no-data stops too
    with pytest.raises(PrepError, match="1 grid cells read no data, cover some"):
        landcover.classes_on_grid(Grid(CRS, 0.0, 0.0, 1, 1, 60.0), src)
    with pytest.raises(PrepError, match="outside"):
        landcover.classes_on_grid(Grid(CRS, 0.0, 0.0, 3, 3, 10.0),
                                  geotiff(tmp_path / "s.tif", np.full((1, 1), 11, np.uint8),
                                          0.0, 30.0, 15.0, nodata=0))
    with pytest.raises(PrepError, match="not classes"):
        landcover.classes_on_grid(Grid(CRS, 0.0, 0.0, 3, 3, 10.0),
                                  geotiff(tmp_path / "f.tif", np.ones((2, 2), np.float32),
                                          0.0, 60.0, 30.0))


def test_manning_table(tmp_path):
    t = tmp_path / "n.csv"
    t.write_text("class,manning\n11,0.03\n21,0.05\n")
    n = landcover.manning_from_table(np.array([[11, 21], [21, 11]]), t)
    assert (n == np.array([[0.03, 0.05], [0.05, 0.03]])).all()
    with pytest.raises(PrepError, match=r"no row for '22' \(3 cells\), '23' \(1 cells\)"):
        landcover.manning_from_table(np.array([[11, 22], [22, 22], [23, 21]]), t)


def test_canopy_table(tmp_path):
    t = tmp_path / "c.csv"
    t.write_text("class,capacity\n11,0\n41,2.5\n")
    c = landcover.canopy_from_table(np.array([[11, 41], [41, 11]]), t)
    assert (c == np.array([[0.0, 2.5], [2.5, 0.0]])).all()
    with pytest.raises(PrepError, match=r"--canopy-table .*no row for '42' \(1 cells\)"):
        landcover.canopy_from_table(np.array([[11, 42]]), t)
    for text, msg in (("class,manning\n11,0\n", "first line must be 'class,capacity'"),
                      ("class,capacity\n11,-1\n", "--canopy-table .*capacity -1 of '11'"),
                      ("class,capacity\n11,inf\n", "finite")):
        t.write_text(text)
        with pytest.raises(PrepError, match=msg):
            landcover.canopy_from_table(np.array([[11]]), t)


# ---------------------------------------------------------------- soil

def test_dominant_keys():
    rows = [
        # urban land dominates with no texture class: the description is the key
        dict(mukey=1, cokey=10, comppct_r=92, compname="Urban land",
             texdesc="Cemented material", texcl=None),
        dict(mukey=1, cokey=11, comppct_r=8, compname="Greenbelt", texdesc="Loam", texcl="Loam"),
        # a tie goes to the smaller cokey
        dict(mukey=2, cokey=21, comppct_r=50, compname="B", texdesc="Silt loam",
             texcl="Silt loam"),
        dict(mukey=2, cokey=20, comppct_r=50, compname="A", texdesc="Gravelly sandy loam",
             texcl="Sandy loam"),
        # no surface horizon
        dict(mukey=3, cokey=30, comppct_r=100, compname="Water", texdesc=None, texcl=None),
        # two classes in one group
        dict(mukey=4, cokey=40, comppct_r="85", compname="M", texdesc="x", texcl="Silt"),
        dict(mukey=4, cokey=40, comppct_r="85", compname="M", texdesc="x", texcl="Loam"),
    ]
    k = soil.dominant_keys(rows)
    assert k["1"][0] == "cemented material" and k["1"][1] == "Urban land"
    assert k["2"][0] == "sandy loam" and k["2"][1] == "A"
    assert k["3"][0] == "none"
    assert k["4"][0] == "loam / silt"


def test_soil_keys_and_conductivity(tmp_path):
    g = Grid(CRS, 0.0, 0.0, 4, 2, 1.0)
    src = polygons(tmp_path / "s.geojson", [
        ([square(0, 0, 2, 2)], {"key": "Sandy loam"}),
        ([square(2, 0, 3, 2)], {"key": "cemented material"}),
    ])
    with pytest.raises(PrepError, match="2 grid cells are in no polygon"):
        soil.keys_on_grid(g, src, "key")
    ids, names, empty = soil.keys_on_grid(g, src, "key", "none")
    assert empty == 2
    assert names == ["cemented material", "none", "sandy loam"]
    assert [[names[n] for n in row] for row in ids.tolist()] == \
        [["sandy loam", "sandy loam", "cemented material", "none"]] * 2
    t = tmp_path / "k.csv"
    t.write_text("texture,conductivity\nsandy loam,10.9\ncemented material,0\nnone,0\n"
                 "clay,0.3\n")
    k = soil.conductivity_from_table(ids, names, t)
    assert k.tolist() == [[10.9, 10.9, 0.0, 0.0]] * 2
    t.write_text("texture,conductivity\nsandy loam,10.9\n")
    with pytest.raises(PrepError, match=r"no row for 'cemented material' \(2 cells\), "
                                        r"'none' \(2 cells\)"):
        soil.conductivity_from_table(ids, names, t)
    with pytest.raises(PrepError, match="not a field"):
        soil.keys_on_grid(g, src, "texture")


def test_soil_stops_on_null_keys_and_on_another_area(tmp_path):
    g = Grid(CRS, 0.0, 0.0, 4, 2, 1.0)
    src = polygons(tmp_path / "n.geojson", [([square(0, 0, 2, 2)], {"key": "loam"}),
                                            ([square(2, 0, 4, 2)], {"key": None})])
    with pytest.raises(PrepError, match="1 polygons .* have no key"):
        soil.keys_on_grid(g, src, "key", "none")
    far = polygons(tmp_path / "f.geojson", [([square(50, 50, 60, 60)], {"key": "loam"})])
    with pytest.raises(PrepError, match="no grid cell is in a polygon"):
        soil.keys_on_grid(g, far, "key", "none")


# ---------------------------------------------------------------- command line

def run_cli(tmp_path, *extra):
    base = ["--crs", CRS, "--lower", "103", "203", "--cells", "4", "3", "--cell", "2",
            "--out", str(tmp_path / "out")]
    return prepare_rasters.run(prepare_rasters.parse(base + list(extra)), log=lambda m: None)


def test_cli_end_to_end(tmp_path):
    xs = 100.0 + np.arange(14) + 0.5
    ys = 200.0 + 12 - np.arange(12) - 0.5
    x, y = np.meshgrid(xs, ys)
    dem = geotiff(tmp_path / "dem.tif", plane(x, y), 100.0, 212.0, 1.0)
    lc = geotiff(tmp_path / "lc.tif", np.array([[21, 22], [23, 24]], np.uint8),
                 99.0, 213.0, 6.0, nodata=0)
    bld = polygons(tmp_path / "b.geojson", [([square(104.5, 203.5, 106.5, 205.5)], {"h": 20})])
    sl = polygons(tmp_path / "s.geojson", [([square(100, 200, 120, 220)], {"tex": "Loam"})])
    (tmp_path / "n.csv").write_text("class,manning\n21,0.02\n22,0.03\n23,0.04\n24,0.05\n")
    (tmp_path / "k.csv").write_text("texture,conductivity\nloam,3.4\n")
    out = run_cli(tmp_path, "--bed", str(dem), "--buildings", str(bld), "--height-field", "h",
                  "--landcover", str(lc), "--manning-table", str(tmp_path / "n.csv"),
                  "--soil", str(sl), "--soil-field", "tex",
                  "--conductivity-table", str(tmp_path / "k.csv"))
    for name in ("bed.asc", "buildings.asc", "landcover.asc", "manning.asc", "soil.asc",
                 "soil_keys.txt", "conductivity.asc", "rasters.inputs", "rasters.txt"):
        assert (out / name).is_file(), name
    _, bed = read_asc(out / "bed.asc")
    g = Grid(CRS, 103.0, 203.0, 4, 3, 2.0)
    cx, cy = g.centres()
    assert np.abs(bed - plane(cx, cy)).max() < 1e-4        # written with 4 decimals
    _, b = read_asc(out / "buildings.asc")
    assert b.tolist() == [[0, 0, 0, 0], [0, 0, 0, 0], [0, 20, 0, 0]]
    _, n = read_asc(out / "manning.asc")
    # lc cells of 6 m: x 99-105 | 105-111; y 213-207 | 207-201; centres off the edges
    assert n.tolist() == [[0.02, 0.03, 0.03, 0.03], [0.04, 0.05, 0.05, 0.05],
                          [0.04, 0.05, 0.05, 0.05]]
    _, lc_on_grid = read_asc(out / "landcover.asc")
    assert lc_on_grid.tolist() == [[21, 22, 22, 22], [23, 24, 24, 24], [23, 24, 24, 24]]
    _, s = read_asc(out / "soil.asc")
    assert (s == 0).all()
    assert (out / "soil_keys.txt").read_text().splitlines()[1:] == ["0 loam"]
    _, k = read_asc(out / "conductivity.asc")
    assert (k == 3.4).all()
    report = (out / "rasters.txt").read_text()
    for line in ("building_cells 1\n", "landcover_class 24 cells 6\n",
                 "soil_key 'loam' cells 12\n", "bed_method mean of 2 x 2 raster cells\n"):
        assert line in report, line
    deck = (out / "rasters.inputs").read_text()
    assert "flume.prob_lo = 103.0 203.0\nflume.prob_hi = 111.0 209.0\nflume.n_cell = 4 3\n" in deck
    for key in ("flume.bed.file", "flume.buildings.file", "flume.friction.manning_file",
                "flume.infiltration.green_ampt.conductivity_file"):
        assert key in deck
    assert "flume.buildings.height" not in deck


def test_cli_canopy(tmp_path):
    """The classes of test_cli_end_to_end; a building cell has no canopy."""
    lc = geotiff(tmp_path / "lc.tif", np.array([[21, 22], [23, 24]], np.uint8),
                 99.0, 213.0, 6.0, nodata=0)
    (tmp_path / "c.csv").write_text("class,capacity\n21,0\n22,0.5\n23,1.25\n24,2\n")
    args = ["--landcover", str(lc), "--canopy-table", str(tmp_path / "c.csv")]
    out = run_cli(tmp_path, *args)
    _, c = read_asc(out / "canopy.asc")
    assert c.tolist() == [[0, 0.5, 0.5, 0.5], [1.25, 2, 2, 2], [1.25, 2, 2, 2]]
    deck, rep = (out / "rasters.inputs").read_text(), (out / "rasters.txt").read_text()
    assert f"\nflume.interception.capacity_file = \"{(out / 'canopy.asc').resolve()}\"\n" in deck
    assert "canopy_capacity_mm_max 2\n" in rep and "canopy_building" not in rep
    assert not (out / "manning.asc").exists()
    bld = polygons(tmp_path / "b.geojson", [([square(104.5, 203.5, 106.5, 205.5)], {}),
                                            ([square(103, 207, 105, 209)], {})])   # of class 21
    run_cli(tmp_path, *args, "--buildings", str(bld))
    _, c = read_asc(out / "canopy.asc")
    assert c.tolist() == [[0, 0.5, 0.5, 0.5], [1.25, 2, 2, 2], [1.25, 0, 2, 2]]
    assert "canopy_building_cells_set_to_0 1\n" in (out / "rasters.txt").read_text()


def test_cli_that_stops_leaves_out_as_it_was(tmp_path):
    xs = 100.0 + np.arange(14) + 0.5
    ys = 200.0 + 12 - np.arange(12) - 0.5
    x, y = np.meshgrid(xs, ys)
    dem = geotiff(tmp_path / "dem.tif", plane(x, y), 100.0, 212.0, 1.0)
    out = run_cli(tmp_path, "--bed", str(dem))
    before = {f.name: f.read_bytes() for f in out.iterdir()}
    assert set(before) == {"bed.asc", "rasters.inputs", "rasters.txt"}
    # a second run on another bed that stops at the soil, after its bed.asc
    dem2 = geotiff(tmp_path / "dem2.tif", plane(x, y) + 1.0, 100.0, 212.0, 1.0)
    far = polygons(tmp_path / "f.geojson", [([square(500, 500, 600, 600)], {"tex": "Loam"})])
    with pytest.raises(PrepError, match="no grid cell is in a polygon"):
        run_cli(tmp_path, "--bed", str(dem2), "--soil", str(far), "--soil-field", "tex")
    assert {f.name: f.read_bytes() for f in out.iterdir()} == before
    # the same run with the soil on the grid replaces the set
    sl = polygons(tmp_path / "s.geojson", [([square(100, 200, 120, 220)], {"tex": "Loam"})])
    run_cli(tmp_path, "--bed", str(dem2), "--soil", str(sl), "--soil-field", "tex")
    assert sorted(f.name for f in out.iterdir()) == ["bed.asc", "rasters.inputs", "rasters.txt",
                                                     "soil.asc", "soil_keys.txt"]
    assert (out / "bed.asc").read_bytes() != before["bed.asc"]


def test_cli_mask_mode_makes_flume_ask_for_the_height(tmp_path):
    bld = polygons(tmp_path / "b.geojson", [([square(104.5, 203.5, 106.5, 205.5)], {})])
    out = run_cli(tmp_path, "--buildings", str(bld))
    _, b = read_asc(out / "buildings.asc")
    assert b.tolist() == [[0, 0, 0, 0], [0, 0, 0, 0], [0, 1, 0, 0]]
    # a value FLUME cannot read as a number, so the run stops until it is set
    assert "\nflume.buildings.height = SET_BUILDING_HEIGHT\n" in \
        (out / "rasters.inputs").read_text()


def test_cli_stops_on_heights_written_as_zero(tmp_path):
    bld = polygons(tmp_path / "b.geojson", [([square(104.5, 203.5, 106.5, 205.5)], {"h": 1})])
    with pytest.raises(PrepError, match="1 building cells are lower than 0.005 m"):
        run_cli(tmp_path, "--buildings", str(bld), "--height-field", "h",
                "--height-scale", "0.004")


def test_cli_refuses_downloads_of_another_grid(tmp_path):
    data = tmp_path / "data"
    data.mkdir()
    xs = 100.0 + np.arange(14) + 0.5
    ys = 200.0 + 12 - np.arange(12) - 0.5
    x, y = np.meshgrid(xs, ys)
    dem = geotiff(data / "dem_3dep.tif", plane(x, y), 100.0, 212.0, 1.0)
    args = ("--data", str(data), "--bed", "3dep")
    with pytest.raises(PrepError, match="no record of its download"):
        run_cli(tmp_path, *args)
    other = Grid(CRS, 100.0, 200.0, 4, 3, 2.0)
    fetch.record(dem, other, source="3dep", dem_cell=1.0)
    with pytest.raises(PrepError, match="downloaded for another grid"):
        run_cli(tmp_path, *args)
    g = Grid(CRS, 103.0, 203.0, 4, 3, 2.0)
    fetch.record(dem, g, source="3dep", dem_cell=0.5)
    with pytest.raises(PrepError, match="another grid or request"):
        run_cli(tmp_path, *args)
    fetch.record(dem, g, source="3dep", dem_cell=1.0)
    out = run_cli(tmp_path, *args)
    assert "bed_vertical_datum NAVD88" in (out / "rasters.txt").read_text()


def test_nlcd_download_writes_its_record(tmp_path, monkeypatch):
    g = Grid(CRS, 103.0, 203.0, 4, 3, 2.0)
    lc = geotiff(tmp_path / "lc.tif", np.array([[21, 22], [23, 24]], np.uint8),
                 99.0, 213.0, 6.0, nodata=0)
    monkeypatch.setattr(fetch, "_open", lambda url, data=None: lc.read_bytes())
    fetch.nlcd(g, 2019, tmp_path / "nlcd_2019.tif", log=lambda m: None)
    fetch.check_record(tmp_path / "nlcd_2019.tif", g, "t", source="nlcd", year=2019)
    with pytest.raises(PrepError, match="another grid or request"):
        fetch.check_record(tmp_path / "nlcd_2019.tif", g, "t", source="nlcd", year=2021)
    monkeypatch.setattr(fetch, "_open", lambda url, data=None: b"<html>busy</html>")
    with pytest.raises(PrepError, match="did not return a GeoTIFF"):
        fetch.nlcd(g, 2019, tmp_path / "x.tif", log=lambda m: None)


def test_failed_downloads_leave_the_old_file_and_record(tmp_path, monkeypatch):
    g = Grid(CRS, 103.0, 203.0, 4, 3, 2.0)
    lc = geotiff(tmp_path / "lc.tif", np.array([[21, 22], [23, 24]], np.uint8),
                 99.0, 213.0, 6.0, nodata=0)
    monkeypatch.setattr(fetch, "_open", lambda url, data=None: lc.read_bytes())
    path = tmp_path / "nlcd_2019.tif"
    fetch.nlcd(g, 2019, path, log=lambda m: None)
    old = path.read_bytes()

    class Full:      # a disk that fills after a few bytes
        def __init__(self, f):
            self.f = f

        def write(self, b):
            self.f.write(b[:10])
            raise OSError(28, "No space left on device")

    real_part = fetch._write_part
    monkeypatch.setattr(fetch, "_write_part",
                        lambda part, p, write, mode: real_part(part, p, lambda f: write(Full(f)),
                                                               mode))
    monkeypatch.setattr(fetch, "_open", lambda url, data=None: b"II*\x00" + b"\x01" * 100)
    with pytest.raises(OSError, match="No space"):
        fetch.nlcd(g, 2019, path, log=lambda m: None)
    assert path.read_bytes() == old and not list(tmp_path.glob("part.*"))
    fetch.check_record(path, g, "t", source="nlcd", year=2019)
    # a run that stops after the new file, before its record: no record left
    monkeypatch.setattr(fetch, "_write_part", real_part)
    monkeypatch.setattr(fetch, "_open", lambda url, data=None: lc.read_bytes())
    real_record = fetch.record
    monkeypatch.setattr(fetch, "record", lambda *a, **k: (_ for _ in ()).throw(KeyboardInterrupt))
    with pytest.raises(KeyboardInterrupt):
        fetch.nlcd(g, 2019, path, log=lambda m: None)
    with pytest.raises(PrepError, match="no record of its download"):
        fetch.check_record(path, g, "t", source="nlcd", year=2019)
    monkeypatch.setattr(fetch, "record", real_record)
    monkeypatch.setattr(fetch, "_write_part",
                        lambda part, p, write, mode: real_part(part, p, lambda f: write(Full(f)),
                                                               mode))
    # SSURGO, the same
    unit = [{"mukey": "1", "wkt": "POLYGON ((0 0, 1 0, 1 1, 0 0))"}]
    monkeypatch.setattr(fetch, "_sda", lambda q: unit if "mupolygon" in q else [])
    s = tmp_path / "s.geojson"
    s.write_text("old")
    fetch.record(s, g, source="ssurgo")
    with pytest.raises(OSError, match="No space"):
        fetch.ssurgo(g, s, log=lambda m: None)
    assert s.read_text() == "old" and not list(tmp_path.glob("part.*"))
    fetch.check_record(s, g, "t", source="ssurgo")
    monkeypatch.setattr(fetch, "_write_part", real_part)
    fetch.ssurgo(g, s, log=lambda m: None)
    assert json.loads(s.read_text())["features"][0]["properties"]["mukey"] == "1"
    # 3DEP: a tile that is not a GeoTIFF leaves no part.* beside the old file
    d = tmp_path / "dem_3dep.tif"
    d.write_text("old")
    fetch.record(d, g, source="3dep", dem_cell=1.0)
    monkeypatch.setattr(fetch, "_open", lambda url, data=None: b"<html>busy</html>")
    with pytest.raises(PrepError, match="did not return a GeoTIFF"):
        fetch.dem_3dep(g, 1.0, d, log=lambda m: None)
    assert d.read_text() == "old" and not list(tmp_path.glob("part.*"))
    fetch.check_record(d, g, "t", source="3dep", dem_cell=1.0)


def test_write_whole_leaves_no_temporary_file(tmp_path):
    # a write that fails, or is interrupted, leaves the old file and no other
    p = tmp_path / "a.json"
    p.write_text("old")
    for err in (OSError(28, "No space left on device"), KeyboardInterrupt()):
        def write(f):
            f.write("half")
            raise err
        with pytest.raises(type(err)):
            files.write_whole(p, write)
        assert p.read_text() == "old" and [q.name for q in tmp_path.iterdir()] == ["a.json"]
    files.write_whole(p, lambda f: f.write("new"))
    assert p.read_text() == "new" and [q.name for q in tmp_path.iterdir()] == ["a.json"]
    # two runs at once write under names of their own, beside the file
    assert files.tmp_path(p) != files.tmp_path(p) and files.tmp_path(p).parent == tmp_path


def test_ssurgo_takes_only_whole_number_map_unit_keys(tmp_path, monkeypatch):
    g = Grid(CRS, 585400.0, 4502900.0, 4, 3, 2.0)
    monkeypatch.setattr(fetch, "_sda", lambda q: [{"mukey": "1) OR (1=1", "wkt": "POINT (0 0)"}])
    with pytest.raises(PrepError, match="not whole numbers"):
        fetch.ssurgo(g, tmp_path / "s.geojson", log=lambda m: None)


@pytest.mark.parametrize("extra, msg", [
    ([], "nothing to write"),
    (["--bed", "x.tif", "--download"], "--download needs"),
    (["--bed", "x.tif", "--data", "d"], "--data is only for"),
    (["--bed", "3dep"], "needs --data"),
    (["--bed", "3dep", "--data", "d", "--bed-z-scale", "0.3048"], "3dep is in metres"),
    (["--landcover", "nlcd", "--data", "d", "--nlcd-year", "2020"], "--nlcd-year 2020"),
    (["--buildings", "b.geojson", "--gap-close-at-edge"], "--gap-close-at-edge needs"),
    (["--bed-z-scale", "1"], "--bed-z-scale needs --bed"),
    (["--cells", "0", "3", "--bed", "x.tif"], "--cells NX"),
    (["--dem-cell", "1"], "--dem-cell needs --bed 3dep"),
    (["--bed", "x.tif", "--dem-cell", "1"], "--dem-cell needs --bed 3dep"),
    (["--landcover", "x.tif", "--nlcd-year", "2021"], "--nlcd-year needs --landcover nlcd"),
    (["--soil", "x.geojson"], "needs --soil-field"),
    (["--soil", "ssurgo", "--soil-field", "k"], "uses the field 'key'"),
    (["--soil", "ssurgo", "--soil-missing-key", " "], "must not be empty"),
    (["--manning-table", "n.csv"], "--manning-table needs --landcover"),
    (["--canopy-table", "c.csv"], "--canopy-table needs --landcover"),
    (["--height-field", "h"], "--height-field needs --buildings"),
    (["--bed", "3dep", "--data", "d"], "no such file"),
    (["--bed", "3dep", "--data", "d", "--dem-cell", "0"], "--dem-cell must be"),
])
def test_cli_checks(tmp_path, extra, msg):
    # --data d is a folder under tmp_path, so that no test writes where it runs
    extra = [str(tmp_path / "d") if x == "d" else x for x in extra]
    with pytest.raises(PrepError, match=msg):
        run_cli(tmp_path, *extra)


def test_dem_cell_must_divide_the_grid_cell(tmp_path):
    g = Grid(CRS, 0.0, 0.0, 4, 3, 2.0)
    with pytest.raises(PrepError, match="whole multiple"):
        fetch.dem_3dep(g, 0.75, tmp_path / "d.tif", log=lambda m: None)
    with pytest.raises(PrepError, match="whole multiple"):
        fetch.dem_3dep(g, 3.0, tmp_path / "d.tif", log=lambda m: None)
