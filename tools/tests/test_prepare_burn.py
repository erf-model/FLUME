"""Tests of tools/prepare_burn.py and tools/flume_prep/burn.py on synthetic rasters.

No network: every raster is made here, with the class of every grid cell
written out by hand. Run from the repository: python3 -m pytest tools/tests
"""
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

from flume_prep import burn  # noqa: E402
from flume_prep.grid import Grid, PrepError, read_asc  # noqa: E402

import prepare_burn  # noqa: E402

CRS = "EPSG:26911"


def geotiff(path, a, x0, y1, cell, crs=CRS, nodata=None):
    import rasterio
    from rasterio.transform import from_origin
    with rasterio.open(path, "w", driver="GTiff", width=a.shape[1], height=a.shape[0],
                       count=1, dtype=a.dtype, crs=crs, nodata=nodata,
                       transform=from_origin(x0, y1, cell, cell)) as w:
        w.write(a, 1)
    return path


def csv(path, text):
    path.write_text(text)
    return path


def cli(tmp_path, *extra, out="out", grid=("0", "0", "4", "4", "10")):
    x0, y0, nx, ny, dx = grid
    return ["--crs", CRS, "--lower", x0, y0, "--cells", nx, ny, "--cell", dx,
            "--out", str(tmp_path / out), *extra]


# ------------------------------------------------------------------ mtbs

MTBS = np.array([[0, 1], [2, 3]], np.uint8)


def test_mtbs_codes_by_the_centre_rule(tmp_path):
    # 20 m raster cells over a 10 m grid: each holds 2 x 2 grid centres
    a = np.array([[0, 1, 2], [3, 4, 5]], np.uint8)
    src = geotiff(tmp_path / "s.tif", a, 0.0, 40.0, 20.0)
    cls, how = burn.classes(Grid(CRS, 0.0, 0.0, 6, 4, 10.0), src, "mtbs")
    assert how == "cell that holds the centre"
    want = np.array([[0, 0, 1], [2, 3, 0]])           # 0, 1, 5 unburned
    assert (cls == np.kron(want, np.ones((2, 2), int))).all()


def test_mtbs_zero_is_unburned_even_when_tagged_no_data(tmp_path):
    src = geotiff(tmp_path / "s.tif", MTBS, 0.0, 40.0, 20.0, nodata=0)
    cls, _ = burn.classes(Grid(CRS, 0.0, 0.0, 4, 4, 10.0), src, "mtbs")
    assert cls[0, 0] == 0 and cls[3, 3] == 2


def test_mtbs_other_no_data_tag_stops(tmp_path):
    a = np.array([[255, 1], [2, 3]], np.uint8)
    src = geotiff(tmp_path / "s.tif", a, 0.0, 40.0, 20.0, nodata=255)
    with pytest.raises(PrepError, match="4 grid cells read no data"):
        burn.classes(Grid(CRS, 0.0, 0.0, 4, 4, 10.0), src, "mtbs")


def test_mtbs_mask_under_a_cell_stops(tmp_path):
    a = np.array([[6, 1], [2, 3]], np.uint8)
    src = geotiff(tmp_path / "s.tif", a, 0.0, 40.0, 20.0)
    with pytest.raises(PrepError, match=r"4 grid cells read MTBS code 6 \(Non-Processing Mask"):
        burn.classes(Grid(CRS, 0.0, 0.0, 4, 4, 10.0), src, "mtbs")


def test_mtbs_mask_beside_the_grid_does_not_stop(tmp_path):
    # code 6 in the raster column east of the grid, inside the window read
    a = np.array([[1, 2, 6], [3, 4, 6]], np.uint8)
    src = geotiff(tmp_path / "s.tif", a, 0.0, 40.0, 20.0)
    cls, _ = burn.classes(Grid(CRS, 0.0, 0.0, 4, 4, 10.0), src, "mtbs")
    assert (cls == np.kron([[0, 1], [2, 3]], np.ones((2, 2), int))).all()


def test_mtbs_mask_covered_by_a_coarse_cell_stops(tmp_path):
    # one 5 m cell of code 6 among 15 of code 4 under one 20 m grid cell
    a = np.full((4, 4), 4, np.uint8)
    a[1, 2] = 6
    src = geotiff(tmp_path / "s.tif", a, 0.0, 20.0, 5.0)
    with pytest.raises(PrepError, match="1 grid cells read or cover MTBS code 6"):
        burn.classes(Grid(CRS, 0.0, 0.0, 1, 1, 20.0), src, "mtbs")


def test_mtbs_code_outside_0_to_6_stops(tmp_path):
    a = np.array([[7, 1], [2, 3]], np.uint8)
    src = geotiff(tmp_path / "s.tif", a, 0.0, 40.0, 20.0)
    with pytest.raises(PrepError, match="4 grid cells read a code that is not an MTBS"):
        burn.classes(Grid(CRS, 0.0, 0.0, 4, 4, 10.0), src, "mtbs")


def test_mtbs_float_raster_stops(tmp_path):
    src = geotiff(tmp_path / "s.tif", MTBS.astype(np.float32), 0.0, 40.0, 20.0)
    with pytest.raises(PrepError, match="values of type float32, not codes"):
        burn.classes(Grid(CRS, 0.0, 0.0, 4, 4, 10.0), src, "mtbs")


def test_mtbs_mode_is_of_classes_not_codes(tmp_path):
    # 3 x 3 cells of 10 m under one 30 m grid cell: codes 1 (3 cells) and 5
    # (2) are class 0, code 2 (4 cells) class 1. The most common code is 2,
    # the most common class 0: the class is taken first.
    a = np.array([[1, 1, 1], [5, 5, 2], [2, 2, 2]], np.uint8)
    src = geotiff(tmp_path / "s.tif", a, 0.0, 30.0, 10.0)
    cls, how = burn.classes(Grid(CRS, 0.0, 0.0, 1, 1, 30.0), src, "mtbs")
    assert how.startswith("class of the largest area")
    assert cls.tolist() == [[0]]


def test_mtbs_in_another_coordinate_system(tmp_path):
    # MTBS mosaics are in CONUS Albers (EPSG:5070). A raster of code 3
    # around a UTM grid, with a band of code 4 far to the east of it.
    from pyproj import Transformer
    x, y = Transformer.from_crs(CRS, "EPSG:5070", always_xy=True).transform(500000.0,
                                                                            3800000.0)
    a = np.full((40, 60), 3, np.uint8)
    a[:, 50:] = 4
    src = geotiff(tmp_path / "s.tif", a, x - 400.0, y + 400.0, 20.0, crs="EPSG:5070")
    cls, _ = burn.classes(Grid(CRS, 500000.0, 3800000.0, 20, 20, 10.0), src, "mtbs")
    assert (cls == 2).all()


def test_raster_that_does_not_cover_the_grid_stops(tmp_path):
    src = geotiff(tmp_path / "s.tif", MTBS, 0.0, 40.0, 20.0)
    with pytest.raises(PrepError, match="does not cover the grid"):
        burn.classes(Grid(CRS, 1000.0, 1000.0, 4, 4, 10.0), src, "mtbs")
    # half of the grid beyond the raster's east edge
    with pytest.raises(PrepError, match="8 grid cells read no data, cover some, or lie "
                                        "outside"):
        burn.classes(Grid(CRS, 20.0, 0.0, 4, 4, 10.0), src, "mtbs")


# ------------------------------------------------------------------ barc

def test_barc_with_a_class_map(tmp_path):
    a = np.array([[1, 2], [3, 4]], np.uint8)
    src = geotiff(tmp_path / "s.tif", a, 0.0, 40.0, 20.0, nodata=0)
    table = burn.read_class_map(csv(tmp_path / "m.csv",
                                    "code,class\n# BARC4\n1,0\n2,1\n3,2\n4,3\n"))
    cls, _ = burn.classes(Grid(CRS, 0.0, 0.0, 4, 4, 10.0), src, "barc", table)
    assert (cls == np.kron([[0, 1], [2, 3]], np.ones((2, 2), int))).all()


def test_barc_code_without_a_row_stops(tmp_path):
    a = np.array([[1, 2], [3, 9]], np.uint8)
    src = geotiff(tmp_path / "s.tif", a, 0.0, 40.0, 20.0)
    table = {1: 0, 2: 1, 3: 2}
    with pytest.raises(PrepError, match="4 grid cells read a code with no row in --class-map"):
        burn.classes(Grid(CRS, 0.0, 0.0, 4, 4, 10.0), src, "barc", table)


def test_barc_no_data_stops(tmp_path):
    a = np.array([[0, 2], [3, 4]], np.uint8)
    src = geotiff(tmp_path / "s.tif", a, 0.0, 40.0, 20.0, nodata=0)
    with pytest.raises(PrepError, match="4 grid cells read no data"):
        burn.classes(Grid(CRS, 0.0, 0.0, 4, 4, 10.0), src, "barc", {2: 1, 3: 2, 4: 3})


@pytest.mark.parametrize("text, match", [
    ("code,class\n1,4\n", "class 4 of code 1 must be 0, 1, 2 or 3"),
    ("code,class\n1,1.5\n", "class 1.5 of code 1 must be"),
    ("code,class\n1,-1\n", "must be finite and at least 0"),
    ("code,class\n1,1\n1,2\n", "'1' is given twice"),
    ("class,code\n1,1\n", "the first line must be 'code,class'"),
    ("code,class\n1.5,1\n", "is not a code and a number"),
    ("code,class\n", "no rows after the header"),
])
def test_class_map_rules(tmp_path, text, match):
    with pytest.raises(PrepError, match=match):
        burn.read_class_map(csv(tmp_path / "m.csv", text))


# ------------------------------------------------------------------ dnbr

T = (100.0, 270.0, 660.0)


def test_dnbr_thresholds_at_their_edges(tmp_path):
    below = [np.nextafter(t, -np.inf) for t in T]
    v = np.array([[-50.0, below[0], T[0], below[1]],
                  [T[1], below[2], T[2], 1500.0]])
    src = geotiff(tmp_path / "s.tif", v, 0.0, 20.0, 10.0)
    cls, how = burn.classes(Grid(CRS, 0.0, 0.0, 8, 4, 5.0), src, "dnbr", thresholds=T)
    want = np.array([[0, 0, 1, 1], [2, 2, 3, 3]])
    assert how == "cell that holds the centre"
    assert (cls == np.kron(want, np.ones((2, 2), int))).all()


def test_dnbr_integer_raster(tmp_path):
    # MTBS writes dNBR as 16-bit integers
    v = np.array([[99, 100], [659, 660]], np.int16)
    src = geotiff(tmp_path / "s.tif", v, 0.0, 20.0, 10.0)
    cls, _ = burn.classes(Grid(CRS, 0.0, 0.0, 4, 4, 5.0), src, "dnbr", thresholds=T)
    assert (cls == np.kron([[0, 1], [2, 3]], np.ones((2, 2), int))).all()


def test_dnbr_mode_on_a_coarse_grid(tmp_path):
    # 5 m cells, 2 x 2 under each 10 m grid cell: three of one class, one
    # of another
    v = np.array([[0, 0, 300, 300],
                  [0, 700, 300, 50],
                  [150, 150, 700, 700],
                  [150, 700, 700, 0]], np.float32)
    src = geotiff(tmp_path / "s.tif", v, 0.0, 20.0, 5.0)
    cls, how = burn.classes(Grid(CRS, 0.0, 0.0, 2, 2, 10.0), src, "dnbr", thresholds=T)
    assert how.startswith("class of the largest area")
    assert cls.tolist() == [[0, 2], [1, 3]]


def test_dnbr_nan_and_no_data_stop(tmp_path):
    v = np.array([[np.nan, 0.0], [0.0, 0.0]], np.float32)
    src = geotiff(tmp_path / "n.tif", v, 0.0, 20.0, 10.0)
    with pytest.raises(PrepError, match="4 grid cells read no data"):
        burn.classes(Grid(CRS, 0.0, 0.0, 4, 4, 5.0), src, "dnbr", thresholds=T)
    v = np.array([[-9999, 0], [0, 0]], np.int16)
    src = geotiff(tmp_path / "d.tif", v, 0.0, 20.0, 10.0, nodata=-9999)
    with pytest.raises(PrepError, match="1 grid cells read no data, cover some"):
        burn.classes(Grid(CRS, 0.0, 0.0, 1, 1, 20.0), src, "dnbr", thresholds=T)


@pytest.mark.parametrize("t, match", [
    ((1.0, 1.0, 2.0), "must increase strictly"),
    ((3.0, 2.0, 1.0), "must increase strictly"),
    ((1.0, 2.0, float("inf")), "three finite numbers"),
    ((1.0, float("nan"), 3.0), "three finite numbers"),
])
def test_threshold_rules(t, match):
    with pytest.raises(PrepError, match=match):
        burn.check_thresholds(t)


# ------------------------------------------------------------------ the script

def test_script_writes_grid_deck_and_report(tmp_path):
    a = np.array([[0, 1, 2, 9], [3, 4, 5, 9]], np.uint8)   # 9 east of the grid
    src = geotiff(tmp_path / "s.tif", a, 0.0, 40.0, 20.0)
    out = prepare_burn.run(prepare_burn.parse(cli(
        tmp_path, "--severity", str(src), "--source", "mtbs",
        grid=("0", "0", "6", "4", "10"))))
    g, cls = read_asc(out / "burn_severity.asc")
    assert (cls == np.kron([[0, 0, 1], [2, 3, 0]], np.ones((2, 2), int))).all()
    assert (out / "burn_severity.asc").read_text().split("\n")[6] == "0 0 0 0 1 1"
    deck = (out / "burn.inputs").read_text()
    assert f"flume.burn.severity_file = \"{out / 'burn_severity.asc'}\"" in deck
    assert "flume.burn.table = SET_BURN_TABLE" in deck
    rep = (out / "burn.txt").read_text()
    for line in ("severity_source mtbs", "severity_method cell that holds the centre",
                 "mtbs_code 5 (Increased Greenness) class 0",
                 "raster_cells_inside code 0 cells 1", "raster_cells_inside code 5 cells 1",
                 "class 0 (unburned) cells 12", "class 1 (low) cells 4",
                 "class 2 (moderate) cells 4", "class 3 (high) cells 4"):
        assert line + "\n" in rep
    assert "code 9" not in rep
    assert not list(out.glob("*.part"))


def test_script_failure_leaves_out_as_it_was(tmp_path):
    good = geotiff(tmp_path / "g.tif", MTBS, 0.0, 40.0, 20.0)
    prepare_burn.run(prepare_burn.parse(cli(tmp_path, "--severity", str(good),
                                            "--source", "mtbs")))
    before = {p.name: p.read_bytes() for p in (tmp_path / "out").iterdir()}
    bad = geotiff(tmp_path / "b.tif", np.array([[6, 1], [2, 3]], np.uint8), 0.0, 40.0, 20.0)
    with pytest.raises(PrepError, match="MTBS code 6"):
        prepare_burn.run(prepare_burn.parse(cli(tmp_path, "--severity", str(bad),
                                                "--source", "mtbs")))
    assert {p.name: p.read_bytes() for p in (tmp_path / "out").iterdir()} == before


def test_script_dnbr_report(tmp_path):
    src = geotiff(tmp_path / "s.tif", np.array([[0.0, 300.0], [150.0, 700.0]]),
                  0.0, 40.0, 20.0)
    out = prepare_burn.run(prepare_burn.parse(cli(
        tmp_path, "--severity", str(src), "--source", "dnbr",
        "--thresholds", "100", "270", "660")))
    rep = (out / "burn.txt").read_text()
    assert "thresholds 100.0 270.0 660.0\n" in rep
    assert "raster_cells_inside class 3 cells 1\n" in rep
    assert "class 3 (high) cells 4\n" in rep


@pytest.mark.parametrize("extra, match", [
    (["--source", "barc"], "--source barc needs --class-map"),
    (["--source", "mtbs", "--class-map", "m.csv"], "--class-map is for --source barc"),
    (["--source", "dnbr"], "--source dnbr needs --thresholds"),
    (["--source", "mtbs", "--thresholds", "1", "2", "3"], "--thresholds is for --source dnbr"),
    (["--source", "mtbs", "--var", " "], "--var must not be empty"),
    (["--source", "dnbr", "--thresholds", "3", "2", "1"], "must increase strictly"),
    (["--source", "barc", "--class-map", "none.csv"], "--class-map .*none.csv: no such file"),
])
def test_script_option_rules(tmp_path, monkeypatch, extra, match):
    monkeypatch.chdir(tmp_path)
    csv(tmp_path / "m.csv", "code,class\n1,0\n")
    src = geotiff(tmp_path / "s.tif", MTBS, 0.0, 40.0, 20.0)
    with pytest.raises(PrepError, match=match):
        prepare_burn.run(prepare_burn.parse(cli(tmp_path, "--severity", str(src), *extra)))
    assert not (tmp_path / "out").exists()


def test_script_missing_severity_file(tmp_path):
    with pytest.raises(PrepError, match="--severity .*nothing.tif: no such file"):
        prepare_burn.run(prepare_burn.parse(cli(
            tmp_path, "--severity", str(tmp_path / "nothing.tif"), "--source", "mtbs")))


def test_main_exits_with_the_message(tmp_path, capsys):
    with pytest.raises(SystemExit) as e:
        prepare_burn.main(cli(tmp_path, "--severity", str(tmp_path / "x.tif"),
                              "--source", "mtbs"))
    assert str(e.value).startswith("prepare_burn.py: --severity")


def test_mask_under_a_coarse_cell_stops_with_no_data_beside_the_grid(tmp_path):
    # no data in the raster column east of the grid (read, not under it) and
    # one cell of code 6 under the 20 m grid cell: each kind is checked
    a = np.full((4, 6), 4, np.uint8)
    a[:, 5] = 255
    a[2, 1] = 6
    src = geotiff(tmp_path / "s.tif", a, 0.0, 20.0, 5.0, nodata=255)
    with pytest.raises(PrepError, match="1 grid cells read or cover MTBS code 6"):
        burn.classes(Grid(CRS, 0.0, 0.0, 1, 1, 20.0), src, "mtbs")


def test_script_failure_while_writing_leaves_no_part_file(tmp_path, monkeypatch):
    src = geotiff(tmp_path / "s.tif", MTBS, 0.0, 40.0, 20.0)
    real = Path.write_text

    def fail(self, *a, **k):
        if self.name == "burn.txt.part":
            raise OSError("disk full")
        return real(self, *a, **k)
    monkeypatch.setattr(Path, "write_text", fail)
    with pytest.raises(OSError, match="disk full"):
        prepare_burn.run(prepare_burn.parse(cli(tmp_path, "--severity", str(src),
                                                "--source", "mtbs")))
    assert list((tmp_path / "out").iterdir()) == []


def test_script_failure_while_renaming_leaves_no_old_record(tmp_path, monkeypatch):
    # burn.txt is the record that the set is complete: an old one is removed
    # before the renames, so a rename that fails leaves none
    src = geotiff(tmp_path / "s.tif", MTBS, 0.0, 40.0, 20.0)
    args = prepare_burn.parse(cli(tmp_path, "--severity", str(src), "--source", "mtbs"))
    prepare_burn.run(args)
    real = Path.replace

    def fail(self, target):
        if self.name == "burn.inputs.part":
            raise OSError("held open")
        return real(self, target)
    monkeypatch.setattr(Path, "replace", fail)
    with pytest.raises(OSError, match="held open"):
        prepare_burn.run(args)
    assert not (tmp_path / "out" / "burn.txt").exists()
    assert not list((tmp_path / "out").glob("*.part"))


# ------------------------------------------------------------------ fixes from review

def test_coarse_cell_takes_the_class_of_the_largest_area(tmp_path):
    # a 30 m grid cell moved 0.1 m north-west of a 30 m raster cell of
    # class 3: 99.3 % of it is class 3, and it touches three class-0 cells
    # by slivers. GDAL's mode counted each touched cell once and gave 0.
    a = np.zeros((3, 3), np.uint8)
    a[1:, 1:] = 4                                     # MTBS 4 = class 3, SE 2 x 2
    src = geotiff(tmp_path / "s.tif", a, 0.0, 90.0, 30.0)
    cls, how = burn.classes(Grid(CRS, 29.9, 30.1, 1, 1, 30.0), src, "mtbs")
    assert how == "class of the largest area"
    assert cls.tolist() == [[3]]


def test_coarse_tie_goes_to_the_lowest_class(tmp_path):
    a = np.array([[4, 2], [2, 4]], np.uint8)          # classes 3 1 / 1 3, half each
    src = geotiff(tmp_path / "s.tif", a, 0.0, 20.0, 10.0)
    cls, _ = burn.classes(Grid(CRS, 0.0, 0.0, 1, 1, 20.0), src, "mtbs")
    assert cls.tolist() == [[1]]


def test_coarse_cell_reaching_past_the_raster_edge_stops(tmp_path):
    # a 30 m cell one third over a raster of 10 m cells that ends at x = 40
    src = geotiff(tmp_path / "s.tif", np.full((4, 4), 4, np.uint8), 0.0, 40.0, 10.0)
    with pytest.raises(PrepError, match="1 grid cells read no data, cover some, or lie "
                                        "outside"):
        burn.classes(Grid(CRS, 30.0, 0.0, 1, 1, 30.0), src, "mtbs")
    with pytest.raises(PrepError, match="outside"):
        burn.classes(Grid(CRS, -25.0, 0.0, 1, 1, 30.0), src, "mtbs")


def test_coarse_mask_found_across_coordinate_systems(tmp_path):
    # MTBS code 6 at one 30 m cell of a CONUS Albers raster; one cell of a
    # 90 m UTM grid covers 296 m2 of it (measured with shapely), which
    # GDAL's footprint missed until the mask was widened
    x0, y1 = -1902480.0, 1464960.0
    a = np.full((60, 60), 4, np.uint8)
    src = geotiff(tmp_path / "ok.tif", a, x0, y1, 30.0, crs="EPSG:5070")
    g = Grid(CRS, 499943.59326328937, 3799879.8893254627, 4, 4, 90.0)
    cls, how = burn.classes(g, src, "mtbs")
    assert how == "class of the largest area" and (cls == 3).all()
    a[31, 27] = 6
    src = geotiff(tmp_path / "m.tif", a, x0, y1, 30.0, crs="EPSG:5070")
    with pytest.raises(PrepError, match="grid cells read or cover MTBS code 6"):
        burn.classes(g, src, "mtbs")


def test_finer_or_coarser_is_measured_where_the_grid_lies(tmp_path):
    # a 3000 x 3000 km raster of 3 km cells in CONUS Albers: over its whole
    # extent a UTM 11N view stretches the cell to about 3.9 km, near the grid
    # it is about 3 km, so a grid of 3.5 km cells is coarser
    from pyproj import Transformer
    x, y = Transformer.from_crs(CRS, "EPSG:5070", always_xy=True).transform(500000.0,
                                                                            3800000.0)
    src = geotiff(tmp_path / "s.tif", np.full((1000, 1000), 2, np.uint8),
                  x - 1.5e6, y + 1.5e6, 3000.0, crs="EPSG:5070")
    cls, how = burn.classes(Grid(CRS, 500000.0, 3800000.0, 4, 4, 3500.0), src, "mtbs")
    assert how == "class of the largest area" and (cls == 1).all()


def test_barc_code_with_a_row_is_read_though_tagged_no_data(tmp_path):
    # an MTBS file tagged nodata=0, given as a thematic map with code 1 low
    a = np.array([[0, 1], [2, 3]], np.uint8)
    src = geotiff(tmp_path / "s.tif", a, 0.0, 40.0, 20.0, nodata=0)
    table = {0: 0, 1: 1, 2: 1, 3: 2, 4: 3, 5: 0}
    cls, _ = burn.classes(Grid(CRS, 0.0, 0.0, 4, 4, 10.0), src, "barc", table)
    assert (cls == np.kron([[0, 1], [1, 2]], np.ones((2, 2), int))).all()
    assert burn.raster_inside(Grid(CRS, 0.0, 0.0, 4, 4, 10.0), src, "barc") == \
        {0: 1, 1: 1, 2: 1, 3: 1}


def test_mtbs_tagged_six_reports_the_mask(tmp_path):
    a = np.array([[6, 1], [2, 3]], np.uint8)
    src = geotiff(tmp_path / "s.tif", a, 0.0, 40.0, 20.0, nodata=6)
    with pytest.raises(PrepError, match="MTBS code 6"):
        burn.classes(Grid(CRS, 0.0, 0.0, 4, 4, 10.0), src, "mtbs")


@pytest.mark.parametrize("dtype, nodata, match", [
    (np.uint8, 0.5, "the no-data value 0.5 of a raster of codes is not a whole number"),
    (np.uint64, None, "values of type uint64, not codes"),
])
def test_code_rasters_refused(tmp_path, dtype, nodata, match):
    src = geotiff(tmp_path / "s.tif", MTBS.astype(dtype), 0.0, 40.0, 20.0, nodata=nodata)
    with pytest.raises(PrepError, match=match):
        burn.classes(Grid(CRS, 0.0, 0.0, 4, 4, 10.0), src, "mtbs")


def test_float32_value_written_as_a_threshold_takes_the_higher_class(tmp_path):
    # float32(0.7) = 0.699999988; compared in float64 it fell below 0.7
    v = np.array([[0.1, 0.7], [0.9, 0.05]], np.float32)
    src = geotiff(tmp_path / "s.tif", v, 0.0, 20.0, 10.0)
    cls, _ = burn.classes(Grid(CRS, 0.0, 0.0, 2, 2, 10.0), src, "dnbr",
                          thresholds=burn.check_thresholds([0.1, 0.7, 0.9]))
    assert cls.tolist() == [[1, 2], [3, 0]]


def test_netcdf_codes_for_mtbs_and_barc(tmp_path):
    netCDF4 = pytest.importorskip("netCDF4")
    from pyproj import CRS as P
    p = tmp_path / "s.nc"
    with netCDF4.Dataset(p, "w") as ds:
        ds.createDimension("x", 2)
        ds.createDimension("y", 2)
        cx = ds.createVariable("x", "f8", ("x",))
        cy = ds.createVariable("y", "f8", ("y",))
        cx.setncatts({"standard_name": "projection_x_coordinate", "units": "m"})
        cy.setncatts({"standard_name": "projection_y_coordinate", "units": "m"})
        cx[:] = [10.0, 30.0]
        cy[:] = [10.0, 30.0]                       # south first
        gm = ds.createVariable("crs", "i4")
        gm.crs_wkt = P.from_user_input(CRS).to_wkt()
        v = ds.createVariable("severity", "u1", ("y", "x"), fill_value=255)
        v.grid_mapping = "crs"
        v[:] = np.array([[2, 3], [4, 1]], np.uint8)   # south row first
    g = Grid(CRS, 0.0, 0.0, 4, 4, 10.0)
    cls, how = burn.classes(g, p, "mtbs")
    assert "NetCDF" in how
    assert (cls == np.kron([[3, 0], [1, 2]], np.ones((2, 2), int))).all()
    cls, _ = burn.classes(g, p, "barc", {1: 0, 2: 1, 3: 2, 4: 3})
    assert (cls == np.kron([[3, 0], [1, 2]], np.ones((2, 2), int))).all()
    assert burn.raster_inside(g, p, "mtbs") == {1: 1, 2: 1, 3: 1, 4: 1}


@pytest.mark.parametrize("make, match", [
    (lambda t: (t / "f").write_text("x"), "--out .*: an existing file, not a directory"),
    # the folder is not made: Windows takes no double quote in a name
    (lambda t: None, "a path with a double quote cannot go in a FLUME deck"),
])
def test_script_out_rules(tmp_path, make, match):
    make(tmp_path)
    src = geotiff(tmp_path / "s.tif", MTBS, 0.0, 40.0, 20.0)
    name = "f" if "existing" in match else 'q"x'
    with pytest.raises(PrepError, match=match):
        prepare_burn.run(prepare_burn.parse(cli(tmp_path, "--severity", str(src),
                                                "--source", "mtbs", out=name)))


def test_script_severity_directory(tmp_path):
    with pytest.raises(PrepError, match="--severity .*: not a file"):
        prepare_burn.run(prepare_burn.parse(cli(tmp_path, "--severity", str(tmp_path),
                                                "--source", "mtbs")))


def test_coarse_cells_beyond_the_raster_stop(tmp_path):
    # 30 m cells from x = 0 over a raster that ends at x = 40: the cell at
    # 30-60 reaches past the edge, those at 60-90 and 90-120 reach no
    # raster cell at all; all three stop
    src = geotiff(tmp_path / "s.tif", np.full((4, 4), 4, np.uint8), 0.0, 40.0, 10.0)
    with pytest.raises(PrepError, match="3 grid cells read no data, cover some, or lie "
                                        "outside"):
        burn.classes(Grid(CRS, 0.0, 10.0, 4, 1, 30.0), src, "mtbs")


def test_dnbr_float32_with_a_no_data_tag(tmp_path):
    v = np.array([[-9999.0, 300.0], [150.0, 700.0]], np.float32)
    src = geotiff(tmp_path / "s.tif", v, 0.0, 20.0, 10.0, nodata=-9999.0)
    with pytest.raises(PrepError, match="4 grid cells read no data"):
        burn.classes(Grid(CRS, 0.0, 0.0, 4, 4, 5.0), src, "dnbr", thresholds=T)
    cls, _ = burn.classes(Grid(CRS, 10.0, 0.0, 2, 4, 5.0), src, "dnbr", thresholds=T)
    assert cls.tolist() == [[2, 2], [2, 2], [3, 3], [3, 3]]
