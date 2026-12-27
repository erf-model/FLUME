"""Tests of tools/flume_prep/streams.py and the stream options of
tools/prepare_rasters.py, on beds whose answers are worked by hand."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import prepare_rasters  # noqa: E402
from flume_prep import streams  # noqa: E402
from flume_prep.basin import FACES, NEIGHBOURS, drainage  # noqa: E402
from flume_prep.grid import PrepError, read_asc  # noqa: E402

CRS = "EPSG:26913"
CELL = 10.0
NY, NX = 5, 12


def channel():
    """A channel along row 2 that falls 0.5 m a cell to the east edge, between
    walls that fall towards it, closed at the west end, with one cell (column
    7) raised to 12 m: the six cells behind it (9.5 to 7 m) are a hollow.
    Every column from 1 on drains to its channel cell, so 5 i + 1 cells drain
    through the channel cell of column i."""
    z = np.empty((NY, NX))
    for j in range(NY):
        z[j] = 100.0 + 10.0 * abs(j - 2)
    z[2] = 10.0 - 0.5 * np.arange(NX)
    z[2, 0] = 130.0
    z[2, 7] = 12.0
    return z


channel_rows = channel


def test_drainage_of_the_channel_by_hand():
    z = channel()
    filled, order, rec, acc = drainage(z, CELL, FACES)
    assert acc[2, 1:].tolist() == [5.0 * i + 1.0 for i in range(1, NX)]
    assert filled[2, 1:7].tolist() == [12.0] * 6        # the hollow, at its spill level
    assert (np.delete(filled, 2, 0) == np.delete(z, 2, 0)).all()
    assert len(order) == z.size
    for i in range(1, NX - 1):
        assert rec[(2, i)] == (2, i + 1)
    # 22.5 m of depth over six cells of 100 m2
    assert streams.depression_volume(z, CELL) == pytest.approx(2250.0, abs=1e-9)


def test_drainage_through_faces_differs_from_d8():
    # a hollow that drains through a corner on D8 does not through faces
    z = np.full((5, 5), 10.0)
    z[2, 2] = 0.0
    z[1, 1], z[0, 0] = 1.0, 0.5         # a diagonal way out
    assert drainage(z, 1.0, NEIGHBOURS)[0][2, 2] == 1.0
    assert drainage(z, 1.0, FACES)[0][2, 2] == 10.0


def test_stream_cells_and_breach_of_the_channel():
    z = channel()
    # 16 cells of 100 m2: the channel cells of columns 3 on (5 i + 1 >= 16)
    stream, (filled, order, rec) = streams.stream_cells(z, CELL, 0.0016)
    want = np.zeros(z.shape, bool)
    want[2, 3:] = True
    assert (stream == want).all()
    assert streams.depression_volume(z, CELL, filled, stream) == pytest.approx(1700.0)
    out = streams.breach(z, stream, order, rec)
    cut = z - out
    assert cut[2, 7] == 5.0 and np.count_nonzero(cut) == 1      # 12 m down to the 7 m upstream
    assert streams.depression_volume(out, CELL) == 0.0
    # one cell more of area: column 3 is no stream cell, the answer is the same here
    assert streams.stream_cells(z, CELL, 0.0017)[0].sum() == NX - 4


def test_breach_lowers_stream_cells_only_and_leaves_streams_downhill():
    rng = np.random.default_rng(7)
    z = rng.random((30, 40)) * 5.0 + np.linspace(20.0, 0.0, 40)[None, :]
    stream, (filled, order, rec) = streams.stream_cells(z, 1.0, 20.0e-6)
    assert 0 < stream.sum() < z.size
    out = streams.breach(z, stream, order, rec)
    assert (out <= z).all() and (out[~stream] == z[~stream]).all()
    assert (out < z).any()
    for c in order:
        if stream[c] and c in rec:
            assert stream[rec[c]] and out[rec[c]] <= out[c]
    # every level of the breached bed is a level the bed had
    assert np.isin(out, z).all()
    assert streams.depression_volume(out, 1.0) < streams.depression_volume(z, 1.0)


def test_breach_at_a_confluence_takes_the_lower_branch():
    # two branches (rows 1 and 3) join in column 3 of row 2 and leave east
    z = np.full((5, 7), 50.0)
    z[1, 1:4] = [9.0, 8.0, 7.0]
    z[3, 1:4] = [6.0, 5.0, 4.0]
    z[2, 3:] = [9.5, 3.0, 2.0, 1.0]            # the junction cell stands above both
    stream = np.zeros(z.shape, bool)
    stream[1, 1:4] = stream[3, 1:4] = stream[2, 3:] = True
    _, order, rec, _ = drainage(z, 1.0, FACES)
    assert rec[(1, 3)] == (2, 3) and rec[(3, 3)] == (2, 3)
    out = streams.breach(z, stream, order, rec)
    assert out[2, 3] == 4.0 and np.count_nonzero(out != z) == 1


def test_slopes_of_the_channel_by_hand():
    z = channel()
    stream, (_, order, rec) = streams.stream_cells(z, CELL, 0.0016)
    n = streams.slopes(stream, order, rec)
    # stream cells: row 2 from column 3 on, numbered 1 to 9; the walls of a
    # column drain to its channel cell, columns 1 and 2 to that of column 3;
    # the walls of column 0 leave the grid on the west
    assert n[2].tolist() == [1, 1, 1] + [-k for k in range(1, 10)]
    for j in (0, 1, 3, 4):
        assert n[j, 3:].tolist() == list(range(1, 10))
        assert n[j, :3].tolist() == [0, 1, 1]
    # a building on the stream cell of column 5: its slope goes to column 6
    built = stream.copy()
    built[2, 5] = False
    m = streams.slopes(built, order, rec)
    assert m[2].tolist() == [1, 1, 1, -1, -2, 3, -3, -4, -5, -6, -7, -8]
    assert m[0, 5] == 3 and m[0, 6] == 3
    # the box of columns 0 to 4 has the stream cells 1 and 2 only
    inside = streams.slopes_inside(n, (0, NY, 0, 5))
    assert (inside == np.where(np.abs(n) <= 2, n, 0)).all() and (inside == 2).any()


def test_slopes_that_leave_the_grid_are_0():
    # a ridge at column 2: the west side leaves the grid and has no stream
    z = np.array([[3.0, 4.0, 5.0, 2.0, 1.0, 0.0]] * 3) + np.array([[1.0], [0.0], [1.0]])
    _, order, rec, _ = drainage(z, 1.0, FACES)
    stream = np.zeros(z.shape, bool)
    stream[1, 4] = True
    n = streams.slopes(stream, order, rec)
    assert n[1, 4] == -1 and (n < 0).sum() == 1
    assert (n[:, :2] == 0).all() and n[1, 5] == 0 and n[1, 3] == 1


def test_a_cell_of_exactly_the_area_is_a_stream_cell():
    # 123 cells of 1 m2 as km2 is 123.00000000000001 m2 in floating point
    assert 0.000123 * 1.0e6 > 123.0
    z = np.tile(200.0 - np.arange(130.0), (3, 1))
    z[0] += 50.0
    z[2] += 50.0
    acc = drainage(z, 1.0, FACES)[3]
    stream = streams.stream_cells(z, 1.0, 0.000123)[0]
    assert (stream == (acc >= 123)).all() and (acc == 123).any()


def test_a_low_cell_lowers_the_stream_until_the_bed_falls_below_it():
    # a channel falling 1 m a cell with one cell 3.5 m too low: the three cells
    # after it stand above it and take its level; the fourth is already lower
    z = np.full((3, 12), 90.0)
    z[1] = 20.0 - np.arange(12.0)
    z[1, 0] = 95.0
    z[1, 4] = 12.5                              # 16 on the slope
    stream = np.zeros(z.shape, bool)
    stream[1, 1:] = True
    _, order, rec, _ = drainage(z, 1.0, FACES, low_first=True)
    out = streams.breach(z, stream, order, rec)
    assert out[1, 4:9].tolist() == [12.5, 12.5, 12.5, 12.5, 12.0]
    assert np.count_nonzero(out != z) == 3


def test_the_way_across_a_hollow_follows_its_low_cells_whichever_row_is_first():
    # a hollow two rows wide behind a sill: the low cells are in one row
    z = np.full((6, 12), 80.0)
    z[2] = z[3] = 30.0 - np.arange(12.0)
    z[2:4, 0] = 85.0
    z[2:4, 8] = 40.0                            # the sill, both rows
    z[2, 3:8] += 3.0                            # row 2 of the hollow is 3 m higher
    for flip in (False, True):
        bed = z[::-1] if flip else z
        low = 3 if not flip else 2              # the row of the low cells
        order = drainage(bed, 1.0, FACES, low_first=True)[1]
        at = {c: k for k, c in enumerate(order)}
        # past the cell it enters by, the flood reaches each low cell before
        # the higher one beside it
        assert all(at[(low, i)] < at[(5 - low, i)] for i in range(3, 7)), flip
    # beds whose levels all differ: the same streams and the same cuts
    rng = np.random.default_rng(3)
    for _ in range(20):
        r = rng.random((15, 18)) * 5.0 + np.linspace(10.0, 0.0, 18)[None, :]
        s1, (_, o1, r1) = streams.stream_cells(r, 1.0, 15.0e-6)
        s2, (_, o2, r2) = streams.stream_cells(r[::-1], 1.0, 15.0e-6)
        assert (s1 == s2[::-1]).all()
        assert (streams.breach(r, s1, o1, r1) == streams.breach(r[::-1], s2, o2, r2)[::-1]).all()


def test_breach_leaves_a_bed_without_hollows():
    j, i = np.mgrid[0:6, 0:9]
    z = 50.0 - 1.0 * i + 0.25 * abs(j - 3)
    stream, (_, order, rec) = streams.stream_cells(z, 2.0, 12.0e-6)
    assert (streams.breach(z, stream, order, rec) == z).all()


@pytest.mark.parametrize("area", [0.0, -1.0, 0.99e-4, float("nan"), float("inf")])
def test_stream_area_range(area):
    with pytest.raises(PrepError, match="--stream-area .*at least one cell"):
        streams.check_area(area, CELL)
    streams.check_area(1.0e-4, CELL)


@pytest.mark.parametrize("n", [0.0, -0.05, 1.01, float("nan"), float("inf")])
def test_stream_manning_range(n):
    with pytest.raises(PrepError, match="--stream-manning .*above 0 and at most 1"):
        streams.check_manning(n)
    streams.check_manning(1.0)


def test_stream_area_larger_than_the_grid():
    with pytest.raises(PrepError, match="no cell of the grid drains that much.*0.0056 km2"):
        streams.stream_cells(channel(), CELL, 1.0)


# ---------------------------------------------------------------- command line

def write_inputs(tmp_path):
    # the command reads its files with rasterio; the tests above need numpy only
    rasterio = pytest.importorskip("rasterio")
    from rasterio.transform import from_origin
    z = channel()
    with rasterio.open(tmp_path / "dem.tif", "w", driver="GTiff", height=NY, width=NX, count=1,
                       dtype="float64", crs=CRS,
                       transform=from_origin(0.0, NY * CELL, CELL, CELL)) as r:
        r.write(z, 1)
    with rasterio.open(tmp_path / "lc.tif", "w", driver="GTiff", height=NY, width=NX, count=1,
                       dtype="uint8", crs=CRS, nodata=0,
                       transform=from_origin(0.0, NY * CELL, CELL, CELL)) as r:
        r.write(np.full((NY, NX), 41, np.uint8), 1)
    (tmp_path / "n.csv").write_text("class,manning\n41,0.4\n")
    return z


def cli(tmp_path, out, *extra):
    base = ["--crs", CRS, "--lower", "0", "0", "--cells", str(NX), str(NY), "--cell", "10",
            "--out", str(tmp_path / out), "--bed", str(tmp_path / "dem.tif"),
            "--landcover", str(tmp_path / "lc.tif"), "--manning-table", str(tmp_path / "n.csv")]
    return prepare_rasters.run(prepare_rasters.parse(base + list(extra)), log=lambda m: None)


def test_cli_streams_breach_and_manning(tmp_path):
    z = write_inputs(tmp_path)
    plain = cli(tmp_path, "plain")
    assert not (plain / "streams.asc").exists()
    for word in ("\nstream_", "\nbreach_", "\ndepression_"):
        assert word not in (plain / "rasters.txt").read_text()

    # --stream-area alone: the mask, and the bed and Manning files as before
    only = cli(tmp_path, "only", "--stream-area", "0.0016")
    for f in ("bed.asc", "manning.asc", "rasters.inputs"):
        a, b = (plain / f).read_bytes(), (only / f).read_bytes()
        assert a.replace(b"plain", b"only") == b, f
    _, s = read_asc(only / "streams.asc")
    assert s[2].tolist() == [0, 0, 0] + [1] * 9 and s.sum() == 9
    rep = (only / "rasters.txt").read_text()
    assert "stream_area_km2 0.0016\nstream_cells 9\n" in rep and "\nbreach_" not in rep

    # the Manning value alone: the bed as before
    man = cli(tmp_path, "man", "--stream-area", "0.0016", "--stream-manning", "0.07")
    assert (man / "bed.asc").read_bytes() == (plain / "bed.asc").read_bytes()
    assert (read_asc(man / "manning.asc")[1][s == 1] == 0.07).all()
    # the same folder again without the options: no streams.asc of the earlier run
    again = cli(tmp_path, "man")
    assert not (again / "streams.asc").exists()
    assert (again / "manning.asc").read_bytes() == (plain / "manning.asc").read_bytes()

    both = cli(tmp_path, "both", "--stream-area", "0.0016", "--breach-streams",
               "--stream-manning", "0.07")
    _, bed = read_asc(both / "bed.asc")
    want = z.copy()
    want[2, 7] = 7.0
    assert (bed == want).all()
    _, n = read_asc(both / "manning.asc")
    assert (n[s == 1] == 0.07).all() and (n[s == 0] == 0.4).all()
    rep = (both / "rasters.txt").read_text()
    for line in ("breach_cells_lowered 1\n", "breach_deepest_cut_m 5.0000\n",
                 "breach_volume_cut_m3 500\n", "depression_volume_before_m3 2250\n",
                 "depression_volume_on_streams_before_m3 1700\n",
                 "depression_volume_after_m3 0\n", "stream_manning 0.07\n"):
        assert line in rep, line
    assert (both / "rasters.inputs").read_bytes().replace(b"both", b"plain") == \
        (plain / "rasters.inputs").read_bytes()


def test_cli_stream_slopes(tmp_path):
    z = write_inputs(tmp_path)
    only = cli(tmp_path, "only", "--stream-area", "0.0016", "--stream-slopes")
    _, n = read_asc(only / "stream_slopes.asc")
    stream, (_, order, rec) = streams.stream_cells(z, CELL, 0.0016)
    assert (n == streams.slopes(stream, order, rec)).all() and n.min() == -9
    assert f'# flume.soil_water.stream_file = "{only / "stream_slopes.asc"}"' in \
        (only / "rasters.inputs").read_text()
    assert "slopes 9\nslope_cells_of_none 4\n" in (only / "rasters.txt").read_text()
    # a building on the stream cell of column 5 (centre 55 m, 25 m) is none of them
    foot = tmp_path / "foot.geojson"
    ring = [[51, 21], [59, 21], [59, 29], [51, 29], [51, 21]]
    foot.write_text(json.dumps({
        "type": "FeatureCollection",
        "crs": {"type": "name", "properties": {"name": "urn:ogc:def:crs:EPSG::26913"}},
        "features": [{"type": "Feature", "properties": {},
                      "geometry": {"type": "Polygon", "coordinates": [ring]}}]}))
    town = cli(tmp_path, "town", "--stream-area", "0.0016", "--stream-slopes",
               "--buildings", str(foot))
    m = read_asc(town / "stream_slopes.asc")[1]
    assert m[2].tolist() == [1, 1, 1, -1, -2, 3, -3, -4, -5, -6, -7, -8]
    # the first line of the file is the north row
    first = (town / "stream_slopes.asc").read_text().split("\n")[5].split()
    assert [int(v) for v in first] == m[-1].tolist()
    # again without the option: no file of the earlier run
    again = cli(tmp_path, "only", "--stream-area", "0.0016")
    assert not (again / "stream_slopes.asc").exists() and (again / "streams.asc").exists()


def test_cli_stream_slopes_row_order(tmp_path, monkeypatch):
    """A channel along row 1 of 5: the map is not its own mirror image."""
    monkeypatch.setitem(globals(), "channel", lambda: np.roll(channel_rows(), -1, axis=0))
    write_inputs(tmp_path)
    out = cli(tmp_path, "south", "--stream-area", "0.0016", "--stream-slopes")
    m = read_asc(out / "stream_slopes.asc")[1]
    assert (m[1] < 0).sum() > 0 and (np.delete(m, 1, 0) >= 0).all()


def test_cli_stream_slopes_with_no_stream_cell_left():
    with pytest.raises(PrepError, match="--stream-slopes: no stream cell in the box"):
        streams.check_slopes(np.array([[0, 3]]), "the box")
    streams.check_slopes(np.array([[-3, 3]]), "the box")


@pytest.mark.parametrize("extra, msg", [
    (["--stream-slopes"], "--stream-slopes needs --stream-area"),
    (["--breach-streams"], "--breach-streams needs --stream-area"),
    (["--stream-manning", "0.05"], "--stream-manning needs --stream-area"),
    (["--stream-area", "0"], "--stream-area 0: must be finite and at least one cell"),
    (["--stream-area", "0.0016", "--stream-manning", "0"], "--stream-manning 0: must be"),
    (["--stream-area", "0.0016", "--stream-manning", "1.5"], "--stream-manning 1.5: must be"),
    (["--stream-area", "1"], "no cell of the grid drains that much"),
])
def test_cli_stream_option_checks(tmp_path, extra, msg):
    write_inputs(tmp_path)
    with pytest.raises(PrepError, match=msg):
        cli(tmp_path, "out", *extra)
    assert not (tmp_path / "out" / "bed.asc").exists()


def test_cli_stream_options_need_the_bed_and_the_table(tmp_path):
    base = ["--crs", CRS, "--lower", "0", "0", "--cells", "12", "5", "--cell", "10",
            "--out", str(tmp_path / "o")]
    for extra, msg in (
            (["--landcover", "x.tif", "--stream-area", "1"], "--stream-area needs --bed"),
            (["--bed", "x.tif", "--stream-area", "1", "--stream-manning", "0.05"],
             "--stream-manning needs --manning-table")):
        with pytest.raises(PrepError, match=msg):
            prepare_rasters.run(prepare_rasters.parse(base + extra), log=lambda m: None)
