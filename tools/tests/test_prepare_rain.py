"""Tests of tools/flume_prep/mrms.py and tools/prepare_rain.py on synthetic MRMS files.

No network: each GRIB2 file is written here by GDAL with the MRMS local
table entries of the real files (discipline 209, category 6), so it reads
back with the element, unit and valid time of an MRMS file.
Run from the repository: python3 -m pytest tools/tests
"""
import datetime as dt
import gzip
import math
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

from flume_prep import fetch, mrms  # noqa: E402
from flume_prep.grid import Grid, PrepError, read_asc  # noqa: E402

import prepare_rain  # noqa: E402

UTM = "EPSG:32618"
# plate carree on a sphere of the WGS 84 radius (PROJ 9.8 takes an ellipsoid
# as one, where y is not a * latitude): x = a * longitude, y = a * latitude (radians), so the
# MRMS cells are rectangles of A * 0.01 degree and the weights are known exactly
EQC = "+proj=eqc +lat_ts=0 +lat_0=0 +lon_0=0 +x_0=0 +y_0=0 +R=6378137 +units=m +no_defs"
A = 6378137.0 * math.radians(1.0)      # metres per degree in EQC
UTC = dt.timezone.utc


def utc(*a):
    return dt.datetime(*a, tzinfo=UTC)


def grib(folder, a, lon0, lat1, product, t, gz=True, element=None, cell=0.01):
    """An MRMS-like GRIB2 file of `a` (rows north first) on cells of 0.01 degree."""
    import rasterio.shutil
    from rasterio.io import MemoryFile
    from rasterio.transform import from_origin
    cat, num = mrms.PRODUCTS[element or product][3]
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / mrms.file_name(product, t)
    plain = path.with_suffix("")
    a = np.asarray(a, dtype=np.float32)
    with MemoryFile() as m:
        with m.open(driver="GTiff", width=a.shape[1], height=a.shape[0], count=1,
                    dtype="float32", crs="EPSG:4326",
                    transform=from_origin(lon0, lat1, cell, cell)) as d:
            d.write(a, 1)
        with m.open() as d:
            rasterio.shutil.copy(
                d, plain, driver="GRIB", DISCIPLINE="209",
                IDS=f"CENTER=161 SUBCENTER=0 MASTER_TABLE=255 LOCAL_TABLE=1 SIGNF_REF_TIME=3 "
                    f"REF_TIME={t:%Y-%m-%dT%H:%M:%S}Z PROD_STATUS=2 TYPE=7",
                PDS_PDTN="0",
                PDS_TEMPLATE_NUMBERS=f"{cat} {num} 8 0 97 0 0 0 0 0 0 0 0 102 0 0 0 0 0 "
                                     f"255 1 0 0 0 0",
                DATA_ENCODING="SIMPLE_PACKING", NBITS="24", DECIMAL_SCALE_FACTOR="3")
    for extra in plain.parent.glob(plain.name + ".aux.xml"):
        extra.unlink()
    if not gz:
        return plain
    path.write_bytes(gzip.compress(plain.read_bytes()))
    plain.unlink()
    return path


def args(tmp_path, *extra, crs=UTM, lower=(583000.0, 4500000.0), cells=(40, 30), cell=100.0):
    a = ["--crs", crs, "--lower", repr(lower[0]), repr(lower[1]), "--cells", str(cells[0]),
         str(cells[1]), "--cell", repr(cell), "--data", str(tmp_path / "data"),
         "--out", str(tmp_path / "out")] + list(extra)
    return prepare_rain.parse(a)


def read_index(out):
    lines = [ln.split("#")[0].split() for ln in (out / "rain" / "index.txt").read_text()
             .splitlines()]
    return [(float(t), out / "rain" / p) for t, p in (ln for ln in lines if ln)]


# ---------------------------------------------------------------- times

def test_parse_time():
    assert mrms.parse_time("2023-09-29T12:15", "--start") == utc(2023, 9, 29, 12, 15)
    assert mrms.parse_time("2023-09-29T12:15:00Z", "--start") == utc(2023, 9, 29, 12, 15)
    assert mrms.parse_time("2023-09-29T12:15+00:00", "--start") == utc(2023, 9, 29, 12, 15)
    with pytest.raises(PrepError, match="in UTC"):
        mrms.parse_time("2023-09-29T08:15-04:00", "--start")
    for bad in ("29/09/2023", "2023-09-29", "2023-09-29T12", "2023-09-29 12:15"):
        with pytest.raises(PrepError, match="not a time"):
            mrms.parse_time(bad, "--start")


def test_file_times_cover_start_to_end():
    s = utc(2023, 9, 29, 12)
    assert mrms.file_times("RadarOnly_QPE_15M", s, s + dt.timedelta(minutes=45)) == [
        s + dt.timedelta(minutes=m) for m in (15, 30, 45)]
    assert mrms.file_times("PrecipRate", s, s + dt.timedelta(minutes=4)) == [
        s + dt.timedelta(minutes=2), s + dt.timedelta(minutes=4)]
    assert mrms.file_times("MultiSensor_QPE_01H_Pass2", s, s + dt.timedelta(hours=1)) == [
        s + dt.timedelta(hours=1)]
    with pytest.raises(PrepError, match="whole multiple of 3600"):
        mrms.file_times("MultiSensor_QPE_01H_Pass2", s + dt.timedelta(minutes=15),
                        s + dt.timedelta(hours=2))
    with pytest.raises(PrepError, match="--end .* whole multiple of 120"):
        mrms.file_times("PrecipRate", s, s + dt.timedelta(minutes=5))
    with pytest.raises(PrepError, match="must be after"):
        mrms.file_times("PrecipRate", s, s)
    with pytest.raises(PrepError, match="must be one of"):
        mrms.file_times("SeamlessHSR", s, s + dt.timedelta(hours=1))


def test_file_count_limit(monkeypatch):
    s = utc(2023, 9, 29, 12)
    monkeypatch.setattr(mrms, "MAX_FILES", 3)
    assert len(mrms.file_times("PrecipRate", s, s + dt.timedelta(minutes=6))) == 3
    with pytest.raises(PrepError, match="4 files of PrecipRate; at most 3"):
        mrms.file_times("PrecipRate", s, s + dt.timedelta(minutes=8))


def test_names_and_url():
    t = utc(2023, 9, 29, 12, 2)
    assert mrms.file_name("PrecipRate", t) == "MRMS_PrecipRate_00.00_20230929-120200.grib2.gz"
    assert mrms.url("PrecipRate", t) == (
        "https://noaa-mrms-pds.s3.amazonaws.com/CONUS/PrecipRate_00.00/20230929/"
        "MRMS_PrecipRate_00.00_20230929-120200.grib2.gz")


# ---------------------------------------------------------------- reading

def test_read_checks_element_unit_cell_and_time(tmp_path, monkeypatch):
    t = utc(2023, 9, 29, 12, 15)
    p = grib(tmp_path, [[1.0, 2.0]], -74.0, 40.7, "RadarOnly_QPE_15M", t)
    a, tr, shape = mrms.read(p, "RadarOnly_QPE_15M", t)
    assert a is None and shape == (1, 2) and abs(tr.c + 74.0) < 1e-12
    with pytest.raises(PrepError, match="valid time"):
        mrms.read(p, "RadarOnly_QPE_15M", t + dt.timedelta(minutes=15))
    q = grib(tmp_path / "x", [[1.0, 2.0]], -74.0, 40.7, "PrecipRate", t,
             element="RadarOnly_QPE_15M")
    with pytest.raises(PrepError, match="holds 'RadarOnly_QPE_15M', not PrecipRate"):
        mrms.read(q, "PrecipRate", t)
    monkeypatch.setitem(mrms.PRODUCTS, "RadarOnly_QPE_15M", (900, "depth", "[in]", (6, 45)))
    with pytest.raises(PrepError, match=r"unit '\[mm\]', not \[in\]"):
        mrms.read(p, "RadarOnly_QPE_15M", t)
    monkeypatch.undo()
    c = grib(tmp_path / "c", [[1.0, 2.0]], -74.0, 40.7, "RadarOnly_QPE_15M", t, cell=0.02)
    with pytest.raises(PrepError, match=r"x 0.02 degree, not 0.01"):
        mrms.read(c, "RadarOnly_QPE_15M", t)
    raw = bytearray(p.read_bytes())
    raw[40:120] = bytes(80)        # damaged deflate data
    p.write_bytes(bytes(raw))
    with pytest.raises(PrepError, match="not a gzip file, or a damaged one"):
        mrms.read(p, "RadarOnly_QPE_15M", t)
    bad = tmp_path / "y" / mrms.file_name("PrecipRate", t)
    bad.parent.mkdir()
    bad.write_bytes(b"<Error>NoSuchKey</Error>")
    with pytest.raises(PrepError, match="not a gzip file"):
        mrms.read(bad, "PrecipRate", t)


def test_local_file_takes_gz_or_plain_not_both(tmp_path):
    t = utc(2023, 9, 29, 12, 15)
    assert mrms.local_file(tmp_path, "RadarOnly_QPE_15M", t) is None
    p = grib(tmp_path, [[1.0]], -74.0, 40.7, "RadarOnly_QPE_15M", t)
    assert mrms.local_file(tmp_path, "RadarOnly_QPE_15M", t) == p
    plain = p.with_suffix("")
    plain.write_bytes(gzip.decompress(p.read_bytes()))
    p.unlink()
    assert mrms.local_file(tmp_path, "RadarOnly_QPE_15M", t) == plain
    p.write_bytes(gzip.compress(plain.read_bytes()))
    with pytest.raises(PrepError, match="keep one"):
        mrms.local_file(tmp_path, "RadarOnly_QPE_15M", t)


# ---------------------------------------------------------------- weights

def read_values(p):
    from rasterio.io import MemoryFile
    with MemoryFile(gzip.decompress(p.read_bytes())) as m, m.open() as r:
        return r.read(1).astype(float)


def overlap(lo, hi, a, b):
    return np.clip(np.minimum(hi, b) - np.maximum(lo, a), 0.0, None)


def test_weights_closed_form_on_plate_carree(tmp_path):
    """MRMS cells are rectangles in EQC: each rain cell is the 1-D overlaps' product."""
    lon0, lat1 = -74.0, 40.7
    t = utc(2023, 9, 29, 12, 15)
    p = grib(tmp_path, np.arange(1.0, 13.0).reshape(3, 4) * 0.5, lon0, lat1,
             "RadarOnly_QPE_15M", t)
    v = read_values(p)       # as packed in the GRIB2 file
    d = A * 0.01                                  # MRMS cell, m
    xe = A * lon0 + d * np.arange(5)              # MRMS column edges
    ye = A * lat1 - d * np.arange(4)              # MRMS row edges, north first
    rain = Grid(EQC, xe[0] + 0.45 * d, ye[3] + 0.3 * d, 10, 8, 0.31 * d)
    _, tr, shape = mrms.read(p, "RadarOnly_QPE_15M", t)
    w = mrms.Weights(rain, tr, shape)
    vals, _, _ = mrms.read(p, "RadarOnly_QPE_15M", t, w)
    got = w.apply(vals, "test")
    want = np.zeros(rain.shape)
    xs = rain.x0 + np.arange(rain.nx + 1) * rain.cell
    ys = rain.y1 - np.arange(rain.ny + 1) * rain.cell
    for i in range(rain.ny):
        oy = overlap(ys[i + 1], ys[i], ye[1:], ye[:-1])
        for j in range(rain.nx):
            ox = overlap(xs[j], xs[j + 1], xe[:-1], xe[1:])
            want[i, j] = (oy[:, None] * ox[None, :] * v).sum() / rain.cell ** 2
    assert np.abs(got - want).max() < 1e-9
    # by hand: the first column spans 0.45 to 0.76 of MRMS column 0, the second
    # 0.76 to 1.07 (0.24 / 0.31 in column 0); the top row, 2.47 to 2.78 cells
    # above the southern edge, is inside MRMS row 0
    assert abs(got[0, 0] - v[0, 0]) < 1e-12
    assert abs(got[0, 1] - (0.24 * v[0, 0] + 0.07 * v[0, 1]) / 0.31) < 1e-9
    assert w.n_edge > 0 and w.in_cell.size > 0


def utm_source(tmp_path, product, t, values=None, gz=True):
    """MRMS-like cells of 0.01 degree over the UTM grid of args() (lon -74.06.., lat ..40.72)."""
    if values is None:
        r, c = np.mgrid[0:12, 0:15]
        values = 0.25 * ((7 * r + 3 * c) % 11) + 0.5 * r
    return grib(tmp_path / "data" / product, values, -74.06, 40.72, product, t, gz=gz)


def mrms_poly(transform, r, c, n):
    from pyproj import Transformer
    from shapely.geometry import Polygon
    to = Transformer.from_crs("EPSG:4326", UTM, always_xy=True)
    s = np.arange(n) / n
    u = np.concatenate([s, np.ones(n), 1.0 - s, np.zeros(n)])
    v = np.concatenate([np.zeros(n), s, np.ones(n), 1.0 - s])
    x, y = to.transform(transform.c + (c + u) * transform.a, transform.f + (r + v) * transform.e)
    return Polygon(np.column_stack([x, y]))


def test_weights_keep_the_mrms_volume_in_utm(tmp_path):
    """Volume over the rain grid against MRMS cells drawn on their own (64 points
    an edge) and cut by the whole rain grid; and each cell against point sampling."""
    from pyproj import Transformer
    from shapely.geometry import box
    t = utc(2023, 9, 29, 12, 15)
    p = utm_source(tmp_path, "RadarOnly_QPE_15M", t)
    v = read_values(p)
    rain = Grid(UTM, 583010.0, 4500020.0, 41, 29, 97.0)
    _, tr, shape = mrms.read(p, "RadarOnly_QPE_15M", t)
    w = mrms.Weights(rain, tr, shape)
    vals, _, _ = mrms.read(p, "RadarOnly_QPE_15M", t, w)
    got = w.apply(vals, "test")
    outer = box(rain.x0, rain.y0, rain.x1, rain.y1)
    want = sum(v[r, c] * mrms_poly(tr, r, c, 64).intersection(outer).area
               for r in range(shape[0]) for c in range(shape[1]))
    vol = got.sum() * rain.cell ** 2
    assert abs(vol / want - 1.0) < 1e-7
    # point sampling: 40 x 40 points a rain cell
    to_ll = Transformer.from_crs(UTM, "EPSG:4326", always_xy=True)
    s = (np.arange(40) + 0.5) / 40 * rain.cell
    for i, j in [(0, 0), (3, 7), (10, 20), (28, 40), (15, 33)] + [
            tuple(np.argwhere(np.isin(np.arange(rain.nx * rain.ny), w.edge_cell)
                              .reshape(rain.shape))[k]) for k in (0, 50, 200)]:
        X, Y = np.meshgrid(rain.x0 + j * rain.cell + s, rain.y1 - i * rain.cell - s)
        lon, lat = to_ll.transform(X, Y)
        c = np.floor((lon - tr.c) / tr.a).astype(int)
        r = np.floor((lat - tr.f) / tr.e).astype(int)
        assert abs(v[r, c].mean() - got[i, j]) < 0.05 * (v.max() - v.min())


def test_weights_stop_outside_the_mrms_grid(tmp_path):
    t = utc(2023, 9, 29, 12, 15)
    p = utm_source(tmp_path, "RadarOnly_QPE_15M", t)
    _, tr, shape = mrms.read(p, "RadarOnly_QPE_15M", t)
    with pytest.raises(PrepError, match="not inside the MRMS grid"):
        mrms.Weights(Grid(UTM, 583000.0, 4500000.0, 400, 30, 100.0), tr, shape)


def test_missing_values_stop_only_over_the_rain_grid(tmp_path):
    t = utc(2023, 9, 29, 12, 15)
    v = np.ones((12, 15))
    v[0, 14] = -3.0      # no coverage, outside the window
    p = utm_source(tmp_path, "RadarOnly_QPE_15M", t, v)
    rain = Grid(UTM, 583000.0, 4500000.0, 40, 30, 100.0)
    _, tr, shape = mrms.read(p, "RadarOnly_QPE_15M", t)
    w = mrms.Weights(rain, tr, shape)
    vals, _, _ = mrms.read(p, "RadarOnly_QPE_15M", t, w)
    assert np.abs(w.apply(vals, "test") - 1.0).max() < 1e-12
    v[6, 6] = -1.0       # missing, under the grid (rows 4 to 7, columns 4 to 9)
    p = utm_source(tmp_path, "RadarOnly_QPE_15M", t, v)
    vals, _, _ = mrms.read(p, "RadarOnly_QPE_15M", t, w)
    with pytest.raises(PrepError, match="1 MRMS cells under 113 rain cells are missing"):
        w.apply(vals, "test")


def test_rain_grid():
    g = Grid(UTM, 583000.0, 4500000.0, 40, 30, 10.0)
    assert mrms.rain_grid(g, None) == (g, 1)
    r, k = mrms.rain_grid(g, 30.0)
    assert k == 3 and (r.nx, r.ny, r.cell, r.x0, r.y0) == (14, 10, 30.0, g.x0, g.y0)
    for bad in (25.0, 5.0, float("nan")):
        with pytest.raises(PrepError, match="--rain-cell"):
            mrms.rain_grid(g, bad)


# ---------------------------------------------------------------- command line

def test_cli_depths_become_rates_over_the_interval_before(tmp_path):
    s = utc(2023, 9, 29, 12)
    for m, depth in ((15, 2.0), (30, 0.0), (45, 5.5)):
        utm_source(tmp_path, "RadarOnly_QPE_15M", s + dt.timedelta(minutes=m),
                   np.full((12, 15), depth))
    out = prepare_rain.run(args(tmp_path, "--product", "RadarOnly_QPE_15M", "--start",
                                "2023-09-29T12:00", "--end", "2023-09-29T12:45",
                                "--rain-cell", "300"), log=lambda *_: None)
    idx = read_index(out)
    assert [t for t, _ in idx] == [0.0, 900.0, 1800.0, 2700.0]
    for (_, p), rate in zip(idx, (8.0, 0.0, 22.0, 0.0)):
        head, a = read_asc(p)
        assert a.shape == (10, 14) and head["cellsize"] == 300.0
        assert np.abs(a - rate).max() < 1e-9
    deck = (out / "rain.inputs").read_text()
    assert "flume.rain.type = gridded\n" in deck and "flume.rain.interpolation = step\n" in deck
    assert f"flume.rain.file = \"{out / 'rain' / 'index.txt'}\"" in deck
    report = (out / "rain.txt").read_text()
    assert "depth_mean_mm 7.5\n" in report and "files 3\n" in report


def test_cli_precip_rate_is_held_over_the_two_minutes_before(tmp_path):
    s = utc(2023, 9, 29, 12)
    for m, rate in ((2, 30.0), (4, 60.0), (6, 12.0)):
        utm_source(tmp_path, "PrecipRate", s + dt.timedelta(minutes=m),
                   np.full((12, 15), rate), gz=(m != 4))
    out = prepare_rain.run(args(tmp_path, "--product", "PrecipRate", "--start",
                                "2023-09-29T12:00Z", "--end", "2023-09-29T12:06Z"),
                           log=lambda *_: None)
    idx = read_index(out)
    assert [t for t, _ in idx] == [0.0, 120.0, 240.0, 360.0]
    assert [p.name for _, p in idx][:2] == ["rain_20230929-120000.asc",
                                           "rain_20230929-120200.asc"]
    for (_, p), rate in zip(idx, (30.0, 60.0, 12.0, 0.0)):
        assert np.abs(read_asc(p)[1] - rate).max() < 1e-9
    assert "depth_mean_mm 3.4\n" in (out / "rain.txt").read_text()


def test_cli_lists_missing_files(tmp_path):
    s = utc(2023, 9, 29, 12)
    utm_source(tmp_path, "PrecipRate", s + dt.timedelta(minutes=2))
    with pytest.raises(PrepError, match=r"no PrecipRate file for 2 of 3 times "
                                        r"\(2023-09-29T12:04, 2023-09-29T12:06\)"):
        prepare_rain.run(args(tmp_path, "--product", "PrecipRate", "--start",
                              "2023-09-29T12:00", "--end", "2023-09-29T12:06"))


def test_cli_stops_on_a_file_of_another_grid(tmp_path):
    s = utc(2023, 9, 29, 12)
    utm_source(tmp_path, "PrecipRate", s + dt.timedelta(minutes=2))
    grib(tmp_path / "data" / "PrecipRate", np.ones((12, 15)), -74.05, 40.72, "PrecipRate",
         s + dt.timedelta(minutes=4))
    with pytest.raises(PrepError, match="not that of the first file"):
        prepare_rain.run(args(tmp_path, "--product", "PrecipRate", "--start",
                              "2023-09-29T12:00", "--end", "2023-09-29T12:04"))


def test_download_fetches_only_missing_files(tmp_path, monkeypatch):
    s = utc(2023, 9, 29, 12)
    src = {}
    for m in (15, 30):
        t = s + dt.timedelta(minutes=m)
        p = utm_source(tmp_path / "src", "RadarOnly_QPE_15M", t, np.full((12, 15), 1.0))
        src[mrms.url("RadarOnly_QPE_15M", t)] = p.read_bytes()
    utm_source(tmp_path, "RadarOnly_QPE_15M", s + dt.timedelta(minutes=15),
               np.full((12, 15), 1.0))
    asked = []

    def fake(url, data=None, timeout=300):
        asked.append(url)
        return src[url]
    monkeypatch.setattr(fetch, "_open", fake)
    out = prepare_rain.run(args(tmp_path, "--product", "RadarOnly_QPE_15M", "--start",
                                "2023-09-29T12:00", "--end", "2023-09-29T12:30",
                                "--download"), log=lambda *_: None)
    assert asked == [mrms.url("RadarOnly_QPE_15M", s + dt.timedelta(minutes=30))]
    assert (tmp_path / "data" / "RadarOnly_QPE_15M" /
            mrms.file_name("RadarOnly_QPE_15M", s + dt.timedelta(minutes=30))).is_file()
    assert (f"source local {tmp_path / 'data' / 'RadarOnly_QPE_15M'}, 1 of 2 files downloaded "
            f"from {mrms.BUCKET}\n") in (out / "rain.txt").read_text()


def test_download_checks(tmp_path, monkeypatch):
    monkeypatch.setattr(fetch, "_open", lambda url, data=None, timeout=300: b"<Error/>")
    t = utc(2023, 9, 29, 12, 2)
    with pytest.raises(PrepError, match="not a whole gzip file"):
        mrms.download("PrecipRate", t, tmp_path / mrms.file_name("PrecipRate", t))
    assert not list(tmp_path.iterdir())
    # a download cut short is a gzip file that does not end: it is not kept
    whole = gzip.compress(bytes(range(256)) * 400)
    monkeypatch.setattr(fetch, "_open",
                        lambda url, data=None, timeout=300: whole[:len(whole) // 2])
    with pytest.raises(PrepError, match="not a whole gzip file"):
        mrms.download("PrecipRate", t, tmp_path / mrms.file_name("PrecipRate", t))
    assert not list(tmp_path.iterdir())
    with pytest.raises(PrepError, match="bucket starts on 2020-10-14"):
        mrms.download("MultiSensor_QPE_01H_Pass2", utc(2020, 10, 14),
                      tmp_path / "x.grib2.gz")


def test_cli_source_when_nothing_is_downloaded(tmp_path):
    s = utc(2023, 9, 29, 12)
    utm_source(tmp_path, "RadarOnly_QPE_15M", s + dt.timedelta(minutes=15))
    out = prepare_rain.run(args(tmp_path, "--product", "RadarOnly_QPE_15M", "--start",
                                "2023-09-29T12:00", "--end", "2023-09-29T12:15",
                                "--download"), log=lambda *_: None)
    assert (f"source local {tmp_path / 'data' / 'RadarOnly_QPE_15M'}\n"
            in (out / "rain.txt").read_text())


def test_cli_mean_depth_is_over_the_domain(tmp_path):
    """Rain cells of 300 m on 40 x 30 cells of 100 m: the last column of rain
    cells is one third in the domain; the mean must count only that third."""
    s = utc(2023, 9, 29, 12)
    v = np.zeros((12, 15))
    v[:, 9:] = 4.0       # 4 mm east of MRMS column 9, under the eastern edge only
    utm_source(tmp_path, "RadarOnly_QPE_15M", s + dt.timedelta(minutes=15), v)
    out = prepare_rain.run(args(tmp_path, "--product", "RadarOnly_QPE_15M", "--start",
                                "2023-09-29T12:00", "--end", "2023-09-29T12:15",
                                "--rain-cell", "300"), log=lambda *_: None)
    _, r = read_asc(read_index(out)[0][1])
    k, nx = 3, 40
    fx = np.minimum(k, nx - np.arange(14) * k) / k
    want = (r * 0.25 * fx[None, :]).sum() / (fx.sum() * 10)
    got = float(next(ln.split()[1] for ln in (out / "rain.txt").read_text().splitlines()
                     if ln.startswith("depth_mean_mm")))
    assert r[:, -1].max() > 0.0 and abs(got / want - 1.0) < 1e-5
    assert abs(got / (r.mean() * 0.25) - 1.0) > 1e-3     # not the mean over the rain grid


def test_cli_rerun_replaces_the_rain_and_a_failed_one_leaves_no_index(tmp_path):
    s = utc(2023, 9, 29, 12)
    for m in (2, 4, 6):
        utm_source(tmp_path, "PrecipRate", s + dt.timedelta(minutes=m), np.full((12, 15), 6.0))
    prepare_rain.run(args(tmp_path, "--product", "PrecipRate", "--start",
                          "2023-09-29T12:00", "--end", "2023-09-29T12:06"))
    out = prepare_rain.run(args(tmp_path, "--product", "PrecipRate", "--start",
                                "2023-09-29T12:04", "--end", "2023-09-29T12:06"))
    assert sorted(p.name for p in (out / "rain").iterdir()) == [
        "index.txt", "rain_20230929-120400.asc", "rain_end.asc"]
    p = tmp_path / "data" / "PrecipRate" / mrms.file_name("PrecipRate",
                                                          s + dt.timedelta(minutes=6))
    p.write_bytes(p.read_bytes()[:len(p.read_bytes()) // 2])     # cut short
    with pytest.raises(PrepError, match="not a gzip file, or a damaged one"):
        prepare_rain.run(args(tmp_path, "--product", "PrecipRate", "--start",
                              "2023-09-29T12:00", "--end", "2023-09-29T12:06"))
    assert not (out / "rain.inputs").exists() and not (out / "rain.txt").exists()
    assert sorted(p.name for p in (out / "rain").iterdir()) == [
        "index.txt", "rain_20230929-120400.asc", "rain_end.asc"]   # the last good run


def test_main_stops_with_a_message(tmp_path, capsys):
    with pytest.raises(SystemExit) as e:
        prepare_rain.main(["--crs", UTM, "--lower", "583000", "4500000", "--cells", "40", "30",
                           "--cell", "100", "--data", str(tmp_path), "--out", str(tmp_path / "o"),
                           "--start", "2023-09-29T12:00", "--end", "2023-09-29T11:00"])
    assert str(e.value.code).startswith("prepare_rain.py: --end 2023-09-29T11:00 must be after")


def test_read_stops_on_an_empty_file(tmp_path):
    t = utc(2023, 9, 29, 13)
    product = "MultiSensor_QPE_01H_Pass2"
    for name in (mrms.file_name(product, t), mrms.file_name(product, t)[:-3]):
        p = tmp_path / name
        p.write_bytes(gzip.compress(b"") if name.endswith(".gz") else b"")
        with pytest.raises(PrepError, match="empty; delete it, or download it again"):
            mrms.read(p, product, t)
        p.unlink()


def test_weights_of_a_wide_cell_on_the_central_meridian():
    """A 10 km cell centred on the central meridian of UTM 18N (lon -75), its
    north corners 2e-6 degree south of an MRMS row edge: the middle of its
    north edge is about 1.2e-5 degree north of that row edge, so the MRMS row
    above the corners holds part of the cell. The cell keeps its whole area."""
    from affine import Affine
    from pyproj import Transformer
    tr = Affine(0.01, 0.0, -130.0, 0.0, -0.01, 55.0)
    shape = (3500, 7000)
    lat_b = 55.0 - 1450 * 0.01   # 40.5, an MRMS row edge
    fwd = Transformer.from_crs("EPSG:4326", UTM, always_xy=True)
    inv = Transformer.from_crs(UTM, "EPSG:4326", always_xy=True)
    xc, yb = fwd.transform(-75.0, lat_b)
    x0 = xc - 5000.0
    ys = np.linspace(yb - 300.0, yb + 300.0, 60001)
    _, la = inv.transform(np.full_like(ys, x0), ys)
    y1 = ys[np.argmin(abs(la - (lat_b - 2e-6)))]
    _, lat_mid = inv.transform(xc, y1)
    assert lat_mid > lat_b + 1e-5
    w = mrms.Weights(Grid(UTM, x0, y1 - 10000.0, 1, 1, 10000.0), tr, shape)
    assert w.n_edge == 1
    np.testing.assert_allclose(w.edge_w.sum(), 1.0, atol=1e-9)
    rows = w.row0 + w.edge_src // w.ncol
    assert rows.min() == 1450 - 1   # the row north of the corners has a share


def rasterio_open(p):
    from rasterio.io import MemoryFile
    return MemoryFile(gzip.open(p).read()).open()


def test_read_sets_the_cell_to_a_hundredth_of_a_degree(tmp_path):
    """GDAL finds the cell from the first and last points (0.009999999714
    degree in the real files, 0.0099997 here); the grid read is 0.01 degree
    from a corner on whole micro-degrees."""
    t = utc(2023, 9, 29, 13)
    product = "MultiSensor_QPE_01H_Pass2"
    p = grib(tmp_path, np.zeros((12, 15)), -74.06, 40.72, product, t, cell=0.0099997)
    with rasterio_open(p) as r:   # what GDAL finds is off the 0.01 degree grid
        assert abs(r.transform.c + 74.06) > 1e-7 and abs(r.transform.f - 40.72) > 1e-7
    _, tr, shape = mrms.read(p, product, t)
    assert shape == (12, 15)
    assert (tr.a, tr.e, tr.c, tr.f) == (0.01, -0.01, -74.06, 40.72)


# ---------------------------------------------------------------- --missing

D = A * 0.01          # an MRMS cell in EQC, m
GAP_LOWER = (A * -74.0 + 1.25 * D, A * 40.7 - 2.75 * D)


def gap_files(tmp_path, first=15):
    """Three 15-minute files of 4 x 5 MRMS cells from (-74.0, 40.7), depths in mm:

        12:15  1 everywhere, 3 in (row 2, column 2)
        12:30  2 everywhere, (2, 2) missing (-1)
        12:45  0.5 everywhere, (2, 2) no coverage (-3) and (1, 1) missing (-1)

    Files before minute `first` are left out. The rain grid of gap_args() is
    2 rows of 4 cells of half an MRMS cell, a quarter cell off the MRMS edges:
    its columns are 0.25-0.75 of MRMS column 1, half of 1 and half of 2,
    0.25-0.75 of column 2, half of 2 and half of 3; its south row is inside
    MRMS row 2, its north row half in row 2 and half in row 1.
    """
    s = utc(2023, 9, 29, 12)
    f1 = np.full((4, 5), 1.0)
    f1[2, 2] = 3.0
    f2 = np.full((4, 5), 2.0)
    f2[2, 2] = -1.0
    f3 = np.full((4, 5), 0.5)
    f3[2, 2], f3[1, 1] = -3.0, -1.0
    for m, v in ((15, f1), (30, f2), (45, f3)):
        if m >= first:
            grib(tmp_path / "data" / "RadarOnly_QPE_15M", v, -74.0, 40.7, "RadarOnly_QPE_15M",
                 s + dt.timedelta(minutes=m))


def gap_args(tmp_path, *extra, start="2023-09-29T12:00"):
    return args(tmp_path, "--product", "RadarOnly_QPE_15M", "--start", start,
                "--end", "2023-09-29T12:45", *extra,
                crs=EQC, lower=GAP_LOWER, cells=(4, 2), cell=0.5 * D)


def fact(report, key):
    return [ln.split(" ", 1)[1] for ln in report.splitlines() if ln.split(" ", 1)[0] == key]


def test_missing_stop_is_the_default(tmp_path):
    gap_files(tmp_path)
    for extra in ((), ("--missing", "stop")):
        with pytest.raises(PrepError, match=r"MRMS_RadarOnly_QPE_15M_00.00_20230929-123000"
                                            r".grib2.gz: 1 MRMS cells under 6 rain cells are "
                                            r"missing \(below 0"):
            prepare_rain.run(gap_args(tmp_path, *extra), log=lambda *_: None)
        assert not (tmp_path / "out" / "rain.txt").exists()


def test_missing_zero_takes_0_and_counts(tmp_path):
    """By hand, depths in mm (rates are 4 x): 12:30 has 0 in MRMS (2, 2), so the
    south row is 2, (2 + 0)/2, 0, (0 + 2)/2 and the north row its mean with
    row 1, which is 2. 12:45 has 0 in (2, 2) and in (1, 1)."""
    gap_files(tmp_path)
    said = []
    out = prepare_rain.run(gap_args(tmp_path, "--missing", "zero"), log=said.append)
    idx = read_index(out)
    want = ([[4.0, 6.0, 8.0, 6.0], [4.0, 8.0, 12.0, 8.0]],       # 12:15, nothing missing
            [[8.0, 6.0, 4.0, 6.0], [8.0, 4.0, 0.0, 4.0]],        # 12:30
            [[1.0, 1.0, 1.0, 1.5], [2.0, 1.0, 0.0, 1.0]])        # 12:45
    for (_, p), w in zip(idx, want):
        assert np.abs(read_asc(p)[1] - np.array(w)).max() < 1e-6
    report = (out / "rain.txt").read_text()
    assert fact(report, "missing") == ["zero (a missing MRMS value under the rain grid "
                                       "takes 0)"]
    assert fact(report, "missing_filled_files") == ["2 of 3"]
    assert fact(report, "missing_filled_file") == [
        "MRMS_RadarOnly_QPE_15M_00.00_20230929-123000.grib2.gz mrms_cells 1 rain_cells 6",
        "MRMS_RadarOnly_QPE_15M_00.00_20230929-124500.grib2.gz mrms_cells 2 rain_cells 7"]
    assert fact(report, "missing_filled_mrms_cells") == ["3"]
    assert fact(report, "missing_filled_rain_cells") == ["13"]
    assert fact(report, "missing_previous_longest_run") == []      # a line of previous only
    # the mean depth: (14 + 10 + 2.125) mm over 8 cells
    assert abs(float(fact(report, "depth_mean_mm")[0]) - 3.265625) < 1e-5
    assert said == [
        "--missing zero: MRMS_RadarOnly_QPE_15M_00.00_20230929-123000.grib2.gz: 1 missing "
        "MRMS cells under 6 rain cells filled",
        "--missing zero: MRMS_RadarOnly_QPE_15M_00.00_20230929-124500.grib2.gz: 2 missing "
        "MRMS cells under 7 rain cells filled"]


def test_missing_previous_takes_the_file_before_and_carries_a_fill_on(tmp_path):
    """By hand, depths in mm: at 12:30 MRMS (2, 2) takes the 3 of 12:15. At
    12:45 it is still missing and takes that 3 again (a fill carried on),
    and (1, 1) takes the 2 of 12:30, not the 1 of 12:15."""
    gap_files(tmp_path)
    said = []
    out = prepare_rain.run(gap_args(tmp_path, "--missing", "previous"), log=said.append)
    idx = read_index(out)
    want = ([[4.0, 6.0, 8.0, 6.0], [4.0, 8.0, 12.0, 8.0]],
            [[8.0, 9.0, 10.0, 9.0], [8.0, 10.0, 12.0, 10.0]],
            [[5.0, 6.0, 7.0, 4.5], [2.0, 7.0, 12.0, 7.0]])
    for (_, p), w in zip(idx, want):
        assert np.abs(read_asc(p)[1] - np.array(w)).max() < 1e-6
    report = (out / "rain.txt").read_text()
    assert fact(report, "missing") == ["previous (a missing MRMS value under the rain grid "
                                       "takes the value of the same MRMS cell in the file "
                                       "before)"]
    assert fact(report, "missing_filled_files") == ["2 of 3"]
    assert fact(report, "missing_filled_file") == [
        "MRMS_RadarOnly_QPE_15M_00.00_20230929-123000.grib2.gz mrms_cells 1 rain_cells 6",
        "MRMS_RadarOnly_QPE_15M_00.00_20230929-124500.grib2.gz mrms_cells 2 rain_cells 7"]
    assert fact(report, "missing_filled_mrms_cells") == ["3"]
    assert fact(report, "missing_filled_rain_cells") == ["13"]
    # (2, 2) is filled at 12:30 and at 12:45: 2 files in a row, 2 x 900 s
    assert fact(report, "missing_previous_longest_run") == ["2 files (1800 s)"]
    assert said[-1] == ("--missing previous: the longest run of fills of one MRMS cell is "
                        "2 files (1800 s)") and len(said) == 3
    # the mean depth: (14 + 19 + 12.625) mm over 8 cells
    assert abs(float(fact(report, "depth_mean_mm")[0]) - 5.703125) < 1e-5


def test_missing_previous_stops_in_the_first_file(tmp_path):
    gap_files(tmp_path, first=30)
    with pytest.raises(PrepError, match=r"123000.grib2.gz: 1 MRMS cells under 6 rain cells "
                                        r"are missing .*--missing previous has no file before "
                                        r"the first"):
        prepare_rain.run(gap_args(tmp_path, "--missing", "previous", start="2023-09-29T12:15"),
                         log=lambda *_: None)
    assert not (tmp_path / "out" / "rain.txt").exists()
    # zero has no such limit: the same files give the 12:30 grid of the test above
    out = prepare_rain.run(gap_args(tmp_path, "--missing", "zero", start="2023-09-29T12:15"),
                           log=lambda *_: None)
    assert np.abs(read_asc(read_index(out)[0][1])[1]
                  - np.array([[8.0, 6.0, 4.0, 6.0], [8.0, 4.0, 0.0, 4.0]])).max() < 1e-6


def test_missing_outside_the_rain_grid_is_not_filled_or_counted(tmp_path):
    s = utc(2023, 9, 29, 12)
    v = np.full((4, 5), 1.0)
    v[0, 0] = v[3, 4] = -1.0       # in the window read, under no rain cell
    for m in (15, 30):
        grib(tmp_path / "data" / "RadarOnly_QPE_15M", v, -74.0, 40.7, "RadarOnly_QPE_15M",
             s + dt.timedelta(minutes=m))
    a = gap_args(tmp_path, "--missing", "previous")
    a.end = "2023-09-29T12:30"
    said = []
    out = prepare_rain.run(a, log=said.append)
    report = (out / "rain.txt").read_text()
    assert fact(report, "missing_filled_files") == ["0 of 2"]
    assert fact(report, "missing_filled_file") == []
    assert fact(report, "missing_filled_mrms_cells") == ["0"]
    assert fact(report, "missing_filled_rain_cells") == ["0"] and said == []
    assert fact(report, "missing_previous_longest_run") == ["0 files (0 s)"]


def test_missing_previous_longest_run_starts_again_when_a_cell_is_read(tmp_path):
    """Four files: MRMS (2, 2) is missing in the second and in the fourth and
    read in the third (5 mm), (1, 1) is missing in the fourth only. No cell
    is filled twice in a row: the longest run is 1 file, and the fourth file
    takes the 5 of the third, not the value carried from the first."""
    s = utc(2023, 9, 29, 12)
    for m, centre, other in ((15, 3.0, 1.0), (30, -1.0, 1.0), (45, 5.0, 1.0),
                             (60, -1.0, -1.0)):
        v = np.full((4, 5), 1.0)
        v[2, 2], v[1, 1] = centre, other
        grib(tmp_path / "data" / "RadarOnly_QPE_15M", v, -74.0, 40.7, "RadarOnly_QPE_15M",
             s + dt.timedelta(minutes=m))
    a = gap_args(tmp_path, "--missing", "previous")
    a.end = "2023-09-29T13:00"
    said = []
    out = prepare_rain.run(a, log=said.append)
    report = (out / "rain.txt").read_text()
    assert fact(report, "missing_filled_files") == ["2 of 4"]
    assert fact(report, "missing_filled_mrms_cells") == ["3"]
    assert fact(report, "missing_previous_longest_run") == ["1 files (900 s)"]
    assert said[-1].endswith("is 1 files (900 s)")
    # the south row of the fourth grid, in mm: 1, (1 + 5)/2, 5, (5 + 1)/2
    assert np.abs(read_asc(read_index(out)[3][1])[1][1]
                  - 4.0 * np.array([1.0, 3.0, 5.0, 3.0])).max() < 1e-6


def gap_source(tmp_path, how):
    """The MRMS source of prepare_rain.py on the files of gap_files()."""
    a = gap_args(tmp_path, "--missing", how)
    grid = Grid(a.crs, a.lower[0], a.lower[1], a.cells[0], a.cells[1], a.cell)
    rain, _ = mrms.rain_grid(grid, None)
    return prepare_rain._Mrms(a, rain, utc(2023, 9, 29, 12), utc(2023, 9, 29, 12, 45),
                              lambda *_: None)


def test_missing_a_second_pass_over_the_files_is_as_the_first(tmp_path):
    gap_files(tmp_path)
    for how, n_lines in (("zero", 6), ("previous", 7)):
        src = gap_source(tmp_path, how)
        first = [(t0, t1, r.copy()) for t0, t1, r in src.grids()]
        facts = src.facts()
        again = [(t0, t1, r.copy()) for t0, t1, r in src.grids()]
        assert len(first) == len(again) == 3
        for (a0, a1, ra), (b0, b1, rb) in zip(first, again):
            assert (a0, a1) == (b0, b1) and np.array_equal(ra, rb)
        assert src.facts() == facts and len(src.fill.files) == 2
        assert len([k for k, _ in facts if k.startswith("missing")]) == n_lines


def test_missing_previous_keeps_its_own_copy_of_the_file_before(tmp_path):
    """The window is the whole 4 x 5 file, so MRMS (2, 2) is value 12."""
    gap_files(tmp_path)
    fill = gap_source(tmp_path, "previous").fill
    assert (fill.weights.nrow, fill.weights.ncol) == (4, 5)
    w1 = np.full(20, 1.0)
    w1[12] = 3.0
    got = fill.fill(w1, "first")
    w1[:] = 70.0          # the caller changes what it gave and what it got
    got[:] = 80.0
    w2 = np.full(20, 2.0)
    w2[12] = -1.0
    got = fill.fill(w2, "second")
    assert got[12] == 3.0 and w2[12] == -1.0 and fill.files == [("second", 1, 6)]
    got[:] = 90.0
    w3 = np.full(20, 0.5)
    w3[12] = -3.0
    assert fill.fill(w3, "third")[12] == 3.0 and fill.longest == 2


# rain.txt of the run below as written before --missing, without the lines of the
# date and of the source (they hold today's date and the test folder)
BEFORE_MISSING = """crs {crs}
x0 {x0!r}
y0 {y0!r}
nx 4
ny 2
cell {cell!r}
product RadarOnly_QPE_15M
start 2023-09-29T12:00:00Z
end 2023-09-29T12:15:00Z
step_s 900
files 1
rain_cell {cell!r}
rain_cells 4 2
rain_method exact area weights of the MRMS cells (6 of 8 rain cells cut by an MRMS edge)
mrms_window cols 0 to 4 rows 0 to 3
depth_mean_mm 1.75
depth_max_mm 3
rate_max_mm_h 12
"""


def test_missing_off_writes_what_it_wrote_before(tmp_path):
    """Without --missing, and with --missing stop, rain.txt has no new line and
    the files are the same bytes; a fill option on data without a gap changes
    only rain.txt, by its own lines."""
    gap_files(tmp_path)
    got = {}
    for name, extra in (("off", ()), ("stop", ("--missing", "stop")),
                        ("zero", ("--missing", "zero")), ("previous", ("--missing", "previous"))):
        a = gap_args(tmp_path, *extra)
        a.end = "2023-09-29T12:15"
        out = prepare_rain.run(a, log=lambda *_: None)
        got[name] = {p.relative_to(out).as_posix(): p.read_bytes()
                     for p in sorted(out.rglob("*")) if p.is_file()}
    assert sorted(got["off"]) == ["rain.inputs", "rain.txt", "rain/index.txt",
                                  "rain/rain_20230929-120000.asc", "rain/rain_end.asc"]
    report = got["off"]["rain.txt"].decode()
    kept = "".join(ln + "\n" for ln in report.splitlines()
                   if not ln.startswith(("date ", "source ")))
    assert kept == BEFORE_MISSING.format(crs=EQC, x0=GAP_LOWER[0], y0=GAP_LOWER[1],
                                         cell=0.5 * D)
    assert "missing" not in kept
    assert got["off"]["rain/rain_20230929-120000.asc"].decode().splitlines()[-2:] == [
        "4 6 8 6", "4 8 12 8"]
    assert got["stop"] == got["off"]
    for how in ("zero", "previous"):
        assert {k: v for k, v in got[how].items() if k != "rain.txt"} == {
            k: v for k, v in got["off"].items() if k != "rain.txt"}
        lines = got[how]["rain.txt"].decode().splitlines()
        new = [ln for ln in lines if ln.startswith("missing")]
        assert [ln for ln in lines if ln not in new] == report.splitlines()
        assert new[0].startswith(f"missing {how} (")
        assert new[1:] == ["missing_filled_files 0 of 1", "missing_filled_mrms_cells 0",
                           "missing_filled_rain_cells 0"] + (
            ["missing_previous_longest_run 0 files (0 s)"] if how == "previous" else [])


def test_missing_value_must_be_one_of_three(tmp_path):
    gap_files(tmp_path)
    for bad in ("fill", "Zero", "", "next"):
        with pytest.raises(PrepError, match=rf"^--missing {bad}: must be one of stop, zero, "
                                            rf"previous$"):
            prepare_rain.run(gap_args(tmp_path, "--missing", bad), log=lambda *_: None)
    with pytest.raises(PrepError, match="--missing nearest: must be one of"):
        mrms.Fill(None, "nearest")
    with pytest.raises(PrepError, match="--missing stop: must be one of"):
        mrms.Fill(None, "stop")      # stop needs no Fill
    a = gap_args(tmp_path, "--missing", "fill")
    with pytest.raises(SystemExit) as e:
        prepare_rain.main(["--crs", a.crs, "--lower", repr(a.lower[0]), repr(a.lower[1]),
                           "--cells", "4", "2", "--cell", repr(a.cell), "--data", str(a.data),
                           "--out", str(a.out), "--start", a.start, "--end", a.end,
                           "--product", a.product, "--missing", "fill"])
    assert e.value.code == "prepare_rain.py: --missing fill: must be one of stop, zero, previous"
    assert not a.out.exists()


def test_missing_is_for_mrms_only(tmp_path):
    for extra, other in ((("--aorc",), "--aorc"), (("--hrrr", "2023-09-29T12:00"), "--hrrr")):
        for how in ("stop", "zero", "previous"):
            with pytest.raises(PrepError, match=f"^--missing: for MRMS rain, not with {other}$"):
                prepare_rain.run(gap_args(tmp_path, "--missing", how, *extra),
                                 log=lambda *_: None)
    a = gap_args(tmp_path, "--missing", "zero")
    a.data, a.product, a.netcdf = None, None, tmp_path / "rain.nc"
    with pytest.raises(PrepError, match="^--missing: for MRMS rain, not with --netcdf$"):
        prepare_rain.run(a, log=lambda *_: None)
    with pytest.raises(PrepError, match="^--missing nearest: must be one of"):
        a.missing = "nearest"        # the value is checked for every source
        prepare_rain.run(a, log=lambda *_: None)
