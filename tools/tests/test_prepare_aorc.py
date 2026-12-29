"""Tests of the AORC rain of tools/prepare_rain.py (--aorc) and tools/flume_prep/aorc.py.

No network. Each AORC store is written here as a Zarr version 2 store with
no compressor, laid out as the bucket's: time, latitude and longitude
arrays and APCP_surface (time, latitude, longitude) of 16-bit integers
times 0.1, in chunks. GDAL reads it as it reads the real stores. The
bucket is played by a stand-in for the download that copies from a
directory. Volumes are checked against the AORC cells drawn as polygons in
the run's system and cut by the domain with shapely, not with the tool's
weights.
Run from the repository: python3 -m pytest tools/tests
"""
import datetime as dt
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

pytest.importorskip("rasterio")
pytest.importorskip("shapely")

from flume_prep import aorc  # noqa: E402
from flume_prep.grid import PrepError, read_asc  # noqa: E402

import prepare_rain  # noqa: E402

UTC = dt.timezone.utc
D = aorc.CELL_DEG
LAT0, LON0, NLAT, NLON = 39.5, -105.7, 24, 40     # cell centres of the store's first row and column
CHUNKS = (4, 8, 16)
UTM = "EPSG:26913"
# a domain of 3 km x 2.4 km well inside the store: 30 x 24 cells of 100 m
X0, Y0, NX, NY, CELL = 455000.0, 4380000.0, 30, 24, 100.0


def utc(*a):
    return dt.datetime(*a, tzinfo=UTC)


def _array(root, name, a, chunks, dims, attrs=None, sep=None, fill=None):
    d = root / name
    d.mkdir(parents=True, exist_ok=True)
    meta = {"chunks": list(chunks), "compressor": None, "dtype": a.dtype.str,
            "fill_value": fill, "filters": None, "order": "C", "shape": list(a.shape),
            "zarr_format": 2}
    if sep:
        meta["dimension_separator"] = sep
    (d / ".zarray").write_text(json.dumps(meta))
    (d / ".zattrs").write_text(json.dumps({"_ARRAY_DIMENSIONS": dims, **(attrs or {})}))
    counts = [-(-n // c) for n, c in zip(a.shape, chunks)]
    for idx in np.ndindex(*counts):
        block = np.zeros(chunks, a.dtype)
        sl = tuple(slice(k * c, min((k + 1) * c, n)) for k, c, n in zip(idx, chunks, a.shape))
        part = a[sl]
        block[tuple(slice(0, s) for s in part.shape)] = part
        (d / (sep or ".").join(str(k) for k in idx)).write_bytes(block.tobytes(order="C"))


def write_store(root, first_end, rain_mm, lat0=LAT0, lon0=LON0, dlat=D, dlon=D,
                units="kg/m^2", dims=("time", "latitude", "longitude"), times=None,
                raw=None):
    """A store whose hour k ends at first_end + k h and holds rain_mm[k]
    (rows south first), packed as int16 of 0.1 mm."""
    rain_mm = np.asarray(rain_mm, float)
    nt, ny, nx = rain_mm.shape
    root.mkdir(parents=True, exist_ok=True)
    (root / ".zgroup").write_text(json.dumps({"zarr_format": 2}))
    (root / ".zattrs").write_text("{}")
    t = (first_end.timestamp() + 3600.0 * np.arange(nt)) if times is None else np.asarray(times)
    _array(root, "time", t.astype("<f8"), (CHUNKS[0],), ["time"],
           {"units": "seconds since 1970-01-01"})
    _array(root, "latitude", (lat0 + dlat * np.arange(ny)).astype("<f8"), (CHUNKS[1],),
           ["latitude"])
    _array(root, "longitude", (lon0 + dlon * np.arange(nx)).astype("<f8"), (CHUNKS[2],),
           ["longitude"])
    packed = np.rint(rain_mm * 10.0).astype("<i2") if raw is None else raw.astype("<i2")
    _array(root, "APCP_surface", packed, CHUNKS, list(dims),
           {"units": units, "scale_factor": 0.1, "missing_value": -32767, "_FillValue": -32767},
           sep=".")
    return root


def run_args(data, start, end, out, download=False, extra=()):
    a = ["--crs", UTM, "--lower", str(X0), str(Y0), "--cells", str(NX), str(NY),
         "--cell", str(CELL), "--start", start, "--end", end, "--aorc", "--data", str(data),
         "--out", str(out), *extra]
    return prepare_rain.parse(a + (["--download"] if download else []))


def grids(out):
    """(time s, rain grid north first) of the index of a run."""
    rows = []
    for line in (out / "rain" / "index.txt").read_text().splitlines():
        w = line.split("#")[0].split()
        if w:
            rows.append((float(w[0]), read_asc(out / "rain" / w[1])[1]))
    return rows


def depth_volume_by_polygons(rain_mm):
    """Rain volume (m3) on the domain of the AORC cells of rain_mm (one hour,
    rows south first), each cell a lon-lat rectangle drawn with many points."""
    import shapely
    from pyproj import Transformer
    to = Transformer.from_crs(4326, UTM, always_xy=True)
    dom = shapely.box(X0, Y0, X0 + NX * CELL, Y0 + NY * CELL)
    vol = 0.0
    s = np.linspace(0.0, 1.0, 41)
    for j in range(rain_mm.shape[0]):
        for i in range(rain_mm.shape[1]):
            if rain_mm[j, i] == 0.0:
                continue
            w, so = LON0 + (i - 0.5) * D, LAT0 + (j - 0.5) * D
            lon = np.concatenate([w + D * s, np.full(41, w + D), w + D * s[::-1], np.full(41, w)])
            lat = np.concatenate([np.full(41, so), so + D * s, np.full(41, so + D),
                                  so + D * s[::-1]])
            x, y = to.transform(lon, lat)
            a = shapely.area(shapely.intersection(shapely.Polygon(np.c_[x, y]), dom))
            vol += a * rain_mm[j, i] / 1000.0
    return vol


def fields(nt, seed=1):
    r = np.random.default_rng(seed)
    return np.round(r.uniform(0.0, 20.0, (nt, NLAT, NLON)), 1)


@pytest.fixture
def bucket(tmp_path, monkeypatch):
    """A stand-in bucket: aorc._fetch copies from tmp_path/bucket; returns the
    folder and the list of the URLs fetched."""
    root = tmp_path / "bucket"
    got = []

    def fake(url, path):
        rel = url[len(aorc.BUCKET) + 1:]
        src = root / rel
        if not src.is_file():
            raise PrepError(f"download from {url} failed: HTTP Error 404: Not Found")
        got.append(rel)
        path.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, path)
    monkeypatch.setattr(aorc, "_fetch", fake)
    return root, got


def test_hours_cover_the_period():
    h = aorc.hours(utc(2013, 9, 12, 18), utc(2013, 9, 12, 21))
    assert h == [utc(2013, 9, 12, 19), utc(2013, 9, 12, 20), utc(2013, 9, 12, 21)]
    with pytest.raises(PrepError, match="--start 2013-09-12T18:30:00: AORC rain needs whole"):
        aorc.hours(utc(2013, 9, 12, 18, 30), utc(2013, 9, 12, 20))
    with pytest.raises(PrepError, match="--end 2013-09-12T20:00:10: AORC rain needs whole"):
        aorc.hours(utc(2013, 9, 12, 18), utc(2013, 9, 12, 20, 0, 10))
    assert aorc.year_of(utc(2014, 1, 1, 0)) == 2014
    with pytest.raises(PrepError, match="AORC starts"):
        aorc.hours(utc(1979, 1, 31, 23), utc(1979, 2, 1, 3))
    assert aorc.hours(utc(1979, 2, 1, 0), utc(1979, 2, 1, 1)) == [utc(1979, 2, 1, 1)]


def test_each_hour_is_the_rain_of_the_hour_that_ends_at_its_time(tmp_path):
    # hour k of the store ends at 00:00 + k h and holds k + 1 mm everywhere
    nt = 8
    rain = np.ones((nt, NLAT, NLON)) * (np.arange(nt) + 1.0)[:, None, None]
    write_store(tmp_path / "data" / "aorc" / "2013.zarr", utc(2013, 9, 12, 0), rain)
    out = tmp_path / "out"
    prepare_rain.run(run_args(tmp_path / "data", "2013-09-12T02:00", "2013-09-12T05:00", out))
    g = grids(out)
    # the hours ending 03:00, 04:00 and 05:00: store hours 3, 4, 5, rain 4, 5, 6 mm
    assert [t for t, _ in g] == [0.0, 3600.0, 7200.0, 10800.0]
    for (t, a), want in zip(g[:3], (4.0, 5.0, 6.0)):
        assert np.allclose(a, want, rtol=0, atol=1e-9), t
    assert np.all(g[3][1] == 0.0)
    txt = (out / "rain.txt").read_text()
    assert "depth_mean_mm 15\n" in txt and "hours 3\n" in txt


def test_rain_keeps_the_volume_of_the_aorc_cells(tmp_path):
    nt = 3
    rain = fields(nt)
    write_store(tmp_path / "data" / "aorc" / "2013.zarr", utc(2013, 9, 12, 1), rain)
    out = tmp_path / "out"
    prepare_rain.run(run_args(tmp_path / "data", "2013-09-12T00:00", "2013-09-12T03:00", out))
    g = grids(out)
    for k in range(nt):
        got = g[k][1].sum() * CELL * CELL / 1000.0          # mm/h over 1 h, to m3
        want = depth_volume_by_polygons(rain[k])
        assert abs(got - want) <= 1e-6 * want, k


def test_rows_are_north_first(tmp_path):
    # rain only in the southern half of the store's rows that the domain meets
    from pyproj import Transformer
    _, lat_mid = Transformer.from_crs(UTM, 4326, always_xy=True).transform(
        X0 + NX * CELL / 2, Y0 + NY * CELL / 2)
    j_mid = int(round((lat_mid - LAT0) / D))
    rain = np.zeros((1, NLAT, NLON))
    rain[0, :j_mid] = 10.0
    write_store(tmp_path / "data" / "aorc" / "2013.zarr", utc(2013, 9, 12, 1), rain)
    out = tmp_path / "out"
    prepare_rain.run(run_args(tmp_path / "data", "2013-09-12T00:00", "2013-09-12T01:00", out))
    a = grids(out)[0][1]
    assert a[-1].min() == 10.0 and a[0].max() == 0.0      # south row wet, north row dry


def test_a_period_across_the_new_year_reads_two_stores(tmp_path):
    write_store(tmp_path / "data" / "aorc" / "2013.zarr", utc(2013, 12, 31, 20),
                np.full((4, NLAT, NLON), 2.0))                # hours ending 20:00 to 23:00
    write_store(tmp_path / "data" / "aorc" / "2014.zarr", utc(2014, 1, 1, 0),
                np.full((4, NLAT, NLON), 7.0))                # hours ending 00:00 to 03:00
    out = tmp_path / "out"
    prepare_rain.run(run_args(tmp_path / "data", "2013-12-31T22:00", "2014-01-01T01:00", out))
    g = grids(out)
    assert [float(a.mean()) for _, a in g] == pytest.approx([2.0, 7.0, 7.0, 0.0], abs=1e-12)


def test_download_fetches_only_the_chunks_of_the_grid(tmp_path, bucket):
    root, got = bucket
    write_store(root / "2013.zarr", utc(2013, 9, 12, 1), fields(12))
    data, out = tmp_path / "data", tmp_path / "out"
    prepare_rain.run(run_args(data, "2013-09-12T04:00", "2013-09-12T06:00", out, download=True))
    names = sorted(g.split("/")[-1] for g in got if g.startswith("2013.zarr/APCP_surface/")
                   and not g.split("/")[-1].startswith("."))
    # hours ending 05:00 and 06:00 are time indices 4 and 5: time chunk 1 only
    assert names and all(n.startswith("1.") for n in names), names
    every = {f"{a}.{b}.{c}" for a in range(3) for b in range(3) for c in range(3)}
    assert set(names) < every and len(names) < 9
    n = len(got)
    prepare_rain.run(run_args(data, "2013-09-12T04:00", "2013-09-12T06:00", out, download=True))
    assert len(got) == n                                  # nothing fetched again
    txt = (out / "rain.txt").read_text()
    assert "chunks " in txt


def test_reads_stop(tmp_path):
    data = tmp_path / "data"
    store = data / "aorc" / "2013.zarr"
    out = tmp_path / "out"
    args = run_args(data, "2013-09-12T00:00", "2013-09-12T02:00", out)
    with pytest.raises(PrepError, match="no AORC store 2013.zarr; give --download"):
        prepare_rain.run(args)
    write_store(store, utc(2013, 9, 12, 1), fields(4))
    kept = {p: p.read_bytes() for p in (store / "APCP_surface").glob("0.*")}
    for p in kept:
        p.unlink()
    with pytest.raises(PrepError,
                       match=r"no APCP_surface chunk 0\.\d\.\d of 2013.zarr .*give --download"):
        prepare_rain.run(args)
    for p, b in kept.items():
        p.write_bytes(b)
    # a missing value in the cells read
    raw = np.rint(fields(4) * 10)
    raw[1, :, :] = -32767
    shutil.rmtree(store)
    write_store(store, utc(2013, 9, 12, 1), fields(4), raw=raw)
    with pytest.raises(PrepError, match="missing values in the hour ending 2013-09-12T02:00"):
        prepare_rain.run(args)
    # an hour the time axis does not hold
    shutil.rmtree(store)
    write_store(store, utc(2013, 9, 12, 1), fields(4),
                times=utc(2013, 9, 12, 1).timestamp() + 7200.0 * np.arange(4))
    with pytest.raises(PrepError, match="no hour ending 2013-09-12T02:00 UTC in its time axis"):
        prepare_rain.run(args)
    # the period past the end of the store
    shutil.rmtree(store)
    write_store(store, utc(2013, 9, 12, 1), fields(1))
    with pytest.raises(PrepError, match="no hour ending 2013-09-12T02:00"):
        prepare_rain.run(args)


@pytest.mark.parametrize("kw, msg", [
    (dict(units="mm"), "units 'mm', not 'kg/m\\^2'"),
    (dict(dims=("time", "longitude", "latitude")), "axes"),
    (dict(dlat=0.01), "latitude spacing 0\\.0[01][0-9]*, not"),
])
def test_store_checks(tmp_path, kw, msg):
    write_store(tmp_path / "data" / "aorc" / "2013.zarr", utc(2013, 9, 12, 1), fields(2), **kw)
    with pytest.raises(PrepError, match=msg):
        prepare_rain.run(run_args(tmp_path / "data", "2013-09-12T00:00", "2013-09-12T01:00",
                                  tmp_path / "out"))


def test_uneven_axis_stops(tmp_path):
    store = write_store(tmp_path / "data" / "aorc" / "2013.zarr", utc(2013, 9, 12, 1), fields(2))
    lon = LON0 + D * np.arange(NLON)
    lon[5] += 1e-4
    _array(store, "longitude", lon.astype("<f8"), (CHUNKS[2],), ["longitude"])
    with pytest.raises(PrepError, match="longitude not evenly spaced"):
        prepare_rain.run(run_args(tmp_path / "data", "2013-09-12T00:00", "2013-09-12T01:00",
                                  tmp_path / "out"))


def test_grid_outside_the_store_stops(tmp_path):
    write_store(tmp_path / "data" / "aorc" / "2013.zarr", utc(2013, 9, 12, 1), fields(2),
                lon0=-104.0)
    with pytest.raises(PrepError, match="not inside the AORC cells"):
        prepare_rain.run(run_args(tmp_path / "data", "2013-09-12T00:00", "2013-09-12T01:00",
                                  tmp_path / "out"))


@pytest.mark.parametrize("extra, msg", [
    (["--product", "PrecipRate"], "--product: for MRMS rain, not with --aorc"),
    (["--hrrr", "2013-09-12T00:00"], "--hrrr: for HRRR rain, not with --aorc"),
    (["--members", "2"], "--members: for HRRR rain, not with --aorc"),
    (["--time-label", "end"], "--time-label: for --netcdf, not with AORC rain"),
])
def test_options_stop(tmp_path, extra, msg):
    with pytest.raises(PrepError, match=msg):
        prepare_rain.run(run_args(tmp_path, "2013-09-12T00:00", "2013-09-12T01:00",
                                  tmp_path / "out", extra=extra))


def test_netcdf_with_aorc_stops(tmp_path):
    a = prepare_rain.parse(["--crs", UTM, "--lower", str(X0), str(Y0), "--cells", "3", "3",
                            "--cell", "100", "--start", "2013-09-12T00:00",
                            "--end", "2013-09-12T01:00", "--aorc", "--netcdf",
                            str(tmp_path / "r.nc"), "--out", str(tmp_path / "out")])
    with pytest.raises(PrepError, match="--aorc: for MRMS, HRRR or AORC rain, not with --netcdf"):
        prepare_rain.run(a)


def test_chunk_names():
    meta = {"chunks": [144, 128, 256]}
    assert aorc.chunk_names(meta, [6050, 6100], (2340, 2360), (2900, 2970)) == ["42.18.11"]
    assert aorc.chunk_names(meta, [6191, 6192], (2300, 2310), (3070, 3075)) == [
        "42.17.11", "42.17.12", "42.18.11", "42.18.12", "43.17.11", "43.17.12", "43.18.11",
        "43.18.12"]
    assert aorc.chunk_names(dict(meta, dimension_separator="/"), [0], (0, 1), (0, 1)) == ["0/0/0"]


def test_time_axis_checks(tmp_path):
    store = write_store(tmp_path / "data" / "aorc" / "2013.zarr", utc(2013, 9, 12, 1), fields(4))
    args = run_args(tmp_path / "data", "2013-09-12T00:00", "2013-09-12T01:00", tmp_path / "out")
    t = utc(2013, 9, 12, 1).timestamp() + 3600.0 * np.arange(4)
    _array(store, "time", t.astype("<f8"), (CHUNKS[0],), ["time"], {"units": "hours since 1970"})
    with pytest.raises(PrepError, match="time: units 'hours since 1970'"):
        prepare_rain.run(args)
    _array(store, "time", t[[0, 2, 1, 3]].astype("<f8"), (CHUNKS[0],), ["time"],
           {"units": "seconds since 1970-01-01"})
    with pytest.raises(PrepError, match="time: not increasing"):
        prepare_rain.run(args)
    # one hour missing from the axis: the hours after it are still found
    gap = np.delete(utc(2013, 9, 12, 1).timestamp() + 3600.0 * np.arange(5), 1)
    shutil.rmtree(store)
    write_store(store, utc(2013, 9, 12, 1), np.full((4, NLAT, NLON), 3.0), times=gap)
    out = tmp_path / "out2"
    prepare_rain.run(run_args(tmp_path / "data", "2013-09-12T02:00", "2013-09-12T03:00", out))
    assert grids(out)[0][1].mean() == pytest.approx(3.0, abs=1e-12)
