"""Tests of gridded rain from CF NetCDF files (tools/flume_prep/ncrain.py and
prepare_rain.py --netcdf) on synthetic files.

Each case has a closed form: a file on the run's cells copies to the bit, a
file on other cells in the same projected system (or on degree cells under
plate carree, where the cells are rectangles) gives area weights from the
overlap lengths, and the depth over each interval is the rate times its
length. No network. Run from the repository: python3 -m pytest tools/tests
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

from flume_prep import ncrain  # noqa: E402
from flume_prep.grid import PrepError, read_asc  # noqa: E402

import prepare_rain  # noqa: E402

netCDF4 = pytest.importorskip("netCDF4")

UTM = "EPSG:32618"
EQC = "+proj=eqc +lat_ts=0 +lat_0=0 +lon_0=0 +x_0=0 +y_0=0 +ellps=WGS84 +units=m +no_defs"
A = 6378137.0 * math.radians(1.0)      # metres per degree in EQC
LOWER = (583000.0, 4500000.0)
CELLS = (40, 30)
CELL = 100.0
T0 = "hours since 2023-07-01 00:00:00"


def centres(x0, n, d):
    return x0 + (np.arange(n) + 0.5) * d


def ncr(path, a, xs, ys, times, units="mm/h", crs=UTM, tunits=T0, bounds=None,
        var="rain", calendar=None, dtype="f8", attrs=None, extra=None, fill=None,
        tattrs=None, battrs=None):
    """A CF NetCDF rain file of `a` (time, rows north first, columns) at centres
    xs, ys (ys north first) and `times`; written south first."""
    from pyproj import CRS as P
    a = np.asarray(a)
    ys = np.asarray(ys, dtype=float)
    geo = P.from_user_input(crs).is_geographic
    with netCDF4.Dataset(path, "w") as ds:
        ds.createDimension("time", len(times))
        for name, n in (extra or {}).items():
            ds.createDimension(name, n)
            ds.createVariable(name, "f8", (name,))[:] = np.arange(n)
        ds.createDimension("y", ys.size)
        ds.createDimension("x", len(xs))
        t = ds.createVariable("time", "f8", ("time",))
        t.units = tunits
        t.standard_name = "time"
        if calendar:
            t.calendar = calendar
        if tattrs:
            t.setncatts(tattrs)
        t[:] = times
        if bounds is not None:
            ds.createDimension("nv", 2)
            b = ds.createVariable("time_bnds", "f8", ("time", "nv"))
            if battrs:
                b.setncatts(battrs)
            b[:] = bounds
            t.bounds = "time_bnds"
        cx = ds.createVariable("x", "f8", ("x",))
        cy = ds.createVariable("y", "f8", ("y",))
        cx.setncatts({"standard_name": "longitude", "units": "degrees_east"} if geo else
                     {"standard_name": "projection_x_coordinate", "units": "m"})
        cy.setncatts({"standard_name": "latitude", "units": "degrees_north"} if geo else
                     {"standard_name": "projection_y_coordinate", "units": "m"})
        cx[:] = xs
        cy[:] = ys[::-1]
        gm = ds.createVariable("crs", "i4")
        gm.setncatts(P.from_user_input(crs).to_cf())
        dims = ("time",) + tuple(extra or ()) + ("y", "x")
        v = ds.createVariable(var, dtype, dims, fill_value=fill)
        v.grid_mapping = "crs"
        if units is not None:
            v.units = units
        if attrs:
            v.setncatts(attrs)
        v.set_auto_maskandscale(False)   # packed files get their raw values
        b = a[:, ::-1, :]
        if extra:
            b = b.reshape((b.shape[0],) + (1,) * len(extra) + b.shape[1:])
        v[...] = b
    return path


def utm_file(path, a=None, nt=3, **kw):
    """A file on the run's own 100 m cells, with three cells more on each side."""
    xs = centres(LOWER[0] - 300.0, CELLS[0] + 6, CELL)
    ys = centres(LOWER[1] - 300.0, CELLS[1] + 6, CELL)[::-1]
    if a is None:
        a = np.random.default_rng(1).uniform(0.0, 40.0, (nt, ys.size, xs.size))
    kw.setdefault("bounds", np.array([[i, i + 1.0] for i in range(nt)]))
    times = kw.pop("times", np.arange(nt) + 0.5)
    return ncr(path, a, xs, ys, times, **kw), a


def args(tmp_path, nc, *extra, crs=UTM, lower=LOWER, cells=CELLS, cell=CELL,
         start="2023-07-01T00:00", end="2023-07-01T03:00"):
    a = ["--crs", crs, "--lower", repr(lower[0]), repr(lower[1]), "--cells",
         str(cells[0]), str(cells[1]), "--cell", repr(cell), "--start", start, "--end", end,
         "--netcdf", str(nc), "--out", str(tmp_path / "out")] + list(extra)
    return prepare_rain.parse(a)


def read_index(out):
    lines = [ln.split("#")[0].split() for ln in (out / "rain" / "index.txt").read_text()
             .splitlines()]
    return [(t, out / "rain" / p) for t, p in (ln for ln in lines if ln)]


def facts(out):
    return dict(ln.split(" ", 1) for ln in (out / "rain.txt").read_text().splitlines())


def g6(a):
    """`a` as written in the grids, to 6 significant digits."""
    return np.vectorize(lambda x: float(f"{x:.6g}"))(a)


def overlap(edges, lo, hi):
    """Length of each source interval [edges[i], edges[i+1]] inside [lo, hi]."""
    return np.clip(np.minimum(edges[1:], hi) - np.maximum(edges[:-1], lo), 0.0, None)


def block_weighted(a, ex, ey_north, rx, ry_north):
    """The area-weighted mean of `a` (rows north first, cell edges ex west first,
    ey_north north first) over each rain cell of edges rx, ry_north."""
    out = np.zeros((ry_north.size - 1, rx.size - 1))
    for j in range(out.shape[0]):
        wy = overlap(-ey_north, -ry_north[j], -ry_north[j + 1])
        for i in range(out.shape[1]):
            wx = overlap(ex, rx[i], rx[i + 1])
            w = wy[:, None] * wx[None, :]
            out[j, i] = (w * a).sum() / w.sum()
    return out


# ------------------------------------------------------------- the grids and the index

def test_file_on_the_run_cells_copies_each_interval(tmp_path):
    nc, a = utm_file(tmp_path / "r.nc")
    out = prepare_rain.run(args(tmp_path, nc), log=lambda *x: None)
    idx = read_index(out)
    assert [t for t, _ in idx] == ["0", "3600", "7200", "10800"]
    assert [p.name for _, p in idx] == ["rain_20230701-000000.asc", "rain_20230701-010000.asc",
                                        "rain_20230701-020000.asc", "rain_end.asc"]
    for n, (_, p) in enumerate(idx[:3]):
        _, r = read_asc(p)
        np.testing.assert_array_equal(r, g6(a[n, 3:-3, 3:-3]))
    assert not read_asc(idx[3][1])[1].any()
    f = facts(out)
    assert f["variable"] == "rain" and f["kind"] == "rate" and f["units"] == "mm/h"
    assert f["intervals_from"] == "time bounds 'time_bnds'"
    assert f["intervals"] == "3"
    assert f["start"] == "2023-07-01T00:00:00Z" and f["end"] == "2023-07-01T03:00:00Z"
    assert float(f["depth_mean_mm"]) == pytest.approx(a[:, 3:-3, 3:-3].mean() * 3, rel=1e-5)
    assert float(f["rate_max_mm_h"]) == pytest.approx(a[:, 3:-3, 3:-3].max(), rel=1e-5)
    assert "product" not in f and "mrms_window" not in f
    inputs = (out / "rain.inputs").read_text()
    assert "flume.rain.type = gridded" in inputs and "flume.rain.interpolation = step" in inputs
    assert "NetCDF r.nc variable 'rain'" in inputs


@pytest.mark.parametrize("case", ["utm, 150 m cells", "eqc, degree cells",
                                  "eqc, longitudes 0 to 360"])
def test_area_weights_closed_form(tmp_path, case):
    rng = np.random.default_rng(7)
    if case.startswith("utm"):
        crs, lower, cell, d = UTM, LOWER, CELL, 150.0
        ex = LOWER[0] - 475.0 + np.arange(36) * d
        ey = LOWER[1] - 450.0 + np.arange(27) * d
        file_crs, k = UTM, 1.0
    else:
        # plate carree: x = A lon, y = A lat; cells of 0.004 degree on cells of 0.01
        crs, lower, cell, d = EQC, (A * -75.0013, A * 40.0027), A * 0.004, 0.01
        ex = -75.03 + np.arange(30) * d
        ey = 39.98 + np.arange(25) * d
        file_crs, k = "EPSG:4326", A
    a = rng.uniform(0.0, 30.0, (2, ey.size - 1, ex.size - 1))
    xs, ys = 0.5 * (ex[1:] + ex[:-1]), (0.5 * (ey[1:] + ey[:-1]))[::-1]
    if case.endswith("360"):
        xs = xs + 360.0       # the same cells, written from 0 to 360
    nc = ncr(tmp_path / "r.nc", a, xs, ys, [0.5, 1.5], crs=file_crs,
             bounds=[[0, 1], [1, 2]])
    cells = (13, 9)
    out = prepare_rain.run(args(tmp_path, nc, crs=crs, lower=lower, cells=cells, cell=cell,
                                end="2023-07-01T02:00"), log=lambda *x: None)
    rx = (lower[0] + np.arange(cells[0] + 1) * cell) / k
    ry = (lower[1] + (cells[1] - np.arange(cells[1] + 1)) * cell) / k
    for n, (_, p) in enumerate(read_index(out)[:2]):
        _, r = read_asc(p)
        np.testing.assert_allclose(r, block_weighted(a[n], ex, ey[::-1], rx, ry), rtol=5e-6)


def test_longitudes_0_to_360_and_a_uniform_rate_in_utm(tmp_path):
    # degree cells under a UTM run: any area weights of a uniform rate give it back
    ex = 285.85 + np.arange(31) * 0.01     # 74.15 W to 73.85 W
    ey = 40.6 + np.arange(21) * 0.01
    a = np.full((1, 20, 30), 12.5)
    nc = ncr(tmp_path / "r.nc", a, 0.5 * (ex[1:] + ex[:-1]), (0.5 * (ey[1:] + ey[:-1]))[::-1],
             [0.5], crs="EPSG:4326", bounds=[[0, 1]])
    out = prepare_rain.run(args(tmp_path, nc, end="2023-07-01T01:00"), log=lambda *x: None)
    _, r = read_asc(read_index(out)[0][1])
    np.testing.assert_allclose(r, 12.5, rtol=1e-9)
    assert int(facts(out)["rain_method"].split("(")[1].split()[0]) > 0   # cells were cut


def test_rain_cell_coarser_than_the_run(tmp_path):
    nc, a = utm_file(tmp_path / "r.nc")
    out = prepare_rain.run(args(tmp_path, nc, "--rain-cell", "300"), log=lambda *x: None)
    _, r = read_asc(read_index(out)[0][1])
    assert r.shape == (10, 14)          # 30 / 3, ceil(40 / 3)
    np.testing.assert_allclose(r[0, 0], a[0, 3:6, 3:6].mean(), rtol=5e-6)
    # the last column holds one run column and two beyond the domain, from the file
    np.testing.assert_allclose(r[:, 13], a[0, 3:-3, 42:45].reshape(10, 3, 3).mean(axis=(1, 2)),
                               rtol=5e-6)
    # the mean depth is over the domain: each run cell takes its rain cell's value
    blocks = a[:, 3:-3, 3:45].sum(axis=0).reshape(10, 3, 14, 3).mean(axis=(1, 3))
    share = np.r_[np.ones(13), 1.0 / 3.0]          # of each rain column in the domain
    want = (blocks * share).sum() / (10 * share.sum())
    assert float(facts(out)["depth_mean_mm"]) == pytest.approx(want, rel=1e-5)


# ------------------------------------------------------------------- units and times

@pytest.mark.parametrize("units,rate", [
    ("mm/h", 6.0), ("mm hr-1", 6.0), ("mm/s", 6.0 * 3600), ("kg m-2 s-1", 6.0 * 3600),
    ("kg m**-2 s**-1", 6.0 * 3600), ("kg.m-2.s-1", 6.0 * 3600), ("mm.h-1", 6.0),
    ("mm/day", 6.0 / 24), ("m s-1", 6.0 * 3.6e6), ("in/h", 6.0 * 25.4),
    # depths over 30-minute intervals: twice the depth per hour
    ("mm", 12.0), ("kg m-2", 12.0), ("cm", 120.0), ("m", 12000.0), ("in", 12.0 * 25.4),
])
def test_units_of_rates_and_depths(tmp_path, units, rate):
    a = np.full((4, CELLS[1] + 6, CELLS[0] + 6), 6.0)
    nc, _ = utm_file(tmp_path / "r.nc", a, nt=4, units=units, times=[0.25, 0.75, 1.25, 1.75],
                     bounds=[[0, 0.5], [0.5, 1], [1, 1.5], [1.5, 2]])
    out = prepare_rain.run(args(tmp_path, nc, end="2023-07-01T02:00"), log=lambda *x: None)
    idx = read_index(out)
    assert [t for t, _ in idx] == ["0", "1800", "3600", "5400", "7200"]
    np.testing.assert_allclose(read_asc(idx[1][1])[1], rate, rtol=1e-6)
    assert float(facts(out)["depth_mean_mm"]) == pytest.approx(rate * 2, rel=1e-6)


def test_depth_over_uneven_bounds(tmp_path):
    # 10 mm over 20 min, then 10 mm over 40 min: 30 mm/h, then 15 mm/h
    a = np.full((2, CELLS[1] + 6, CELLS[0] + 6), 10.0)
    nc, _ = utm_file(tmp_path / "r.nc", a, nt=2, units="mm", times=[20, 60],
                     tunits="minutes since 2023-07-01", bounds=[[0, 20], [20, 60]])
    out = prepare_rain.run(args(tmp_path, nc, end="2023-07-01T01:00"), log=lambda *x: None)
    idx = read_index(out)
    assert [t for t, _ in idx] == ["0", "1200", "3600"]
    assert read_asc(idx[0][1])[1][0, 0] == pytest.approx(30.0)
    assert read_asc(idx[1][1])[1][0, 0] == pytest.approx(15.0)
    assert float(facts(out)["depth_mean_mm"]) == pytest.approx(20.0)


@pytest.mark.parametrize("label,first", [("end", 2.0), ("start", 1.0)])
def test_time_label_without_bounds(tmp_path, label, first):
    # values 1, 2, 3, 4 at 01:00 to 04:00; the run is 01:00 to 03:00
    a = np.arange(1.0, 5.0)[:, None, None] * np.ones((4, CELLS[1] + 6, CELLS[0] + 6))
    nc, _ = utm_file(tmp_path / "r.nc", a, nt=4, bounds=None, times=[1.0, 2.0, 3.0, 4.0])
    out = prepare_rain.run(args(tmp_path, nc, "--time-label", label,
                                start="2023-07-01T01:00"), log=lambda *x: None)
    idx = read_index(out)
    assert [t for t, _ in idx] == ["0", "3600", "7200"]
    assert read_asc(idx[0][1])[1][0, 0] == first
    assert read_asc(idx[1][1])[1][0, 0] == first + 1
    f = facts(out)
    assert f["intervals_from"] == f"--time-label {label}, step 3600 s"
    assert f["intervals"] == "2"


def test_intervals_are_cut_to_start_and_end(tmp_path):
    # hourly bounds from 00:00; the run is 00:30 to 02:15
    nc, a = utm_file(tmp_path / "r.nc")
    out = prepare_rain.run(args(tmp_path, nc, start="2023-07-01T00:30",
                                end="2023-07-01T02:15"), log=lambda *x: None)
    idx = read_index(out)
    assert [t for t, _ in idx] == ["0", "1800", "5400", "6300"]
    assert idx[0][1].name == "rain_20230701-003000.asc"
    assert idx[1][1].name == "rain_20230701-010000.asc"
    inner = a[:, 3:-3, 3:-3]
    want = (inner[0] * 0.5 + inner[1] + inner[2] * 0.25).mean()
    assert float(facts(out)["depth_mean_mm"]) == pytest.approx(want, rel=1e-5)


def test_seconds_that_are_not_whole(tmp_path):
    nc, _ = utm_file(tmp_path / "r.nc", nt=2, tunits="seconds since 2023-06-30 23:59:59.5",
                     times=[1.0, 3000.0], bounds=[[0.5, 1800.5], [1800.5, 3600.5]])
    out = prepare_rain.run(args(tmp_path, nc, end="2023-07-01T01:00"), log=lambda *x: None)
    idx = read_index(out)
    assert [t for t, _ in idx] == ["0", "1800", "3600"]
    nc, _ = utm_file(tmp_path / "s.nc", nt=2, tunits="seconds since 2023-06-30 23:59:59.75",
                     times=[1.0, 3000.0], bounds=[[0.25, 1800.25], [1800.25, 3600.5]])
    out = prepare_rain.run(args(tmp_path, nc, end="2023-07-01T01:00"), log=lambda *x: None)
    idx = read_index(out)
    # a reference with a fraction of a second
    assert [t for t, _ in idx] == ["0", "1800", "3600"]
    nc, _ = utm_file(tmp_path / "u.nc", nt=2, tunits="seconds since 2023-07-01",
                     times=[1.0, 3000.0], bounds=[[0, 1800.25], [1800.25, 3600]])
    out = prepare_rain.run(args(tmp_path, nc, end="2023-07-01T01:00"), log=lambda *x: None)
    idx = read_index(out)
    assert [t for t, _ in idx] == ["0", "1800.25", "3600"]
    assert idx[1][1].name == "rain_20230701-003000-250000.asc"


@pytest.mark.parametrize("tunits,calendar,scale", [
    ("days since 1800-01-01", None, 1.0 / 86400),
    ("hours since 1900-01-01", None, 1.0 / 3600),
    ("hours since 0001-01-01", "proleptic_gregorian", 1.0 / 3600),
])
def test_times_stored_as_large_numbers(tmp_path, tunits, calendar, scale):
    # 5-minute steps far from the reference: float rounding of the stored
    # numbers must neither stop the run nor show in the index
    import datetime as dt
    ref = dt.datetime(1800, 1, 1) if "1800" in tunits else \
        dt.datetime(1900, 1, 1) if "1900" in tunits else dt.datetime(1, 1, 1)
    s0 = (dt.datetime(2023, 7, 1) - ref).total_seconds()
    ends = (s0 + 300.0 * np.arange(1, 13)) * scale
    nc, _ = utm_file(tmp_path / "r.nc", nt=12, bounds=None, times=ends, tunits=tunits,
                     calendar=calendar)
    out = prepare_rain.run(args(tmp_path, nc, "--time-label", "end", end="2023-07-01T01:00"),
                           log=lambda *x: None)
    idx = read_index(out)
    assert [t for t, _ in idx] == [str(300 * i) for i in range(13)]
    assert idx[1][1].name == "rain_20230701-000500.asc"
    b = np.stack([ends - 300.0 * scale, ends], axis=1)
    nc, _ = utm_file(tmp_path / "s.nc", nt=12, bounds=b, times=ends, tunits=tunits,
                     calendar=calendar)
    out = prepare_rain.run(args(tmp_path, nc, end="2023-07-01T01:00"), log=lambda *x: None)
    assert [t for t, _ in read_index(out)] == [str(300 * i) for i in range(13)]


def test_time_label_with_a_run_cut_inside_intervals(tmp_path):
    # hourly depths of 6 mm labelled at the start; the run is 00:30 to 02:15
    a = np.full((4, CELLS[1] + 6, CELLS[0] + 6), 6.0)
    nc, _ = utm_file(tmp_path / "r.nc", a, nt=4, units="mm", bounds=None,
                     times=[0.0, 1.0, 2.0, 3.0])
    out = prepare_rain.run(args(tmp_path, nc, "--time-label", "start",
                                start="2023-07-01T00:30", end="2023-07-01T02:15"),
                           log=lambda *x: None)
    idx = read_index(out)
    assert [t for t, _ in idx] == ["0", "1800", "5400", "6300"]
    assert read_asc(idx[0][1])[1][0, 0] == 6.0
    assert float(facts(out)["depth_mean_mm"]) == pytest.approx(3.0 + 6.0 + 1.5)


def test_reference_time_with_a_time_zone(tmp_path):
    nc, a = utm_file(tmp_path / "r.nc", tunits="hours since 2023-07-01 05:00:00 +05:00")
    out = prepare_rain.run(args(tmp_path, nc), log=lambda *x: None)
    assert [t for t, _ in read_index(out)] == ["0", "3600", "7200", "10800"]
    np.testing.assert_allclose(read_asc(read_index(out)[0][1])[1], g6(a[0, 3:-3, 3:-3]), rtol=0)


def test_packed_values_with_fill_outside_the_grid(tmp_path):
    a = np.full((3, CELLS[1] + 6, CELLS[0] + 6), 4.2)
    a[:, 0, 0] = -1   # a fill value in the padding, not under the rain grid
    raw = np.where(a < 0, -32767, np.round(a / 0.01)).astype(np.int16)
    nc, _ = utm_file(tmp_path / "r.nc", raw, dtype="i2", fill=np.int16(-32767),
                     attrs={"scale_factor": 0.01, "add_offset": 0.0})
    out = prepare_rain.run(args(tmp_path, nc), log=lambda *x: None)
    np.testing.assert_allclose(read_asc(read_index(out)[0][1])[1], 4.2, rtol=1e-6)


def test_dimension_of_one_value_and_variable_by_name(tmp_path):
    nc, a = utm_file(tmp_path / "r.nc", extra={"ensemble": 1}, var="precip")
    with netCDF4.Dataset(nc, "a") as ds:     # a second rain-like variable
        v = ds.createVariable("other", "f8", ("time", "y", "x"))
        v.units = "mm/h"
    with pytest.raises(PrepError, match=r"2 variables could be the rain \(other, precip\); "
                                        r"give --rain-var"):
        prepare_rain.run(args(tmp_path, nc), log=lambda *x: None)
    out = prepare_rain.run(args(tmp_path, nc, "--rain-var", "precip"), log=lambda *x: None)
    np.testing.assert_allclose(read_asc(read_index(out)[0][1])[1], g6(a[0, 3:-3, 3:-3]), rtol=0)
    assert "dimensions of one value dropped: ensemble" in facts(out)["note"]


# ------------------------------------------------------------------------ what stops

@pytest.mark.parametrize("kw,match", [
    (dict(bounds=[[0, 1], [1.5, 2], [2, 3]]), "have a gap between intervals 1 and 2"),
    (dict(bounds=[[0, 1], [0.5, 2], [2, 3]]), "have an overlap between intervals 1 and 2"),
    (dict(bounds=[[0, 1], [2, 2], [2, 3]]), "an end not after its start"),
    (dict(bounds=[[0, 1], [1, 2], [2, 3]], times=[0.5, 2.5, 2.6]), "outside its bounds"),
    (dict(times=[0.5, 0.4, 2.5]), "does not increase"),
    (dict(bounds=[[1, 2], [2, 3], [3, 4]], times=[1.5, 2.5, 3.5]),
     r"covers 2023-07-01T01:00:00 to 2023-07-01T04:00:00 UTC"),
    (dict(bounds=[[0, 1], [1, 2], [2, 2.5]]), r"not --start to --end"),
    (dict(calendar="noleap"), "calendar 'noleap'"),
    (dict(tunits="weeks since 2023-07-01"), "the unit must be seconds, minutes, hours or days"),
    (dict(tunits="hours since never"), "cannot be read"),
    (dict(units="mm/week"), r"in 'mm/week', neither a rate"),
    (dict(units=None), r"in 'no units', neither a rate"),
    (dict(units="mm", attrs={"cell_methods": "time: point"}), "a depth needs an interval"),
    (dict(battrs={"units": "days since 2023-07-01"}), "not in the units of 'time'"),
])
def test_bad_files_stop(tmp_path, kw, match):
    nc, _ = utm_file(tmp_path / "r.nc", **kw)
    with pytest.raises(PrepError, match=match):
        prepare_rain.run(args(tmp_path, nc), log=lambda *x: None)
    assert not (tmp_path / "out" / "rain").exists()


def test_values_below_zero_or_missing_stop_under_the_grid(tmp_path):
    a = np.full((3, CELLS[1] + 6, CELLS[0] + 6), 2.0)
    a[1, 10, 10] = -0.5
    nc, _ = utm_file(tmp_path / "r.nc", a)
    with pytest.raises(PrepError, match=r"r.nc time index 1: 1 NetCDF cells under 1 rain "
                                        r"cells are fill values, not finite or below 0"):
        prepare_rain.run(args(tmp_path, nc), log=lambda *x: None)
    a[1, 10, 10] = 9.96921e36
    nc, _ = utm_file(tmp_path / "s.nc", a, fill=9.96921e36)
    with pytest.raises(PrepError, match=r"s.nc time index 1: 1 NetCDF cells"):
        prepare_rain.run(args(tmp_path, nc), log=lambda *x: None)


def test_time_label_and_bounds(tmp_path):
    nc, _ = utm_file(tmp_path / "r.nc")
    with pytest.raises(PrepError, match="has time bounds 'time_bnds'.*leave --time-label out"):
        prepare_rain.run(args(tmp_path, nc, "--time-label", "end"), log=lambda *x: None)
    nc, _ = utm_file(tmp_path / "s.nc", bounds=None)
    with pytest.raises(PrepError, match="has no bounds; give --time-label end"):
        prepare_rain.run(args(tmp_path, nc), log=lambda *x: None)
    nc, _ = utm_file(tmp_path / "u.nc", bounds=None, times=[0.5, 1.5, 3.5])
    with pytest.raises(PrepError, match="not evenly spaced"):
        prepare_rain.run(args(tmp_path, nc, "--time-label", "end"), log=lambda *x: None)
    nc, _ = utm_file(tmp_path / "v.nc", nt=1, bounds=None, times=[1.0])
    with pytest.raises(PrepError, match="one time and no bounds"):
        prepare_rain.run(args(tmp_path, nc, "--time-label", "end"), log=lambda *x: None)


def test_file_that_does_not_cover_the_grid(tmp_path):
    a = np.ones((1, 10, 10))
    nc = ncr(tmp_path / "r.nc", a, centres(LOWER[0] + 9000.0, 10, 100.0),
             centres(LOWER[1], 10, 100.0)[::-1], [0.5], bounds=[[0, 1]])
    with pytest.raises(PrepError, match="the raster does not cover the grid"):
        prepare_rain.run(args(tmp_path, nc, end="2023-07-01T01:00"), log=lambda *x: None)
    # it covers the grid, but its south edge is the grid's: no cell to spare
    a = np.ones((1, CELLS[1] + 3, CELLS[0] + 6))
    nc = ncr(tmp_path / "s.nc", a, centres(LOWER[0] - 300.0, CELLS[0] + 6, 100.0),
             centres(LOWER[1], CELLS[1] + 3, 100.0)[::-1], [0.5], bounds=[[0, 1]])
    with pytest.raises(PrepError, match=r"is not inside the NetCDF cells read \(x 582700 to "
                                        r"587300, y 4500000 to 4503300\)"):
        prepare_rain.run(args(tmp_path, nc, end="2023-07-01T01:00"), log=lambda *x: None)


def test_missing_file_and_a_directory(tmp_path):
    for p, match in ((tmp_path / "none.nc", "none.nc: no such file"),
                     (tmp_path, "no such file")):
        with pytest.raises(PrepError, match=match):
            prepare_rain.run(args(tmp_path, p), log=lambda *x: None)


def test_packed_zeros_a_hair_below_0(tmp_path):
    # stored -3 unpacks as -3 * 0.1 + 0.3 = -5.6e-17, a 0 of the packing
    raw = np.full((3, CELLS[1] + 6, CELLS[0] + 6), 7, dtype=np.int16)   # 1.0 mm/h
    raw[0, 5:10, 5:10] = -3
    attrs = {"scale_factor": 0.1, "add_offset": 0.3}
    assert -3 * 0.1 + 0.3 < 0.0
    nc, _ = utm_file(tmp_path / "r.nc", raw, dtype="i2", fill=np.int16(-32767), attrs=attrs)
    out = prepare_rain.run(args(tmp_path, nc), log=lambda *x: None)
    _, r = read_asc(read_index(out)[0][1])
    assert r[2:7, 2:7].max() == 0.0 and r.min() == 0.0
    assert facts(out)["packed_below_0_set_to_0"] == "25"
    # one step of the packing below 0 and more is not a rounded 0
    raw[0, 5, 5] = -5                  # -0.2
    nc, _ = utm_file(tmp_path / "s.nc", raw, dtype="i2", fill=np.int16(-32767), attrs=attrs)
    with pytest.raises(PrepError, match="1 NetCDF cells under 1 rain cells are fill values"):
        prepare_rain.run(args(tmp_path, nc), log=lambda *x: None)


def test_one_source_and_its_options(tmp_path):
    nc, _ = utm_file(tmp_path / "r.nc")
    a = args(tmp_path, nc)
    a.data = tmp_path
    with pytest.raises(PrepError, match="give one source of rain"):
        prepare_rain.run(a, log=lambda *x: None)
    a.data, a.netcdf = None, None
    with pytest.raises(PrepError, match="give one source of rain"):
        prepare_rain.run(a, log=lambda *x: None)
    for extra, match in ((["--product", "PrecipRate"], "--product: for MRMS rain"),
                         (["--download"], "--download: for MRMS, HRRR or AORC rain")):
        with pytest.raises(PrepError, match=match):
            prepare_rain.run(args(tmp_path, nc, *extra), log=lambda *x: None)
    a = args(tmp_path, nc, "--rain-var", "rain", "--time-label", "end")
    a.netcdf, a.data = None, tmp_path
    with pytest.raises(PrepError, match="--rain-var, --time-label: for --netcdf"):
        prepare_rain.run(a, log=lambda *x: None)
    with pytest.raises(PrepError, match="--rain-var must not be empty"):
        prepare_rain.run(args(tmp_path, nc, "--rain-var", " "), log=lambda *x: None)
    a = args(tmp_path, nc, "--product", "")
    a.netcdf, a.data = None, tmp_path
    with pytest.raises(PrepError, match="--product : must be one of"):
        prepare_rain.run(a, log=lambda *x: None)
    with pytest.raises(PrepError, match="no variable 'snow'"):
        prepare_rain.run(args(tmp_path, nc, "--rain-var", "snow"), log=lambda *x: None)


def test_no_time_coordinate_says_why(tmp_path):
    nc, _ = utm_file(tmp_path / "r.nc", tunits="hours")
    with pytest.raises(PrepError, match=r"0 variables could be the rain \(none\) \(none has a "
                                        r"time coordinate with units '<unit> since <date>'"):
        prepare_rain.run(args(tmp_path, nc), log=lambda *x: None)


def test_not_a_netcdf_file_and_main(tmp_path, capsys):
    p = tmp_path / "r.nc"
    p.write_text("not a file of rain")
    with pytest.raises(SystemExit) as e:
        prepare_rain.main(["--crs", UTM, "--lower", "583000", "4500000", "--cells", "4", "3",
                           "--cell", "100", "--start", "2023-07-01T00:00",
                           "--end", "2023-07-01T01:00", "--netcdf", str(p),
                           "--out", str(tmp_path / "out")])
    assert "prepare_rain.py: --netcdf" in str(e.value)
    assert "neither NetCDF-3 nor HDF5" in str(e.value)


def test_intervals_unit():
    t = np.array([0.0, 10.0, 20.0])
    b0, b1, how = ncrain._intervals(t, None, None, "end", "time", "--netcdf", "f")
    np.testing.assert_array_equal(b0, [-10.0, 0.0, 10.0])
    np.testing.assert_array_equal(b1, [0.0, 10.0, 20.0])
    b0, b1, how = ncrain._intervals(t, None, None, "start", "time", "--netcdf", "f")
    np.testing.assert_array_equal(b0, t)
    np.testing.assert_array_equal(b1, [10.0, 20.0, 30.0])
    # bounds a hair apart meet exactly
    b = np.array([[0.0, 10.0], [10.0 + 1e-7, 20.0]])
    b0, b1, how = ncrain._intervals(np.array([5.0, 15.0]), b, "tb", None, "time", "w", "f")
    assert b0[1] == b1[0]
