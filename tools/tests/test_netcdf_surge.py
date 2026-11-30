"""Tests of wind and air-pressure grids from CF NetCDF files
(tools/flume_prep/ncsurge.py and prepare_surge.py) on synthetic files.

Each case has a closed form: bilinear interpolation copies a field that is
linear in the file's coordinates, so the output is that field at the output
centres; an eastward wind on a longitude-latitude file turns onto the axes
of UTM by the meridian convergence, atan(tan(lon - lon0) sin(lat)) on the
sphere, which this test computes without pyproj; and the times written are
those of the file from the last at or before --start to the first at or
after --end. No network. Run from the repository: python3 -m pytest tools/tests
"""
import datetime as dt
import math
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

from flume_prep import mrms, ncsurge  # noqa: E402
from flume_prep.grid import Grid, PrepError, read_asc  # noqa: E402

import prepare_surge  # noqa: E402

netCDF4 = pytest.importorskip("netCDF4")

UTM = "EPSG:32618"
LOWER = (583000.0, 4500000.0)
CELLS = (40, 30)
CELL = 100.0
T0 = "hours since 2023-07-01 00:00:00"
START, END = "2023-07-01T01:00", "2023-07-01T03:00"


def write_nc(path, fields, xs, ys, times, crs=UTM, tunits=T0, height=None, dtype="f8",
             tdim="time", x_desc=False, y_north_first=False, xy=False):
    """A CF NetCDF file: `fields` maps a name to (values (time, rows north first,
    columns), attributes); centres xs, ys (ys north first), written south first
    unless `y_north_first`, x west first unless `x_desc`, dims (time, y, x) or
    with `xy` (time, x, y)."""
    from pyproj import CRS as P
    ys = np.asarray(ys, dtype=float)
    geo = P.from_user_input(crs).is_geographic
    with netCDF4.Dataset(path, "w") as ds:
        xs = np.asarray(xs, dtype=float)
        ds.createDimension(tdim, len(times))
        ds.createDimension("y", ys.size)
        ds.createDimension("x", len(xs))
        t = ds.createVariable(tdim, "f8", (tdim,))
        t.units = tunits
        t.standard_name = "time"
        t[:] = times
        cx = ds.createVariable("x", "f8", ("x",))
        cy = ds.createVariable("y", "f8", ("y",))
        cx.setncatts({"standard_name": "longitude", "units": "degrees_east"} if geo else
                     {"standard_name": "projection_x_coordinate", "units": "m"})
        cy.setncatts({"standard_name": "latitude", "units": "degrees_north"} if geo else
                     {"standard_name": "projection_y_coordinate", "units": "m"})
        cx[:] = xs[::-1] if x_desc else xs
        cy[:] = ys if y_north_first else ys[::-1]
        gm = ds.createVariable("crs", "i4")
        gm.setncatts(P.from_user_input(crs).to_cf())
        if height is not None:
            h = ds.createVariable("height", "f8")
            h.setncatts({"standard_name": "height", "units": "m"})
            h.assignValue(height)
        for name, (a, attrs) in fields.items():
            fill = attrs.pop("_FillValue", None)
            dims = (tdim, "x", "y") if xy else (tdim, "y", "x")
            v = ds.createVariable(name, dtype, dims, fill_value=fill)
            v.grid_mapping = "crs"
            if height is not None:
                v.coordinates = "height"
            v.setncatts(attrs)
            a = np.asarray(a)
            a = a if y_north_first else a[:, ::-1, :]
            a = a[:, :, ::-1] if x_desc else a
            v[:] = np.swapaxes(a, 1, 2) if xy else a


def centres(x0, n, d):
    return x0 + (np.arange(n) + 0.5) * d


def utm_axes(d=500.0, pad=4):
    """Centres of a UTM file of cells of d m over the run and `pad` cells more."""
    xs = centres(LOWER[0] - pad * d, int(CELLS[0] * CELL / d) + 2 * pad, d)
    ys = centres(LOWER[1] - pad * d, int(CELLS[1] * CELL / d) + 2 * pad, d)[::-1]
    return xs, ys


def planes(xs, ys, nt, f):
    X, Y = np.meshgrid(xs, ys)
    return np.stack([f(X, Y, k) for k in range(nt)])


def args(tmp_path, nc, **kw):
    argv = ["--crs", UTM, "--lower", *map(str, LOWER), "--cells", *map(str, CELLS),
            "--cell", str(CELL), "--start", kw.pop("start", START), "--end",
            kw.pop("end", END), "--netcdf", str(nc), "--out", str(tmp_path / "out")]
    for k, v in kw.items():
        opt = "--" + k.replace("_", "-")
        argv += [opt, *v] if isinstance(v, (list, tuple)) else [opt, str(v)]
    return prepare_surge.parse(argv)


def p_plane(X, Y, k):
    return 101000.0 + 0.01 * (X - LOWER[0]) - 0.02 * (Y - LOWER[1]) + 50.0 * k


def u_plane(X, Y, k):
    return 3.0 + 1e-4 * (X - LOWER[0]) + 2e-4 * (Y - LOWER[1]) + k


def v_plane(X, Y, k):
    return -2.0 + 3e-4 * (X - LOWER[0]) - 1e-4 * (Y - LOWER[1]) - k


def utm_file(tmp_path, name="s.nc", times=(0, 1, 2, 3, 4), punits="Pa", psn=None,
             usn="x_wind", vsn="y_wind", **kw):
    xs, ys = utm_axes()
    n = len(times)
    fields = {"u10": (planes(xs, ys, n, u_plane), {"units": "m s-1", "standard_name": usn}),
              "v10": (planes(xs, ys, n, v_plane), {"units": "m s-1", "standard_name": vsn}),
              "msl": (planes(xs, ys, n, p_plane) / (100.0 if punits == "hPa" else 1.0),
                      {"units": punits,
                       "standard_name": psn or "air_pressure_at_mean_sea_level"})}
    for k in [k for k in fields if fields[k][1]["standard_name"] is None]:
        del fields[k][1]["standard_name"]
    write_nc(tmp_path / name, fields, xs, ys, times, **kw)
    return tmp_path / name


# --- closed forms -------------------------------------------------------------

def test_linear_fields_copy_exactly(tmp_path):
    """Planes in x and y on the run's system: bilinear gives the plane at each
    output centre; x_wind / y_wind on the run's own system are not turned."""
    out = prepare_surge.run(args(tmp_path, utm_file(tmp_path), surge_cell=250))
    g = Grid(UTM, LOWER[0] - 250.0, LOWER[1] - 250.0, 18, 14, 250.0)
    X, Y = g.centres()
    idx = (out / "pressure" / "index.txt").read_text().split("\n")
    rows = [r.split() for r in idx if r and not r.startswith("#")]
    assert [r[0] for r in rows] == ["0", "3600", "7200"]    # hours 1 to 3
    for k, (t, name) in enumerate(rows):
        head, p = read_asc(out / "pressure" / name)
        assert (head["xllcorner"], head["yllcorner"], head["cellsize"]) == (g.x0, g.y0, 250.0)
        assert p.shape == g.shape
        np.testing.assert_allclose(p, p_plane(X, Y, k + 1), atol=5e-3)
    wrows = [r.split() for r in (out / "wind" / "index.txt").read_text().split("\n")
             if r and not r.startswith("#")]
    assert [r[0] for r in wrows] == ["0", "3600", "7200"]
    for k, (t, nx_, ny_) in enumerate(wrows):
        _, wx = read_asc(out / "wind" / nx_)
        _, wy = read_asc(out / "wind" / ny_)
        np.testing.assert_allclose(wx, u_plane(X, Y, k + 1), atol=1e-5)
        np.testing.assert_allclose(wy, v_plane(X, Y, k + 1), atol=1e-5)
    deck = (out / "surge.inputs").read_text()
    assert f"flume.surge.wind_grids = \"{out / 'wind' / 'index.txt'}\"" in deck
    assert f"flume.surge.pressure_grids = \"{out / 'pressure' / 'index.txt'}\"" in deck
    assert "flume.surge.interpolation = linear" in deck
    facts = (out / "surge.txt").read_text()
    assert "surge_cells 18 14" in facts and "wind_entries 3" in facts
    assert "wind_frame grid (standard_name x_wind / y_wind)" in facts
    assert not list(out.glob("*.part"))


def test_output_grid_covers_run_and_ring():
    g = ncsurge.out_grid(Grid(UTM, *LOWER, *CELLS, CELL), 300.0)
    # 4000 m / 300 m -> 14 cells (13.3 rounded up), plus 2
    assert (g.nx, g.ny, g.x0, g.y0) == (16, 12, LOWER[0] - 300.0, LOWER[1] - 300.0)
    assert g.x1 >= LOWER[0] + 4000.0 + 300.0 - 1e-6
    with pytest.raises(PrepError, match="--surge-cell"):
        ncsurge.out_grid(Grid(UTM, *LOWER, *CELLS, CELL), 0.0)


def test_hpa_and_knots(tmp_path):
    xs, ys = utm_axes()
    kn = 1852.0 / 3600.0
    fields = {"u": (np.full((3, ys.size, xs.size), 10.0), {"units": "knots",
                                                          "standard_name": "x_wind"}),
              "v": (np.zeros((3, ys.size, xs.size)), {"units": "kt", "standard_name": "y_wind"}),
              "p": (np.full((3, ys.size, xs.size), 1012.5), {"units": "hPa"})}
    write_nc(tmp_path / "k.nc", fields, xs, ys, [1, 2, 3])
    out = prepare_surge.run(args(tmp_path, tmp_path / "k.nc", pressure_var="p",
                                 surge_cell=500))
    _, p = read_asc(next((out / "pressure").glob("pressure_*.asc")))
    np.testing.assert_allclose(p, 101250.0)
    _, wx = read_asc(next((out / "wind").glob("wind_x_*.asc")))
    np.testing.assert_allclose(wx, 10.0 * kn, rtol=1e-6)
    assert "standard_name none (taken as the pressure at mean sea level)" in \
        (out / "surge.txt").read_text()


def convergence(lon, lat, lon0=-75.0):
    """Meridian convergence of transverse Mercator on the sphere, radians."""
    return math.atan(math.tan(math.radians(lon - lon0)) * math.sin(math.radians(lat)))


def test_eastward_wind_turns_by_convergence(tmp_path):
    """10 m/s east on a longitude-latitude file: in UTM 18N the east is turned
    anticlockwise by the meridian convergence, and the speed is kept."""
    lons = np.arange(-74.2, -73.7, 0.05) + 0.025
    lats = (np.arange(40.5, 40.9, 0.05) + 0.025)[::-1]
    fields = {"u_e": (np.full((2, lats.size, lons.size), 10.0),
                     {"units": "m/s", "standard_name": "eastward_wind"}),
              "v_n": (np.zeros((2, lats.size, lons.size)),
                     {"units": "m/s", "standard_name": "northward_wind"})}
    write_nc(tmp_path / "e.nc", fields, lons, lats, [1, 3], crs="EPSG:4326", height=10.0)
    out = prepare_surge.run(args(tmp_path, tmp_path / "e.nc", fields=["wind"],
                                 surge_cell=1000))
    g = Grid(UTM, LOWER[0] - 1000.0, LOWER[1] - 1000.0, 6, 5, 1000.0)
    from pyproj import Transformer
    lon, lat = Transformer.from_crs(UTM, "EPSG:4326", always_xy=True).transform(*g.centres())
    gam = np.vectorize(convergence)(lon, lat)
    assert gam.min() > 0.005          # about 0.65 degrees: a turn the test can see
    _, wx = read_asc(next((out / "wind").glob("wind_x_*.asc")))
    _, wy = read_asc(next((out / "wind").glob("wind_y_*.asc")))
    np.testing.assert_allclose(wx, 10.0 * np.cos(gam), atol=2e-5)
    np.testing.assert_allclose(wy, 10.0 * np.sin(gam), atol=2e-5)
    np.testing.assert_allclose(np.hypot(wx, wy), 10.0, atol=1e-5)
    facts = (out / "surge.txt").read_text()
    assert "wind_frame earth (standard_name eastward_wind / northward_wind)" in facts
    assert "wind_height_m 10" in facts and not (out / "pressure").exists()


def test_grid_wind_of_another_zone_turns_by_the_difference(tmp_path):
    """x_wind on UTM 17N cells: its x axis is turned in 18N by the difference of
    the two convergences."""
    from pyproj import Transformer
    to17 = Transformer.from_crs(UTM, "EPSG:32617", always_xy=True)
    cx, cy = to17.transform(LOWER[0] + 2000.0, LOWER[1] + 1500.0)
    d = 1000.0
    xs = centres(cx - 8 * d, 16, d)
    ys = centres(cy - 8 * d, 16, d)[::-1]
    fields = {"u": (np.full((2, 16, 16), 10.0), {"units": "m s-1", "standard_name": "x_wind"}),
              "v": (np.zeros((2, 16, 16)), {"units": "m s-1", "standard_name": "y_wind"})}
    write_nc(tmp_path / "z.nc", fields, xs, ys, [1, 3], crs="EPSG:32617")
    # 1000 m of zone 17 is 996 m in zone 18 here: a cell of 900 m
    out = prepare_surge.run(args(tmp_path, tmp_path / "z.nc", fields=["wind"],
                                 surge_cell=900))
    g = Grid(UTM, LOWER[0] - 900.0, LOWER[1] - 900.0, 7, 6, 900.0)
    lon, lat = Transformer.from_crs(UTM, "EPSG:4326", always_xy=True).transform(*g.centres())
    turn = (np.vectorize(convergence)(lon, lat, -75.0)
            - np.vectorize(convergence)(lon, lat, -81.0))
    assert np.abs(turn).min() > 0.05
    _, wx = read_asc(next((out / "wind").glob("wind_x_*.asc")))
    _, wy = read_asc(next((out / "wind").glob("wind_y_*.asc")))
    # the sphere against the ellipsoid: about 1.5e-4 degrees (2.6e-6 rad) here
    np.testing.assert_allclose(np.arctan2(wy, wx), turn, atol=2e-5)
    np.testing.assert_allclose(np.hypot(wx, wy), 10.0, atol=1e-4)


def test_times_last_before_start_to_first_after_end(tmp_path):
    """File every 90 min from 00:00: --start 01:00 and --end 03:00 take 00:00
    (written at -3600 s), 01:30, 03:00; a time that is not whole seconds keeps
    its digits."""
    nc = utm_file(tmp_path, times=[0, 1.5, 3, 4.5])
    out = prepare_surge.run(args(tmp_path, nc, fields=["pressure"], surge_cell=500))
    rows = [r.split() for r in (out / "pressure" / "index.txt").read_text().split("\n")
            if r and not r.startswith("#")]
    assert [r[0] for r in rows] == ["-3600", "1800", "7200"]
    assert rows[0][1] == "pressure_20230701-000000.asc"
    nc2 = utm_file(tmp_path, "s2.nc", times=[0, 1.0 + 0.5 / 3600, 3])
    out = prepare_surge.run(args(tmp_path, nc2, fields=["pressure"], surge_cell=500))
    rows = [r.split() for r in (out / "pressure" / "index.txt").read_text().split("\n")
            if r and not r.startswith("#")]
    assert [r[0] for r in rows] == ["-3600", "0.5", "7200"]


def test_default_cell_is_a_quarter_of_the_file_spacing(tmp_path):
    out = prepare_surge.run(args(tmp_path, utm_file(tmp_path)))
    facts = (out / "surge.txt").read_text()
    assert "surge_cell 125.0" in facts and "surge_cells 34 26" in facts
    assert "wind_cell_methods none: taken as values at points in time" in facts


def test_default_cell_on_a_lonlat_file(tmp_path):
    """0.05 degree cells near 40.7 N: the smaller spacing is that in longitude,
    about R cos(lat) 0.05 pi/180 = 4.2 km, so a cell of about 1050 m."""
    lons = np.arange(-74.2, -73.7, 0.05) + 0.025
    lats = (np.arange(40.5, 40.9, 0.05) + 0.025)[::-1]
    fields = {"p": (np.full((2, lats.size, lons.size), 101000.0), {"units": "Pa"})}
    write_nc(tmp_path / "g.nc", fields, lons, lats, [1, 3], crs="EPSG:4326")
    out = prepare_surge.run(args(tmp_path, tmp_path / "g.nc", fields=["pressure"],
                                 pressure_var="p"))
    facts = (out / "surge.txt").read_text()
    raw = float(facts.split("file's spacing at the run's centre (")[1].split(" m)")[0])
    lat = 40.66
    assert abs(raw - 6371000.0 * math.cos(math.radians(lat)) * math.radians(0.05)) < 0.01 * raw
    assert f"surge_cell {float(math.floor(raw / 4))!r}" in facts


def test_surge_cell_coarser_than_the_file(tmp_path):
    with pytest.raises(PrepError, match="--surge-cell 600: coarser than the file's spacing"):
        prepare_surge.run(args(tmp_path, utm_file(tmp_path), surge_cell=600))


# --- refusals -----------------------------------------------------------------

UV = {"wind_vars": ["u10", "v10"]}


@pytest.mark.parametrize("kw, opts, match", [
    ({"psn": "surface_air_pressure"}, {}, "pressure at the ground"),
    ({"psn": "surface_air_pressure"}, {"pressure_var": "msl"}, "pressure at the ground"),
    ({"height": 100.0}, {}, "wind at 100 m"),
    ({"times": [2, 3, 4]}, {}, "covers 2023-07-01T02:00:00"),
    ({"times": [0, 1, 2]}, {}, "not --start to --end"),
    ({"punits": "bar"}, {}, "not a pressure"),
    ({"usn": "northward_wind", "vsn": "y_wind"}, UV, "the other component"),
    ({"usn": "eastward_wind", "vsn": "y_wind"}, {}, "different frames"),
    ({}, {"wind_vars": ["u10", "u10"]}, "the same variable"),
    ({}, {"wind_vars": ["u10", "nope"]}, "no variable 'nope'"),
])
def test_refusals(tmp_path, kw, opts, match):
    nc = utm_file(tmp_path, **kw)
    with pytest.raises(PrepError, match=match):
        prepare_surge.run(args(tmp_path, nc, surge_cell=500, **opts))


def test_unknown_frame_on_projected_file_asks(tmp_path):
    nc = utm_file(tmp_path, usn=None, vsn=None, psn=None)
    with pytest.raises(PrepError, match="give --wind-frame"):
        prepare_surge.run(args(tmp_path, nc, wind_vars=["u10", "v10"], pressure_var="msl",
                               surge_cell=500))
    out = prepare_surge.run(args(tmp_path, nc, wind_vars=["u10", "v10"], pressure_var="msl",
                                 wind_frame="grid", surge_cell=500))
    assert "wind_frame grid (--wind-frame)" in (out / "surge.txt").read_text()
    # --wind-frame wins over the standard_name (winds of a model grid labelled
    # eastward_wind by some converters)
    out = prepare_surge.run(args(tmp_path, utm_file(tmp_path, "b.nc"), wind_frame="earth",
                                 surge_cell=500))
    assert ("wind_frame earth (--wind-frame, over the standard_name x_wind / y_wind)"
            in (out / "surge.txt").read_text())


def test_time_mean_refused(tmp_path):
    xs, ys = utm_axes()
    fields = {"p": (planes(xs, ys, 3, p_plane), {"units": "Pa", "cell_methods": "time: mean"})}
    write_nc(tmp_path / "m.nc", fields, xs, ys, [1, 2, 3])
    with pytest.raises(PrepError, match="a mean over an interval"):
        prepare_surge.run(args(tmp_path, tmp_path / "m.nc", fields=["pressure"],
                               pressure_var="p", surge_cell=500))


def test_pressure_out_of_range_names_the_cell(tmp_path):
    xs, ys = utm_axes()
    a = planes(xs, ys, 3, p_plane)
    a[1, 5, 6] = 70000.0
    write_nc(tmp_path / "r.nc", {"p": (a, {"units": "Pa"})}, xs, ys, [1, 2, 3])
    with pytest.raises(PrepError, match=r"time index 1 \(2023-07-01T02:00:00 UTC\).*80000"):
        prepare_surge.run(args(tmp_path, tmp_path / "r.nc", fields=["pressure"],
                               pressure_var="p", surge_cell=500))


def test_wind_out_of_range(tmp_path):
    xs, ys = utm_axes()
    u = np.full((3, ys.size, xs.size), 250.0)
    fields = {"u": (u, {"units": "m/s", "standard_name": "x_wind"}),
              "v": (0 * u, {"units": "m/s", "standard_name": "y_wind"})}
    write_nc(tmp_path / "w.nc", fields, xs, ys, [1, 2, 3])
    with pytest.raises(PrepError, match="a wind of 250 m/s in x"):
        prepare_surge.run(args(tmp_path, tmp_path / "w.nc", fields=["wind"], surge_cell=500))


def test_missing_value_read_is_refused_unread_is_not(tmp_path):
    xs, ys = utm_axes()
    a = planes(xs, ys, 3, p_plane)
    b = a.copy()
    a[1, 6, 6] = -9999.0         # inside: read by the output cells
    # the output centres (500 m cells) lie on the file's centres: the file's
    # column 13 and row 2 (from the north) are next to the last output column and
    # the first output row, read with a weight of 0, so they may be missing
    b[:, :, 13] = -9999.0
    b[:, 2, :] = -9999.0
    write_nc(tmp_path / "a.nc", {"p": (a, {"units": "Pa", "_FillValue": -9999.0})},
             xs, ys, [1, 2, 3])
    write_nc(tmp_path / "b.nc", {"p": (b, {"units": "Pa", "_FillValue": -9999.0})},
             xs, ys, [1, 2, 3])
    with pytest.raises(PrepError, match="a missing value of the file is read"):
        prepare_surge.run(args(tmp_path, tmp_path / "a.nc", fields=["pressure"],
                               pressure_var="p", surge_cell=500))
    prepare_surge.run(args(tmp_path, tmp_path / "b.nc", fields=["pressure"],
                           pressure_var="p", surge_cell=500))


def test_file_that_does_not_reach_the_ring_is_refused(tmp_path):
    xs, ys = utm_axes(pad=0)        # centres stop half a cell inside the run
    write_nc(tmp_path / "n.nc", {"p": (planes(xs, ys, 3, p_plane), {"units": "Pa"})},
             xs, ys, [1, 2, 3])
    with pytest.raises(PrepError, match="does not cover the output grid"):
        prepare_surge.run(args(tmp_path, tmp_path / "n.nc", fields=["pressure"],
                               pressure_var="p", surge_cell=500))


def test_options_for_a_field_not_written(tmp_path):
    nc = utm_file(tmp_path)
    with pytest.raises(PrepError, match="--wind-frame: for the wind"):
        prepare_surge.run(args(tmp_path, nc, fields=["pressure"], wind_frame="grid"))
    with pytest.raises(PrepError, match="--pressure-var: for the pressure"):
        prepare_surge.run(args(tmp_path, nc, fields=["wind"], pressure_var="msl"))
    with pytest.raises(PrepError, match="--pressure-var must not be empty"):
        prepare_surge.run(args(tmp_path, nc, pressure_var=" "))


def test_ambiguous_standard_names_ask_for_the_option(tmp_path):
    xs, ys = utm_axes()
    p = planes(xs, ys, 3, p_plane)
    sn = {"units": "Pa", "standard_name": "air_pressure_at_mean_sea_level"}
    write_nc(tmp_path / "two.nc", {"p1": (p, dict(sn)), "p2": (p, dict(sn))}, xs, ys,
             [1, 2, 3])
    with pytest.raises(PrepError, match="2 variables .* give --pressure-var"):
        prepare_surge.run(args(tmp_path, tmp_path / "two.nc", fields=["pressure"]))


def test_main_reports_errors(tmp_path, capsys):
    with pytest.raises(SystemExit, match="prepare_surge.py: --netcdf .*: no such file"):
        prepare_surge.main(["--crs", UTM, "--lower", *map(str, LOWER), "--cells", "4", "3",
                            "--cell", "100", "--start", START, "--end", END, "--netcdf",
                            str(tmp_path / "none.nc"), "--out", str(tmp_path / "o")])


def test_surge_start_after_end(tmp_path):
    g = Grid(UTM, *LOWER, *CELLS, CELL)
    t = mrms.parse_time(START, "--start")
    with pytest.raises(PrepError, match="must be after"):
        with ncsurge.Surge(utm_file(tmp_path), g, t, t - dt.timedelta(hours=1)):
            pass


def test_components_with_different_times_are_refused(tmp_path):
    xs, ys = utm_axes()
    u = np.full((3, ys.size, xs.size), 5.0)
    write_nc(tmp_path / "u.nc", {"u": (u, {"units": "m/s", "standard_name": "x_wind"})},
             xs, ys, [1, 2, 3])
    with netCDF4.Dataset(tmp_path / "u.nc", "a") as ds:
        ds.createDimension("time2", 3)
        t2 = ds.createVariable("time2", "f8", ("time2",))
        t2.units, t2[:] = T0, [1, 2.5, 3]
        v = ds.createVariable("v", "f8", ("time2", "y", "x"))
        v.setncatts({"units": "m/s", "standard_name": "y_wind", "grid_mapping": "crs"})
        v[:] = 0 * u
    with pytest.raises(PrepError, match="different times"):
        prepare_surge.run(args(tmp_path, tmp_path / "u.nc", fields=["wind"], surge_cell=500))


@pytest.mark.parametrize("layout", [dict(x_desc=True), dict(y_north_first=True),
                                    dict(xy=True), dict(x_desc=True, xy=True,
                                                        y_north_first=True)])
def test_layouts_give_the_plane(tmp_path, layout):
    """Columns east to west, rows north first, (x, y) dimensions: the same plane."""
    xs, ys = utm_axes()
    write_nc(tmp_path / "l.nc", {"p": (planes(xs, ys, 3, p_plane), {"units": "Pa"})},
             xs, ys, [1, 2, 3], **layout)
    out = prepare_surge.run(args(tmp_path, tmp_path / "l.nc", fields=["pressure"],
                                 pressure_var="p", surge_cell=250))
    X, Y = Grid(UTM, LOWER[0] - 250.0, LOWER[1] - 250.0, 18, 14, 250.0).centres()
    _, p = read_asc(out / "pressure" / "pressure_20230701-020000.asc")
    np.testing.assert_allclose(p, p_plane(X, Y, 1), atol=5e-3)


@pytest.mark.parametrize("east", [False, True])
def test_longitudes_0_to_360_give_the_plane(tmp_path, east):
    """A plane in longitude and latitude, on longitudes -180 to 180 or 0 to 360."""
    from pyproj import Transformer
    lons = np.arange(-74.2, -73.7, 0.05) + 0.025
    lats = (np.arange(40.5, 40.9, 0.05) + 0.025)[::-1]
    L, P = np.meshgrid(lons, lats)
    a = np.stack([101000.0 + 300.0 * (L + 74.0) - 200.0 * (P - 40.7)] * 2)
    write_nc(tmp_path / "g.nc", {"p": (a, {"units": "Pa"})},
             lons + (360.0 if east else 0.0), lats, [1, 3], crs="EPSG:4326")
    out = prepare_surge.run(args(tmp_path, tmp_path / "g.nc", fields=["pressure"],
                                 pressure_var="p", surge_cell=1000))
    g = Grid(UTM, LOWER[0] - 1000.0, LOWER[1] - 1000.0, 6, 5, 1000.0)
    lon, lat = Transformer.from_crs(UTM, "EPSG:4326", always_xy=True).transform(*g.centres())
    _, p = read_asc(next((out / "pressure").glob("pressure_*.asc")))
    np.testing.assert_allclose(p, 101000.0 + 300.0 * (lon + 74.0) - 200.0 * (lat - 40.7),
                               atol=5e-3)


def test_a_run_that_stops_leaves_no_mixed_outputs(tmp_path):
    """A first run writes both fields; a second whose pressure fails at its last
    time leaves neither field, no .part folder and no deck."""
    out = prepare_surge.run(args(tmp_path, utm_file(tmp_path), surge_cell=500))
    assert (out / "wind").is_dir() and (out / "pressure").is_dir()
    xs, ys = utm_axes()
    fields = {"u10": (planes(xs, ys, 4, u_plane), {"units": "m/s", "standard_name": "x_wind"}),
              "v10": (planes(xs, ys, 4, v_plane), {"units": "m/s", "standard_name": "y_wind"}),
              "msl": (planes(xs, ys, 4, p_plane), {"units": "Pa"})}
    fields["msl"][0][3] = 50000.0
    write_nc(tmp_path / "bad.nc", fields, xs, ys, [0, 1, 2, 3])
    with pytest.raises(PrepError, match="a pressure of 50000"):
        prepare_surge.run(args(tmp_path, tmp_path / "bad.nc", pressure_var="msl",
                               surge_cell=500))
    assert sorted(p.name for p in out.iterdir()) == []


def test_one_field_removes_the_other(tmp_path):
    out = prepare_surge.run(args(tmp_path, utm_file(tmp_path), surge_cell=500))
    prepare_surge.run(args(tmp_path, utm_file(tmp_path), fields=["wind"], surge_cell=500))
    assert not (out / "pressure").exists() and (out / "wind").is_dir()
    assert "pressure_grids" not in (out / "surge.inputs").read_text()


def test_out_that_is_a_file(tmp_path):
    (tmp_path / "out").write_text("")
    with pytest.raises(PrepError, match="a file, not a folder"):
        prepare_surge.run(args(tmp_path, utm_file(tmp_path)))


def test_time_mean_named_by_standard_name(tmp_path):
    """cell_methods 'time: mean' on a dimension named valid_time whose coordinate
    has standard_name time."""
    xs, ys = utm_axes()
    fields = {"p": (planes(xs, ys, 3, p_plane), {"units": "Pa", "cell_methods": "time: mean"})}
    write_nc(tmp_path / "v.nc", fields, xs, ys, [1, 2, 3], tdim="valid_time")
    with pytest.raises(PrepError, match="a mean over an interval"):
        prepare_surge.run(args(tmp_path, tmp_path / "v.nc", fields=["pressure"],
                               pressure_var="p", surge_cell=500))



@pytest.mark.parametrize("value, match", [(250.0, "a wind of 250 m/s in x"),
                                          (-250.0, "a wind of -250 m/s in x")])
def test_wind_out_of_range_both_signs(tmp_path, value, match):
    xs, ys = utm_axes()
    u = np.full((3, ys.size, xs.size), 1.0)
    u[1, 6, 6] = value
    fields = {"u": (u, {"units": "m/s", "standard_name": "x_wind"}),
              "v": (0 * u, {"units": "m/s", "standard_name": "y_wind"})}
    write_nc(tmp_path / "w.nc", fields, xs, ys, [1, 2, 3])
    with pytest.raises(PrepError, match=match + r" at output cell row \d+ from the north"):
        prepare_surge.run(args(tmp_path, tmp_path / "w.nc", fields=["wind"], surge_cell=500))


def test_pressure_above_range(tmp_path):
    xs, ys = utm_axes()
    a = planes(xs, ys, 3, p_plane)
    a[2, 6, 6] = 115000.0
    write_nc(tmp_path / "h.nc", {"p": (a, {"units": "Pa"})}, xs, ys, [1, 2, 3])
    with pytest.raises(PrepError, match="a pressure of 1"):
        prepare_surge.run(args(tmp_path, tmp_path / "h.nc", fields=["pressure"],
                               pressure_var="p", surge_cell=500))


@pytest.mark.parametrize("side", ["east", "north"])
def test_file_short_on_the_east_or_north(tmp_path, side):
    """The file stops one 500 m cell short of the ring on one side only."""
    d = 500.0
    nx, ny = int(CELLS[0] * CELL / d) + 8, int(CELLS[1] * CELL / d) + 8
    xs = centres(LOWER[0] - 4 * d, nx - (5 if side == "east" else 0), d)
    ys = centres(LOWER[1] - 4 * d, ny - (5 if side == "north" else 0), d)[::-1]
    write_nc(tmp_path / "s.nc", {"p": (planes(xs, ys, 3, p_plane), {"units": "Pa"})},
             xs, ys, [1, 2, 3])
    with pytest.raises(PrepError, match="does not cover the output grid"):
        prepare_surge.run(args(tmp_path, tmp_path / "s.nc", fields=["pressure"],
                               pressure_var="p", surge_cell=500))


def test_time_point_and_no_cell_methods_are_taken(tmp_path):
    xs, ys = utm_axes()
    fields = {"p": (planes(xs, ys, 3, p_plane),
                    {"units": "Pa", "cell_methods": "area: mean time: point"})}
    write_nc(tmp_path / "pt.nc", fields, xs, ys, [1, 2, 3])
    prepare_surge.run(args(tmp_path, tmp_path / "pt.nc", fields=["pressure"],
                           pressure_var="p", surge_cell=500))


def test_air_pressure_is_refused(tmp_path):
    xs, ys = utm_axes()
    fields = {"p": (planes(xs, ys, 3, p_plane), {"units": "Pa", "standard_name": "air_pressure"})}
    write_nc(tmp_path / "ap.nc", fields, xs, ys, [1, 2, 3])
    with pytest.raises(PrepError, match="pressure at the ground"):
        prepare_surge.run(args(tmp_path, tmp_path / "ap.nc", fields=["pressure"],
                               pressure_var="p", surge_cell=500))


def test_cell_cap():
    with pytest.raises(PrepError, match="give a larger --surge-cell"):
        ncsurge.out_grid(Grid(UTM, *LOWER, *CELLS, CELL), 0.4)


@pytest.mark.parametrize("units, factor", [("mph", 0.44704), ("km/h", 1.0 / 3.6),
                                           ("km h-1", 1.0 / 3.6)])
def test_speed_units(tmp_path, units, factor):
    xs, ys = utm_axes()
    u = np.full((3, ys.size, xs.size), 20.0)
    fields = {"u": (u, {"units": units, "standard_name": "x_wind"}),
              "v": (0 * u, {"units": units, "standard_name": "y_wind"})}
    write_nc(tmp_path / "s.nc", fields, xs, ys, [1, 2, 3])
    out = prepare_surge.run(args(tmp_path, tmp_path / "s.nc", fields=["wind"],
                                 surge_cell=500))
    _, wx = read_asc(next((out / "wind").glob("wind_x_*.asc")))
    np.testing.assert_allclose(wx, 20.0 * factor, rtol=1e-6)


def test_kpa(tmp_path):
    xs, ys = utm_axes()
    write_nc(tmp_path / "k.nc", {"p": (np.full((3, ys.size, xs.size), 101.5123456),
                                       {"units": "kPa"})}, xs, ys, [1, 2, 3])
    out = prepare_surge.run(args(tmp_path, tmp_path / "k.nc", fields=["pressure"],
                                 pressure_var="p", surge_cell=500))
    _, p = read_asc(next((out / "pressure").glob("pressure_*.asc")))
    np.testing.assert_allclose(p, 101512.3456, rtol=0, atol=1e-6)


def test_run_end_before_start(tmp_path):
    with pytest.raises(PrepError, match="--end 2023-07-01T01:00:10 must be after --start "
                                        "2023-07-01T01:00:30"):
        prepare_surge.run(args(tmp_path, tmp_path / "none.nc", start="2023-07-01T01:00:30",
                               end="2023-07-01T01:00:10"))


def test_empty_wind_var(tmp_path):
    with pytest.raises(PrepError, match="--wind-vars must not be empty"):
        prepare_surge.run(args(tmp_path, utm_file(tmp_path), wind_vars=["", "v10"]))


def test_default_cell_is_at_least_the_run_cell(tmp_path):
    xs, ys = utm_axes(d=50.0, pad=4)
    write_nc(tmp_path / "f.nc", {"p": (planes(xs, ys, 3, p_plane), {"units": "Pa"})},
             xs, ys, [1, 2, 3])
    out = prepare_surge.run(args(tmp_path, tmp_path / "f.nc", fields=["pressure"],
                                 pressure_var="p"))
    assert "surge_cell 100.0" in (out / "surge.txt").read_text()


@pytest.mark.parametrize("frame", [None, "earth", "grid"])
def test_grid_wind_on_lonlat_is_east_and_north(tmp_path, frame):
    """x_wind on longitude and latitude axes: its x is east, so it turns by the
    convergence; --wind-frame earth or grid both name that frame."""
    from pyproj import Transformer
    lons = np.arange(-74.2, -73.7, 0.05) + 0.025
    lats = (np.arange(40.5, 40.9, 0.05) + 0.025)[::-1]
    fields = {"u": (np.full((2, lats.size, lons.size), 10.0),
                    {"units": "m/s", "standard_name": "x_wind"}),
              "v": (np.zeros((2, lats.size, lons.size)),
                    {"units": "m/s", "standard_name": "y_wind"})}
    write_nc(tmp_path / "x.nc", fields, lons, lats, [1, 3], crs="EPSG:4326")
    kw = {} if frame is None else {"wind_frame": frame}
    out = prepare_surge.run(args(tmp_path, tmp_path / "x.nc", fields=["wind"],
                                 surge_cell=1000, **kw))
    g = Grid(UTM, LOWER[0] - 1000.0, LOWER[1] - 1000.0, 6, 5, 1000.0)
    lon, lat = Transformer.from_crs(UTM, "EPSG:4326", always_xy=True).transform(*g.centres())
    _, wy = read_asc(next((out / "wind").glob("wind_y_*.asc")))
    np.testing.assert_allclose(wy, 10.0 * np.sin(np.vectorize(convergence)(lon, lat)),
                               atol=2e-4)


def test_two_wind_candidates_ask(tmp_path):
    xs, ys = utm_axes()
    u = np.ones((3, ys.size, xs.size))
    fields = {"u1": (u, {"units": "m/s", "standard_name": "x_wind"}),
              "u2": (u, {"units": "m/s", "standard_name": "eastward_wind"}),
              "v": (u, {"units": "m/s", "standard_name": "y_wind"})}
    write_nc(tmp_path / "t.nc", fields, xs, ys, [1, 2, 3])
    with pytest.raises(PrepError, match="2 variables .* give --wind-vars$"):
        prepare_surge.run(args(tmp_path, tmp_path / "t.nc", fields=["wind"]))


def test_no_pressure_hints_fields_wind(tmp_path):
    xs, ys = utm_axes()
    u = np.ones((3, ys.size, xs.size))
    fields = {"u": (u, {"units": "m/s", "standard_name": "x_wind"}),
              "v": (u, {"units": "m/s", "standard_name": "y_wind"})}
    write_nc(tmp_path / "o.nc", fields, xs, ys, [1, 2, 3])
    with pytest.raises(PrepError, match=r"give --pressure-var \(or --fields wind"):
        prepare_surge.run(args(tmp_path, tmp_path / "o.nc"))



@pytest.mark.parametrize("u, v", [(0.0, 10.0), (10.0, 10.0), (-6.0, 8.0)])
def test_north_and_slanted_winds_turn_by_convergence(tmp_path, u, v):
    """A wind with a north part on a longitude-latitude file: both parts turn
    anticlockwise by the convergence, wx = u cos g - v sin g, wy = u sin g + v cos g."""
    from pyproj import Transformer
    lons = np.arange(-74.2, -73.7, 0.05) + 0.025
    lats = (np.arange(40.5, 40.9, 0.05) + 0.025)[::-1]
    fields = {"u": (np.full((2, lats.size, lons.size), u),
                    {"units": "m/s", "standard_name": "eastward_wind"}),
              "v": (np.full((2, lats.size, lons.size), v),
                    {"units": "m/s", "standard_name": "northward_wind"})}
    write_nc(tmp_path / "n.nc", fields, lons, lats, [1, 3], crs="EPSG:4326")
    out = prepare_surge.run(args(tmp_path, tmp_path / "n.nc", fields=["wind"],
                                 surge_cell=1000))
    g = Grid(UTM, LOWER[0] - 1000.0, LOWER[1] - 1000.0, 6, 5, 1000.0)
    lon, lat = Transformer.from_crs(UTM, "EPSG:4326", always_xy=True).transform(*g.centres())
    gam = np.vectorize(convergence)(lon, lat)
    _, wx = read_asc(next((out / "wind").glob("wind_x_*.asc")))
    _, wy = read_asc(next((out / "wind").glob("wind_y_*.asc")))
    # 6 digits are written: 5e-5 m/s of rounding above 10 m/s
    np.testing.assert_allclose(wx, u * np.cos(gam) - v * np.sin(gam), atol=6e-5)
    np.testing.assert_allclose(wy, u * np.sin(gam) + v * np.cos(gam), atol=6e-5)
    np.testing.assert_allclose(np.hypot(wx, wy), math.hypot(u, v), atol=1e-4)


@pytest.mark.parametrize("cm, method", [("time: lat: mean", "a mean"),
                                        ("lat: lon: mean time: maximum", "a maximum")])
def test_cell_methods_with_names_before_the_method(tmp_path, cm, method):
    xs, ys = utm_axes()
    fields = {"p": (planes(xs, ys, 3, p_plane), {"units": "Pa", "cell_methods": cm})}
    write_nc(tmp_path / "c.nc", fields, xs, ys, [1, 2, 3])
    with pytest.raises(PrepError, match=f"{method} over an interval"):
        prepare_surge.run(args(tmp_path, tmp_path / "c.nc", fields=["pressure"],
                               pressure_var="p", surge_cell=500))
