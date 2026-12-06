"""Tests of NetCDF rasters (tools/flume_prep/netcdf.py) on synthetic files.

Each NetCDF file holds the same values as a GeoTIFF of the existing tests,
or a plane known in closed form, and must give the same grid to the bit.
No network. Run from the repository: python3 -m pytest tools/tests
"""
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from flume_prep import landcover, netcdf, terrain  # noqa: E402
from flume_prep.grid import Grid, PrepError, read_asc  # noqa: E402

import prepare_rasters  # noqa: E402
from test_flume_prep import CRS, geotiff, plane  # noqa: E402

netCDF4 = pytest.importorskip("netCDF4")


def nc(path, a, xs, ys, crs=CRS, var="z", dims=("y", "x"), dtype=None, attrs=None,
       xattrs=None, yattrs=None, extra=None, grid_mapping=True, fill=None, xdtype="f8"):
    """A CF NetCDF file of `a` (rows north first, as for geotiff) at centres xs, ys.

    The file is written south first and (y, x) unless `ys` decreases or `dims`
    is ("x", "y"). `extra` adds dimensions of one value in front.
    """
    from pyproj import CRS as P
    ys = np.asarray(ys, dtype=float)
    xs = np.asarray(xs, dtype=xdtype)
    with netCDF4.Dataset(path, "w") as ds:
        for name, n in (extra or {}).items():
            ds.createDimension(name, n)
            ds.createVariable(name, "f8", (name,))[:] = np.arange(n)
        ds.createDimension("x", xs.size)
        ds.createDimension("y", ys.size)
        cx = ds.createVariable("x", xdtype, ("x",))
        cy = ds.createVariable("y", "f8", ("y",))
        geo = P.from_user_input(crs).is_geographic if crs else False
        cx.setncatts(xattrs if xattrs is not None else
                     ({"standard_name": "longitude", "units": "degrees_east"} if geo else
                      {"standard_name": "projection_x_coordinate", "units": "m"}))
        cy.setncatts(yattrs if yattrs is not None else
                     ({"standard_name": "latitude", "units": "degrees_north"} if geo else
                      {"standard_name": "projection_y_coordinate", "units": "m"}))
        cx[:] = xs
        cy[:] = ys
        if crs and grid_mapping:
            gm = ds.createVariable("crs", "i4")
            gm.setncatts(P.from_user_input(crs).to_cf())
        v = ds.createVariable(var, dtype or a.dtype, tuple(extra or ()) + tuple(dims),
                              fill_value=fill)
        if crs and grid_mapping:
            v.grid_mapping = "crs"
        if attrs:
            v.setncatts(attrs)
        v.set_auto_maskandscale(False)
        # the file's rows follow ys: a is north first, so flip when ys increases
        b = a[::-1, :] if ys[-1] > ys[0] else a
        if dims == ("x", "y"):
            b = b.T
        v[...] = b.reshape((1,) * len(extra or ()) + b.shape)
    return path


def centres(x0, n, d):
    return x0 + (np.arange(n) + 0.5) * d


def plane_case(tmp_path):
    """The 1 m plane of test_bed_block_mean_of_a_plane, its grid and GeoTIFF."""
    g = Grid(CRS, 103.0, 203.0, 4, 3, 2.0)
    xs = centres(100.0, 14, 1.0)
    ys_north_first = 212.0 - (np.arange(12) + 0.5)
    x, y = np.meshgrid(xs, ys_north_first)
    a = plane(x, y)
    return g, a, xs, ys_north_first, geotiff(tmp_path / "p.tif", a, 100.0, 212.0, 1.0)


# ---------------------------------------------------------------- the file and its layout

def test_netcdf_is_told_from_other_rasters(tmp_path):
    g, a, xs, ys, tif = plane_case(tmp_path)
    assert not netcdf.is_netcdf(tif)
    assert netcdf.is_netcdf(nc(tmp_path / "a.nc", a, xs, ys))
    p = tmp_path / "c.nc"
    with netCDF4.Dataset(p, "w", format="NETCDF3_CLASSIC") as ds:
        ds.createDimension("x", 1)
    assert netcdf.is_netcdf(p)
    renamed = tmp_path / "a.h5"
    renamed.write_bytes((tmp_path / "a.nc").read_bytes())
    assert not netcdf.is_netcdf(renamed)   # HDF5 without a NetCDF suffix goes to GDAL


@pytest.mark.parametrize("ys_order,dims,x_order", [
    ("south first", ("y", "x"), "west first"),
    ("north first", ("y", "x"), "west first"),
    ("south first", ("x", "y"), "west first"),
    ("south first", ("y", "x"), "east first"),
    ("north first", ("x", "y"), "east first"),
])
def test_bed_from_netcdf_equals_geotiff_in_every_layout(tmp_path, ys_order, dims, x_order):
    g, a, xs, ys, tif = plane_case(tmp_path)
    b, ys2, xs2 = a, ys, xs
    if ys_order == "south first":
        ys2 = ys[::-1]
    if x_order == "east first":
        b, xs2 = a[:, ::-1], xs[::-1]
    path = nc(tmp_path / "p.nc", b, xs2, ys2, dims=dims)
    want, how_t = terrain.bed_from_raster(g, tif)
    bed, how = terrain.bed_from_raster(g, path)
    assert (bed == want).all()
    assert how == how_t + "; NetCDF variable 'z', coordinate system from grid_mapping 'crs'"
    cx, cy = g.centres()
    assert np.abs(bed - plane(cx, cy)).max() < 1e-12


def test_bed_from_netcdf_moves_only_the_cell_over_a_spike(tmp_path):
    # test_bed_block_mean_uses_the_right_cells, from a south-first NetCDF file
    g = Grid(CRS, 0.0, 0.0, 3, 2, 2.0)
    a = np.zeros((4, 6))
    a[1, 3] = 4.0
    bed, _ = terrain.bed_from_raster(g, nc(tmp_path / "s.nc", a, centres(0.0, 6, 1.0),
                                           centres(0.0, 4, 1.0)))
    want = np.zeros((2, 3))
    want[0, 1] = 1.0
    assert (bed == want).all()


def test_bed_from_netcdf_resampled_and_coarse(tmp_path):
    # half a cell off the grid (area-weighted), then 10 m under 2 m (bilinear)
    g = Grid(CRS, 103.0, 203.0, 4, 3, 2.0)
    xs, ys = centres(100.5, 14, 1.0), 212.5 - (np.arange(12) + 0.5)
    x, y = np.meshgrid(xs, ys)
    a = plane(x, y)
    bed, how = terrain.bed_from_raster(g, nc(tmp_path / "r.nc", a, xs, ys[::-1]))
    want, _ = terrain.bed_from_raster(g, geotiff(tmp_path / "r.tif", a, 100.5, 212.5, 1.0))
    assert how.startswith("area-weighted") and (bed == want).all()
    g = Grid(CRS, 20.0, 20.0, 25, 10, 2.0)
    xs, ys = centres(0.0, 10, 10.0), 100.0 - (np.arange(10) + 0.5) * 10.0
    x, y = np.meshgrid(xs, ys)
    bed, how = terrain.bed_from_raster(g, nc(tmp_path / "c.nc", plane(x, y), xs, ys[::-1]))
    cx, cy = g.centres()
    assert how.startswith("bilinear") and np.abs(bed - plane(cx, cy)).max() < 1e-9


def test_bed_from_a_large_netcdf_reads_only_the_part_over_the_grid(tmp_path, monkeypatch):
    g = Grid(CRS, 1000.0, 2000.0, 4, 3, 2.0)
    xs, ys = centres(0.0, 4000, 1.0), centres(0.0, 3000, 1.0)
    x, y = np.meshgrid(xs, ys[::-1])
    path = nc(tmp_path / "big.nc", plane(x, y).astype(np.float32), xs, ys)
    seen = []
    real = netcdf._span
    monkeypatch.setattr(netcdf, "_span", lambda *k: seen.append(real(*k)) or seen[-1])
    bed, how = terrain.bed_from_raster(g, path)
    assert all(s.stop - s.start <= 8 + 2 * netcdf.PAD + 2 for s in seen)
    assert how.startswith("mean of 2 x 2")
    cx, cy = g.centres()
    assert np.abs(bed - plane(cx, cy)).max() < 1e-3   # float32 values near 30


def test_netcdf_from_gdal_reads_the_same(tmp_path):
    # a NetCDF file written by GDAL's own driver, read here without GDAL
    from rasterio.shutil import copy
    g, a, xs, ys, tif = plane_case(tmp_path)
    p = tmp_path / "gdal.nc"
    copy(tif, p, driver="netCDF")
    want, _ = terrain.bed_from_raster(g, tif)
    bed, _ = terrain.bed_from_raster(g, p, var="Band1")
    assert (bed == want).all()


# ---------------------------------------------------------------- values

def test_bed_unpacks_scale_and_offset_and_masks_fill(tmp_path):
    g, a, xs, ys, tif = plane_case(tmp_path)
    packed = np.round((a - 2.0) / 0.001).astype(np.int16)
    attrs = {"scale_factor": 0.001, "add_offset": 2.0, "units": "m"}
    p = nc(tmp_path / "k.nc", packed, xs, ys[::-1], dtype="i2", attrs=attrs, fill=-32768)
    bed, _ = terrain.bed_from_raster(g, p)
    want = packed.astype(np.float64) * 0.001 + 2.0
    wb, _ = terrain.bed_from_raster(g, geotiff(tmp_path / "k.tif", want, 100.0, 212.0, 1.0))
    assert np.abs(bed - wb).max() < 1e-12
    packed[5, 6] = -32768                 # under grid cell row 1, column 1
    p = nc(tmp_path / "f.nc", packed, xs, ys[::-1], dtype="i2", attrs=attrs, fill=-32768)
    with pytest.raises(PrepError, match="1 grid cells have no elevation"):
        terrain.bed_from_raster(g, p)


@pytest.mark.parametrize("attrs", [{"missing_value": -999.0}, {"valid_min": -10.0},
                                   {"valid_range": np.array([-10.0, 1000.0])}])
def test_bed_masks_missing_value_and_valid_range(tmp_path, attrs):
    g, a, xs, ys, tif = plane_case(tmp_path)
    a = a.copy()
    a[5, 6] = -999.0
    with pytest.raises(PrepError, match="1 grid cells have no elevation"):
        terrain.bed_from_raster(g, nc(tmp_path / "m.nc", a, xs, ys[::-1], attrs=attrs))


def test_bed_netcdf_in_feet_and_in_kilometres(tmp_path):
    g, a, xs, ys, tif = plane_case(tmp_path)
    p = nc(tmp_path / "ft.nc", a, xs, ys[::-1], attrs={"units": "ft"})
    with pytest.raises(PrepError, match="band unit is 'ft'.*--bed-z-scale"):
        terrain.bed_from_raster(g, p)
    want, _ = terrain.bed_from_raster(g, tif)
    bed, _ = terrain.bed_from_raster(g, p, 0.3048)
    assert np.allclose(bed, want * 0.3048, rtol=0, atol=1e-12)
    km = {"standard_name": "projection_x_coordinate", "units": "km"}
    kmy = {"standard_name": "projection_y_coordinate", "units": "km"}
    p = nc(tmp_path / "km.nc", a, xs / 1000.0, ys[::-1] / 1000.0, xattrs=km, yattrs=kmy)
    bed, how = terrain.bed_from_raster(g, p)
    assert how.startswith("mean of 2 x 2") and np.abs(bed - want).max() < 1e-9
    p = nc(tmp_path / "fur.nc", a, xs, ys[::-1],
           xattrs={"axis": "X", "units": "furlong"}, yattrs={"axis": "Y", "units": "m"})
    with pytest.raises(PrepError, match="'furlong', not a length"):
        terrain.bed_from_raster(g, p)


def test_dimensions_of_one_value_are_dropped_and_others_stop(tmp_path):
    g, a, xs, ys, tif = plane_case(tmp_path)
    want, _ = terrain.bed_from_raster(g, tif)
    bed, how = terrain.bed_from_raster(g, nc(tmp_path / "t.nc", a, xs, ys[::-1],
                                             extra={"time": 1}))
    assert (bed == want).all() and how.endswith("dimensions of one value dropped: time")
    p = tmp_path / "t3.nc"
    nc(p, a, xs, ys[::-1])
    with netCDF4.Dataset(p, "a") as ds:
        ds.createDimension("time", 3)
        v = ds.createVariable("zt", "f8", ("time", "y", "x"))
        v.grid_mapping = "crs"
    with pytest.raises(PrepError, match="3 dimensions of more than one value"):
        terrain.bed_from_raster(g, p, var="zt")


# ---------------------------------------------------------------- the variable and its axes

def test_variable_is_chosen_or_named(tmp_path):
    g, a, xs, ys, tif = plane_case(tmp_path)
    p = nc(tmp_path / "two.nc", a, xs, ys[::-1])
    with netCDF4.Dataset(p, "a") as ds:
        w = ds.createVariable("other", "f8", ("y", "x"))
        w.grid_mapping = "crs"
        w[:] = 0.0
    with pytest.raises(PrepError, match="2 variables could be the raster.*other, z.*--bed-var"):
        terrain.bed_from_raster(g, p)
    want, _ = terrain.bed_from_raster(g, tif)
    assert (terrain.bed_from_raster(g, p, var="z")[0] == want).all()
    assert (terrain.bed_from_raster(g, p, var="other")[0] == 0.0).all()
    with pytest.raises(PrepError, match="no variable 'zz'"):
        terrain.bed_from_raster(g, p, var="zz")
    with pytest.raises(PrepError, match="--bed-var is for a NetCDF file"):
        terrain.bed_from_raster(g, tif, var="z")


def test_axes_spacing_and_coordinate_system_checks(tmp_path):
    g, a, xs, ys, tif = plane_case(tmp_path)
    with pytest.raises(PrepError, match="cannot tell x from y"):
        terrain.bed_from_raster(g, _rename(tmp_path, a, xs, ys))
    bad = xs.copy()
    bad[3] += 0.01
    with pytest.raises(PrepError, match="'x' is not evenly spaced"):
        terrain.bed_from_raster(g, nc(tmp_path / "b.nc", a, bad, ys[::-1]))
    with pytest.raises(PrepError, match="no grid_mapping, so no coordinate system"):
        terrain.bed_from_raster(g, nc(tmp_path / "c.nc", a, xs, ys[::-1], grid_mapping=False))
    p = nc(tmp_path / "d.nc", a, xs, ys[::-1])
    with netCDF4.Dataset(p, "a") as ds:
        ds.variables["z"].grid_mapping = "nothing"
    with pytest.raises(PrepError, match="grid_mapping 'nothing' is not a variable"):
        terrain.bed_from_raster(g, p)
    p = nc(tmp_path / "e.nc", a, xs, ys[::-1])
    with netCDF4.Dataset(p, "a") as ds:
        ds.variables["crs"].delncattr("crs_wkt")
        ds.variables["crs"].grid_mapping_name = "no_such_projection"
    with pytest.raises(PrepError, match="grid_mapping 'crs' is not a coordinate system"):
        terrain.bed_from_raster(g, p)
    far = Grid(CRS, 5000.0, 5000.0, 4, 3, 2.0)
    with pytest.raises(PrepError, match="does not cover the grid"):
        terrain.bed_from_raster(far, nc(tmp_path / "f.nc", a, xs, ys[::-1]))
    one = nc(tmp_path / "g.nc", a[:, :1], xs[:1], ys[::-1])
    with pytest.raises(PrepError, match="1 dimensions of more than one value"):
        terrain.bed_from_raster(g, one, var="z")


def _rename(tmp_path, a, xs, ys):
    """Dimensions 'u', 'v' with coordinates that say nothing of their axis."""
    p = tmp_path / "uv.nc"
    with netCDF4.Dataset(p, "w") as ds:
        ds.createDimension("u", xs.size)
        ds.createDimension("v", ys.size)
        ds.createVariable("u", "f8", ("u",))[:] = xs
        ds.createVariable("v", "f8", ("v",))[:] = ys
        ds.createVariable("z", "f8", ("v", "u"))[:] = a
    return p


def test_degrees_with_and_without_grid_mapping_and_longitude_from_0_to_360(tmp_path):
    # a 0.001 degree field in longitude and latitude around (-74, 40.7)
    from pyproj import Transformer
    lon = centres(-74.01, 20, 0.001)
    lat = 40.71 - (np.arange(20) + 0.5) * 0.001
    lo, la = np.meshgrid(lon, lat)
    a = 3.0 + 100.0 * (lo + 74.0) - 50.0 * (la - 40.7)
    x0, y0 = Transformer.from_crs("EPSG:4326", CRS, always_xy=True).transform(-74.005, 40.700)
    g = Grid(CRS, round(x0), round(y0), 10, 10, 50.0)
    want, _ = terrain.bed_from_raster(
        g, geotiff(tmp_path / "ll.tif", a, -74.01, 40.71, 0.001, crs="EPSG:4326"))
    bed, how = terrain.bed_from_raster(g, nc(tmp_path / "ll.nc", a, lon, lat[::-1],
                                             crs="EPSG:4326"))
    assert np.abs(bed - want).max() < 1e-9
    bed, how = terrain.bed_from_raster(g, nc(tmp_path / "n.nc", a, lon, lat[::-1],
                                             crs="EPSG:4326", grid_mapping=False))
    assert np.abs(bed - want).max() < 1e-9
    assert "no grid_mapping, longitude and latitude taken on WGS 84" in how
    bed, _ = terrain.bed_from_raster(g, nc(tmp_path / "e.nc", a, lon + 360.0, lat[::-1],
                                           crs="EPSG:4326"))
    assert np.abs(bed - want).max() < 1e-9
    with pytest.raises(PrepError, match="is geographic but the coordinates are not in degrees"):
        terrain.bed_from_raster(g, nc(tmp_path / "m.nc", a, lon, lat[::-1], crs="EPSG:4326",
                                      xattrs={"axis": "X", "units": "m"},
                                      yattrs={"axis": "Y", "units": "m"}))


def test_rotated_pole_grid(tmp_path):
    # rotated-pole coordinates in degrees: the same as a GeoTIFF on that system
    from pyproj import CRS as P, Transformer
    rot = P.from_cf({"grid_mapping_name": "rotated_latitude_longitude",
                     "grid_north_pole_latitude": 39.25, "grid_north_pole_longitude": -162.0})
    rx = centres(-10.0, 40, 0.01)
    ry = 0.4 - (np.arange(40) + 0.5) * 0.01
    a = np.add.outer(-ry * 7.0, rx * 3.0) + 50.0
    cx, cy = Transformer.from_crs(rot, CRS, always_xy=True).transform(-9.8, 0.2)
    g = Grid(CRS, round(cx) - 300.0, round(cy) - 300.0, 6, 6, 100.0)
    want, _ = terrain.bed_from_raster(g, geotiff(tmp_path / "r.tif", a, -10.0, 0.4, 0.01,
                                                 crs=rot.to_wkt()))
    deg = {"standard_name": "grid_longitude", "units": "degrees"}
    degy = {"standard_name": "grid_latitude", "units": "degrees"}
    bed, _ = terrain.bed_from_raster(g, nc(tmp_path / "r.nc", a, rx, ry[::-1], crs=rot,
                                           xattrs=deg, yattrs=degy))
    assert np.abs(bed - want).max() < 1e-9


# ---------------------------------------------------------------- land cover

def test_classes_from_netcdf_equal_geotiff(tmp_path):
    # test_classes_centre_on_a_north_south_edge_goes_north and the mode case
    for g, cell in ((Grid(CRS, 0.0, 1.0, 2, 1, 2.0), 2.0), (Grid(CRS, 0.0, 0.0, 2, 1, 4.0), 1.0)):
        n = int(8 / cell)
        a = (np.arange(n * n).reshape(n, n) % 5 + 11).astype(np.int16)
        tif = geotiff(tmp_path / f"c{cell}.tif", a, 0.0, 8.0, cell)
        p = nc(tmp_path / f"c{cell}.nc", a, centres(0.0, n, cell),
               8.0 - (np.arange(n) + 0.5)[::-1] * cell, fill=-1)
        want, how_t = landcover.classes_on_grid(g, tif)
        got, how = landcover.classes_on_grid(g, p)
        assert (got == want).all()
        assert how.startswith(how_t + "; NetCDF variable 'z'")


def test_classes_from_netcdf_stop_on_fill_floats_and_packing(tmp_path):
    g = Grid(CRS, 0.0, 0.0, 2, 2, 2.0)
    a = np.full((4, 4), 21, np.uint8)
    a[0, 0] = 255
    xs, ys = centres(0.0, 4, 1.0), centres(0.0, 4, 1.0)
    with pytest.raises(PrepError, match="1 grid cells read no data"):
        landcover.classes_on_grid(g, nc(tmp_path / "f.nc", a, xs, ys, fill=255))
    with pytest.raises(PrepError, match="type float64, not classes"):
        landcover.classes_on_grid(g, nc(tmp_path / "d.nc", a.astype(float), xs, ys))
    with pytest.raises(PrepError, match="scale_factor; classes are whole numbers"):
        landcover.classes_on_grid(g, nc(tmp_path / "s.nc", a, xs, ys,
                                        attrs={"scale_factor": 2}))
    a[0, 0] = 21
    got, _ = landcover.classes_on_grid(g, nc(tmp_path / "ok.nc", a, xs, ys, fill=255))
    assert (got == 21).all()


# ---------------------------------------------------------------- the command

def test_cli_with_netcdf_bed_and_land_cover(tmp_path):
    g, a, xs, ys, tif = plane_case(tmp_path)
    bed = nc(tmp_path / "bed.nc", a, xs, ys[::-1], var="elevation")
    cls = nc(tmp_path / "lc.nc", (np.arange(a.size).reshape(a.shape) % 3 + 1).astype(np.int8),
             xs, ys[::-1], var="class", fill=-1)
    table = tmp_path / "n.csv"
    table.write_text("class,manning\n1,0.03\n2,0.04\n3,0.05\n")
    base = ["--crs", CRS, "--lower", "103", "203", "--cells", "4", "3", "--cell", "2"]
    out = prepare_rasters.run(prepare_rasters.parse(
        base + ["--out", str(tmp_path / "o"), "--bed", str(bed), "--bed-var", "elevation",
                "--landcover", str(cls), "--landcover-var", "class",
                "--manning-table", str(table)]))
    _, b = read_asc(out / "bed.asc")
    want, _ = terrain.bed_from_raster(g, tif)
    assert np.abs(b - want).max() <= 5e-5   # written with 4 decimals
    report = (out / "rasters.txt").read_text()
    assert "bed_method mean of 2 x 2 raster cells; NetCDF variable 'elevation'" in report
    assert "landcover_method class of the largest area; NetCDF variable 'class'" in report
    assert (out / "manning.asc").is_file()


@pytest.mark.parametrize("extra,msg", [
    (["--bed-var", "z"], "--bed-var needs --bed"),
    (["--landcover-var", "z", "--bed", "x.nc"], "--landcover-var needs --landcover"),
    (["--bed", "3dep", "--data", "d", "--bed-var", "z"], "--bed-var is for a NetCDF FILE"),
    (["--landcover", "nlcd", "--data", "d", "--landcover-var", "z"],
     "--landcover-var is for a NetCDF FILE"),
    (["--bed", "x.nc", "--bed-var", " "], "--bed-var must not be empty"),
])
def test_cli_checks_of_the_variable_options(tmp_path, extra, msg):
    base = ["--crs", CRS, "--lower", "0", "0", "--cells", "2", "2", "--cell", "1",
            "--out", str(tmp_path / "o")]
    with pytest.raises(PrepError, match=msg):
        prepare_rasters.run(prepare_rasters.parse(base + extra))


# ---------------------------------------------------------------- after review

def _drop_wkt(p, **cf):
    with netCDF4.Dataset(p, "a") as ds:
        gm = ds.variables["crs"]
        for k in ("crs_wkt", "spatial_ref"):
            if k in gm.ncattrs():
                gm.delncattr(k)
        gm.setncatts(cf)
    return p


def test_false_easting_in_km_and_in_feet_without_crs_wkt(tmp_path):
    # CF gives false_easting in the units of the coordinates; pyproj builds metres
    g, a, xs, ys, tif = plane_case(tmp_path)
    want, _ = terrain.bed_from_raster(g, tif)
    km = {"standard_name": "projection_x_coordinate", "units": "km"}
    kmy = {"standard_name": "projection_y_coordinate", "units": "km"}
    p = nc(tmp_path / "km.nc", a, xs / 1000.0, ys[::-1] / 1000.0, xattrs=km, yattrs=kmy)
    _drop_wkt(p, false_easting=500.0)        # UTM 18N: 500 km
    bed, how = terrain.bed_from_raster(g, p)
    assert how.startswith("mean of 2 x 2") and np.abs(bed - want).max() < 1e-9
    # New York Long Island in US feet, false easting 984250 ft, no crs_wkt
    from pyproj import Transformer
    gf = Grid(CRS, 585400.0, 4502900.0, 3, 2, 10.0)
    t = Transformer.from_crs(CRS, "EPSG:2263", always_xy=True)
    x0, y0 = t.transform(585300.0, 4502800.0)
    fx, fy = centres(x0 - 50.0, 200, 5.0), (y0 + 1000.0) - (np.arange(200) + 0.5) * 5.0
    X, Y = np.meshgrid(fx, fy)
    f = 3.0 + 1e-4 * (X - x0) - 2e-4 * (Y - y0)
    ref, _ = terrain.bed_from_raster(gf, geotiff(tmp_path / "ft.tif", f, x0 - 50.0,
                                                 y0 + 1000.0, 5.0, crs="EPSG:2263"), 1.0)
    ftx = {"standard_name": "projection_x_coordinate", "units": "US_survey_foot"}
    fty = {"standard_name": "projection_y_coordinate", "units": "US_survey_foot"}
    p = nc(tmp_path / "ft.nc", f, fx, fy[::-1], crs="EPSG:2263", xattrs=ftx, yattrs=fty,
           attrs={"units": "m"})
    _drop_wkt(p)
    bed, _ = terrain.bed_from_raster(gf, p)
    assert np.abs(bed - ref).max() < 1e-6


def test_float32_coordinates_too_coarse_or_with_a_gap_stop(tmp_path):
    g = Grid(CRS, 500003.0, 4500003.0, 4, 3, 2.0)
    xs, ys = centres(500000.0, 14, 1.0), centres(4500000.0, 12, 1.0)
    x, y = np.meshgrid(xs, ys[::-1])
    a = plane(x - 500000.0, y - 4500000.0)
    p = nc(tmp_path / "f.nc", a, xs, ys, xdtype="f4")
    with pytest.raises(PrepError, match="'x' is stored as float32.*write the coordinates "
                                        "as float64"):
        terrain.bed_from_raster(g, p)
    # small float32 values with one row missing: refused
    g = Grid(CRS, 103.0, 203.0, 4, 3, 2.0)
    xs = centres(100.0, 14, 1.0)
    gap = np.delete(xs, 9)
    p = nc(tmp_path / "gap.nc", np.zeros((12, 13)), gap, 212.0 - (np.arange(12) + 0.5),
           xdtype="f4")
    with pytest.raises(PrepError, match="'x' is not evenly spaced"):
        terrain.bed_from_raster(g, p)


def test_origin_is_fitted_to_all_centres(tmp_path):
    # float32 centres of 1.1 m from 6000.17 m: the first is 2.1e-4 m off, the
    # fit to all 40 is 0.7e-4 m off (worked out in float32 by hand)
    xs = 6000.17 + (np.arange(40) + 0.5) * 1.1
    ys = centres(0.0, 10, 1.0)
    p = nc(tmp_path / "o.nc", np.zeros((10, 40)), xs, ys, xdtype="f4")
    g = Grid(CRS, 6010.0, 2.0, 4, 3, 2.0)
    _, _, t, _, _ = netcdf._read(p, None, g, "bed", "--bed-var", False)
    i0 = round((t.c + t.a / 2 - xs[0]) / 1.1)
    assert abs(t.c - (6000.17 + i0 * 1.1)) < 1e-4
    assert abs(t.a - 1.1) < 1e-6


def test_more_coordinate_checks(tmp_path):
    g, a, xs, ys, tif = plane_case(tmp_path)
    p = nc(tmp_path / "mix.nc", a, xs / 1000.0, ys[::-1],
           xattrs={"standard_name": "projection_x_coordinate", "units": "km"})
    with pytest.raises(PrepError, match="'x' and 'y' are in different units"):
        terrain.bed_from_raster(g, p)
    p = nc(tmp_path / "deg.nc", a, xs, ys[::-1], grid_mapping=False,
           xattrs={"units": "degrees"}, yattrs={"units": "degrees"})
    with pytest.raises(PrepError, match="not marked as longitude and latitude"):
        terrain.bed_from_raster(g, p)
    p = nc(tmp_path / "half.nc", a, xs, ys[::-1], grid_mapping=False,
           xattrs={"standard_name": "longitude", "units": "degrees_east"})
    with pytest.raises(PrepError, match="'x' in 'degrees_east', not a length"):
        terrain.bed_from_raster(g, p)
    p = nc(tmp_path / "gm.nc", a, xs, ys[::-1], crs="EPSG:4326",
           xattrs={"standard_name": "longitude", "units": "m"},
           yattrs={"standard_name": "latitude", "units": "degrees_north"})
    with pytest.raises(PrepError, match="coordinate 'x' in 'm', not degrees"):
        terrain.bed_from_raster(g, p)


def test_bounds_and_auxiliary_coordinates_are_not_the_raster(tmp_path):
    g, a, xs, ys, tif = plane_case(tmp_path)
    want, _ = terrain.bed_from_raster(g, tif)
    p = nc(tmp_path / "b.nc", a, xs, ys[::-1])
    with netCDF4.Dataset(p, "a") as ds:
        ds.createDimension("nv", 2)
        ds.variables["x"].bounds = "x_bnds"
        ds.createVariable("x_bnds", "f8", ("x", "nv"))[:] = np.stack([xs - 0.5, xs + 0.5], 1)
        ds.createVariable("lat", "f8", ("y", "x"))[:] = 0.0
        ds.createVariable("lon", "f8", ("y", "x"))[:] = 0.0
        ds.variables["z"].coordinates = "lat lon"
    bed, how = terrain.bed_from_raster(g, p)
    assert (bed == want).all() and "variable 'z'" in how


def test_empty_dimension_seam_and_missing_netcdf4(tmp_path, monkeypatch):
    g, a, xs, ys, tif = plane_case(tmp_path)
    p = nc(tmp_path / "e.nc", a, xs, ys[::-1])
    with netCDF4.Dataset(p, "a") as ds:
        ds.createDimension("time", None)
        v = ds.createVariable("zt", "f8", ("time", "y", "x"))
        v.grid_mapping = "crs"
    with pytest.raises(PrepError, match="dimensions with no value \\(time\\)"):
        terrain.bed_from_raster(g, p, var="zt")
    # a 0-360 file and a grid across 0 degrees; a grid across 180 degrees
    from pyproj import Transformer
    lon, lat = centres(0.0, 360, 1.0), centres(-10.0, 20, 1.0)
    p = nc(tmp_path / "w.nc", np.zeros((20, 360)), lon, lat, crs="EPSG:4326")
    for zone, lon0 in ((31, 0.0), (60, 180.0)):
        crs = f"EPSG:{32600 + zone}"
        x0, y0 = Transformer.from_crs("EPSG:4326", crs, always_xy=True).transform(lon0, 0.0)
        gs = Grid(crs, x0 - 5000.0, y0, 10, 10, 1000.0)
        with pytest.raises(PrepError, match="seam|180 degree meridian"):
            terrain.bed_from_raster(gs, p)
    monkeypatch.setitem(sys.modules, "netCDF4", None)
    with pytest.raises(PrepError, match="needs the Python package netCDF4"):
        terrain.bed_from_raster(g, nc(tmp_path / "n.nc", a, xs, ys[::-1]))


def test_classes_beyond_32_bit_stop(tmp_path):
    g = Grid(CRS, 0.0, 0.0, 2, 2, 2.0)
    a = np.full((4, 4), 3_000_000_000, np.uint32)
    with pytest.raises(PrepError, match="classes outside the 32-bit integers"):
        landcover.classes_on_grid(g, nc(tmp_path / "u.nc", a, centres(0.0, 4, 1.0),
                                        centres(0.0, 4, 1.0)))
