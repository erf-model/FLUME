"""Tests of tools/prepare_moisture.py and tools/flume_prep/moisture.py.

The NWM land files here are synthetic but have the layout of the real ones
(checked on nwm.t12z.analysis_assim.land.tm00.conus.nc of 2025-02-13 and
the retrospective LDASOUT of 2013-09-12 00 UTC): the Lambert conformal
grid of 1 km on a sphere of 6370 km, x and y float32 values stored as
float64 (off the grid by up to 0.125 m), SOIL_M packed as int32 with
scale_factor 0.01 and _FillValue -999900, dimensions (time, y,
soil_layers_stag, x), time in minutes since 1970. The expected deficit
of every cell is worked out here from the file's GeoTransform, with
pyproj and floor(), not with the tool's reader. No network.
Run from the repository: python3 -m pytest tools/tests
"""
import datetime as dt
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

from flume_prep import moisture  # noqa: E402
from flume_prep.grid import Grid, PrepError, read_asc  # noqa: E402

import prepare_moisture  # noqa: E402

netCDF4 = pytest.importorskip("netCDF4")

# The NWM grid (crs:GeoTransform of the real files): west edge, cell, north edge.
GX0, GCELL, GY1, NWM_NX, NWM_NY = -2303999.17655, 1000.0, 1919999.66329, 4608, 3840
LCC = ("+proj=lcc +lat_1=30 +lat_2=60 +lat_0=40 +lon_0=-97 +x_0=0 +y_0=0 "
       "+a=6370000 +b=6370000 +units=m +no_defs")
WKT = ('PROJCS["Lambert_Conformal_Conic",GEOGCS["GCS_Sphere",DATUM["D_Sphere",'
       'SPHEROID["Sphere",6370000.0,0.0]],PRIMEM["Greenwich",0.0],'
       'UNIT["Degree",0.0174532925199433]],PROJECTION["Lambert_Conformal_Conic_2SP"],'
       'PARAMETER["false_easting",0.0],PARAMETER["false_northing",0.0],'
       'PARAMETER["central_meridian",-97.0],PARAMETER["standard_parallel_1",30.0],'
       'PARAMETER["standard_parallel_2",60.0],PARAMETER["latitude_of_origin",40.0],'
       'UNIT["Meter",1.0]]')
FILL = -999900
# A window of the NWM grid near Boulder, Colorado: columns I0.. and rows J0..
# counted from the south, as the files store them.
I0, J0, NI, NJ = 1611, 1950, 12, 10
VALID = dt.datetime(2013, 9, 12, 0, tzinfo=dt.timezone.utc)


def centre_x(i):
    return GX0 + (i + 0.5) * GCELL


def centre_y(j):            # j counted from the south
    return GY1 - (NWM_NY - 1 - j + 0.5) * GCELL


def nwm_file(path, packed, time=VALID, units="m3 m-3", layers=4, nt=1, i0=I0):
    """An NWM land file of the window from column i0, SOIL_M packed[j, k, i] (j from the
    south)."""
    with netCDF4.Dataset(path, "w") as ds:
        ds.TITLE = "OUTPUT FROM NWM v3.1"
        ds.NWM_version_number = "v3.1"
        ds.createDimension("time", None)
        ds.createDimension("x", NI)
        ds.createDimension("y", NJ)
        ds.createDimension("soil_layers_stag", layers)
        t = ds.createVariable("time", "i4", ("time",))
        t.units = "minutes since 1970-01-01 00:00:00 UTC"
        epoch = dt.datetime(1970, 1, 1, tzinfo=dt.timezone.utc)
        t[:] = [int((time - epoch).total_seconds() // 60) + 60 * n for n in range(nt)]
        x = ds.createVariable("x", "f8", ("x",))
        x.setncatts({"standard_name": "projection_x_coordinate", "units": "m",
                     "resolution": np.float32(1000.0)})
        x[:] = np.float32([centre_x(i0 + i) for i in range(NI)]).astype(np.float64)
        y = ds.createVariable("y", "f8", ("y",))
        y.setncatts({"standard_name": "projection_y_coordinate", "units": "m"})
        y[:] = np.float32([centre_y(J0 + j) for j in range(NJ)]).astype(np.float64)
        c = ds.createVariable("crs", "S1")
        c.setncatts({"grid_mapping_name": "lambert_conformal_conic",
                     "standard_parallel": [30.0, 60.0],
                     "longitude_of_central_meridian": -97.0,
                     "latitude_of_projection_origin": 40.0, "false_easting": 0.0,
                     "false_northing": 0.0, "earth_radius": 6370000.0,
                     "semi_major_axis": 6370000.0, "inverse_flattening": 0.0,
                     "spatial_ref": WKT,
                     "GeoTransform": f"{GX0} {GCELL} 0 {GY1} 0 -{GCELL}"})
        v = ds.createVariable("SOIL_M", "i4", ("time", "y", "soil_layers_stag", "x"),
                              fill_value=FILL)
        v.setncatts({"long_name": "volumetric soil moisture", "units": units,
                     "grid_mapping": "crs", "missing_value": FILL,
                     "scale_factor": np.float32(0.01), "add_offset": np.float32(0.0),
                     "valid_range": np.int32([0, 100])})
        v.set_auto_maskandscale(False)
        v[:] = np.broadcast_to(packed, (nt,) + packed.shape)
    return path


def window_values(seed=1):
    """Packed SOIL_M of the window: different in every cell and layer."""
    r = np.random.default_rng(seed)
    return r.integers(5, 45, size=(NJ, 4, NI)).astype(np.int32)


def expect(grid, packed, depth, crs):
    """Mean moisture at each cell centre, worked out from the GeoTransform."""
    from pyproj import Transformer
    w = []
    top = 0.0
    for dz in (0.1, 0.3, 0.6, 1.0):
        w.append(max(0.0, min(depth, top + dz) - top) / depth)
        top += dz
    xs = grid.x0 + (np.arange(grid.nx) + 0.5) * grid.cell
    ys = grid.y0 + (np.arange(grid.ny)[::-1] + 0.5) * grid.cell     # north row first
    X, Y = np.meshgrid(xs, ys)
    lx, ly = Transformer.from_crs(crs, LCC, always_xy=True).transform(X, Y)
    i = np.floor((lx - GX0) / GCELL).astype(int) - I0
    j = (NWM_NY - 1 - np.floor((GY1 - ly) / GCELL).astype(int)) - J0
    assert (i >= 0).all() and (i < NI).all() and (j >= 0).all() and (j < NJ).all()
    theta = sum(wk * packed[j, k, i] * np.float64(np.float32(0.01)) for k, wk in enumerate(w))
    return theta, len(set(zip(i.ravel(), j.ravel())))


def utm_grid():
    # 1.2 x 1.0 km of 40 m cells in UTM 13N inside the window
    return Grid("EPSG:26913", 470120.0, 4426030.0, 30, 25, 40.0)


def args(tmp, grid, **kw):
    a = ["--crs", grid.crs, "--lower", repr(grid.x0), repr(grid.y0),
         "--cells", str(grid.nx), str(grid.ny), "--cell", repr(grid.cell),
         "--out", str(tmp / "out")]
    for k, v in kw.items():
        opt = "--" + k.replace("_", "-")
        if v is True:
            a.append(opt)
        elif isinstance(v, (list, tuple)):
            a += [opt, *map(str, v)]
        else:
            a += [opt, str(v)]
    return prepare_moisture.parse(a)


def test_weights():
    assert moisture.weights(0.1) == (1.0, 0.0, 0.0, 0.0)
    assert moisture.weights(0.05) == (1.0, 0.0, 0.0, 0.0)
    assert moisture.weights(0.4) == pytest.approx((0.25, 0.75, 0.0, 0.0), abs=1e-15)
    assert moisture.weights(2.0) == pytest.approx((0.05, 0.15, 0.3, 0.5), abs=1e-15)
    assert sum(moisture.weights(0.73)) == pytest.approx(1.0, abs=1e-15)
    for bad in (0.0, -0.1, 2.0000001, float("nan"), float("inf")):
        with pytest.raises(PrepError, match="--depth"):
            moisture.weights(bad)


def test_urls_and_times():
    t = moisture.utc_time("2025-02-13T12:00Z")
    assert moisture.url_of("operational", t) == (
        "https://noaa-nwm-pds.s3.amazonaws.com/nwm.20250213/analysis_assim/"
        "nwm.t12z.analysis_assim.land.tm00.conus.nc")
    t = moisture.utc_time("2013-09-11T20:00-06:00")          # 02 UTC on the 12th: not on 3 h
    with pytest.raises(PrepError, match="every 3 hours"):
        moisture.url_of("retrospective", t)
    t = moisture.utc_time("2013-09-11T21:00-03:00")          # 00 UTC on the 12th
    assert moisture.url_of("retrospective", t) == (
        "https://noaa-nwm-retrospective-3-0-pds.s3.amazonaws.com/CONUS/netcdf/LDASOUT/"
        "2013/201309120000.LDASOUT_DOMAIN1")
    assert moisture.url_of("retrospective", moisture.utc_time("1979-02-01T00:00Z"))
    assert moisture.url_of("retrospective", moisture.utc_time("2023-02-01T00:00Z"))
    with pytest.raises(PrepError, match="1979-02-01 to 2023-02-01"):
        moisture.url_of("retrospective", moisture.utc_time("2023-02-01T03:00Z"))
    with pytest.raises(PrepError, match="1979-02-01 to 2023-02-01"):
        moisture.url_of("retrospective", moisture.utc_time("1979-01-31T21:00Z"))
    with pytest.raises(PrepError, match="starts on 2025-01-01"):
        moisture.url_of("operational", moisture.utc_time("2024-12-31T23:00Z"))
    with pytest.raises(PrepError, match="give the offset"):
        moisture.utc_time("2013-09-12T00:00")
    with pytest.raises(PrepError, match="whole hours"):
        moisture.utc_time("2013-09-12T00:30Z")
    with pytest.raises(PrepError, match="not an ISO 8601"):
        moisture.utc_time("yesterday")


@pytest.mark.parametrize("depth", [0.1, 0.25, 0.4, 2.0])
def test_deficit_on_utm_grid(tmp_path, depth):
    packed = window_values()
    src = nwm_file(tmp_path / "land.nc", packed)
    grid = utm_grid()
    prepare_moisture.run(args(tmp_path, grid, moisture=src, porosity=0.5, depth=depth),
                         log=lambda s: None)
    head, got = read_asc(tmp_path / "out" / "deficit.asc")
    theta, ncells = expect(grid, packed, depth, grid.crs)
    assert (head["ncols"], head["nrows"], head["cellsize"]) == (30, 25, 40.0)
    assert np.abs(got - (0.5 - theta)).max() <= 5e-7          # written with %.6f
    assert ncells > 1
    rep = (tmp_path / "out" / "moisture.txt").read_text()
    assert "moisture_valid_time 2013-09-12T00:00Z\n" in rep
    assert f"nwm_cells {ncells}\n" in rep
    assert f"depth {depth!r}\n" in rep
    deck = (tmp_path / "out" / "moisture.inputs").read_text()
    assert (f'flume.infiltration.green_ampt.deficit_file = "{tmp_path / "out" / "deficit.asc"}"'
            in deck)


def test_grid_on_nwm_cells(tmp_path):
    """On the NWM's own projection each 1 km cell holds 4 x 4 grid cells of 250 m."""
    packed = window_values(seed=7)
    src = nwm_file(tmp_path / "land.nc", packed)
    i0, j0 = I0 + 3, J0 + 2
    grid = Grid(LCC, GX0 + i0 * GCELL, centre_y(j0) - 0.5 * GCELL, 16, 12, 250.0)
    prepare_moisture.run(args(tmp_path, grid, moisture=src, porosity=0.45),
                         log=lambda s: None)
    _, got = read_asc(tmp_path / "out" / "deficit.asc")
    want = np.empty((12, 16))
    for r in range(12):                      # north row first
        for c in range(16):
            j = j0 + (11 - r) // 4 - J0
            i = i0 + c // 4 - I0
            want[r, c] = 0.45 - packed[j, 0, i] * np.float64(np.float32(0.01))
    assert np.abs(got - want).max() <= 5e-7


def test_float32_coordinates(tmp_path):
    """x across |x| = 2^21 m, where the float32 step halves: the stored centres
    are off a regular grid by different amounts (0.125 m apart), as in the real
    files (up to 0.125 m), and must still be read, on the right cells."""
    i0 = 200
    xs = np.float32([centre_x(i0 + i) for i in range(NI)]).astype(np.float64)
    off = xs - np.array([centre_x(i0 + i) for i in range(NI)])
    assert xs.min() < -2.0 ** 21 < xs.max() and np.ptp(off) > 0.1
    packed = window_values(seed=3)
    src = nwm_file(tmp_path / "land.nc", packed, i0=i0)
    grid = Grid(LCC, GX0 + (i0 + 2) * GCELL, centre_y(J0 + 1) - 0.5 * GCELL, 8, 4, 500.0)
    prepare_moisture.run(args(tmp_path, grid, moisture=src, porosity=0.5),
                         log=lambda s: None)
    _, got = read_asc(tmp_path / "out" / "deficit.asc")
    want = np.empty((4, 8))
    for r in range(4):
        for c in range(8):
            want[r, c] = 0.5 - packed[1 + (3 - r) // 2, 0, 2 + c // 2] * np.float64(np.float32(0.01))
    assert np.abs(got - want).max() <= 5e-7


def test_uniform_moisture_gives_uniform_deficit(tmp_path):
    packed = np.full((NJ, 4, NI), 30, np.int32)
    packed[:, 1:, :] = 10                          # other layers, not read at depth 0.1
    src = nwm_file(tmp_path / "land.nc", packed)
    prepare_moisture.run(args(tmp_path, utm_grid(), moisture=src, porosity=0.463),
                         log=lambda s: None)
    text = (tmp_path / "out" / "deficit.asc").read_text().split("\n")[5:]
    assert {v for ln in text for v in ln.split()} == {"0.163000"}


def test_porosity_file_and_table(tmp_path):
    packed = np.full((NJ, 4, NI), 20, np.int32)
    src = nwm_file(tmp_path / "land.nc", packed)
    grid = utm_grid()
    phi = np.linspace(0.3, 0.5, grid.nx * grid.ny).reshape(grid.shape)
    from flume_prep.grid import write_asc
    write_asc(tmp_path / "phi.asc", phi, grid, "%.6f")
    prepare_moisture.run(args(tmp_path, grid, moisture=src, porosity_file=tmp_path / "phi.asc"),
                         log=lambda s: None)
    _, got = read_asc(tmp_path / "out" / "deficit.asc")
    assert np.abs(got - (np.round(phi, 6) - 0.2)).max() <= 5e-7
    # a table over the soil.asc and soil_keys.txt of prepare_rasters.py
    soil = tmp_path / "rasters"
    soil.mkdir()
    ids = np.zeros(grid.shape, int)
    ids[:, 15:] = 1
    write_asc(soil / "soil.asc", ids, grid, "%d")
    (soil / "soil_keys.txt").write_text("# value in soil.asc, then the soil key\n"
                                        "0 sandy loam\n1 silt loam\n")
    (tmp_path / "phi.csv").write_text("key,porosity\nsandy loam,0.453\nsilt loam,0.501\n")
    prepare_moisture.run(args(tmp_path, grid, moisture=src, porosity_table=tmp_path / "phi.csv",
                              soil=soil), log=lambda s: None)
    _, got = read_asc(tmp_path / "out" / "deficit.asc")
    want = np.where(ids == 1, 0.501, 0.453) - 0.2
    assert np.abs(got - want).max() <= 5e-7
    (tmp_path / "phi.csv").write_text("key,porosity\nsandy loam,0.453\n")
    with pytest.raises(PrepError, match="no row for 'silt loam'"):
        prepare_moisture.run(args(tmp_path, grid, moisture=src,
                                  porosity_table=tmp_path / "phi.csv", soil=soil),
                             log=lambda s: None)
    # a porosity grid on another grid
    other = Grid(grid.crs, grid.x0 + 40.0, grid.y0, grid.nx, grid.ny, grid.cell)
    write_asc(tmp_path / "phi2.asc", phi, other, "%.6f")
    with pytest.raises(PrepError, match="not on the run's grid"):
        prepare_moisture.run(args(tmp_path, grid, moisture=src,
                                  porosity_file=tmp_path / "phi2.asc"), log=lambda s: None)


def test_wetter_than_porosity(tmp_path):
    packed = np.full((NJ, 4, NI), 30, np.int32)
    packed[4, 0, 5] = 48                         # one NWM cell wetter than 0.45
    src = nwm_file(tmp_path / "land.nc", packed)
    grid = utm_grid()
    theta, _ = expect(grid, packed, 0.1, grid.crs)
    n = int((theta > 0.45).sum())
    assert n > 0
    with pytest.raises(PrepError, match=f"{n} cells hold more NWM moisture than their "
                                        r"porosity \(by up to 0.03\)"):
        prepare_moisture.run(args(tmp_path, grid, moisture=src, porosity=0.45),
                             log=lambda s: None)
    assert not (tmp_path / "out" / "deficit.asc").exists()
    prepare_moisture.run(args(tmp_path, grid, moisture=src, porosity=0.45,
                              wet_as_saturated=True), log=lambda s: None)
    _, got = read_asc(tmp_path / "out" / "deficit.asc")
    assert int((got == 0.0).sum()) == n and got.min() == 0.0
    rep = (tmp_path / "out" / "moisture.txt").read_text()
    assert f"cells_wetter_than_porosity {n} (started saturated, --wet-as-saturated)\n" in rep


def test_aborts_on_the_file(tmp_path):
    grid = utm_grid()
    packed = window_values()
    packed[4, 2, 4] = FILL                       # no data in layer 3 only, under the grid
    src = nwm_file(tmp_path / "land.nc", packed)
    # layer 3 is below 0.4 m: not read, so its no-data does not matter
    prepare_moisture.run(args(tmp_path, grid, moisture=src, porosity=0.5, depth=0.4),
                         log=lambda s: None)
    with pytest.raises(PrepError, match="grid cells are on no-data of SOIL_M layer 3"):
        prepare_moisture.run(args(tmp_path, grid, moisture=src, porosity=0.5, depth=0.41),
                             log=lambda s: None)
    src = nwm_file(tmp_path / "units.nc", window_values(), units="kg m-2")
    with pytest.raises(PrepError, match="'kg m-2', not 'm3 m-3'"):
        prepare_moisture.run(args(tmp_path, grid, moisture=src, porosity=0.5),
                             log=lambda s: None)
    src = nwm_file(tmp_path / "layers.nc", window_values()[:, :3, :], layers=3)
    with pytest.raises(PrepError, match="no dimension soil_layers_stag of 4 layers"):
        prepare_moisture.run(args(tmp_path, grid, moisture=src, porosity=0.5),
                             log=lambda s: None)
    src = nwm_file(tmp_path / "times.nc", window_values(), nt=2)
    with pytest.raises(PrepError, match="one time is taken"):
        prepare_moisture.run(args(tmp_path, grid, moisture=src, porosity=0.5),
                             log=lambda s: None)
    far = Grid("EPSG:26913", 520000.0, 4426030.0, 10, 10, 40.0)   # east of the window
    src = nwm_file(tmp_path / "land2.nc", window_values())
    with pytest.raises(PrepError, match="does not cover the grid|outside the file"):
        prepare_moisture.run(args(tmp_path, far, moisture=src, porosity=0.5),
                             log=lambda s: None)


def test_aborts_on_options(tmp_path):
    grid = utm_grid()
    src = nwm_file(tmp_path / "land.nc", window_values())
    cases = [
        (dict(porosity=0.5), "give --moisture FILE, or --download"),
        (dict(moisture=src, porosity=0.0), "--porosity 0.0: must be above 0"),
        (dict(moisture=src, porosity=1.01), "--porosity 1.01: must be above 0"),
        (dict(moisture=src), "give one of --porosity, --porosity-file and --porosity-table"),
        (dict(moisture=src, porosity=0.5, porosity_file=src),
         "give one of --porosity, --porosity-file and --porosity-table"),
        (dict(moisture=src, porosity_table=src), "--porosity-table and --soil go together"),
        (dict(moisture=src, porosity=0.5, depth=0.0), "--depth 0.0"),
        (dict(moisture=src, porosity=0.5, depth=2.5), "--depth 2.5"),
        (dict(moisture=src, porosity=0.5, time="2013-09-12T00:00Z"), "--time is for --download"),
        (dict(moisture=src, porosity=0.5, download=True), "--moisture and --download"),
        (dict(download=True, porosity=0.5, data=tmp_path), "--download needs --source"),
        (dict(moisture=tmp_path / "none.nc", porosity=0.5), "no such file"),
    ]
    for kw, msg in cases:
        with pytest.raises(PrepError, match=msg.replace("(", r"\(").replace(".", r"\.")):
            prepare_moisture.run(args(tmp_path, grid, **kw), log=lambda s: None)
    assert not (tmp_path / "out").exists()


def test_download_reuses_and_checks_the_time(tmp_path):
    """A file already in --data is reused, after its valid time is checked."""
    data = tmp_path / "data"
    data.mkdir()
    grid = utm_grid()
    when = moisture.utc_time("2013-09-12T00:00Z")
    nwm_file(data / moisture.file_name("retrospective", when), window_values())
    out = prepare_moisture.run(args(tmp_path, grid, download=True, data=data,
                                    source="retrospective", time="2013-09-12T00:00Z",
                                    porosity=0.5), log=lambda s: pytest.fail(s))
    rep = (out / "moisture.txt").read_text()
    assert ("moisture_url https://noaa-nwm-retrospective-3-0-pds.s3.amazonaws.com/CONUS/"
            "netcdf/LDASOUT/2013/201309120000.LDASOUT_DOMAIN1\n") in rep
    # a file of another time under the name of this one
    when = moisture.utc_time("2013-09-12T03:00Z")
    nwm_file(data / moisture.file_name("retrospective", when), window_values())
    with pytest.raises(PrepError, match="valid at 2013-09-12T00:00Z, not 2013-09-12T03:00Z"):
        prepare_moisture.run(args(tmp_path, grid, download=True, data=data,
                                  source="retrospective", time="2013-09-12T03:00Z",
                                  porosity=0.5), log=lambda s: pytest.fail(s))


def test_failure_leaves_out_unchanged(tmp_path, monkeypatch):
    grid = utm_grid()
    src = nwm_file(tmp_path / "land.nc", window_values())
    prepare_moisture.run(args(tmp_path, grid, moisture=src, porosity=0.5), log=lambda s: None)
    before = {p.name: p.read_bytes() for p in (tmp_path / "out").iterdir()}

    def boom(*a, **k):
        raise OSError("disk full")
    monkeypatch.setattr(prepare_moisture, "write_asc", boom)
    with pytest.raises(OSError):
        prepare_moisture.run(args(tmp_path, grid, moisture=src, porosity=0.4),
                             log=lambda s: None)
    after = {p.name: p.read_bytes() for p in (tmp_path / "out").iterdir()}
    assert after == before


def test_moisture_outside_0_to_1(tmp_path):
    """A file that lost its scale_factor or _FillValue stops, even with --wet-as-saturated."""
    grid = utm_grid()
    src = nwm_file(tmp_path / "land.nc", window_values())
    with netCDF4.Dataset(src, "a") as ds:
        ds.variables["SOIL_M"].delncattr("scale_factor")    # raw 5 to 44
    for wet in ({}, {"wet_as_saturated": True}):
        with pytest.raises(PrepError, match="SOIL_M layer 1 holds .* outside 0 to 1"):
            prepare_moisture.run(args(tmp_path, grid, moisture=src, porosity=0.5, **wet),
                                 log=lambda s: None)
    # float moisture with -9999 and no _FillValue
    with netCDF4.Dataset(tmp_path / "f.nc", "w") as ds, netCDF4.Dataset(src) as old:
        for n, d in old.dimensions.items():
            ds.createDimension(n, None if d.isunlimited() else len(d))
        for n, v in old.variables.items():
            v.set_auto_maskandscale(False)
            if n == "SOIL_M":
                w = ds.createVariable(n, "f4", v.dimensions)
                w.setncatts({"units": "m3 m-3", "grid_mapping": "crs"})
                vals = np.full(v.shape, 0.2, np.float32)
                vals[0, 4, 0, 5] = -9999.0
                w[:] = vals
            else:
                w = ds.createVariable(n, v.dtype, v.dimensions)
                w.setncatts({a: v.getncattr(a) for a in v.ncattrs()})
                if v.shape:
                    w[:] = v[:]
    with pytest.raises(PrepError, match="SOIL_M layer 1 holds -9999 under"):
        prepare_moisture.run(args(tmp_path, grid, moisture=tmp_path / "f.nc", porosity=0.5),
                             log=lambda s: None)


def test_nothing_downloaded_before_the_checks(tmp_path, monkeypatch):
    """Porosity mistakes, a grid outside CONUS and a future time stop before a download."""
    def no(*a, **k):
        pytest.fail("downloaded")
    monkeypatch.setattr(moisture, "download", no)
    grid = utm_grid()
    dl = dict(download=True, data=tmp_path / "data", source="retrospective",
              time="2013-09-12T00:00Z")
    (tmp_path / "bad.csv").write_text("key,porosity\nsandy loam,0.453\nclay,5.0\n")
    soil = tmp_path / "rasters"
    soil.mkdir()
    from flume_prep.grid import write_asc
    write_asc(soil / "soil.asc", np.zeros(grid.shape, int), grid, "%d")
    (soil / "soil_keys.txt").write_text("0 sandy loam\n")
    far = Grid("EPSG:32633", 400000.0, 5000000.0, 10, 10, 40.0)     # Europe
    cases = [
        (grid, dict(), "give one of --porosity"),
        (grid, dict(porosity_file=tmp_path / "none.asc"), "--porosity-file"),
        (grid, dict(porosity_table=tmp_path / "bad.csv", soil=soil),
         "porosity 5 of 'clay' is not above 0 and at most 1"),
        (far, dict(porosity=0.5), "not inside the NWM CONUS land grid"),
    ]
    for g, kw, msg in cases:
        with pytest.raises(PrepError, match=msg):
            prepare_moisture.run(args(tmp_path, g, **dl, **kw), log=lambda s: None)
    later = dt.datetime.now(dt.timezone.utc) + dt.timedelta(days=2)
    with pytest.raises(PrepError, match="in the future"):
        moisture.url_of("operational", later.replace(minute=0, second=0, microsecond=0))
    # the grid at the edge of CONUS: a corner just outside the NWM grid
    edge = Grid(LCC, GX0 - 20.0, GY1 - 1000.0, 4, 4, 10.0)
    with pytest.raises(PrepError, match="not inside the NWM CONUS land grid"):
        moisture.check_coverage(edge)
    moisture.check_coverage(Grid(LCC, GX0 + 20.0, GY1 - 1000.0, 4, 4, 10.0))


def test_short_download_is_not_kept(tmp_path):
    """A server that closes early: http.client returns b'' without an error."""
    import http.server
    import threading

    class Short(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            self.send_response(200)
            self.send_header("Content-Length", "100000")
            self.end_headers()
            self.wfile.write(b"x" * 5000)
            self.wfile.flush()
            self.close_connection = True

        def log_message(self, *a):
            pass

    srv = http.server.HTTPServer(("127.0.0.1", 0), Short)
    th = threading.Thread(target=srv.handle_request, daemon=True)
    th.start()
    path = tmp_path / "f.nc"
    try:
        with pytest.raises(PrepError, match="stopped after 5000 of 100000 bytes|failed"):
            moisture.download(f"http://127.0.0.1:{srv.server_port}/f.nc", path,
                              log=lambda s: None)
    finally:
        th.join(10)
        srv.server_close()
    assert not path.exists() and list(tmp_path.iterdir()) == []
