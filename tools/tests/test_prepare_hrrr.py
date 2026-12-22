"""Tests of the HRRR rain of tools/prepare_rain.py (--hrrr) and tools/flume_prep/hrrr.py.

No network. Each HRRR message is written here by GDAL with the product
definition of the real files (template 4.8, APCP, an accumulation over one
interval, reference time the cycle), on HRRR's Lambert conformal grid on a
sphere of 6371229 m with cells of 3 km, a window of the CONUS grid. The
.idx files and byte ranges of the bucket are played by a stand-in for the
download. Volumes are checked against HRRR cells drawn as polygons in the
run's system and cut by the rain grid with shapely, not with the tool's
weights.
Run from the repository: python3 -m pytest tools/tests
"""
import datetime as dt
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

pytest.importorskip("rasterio")
pytest.importorskip("shapely")

from flume_prep import hrrr, scenarios  # noqa: E402
from flume_prep.grid import PrepError, read_asc  # noqa: E402

import prepare_rain  # noqa: E402

LCC = ("+proj=lcc +lat_0=38.5 +lon_0=-97.5 +lat_1=38.5 +lat_2=38.5 +x_0=0 +y_0=0 "
       "+R=6371229 +units=m +no_defs")
GX0, GY1 = -2699020.142, 1588193.847          # HRRR CONUS grid, north-west corner
C0, R0, NC, NR = 268, 615, 7, 6               # a window of it over Altadena, CA
CYCLE = dt.datetime(2025, 2, 13, 12, tzinfo=dt.timezone.utc)
UTM = "EPSG:26911"


def utc(*a):
    return dt.datetime(*a, tzinfo=dt.timezone.utc)


def message(path, a, cycle, m0, m1, element_ok=True, unit_minutes=None, c0=C0, r0=R0,
            cell=3000.0):
    """One HRRR-like APCP message of `a` (rows north first): the depth (mm) of
    minutes m0 to m1 of `cycle`."""
    import rasterio.shutil
    from affine import Affine
    from rasterio.io import MemoryFile
    unit = unit_minutes or (60 if m0 % 60 == 0 and m1 % 60 == 0 else 1)
    code = 1 if unit == 60 else 0
    t1 = cycle + dt.timedelta(minutes=m1)
    cat, num = (1, 8) if element_ok else (1, 29)           # APCP, or ASNOW
    vals = (f"{cat} {num} 2 0 83 0 0 {code} {m0 // unit} 1 0 0 255 0 0 {t1.year} {t1.month} "
            f"{t1.day} {t1.hour} {t1.minute} 0 1 0 1 2 {code} {(m1 - m0) // unit} 255 0")
    tr = Affine(cell, 0.0, GX0 + 3000.0 * c0, 0.0, -cell, GY1 - 3000.0 * r0)
    a = np.asarray(a, dtype=np.float32)
    path.parent.mkdir(parents=True, exist_ok=True)
    with MemoryFile() as m:
        with m.open(driver="GTiff", width=a.shape[1], height=a.shape[0], count=1,
                    dtype="float32", crs=LCC, transform=tr) as d:
            d.write(a, 1)
        with m.open() as d:
            rasterio.shutil.copy(
                d, path, driver="GRIB", DISCIPLINE="0",
                IDS=f"CENTER=7 SUBCENTER=0 MASTER_TABLE=2 LOCAL_TABLE=1 SIGNF_REF_TIME=1 "
                    f"REF_TIME={cycle:%Y-%m-%dT%H:%M:%S}Z PROD_STATUS=0 TYPE=1",
                PDS_PDTN="8", PDS_TEMPLATE_ASSEMBLED_VALUES=vals,
                DATA_ENCODING="SIMPLE_PACKING", NBITS="24", DECIMAL_SCALE_FACTOR="3")
    for extra in path.parent.glob(path.name + ".aux.xml"):
        extra.unlink()
    return path


def local(data, cycle, step, m1):
    return data / "hrrr" / hrrr.file_name(cycle, step, cycle + dt.timedelta(minutes=m1))


def field(seed, shape=(NR, NC)):
    r = np.random.default_rng(seed)
    return np.round(r.uniform(0.0, 20.0, size=shape), 3)


def args(tmp, *extra, lower=(395000.0, 3783000.0), cells=(30, 40), cell=100.0,
         start="2025-02-13T13:00Z", end="2025-02-13T16:00Z"):
    return prepare_rain.parse(["--crs", UTM, "--lower", *map(str, lower),
                               "--cells", *map(str, cells), "--cell", str(cell),
                               "--start", start, "--end", end, "--out", str(tmp / "out"),
                               *map(str, extra)])


def index(out):
    lines = [ln.split() for ln in (out / "rain" / "index.txt").read_text().splitlines()
             if ln and not ln.startswith("#")]
    return [(float(t), name) for t, name, *_ in lines]


def hrrr_polys(transform, n_edge=32):
    """Each HRRR cell of the window drawn in UTM, `n_edge` points an edge."""
    from pyproj import Transformer
    from shapely.geometry import Polygon
    to = Transformer.from_crs(LCC, UTM, always_xy=True)
    polys = {}
    s = np.linspace(0.0, 1.0, n_edge + 1)
    for r in range(NR):
        for c in range(NC):
            x0, y1 = transform * (c, r)
            xs = np.concatenate([x0 + 3000 * s, np.full(n_edge, x0 + 3000),
                                 x0 + 3000 * s[::-1][1:], np.full(n_edge - 1, x0)])
            ys = np.concatenate([np.full(n_edge + 1, y1), y1 - 3000 * s[1:],
                                 np.full(n_edge, y1 - 3000), y1 - 3000 * s[::-1][1:-1]])
            X, Y = to.transform(xs, ys)
            polys[r, c] = Polygon(zip(X, Y))
    return polys


# ------------------------------------------------------------------ the times

def test_intervals_hourly_and_15_minutes():
    got = hrrr.intervals(CYCLE, utc(2025, 2, 13, 13), utc(2025, 2, 13, 15), 60)
    assert got == [(utc(2025, 2, 13, 13), utc(2025, 2, 13, 14), 2, "1-2 hour acc fcst"),
                   (utc(2025, 2, 13, 14), utc(2025, 2, 13, 15), 3, "2-3 hour acc fcst")]
    got = hrrr.intervals(CYCLE, CYCLE, utc(2025, 2, 13, 12, 30), 15)
    assert got == [(CYCLE, utc(2025, 2, 13, 12, 15), 1, "0-15 min acc fcst"),
                   (utc(2025, 2, 13, 12, 15), utc(2025, 2, 13, 12, 30), 1,
                    "15-30 min acc fcst")]
    # minute 60 is in file f01, minute 75 in f02
    got = hrrr.intervals(CYCLE, utc(2025, 2, 13, 12, 45), utc(2025, 2, 13, 13, 15), 15)
    assert [(g[2], g[3]) for g in got] == [(1, "45-60 min acc fcst"),
                                           (2, "60-75 min acc fcst")]
    assert hrrr.intervals(CYCLE, utc(2025, 2, 15, 11), utc(2025, 2, 15, 12), 60)[-1][2] == 48


def test_intervals_stop():
    cases = [
        ((CYCLE, utc(2025, 2, 13, 11), utc(2025, 2, 13, 13), 60), "before the HRRR cycle"),
        ((CYCLE, utc(2025, 2, 13, 12, 30), utc(2025, 2, 13, 14), 60),
         "not on the 60-minute steps"),
        ((CYCLE, CYCLE, utc(2025, 2, 13, 13, 10), 15), "--end .* not on the 15-minute"),
        ((CYCLE, CYCLE, utc(2025, 2, 15, 13), 60), "HRRR forecasts are at most 48 h"),
        ((CYCLE, utc(2025, 2, 14, 6), utc(2025, 2, 14, 6, 15), 15),
         "15-minute rain of HRRR goes to 18 h"),
        ((utc(2020, 12, 1, 12), utc(2020, 12, 1, 12), utc(2020, 12, 1, 13), 15),
         "15-minute rain from 2020-12-02"),
        ((CYCLE, CYCLE, utc(2025, 2, 13, 13), 30), "--hrrr-step 30"),
    ]
    for a, msg in cases:
        with pytest.raises(PrepError, match=msg):
            hrrr.intervals(*a)
    hrrr.intervals(utc(2020, 12, 2, 0), utc(2020, 12, 2, 0), utc(2020, 12, 2, 1), 15)
    assert hrrr.intervals(CYCLE, utc(2025, 2, 14, 5, 45), utc(2025, 2, 14, 6), 15)[-1][2] == 18
    for t, msg in ((utc(2025, 2, 13, 12, 30), "whole hour"),
                   (utc(2014, 7, 29, 12), "bucket starts on 2014-07-30"),
                   (dt.datetime.now(dt.timezone.utc).replace(minute=0, second=0, microsecond=0)
                    + dt.timedelta(hours=2), "in the future")):
        with pytest.raises(PrepError, match=msg):
            hrrr.check_cycle(t)


def test_names_and_urls():
    assert hrrr.file_url(CYCLE, 60, 2) == ("https://noaa-hrrr-bdp-pds.s3.amazonaws.com/"
                                           "hrrr.20250213/conus/hrrr.t12z.wrfsfcf02.grib2")
    assert hrrr.file_url(CYCLE, 15, 13).endswith("hrrr.t12z.wrfsubhf13.grib2")
    assert hrrr.file_name(CYCLE, 15, utc(2025, 2, 13, 13, 15)) == \
        "hrrr.20250213.t12z.apcp15m.m0075.grib2"


IDX = ("83:63992997:d=2025021312:PRATE:surface:2 hour fcst:\n"
       "84:64117803:d=2025021312:APCP:surface:0-2 hour acc fcst:\n"
       "85:64527271:d=2025021312:WEASD:surface:0-2 hour acc fcst:\n"
       "90:65146838:d=2025021312:APCP:surface:1-2 hour acc fcst:\n"
       "91:65725583:d=2025021312:WEASD:surface:1-2 hour acc fcst:\n")


def test_byte_range_from_the_index():
    assert hrrr.byte_range(IDX, "1-2 hour acc fcst", "x") == (65146838, 65725582)
    assert hrrr.byte_range(IDX, "0-2 hour acc fcst", "x") == (64117803, 64527270)
    last = IDX + "92:65900000:d=2025021312:APCP:surface:2-3 hour acc fcst:\n"
    assert hrrr.byte_range(last, "2-3 hour acc fcst", "x") == (65900000, None)
    with pytest.raises(PrepError, match="0 messages APCP '2-3 hour acc fcst'.*0-2 hour acc"):
        hrrr.byte_range(IDX, "2-3 hour acc fcst", "x")
    with pytest.raises(PrepError, match="2 messages"):
        hrrr.byte_range(IDX + IDX, "1-2 hour acc fcst", "x")
    with pytest.raises(PrepError, match="not an index"):
        hrrr.byte_range("<html>404</html>\n", "1-2 hour acc fcst", "x")
    # files of 2014-2016 (here 2016-06-01 12Z f01) list the first hour twice: the
    # total since the cycle and the hour's rain, the same interval; the first is read
    old = ("57:44065278:d=2016060112:APCP:surface:0-1 hour acc fcst:\n"
           "58:44400000:d=2016060112:WEASD:surface:0-1 hour acc fcst:\n"
           "59:44643106:d=2016060112:APCP:surface:0-1 hour acc fcst:\n"
           "60:45000000:d=2016060112:WEASD:surface:0-1 hour acc fcst:\n")
    assert hrrr.byte_range(old, "0-1 hour acc fcst", "x") == (44065278, 44399999)
    with pytest.raises(PrepError, match="3 messages"):
        hrrr.byte_range(old + old.splitlines(True)[0], "0-1 hour acc fcst", "x")


# ------------------------------------------------------------------ reading

def test_read_checks_the_message(tmp_path):
    p = message(tmp_path / "m.grib2", field(1), CYCLE, 60, 120)
    a, tr, shape, crs = hrrr.read(p, CYCLE, utc(2025, 2, 13, 13), utc(2025, 2, 13, 14))
    assert shape == (NR, NC) and tr.a == 3000.0 and tr.e == -3000.0
    assert abs(tr.c - (GX0 + 3000 * C0)) < 0.05 and abs(tr.f - (GY1 - 3000 * R0)) < 0.05
    cases = [
        ((CYCLE + dt.timedelta(hours=1), utc(2025, 2, 13, 13), utc(2025, 2, 13, 14)),
         "GRIB_REF_TIME"),
        ((CYCLE, utc(2025, 2, 13, 12), utc(2025, 2, 13, 14)), "GRIB_FORECAST_SECONDS"),
        ((CYCLE, utc(2025, 2, 13, 13), utc(2025, 2, 13, 15)), "GRIB_VALID_TIME"),
    ]
    for a3, msg in cases:
        with pytest.raises(PrepError, match=msg):
            hrrr.read(p, *a3)
    q = message(tmp_path / "snow.grib2", field(1), CYCLE, 60, 120, element_ok=False)
    with pytest.raises(PrepError, match="not APCP"):
        hrrr.read(q, CYCLE, utc(2025, 2, 13, 13), utc(2025, 2, 13, 14))
    q = message(tmp_path / "cell.grib2", field(1), CYCLE, 60, 120, cell=2999.0)
    with pytest.raises(PrepError, match="not 3000 m"):
        hrrr.read(q, CYCLE, utc(2025, 2, 13, 13), utc(2025, 2, 13, 14))
    cut = tmp_path / "cut.grib2"
    cut.write_bytes(p.read_bytes()[:-10])
    with pytest.raises(PrepError, match="not one whole GRIB2 message"):
        hrrr.read(cut, CYCLE, utc(2025, 2, 13, 13), utc(2025, 2, 13, 14))
    cut.write_bytes(p.read_bytes()[:-4] + b"0000")      # its length, but no end section
    with pytest.raises(PrepError, match="not one whole GRIB2 message"):
        hrrr.read(cut, CYCLE, utc(2025, 2, 13, 13), utc(2025, 2, 13, 14))


# ------------------------------------------------------------------ the rain

def test_hourly_rain_keeps_the_hrrr_volume(tmp_path):
    """Each grid is the depth (mm/h for a 1-hour depth); the volume over the
    rain grid is that of the HRRR cells over the same area."""
    from shapely.geometry import box
    data = tmp_path / "data"
    fields = {m: field(m) for m in (120, 180, 240)}
    for m, f in fields.items():
        message(local(data, CYCLE, 60, m), f, CYCLE, m - 60, m)
    out = prepare_rain.run(args(tmp_path, "--hrrr", "2025-02-13T12:00Z", "--data", data,
                                "--rain-cell", 500), log=lambda s: None)
    idx = index(out)
    assert [t for t, _ in idx] == [0.0, 3600.0, 7200.0, 10800.0]
    _, tr, _, _ = hrrr.read(local(data, CYCLE, 60, 120), CYCLE, utc(2025, 2, 13, 13),
                            utc(2025, 2, 13, 14))
    polys = hrrr_polys(tr)
    x0, y0, cell = 395000.0, 3783000.0, 500.0
    nx, ny = 6, 8
    for (t, name), m in zip(idx, (120, 180, 240)):
        head, r = read_asc(out / "rain" / name)
        assert r.shape == (ny, nx)
        want = np.zeros((ny, nx))
        for j in range(ny):
            for i in range(nx):
                cellbox = box(x0 + i * cell, y0 + (ny - 1 - j) * cell,
                              x0 + (i + 1) * cell, y0 + (ny - j) * cell)
                want[j, i] = sum(fields[m][rc] * p.intersection(cellbox).area
                                 for rc, p in polys.items()) / cellbox.area
        assert np.abs(r - want).max() <= 2e-5 * max(1.0, want.max()), name
    rep = (out / "rain.txt").read_text()
    assert "product HRRR APCP, 60-minute intervals\n" in rep
    assert "hrrr_cycle 2025-02-13T12:00Z\nhrrr_leads_h 2 to 4\n" in rep
    assert "flume.rain.interpolation = step" in (out / "rain.inputs").read_text()


def test_15_minute_depths_become_rates(tmp_path):
    data = tmp_path / "data"
    for k, m in enumerate((75, 90)):
        message(local(data, CYCLE, 15, m), np.full((NR, NC), 1.0 + k), CYCLE, m - 15, m)
    out = prepare_rain.run(args(tmp_path, "--hrrr", "2025-02-13T12:00Z", "--hrrr-step", 15,
                                "--data", data, start="2025-02-13T13:00Z",
                                end="2025-02-13T13:30Z"), log=lambda s: None)
    idx = index(out)
    assert [t for t, _ in idx] == [0.0, 900.0, 1800.0]
    for (t, name), rate in zip(idx, (4.0, 8.0, 0.0)):
        _, r = read_asc(out / "rain" / name)
        assert np.all(r == rate), (name, r.min(), r.max())
    assert "depth_mean_mm 3\n" in (out / "rain.txt").read_text()


def test_members_and_their_scenario_table(tmp_path):
    data = tmp_path / "data"
    cycles = [CYCLE - dt.timedelta(hours=i) for i in range(3)]
    for i, c in enumerate(cycles):
        for t1 in (utc(2025, 2, 13, 14), utc(2025, 2, 13, 15)):
            m = int((t1 - c).total_seconds()) // 60
            message(local(data, c, 60, m), np.full((NR, NC), 2.0 * (i + 1)), c, m - 60, m)
    out = prepare_rain.run(args(tmp_path, "--hrrr", "2025-02-13T12:00Z", "--members", 3,
                                "--data", data, start="2025-02-13T13:00Z",
                                end="2025-02-13T15:00Z"), log=lambda s: None)
    names = [f"hrrr_t{c:%Y%m%d%H}" for c in cycles]
    for i, n in enumerate(names):
        _, r = read_asc(out / n / "rain" / index(out / n)[0][1])
        assert np.all(r == 2.0 * (i + 1))
        assert f"hrrr_cycle {cycles[i]:%Y-%m-%dT%H:%M}Z\n" in (out / n / "rain.txt").read_text()
    assert (out / "members.csv").read_text() == (
        "name,group,files,tag_cycle,tag_first_lead_h\n"
        "hrrr_t2025021312,hrrr,hrrr_t2025021312/rain.inputs,2025-02-13T12:00Z,2\n"
        "hrrr_t2025021311,hrrr,hrrr_t2025021311/rain.inputs,2025-02-13T11:00Z,3\n"
        "hrrr_t2025021310,hrrr,hrrr_t2025021310/rain.inputs,2025-02-13T10:00Z,4\n")
    rows = scenarios.read_table(out / "members.csv", out)
    assert [r["name"] for r in rows] == names
    assert rows[1]["files"] == [str(out / names[1] / "rain.inputs")]
    assert rows[1]["tags"] == {"tag_cycle": "2025-02-13T11:00Z", "tag_first_lead_h": "3"}
    rep = (out / "members.txt").read_text()
    assert "hrrr_t2025021311 2025-02-13T11:00Z 8 8 4\n" in rep
    assert "# depth_mean_mm over the members: min 4 median 8 max 12\n" in rep
    # one member into the same folder: the table of the three must not stay
    prepare_rain.run(args(tmp_path, "--hrrr", "2025-02-13T12:00Z", "--data", data,
                          start="2025-02-13T13:00Z", end="2025-02-13T15:00Z"),
                     log=lambda s: None)
    assert not (out / "members.csv").exists() and not (out / "members.txt").exists()


def member_messages(data, n=3):
    cycles = [CYCLE - dt.timedelta(hours=i) for i in range(n)]
    for i, c in enumerate(cycles):
        for t1 in (utc(2025, 2, 13, 14), utc(2025, 2, 13, 15)):
            m = int((t1 - c).total_seconds()) // 60
            message(local(data, c, 60, m), np.full((NR, NC), 2.0 * (i + 1)), c, m - 60, m)


def test_member_weights_by_age(tmp_path):
    data = tmp_path / "data"
    member_messages(data)
    common = ("--hrrr", "2025-02-13T12:00Z", "--members", 3, "--data", data)
    when = dict(start="2025-02-13T13:00Z", end="2025-02-13T15:00Z")
    out = prepare_rain.run(args(tmp_path, *common, **when), log=lambda s: None)
    plain = (out / "members.csv").read_text(), (out / "members.txt").read_text()
    assert "weight" not in plain[0] and "weight" not in plain[1]
    # equal, the default, named: the same bytes
    prepare_rain.run(args(tmp_path, *common, "--member-weights", "equal", **when),
                     log=lambda s: None)
    assert ((out / "members.csv").read_text(), (out / "members.txt").read_text()) == plain
    # age with a half-life of 2 h: 2^0, 2^(-1/2), 2^(-2/2) for the cycles 0, 1, 2 h back
    prepare_rain.run(args(tmp_path, *common, "--member-weights", "age",
                          "--weight-half-life", 2, **when), log=lambda s: None)
    assert (out / "members.csv").read_text() == (
        "name,group,files,tag_cycle,tag_first_lead_h,weight\n"
        "hrrr_t2025021312,hrrr,hrrr_t2025021312/rain.inputs,2025-02-13T12:00Z,2,1.0\n"
        "hrrr_t2025021311,hrrr,hrrr_t2025021311/rain.inputs,2025-02-13T11:00Z,3,"
        "0.7071067811865476\n"
        "hrrr_t2025021310,hrrr,hrrr_t2025021310/rain.inputs,2025-02-13T10:00Z,4,0.5\n")
    rows = scenarios.read_table(out / "members.csv", out)
    assert [r["weight"] for r in rows] == [1.0, 0.5 ** 0.5, 0.5]
    rep = (out / "members.txt").read_text().splitlines()
    assert rep[1] == "# member cycle depth_mean_mm depth_max_mm rate_max_mm_h weight"
    assert rep[2] == ("# weight 2^(-a / H): a the hours of the cycle before the newest, "
                      "H = 2.0 h (--weight-half-life), a choice of the user; effective "
                      "number of members (sum w)^2 / sum w^2 = 2.78361")
    # (1 + 0.70711 + 0.5)^2 / (1 + 0.5 + 0.25) = 4.87132 / 1.75
    assert (1 + 0.5 ** 0.5 + 0.5) ** 2 / 1.75 == pytest.approx(2.78361, abs=5e-6)
    assert rep[4] == "hrrr_t2025021311 2025-02-13T11:00Z 8 8 4 0.7071067811865476"
    # the lines of the equal run are those of the age run without the weights
    was = plain[1].splitlines()
    assert len(rep) == len(was) + 1 and rep[0] == was[0] and rep[-1] == was[-1]
    assert [ln.rsplit(" ", 1)[0] for ln in [rep[1]] + rep[3:6]] == was[1:5]
    # equal again into the same folder: no column stays
    prepare_rain.run(args(tmp_path, *common, **when), log=lambda s: None)
    assert ((out / "members.csv").read_text(), (out / "members.txt").read_text()) == plain


def test_member_weight_options_stop(tmp_path):
    data = tmp_path / "data"
    member_messages(data)
    h = ["--hrrr", "2025-02-13T12:00Z", "--data", data]
    cases = [
        (h + ["--members", 3, "--member-weights", "age"],
         "--member-weights age: needs --weight-half-life H"),
        (h + ["--members", 3, "--weight-half-life", 2],
         "--weight-half-life 2.0: for --member-weights age"),
        (h + ["--members", 3, "--member-weights", "equal", "--weight-half-life", 2],
         "--weight-half-life 2.0: for --member-weights age"),
        (h + ["--member-weights", "equal"], "--member-weights equal: needs --members of 2"),
        (h + ["--members", 1, "--member-weights", "age", "--weight-half-life", 2],
         "--member-weights age: needs --members of 2"),
        (h + ["--members", 3, "--member-weights", "age", "--weight-half-life", 0],
         "--weight-half-life 0.0: hours, finite and above 0"),
        (h + ["--members", 3, "--member-weights", "age", "--weight-half-life", -2],
         "--weight-half-life -2.0: hours, finite and above 0"),
        (h + ["--members", 3, "--member-weights", "age", "--weight-half-life", "nan"],
         "--weight-half-life nan: hours, finite and above 0"),
        (h + ["--members", 3, "--member-weights", "age", "--weight-half-life", "inf"],
         "--weight-half-life inf: hours, finite and above 0"),
        (h + ["--members", 3, "--member-weights", "age", "--weight-half-life", "1e-3"],
         "--weight-half-life 0.001: the weight of the oldest of the 3 members"),
        # with the --missing of MRMS rain beside them, each still stops
        (h + ["--members", 3, "--member-weights", "age", "--weight-half-life", 2,
              "--missing", "zero"], "--missing: for MRMS rain, not with --hrrr"),
        (["--data", data, "--missing", "zero", "--member-weights", "age",
          "--weight-half-life", 2], "--member-weights, --weight-half-life: need --hrrr"),
        (["--data", data, "--member-weights", "age"], "--member-weights: need --hrrr"),
        (["--data", data, "--weight-half-life", 2], "--weight-half-life: need --hrrr"),
        (["--aorc", "--data", data, "--member-weights", "equal"],
         "--member-weights: for HRRR rain, not with --aorc"),
        (["--netcdf", tmp_path / "x.nc", "--weight-half-life", 2],
         "--weight-half-life: for MRMS, HRRR or AORC rain, not with --netcdf"),
    ]
    for extra, msg in cases:
        with pytest.raises(PrepError, match=msg):
            prepare_rain.run(args(tmp_path, *extra, start="2025-02-13T13:00Z",
                                  end="2025-02-13T15:00Z"), log=lambda s: None)
        assert not (tmp_path / "out").exists(), extra
    with pytest.raises(SystemExit):                       # argparse: not a choice
        args(tmp_path, *h, "--members", 3, "--member-weights", "linear")


def test_options_stop(tmp_path):
    data = tmp_path / "data"
    cases = [
        (["--hrrr", "2025-02-13T12:00Z"], "give one source of rain"),
        (["--hrrr", "2025-02-13T12:00Z", "--data", data, "--product", "PrecipRate"],
         "--product: for MRMS rain, not with --hrrr"),
        (["--hrrr", "2025-02-13T12:00Z", "--data", data, "--rain-var", "x"],
         "--rain-var: for --netcdf, not with HRRR"),
        (["--data", data, "--members", 2], "--members: need --hrrr"),
        (["--data", data, "--hrrr-step", 15], "--hrrr-step: need --hrrr"),
        (["--hrrr", "2025-02-13T12:00Z", "--data", data, "--members", 0], "--members 0"),
        (["--hrrr", "2025-02-13T12:00Z", "--data", data, "--members", 25], "--members 25"),
        (["--hrrr", "2025-02-13T12:00Z", "--data", data, "--hrrr-step", 30],
         "--hrrr-step 30"),
        (["--hrrr", "2025-02-13T12:30Z", "--data", data], "whole hour"),
        (["--hrrr", "2025-02-13T14:00Z", "--data", data], "before the HRRR cycle"),
        (["--hrrr", "2025-02-13T12:00Z", "--data", data],
         r"no hrrr.20250213.t12z.apcp60m.m0120.grib2 \(3 of the 3"),
    ]
    for extra, msg in cases:
        with pytest.raises(PrepError, match=msg):
            prepare_rain.run(args(tmp_path, *extra), log=lambda s: None)
    assert not (tmp_path / "out").exists()


# ------------------------------------------------------------------ downloads

class Bucket:
    """A stand-in for the HRRR bucket: one GRIB2 file per (cycle, kind, lead),
    the messages of `messages` concatenated, with their .idx."""

    def __init__(self):
        self.files, self.calls = {}, []

    def add(self, cycle, step, lead, msgs):
        """msgs: [(label, bytes)] in the order of the file, with a PRATE first."""
        url = hrrr.file_url(cycle, step, lead)
        body, idx, n = b"", [], 1
        for label, raw in [("2 hour fcst", b"GRIB\x00\x00\x00\x02" + (24).to_bytes(8, "big")
                            + b"x" * 4 + b"7777")] + msgs:
            name = "PRATE" if label.endswith("hour fcst") and "acc" not in label else "APCP"
            idx.append(f"{n}:{len(body)}:d={cycle:%Y%m%d%H}:{name}:surface:{label}:")
            body += raw
            n += 1
        self.files[url] = body
        self.files[url + ".idx"] = ("\n".join(idx) + "\n").encode()

    def open(self, url, data=None, timeout=300, headers=None, content_type=None):
        self.calls.append((url, (headers or {}).get("Range")))
        if url not in self.files:
            raise PrepError(f"download from {url} failed: HTTP Error 404: Not Found")
        body = self.files[url]
        rng = (headers or {}).get("Range")
        if rng:
            lo, hi = rng[len("bytes="):].split("-")
            return body[int(lo):(int(hi) + 1 if hi else None)]
        return body


def test_download_fetches_only_the_rain_message(tmp_path, monkeypatch):
    from flume_prep import fetch
    msgs = {m: message(tmp_path / "src" / f"{m}.grib2", field(m), CYCLE, m - 60, m)
            .read_bytes() for m in (120, 180)}
    b = Bucket()
    for m, raw in msgs.items():
        h = m // 60
        b.add(CYCLE, 60, h, [(f"0-{h} hour acc fcst", msgs[120]),
                             (f"{h - 1}-{h} hour acc fcst", raw)])
    monkeypatch.setattr(fetch, "_open", b.open)
    data = tmp_path / "data"
    out = prepare_rain.run(args(tmp_path, "--hrrr", "2025-02-13T12:00Z", "--data", data,
                                "--download", end="2025-02-13T15:00Z"), log=lambda s: None)
    for m, raw in msgs.items():
        assert local(data, CYCLE, 60, m).read_bytes() == raw
    ranges = [r for _, r in b.calls if r]
    assert len(ranges) == 2 and ranges[0] == f"bytes={24 + len(msgs[120])}-"
    assert "2 of 2 rain messages downloaded" in (out / "rain.txt").read_text()
    # a second run reads the local files and asks for nothing
    b.calls.clear()
    prepare_rain.run(args(tmp_path, "--hrrr", "2025-02-13T12:00Z", "--data", data,
                          "--download", end="2025-02-13T15:00Z"), log=lambda s: None)
    assert b.calls == []


def test_download_checks(tmp_path, monkeypatch):
    from flume_prep import fetch
    raw = message(tmp_path / "src" / "m.grib2", field(3), CYCLE, 60, 120).read_bytes()
    b = Bucket()
    b.add(CYCLE, 60, 2, [("1-2 hour acc fcst", raw[:-6] + b"xx7777")])
    monkeypatch.setattr(fetch, "_open", b.open)
    data = tmp_path / "data"
    run = lambda **k: prepare_rain.run(args(tmp_path, "--hrrr", "2025-02-13T12:00Z",  # noqa
                                            "--data", data, "--download", **k),
                                       log=lambda s: None)
    # the message is the last of the file: no end to the range, its own length checked
    b.files[hrrr.file_url(CYCLE, 60, 2)] = b.files[hrrr.file_url(CYCLE, 60, 2)][:-3]
    with pytest.raises(PrepError, match="not one whole GRIB2 message"):
        run(end="2025-02-13T14:00Z")
    assert not (data / "hrrr").exists() or not list((data / "hrrr").iterdir())
    with pytest.raises(PrepError, match=r"no HRRR file .*wrfsfcf03.*lead 3 h"):
        b.add(CYCLE, 60, 2, [("1-2 hour acc fcst", raw)])
        run(end="2025-02-13T15:00Z")


def test_members_check_the_bucket_before_a_download(tmp_path, monkeypatch):
    """The older member's forecast is too short (no f19 in the bucket): the script
    stops before it fetches or writes anything."""
    from flume_prep import fetch
    raw = message(tmp_path / "src" / "m.grib2", field(3), CYCLE, 1020, 1080).read_bytes()
    b = Bucket()
    b.add(CYCLE, 60, 18, [("17-18 hour acc fcst", raw)])
    monkeypatch.setattr(fetch, "_open", b.open)
    data = tmp_path / "data"
    with pytest.raises(PrepError, match=r"no HRRR file .*t11z.wrfsfcf19.*lead 19 h"):
        prepare_rain.run(args(tmp_path, "--hrrr", "2025-02-13T12:00Z", "--members", 2,
                              "--data", data, "--download", start="2025-02-14T05:00Z",
                              end="2025-02-14T06:00Z"), log=lambda s: None)
    assert [r for _, r in b.calls if r] == [] and not (tmp_path / "out").exists()
    assert not (data / "hrrr").exists()


def test_members_check_local_files_first(tmp_path):
    """Without --download, a message of the second member that is not there stops
    before the first member is written."""
    data = tmp_path / "data"
    message(local(data, CYCLE, 60, 120), field(1), CYCLE, 60, 120)
    with pytest.raises(PrepError, match=r"no hrrr.20250213.t11z.apcp60m.m0180.grib2 "
                                        r"\(1 of the 1 rain messages"):
        prepare_rain.run(args(tmp_path, "--hrrr", "2025-02-13T12:00Z", "--members", 2,
                              "--data", data, end="2025-02-13T14:00Z"), log=lambda s: None)
    assert not (tmp_path / "out").exists()


def test_layouts_replace_each_other(tmp_path):
    """A run into the folder of an earlier run of the other layout, or with fewer
    members, leaves none of the earlier outputs."""
    data = tmp_path / "data"
    for i in range(3):
        c = CYCLE - dt.timedelta(hours=i)
        m = int((utc(2025, 2, 13, 14) - c).total_seconds()) // 60
        message(local(data, c, 60, m), np.full((NR, NC), 1.0 + i), c, m - 60, m)
    run = lambda n: prepare_rain.run(  # noqa: E731
        args(tmp_path, "--hrrr", "2025-02-13T12:00Z", "--members", n, "--data", data,
             end="2025-02-13T14:00Z"), log=lambda s: None)
    out = run(1)
    (out / "keep.txt").write_text("yours")
    run(3)
    assert not any((out / x).exists() for x in ("rain", "rain.inputs", "rain.txt"))
    assert len(list(out.glob("hrrr_t*"))) == 3
    run(2)
    assert sorted(p.name for p in out.glob("hrrr_t*")) == ["hrrr_t2025021311",
                                                          "hrrr_t2025021312"]
    assert (out / "members.csv").read_text().count("\n") == 3
    run(1)
    assert not list(out.glob("hrrr_t*")) and not (out / "members.csv").exists()
    assert (out / "rain.inputs").is_file() and (out / "keep.txt").read_text() == "yours"


def test_other_download_errors_pass_through(tmp_path, monkeypatch):
    """A failure that is not a missing file keeps its own message, even when the
    address holds 403 or 404 (the dates 2024-04-03 and 2024-04-30)."""
    from flume_prep import fetch

    def timeout(url, **k):
        raise PrepError(f"download from {url} failed: <urlopen error timed out>")
    monkeypatch.setattr(fetch, "_open", timeout)
    for day in ("2024-04-03", "2024-04-30"):
        with pytest.raises(PrepError, match="timed out") as e:
            prepare_rain.run(args(tmp_path, "--hrrr", f"{day}T12:00Z", "--data",
                                  tmp_path / "d", "--download", start=f"{day}T13:00Z",
                                  end=f"{day}T14:00Z"), log=lambda s: None)
        assert "no HRRR file" not in str(e.value)


def test_members_stop_before_a_download(tmp_path, monkeypatch):
    """A member whose leads pass 48 h, or a cycle before the bucket, stops at once."""
    def no(*a, **k):
        pytest.fail("downloaded")
    monkeypatch.setattr(hrrr, "download", no)
    with pytest.raises(PrepError, match="at most 48 h"):
        prepare_rain.run(args(tmp_path, "--hrrr", "2025-02-13T12:00Z", "--members", 3,
                              "--data", tmp_path / "d", "--download",
                              start="2025-02-13T13:00Z", end="2025-02-15T11:00Z"),
                         log=lambda s: None)
    with pytest.raises(PrepError, match="bucket starts on 2014-07-30"):
        prepare_rain.run(args(tmp_path, "--hrrr", "2014-07-30T01:00Z", "--members", 3,
                              "--data", tmp_path / "d", "--download",
                              start="2014-07-30T02:00Z", end="2014-07-30T03:00Z"),
                         log=lambda s: None)
