"""Tests of tools/read_flash.py on synthetic FLASH files.

No network: each GRIB2 file is written here by GDAL with the MRMS local
table entries of the real files (discipline 209, category 12), so it reads
back with the element, unit and valid time of a FLASH file.
Run from the repository: python3 -m pytest tools/tests
"""
import csv
import datetime as dt
import gzip
import sys
import urllib.error
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip("rasterio")

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

from flume_prep import fetch, mrms  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402

import read_flash  # noqa: E402

UTC = dt.timezone.utc
# parameter numbers of the real files, category 12
NUMBER = {"CREST_UNITQ": 0, "SAC_UNITQ": 4, "ARI01H": 15, "FFG01H": 26}
LON0, LAT1 = -74.0, 40.70            # north-west corner of the made grid
BOX = ("-73.985", "40.672", "-73.968", "40.681")   # columns 1 to 3, rows 1 and 2


def grib(folder, a, name, t, element=None):
    """A FLASH-like GRIB2 file of `a` (rows north first)."""
    import rasterio.shutil
    from rasterio.io import MemoryFile
    from rasterio.transform import from_origin
    product = read_flash.SHORT[name][0]
    path = folder / product / mrms.file_name(product, t)
    path.parent.mkdir(parents=True, exist_ok=True)
    plain = path.with_suffix("")
    a = np.asarray(a, dtype=np.float32)
    with MemoryFile() as m:
        with m.open(driver="GTiff", width=a.shape[1], height=a.shape[0], count=1,
                    dtype="float32", crs="EPSG:4326",
                    transform=from_origin(LON0, LAT1, 0.01, 0.01)) as d:
            d.write(a, 1)
        with m.open() as d:
            rasterio.shutil.copy(
                d, plain, driver="GRIB", DISCIPLINE="209",
                IDS=f"CENTER=161 SUBCENTER=0 MASTER_TABLE=255 LOCAL_TABLE=1 SIGNF_REF_TIME=3 "
                    f"REF_TIME={t:%Y-%m-%dT%H:%M:%S}Z PROD_STATUS=2 TYPE=7",
                PDS_PDTN="0",
                PDS_TEMPLATE_NUMBERS=f"12 {NUMBER[element or name]} 8 0 97 0 0 0 0 0 0 0 0 102 "
                                     f"0 0 0 0 0 255 1 0 0 0 0",
                DATA_ENCODING="SIMPLE_PACKING", NBITS="24", DECIMAL_SCALE_FACTOR="3")
    for extra in plain.parent.glob(plain.name + ".aux.xml"):
        extra.unlink()
    path.write_bytes(gzip.compress(plain.read_bytes()))
    plain.unlink()
    return path


def field(k):
    """4 rows x 6 columns, all values different: 10 row + column + k."""
    return 10.0 * np.arange(4)[:, None] + np.arange(6) + k


T = [dt.datetime(2021, 9, 2, 1, m, tzinfo=UTC) for m in (0, 10, 20)]


def args(tmp_path, *extra, box=BOX, start="2021-09-02T01:00", end="2021-09-02T01:20",
         products=("CREST_UNITQ",)):
    return read_flash.parse(["--box", *box, "--start", start, "--end", end, "--data",
                             str(tmp_path / "data"), "--out", str(tmp_path / "o" / "f.csv"),
                             "--products", *products, *extra])


def table(path):
    with open(path) as f:
        return list(csv.DictReader(ln for ln in f if not ln.startswith("#")))


def test_highest_and_lowest_over_the_cells_the_box_touches(tmp_path):
    """The box is inside columns 1 to 3 (-73.99 to -73.96) and rows 1 and 2
    (40.69 to 40.67): highest 10 * 2 + 3 + k, lowest 10 * 1 + 1 + k. A cell
    outside holds 999 and must not be read."""
    for k, t in enumerate(T):
        a = field(k)
        a[0, 2] = a[3, 2] = a[1, 0] = a[2, 4] = 999.0
        grib(tmp_path / "data", a, "CREST_UNITQ", t)
        grib(tmp_path / "data", a * 2.0, "ARI01H", t)
    said = []
    out = read_flash.run(args(tmp_path, products=("CREST_UNITQ", "ARI01H")), log=said.append)
    rows = table(out)
    assert [r["time_utc"] for r in rows] == [f"2021-09-02T01:{m}:00Z" for m in ("00", "10", "20")]
    assert [float(r["CREST_UNITQ_max"]) for r in rows] == [23.0, 24.0, 25.0]
    assert [float(r["CREST_UNITQ_min"]) for r in rows] == [11.0, 12.0, 13.0]
    assert [float(r["ARI01H_max"]) for r in rows] == [46.0, 48.0, 50.0]
    assert {r["CREST_UNITQ_missing"] for r in rows} == {"0"}
    text = out.read_text()
    assert "3 x 2 cells" in text and "CREST_UNITQ m3/s/km2, ARI01H years" in text
    assert "CREST_UNITQ: highest 25 m3/s/km2, first at 2021-09-02T01:20 UTC" in said


def test_a_box_on_cell_edges_takes_no_neighbour(tmp_path):
    grib(tmp_path / "data", field(0), "CREST_UNITQ", T[0])
    out = read_flash.run(args(tmp_path, box=("-73.98", "40.68", "-73.97", "40.69"),
                              end="2021-09-02T01:00"), log=lambda s: None)
    assert "1 x 1 cells" in out.read_text()
    assert float(table(out)[0]["CREST_UNITQ_max"]) == 12.0


def test_missing_values_are_counted_and_left_out(tmp_path):
    a, b = field(0), field(0)
    a[2, 3] = a[1, 1] = -9999.0        # the highest and the lowest of the box
    b[1:3, 1:4] = -9999.0
    for v, t in zip((a, b), T):
        grib(tmp_path / "data", v, "CREST_UNITQ", t)
    rows = table(read_flash.run(args(tmp_path, end="2021-09-02T01:10"), log=lambda s: None))
    assert (float(rows[0]["CREST_UNITQ_max"]), float(rows[0]["CREST_UNITQ_min"])) == (22.0, 12.0)
    assert rows[0]["CREST_UNITQ_missing"] == "2"
    assert (rows[1]["CREST_UNITQ_max"], rows[1]["CREST_UNITQ_min"]) == ("", "")
    assert rows[1]["CREST_UNITQ_missing"] == "6"


def test_a_file_of_another_product_or_time_stops(tmp_path):
    grib(tmp_path / "data", field(0), "CREST_UNITQ", T[0], element="SAC_UNITQ")
    with pytest.raises(PrepError, match="holds 'FLASH_SAC_MAXUNITSTREAMFLOW'"):
        read_flash.run(args(tmp_path, end="2021-09-02T01:00"))
    p = grib(tmp_path / "data", field(0), "CREST_UNITQ", T[1])
    p.replace(p.with_name(mrms.file_name(read_flash.SHORT["CREST_UNITQ"][0], T[0])))
    with pytest.raises(PrepError, match="valid time"):
        read_flash.run(args(tmp_path, end="2021-09-02T01:00"))


def test_a_file_not_in_data_stops_and_leaves_no_old_table(tmp_path):
    for t in T:
        grib(tmp_path / "data", field(0), "CREST_UNITQ", t)
    out = read_flash.run(args(tmp_path), log=lambda s: None)
    (tmp_path / "data" / read_flash.SHORT["CREST_UNITQ"][0]
     / mrms.file_name(read_flash.SHORT["CREST_UNITQ"][0], T[1])).unlink()
    with pytest.raises(PrepError, match="no file for 1 of 3 times .first 2021-09-02T01:10"):
        read_flash.run(args(tmp_path))
    assert not out.exists()


def bucket(tmp_path, monkeypatch, absent=(), code=404):
    """A stand-in for the bucket: files made here, HTTP `code` for `absent`."""
    asked = []

    def urlopen(req, timeout=None):
        name = req.full_url.rsplit("/", 1)[1]
        asked.append(name)
        for t in T:
            if name == mrms.file_name(read_flash.SHORT["CREST_UNITQ"][0], t):
                if t in absent:
                    raise urllib.error.HTTPError(req.full_url, code, "no", None, None)
                return open(grib(tmp_path / "far", field(T.index(t)), "CREST_UNITQ", t), "rb")
        raise AssertionError(name)
    monkeypatch.setattr(fetch.urllib.request, "urlopen", urlopen)
    return asked


def test_download_keeps_files_and_leaves_an_absent_one_empty(tmp_path, monkeypatch):
    asked, said = bucket(tmp_path, monkeypatch, absent=(T[1],)), []
    rows = table(read_flash.run(args(tmp_path, "--download"), log=said.append))
    assert [r["CREST_UNITQ_max"] for r in rows] == ["23", "", "25"]
    assert rows[1]["CREST_UNITQ_missing"] == ""
    assert "CREST_UNITQ: the bucket has no file of 2021-09-02T01:10" in said
    assert len(asked) == 3
    read_flash.run(args(tmp_path, "--download"), log=said.append)
    assert len(asked) == 4                 # only the absent one is asked for again


def test_download_stops_on_another_failure_and_on_nothing(tmp_path, monkeypatch):
    bucket(tmp_path, monkeypatch, absent=(T[1],), code=503)
    with pytest.raises(PrepError, match="503"):
        read_flash.run(args(tmp_path, "--download"))
    bucket(tmp_path, monkeypatch, absent=T)
    a = args(tmp_path / "new", "--download")
    with pytest.raises(PrepError, match="has no file from --start to --end"):
        read_flash.run(a, log=lambda s: None)


def test_download_before_the_archive_stops(tmp_path):
    with pytest.raises(PrepError, match="the bucket starts on 2020-10-14"):
        read_flash.run(args(tmp_path, "--download", start="2020-10-13T00:00",
                            end="2020-10-13T00:10"))


@pytest.mark.parametrize("kw, extra, text", [
    ({"box": ("-73.9", "40.6", "-74.0", "40.7")}, (), "LON0 < LON1"),
    ({"box": ("-74.0", "nan", "-73.9", "40.7")}, (), "not finite"),
    ({"box": ("-74.02", "40.672", "-73.97", "40.681")}, (), "not inside the FLASH grid"),
    ({"products": ("FLOOD",)}, (), "--products FLOOD: must be one of"),
    ({"products": ("ARI01H", "ARI01H")}, (), "given twice"),
    ({}, ("--every", "0"), "--every 0"),
    ({}, ("--every", "2"), "CREST_UNITQ is every 10 min"),
    ({"start": "2021-09-02T01:05"}, (), "--start .*every 10 min"),
    ({"end": "2021-09-02T00:50"}, (), "--end is before --start"),
    ({"end": "2021-09-02T01:05"}, (), "--end .*not a whole number of --every 10 min"),
    ({"end": "2021-12-28T01:00", "products": ("ARI01H", "ARI03H", "FFG01H")}, ("--every", "2"),
     "files; at most 50000"),
])
def test_options_that_stop(tmp_path, kw, extra, text):
    grib(tmp_path / "data", field(0), "CREST_UNITQ", T[0])
    kw = {"end": "2021-09-02T01:00", **kw} if "start" not in kw else kw
    with pytest.raises(PrepError, match=text):
        read_flash.run(args(tmp_path, *extra, **kw), log=lambda s: None)


def test_an_output_that_is_a_directory_stops(tmp_path):
    grib(tmp_path / "data", field(0), "CREST_UNITQ", T[0])
    (tmp_path / "o" / "f.csv").mkdir(parents=True)
    with pytest.raises(PrepError, match="is a directory"):
        read_flash.run(args(tmp_path, end="2021-09-02T01:00"))


@pytest.mark.parametrize("off", [0.0, 2e-10, -2e-10])
def test_cell_edges_that_are_a_little_off_take_no_neighbour(off):
    """The edges in NOAA's files are 1.4e-10 degree off a hundredth."""
    w = read_flash.window_of((-73.99, 40.67, -73.97, 40.68),
                             SimpleNamespace(c=-130.0 + off, f=55.0 + off), (3500, 7000))
    assert (w.col0, w.ncol, w.row0, w.nrow) == (5601, 2, 1432, 1)


def test_a_box_of_too_many_cells_stops():
    """100 x 101 cells; the limit is 10000."""
    tr = SimpleNamespace(c=-130.0, f=55.0)
    box = (-100.0, 40.0, -99.0, 41.0)
    w = read_flash.window_of(box, tr, (3500, 7000))
    assert (w.ncol, w.nrow) == (100, 100)
    with pytest.raises(PrepError, match="10100 cells; at most 10000"):
        read_flash.window_of((-100.0, 40.0, -99.0, 41.01), tr, (3500, 7000))


def test_rain_products_every_two_minutes(tmp_path):
    times = [T[0], T[0] + dt.timedelta(minutes=2)]
    for t in times:
        grib(tmp_path / "data", field(0), "FFG01H", t)
    out = read_flash.run(args(tmp_path, "--every", "2", end="2021-09-02T01:02",
                              products=("FFG01H",)), log=lambda s: None)
    assert len(table(out)) == 2 and "FFG01H percent" in out.read_text()


def test_names_in_the_bucket():
    """The folders of the bucket, as listed on 28 December 2026."""
    q = {f"{m}_{s}": f"FLASH_{m}_MAX{'UNIT' if s == 'UNITQ' else ''}STREAMFLOW"
         for m in ("CREST", "SAC", "HP") for s in ("UNITQ", "Q")}
    r = {f"{k}{h}": f"FLASH_QPE_{k}{h}" for k, hours in (
        ("ARI", ("30M", "01H", "03H", "06H", "12H", "24H")), ("FFG", ("01H", "03H", "06H")))
        for h in hours}
    assert {k: v[0] for k, v in read_flash.SHORT.items()} == {**q, **r}
    assert all((v[2] == "[m^3/s/km^2]") == k.endswith("UNITQ") for k, v in read_flash.SHORT.items())
