#!/usr/bin/env python3
"""Unit tests of the helpers of prepare_brooklyn.py, compare_brooklyn.py and
plot_ida.py, with no download (CTest brooklyn_helpers). Each test is against
values worked by hand. Exit 1 on the first failure. Needs numpy. The test of
the roofs also needs scipy, and that of a whole case, on made files, scipy,
rasterio, pyshp and pyproj: each says so when it is left out.
"""
import contextlib
import datetime as dt
import importlib.util
import io
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import compare_brooklyn as C  # noqa: E402
import plot_ida as I  # noqa: E402
import prepare_brooklyn as P  # noqa: E402

START = dt.datetime(2021, 9, 1, 17, 0)
X0, Y0 = 585614.463899999973, 4502684.512600000016


def check(ok, what):
    if not ok:
        sys.exit(f"test_brooklyn.py: FAILED: {what}")


def stops(text, f, *a):
    """True when f(*a) stops with a message that holds `text`."""
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            f(*a)
    except SystemExit as e:
        check(text in str(e), f"'{text}' is not in the message: {e}")
        return True
    return False


# Two buildings on 5 x 7 cells: A of 3 cells (an L) and B of 1 cell. The
# open cell (1, 4) touches both and belongs to the larger number.
ROOFS = np.array([[0, 0, 0, 0, 0, 0, 0],
                  [0, 0, 1, 1, 0, 1, 0],
                  [0, 0, 1, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 0, 0]], dtype=bool)


def lacks(name, *modules):
    """True, with a line on the screen, when one of `modules` is not installed."""
    lost = [m for m in modules if importlib.util.find_spec(m) is None]
    if lost:
        print(f"test_brooklyn.py: {name} left out (no {', '.join(lost)})")
    return bool(lost)


def test_roofs():
    if lacks("test_roofs", "scipy"):
        return
    lab, ring, n = P.roof_groups(ROOFS)
    check(n == 2 and lab[1, 2] == 1 and lab[1, 5] == 2, "two buildings, numbered by row")
    check((ring == 1).sum() == 6 and (ring == 2).sum() == 4, "the open cells around each")
    check(ring[1, 4] == 2, "the shared cell belongs to the larger number")
    rain = np.ones(ROOFS.shape)
    rain[1, 2], rain[1, 3], rain[2, 2], rain[1, 5], rain[0, 2] = 2.0, 3.0, 4.0, 8.0, 5.0
    out = P.shed_roofs(rain, lab, ring, n)
    want = np.where(ring == 1, 1.0 + 9.0 / 6.0, np.where(ring == 2, 1.0 + 8.0 / 4.0, 1.0))
    want[0, 2] += 4.0
    want[ROOFS] = 0.0
    check(np.allclose(out, want, rtol=1e-14, atol=0), "each roof sheds its own rain")
    check(abs(out.sum() - rain.sum()) < 1e-12, "the rain is kept")
    factor, count, lost = P.roof_factor(ROOFS)
    check(count == 2 and lost == 0.0, "no roof without an open cell")
    check(np.allclose(P.shed_roofs(np.full(ROOFS.shape, 0.7), lab, ring, n), 0.7 * factor,
                      rtol=1e-14, atol=0), "uniform rain sheds as roof_factor")


def test_on_terrain():
    """3 rows x 4 columns of 2 m over 5 rows x 7 columns of 1 m: the grids
    share the lower left corner, so the first row and the last column of the
    1 m cells of the rain are cut."""
    rain = np.arange(12.0).reshape(3, 4)
    a = P.on_terrain(rain, 2, (5, 7))
    check(a.shape == (5, 7), "the shape of the terrain")
    check(a[-1].tolist() == [8, 8, 9, 9, 10, 10, 11], "the south row")
    check(a[:, 0].tolist() == [0, 4, 4, 8, 8], "the west column, one row cut in the north")
    check(stops("does not cover the terrain", P.on_terrain, rain, 2, (7, 7)), "too few rows")
    check(stops("does not cover the terrain", P.on_terrain, rain, 2, (5, 9)), "too few columns")


FACTS = {"crs": "EPSG:26918", "x0": repr(X0), "y0": repr(Y0), "nx": "12", "ny": "8",
         "cell": "1.0", "product": "PrecipRate", "start": "2021-09-01T21:00:00Z",
         "rain_cell": "4.0"}
INDEX = "# a comment\n0 a.asc\n120 b.asc\n600 a.asc  # held\n64800 end.asc   # no rain\n"


def rain_dir(folder, index=INDEX, **facts):
    (folder / "rain").mkdir(parents=True, exist_ok=True)
    text = "".join(f"{k} {v}\n" for k, v in {**FACTS, **facts}.items() if v is not None)
    # rain.txt gives the sources first and repeats no name with another value
    (folder / "rain.txt").write_text("# made\n" + text)
    (folder / "rain" / "index.txt").write_text(index)
    head = f"ncols 3\nnrows 2\nxllcorner {X0!r}\nyllcorner {Y0!r}\ncellsize 4\n"
    (folder / "rain" / "a.asc").write_text(head + "30 30 30\n30 30 30\n")
    (folder / "rain" / "b.asc").write_text(head + "60 60 60\n0 0 120\n")
    (folder / "rain" / "end.asc").write_text(head + "0 0 0\n0 0 0\n")
    return folder


def test_gridded_rain():
    with tempfile.TemporaryDirectory() as t:
        t = Path(t)
        facts, steps = P.read_gridded_rain(rain_dir(t / "r"), START, (8, 12), X0, Y0)
        check([(s[0], s[1], s[2].name) for s in steps]
              == [(0.0, 120.0, "a.asc"), (120.0, 480.0, "b.asc"), (600.0, 64200.0, "a.asc")],
              "the steps and their lengths; the last line only ends the rain")
        check(facts["product"] == "PrecipRate", "the facts")
        for i, (text, kw) in enumerate((
                ("not EPSG:26918", {"crs": "EPSG:32618"}),
                ("the corner is", {"x0": repr(X0 + 1.0)}),
                ("the corner is", {"y0": repr(Y0 - 1.0)}),
                ("the grids cover 11 x 8 m", {"nx": "11"}),
                ("the grids cover 24 x 16 m", {"cell": "2.0"}),
                ("not whole metres", {"rain_cell": "2.5"}),
                ("starts at 2021-09-01T17:00:00Z, not 2021-09-01T21:00:00Z",
                 {"start": "2021-09-01T17:00:00Z"}),
                ("no line 'start'", {"start": None}),
                ("no grid at time 0", {"index": "120 a.asc\n240 end.asc\n"}),
                ("no grid at time 0, or no end", {"index": "0 a.asc\n"}),
                ("do not increase", {"index": "0 a.asc\n240 b.asc\n240 end.asc\n"}),
                ("after the 18 h", {"index": "0 a.asc\n64920 end.asc\n"}))):
            d = rain_dir(t / f"bad{i}", **kw)
            check(stops(text, P.read_gridded_rain, d, START, (8, 12), X0, Y0), text)
        check(stops("rain.txt is missing", P.read_gridded_rain, t / "none", START, (8, 12), X0, Y0),
              "a folder that is not one of prepare_rain.py")
        facts, _ = P.read_gridded_rain(rain_dir(t / "nc", product=None), START, (8, 12), X0, Y0)
        check("product" not in facts, "rain of a NetCDF file has no product")
        good = P.read_asc(t / "r" / "rain" / "a.asc", optional=True)[0]
        P.check_rain_grid("a.asc", good, FACTS)
        for k, v in (("ncols", 4.0), ("nrows", 3.0), ("xllcorner", X0 + 1), ("yllcorner", Y0 - 1),
                     ("cellsize", 2.0)):
            check(stops(f"{k} is", P.check_rain_grid, "a.asc", {**good, k: v}, FACTS), k)
        P.check_rain_grid("a.asc", {**good, "ncols": 3.0}, {**FACTS, "nx": "11"})   # 11 m: 3 cells
        (t / "r" / "rain" / "index.txt").unlink()
        check(stops("index.txt is missing", P.read_gridded_rain, t / "r", START, (8, 12), X0, Y0),
              "no index")


def test_read_asc():
    with tempfile.TemporaryDirectory() as t:
        p = Path(t) / "g.asc"
        head = "ncols 2\nnrows 2\nxllcorner 0\nyllcorner 0\ncellsize 1\n"
        p.write_text(head + "-1 2\n3 4\n")
        check(P.read_asc(p, optional=True)[1].tolist() == [[-1, 2], [3, 4]], "five header lines")
        p.write_text(head + "NODATA_value -9999\n1 2\n3 4\n")
        for optional in (False, True):
            check(P.read_asc(p, optional)[1].tolist() == [[1, 2], [3, 4]], "six header lines")
        check(stops("is missing", P.read_asc, Path(t) / "none.asc"), "no file")
        p.write_text(head + "nan 2\n3 4\n")
        check(np.isnan(P.read_asc(p, optional=True)[1][0, 0]), "nan is a value, not a header")
        for text in ("", "1 2\n3 4\n"):
            p.write_text(text)
            check(stops("not an ESRI ASCII grid", P.read_asc, p, True), "no header")


def test_gauge_label():
    """Depths 1, 2, 3 ... mm labelled 17:00, 17:05 ...: with the label at the
    start of its 5 min the run opens with 1 mm, at the end with 2 mm."""
    with tempfile.TemporaryDirectory() as t:
        p = Path(t) / "g.csv"
        rows = [f"B,{START + dt.timedelta(minutes=5 * k):%Y-%m-%d %H:%M:%S} EDT,{k + 1},0\n"
                for k in range(217)]
        head = "station,datetime,precip_incremental [mm],x\n"
        p.write_text(head + "".join(rows))
        check(P.read_rain(p, START).tolist() == list(range(1, 217)), "start is the default")
        check(P.read_rain(p, START, "end").tolist() == list(range(2, 218)), "one record later")
        p.write_text(head + "".join(rows[:-1]))
        check(P.read_rain(p, START)[-1] == 216, "the last record is not needed")
        check(stops("no record at 2021-09-02 11:00:00", P.read_rain, p, START, "end"), "it is")


def test_split_run():
    for text, want in (("a:b", ["a", "b"]), ("a:b:radar rain", ["a", "b", "radar rain"]),
                       ("a:b:k: 1", ["a", "b", "k: 1"]), ("/x/a:/y/b:r", ["/x/a", "/y/b", "r"]),
                       ("C:\\t\\a:D:\\b:r", ["C:\\t\\a", "D:\\b", "r"]),
                       ("C:/a:b", ["C:/a", "b"]), ("a:C:/b", ["a", "C:/b"]), ("a", ["a"])):
        check(C.split_run(text) == want, f"{text} gives {C.split_run(text)}")


def made_case(t, *extra, storm="ida", sewer="none"):
    """prepare_brooklyn.py on a made terrain of 12 x 8 m with one roof of
    2 x 2 m; the basin is all but the west 2 m. Returns the case directory."""
    import rasterio
    import shapefile
    from rasterio.transform import from_origin
    gis, setup = t / "data" / "Data_NP_VB", t / "data" / "LISFLOOD_FP_Setup_Annis_et_al_2025"
    gis.mkdir(parents=True, exist_ok=True)
    setup.mkdir(parents=True, exist_ok=True)
    roof = np.zeros((8, 12), dtype=int)
    roof[2:4, 6:8] = 1
    head = (f"ncols 12\nnrows 8\nxllcorner {X0!r}\nyllcorner {Y0!r}\ncellsize 1\n"
            f"NODATA_value -9999\n")
    for name, a in (("dem_buildings_VB.dem", np.where(roof, -9999.0, 5.0)),
                    ("manning_VB.n.asc", np.full((8, 12), 0.013))):
        with open(setup / name, "w") as f:
            f.write(head)
            np.savetxt(f, a, fmt="%g")
    (setup / "NY_VB.bci").write_text(f"P1 {X0 + 3.5!r} {Y0 + 0.5!r} QFIX 999\n")
    for name, a in (("BuildingsBasinRaster.tif", roof), ("LAI_StudyBasin.tif", 0 * roof),
                    ("LC_Basin_Infiltration.tif", 0 * roof)):
        with rasterio.open(gis / name, "w", driver="GTiff", width=12, height=8, count=1,
                           dtype="float32", crs="EPSG:26918",
                           transform=from_origin(X0, Y0 + 8, 1.0, 1.0)) as d:
            d.write(a.astype("float32"), 1)
    with shapefile.Writer(str(gis / "Bacino")) as w:
        w.field("id", "N")
        x1, x2, y2 = X0 + 2, X0 + 12, Y0 + 8
        w.poly([[[x1, Y0], [x1, y2], [x2, y2], [x2, Y0], [x1, Y0]]])
        w.record(1)
    rows = [START + dt.timedelta(minutes=5 * k) for k in range(217)]
    (gis / "BKNYRD.csv").write_text(
        "station,datetime,precip_incremental [mm],x\n"
        + "".join(f"BKNYRD,{r:%Y-%m-%d %H:%M:%S} EDT,{'1.5' if k == 2 else '0'},0\n"
                  for k, r in enumerate(rows)))
    from pyproj import Transformer
    ll = Transformer.from_crs(26918, 4326, always_xy=True).transform(X0 + 3.0, Y0 + 5.0)
    kept, P.SENSORS = P.SENSORS, (("sensor8", "made", ll[0], ll[1]),)
    case, argv = t / "case", sys.argv
    sys.argv = ["prepare_brooklyn.py", str(t / "data"), str(case), storm, sewer, *extra]
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            P.main()
    finally:
        sys.argv, P.SENSORS = argv, kept
    return case


def read_case_rain(case):
    out = []
    for ln in (case / "rain" / "index.txt").read_text().split("\n"):
        w = ln.split()
        if w and w[0] != "#":
            a = 0.0 if w[1] == "zero.asc" else P.read_asc(case / "rain" / w[1], optional=True)[1]
            out.append((float(w[0]), a))
    return out


def test_whole_case():
    """The rain FLUME gets, on cells of 2 m, from both sources.

    Radar: 30 mm/h for 120 s, then b.asc for 480 s: 60 mm/h in the north 4 m;
    0 in the south, but 120 mm/h in its last 4 m. The roof is in the north
    (rows 2 and 3 of 1 m from the north): its 4 m2 of 60 mm/h go to the 8 open
    cells that touch it by a side, 30 mm/h more on each. On 2 m cells: two of
    the four cells of the 2 m cell above the roof touch it, 60 + 15."""
    if lacks("test_whole_case", "scipy", "rasterio", "shapefile", "pyproj"):
        return
    with tempfile.TemporaryDirectory() as t:
        t = Path(t)
        index = "0 a.asc\n120 b.asc\n600 end.asc\n1200 end.asc\n"
        case = made_case(t, "--rain", str(rain_dir(t / "radar", index=index)))
        rain = read_case_rain(case)
        check([r[0] for r in rain] == [0.0, 120.0, 600.0, 1200.0], "the times of the radar rain")
        want = np.zeros((4, 6))
        want[:2, 1:] = 60.0
        want[2:, 4:] = 120.0
        want[1, 3] = 0.0                         # the roof
        for j, i in ((0, 3), (1, 2), (1, 4), (2, 3)):
            want[j, i] += 15.0
        check(np.allclose(rain[1][1], want, rtol=1e-6, atol=1e-9), "the second radar grid")
        check(np.ndim(rain[2][1]) == 0, "a dry grid is the zero grid")
        info, gauges = C.read_case(case / "case.txt")
        # 30 mm/h x 120 s = 1 mm; the mean of b over the basin (80 m2) is
        # (60 x 40 + 120 x 16) / 80 = 54 mm/h, x 480 s = 7.2 mm
        check(info["gridded_rain_mm"] == "8.20" and info["basin_rain_mm"] == "8.20", "8.2 mm")
        check(info["rain_source"] == "PrecipRate" and info["rain_end"] == "1200", "the source")
        check("gauge_rain_mm" not in info, "no gauge depth in a radar case")
        basin = P.read_asc(case / "basin.asc", optional=True)[1]
        check(basin.tolist() == [[0, 1, 1, 1, 1, 1]] * 4, "basin.asc")
        t_s, mean = I.basin_rain(case, 4.0, 80.0)
        check(t_s.tolist() == [0.0, 120.0, 600.0, 1200.0]
              and np.allclose(mean, [30.0, 54.0, 0.0, 0.0], rtol=1e-6), "the mean of plot_ida.py")
        # design: 44 mm/h less after the roofs have shed, over each step's length
        case = made_case(t, "--rain", str(t / "radar"), sewer="design")
        less = read_case_rain(case)
        check(np.ndim(less[0][1]) == 2 and np.allclose(less[1][1][2:, 4:], 76.0, rtol=1e-6),
              "120 less 44 mm/h")
        check(abs(less[0][1][0, 0]) == 0.0 and abs(less[0][1][3, 1]) == 0.0, "never below 0")

        case = made_case(t)
        rain = read_case_rain(case)
        check(len(rain) == 217 and rain[2][0] == 600.0 and np.ndim(rain[1][1]) == 0,
              "the gauge's record of 5 min")
        want = np.zeros((4, 6))
        want[:, 1:] = 18.0                       # 1.5 mm in 5 min
        want[1, 3] = 0.0
        for j, i in ((0, 3), (1, 2), (1, 4), (2, 3)):
            want[j, i] += 4.5
        check(np.allclose(rain[2][1], want, rtol=1e-6), "the gauge rain")
        info, _ = C.read_case(case / "case.txt")
        check(info["gauge_rain_mm"] == "1.50" and info["rain_source"] == "gauge_BKNYRD"
              and info["gauge_label"] == "start", "the source of a gauge case")
        early = read_case_rain(made_case(t, "--gauge-label", "end"))
        check(np.array_equal(early[1][1], rain[2][1]) and np.ndim(early[2][1]) == 0,
              "the same grid 5 min earlier")
        check(C.read_case(case / "case.txt")[0]["gauge_label"] == "end", "the label in case.txt")

        bad = rain_dir(t / "neg", index=index)
        text = (bad / "rain" / "b.asc").read_text().replace("120", "-1")
        (bad / "rain" / "b.asc").write_text(text)
        check(stops("a rate below 0", made_case, t, "--rain", str(bad)), "a missing value")
        left = [n for n in ("brooklyn.inputs", "case.txt", "rain/index.txt") if (case / n).exists()]
        check(not left, f"a case that stopped cannot be run: {left}")
        off = rain_dir(t / "off", index=index, rain_cell="2.0")
        check(stops("not the", made_case, t, "--rain", str(off)), "grids of other cells")
        check(stops("must be start or end", made_case, t, "--gauge-label", "mid"), "a wrong label")
        check(stops("must be start or end", made_case, t, "--gauge-label"), "no label")
        check(stops("not for --rain", made_case, t, "--rain", str(t / "radar"), "--gauge-label",
                    "end"), "a label with --rain")
        check(stops("--rain needs a directory", made_case, t, "--rain"), "--rain alone")
        check(stops("the case directory", made_case, t, "--rain", str(t / "case")), "the same")
        check(stops("usage", made_case, t, "--rian", "x"), "an unknown option")


def plotfile(path, a, time):
    """A one-level plotfile of one box: max_depth `a`, rows from the south."""
    nj, ni = a.shape
    (path / "Level_0").mkdir(parents=True)
    box = f"((0,0,0) ({ni - 1},{nj - 1},0) (0,0,0))"
    (path / "Header").write_text(
        f"HyperCLaw-V1.1\n1\nmax_depth\n3\n{time}\n0\n0 0 0\n{ni} {nj} 1\n\n{box}\n")
    (path / "Level_0" / "Cell_H").write_text(
        f"1\n1\n1\n0\n(1 0\n{box}\n)\n1\nFabOnDisk: Cell_D_00000 0\n")
    fab = f"FAB ((8, (64 11 52 0 1 12 0 1023)),(8, (8 7 6 5 4 3 2 1))){box} 1\n"
    (path / "Level_0" / "Cell_D_00000").write_bytes(fab.encode() + a.astype("<f8").tobytes())


def test_scores_and_figure():
    """Both scripts on a made run: the measured depth is 0.5 m at 21:35 and
    the run has it 10 min later at 0.4 m. Rows of the tables carry the labels."""
    if lacks("test_scores_and_figure", "matplotlib"):
        return
    with tempfile.TemporaryDirectory() as t:
        t = Path(t)
        case, run = t / "case", t / "run"
        (case / "rain").mkdir(parents=True)
        (case / "case.txt").write_text(
            f"storm ida\nsewer inlets\nstart_edt 2021-09-01T17:00:00\nx0 {X0!r}\ny0 {Y0!r}\n"
            f"cell_m 100\ncols 3\nrows 2\nbasin_area_m2 24\nbasin_rain_mm 10\nstop_time 64800\n"
            f"gauge sensor8 made {X0 + 1:.2f} {Y0 + 1:.2f} bed 5 in_basin 1 moved 0\n")
        head = f"ncols 3\nnrows 2\nxllcorner {X0!r}\nyllcorner {Y0!r}\ncellsize 2\n"
        (case / "rain" / "index.txt").write_text("0 r.asc\n3600 zero.asc\n")
        (case / "rain" / "r.asc").write_text(head + "10 10 10\n10 10 10\n")
        (case / "basin.asc").write_text(head + "1 1 1\n1 1 1\n")
        (case / "buildings.asc").write_text(head + "0 0 1\n0 0 0\n")
        # rows from the south; the 9 m are on the building (north-east)
        depth = np.array([[0.4, 0.0, 0.0], [0.2, 0.6, 9.0]])
        plotfile(run / "flood00100", depth, 64800.0)
        secs = np.array([0.0, 16500.0, 17100.0, 17700.0, 64800.0])
        g = np.zeros((5, 6))
        g[:, 1], g[2, 2] = secs, 0.4
        np.savetxt(run / "gauge_sensor8.txt", g)
        (run / "water_balance.txt").write_text("# step time stored rain\n9 64800 0.24 0.24\n")
        inch = 0.5 / 0.0254
        (t / "events.csv").write_text(
            "sensor_id,flood_start_time,flood_profile_depth_inches,flood_profile_time_secs\n"
            f'made,2021-09-02T01:25:00,"[0, {inch!r}, 0]","[0, 600, 1200]"\n')
        (t / "flash.csv").write_text(
            "time_utc,CREST_UNITQ_max,SAC_UNITQ_max,FFG01H_max\n"
            "2021-09-02T01:20:00Z,10,2,90\n2021-09-02T01:30:00Z,20,3,100\n")

        def said(f, *a):
            kept, sys.argv = sys.argv, ["x", *map(str, a)]
            out = io.StringIO()
            try:
                with contextlib.redirect_stdout(out):
                    f()
            finally:
                sys.argv = kept
            return out.getvalue()
        text = said(C.main, t / "events.csv", t / "a.png", f"{case}:{run}:radar rain")
        check("| ida | radar rain | sensor8 | 0.50 | 0.40 |" in text and "| -0.10 | +10 |" in text,
              "the label, the peaks and the errors of compare_brooklyn.py")
        check("| ida | radar rain | 10.0 | 10.0 |" in text, "the label in the balance")
        check("| ida | inlets | sensor8 |" in said(C.main, t / "events.csv", t / "a.png",
                                                  f"{case}:{run}"), "the sewer without a label")
        # the 20 minutes above 0: a triangle of 0.5 m measured, one of 0.4 m
        # 10 min later simulated: the bias of minutes 1 to 19
        text = said(C.main, t / "events.csv", t / "a.png", f"{case}:{run}")
        check("| ida | inlets | sensor8 | 19 | -0.45 | 0.278 | -0.168 |" in text, "the event alone")
        kept = (run / "water_balance.txt").read_text()
        for rain, ok in (("0.2404", True), ("0.241", False)):
            (run / "water_balance.txt").write_text(f"# step time stored rain\n9 64800 0.24 {rain}\n")
            for f, a in ((C.main, ()), (I.main, (t / "flash.csv",))):
                got = stops("the run is not of this case", said, f, t / "events.csv", *a,
                            t / "c.png", f"{case}:{run}:r")
                check(got != ok, f"{rain} m3 of rain against 10 mm")
        (run / "water_balance.txt").write_text(kept)
        from matplotlib.axes import Axes
        drawn, imshow = [], Axes.imshow

        def spy(self, a, *args, **kw):
            drawn.append((np.ma.filled(a, -1.0), kw))
            return imshow(self, a, *args, **kw)
        Axes.imshow = spy
        try:
            text = said(I.main, t / "events.csv", t / "flash.csv", t / "b.png",
                        f"{case}:{run}:radar")
        finally:
            Axes.imshow = imshow
        check(drawn[-1][0].tolist() == [[0.2, 0.6, -1.0], [0.4, -1.0, -1.0]]
              and drawn[-1][1].get("origin", "upper") == "upper", "the map is drawn north up")
        check((t / "b.png").stat().st_size > 10000, "the figure")
        for line in ("flood guidance (100 %) | 21:30 |", "highest CREST unit flow, 20.0 m3/s/km2 "
                     "| 21:30 |", "| measured | 21:28 | 21:31 | 21:35 | 0.50 m | 21:35 |",
                     "0.40 m | 21:45 |", "| radar (ha of 5.0) | 3.00 | 2.00 | 1.00 | 0.00 |"):
            check(line in text, f"'{line}' in {text}")
        info, _ = C.read_case(case / "case.txt")
        check(I.largest_depth(run, info, 64800.0).tolist() == depth[::-1].tolist(),
              "the map has its north row first")
        check(stops("before the end of the run", I.largest_depth, run, info, 70000.0), "a short run")
        check(stops("not those of its case", I.largest_depth, run, {**info, "cols": "4"}, 64800.0),
              "a run of another grid")


def test_plot_helpers():
    t = [START + dt.timedelta(minutes=k) for k in range(4)]
    check(I.first_time(t, [0.1, 0.3, 0.2, 0.5], 0.3) == t[1], "the first time at the level")
    check(I.first_time(t, [np.nan, 0.1, 0.2, 0.2], 0.3) is None, "never")
    d = np.array([[0.1, 0.2], [0.6, 5.0]])
    ground = np.array([[True, True], [True, False]])
    check(I.deeper_than(d, ground, 4.0) == [8e-4, 4e-4, 4e-4, 0.0], "areas in ha, above the level")
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "flash.csv"
        p.write_text("# a\n# b\ntime_utc,CREST_UNITQ_max,SAC_UNITQ_max,FFG01H_max\n"
                     "2021-09-02T01:50:00Z,36.1,6.3,115\n2021-09-02T02:00:00Z,,6.4,130\n")
        when, v = I.read_flash(p)
        check(when[0] == dt.datetime(2021, 9, 1, 21, 50), "UTC to EDT")
        check(v["CREST_UNITQ_max"][0] == 36.1 and np.isnan(v["CREST_UNITQ_max"][1]), "an empty field")
        p.write_text("time_utc,CREST_UNITQ_max\n2021-09-02T01:50:00Z,36.1\n")
        check(stops("lacks one of", I.read_flash, p), "a table without a product")
        for n in ("flood00000", "flood99999", "flood100000", "flood_old"):
            (Path(tmp) / n).mkdir()
        check(I.last_plotfile(Path(tmp)).name == "flood100000", "the last plotfile by its step")
        p.write_text("time_utc,CREST_UNITQ_max,SAC_UNITQ_max,FFG01H_max\n"
                     "2021-09-02T01:50:00Z,36.1,,115\n")
        check(stops("has no value", I.read_flash, p), "a product with no value")
        (Path(tmp) / "flood100000" / "Header").write_text("HyperCLaw-V1.1\n")
        info = {"rows": "1", "cols": "1"}
        check(stops("flood100000", I.largest_depth, Path(tmp), info, 1.0), "a damaged plotfile")
        check(stops("no plotfile", I.last_plotfile, Path(tmp) / "flood_old"), "no plotfile")


def main():
    for f in (test_roofs, test_on_terrain, test_gridded_rain, test_read_asc, test_gauge_label,
              test_split_run, test_whole_case, test_scores_and_figure, test_plot_helpers):
        f()
    print("test_brooklyn.py: all passed")


if __name__ == "__main__":
    main()
