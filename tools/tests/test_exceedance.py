"""Tests of the maps of `run_scenarios.py exceedance`.

The members are hand-made plotfiles whose largest depth is known in every
cell, so each fraction is worked out by hand here; every GeoTIFF is read
back with rasterio, so the file is skipped without it. The tests of the
fractions and of the options that need numpy alone are in
test_run_scenarios.py. FLUME is not run.
Run from the repository: python3 -m pytest tools/tests
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

rasterio = pytest.importorskip("rasterio")

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from flume_prep import exceedance as ex  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402

import run_scenarios as rs  # noqa: E402
from test_prepare_gauges import write_plotfile  # noqa: E402
import test_run_scenarios as trs  # noqa: E402

QUIET = trs.QUIET

CRS = "EPSG:26914"
X0, Y0, DX = 720000.0, 4787000.0, 4.0
# the largest depth (m) of each member, rows from the south, 2 rows of 3 cells;
# the newest member first. Cell (0, 0): 0.3 exactly in the newest, dry in the rest.
DEPTHS = [
    [[0.3, 0.5, 2.0], [0.0, 0.31, 1.5]],      # m12
    [[0.0, 0.2, 2.0], [0.0, 0.10, 0.9]],      # m11
    [[0.0, 0.2, 2.0], [0.0, 0.40, 1.0]],      # m10
    [[0.0, 0.2, 2.0], [0.0, 0.10, 0.2]],      # m09
]
NAMES = ("m12", "m11", "m10", "m09")


def finish(folder, depth, step=10, lo=(X0, Y0), cell=DX, prefix="plt", size=8, time=100.0):
    """The files of a finished run with flood maps: run.out, run.hash and the
    plotfile of its last step."""
    d = np.array(depth, dtype=float)
    fields = {"depth": d * 0.5, "max_depth": d}
    write_plotfile(folder / f"{prefix}{step:05d}", fields, time=time, lo=lo, cell=cell,
                   size=size)
    (folder / "asset_levels.txt").write_text("# Asset levels\n" + trs.ASSETS_HEAD)
    (folder / "run.out").write_text(f"start\nFLUME: {step} step(s), time 100 s\n")
    (folder / "run.hash").write_text((folder / "inputs.hash").read_text())


def members(tmp_path, weights=None, depths=DEPTHS, **how):
    head = "name,group" + ("" if weights is None else ",weight")
    rows = [f"{n},hrrr" + ("" if weights is None else f",{w}")
            for n, w in zip(NAMES, weights or NAMES)]
    rs.write(trs.setup(tmp_path, head + "\n" + "\n".join(rows) + "\n"), **QUIET)
    out = tmp_path / "out"
    for n, d in zip(NAMES, depths):
        finish(out / n, d, **how)
    return out


def exceed(out, *extra, depth=("0.3", "1"), crs=("--crs", CRS)):
    lines = []
    rs.exceedance(rs.parse(["exceedance", "--out", str(out), "--depth", *depth, *crs,
                            *extra]), log=lines.append)
    return lines


def read(path):
    with rasterio.open(path) as r:
        return r.read(1), r.crs, r.transform, r.nodata, r.tags()


def test_maps_of_equal_members_by_hand(tmp_path):
    out = members(tmp_path)
    lines = exceed(out)
    folder = out / "exceedance" / "hrrr"
    assert lines == [f"run_scenarios.py: 2 maps of 1 group(s): {out / 'exceedance'}"]
    assert sorted(p.name for p in folder.iterdir()) == [
        "depth_above_0.3m.tif", "depth_above_1m.tif", "exceedance.txt"]
    got, crs, tr, nodata, tags = read(folder / "depth_above_0.3m.tif")
    # north first: the row j = 1 of DEPTHS is the first of the file
    assert got.dtype == np.float32 and got.shape == (2, 3)
    assert (got == np.array([[0.0, 0.5, 0.75], [0.0, 0.25, 1.0]], dtype=np.float32)).all()
    assert crs.to_epsg() == 26914 and nodata == -9999.0
    assert (tr.a, tr.e, tr.c, tr.f) == (DX, -DX, X0, Y0 + 2 * DX)
    assert (tags["depth_m"], tags["group"], tags["runs"], tags["weight_sum"]) == \
        ("0.3", "hrrr", "4", "4.0")
    got, *_, tags = read(folder / "depth_above_1m.tif")
    assert (got == np.array([[0.0, 0.0, 0.25], [0.0, 0.0, 1.0]], dtype=np.float32)).all()
    assert tags["depth_m"] == "1.0" and tags["map"] == "depth_above_1m"
    rec = (folder / "exceedance.txt").read_text().splitlines()
    assert rec[1:] == [
        f"out {out}", "group hrrr", f"crs {CRS}", f"x0 {X0!r}", f"y0 {Y0!r}",
        f"x1 {X0 + 3 * DX!r}", f"y1 {Y0 + 2 * DX!r}", "nx 3", "ny 2", "dx 4.0", "dy 4.0",
        "nodata -9999.0", "runs 4", "weight_sum 4.0", "effective_runs 4.0",
        "# run weight share plotfile time_s",
        "run m12 1.0 0.25 m12/plt00010 100.0", "run m11 1.0 0.25 m11/plt00010 100.0",
        "run m10 1.0 0.25 m10/plt00010 100.0", "run m09 1.0 0.25 m09/plt00010 100.0",
        "# map depth_m cells_above_0 cells_at_1 largest_fraction",
        "map depth_above_0.3m.tif 0.3 4 1 1.0", "map depth_above_1m.tif 1.0 2 1 1.0"]


def test_maps_of_weighted_members_by_hand(tmp_path):
    out = members(tmp_path, (4, 3, 2, 1))
    exceed(out)
    folder = out / "exceedance" / "hrrr"
    f32 = np.float32
    got = read(folder / "depth_above_0.3m.tif")[0]
    assert (got == np.array([[0.0, 0.6, 0.9], [0.0, 0.4, 1.0]], dtype=f32)).all()
    got = read(folder / "depth_above_1m.tif")[0]
    assert (got == np.array([[0.0, 0.0, 0.4], [0.0, 0.0, 1.0]], dtype=f32)).all()
    rec = (folder / "exceedance.txt").read_text()
    assert "weight_sum 10.0\n" in rec and "run m12 4.0 0.4 m12/plt00010 100.0\n" in rec
    # the record counts the float32 values of the file: 0.4 is 0.4000000059604645 there
    assert "map depth_above_1m.tif 1.0 2 1 1.0\n" in rec
    # (4 + 3 + 2 + 1)^2 / (16 + 9 + 4 + 1) = 100 / 30
    eff = [ln for ln in rec.splitlines() if ln.startswith("effective_runs ")]
    assert len(eff) == 1 and float(eff[0].split()[1]) == pytest.approx(100 / 30, rel=1e-14)
    # another depth into the same folder: the maps of before do not stay
    exceed(out, depth=("0.25",))
    assert sorted(p.name for p in folder.iterdir()) == ["depth_above_0.25m.tif",
                                                        "exceedance.txt"]
    got = read(folder / "depth_above_0.25m.tif")[0]
    assert (got == np.array([[0.0, 0.6, 0.9], [0.4, 0.4, 1.0]], dtype=f32)).all()


def test_single_precision_run_and_another_prefix(tmp_path):
    out = members(tmp_path, prefix="map", size=4, step=123456)
    with pytest.raises(PrepError, match=r"scenario m12: no plotfile .*plt123456 of its last "
                                        r"step \(--plot-file plt"):
        exceed(out)
    exceed(out, "--plot-file", "map")
    got = read(out / "exceedance" / "hrrr" / "depth_above_1m.tif")[0]
    assert (got == np.array([[0.0, 0.0, 0.25], [0.0, 0.0, 1.0]], dtype=np.float32)).all()
    # the newest member holds float32(0.3) in cell (0, 0), which is 0.30000001192...:
    # the depth 0.3 is rounded to float32 too, so that cell is not above it, as in a
    # double-precision run; 0.31 and 0.5 are above
    assert float(np.float32(0.3)) > 0.3
    got = read(out / "exceedance" / "hrrr" / "depth_above_0.3m.tif")[0]
    assert (got == np.array([[0.0, 0.5, 0.75], [0.0, 0.25, 1.0]], dtype=np.float32)).all()
    assert "run m12 1.0 0.25 m12/map123456 100.0\n" in \
        (out / "exceedance" / "hrrr" / "exceedance.txt").read_text()


def test_the_record_counts_the_values_of_the_file(tmp_path):
    """Weights 1, 1e-9, 1e-9, 1e-9: every cell the newest member has above 0.3 m
    holds at least 1 / (1 + 3e-9), which is 1 in float32 and below 1 in float64.
    Only cell (2, 0) is above in all four. The file holds 1 in the four cells, and
    so the record counts 4 cells at 1, not the 1 of the float64 values."""
    out = members(tmp_path, (1, 1e-9, 1e-9, 1e-9))
    exceed(out, depth=("0.3",))
    folder = out / "exceedance" / "hrrr"
    assert 1 / (1 + 3e-9) < 1.0 and np.float32(1 / (1 + 3e-9)) == 1.0
    got = read(folder / "depth_above_0.3m.tif")[0]
    assert (got == np.array([[0.0, 1.0, 1.0], [0.0, 1.0, 1.0]], dtype=np.float32)).all()
    assert "map depth_above_0.3m.tif 0.3 4 4 1.0\n" in (folder / "exceedance.txt").read_text()


def test_main_writes_the_maps(tmp_path, capsys):
    out = members(tmp_path)
    rs.main(["exceedance", "--out", str(out), "--depth", "1", "--crs", CRS])
    assert capsys.readouterr().out == (
        f"run_scenarios.py: 1 maps of 1 group(s): {out / 'exceedance'}\n")
    assert (out / "exceedance" / "hrrr" / "depth_above_1m.tif").is_file()
    with pytest.raises(SystemExit, match="run_scenarios.py: --crs"):
        rs.main(["exceedance", "--out", str(out), "--depth", "1", "--crs", "EPSG:4326"])


def test_runs_of_different_lengths_stop(tmp_path):
    out = members(tmp_path)
    shutil.rmtree(out / "m10" / "plt00010")
    finish(out / "m10", DEPTHS[2], time=90.0)
    with pytest.raises(PrepError, match=r"group hrrr: scenario m10 ended at 90.0 s "
                                        r"\(plt00010\), scenario m12 at 100.0 s"):
        exceed(out)
    assert not (out / "exceedance").exists()
    # round-off of the last step is not a different length
    shutil.rmtree(out / "m10" / "plt00010")
    finish(out / "m10", DEPTHS[2], time=100.0 * (1 + 1e-12))
    exceed(out)


def test_maps_of_groups_no_longer_there_are_removed(tmp_path):
    out = members(tmp_path)
    exceed(out)
    root = out / "exceedance"
    (root / "hrrr" / "notes.txt").write_text("mine\n")
    (root / "keep").mkdir()
    (root / "keep" / "depth_above_1m.tif").write_text("no record beside it\n")
    # the same runs under another group name
    table = (tmp_path / "s.csv").read_text().replace(",hrrr", ",lagged")
    rs.write(trs.setup(tmp_path, table), **QUIET)
    for n in NAMES:                          # run again: the decks name their group
        (out / n / "run.hash").write_text((out / n / "inputs.hash").read_text())
    exceed(out)
    assert sorted(p.relative_to(root).as_posix() for p in root.rglob("*")) == [
        "hrrr", "hrrr/notes.txt", "keep", "keep/depth_above_1m.tif", "lagged",
        "lagged/depth_above_0.3m.tif", "lagged/depth_above_1m.tif", "lagged/exceedance.txt"]
    (root / "hrrr" / "notes.txt").unlink()
    (root / "hrrr" / "exceedance.txt").write_text("old\n")
    exceed(out)                              # an old folder with only its maps goes whole
    assert sorted(p.name for p in root.iterdir()) == ["keep", "lagged"]


def test_rasters_gives_the_system_and_checks_the_grid(tmp_path):
    out = members(tmp_path)
    r = tmp_path / "rasters.txt"
    r.write_text(f"crs {CRS}\nx0 {X0!r}\ny0 {Y0!r}\nnx 3\nny 2\ncell {DX!r}\n")
    exceed(out, crs=("--rasters", str(r)))
    assert read(out / "exceedance" / "hrrr" / "depth_above_1m.tif")[1].to_epsg() == 26914
    r.write_text(f"crs {CRS}\nx0 {X0 + 4!r}\ny0 {Y0!r}\nnx 3\nny 2\ncell {DX!r}\n")
    with pytest.raises(PrepError, match="plt00010: 3 x 2 cells .* not the grid of --rasters"):
        exceed(out, crs=("--rasters", str(r)))
    with pytest.raises(PrepError, match="--crs"):
        exceed(out, crs=("--crs", "EPSG:4326"))


def test_runs_that_are_not_ready_stop(tmp_path):
    out = members(tmp_path)
    (out / "m10" / "run.out").write_text("amrex::Abort\n")
    with pytest.raises(PrepError, match=r"1 scenario\(s\) did not finish: m10"):
        exceed(out)
    (out / "m10" / "run.out").write_text("FLUME: 10 step(s), time 100 s\n")
    (out / "m11" / "run.hash").write_text("other\n")
    with pytest.raises(PrepError, match=r"1 scenario\(s\) changed since they ran.*: m11;"):
        exceed(out)
    assert not (out / "exceedance").exists()


def test_members_must_share_the_grid_and_hold_the_map(tmp_path):
    out = members(tmp_path)
    plt = out / "m10" / "plt00010"
    shutil.rmtree(plt)
    write_plotfile(plt, {"max_depth": np.zeros((2, 3))}, lo=(X0, Y0), cell=5.0)
    with pytest.raises(PrepError, match="group hrrr: scenario m10 is on 3 x 2 cells .*scenario "
                                        "m12 on 3 x 2 cells .*must be on one grid"):
        exceed(out)
    shutil.rmtree(plt)
    write_plotfile(plt, {"max_depth": np.zeros((2, 4))}, lo=(X0, Y0), cell=DX)
    with pytest.raises(PrepError, match="scenario m10 is on 4 x 2 cells"):
        exceed(out)
    shutil.rmtree(plt)
    write_plotfile(plt, {"depth": np.zeros((2, 3))}, lo=(X0, Y0), cell=DX)
    with pytest.raises(PrepError, match=r"plt00010: no max_depth \(run with "
                                        r"flume.flood_maps = 1\)"):
        exceed(out)
    shutil.rmtree(plt)
    bad = np.zeros((2, 3))
    bad[1, 2] = np.nan
    write_plotfile(plt, {"max_depth": bad}, lo=(X0, Y0), cell=DX)
    with pytest.raises(PrepError, match=r"max_depth is not finite in cell \(2, 1\)"):
        exceed(out)
    assert not (out / "exceedance").exists()


def test_sites_get_their_own_maps(tmp_path):
    rs.write(trs.sites_setup(tmp_path, "name,weight\nr1,3\nr2,1\n", trs.SITES), **QUIET)
    out = tmp_path / "out"
    # site A on 3 x 2 cells, site B on 2 x 1: each site its own grid
    finish(out / "A" / "r1", DEPTHS[0])
    finish(out / "A" / "r2", DEPTHS[1])
    finish(out / "B" / "r1", [[0.0, 0.5]], lo=(X0 + 100, Y0))
    finish(out / "B" / "r2", [[0.4, 0.5]], lo=(X0 + 100, Y0))
    r = tmp_path / "rasters.txt"
    r.write_text(f"crs {CRS}\nx0 {X0!r}\ny0 {Y0!r}\nnx 3\nny 2\ncell {DX!r}\n")
    with pytest.raises(PrepError, match="--rasters .*: not with sites"):
        exceed(out, crs=("--rasters", str(r)))
    lines = exceed(out, depth=("0.3",))
    assert lines == [f"run_scenarios.py: 2 maps of 2 group(s): {out / 'exceedance'}"]
    f32 = np.float32
    got, _, tr, _, tags = read(out / "exceedance" / "A" / "all" / "depth_above_0.3m.tif")
    assert (got == np.array([[0.0, 0.75, 1.0], [0.0, 0.75, 1.0]], dtype=f32)).all()
    assert tags["site"] == "A" and tr.c == X0
    got, _, tr, _, tags = read(out / "exceedance" / "B" / "all" / "depth_above_0.3m.tif")
    assert (got == np.array([[0.25, 1.0]], dtype=f32)).all()
    assert tags["site"] == "B" and tr.c == X0 + 100
    assert "site B\n" in (out / "exceedance" / "B" / "all" / "exceedance.txt").read_text()
