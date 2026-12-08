"""Tests of tools/prepare_burn.py --source flare on synthetic FLARE fire plotfiles.

Each plotfile is written here with the parts of FLARE's WriteFirePlotfile
that the reader uses (one level, one cell in z, the fire grid's position in
the Header with AMReX's trailing spaces, a FAB per box), with the fuel load of every cell chosen so that its fraction consumed,
and so its class, is known by hand. No FLARE run, no network.
Run from the repository: python3 -m pytest tools/tests
"""
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

from flume_prep import burn, plotfile  # noqa: E402
from flume_prep.grid import Grid, PrepError, read_asc  # noqa: E402

import prepare_burn  # noqa: E402

CRS = "EPSG:26911"
T = (0.25, 0.5, 0.75)
W0 = 2.0                                     # kg/m2: w_end = W0 (1 - f), exact for these f
#: a fraction consumed inside each class, and one on each threshold
INSIDE = (0.125, 0.375, 0.625, 0.875)
ON = (0.0, 0.25, 0.5, 0.75)


def fire_plotfile(path, fuel, time, lo=(0.0, 0.0), cell=(5.0, 5.0), boxes=None, size=8,
                  others=("fire_phi", "fire_ros")):
    """A FLARE fire plotfile with `fuel` (array [j, i] from the south) as fire_fuel_load
    beside `others` (filled with j + i), in boxes ((i0, j0), (i1, j1))."""
    nj, ni = fuel.shape
    fields = {n: np.add.outer(np.arange(nj), np.arange(ni)).astype(float) for n in others}
    fields["fire_fuel_load"] = np.asarray(fuel, float)
    names = list(fields)
    boxes = boxes or [((0, 0), (ni - 1, nj - 1))]
    (path / "Level_0").mkdir(parents=True)
    hi = (lo[0] + ni * cell[0], lo[1] + nj * cell[1])
    (path / "Header").write_text(
        "HyperCLaw-V1.1\n" + f"{len(names)}\n" + "".join(n + "\n" for n in names)
        + f"3\n{time!r}\n0\n{lo[0]!r} {lo[1]!r} 0 \n{hi[0]!r} {hi[1]!r} 1 \n\n"
        + f"((0,0,0) ({ni - 1},{nj - 1},0) (0,0,0))\n0\n{cell[0]!r} {cell[1]!r} 1\n0\n0\n")
    order = " ".join(map(str, range(size, 0, -1)))
    kind = "<" + ("f8" if size == 8 else "f4")
    raw, offsets = b"", []
    for (i0, j0), (i1, j1) in boxes:
        offsets.append(len(raw))
        raw += (f"FAB (({size}, (64 11 52 0 1 12 0 1023)),({size}, ({order})))"
                f"(({i0},{j0},0) ({i1},{j1},0) (0,0,0)) {len(names)}\n").encode()
        raw += np.stack([fields[n][j0:j1 + 1, i0:i1 + 1] for n in names]).astype(kind).tobytes()
    (path / "Level_0" / "Cell_D_00000").write_bytes(raw)
    (path / "Level_0" / "Cell_H").write_text(
        f"1\n1\n{len(names)}\n0\n({len(boxes)} 0\n"
        + "".join(f"(({a[0]},{a[1]},0) ({b[0]},{b[1]},0) (0,0,0))\n" for a, b in boxes)
        + ")\n" + "".join(f"FabOnDisk: Cell_D_00000 {o}\n" for o in offsets))
    return path


def pair(tmp_path, frac, w0=W0, **kw):
    """Plotfiles at 0 s (load w0) and 600 s (load w0 (1 - frac)); frac [j, i] from the south."""
    frac = np.asarray(frac, float)
    w0 = np.broadcast_to(np.asarray(w0, float), frac.shape)
    first = fire_plotfile(tmp_path / "plt_fire_00000", w0, 0.0, **kw)
    last = fire_plotfile(tmp_path / "plt_fire_04800", w0 * (1.0 - frac), 600.0, **kw)
    return first, last


def cli(tmp_path, first, last, *extra, offset=("0", "0"), grid=("0", "0", "4", "4", "10"),
        thresholds=T):
    x0, y0, nx, ny, dx = grid
    return ["--crs", CRS, "--lower", x0, y0, "--cells", nx, ny, "--cell", dx,
            "--out", str(tmp_path / "out"), "--source", "flare", "--severity", str(last),
            "--initial", str(first), "--offset", *offset,
            "--thresholds", *map(repr, thresholds), *extra]


def classes(grid, first, last, offset=(0.0, 0.0), thresholds=T):
    cls, how, info = burn.flare_classes(grid, last, first, offset, thresholds)
    return cls, how, info


# ------------------------------------------------------------------ the fraction

def test_fraction_consumed_by_cell(tmp_path):
    w0 = np.array([[2.0, 4.0, 0.0], [1.0, 3.0, 0.5]])
    w1 = np.array([[0.5, 4.0, 0.0], [0.0, 0.75, 0.125]])
    first = fire_plotfile(tmp_path / "a", w0, 0.0)
    last = fire_plotfile(tmp_path / "b", w1, 30.0)
    f, info = burn.flare_fraction(last, first)
    assert f.tolist() == [[0.75, 0.0, 0.0], [1.0, 0.75, 0.75]]
    assert info["no_fuel"] == 1
    assert info["shape"] == (2, 3) and info["cell"] == (5.0, 5.0)
    assert info["time_initial"] == 0.0 and info["time_final"] == 30.0


def test_threshold_takes_the_higher_class_and_no_fuel_is_unburned(tmp_path):
    # 4 x 2 fire cells of 10 m on a 10 m grid: one cell each
    frac = np.array([ON, INSIDE])               # south row on the thresholds
    first, last = pair(tmp_path, frac, cell=(10.0, 10.0))
    cls, how, _ = classes(Grid(CRS, 0.0, 0.0, 4, 2, 10.0), first, last)
    assert how == "class of the largest area"
    assert cls.tolist() == [[0, 1, 2, 3], [0, 1, 2, 3]]     # north row first
    w0 = np.array([[0.0, 2.0], [0.0, 2.0]])     # a column with no fuel at all
    first = fire_plotfile(tmp_path / "z0", w0, 0.0, cell=(10.0, 10.0))
    last = fire_plotfile(tmp_path / "z1", w0 * 0.0, 9.0, cell=(10.0, 10.0))
    cls, _, info = classes(Grid(CRS, 0.0, 0.0, 2, 2, 10.0), first, last)
    assert cls.tolist() == [[0, 3], [0, 3]] and info["no_fuel"] == 2


def test_finer_grid_takes_the_fire_cell_of_its_centre(tmp_path):
    # fire cells of 20 m, grid of 10 m: each fire cell holds 2 x 2 centres
    want = np.array([[3, 2, 1, 0], [0, 1, 2, 3]])           # north row first
    frac = np.array([[INSIDE[c] for c in row] for row in want[::-1]])
    first, last = pair(tmp_path, frac, cell=(20.0, 20.0))
    cls, how, info = classes(Grid(CRS, 0.0, 0.0, 8, 4, 10.0), first, last)
    assert how == "cell that holds the centre"
    assert (cls == np.kron(want, np.ones((2, 2), int))).all()
    assert info["inside"] == {0: 2, 1: 2, 2: 2, 3: 2}


def test_coarser_grid_takes_the_class_of_the_largest_area(tmp_path):
    # fire cells of 5 m, grid of 10 m: three fire cells of the cell's class
    # and one of the next under each grid cell
    want = np.array([[0, 1], [2, 3]])                      # north row first
    frac = np.empty((4, 4))
    for r in range(2):
        for c in range(2):
            k = want[r, c]
            rows = slice(2 * (1 - r), 2 * (1 - r) + 2)     # frac is south row first
            frac[rows, 2 * c:2 * c + 2] = INSIDE[k]
            frac[2 * (1 - r), 2 * c] = INSIDE[(k + 1) % 4]
    first, last = pair(tmp_path, frac)
    cls, how, _ = classes(Grid(CRS, 0.0, 0.0, 2, 2, 10.0), first, last)
    assert how == "class of the largest area"
    assert cls.tolist() == want.tolist()


def test_cells_longer_in_y_than_in_x(tmp_path):
    # fire cells 5 m x 20 m under a 10 m grid: x coarser, y finer; each grid
    # row of two cells lies in one fire row of four cells
    want = np.array([[1, 2], [1, 2], [3, 0], [3, 0]])
    frac = np.array([[INSIDE[3]] * 2 + [INSIDE[0]] * 2,      # south fire row
                     [INSIDE[1]] * 2 + [INSIDE[2]] * 2])
    first, last = pair(tmp_path, frac, cell=(5.0, 20.0))
    cls, _, info = classes(Grid(CRS, 0.0, 0.0, 2, 4, 10.0), first, last)
    assert cls.tolist() == want.tolist()
    # on a grid 25 m high only the south fire row has its centre (y = 10) inside
    _, _, info = classes(Grid(CRS, 0.0, 0.0, 2, 2, 10.0), first, last)
    assert info["inside"] == {0: 2, 3: 2}


def test_strips_longer_than_a_grid_cell_take_the_largest_area(tmp_path):
    # fire cells 1 m x 200 m under a 10 m grid: x finer, y much coarser. In
    # each grid cell 8 of 10 strips are class 3, the 2 under its centre class 0
    frac = np.array([[INSIDE[3]] * 4 + [INSIDE[0]] * 2 + [INSIDE[3]] * 4])
    first, last = pair(tmp_path, frac, cell=(1.0, 200.0))
    cls, how, _ = classes(Grid(CRS, 0.0, 0.0, 1, 3, 10.0), first, last)
    assert how == "class of the largest area"
    assert cls.tolist() == [[3], [3], [3]]


def test_only_the_fuel_load_is_kept(tmp_path):
    p = fire_plotfile(tmp_path / "a", np.full((2, 3), 2.0), 0.0)
    head, fields = plotfile.read(p, "FLARE fire", only=[burn.FLARE_VAR])
    assert list(fields) == ["fire_fuel_load"] and (fields["fire_fuel_load"] == 2.0).all()
    _, fields = plotfile.read(p)
    assert list(fields) == ["fire_phi", "fire_ros", "fire_fuel_load"]
    assert fields["fire_ros"].tolist() == [[0, 1, 2], [1, 2, 3]]


def test_other_vismf_header_versions_stop(tmp_path):
    p = fire_plotfile(tmp_path / "a", np.ones((2, 2)), 0.0)
    h = p / "Level_0" / "Cell_H"
    h.write_text("2" + h.read_text()[1:])
    with pytest.raises(PrepError, match="VisMF header version 2, not 1"):
        plotfile.read(p, "FLARE fire")


def test_offset_places_the_fire_grid(tmp_path):
    frac = np.array([[INSIDE[c] for c in (0, 1, 2, 3)]] * 4)
    first, last = pair(tmp_path, frac, cell=(10.0, 10.0))
    x0, y0 = 384000.0, 3780000.0
    cls, _, _ = classes(Grid(CRS, x0 + 10.0, y0, 2, 4, 10.0), first, last, offset=(x0, y0))
    assert cls.tolist() == [[1, 2]] * 4
    # without the offset the grid lies far from the fire grid
    with pytest.raises(PrepError, match="FLARE fire grid .*moved by --offset.*does not cover"):
        classes(Grid(CRS, x0 + 10.0, y0, 2, 4, 10.0), first, last)
    # an offset 5 m too far east leaves the grid's east column outside it
    with pytest.raises(PrepError, match="4 grid cells read no data, cover some, or lie "
                                        "outside"):
        classes(Grid(CRS, x0 + 10.0, y0, 3, 4, 10.0), first, last, offset=(x0 - 5.0, y0))


def test_fire_grid_away_from_its_origin(tmp_path):
    # a refined-level fire grid: its region starts at (40, 80) of the model frame
    frac = np.array([[INSIDE[0], INSIDE[3]], [INSIDE[2], INSIDE[1]]])
    first, last = pair(tmp_path, frac, lo=(40.0, 80.0), cell=(10.0, 10.0))
    cls, _, info = classes(Grid(CRS, 1040.0, 2080.0, 2, 2, 10.0), first, last,
                           offset=(1000.0, 2000.0))
    assert cls.tolist() == [[2, 1], [0, 3]]
    assert info["lo"] == [40.0, 80.0]


def test_boxes_and_single_precision(tmp_path):
    # boxes as two ranks write them, in 4-byte reals (a FLARE built in single)
    want = np.array([[0, 1, 2, 3], [3, 2, 1, 0]])
    frac = np.array([[INSIDE[c] for c in row] for row in want[::-1]])
    boxes = [((0, 0), (1, 1)), ((2, 0), (3, 1))]
    first, last = pair(tmp_path, frac, cell=(10.0, 10.0), boxes=boxes, size=4)
    cls, _, _ = classes(Grid(CRS, 0.0, 0.0, 4, 2, 10.0), first, last)
    assert cls.tolist() == want.tolist()


# ------------------------------------------------------------------ what stops

def test_fuel_that_grew_stops(tmp_path):
    first = fire_plotfile(tmp_path / "a", np.array([[1.0, 1.0]]), 0.0)
    last = fire_plotfile(tmp_path / "b", np.array([[0.5, 1.0 + 1e-12]]), 9.0)
    with pytest.raises(PrepError, match="above that of --initial in 1 cells"):
        burn.flare_fraction(last, first)
    last = fire_plotfile(tmp_path / "c", np.array([[0.5, 0.25]]), 9.0)
    nofuel = fire_plotfile(tmp_path / "d", np.array([[0.0, 1.0]]), 0.0)
    with pytest.raises(PrepError, match="in 1 cells"):         # load where none was
        burn.flare_fraction(last, nofuel)


@pytest.mark.parametrize("bad", [np.nan, np.inf, -1e-9])
def test_load_not_finite_or_negative_stops(tmp_path, bad):
    ok = fire_plotfile(tmp_path / "a", np.array([[1.0, 1.0]]), 0.0)
    worse = fire_plotfile(tmp_path / "b", np.array([[0.5, bad]]), 9.0)
    with pytest.raises(PrepError, match="--severity .*negative or not finite in 1 cells"):
        burn.flare_fraction(worse, ok)
    with pytest.raises(PrepError, match="--initial .*negative or not finite in 1 cells"):
        burn.flare_fraction(ok, worse)


def test_plotfile_without_the_fuel_load_stops(tmp_path):
    first = fire_plotfile(tmp_path / "a", np.ones((2, 2)), 0.0)
    last = tmp_path / "b"
    fire_plotfile(last, np.ones((2, 2)), 9.0)
    h = last / "Header"
    h.write_text(h.read_text().replace("fire_fuel_load", "fire_fuel_mass"))
    with pytest.raises(PrepError, match="--severity .*: no variable fire_fuel_load"):
        burn.flare_fraction(last, first)


def test_two_fire_grids_stop(tmp_path):
    first = fire_plotfile(tmp_path / "a", np.ones((2, 2)), 0.0)
    for name, kw in (("b", {"cell": (5.0, 2.5)}), ("c", {"lo": (5.0, 0.0)})):
        last = fire_plotfile(tmp_path / name, np.ones((2, 2)), 9.0, **kw)
        with pytest.raises(PrepError, match="not the same fire grid"):
            burn.flare_fraction(last, first)
    last = fire_plotfile(tmp_path / "d", np.ones((2, 3)), 9.0)
    with pytest.raises(PrepError, match="not the same fire grid"):
        burn.flare_fraction(last, first)


@pytest.mark.parametrize("t1", [0.0, 9.0])
def test_initial_not_earlier_stops(tmp_path, t1):
    first = fire_plotfile(tmp_path / "a", np.ones((2, 2)), 9.0)
    last = fire_plotfile(tmp_path / "b", np.ones((2, 2)), t1)
    with pytest.raises(PrepError, match="must be earlier than"):
        burn.flare_fraction(last, first)


def test_not_a_plotfile_names_flare(tmp_path):
    (tmp_path / "x").mkdir()
    good = fire_plotfile(tmp_path / "a", np.ones((2, 2)), 9.0)
    with pytest.raises(PrepError, match="x: not a FLARE fire plotfile"):
        burn.flare_fraction(tmp_path / "x", good)
    with pytest.raises(PrepError, match="x: not a FLARE fire plotfile"):
        burn.flare_fraction(good, tmp_path / "x")
    with pytest.raises(PrepError, match="x: not a FLUME plotfile"):     # the default name
        plotfile.read(tmp_path / "x")


@pytest.mark.parametrize("t", [(0.0, 0.5, 0.75), (0.25, 0.5, 1.5), (-0.1, 0.5, 0.9),
                               (0.1, 0.5, 1.0)])
def test_thresholds_outside_zero_one_stop(t):
    with pytest.raises(PrepError, match="0 < T1 < T2 < T3 < 1"):
        burn.check_fractions(list(t))
    assert burn.check_fractions([1e-9, 0.5, 0.999]) == [1e-9, 0.5, 0.999]


# ------------------------------------------------------------------ the script

def test_script_writes_grid_and_report(tmp_path):
    want = np.array([[3, 2, 1, 0], [0, 1, 2, 3]])           # north row first
    frac = np.array([[INSIDE[c] for c in row] for row in want[::-1]])
    w0 = np.where(want[::-1] == 0, 0.0, W0)                 # class 0 cells hold no fuel
    w0[1, 0] = 0.0          # and one more, west of the grid (the grid takes fire columns 1 to 3)
    frac[1, 0] = 0.0
    first, last = pair(tmp_path, frac, w0=w0, cell=(20.0, 20.0), lo=(-20.0, 0.0))
    out = prepare_burn.run(prepare_burn.parse(cli(
        tmp_path, first, last, offset=("384000", "3780000"),
        grid=("384000", "3780000", "6", "4", "10"))))
    _, cls = read_asc(out / "burn_severity.asc")
    assert (cls == np.kron(want, np.ones((2, 2), int))[:, 2:]).all()
    rep = (out / "burn.txt").read_text()
    for line in ("severity_source flare", f"severity_file {last.resolve()}",
                 f"flare_initial {first.resolve()}", "flare_time_initial 0.0",
                 "flare_time_final 600.0", "flare_variable fire_fuel_load",
                 "flare_cells 4 2", "flare_cell 20.0 20.0", "flare_lower -20.0 0.0",
                 "offset 384000.0 3780000.0", "flare_cells_no_fuel 3",
                 "thresholds 0.25 0.5 0.75", "severity_method cell that holds the centre",
                 "flare_cells_inside class 0 cells 1", "flare_cells_inside class 1 cells 2",
                 "flare_cells_inside class 2 cells 2", "flare_cells_inside class 3 cells 1",
                 "class 0 (unburned) cells 4", "class 1 (low) cells 8",
                 "class 2 (moderate) cells 8", "class 3 (high) cells 4"):
        assert line + "\n" in rep, line
    deck = (out / "burn.inputs").read_text()
    assert f"flume.burn.severity_file = \"{out / 'burn_severity.asc'}\"" in deck
    assert not list(out.glob("*.part"))


@pytest.mark.parametrize("drop, extra, match", [
    ("--initial", [], "--source flare needs --initial"),
    ("--offset", [], "--source flare needs --offset"),
    ("--thresholds", [], "--source flare needs --thresholds"),
    (None, ["--var", "fire_phi"], "--var is not for --source flare"),
    (None, ["--class-map", "m.csv"], "--class-map is for --source barc"),
])
def test_script_option_rules(tmp_path, monkeypatch, drop, extra, match):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "m.csv").write_text("code,class\n1,0\n")
    first, last = pair(tmp_path, np.zeros((8, 8)))
    argv = cli(tmp_path, first, last, *extra)
    if drop is not None:
        k = argv.index(drop)
        n = {"--initial": 1, "--offset": 2, "--thresholds": 3}[drop]
        del argv[k:k + 1 + n]
    with pytest.raises(PrepError, match=match):
        prepare_burn.run(prepare_burn.parse(argv))
    assert not (tmp_path / "out").exists()


def test_flare_options_refused_for_other_sources(tmp_path):
    first, last = pair(tmp_path, np.zeros((8, 8)))
    base = ["--crs", CRS, "--lower", "0", "0", "--cells", "4", "4", "--cell", "10",
            "--out", str(tmp_path / "out"), "--severity", str(tmp_path / "m.csv"),
            "--source", "mtbs"]
    (tmp_path / "m.csv").write_text("x")
    for extra, match in ((["--initial", str(first)], "--initial is for --source flare"),
                         (["--offset", "0", "0"], "--offset is for --source flare")):
        with pytest.raises(PrepError, match=match):
            prepare_burn.run(prepare_burn.parse(base + extra))


def test_script_paths_and_offset(tmp_path):
    first, last = pair(tmp_path, np.zeros((8, 8)))
    with pytest.raises(PrepError, match="--severity .*: not a plotfile directory"):
        (tmp_path / "f").write_text("")
        prepare_burn.run(prepare_burn.parse(cli(tmp_path, first, tmp_path / "f")))
    with pytest.raises(PrepError, match="--initial .*none: no such directory"):
        prepare_burn.run(prepare_burn.parse(cli(tmp_path, tmp_path / "none", last)))
    with pytest.raises(PrepError, match="are the same plotfile"):
        prepare_burn.run(prepare_burn.parse(cli(tmp_path, last, last)))
    with pytest.raises(PrepError, match="--offset .*two finite numbers"):
        prepare_burn.run(prepare_burn.parse(cli(tmp_path, first, last, offset=("nan", "0"))))
    with pytest.raises(PrepError, match="0 < T1 < T2 < T3 < 1"):
        prepare_burn.run(prepare_burn.parse(cli(tmp_path, first, last,
                                                thresholds=(0.5, 0.75, 2.0))))
    assert not (tmp_path / "out").exists()
