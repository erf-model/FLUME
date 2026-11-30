"""Tests of tools/prepare_sewer.py on synthetic streets and beds.

No network: the OpenStreetMap download is replaced by a stand-in that
serves a made-up Overpass answer. The expected pipes are worked out by hand
in the tests (Manning's full flow and Q = C i A), not taken from the code.
Run from the repository: python3 -m pytest tools/tests
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

from flume_prep import fetch, osm, sewer  # noqa: E402
from flume_prep.grid import Grid, PrepError, write_asc  # noqa: E402

import prepare_sewer  # noqa: E402

UTM = "EPSG:26918"
X0, Y0 = 500000.0, 4500000.0


def qf(d, s, n):
    """Manning's full flow, written out again: (1/n) (pi d^2/4) (d/4)^(2/3) s^(1/2)."""
    return math.pi * d ** 2 / 4.0 * (d / 4.0) ** (2.0 / 3.0) * s ** 0.5 / n


# ---------------------------------------------------------------- formulas

def test_full_flow_closed_form():
    # d = 1 m, S = 0.001, n = 0.013: (pi/4) 0.25^(2/3) 0.0316228 / 0.013
    assert sewer.full_flow(1.0, 0.001, 0.013) == pytest.approx(0.7581815319, rel=1e-9)
    assert sewer.full_flow(0.3, 0.02, 0.013) == pytest.approx(0.1367555242, rel=1e-9)


def test_rational_flow():
    assert sewer.rational_flow(0.9, 50.0, 60000.0) == pytest.approx(0.75, rel=1e-15)
    assert sewer.rational_flow(1.0, 36.0, 1.0) == pytest.approx(1e-5, rel=1e-15)


def test_default_diameters_are_inches():
    assert sewer.DIAMETERS[0] == pytest.approx(0.3048, abs=1e-12)
    assert sewer.DIAMETERS[-1] == pytest.approx(96 * 0.0254, abs=1e-12)
    assert list(sewer.DIAMETERS) == sorted(set(sewer.DIAMETERS))


# ---------------------------------------------------------------- layout

def grid(nx=40, ny=9, cell=5.0):
    return Grid(UTM, X0, Y0, nx, ny, cell)


def line(*pts):
    from shapely.geometry import LineString
    return LineString([(X0 + x, Y0 + y) for x, y in pts])


def test_street_split_every_max_length():
    g = grid()
    lines = sewer.clip_lines([line((-10, 22.5), (210, 22.5))], g)
    assert len(lines) == 1 and lines[0].length == pytest.approx(200.0)
    cells, links = sewer.street_graph(lines, g, 50.0)
    assert cells == [(0, 4), (10, 4), (20, 4), (30, 4), (39, 4)]
    # along the street 50 m each; the last pair's centres are 45 m apart
    assert links == {(0, 1): 50.0, (1, 2): 50.0, (2, 3): 50.0, (3, 4): 50.0}


def test_street_length_at_least_centre_distance():
    g = grid()
    # two streets that cross in cell (10, 4) and end 1 m apart in cells 10 and 11
    lines = sewer.clip_lines([line((52.6, 0.5), (52.6, 44.5)), line((49.0, 22.5), (55.5, 22.5))], g)
    cells, links = sewer.street_graph(lines, g, 100.0)
    for (a, b), length in links.items():
        ca, cb = cells[a], cells[b]
        assert length >= g.cell * math.hypot(ca[0] - cb[0], ca[1] - cb[1]) - 1e-12


def test_crossing_is_one_manhole_and_one_per_cell():
    g = grid()
    lines = sewer.clip_lines([line((0, 22.5), (200, 22.5)), line((102.5, 0), (102.5, 45))], g)
    cells, links = sewer.street_graph(lines, g, 1000.0)
    assert (20, 4) in cells                       # the crossing
    assert len(cells) == len(set(cells))
    # four arms from the crossing
    k = cells.index((20, 4))
    assert sum(k in key for key in links) == 4


def test_street_pieces_at_most_max_length():
    g = grid()
    # 120 m with at most 50 m: 3 pieces of 40 m, manholes in cells 0, 8, 16, 24
    lines = sewer.clip_lines([line((2.5, 22.5), (122.5, 22.5))], g)
    cells, links = sewer.street_graph(lines, g, 50.0)
    assert cells == [(0, 4), (8, 4), (16, 4), (24, 4)]
    assert links == pytest.approx({(0, 1): 40.0, (1, 2): 40.0, (2, 3): 40.0})


def test_two_streets_between_one_pair_keep_the_shorter():
    g = grid()
    # a straight 20 m street and a 2 x 29.25 m detour, both from cell (0, 0) to
    # (4, 0); a stub north from each end keeps the ends as crossings
    lines = sewer.clip_lines([line((2.5, 2.5), (22.5, 2.5)),
                              line((2.5, 2.5), (12.5, 30.0), (22.5, 2.5)),
                              line((2.5, 2.5), (2.5, 22.5)), line((22.5, 2.5), (22.5, 22.5))], g)
    cells, links = sewer.street_graph(lines, g, 100.0)
    assert cells == [(0, 0), (4, 0), (0, 4), (4, 4)]
    assert links == pytest.approx({(0, 1): 20.0, (0, 2): 20.0, (1, 3): 20.0})


def test_loop_keeps_three_manholes():
    g = grid()
    # a closed loop of 2 x 20 m + 2 x 10 m = 60 m from (2.5, 2.5): one piece of
    # 60 m would start and end in one cell; 3 pieces of 20 m keep it
    lines = sewer.clip_lines([line((2.5, 2.5), (22.5, 2.5), (22.5, 12.5), (2.5, 12.5),
                                   (2.5, 2.5))], g)
    cells, links = sewer.street_graph(lines, g, 100.0)
    assert cells == [(0, 0), (4, 0), (2, 2)]
    assert links == pytest.approx({(0, 1): 20.0, (1, 2): 20.0, (0, 2): 20.0})


def test_manholes_sorted_by_row_then_column():
    g = grid()
    lines = sewer.clip_lines([line((0, 22.5), (200, 22.5)), line((102.5, 0), (102.5, 45))], g)
    cells, _ = sewer.street_graph(lines, g, 1000.0)
    assert cells == [(20, 0), (0, 4), (20, 4), (39, 4), (20, 8)]


def test_clip_drops_lines_outside():
    g = grid()
    assert sewer.clip_lines([line((-50, -50), (-10, -10))], g) == []


def test_bad_max_length():
    with pytest.raises(PrepError, match="--max-pipe-length"):
        sewer.street_graph([], grid(), 0.0)


# ---------------------------------------------------------------- tree

def test_outfall_lowest_on_edge_and_shortest_paths():
    g = grid()
    # a square loop of four manholes; (0, 4) is on the edge but not lowest of all
    cells = [(0, 4), (10, 4), (10, 8), (0, 8)]
    links = {(0, 1): 50.0, (1, 2): 20.0, (2, 3): 50.0, (0, 3): 20.0}
    rim = [11.0, 10.0, 12.0, 13.0]   # (10, 4) is lowest but inside
    out, down, dist = sewer.drainage_tree(cells, links, rim, g)
    assert out == [0]
    assert down == [None, 0, 1, 0]   # (10, 8): 70 via 1 or via 3; equal, lower index 1
    assert dist == [0.0, 50.0, 70.0, 20.0]


def test_outfall_on_the_south_and_north_edges():
    g = grid()
    # a street from the south edge to the north edge; the middle manhole is lowest
    cells = [(10, 0), (10, 4), (10, 8)]
    links = {(0, 1): 20.0, (1, 2): 20.0}
    out, down, _ = sewer.drainage_tree(cells, links, [11.0, 9.0, 12.0], g)
    assert out == [0] and down == [None, 0, 1]


def test_outfall_lowest_of_all_when_none_on_edge():
    g = grid()
    cells = [(5, 3), (10, 3), (15, 3)]
    links = {(0, 1): 25.0, (1, 2): 25.0}
    out, down, _ = sewer.drainage_tree(cells, links, [10.0, 9.0, 9.5], g)
    assert out == [1] and down == [1, None, 1]


def test_one_outfall_per_network():
    g = grid()
    cells = [(0, 1), (5, 1), (0, 7), (5, 7)]
    links = {(0, 1): 25.0, (2, 3): 25.0}
    out, down, _ = sewer.drainage_tree(cells, links, [1.0, 2.0, 4.0, 3.0], g)
    assert sorted(out) == [0, 2] and down == [None, 0, None, 2]


# ---------------------------------------------------------------- areas

def test_catchments_nearest_and_ties_to_first():
    g = grid()
    cells = [(10, 4), (20, 4), (30, 4), (39, 4)]
    area = sewer.catchment_areas(g, cells, np.array([True, True, True, True]))
    # columns 0-15 (15 is a tie, to the first), 16-25, 26-34, 35-39; 9 rows of 25 m2
    assert list(area) == [16 * 225.0, 10 * 225.0, 9 * 225.0, 5 * 225.0]
    assert area.sum() == g.nx * g.ny * g.cell ** 2


def test_catchments_skip_nodes_that_take_nothing():
    g = grid()
    cells = [(10, 4), (20, 4), (30, 4), (39, 4)]
    area = sewer.catchment_areas(g, cells, np.array([True, True, False, True]))
    assert list(area) == [16 * 225.0, 14 * 225.0, 0.0, 10 * 225.0]


def test_catchments_three_way_tie():
    g = Grid(UTM, X0, Y0, 3, 3, 1.0)
    # the centre cell is 1 from all four nodes and the two lower corners are
    # 1 from node 0 and one other: node 0 takes them and its own cell
    cells = [(1, 0), (0, 1), (2, 1), (1, 2)]
    area = sewer.catchment_areas(g, cells, np.ones(4, dtype=bool))
    assert list(area) == [4.0, 2.0, 2.0, 1.0]
    assert area.sum() == 9.0
    # brute force, written out again
    want = np.zeros(4)
    for j in range(3):
        for i in range(3):
            d = [math.hypot(i - c[0], j - c[1]) for c in cells]
            want[min(range(4), key=lambda k: (round(d[k], 9), k))] += 1.0
    assert list(area) == list(want)


# ---------------------------------------------------------------- sizing

DESIGN = dict(runoff=1.0, intensity=36.0, cover=1.0, min_slope=0.001, roughness=0.013,
              diameters=(0.3, 0.6, 1.2))


def chain(rim, area):
    cells = [(0, 0), (10, 0), (20, 0)]
    links = {(0, 1): 50.0, (1, 2): 50.0}
    out, down, dist = [2], [1, 2, None], [100.0, 50.0, 0.0]
    return sewer.design(cells, links, rim, out, down, dist, area, **DESIGN)


def test_design_by_hand_steep():
    # Q = A 1e-5 (C = 1, i = 36 mm/h). Pipe 0-1 carries 0.1 m3/s, pipe 1-2 0.3 m3/s.
    pipes, inv = chain([12.0, 11.0, 10.0], [10000.0, 20000.0, 0.0])
    p0, p1 = pipes
    # pipe 0: d 0.3, crown 1 m under each rim: 10.7 to 9.7, S 0.02, Qf 0.1368 >= 0.1
    assert (p0["d"], p0["barrels"]) == (0.3, 1)
    assert p0["z_in"] == pytest.approx(10.7) and p0["z_out"] == pytest.approx(9.7)
    assert p0["slope"] == pytest.approx(0.02)
    assert p0["q"] == pytest.approx(0.1) and p0["q_full"] == pytest.approx(qf(0.3, 0.02, 0.013))
    # pipe 1: d 0.3 carries 0.1368 < 0.3; d 0.6: crown under the rim 9.4, crowns matched
    # 9.7 + 0.3 - 0.6 = 9.4; out 10 - 1.6 = 8.4; S 0.02; Qf 0.868 >= 0.3
    assert (p1["d"], p1["barrels"]) == (0.6, 1)
    assert p1["z_in"] == pytest.approx(9.4) and p1["z_out"] == pytest.approx(8.4)
    assert p1["area"] == 30000.0 and p1["q"] == pytest.approx(0.3)
    assert inv == pytest.approx([10.7, 9.4, 8.4])


def test_design_by_hand_flat_min_slope():
    pipes, inv = chain([10.0, 10.0, 10.0], [1000.0, 1000.0, 0.0])
    p0, p1 = pipes
    # 0.02 m3/s: d 0.3 at S 0.001 carries qf(0.3, 0.001) = 0.0306
    assert p0["d"] == 0.3 and p0["slope"] == pytest.approx(0.001)
    assert p0["z_in"] == pytest.approx(8.7) and p0["z_out"] == pytest.approx(8.65)
    assert p1["d"] == 0.3 and p1["z_in"] == pytest.approx(8.65)
    assert p1["z_out"] == pytest.approx(8.6)
    assert inv == pytest.approx([8.7, 8.65, 8.6])


def test_design_barrels_of_the_largest():
    # 3 m3/s on S 0.001: d 1.2 carries qf(1.2, 0.001) = 1.2329, so 3 barrels
    pipes, _ = chain([10.0, 10.0, 10.0], [100000.0, 200000.0, 0.0])
    p1 = pipes[1]
    assert p1["d"] == 1.2 and p1["q"] == pytest.approx(3.0)
    assert p1["barrels"] == math.ceil(3.0 / qf(1.2, 0.001, 0.013))
    assert p1["q_full"] >= p1["q"]


def test_rim_outfall_above_the_bed_in_both_precisions():
    rng = np.random.default_rng(3)
    for z in np.concatenate([rng.uniform(-50, 4000, 20000), [0.0, 10.525, 32.0, 500.0001]]):
        z = float(round(z, 4))
        t = sewer.rim_outfall(z)
        assert z <= t <= z + 1.2e-7 * abs(z) + 1e-45
        assert float(np.float32(t)) == t
        assert t >= float(np.float32(z)) and t >= float(np.float32(repr(z)))


def test_outfall_with_two_pipes_gets_an_outlet():
    # a street along the south edge, lowest in the middle: both halves drain
    # to cell (10, 0), which becomes a junction with one pipe to O1 in its cell
    cells = [(0, 0), (5, 0), (10, 0), (15, 0), (19, 0)]
    links = {(0, 1): 25.0, (1, 2): 25.0, (2, 3): 25.0, (3, 4): 20.0}
    rim = [11.0, 10.5, 10.0, 10.5, 11.0]
    out, down, dist = sewer.drainage_tree(cells, links, rim, grid())
    assert out == [2] and down[1] == 2 and down[3] == 2
    assert sewer.outlets(cells, links, rim, out, down, dist, 5.0) == 1
    assert cells[5] == (10, 0) and rim[5] == 10.0 and out == [5]
    assert down == [1, 2, 5, 2, 3, None] and links[(2, 5)] == 5.0
    takes = np.array([True, True, True, True, True, False])
    area = sewer.catchment_areas(grid(), cells, takes)
    pipes, inv = sewer.design(cells, links, rim, out, down, dist, area, **DESIGN)
    last = next(p for p in pipes if p["to"] == 5)
    assert (last["frm"], last["to"]) == (2, 5) and last["area"] == pytest.approx(9000.0)
    assert last["d"] >= max(p["d"] for p in pipes if p["to"] == 2)
    assert inv[5] == last["z_out"] and last["z_in"] - last["z_out"] >= 0.001 * 5.0 - 1e-12
    # one pipe to an outfall that has one already: nothing moves
    cells2, links2, rim2 = cells[:2], {(0, 1): 25.0}, [11.0, 10.0]
    o2, d2, s2 = sewer.drainage_tree(cells2, links2, rim2, grid())
    assert sewer.outlets(cells2, links2, rim2, o2, d2, s2, 5.0) == 0 and len(cells2) == 2


def test_every_outfall_ends_one_link(case):
    g = grid()
    layouts = {
        "middle of an edge": [[(-10, 2.5), (210, 2.5)]],
        "loop inside": [[(52.5, 12.5), (152.5, 12.5), (152.5, 32.5), (52.5, 32.5), (52.5, 12.5)]],
        "T onto an edge street": [[(-10, 2.5), (210, 2.5)], [(102.5, 2.5), (102.5, 50)]],
    }
    write_asc(case / "bed.asc", plane(g, sx=0.0, sy=0.01), g, "%.4f")
    for name, lines in layouts.items():
        write_streets(case / "streets.geojson", lines)
        out = prepare_sewer.run(args(case, "--max-pipe-length", "25"), log=lambda *_: None)
        inp = read_inp(out / "network.inp")
        ends = [c[1:3] for c in inp["CONDUITS"]]
        for o in (r[0] for r in inp["OUTFALLS"]):
            assert sum(e[1] == o for e in ends) == 1 and not any(e[0] == o for e in ends), name


def test_street_end_that_misses_a_street_by_rounding(case):
    g = grid()
    # the cross street ends 1e-7 m short of the main street: one network
    for y0 in (22.5 + 1e-7, 22.5 - 1e-7):
        lines = sewer.clip_lines([line((0, 22.5), (200, 22.5)), line((102.5, y0), (102.5, 45))], g)
        cells, links = sewer.street_graph(lines, g, 1000.0)
        assert len(sewer.components(len(cells), links)) == 1
        assert (20, 4) in cells


def test_design_diameter_never_shrinks():
    # 0.4 m3/s on both pipes. Pipe 0 (S 0.02) needs d 0.6. Pipe 1 falls 9 m over
    # 50 m: d 0.3 from crown 9.7 to 0.7 would carry qf(0.3, 0.18) = 0.4103, but
    # it may not be smaller than 0.6: crown 9.4, out 2 - 1.6 = 0.4, S 0.18
    pipes, _ = chain([12.0, 11.0, 2.0], [40000.0, 0.0, 0.0])
    assert qf(0.3, 0.18, 0.013) >= 0.4
    assert pipes[0]["d"] == 0.6 and pipes[1]["d"] == 0.6
    assert pipes[1]["z_in"] == pytest.approx(9.4) and pipes[1]["z_out"] == pytest.approx(0.4)


def test_design_crowns_matched_below_the_cover():
    # flat at 10 m. Pipe 0: 0.01 m3/s, d 0.3 from 8.7 to 8.65. Pipe 1: 0.31 m3/s;
    # d 0.6 carries qf(0.6, 0.001) = 0.194, d 1.2 carries 1.233. Its crown is that
    # of pipe 0 at its end, 8.95, not 1 m under the rim: invert 7.75, not 7.8
    pipes, inv = chain([10.0, 10.0, 10.0], [1000.0, 30000.0, 0.0])
    assert qf(0.6, 0.001, 0.013) < 0.31 <= qf(1.2, 0.001, 0.013)
    p1 = pipes[1]
    assert p1["d"] == 1.2
    assert p1["z_in"] == pytest.approx(7.75) and p1["z_out"] == pytest.approx(7.7)
    assert inv == pytest.approx([8.7, 7.75, 7.7])


def test_design_outfall_invert_is_the_lowest_pipe_end():
    # two leaves into the outfall (20, 0): 0 falls 2 m over 50 m, 1 lies flat
    cells = [(0, 0), (30, 0), (20, 0)]
    links = {(0, 2): 50.0, (1, 2): 50.0}
    pipes, inv = sewer.design(cells, links, [12.0, 10.0, 10.0], [2], [2, 2, None],
                              [50.0, 50.0, 0.0], [1000.0, 1000.0, 0.0], **DESIGN)
    ends = sorted(p["z_out"] for p in pipes)
    # pipe 0: 10.7 to 8.7 (cover at the outfall); pipe 1: 8.7 to 8.65 (least slope)
    assert ends == pytest.approx([8.65, 8.7])
    assert inv[2] == pytest.approx(8.65)


@pytest.mark.parametrize("key,value,msg", [
    ("runoff", 0.0, "--runoff"), ("runoff", 1.5, "--runoff"),
    ("intensity", 0.0, "--intensity"), ("intensity", math.inf, "--intensity"),
    ("cover", -0.1, "--cover"), ("min_slope", 0.0, "--min-slope"),
    ("roughness", 0.0, "--roughness"), ("roughness", math.nan, "--roughness")])
def test_design_inputs_stop(key, value, msg):
    d = dict(DESIGN)
    d[key] = value
    with pytest.raises(PrepError, match=msg):
        sewer.check_design_inputs(d["runoff"], d["intensity"], d["cover"], d["min_slope"],
                                  d["roughness"], d["diameters"])


@pytest.mark.parametrize("ds", [(), (0.6, 0.3), (0.3, 0.3), (0.0, 0.3), (0.3, math.inf)])
def test_bad_diameters(ds):
    with pytest.raises(PrepError, match="--diameters"):
        sewer.check_design_inputs(1.0, 1.0, 1.0, 0.01, 0.013, ds)


# ---------------------------------------------------------------- the command

def plane(g, a=10.0, sx=0.01, sy=0.0):
    x, y = g.centres()
    return a + sx * (x - g.x0) + sy * (y - g.y0)


def write_streets(path, lines, tags=None):
    feats = []
    for k, pts in enumerate(lines):
        props = (tags[k] if tags else {"highway": "residential"})
        feats.append({"type": "Feature", "properties": props,
                      "geometry": {"type": "LineString",
                                   "coordinates": [[X0 + x, Y0 + y] for x, y in pts]}})
    path.write_text(json.dumps({"type": "FeatureCollection", "crs": {
        "type": "name", "properties": {"name": "urn:ogc:def:crs:EPSG::26918"}},
        "features": feats}))


def args(tmp, *extra):
    base = ["--crs", UTM, "--lower", str(X0), str(Y0), "--cells", "40", "9", "--cell", "5",
            "--start", "2021-09-01T18:00", "--end", "2021-09-01T19:00",
            "--bed", str(tmp / "bed.asc"), "--out", str(tmp / "out"),
            "--runoff", "1", "--intensity", "180", "--cover", "1", "--min-slope", "0.001",
            "--roughness", "0.013", "--inlet-area", "0.5", "--inlet-perimeter", "3",
            "--max-pipe-length", "50"]
    if "--data" not in extra:
        base += ["--streets", str(tmp / "streets.geojson")]
    return prepare_sewer.parse(base + list(extra))


@pytest.fixture
def case(tmp_path):
    g = grid()
    write_asc(tmp_path / "bed.asc", plane(g), g, "%.4f")
    write_streets(tmp_path / "streets.geojson", [[(-10, 22.5), (210, 22.5)]])
    return tmp_path


def read_inp(path):
    sec, out = None, {}
    for ln in path.read_text().splitlines():
        ln = ln.strip()
        if not ln or ln.startswith(";;"):
            continue
        if ln.startswith("["):
            sec = ln.strip("[]")
            out[sec] = []
            continue
        out[sec].append(ln.split())
    return out


def test_run_straight_street_by_hand(case):
    out = prepare_sewer.run(args(case), log=lambda *_: None)
    inp = read_inp(out / "network.inp")
    # manholes at x = 2.5 (outfall, lowest on the edge), 52.5, 102.5, 152.5, 197.5
    junc = {r[0]: r for r in inp["JUNCTIONS"]}
    assert sorted(junc) == ["J1", "J2", "J3", "J4"]
    assert [r[0] for r in inp["OUTFALLS"]] == ["O1"]
    coords = {r[0]: (float(r[1]) - X0, float(r[2]) - Y0) for r in inp["COORDINATES"]}
    assert coords == {"J1": (52.5, 22.5), "J2": (102.5, 22.5), "J3": (152.5, 22.5),
                      "J4": (197.5, 22.5), "O1": (2.5, 22.5)}
    # areas of 9 rows of 25 m2: columns 0-15, 16-25, 26-34, 35-39; Q = A 180/3.6e6
    rows = [ln.split(",") for ln in (out / "pipes.csv").read_text().splitlines()[1:]]
    by_from = {r[1]: r for r in rows}
    areas = {"J4": 1125.0, "J3": 1125.0 + 2025.0, "J2": 1125.0 + 2025.0 + 2250.0,
             "J1": 9000.0}
    for j, a in areas.items():
        assert float(by_from[j][9]) == a
        assert float(by_from[j][10]) == pytest.approx(a * 5e-5)
    # J4 to J3, 50 m: rims 11.975 and 11.525. d 0.3048: crown 1 m under each rim,
    # S (11.975 - 11.525) / 50 = 0.009: qf 0.0957 carries 0.05625.
    d0 = 0.3048
    assert qf(d0, 0.009, 0.013) >= 1125.0 * 5e-5
    assert float(by_from["J4"][4]) == pytest.approx(d0)
    assert float(by_from["J4"][7]) == pytest.approx(11.975 - 1.0 - d0)
    assert float(by_from["J4"][8]) == pytest.approx(11.525 - 1.0 - d0)
    # J1 to O1: 0.45 m3/s, S 0.01 (rims 10.525 and 10.025): the smallest default
    # diameter of capacity >= 0.45 by hand
    dd = next(d for d in sewer.DIAMETERS if qf(d, 0.01, 0.013) >= 0.45)
    assert float(by_from["J1"][4]) == pytest.approx(dd)
    # every junction listed, with its inlet, in the cell of its centre
    nodes = [ln.split() for ln in (out / "nodes.txt").read_text().splitlines()
             if not ln.startswith("#")]
    assert [n[0] for n in nodes] == ["J1", "J2", "J3", "J4"]
    deck = (out / "sewer.inputs").read_text()
    assert "flume.drains.names = J1 J2 J3 J4\n" in deck
    assert "flume.drains.J2.node = J2\n" in deck
    assert f"flume.drains.J2.location = {X0 + 102.5!r} {Y0 + 22.5!r}\n" in deck
    assert "flume.sewer.exchange = overflow\n" in deck
    assert "ORIFICES" not in inp
    opts = dict((r[0], r[1]) for r in inp["OPTIONS"])
    assert opts["FLOW_ROUTING"] == "DYNWAVE" and opts["FLOW_UNITS"] == "CMS"
    assert opts["ALLOW_PONDING"] == "NO" and opts["END_TIME"] == "19:00:00"
    assert opts["LINK_OFFSETS"] == "DEPTH"


def test_offsets_put_pipe_ends_at_their_inverts(case):
    out = prepare_sewer.run(args(case, "--intensity", "500"), log=lambda *_: None)
    inp = read_inp(out / "network.inp")
    node_inv = {r[0]: float(r[1]) for r in inp["JUNCTIONS"] + inp["OUTFALLS"]}
    rows = {r.split(",")[0]: r.split(",") for r in
            (out / "pipes.csv").read_text().splitlines()[1:]}
    for c in inp["CONDUITS"]:
        name, frm, to, off_in, off_out = c[0], c[1], c[2], float(c[5]), float(c[6])
        r = rows[name]
        assert node_inv[frm] + off_in == pytest.approx(float(r[7]), abs=1e-12)
        assert node_inv[to] + off_out == pytest.approx(float(r[8]), abs=1e-12)
        assert off_in >= 0.0 and off_out >= 0.0
    for r in inp["JUNCTIONS"]:   # MaxDepth reaches the rim
        x, y = (float(v) for v in next(c[1:] for c in inp["COORDINATES"] if c[0] == r[0]))
        rim = 10.0 + 0.01 * (x - X0)
        assert float(r[1]) + float(r[2]) == pytest.approx(rim, abs=1e-9)


def test_head_manholes_at_the_rim(case):
    out = prepare_sewer.run(args(case, "--exchange", "head", "--manhole-diameter", "0.6",
                                 "--manhole-coefficient", "0.167", "--surcharge-depth", "10"),
                            log=lambda *_: None)
    inp = read_inp(out / "network.inp")
    junc = {r[0]: r for r in inp["JUNCTIONS"]}
    outf = {r[0]: r for r in inp["OUTFALLS"]}
    orif = {r[0]: r for r in inp["ORIFICES"]}
    assert sorted(orif) == ["M1", "M2", "M3", "M4"]
    for m, r in orif.items():
        j = "J" + m[1:]
        assert r[1:4] == [j, j + "T", "BOTTOM"] and r[5:] == ["0.167", "NO"]
        # the crest of the orifice is the rim: invert + offset = the outfall at the rim
        assert float(junc[j][4]) == 10.0
    # the crest is the bed of the cell; the outfall two float32 steps above it
    bed = plane(grid())
    crest = float(junc["J2"][1]) + float(orif["M2"][4])
    assert crest == pytest.approx(bed[grid().ny - 1 - 4, 20], abs=1e-12)
    assert float(outf["J2T"][1]) == sewer.rim_outfall(bed[grid().ny - 1 - 4, 20])
    xs = {r[0]: r for r in inp["XSECTIONS"]}
    assert xs["M1"][1:3] == ["CIRCULAR", "0.6"]
    nodes = [ln.split()[0] for ln in (out / "nodes.txt").read_text().splitlines()
             if not ln.startswith("#")]
    assert nodes == ["J1", "J1T", "J2", "J2T", "J3", "J3T", "J4", "J4T"]
    assert "flume.sewer.exchange = head\n" in (out / "sewer.inputs").read_text()


def test_building_cell_takes_no_inlet(case):
    g = grid()
    b = np.zeros(g.shape)
    b[g.ny - 1 - 4, 30] = 12.0          # the cell of J3, (30, 4)
    write_asc(case / "b.asc", b, g, "%.2f")
    out = prepare_sewer.run(args(case, "--building-grid", str(case / "b.asc")),
                            log=lambda *_: None)
    nodes = [ln.split()[0] for ln in (out / "nodes.txt").read_text().splitlines()
             if not ln.startswith("#")]
    assert nodes == ["J1", "J2", "J4"]
    rows = {r.split(",")[1]: r.split(",") for r in
            (out / "pipes.csv").read_text().splitlines()[1:]}
    # J3's columns go to J2 (16-29) and J4 (30-39)
    assert float(rows["J4"][9]) == 10 * 225.0
    assert float(rows["J3"][9]) == 10 * 225.0
    assert float(rows["J2"][9]) == 24 * 225.0
    assert "flume.drains.J3" not in (out / "sewer.inputs").read_text()


def test_earlier_files_removed(case):
    out = case / "out"
    out.mkdir()
    (out / "pipes.csv").write_text("old")
    with pytest.raises(PrepError):
        prepare_sewer.run(args(case, "--cover", "-1"), log=lambda *_: None)
    assert (out / "pipes.csv").read_text() == "old"     # nothing written on a failed check
    prepare_sewer.run(args(case), log=lambda *_: None)
    assert (out / "pipes.csv").read_text() != "old"


def test_highway_bridge_tunnel_filter(case):
    write_streets(case / "streets.geojson",
                  [[(-10, 22.5), (210, 22.5)], [(102.5, -5), (102.5, 50)],
                   [(52.5, -5), (52.5, 50)], [(152.5, -5), (152.5, 50)],
                   [(177.5, -5), (177.5, 50)]],
                  [{"highway": "residential", "bridge": None, "tunnel": None},
                   {"highway": "footway", "bridge": None, "tunnel": None},
                   {"highway": "primary", "bridge": "yes", "tunnel": None},
                   {"highway": "primary", "bridge": "no", "tunnel": "culvert"},
                   {"highway": "primary", "bridge": "no", "tunnel": "0"}])
    out = prepare_sewer.run(args(case), log=lambda *_: None)
    assert "2 of 5 lines kept" in (out / "sewer.txt").read_text()
    out = prepare_sewer.run(args(case, "--highways", "residential", "footway"),
                            log=lambda *_: None)
    assert "2 of 5 lines kept" in (out / "sewer.txt").read_text()
    out = prepare_sewer.run(args(case, "--highways", "residential", "footway", "primary"),
                            log=lambda *_: None)
    assert "3 of 5 lines kept" in (out / "sewer.txt").read_text()


@pytest.mark.parametrize("extra,msg", [
    (["--inlet-area", "26"], "--inlet-area"),
    (["--inlet-area", "0"], "--inlet-area"),
    (["--inlet-type", "approach_flow"], "--inlet-perimeter is only"),
    (["--manhole-diameter", "0.6"], "only for --exchange head"),
    (["--exchange", "head"], "--manhole-diameter"),
    (["--exchange", "head", "--manhole-diameter", "0.6"], "--manhole-coefficient"),
    (["--exchange", "head", "--manhole-diameter", "0.6", "--manhole-coefficient", "1.5"],
     "--manhole-coefficient"),
    (["--exchange", "head", "--routing", "KINWAVE", "--manhole-diameter", "0.6",
      "--manhole-coefficient", "0.2"], "DYNWAVE"),
    (["--routing-step", "0"], "--routing-step"),
    (["--report-step", "0.5"], "--report-step"),
    (["--surcharge-depth", "-1"], "--surcharge-depth"),
    (["--max-pipe-length", "-1"], "--max-pipe-length"),
    (["--highways", "a;b"], "--highways"),
    (["--download"], "--download needs --data"),
    (["--end", "2021-09-01T17:00"], "--end"),
    (["--end", "2021-09-01T19:00:30"], "whole minutes"),
])
def test_option_checks(case, extra, msg):
    with pytest.raises(PrepError, match=msg):
        prepare_sewer.run(args(case, *extra), log=lambda *_: None)


def test_streets_and_data_both(case):
    with pytest.raises(PrepError, match="one of --streets"):
        prepare_sewer.run(args(case, "--data", str(case), "--streets",
                               str(case / "streets.geojson")), log=lambda *_: None)


def test_bed_on_another_grid(case):
    g = Grid(UTM, X0, Y0, 40, 9, 2.5)
    write_asc(case / "bed.asc", np.zeros(g.shape), g, "%.1f")
    with pytest.raises(PrepError, match="--bed .* not that of the grid"):
        prepare_sewer.run(args(case), log=lambda *_: None)


def test_bed_rows_north_first(case):
    # the bed rises 0.1 per metre in y; the street along y = 7.5 m is in row 1
    g = grid()
    write_asc(case / "bed.asc", plane(g, sy=0.1), g, "%.4f")
    write_streets(case / "streets.geojson", [[(-10, 7.5), (210, 7.5)]])
    out = prepare_sewer.run(args(case), log=lambda *_: None)
    inp = read_inp(out / "network.inp")
    rim = {r[0]: float(r[1]) + float(r[2]) for r in inp["JUNCTIONS"]}   # invert + MaxDepth
    # J1 in cell (10, 1): 10 + 0.01 * 52.5 + 0.1 * 7.5
    assert rim["J1"] == pytest.approx(11.275, abs=1e-9)
    assert float(inp["OUTFALLS"][0][1]) <= 10.025 + 0.75


def test_building_grid_below_zero(case):
    g = grid()
    write_asc(case / "b.asc", -np.ones(g.shape), g, "%d")
    with pytest.raises(PrepError, match="--building-grid .* values below 0"):
        prepare_sewer.run(args(case, "--building-grid", str(case / "b.asc")),
                          log=lambda *_: None)


def test_bed_with_no_data(case):
    g = grid()
    z = plane(g)
    write_asc(case / "bed.asc", z, g, "%.4f")
    good = (case / "bed.asc").read_text()
    lines = good.splitlines()
    row = lines[5 + 3].split()
    row[7] = "nan"                     # write_asc will not write one
    (case / "bed.asc").write_text("\n".join(lines[:8] + [" ".join(row)] + lines[9:]) + "\n")
    with pytest.raises(PrepError, match="--bed .* not numbers"):
        prepare_sewer.run(args(case), log=lambda *_: None)
    lines = good.splitlines()
    lines.insert(5, "NODATA_value -9999")
    (case / "bed.asc").write_text("\n".join(lines) + "\n")
    with pytest.raises(PrepError, match="--bed .* not an ESRI ASCII grid"):
        prepare_sewer.run(args(case), log=lambda *_: None)


def test_head_needs_a_surcharge_depth(case):
    head = ["--exchange", "head", "--manhole-diameter", "0.6", "--manhole-coefficient", "0.167"]
    for extra in ([], ["--surcharge-depth", "0"]):
        with pytest.raises(PrepError, match="--surcharge-depth must be .* above 0"):
            prepare_sewer.run(args(case, *head, *extra), log=lambda *_: None)
    out = prepare_sewer.run(args(case), log=lambda *_: None)   # overflow: 0
    assert all(r[4] == "0.0" for r in read_inp(out / "network.inp")["JUNCTIONS"])


def test_option_checks_added_after_review(case):
    for extra, msg in ((["--max-pipe-length", "4.9"], "--max-pipe-length must be .* cell size"),
                       (["--highways", "r\u00e9sidentiel"], "--highways: .* letters"),
                       (["--report-step", "86401"], "--report-step must be")):
        with pytest.raises(PrepError, match=msg):
            prepare_sewer.run(args(case, *extra), log=lambda *_: None)
    (case / "plain_file").write_text("")
    a = args(case)
    a.out = case / "plain_file"
    with pytest.raises(PrepError, match="--out"):
        prepare_sewer.run(a, log=lambda *_: None)


def test_no_line_kept_names_the_filter(case):
    write_streets(case / "streets.geojson", [[(-10, 22.5), (210, 22.5)], [(102.5, -5), (102.5, 50)]],
                  [{"highway": "residential", "bridge": None, "tunnel": None}] * 2)
    with pytest.raises(PrepError, match="none of its 2 lines is kept.*--highways"):
        prepare_sewer.run(args(case, "--highways", "primary"), log=lambda *_: None)


def test_no_streets_over_grid(case):
    write_streets(case / "streets.geojson", [[(-100, -100), (-50, -50)]])
    with pytest.raises(PrepError, match="no street line over the grid"):
        prepare_sewer.run(args(case), log=lambda *_: None)


def test_every_junction_in_a_building(case):
    g = grid()
    write_asc(case / "b.asc", np.ones(g.shape), g, "%d")
    with pytest.raises(PrepError, match="building cell"):
        prepare_sewer.run(args(case, "--building-grid", str(case / "b.asc")),
                          log=lambda *_: None)


# ---------------------------------------------------------------- OpenStreetMap

def overpass_answer(grid_, ways):
    from pyproj import Transformer
    t = Transformer.from_crs(UTM, "EPSG:4326", always_xy=True)
    els = []
    for k, (pts, tags) in enumerate(ways, 1):
        geom = []
        for x, y in pts:
            lon, lat = t.transform(X0 + x, Y0 + y)
            geom.append({"lat": lat, "lon": lon})
        els.append({"type": "way", "id": k, "tags": tags, "geometry": geom})
    return {"version": 0.6, "generator": "test", "elements": els}


def test_osm_download_and_run(case, monkeypatch):
    seen = {}
    doc = overpass_answer(grid(), [([(-10, 22.5), (210, 22.5)], {"highway": "residential"}),
                                   ([(102.5, -5), (102.5, 50)],
                                    {"highway": "residential", "bridge": "yes"})])

    def fake_open(url, data=None, timeout=300, headers=None, content_type=None):
        seen.update(url=url, data=data, content_type=content_type)
        return json.dumps(doc).encode()
    monkeypatch.setattr(osm, "_open", fake_open)
    out = prepare_sewer.run(args(case, "--data", str(case / "data"), "--download"),
                            log=lambda *_: None)
    assert seen["url"] == osm.OVERPASS
    assert seen["content_type"] == "application/x-www-form-urlencoded"
    q = seen["data"].decode()
    assert q.startswith("data=") and "out+geom" in q and "residential" in q
    text = (out / "sewer.txt").read_text()
    assert "1 of 2 ways kept" in text and "OpenStreetMap contributors, ODbL" in text
    assert (case / "data" / "osm" / "streets.json.request.json").exists()
    # the same again from the file, with no download
    monkeypatch.setattr(osm, "_open", lambda *a, **k: pytest.fail("downloaded again"))
    prepare_sewer.run(args(case, "--data", str(case / "data")), log=lambda *_: None)
    prepare_sewer.run(args(case, "--data", str(case / "data"), "--download"),
                      log=lambda *_: None)


def test_osm_file_of_another_request(case, monkeypatch):
    doc = overpass_answer(grid(), [([(-10, 22.5), (210, 22.5)], {"highway": "residential"})])
    monkeypatch.setattr(osm, "_open", lambda *a, **k: json.dumps(doc).encode())
    prepare_sewer.run(args(case, "--data", str(case / "data"), "--download"),
                      log=lambda *_: None)
    with pytest.raises(PrepError, match="another grid or request"):
        prepare_sewer.run(args(case, "--data", str(case / "data"), "--highways", "primary"),
                          log=lambda *_: None)


def test_osm_missing_file(case):
    with pytest.raises(PrepError, match="give --download"):
        prepare_sewer.run(args(case, "--data", str(case / "nothing")), log=lambda *_: None)


@pytest.mark.parametrize("doc,msg", [
    ({"elements": [], "remark": "runtime error: Query timed out"}, "stopped early"),
    ({"nothing": 1}, "no 'elements' list")])
def test_osm_bad_answers(case, monkeypatch, doc, msg):
    monkeypatch.setattr(osm, "_open", lambda *a, **k: json.dumps(doc).encode())
    with pytest.raises(PrepError, match=msg):
        prepare_sewer.run(args(case, "--data", str(case / "data"), "--download"),
                          log=lambda *_: None)
    assert not (case / "data" / "osm" / "streets.json").exists()


def test_osm_way_without_geometry(case, tmp_path):
    g = grid()
    p = tmp_path / "streets.json"
    p.write_text(json.dumps({"elements": [{"type": "way", "id": 7, "nodes": [1, 2]}]}))
    fetch.record(p, g, **osm.request_of(g, sewer.HIGHWAYS))
    with pytest.raises(PrepError, match="way 7 has no geometry"):
        osm.load(p, g, sewer.HIGHWAYS)


def test_osm_query_box_holds_the_domain():
    g = grid()
    s, w, n, e = osm.bbox(g)
    from pyproj import Transformer
    t = Transformer.from_crs(UTM, "EPSG:4326", always_xy=True)
    for x, y in ((g.x0, g.y0), (g.x1, g.y0), (g.x0, g.y1), (g.x1, g.y1)):
        lon, lat = t.transform(x, y)
        assert w < lon < e and s < lat < n
    q = osm.query((s, w, n, e), ("residential", "primary"))
    assert '"^(residential|primary)$"' in q and q.endswith("out geom;")
