"""Tests of tools/prepare_unit_hydrograph.py against the worked example of
NEH Part 630 Chapter 16 (Example 16-1, Tables 16-2 to 16-5) and closed forms.

numpy and pytest only; no network and no geospatial package.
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

from flume_prep import unit_hydrograph as uh  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402

import prepare_unit_hydrograph as puh  # noqa: E402

MI2 = 2.589988110336e6          # m2
CFS = 0.028316846592            # m3/s
INCH = 25.4

# Example 16-1: 4.6 mi2, Tc 2.3 h, CN 85, blocks of 0.3 h
# Table 16-3, column 2: accumulated rain (in) at 0, 0.3, ..., 6.0 h
NEH_RAIN = [0.0, 0.37, 0.87, 1.40, 1.89, 2.24, 2.48, 2.63, 2.70, 2.70, 2.70,
            2.71, 2.77, 2.91, 3.20, 3.62, 4.08, 4.43, 4.70, 4.90, 5.00]
# Table 16-3, column 3: accumulated runoff (in)
NEH_RUNOFF = [0.0, 0.00, 0.12, 0.39, 0.72, 0.98, 1.16, 1.28, 1.34, 1.34, 1.34,
              1.35, 1.40, 1.51, 1.76, 2.12, 2.54, 2.85, 3.09, 3.28, 3.37]
# Table 16-3, column 4: incremental runoff (in) of the blocks from 0 h
NEH_INCREMENT = [0.00, 0.12, 0.27, 0.33, 0.26, 0.18, 0.12, 0.06, 0.00, 0.00,
                 0.01, 0.05, 0.11, 0.25, 0.36, 0.42, 0.31, 0.24, 0.19, 0.09]
# Table 16-4, column 2: unit hydrograph read off the plot (ft3/s) at 0, 0.3, ... h
NEH_UNIT = [0, 140, 439, 923, 1332, 1455, 1378, 1166, 873, 601, 436, 324, 235, 171,
            124, 90, 65, 47, 35, 25, 18, 14, 11, 7, 4, 1, 0]
# Table 16-4(d), column 3: the flood hydrograph (ft3/s) at 0, 0.3, ... h
NEH_FLOOD = [0, 0, 17, 90, 275, 590, 978, 1334, 1566, 1629, 1528, 1310, 1056, 842, 730,
             769, 989, 1358, 1783, 2142, 2346, 2356, 2179, 1863, 1494, 1144, 845, 611,
             441, 320, 232, 168, 122, 89, 65, 47, 34, 25, 17, 11, 7, 4, 2, 1, 0, 0]
# Table 16-5: exponent m and peak rate factor
NEH_GAMMA = [(0.26, 101), (1, 238), (2, 349), (3, 433), (3.7, 484), (4, 504), (5, 566)]


# ------------------------------------------------------------ the unit hydrograph

def test_standard_curve_is_table_16_2():
    assert len(uh.DUH) == 51 and uh.DUH[10] == 1.0 and max(uh.DUH) == 1.0
    assert uh.DUH[0] == 0.0 and uh.DUH[-1] == 0.0
    # by trapezoids the tabulated curve has a peak rate factor of 483.05; the handbook
    # (p. 16A-2) gives 483.4 for it, "due to rounding of the discharge ratios"
    prf = uh.UNIT_PEAK / (sum(uh.DUH) * uh.DUH_STEP)
    assert prf == pytest.approx(483.05, abs=0.005) and prf == pytest.approx(483.4, rel=1e-3)
    assert uh.UNIT_PEAK == pytest.approx(645.33, abs=0.005)
    # between two points of the table
    assert float(uh.duh_ratio(2.05)) == pytest.approx(0.5 * (0.28 + 0.2435))
    assert float(uh.duh_ratio(5.5)) == 0.0 and float(uh.duh_ratio(-1.0)) == 0.0


@pytest.mark.parametrize("m,prf", NEH_GAMMA)
def test_gamma_exponent_is_table_16_5(m, prf):
    assert uh.prf_of_m(m) == pytest.approx(prf, abs=0.8)
    assert uh.prf_of_m(uh.gamma_m(float(prf))) == pytest.approx(prf, rel=1e-12)


def test_gamma_curve_peaks_at_one():
    x = np.linspace(0.0, 6.0, 601)
    for m in (0.26, 1.0, 3.7, 5.0):
        r = uh.gamma_ratio(x, m)
        assert r[0] == 0.0 and r.max() == pytest.approx(1.0) and x[r.argmax()] == 1.0
    # Eq. 16-1 at one point: e^m x^m e^(-m x)
    assert float(uh.gamma_ratio(2.0, 3.0)) == pytest.approx(math.e ** 3 * 8.0 * math.e ** -6)


def test_example_16_1_unit_hydrograph():
    u, tp, factor = uh.unit_hydrograph(4.6 * MI2, 2.3 * 3600.0, 0.3 * 3600.0, normalize=False)
    assert tp / 3600.0 == pytest.approx(1.53)
    # qp = 484 A Q / Tp = 1455 ft3/s for one inch: the ordinate at t/Tp = 1 of Table 16-2
    qp = u[5] * (INCH / 1000.0) / CFS / float(uh.duh_ratio(1.5 / 1.53))
    assert qp == pytest.approx(1455.2, abs=0.1)
    cfs = u * (INCH / 1000.0) / CFS
    assert len(cfs) == len(NEH_UNIT)
    # the handbook read its ordinates off a plot: within 6 ft3/s of them
    assert np.abs(cfs - NEH_UNIT).max() < 6.0
    # step 3 of the example: the volume against 645.33 x 4.6 (ft3/s) h
    assert cfs.sum() * 0.3 * factor == pytest.approx(uh.UNIT_PEAK * 4.6, rel=1e-12)
    assert factor == pytest.approx(1.0, abs=2e-3)


def test_example_16_1_runoff_by_curve_number():
    excess = uh.cn_excess(np.diff(NEH_RAIN) * INCH, 85.0)
    acc = np.concatenate(([0.0], np.cumsum(excess))) / INCH
    # two decimals in the table; its 2.54 in at 4.8 h is 2.529 by the equation
    assert np.abs(acc - NEH_RUNOFF).max() < 0.011
    assert np.abs(np.delete(acc - NEH_RUNOFF, 16)).max() < 0.005
    assert acc[-1] == pytest.approx(3.368, abs=5e-4)


def test_example_16_1_convolution_of_the_handbooks_own_numbers():
    q = uh.convolve(NEH_INCREMENT, np.array(NEH_UNIT, float))
    assert len(q) == len(NEH_FLOOD)
    assert np.abs(q - NEH_FLOOD).max() < 0.61          # each rounded to a whole number
    assert q.argmax() * 0.3 == pytest.approx(6.3) and q.max() == pytest.approx(2356.15)
    assert q.sum() == pytest.approx(33409, abs=2.0)


def test_example_16_1_flood_hydrograph():
    excess = uh.cn_excess(np.diff(NEH_RAIN) * INCH, 85.0)
    u, _, _ = uh.unit_hydrograph(4.6 * MI2, 2.3 * 3600.0, 0.3 * 3600.0, normalize=False)
    q = uh.convolve(excess / 1000.0, u) / CFS
    assert q.argmax() * 0.3 == pytest.approx(6.3)
    assert q.max() == pytest.approx(2356.0, rel=3e-3)
    assert q[9] == pytest.approx(1629.0, rel=3e-3)     # the first peak, at 2.7 h
    assert np.abs(q - NEH_FLOOD).max() < 12.0
    # scaled to hold the volume: the peak moves by the factor only
    un, _, factor = uh.unit_hydrograph(4.6 * MI2, 2.3 * 3600.0, 0.3 * 3600.0)
    assert uh.convolve(excess / 1000.0, un).max() / CFS == pytest.approx(q.max() * factor)


@pytest.mark.parametrize("prf", [None, 100.0, 238.0, 484.0, 600.0])
@pytest.mark.parametrize("step_of_tc", [0.02, 2.0 / 15.0, 0.3 / 1.75])
def test_volume_is_the_rain_excess(prf, step_of_tc):
    rng = np.random.default_rng(7)
    area, tc = 12.5e6, 5400.0
    step = step_of_tc * tc
    excess = rng.random(40) * 0.02
    u, _, _ = uh.unit_hydrograph(area, tc, step, prf)
    assert u[0] == 0.0 and u[-1] == 0.0 and (u >= 0.0).all()
    q = uh.convolve(excess, u)
    assert math.fsum(q) * step == pytest.approx(area * math.fsum(excess), rel=1e-13)


def test_one_block_peaks_at_tp_with_the_closed_form_peak():
    area, tc = 8.0e6, 7200.0
    step = uh.STEP_OF_TC * tc
    u, tp, factor = uh.unit_hydrograph(area, tc, step)
    assert tp == pytest.approx(0.5 * step + 0.6 * tc) and tp / step == pytest.approx(5.0)
    q = uh.convolve([0.0, 0.0, 0.012], u)          # 12 mm in the block from 2 step
    k = int(q.argmax())
    assert k * step == pytest.approx(2 * step + tp)
    # qp = (484 / 645.33) A Q / Tp, times the volume factor
    assert q[k] == pytest.approx(0.75 * area * 0.012 / tp * factor, rel=1e-12)
    assert factor == pytest.approx(1.0, abs=1e-3)
    # 37.5 % of the volume under the rising limb (Table 16-1), by trapezoids
    rising = (q[:k].sum() + 0.5 * q[k]) / q.sum()
    assert rising == pytest.approx(0.375, abs=0.002)


def test_gamma_peak_and_step_limit():
    area, tc = 8.0e6, 7200.0
    step = uh.STEP_OF_TC * tc
    for prf in (150.0, 300.0, 600.0):
        u, tp, factor = uh.unit_hydrograph(area, tc, step, prf)
        assert u.argmax() == 5
        assert u.max() == pytest.approx(prf / uh.UNIT_PEAK * area / tp * factor, rel=1e-12)
        assert factor == pytest.approx(1.0, abs=0.02)
    limit = tc * 0.3 / 1.75
    uh.unit_hydrograph(area, tc, limit)
    with pytest.raises(PrepError, match="above 0.25 Tp"):
        uh.unit_hydrograph(area, tc, limit * 1.001)


def test_step_that_does_not_divide_tp():
    # the curve is read at the multiples of the step: with Tp / step = 4.5 the largest
    # ordinate is at 4 or 5 steps and below the peak of the curve
    area, tc = 8.0e6, 7200.0
    step = 0.15 * tc
    u, tp, factor = uh.unit_hydrograph(area, tc, step)
    assert tp / step == pytest.approx(4.5)
    k = int(u.argmax())
    assert k in (4, 5) and float(uh.duh_ratio(k * step / tp)) == pytest.approx(0.99 - 0.06 / 9)
    assert u[k] == pytest.approx(0.75 * area / tp * factor * float(uh.duh_ratio(k * step / tp)))
    assert 0.975 < u[k] / (0.75 * area / tp) < 0.985
    # the default step has a whole number of ordinates to 5 Tp for any Tc
    for tc in (43.39253527125372, 360.0, 1234.5678, 86400.0 / 7.0):
        u, tp, _ = uh.unit_hydrograph(1e6, tc, uh.STEP_OF_TC * tc)
        assert len(u) == 26 and u[-1] == 0.0 and u[-2] > 0.0


def test_ponded_law_ends_for_values_below_rounding():
    assert uh._ponded(5.0, 1e-20, 1e-20) == 5.0
    assert uh._ponded(1e300, 1.0, 1.0) == 1e300
    assert uh._ponded(5.0, 0.0, 2.0) == 7.0 and uh._ponded(5.0, 3.0, 0.0) == 5.0


def test_no_excess_gives_one_zero():
    u, _, _ = uh.unit_hydrograph(1e6, 3600.0, 480.0)
    assert uh.convolve(np.zeros(5), u).tolist() == [0.0]
    assert uh.convolve(np.zeros(0), u).tolist() == [0.0]
    # the product of the two lengths is bounded, before any work
    with pytest.raises(PrepError, match="20001 blocks of rain times 500001 ordinates of the "
                       r"unit hydrograph is over 1e\+10"):
        uh.convolve(np.ones(20001), np.ones(500001))


# ------------------------------------------------------------------------ losses

def test_curve_number_limits():
    rain = np.array([5.0, 10.0, 20.0, 0.0, 15.0])
    assert uh.cn_excess(rain, 100.0) == pytest.approx(rain)
    s = 25400.0 / 70.0 - 254.0
    acc = np.cumsum(rain)
    q = np.where(acc > 0.2 * s, (acc - 0.2 * s) ** 2 / (acc + 0.8 * s), 0.0)
    assert np.cumsum(uh.cn_excess(rain, 70.0)) == pytest.approx(q)
    # no initial abstraction: Q = P^2 / (P + S)
    assert uh.cn_excess(rain, 70.0, 0.0).sum() == pytest.approx(50.0 ** 2 / (50.0 + s))
    assert uh.cn_excess(rain, 30.0).sum() == 0.0       # Ia = 118.5 mm is above the rain


def _green_ampt_f(t, k, m, rate):
    """F(t) under a constant rain rate above K: closed form with ponding."""
    fp = k * m / (rate - k)
    tp = fp / rate
    if t <= tp:
        return rate * t
    lo, hi = fp, fp + rate * (t - tp)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid - fp - m * math.log((mid + m) / (fp + m)) < k * (t - tp):
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


@pytest.mark.parametrize("blocks", [1, 4, 37])
def test_green_ampt_constant_rain_is_the_closed_form(blocks):
    k, suction, deficit, rate, hours = 10.0, 100.0, 0.3, 40.0, 3.0
    m = suction * deficit
    assert k * m / (rate * (rate - k)) == pytest.approx(0.25)      # ponding after 15 min
    depth = np.full(blocks, rate * hours / blocks)
    excess = uh.green_ampt_excess(depth, hours / blocks, k, suction, deficit)
    f = _green_ampt_f(hours, k, m, rate)
    # the step is exact in each block, so the number of blocks does not matter
    assert excess.sum() == pytest.approx(rate * hours - f, rel=1e-11)
    assert 30.0 < f < rate * hours


def test_green_ampt_limits():
    rain = np.array([4.0, 12.0, 0.0, 30.0])
    # rain at or below K: no excess
    assert uh.green_ampt_excess(rain, 1.0, 30.0, 100.0, 0.3).sum() == 0.0
    # K = 0: everything runs off
    assert uh.green_ampt_excess(rain, 1.0, 0.0, 100.0, 0.3) == pytest.approx(rain)
    # no suction or no deficit: the excess is the rain above K
    for suction, deficit in ((0.0, 0.3), (100.0, 0.0)):
        assert uh.green_ampt_excess(rain, 1.0, 10.0, suction, deficit) == pytest.approx(
            [0.0, 2.0, 0.0, 20.0])
    # a second burst meets the soil the first one wetted: more excess than on dry soil
    two = uh.green_ampt_excess([30.0, 0.0, 30.0], 1.0, 10.0, 100.0, 0.3)
    assert two[1] == 0.0 and two[2] > two[0] > 0.0
    # a block below K wets the soil: 5 mm at 5 mm/h, then 40 mm/h ponds at F = 10 mm
    # after (10 - 5) / 40 h and follows the ponded law for the rest of the hour
    wet = uh.green_ampt_excess([5.0, 40.0], 1.0, 10.0, 100.0, 0.3)
    lo, hi = 10.0, 45.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid - 10.0 - 30.0 * math.log((mid + 30.0) / 40.0) < 10.0 * 0.875:
            lo = mid
        else:
            hi = mid
    assert wet[0] == 0.0 and wet[1] == pytest.approx(45.0 - lo, rel=1e-11)
    # ponding inside a block: F at the end follows the closed form
    one = uh.green_ampt_excess([40.0], 1.0, 10.0, 100.0, 0.3)
    assert 40.0 - one[0] == pytest.approx(_green_ampt_f(1.0, 10.0, 30.0, 40.0), rel=1e-11)


# -------------------------------------------------------------------------- rain

def test_block_depths():
    # 36 mm/h for 600 s, 72 for 600 s: 6 + 12 mm
    d = uh.block_depths([0.0, 600.0, 1200.0], [36.0, 72.0, 0.0], 400.0)
    assert d == pytest.approx([4.0, 2.0 + 4.0, 8.0])
    assert d.sum() == pytest.approx(18.0)
    # a block longer than the rain, and a last block that reaches past its end
    assert uh.block_depths([0.0, 600.0, 1200.0], [36.0, 72.0, 0.0], 5000.0) == pytest.approx([18.0])
    assert uh.block_depths([0.0, 600.0, 1200.0], [36.0, 72.0, 0.0], 700.0) == pytest.approx(
        [6.0 + 2.0, 10.0])
    # the first rate holds from 0, as FLUME reads the file
    assert uh.block_depths([600.0, 1200.0], [36.0, 0.0], 600.0) == pytest.approx([6.0, 6.0])
    # a time before 0: only the rain from 0 counts
    assert uh.block_depths([-600.0, 600.0], [36.0, 0.0], 300.0) == pytest.approx([3.0, 3.0])
    assert uh.block_depths([0.0, 600.0], [0.0, 0.0], 300.0).size == 0
    # lines of 0 after the rain add no blocks
    assert uh.block_depths([0.0, 600.0, 1e9, 2e9], [36.0, 0.0, 0.0, 0.0], 300.0) == pytest.approx(
        [3.0, 3.0])
    with pytest.raises(PrepError, match="does not end"):
        uh.block_depths([0.0, 600.0], [36.0, 1.0], 300.0)


def test_read_hyetograph(tmp_path):
    p = tmp_path / "h.txt"
    p.write_text("# time rate\n0 36\n\n600 72  # more\n1200 0\n")
    assert uh.read_hyetograph(p) == ([0.0, 600.0, 1200.0], [36.0, 72.0, 0.0])
    for text, msg in (("0 1 2\n", "line 1: give a time"), ("0 x\n", "line 1: give a time"),
                      ("0 -1\n", "at least 0"), ("0 1\n0 0\n", "line 2: the times must increase"),
                      ("# none\n", "no line"), ("0 inf\n", "finite")):
        p.write_text(text)
        with pytest.raises(PrepError, match=msg):
            uh.read_hyetograph(p)
    with pytest.raises(PrepError, match="--hyetograph"):
        uh.read_hyetograph(tmp_path / "none.txt")


# ----------------------------------------------------------------------- polygons

HEAD = {"ncols": 4.0, "nrows": 3.0, "xllcorner": 100.0, "yllcorner": 200.0, "cellsize": 10.0}


def _ring(points, sign=1.0):
    return (np.array(points, float), sign)


def test_cell_areas_of_a_rectangle():
    # x 105..128, y 203..221 over cells of 10 m from (100, 200); rows north first
    w, area = uh.cell_areas([_ring([(105, 203), (128, 203), (128, 221), (105, 221)])], HEAD)
    assert area == pytest.approx(23.0 * 18.0)
    # widths 5, 10 and 8 m in the columns; heights 1, 10 and 7 m in the rows from the north
    expect = np.outer([1.0, 10.0, 7.0], [5.0, 10.0, 8.0, 0.0])
    assert w == pytest.approx(expect)
    assert w.sum() == pytest.approx(area, rel=1e-14)
    # the same ring the other way round
    w2, area2 = uh.cell_areas([_ring([(105, 221), (128, 221), (128, 203), (105, 203)])], HEAD)
    assert area2 == pytest.approx(area) and w2 == pytest.approx(w)


def test_cell_areas_of_a_triangle_a_concave_ring_and_a_hole():
    w, area = uh.cell_areas([_ring([(100, 200), (120, 200), (100, 220)])], HEAD)
    assert area == pytest.approx(200.0)
    assert w[2, 0] == pytest.approx(100.0) and w[2, 1] == pytest.approx(50.0)
    assert w[1, 0] == pytest.approx(50.0) and w.sum() == pytest.approx(200.0)
    # an L: 30 x 20 less the upper right 20 x 10
    ell = [(100, 200), (130, 200), (130, 210), (110, 210), (110, 220), (100, 220)]
    w, area = uh.cell_areas([_ring(ell)], HEAD)
    assert area == pytest.approx(400.0)
    assert w[2, :3] == pytest.approx([100.0] * 3) and w[1, :3] == pytest.approx([100.0, 0, 0])
    # a U, whose rows cut into two pieces
    u = [(100, 200), (140, 200), (140, 230), (130, 230), (130, 210), (110, 210), (110, 230),
         (100, 230)]
    w, area = uh.cell_areas([_ring(u)], HEAD)
    assert area == pytest.approx(800.0)
    assert w == pytest.approx(np.array([[100, 0, 0, 100], [100, 0, 0, 100], [100] * 4], float))
    # a square with a hole
    w, area = uh.cell_areas([_ring([(100, 200), (140, 200), (140, 230), (100, 230)]),
                             _ring([(112, 212), (118, 212), (118, 218), (112, 218)], -1.0)], HEAD)
    assert area == pytest.approx(1200.0 - 36.0)
    assert w[1, 1] == pytest.approx(64.0) and w.sum() == pytest.approx(area)


def _write_asc(path, a, head=HEAD):
    with open(path, "w") as f:
        f.write(f"ncols {int(head['ncols'])}\nnrows {int(head['nrows'])}\n"
                f"xllcorner {head['xllcorner']!r}\nyllcorner {head['yllcorner']!r}\n"
                f"cellsize {head['cellsize']!r}\n")
        np.savetxt(f, a, fmt="%.17g")


def _rain_folder(tmp_path, grids, times, crs="EPSG:26913"):
    folder = tmp_path / "rain_out"
    (folder / "rain").mkdir(parents=True)
    index = ["# test rain\n"]
    for k, (t, g) in enumerate(zip(times, grids)):
        _write_asc(folder / "rain" / f"g{k}.asc", g)
        index.append(f"{t:g} g{k}.asc\n")
    (folder / "rain" / "index.txt").write_text("".join(index))
    (folder / "rain.txt").write_text(f"date 2026-12-19\ncrs {crs}\nstart 2013-09-11T00:00:00Z\n")
    return folder


def _geojson(path, rings, kind="Polygon"):
    coords = [[list(p) for p in r] + [list(r[0])] for r in rings]
    geom = {"type": kind, "coordinates": coords if kind == "Polygon" else [coords]}
    path.write_text(json.dumps({"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {}, "geometry": geom}]}))
    return path


def test_basin_rain_is_the_area_weighted_mean(tmp_path):
    # a rate linear in x and y: the mean over a rectangle is the rate at its centre,
    # when the rectangle is made of whole cells; with cut cells the cell values weigh
    x = 100.0 + (np.arange(4) + 0.5) * 10.0
    y = 230.0 - (np.arange(3) + 0.5) * 10.0
    g = 2.0 * x[None, :] + 3.0 * y[:, None]
    folder = _rain_folder(tmp_path, [g, 2.0 * g, 0.0 * g], [0.0, 3600.0, 7200.0])
    times, files, crs, start = uh.read_rain_index(folder)
    assert times == [0.0, 3600.0, 7200.0] and crs == "EPSG:26913"
    assert start == "2013-09-11T00:00:00Z"
    rings = [_ring([(110, 200), (130, 200), (130, 220), (110, 220)])]
    rates, area, cells = uh.basin_rain(rings, times, files, "basin")
    assert area == pytest.approx(400.0) and cells == 4
    assert rates == pytest.approx([2.0 * 120.0 + 3.0 * 210.0, 2.0 * (240.0 + 630.0), 0.0])
    # cut cells: x 105..115, y 205..215 takes a quarter of four cells
    rings = [_ring([(105, 205), (115, 205), (115, 215), (105, 215)])]
    rates, area, cells = uh.basin_rain(rings, times, files, "basin")
    assert cells == 4 and rates[0] == pytest.approx(g[1:3, 0:2].mean())
    # unequal parts: x 105..120 takes 5 m of column 0 and all of column 1
    rings = [_ring([(105, 200), (120, 200), (120, 210), (105, 210)])]
    rates, area, cells = uh.basin_rain(rings, times, files, "basin")
    assert cells == 2 and rates[0] == pytest.approx((g[2, 0] + 2.0 * g[2, 1]) / 3.0)
    # part of the basin outside the grid
    with pytest.raises(PrepError, match="25 % of the basin is outside the rain grid.*the basin "
                       "spans x 90 to 130 and y 200 to 220"):
        uh.basin_rain([_ring([(90, 200), (130, 200), (130, 220), (90, 220)])], times, files, "b")
    _write_asc(folder / "rain" / "g1.asc", np.where(g > 0, np.nan, g))
    with pytest.raises(PrepError, match="not finite"):
        uh.basin_rain(rings, times, files, "b")


def test_read_rings(tmp_path):
    sq = [(0, 0), (4, 0), (4, 4), (0, 4)]
    hole = [(1, 1), (2, 1), (2, 2), (1, 2)]
    for kind in ("Polygon", "MultiPolygon"):
        rings, left_out = uh.read_rings(_geojson(tmp_path / "b.geojson", [sq, hole], kind))
        assert left_out == 0
        assert [s for _, s in rings] == [1.0, -1.0] and len(rings[0][0]) == 4
        assert uh.ring_area(rings[0][0]) == pytest.approx(16.0)
    p = tmp_path / "bad.geojson"
    for text, msg in (("{", "not a GeoJSON file"), ('{"type": "Point", "coordinates": [0, 0]}',
                                                   "'Point' is not a Polygon"),
                      ('{"type": "FeatureCollection", "features": []}', "no polygon"),
                      ('{"type": "Polygon", "coordinates": [[[0, 0], [1, 1], [0, 0]]]}',
                       "3 finite points"),
                      ('{"type": "Polygon", "coordinates": [[[0, 0], ["a", 1], [0, 2]]]}',
                       "not numbers"), ("[1]", "not a GeoJSON object"),
                      ('{"type": "Polygon", "coordinates": [[[0, 0], {"x": 1}, [0, 2]]]}',
                       "not numbers"),
                      ('{"type": "Polygon", "coordinates": 5}', "no list of coordinates"),
                      ('{"type": "MultiPolygon", "coordinates": 5}', "no list of coordinates"),
                      ('{"type": "Polygon", "coordinates": []}', "a polygon with no ring"),
                      ('{"type": "MultiPolygon", "coordinates": [5]}', "a polygon with no ring"),
                      ('{"type": "Feature", "geometry": null}', "not a GeoJSON object"),
                      ('{"type": "FeatureCollection", "features": [{"type": "Feature", '
                       '"geometry": {"type": "Point", "coordinates": [0, 0]}}]}',
                       "no polygon in the file")):
        p.write_text(text)
        with pytest.raises(PrepError, match=msg):
            uh.read_rings(p)
    with pytest.raises(PrepError, match="basin="):
        uh.read_rings(tmp_path / "none.geojson")
    # as USGS StreamStats writes a basin: the outlet point beside the polygon, and a
    # byte order mark as some Windows tools write
    p.write_text(json.dumps({"type": "FeatureCollection", "features": [
        {"type": "Feature", "geometry": {"type": "Point", "coordinates": [0, 0]}},
        {"type": "Feature", "geometry": None},
        {"type": "Feature", "geometry": {"type": "Polygon", "coordinates": [
            [list(q) + [7.0] for q in sq + sq[:1]]]}}]}), encoding="utf-8-sig")
    rings, left_out = uh.read_rings(p)
    assert left_out == 2 and len(rings) == 1 and uh.ring_area(rings[0][0]) == pytest.approx(16.0)
    # the holes as large as the outer ring
    full = [_ring(sq), _ring(sq, -1.0)]
    head = dict(HEAD, xllcorner=0.0, yllcorner=0.0)
    _write_asc(tmp_path / "g.asc", np.ones((3, 4)), head)
    with pytest.raises(PrepError, match="holes of the basin are as large"):
        uh.basin_rain(full, [0.0], [tmp_path / "g.asc"], "b")
    with pytest.raises(PrepError, match="no area"):
        uh.cell_areas([_ring([(100, 200), (110, 210), (120, 220)])], HEAD)


# -------------------------------------------------------------------------- the tool

def _args(tmp_path, basins, *more):
    b = tmp_path / "basins.txt"
    b.write_text(basins)
    return puh.parse(["--basins", str(b), "--out", str(tmp_path / "out"), *more])


def _hyetograph(tmp_path):
    h = tmp_path / "hyetograph.txt"
    h.write_text("0 30\n3600 0\n")
    return str(h)


def test_tool_with_a_hyetograph(tmp_path):
    a = _args(tmp_path, "# name where values\n"
              "north point 120 990 area_km2=10 tc_h=1.5 cn=80\n"
              "West line 0 400 0 460 area_km2=4 tc_h=0.5 conductivity=5 suction=50 deficit=0.2 "
              "prf=300 step_s=200  # steep\n", "--hyetograph", _hyetograph(tmp_path))
    out = puh.run(a)
    deck = (out / "unit_hydrograph.inputs").read_text()
    assert "flume.inflows.names = north West\n" in deck
    assert "flume.inflows.north.location = 120.0 990.0\n" in deck
    assert "flume.inflows.West.line = 0.0 400.0 0.0 460.0\n" in deck
    assert f'flume.inflows.north.file = "{out / "inflow_north.txt"}"\n' in deck
    assert deck.count("interpolation = linear\n") == 2
    # north: 30 mm in 1 h, CN 80
    t, q = np.loadtxt(out / "inflow_north.txt", unpack=True)
    s = 25400.0 / 80.0 - 254.0
    runoff = (30.0 - 0.2 * s) ** 2 / (30.0 + 0.8 * s)
    assert q[0] == 0.0 and q[-1] == 0.0 and (np.diff(t) == pytest.approx(720.0))
    volume = float((0.5 * (q[1:] + q[:-1]) * np.diff(t)).sum())     # as FLUME reads it
    assert volume == pytest.approx(10e6 * runoff / 1000.0, rel=1e-12)
    blocks = np.loadtxt(out / "basin_north.txt")
    assert blocks[:, 0] == pytest.approx(np.arange(5) * 720.0)
    assert blocks[:, 1] == pytest.approx([6.0] * 5) and blocks[:, 2].sum() == pytest.approx(runoff)
    # West: Green-Ampt, the gamma curve and its own step
    t, q = np.loadtxt(out / "inflow_West.txt", unpack=True)
    assert t[1] == 200.0
    excess = uh.green_ampt_excess(np.full(18, 30.0 / 18), 200.0 / 3600.0, 5.0, 50.0, 0.2).sum()
    assert q.sum() * 200.0 == pytest.approx(4e6 * excess / 1000.0, rel=1e-12)
    gamma, _, _ = uh.unit_hydrograph(4e6, 1800.0, 200.0, 300.0)
    standard, _, _ = uh.unit_hydrograph(4e6, 1800.0, 200.0)
    block = uh.green_ampt_excess(np.full(18, 30.0 / 18), 200.0 / 3600.0, 5.0, 50.0, 0.2) / 1000.0
    assert q.max() == pytest.approx(uh.convolve(block, gamma).max(), rel=1e-12)
    assert q.max() < 0.9 * uh.convolve(block, standard).max()
    report = (out / "unit_hydrograph.txt").read_text()
    assert "inflow north: area 10 km2, Tc 1.5 h, block 720 s, Tp 3600 s, standard curve" in report
    assert "gamma curve of peak rate factor 300" in report and "no base flow" in report
    assert f"rain 30 mm, rain excess {runoff:.6g} mm" in report
    # a second run removes the files of the first
    (out / "inflow_old.txt").write_text("x")
    puh.run(a)
    assert not (out / "inflow_old.txt").exists()


def test_tool_with_gridded_rain(tmp_path):
    g = np.zeros((3, 4))
    g[1:, 1:3] = 40.0                       # 40 mm/h on the four cells of the basin
    g[0, :] = 999.0                         # rain outside the basin does not count
    folder = _rain_folder(tmp_path, [g, 0.0 * g], [0.0, 1800.0])
    _geojson(tmp_path / "b.geojson", [[(110, 200), (130, 200), (130, 220), (110, 220)]])
    a = _args(tmp_path, "up point 1 2 basin=b.geojson tc_h=0.25 cn=100\n", "--rain", str(folder))
    out = puh.run(a)
    t, q = np.loadtxt(out / "inflow_up.txt", unpack=True)
    assert q.sum() * (t[1] - t[0]) == pytest.approx(400.0 * 0.020, rel=1e-12)
    report = (out / "unit_hydrograph.txt").read_text()
    assert "area 0.0004 km2" in report and "4 rain cells under the basin" in report
    assert "t = 0 at 2013-09-11T00:00:00Z" in report and "crs EPSG:26913" in report
    # ia_ratio reaches the curve number: 30 mm, CN 80, Ia = 0.05 S
    a = _args(tmp_path, "low point 1 2 area_km2=1 tc_h=1 cn=80 ia_ratio=0.05\n", "--hyetograph",
              _hyetograph(tmp_path))
    t, q = np.loadtxt(puh.run(a) / "inflow_low.txt", unpack=True)
    s = 25400.0 / 80.0 - 254.0
    assert q.sum() * 480.0 == pytest.approx(1e3 * (30.0 - 0.05 * s) ** 2 / (30.0 + 0.95 * s),
                                            rel=1e-12)
    # a large basin gets the handbook's note; no excess gets its own
    a = _args(tmp_path, "big point 1 2 area_km2=51.9 tc_h=3 cn=30\n"
              "small point 1 2 area_km2=51.7 tc_h=3 cn=30\n", "--hyetograph",
              _hyetograph(tmp_path))
    report = (puh.run(a) / "unit_hydrograph.txt").read_text().splitlines()
    assert "above the 20 square miles" in report[-2] and "above the 20" not in report[-1]
    assert "no rain excess, the inflow is 0" in report[-2]
    assert (tmp_path / "out" / "inflow_big.txt").read_text().splitlines()[-1] == "0 0"


BAD = [
    ("a-b point 1 2 area_km2=1 tc_h=1 cn=80\n", "name 'a-b' must be"),
    ("a point 1 2 area_km2=1 tc_h=1 cn=80\nA point 1 2 area_km2=1 tc_h=1 cn=80\n",
     "name 'A' also on line 1"),
    ("a area_km2=1 tc_h=1 cn=80\n", "after the name give"),
    ("a point 1 area_km2=1 tc_h=1 cn=80\n", "after the name give 'point X Y'"),
    ("a line 1 2 3 area_km2=1 tc_h=1 cn=80\n", "after the name give 'point X Y'"),
    ("a point 1 x area_km2=1 tc_h=1 cn=80\n", "point x is not a number"),
    ("a point 1 inf area_km2=1 tc_h=1 cn=80\n", "point inf is not finite"),
    ("a point 1 2 area_km2=1 tc_h=1 cn=\n", "cn= has no value"),
    ("a point 1 2 area_km2=1 tc_h=1 cn=80 wet\n", "'wet' is not one of"),
    ("a point 1 2 area_km2=1 tc_h=1 conductivity=1 suction=2 deficit=-0.1\n",
     "deficit=-0.1 must be from 0 to 1"),
    ("a point 1 2 area_km2=1 tc_h=1e-310 cn=80\n",
     r"line 1, --hyetograph .*: a block of .* gives over 1000000 blocks of rain to 3600 s "
     r"\(the block is 2/15 of tc_h=1e-310"),
    ("a point 1 2 area_km2=1 tc_h=1 cn=80 step_s=1e-3\n",
     r"gives over 1000000 blocks of rain to 3600 s \(the block is step_s=0.001\)"),
    ("a point 1 2 area_km2=1 tc_h=1000 cn=80 step_s=1\n",
     r"a block of 1 s gives over 1000000 ordinates of the unit hydrograph \(the block is "
     r"step_s=1\)"),

    ("a line 1 2 1 2 area_km2=1 tc_h=1 cn=80\n", "same point"),
    ("a point 1 2 area_km2=1 tc_h=1 cn=80 slope=3\n", "'slope=3' is not one of"),
    ("a point 1 2 area_km2=1 tc_h=1 cn=80 cn=70\n", "cn= given twice"),
    ("a point 1 2 area_km2=1 tc_h=x cn=80\n", "tc_h=x is not a number"),
    ("a point 1 2 area_km2=1 tc_h=nan cn=80\n", "tc_h=nan is not finite"),
    ("a point 1 2 tc_h=1 cn=80\n", "with --hyetograph give area_km2=A"),
    ("a point 1 2 basin=b.geojson area_km2=1 tc_h=1 cn=80\n", "with --hyetograph give"),
    ("a point 1 2 area_km2=0 tc_h=1 cn=80\n", "area_km2=0 must be above 0"),
    ("a point 1 2 area_km2=1 cn=80\n", "tc_h= .* is required"),
    ("a point 1 2 area_km2=1 tc_h=0 cn=80\n", "tc_h=0 must be above 0"),
    ("a point 1 2 area_km2=1 tc_h=1001 cn=80\n", "tc_h=1001 must be above 0 and at most 1000"),
    ("a point 1 2 area_km2=1 tc_h=1\n", "give either cn= or the three"),
    ("a point 1 2 area_km2=1 tc_h=1 cn=80 conductivity=1\n", "give either cn= or the three"),
    ("a point 1 2 area_km2=1 tc_h=1 cn=0\n", "cn=0 must be above 0"),
    ("a point 1 2 area_km2=1 tc_h=1 cn=100.5\n", "cn=100.5 must be above 0 and at most 100"),
    ("a point 1 2 area_km2=1 tc_h=1 cn=80 ia_ratio=1\n", "ia_ratio=1 must be at least 0"),
    ("a point 1 2 area_km2=1 tc_h=1 cn=80 ia_ratio=-0.1\n", "ia_ratio=-0.1 must be"),
    ("a point 1 2 area_km2=1 tc_h=1 conductivity=1 suction=2\n", "also needs deficit="),
    ("a point 1 2 area_km2=1 tc_h=1 conductivity=1 suction=2 deficit=0.2 ia_ratio=0.1\n",
     "ia_ratio= is read only with cn="),
    ("a point 1 2 area_km2=1 tc_h=1 conductivity=-1 suction=2 deficit=0.2\n",
     "conductivity=-1 must be at least 0"),
    ("a point 1 2 area_km2=1 tc_h=1 conductivity=1 suction=-2 deficit=0.2\n",
     "suction=-2 must be at least 0"),
    ("a point 1 2 area_km2=1 tc_h=1 conductivity=1 suction=2 deficit=1.2\n",
     "deficit=1.2 must be from 0 to 1"),
    ("a point 1 2 area_km2=1 tc_h=1 cn=80 prf=99\n", "prf=99 must be from 100 to 600"),
    ("a point 1 2 area_km2=1 tc_h=1 cn=80 prf=601\n", "prf=601 must be from 100 to 600"),
    ("a point 1 2 area_km2=1 tc_h=1 cn=80 step_s=0\n", "step_s=0 must be above 0"),
    ("a point 1 2 area_km2=1 tc_h=1 cn=80 step_s=618\n", "step_s=618 must be above 0 and at "
     "most 0.25 Tp, which for tc_h=1 is 617.143 s"),
    ("# nothing\n", "no basin listed"),
]


@pytest.mark.parametrize("text,msg", BAD)
def test_tool_stops_on_a_bad_basins_file(tmp_path, text, msg):
    a = _args(tmp_path, text, "--hyetograph", _hyetograph(tmp_path))
    with pytest.raises(PrepError, match=msg):
        puh.run(a)
    assert not (tmp_path / "out").exists()


def test_tool_stops_on_bad_options(tmp_path):
    good = "a point 1 2 area_km2=1 tc_h=1 cn=80\n"
    h = _hyetograph(tmp_path)
    with pytest.raises(PrepError, match="give one of --rain DIR and --hyetograph FILE"):
        puh.run(_args(tmp_path, good))
    with pytest.raises(PrepError, match="give one of"):
        puh.run(_args(tmp_path, good, "--hyetograph", h, "--rain", str(tmp_path)))
    with pytest.raises(PrepError, match="--basin-crs is read only with --rain"):
        puh.run(_args(tmp_path, good, "--hyetograph", h, "--basin-crs", "EPSG:4326"))
    with pytest.raises(PrepError, match="with --rain give basin=FILE and no area_km2="):
        puh.run(_args(tmp_path, good, "--rain", str(tmp_path)))
    with pytest.raises(PrepError, match="the out directory of prepare_rain.py"):
        puh.run(_args(tmp_path, "a point 1 2 basin=b.geojson tc_h=1 cn=80\n", "--rain",
                      str(tmp_path)))
    a = puh.parse(["--basins", str(tmp_path / "none.txt"), "--out", str(tmp_path / "o"),
                   "--hyetograph", h])
    with pytest.raises(PrepError, match="--basins"):
        puh.run(a)
    a = puh.parse(["--basins", str(tmp_path / "basins.txt"), "--out", str(tmp_path / 'o"o'),
                   "--hyetograph", h])
    with pytest.raises(PrepError, match="double quote"):
        puh.run(a)
    # the rain must end, and the message names the file
    bad = tmp_path / "open.txt"
    bad.write_text("0 30\n3600 5\n")
    with pytest.raises(PrepError, match=r"line 1, --hyetograph .*open.txt: the rain does not end"):
        puh.run(_args(tmp_path, good, "--hyetograph", str(bad)))
    # a basins file that is not text
    (tmp_path / "basins.txt").write_bytes(b"a point 1 2 \xff\xfe cn=80\n")
    with pytest.raises(PrepError, match="--basins"):
        puh.run(puh.parse(["--basins", str(tmp_path / "basins.txt"), "--out",
                           str(tmp_path / "o"), "--hyetograph", h]))
    # --out: a file, or a folder of another tool, is left as it is
    (tmp_path / "plain.txt").write_text("x")
    other = tmp_path / "gauges"
    other.mkdir()
    (other / "gauges.inputs").write_text("flume.inflows.names = creek\n")
    (other / "inflow_creek.txt").write_text("0 1\n")
    for o in (tmp_path / "plain.txt", other):
        with pytest.raises(PrepError, match="--out .*not an empty folder and not one this script"):
            puh.run(puh.parse(["--basins", str(tmp_path / "basins.txt"), "--out", str(o),
                               "--hyetograph", h]))
    assert (other / "inflow_creek.txt").read_text() == "0 1\n"
    empty = tmp_path / "empty"
    empty.mkdir()
    (tmp_path / "basins.txt").write_text(good)
    puh.run(puh.parse(["--basins", str(tmp_path / "basins.txt"), "--out", str(empty),
                       "--hyetograph", h]))
    assert (empty / "inflow_a.txt").is_file()
    with pytest.raises(SystemExit, match="prepare_unit_hydrograph.py: give one of"):
        puh.main(["--basins", str(tmp_path / "basins.txt"), "--out", str(tmp_path / "o")])


def test_basin_crs(tmp_path, monkeypatch):
    g = np.full((3, 4), 12.0)
    folder = _rain_folder(tmp_path, [g, 0.0 * g], [0.0, 1800.0])
    _geojson(tmp_path / "b.geojson", [[(110, 200), (130, 200), (130, 220), (110, 220)]])
    basins = "up point 1 2 basin=b.geojson tc_h=0.25 cn=100\n"
    # without pyproj the option stops with its name
    monkeypatch.setitem(sys.modules, "pyproj", None)
    with pytest.raises(PrepError, match="--basin-crs needs the Python package pyproj"):
        puh.run(_args(tmp_path, basins, "--rain", str(folder), "--basin-crs", "EPSG:26913"))
    monkeypatch.undo()
    pyproj = pytest.importorskip("pyproj")
    with pytest.raises(PrepError, match="--basin-crs EPSG:0 "):
        puh.run(_args(tmp_path, basins, "--rain", str(folder), "--basin-crs", "EPSG:0"))
    # the system of the rain itself, spelled another way: the rings as they are
    out = puh.run(_args(tmp_path, basins, "--rain", str(folder), "--basin-crs", "epsg:26913"))
    assert "area 0.0004 km2" in (out / "unit_hydrograph.txt").read_text()
    # a polygon in longitude and latitude: the corners of a square of 1.6 km on UTM 13N
    # (EPSG:26913), east of the central meridian, on a rain grid of 1 km cells
    to_ll = pyproj.Transformer.from_crs("EPSG:26913", "EPSG:4326", always_xy=True)
    corners = [(520200.0, 4420200.0), (521800.0, 4420200.0), (521800.0, 4421800.0),
               (520200.0, 4421800.0)]
    _geojson(tmp_path / "ll.geojson", [[to_ll.transform(x, y) for x, y in corners]])
    head = {"ncols": 4.0, "nrows": 3.0, "xllcorner": 519000.0, "yllcorner": 4420000.0,
            "cellsize": 1000.0}
    rain = np.zeros((3, 4))
    rain[1:, 1:3] = 12.0                    # on the four cells of the square only
    for k, a in enumerate((rain, 0.0 * rain)):
        _write_asc(folder / "rain" / f"g{k}.asc", a, head)
    basins = "up point 1 2 basin=ll.geojson tc_h=0.25 cn=100\n"
    out = puh.run(_args(tmp_path, basins, "--rain", str(folder), "--basin-crs", "EPSG:4326"))
    report = (out / "unit_hydrograph.txt").read_text()
    assert "area 2.56 km2" in report and "rain 6 mm, rain excess 6 mm" in report
    assert "1 polygon(s), 4 rain cells under the basin" in report
    # without the option the polygon is far outside the rain grid
    with pytest.raises(PrepError, match="100 % of the basin is outside the rain grid"):
        puh.run(_args(tmp_path, basins, "--rain", str(folder)))


def test_rain_index_errors(tmp_path):
    g = np.ones((3, 4))
    folder = _rain_folder(tmp_path, [g, 0 * g], [0.0, 600.0])
    index = folder / "rain" / "index.txt"
    for text, msg in (("0 g0.asc\n", "fewer than two grids"),
                      ("0 g0.asc\n0 g1.asc\n", "line 2: the times must be finite and increase"),
                      ("0 g0.asc extra\n", "line 1: give a time"), ("x g0.asc\n", "give a time")):
        index.write_text(text)
        with pytest.raises(PrepError, match=msg):
            uh.read_rain_index(folder)
    index.write_text("0 g0.asc\n600 g1.asc\n")
    (folder / "rain.txt").write_text("crs EPSG:26913\n")
    with pytest.raises(PrepError, match="no line 'start'"):
        uh.read_rain_index(folder)
    (folder / "rain.txt").write_text("start now\n")
    with pytest.raises(PrepError, match="no line 'crs'"):
        uh.read_rain_index(folder)
    (folder / "rain.txt").write_text("crs EPSG:26913\nstart now\n")
    times, files, _, _ = uh.read_rain_index(folder)
    head = dict(HEAD, cellsize=5.0)
    _write_asc(files[1], np.ones((3, 4)), head)
    tri = [_ring([(100, 200), (110, 200), (110, 210)])]
    with pytest.raises(PrepError, match="not on the grid of g0.asc"):
        uh.basin_rain(tri, times, files, "b")
    # a rate below 0 under the basin; a grid that is missing; one with a sixth header line
    _write_asc(files[1], -np.ones((3, 4)))
    with pytest.raises(PrepError, match="not finite or is below 0"):
        uh.basin_rain(tri, times, files, "b")
    files[1].unlink()
    with pytest.raises(PrepError, match="g1.asc is not a rain grid of prepare_rain.py"):
        uh.basin_rain(tri, times, files, "b")
    files[1].write_text(files[0].read_text().replace("cellsize 10.0\n",
                                                     "cellsize 10.0\nNODATA_value -9999\n"))
    with pytest.raises(PrepError, match="is not a rain grid of prepare_rain.py"):
        uh.basin_rain(tri, times, files, "b")
    files[0].write_text(files[0].read_text().replace("xllcorner", "xllcenter"))
    with pytest.raises(PrepError, match="g0.asc is not a rain grid of prepare_rain.py"):
        uh.basin_rain(tri, times, files, "b")
