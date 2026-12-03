"""Tests of tools/prepare_design_storm.py against the published worked examples.

The NRCS curve is pinned to the worked example of NEH 630.0407 (Columbus,
OH, 25-year; figures 4-63 to 4-69) and the extraction of a shorter
duration to Example 4-5 (figure 4-35). The PFDS and temporal files are
written here in the layout the PFDS serves (checked 2026-12-03); no network:
--download is given a stand-in.
Run from the repository: python3 -m pytest tools/tests
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

from flume_prep import design_storm as ds  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402

import prepare_design_storm as pds  # noqa: E402

# NEH figure 4-63: 5, 10, 15, 30, 60 min, 2, 3, 6, 12, 24 h (inches)
COLUMBUS_25 = [0.65, 1.00, 1.23, 1.74, 2.25, 2.67, 2.84, 3.36, 3.90, 4.44]

# NEH figures 4-65 to 4-68, 0.0 to 11.9 h at 0.1 h (8.1 h once)
NEH_BEFORE_12 = """
    0.0000 0.0003 0.0007 0.0011 0.0015 0.0020 0.0024 0.0029 0.0034 0.0040 0.0045 0.0051
    0.0057 0.0063 0.0069 0.0076 0.0083 0.0090 0.0097 0.0105 0.0113 0.0121 0.0129 0.0137
    0.0146 0.0155 0.0164 0.0173 0.0183 0.0193 0.0203 0.0213 0.0223 0.0234 0.0245 0.0256
    0.0268 0.0279 0.0291 0.0303 0.0315 0.0328 0.0341 0.0353 0.0367 0.0380 0.0394 0.0408
    0.0422 0.0436 0.0450 0.0465 0.0480 0.0495 0.0511 0.0526 0.0542 0.0558 0.0575 0.0591
    0.0608 0.0625 0.0642 0.0660 0.0677 0.0695 0.0714 0.0732 0.0750 0.0769 0.0788 0.0808
    0.0827 0.0847 0.0867 0.0887 0.0907 0.0928 0.0949 0.0970 0.0991 0.1013 0.1034 0.1056
    0.1078 0.1101 0.1123 0.1146 0.1169 0.1193 0.1216 0.1252 0.1288 0.1325 0.1362 0.1399
    0.1437 0.1476 0.1515 0.1554 0.1594 0.1635 0.1676 0.1717 0.1759 0.1802 0.1818 0.1845
    0.1883 0.1932 0.1993 0.2065 0.2149 0.2243 0.2349 0.2466 0.2657 0.2903 0.3270 0.3770
"""
# NEH figure 4-69, 12.1 to 24.0 h at 0.1 h
NEH_AFTER_12 = """
    0.6230 0.6730 0.7097 0.7343 0.7534 0.7651 0.7757 0.7851 0.7935 0.8007 0.8068 0.8117
    0.8155 0.8182 0.8198 0.8241 0.8283 0.8324 0.8365 0.8406 0.8446 0.8485 0.8524 0.8563
    0.8601 0.8638 0.8675 0.8712 0.8748 0.8784 0.8807 0.8831 0.8854 0.8877 0.8899 0.8922
    0.8944 0.8966 0.8988 0.9009 0.9030 0.9051 0.9072 0.9093 0.9113 0.9133 0.9153 0.9173
    0.9192 0.9212 0.9231 0.9250 0.9268 0.9286 0.9305 0.9323 0.9340 0.9358 0.9375 0.9392
    0.9409 0.9425 0.9442 0.9458 0.9474 0.9489 0.9505 0.9520 0.9535 0.9550 0.9564 0.9578
    0.9592 0.9606 0.9620 0.9633 0.9647 0.9659 0.9672 0.9685 0.9697 0.9709 0.9721 0.9732
    0.9744 0.9755 0.9766 0.9777 0.9787 0.9797 0.9807 0.9817 0.9827 0.9836 0.9845 0.9854
    0.9863 0.9871 0.9879 0.9887 0.9895 0.9903 0.9910 0.9917 0.9924 0.9931 0.9937 0.9943
    0.9949 0.9955 0.9960 0.9966 0.9971 0.9976 0.9980 0.9985 0.9989 0.9993 0.9997 1.0000
"""
# NEH figure 4-35: column 2 (24-hour curve, 0 to 24 h at 0.5 h) and column 5
# (the 6-hour curve, 0 to 6 h at 0.5 h)
FIG_4_35_COL2 = [
    0.0000, 0.0031, 0.0064, 0.0100, 0.0139, 0.0180, 0.0224, 0.0271, 0.0320, 0.0372,
    0.0427, 0.0484, 0.0544, 0.0612, 0.0690, 0.0778, 0.0878, 0.0988, 0.1108, 0.1259,
    0.1454, 0.1693, 0.2057, 0.2712, 0.4763, 0.7288, 0.7943, 0.8307, 0.8546, 0.8741,
    0.8892, 0.9013, 0.9122, 0.9222, 0.9310, 0.9388, 0.9456, 0.9516, 0.9573, 0.9628,
    0.9680, 0.9729, 0.9776, 0.9820, 0.9861, 0.9900, 0.9936, 0.9969, 1.0000]
FIG_4_35_COL5 = [0.0000, 0.0194, 0.0445, 0.0751, 0.1219, 0.2061, 0.4696, 0.7939, 0.8781,
                 0.9249, 0.9555, 0.9806, 1.0000]

ARIS = (1, 2, 5, 10, 25, 50, 100, 200, 500, 1000)
LABELS = ("5-min", "10-min", "15-min", "30-min", "60-min", "2-hr", "3-hr", "6-hr", "12-hr",
          "24-hr", "2-day", "3-day", "4-day", "7-day")


def pfds_text(d25=COLUMBUS_25, units="inches", series="Partial duration",
              dtype="Precipitation depth", volume=8):
    """A PFDS file whose 25-year column is d25 (5 min to 24 h); the other
    columns are d25 scaled by the ARI, the multi-day rows 24 h scaled. The
    Columbus depths are of Volume 2; the file says `volume` so that it goes
    with the Volume 8 temporal files written here."""
    rows = list(d25) + [d25[-1] * f for f in (1.1, 1.2, 1.3, 1.5)]
    lines = [f"Point precipitation frequency estimates ({units})",
             f"NOAA Atlas 14 Volume {volume} Version 2", f"Data type: {dtype}",
             f"Time series type: {series}", "Project area: Ohio River Basin",
             "Latitude: 39.9900 Degree", "Longitude: -82.8800 Degree", "", "",
             "PRECIPITATION FREQUENCY ESTIMATES",
             "by duration for ARI (years):, " + ",".join(map(str, ARIS))]
    for lab, d in zip(LABELS, rows):
        lines.append(f"{lab}:, " + ",".join(f"{d * (a / 25) ** 0.2:.6g}" for a in ARIS))
    lines += ["", "Date/time (GMT):  Thu Dec  3 15:54:48 2026"]
    return "\n".join(lines) + "\n"


def temporal_text(hours=24, step=0.5):
    """An Atlas 14 temporal file: in the q-th quartile and percent p the
    cumulative percentage is 100 (t/T)^(q p / 100), the all-cases table 100 t/T."""
    t = np.arange(round(hours / step) + 1) * step
    lines = ["Tabulated temporal distribution data for NOAA Atlas 14 Volume 8: "
             "Midwestern Region  1",
             "This is a comma delimited file containing temporal distribution data for all "
             f"four quartile cases  and for all cases combined for the {hours}-hour duration.",
             ""]
    for q, name in enumerate(("FIRST-QUARTILE", "SECOND-QUARTILE", "THIRD-QUARTILE",
                              "FOURTH-QUARTILE", "ALL"), 1):
        lines += [f"CUMULATIVE PERCENTAGES OF TOTAL PRECIPITATION FOR {name} CASES",
                  "Time,Percent of occurrence",
                  "hours," + ",".join(f"{p}%" for p in ds.PERCENTS)]
        for tk in t:
            vals = [100.0 * (tk / hours) ** (1.0 if q == 5 else q * p / 100.0)
                    for p in ds.PERCENTS]
            lines.append(f"{tk:g}," + ",".join(f"{v:.2f}" for v in vals))
        lines.append("")
    return "\n".join(lines) + "\n"


def args(tmp_path, *extra, text=None):
    f = tmp_path / "pfds.csv"
    if text is not False:
        f.write_text(pfds_text() if text is None else text)
    return pds.parse(["--pfds", str(f), "--out", str(tmp_path / "out"), *extra])


def read_hyetograph(path):
    rows = []
    for ln in path.read_text().splitlines():
        ln = ln.split("#")[0].split()
        if ln:
            rows.append((float(ln[0]), float(ln[1])))
    return np.array(rows)


def depth_of(h):
    """The depth (mm) of a hyetograph held from each time to the next."""
    return float((h[:-1, 1] * np.diff(h[:, 0]) / 3600.0).sum())


# --- the NEH curve -------------------------------------------------------------

def test_nrcs_curve_is_neh_worked_example():
    """Figures 4-65 to 4-69 to their 4 printed decimals; 12.0 h to step 8's 5."""
    t, crr = ds.nrcs_curve(COLUMBUS_25)
    assert t.size == 241 and t[0] == 0.0 and t[-1] == 24.0
    neh = [float(v) for v in NEH_BEFORE_12.split()] + [np.nan] + \
          [float(v) for v in NEH_AFTER_12.split()]
    k = ~np.isnan(neh)
    assert np.max(np.abs(crr[k] - np.array(neh)[k])) <= 5e-5 + 1e-12
    assert crr[120] == pytest.approx(0.46081, abs=5e-6)
    assert crr[121] == pytest.approx(0.62297, abs=5e-6)


def test_nrcs_curve_keeps_the_preliminary_points():
    """Figure 4-64: the curve passes through 0.5 -+ ratio/2 at the nested times."""
    t, crr = ds.nrcs_curve(COLUMBUS_25)
    r = np.array(COLUMBUS_25) / COLUMBUS_25[-1]
    for h, ratio in ((6.0, r[8]), (9.0, r[7]), (10.5, r[6]), (11.0, r[5]), (11.5, r[4])):
        i = round(h * 10)
        assert crr[i] == pytest.approx(0.5 - ratio / 2, abs=1e-12)
        assert crr[240 - i] == pytest.approx(0.5 + ratio / 2, abs=1e-12)


@pytest.mark.parametrize("hours", (1, 2, 3, 6, 12))
def test_middle_of_the_nrcs_curve_holds_the_duration(hours):
    """The window 12 -+ d/2 holds the d-hour ratio exactly: the d-hour storm
    holds the Atlas 14 d-hour depth (NEH 630.0405 (5))."""
    t, crr = ds.nrcs_curve(COLUMBUS_25)
    i = round((12 - hours / 2) * 10)
    j = round((12 + hours / 2) * 10)
    k = (1, 2, 3, 6, 12).index(hours) + 4
    assert crr[j] - crr[i] == pytest.approx(COLUMBUS_25[k] / COLUMBUS_25[-1], abs=1e-12)


def test_peak_six_minutes_hold_the_six_minute_ratio():
    """Step 8: 12.0 to 12.1 h holds r5 + 0.2 (r10 - r5) of the 24-hour depth."""
    t, crr = ds.nrcs_curve(COLUMBUS_25)
    r5, r10 = COLUMBUS_25[0] / 4.44, COLUMBUS_25[1] / 4.44
    assert crr[121] - crr[120] == pytest.approx(r5 + 0.2 * (r10 - r5), abs=1e-12)
    assert np.argmax(np.diff(crr)) == 120


def test_extract_is_example_4_5():
    """Figure 4-35: column 5 from column 2, to its printed 4 decimals (one
    more unit: column 5 was computed from the unrounded column 2)."""
    t, f = ds.extract(np.arange(49) * 0.5, np.array(FIG_4_35_COL2), 6)
    assert np.allclose(t, np.arange(13) * 0.5)
    assert np.max(np.abs(f - FIG_4_35_COL5)) <= 1e-4


def test_extract_needs_the_window_on_the_curve():
    with pytest.raises(PrepError, match=r"--duration 5\.5: 9\.25 h and 14\.75 h"):
        ds.extract(np.arange(49) * 0.5, np.array(FIG_4_35_COL2), 5.5)


def test_rises_of_the_neh_example():
    """The NEH example data rise once in incremental intensity: 3 to 6 h
    (0.52 / 3 in/h) above 2 to 3 h (0.17 in/h)."""
    r = ds.rises(COLUMBUS_25)
    assert [x[0] for x in r] == ["6-hr"]
    assert r[0][1] == pytest.approx(0.17) and r[0][2] == pytest.approx(0.52 / 3)


def test_nrcs_curve_needs_increasing_depths():
    d = list(COLUMBUS_25)
    d[6] = d[5]
    with pytest.raises(PrepError, match="must increase with the duration"):
        ds.nrcs_curve(d)


# --- the files -----------------------------------------------------------------

def test_pfds_file_is_read(tmp_path):
    f = tmp_path / "p.csv"
    f.write_text(pfds_text())
    p = ds.Pfds(f)
    assert p.aris == list(map(float, ARIS))
    assert ds.nrcs_depths(p, 25.0) == pytest.approx(COLUMBUS_25, rel=1e-6)
    assert p.get("4-day", 25.0) == pytest.approx(4.44 * 1.3, rel=1e-6)
    assert (p.lat, p.lon) == ("39.9900", "-82.8800")


@pytest.mark.parametrize("change, message", [
    (dict(units="millimeters"), "must be in inches"),
    (dict(series="Annual maximum"), "must be 'Partial duration'"),
    (dict(dtype="Precipitation intensity"), "must be 'Precipitation depth'"),
])
def test_pfds_file_kinds_refused(tmp_path, change, message):
    f = tmp_path / "p.csv"
    f.write_text(pfds_text(**change))
    with pytest.raises(PrepError, match=message):
        ds.Pfds(f)


@pytest.mark.parametrize("edit, message", [
    (lambda s: "hello\n" + s, "not a PFDS file"),
    (lambda s: s.replace("by duration for ARI (years):", "by ARI:"), "no line 'by duration"),
    (lambda s: s.replace("60-min:, ", "60-min:, x"), r"60-min: 'x.*' is not a number"),
    (lambda s: s.replace("60-min:, ", "60-min:, 1,"), "has 11 values for 10"),
    (lambda s: s.replace("2-hr:", "60-min:"), "the row 60-min is there twice"),
    (lambda s: re.sub(r"60-min:, [^,]+", "60-min:, nan", s), "60-min: 'nan' is not finite"),
])
def test_pfds_file_errors(tmp_path, edit, message):
    f = tmp_path / "p.csv"
    f.write_text(edit(pfds_text()))
    with pytest.raises(PrepError, match=message):
        ds.Pfds(f)


def test_temporal_file_is_read(tmp_path):
    f = tmp_path / "t.csv"
    f.write_text(temporal_text())
    tf = ds.Temporal(f, 24)
    t, frac = tf.curve("third", 30, 24)
    assert np.allclose(t, np.arange(49) * 0.5)
    assert np.allclose(frac, np.round(100 * (t / 24) ** 0.9, 2) / 100)
    t, frac = tf.curve("all", 90, 24)
    assert np.allclose(frac, np.round(100 * t / 24, 2) / 100)


@pytest.mark.parametrize("edit, call, message", [
    (lambda s: "x\n" + s, None, "not an Atlas 14 temporal"),
    (lambda s: s, (12,), r"for 24 h, not --duration 12"),
    (lambda s: s.replace("FOURTH-QUARTILE", "FIFTH"), ("fourth", 50, 24), "no fourth cases"),
    (lambda s: s.replace("\n12,", "\n12.25,"), ("first", 50, 24), "in equal steps"),
    (lambda s: s.replace("\n24,100.00", "\n24,99.00"), ("first", 90, 24), "rise from 0 to 100"),
    (lambda s: s.replace("\n12,", "\n12,9", 1), ("first", 90, 24), "rise from 0 to 100"),
    (lambda s: s.replace("90%", "95%"), ("first", 90, 24), "--percent 90: not a column"),
])
def test_temporal_file_errors(tmp_path, edit, call, message):
    f = tmp_path / "t.csv"
    f.write_text(edit(temporal_text()))
    with pytest.raises(PrepError, match=message):
        if call is None or len(call) == 1:
            ds.Temporal(f, 24 if call is None else call[0])
        else:
            ds.Temporal(f, 24).curve(*call)


# --- the tool ------------------------------------------------------------------

@pytest.mark.parametrize("hours, k", [(1, 4), (2, 5), (3, 6), (6, 7), (12, 8), (24, 9)])
def test_nrcs_storm_holds_the_atlas14_depth(tmp_path, hours, k):
    out = pds.run(args(tmp_path, "--ari", "25", "--duration", str(hours)), log=lambda m: None)
    h = read_hyetograph(out / "hyetograph.txt")
    assert h[0, 0] == 0 and h[-1, 0] == hours * 3600 and h[-1, 1] == 0
    assert np.all(np.diff(h[:, 0]) == 360) and np.all(h[:, 1] >= 0)
    assert depth_of(h) == pytest.approx(COLUMBUS_25[k] * 25.4, rel=1e-9)
    # the peak 6 minutes begin at 12.0 h of the 24-hour curve
    i = int(np.argmax(h[:, 1]))
    assert h[i, 0] == hours * 1800
    r5, r10 = COLUMBUS_25[0], COLUMBUS_25[1]
    assert h[i, 1] * 0.1 == pytest.approx((r5 + 0.2 * (r10 - r5)) * 25.4, rel=1e-8)
    facts = (out / "design_storm.txt").read_text()
    assert f"duration_h {hours}\n" in facts and "note the incremental intensity rises " \
        "at 6-hr" in facts
    inputs = (out / "rain.inputs").read_text()
    assert "flume.rain.type = hyetograph\n" in inputs
    assert f'flume.rain.file = "{out / "hyetograph.txt"}"\n' in inputs
    assert "flume.rain.interpolation = step\n" in inputs


def test_nrcs_storm_against_neh_table(tmp_path):
    """The rates of the 24-hour storm are the 0.1-hour increments of figures
    4-65 to 4-69 times 4.44 in (to the printed decimals)."""
    out = pds.run(args(tmp_path, "--ari", "25"), log=lambda m: None)
    h = read_hyetograph(out / "hyetograph.txt")
    cum = np.concatenate(([0.0], np.cumsum(h[:-1, 1] * 0.1))) / (4.44 * 25.4)
    neh = np.array([float(v) for v in NEH_BEFORE_12.split()] + [0.46081] +
                   [float(v) for v in NEH_AFTER_12.split()])
    assert np.max(np.abs(cum - neh)) <= 5e-5 + 1e-9


def test_coarser_step_keeps_the_curve_at_its_times(tmp_path):
    fine = read_hyetograph(pds.run(args(tmp_path, "--ari", "100"), log=lambda m: None)
                           / "hyetograph.txt")
    out = pds.run(args(tmp_path, "--ari", "100", "--step", "1800",
                       "--out", str(tmp_path / "c")), log=lambda m: None)
    coarse = read_hyetograph(out / "hyetograph.txt")
    assert np.all(np.diff(coarse[:, 0]) == 1800)
    means = fine[:-1, 1].reshape(-1, 5).mean(axis=1)
    assert np.allclose(coarse[:-1, 1], means, rtol=1e-9)
    assert depth_of(coarse) == pytest.approx(depth_of(fine), rel=1e-9)


def test_start_shifts_the_storm(tmp_path):
    out = pds.run(args(tmp_path, "--ari", "10", "--duration", "6", "--start", "7200"),
                  log=lambda m: None)
    h = read_hyetograph(out / "hyetograph.txt")
    assert tuple(h[0]) == (0.0, 0.0) and h[1, 0] == 7200 and h[-1, 0] == 7200 + 6 * 3600
    assert "start_s 7200\n" in (out / "design_storm.txt").read_text()


def test_atlas14_storm(tmp_path):
    t = tmp_path / "t.csv"
    t.write_text(temporal_text())
    out = pds.run(args(tmp_path, "--ari", "25", "--pattern", "atlas14", "--temporal", str(t),
                       "--quartile", "second", "--percent", "70"), log=lambda m: None)
    h = read_hyetograph(out / "hyetograph.txt")
    assert np.all(np.diff(h[:, 0]) == 1800)
    assert depth_of(h) == pytest.approx(4.44 * 25.4, rel=1e-9)
    tt = np.arange(49) * 0.5
    cum = np.round(100 * (tt / 24) ** 1.4, 2) / 100 * 4.44 * 25.4
    assert np.allclose(h[:-1, 1], np.diff(cum) / 0.5, rtol=1e-9)
    facts = (out / "design_storm.txt").read_text()
    assert "quartile second\npercent 70\n" in facts and "note" not in facts


def test_atlas14_96_hours_takes_the_4_day_row(tmp_path):
    t = tmp_path / "t.csv"
    t.write_text(temporal_text(96, 1.0))
    out = pds.run(args(tmp_path, "--ari", "25", "--duration", "96", "--pattern", "atlas14",
                       "--temporal", str(t), "--quartile", "all"), log=lambda m: None)
    h = read_hyetograph(out / "hyetograph.txt")
    assert np.all(np.diff(h[:, 0]) == 3600)
    assert depth_of(h) == pytest.approx(4.44 * 1.3 * 25.4, rel=1e-6)
    tt = np.arange(97)
    assert np.allclose(h[:-1, 1], np.diff(np.round(100 * tt / 96, 2)) / 100 * 4.44 * 1.3 * 25.4,
                       rtol=1e-9)


@pytest.mark.parametrize("extra, message", [
    (["--ari", "30"], r"--ari 30: not a return period"),
    (["--ari", "25", "--duration", "5"], r"--duration 5\.0: with --pattern nrcs one of 1, 2, 3"),
    (["--ari", "25", "--duration", "0.999999999"], r"--duration 0\.999999999: with"),
    (["--ari", "25", "--pattern", "atlas14", "--duration", "3"],
     r"--duration 3\.0: with --pattern atlas14 one of 6, 12, 24, 96"),
    (["--ari", "25", "--quartile", "first"], r"--quartile: only with --pattern atlas14"),
    (["--ari", "25", "--percent", "50", "--temporal", "x"],
     r"--temporal, --percent: only with --pattern atlas14"),
    (["--ari", "25", "--pattern", "atlas14", "--quartile", "first"],
     "--temporal FILE is required"),
    (["--ari", "25", "--pattern", "atlas14", "--temporal", "x"], "--quartile is required"),
    (["--ari", "25", "--pattern", "atlas14", "--temporal", "x", "--quartile", "all",
      "--percent", "55"], r"--percent 55: one of 10, 20"),
    (["--ari", "25", "--step", "500"], r"--step 500\.0: a multiple of 360 s that divides"),
    (["--ari", "25", "--step", "360.0001"], r"--step 360\.0001: a multiple"),
    (["--ari", "25", "--step", "0"], r"--step 0\.0: a multiple of 360 s"),
    (["--ari", "25", "--step", "nan"], r"--step nan: a multiple of 360 s"),
    (["--ari", "25", "--duration", "1", "--step", "2520"], r"--step 2520\.0: .* divides"),
    (["--ari", "25", "--start", "inf"], r"--start inf: from 0 to 1e\+09 s"),
    (["--ari", "25", "--start", "-1800"], r"--start -1800\.0: from 0 to 1e\+09 s"),
    (["--ari", "25", "--start", "1e20"], r"--start 1e\+20: from 0 to 1e\+09 s"),
    (["--ari", "25", "--out", "/tmp/a\"b"], r"--out /tmp/a\"b: a path with a double quote"),
    (["--ari", "25", "--lat", "40"], r"--lat: only with --download"),
    (["--ari", "25", "--download", "--lat", "40"], "--download needs --lat and --lon"),
    (["--ari", "25", "--download", "--lat", "91", "--lon", "0"], r"--lat 91.0: from -90"),
    (["--ari", "25", "--download", "--lat", "40", "--lon", "-181"], r"--lon -181.0: from"),
    (["--ari", "25", "--download", "--lat", "40", "--lon", "-90", "--pattern", "atlas14",
      "--temporal", "t", "--quartile", "all"], "needs --area"),
    (["--ari", "25", "--download", "--lat", "40", "--lon", "-90", "--pattern", "atlas14",
      "--temporal", "t", "--quartile", "all", "--area", "5"], r"--area 5: 1, 2, 3 or 4"),
])
def test_option_errors(tmp_path, extra, message):
    with pytest.raises(PrepError, match=message):
        pds.run(args(tmp_path, *extra), log=lambda m: None)


def test_falling_curve_is_refused(tmp_path):
    """A 2-hour depth far above the 60-minute one bends the parabola of step 5
    below CRR(10.5) just after 10.5 h; the tool stops rather than write a
    negative rate."""
    d = list(COLUMBUS_25)
    d[5], d[6], d[7] = 3.40, 3.45, 3.60
    with pytest.raises(PrepError, match=r"curve of 25 years falls from 10\.5 h to 10\.6 h"):
        pds.run(args(tmp_path, "--ari", "25", text=pfds_text(d)), log=lambda m: None)


# --- --download ----------------------------------------------------------------

def test_download_writes_once_with_a_record(tmp_path):
    calls = []

    def stand_in(url, timeout):
        calls.append(url)
        return pfds_text().encode() if "fe_text_mean" in url else temporal_text().encode()

    a = args(tmp_path, "--ari", "25", "--download", "--lat", "39.99", "--lon", "-82.88",
             "--pattern", "atlas14", "--temporal", str(tmp_path / "t.csv"),
             "--quartile", "first", "--area", "2", text=False)
    out = pds.run(a, log=lambda m: None, open_url=stand_in)
    assert calls == [
        "https://hdsc.nws.noaa.gov/cgi-bin/new/fe_text_mean.csv?lat=39.9900&lon=-82.8800"
        "&data=depth&units=english&series=pds",
        "https://hdsc.nws.noaa.gov/pub/hdsc/data/mw/mw_2_24h_temporal.csv"]
    rec = json.loads((tmp_path / "pfds.csv.request.json").read_text())
    assert rec["request"] == {"lat": "39.9900", "lon": "-82.8800", "data": "depth",
                              "units": "english", "series": "pds"}
    assert "pfds_source downloaded" in (out / "design_storm.txt").read_text()
    # again: both kept
    out = pds.run(a, log=lambda m: None, open_url=stand_in)
    assert len(calls) == 2
    assert "pfds_source kept" in (out / "design_storm.txt").read_text()
    # another point: the file there is not this one
    a.lat = 40.5
    with pytest.raises(PrepError, match="downloaded for another request"):
        pds.run(a, log=lambda m: None, open_url=stand_in)


def test_download_refuses_a_file_without_record(tmp_path):
    a = args(tmp_path, "--ari", "25", "--download", "--lat", "40", "--lon", "-90")
    with pytest.raises(PrepError, match=r"no record of its download \(pfds\.csv\.request"):
        pds.run(a, log=lambda m: None, open_url=lambda url, timeout: b"")


def test_main_prints_the_facts(tmp_path, capsys):
    a = args(tmp_path, "--ari", "25")
    pds.main(["--pfds", str(a.pfds), "--ari", "25", "--out", str(a.out)])
    assert "depth_in 4.44\n" in capsys.readouterr().out
    with pytest.raises(SystemExit, match=r"prepare_design_storm.py: --ari 3: not"):
        pds.main(["--pfds", str(a.pfds), "--ari", "3", "--out", str(a.out)])


def test_step_is_snapped_to_the_multiple(tmp_path):
    """A step within 1e-9 of a multiple writes the multiple."""
    out = pds.run(args(tmp_path, "--ari", "25", "--duration", "1", "--step", "720.0000001"),
                  log=lambda m: None)
    h = read_hyetograph(out / "hyetograph.txt")
    assert list(h[:, 0]) == [0, 720, 1440, 2160, 2880, 3600]
    assert "1440.0000002" not in (out / "hyetograph.txt").read_text()


def test_volumes_must_agree(tmp_path):
    t = tmp_path / "t.csv"
    t.write_text(temporal_text())
    with pytest.raises(PrepError, match=r"--temporal .*: Atlas 14 Volume 8, and --pfds .* "
                                        r"is Volume 2"):
        pds.run(args(tmp_path, "--ari", "25", "--pattern", "atlas14", "--temporal", str(t),
                     "--quartile", "all", text=pfds_text(volume=2)), log=lambda m: None)


def test_download_of_temporal_needs_volume_8(tmp_path):
    a = args(tmp_path, "--ari", "25", "--download", "--lat", "30", "--lon", "-97",
             "--pattern", "atlas14", "--temporal", str(tmp_path / "t.csv"),
             "--quartile", "all", "--area", "1", text=False)
    with pytest.raises(PrepError, match=r"Volume 8 only, and --pfds .* is Volume 11"):
        pds.run(a, log=lambda m: None,
                open_url=lambda url, timeout: pfds_text(volume=11).encode())
    assert not (tmp_path / "t.csv").exists()


def test_download_of_an_error_page_keeps_nothing(tmp_path):
    calls = []

    def stand_in(url, timeout):
        calls.append(url)
        return b"<html>Service unavailable</html>"

    a = args(tmp_path, "--ari", "25", "--download", "--lat", "40", "--lon", "-90", text=False)
    for _ in range(2):
        with pytest.raises(PrepError, match=r"--pfds: the download from .* is not the file, "
                                            r"nothing kept: --pfds it: not a PFDS file"):
            pds.run(a, log=lambda m: None, open_url=stand_in)
    assert len(calls) == 2
    assert sorted(p.name for p in tmp_path.iterdir()) == []


def test_temporal_nan_is_refused(tmp_path):
    f = tmp_path / "t.csv"
    f.write_text(re.sub(r"\n1,[^,]+,", "\n1,nan,", temporal_text(), count=1))
    with pytest.raises(PrepError, match="rise from 0 to 100"):
        ds.Temporal(f, 24).curve("first", 90, 24)


@pytest.mark.parametrize("edit, message", [
    (lambda s: s.replace("(years):, 1,2,", "(years):, 1,1,"), "a return period is there twice"),
    (lambda s: s.replace("PRECIPITATION FREQUENCY ESTIMATES",
                         "by duration for ARI (years):, 1,2"), "two lines 'by duration"),
])
def test_pfds_header_errors(tmp_path, edit, message):
    f = tmp_path / "p.csv"
    f.write_text(edit(pfds_text()))
    with pytest.raises(PrepError, match=message):
        ds.Pfds(f)


def test_pfds_with_byte_order_mark(tmp_path):
    f = tmp_path / "p.csv"
    f.write_text("\ufeff" + pfds_text(), encoding="utf-8")
    assert ds.Pfds(f).volume == "8"


def test_out_that_is_a_file(tmp_path):
    (tmp_path / "plain_file").write_text("")
    with pytest.raises(PrepError, match=r"--out .*plain_file: cannot make the directory"):
        pds.run(args(tmp_path, "--ari", "25", "--out", str(tmp_path / "plain_file")),
                log=lambda m: None)


@pytest.mark.parametrize("depths, where, piece", [
    # a 12-hour depth close to the 24-hour one, P12 - P6 > 1.25 (P24 - P12): the
    # step-3 parabola starts below 0 (the numerics review found such data at
    # arid western sites)
    ([0.65, 1.00, 1.23, 1.74, 2.25, 2.67, 2.84, 3.36, 4.30, 4.44], r"0\.0 h to 0\.1 h",
     "step 3"),
    (None, r"10\.5 h to 10\.6 h", "step 5"),
])
def test_falling_curve_names_its_piece(tmp_path, depths, where, piece):
    d = list(COLUMBUS_25)
    if depths is None:
        d[5], d[6], d[7] = 3.40, 3.45, 3.60
    else:
        d = depths
    with pytest.raises(PrepError, match=rf"falls from {where} \(the parabola of {piece}.*"
                                        r"Use --pattern atlas14"):
        pds.run(args(tmp_path, "--ari", "25", text=pfds_text(d)), log=lambda m: None)
