#!/usr/bin/env python3
"""Unit tests of the helpers behind prepare_bear_creek.py and
compare_bear_creek.py (tools/flume_prep/gauged_basin.py and basin_scores.py,
on the Bear Creek site), with no download (CTest bear_creek_helpers). Each test is against a value
worked by hand from Table 4-7 of the SWMM manual, or against a closed
form. Exit 1 on the first failure. Needs numpy.
"""
import contextlib
import datetime as dt
import io
import json
import os
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tools"))
import compare_ef5 as K  # noqa: E402
import compare_flash as L  # noqa: E402
import compare_storms as T  # noqa: E402
import find_storms as F  # noqa: E402
import fit_dry_weather as W  # noqa: E402
import prepare_bear_creek  # noqa: E402
import prepare_ef5 as E  # noqa: E402
import prepare_warm_up as U  # noqa: E402
from flume_prep import basin_plot  # noqa: E402
from flume_prep import basin_scores as C  # noqa: E402
from flume_prep import gauged_basin as P  # noqa: E402

P.configure(prepare_bear_creek.SITE)

INCH = 25.4


def check(ok, what):
    if not ok:
        print(f"test_bear_creek.py: FAIL: {what}")
        sys.exit(1)
    print(f"ok  {what}")


def fails(f, *args):
    try:
        f(*args)
    except SystemExit:
        return True
    return False


def comp(pct, tex, db=None, frag=0.0):
    return dict(pct=pct, texdesc=tex, db=db, w3=None, frag=frag)


def test_soil_grids():
    # unit 1: 70 % gravelly sandy loam (bulk density 1.5, 10 % fragments) and
    # 30 % bedrock; unit 2: rubble only; 0: no map unit
    units = {1: [comp(70, "Gravelly sandy loam", db=1.5, frag=10.0),
                 comp(30, "Unweathered bedrock")],
             2: [comp(100, "Boulders")]}
    mukey = np.array([[1, 1, 2], [1, 0, 2]])
    basin = np.array([[True, True, True], [True, False, True]])
    cond, suction, frac, poro, psi_b, phi_b, in_basin = P.soil_grids(mukey, [1, 2], units, basin)
    k1 = 0.70 * 0.43 * INCH
    p1 = (1.0 - 1.5 / 2.65) * 0.90
    check(np.allclose(cond, [[k1, k1, 0.0], [k1, 0.0, 0.0]], rtol=1e-14, atol=0),
          f"conductivity: {k1:.4f} mm/h on unit 1 (rock as 0), 0 on rubble and outside")
    check(np.allclose(suction, 4.33 * INCH, rtol=1e-14, atol=0),
          "suction: sandy loam 4.33 in everywhere (rubble and outside take the basin mean)")
    check(np.allclose(frac, [[0.7, 0.7, 0.0], [0.7, 0.0, 0.0]], rtol=1e-14, atol=0),
          "soil fraction 0.7 on unit 1, 0 on rubble and outside")
    check(np.allclose(poro, p1, rtol=1e-14, atol=0),
          f"porosity {p1:.5f} (whole soil) everywhere, from unit 1")
    check(in_basin == {1: 3, 2: 2}, "basin cells counted per map unit")
    check(fails(P.soil_grids, mukey, [1, 2], {1: [comp(100, "Bedrock")], 2: units[2]}, basin),
          "a basin with no soil stops")


def test_conductivity_from_ssurgo():
    # the rows of sda_components(organic=False): unit 1 has a sandy loam read
    # at 5 cm (below the litter) and bedrock; unit 2 a loam read at 0 cm
    rows = [dict(mukey=1, cokey=11, comppct_r=70, texdesc="Gravelly sandy loam",
                 dbthirdbar_r=1.5, wthirdbar_r=None, fragvol=10, hzdept_r=5),
            dict(mukey=1, cokey=12, comppct_r=30, texdesc="Unweathered bedrock",
                 dbthirdbar_r=None, wthirdbar_r=None, fragvol=None, hzdept_r=0),
            dict(mukey=2, cokey=21, comppct_r=100, texdesc="Loam",
                 dbthirdbar_r=1.4, wthirdbar_r=None, fragvol=0, hzdept_r="0")]
    ksat = {"11": {"0": 400.0, "5": 28.0}, "21": {"0": None}}
    units = P.components_by_unit(rows, ksat)
    check(abs(units[1][0]["ksat"] - 100.8) < 1e-12 and units[2][0]["ksat"] is None,
          "ksat of the horizon the component is read at: 28 um/s at 5 cm is 100.8 mm/h")
    check("ksat" not in P.components_by_unit(rows)[1][0], "no ksat without a table")
    check(P.units_without_ksat(units, [1, 2]) == ([], [2]),
          "unit 2 has a soil component whose horizon has no ksat; bedrock needs none")
    gone = P.components_by_unit(rows, {"11": {"5": 28.0}})
    check(P.units_without_ksat(gone, [1, 2]) == ([2], []),
          "a table without component 21: unit 2 is not in the source (bedrock 12 needs none)")
    for bad in (0.0, -2.0, float("nan")):
        zero = P.components_by_unit(rows, {"11": {"5": 28.0}, "21": {"0": bad}})
        check(P.units_without_ksat(zero, [1, 2]) == ([], [2]),
              f"a ksat of {bad} is no usable value, as map_unit_soil has it")
    check(fails(P.components_by_unit,
                [{k: v for k, v in rows[0].items() if k != "hzdept_r"}], ksat),
          "rows without the top depth of their horizon stop with a ksat table")
    mukey = np.array([[1, 1, 2], [1, 0, 2]])
    basin = np.array([[True, True, False], [True, False, False]])
    try:
        P.soil_grids(mukey, [1, 2], units, basin, "ksat")
        msg = ""
    except SystemExit as e:
        msg = str(e)
    check("--conductivity ssurgo: component 21" in msg and "must be finite and above 0" in msg,
          "a soil component with no ksat stops, and the message names the option")
    cond, suction, frac, poro, *_ = P.soil_grids(mukey, [1, 2], units, basin, "ksat", [2])
    k1, k2 = 0.70 * 100.8, 0.13 * INCH
    check(np.allclose(cond, [[k1, k1, k2], [k1, 0.0, k2]], rtol=1e-14, atol=0),
          f"conductivity {k1:.2f} mm/h from ksat on unit 1 (rock as 0); unit 2, outside the "
          f"basin, keeps the table ({k2:.3f})")
    base = P.soil_grids(mukey, [1, 2], P.components_by_unit(rows), basin)
    kept = P.soil_grids(mukey, [1, 2], units, basin)
    check(all(np.array_equal(x, y) for x, y in zip(base[:4], kept[:4])),
          "the default reads no ksat: the same four grids")
    check(np.array_equal(suction, base[1]) and np.array_equal(frac, base[2])
          and np.array_equal(poro, base[3]), "suction, soil fraction and porosity do not change")
    # the line of case.txt
    line = P.conductivity_line("ssurgo_tables t", [10.15, 100.8, 360.0],
                               np.array([0.0, 5.0, 10.0, 70.56, 70.56, 70.56, 200.0, 200.0, 200.0, 200.0]), [3, 4], [2])
    check(line == "conductivity ssurgo_ksat source ssurgo_tables t soil_components_in_basin 3 "
                  "ksat_mm_h min 10.15 max 360.00 basin_cells_mm_h median 70.56 "
                  "below_10_percent 20.0 units_outside_basin_from_texture 3 not_in_source 2 "
                  "no_value 1", "case.txt: the conductivity line")
    # the source of the table: a folder, the stored answer, or Soil Data Access
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        t = Path(tmp)
        asked = []

        def fetch(url, body, headers):
            asked.append(1)
            return json.dumps({"Table": [["cokey", "hzdept_r", "ksat_r"],
                                         [11, 5, 28]]}).encode()
        check(fails(P.load_ksat, t, [1, 2], None, False, fetch) and not asked,
              "no stored ksat and no --download stops")
        k, src, cache = P.load_ksat(t, [1, 2], None, True, fetch)
        check(k == {"11": {"5": 28.0}} and cache == t / "sda_ksat.json" and len(asked) == 1
              and not cache.exists() and src == f"Soil_Data_Access {cache}",
              "Soil Data Access is asked once; the answer is not stored before the basin check")
        cache.write_text(json.dumps({"mukeys": [1, 2], "ksat": k}))
        k2, _, c2 = P.load_ksat(t, [1, 2], None, False, fetch)
        check(k2 == k and c2 is None and len(asked) == 1, "the stored answer is read back")
        for bad in ('{"mukeys": [1, 3], "ksat": {}}', '{"mukeys": [1, 2], "ksat": []}',
                    '{"mukeys": [1, 2]}', "not json"):
            cache.write_text(bad)
            check(fails(P.load_ksat, t, [1, 2], None, False, fetch),
                  f"a stored answer that is {bad[:28]} is not used")
        check(P.load_ksat(t, [1, 2], None, True, fetch)[2] == cache and len(asked) == 2,
              "and Soil Data Access is asked again with --download")
        (t / "mstab.txt").write_text('"chorizon"|"x"|"chorizon"\n')
        (t / "mstabcol.txt").write_text(
            '"chorizon"|1|"cokey"\n"chorizon"|2|"hzdept_r"\n"chorizon"|3|"ksat_r"\n')
        (t / "chorizon.txt").write_text('"11"|5|28\n')
        k3, src3, c3 = P.load_ksat(t, [1, 2], t, False, fetch)
        check(k3 == {"11": {"5": 28.0}} and c3 is None and src3 == f"ssurgo_tables {t}"
              and len(asked) == 2, "--ssurgo-tables: the folder is read, nothing asked or stored")
        check(fails(P.load_ksat, t, [1, 2], t / "none", False, fetch),
              "a folder that is not a SSURGO download stops")
    # options
    o = ["--data", "d", "--out", "o"]
    check(P.options(o).conductivity == "texture", "options: the texture table by default")
    check(P.options(o + ["--conductivity", "ssurgo"]).conductivity == "ssurgo",
          "--conductivity ssurgo is taken")
    check(fails(P.options, o + ["--conductivity", "fast"]), "--conductivity fast stops")
    check(not fails(P.options, o + ["--conductivity", "ssurgo", "--ssurgo-tables", "t"]),
          "--ssurgo-tables is taken with --conductivity ssurgo and no --soil-water")
    try:
        P.options(o + ["--ssurgo-tables", "t"])
        msg = ""
    except SystemExit as e:
        msg = str(e)
    check("--ssurgo-tables is used only with --soil-water or --conductivity ssurgo" in msg,
          "--ssurgo-tables alone stops and names both uses")


def test_screen_column():
    import screen_soil_water as S
    # one cell, 10 mm/h for 3 steps of 1 h then dry, capacity 12 mm
    rain = [np.array([10.0])] * 3 + [np.array([0.0])] * 2
    cap = np.array([12.0])
    # no percolation: the store takes 10 then 2 mm, the rest runs off
    out = S.column(rain, cap, 1.0, 0.0, 5.0, 0.0)
    check(np.allclose(out, [0.0, 8.0, 10.0, 0.0, 0.0], atol=1e-12),
          "screen: rain runs off once the upper store is full")
    # percolation and return, by hand: f_up = 1 - exp(-P dt / C), f_low = 1 - exp(-dt / k)
    fu, fl = 1.0 - np.exp(-6.0 / 12.0), 1.0 - np.exp(-1.0 / 4.0)
    s = g = 0.0
    want = []
    for r in (10.0, 10.0, 10.0, 0.0, 0.0):
        take = min(r, 12.0 - s)
        s += take
        g += fu * s
        s -= fu * s
        back = fl * g
        g -= back
        want.append(r - take + 0.25 * back)
    out = S.column(rain, cap, 1.0, 6.0, 4.0, 0.75)
    check(np.allclose(out, want, rtol=1e-13, atol=0), "screen: the two stores, by hand")
    # the first step in closed form: 10 mm in, fu of it percolates, fl of
    # that leaves the lower store, a quarter of which returns: 0.21760 mm
    first = 0.25 * (1.0 - np.exp(-0.25)) * (1.0 - np.exp(-0.5)) * 10.0
    check(abs(out[0] - first) < 1e-13 and abs(first - 0.2175877749) < 5e-11,
          f"screen: first step returns {first:.5f} mm (0.21759)")
    # all the water is accounted for: surface + deep + stores = rain
    total = S.column(rain, cap, 1.0, 6.0, 4.0, 0.0).sum() + s + g
    check(abs(total - 30.0) < 1e-12, "screen: with no deep loss, surface plus stores is the rain")
    # a cell of zero capacity sheds all its rain
    out = S.column(rain, np.array([0.0]), 1.0, 6.0, 4.0, 0.0)
    check(np.allclose(out, [10.0, 10.0, 10.0, 0.0, 0.0], atol=1e-12),
          "screen: a cell with no soil sheds its rain")


def test_soil_layer():
    # units 1 (40 mm), 2 (no depth: None) and 3 (100 mm); 0 is no map unit
    mukey = np.array([[1, 1, 2, 0], [3, 3, 3, 2]])
    basin = np.array([[True, True, True, True], [True, False, False, False]])
    cap, init = P.soil_layer(mukey, [1, 2, 3], {1: 40.0, 2: None, 3: 100.0}, basin, 0.5, 0.25)
    # basin cells with a capacity: 40, 40, 100 -> mean 60; times the factor 0.5
    check(np.allclose(cap, [[20.0, 20.0, 30.0, 30.0], [50.0, 50.0, 50.0, 30.0]], atol=1e-12),
          "soil layer: capacity of the unit, the basin mean (60 mm) where none, times the factor")
    check(np.allclose(init, [[5.0, 5.0, 7.5, 7.5], [12.5, 0.0, 0.0, 0.0]], atol=1e-12),
          "soil layer: starts at the saturation inside the basin, empty outside")
    check(fails(P.soil_layer, mukey, [1, 2, 3], {1: None, 2: None, 3: None}, basin, 1.0, 0.0),
          "soil layer: a basin with no soil depth stops")


def test_soil_options():
    # every soil option stops without --soil-water, and out of range with it
    base = ["--data", "d", "--out", "o"]
    check(P.options(base).capacity == "drainable" and P.options(base).initial_saturation == 0.0
          and P.options(base + ["--soil-water", "--percolation", "2"]).percolation == 2.0,
          "options: drainable capacity and an empty start by default")
    for opt, val in (("--capacity", "porosity"), ("--capacity-factor", "2"),
                     ("--initial-saturation", "0.5"), ("--percolation", "2"),
                     ("--return-time", "240"), ("--deep-fraction", "0.3"),
                     ("--ssurgo-tables", "t")):
        check(fails(P.options, base + [opt, val]), f"{opt} without --soil-water stops")
        check(not fails(P.options, base + ["--soil-water", opt, val]),
              f"{opt} {val} with --soil-water is taken")
    for opt, val in (("--capacity-factor", "0"), ("--capacity-factor", "inf"),
                     ("--initial-saturation", "1.5"), ("--initial-saturation", "-0.1"),
                     ("--percolation", "-1"), ("--percolation", "nan"),
                     ("--return-time", "0"), ("--deep-fraction", "1.2")):
        try:
            P.options(base + ["--soil-water", opt, val])
            msg = ""
        except SystemExit as e:
            msg = str(e)
        check(f": {opt} " in msg, f"{opt} {val} stops and names the option")


def test_dates():
    # --start and --end in place of --window; the defaults stay
    base, utc = ["--data", "d", "--out", "o"], dt.timezone.utc
    o = P.options(base)
    check(o.window == "peak" and o.period == P.WINDOWS["peak"], "options: --window peak by default")
    o = P.options(base + ["--window", "storm"])
    check(o.window == "storm" and o.period == P.WINDOWS["storm"], "options: --window storm")
    dates = ["--start", "2006-07-05T00:00", "--end", "2006-07-12T12:00Z"]
    want = (dt.datetime(2006, 7, 5, tzinfo=utc), dt.datetime(2006, 7, 12, 12, tzinfo=utc))
    o = P.options(base + dates)
    check(o.window == "dates" and o.period == want, "--start and --end are taken as UTC")
    o = P.options(base + ["--start", "2006-07-04T18:00-06:00", "--end", "2006-07-12T12:00"])
    check(o.period == want, "a time with an offset is brought to UTC")
    for args, word in ((dates[:2], "--start and --end go together"),
                       (dates[2:], "--start and --end go together"),
                       (dates + ["--window", "peak"], "--window is not used with"),
                       (["--start", "5 July", *dates[2:]], "--start '5 July': not an ISO"),
                       ([*dates[:2], "--end", "x"], "--end 'x': not an ISO"),
                       ([*dates[:2], "--end", "2006-07-12T12:30"], "--end 2006-07-12T12:30: must"),
                       ([*dates[:2], "--end", "2006-07-05T00:00"], "must be after --start"),
                       (["--start", "2006-07-05T01:00", *dates[2:]], "--start 2006-07-05T01:00"),
                       (["--start", "1979-01-31T21:00", *dates[2:]], "--start 1979-01-31T21:00"),
                       (["--start", "2023-02-01T03:00", "--end", "2023-02-05T00:00"],
                        "--start 2023-02-01T03:00")):
        try:
            P.options(base + args)
            msg = ""
        except SystemExit as e:
            msg = str(e)
        check(word in msg, f"{' '.join(args)} stops: {word}")
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "case.txt").write_text("window dates\n")
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            stopped = fails(basin_plot.main, "plot.py", "bear_creek",
                            ["--case", d, "--runs", "r"])
        check(stopped and "--out is needed" in err.getvalue(),
              "the plot of a case of other dates needs --out (the figures of the docs stay)")


def test_record_steps():
    # volumes of a record that is not every 15 minutes: areas under straight lines
    even = np.arange(0.0, 9001.0, 900.0)
    check((C.widths(even) == 900.0).all() and C.check_record(even, 9000.0) is True,
          "a value every 900 s from 0 stands for 900 s, the first and the last too")
    t = np.array([0.0, 3600.0, 4500.0, 7200.0])
    check(C.widths(t).tolist() == [1800.0, 2250.0, 1800.0, 1350.0]
          and C.check_record(t, 9000.0) is False, "other steps: half the way to each neighbour")
    check(abs(np.sum((1.0 + 2.0e-3 * t) * C.widths(t)) - (7200.0 + 1.0e-3 * 7200.0 ** 2)) < 1e-9,
          "the volume of a linear flow is exact")
    for bad, stop, word in (([0.0], 900.0, "at least two values"),
                            ([0.0, 900.0, 900.0], 900.0, "at times that rise"),
                            ([3700.0, 4600.0, 5000.0], 5000.0, "starts at 3700 s"),
                            ([0.0, 900.0, 4600.0], 4600.0, "no value from 900 to 4600 s"),
                            ([0.0, 3600.0, 4500.0], 8200.0, "ends at 4500 s"),
                            ([0.0, 900.0, 1800.0], 9000.0, "ends at 1800 s")):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            stopped = fails(C.check_record, np.array(bad), stop)
        check(stopped and word in out.getvalue(), f"record {bad} of a run of {stop:g} s stops")
    check(C.check_record(np.array([3600.0, 7200.0]), 10800.0) is False,
          "steps, a start and an end of exactly 1 h are taken")


def test_find_storms():
    h = 3600.0
    # the lowest flow of the 48 h before leaves the window as it moves on
    t = np.array([0.0, 24.0, 48.0, 49.0, 96.0, 97.5]) * h
    q = np.array([1.0, 5.0, 3.0, 4.0, 10.0, 2.0])
    check(F.rises(t, q).tolist() == [0.0, 4.0, 2.0, 1.0, 7.0, 0.0],
          "rise: above the lowest flow of the 48 h before, its ends included")
    # peaks: highest rise first, each more than 7 days from those before it
    d = 24.0 * h
    t = np.array([0.0, 7.0, 7.5, 18.0, 27.0, 30.0]) * d
    check(list(F.peaks(t, np.array([9.0, 8.0, 7.0, 0.0, 9.0, 8.5]))) == [0, 4, 2],
          "peaks: exactly 7 days is too near, equal rises by time, no rise is no peak")
    check(F.window_of(dt.datetime(2013, 9, 13, 10, 45, tzinfo=dt.timezone.utc))
          == P.WINDOWS["storm"], "the window of the peak of September 2013 is --window storm")
    t = np.array([0.0, 1.0, 3.0, 4.0]) * h
    check(F.largest_step(t, 0.0, 4 * h) == 2.0 and F.largest_step(t, 3 * h, 9 * h) == 5.0
          and F.largest_step(t, 50 * h, 60 * h) == 10.0,
          "gap: between values and to the ends of the window")
    # 2 m3/s above the first flow at the middle of 2 h: 7200 m3 on 7.2 km2 is 1 mm
    check(abs(F.volume_mm(np.array([-h, 0.0, h, 2 * h]), np.array([9.0, 1.0, 3.0, 1.0]), 0.0,
                          2 * h, 7.2) - 1.0) < 1e-12, "event volume above the first flow, mm")
    day = dt.timedelta(days=1)
    lo, hi = F.SNOW_FIRST, F.moisture.RETRO_LAST
    check(F.left_out(lo, hi, 1.0) is None
          and F.left_out(lo - day, hi, 1.0) == "before_the_moisture_archive"
          and F.left_out(lo, hi + day, 1.0) == "past_the_moisture_archive"
          and F.left_out(lo, hi, 1.25) == "gap_of_1.25_h", "windows left out, with the reason")
    rec = {"values": [["t0", None, "ft^3/s", "Approved", "Ice"], ["t1", "2", "", "", ""]], "k": 1}
    check(F.usgs.without_removed(rec) == {"values": [rec["values"][1]], "k": 1},
          "a value taken out of the record is left out, not read as a number")
    rc, w = F.cells_of(np.array([4.2, 4.9, 5.0, 4.0]), np.array([7.0, 7.9, 7.5, 8.0]))
    check(rc.tolist() == [[7, 4], [7, 5], [8, 4]] and w.tolist() == [0.5, 0.25, 0.25],
          "each cell weighs as the basin points in it")


def test_storm_row():
    # 2 km2: 4000 m3 is 2 mm; a run 25 % over it 2.5 mm; no ratio at 1 mm or below
    kv = dict(start="2006-07-05T00:00Z", cell="60.0", basin_area_km2="2.0")
    s = dict(run="r", rain_mm=50.0, obs_event_volume_m3=4000.0, run_event_volume_m3=5000.0, obs_event_peak=4.0,
             q_peak=6.0, obs_t_peak_h=108.0, t_peak_h=107.0, nse_event=0.5)
    check(T.row(kv, s) == ("r", "2006-07-05", "60", "50.0", "2.00", "2.50", "1.25", "4.00", "6.00",
                           "1.50", "108.00", "107.00", "0.50"), "a storm's row, volumes in mm")
    got = T.row(kv, dict(s, obs_event_volume_m3=-2000.0,
                         run_event_volume_m3=4000.0, t_peak_h=np.nan))
    check(got[4:7] == ("-1.00", "2.00", "-"), "a falling creek: 2 mm of run on -1 mm, no ratio")
    check(got[-2] == "-", "a run with no flow has no time of peak")


def test_find_main():
    # the whole rule on a made-up hourly record: six peaks, two storms asked for
    utc, h = dt.timezone.utc, 3600.0
    first = dt.datetime(2022, 1, 1, tzinfo=utc).timestamp()
    t, q = first + h * np.arange(24 * 420), np.ones(24 * 420)
    for day, rise in (("2023-02-10", 10.0), ("2022-03-20", 9.0), ("2022-05-20", 8.0),
                      ("2022-07-20", 7.0), ("2022-09-20", 6.0), ("2022-11-20", 5.0)):
        at = dt.datetime.fromisoformat(day).replace(hour=6, tzinfo=utc).timestamp()
        q[t == at] += rise
    gap = dt.datetime(2022, 5, 18, 3, tzinfo=utc).timestamp()
    snowy = dt.datetime(2022, 3, 23, 12, tzinfo=utc)              # the end of its window
    fakes = dict(basin_points=lambda c: ({"gauge": "USGS-1 0 0"}, (0, 0, 0, 0), 7.2),
                 record=lambda *a: (t[t != gap], q[t != gap]),
                 rain=lambda *a: np.full(180, 0.5),
                 snow_mm=lambda f, x, y, when, *a: 1.01 if when == snowy else 1.0)
    kept = {k: getattr(F, k) for k in fakes}
    with tempfile.TemporaryDirectory() as d:
        def table(count):
            out, err, path = io.StringIO(), io.StringIO(), Path(d) / "t.txt"
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
                F.main(["--case", "c", "--data", "d", "--count", str(count), "--table", str(path)])
            check(out.getvalue() == path.read_text(), "find_storms: the table is what is printed")
            return [x.split() for x in path.read_text().splitlines()[1:]], err.getvalue()
        try:
            for k, v in fakes.items():
                setattr(F, k, v)
            two, quiet = table(2)
            nine, short = table(9)
        finally:
            for k, v in kept.items():
                setattr(F, k, v)
    check([(x[0][:10], x[-1]) for x in two]
          == [("2023-02-10", "no:past_the_moisture_archive"), ("2022-03-20", "no:snow"),
              ("2022-05-20", "no:gap_of_2.00_h"), ("2022-07-20", "1"), ("2022-09-20", "2")]
          and not quiet, "the rule: each reason to leave a peak out, 1 mm of snow kept, two storms")
    # 7 m3/s for one hourly value: 25200 m3 on 7.2 km2 is 3.5 mm, of 90 mm of rain
    check(two[3][1:7] == ["8.0", "7.0", "1.0", "3.50", "90.0", "0.039"], "a storm's line")
    check(len(nine) == 6 and "3 storms found, not 9" in short, "too few storms is said")


def test_hourly_score():
    # an hourly record through score() and main(): 2 m3/s over the 7200 s kept
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        (d / "case.inputs").write_text("flume.stop_time = 14400.0\n")
        (d / "case.txt").write_text("gauge USGS-1 0 0\nbasin_area_km2 0.1\n")
        cols = "step time rain intercepted out_south out_north out_west out_east residual"
        (d / "water_balance.txt").write_text(
            f"# {cols}\n0 0 0 0 0 0 0 0 0\n1 14400 50000 0 0 0 0 14400 0\n")
        (d / "gauge_evergreen.txt").write_text("0 0 0.1 0 0.2 0\n")
        t = 3600.0 * np.arange(5)
        r = C.score(d, d, C.read_kv(d / "case.txt"), t, np.array([1.0, 3.0, 3.0, 3.5, 3.0]))
        check(abs(r["obs_event_volume_m3"] - (14400.0 + 0.5 * 1800.0)) < 1e-9
              and abs(r["run_event_volume_m3"] - 7200.0) < 1e-6,
              "volumes of an hourly record stand for the time between its values")
        check(r["t_peak_h"] == 1.0, "a steady flow peaks at the first value kept")
        log = d / "water_balance.txt"
        log.write_text(log.read_text().replace(" 14400 0\n", " 0 0\n"))
        r = C.score(d, d, C.read_kv(d / "case.txt"), t, np.array([1.0, 3.0, 3.0, 3.5, 3.0]))
        check(r["q_peak"] == 0.0 and np.isnan(r["t_peak_h"]), "no flow: no time of peak")
        out = io.StringIO()
        np.savetxt(d / "observed.txt", np.c_[t[[0, 1, 4]], [1.0, 3.0, 3.0]])
        with contextlib.redirect_stdout(out):
            stopped = fails(C.main, "compare.py", ["--case", str(d), "--runs", str(d)])
        check(stopped and "no value from 3600 to 14400 s" in out.getvalue(),
              "the compare script stops on a gap in the record")
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        stopped = fails(T.main, ["--cases", "a", "b", "--runs", "a"])
    check(stopped and "2 --cases and 1 --runs" in out.getvalue(),
          "compare_storms: one run for each case")


def test_stream_options():
    # the stream options: off by default, each needs --stream-area, ranges stop
    base = ["--data", "d", "--out", "o"]
    o = P.options(base)
    check(o.stream_area is None and not o.breach_streams and o.stream_manning is None,
          "options: no stream options by default")
    o = P.options(base + ["--stream-area", "5", "--breach-streams", "--stream-manning", "0.08"])
    check(o.stream_area == 5.0 and o.breach_streams and o.stream_manning == 0.08,
          "options: the stream options are taken")
    check(not o.stream_slopes, "options: no slopes by default")
    o = P.options(base + ["--stream-area", "5", "--soil-water", "--stream-slopes"])
    check(o.stream_slopes, "options: --stream-slopes is taken")
    check(P.stream_args(o) == ["--stream-area", 5.0, "--stream-slopes"]
          and P.stream_args(P.options(base)) == [], "options: passed on to prepare_rasters.py")
    check(not o.seal_streams and P.options(base + ["--stream-area", "5", "--soil-water",
          "--stream-slopes", "--seal-streams"]).seal_streams, "options: --seal-streams, off by "
          "default")
    for args, word in ((["--breach-streams"], "--breach-streams is used only with"),
                       (["--stream-area", "5", "--breach-streams", "--soil-water",
                         "--seal-streams"], "--seal-streams is used only with --stream-slopes"),
                       (["--stream-slopes"], "--stream-slopes is used only with --stream-area"),
                       (["--stream-area", "5", "--stream-slopes"],
                        "--stream-slopes is used only with --soil-water"),
                       (["--stream-manning", "0.08"], "--stream-manning is used only with"),
                       (["--stream-area", "5"], "--stream-area needs"),
                       (["--stream-area", "0", "--breach-streams"], "--stream-area 0: must"),
                       (["--stream-area", "nan", "--breach-streams"], "--stream-area nan: must"),
                       (["--stream-area", "0.0008", "--breach-streams"], "at least one cell"),
                       (["--stream-area", "500", "--breach-streams"], "above the area of the"),
                       (["--stream-area", "5", "--stream-manning", "0"],
                        "--stream-manning 0: must"),
                       (["--stream-area", "5", "--stream-manning", "1.2"],
                        "--stream-manning 1.2: must")):
        try:
            P.options(base + args)
            msg = ""
        except SystemExit as e:
            msg = str(e)
        check(word in msg, f"{' '.join(args)} stops: {word}")
    check(not fails(P.options, base + ["--stream-area", "0.0009", "--breach-streams"]),
          "one cell of 900 m2 is the smallest stream area")


def test_run_slopes():
    # 4 x 5 cells in the corner of the case grid, streams 1 (row 1, column 1) and 2 (row 2, column 4); the
    # box leaves column 4 out, and cell (0, 0) is outside the basin
    number = np.zeros((P.NY, P.NX), int)
    number[:4, :5] = np.array([[1, 1, 1, 2, 2], [1, -1, 1, 2, 2], [1, 1, 2, 2, -2], [0, 1, 1, 2, 2]])
    basin = np.ones(number.shape, bool)
    basin[0, 0] = False
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)
        (out / "rasters").mkdir()
        P.write_asc(out / "rasters" / "stream_slopes.asc", number, "%d")
        n = P.run_slopes(out, (0, 3, 0, 4), basin)
        want = np.where(np.abs(number) == 1, number, 0)
        want[0, 0] = 0
        check((n == want).all() and (P.read_asc(out / "stream_slopes.asc") == want).all(),
              "run_slopes: only slopes with their stream cell in the box, inside the basin")
        layer = np.full(n.shape, 80.0)
        shut = P.seal(layer, n)
        check(shut[1, 1] == 0.0 and (shut == 0.0).sum() == 1 and (layer == 80.0).all(),
              "seal: no soil layer in the stream cell in use, and the others unchanged")
        opts = ["--data", "d", "--out", "o", "--window", "storm", "--soil-water",
                "--stream-area", "5", "--stream-slopes"]
        for extra, wet in (([], 0), (["--seal-streams"], 1)):
            a = P.options(opts + ["--percolation", "3", "--return-time", "700",
                                  "--deep-fraction", "0.4"] + extra)
            made = P.write_soil_water(out, a, layer, layer / 2, n)
            cap, init = (P.read_asc(out / f"soil_{k}.asc") for k in ("capacity", "initial"))
            check((cap == 0.0).sum() == wet and (init == 0.0).sum() == wet and cap[0, 0] == 80.0
                  and init[0, 0] == 40.0 and cap[1, 1] == init[1, 1] * 2 == 80.0 * (1 - wet)
                  and (made[0] == cap).all() and (made[1] == init).all(),
                  f"write_soil_water: {wet} cells without a soil layer")
            key = "flume.soil_water."
            check((out / "soil_water.inputs").read_text() == (
                f"{key}type = column\n{key}capacity_file = {out / 'soil_capacity.asc'}\n"
                f"{key}initial_file = {out / 'soil_initial.asc'}\n{key}percolation = 3.0\n"
                f"{key}return_time = 700.0\n{key}deep_fraction = 0.4\n"
                f"{key}stream_file = {out / 'stream_slopes.asc'}\n"), "soil_water.inputs, whole")
        basin[1, 1] = False
        try:
            P.run_slopes(out, (0, 3, 0, 4), basin)
            msg = ""
        except Exception as e:
            msg = str(e)
        check("no stream cell in the basin and the run domain" in msg, "run_slopes: none left stops")


def test_soil_kept():
    # the score table: infiltrated less soil_return, per basin area
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        (d / "case.inputs").write_text("flume.stop_time = 1800.0\n")
        cols = ("step time stored rain intercepted infiltrated soil_return out_south out_north "
                "out_west out_east residual")
        rows = ["0 0 0 0 0 0 0 0 0 0 0 0", "1 900 0 500 0 300 50 0 0 0 100 0",
                "2 1800 0 1000 0 700 150 0 0 0 300 0"]
        (d / "water_balance.txt").write_text("# " + cols + "\n" + "\n".join(rows) + "\n")
        (d / "gauge_evergreen.txt").write_text("0 0 0.1 0 0.2 0\n")
        with np.errstate(divide="ignore"):       # one window: the NSE has no variance
            r = C.score(d, d, {"basin_area_km2": "0.001"}, np.array([0.0, 900.0, 1800.0]),
                        np.array([0.0, 0.2, 0.3]))
        check(r["volume_bias"] == (r["run_event_volume_m3"] - 180.0) / 180.0,
              "volume bias on an event volume above 1 mm")
        with np.errstate(divide="ignore", invalid="ignore"):
            low = C.score(d, d, {"basin_area_km2": "0.001"}, np.array([0.0, 900.0, 1800.0]),
                          np.array([0.2, 0.0, 0.0]))
        check(np.isnan(low["volume_bias"]) and C.number(low["volume_bias"], "+.3f") == "-",
              "no volume bias on an event volume below 0")
        check(abs(r["infiltrated_mm"] - 700.0) < 1e-9 and abs(r["kept_mm"] - 550.0) < 1e-9,
              "soil kept = infiltrated - soil_return (700 and 550 mm)")
        (d / "water_balance.txt").write_text(
            "# " + cols.replace(" soil_return", "") + "\n"
            + "\n".join(" ".join(x.split()[:6] + x.split()[7:]) for x in rows) + "\n")
        with np.errstate(divide="ignore"):       # one window: the NSE has no variance
            r = C.score(d, d, {"basin_area_km2": "0.001"}, np.array([0.0, 900.0, 1800.0]),
                        np.array([0.0, 0.2, 0.3]))
        check(abs(r["kept_mm"] - r["infiltrated_mm"]) < 1e-12,
              "with no soil layer the soil kept all it infiltrated")


def test_run_domain():
    basin = np.zeros((40, 30), bool)
    basin[10:20, 8:25] = True
    box, kept, cut = P.run_domain(basin, 15, 24)
    check(box == (10 - P.MARGIN, 20 + P.MARGIN, 8 - P.MARGIN, 25) and cut == 0
          and (kept == basin).all(),
          "domain: the basin with its margin west, south and north, to the outlet's column")
    check(fails(P.run_domain, basin, 15, 23), "a basin cell east of the outlet's column stops")
    b2 = basin.copy()
    b2[2, 10] = True
    check(fails(P.run_domain, b2, 15, 24), "a basin within the margin of the edge stops")


def test_asc_round_trip():
    with tempfile.TemporaryDirectory() as d:
        a = np.arange(P.NY * P.NX, dtype=float).reshape(P.NY, P.NX)   # row 0 = south
        path = Path(d) / "a.asc"
        P.write_asc(path, a, "%.1f")
        first = path.read_text().splitlines()[5].split()
        check(float(first[0]) == a[-1, 0], "the first row of the file is the north row")
        check(np.array_equal(P.read_asc(path), a), "read_asc gives back row 0 = south")


def test_gauge_discharge():
    # cumulative out_east of Q(t) = 2 + 0.001 t: the mean over a window
    # centred on t is Q(t) exactly
    t = np.linspace(0.0, 20000.0, 4001)
    log = {"time": t, "out_east": 2.0 * t + 0.0005 * t * t}
    times = np.arange(0.0, 20001.0, 900.0)
    tt, q, keep = C.gauge_discharge(log, times, "east")
    check(tt[0] == 900.0 and tt[-1] == 18900.0 and keep.sum() == tt.size,
          "windows outside the run are dropped (0 s and 19800 s)")
    check(np.allclose(q, 2.0 + 0.001 * tt, rtol=1e-12, atol=0), "window mean of a linear Q is Q")
    obs = np.array([1.0, 3.0, 2.0, 5.0])
    check(C.nse(obs, obs) == 1.0 and abs(C.nse(np.full(4, obs.mean()), obs)) < 1e-15,
          "NSE: 1 for a perfect run, 0 for the observed mean")


def test_soil_capacity():
    from flume_prep.greenampt import (PrepError, map_unit_capacity, sda_depths,
                                      ssurgo_table_depths)
    import json
    # 60 % sandy loam (bulk density 1.5, 10 % fragments) 80 cm deep, 30 %
    # bedrock (no soil: 0), 10 % loam with no depth (left out of the mean)
    comps = [dict(comp(60, "Sandy loam", db=1.5, frag=10.0), cokey="a"),
             dict(comp(30, "Unweathered bedrock"), cokey="b"),
             dict(comp(10, "Loam", db=1.4), cokey="c")]
    p1 = (1.0 - 1.5 / 2.65) * 0.90
    want = 60 * p1 * 800.0 / 90.0
    got = map_unit_capacity(comps, {"a": 80.0, "b": None, "c": None})
    check(abs(got - want) <= 1e-12 * want,
          f"capacity {want:.3f} mm: porosity x depth, rock as 0, no depth left out")
    check(map_unit_capacity(comps[2:], {"c": None}) is None,
          "a map unit whose only soil has no depth has no capacity")
    check(map_unit_capacity(comps[1:2], {}) == 0.0, "a map unit of rock holds 0 mm")
    # drainable water: porosity less the water at 1/3 bar; a soil with no
    # 1/3-bar water is left out, one that holds more than its porosity stops
    wet = [dict(comps[0], w3=20.0), comps[1], dict(comps[2], w3=None)]
    want = 60 * (p1 - 0.20) * 800.0 / 90.0
    got = map_unit_capacity(wet, {"a": 80.0, "b": None, "c": 50.0}, drainable=True)
    check(abs(got - want) <= 1e-12 * want,
          f"drainable capacity {want:.3f} mm: (porosity - 1/3-bar water) x depth")
    check(abs(map_unit_capacity(wet[:2], {"a": 80.0}) - 60 * p1 * 800.0 / 90.0) < 1e-9,
          "without drainable the 1/3-bar water is not taken off")
    try:
        map_unit_capacity([dict(comps[0], w3=60.0)], {"a": 80.0}, drainable=True)
        check(False, "more water at 1/3 bar than porosity stops")
    except PrepError:
        check(True, "more water at 1/3 bar than porosity stops")

    # Soil Data Access: restrictive layer first, else the deepest horizon,
    # else None; one query per 20 map units
    calls = []

    def fetch(url, body, headers):
        q = json.loads(body)["query"]
        calls.append(q)
        rows = [["cokey", "resdept", "bottom"]]
        if "'1'" in q:
            rows += [[11, 45, 150], [12, None, 120], [13, None, None]]
        else:
            rows += [[99, 10, 20]]
        return json.dumps({"Table": rows}).encode()
    d = sda_depths(list(range(1, 22)), fetch)
    check(d == {"11": 45.0, "12": 120.0, "13": None, "99": 10.0} and len(calls) == 2,
          "sda_depths: restriction, else horizon bottom, else None; 21 units in 2 queries")
    try:
        sda_depths([5], lambda *a: b"{}")
        check(False, "sda_depths stops on an empty answer")
    except PrepError:
        check(True, "sda_depths stops on an empty answer")

    # a Web Soil Survey tabular folder: column order from mstabcol.txt
    with tempfile.TemporaryDirectory() as tmp:
        t = Path(tmp)
        (t / "mstab.txt").write_text('"component"|"x"|"comp"\n"chorizon"|"x"|"chorizon"\n'
                                     '"corestrictions"|"x"|"cosoilrest"\n')
        (t / "mstabcol.txt").write_text(
            '"component"|2|"cokey"\n"component"|1|"compname"\n'
            '"chorizon"|1|"hzdepb_r"\n"chorizon"|2|"cokey"\n'
            '"corestrictions"|1|"cokey"\n"corestrictions"|2|"resdept_r"\n')
        (t / "comp.txt").write_text('"A"|"11"\n"B"|"12"\n"C"|"13"\n')
        (t / "chorizon.txt").write_text('30|"11"\n150|"11"\n120|"12"\n|"13"\n')
        (t / "cosoilrest.txt").write_text('"11"|60\n"11"|45\n"12"|\n')
        check(ssurgo_table_depths(t) == {"11": 45.0, "12": 120.0, "13": None},
              "ssurgo_table_depths: shallowest restriction, else deepest horizon, else None")
        (t / "chorizon.txt").write_text('30|"11"|7\n')
        try:
            ssurgo_table_depths(t)
            check(False, "a row with another number of fields stops")
        except PrepError:
            check(True, "a row with another number of fields stops")
        (t / "cosoilrest.txt").unlink()
        try:
            ssurgo_table_depths(t)
            check(False, "a missing table file stops")
        except PrepError:
            check(True, "a missing table file stops")


def stops(f, *args):
    """The message of the PrepError of f(*args), or an empty string."""
    try:
        f(*args)
    except W.PrepError as e:
        return str(e) or "stopped"
    return ""


def test_dry_spells():
    days = [dt.date(2001, 1, 1) + dt.timedelta(n) for n in range(730)]
    at = {d: n for n, d in enumerate(days)}
    k = 500.0
    q = 7.0 * np.exp(-24.0 * np.arange(730.0) / k)
    rain = np.zeros(730)
    rain[::20] = 10.0
    both = W.spells(days, q, rain, [2001, 2002])
    # rain on day 180 (30 June), dry from 181, the first 5 left out: 186 to 199
    check(both[0] == (186, 199), "a spell starts on the sixth dry day and ends before the rain")
    check(all(days[i] >= dt.date(days[i].year, 7, 1) and days[j] <= dt.date(days[j].year, 10, 31)
              for i, j in both), "every spell lies between 1 July and 31 October")
    one = W.spells(days, q, rain, [2002])
    check(one == [s for s in both if days[s[0]].year == 2002] and len(one) < len(both),
          "a year left out gives no spell")
    check(abs(W.return_time([W.decay_rate(q[i:j + 1]) for i, j in both]) - k) < 1.0e-6,
          "the return time of Q0 exp(-t / 500 h) is 500 h")

    drizzle = rain.copy()
    drizzle[190] = 1.0
    check(W.spells(days, q, drizzle, [2001]) == W.spells(days, q, rain, [2001]),
          "a day of 1 mm is a dry day")
    drizzle[190] = 1.01
    check((186, 199) not in W.spells(days, q, drizzle, [2001])
          and all(not i <= 195 <= j for i, j in W.spells(days, q, drizzle, [2001])),
          "a day of more than 1 mm ends a spell and starts the 5 days again")
    gap = q.copy()
    gap[192] = np.nan
    check((193, 199) in W.spells(days, gap, rain, [2001])
          and all(not i <= 192 <= j for i, j in W.spells(days, gap, rain, [2001])),
          "a day with no measured flow ends a spell; 7 days are enough for one")
    gap[193] = np.nan
    check(all(j < 192 or i > 199 for i, j in W.spells(days, gap, rain, [2001])),
          "6 days are too few for a spell")
    dry = W.spells(days, q, np.zeros(730), [2001, 2002])
    check(dry == [(at[dt.date(y, 7, 1)], at[dt.date(y, 10, 31)]) for y in (2001, 2002)],
          "with no rain the spell is the whole season")
    check(W.spells(days[:250], q[:250], np.zeros(250), [2001]) == [(181, 249)],
          "a spell that the record cuts off counts up to its last day")

    # medians, not means: one spell that rises does not turn the result
    check(W.return_time([0.05, 0.04, -3.0]) == 24.0 / 0.04, "24 h over the median rate")
    check(W.return_time([-0.1, 0.0, 0.1]) == float("inf"), "a median that does not fall: inf")
    lo, hi = W.resampled([0.04] * 4, [2001, 2001, 2002, 2003])
    check(lo == hi == 600.0, "years drawn again from equal rates give that return time")
    lo, hi = W.resampled([0.02, 0.04, 0.08], [2001, 2002, 2003])
    check(lo == 300.0 and hi == 1200.0, "the drawn years span the rates of the years")
    lo, hi = W.resampled([0.04, 0.02, -0.04, 0.04], [2001, 2002, 2003, 2004])
    check(lo == 600.0 and hi == float("inf"), "draws that do not fall: inf, not nan")
    many = [0.01 * (n + 1) for n in range(21)]
    lo, hi = W.resampled(many, list(range(21)))
    check(24.0 / 0.17 <= lo <= 24.0 / 0.14 and 24.0 / 0.08 <= hi <= 24.0 / 0.05,
          "of 21 rates, the median of 95 % of the draws lies within the 5th and the 17th")


def test_deep_fraction():
    k, n = 500.0, 123
    base = W.base_flow(3.0, k, n)
    q0 = 3.0 * 24.0 / k / (1.0 - np.exp(-24.0 / k))         # the flow at the start of day 1
    check(base[0] == 3.0
          and abs(base.sum() - q0 * k / 24.0 * (1.0 - np.exp(-24.0 * n / k))) < 1.0e-10,
          "the water of a store with a mean flow of 3 on its first day: Q0 k (1 - exp(-t / k))")
    # one column that holds all the rain, no evaporation: what is not in the
    # stores at the end has left, and the lower store follows its closed form
    cap, w = np.array([1.0e4]), np.array([1.0])
    rain = np.zeros(40)
    rain[10] = 24.0
    runoff, out = W.season_flow(rain, np.zeros(40), 10, cap, w, 2.0, k)
    a, b, t = 2.0 / 1.0e4, 1.0 / k, 29.0 * 24.0
    # 24 mm at 1 mm/h over 24 h, then t hours: S and G by superposition
    u = np.linspace(0.0, 24.0, 200001)
    left = t + 24.0 - u
    f = np.exp(-a * left) + a * (np.exp(-a * left) - np.exp(-b * left)) / (b - a)
    held = float(((f[1:] + f[:-1]) / 2.0 * np.diff(u)).sum())
    exact = 24.0 - held             # 1.50137 mm
    fine = W.season_flow(rain, np.zeros(40), 10, cap, w, 2.0, k, 96)[1]
    check(runoff.sum() == 0.0 and 0.0 < out.sum() - exact < 2.0e-3 * exact
          and abs((out.sum() - exact) / (fine.sum() - exact) - 4.0) < 0.05,
          "the outflow of the two stores against their closed form: 0.1 % high in hourly "
          "steps, a quarter of it in steps of 15 min")
    early = np.zeros(40)
    early[2] = 24.0
    before = W.season_flow(early, np.zeros(40), 10, cap, w, 1.0e6, k)
    check(before[1].sum() < 1.0e-12, "water in the lower store before 1 July is not counted")
    two = W.season_flow(rain, np.zeros(40), 10, np.array([0.0, 1.0e4]), np.array([0.25, 0.75]),
                        2.0, k)
    check(abs(two[0].sum() - 6.0) < 1.0e-9 and abs(two[1].sum() - 0.75 * out.sum()) < 1.0e-9,
          "a quarter of the basin with no soil sheds a quarter of the rain")
    dry = W.season_flow(rain, np.full(40, 5.0), 10, cap, w, 2.0, k)
    check(0.0 < dry[1].sum() < out.sum(), "evaporation leaves less water for the lower store")
    # a full day of rain at 1 mm/h: 5 mm of evaporation a day takes what 5 mm less rain does
    less = np.zeros(40)
    less[10] = 19.0
    late = np.zeros(40)
    late[10] = 5.0
    check(abs(W.season_flow(rain, late, 10, cap, w, 2.0, k)[1].sum()
              - W.season_flow(less, np.zeros(40), 10, cap, w, 2.0, k)[1].sum()) < 0.02 * out.sum(),
          "the evaporation is a depth a day")

    check(abs(W.deep_fraction(10.0 + 2.0 + 0.7 * 50.0, 10.0, 2.0, 50.0) - 0.3) < 1.0e-14,
          "the deep fraction that closes the water of the gauge: 0.3")
    check(W.deep_fraction(80.0, 10.0, 2.0, 50.0) == 0.0, "more water at the gauge: 0")
    check(abs(W.closing_fraction(11.0, 10.0, 2.0, 50.0) - 1.02) < 1.0e-14,
          "the closing fraction itself is not cut off")
    check("no deep fraction" in stops(W.deep_fraction, 11.0, 10.0, 2.0, 50.0)
          and "no water" in stops(W.deep_fraction, 11.0, 10.0, 2.0, 0.0),
          "less water at the gauge than the runoff, or an empty store, stops")


def test_dry_weather_files():
    head = ("# a comment\nagency_cd\tsite_no\tdatetime\t9_00060_00003\t9_00060_00003_cd\n"
            "5s\t15s\t20d\t14n\t10s\n")
    days = [dt.date(2001, 7, 1) + dt.timedelta(n) for n in range(5)]
    with tempfile.TemporaryDirectory() as tmp:
        t = Path(tmp)
        (t / "q.rdb").write_text(head + "USGS\t0671\t2001-06-30\t50\tA\n"
                                 "USGS\t0671\t2001-07-01\t100\tA\n"
                                 "USGS\t0671\t2001-07-02\t90\tA:e\n"
                                 "USGS\t0671\t2001-07-03\t80\tP\n"
                                 "USGS\t0671\t2001-07-05\t\tA:[4]\n")
        whole = (t / "q.rdb").read_text()
        q = W.read_flow(t / "q.rdb", "0671", days)
        check(abs(q[0] - 2.8316846592) < 1.0e-12 and abs(q[2] - 2.26534772736) < 1.0e-12
              and list(np.isnan(q)) == [False, True, False, True, True],
              "daily flow in m3/s; estimated, missing and flagged days are not measured")
        check("not of gauge" in stops(W.read_flow, t / "q.rdb", "0672", days),
              "the daily flow of another gauge stops")
        check("ends on 2001-07-05, before 2001-07-06" in stops(
            W.read_flow, t / "q.rdb", "0671", days + [dt.date(2001, 7, 6)]),
              "a flow file that ends early stops")
        for cut in (whole[:whole.index("\t80\tP")], whole.replace("\t80\t", "\tIce\t")):
            (t / "cut").write_text(cut)
            check("line 7 is not a day" in stops(W.read_flow, t / "cut", "0671", days),
                  "a line cut short, or a word for a flow, stops with its line")
        check("run with --download" in stops(W.read_points, t / "none")
              and "run with --download" in stops(W.read_gridmet, [t / "none"], days, 0.1),
              "no list of points, or no file of one, stops")
        check(W.point_file(t, "pr", "0671", "2001_2002", (39.65, -105.55834)).name
              == "pr_0671_2001_2002_39.6500_-105.5583.csv", "a file names its gauge and point")
        url = W.GRIDMET.format("pr", W.VARIABLES["pr"][0], 39.65, -105.5583, days[0], days[-1])
        check("met_pr_1979" in url and "var=precipitation_amount&latitude=39.6500&longitude=-105.5583"
              "&time_start=2001-07-01T" in url and "time_end=2001-07-05T" in url, "the request")
        row = "{}T00:00:00Z,39.6,-105.4,{}\n"
        for name, scale in (("a", 1.0), ("b", 3.0)):
            (t / name).write_text("time,lat,lon,v\n" + "".join(
                row.format(d, scale * n) for n, d in enumerate(days)))
        check(np.allclose(W.read_gridmet([t / "a", t / "b"], days, 0.1), 0.2 * np.arange(5)),
              "the mean of two points, in mm")
        check("its days" in stops(W.read_gridmet, [t / "a"], days[1:], 0.1),
              "a file of other days stops")
        (t / "b").write_text((t / "b").read_text().replace(",3.0\n", ",32767\n"))
        check("0 to 1000" in stops(W.read_gridmet, [t / "b"], days, 1.0), "a fill value stops")
        for bad in ("0", "nan", "-2"):
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                stopped = fails(W.main, ["--case", tmp, "--data", tmp, "--percolation", bad])
            check(stopped and "--percolation" in out.getvalue(), f"--percolation {bad} stops, "
                  "named")
        for bad in (["--last-year", "1978"], ["--leave-out", "1986"], ["--first-year", "1978"],
                    ["--first-year", "2000", "--last-year", "2000", "--leave-out", "2000"]):
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                stopped = fails(W.main, ["--case", tmp, "--data", tmp] + bad)
            check(stopped and f"FAIL: {bad[0] if len(bad) == 2 and bad[0] != '--last-year' else ''}"
                  in out.getvalue() and bad[-2] in out.getvalue()
                  and "case.txt" not in out.getvalue(), "stops, named: " + " ".join(bad))


def test_gridmet_points():
    try:
        from pyproj import Transformer
    except ImportError:
        print("skipped: test_gridmet_points needs pyproj")
        return
    # 20 x 40 km near the basin; only its north half is inside
    x, y = Transformer.from_crs("EPSG:4326", "EPSG:26913", always_xy=True).transform(-105.4, 39.6)
    inside = np.zeros((40, 20), bool)
    inside[:20] = True
    kv = {"cell": "1000", "x0": str(x), "y0": str(y), "crs": "EPSG:26913"}
    got = W.basin_points("case", kv, inside)
    check(len(got) >= 15 and all(39.6 + 0.17 < la < 39.6 + 0.37 and -105.41 < lo < -105.15
                                 for la, lo in got), "the points of the north half, lat first")
    check(all(abs((49.4 - la) * 24 - round((49.4 - la) * 24)) < 1.0e-9 for la, _ in got),
          "on the rows of gridMET")
    check("no gridMET point" in stops(W.basin_points, "case", kv, np.zeros((40, 20), bool)),
          "no point inside stops")


def test_free_run():
    """--free-run on a made record: the stores stepped through nine years and
    never set; a warm-up year, a year left out and one of few measured days
    have other flows, which must not reach the fit."""
    k, d = 700.0, 0.35
    days = [dt.date(2001, 1, 1) + dt.timedelta(n) for n in range(9 * 365 + 2)]
    year, month = np.array([x.year for x in days]), np.array([x.month for x in days])
    rain = np.where([x.day in (3, 17) for x in days], 12.0 + 3.0 * (year % 3), 0.0)
    met = {"pr": rain, "pet": np.full(len(days), 1.5)}
    soil, w = np.array([0.0, 150.0]), np.array([0.1, 0.9])
    runoff, out = W.season_flow(met["pr"], met["pet"], 0, soil, w, 2.0, k)
    q = 2.0 * (runoff + (1.0 - d) * out)            # 1 mm a day is 2 m3/s
    q[year == 2001] *= 5.0
    q[year == 2004] *= 4.0
    q[(month < 4) | (month > 10)] *= 7.0
    q[year == 2005] *= 9.0
    date = np.array([100 * x.month + x.day for x in days])
    q[(year == 2005) & (date > 625)] = np.nan                      # 86 of 214 days
    q[(year == 2006) & (date > 430) & (date < 726)] = np.nan      # 128 days
    years = [y for y in range(2001, 2010) if y != 2004]
    args = [days, q, met, years, [2004], soil, w, 2.0, k, 2.0]
    rows = [line.split() for line in W.free_run(*args)]
    head = next(r for r in rows if r[0] == "free_run_deep_fraction")
    check([float(head[n]) for n in (1, 7, 9)] == [d] * 3 and head[3] == "6" and head[5] == "2001",
          "the deep fraction of the made record, from all, the even and the odd years")
    table = {r[0]: r[1:] for r in rows if r[0].isdigit()}
    check(list(table) == [str(y) for y in range(2002, 2010) if y != 2005]
          and [y for y, r in table.items() if r[0] == "left_out"] == ["2004"]
          and rows[0][:3] == ["free_run", "year", "2005"],
          "the warm-up year and a year of few measured days are not in the table, and the year "
          "left out is marked")
    check(all(r[4:] == (["0.25", r[5]] if y == "2004" else ["1.00", "1.00"])
              for y, r in table.items()), "the water of the others closes, that of 2004 is a quarter")
    z = (year == 2002) & (month >= 4) & (month <= 10)
    check(abs(float(table["2002"][1]) - q[z].sum() / 2.0) <= 0.05
          and abs(float(table["2002"][1]) - float(table["2002"][2]) - float(table["2002"][3]))
          <= 0.11 and float(table["2002"][2]) > 1.0, "the gauge, runoff and recharge in mm")
    runs = [r for r in rows if r[0] == "free_run" and "years_from" in r[1]]
    flat = [r for r in rows if r[0] == "constant_flow"]
    check([r[1] for r in runs] == ["even_years_from_the_others", "odd_years_from_the_others"]
          and all(r[3] == "0.000" and r[5] == "1.000" for r in runs),
          "each half scored with the value of the other")
    even = [(year == y) & (month >= 4) & (month <= 10) & np.isfinite(q) for y in (2002, 2006, 2008)]
    odd = np.isin(year, (2003, 2007, 2009)) & (month >= 4) & (month <= 10)
    mean = q[odd].mean()
    seen = np.concatenate([q[e] for e in even])
    check(abs(float(flat[0][3]) - np.mean([abs(np.log(mean / q[e].mean())) for e in even]))
          < 6.0e-4
          and abs(float(flat[0][5]) + (seen.mean() - mean) ** 2 / seen.var()) < 6.0e-4,
          "the constant flow is the mean of the other half")

    # d of the two halves apart: scored crosswise
    args[1] = q.copy()
    args[1][year % 2 == 0] = 2.0 * (runoff + 0.2 * out)[year % 2 == 0]
    rows = [line.split() for line in W.free_run(*args)]
    head = next(r for r in rows if r[0] == "free_run_deep_fraction")
    check(head[7] == "0.8000" and head[9] == "0.3500", "the even and the odd years apart")
    got = next(r for r in rows if r[1] == "even_years_from_the_others")
    model = runoff + (1.0 - d) * out
    truth = runoff + 0.2 * out
    each = [(year == y) & (month >= 4) & (month <= 10) for y in (2002, 2006, 2008)]
    check(abs(float(got[3]) - np.mean([np.log(model[e].sum() / truth[e].sum()) for e in each]))
          < 6.0e-4, "the even years are scored with the value of the odd ones")
    got = next(r for r in rows if r[1] == "odd_years_from_the_others")
    each = [(year == y) & (month >= 4) & (month <= 10) for y in (2003, 2007, 2009)]
    check(abs(float(got[3]) - np.mean([np.log(model[e].sum() / truth[e].sum()) for e in each]))
          < 6.0e-4, "and the odd years with that of the even ones")
    z = (year == 2003) & (month >= 4) & (month <= 10)
    mean = runoff[z].sum() + (1.0 - float(head[1])) * out[z].sum()
    row = next(r for r in rows if r[0] == "2003")
    check(abs(float(row[5]) - mean / model[z].sum()) < 6.0e-3 and 0.36 < float(head[1]) < 0.79,
          "the table of the years is that of the one value from all of them")

    args[1] = q.copy()
    args[1][np.isin(year, (2002, 2006))] = np.nan
    check("fewer than 2 even" in stops(W.free_run, *args), "one even year of measured flow stops")
    args[1] = 0.01 * q
    check(stops(W.free_run, *args).startswith("the gauge has less water than the runoff alone"),
          "less water than the runoff stops")
    args[1] = q.copy()
    args[1][year % 2 == 0] = 0.0
    with np.errstate(all="raise"):
        rows = [line.split() for line in W.free_run(*args)]
    got = [r for r in rows if r[1].endswith("_from_the_others")]
    check([r[3] for r in got] == ["inf"] * 4
          and next(r for r in rows if r[0] == "2002")[5:] == ["inf", "nan"],
          "a creek that is dry in half of the years gives inf, and no error or warning")
    with tempfile.TemporaryDirectory() as tmp:
        for last, word in (("2004", "odd"), ("2005", "")):
            text = io.StringIO()
            with contextlib.redirect_stdout(text):
                fails(W.main, ["--case", tmp, "--data", tmp, "--first-year", "2001",
                               "--last-year", last, "--free-run"])
            check((f"--free-run: fewer than 2 {word}" if word else "case.txt") in text.getvalue(),
                  f"2001 to {last}: " + ("stops, named: --free-run" if word else "enough years"))


def test_dry_weather_fit():
    """The whole script on a made case: files as the servers write them, from
    a store that loses a part of its water. The fit gives both back."""
    made_case(700.0, 0.4)
    made_case(1600.0, 0.9)


def made_case(k, d):
    area = 100.0
    days = [dt.date(2001, 1, 1) + dt.timedelta(n) for n in range(5 * 365 + 1)]
    n = len(days)
    rain, pet = np.zeros(n), np.full(n, 40.0)               # tenths of mm, as packed
    rain[[i for i, day in enumerate(days) if day.day in (10, 11)]] = 150.0
    soil, w = np.array([50.0, 150.0]), np.array([0.5, 0.5])
    q = np.full(n, 1.0)
    for y in range(2001, 2006):
        i, j, e = ((dt.date(y, *m) - days[0]).days for m in ((6, 1), (7, 1), (10, 31)))
        runoff, out = W.season_flow(rain[i:e + 1] / 10.0, pet[i:e + 1] / 10.0, j - i, soil, w,
                                    2.0, k)
        q[j:e + 1] = (W.base_flow(6.0, k, e + 1 - j)
                      + (runoff + (1.0 - d) * out) * area * 1.0e3 / 86400.0)
    with tempfile.TemporaryDirectory() as tmp:
        t = Path(tmp)
        case = (f"crs EPSG:26913\nx0 0\ny0 0\ncell 1\ngauge USGS-0671 0 0\nbasin_area_km2 {area}\n"
                "soil_water capacity drainable percolation_mm_h 2.0 return_time_h 240.0\n")
        (t / "case.txt").write_text(case)
        head = "ncols 2\nnrows 2\nxllcorner 0\nyllcorner 0\ncellsize 1\n"
        (t / "capacity.asc").write_text(head + "0 0\n100000 100000\n")
        (t / "soil_capacity.asc").write_text(head + "50 150\n900 900\n")
        (t / "daily_0671_2001_2005.rdb").write_text(
            "agency_cd\tsite_no\tdatetime\t9_00060_00003\t9_00060_00003_cd\n"
            + "".join(f"USGS\t0671\t{day}\t{v / 0.3048 ** 3:.9f}\t"
                      f"{'A:e' if day == dt.date(2004, 7, 1) or day == dt.date(2005, 7, 2) else 'A'}"
                      "\n" for day, v in zip(days, q)))
        points = [(39.6, -105.4), (39.65, -105.4)]
        (t / "gridmet_points_0671_2001_2005.txt").write_text("39.6 -105.4\n39.65 -105.4\n")
        for name, v in (("pr", rain), ("pet", pet)):
            for point, scale in zip(points, (0.5, 1.5)):
                W.point_file(t, name, "0671", "2001_2005", point).write_text(
                    "time,lat,lon,v\n" + "".join(f"{day}T00:00:00Z,39.6,-105.4,{scale * x}\n" for day, x in zip(days, v)))
        table = t / "out.txt"
        args = ["--case", tmp, "--data", tmp, "--first-year", "2001", "--last-year", "2005",
                "--leave-out", "2003", "--table", str(table)]
        with contextlib.redirect_stdout(io.StringIO()):
            W.main(args)
        rows = [line.split() for line in table.read_text().splitlines()]
        got = {r[0]: float(r[1]) for r in rows if r[0] in ("return_time_h", "deep_fraction")
               and r[1][0].isdigit()}
        # Evaporation empties the layers in the 5 days left out, so the flow of
        # a spell is that of the lower store alone.
        check(abs(got["return_time_h"] - k) <= 1.0, "the return time of the made record: "
              f"{got['return_time_h']:.0f} h for {k:.0f} h")
        check(abs(got["deep_fraction"] - d) < 0.01, "the deep fraction of the made record: "
              f"{got['deep_fraction']:.3f} for {d}")
        check([r[0] for r in rows if r[0].isdigit()] == ["2001", "2002", "2005"]
              and "2004 left out of the balance" in table.read_text()
              and all(abs(float(r[-2]) - 1.0) < 0.03 for r in rows if r[0].isdigit()),
              "the year left out, and one with no flow of 1 July, are not in the table; the water "
              "of the others closes")
        plain = table.read_text()
        check("free_run" not in plain, "no --free-run: none of its lines")
        with contextlib.redirect_stdout(io.StringIO()):
            W.main([a for a in args if a not in ("--leave-out", "2003")] + ["--free-run"])
        check([line.split()[1].rstrip("0123456789.") for line in table.read_text().splitlines()
               if line.startswith("free_run_deep_fraction")] == [""]
              and "free_run_year use" in table.read_text(), "--free-run adds its lines")
        # what the script hands to free_run, with a year left out
        real, seen = W.free_run, []

        def stand_in(*given):
            seen.append(given)
            raise W.PrepError("none here")
        W.free_run = stand_in
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                W.main([a if a != "2003" else "2001" for a in args] + ["--free-run"])
        finally:
            W.free_run = real
        given = seen[0]
        check(given[3:5] == ([2002, 2003, 2004, 2005], [2001]) and given[7] == 2.0
              and abs(given[8] - k) <= 1.0 and abs(given[9] - area / 86.4) < 1.0e-12
              and list(given[5]) == [50.0, 150.0] and list(given[6]) == [0.5, 0.5]
              and len(given[1]) == n
              and abs(given[2]["pr"] - rain / 10.0).max() < 1.0e-12,
              "the years, the value of the fit and the units handed to --free-run")
        text = table.read_text().splitlines()
        check(text[-1] == "free_run_deep_fraction none: none here"
              and any(line.startswith("deep_fraction ") for line in text),
              "no value from --free-run: a line says so and the fit before it stands")
        at = next(r for r in rows if r[0] == "deep_fraction_at_return_time")
        check(abs(float(at[2]) - d) < 0.02 and abs(float(at[4]) - d) < 0.02,
              "the deep fraction at both ends of the range of the return time")
        for text, extra, word in (
                (case + "stream_slopes cells_in_basin 1 of 2 stream_cells_in_basin 1 sealed\n", [],
                 "--seal-streams"),
                (case.replace("gauge", "gage"), [], "has no line gauge"),
                (case, ["--table", str(t / "none" / "x")], "--table")):
            (t / "case.txt").write_text(text)
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                stopped = fails(W.main, args + extra)
            check(stopped and word in out.getvalue(), f"stops, named: {word}")
        (t / "case.txt").write_text(case)
        for point in points:
            f = W.point_file(t, "pr", "0671", "2001_2005", point)
            f.write_text("time,lat,lon,v\n" + "".join(f"{day}T00:00:00Z,1,1,50\n" for day in days))
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            stopped = fails(W.main, args)
        check(stopped and "0 dry spells: fewer than 5" in out.getvalue(), "too few spells stop")


def test_flash_peaks():
    t, nan = np.arange(6) * 600.0 + 7200.0, np.nan

    def at(*v):
        return L.flash_peak(t, np.array(v))[1]
    # 0.991 of the top is still the peak, 0.989 is not: the last file near it is that of 8400 s
    check(L.flash_peak(t, np.array([3.0, 10.0, 9.91, 9.89, 5.0, 1.0])) == (10.0, 8400.0 - 1800.0),
          "FLASH's peak is 30 min before the last file within 1 % of it")
    check(L.flash_peak(t, np.array([1.0, 2.0, 3.0, 4.0, 5.0, 5.0]))[0] == 5.0
          and np.isnan(at(1.0, 2.0, 3.0, 4.0, 5.0, 5.0)) and np.isnan(at(1.0, 2.0, 3.0, 4.0, 5.0, nan)),
          "no time for a peak the last file still holds")
    check(np.isnan(at(5.0, 4.0, 3.0, 2.0, 1.0, 1.0)) and np.isnan(at(nan, 5.0, 3.0, 2.0, 1.0, 1.0)),
          "nor for one the first file has")
    check(np.isnan(at(1.0, 5.0, nan, 2.0, 1.0, 1.0)) and at(1.0, nan, 5.0, 2.0, nan, 1.0) == 6600.0,
          "nor with the file after it missing; a file missing elsewhere does not matter")


def flash_case(folder, side, step, shape):
    """A case, a run and a FLASH table in `folder`: 12 h, a gauge of 2 m3/s with a triangle to 6
    at 6 h, a value every `step` s; the run's flow is shape(t), its volume exact at the log's times."""
    folder.mkdir()
    t = np.arange(0.0, 43201.0, step)
    q = 2.0 + np.clip(4.0 - np.abs(t - 21600.0) / 1800.0, 0.0, None)
    (folder / "observed.txt").write_text("# t q\n" + "".join(f"{a:g} {b:g}\n" for a, b in zip(t, q)))
    (folder / "case.inputs").write_text("flume.stop_time = 43200\n")
    (folder / "case.txt").write_text(
        "crs EPSG:26913\ngauge USGS-06710385 471085.2 4387097.9\nstart 2021-07-02T18:00Z\n"
        f"basin_area_km2 2\noutlet_side {side} gauge_name evergreen\n")
    fine = np.arange(0.0, 43201.0, 450.0)
    flow = np.array([shape(a) for a in fine])
    volume = np.append(0.0, np.cumsum(0.5 * (flow[1:] + flow[:-1]) * 450.0))
    sides = {s: volume if s == side else 0.0 * volume for s in C.SIDES}
    (folder / "water_balance.txt").write_text(
        "# step time rain intercepted " + " ".join(f"out_{s}" for s in C.SIDES) + " residual\n"
        + "".join(f"{k} {a:g} 200000 0 " + " ".join(f"{sides[s][k]:.10g}" for s in C.SIDES) + " 0\n"
                  for k, a in enumerate(fine)))
    (folder / "gauge_evergreen.txt").write_text("0 0 1 1 1 1\n1 0 1 1 1 1\n")
    when = [dt.datetime(2021, 7, 2, 18) + dt.timedelta(minutes=10 * k) for k in range(72)]
    # CREST holds 12 up to 23:00 (5 h), SAC 3 up to 01:00 (7 h), HP 600 to the end
    crest = ["" if k == 50 else "12" if 10 <= k <= 30 else "1" for k in range(72)]
    sac = ["3" if 20 <= k <= 42 else "0.1" for k in range(72)]
    hp = ["600" if k >= 20 else "5" for k in range(72)]
    names = ("CREST_Q", "SAC_Q", "HP_Q")
    text = ("# FLASH over -105.337 39.6335 -105.334 39.6365: 1 x 1 cells of 0.01 degree; highest\n"
            "# units: " + ", ".join(f"{n} m3/s" for n in names) + "\ntime_utc,"
            + ",".join(f"{n}_max,{n}_min,{n}_missing" for n in names) + "\n"
            + "".join(f"{w:%Y-%m-%dT%H:%M:%S}Z," + ",".join(f"{v},{v},{int(not v)}" for v in row) + "\n"
                      for w, *row in zip(when, crest, sac, hp)))
    (folder / "flash.csv").write_text(text)
    return t, q


def test_compare_flash():
    def peaked(a):
        return 1.0 + max(4.0 - abs(a - 27000.0) / 1800.0, 0.0)  # 5 m3/s at 7.5 h

    with tempfile.TemporaryDirectory() as tmp:
        one, two = Path(tmp) / "one", Path(tmp) / "two"
        t, q = flash_case(one, "east", 900.0, peaked)
        t2, q2 = flash_case(two, "south", 3600.0, lambda a: 3.0)
        (two / "case.txt").write_text((two / "case.txt").read_text().replace("07-02T18", "07-02T17"))
        args = ["--cases", str(one), str(two), "--flash", str(one / "flash.csv"), str(two / "flash.csv"),
                "--runs", "my rain", str(one), str(two)]

        def out_of(*extra, base=args):
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                stopped = fails(L.main, [*base, *extra])
            return stopped, out.getvalue()
        stopped, text = out_of("--table", str(Path(tmp) / "t.txt"))
        rows = [line.split() for line in text.splitlines() if not line.startswith(L.PROG)]
        table = (Path(tmp) / "t.txt").read_text().splitlines()
        check(not stopped and rows[0] == list(L.COLUMNS) and [line.split() for line in table] == rows
              and len(rows) == 11, "the table's columns, and the same lines in --table")
        check(rows[1] == ["2021-07-02", "gauge", "6.00", "1.00", "6.00", "+0.00", "-", "-", "-", "one"],
              "the gauge's peak with its starting flow")
        # the last file with 12 is at 5 h: the peak at 4.5 h, 1.5 h before the gauge's
        check(rows[2] == ["2021-07-02", "FLASH_CREST", "12.00", "2.00", "4.50", "-1.50", "-", "-", "71/72",
                          "flash.csv"], "FLASH's row: ratio, time from the case's start, files")
        check(rows[3][1:6] == ["FLASH_SAC", "3.00", "0.50", "6.50", "+0.50"]
              and rows[4][1:6] == ["FLASH_HP", "600.00", "100.00", "-", "-"], "SAC and HP beside it")
        # the mean over 900 s at the top of the triangle, from volumes at 7.375, 7.5 and 7.625 h:
        # (4.75 + 5) / 2 = 4.875; the volume 43200 + 4 x 7200 = 72000 m3 over 86400 + 28800
        r = np.interp(t, *(np.array(v) for v in zip(*[(a, 0.25 * (peaked(a - 450.0) + 2.0 * peaked(a)
                                                                  + peaked(a + 450.0))) for a in t[1:-1]])))
        check(rows[5] == ["2021-07-02", "FLUME_my_rain", "4.88", "0.81", "7.50", "+1.50",
                          f"{C.nse(r, q):.2f}", "0.62", "-", "one"],
              "the run's row: peak and time, whole volume over the gauge's, efficiency")
        # the second case: outlet on the south, hourly record (volume 115200), its start an hour earlier
        check(rows[6][4] == "6.00" and rows[7][4:6] == ["5.50", "-0.50"]
              and rows[10][:4] == ["2021-07-02", "FLUME_my_rain", "3.00", "0.50"]
              and rows[10][6:] == [f"{C.nse(np.full(13, 3.0), q2):.2f}", "1.12", "-", "two"],
              "the second case is read from its own files")

        def stops_for(path, old, new, word):
            whole = path.read_text()
            check(old in whole, f"the made file has {old!r}")
            path.write_text(whole.replace(old, new))
            stopped, text = out_of()
            path.write_text(whole)
            check(stopped and word in text, f"stops, named: {word}")
        f, c, o, w = (one / n for n in ("flash.csv", "case.txt", "observed.txt", "water_balance.txt"))
        end = w.read_text().splitlines()[-1]
        for change in ((f, ": 1 x 1 cells", ": 2 x 1 cells", "over one cell"),
                       (f, "CREST_Q m3/s", "CREST_Q m3/s/km2", "CREST_Q is not in m3/s"),
                       (f, "Q_max", "Z_max", "none of CREST_Q"),
                       (f, "2021-07", "2021-06", "do not cover the gauge's peak"),
                       (f, "2021-07", "2021-08", "do not cover the gauge's peak"),
                       (f, "T19:00:00Z,1,", "T19:00:00Z,x,", "the line of 2021-07-02T19:00:00Z is not complete"),
                       (f, "T19:00:00Z", "T19:0", "is not complete"),
                       (c, "T18:00Z", "T18:00", "is not a time in UTC"),
                       (c, "start ", "begin ", "is not a time in UTC"),
                       (o, "21600 6\n", "21600 nan\n", "a flow is not a number"),
                       (o, "43200 2\n", "43200 2\n44100 2\n", "after the run"),
                       (o, "".join(f"{a:g} {b:g}\n" for a, b in zip(t[20:28], q[20:28])), "", "longer than"),
                       (w, end + "\n", "", "stopped at"),
                       (w, end, end[:-1] + "9", "balance residual")):
            stops_for(*change)
        with_cell = True
        try:
            import pyproj  # noqa: F401
        except ImportError:
            with_cell = False
        if with_cell:
            stops_for(f, "-105.337 39.6335 -105.334", "-105.347 39.6335 -105.344", "is not in the gauge's cell")
            stops_for(f, "39.6335 -105.334 39.6365", "39.6435 -105.334 39.6465", "is not in the gauge's cell")
        runs = ["--runs", "b", str(one), str(two)]
        for extra, word in ((["--runs", "other", str(one)], "--runs other: 1 runs for 2"),
                            (["--runs", "other", *3 * [str(one)]], "--runs other: 3 runs for 2"),
                            (["--runs", "my rain", str(one), str(two)], "a name is given twice"),
                            (["--flash", str(f)], "2 --cases and 1 --flash"),
                            (["--flash", *3 * [str(f)]], "2 --cases and 3 --flash"),
                            (["--flash", str(f), str(one / "none.csv")], "none.csv: no such file"),
                            (["--table", str(one / "none" / "t")], "--table"),
                            (["--figure", str(one / "none" / "f.png")], "--figure"),
                            (["--figure", str(one / "f.png"),
                              *(x for k in range(4) for x in [runs[0], f"n{k}", *runs[2:]])],
                             "5 --runs; at most 4")):
            stopped, text = out_of(*extra)
            check(stopped and word in text, f"stops, named: {word}")
        try:
            import matplotlib  # noqa: F401
        except ImportError:
            stopped, text = out_of("--figure", str(one / "f.png"))
            check(stopped and "--figure needs matplotlib" in text, "no figure without matplotlib, named")
            return
        stopped, text = out_of("--figure", str(one / "f.png"))
        check(not stopped and (one / "f.png").stat().st_size > 10000, "the figure is drawn")


def test_ef5_overlap():
    # a source of 12 x 24 cells of 0.008 degree whose corner is at EF5's row 10, column 20
    north, west, d = E.NORTH - 10 * E.CELL, E.WEST + 20 * E.CELL, 0.008
    source = SimpleNamespace(a=d, c=west, e=-d, f=north)
    w = E.Overlap(source, (12, 24), (11, 14), (22, 25))
    # rows 11 to 14 are 0.01 to 0.04 degree below the corner: source rows 1 to 4; columns 22 to 25
    # are 0.02 to 0.05 degree east of it: source columns 2 to 6
    check((w.row0, w.nrow, w.col0, w.ncol) == (1, 4, 2, 5), "the window of the source")
    hand = np.array([[0.6, 0.4, 0.0, 0.0], [0.0, 0.4, 0.6, 0.0], [0.0, 0.0, 0.2, 0.8]])
    check(np.allclose(w.wy, hand, atol=1e-9)
          and np.allclose(w.wx[0], [0.4, 0.6, 0.0, 0.0, 0.0], atol=1e-9), "the shares by hand")
    field = np.zeros((4, 5))
    field[1, 0] = 10.0
    got = w.apply(field.ravel())
    check(np.allclose(got[:2, 0], [1.6, 1.6], atol=1e-8) and abs(got.sum() - 3.2) < 1e-8,
          "one wet cell goes to the cells it touches, north first")
    check(np.allclose(w.apply(np.full(20, 3.0)), 3.0), "even rain stays even")
    for rows, cols in (((9, 14), (22, 25)), ((11, 14), (19, 25)), ((11, 30), (22, 25)), ((11, 14), (22, 45))):
        check("not inside the AORC grid" in stops(E.Overlap, source, (12, 24), rows, cols),
              "a basin past an edge of the source stops")


def ef5_archive(folder):
    """A made parameter archive: empty maps, and two control files with an archive's quirks."""
    maps = {"crest": ["crest_params/wm_usa.tif"], "sac": ["sac_params/uzk_usa.tif"]}
    names = ["basic/dem_usa.tif", "basic/fdir_usa.tif", "basic/facc_usa.tif", "kw_params/leaki_usa.tif",
             *(f"PET/PET_{m:02d}_usa.tif" for m in range(1, 13)), *maps["crest"], *maps["sac"]]
    for name in names:
        (folder / name).parent.mkdir(parents=True, exist_ok=True)
        (folder / name).touch()
    for model, lines in (("crest", f"[CrestParamSet ABRFC]\nwm_grid={maps['crest'][0]}\ngauge=0\nwm=1.5\niwu=75.0 \n"),
                         ("sac", f"[SacParamSet ABRFC]\nUZK_grid={maps['sac'][0]}\ngauge=0\nUZK=1.0\n")):
        (folder / f"{model}.txt").write_text(
            "[Gauge 0]  lon=-1 lat=1\n[Basin 0]\ngauge=0\n" + lines
            + "\n[kwparamset abrfc]\nleaki_grid=kw_params/leaki_usa.tif\ngauge=0\n#th=9\nth=10.0\n"
              "[Task Simu]\nTIMESTEP=5u\n")


class MadeStore:
    """aorc.Store with rain of 1 mm an hour and 2 more in the hour that ends at 03:00."""

    def __init__(self, folder, year):
        self.transform = SimpleNamespace(a=0.008, c=-106.0, e=-0.008, f=40.0)
        self.shape = (100, 120)

    def index(self, t1):
        return t1

    def chunks(self, own, weights):
        return len(own)

    def read(self, t1, weights):
        return np.full(weights.nrow * weights.ncol, 3.0 if t1.hour == 3 else 1.0)


def test_prepare_ef5():
    try:
        import pyproj  # noqa: F401
    except ImportError:
        print("no pyproj: prepare_ef5.py not tested")
        return
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp).resolve()
        case, pars, out = tmp / "case", tmp / "pars", tmp / "out"
        case.mkdir()
        ef5_archive(pars)
        text = ("crs EPSG:26913\nstart 2013-01-01T00:00Z\nend 2013-01-01T06:00Z\n"
                "gauge USGS-06710385 471085.2 4387097.9\n"
                "run_box 443240.0 4377540.0 471200.0 4392960.0 cells 466 257\n")
        (case / "case.txt").write_text(text)
        base = ["--case", str(case), "--parameters", str(pars), "--data", str(tmp), "--out", str(out)]

        def run(*extra):
            said = io.StringIO()
            with contextlib.redirect_stdout(said), contextlib.redirect_stderr(io.StringIO()):
                stopped = fails(E.main, [*base, *extra])
            return stopped, said.getvalue()
        store, E.aorc.Store = E.aorc.Store, MadeStore
        try:
            for extra, word in ((["--step", "7"], "--step 7"), (["--step", "0"], "--step 0"),
                                (["--step", "90"], "--step 90"), (["--step", "2", "2"], "given twice"),
                                (["--warm-up", "-1"], "--warm-up -1"), (["--warm-up", "3661"], "--warm-up 3661"),
                                (["--initial-water", "101"], "--initial-water 101"),
                                (["--initial-water", "-1"], "--initial-water -1"),
                                (["--initial-water", "nan"], "--initial-water nan"),
                                (["--initial-water", "5", "--model", "sac"], "for CREST only"),
                                (["--out", str(pars)], "not an empty folder"),
                                (["--out", str(tmp / "a b")], "no folder name with a space"),
                                (["--case", str(tmp / "none")], "case.txt: no such file")):
                stopped, said = run(*extra)
                check(stopped and word in said, f"stops, named: {word}")
            for name in ("PET/PET_07_usa.tif", "crest_params/wm_usa.tif", "basic/facc_usa.tif", "crest.txt"):
                keep = (pars / name).read_bytes()
                (pars / name).unlink()
                stopped, said = run()
                (pars / name).write_bytes(keep)
                check(stopped and f"no {name}" in said and not out.exists(), f"stops without {name}, nothing written")
            read, MadeStore.read = MadeStore.read, None
            try:
                E.main([*base, "--warm-up", "0"])
            except TypeError:
                check(not any(out.iterdir()), "a run that fails leaves no rain behind")
            MadeStore.read = read
            stopped, said = run("--model", "crest", "sac", "--step", "2", "5", "--warm-up", "1")
        finally:
            E.aorc.Store = store
        check(not stopped and "30 hours of rain, 34.0 mm" in said, "the rain of the day before and of the case")
        files = sorted(p.name for p in (out / "rain").iterdir())
        check(len(files) == 30 and files[0] == "rain_20121231_0100.asc" and files[-1] == "rain_20130101_0600.asc",
              "a file for the end of each hour")
        lines = (out / "rain" / "rain_20130101_0300.asc").read_text().splitlines()
        rows, cols, (lon, lat) = E.window(C.read_kv(case / "case.txt"))
        # FLASH's cell of this gauge is row 1536, column 2466 (EF5's own log)
        check((int((55.0 - lat) * 100), int((lon + 130.0) * 100)) == (1536, 2466)
              and rows[0] < 1531 < 1541 < rows[1] and cols[0] < 2435 < 2471 < cols[1],
              "the gauge's cell, and rain round it")
        check(lines[:6] == [f"ncols {cols[1] - cols[0]}", f"nrows {rows[1] - rows[0]}",
                            f"xllcorner {-130.005 + cols[0] / 100:.3f}", f"yllcorner {55.005 - rows[1] / 100:.3f}",
                            "cellsize 0.01", "NODATA_value -9999"]
              and len(lines) == 6 + rows[1] - rows[0] and set(" ".join(lines[6:]).split()) == {"3.0000"},
              "the grid, mm/h")
        # EF5's look-up (Grid.h), in single precision: the north-west corner of its cell, cut to a cell of the rain
        f4, head = np.float32, {w.split()[0]: float(w.split()[1]) for w in lines[:5]}
        top = f4(head["yllcorner"] + head["nrows"] * head["cellsize"])
        r, c = np.arange(*rows), np.arange(*cols)
        check(list(((top - (f4(55.0) - f4(0.01) * r.astype(f4))) / f4(0.01)).astype(int)) == list(r - rows[0])
              and list((((f4(-130.0) + f4(0.01) * c.astype(f4)) - f4(head["xllcorner"])) / f4(0.01)).astype(int))
              == list(c - cols[0]), "every cell finds its own rain")
        text, posix = (out / "crest_2min.txt").read_text().splitlines(), (pars.as_posix(), out.as_posix())
        for line in (f"wm_grid={posix[0]}/crest_params/wm_usa.tif", "wm=1.5", "iwu=75.0", "th=10.0",
                     f"leaki_grid={posix[0]}/kw_params/leaki_usa.tif", "MODEL=crest", "TIMESTEP=2u",
                     "TIME_BEGIN=201212310000", "TIME_WARMEND=201212310000", "TIME_END=201301010600",
                     "[Gauge 06710385]", "NAME=rain_YYYYMMDD_HH00.asc", "NAME=PET_MM_usa.tif",
                     f"LOC={posix[1]}/rain", f"OUTPUT={posix[1]}/crest_2min", f"DEM={posix[0]}/basic/dem_usa.tif"):
            check(line in text, f"the control file has {line.replace(tmp.as_posix(), '')}")
        whole = "\n".join(text)
        for part in ("DDM={0}/basic/fdir_usa.tif\nFAM={0}/basic/facc_usa.tif\nPROJ=geographic\nESRIDDM=true\nSelfFAM=false",
                     "TYPE=ASC\nUNIT=mm/h\nFREQ=1h\nLOC={1}/rain", "TYPE=TIF\nUNIT=mm/d\nFREQ=1h\nLOC={0}/PET",
                     "outputts=true", "STYLE=simu\nMODEL=crest\nROUTING=KW\nBASIN=0\nPRECIP=RAIN\nPET=CLIMO"):
            check(part.format(*posix) in whole, f"the control file has {part.splitlines()[-1]} and its lines")
        check(text.count("FREQ=1h") == 2 and "gauge=0" not in text and text.count("gauge=06710385") == 3
              and not any("basinarea" in line.lower() or "th=9" in line for line in text),
              "rain and evaporation read by the hour, the archive's gauge replaced, no area to search by")
        other = (out / "sac_5min.txt").read_text()
        check("[SacParamSet ABRFC]" in other and "UZK=1.0" in other and "TIMESTEP=5u" in other
              and all((out / n).is_dir() and f"ef5 {out / n}.txt" in said
                      for n in ("crest_2min", "crest_5min", "sac_2min", "sac_5min")), "SAC and 5 min beside it")
        wet = E.control(pars, "crest", 2, "r", ("1", 0.0, 0.0), 2 * [dt.datetime(2013, 1, 1)], "o", 20.0)
        check("iwu=20\n" in wet and "iwu=75" not in wet, "--initial-water replaces the archive's")
        calls, keep = [], (E.aorc.Store, E.aorc.download_meta, E.aorc.download_chunks)
        E.aorc.Store = MadeStore
        E.aorc.download_meta = lambda data, year: calls.append(("meta", year))
        E.aorc.download_chunks = lambda data, year, chunks: calls.append((year, chunks))
        try:
            stopped, said = run("--out", str(tmp / "o2"), "--download", "--warm-up", "1", "--initial-water", "0")
            (case / "case.txt").write_text((case / "case.txt").read_text().replace("2013-01-01T", "1980-01-01T"))
            too_early = run("--out", str(tmp / "o4"))
            just = run("--out", str(tmp / "o5"), "--warm-up", "334")        # from 1 February 1979
        finally:
            E.aorc.Store, E.aorc.download_meta, E.aorc.download_chunks = keep
        check(not stopped and "iwu=0\n" in (tmp / "o2" / "crest_2min.txt").read_text(),
              "the starting water reaches the file")
        check(calls == [("meta", 2012), (2012, 23), ("meta", 2013), (2013, 7)], "the hours of each year are fetched")
        check(too_early[0] and "AORC starts" in too_early[1] and not (tmp / "o4").exists() and not just[0],
              "a start before AORC stops, its first day does not")


def test_compare_ef5():
    # 4 m3/s from 600 s on, steps of 120 s: the mean over 150 to 1050 s is 4 x 450 / 900
    ends = np.arange(1, 31) * 120.0
    check(np.allclose(K.means(ends, np.where(ends > 600.0, 4.0, 0.0), np.array([600.0, 900.0, 1800.0])),
                      [2.0, 4.0 * 750.0 / 900.0, 4.0]), "means over 900 s from the steps' volumes")
    check(np.allclose(K.means(ends, np.where(ends < 130.0, 5.0, 0.0), np.array([450.0])), [5.0 * 120.0 / 900.0]),
          "the first step counts from its start")
    check(list(K.moved(np.array([1.0, 0.0, 5.0]), np.array([0.5, 9.0, 9.0]))) == [0.5, 0.0, 4.5],
          "moved to the gauge's first value, not below 0")
    with tempfile.TemporaryDirectory() as tmp:
        one, two = Path(tmp) / "one", Path(tmp) / "two"
        t, q = flash_case(one, "east", 900.0, lambda a: 3.0)
        flash_case(two, "east", 900.0, lambda a: 3.0)

        def ef5(folder, step, flow):
            """A day before the case (1 mm/h of rain) and the case (0.5 mm/h): flow(t) in every step."""
            folder.mkdir()
            zero, lines = dt.datetime(2021, 7, 2, 18), []
            for k in range(1, 36 * 60 // step + 1):
                a = k * step * 60.0 - 86400.0
                lines.append(f"{zero + dt.timedelta(seconds=a):%Y-%m-%d %H:%M},{flow(a):.2f},nan,"
                             f"{1.0 if a <= 0.0 else 0.5:.2f},0.10,50.00,0,0")
            (folder / "ts.06710385.crest.csv").write_text(
                "Time,Discharge(m^3 s^-1),Observed(m^3 s^-1),Precip(mm h^-1),PET(mm h^-1),SM(%),F,S\n"
                + "\n".join(lines) + "\n")
            (folder / "results.json").write_text('{\n"missingQPE": 0,\n"missingQPF": 0\n}')
        for n, folder in enumerate((one, two)):
            ef5(folder / "e2", 2, lambda a, n=n: 12.0 + n if 7200.0 < a <= 14400.0 else 1.0)
            ef5(folder / "e5", 5, lambda a: 1.0)
        args = ["--cases", str(one), str(two), "--runs", "fit", str(one), str(two),
                "--ef5", "CREST", str(one / "e2"), str(two / "e2"), "--ef5", "5 min", str(one / "e5"), str(two / "e5")]

        def out_of(*extra, base=args):
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                stopped = fails(K.main, [*base, *extra])
            return stopped, out.getvalue()
        stopped, text = out_of("--table", str(Path(tmp) / "t.txt"))
        rows = [line.split() for line in text.splitlines()]
        check(not stopped and (Path(tmp) / "t.txt").read_text() == text and rows[0] == list(K.COLUMNS)
              and [r[1] for r in rows[1:7]] == ["gauge", "FLUME_fit", "EF5_CREST", "EF5_CREST_moved", "EF5_5_min",
                                                "EF5_5_min_moved"] and len(rows) == 13, "a line a source and storm")
        check(rows[1][2:] == ["-", "2.00", "6.00", "1.00", "6.00", "+0.00", "-", "-", f"{one.parent.name}/one"],
              "the gauge's line")
        # 1 m3/s with 12 from 2 to 4 h: volume 43200 + 11 x 7200 = 122400 over the gauge's 115200; the
        # first whole 900 s inside the block is centred on 2.25 h
        r = np.ones(len(t))
        r[(t > 7200.0) & (t < 14400.0)] = 12.0
        r[(t == 7200.0) | (t == 14400.0)] = 6.5
        check(rows[3][2:] == ["6.0", "1.00", "12.00", "2.00", "2.25", "-3.75", "1.06", f"{C.nse(r, q):.2f}", "one/e2"],
              "EF5's line: the rain of the case alone, peak, its time, volume, efficiency")
        check(rows[4][3:] == ["2.00", "13.00", "2.17", "2.25", "-3.75", "1.44", f"{C.nse(r + 1.0, q):.2f}", "one/e2"],
              "and moved to the gauge's start")
        check(rows[2][2:5] == ["100.0", "3.00", "3.00"] and rows[2][8] == "1.12" and rows[9][4] == "13.00",
              "FLUME's line; the second storm is read from its own folders")

        def stops_for(path, old, new, word):
            whole = path.read_text()
            check(old in whole, f"the made file has {old[:40]!r}")
            path.write_text(whole.replace(old, new))
            stopped, text = out_of()
            path.write_text(whole)
            check(stopped and word in text, f"stops, named: {word}")
        c, j, x = one / "e2" / "ts.06710385.crest.csv", one / "e2" / "results.json", one / "case.txt"
        for change in ((j, '"missingQPE": 0', '"missingQPE": 3', "3 steps had no rain file"),
                       (c, "2021-07-03 06:00,1.00", "2021-07-03 06:00,nan", "a flow is not a number"),
                       (j, '"missingQPE": 0,', '"missingQPE": ', "results.json: not complete"),
                       (c, "Discharge(", "Q(", "no column"),
                       (c, "\n2021-07-03 06:00,1.00,nan,0.50,0.10,50.00,0,0", "", "does not cover the case"),
                       (c, "\n2021-07-03 01:00,1.00,nan,0.50,0.10,50.00,0,0", "", "steps are not all equal"),
                       (c, "06:00,1.00,nan,0.50,0.10,50.00,0,0", "06:00,1.00", "not complete"),
                       (x, "start 2021-07-02", "start 2021-06-30", "does not cover the case"),
                       (x, "USGS-06710385", "USGS-06718550", "not of gauge 06718550"),
                       (c, c.read_text(), "", "not complete")):
            stops_for(*change)
        o = one / "observed.txt"
        last = o.read_text().splitlines()[-1]
        for new, word in ((f"{last}\n{float(last.split()[0]) + 900.0} 1.0", "after the run"),
                          (f"{last.split()[0]} nan", "observed.txt: a flow is not a number")):
            stops_for(o, last, new, word)
        (one / "e2" / "ts.06710385.sac.csv").touch()
        stopped, text = out_of()
        (one / "e2" / "ts.06710385.sac.csv").unlink()
        check(stopped and "2 ts.*.csv files" in text, "two models in one folder stop")
        for extra, word in ((["--ef5", "b", str(one)], "--ef5 b: 1 folders for 2"),
                            (["--ef5", "CREST", str(one), str(two)], "--ef5: a name is given twice"),
                            (["--runs", "fit", str(one), str(two)], "--runs: a name is given twice"),
                            (["--table", str(one / "none" / "t")], "--table"),
                            (["--figure", str(one / "f.png"), "--ef5", "b", str(one), str(two),
                              "--ef5", "c", str(one), str(two)], "5 --runs and --ef5; at most 4")):
            stopped, text = out_of(*extra)
            check(stopped and word in text, f"stops, named: {word}")
        try:
            import matplotlib  # noqa: F401
        except ImportError:
            stopped, text = out_of("--figure", str(one / "f.png"))
            check(stopped and "--figure needs matplotlib" in text, "no figure without matplotlib, named")
            return
        from matplotlib.figure import Figure
        drawn, save = [], Figure.savefig

        def saved(fig, *k, **w):
            drawn.append([[c.get_label() for c in x.lines] for x in fig.axes])
            save(fig, *k, **w)
        Figure.savefig = saved
        try:
            stopped, text = out_of("--figure", str(one / "f.png"))
        finally:
            Figure.savefig = save
        names = ["gauge", "FLUME, fit", "EF5, CREST", "EF5, 5 min"]
        check(drawn[0][:2] == [names, names], "every curve is in every panel")
        check(not stopped and (one / "f.png").stat().st_size > 10000, "the figure is drawn")


def test_warm_up():
    """The evaporation of two points over a new year, and the layer of the basin alone."""
    days = [dt.date(2001, 12, 30) + dt.timedelta(n) for n in range(4)]
    points = [(39.6, -105.4), (39.65, -105.4)]
    with tempfile.TemporaryDirectory() as tmp:
        t = Path(tmp)
        case = t / "case"
        case.mkdir()
        text = "gauge USGS-0671 0 0\nsoil_water capacity drainable\n"
        (case / "case.txt").write_text(text)
        span = "2001-12-30_2002-01-02"
        head = "ncols 2\nnrows 2\nxllcorner 0\nyllcorner 7\ncellsize 1\n"
        (case / "capacity.asc").write_text(head + "0 0\n100000 0\n")
        (case / "soil_capacity.asc").write_text(head + "50.123456789012 150\n900 0\n")

        def files(days):
            # tenths of mm: the day of the year at one point, and 24 more at the other
            for n, p in enumerate(points):
                W.point_file(t, "pet", "0671", span, p).write_text(
                    "time,lat,lon,v\n" + "".join(
                        f"{d}T00:00:00Z,1,1,{(d.timetuple().tm_yday + 24 * n) * 0.1:.1f}\n"
                        for d in days))
        files(days)
        args = ["--case", str(case), "--data", tmp, "--start", "2001-12-30", "--end", "2002-01-03",
                "--out", str(t / "out")]

        def out_of(*more):
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                stopped = fails(U.main, args + list(more))
            return stopped, out.getvalue()
        check(out_of()[0] and "gridmet_points" in out_of()[1], "no list of the points stops")
        (t / f"gridmet_points_0671_{span}.txt").write_text(
            "".join(f"{la} {lo}\n" for la, lo in points))
        stopped, said = out_of()
        check(not stopped and "days 4 from 2001-12-30 to 2002-01-02, gridmet_points 2" in said
              and "basin_capacity_mm 66.7" in said, "four days over the new year")
        rows = [line.split() for line in (t / "out/evaporation.txt").read_text().splitlines()
                if line[0] != "#"]
        check([int(r[0]) for r in rows] == [0, 86400, 172800, 259200, 345600],
              "a line for each day and one at the end")
        want = [(d + 12) * 0.01 / 24.0 for d in (364, 365, 1, 2, 2)]
        check(all(abs(float(r[1]) - v) < 6.0e-7 for r, v in zip(rows, want)),
              "the mean of the points, tenths of mm a day to mm/h")
        got = (t / "out/soil_capacity.asc").read_text()
        check(got.startswith(head) and np.loadtxt(io.StringIO(got), skiprows=5).tolist()
              == [[50.123456789012, 150.0], [0.0, 0.0]], "the layer as it is, none outside the basin")
        for more, word in ((("--end", "2001-12-30"), "rising"), (("--start", "1978-12-31"), "gridMET"),
                           (("--out", str(case)), "--out is the case"),
                           (("--out", str(case / "case.txt")), "not a directory")):
            stopped, said = out_of(*more)
            check(stopped and word in said, f"stops, named: {word}")
        (case / "case.txt").write_text("gauge USGS-0671 0 0\n")
        check("has no line soil_water" in out_of()[1], "a case without a soil layer stops")
        (case / "case.txt").write_text(text)
        (t / "out/evaporation.txt").write_text("of another start\n")
        made = {n: (t / "out" / n).read_text() for n in ("evaporation.txt", "soil_capacity.asc")}
        (t / "link").symlink_to(case, target_is_directory=True) if os.name == "posix" else None
        if os.name == "posix":
            check("--out is the case" in out_of("--out", str(t / "link"))[1], "a link to the case")
        (case / "soil_capacity.asc").write_text(head.replace("nrows 2", "nrows 1") + "1 1\n")
        check(out_of()[0] and {n: (t / "out" / n).read_text() for n in made} == made
              and len(list((t / "out").iterdir())) == 2, "a failure leaves the former pair")
        (case / "soil_capacity.asc").write_text(head + "50.123456789012 150\n900 0\n")
        files(days[:2] + days[3:])
        stopped, said = out_of()
        check(stopped and "its days are not 2001-12-30 to 2002-01-02" in said, "a missing day stops")

        # --download: a file that lacks a day is fetched again, and one that still does is not kept
        text = {U.dry.GRIDMET.format("pet", U.dry.VARIABLES["pet"][0], *p, days[0], days[-1]):
                "time,lat,lon,v\n" + "".join(f"{d}T00:00:00Z,1,1,24\n" for d in days)
                for p in points}
        asked = []

        def fetch(url, path):
            asked.append(url)
            path.write_text(text[url])
        kept = U.dry.fetch, U.dry.basin_points
        U.dry.fetch, U.dry.basin_points = fetch, lambda *_: points
        try:
            check("evaporation_mm 9.6" in out_of("--download")[1] and sorted(asked) == sorted(text),
                  "the files that lack a day are fetched again, for the days of the warm-up")
            asked.clear()
            check(not out_of("--download")[0] and not asked, "whole files are not fetched again")
            files(days[:3])
            for url in text:
                text[url] = text[url].replace("2002-01-02", "2002-01-03")
            check("did not give every day" in out_of("--download")[1]
                  and not all(W.point_file(t, "pet", "0671", span, p).exists() for p in points),
                  "a download that lacks a day stops and is not kept")
        finally:
            U.dry.fetch, U.dry.basin_points = kept


def main():
    for f in (test_soil_grids, test_conductivity_from_ssurgo, test_run_domain,
              test_asc_round_trip, test_gauge_discharge, test_soil_capacity, test_screen_column,
              test_soil_layer, test_soil_options, test_stream_options, test_run_slopes,
              test_soil_kept, test_dates, test_record_steps, test_find_storms,
              test_find_main, test_hourly_score,
              test_storm_row, test_dry_spells, test_deep_fraction, test_dry_weather_files,
              test_gridmet_points, test_free_run,
              test_dry_weather_fit, test_flash_peaks, test_compare_flash,
              test_ef5_overlap, test_prepare_ef5, test_compare_ef5, test_warm_up):
        f()
    print("test_bear_creek.py: all passed")


if __name__ == "__main__":
    main()
