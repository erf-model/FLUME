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
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tools"))
import compare_storms as T  # noqa: E402
import find_storms as F  # noqa: E402
import prepare_bear_creek  # noqa: E402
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
    for args, word in ((["--breach-streams"], "--breach-streams is used only with"),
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


def main():
    for f in (test_soil_grids, test_conductivity_from_ssurgo, test_run_domain,
              test_asc_round_trip, test_gauge_discharge, test_soil_capacity, test_screen_column,
              test_soil_layer, test_soil_options, test_stream_options, test_run_slopes,
              test_soil_kept, test_dates, test_record_steps, test_find_storms,
              test_find_main, test_hourly_score,
              test_storm_row):
        f()
    print("test_bear_creek.py: all passed")


if __name__ == "__main__":
    main()
