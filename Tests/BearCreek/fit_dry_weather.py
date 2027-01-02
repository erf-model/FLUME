#!/usr/bin/env python3
"""The return time and the deep fraction of the lower soil store from the dry-
weather flow of a gauge, with no storm in the fit (README.md).

    fit_dry_weather.py --case DIR --data DIR [--download] [--first-year Y]
                       [--last-year Y] [--leave-out Y ...] [--percolation P]
                       [--free-run] [--table FILE]

Reads the daily mean flow of the case's gauge (USGS daily values) and the
daily rain and grass reference evapotranspiration of gridMET, as the mean of
its points inside the basin. With --download they are fetched into --data
once; the list of the points is written last, so a download that stopped is not
taken for a whole one. Years of --leave-out give no value to the fit. The case
is one without --seal-streams: its soil layer covers the whole basin.

Return time. Over 1 July to 31 October, after the snowmelt and before the
frost, a spell is 7 days or more in a row with a measured flow and at most
1 mm of rain a day, less the first 5 dry days after a wet one. A lower store
that nothing fills passes Q = Q0 exp(-t / k), so each spell gives a rate:
minus the least-squares slope of ln Q. The return time is 1 over the median
rate of the spells.

Deep fraction. The soil layer and the lower store are stepped from 1 June to
31 October of each year (flume_prep/soilstart.py; one column per capacity of
the case). On 1 July the lower store is set to what gives the flow of the
gauge, Q k / (1 - d). The deep fraction d is then the one with which the
water of all the years, to the end of October, is the gauge's; 0 where even
d = 0 gives less. It takes up every other error of the balance too, and it
goes with the return time: the output has it for both ends of the range of k,
as it comes out, above 1 too.

With --free-run also a second deep fraction, for runs whose stores start from
a long warm-up and not from the gauge. The stores are stepped through the whole
record without a stop and are never set from the gauge; d is the one with which
the water of 1 April to 31 October of all the years is the gauge's. The first
year warms the stores up and gives no value, and a year with less than half of
its season measured is left out. The output also has d from the even and from
the odd years, as it comes out, each scored on the other half beside a constant
flow, and a line for each year, those of --leave-out marked. Where no d below 1
closes the water, a line says so and the rest of the output stands.
Needs numpy, and pyproj with --download.
"""
import argparse
import datetime as dt
import http.client
import math
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from flume_prep import basin_scores as scores  # noqa: E402
from flume_prep import soilstart  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402

PROG = "fit_dry_weather.py"
CFS = 0.3048 ** 3
DAY = 86400.0
WET_MM = 1.0        # a day with more rain than this is wet
SKIP = 5            # dry days left out after a wet one
SHORTEST = 7        # days of a spell
SEASON = ((7, 1), (10, 31))
WARM_UP = (6, 1)
FREE_SEASON = ((4, 1), (10, 31))
GRIDMET = ("http://thredds.northwestknowledge.net:8080/thredds/ncss/grid/"
           "agg_met_{0}_1979_CurrentYear_CONUS.nc?var={1}&latitude={2:.4f}&longitude={3:.4f}"
           "&time_start={4}T00:00:00Z&time_end={5}T00:00:00Z&accept=csv")
VARIABLES = {"pr": ("precipitation_amount", 0.1),
             "pet": ("daily_mean_reference_evapotranspiration_grass", 0.1)}
USGS = ("https://waterservices.usgs.gov/nwis/dv/?format=rdb&sites={0}&parameterCd=00060"
        "&statCd=00003&startDT={1}&endDT={2}")


def fail(msg):
    print(f"{PROG}: FAIL: {msg}")
    sys.exit(1)


def fetch(url, path):
    """The file of `url` at `path`, whole or not at all."""
    if path.is_file():
        return
    with urllib.request.urlopen(url, timeout=600) as r:
        body = r.read()
    part = path.with_name(path.name + ".part")
    part.write_bytes(body)
    part.rename(path)


def read_flow(path, site, days):
    """Daily mean flow of a USGS rdb file on `days`, m3/s: nan where there is
    no value or the value is not a measured one (estimated, ice, ...)."""
    q = np.full(len(days), math.nan)
    first = days[0]
    column = end = None
    for n, line in enumerate(path.read_text().splitlines(), start=1):
        w = line.split("\t")
        if line.startswith("#") or not line.strip():
            continue
        if w[0] == "agency_cd":
            names = [c for c in w if c.endswith("_00060_00003")]
            if len(names) != 1:
                raise PrepError(f"{path}: {len(names)} columns of daily mean discharge, not 1")
            column = w.index(names[0])
            continue
        if w[0] != "USGS":
            continue
        if column is None or w[1] != site:
            raise PrepError(f"{path}: line {n} is not of gauge {site}")
        try:
            end = dt.date.fromisoformat(w[2])
            i = (end - first).days
            if 0 <= i < len(days) and w[column + 1] in ("A", "P"):
                q[i] = float(w[column]) * CFS
        except (ValueError, IndexError):
            raise PrepError(f"{path}: line {n} is not a day, a flow and its code") from None
    if end is None:
        raise PrepError(f"{path}: no daily values")
    if end < days[-1]:
        raise PrepError(f"{path}: ends on {end}, before {days[-1]}: a download that stopped, or "
                        "--last-year is after the record")
    return q


def point_file(data, variable, site, span, point):
    return data / f"{variable}_{site}_{span}_{point[0]:.4f}_{point[1]:.4f}.csv"


def read_points(path):
    """[(lat, lon)] of the list a whole download leaves."""
    if not path.is_file():
        raise PrepError(f"{path} is missing: run with --download")
    points = [tuple(map(float, line.split())) for line in path.read_text().splitlines()]
    if not points:
        raise PrepError(f"{path}: no point")
    return points


def read_gridmet(paths, days, factor):
    """The mean of the points of `paths` on `days`, mm a day."""
    out = np.zeros(len(days))
    for path in paths:
        if not path.is_file():
            raise PrepError(f"{path} is missing: run with --download")
        rows = [line.split(",") for line in path.read_text().splitlines()[1:] if line.strip()]
        if [r[0][:10] for r in rows] != [d.isoformat() for d in days]:
            raise PrepError(f"{path}: its days are not {days[0]} to {days[-1]}")
        v = np.array([float(r[3]) for r in rows]) * factor
        if not (np.isfinite(v).all() and v.min() >= 0.0 and v.max() < 1000.0):
            raise PrepError(f"{path}: a value is not from 0 to 1000 mm")
        out += v / len(paths)
    return out


def spells(days, q, rain, years):
    """[(first, last)] indices of the dry spells of the season of `years`."""
    out, start, dry = [], None, 0
    for i, day in enumerate(days):
        inside = day.year in years and SEASON[0] <= (day.month, day.day) <= SEASON[1]
        dry = dry + 1 if rain[i] <= WET_MM else 0
        good = inside and dry > SKIP and q[i] > 0.0
        if good and start is None:
            start = i
        if start is not None and not (good and i + 1 < len(days)):
            end = i if good else i - 1
            if end - start + 1 >= SHORTEST:
                out.append((start, end))
            start = None
    return out


def decay_rate(q):
    """1/day: minus the least-squares slope of ln q, one value a day."""
    return float(-np.polyfit(np.arange(q.size), np.log(q), 1)[0])


def return_time(rates):
    """h: 1 over the median rate; infinite where the median does not fall."""
    m = float(np.median(rates)) if len(rates) else 0.0
    return 24.0 / m if m > 0.0 else math.inf


def resampled(rates, years, n=2000):
    """The 5 and 95 % points of the return time over years drawn again."""
    rng = np.random.default_rng(0)
    each = {y: [r for r, v in zip(rates, years) if v == y] for y in set(years)}
    names = sorted(each)
    k = [return_time([r for y in rng.choice(names, len(names)) for r in each[y]])
         for _ in range(n)]
    k.sort()                # no mean of two draws: a draw can be infinite
    return k[int(0.05 * (n - 1))], k[math.ceil(0.95 * (n - 1))]


def columns(capacity, percolation, k):
    """The parameters of one column per capacity (mm) with no deep loss: what
    leaves the lower store is scaled by 1 - d afterwards."""
    return soilstart.parameters(capacity, percolation, k, 0.0, 1.0, None, True)


def season_flow(rain, evaporation, before, capacity, weight, percolation, k, steps=24):
    """(runoff, outflow) of the columns, mm a day, for each day after the first
    `before`. The layer starts empty; the lower store starts empty after
    `before` days, so its outflow is that of the season's own recharge."""
    store = soilstart.Stores(columns(capacity, percolation, k), 0.0, 0.0)
    out = np.zeros((2, len(rain) - before))
    last = np.zeros(2)
    for i, (r, e) in enumerate(zip(rain, evaporation)):
        if i == before:
            store.g = np.zeros_like(store.g)
        for _ in range(steps):
            store.step(r * 1.0e-3 / DAY, DAY / steps, e / 24.0)
        now = np.array([(store.runoff * weight).sum(), (store.left * weight).sum()]) * 1.0e3
        if i >= before:
            out[:, i - before] = now - last
        last = now
    return out


def base_flow(first, k, n):
    """Mean flow of each of n days of a store nothing fills, whose flow has the
    mean `first` over the first day."""
    return first * np.exp(-24.0 * np.arange(n) / k)


def closing_fraction(gauge, base, runoff, outflow):
    """d of sum(base + runoff + (1 - d) outflow) = sum(gauge), of any value."""
    if not outflow > 0.0:
        raise PrepError("the lower store passes no water: no deep fraction")
    return 1.0 - (gauge - base - runoff) / outflow


def deep_fraction(gauge, base, runoff, outflow):
    """closing_fraction, not below 0; 1 or more stops."""
    d = closing_fraction(gauge, base, runoff, outflow)
    if not d < 1.0:
        raise PrepError("the gauge has less water than the flow of 1 July and the runoff "
                        "alone: no deep fraction below 1")
    return max(d, 0.0)


def main(argv=None):
    p = argparse.ArgumentParser(prog=PROG, description="Return time and deep fraction from "
                                                       "dry-weather flow.")
    p.add_argument("--case", required=True, type=Path, help="a case of prepare_bear_creek.py "
                                                            "--soil-water")
    p.add_argument("--data", required=True, type=Path, help="the folder of the downloads")
    p.add_argument("--download", action="store_true", help="fetch what is not in --data")
    p.add_argument("--first-year", type=int, default=1987, help="from 1979; default 1987")
    p.add_argument("--last-year", type=int, default=2022, help="a whole year; default 2022")
    p.add_argument("--leave-out", type=int, nargs="*", default=[], metavar="Y",
                   help="years that give no value to the fit")
    p.add_argument("--percolation", type=float, help="mm/h; default that of the case")
    p.add_argument("--free-run", action="store_true",
                   help="also the deep fraction of stores never set from the gauge")
    p.add_argument("--table", type=Path, help="also write the output to this file")
    a = p.parse_args(argv)
    scores.PROG = PROG
    if not 1979 <= a.first_year <= a.last_year:
        fail(f"--first-year {a.first_year} --last-year {a.last_year}: from 1979 (gridMET), "
             "rising")
    if a.percolation is not None and not (math.isfinite(a.percolation) and a.percolation > 0.0):
        fail(f"--percolation {a.percolation}: must be finite and above 0")
    for y in a.leave_out:
        if not a.first_year <= y <= a.last_year:
            fail(f"--leave-out {y}: not from {a.first_year} to {a.last_year}")
    years = [y for y in range(a.first_year, a.last_year + 1) if y not in a.leave_out]
    if not years:
        fail("--leave-out leaves no year")
    if a.free_run:
        for odd in (0, 1):
            if sum(y % 2 == odd for y in years if y > a.first_year) < 2:
                fail(f"--free-run: fewer than 2 {'odd' if odd else 'even'} years after the "
                     f"warm-up year {a.first_year}")
    try:
        if a.table and not a.table.absolute().parent.is_dir():
            fail(f"--table {a.table}: no such folder")
        lines = fit(a, years)
        if a.table:
            a.table.write_text("\n".join(lines) + "\n")
    except (PrepError, OSError, http.client.HTTPException) as e:
        fail(str(e) or type(e).__name__)
    print("\n".join(lines))


def basin_points(case, kv, inside):
    """[(lat, lon)] of the gridMET points inside the basin."""
    from pyproj import Transformer
    cell, x0, y0 = (float(kv[n]) for n in ("cell", "x0", "y0"))
    ny, nx = inside.shape
    to = Transformer.from_crs("EPSG:4326", kv["crs"], always_xy=True)
    lat = 49.4 - np.arange(585) / 24.0
    lon = -124.76667 + np.arange(1386) / 24.0
    x, y = to.transform(*np.meshgrid(lon, lat))
    i, j = np.floor((x - x0) / cell), np.floor((y - y0) / cell)
    held = (i >= 0) & (i < nx) & (j >= 0) & (j < ny)
    out = [(lat[r], lon[c]) for r, c in np.argwhere(held)
           if inside[ny - 1 - int(j[r, c]), int(i[r, c])]]
    if not out:
        raise PrepError(f"{case}: no gridMET point inside the basin")
    return out


def balance(days, q, met, years, capacity, weight, percolation, k, mm):
    """([(year, gauge, first flow, runoff, outflow, rain)], [year left out]) of
    the seasons, m3/s a day (rain: mm of the season); `mm` is 1 mm a day in m3/s."""
    each, no_flow = [], []
    for y in years:
        i, j, e = ((dt.date(y, *d) - days[0]).days for d in (WARM_UP, *SEASON))
        seen = q[j:e + 1]
        ok = np.isfinite(seen)
        if not (ok[0] and ok.mean() >= 0.95):
            no_flow.append(y)
            continue
        run = season_flow(met["pr"][i:e + 1], met["pet"][i:e + 1], j - i, capacity, weight,
                          percolation, k) * mm
        each.append((y, seen[ok], base_flow(seen[0], k, seen.size)[ok], run[0][ok], run[1][ok],
                     met["pr"][j:e + 1].sum()))
    if not each:
        raise PrepError("no year has a season of measured flow")
    return each, no_flow


def totals(each):
    return [sum(z[n].sum() for z in each) for n in (1, 2, 3, 4)]


def efficiency(model, gauge):
    spread = float(((gauge - gauge.mean()) ** 2).sum())
    return 1.0 - float(((model - gauge) ** 2).sum()) / spread if spread > 0.0 else math.nan


def ratio(model, gauge):
    """model / gauge; infinite for a gauge with no water."""
    return float(model / gauge) if gauge > 0.0 else math.inf


def log_error(model, gauge):
    """|ln(model / gauge)|; infinite where either has no water."""
    return abs(math.log(model / gauge)) if model > 0.0 and gauge > 0.0 else math.inf


def free_run(days, q, met, years, left_out, capacity, weight, percolation, k, mm):
    """The lines of --free-run: the stores stepped through all of `days`."""
    runoff, outflow = season_flow(met["pr"], met["pet"], 0, capacity, weight, percolation, k) * mm
    year = np.array([d.year for d in days])
    season = np.array([FREE_SEASON[0] <= (d.month, d.day) <= FREE_SEASON[1] for d in days])
    first = days[0].year
    used, lines = {}, []
    for y in sorted({*years, *left_out} - {first}):
        z = season & (year == y)
        seen = z & np.isfinite(q)
        if seen.sum() < 0.5 * z.sum():
            lines.append(f"free_run year {y} left out: less than half of its season has a measured "
                         "flow")
        else:
            used[y] = seen

    def pick(names):
        return np.logical_or.reduce([used[y] for y in names])

    def fraction(z):
        return closing_fraction(q[z].sum(), 0.0, runoff[z].sum(), outflow[z].sum())

    fitted = [y for y in years if y in used]
    halves = [[y for y in fitted if y % 2 == odd] for odd in (0, 1)]
    if min(map(len, halves)) < 2:
        raise PrepError("fewer than 2 even or 2 odd years of measured flow")
    d = fraction(pick(fitted))
    if not d < 1.0:
        raise PrepError("the gauge has less water than the runoff alone: no deep fraction below 1")
    d = max(d, 0.0)
    parts = [fraction(pick(h)) for h in halves]
    lines.append(f"free_run_deep_fraction {d:.4f} years {len(fitted)} warm_up_year {first} "
                 f"even_years {parts[0]:.4f} odd_years {parts[1]:.4f}")
    for name, other, fit_on, f in (("even", halves[0], halves[1], parts[1]),
                                   ("odd", halves[1], halves[0], parts[0])):
        z, mean = pick(other), q[pick(fit_on)].mean()
        for what, model in (("free_run", runoff + (1.0 - f) * outflow),
                            ("constant_flow", np.full(q.size, mean))):
            error = np.mean([log_error(model[used[y]].sum(), q[used[y]].sum()) for y in other])
            lines.append(f"{what} {name}_years_from_the_others yearly_error {error:.3f} daily_NSE "
                         f"{efficiency(model[z], q[z]):.3f}")
    lines.append("free_run_year use gauge_mm runoff_mm recharge_mm(1-d) ratio daily_NSE")
    for y, z in used.items():
        model = runoff[z] + (1.0 - d) * outflow[z]
        lines.append(f"{y} {'left_out' if y in left_out else 'fit'} {q[z].sum() / mm:.1f} "
                     f"{runoff[z].sum() / mm:.1f} {(1.0 - d) * outflow[z].sum() / mm:.1f} "
                     f"{ratio(model.sum(), q[z].sum()):.2f} {efficiency(model, q[z]):.2f}")
    return lines


def fit(a, years):
    kv = scores.read_kv(a.case / "case.txt")
    for name in ("gauge", "basin_area_km2", "soil_water"):
        if name not in kv:
            raise PrepError(f"{a.case / 'case.txt'} has no line {name}: not a case of --soil-water")
    if kv.get("stream_slopes", "").endswith(" sealed"):
        raise PrepError(f"{a.case} was prepared with --seal-streams: its stream cells would shed "
                        "all their rain. Give a case without it")
    percolation = a.percolation
    if percolation is None:
        words = kv["soil_water"].split()
        percolation = float(words[words.index("percolation_mm_h") + 1])
    site = kv["gauge"].split()[0].split("-")[-1]
    area = float(kv["basin_area_km2"])
    grid = np.loadtxt(a.case / "capacity.asc", skiprows=5)
    soil = np.loadtxt(a.case / "soil_capacity.asc", skiprows=5)
    inside = grid == 0.0            # the canopy keeps the rain off the rest
    if soil.shape != inside.shape or not inside.any():
        raise PrepError(f"{a.case}: capacity.asc and soil_capacity.asc do not match")
    capacity, count = np.unique(soil[inside], return_counts=True)
    weight = count / count.sum()

    first, last = dt.date(a.first_year, 1, 1), dt.date(a.last_year, 12, 31)
    days = [first + dt.timedelta(n) for n in range((last - first).days + 1)]
    span = f"{first.year}_{last.year}"
    flow = a.data / f"daily_{site}_{span}.rdb"
    listed = a.data / f"gridmet_points_{site}_{span}.txt"
    if a.download:
        a.data.mkdir(parents=True, exist_ok=True)
        fetch(USGS.format(site, first, last), flow)
        points = basin_points(a.case, kv, inside)
        jobs = [(GRIDMET.format(v, VARIABLES[v][0], *point, first, last),
                 point_file(a.data, v, site, span, point)) for point in points for v in VARIABLES]
        with ThreadPoolExecutor(4) as pool:
            list(pool.map(lambda j: fetch(*j), jobs))
        listed.write_text("".join(f"{la:.4f} {lo:.4f}\n" for la, lo in points))
    points = read_points(listed)
    q = read_flow(flow, site, days)
    met = {v: read_gridmet([point_file(a.data, v, site, span, point) for point in points], days,
                           factor) for v, (_, factor) in VARIABLES.items()}

    # The return time.
    found = spells(days, q, met["pr"], years)
    if len(found) < 5:
        raise PrepError(f"{len(found)} dry spells: fewer than 5")
    rates = np.array([decay_rate(q[i:j + 1]) for i, j in found])
    of = [days[i].year for i, _ in found]
    k = return_time(rates)
    if not math.isfinite(k):
        raise PrepError("the flow does not fall in the median dry spell: no return time")
    start = np.array([q[i] for i, _ in found])
    late = np.array([days[i].month >= 9 for i, _ in found])
    high = start > np.median(start)
    quart = np.percentile(rates, [75.0, 25.0])
    lo, hi = resampled(rates, of)
    lines = [f"gauge {site} area_km2 {area} years {len(years)} from {first.year} to {last.year}, "
             f"left out {' '.join(map(str, a.leave_out)) or 'none'}",
             f"gridmet_points {len(points)} percolation_mm_h {percolation}",
             f"dry_spells {len(found)} days {sum(j - i + 1 for i, j in found)} in {len(set(of))} "
             f"years, not_falling {int((rates <= 0.0).sum())}",
             f"return_time_h {k:.0f} resampled_5_95 {lo:.0f} {hi:.0f} spell_quartiles "
             + " ".join(f"{24.0 / r:.0f}" if r > 0.0 else "inf" for r in quart),
             f"return_time_h high_flow {return_time(rates[high]):.0f} low_flow "
             f"{return_time(rates[~high]):.0f} split_at_m3_s {np.median(start):.3f}",
             f"return_time_h july_august {return_time(rates[~late]):.0f} september_october "
             f"{return_time(rates[late]):.0f}"]

    # The deep fraction.
    mm = 1.0e3 * area / DAY         # m3/s of 1 mm a day
    each, no_flow = balance(days, q, met, years, capacity, weight, percolation, k, mm)
    lines += [f"year {y} left out of the balance: the flow of 1 July or more than 5 % of the days "
              "has no measured value" for y in no_flow]
    total = totals(each)
    d = deep_fraction(*total)
    lines.append(f"deep_fraction {d:.4f} years {len(each)} water_of_d0_over_gauge "
                 f"{sum(total[1:]) / total[0]:.3f} with_d "
                 f"{(total[1] + total[2] + (1.0 - d) * total[3]) / total[0]:.3f}")
    ends = [closing_fraction(*totals(balance(days, q, met, years, capacity, weight, percolation,
                                             end, mm)[0])) if math.isfinite(end) else math.nan
            for end in (lo, hi)]
    lines.append(f"deep_fraction_at_return_time {lo:.0f} {ends[0]:.4f} {hi:.0f} {ends[1]:.4f}")
    lines.append("year rain_mm gauge_mm first_flow_mm runoff_mm recharge_mm(1-d) ratio daily_NSE")
    for y, seen, base, runoff, outflow, rain in each:
        r = base + runoff + (1.0 - d) * outflow
        nse = efficiency(r, seen)
        lines.append(f"{y} {rain:.1f} {seen.sum() / mm:.1f} {base.sum() / mm:.1f} "
                     f"{runoff.sum() / mm:.1f} {(1.0 - d) * outflow.sum() / mm:.1f} "
                     f"{r.sum() / seen.sum():.2f} {nse:.2f}")
    if a.free_run:
        try:
            lines += free_run(days, q, met, years, a.leave_out, capacity, weight, percolation, k,
                              mm)
        except PrepError as e:      # the fit above stands
            lines.append(f"free_run_deep_fraction none: {e}")
    return lines


if __name__ == "__main__":
    main()
