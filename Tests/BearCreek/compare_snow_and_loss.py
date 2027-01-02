#!/usr/bin/env python3
"""A snow store and two other laws for the deep loss, tried on a long record of
daily flow (README.md). FLUME has none of them: this script is the trial.

    compare_snow_and_loss.py --case DIR --data DIR [--download]
                       [--first-year Y] [--last-year Y] [--leave-out Y ...]
                       [--melt-factor M [--snow-temperature T]
                       [--evaporation-under-snow]] [--return-time H] [--percolation P]
                       [--also LAW VALUE] [--window DAY N] [--table FILE]
    compare_snow_and_loss.py --stations --case DIR --data DIR [--download]
                       [--melt-factor M] [--snow-temperature T] [--table FILE]

The stores are those of fit_dry_weather.py --free-run: stepped through the whole
record (tools/flume_prep/soilstart.py), never set from the gauge, the first year
only to warm them up. Here each cell takes the weather of the nearest gridMET
point inside the basin, not the mean of the points.

Loss. Three laws, each with one number for the basin and the whole record:
  share   the part d of what leaves the lower store is lost (FLUME's law)
  amount  the first L mm of each day's outflow of a cell are lost
  leak    the lower store loses L mm a day while it holds water:
          dG/dt = recharge - G / k - L
The number is the one with which the water of 1 April to 31 October of all years
is the gauge's; 0 where even no loss gives less. It is found for the even and for
the odd years, and each half is scored with the value of the other. Years of
--leave-out give no value and are scored with that of all the others. A change of
the yearly error is from the share with the same snow, and with snow also from
the share without it, which is what FLUME has.

Snow, with --melt-factor M (mm/C/day): on a day with a mean temperature at or
below --snow-temperature the precipitation is snow, else rain. The snow melts by M
for each degree above 0 C (NEH 630, Eq. 11-5). No soil water evaporates on a day that
ends with snow on the ground; with --evaporation-under-snow it goes on as without
snow. The temperature of a cell is that of its
point, moved to the mean height of its band of 200 m with one lapse rate for each
month, from the points themselves.

--stations holds the snow store against the daily snow water of three SNOTEL
stations instead. Without --melt-factor it also fits M there, from 1.6 to 6.0.

--download fetches what is not in --data: gridMET's yearly files (one for each
variable and year, of which only the points are kept), the heights of its cells
(USGS 3DEP), the daily flow (USGS) and the snow water (NRCS). Needs numpy; with
--download also pyproj, netCDF4 and rasterio, and pyproj always for the case.
"""
import argparse
import datetime as dt
import http.client
import importlib.util
import json
import math
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "tools")]
import fit_dry_weather as dry  # noqa: E402
from flume_prep import basin_scores as scores  # noqa: E402
from flume_prep import soilstart  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402

PROG = "compare_snow_and_loss.py"
LAWS = ("share", "amount", "leak")
BAND_M = 200.0
GONE_MM = 2.54              # a tenth of an inch, the step of a snow pillow
MELT = (1.6, 6.0)           # mm/C/day, the range of NEH 630 chapter 11
MOST_MM = 50.0              # upper end of the search for a loss, mm a day
GRIDMET = "https://www.northwestknowledge.net/metdata/data/{0}_{1}.nc"
DEM = ("https://elevation.nationalmap.gov/arcgis/rest/services/3DEPElevation/ImageServer/"
       "exportImage?bbox={0},{1},{2},{3}&bboxSR=4326&imageSR=4326&size={4},{5}&format=tiff"
       "&pixelType=F32&interpolation=RSP_BilinearInterpolation&f=image")
SNOTEL = ("https://wcc.sc.egov.usda.gov/awdbRestApi/services/v1/data?stationTriplets={0}:CO:SNTL"
          "&elements=WTEQ&duration=DAILY&beginDate={1}&endDate={2}")
# number, name, latitude, longitude, height (m), water years left out
STATIONS = (("936", "Echo_Lake", 39.65539, -105.59358, 3249.0, ()),
            # its own temperature fails in 2008 and 2009 (README.md)
            ("935", "Jackwhacker_Gulch", 39.57096, -105.80355, 3362.0, (2008, 2009)),
            ("937", "Michigan_Creek", 39.43579, -105.91072, 3261.0, ()))
SNOW_FROM, SNOW_TO = dt.date(1998, 10, 1), dt.date(2022, 9, 30)


def days_of(first, last):
    """All days of the years `first` to `last`."""
    a = dt.date(first, 1, 1)
    return [a + dt.timedelta(n) for n in range((dt.date(last + 1, 1, 1) - a).days)]


# ---- files ----------------------------------------------------------------

def nearest_cell(lat, lon):
    """(row, column) of the gridMET cell of a point."""
    return round((49.4 - lat) * 24), round((lon + 124.76667) * 24)


def take_points(path, variable, points, n_days):
    """days x points of one yearly file of gridMET, in the unit of the file."""
    import netCDF4
    with netCDF4.Dataset(path) as d:
        names = [v for v in d.variables if d[v].ndim == 3]
        if len(names) != 1 or d[names[0]].shape[0] != n_days:
            raise PrepError(f"{path.name}: not one variable over {n_days} days")
        lat, lon = np.asarray(d["lat"][:]), np.asarray(d["lon"][:])
        at = [(int(abs(lat - la).argmin()), int(abs(lon - lo).argmin())) for la, lo in points]
        for (i, j), (la, lo) in zip(at, points):
            if max(abs(lat[i] - la), abs(lon[j] - lo)) > 0.5 / 24.0 + 1.0e-3:
                raise PrepError(f"{path.name}: no cell at {la} {lo}")
        (i0, j0), (i1, j1) = np.min(at, 0), np.max(at, 0) + 1
        block = np.ma.filled(d[names[0]][:, i0:i1, j0:j1].astype(float), np.nan)
    out = np.stack([block[:, i - i0, j - j0] for i, j in at], 1)
    if not np.isfinite(out).all():
        raise PrepError(f"{path.name}: no value on a day at one of the points")
    return out


def cell_heights(points, folder):
    """Mean height (m) of the gridMET cells of `points`, from 3DEP."""
    import rasterio
    at = [nearest_cell(*p) for p in points]
    (i0, j0), (i1, j1) = np.min(at, 0), np.max(at, 0) + 1
    n = 60
    tif = folder / "dem.tif"
    fetch(DEM.format(-124.76667 + (j0 - 0.5) / 24, 49.4 - (i1 - 0.5) / 24,
                         -124.76667 + (j1 - 0.5) / 24, 49.4 - (i0 - 0.5) / 24,
                         (j1 - j0) * n, (i1 - i0) * n), tif)
    with rasterio.open(tif) as r:
        z = r.read(1)
    if z.shape != ((i1 - i0) * n, (j1 - j0) * n) or not (np.isfinite(z).all() and z.min() > -500):
        raise PrepError("3DEP did not give a height for every cell")
    return [float(z[(i - i0) * n:(i - i0 + 1) * n, (j - j0) * n:(j - j0 + 1) * n].mean())
            for i, j in at]


def fetch(url, path):
    """dry.fetch, with the file named where it fails."""
    try:
        dry.fetch(url, path)
    except (OSError, http.client.HTTPException) as e:
        raise PrepError(f"{url.split('?')[0]} for {path.name}: {e or type(e).__name__}") from None


def points_file(data, tag):
    return data / f"snow_points_{tag}.txt"


def weather_file(data, tag, variable, year):
    return data / f"gridmet_{tag}_{variable}_{year}.npy"


def download_weather(data, tag, points, variables, years):
    """The yearly files cut to the points, and then the list of the points."""
    for module in ("netCDF4", "rasterio"):
        if importlib.util.find_spec(module) is None:
            raise PrepError(f"--download needs {module}")
    data.mkdir(parents=True, exist_ok=True)
    listed = points_file(data, tag)
    if listed.is_file() and [p[:2] for p in read_points(listed)] != rounded(points):
        raise PrepError(f"{listed}: of other points. Give another --data")
    with tempfile.TemporaryDirectory(dir=data) as tmp:
        tmp = Path(tmp)
        if not listed.is_file():
            # files of a download that stopped may be of other points
            for old in data.glob(f"gridmet_{tag}_*.npy"):
                raise PrepError(f"{old} is there without {listed.name}. Give another --data")
            z = cell_heights(points, tmp)
            listed.write_text("".join(f"{la:.4f} {lo:.4f} {h:.1f}\n"
                                      for (la, lo), h in zip(points, z)))

        def get(job):
            variable, year = job
            out = weather_file(data, tag, variable, year)
            if not out.is_file():
                nc = tmp / f"{variable}_{year}.nc"
                fetch(GRIDMET.format(variable, year), nc)
                return nc, out, variable, year
            return None

        with ThreadPoolExecutor(4) as pool:
            for y in years:         # the whole files of one year at a time on the disk
                for job in pool.map(get, [(v, y) for v in variables]):
                    if job:         # netCDF4 is used in this thread only
                        nc, out, variable, year = job
                        values = take_points(nc, variable, points, len(days_of(year, year)))
                        nc.unlink()
                        part = out.with_suffix(".part.npy")
                        np.save(part, values)
                        part.rename(out)


def rounded(points):
    return [(round(la, 4), round(lo, 4)) for la, lo in points]


def read_points(path):
    """[(lat, lon, height)]"""
    if not path.is_file():
        raise PrepError(f"{path} is missing: run with --download")
    out = [tuple(map(float, line.split())) for line in path.read_text().splitlines()]
    if not out or any(len(p) != 3 for p in out):
        raise PrepError(f"{path}: not a latitude, a longitude and a height on each line")
    return out


def read_weather(data, tag, variable, first, last, n_points):
    """days x points: mm a day, or C for the two temperatures."""
    parts = []
    for year in range(first, last + 1):
        path = weather_file(data, tag, variable, year)
        if not path.is_file():
            raise PrepError(f"{path} is missing: run with --download")
        try:
            a = np.load(path)
        except (ValueError, EOFError) as e:
            raise PrepError(f"{path}: cannot be read ({e}). Delete it and run with "
                            "--download") from None
        if a.shape != (len(days_of(year, year)), n_points):
            raise PrepError(f"{path}: {a.shape[0]} days of {a.shape[1:]} points, not "
                            f"{len(days_of(year, year))} of {n_points}")
        parts.append(a)
    v = np.concatenate(parts)
    warm = variable in ("tmmn", "tmmx")
    if warm:
        v = v - 273.15
    low, high = (-80.0, 60.0) if warm else (0.0, 1000.0)
    if not (np.isfinite(v).all() and v.min() >= low and v.max() < high):
        raise PrepError(f"{weather_file(data, tag, variable, first)} and later: a value is not "
                        f"from {low} to {high}")
    return v


def mean_temperature(data, tag, first, last, n_points):
    return 0.5 * (read_weather(data, tag, "tmmn", first, last, n_points)
                  + read_weather(data, tag, "tmmx", first, last, n_points))


def read_snow_water(path, days):
    """Snow water (mm) of a station on `days`; nan where there is no value."""
    if not path.is_file():
        raise PrepError(f"{path} is missing: run with --download")
    try:
        found = [e for e in json.loads(path.read_text())[0]["data"]
                 if e["stationElement"]["elementCode"] == "WTEQ"]
        if len(found) != 1 or found[0]["stationElement"]["storedUnitCode"] != "in":
            raise PrepError(f"{path}: not one record of snow water in inches")
        out = np.full(len(days), math.nan)
        for v in found[0]["values"]:
            i = (dt.date.fromisoformat(v["date"][:10]) - days[0]).days
            if 0 <= i < len(days) and v.get("value") is not None:
                out[i] = float(v["value"]) * 25.4
    except (KeyError, IndexError, ValueError, TypeError) as e:
        raise PrepError(f"{path}: not an answer of the NRCS report service: {e!r}") from None
    return out


# ---- snow -----------------------------------------------------------------

def lapse_rates(months, temperature, heights):
    """C per m for each month, 1 to 12: the slope of the points' mean temperature
    over their height."""
    heights = np.asarray(heights)
    if heights.size < 2 or np.ptp(heights) < 100.0:
        raise PrepError("the gridMET points span less than 100 m of height: no lapse rate")
    return np.array([np.polyfit(heights, temperature[months == m].mean(0), 1)[0]
                     for m in range(1, 13)])


def snow_store(precipitation, temperature, snow_temperature, melt_factor):
    """(snow water at the end of each day, rain plus melt of the day), mm; days
    first. Snow that falls melts from the same day on."""
    water = np.zeros(np.shape(precipitation))
    passed = np.zeros_like(water)
    w = np.zeros(water.shape[1:])
    for n, (p, t) in enumerate(zip(precipitation, temperature)):
        cold = t <= snow_temperature
        w = w + np.where(cold, p, 0.0)
        melt = np.minimum(melt_factor * np.maximum(t, 0.0), w)
        w = w - melt
        water[n] = w
        passed[n] = np.where(cold, 0.0, p) + melt
    return water, passed


def snow_gone(water):
    """Days from the peak until less than GONE_MM is left, on top of the day of
    the peak; the length of the record where it does not go."""
    top = int(water.argmax())
    after = np.flatnonzero(water[top:] < GONE_MM)
    return top + int(after[0]) if after.size else water.size


def snow_scores(model, seen, water_year, in_season, years):
    """(NSE of October to June, mean peak over the measured, median size and
    median of the error of the day the snow is gone)"""
    z = np.isin(water_year, years) & in_season & np.isfinite(seen)
    peaks, gone = [], []
    for y in years:
        k = (water_year == y) & np.isfinite(seen)
        peaks.append((model[k].max(), seen[k].max()))
        gone.append(snow_gone(model[k]) - snow_gone(seen[k]))
    a, b = np.mean(peaks, 0)
    return (dry.efficiency(model[z], seen[z]), a / b, float(np.median(np.abs(gone))),
            float(np.median(gone)))


def stations(a):
    """The lines of --stations."""
    days = days_of(SNOW_FROM.year, SNOW_TO.year)
    keep = np.array([SNOW_FROM <= d <= SNOW_TO for d in days])
    months = np.array([d.month for d in days])
    water_year = np.array([d.year + (d.month >= 10) for d in days])[keep]
    in_season = ((months >= 10) | (months <= 6))[keep]
    span = (days[0].year, days[-1].year)
    files = [a.data / f"snotel_{s[0]}.json" for s in STATIONS]
    _, points, site, _ = read_case(a.case)
    if a.download:
        years = range(span[0], span[1] + 1)
        download_weather(a.data, site, points, ("tmmn", "tmmx"), years)
        download_weather(a.data, "snotel", [s[2:4] for s in STATIONS], ("pr", "tmmn", "tmmx"),
                         years)
        for s, path in zip(STATIONS, files):
            fetch(SNOTEL.format(s[0], SNOW_FROM, SNOW_TO), path)
    basin = same_points(a.data, site, points)
    lapse = lapse_rates(months, mean_temperature(a.data, site, *span, len(basin)),
                        [p[2] for p in basin])
    at = same_points(a.data, "snotel", [s[2:4] for s in STATIONS])
    rain = read_weather(a.data, "snotel", "pr", *span, len(at))[keep]
    warm = mean_temperature(a.data, "snotel", *span, len(at))
    lines = ["lapse_rate_C_per_km " + " ".join(f"{1000.0 * v:.1f}" for v in lapse),
             f"snow_temperature_C {a.snow_temperature}",
             "station years melt_factor NSE peak_ratio days_off median_days"]
    for c, ((number, name, _, _, height, out), path) in enumerate(zip(STATIONS, files)):
        seen = read_snow_water(path, [d for d, k in zip(days, keep) if k])
        t = (warm[:, c] + lapse[months - 1] * (height - at[c][2]))[keep]
        years = [y for y in range(SNOW_FROM.year + 1, SNOW_TO.year + 1) if y not in out]
        for y in years:
            z = (water_year == y) & in_season
            if np.isfinite(seen[z]).mean() < 0.95:
                raise PrepError(f"{path}: water year {y} has less than 95 % of its snow water")
        halves = [[y for y in years if y % 2 == odd] for odd in (0, 1)]

        def row(what, factor, model, chosen):
            n, p, size, off = snow_scores(model, seen, water_year, in_season, chosen)
            lines.append(f"{number}_{name} {what} {factor:.2f} {n:.2f} {p:.2f} {size:.1f} "
                         f"{off:+.1f}")

        def water(factor):
            return snow_store(rain[:, c], t, a.snow_temperature, factor)[0]

        if a.melt_factor is not None:
            for what, h in zip(("even", "odd"), halves):
                row(what, a.melt_factor, water(a.melt_factor), h)
            continue
        grid = np.arange(MELT[0], MELT[1] + 0.05, 0.1)
        runs = [water(m) for m in grid]
        best = []
        for h in halves:
            z = np.isin(water_year, h) & in_season & np.isfinite(seen)
            best.append(int(np.argmin([((r - seen)[z] ** 2).sum() for r in runs])))
        row("even_from_odd", grid[best[1]], runs[best[1]], halves[0])
        row("odd_from_even", grid[best[0]], runs[best[0]], halves[1])
    return lines


# ---- loss -----------------------------------------------------------------

def step_stores(inflow, evaporation, capacity, weight, percolation, k, steps=24):
    """(runoff of the basin, outflow of the lower store and recharge of each
    column), mm a day. Both stores start empty."""
    store = soilstart.Stores(dry.columns(capacity, percolation, k), 0.0, 0.0)
    runoff = np.zeros(len(inflow))
    left, held = np.zeros_like(inflow), np.zeros_like(inflow)
    for n, (p, e) in enumerate(zip(inflow, evaporation)):
        for _ in range(steps):
            store.step(p * 1.0e-3 / dry.DAY, dry.DAY / steps, e / 24.0)
        runoff[n] = (store.runoff * weight).sum() * 1.0e3
        left[n], held[n] = store.left * 1.0e3, store.g * 1.0e3
    out = np.diff(left, axis=0, prepend=0.0)
    return np.diff(runoff, prepend=0.0), out, np.diff(held, axis=0, prepend=0.0) + out


def leaking_store(recharge, loss, k):
    """Outflow (mm a day) of stores with dG/dt = recharge - G / k - loss, G not
    below 0: exact for a recharge that is constant over the day."""
    days = k / 24.0
    fade = math.exp(-1.0 / days)
    g = np.zeros(recharge.shape[1])
    out = np.zeros_like(recharge)
    for n, r in enumerate(recharge):
        net = r - loss
        end = (g - net * days) * fade + net * days
        dry_up = end <= 0.0
        # empty at t; what comes in after that is less than the loss
        t = days * np.log1p(g / np.maximum(-net * days, 1.0e-300))
        out[n] = np.maximum(np.where(dry_up, g + net * t, g + net - end), 0.0)
        g = np.where(dry_up, 0.0, end)
    return out


def creek(law, value, runoff, outflow, recharge, weight, k):
    """Flow of the basin, mm a day, with the loss of `law`."""
    if law == "share":
        return runoff + (1.0 - value) * (outflow @ weight)
    if law == "amount":
        return runoff + np.maximum(outflow - value, 0.0) @ weight
    return runoff + leaking_store(recharge, value, k) @ weight


def closing_value(flow, gauge, z, most):
    """The value, from 0 to `most`, with which sum(flow(value)) = sum(gauge) over
    the days z; 0 where even 0 gives less."""
    aim = gauge[z].sum()
    if flow(0.0)[z].sum() <= aim:
        return 0.0
    lo, hi = 0.0, most
    if flow(hi)[z].sum() > aim:
        raise PrepError("the gauge has less water than the runoff alone: no loss closes it")
    for _ in range(24):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if flow(mid)[z].sum() > aim else (lo, mid)
    return 0.5 * (lo + hi)


def resampled(change, n=5000):
    """5 and 95 % of the mean of `change` over years drawn again."""
    means = np.random.default_rng(1).choice(change, (n, len(change))).mean(1)
    return np.percentile(means, [5.0, 95.0])


def compare(days, gauge, fit, left_out, flows, also=(), window=None, present=None):
    """The lines of the three laws; `flows` is {law: flow(value)}, mm a day, and
    `present` with snow the flow(share) without it."""
    year = np.array([d.year for d in days])
    season = np.array([dry.FREE_SEASON[0] <= (d.month, d.day) <= dry.FREE_SEASON[1] for d in days])
    seen = season & np.isfinite(gauge)
    short = [y for y in (*fit, *left_out)
             if (seen & (year == y)).sum() < 0.5 * (season & (year == y)).sum()]
    lines = [f"year {y} left out: less than half of its season has a measured flow"
             for y in sorted(short)]
    fit = [y for y in fit if y not in short]
    left_out = [y for y in left_out if y not in short]
    halves = [[y for y in fit if y % 2 == odd] for odd in (0, 1)]
    if min(map(len, halves)) < 2:
        raise PrepError("fewer than 2 even or 2 odd years of measured flow")

    def pick(years):
        return seen & np.isin(year, years)

    def errors(model, years):
        return np.array([dry.log_error(model[pick([y])].sum(), gauge[pick([y])].sum())
                         for y in years])

    water = {y: gauge[pick([y])].sum() for y in fit}
    order = sorted(fit, key=water.get)
    third = len(order) // 3
    thirds = [order[:third], order[third:len(order) - third], order[len(order) - third:]]
    lines += [f"years {len(fit)} gauge_mm_a_season {np.mean(list(water.values())):.0f} from "
              f"{min(water.values()):.0f} to {max(water.values()):.0f} no_loss_over_gauge "
              f"{flows['share'](0.0)[pick(fit)].sum() / gauge[pick(fit)].sum():.2f}",
              "law value even odd all | yearly_error even odd all left_out | daily_NSE even odd | "
              "ratio driest middle wettest left_out | change_of_yearly_error 5_95"
              + (" | change_from_share_without_snow 5_95" if present else "")]
    first = None

    def ratios(model):
        return " ".join(f"{model[pick(t)].sum() / gauge[pick(t)].sum():.2f}" if t else "-"
                        for t in (*thirds, left_out))

    def in_window(model):
        if window is None:
            return ""
        i, n = (window[0] - days[0]).days, window[1]
        m, g = model[i:i + n], gauge[i:i + n]
        known = np.isfinite(g)
        return (f" | window_mm {m[known].sum():.0f} gauge {g[known].sum():.0f} measured_days "
                f"{known.sum()} of {n}")

    def crosswise(flow, v):
        """The error of each year of the two halves, with the value of the other."""
        return [errors(flow(v[1 - n]), halves[n]) for n in (0, 1)]

    def change(every, other):
        lo, hi = resampled(every - other)
        return f"{(every - other).mean():+.3f} {lo:+.3f} {hi:+.3f}"

    if present:
        v = [closing_value(present, gauge, pick(h), 1.0) for h in halves]
        base = np.concatenate(crosswise(present, v))

    for law, flow in flows.items():
        most = 1.0 if law == "share" else MOST_MM
        v = [closing_value(flow, gauge, pick(h), most) for h in (*halves, fit)]
        model = [flow(v[1]), flow(v[0]), flow(v[2])]
        e = crosswise(flow, v)
        nse = [dry.efficiency(model[n][pick(halves[n])], gauge[pick(halves[n])]) for n in (0, 1)]
        every = np.concatenate(e)
        apart = f"{errors(model[2], left_out).mean():.3f}" if left_out else "-"
        text = (f"{law} {v[0]:.3f} {v[1]:.3f} {v[2]:.3f} | {e[0].mean():.3f} {e[1].mean():.3f} "
                f"{every.mean():.3f} {apart} | {nse[0]:.3f} {nse[1]:.3f} | {ratios(model[2])} | ")
        if first is None:
            first = every
            text += "-"
        else:
            text += change(every, first)
        if present:
            text += f" | {change(every, base)}"
        lines.append(text + in_window(model[2]))
    for law, value in also:
        m = flows[law](value)
        lines.append(f"{law}_given {value:g} | yearly_error {errors(m, fit).mean():.3f} | ratio "
                     f"{m[pick(fit)].sum() / gauge[pick(fit)].sum():.2f} | {ratios(m)}"
                     + in_window(m))
    return lines


# ---- the case -------------------------------------------------------------

def read_grid(path):
    try:
        return np.loadtxt(path, skiprows=5)
    except ValueError as e:
        raise PrepError(f"{path}: cannot be read ({e})") from None


def read_case(case):
    """(case.txt, [(lat, lon)] of the gridMET points, gauge, cells inside)"""
    kv = scores.read_kv(case / "case.txt")
    for name in ("gauge", "basin_area_km2", "soil_water", "crs", "x0", "y0", "cell"):
        if name not in kv:
            raise PrepError(f"{case / 'case.txt'} has no line {name}: not a case of --soil-water")
    if kv.get("stream_slopes", "").endswith(" sealed"):
        raise PrepError(f"{case} was prepared with --seal-streams: its stream cells would shed "
                        "all their rain. Give a case without it")
    inside = read_grid(case / "capacity.asc") == 0.0
    return (kv, dry.basin_points(case, kv, inside), kv["gauge"].split()[0].split("-")[-1],
            inside)


def same_points(data, tag, points):
    """The points of the list, which must be `points`."""
    listed = read_points(points_file(data, tag))
    if [p[:2] for p in listed] != rounded(points):
        raise PrepError(f"{points_file(data, tag)}: of other points")
    return listed


def cells_to_columns(case, kv, inside, points, bands):
    """(point, height, capacity, weight) of the columns: the cells with the same
    nearest point, band of height (with `bands`) and capacity taken together."""
    from pyproj import Transformer
    bed = read_grid(case / "bed.asc")
    soil = read_grid(case / "soil_capacity.asc")
    if not bed.shape == soil.shape == inside.shape:
        raise PrepError(f"{case}: bed.asc, capacity.asc and soil_capacity.asc do not match")
    cell, x0, y0 = (float(kv[n]) for n in ("cell", "x0", "y0"))
    j, i = np.nonzero(inside)
    x, y = x0 + (i + 0.5) * cell, y0 + (inside.shape[0] - j - 0.5) * cell
    to = Transformer.from_crs("EPSG:4326", kv["crs"], always_xy=True)
    px, py = to.transform([p[1] for p in points], [p[0] for p in points])
    near = ((x[:, None] - np.array(px)) ** 2 + (y[:, None] - np.array(py)) ** 2).argmin(1)
    bed = bed[inside]
    band = np.floor(bed / BAND_M) if bands else np.zeros_like(bed)
    _, group = np.unique(np.stack([near, band], 1), axis=0, return_inverse=True)
    group = group.ravel()
    height = np.bincount(group, bed) / np.bincount(group)
    keys, count = np.unique(np.stack([group, near, soil[inside]], 1), axis=0, return_counts=True)
    return (keys[:, 1].astype(int), height[keys[:, 0].astype(int)], keys[:, 2],
            count / count.sum())


def creek_lines(a):
    kv, points, site, inside = read_case(a.case)
    percolation = a.percolation
    if percolation is None:
        words = kv["soil_water"].split()
        if "percolation_mm_h" not in words[:-1]:
            raise PrepError(f"{a.case / 'case.txt'} has no percolation_mm_h: give --percolation")
        percolation = float(words[words.index("percolation_mm_h") + 1])
    area = float(kv["basin_area_km2"])
    days = days_of(a.first_year, a.last_year)
    months = np.array([d.month for d in days])
    variables = ("pr", "pet") + (("tmmn", "tmmx") if a.melt_factor is not None else ())
    flow_file = a.data / f"daily_{site}_{a.first_year}_{a.last_year}.rdb"
    if a.download:
        download_weather(a.data, site, points, variables, range(a.first_year, a.last_year + 1))
        fetch(dry.USGS.format(site, days[0], days[-1]), flow_file)
    listed = same_points(a.data, site, points)
    if not flow_file.is_file():
        raise PrepError(f"{flow_file} is missing: run with --download")
    gauge = dry.read_flow(flow_file, site, days) / (1.0e3 * area / dry.DAY)
    at, height, capacity, weight = cells_to_columns(a.case, kv, inside, points,
                                                    a.melt_factor is not None)
    span = (a.first_year, a.last_year, len(listed))
    rain = read_weather(a.data, site, "pr", *span)[:, at]
    demand = read_weather(a.data, site, "pet", *span)[:, at]
    lines = [f"gauge {site} area_km2 {area} days {days[0]} to {days[-1]} gridmet_points "
             f"{len(listed)} columns {weight.size}"]
    lines.append(f"return_time_h {a.return_time:g} percolation_mm_h {percolation:g}")

    def flows(inflow, evaporation):
        parts = step_stores(inflow, evaporation, capacity, weight, percolation, a.return_time)
        return {law: (lambda value, law=law: creek(law, value, *parts, weight, a.return_time))
                for law in LAWS}

    present = None
    if a.melt_factor is None:
        lines.append("snow none")
    else:
        present = flows(rain, demand)["share"]
        t = mean_temperature(a.data, site, *span)
        z = np.array([p[2] for p in listed])
        lapse = lapse_rates(months, t, z)
        t = t[:, at] + lapse[months - 1][:, None] * (height - z[at])
        water, rain = snow_store(rain, t, a.snow_temperature, a.melt_factor)
        if not a.evaporation_under_snow:
            demand = np.where(water > 0.0, 0.0, demand)
        lines.append(f"snow melt_factor {a.melt_factor} snow_temperature_C {a.snow_temperature} "
                     f"evaporation_under_snow {'on' if a.evaporation_under_snow else 'off'}")
    fit = [y for y in range(a.first_year + 1, a.last_year + 1) if y not in a.leave_out]
    return lines + compare(days, gauge, fit, [y for y in a.leave_out if y > a.first_year],
                           flows(rain, demand), a.also, a.window, present)


class Also(argparse.Action):
    """--also LAW VALUE, each time it is given."""
    def __call__(self, parser, a, words, option_string=None):
        law, value = words
        try:
            value = float(value)
        except ValueError:
            value = math.nan
        if law not in LAWS or not (value >= 0.0 and value <= (1.0 if law == "share" else MOST_MM)):
            parser.error(f"--also {' '.join(words)}: a law of {', '.join(LAWS)} and a value from 0 "
                         f"to 1 (share) or to {MOST_MM:g} mm a day")
        setattr(a, self.dest, [*getattr(a, self.dest), (law, value)])


def main(argv=None):
    p = argparse.ArgumentParser(prog=PROG, description="A snow store and two other laws for the "
                                                       "deep loss on a record of daily flow.")
    p.add_argument("--case", required=True, type=Path,
                   help="a case of prepare_bear_creek.py or prepare_north_clear_creek.py "
                        "--soil-water")
    p.add_argument("--data", required=True, type=Path, help="the folder of the downloads")
    p.add_argument("--download", action="store_true", help="fetch what is not in --data")
    p.add_argument("--stations", action="store_true",
                   help="the snow store against three SNOTEL stations; no creek")
    p.add_argument("--first-year", type=int, help="the warm-up; default 1987")
    p.add_argument("--last-year", type=int, help="a whole year; default 2022")
    p.add_argument("--leave-out", type=int, nargs="*", default=[], metavar="Y",
                   help="years that give no value to the fit, scored apart")
    p.add_argument("--melt-factor", type=float, help="mm/C/day; not given: no snow (with "
                                                     "--stations: fitted)")
    p.add_argument("--snow-temperature", type=float,
                   help="C, at or below it precipitation is snow; default 1.5")
    p.add_argument("--evaporation-under-snow", action="store_true",
                   help="soil water evaporates under snow as without it")
    p.add_argument("--return-time", type=float, help="h; default 1604")
    p.add_argument("--percolation", type=float, help="mm/h; default that of the case")
    p.add_argument("--also", nargs=2, action=Also, default=[], metavar=("LAW", "VALUE"),
                   help="also score this value of a law; may be given again")
    p.add_argument("--window", nargs=2, metavar=("DAY", "N"),
                   help="also the water of N days from DAY on, with the value of all years")
    p.add_argument("--table", type=Path, help="also write the output to this file")
    a = p.parse_args(argv)
    scores.PROG = PROG

    def fail(msg):
        print(f"{PROG}: FAIL: {msg}")
        sys.exit(1)

    creek_only = ("first_year", "last_year", "leave_out", "evaporation_under_snow", "return_time",
                  "percolation", "also", "window")
    snow_only = ("snow_temperature", "evaporation_under_snow")
    for names, unused, why in ((creek_only, a.stations, "not used with --stations"),
                               (snow_only, not a.stations and a.melt_factor is None,
                                "not used without --melt-factor")):
        for name in names if unused else ():
            if getattr(a, name) not in (None, False, []):
                fail(f"--{name.replace('_', '-')}: {why}")
    for name, default in (("first_year", 1987), ("last_year", 2022), ("return_time", 1604.0),
                          ("snow_temperature", 1.5)):
        if getattr(a, name) is None:
            setattr(a, name, default)
    if not 1979 <= a.first_year < a.last_year:
        fail(f"--first-year {a.first_year} --last-year {a.last_year}: from 1979 (gridMET), rising")
    for name in ("return_time", "percolation", "melt_factor"):
        v = getattr(a, name)
        if v is not None and not (math.isfinite(v) and v > 0.0):
            fail(f"--{name.replace('_', '-')} {v}: must be finite and above 0")
    if not -5.0 <= a.snow_temperature <= 5.0:
        fail(f"--snow-temperature {a.snow_temperature}: from -5 to 5 C")
    for y in a.leave_out:
        if not a.first_year <= y <= a.last_year:
            fail(f"--leave-out {y}: not from {a.first_year} to {a.last_year}")
    for odd in (0, 1):
        if sum(y % 2 == odd for y in range(a.first_year + 1, a.last_year + 1)
               if y not in a.leave_out) < 2:
            fail(f"--first-year, --last-year, --leave-out: fewer than 2 {'odd' if odd else 'even'} "
                 "years to fit after the warm-up year")
    if a.window:
        try:
            a.window = (dt.date.fromisoformat(a.window[0]), int(a.window[1]))
            good = a.window[1] > 0 and dt.date(a.first_year, 1, 1) <= a.window[0] and (
                a.window[0] + dt.timedelta(a.window[1]) <= dt.date(a.last_year + 1, 1, 1))
        except (ValueError, OverflowError):
            good = False
        if not good:
            fail("--window: a day (YYYY-MM-DD) and a number of days inside the years")
    try:
        if a.table and not a.table.absolute().parent.is_dir():
            fail(f"--table {a.table}: no such folder")
        lines = stations(a) if a.stations else creek_lines(a)
        if a.table:
            a.table.write_text("\n".join(lines) + "\n")
    except (PrepError, OSError, http.client.HTTPException) as e:
        fail(str(e) or type(e).__name__)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
