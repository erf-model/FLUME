"""Sites file, high-water marks, FLUME's cell rule and the scores.

The sites file lists the gauges of a run, one per line:

    # name    site            use     where (m, on --crs)
    bronx_q   USGS-01302020   inflow  line 1000 200 1000 260
    bronx     USGS-01302020   stage   at 1010 230

`inflow` writes the discharge as a FLUME inflow (flume.inflows, at a point
`point X Y` or along `line X0 Y0 X1 Y1`, one of them required). `stage`
writes a FLUME gauge (flume.gauges) and the observed water-surface
elevation; the gauge is at the site's own position unless `at X Y` is
given. `datum=M` gives the gauge datum (m, on the datum of the bed) of a
stage site in place of the USGS altitude; `datum=NAME@STATION` gives it as
a tidal datum (MHHW, MHW, DTL, MTL, MSL, MLW or MLLW) of a NOAA CO-OPS tide
station, put on NAVD88 with the station's published datums
(flume_prep/coops.py). `scale=F` after the place of an
inflow multiplies its discharge by F (above 0, at most 10), for a gauge
whose drainage area differs from that of the inflow (prepare_site.py
writes it as the ratio of the two areas). `lag=S` after the place of an
inflow from a USGS gauge writes the gauge's value of time T at T + S
(s, finite, at most 30 days either way): the travel time of the flood
wave between the gauge and the inflow, above 0 for a gauge upstream of
the inflow and below 0 for one downstream (prepare_site.py
--gauge-celerity writes it as the distance along the river over the
celerity). prepare_gauges.py then reads the gauge's record of
[start - S, end - S] with 1 h more at each end, and stops if its values
do not reach both ends of the run to within the median interval between
them; this holds for any lag=, 0 included, while an inflow without lag=
is written with a note.

A site GEOGLOWS-<river id> (9 digits) is a reach of the GEOGLOWS model, for
a river with no gauge; it is an inflow only (flume_prep/geoglows.py).
"""
import csv
import math
import re

import numpy as np

from .coops import parse_datum
from .geoglows import is_geoglows, river_id
from .grid import PrepError
from .usgs import check_site_id

NAME = re.compile(r"[A-Za-z0-9_]+")
EPS = np.finfo(float).eps
MAX_SCALE = 10.0          # largest scale= of an inflow
MAX_LAG = 30.0 * 86400.0  # s, largest lag= of an inflow either way: the dates stay in range


def _number(text, what):
    try:
        v = float(text)
    except ValueError:
        raise PrepError(f"{what}: '{text}' is not a number")
    if not math.isfinite(v):
        raise PrepError(f"{what}: '{text}' is not finite")
    return v


def inside(grid, x, y):
    """Whether (x, y) is in the domain or on its edge."""
    return grid.x0 <= x <= grid.x1 and grid.y0 <= y <= grid.y1


def read_sites(path, grid):
    """The sites file: a list of dicts name, site, use, where, at, datum (a
    number of metres), tidal_datum (a datum name and a CO-OPS station; at
    most one of the two), scale, lag and line (the line number in the file)."""
    try:
        lines = path.read_text().splitlines()
    except OSError as e:
        raise PrepError(f"--sites {path}: {e}")
    sites, seen = [], {}
    for n, line in enumerate(lines, 1):
        words = line.split("#", 1)[0].split()
        if not words:
            continue
        what = f"--sites {path} line {n}"
        if len(words) < 3:
            raise PrepError(f"{what}: give a name, a site and a use (inflow or stage)")
        name, site, use, rest = words[0], words[1], words[2], words[3:]
        if not NAME.fullmatch(name):
            raise PrepError(f"{what}: name '{name}' must be letters, digits and _")
        key = (use, name.lower())
        if key in seen:
            raise PrepError(f"{what}: {use} name '{name}' also on line {seen[key]} "
                            f"(names may not differ only in case)")
        seen[key] = n
        if is_geoglows(site):
            river_id(site, what)
            if use != "inflow":
                raise PrepError(f"{what}: a GEOGLOWS reach gives a discharge only: use inflow")
        else:
            check_site_id(site, what)
        s = {"name": name, "site": site, "use": use, "where": None, "at": None, "datum": None,
             "tidal_datum": None, "scale": None, "lag": None, "line": n}
        if use == "inflow":
            while rest:                          # scale=F and lag=S, each at most once
                if rest[-1].startswith("scale=") and s["scale"] is None:
                    s["scale"] = _number(rest[-1][6:], what)
                    if not 0.0 < s["scale"] <= MAX_SCALE:
                        raise PrepError(f"{what}: scale={rest[-1][6:]} must be above 0 and at "
                                        f"most {MAX_SCALE:g}")
                elif rest[-1].startswith("lag=") and s["lag"] is None:
                    s["lag"] = _number(rest[-1][4:], what) + 0.0     # -0 is 0
                    if abs(s["lag"]) > MAX_LAG:
                        raise PrepError(f"{what}: lag={rest[-1][4:]} must be within "
                                        f"{MAX_LAG:g} s (30 days) of 0")
                    if is_geoglows(site):
                        raise PrepError(f"{what}: lag= is for the record of a USGS gauge, not "
                                        f"for a GEOGLOWS reach")
                elif rest[-1].startswith(("scale=", "lag=")):
                    raise PrepError(f"{what}: '{rest[-1]}': {rest[-1].split('=')[0]}= is given "
                                    f"twice")
                else:
                    break
                rest = rest[:-1]
            if rest[:1] == ["point"] and len(rest) == 3:
                s["where"] = ("point", [_number(w, what) for w in rest[1:]])
            elif rest[:1] == ["line"] and len(rest) == 5:
                s["where"] = ("line", [_number(w, what) for w in rest[1:]])
                x0, y0, x1, y1 = s["where"][1]
                if x0 == x1 and y0 == y1:
                    raise PrepError(f"{what}: the two ends of the line are the same point")
            else:
                raise PrepError(f"{what}: an inflow needs 'point X Y' or 'line X0 Y0 X1 Y1', "
                                f"then at most 'scale=F' and 'lag=S'")
            pts = s["where"][1]
            for x, y in zip(pts[0::2], pts[1::2]):
                if not inside(grid, x, y):
                    raise PrepError(f"{what}: ({x:g}, {y:g}) is outside the domain")
        elif use == "stage":
            k = 0
            while k < len(rest):
                if rest[k] == "at" and k + 2 < len(rest) and s["at"] is None:
                    s["at"] = (_number(rest[k + 1], what), _number(rest[k + 2], what))
                    if not inside(grid, *s["at"]):
                        raise PrepError(f"{what}: at ({s['at'][0]:g}, {s['at'][1]:g}) is "
                                        f"outside the domain")
                    k += 3
                elif (rest[k].startswith("datum=") and s["datum"] is None
                      and s["tidal_datum"] is None):
                    try:
                        float(rest[k][6:])
                    except ValueError:      # not a number: NAME@STATION, or a fault
                        s["tidal_datum"] = parse_datum(rest[k][6:], what)
                    else:
                        s["datum"] = _number(rest[k][6:], what)
                    k += 1
                elif rest[k].startswith("datum="):
                    raise PrepError(f"{what}: '{rest[k]}': datum= is given twice ('at X Y' "
                                    f"and 'datum=' each at most once)")
                else:
                    raise PrepError(f"{what}: '{rest[k]}' is not 'at X Y' or 'datum=M' "
                                    f"(each at most once; M is a number of metres or "
                                    f"NAME@STATION)")
        else:
            raise PrepError(f"{what}: use '{use}' must be inflow or stage")
        sites.append(s)
    if not sites:
        raise PrepError(f"--sites {path}: no site listed")
    return sites


def _index(x, lo, hi, n, eps=EPS):
    """FLUME's gauge_cell (Source/FLUME_Gauges.cpp) along one axis: a point
    within 4 epsilons of the build (of the largest coordinate, at most 1e-3
    of a cell) of a face is on it and reads the cell above; the high edge
    reads the last cell."""
    f = (x - lo) / (hi - lo) * n
    big = max(abs(x), abs(lo), abs(hi))
    tol = min(4.0 * float(eps) * big / (hi - lo) * n, 1e-3)
    r = round(f)
    c = int(r) if abs(f - r) <= tol else int(math.floor(f))
    return min(max(c, 0), n - 1)


def cell_of(grid, x, y):
    """The cell (i, j) from the south-west that FLUME's gauge rule gives
    (x, y) (_index); None outside the domain."""
    if not inside(grid, x, y):
        return None
    return _index(x, grid.x0, grid.x1, grid.nx), _index(y, grid.y0, grid.y1, grid.ny)


def read_marks(path, columns, crs, z_scale, grid):
    """High-water marks from a CSV with a header row.

    columns: the names of the x, y and elevation columns, and optionally of
    an id column. x and y are on `crs` (longitude and latitude for
    EPSG:4326), the elevation times z_scale is in m on the datum of the
    bed. Every row must hold numbers; a mark outside the domain is left
    out and counted. Returns the marks inside (id, x, y, z, i, j) and the
    number left out.
    """
    from pyproj import Transformer
    from pyproj.exceptions import CRSError
    if not (math.isfinite(z_scale) and z_scale > 0.0):
        raise PrepError(f"--mark-z-scale must be a finite number above 0 (got {z_scale!r})")
    try:
        to_run = Transformer.from_crs(crs, grid.crs, always_xy=True)
    except CRSError as e:
        raise PrepError(f"--mark-crs {crs}: {e}")
    try:
        with open(path, newline="") as f:
            rows = list(csv.DictReader(f))
            head = rows and list(rows[0].keys())
    except (OSError, UnicodeDecodeError, csv.Error) as e:
        raise PrepError(f"--marks {path}: {e}")
    if not rows:
        raise PrepError(f"--marks {path}: no rows below the header")
    for c in columns:
        if c not in head:
            raise PrepError(f"--mark-columns: no column '{c}' in {path} (columns {head})")
    marks, left_out, ids = [], 0, set()
    for n, r in enumerate(rows, 2):
        what = f"--marks {path} line {n}"
        lon, lat = (_number((r[c] or "").strip(), f"{what}, column {c}") for c in columns[:2])
        z = _number((r[columns[2]] or "").strip(), f"{what}, column {columns[2]}") * z_scale
        mid = (r[columns[3]] or "").strip() if len(columns) > 3 else str(n)
        if not mid or any(ch.isspace() for ch in mid):
            raise PrepError(f"{what}: id '{mid}' is empty or holds a space")
        if mid in ids:
            raise PrepError(f"{what}: id '{mid}' given twice")
        ids.add(mid)
        x, y = to_run.transform(lon, lat)
        if not (math.isfinite(x) and math.isfinite(y)):
            raise PrepError(f"{what}: ({lon}, {lat}) cannot be put on --crs")
        c = cell_of(grid, x, y)
        if c is None:
            left_out += 1
            continue
        marks.append((mid, x, y, z) + c)
    return marks, left_out


def interp_at(t_model, v_model, t_obs):
    """The model, linear in time, at the observed times inside its span."""
    t_model, v_model, t_obs = (np.asarray(a, float) for a in (t_model, v_model, t_obs))
    if not (np.isfinite(t_model).all() and np.isfinite(v_model).all()
            and np.isfinite(t_obs).all()):
        raise PrepError("the times and values to score must be finite")
    if t_model.size == 0 or (np.diff(t_model) <= 0.0).any():
        raise PrepError("the model times must be strictly increasing")
    keep = (t_obs >= t_model[0]) & (t_obs <= t_model[-1])
    return keep, np.interp(t_obs[keep], t_model, v_model)


def stage_scores(t_obs, obs, t_model, model):
    """Scores of a modelled stage against the observed one, over the run's span.

    n, NSE = 1 - sum (m - o)^2 / sum (o - mean o)^2, RMSE, bias = mean (m - o),
    the observed and modelled peaks and the time of the modelled peak minus
    that of the observed one (s). The model is read linearly in time at the
    observed times; the modelled peak is the largest model value between the
    first and the last of those times. Each observed time weighs the same.
    peak_at_end is true when the modelled peak is at the last of those
    times, so the true peak may be later and the lag is a lower bound.
    """
    t_obs, obs = np.asarray(t_obs, float), np.asarray(obs, float)
    t_model, model = np.asarray(t_model, float), np.asarray(model, float)
    keep, m = interp_at(t_model, model, t_obs)
    o, t = obs[keep], t_obs[keep]
    out = {"n": int(o.size)}
    if o.size < 2:
        return out
    d = m - o
    spread = float(((o - o.mean()) ** 2).sum())
    out["nse"] = 1.0 - float((d * d).sum()) / spread if spread > 0.0 else None
    out["rmse"] = float(np.sqrt((d * d).mean()))
    out["bias"] = float(d.mean())
    k = int(np.argmax(o))
    span = (t_model >= t[0]) & (t_model <= t[-1])
    tm, mm = np.append(t_model[span], t), np.append(model[span], m)
    km = int(np.argmax(mm))
    out.update(peak_obs=float(o[k]), t_peak_obs=float(t[k]), peak_model=float(mm[km]),
               t_peak_model=float(tm[km]), peak_lag=float(tm[km] - t[k]),
               peak_at_end=bool(tm[km] == t[-1]))
    return out


def mark_scores(marks, max_surface, wet, bed):
    """Scores of the largest modelled water surface against the marks.

    marks: (id, x, y, z, i, j); max_surface, wet and bed: arrays [j, i]
    from the south-west. A mark in a cell the run never wetted counts as
    dry and is not in the errors; when the mark is above the bed, the model
    is at least z - bed too low there. Returns the rows (id, z, model or
    None, bed) and n, n_dry, n_below_bed (marks below their cell's bed,
    which no water surface can match: a datum, DEM or building cell), the
    largest shortfall of a dry mark, MAE, mean error (model - mark) and the
    largest |error|.
    """
    rows, err, short, below = [], [], [], 0
    for mid, _, _, z, i, j in marks:
        b = float(bed[j, i])
        below += z < b
        if wet[j, i]:
            m = float(max_surface[j, i])
            rows.append((mid, z, m, b))
            err.append(m - z)
        else:
            rows.append((mid, z, None, b))
            short.append(z - b)
    e = np.asarray(err, float)
    out = {"n": len(marks), "n_dry": len(marks) - e.size, "n_below_bed": int(below)}
    if short and max(short) > 0.0:
        out["dry_short"] = float(max(short))
    if e.size:
        out.update(mae=float(np.abs(e).mean()), mean_error=float(e.mean()),
                   max_abs=float(np.abs(e).max()))
    return rows, out
