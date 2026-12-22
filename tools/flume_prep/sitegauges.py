"""USGS gauges for the inflows of tools/prepare_site.py.

Where a river enters the domain, prepare_site.py writes an inflow of the
GEOGLOWS reach that crosses the edge. With --gauges-source usgs it looks
for a USGS stream gauge with a record of instantaneous discharge on the
same river, and writes the inflow from that gauge's record when one
qualifies.

The rule:

1. Gauges. Every monitoring location with an instantaneous discharge
   series (parameter 00060, statistic 00011) in the domain grown by
   --gauge-search, from the USGS Water Data APIs, with its drainage area.
   With --gauge-period the series must cover the period.
2. Snap. Each gauge is placed on the GEOGLOWS reach within --gauge-snap of
   it whose contributing area there is closest to the gauge's USGS
   drainage area, as a ratio; the ratio must lie within [1/R, R], R =
   --gauge-ratio. A gauge with no such reach is left out (an error of
   position or a reach of another river).
3. Same river. The gauge's reach must be the inflow reach, or a reach
   upstream of it (by the downstream links), or, for a gauge inside the
   domain, a reach downstream of it. On the inflow reach itself the order
   along the reach decides which side the gauge is on.
4. Area window. With A_in the GEOGLOWS contributing area at the crossing
   and A_g that at the gauge, the ratio A_in / A_g must lie within
   [1/R, R]: no large tributary joins between them.
5. Choice. Of the gauges that pass, the one with A_in / A_g closest to 1
   (as a ratio), then the lower id. Its discharge is scaled by A_in / A_g
   (the scale= of the sites file). Without --gauge-celerity there is no
   lag for the travel time.
6. Lag, with --gauge-celerity c (m/s) only. With L the distance (m) along
   the river between the gauge and the crossing, the travel time of the
   flood wave is L / c. A gauge upstream of the crossing sees the wave
   first, so its record is written L / c later (lag= +L / c in the sites
   file); a gauge downstream sees it last, so its record is written L / c
   earlier (lag= -L / c). The shift is a pure translation: it leaves out
   the attenuation of the wave and the tributaries between the two. A
   gauge then passes only if L is known (the directions of its reach and
   of the inflow reach), if L / c is at most 30 days, and, with
   --gauge-period, if its series covers the period moved by the lag,
   [START - lag, END - lag], in place of the period itself.

Contributing areas come from the columns USContArea and DSContArea (m2)
of the GEOGLOWS streams, the areas at the upstream and the downstream end
of a reach; between them the area is taken as linear in the distance along
the reach. Both areas of a ratio come from GEOGLOWS, so a bias of the
GEOGLOWS areas against the USGS ones cancels; the USGS drainage area is
used only for the snap.

A gauge that passes 1 to 4 for some inflow and lies inside the domain also
gets a stage line, when it has an instantaneous gage-height series (00065)
and a gauge datum on NAVD88.

Downloads, each once into the data directory with its request:
- usgs-gauges/: the two series lists (00060 and 00065) in the box, and the
  monitoring locations of the discharge gauges; three lists, each one or
  more requests (pages, and locations 50 ids at a time).
- geoglows-network/: the GEOGLOWS reaches in the box, with their areas,
  read by range requests from the streams files of the public bucket.

Every check that fails raises PrepError with a message that names the
option or the file.
"""
import datetime as dt
import json
import math
import re
import urllib.parse
from dataclasses import dataclass

from .fetch import request_hash
from .files import temporary, write_whole
from .gauges import MAX_LAG
from .grid import PrepError, iso_time
from .site import _links, whole
from .usgs import API, DISCHARGE, GAGE_HEIGHT, INSTANT, _finite, _pages

MI2 = 2.589988110336              # km2 in a square mile, exact (1.609344 km squared)
AREA_FIELDS = ("USContArea", "DSContArea")
PAGE = 10000
USGS_CREDIT = ("USGS Water Data for the Nation, monitoring locations and time-series metadata, "
               f"{API} (U.S. public domain)")
NAME = re.compile(r"[^A-Za-z0-9_]")


@dataclass
class Gauge:
    """A USGS monitoring location with an instantaneous discharge series."""
    id: str
    name: str
    lon: float
    lat: float
    area_usgs: object             # km2, or None
    q: tuple                      # (begin, end) of the discharge series, ISO text
    h: object = None              # (begin, end) of the gage-height series, or None
    altitude_ft: object = None
    datum: object = None
    x: float = math.nan
    y: float = math.nan


@dataclass
class NetReach:
    """A reach of the network with the contributing areas (km2) at its
    upstream and downstream ends."""
    id: int
    down: int
    geom: object
    us: float
    ds: float


@dataclass
class Snap:
    reach: int
    s: object                     # distance along the reach downstream, or None
    area: float                   # GEOGLOWS area at the gauge, km2
    distance: float               # m from the gauge to the reach
    ratio: float                  # GEOGLOWS area / USGS drainage area


# ---------------------------------------------------------------- the search box

def search_box(grid, search):
    """(lon0, lat0, lon1, lat1): the domain grown by `search` m, in degrees on
    WGS 84, rounded outward to 1e-4 degrees so that a request is the same
    from run to run."""
    import shapely
    from pyproj import Transformer
    from shapely.geometry import box
    from shapely.ops import transform as shp_transform
    b = shapely.segmentize(box(grid.x0 - search, grid.y0 - search, grid.x1 + search,
                               grid.y1 + search), (grid.x1 - grid.x0 + 2.0 * search) / 64.0)
    to = Transformer.from_crs(grid.crs, "EPSG:4326", always_xy=True).transform
    lon0, lat0, lon1, lat1 = shp_transform(to, b).bounds
    if not all(math.isfinite(v) for v in (lon0, lat0, lon1, lat1)):
        raise PrepError(f"--gauge-search {search:g}: the search box has no place in longitude "
                        f"and latitude")
    return (math.floor(lon0 * 1e4) / 1e4, math.floor(lat0 * 1e4) / 1e4,
            math.ceil(lon1 * 1e4) / 1e4, math.ceil(lat1 * 1e4) / 1e4)


def _name(prefix, request, ext):
    """The file of one request: the grid and the search to read by eye, and a
    hash of the whole request. The name does not depend on the box in
    degrees, which another PROJ version could round otherwise."""
    h = request_hash(request)
    g = request["grid"]
    return (f"{prefix}_{g['x0']:.3f}_{g['y0']:.3f}_{g['nx']}x{g['ny']}_{g['cell']:g}"
            f"_s{request['search']:g}".replace("-", "m") + f"_{h}.{ext}")


# ---------------------------------------------------------------- USGS gauges

def gauges_request(grid, search):
    return {"source": "usgs-water-data", "grid": grid.fields(), "search": float(search)}


def gauges_name(grid, search):
    return _name("gauges", gauges_request(grid, search), "json")


def _usgs_get(url, log):
    from . import usgs
    return usgs._get(url)


def download_gauges(grid, search, path, get=None, log=print):
    """Write to `path` the instantaneous discharge and gage-height series in
    the search box of `grid` and the monitoring locations of the discharge
    gauges."""
    get = get or _usgs_get
    bbox = search_box(grid, search)
    box = ",".join(f"{v:.4f}" for v in bbox)
    series = {}
    for param in (DISCHARGE, GAGE_HEIGHT):
        log(f"USGS gauges: the series of {param} in {box}")
        q = {"f": "json", "bbox": box, "parameter_code": param, "statistic_id": INSTANT,
             "limit": PAGE, "properties": "monitoring_location_id,begin,end,parameter_code,"
                                          "statistic_id"}
        rows = []
        for f in _pages(f"{API}/collections/time-series-metadata/items?"
                        + urllib.parse.urlencode(q), "USGS gauges", log, get):
            p = f.get("properties") or {}
            rows.append([p.get("monitoring_location_id"), p.get("begin"), p.get("end"),
                         p.get("parameter_code"), p.get("statistic_id")])
        series[param] = rows
    ids = sorted({r[0] for r in series[DISCHARGE] if isinstance(r[0], str)})
    locations = []
    for k in range(0, len(ids), 50):
        part = ids[k:k + 50]
        log(f"USGS gauges: the monitoring locations of {len(part)} discharge gauges")
        q = {"f": "json", "id": ",".join(part), "limit": PAGE,
             "properties": "monitoring_location_name,drainage_area,altitude,vertical_datum"}
        for f in _pages(f"{API}/collections/monitoring-locations/items?"
                        + urllib.parse.urlencode(q), "USGS gauges", log, get):
            p, g = f.get("properties") or {}, f.get("geometry") or {}
            locations.append({"id": f.get("id"), "name": p.get("monitoring_location_name"),
                              "coordinates": g.get("coordinates") if g.get("type") == "Point"
                              else None,
                              "drainage_area_mi2": p.get("drainage_area"),
                              "altitude_ft": p.get("altitude"),
                              "vertical_datum": p.get("vertical_datum")})
    if ids and not locations:
        raise PrepError(f"USGS gauges: {len(ids)} discharge gauges in the box but the API gave "
                        f"none of their monitoring locations")
    rec = {"request": gauges_request(grid, search), "bbox": list(bbox), "api": API,
           "downloaded": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d"),
           "credit": USGS_CREDIT, "series": series, "locations": locations}
    try:
        write_whole(path, lambda f: json.dump(rec, f, indent=0))
    except OSError as e:
        raise PrepError(f"--data {path.parent}: {e}")


FRACTION = re.compile(r"(T\d{2}:\d{2}:\d{2})\.\d+")


def _time(text):
    """An aware time from ISO 8601 text, or None. Fractions of a second are
    dropped, since Python before 3.11 reads only 3 or 6 digits of them."""
    if not isinstance(text, str):
        return None
    try:
        t = iso_time(FRACTION.sub(r"\1", text))
    except ValueError:
        return None
    return t if t.tzinfo is not None else None


def downloaded_day(rec):
    """The day of a record's download as a UTC time at 00:00, or None."""
    try:
        return dt.datetime.strptime(rec["downloaded"], "%Y-%m-%d").replace(
            tzinfo=dt.timezone.utc)
    except (KeyError, TypeError, ValueError):
        return None


def check_gauges(path, grid, search):
    """The record in `path`, checked to answer this request; else stop."""
    what = "USGS gauges"
    try:
        with open(path) as f:
            rec = json.load(f)
    except (OSError, ValueError) as e:
        raise PrepError(f"{what} {path}: not a record written by --download ({e}); run again "
                        f"with --download")
    want = gauges_request(grid, search)
    if not isinstance(rec, dict) or rec.get("request") != want:
        raise PrepError(f"{what} {path}: written for "
                        f"{rec.get('request') if isinstance(rec, dict) else None}, not "
                        f"{want}; run again with --download")
    series, locs = rec.get("series"), rec.get("locations")
    if (not isinstance(series, dict) or set(series) != {DISCHARGE, GAGE_HEIGHT}
            or not all(isinstance(r, list) and len(r) == 5 for v in series.values()
                       for r in (v if isinstance(v, list) else [None]))
            or not isinstance(locs, list) or not all(isinstance(x, dict) for x in locs)
            or not (isinstance(rec.get("downloaded"), str) and rec["downloaded"])):
        raise PrepError(f"{what} {path}: not a record written by --download (series of "
                        f"{DISCHARGE} and {GAGE_HEIGHT}, locations and a day needed); run again "
                        f"with --download")
    return rec


def read_gauges(rec, path, crs):
    """The discharge gauges of a record, each with its place on `crs`; and
    notes on the ones left out. A gauge with a faulty row is left out with a
    note, so that one gauge does not stop the run."""
    from pyproj import Transformer
    to = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
    notes = []

    def spans(param):
        out, bad = {}, set()
        for sid, begin, end, p, stat in rec["series"][param]:
            if not isinstance(sid, str) or p != param or stat != INSTANT:
                notes.append(f"a series {sid!r} {p!r} {stat!r} in the list of {param} left out")
                continue
            b, e = _time(begin), _time(end)
            if b is None or e is None or e < b:
                notes.append(f"gauge {sid}: the series of {param} has no span ({begin!r} to "
                             f"{end!r}); left out")
                bad.add(sid)
                continue
            if sid in out:                       # two series (sublocations): the widest span
                b, e = min(b, out[sid][0]), max(e, out[sid][1])
            out[sid] = (b, e)
        for sid in bad:
            out.pop(sid, None)
        return out, bad
    (q, bad_q), (h, _) = spans(DISCHARGE), spans(GAGE_HEIGHT)
    gauges, seen = [], set()
    for loc in rec["locations"]:
        sid = loc.get("id")
        if sid in bad_q:
            seen.add(sid)
            continue
        if not isinstance(sid, str) or sid not in q or sid in seen:
            notes.append(f"location {sid!r} left out: not a discharge gauge of the record, or "
                         f"listed twice")
            continue
        seen.add(sid)
        xy = loc.get("coordinates")
        if not (isinstance(xy, list) and len(xy) >= 2 and all(_finite(v) for v in xy[:2])):
            notes.append(f"gauge {sid} left out: no longitude and latitude")
            continue
        area = loc.get("drainage_area_mi2")
        if not _finite(area) or area <= 0.0:
            notes.append(f"gauge {sid} left out: no drainage area")
            continue
        g = Gauge(sid, str(loc.get("name")), float(xy[0]), float(xy[1]), area * MI2, q[sid],
                  h.get(sid), loc.get("altitude_ft"), loc.get("vertical_datum"))
        g.x, g.y = to.transform(g.lon, g.lat)
        if not (math.isfinite(g.x) and math.isfinite(g.y)):
            notes.append(f"gauge {sid} left out: no place on --crs")
            continue
        gauges.append(g)
    for sid in sorted(set(q) - seen):
        notes.append(f"gauge {sid} left out: no monitoring location in the record")
    return gauges, notes


# ---------------------------------------------------------------- GEOGLOWS network

def network_request(grid, search):
    return {"source": "geoglows-v2", "grid": grid.fields(), "search": float(search),
            "fields": ["LINKNO", "DSLINKNO", *AREA_FIELDS]}


def network_name(grid, search):
    return _name("network", network_request(grid, search), "gpkg")


def download_network(grid, search, path, base=None, log=print):
    """Write to `path` every GEOGLOWS reach in the search box of `grid`, with
    its areas, from every VPU file that meets the box. Returns the count."""
    import geopandas as gpd
    import pandas as pd
    from shapely.geometry import box
    from . import sitedata
    base = base or sitedata.GEOGLOWS
    bbox = search_box(grid, search)
    geom = box(*bbox)
    vsrc = f"{base}/hydrography-global/vpu-boundaries.gpkg"
    vb = sitedata._read_box(vsrc, geom, "EPSG:4326")
    if "VPU" not in vb.columns or vb.crs is None:
        raise PrepError(f"GEOGLOWS network: {vsrc} has no column VPU or no coordinate system")
    there = sitedata._on(geom, "EPSG:4326", vb.crs)
    vpus = sorted(str(v) for v, g in zip(vb["VPU"], vb.geometry)
                  if g is not None and g.intersects(there))
    if not vpus:
        raise PrepError("GEOGLOWS network: no VPU of the model meets the search box")
    frames, crs = [], None
    fields = network_request(grid, search)["fields"]
    for vpu in vpus:
        src = f"{base}/hydrography/vpu={vpu}/streams_{vpu}.gpkg"
        log(f"GEOGLOWS network: the reaches of VPU {vpu} in the search box")
        g = sitedata._read_box(src, geom, "EPSG:4326")
        miss = [f for f in fields if f not in g.columns]
        if miss or g.crs is None:
            raise PrepError(f"GEOGLOWS network: {src} has no column {', '.join(miss)} or no "
                            f"coordinate system")
        if crs is not None and g.crs != crs:
            raise PrepError("GEOGLOWS network: the streams files are not on one coordinate "
                            "system")
        crs = g.crs
        if len(g):                               # an empty frame would make the ids text
            frames.append(g[fields + ["geometry"]].assign(VPU=vpu))
    if not frames:
        raise PrepError("GEOGLOWS network: no reach of the model in the search box")
    out = pd.concat(frames, ignore_index=True).drop_duplicates("LINKNO")
    with temporary(path) as tmp:
        try:
            gpd.GeoDataFrame(out, geometry="geometry", crs=crs).to_file(tmp, driver="GPKG")
        except Exception as e:
            raise PrepError(f"--data {path.parent}: writing {path.name} failed: {e}")
        sitedata._put(path, tmp, request=network_request(grid, search), bbox=list(bbox),
                      source=base, vpus=vpus,
                      reaches=len(out), crc=sitedata._crc(tmp, "GEOGLOWS network"),
                      downloaded=sitedata._today(), credit=sitedata.GEOGLOWS_CREDIT)
    return len(out)


def check_network(path, grid, search):
    from . import sitedata
    what = "GEOGLOWS network"
    rec = sitedata._read_record(path, what)
    if rec.get("request") != network_request(grid, search):
        raise PrepError(f"{what} {path}: downloaded for another search box "
                        f"({rec.get('request')}); run again with --download")
    if type(rec.get("reaches")) is not int or not isinstance(rec.get("vpus"), list):
        raise PrepError(f"{what} {path}: its record has no count of reaches or no VPU; run "
                        f"again with --download")
    sitedata._whole_record(rec, path, what)
    return rec


def read_network(path, crs, what, id_field="LINKNO", down_field="DSLINKNO"):
    """(reaches, notes): the reaches of a vector file on `crs` with their
    areas in km2. A reach with areas that are not numbers, not above 0 or
    falling downstream is left out with a note."""
    import geopandas as gpd
    import shapely
    try:
        g = gpd.read_file(path)
    except Exception as e:
        raise PrepError(f"{what} {path}: {e}")
    if g.crs is None:
        raise PrepError(f"{what} {path}: the file has no coordinate system")
    miss = [f for f in (id_field, down_field, *AREA_FIELDS) if f not in g.columns]
    if miss:
        raise PrepError(f"{what} {path}: no column {', '.join(miss)}; --gauges-source needs "
                        f"the contributing areas {' and '.join(AREA_FIELDS)} (m2) of each "
                        f"reach, as in the GEOGLOWS streams")
    g = g.to_crs(crs)
    out, seen, notes = [], set(), []
    for n, (i, d, us, ds, geom) in enumerate(zip(g[id_field], g[down_field], g[AREA_FIELDS[0]],
                                                 g[AREA_FIELDS[1]], g.geometry), 1):
        try:
            rid, down = whole(i), whole(d)
        except (TypeError, ValueError, OverflowError):
            raise PrepError(f"{what} {path} feature {n}: {id_field} and {down_field} must be "
                            f"whole numbers")
        if rid in seen:
            raise PrepError(f"{what} {path}: reach {rid} is in the file twice")
        seen.add(rid)
        try:
            us, ds = float(us), float(ds)
        except (TypeError, ValueError):
            us = ds = math.nan
        if not (math.isfinite(us) and math.isfinite(ds) and 0.0 < us <= ds):
            notes.append(f"reach {rid} left out of the gauge network: areas {us!r} and {ds!r} "
                         f"({AREA_FIELDS[0]} must be above 0 and at most {AREA_FIELDS[1]})")
            continue
        if geom is None or geom.is_empty:
            continue
        if geom.geom_type == "MultiLineString":
            geom = shapely.line_merge(geom)
        if geom.has_z:
            geom = shapely.force_2d(geom)
        out.append(NetReach(rid, down, geom, us / 1e6, ds / 1e6))
    return out, notes


# ---------------------------------------------------------------- the rule

def orient(reaches, snap):
    """{id: LineString running downstream, or None}. The downstream end is
    the end nearer to the reach downstream; without it, the end away from
    the reaches that drain into it. A reach of several lines has None."""
    from shapely.geometry import LineString, Point
    by_id, ups = _links(reaches)
    out = {}
    for r in reaches:
        line = r.geom
        if not isinstance(line, LineString) or line.length <= 0.0:
            out[r.id] = None
            continue
        a, b = Point(line.coords[0]), Point(line.coords[-1])
        flip = None
        if r.down in by_id and r.down != r.id:
            other = by_id[r.down].geom
            da, db = a.distance(other), b.distance(other)
            if abs(da - db) > 1e-6 and min(da, db) <= snap:
                flip = da < db                   # the first vertex is the downstream end
        if flip is None and ups.get(r.id):
            da = min(a.distance(by_id[u].geom) for u in ups[r.id])
            db = min(b.distance(by_id[u].geom) for u in ups[r.id])
            if abs(da - db) > 1e-6 and min(da, db) <= snap:
                flip = db < da                   # the last vertex is the upstream end
        out[r.id] = None if flip is None else (LineString(line.coords[::-1]) if flip else line)
    return out


def area_at(r, line, x, y):
    """(area km2, s): the contributing area of reach r at the point of it
    nearest to (x, y), linear in the distance s along the reach from its
    upstream end; without a direction the mean of its two areas, s None."""
    from shapely.geometry import Point
    if line is None:
        return 0.5 * (r.us + r.ds), None
    s = line.project(Point(x, y))
    return r.us + (r.ds - r.us) * s / line.length, s


def _log_ratio(v):
    return abs(math.log(v))


def in_window(q, ratio):
    """Whether q lies within 1/ratio to ratio, the same at both ends: on the
    log of q, with room for the rounding of a ratio that is exactly at an
    end."""
    return _log_ratio(q) <= math.log(ratio) * (1.0 + 1e-12) + 1e-15


def snap_gauge(g, reaches, lines, snap, ratio):
    """The Snap of gauge g, or a text saying why it has none."""
    from shapely.geometry import Point
    p = Point(g.x, g.y)
    best = None
    near = 0
    for r in reaches:
        d = r.geom.distance(p)
        if d > snap:
            continue
        near += 1
        a, s = area_at(r, lines.get(r.id), g.x, g.y)
        q = a / g.area_usgs
        key = (_log_ratio(q), d, r.id)
        if best is None or key < best[0]:
            best = (key, Snap(r.id, s, a, d, q))
    if best is None:
        return f"no reach within --gauge-snap {snap:g} m"
    sn = best[1]
    if not in_window(sn.ratio, ratio):
        return (f"{near} reach(es) within --gauge-snap {snap:g} m; the closest in area, "
                f"{sn.reach} at {sn.distance:.0f} m, holds {sn.area:.6g} km2 against the USGS "
                f"{g.area_usgs:.6g} km2 (ratio {sn.ratio:.4g}, outside 1/{ratio:g} to {ratio:g})")
    return sn


def _below(by_id, start, target):
    """Whether reach `target` is `start` or lies downstream of it."""
    seen, k = set(), start
    while True:
        if k == target:
            return True
        if k in seen:
            raise PrepError(f"the downstream links from reach {start} come back to reach {k}: "
                            f"a loop")
        seen.add(k)
        r = by_id.get(k)
        if r is None or r.down == r.id:
            return False
        k = r.down


def _path(by_id, start, target):
    """The reaches from `start` down to `target`, both included, or None."""
    seen, k, out = set(), start, []
    while True:
        out.append(k)
        if k == target:
            return out
        if k in seen:
            raise PrepError(f"the downstream links from reach {start} come back to reach {k}: "
                            f"a loop")
        seen.add(k)
        r = by_id.get(k)
        if r is None or r.down == r.id:
            return None
        k = r.down


def along(by_id, lines, up, s_up, down, s_down):
    """The distance (m) along the river from the point s_up of reach `up` to
    the point s_down of reach `down` below it; None if a direction is
    unknown."""
    path = _path(by_id, up, down)
    if path is None or s_up is None or s_down is None:
        return None
    if up == down:
        return abs(s_down - s_up)
    total = lines[up].length - s_up + s_down
    for k in path[1:-1]:
        total += by_id[k].geom.length
    return total


def _covers(span, period):
    return period is None or (span[0] <= period[0] and span[1] >= period[1])


def gauge_name(sid):
    return NAME.sub("_", sid.lower())


def lag_of(where, dist, celerity):
    """The lag (s) of an inflow against its gauge `dist` m away along the
    river: the gauge's value of time T belongs at T + lag at the inflow.
    Above 0 for a gauge upstream, below 0 for one downstream."""
    travel = dist / celerity
    if travel == 0.0:
        return 0.0
    return travel if where == "upstream" else -travel


def choose(grid, ins, reaches, gauges, ratio, snap, period=None, tol=1.0, lines=None,
           downloaded=None, celerity=None):
    """The gauges for the inflow crossings `ins`.

    `tol` is the distance (m) within which linked reaches touch (the --snap
    of the rivers); `lines` {id: LineString running downstream} overrides
    the network's own lines, as the reaches of prepare_site.py, which cut a
    forked reach to one line; `downloaded` is the day of the gauge record,
    named when a series does not cover the period; `celerity` (m/s) is
    --gauge-celerity, or None for no lag.

    Returns (picks, stages, record): picks {inflow name: dict gauge, ratio,
    where, area, along and, with a celerity, lag in s} for the inflows that
    get a gauge; stages, the
    gauges inside the domain that pass for some inflow and can give a stage
    line; record, the record lines of every gauge and inflow."""
    from .gauges import inside
    lines_of = orient(reaches, tol)
    for k, v in (lines or {}).items():
        if v is not None and k in lines_of:
            lines_of[k] = v
    by_id, _ = _links(reaches)
    rec, snaps = [], {}
    for g in gauges:
        head = (f"gauge {g.id} ({g.name}) at {g.x!r} {g.y!r}, USGS drainage area "
                f"{g.area_usgs:.6g} km2, discharge from {g.q[0]:%Y-%m-%d} to {g.q[1]:%Y-%m-%d}")
        if celerity is None and not _covers(g.q, period):   # with a lag: per inflow, below
            rec.append(f"{head}: left out, its discharge does not cover --gauge-period"
                       + ("" if downloaded is None else
                          f" (the list of series was downloaded on {downloaded})"))
            continue
        sn = snap_gauge(g, reaches, lines_of, snap, ratio)
        if isinstance(sn, str):
            rec.append(f"{head}: left out, {sn}")
            continue
        snaps[g.id] = (g, sn)
        rec.append(f"{head}: on reach {sn.reach} at {sn.distance:.0f} m, GEOGLOWS area "
                   f"{sn.area:.6g} km2 (ratio to USGS {sn.ratio:.4g})")
    picks, passed = {}, {}
    for c in ins:
        r = by_id.get(c.reach)
        if r is None:
            rec.append(f"gauge_choice {c.name}: reach {c.reach} is not in the network read; GEOGLOWS "
                       f"inflow kept")
            continue
        a_in, s_in = area_at(r, lines_of.get(r.id), c.x, c.y)
        cands, why = [], []
        for gid, (g, sn) in sorted(snaps.items()):
            if sn.reach == c.reach:
                if sn.s is None or s_in is None:
                    why.append(f"{gid} on the same reach, whose direction is unknown")
                    continue
                where = "upstream" if sn.s <= s_in else "downstream"
            elif _below(by_id, sn.reach, c.reach):
                where = "upstream"
            elif _below(by_id, c.reach, sn.reach):
                where = "downstream"
            else:
                continue                         # another river
            if where == "downstream" and not inside(grid, g.x, g.y):
                why.append(f"{gid} downstream and outside the domain")
                continue
            q = a_in / sn.area
            if not in_window(q, ratio):
                why.append(f"{gid} {where}, area ratio {q:.4g} outside 1/{ratio:g} to {ratio:g}")
                continue
            dist = (along(by_id, lines_of, sn.reach, sn.s, c.reach, s_in) if where == "upstream"
                    else along(by_id, lines_of, c.reach, s_in, sn.reach, sn.s))
            lag = None
            if celerity is not None:
                if dist is None:
                    why.append(f"{gid} {where}, no distance along the river for "
                               f"--gauge-celerity (a reach of unknown direction)")
                    continue
                lag = lag_of(where, dist, celerity)
                if abs(lag) > MAX_LAG:
                    why.append(f"{gid} {where}, {dist:.6g} m at --gauge-celerity {celerity!r} "
                               f"m/s is a lag above {MAX_LAG:g} s (30 days)")
                    continue
                d = dt.timedelta(seconds=lag)
                if period is not None and not _covers(g.q, (period[0] - d, period[1] - d)):
                    why.append(f"{gid} {where}, its discharge ({g.q[0]:%Y-%m-%dT%H:%M:%S}Z to "
                               f"{g.q[1]:%Y-%m-%dT%H:%M:%S}Z) does not cover --gauge-period "
                               f"moved by the lag of {lag!r} s"
                               + ("" if downloaded is None else
                                  f" (the list of series was downloaded on {downloaded})"))
                    continue
            cands.append((_log_ratio(q), gid, g, q, where, dist, lag))
            passed[gid] = g
        if not cands:
            rec.append(f"gauge_choice {c.name}: GEOGLOWS area {a_in:.6g} km2; no gauge passes"
                       + (f" ({'; '.join(why)})" if why else "") + "; GEOGLOWS inflow kept")
            continue
        cands.sort(key=lambda t: (t[0], t[1]))
        _, gid, g, q, where, dist, lag = cands[0]
        picks[c.name] = {"gauge": g, "ratio": q, "where": where, "area": a_in, "along": dist}
        if celerity is not None:
            picks[c.name]["lag"] = lag
        others = [t[1] for t in cands[1:]]
        rec.append(f"gauge_choice {c.name}: GEOGLOWS area {a_in:.6g} km2; gauge {gid} {where}"
                   + ("" if dist is None else f", {dist / 1000.0:.3g} km along the river")
                   + f", area ratio {q:.6g}, discharge times {q!r}"
                   + (f"; also passing: {' '.join(others)}" if others else ""))
        if celerity is not None:
            rec.append(f"gauge_lag {c.name}: gauge {gid} {where}, distance {dist!r} m along "
                       f"the river, celerity {celerity!r} m/s (--gauge-celerity), lag {lag!r} s "
                       f"({lag / 3600.0:.6g} h): the gauge's record is written "
                       f"{abs(lag)!r} s {'earlier' if lag < 0.0 else 'later'}, with no "
                       f"attenuation and no inflow between the gauge and the edge")
    stages = []
    for gid, g in sorted(passed.items()):
        if not inside(grid, g.x, g.y):
            continue
        if g.h is None or not _covers(g.h, period):
            rec.append(f"gauge {gid} is in the domain: no stage line, no gage-height series"
                       + (" over --gauge-period" if g.h is not None else ""))
        elif g.datum != "NAVD88" or not _finite(g.altitude_ft):
            rec.append(f"gauge {gid} is in the domain: no stage line, its gauge datum is not "
                       f"on NAVD88 ({g.datum!r}, altitude {g.altitude_ft!r})")
        else:
            stages.append(g)
    return picks, stages, rec
