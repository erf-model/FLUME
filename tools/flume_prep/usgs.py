"""USGS gauge records through the USGS Water Data APIs (api.waterdata.usgs.gov).

Two collections are read:

- monitoring-locations: the longitude and latitude (NAD83) of a gauge, the
  altitude of its gauge datum in feet and the vertical datum of that
  altitude;
- continuous: the instantaneous values (statistic 00011) of a parameter,
  here discharge (00060, ft^3/s) and gage height (00065, ft).

The legacy NWIS services (waterservices.usgs.gov) close on 2027-02-22 and
are not used. An API key from https://api.waterdata.usgs.gov/signup, in the
environment variable API_USGS_PAT, is sent when set; without it the
service allows fewer requests per hour.

Each record is written once, as JSON, into the data directory with the
request it answers; a file made for another request stops the script.
Only the standard library is used for the requests.
"""
import datetime as dt
import json
import math
import os
import re
import urllib.parse

from .fetch import _open
from .files import write_whole
from .grid import PrepError, iso_time

API = "https://api.waterdata.usgs.gov/ogcapi/v1"
PAGE = 50000                 # the largest limit the service accepts
FT = 0.3048                  # m, exact
FT3 = 0.028316846592        # m^3, exact (0.3048^3)
INSTANT = "00011"
DISCHARGE = "00060"
GAGE_HEIGHT = "00065"
UNITS = {DISCHARGE: ("ft^3/s", "ft3/s"), GAGE_HEIGHT: ("ft",)}
SITE_ID = re.compile(r"[A-Z0-9]{2,8}-[0-9A-Za-z]{2,20}")


NAMES = {DISCHARGE: "discharge", GAGE_HEIGHT: "gage height"}


def _finite(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def check_site_id(site, what):
    """A monitoring location id such as USGS-01302020 (agency, '-', number)."""
    if not SITE_ID.fullmatch(site):
        raise PrepError(f"{what}: '{site}' is not a monitoring location id such as "
                        f"USGS-01302020")
    return site


def _get(url):
    headers = {}
    key = os.environ.get("API_USGS_PAT", "").strip()
    if key:
        headers["X-Api-Key"] = key
    try:
        raw = _open(url, headers=headers)
    except PrepError as e:
        if "429" in str(e):
            raise PrepError(f"{e}: the API's limit of requests an hour; set API_USGS_PAT to an "
                            f"API key from https://api.waterdata.usgs.gov/signup, or wait")
        raise
    try:
        return json.loads(raw)
    except ValueError:
        raise PrepError(f"USGS Water Data API: the answer is not JSON ({raw[:200]!r})")


def _pages(url, what, log, get):
    """The features of `url` and of each next page after it, read with
    get(url, log); every page must be on API and read once."""
    seen = set()
    while url:
        if url in seen or not url.startswith(API + "/"):
            raise PrepError(f"{what}: the next page {url!r} is "
                            f"{'one already read' if url in seen else 'not on ' + API}")
        seen.add(url)
        page = get(url, log)
        if not isinstance(page, dict):
            raise PrepError(f"{what}: the answer to {url.split('?')[0]} is not an object")
        yield from page.get("features") or []
        url = next((ln.get("href") for ln in page.get("links") or []
                    if isinstance(ln, dict) and ln.get("rel") == "next"), None)


def _stamp(t):
    return t.strftime("%Y-%m-%dT%H:%M:%SZ")


def record_name(site, parameter, start, end):
    return f"{site}_{parameter}_{start:%Y%m%dT%H%M%S}_{end:%Y%m%dT%H%M%S}.json"


def request_of(site, parameter, start, end):
    return {"site": site, "parameter": parameter, "statistic": INSTANT,
            "start": _stamp(start), "end": _stamp(end)}


def download(site, parameter, start, end, path, log=print):
    """Write the location and the instantaneous values of [start, end] to `path`."""
    loc = _get(f"{API}/collections/monitoring-locations/items/"
               f"{urllib.parse.quote(site)}?f=json")
    props = loc.get("properties") or {}
    geom = loc.get("geometry") or {}
    if loc.get("id") != site or geom.get("type") != "Point":
        raise PrepError(f"USGS {site}: no monitoring location of that id")
    xy = geom.get("coordinates")
    if (not isinstance(xy, list) or len(xy) < 2
            or not all(_finite(v) for v in xy[:2])):
        raise PrepError(f"USGS {site}: the monitoring location has no longitude and latitude "
                        f"({xy!r})")
    q = {"f": "json", "monitoring_location_id": site, "parameter_code": parameter,
         "statistic_id": INSTANT, "time": f"{_stamp(start)}/{_stamp(end)}",
         "limit": PAGE,
         "properties": "time,value,unit_of_measure,approval_status,qualifier"}
    url = f"{API}/collections/continuous/items?" + urllib.parse.urlencode(q)
    values = []

    def get(u, log):
        log(f"USGS {site} {parameter}: values {len(values) + 1} on")
        return _get(u)
    for f in _pages(url, f"USGS {site} {parameter}", log, get):
        p = f.get("properties") or {}
        values.append([p.get("time"), p.get("value"), p.get("unit_of_measure"),
                       p.get("approval_status"), p.get("qualifier")])
    if not values:
        raise PrepError(f"USGS {site} reports no {NAMES[parameter]} ({parameter}) from "
                        f"{_stamp(start)} to {_stamp(end)}; check that the site measures it "
                        f"and that the values of the period are out")
    rec = {"request": request_of(site, parameter, start, end),
           "api": API, "downloaded": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d"),
           "location": {"id": site, "name": props.get("monitoring_location_name"),
                        "lon": float(xy[0]), "lat": float(xy[1]),
                        "altitude_ft": props.get("altitude"),
                        "vertical_datum": props.get("vertical_datum")},
           "values": values}
    write_whole(path, lambda f: json.dump(rec, f, indent=0))


def load(path, site, parameter, start, end):
    """The record in `path`, checked to answer this request."""
    try:
        with open(path) as f:
            rec = json.load(f)
    except (OSError, ValueError) as e:
        raise PrepError(f"{path}: not a USGS record written by --download ({e})")
    vals = rec.get("values") if isinstance(rec, dict) else None
    if (not isinstance(vals, list) or not isinstance(rec.get("location"), dict)
            or not all(isinstance(r, list) and len(r) == 5 for r in vals)):
        raise PrepError(f"{path}: not a USGS record written by --download (a location and "
                        f"values of [time, value, unit, approval, qualifier] needed)")
    want = request_of(site, parameter, start, end)
    if rec.get("request") != want:
        raise PrepError(f"{path}: written for {rec.get('request')}, not {want}; "
                        f"delete it to fetch it again with --download")
    return rec


def without_removed(rec):
    """The record without the values the USGS has taken out (ice, equipment:
    null, with a qualifier in place of the number)."""
    return dict(rec, values=[v for v in rec["values"] if v[1] is not None])


def series(rec, path, start):
    """Times (s after `start`) and values in SI units (m^3/s or m) of a record.

    Every value must be a finite number in the unit of its parameter, at a
    time with an offset from UTC; the values are put in time order, and two
    at the same time stop, naming the time.
    """
    param = rec["request"]["parameter"]
    scale = FT3 if param == DISCHARGE else FT
    rows, provisional, qualified = [], 0, {}
    for t_text, v_text, unit, approval, qualifier in rec["values"]:
        try:
            t = iso_time(t_text)
        except (TypeError, ValueError, AttributeError):
            raise PrepError(f"{path}: time {t_text!r} is not an ISO 8601 time")
        if t.tzinfo is None:
            raise PrepError(f"{path}: time {t_text} has no offset from UTC")
        if unit not in UNITS[param]:
            raise PrepError(f"{path}: {t_text}: unit {unit!r}, not {UNITS[param][0]}")
        try:
            v = float(v_text)
        except (TypeError, ValueError):
            raise PrepError(f"{path}: {t_text}: value {v_text!r} is not a number")
        if not math.isfinite(v):
            raise PrepError(f"{path}: {t_text}: value {v_text!r} is not finite")
        rows.append(((t - start).total_seconds(), v * scale, t_text))
        if approval != "Approved":
            provisional += 1
        if qualifier:
            qualified[str(qualifier)] = qualified.get(str(qualifier), 0) + 1
    if not rows:
        raise PrepError(f"{path}: no values of {param} in the period; delete it to fetch "
                        f"it again with --download")
    rows.sort(key=lambda r: r[0])
    for a, b in zip(rows, rows[1:]):
        if b[0] == a[0]:
            raise PrepError(f"{path}: two values at the time of {a[2]} and {b[2]}")
    return [r[0] for r in rows], [r[1] for r in rows], provisional, qualified


def datum_m(rec, path):
    """The gauge datum (m) on NAVD88: stage elevation = this + gage height."""
    loc = rec["location"]
    alt, datum = loc.get("altitude_ft"), loc.get("vertical_datum")
    if datum != "NAVD88":
        raise PrepError(f"{path}: the gauge datum of {loc.get('id')} is on {datum!r}, not "
                        f"NAVD88; give its offset with datum=<m> in the sites file")
    if not _finite(alt):
        raise PrepError(f"{path}: {loc.get('id')} has no altitude of its gauge datum; "
                        f"give it with datum=<m> in the sites file")
    return alt * FT
