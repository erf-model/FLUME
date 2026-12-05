"""River discharge of the GEOGLOWS Hydrological Model Version 2, for ungauged rivers.

GEOGLOWS routes ECMWF runoff down a global river network (a modified
TDX-Hydro, one 9-digit river id a reach) with RAPID. Hales et al., J. Flood
Risk Manag. 18(1) e12859, doi:10.1111/jfr3.12859, describe the service and
its version 1; version 2 is served under CC BY 4.0 by the GEOGLOWS data
service. Two of its products are read here, as CSV through the REST API:

- retrospectivehourly: the hourly mean discharge (m^3/s) from ERA5 runoff,
  from 1940 up to about a week ago. A time marks the start of its hour
  (training.geoglows.org, retrospective dataset).
- forecastensemble: the 15-day ensemble issued at 00 UTC of a day: members
  1 to 51 every 3 h for 15 days, member 52 (higher resolution) every hour
  for 10 days. A time marks the start of its step, as in the retrospective:
  each 3-h value of members 1 to 51 is the mean of member 52 over the three
  hours that start at its time (checked on the answers issued on
  28 and 29 November 2026), and the last values, at 21:00 of day 15 and 23:00 of
  day 10, then end the 15 and 10 days. The forecast page of
  training.geoglows.org speaks of the flow "during the previous 3 hours";
  the answers read as above.

Both are means over an interval, so each becomes a run of intervals
(t0, t1, Q): FLUME holds Q from t0 to t1 (interpolation = step) and takes
the volume GEOGLOWS gives. A record that does not cover the whole period
stops, since FLUME would hold its end values beyond it. The paper (Sec. 4)
notes that the model is not fully calibrated, that its bias varies with the
season and the place, and that peaks of short storms are missed or
smoothed; no bias correction is made here.

Each answer is written once, as JSON with the request it answers, into the
data directory; a file made for another request stops the script. Only the
standard library is used for the requests.
"""
import csv
import datetime as dt
import io
import json
import math
import http.client
import re
import urllib.error
import urllib.parse
from urllib.request import Request, urlopen

from .fetch import AGENT
from .grid import PrepError

API = "https://geoglows.ecmwf.int/api/v2"
REGISTRY = "https://registry.opendata.aws/geoglows-v2"
PREFIX = "GEOGLOWS-"
RIVER_ID = re.compile(r"[1-9][0-9]{8}")
HOUR = 3600.0
MEMBERS = 51                 # the ensemble, every 3 h; member 52 is the higher resolution
HIGH_RES = 52
STEP = {"ensemble": 3 * HOUR, HIGH_RES: HOUR}
TERMS = "CC BY 4.0, https://doi.org/10.1111/jfr3.12859; runoff (c) 2023 ECMWF, CC BY 4.0"
CREDIT = f"GEOGLOWS Hydrological Model Version 2, {TERMS}"
STATS = ("mean", "median", "min", "max")
RETRO = "retrospectivehourly"
ENSEMBLE = "forecastensemble"


def is_geoglows(site):
    """A GEOGLOWS site, in any case, so that river_id names the mistake."""
    return site[:len(PREFIX)].upper() == PREFIX


def river_id(site, what):
    """The 9-digit river id of a site GEOGLOWS-<id>."""
    rid = site[len(PREFIX):]
    if not site.startswith(PREFIX) or not RIVER_ID.fullmatch(rid):
        raise PrepError(f"{what}: '{site}' is not GEOGLOWS- and a 9-digit river id such as "
                        f"GEOGLOWS-760021611")
    return int(rid)


def parse_member(text):
    """--member: 1 to 52, or a statistic of members 1 to 51 at each 3-h step."""
    if text in STATS:
        return text
    if re.fullmatch(r"[1-9][0-9]?", text) and 1 <= int(text) <= HIGH_RES:
        return int(text)
    raise PrepError(f"--member '{text}' must be a member from 1 to {HIGH_RES} or one of "
                    f"{', '.join(STATS)}")


def parse_date(text):
    """--forecast-date YYYYMMDD: the forecast issued at 00 UTC of that day."""
    if not re.fullmatch(r"\d{8}", text):
        raise PrepError(f"--forecast-date '{text}' is not a date YYYYMMDD")
    try:
        d = dt.datetime.strptime(text, "%Y%m%d")
    except ValueError:
        raise PrepError(f"--forecast-date '{text}' is not a date YYYYMMDD")
    return d.replace(tzinfo=dt.timezone.utc)


def request_of(rid, product, start=None, end=None, date=None):
    """The request a record answers: the API's own query of a product."""
    if product == RETRO:
        return {"river_id": rid, "product": RETRO, "start_date": f"{start:%Y%m%d}",
                "end_date": f"{end:%Y%m%d}"}
    return {"river_id": rid, "product": ENSEMBLE, "date": f"{date:%Y%m%d}"}


def record_name(req):
    if req["product"] == RETRO:
        return f"{PREFIX}{req['river_id']}_{RETRO}_{req['start_date']}_{req['end_date']}.json"
    return f"{PREFIX}{req['river_id']}_{ENSEMBLE}_{req['date']}.json"


def retro_request(rid, start, end):
    """The days of the hourly record that hold every hour overlapping [start, end].

    The API answers from 00:00 of start_date to 00:00 of end_date, both
    included, so end_date is the day after the end.
    """
    return request_of(rid, RETRO, start=start, end=end + dt.timedelta(days=1))


def url_of(req):
    q = {"format": "csv"}
    if req["product"] == RETRO:
        q.update(start_date=req["start_date"], end_date=req["end_date"])
    else:
        q["date"] = req["date"]
    return f"{API}/{req['product']}/{req['river_id']}?" + urllib.parse.urlencode(q)


def _reason(raw):
    """The message of an error answer: {"error": ...} or its first characters."""
    text = raw.decode("utf-8", "replace")
    try:
        return str(json.loads(text)["error"])
    except (ValueError, TypeError, KeyError):
        return text[:200]


def _get(url, timeout=300):
    """The body of `url`; an error answer stops with the API's own reason.

    The API answers a bad request (an unknown river id, a forecast date not
    held) with HTTP 400 and {"error": ...}; fetch._open would keep only the
    status.
    """
    try:
        with urlopen(Request(url, headers={"User-Agent": AGENT}), timeout=timeout) as r:
            return r.read()
    except urllib.error.HTTPError as e:
        try:
            body = e.read()
        except (OSError, http.client.HTTPException):
            body = b""
        raise PrepError(f"GEOGLOWS {url}: HTTP {e.code}: {_reason(body) if body else e.reason}")
    except (urllib.error.URLError, OSError, ValueError, http.client.HTTPException) as e:
        raise PrepError(f"download from {url} failed: {e}")


def download(req, path, log=print):
    """Write the CSV answer of `req` with the request to `path`."""
    url = url_of(req)
    log(f"GEOGLOWS {req['river_id']}: {req['product']}")
    raw = _get(url)
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        raise PrepError(f"GEOGLOWS {url}: the answer is not text")
    if text.lstrip().startswith("{"):
        raise PrepError(f"GEOGLOWS {url}: {_reason(raw)}")
    rec = {"request": req, "api": API,
           "downloaded": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d"), "csv": text}
    part = path.with_name(path.name + ".part")
    with open(part, "w") as f:
        json.dump(rec, f, indent=0)
    part.replace(path)


def load(path, req):
    """The record in `path`, checked to answer `req`."""
    try:
        with open(path) as f:
            rec = json.load(f)
    except (OSError, ValueError) as e:
        raise PrepError(f"{path}: not a GEOGLOWS record written by --download ({e})")
    if not (isinstance(rec, dict) and isinstance(rec.get("csv"), str)
            and isinstance(rec.get("downloaded"), str)):
        raise PrepError(f"{path}: not a GEOGLOWS record written by --download (no csv or "
                        f"no date)")
    if rec.get("request") != req:
        raise PrepError(f"{path}: written for {rec.get('request')}, not {req}; "
                        f"delete it to fetch it again with --download")
    return rec


def _time(text, path):
    try:
        t = dt.datetime.fromisoformat(text.strip().replace("Z", "+00:00"))
    except ValueError:
        raise PrepError(f"{path}: time {text!r} is not an ISO 8601 time")
    if t.utcoffset() != dt.timedelta(0):
        raise PrepError(f"{path}: time {text!r} is not in UTC")
    return t.astimezone(dt.timezone.utc)


def _value(text, path, t):
    try:
        v = float(text)
    except ValueError:
        raise PrepError(f"{path}: {t}: discharge {text!r} is not a number")
    if not math.isfinite(v):
        raise PrepError(f"{path}: {t}: discharge {text!r} is not finite")
    if v < 0.0:
        raise PrepError(f"{path}: {t}: discharge {v:g} m3/s below 0")
    return v + 0.0           # -0 as 0


def _rows(rec, path):
    try:
        rows = list(csv.reader(io.StringIO(rec["csv"])))
    except csv.Error as e:
        raise PrepError(f"{path}: {e}")
    rows = [r for r in rows if r]
    if len(rows) < 2:
        raise PrepError(f"{path}: no values; delete it to fetch it again with --download")
    return rows[0], rows[1:]


def intervals(rec, path, member=None):
    """The record as intervals (t0, t1, Q): Q is the mean discharge from t0 to t1.

    Both products: a time is the start of its interval. Hourly
    retrospective: the times are whole hours, one hour apart. Forecast
    ensemble: the lines that hold the member (or, for a statistic, all of
    members 1 to 51, which must be empty or full together) start at the
    issue time and are 3 h apart (1 h for member 52); the last value holds
    for one step.
    """
    req = rec["request"]
    head, rows = _rows(rec, path)
    out = []
    if req["product"] == RETRO:
        if head != ["time", str(req["river_id"])]:
            raise PrepError(f"{path}: header {head}, not ['time', '{req['river_id']}']")
        prev = None
        for r in rows:
            if len(r) != 2:
                raise PrepError(f"{path}: line {r} is not a time and a discharge")
            t = _time(r[0], path)
            if (t.minute, t.second, t.microsecond) != (0, 0, 0):
                raise PrepError(f"{path}: time {r[0]} is not a whole hour")
            if prev is not None and (t - prev).total_seconds() != HOUR:
                raise PrepError(f"{path}: {prev:%Y-%m-%dT%H:%M}Z to {t:%Y-%m-%dT%H:%M}Z is not "
                                f"one hour (missing or repeated hours)")
            out.append((t, t + dt.timedelta(seconds=HOUR), _value(r[1], path, r[0])))
            prev = t
        return out
    cols = [f"ensemble_{k:02d}" for k in range(1, HIGH_RES + 1)]
    if head != ["datetime"] + cols:
        raise PrepError(f"{path}: header {head[:3]}..., not datetime, ensemble_01 to "
                        f"ensemble_{HIGH_RES}")
    issue = dt.datetime.strptime(req["date"], "%Y%m%d").replace(tzinfo=dt.timezone.utc)
    use = list(range(MEMBERS)) if member in STATS else [member - 1]
    step = STEP[HIGH_RES] if member == HIGH_RES else STEP["ensemble"]
    kept, prev = [], None
    for n, r in enumerate(rows):
        if len(r) != HIGH_RES + 1:
            raise PrepError(f"{path}: line {n + 2} has {len(r)} fields, not {HIGH_RES + 1}")
        t = _time(r[0], path)
        if n == 0 and t != issue:
            raise PrepError(f"{path}: the first time {r[0]} is not the issue time "
                            f"{issue:%Y-%m-%dT%H:%M}Z")
        if prev is not None and t <= prev:
            raise PrepError(f"{path}: time {r[0]} is not after {prev:%Y-%m-%dT%H:%M}Z")
        prev = t
        full = [r[k + 1].strip() != "" for k in use]
        if not any(full):
            continue
        if not all(full):
            raise PrepError(f"{path}: {r[0]}: members 1 to {MEMBERS} are not all given")
        v = [_value(r[k + 1], path, r[0]) for k in use]
        if member == "mean":
            q = math.fsum(v) / len(v)
        elif member == "median":
            s = sorted(v)
            q = 0.5 * (s[(len(s) - 1) // 2] + s[len(s) // 2])
        elif member == "min":
            q = min(v)
        elif member == "max":
            q = max(v)
        else:
            q = v[0]
        if not kept and t != issue:
            raise PrepError(f"{path}: the member has no value at the issue time "
                            f"{issue:%Y-%m-%dT%H:%M}Z")
        if kept and (t - kept[-1][0]).total_seconds() != step:
            raise PrepError(f"{path}: {kept[-1][0]:%Y-%m-%dT%H:%M}Z to {r[0]} is not "
                            f"{step / HOUR:g} h, the step of member {member}")
        kept.append((t, q))
    if not kept:
        raise PrepError(f"{path}: no forecast value of member {member}")
    return [(t, t + dt.timedelta(seconds=step), q) for t, q in kept]


def table(ivs, start, end):
    """The intervals that overlap [start, end] as a step table for FLUME.

    Returns the times (s after start; the first is cut to 0 when its
    interval begins before start), the discharges, the end of the last
    interval (s), the volume (m^3) inside [start, end] that FLUME takes
    with interpolation = step, and the peak. A record that does not cover
    [start, end], or has a gap in it, stops: FLUME would hold the end
    values over what is missing.
    """
    a, b = ivs[0][0], ivs[-1][1]
    if a > start or b < end:
        raise PrepError(f"the record spans {a:%Y-%m-%dT%H:%M}Z to {b:%Y-%m-%dT%H:%M}Z, not all "
                        f"of [{start:%Y-%m-%dT%H:%M}Z, {end:%Y-%m-%dT%H:%M}Z]; delete it to fetch "
                        f"it again with --download once GEOGLOWS holds the period, or change "
                        f"--start or --end")
    keep = [iv for iv in ivs if iv[1] > start and iv[0] < end]
    for p, q in zip(keep, keep[1:]):
        if q[0] != p[1]:
            raise PrepError(f"the record has a gap from {p[1]:%Y-%m-%dT%H:%M}Z to "
                            f"{q[0]:%Y-%m-%dT%H:%M}Z")
    times, vals, vol = [], [], []
    for t0, t1, q in keep:
        times.append(max((t0 - start).total_seconds(), 0.0))
        vals.append(q)
        a, b = max(t0, start), min(t1, end)
        vol.append(q * (b - a).total_seconds())
    t_end = (keep[-1][1] - start).total_seconds()
    return times, vals, t_end, math.fsum(vol), max(vals)
