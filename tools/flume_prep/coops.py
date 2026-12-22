"""Tidal datums of a NOAA CO-OPS tide station, for a gauge whose zero is one.

The Center for Operational Oceanographic Products and Services (CO-OPS)
publishes, for each tide station, the height of its tidal datums and of
NAVD88 above the station datum (STND). The Metadata API gives them:

    https://api.tidesandcurrents.noaa.gov/mdapi/prod/webapi/stations/<id>/datums.json?units=metric

The answer holds `units` ("meters"), `epoch` (the tidal epoch, such as
"1983-2001"), `OrthometricDatum` ("NAVD88" where the station is tied to
it) and `datums`, a list of {name, description, value}. A station with no
tie to NAVD88 (Hawaii, the Pacific islands, Puerto Rico, the Virgin
Islands, part of Alaska, some Gulf Coast stations) has no NAVD88 entry, a
Great Lakes station holds no tidal datum, and an unknown station has no
list.

For a tidal datum D of the station, both heights above the station datum,

    offset = D - NAVD88                           (m)
    elevation on NAVD88 = height above D + offset

At The Battery, New York (8518750, epoch 1983-2001) MLLW is 1.002 m and
NAVD88 1.848 m above the station datum: MLLW lies 0.846 m below NAVD88,
the offset is -0.846 m, and 1 m above MLLW is 0.154 m on NAVD88.

The datums hold at the station. A gauge away from it has another tide, so
the offset is an estimate there; NOAA's VDatum gives the change in space
and is not used here. They also hold for the tidal epoch of the answer
(1983-2001 at most stations): the gauge's datum must be of that epoch.

Each answer is written once, as JSON, into the data directory with the
request it answers. No key is needed. Only the standard library is used
for the requests. The data are a work of the U.S. Government, in the
public domain; NOAA asks for attribution.
"""
import datetime as dt
import json
import re

from .fetch import _open
from .files import write_whole
from .grid import PrepError
from .usgs import _finite

API = "https://api.tidesandcurrents.noaa.gov/mdapi/prod/webapi"
SOURCE = "NOAA CO-OPS (https://tidesandcurrents.noaa.gov)"
# the tidal datums that are levels; the answer also lists ranges and
# intervals (GT, MN, DHQ, DLQ, HWI, LWI), which are not
TIDAL = ("MHHW", "MHW", "DTL", "MTL", "MSL", "MLW", "MLLW")
REFERENCE = "NAVD88"
STATION = re.compile(r"[0-9]{7}")
MAX_OFFSET = 20.0          # m: the largest |D - NAVD88| taken


def parse_datum(text, what):
    """`NAME@STATION` of a sites file: a tidal datum (TIDAL, upper case) and
    the 7-digit id of a CO-OPS station."""
    name, sep, station = text.partition("@")
    if not sep or name not in TIDAL or not STATION.fullmatch(station):
        raise PrepError(f"{what}: datum={text} must be a number of metres, or NAME@STATION "
                        f"with NAME one of {', '.join(TIDAL)} (upper case) and STATION the "
                        f"7 digits of a NOAA CO-OPS tide station, such as MLLW@8518750")
    return name, station


def record_name(station):
    return f"datums_{station}.json"


def request_of(station):
    return {"station": station, "units": "metric"}


def download(station, path, log=print):
    """Write the datums of `station`, as the API gives them, to `path`."""
    url = f"{API}/stations/{station}/datums.json?units=metric"
    log(f"NOAA CO-OPS {station}: datums")
    raw = _open(url)
    try:
        answer = json.loads(raw)
    except ValueError:
        raise PrepError(f"NOAA CO-OPS {station}: the answer is not JSON ({raw[:200]!r})")
    if (not isinstance(answer, dict) or not isinstance(answer.get("datums"), list)
            or not answer["datums"]):
        raise PrepError(f"NOAA CO-OPS {station}: the API holds no datums of a station of "
                        f"that id")
    rec = {"request": request_of(station), "api": API,
           "downloaded": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d"),
           "answer": answer}
    write_whole(path, lambda f: json.dump(rec, f, indent=0))


def load(path, station):
    """The record in `path`, checked to answer this request."""
    try:
        with open(path) as f:
            rec = json.load(f)
    except (OSError, ValueError) as e:
        raise PrepError(f"{path}: not a NOAA CO-OPS record written by --download ({e})")
    if (not isinstance(rec, dict) or not isinstance(rec.get("answer"), dict)
            or not isinstance(rec.get("downloaded"), str)):
        raise PrepError(f"{path}: not a NOAA CO-OPS record written by --download (a request, "
                        f"the day of the download and an answer needed)")
    want = request_of(station)
    if rec.get("request") != want:
        raise PrepError(f"{path}: written for {rec.get('request')}, not {want}; "
                        f"delete it to fetch it again with --download")
    return rec


def offset(rec, name, path):
    """Datum `name` minus NAVD88 at the station of `rec`, m.

    Returns (offset, height of the datum, height of NAVD88, epoch), the two
    heights in m above the station datum. Stops unless the answer is in
    metres, is tied to NAVD88 and holds one finite value of each.
    """
    answer, station = rec["answer"], rec["request"]["station"]
    who = f"{path}: NOAA CO-OPS station {station}"
    if name not in TIDAL:
        raise PrepError(f"{who}: datum {name!r} is not one of {', '.join(TIDAL)}")
    if answer.get("units") != "meters":
        raise PrepError(f"{who}: units {answer.get('units')!r}, not 'meters'; delete the "
                        f"record to fetch it again with --download")
    rows = answer.get("datums")
    if not isinstance(rows, list) or not rows or not all(isinstance(r, dict) for r in rows):
        raise PrepError(f"{who}: the record holds no list of datums")
    ortho = answer.get("OrthometricDatum")
    found = {}
    for key in (name, REFERENCE):
        vals = [r.get("value") for r in rows if r.get("name") == key]
        if not vals:
            if key == REFERENCE:
                why = (f"NOAA names {REFERENCE} as its orthometric datum but publishes no "
                       f"height of it" if ortho == REFERENCE
                       else f"its orthometric datum is {ortho!r}")
                raise PrepError(f"{who} has no {REFERENCE} value ({why}), so {name} there "
                                f"cannot be put on {REFERENCE}; give the gauge datum with "
                                f"datum=<m> in the sites file")
            raise PrepError(f"{who} has no datum {name}; it holds "
                            f"{', '.join(str(r.get('name')) for r in rows)}")
        if len(vals) != 1:
            raise PrepError(f"{who}: {len(vals)} values of {key}")
        if not _finite(vals[0]):
            raise PrepError(f"{who}: {key} {vals[0]!r} is not a finite number")
        found[key] = float(vals[0])
    if ortho != REFERENCE:
        raise PrepError(f"{who}: its orthometric datum is {ortho!r}, not {REFERENCE}; give "
                        f"the gauge datum with datum=<m> in the sites file")
    off = found[name] - found[REFERENCE]
    if abs(off) > MAX_OFFSET:
        raise PrepError(f"{who}: {name} {found[name]!r} m - {REFERENCE} {found[REFERENCE]!r} "
                        f"m is beyond {MAX_OFFSET:g} m either way")
    epoch = answer.get("epoch")
    epoch = epoch.strip() if isinstance(epoch, str) and epoch.strip() else "not given"
    return off, found[name], found[REFERENCE], epoch
