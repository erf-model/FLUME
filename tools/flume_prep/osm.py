"""Street centrelines from OpenStreetMap through the Overpass API.

OpenStreetMap data are (c) OpenStreetMap contributors and available under
the Open Database License (ODbL 1.0, https://www.openstreetmap.org/copyright).
A download is written once into the data directory with a record of the
grid and request it was made for (flume_prep/fetch.py); nothing from
OpenStreetMap is kept in the repository.
"""
import json
import urllib.parse

from .fetch import _open, check_record, record
from .grid import PrepError

OVERPASS = "https://overpass-api.de/api/interpreter"
TIMEOUT = 300      # s, asked of the server and given to the request
PAD = 50.0         # m around the domain, so streets that cross the edge are whole


def bbox(grid, pad=PAD):
    """(south, west, north, east) in degrees of the domain and `pad` m around it."""
    from pyproj import Transformer
    t = Transformer.from_crs(grid.crs, "EPSG:4326", always_xy=True)
    w, s, e, n = t.transform_bounds(grid.x0 - pad, grid.y0 - pad, grid.x1 + pad,
                                    grid.y1 + pad, densify_pts=21)
    return s, w, n, e


def query(box, highways):
    """The Overpass QL of the ways with one of the `highways` values in `box`."""
    s, w, n, e = box
    values = "|".join(highways)
    return (f"[out:json][timeout:{TIMEOUT}];"
            f"way[\"highway\"~\"^({values})$\"]({s!r},{w!r},{n!r},{e!r});out geom;")


def request_of(grid, highways):
    return {"service": OVERPASS, "highways": sorted(set(highways))}


def download(grid, highways, path, log=print):
    """Fetch the streets over the grid into `path` (Overpass JSON)."""
    q = query(bbox(grid), highways)
    log(f"OpenStreetMap streets from {OVERPASS}")
    raw = _open(OVERPASS, data=urllib.parse.urlencode({"data": q}).encode(),
                timeout=TIMEOUT + 30, content_type="application/x-www-form-urlencoded")
    try:
        doc = json.loads(raw)
    except ValueError:
        raise PrepError(f"Overpass API: the answer is not JSON ({raw[:200]!r})")
    _check(doc, OVERPASS)
    part = path.with_name(path.name + ".part")
    part.write_bytes(raw)
    part.replace(path)
    record(path, grid, **request_of(grid, highways))


def _check(doc, what):
    if not isinstance(doc, dict) or not isinstance(doc.get("elements"), list):
        raise PrepError(f"{what}: not the JSON of an Overpass answer (no 'elements' list)")
    remark = doc.get("remark")
    if remark:   # a timeout or a memory limit: the answer may lack streets
        raise PrepError(f"{what}: the Overpass API stopped early ({remark})")


def load(path, grid, highways):
    """The ways of a download: a list of (lon/lat points, tags). Checks the record."""
    check_record(path, grid, "--data", **request_of(grid, highways))
    try:
        doc = json.loads(path.read_text())
    except (OSError, ValueError) as e:
        raise PrepError(f"--data {path}: not the JSON of an Overpass answer ({e})")
    _check(doc, f"--data {path}")
    ways = []
    for el in doc["elements"]:
        if el.get("type") != "way":
            continue
        geom = el.get("geometry")
        if not isinstance(geom, list) or len(geom) < 2:
            raise PrepError(f"--data {path}: way {el.get('id')} has no geometry "
                            f"(the query must end with 'out geom')")
        try:
            pts = [(float(g["lon"]), float(g["lat"])) for g in geom]
        except (TypeError, KeyError, ValueError):
            raise PrepError(f"--data {path}: way {el.get('id')} has a point that is not "
                            f"lon and lat")
        ways.append((pts, el.get("tags") or {}))
    return ways
