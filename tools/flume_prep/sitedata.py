"""Downloads for tools/prepare_site.py: the river reaches and a published
flood-depth grid at a site.

Two sources are read, each once into a data directory with a record of the
request beside it:

- The streams of the GEOGLOWS Hydrological Model Version 2 (GeoPackages by
  VPU in the public bucket geoglows-v2, EPSG:3857, columns LINKNO, DSLINKNO
  and strmOrder). Only the reaches at the domain are read, through GDAL's
  range requests (/vsicurl/): first the VPU that holds the domain, from
  hydrography-global/vpu-boundaries.gpkg, then the reaches that meet the
  domain, then their neighbours, which tell the flow direction, from every
  VPU file that reaches them. A VPU file is 0.4 to 1.7 GB and is not
  downloaded whole.
- The draft flood depth grids of Iowa DNR's 2D Base Level Engineering (one
  zip of eight JPEG 2000 rasters a HUC-8, 1.45 GB for the Rock). One raster,
  the flood asked for, is taken out of the zip with range requests (106 MB
  for the 1 % flood there) and kept whole, so every site of the HUC reads the same
  file. The HUC-8 of a site comes from the USGS Watershed Boundary Dataset.

What the depth rasters hold was read from the 1 % file of HUC 10170204 on
4 December 2026: EPSG:3417 (US survey feet), cells of 1 m, whole numbers
without a no-data value, 0 where dry. The page says the depth is in feet;
the numbers are hundredths of a foot. That unit is not written in the file
or on the page: it was inferred at Rock Valley, where over a level flood
surface the number falls by 325 for each metre the 3DEP ground rises
(hundredths of a foot give 328). DEPTH_SCALE turns the numbers into metres.

A file is written under a name of its own and renamed, its record first,
so a file in place has a record, and two runs that fetch the same file do
not write into each other. Each record holds the checksum of its file,
which every later run compares.

The services are live, so a later download can differ from an earlier one;
each record holds the day.
"""
import datetime as dt
import hashlib
import http.client
import io
import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request
import uuid
import zipfile
import zlib

from .fetch import AGENT, _open
from .grid import PrepError

GEOGLOWS = "https://geoglows-v2.s3-us-west-2.amazonaws.com"
GEOGLOWS_CREDIT = ("river network of the GEOGLOWS Hydrological Model Version 2 (from TDX-Hydro), "
                   "https://registry.opendata.aws/geoglows-v2")
STREAM_FIELDS = ("LINKNO", "DSLINKNO", "strmOrder")

WBD = "https://hydro.nationalmap.gov/arcgis/rest/services/wbd/MapServer/4/query"
DNR_ZIP = ("https://iowageodata2.s3.us-east-2.amazonaws.com/inlandWaters/floodplains/"
           "flood_depth2/depth_{huc}.zip")
DNR_PAGE = "https://geodata.iowa.gov/pages/8789521879b141f284e3c1d4c44a78b3"
DNR_CREDIT = ("draft flood depth of the 2D Base Level Engineering of Iowa DNR (with the Iowa "
              f"Flood Center), {DNR_PAGE}; a draft, not for regulatory use")
# --screen-event: the member of the zip, <HUC>_<name>.jp2
DNR_EVENTS = {"10pct": "DraftBLE_Depth_10pct", "04pct": "DraftBLE_Depth_04pct",
              "02pct": "DraftBLE_Depth_02pct", "01pct": "DraftBLE_Depth_01pct",
              "01plus": "DraftBLE_Depth_01plus", "0_2pct": "DraftBLE_Depth_0_2pct"}
DEPTH_SCALE = 0.003048            # hundredths of a foot to m (inferred; see the docstring)
BLOCK = 8 << 20                    # bytes asked for at a time
TRIES = 3                          # of one range request
RETRY_WAIT = 2.0                   # s between them


def _today():
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d")


def _vsi(url):
    """A GDAL path: range requests for a web address, the path itself for a file."""
    return "/vsicurl/" + url if url.startswith(("http://", "https://")) else url


def record_path(path):
    return path.with_name(path.name + ".request.json")


def _tmp(path):
    """A name of this run's own beside `path`, with its extension (GDAL wants it)."""
    return path.with_name(f"part.{os.getpid()}.{uuid.uuid4().hex[:8]}.{path.name}")


def _crc(path, what):
    crc = 0
    try:
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(BLOCK), b""):
                crc = zlib.crc32(chunk, crc)
    except OSError as e:
        raise PrepError(f"{what} {path}: {e}")
    return crc


def _put(path, tmp, **fields):
    """Rename the finished `tmp` to `path`, its record first."""
    rp = record_path(path)
    rtmp = _tmp(rp)
    try:
        with open(rtmp, "w") as f:
            json.dump(fields, f, indent=1)
        rtmp.replace(rp)
        tmp.replace(path)
    except OSError as e:
        raise PrepError(f"--data {path.parent}: {e}")
    finally:
        rtmp.unlink(missing_ok=True)
        tmp.unlink(missing_ok=True)


def _read_record(path, what):
    rp = record_path(path)
    try:
        with open(rp) as f:
            rec = json.load(f)
    except (OSError, ValueError):
        raise PrepError(f"{what} {path}: no record of its download ({rp.name}); run again "
                        f"with --download")
    if not isinstance(rec, dict):
        raise PrepError(f"{what} {rp}: not a record of a download; run again with --download")
    return rec


def _whole_record(rec, path, what, crc_of):
    """The checks every record shares: the day, and the file's checksum."""
    if not (isinstance(rec.get("downloaded"), str) and rec["downloaded"]):
        raise PrepError(f"{what} {path}: its record has no day of download; run again with "
                        f"--download")
    crc = crc_of(path, what)
    if type(rec.get("crc")) is not int or crc != rec["crc"]:
        raise PrepError(f"{what} {path}: its checksum {crc} is not that of its record "
                        f"({rec.get('crc')}): the file is damaged or not the one downloaded; "
                        f"run again with --download")


# ---------------------------------------------------------------- GEOGLOWS streams

def streams_request(grid, pad):
    return {"source": "geoglows-v2", "grid": grid.fields(), "pad": pad}


def streams_name(grid, pad):
    """The file of one request: the grid to read by eye, and a hash of the
    whole request (the coordinate system and the pad too)."""
    h = hashlib.sha1(json.dumps(streams_request(grid, pad), sort_keys=True,
                                default=str).encode()).hexdigest()[:8]
    return (f"streams_{grid.x0:.3f}_{grid.y0:.3f}_{grid.nx}x{grid.ny}_{grid.cell:g}"
            .replace("-", "m") + f"_{h}.gpkg")


def _read_box(src, geom, crs):
    """The features of `src` whose bounding boxes meet that of `geom` (on crs)."""
    import geopandas as gpd
    try:
        return gpd.read_file(_vsi(src), bbox=gpd.GeoSeries([geom], crs=crs))
    except Exception as e:
        raise PrepError(f"GEOGLOWS streams: reading {src} failed: {e}")


def _on(geom, crs, to):
    import geopandas as gpd
    return gpd.GeoSeries([geom], crs=crs).to_crs(to).iloc[0]


def main_stem(geom, down=None, ups=(), tol=1.0, what="reach"):
    """(line, branches, kind): one line for a reach drawn as several lines.

    Parts that join end to end are merged (kind None, nothing left out). A
    reach that forks is cut to one path between two of its free ends:
    - the longest path from the free end within `tol` of `down`, the line
      of the next reach (kind "linked");
    - without that, the longest path from a free end within `tol` of one of
      `ups`, the lines of the reaches that drain into it ("linked");
    - with no such neighbour, the longest path of all ("free").
    `branches` holds what is left out. Parts that do not all join, or that
    close a loop, stop: no one line stands for such a reach."""
    import shapely
    from shapely.geometry import LineString, MultiLineString, Point
    if geom is None or geom.geom_type != "MultiLineString":
        return geom, None, None
    geom = shapely.force_2d(geom)
    merged = shapely.line_merge(geom)
    if merged.geom_type == "MultiLineString":
        # a branch can join part-way along another part: cut the parts where they meet
        merged = shapely.line_merge(shapely.unary_union(geom))
    if merged.geom_type != "MultiLineString":
        return merged, None, None
    parts = [list(g.coords) for g in merged.geoms]
    lens = [g.length for g in merged.geoms]
    at = {}                                          # end point -> [(part, its other end)]
    for k, c in enumerate(parts):
        at.setdefault(c[0], []).append((k, c[-1]))
        at.setdefault(c[-1], []).append((k, c[0]))
    seen, stack = set(), [parts[0][0]]
    while stack:
        node = stack.pop()
        if node not in seen:
            seen.add(node)
            stack += [other for _, other in at[node]]
    if len(seen) != len(at):
        raise PrepError(f"{what} is drawn in pieces that do not join; give an edited file "
                        f"with --rivers")
    if len(parts) >= len(at):                        # a tree has one part less than ends
        raise PrepError(f"{what} is drawn with a loop; give an edited file with --rivers")
    free = sorted(n for n, v in at.items() if len(v) == 1)

    def longest(start):
        best, stack = (-1.0, []), [(start, 0.0, [])]
        while stack:
            node, far, used = stack.pop()
            if far > best[0]:
                best = (far, used)
            for k, other in at[node]:
                if not used or k != used[-1][0]:     # in a tree: only not straight back
                    stack.append((other, far + lens[k], used + [(k, node)]))
        return best

    def near(lines):
        if not lines:
            return []
        d = {n: min(Point(n).distance(ln) for ln in lines) for n in free}
        return [n for n in free if d[n] <= tol and d[n] == min(d.values())][:1]

    downs = [ln for ln in [down] if ln is not None and not ln.is_empty]
    ups = [ln for ln in ups if ln is not None and not ln.is_empty]
    starts = near(downs) or [n for n in free if any(Point(n).distance(ln) <= tol for ln in ups)]
    kind = "linked" if starts else "free"
    _, used = max((longest(n) for n in starts or free), key=lambda b: b[0])
    xy = []
    for k, node in used:
        c = parts[k] if parts[k][0] == node else parts[k][::-1]
        xy += c if not xy else c[1:]
    taken = {k for k, _ in used}
    rest = [LineString(parts[k]) for k in range(len(parts)) if k not in taken]
    return LineString(xy), MultiLineString(rest), kind


def download_streams(grid, pad, path, base=None, log=print):
    """Write to `path` the GEOGLOWS reaches that meet the domain of `grid`
    grown by `pad` (m), and the reaches linked to them, on the coordinate
    system of the streams files. A reach that forks is cut to one line
    (main_stem). Returns the number of reaches."""
    import geopandas as gpd
    import pandas as pd
    import shapely
    from shapely.geometry import box
    base = base or GEOGLOWS
    vsrc = f"{base}/hydrography-global/vpu-boundaries.gpkg"
    # the sides of the box bend on another coordinate system: carry points along them
    dom = shapely.segmentize(box(grid.x0 - pad, grid.y0 - pad, grid.x1 + pad, grid.y1 + pad),
                             max(grid.x1 - grid.x0, grid.y1 - grid.y0) / 64.0)

    def vpus_at(geom, crs):
        vb = _read_box(vsrc, geom, crs)
        if "VPU" not in vb.columns:
            raise PrepError(f"GEOGLOWS streams: {vsrc} has no column VPU")
        if vb.crs is None:
            raise PrepError(f"GEOGLOWS streams: {vsrc} has no coordinate system")
        there = _on(geom, crs, vb.crs)
        return sorted(str(v) for v, g in zip(vb["VPU"], vb.geometry)
                      if g is not None and g.intersects(there))

    def read(vpu, geom, crs):
        src = f"{base}/hydrography/vpu={vpu}/streams_{vpu}.gpkg"
        g = _read_box(src, geom, crs)
        for f in STREAM_FIELDS:
            if f not in g.columns:
                raise PrepError(f"GEOGLOWS streams: {src} has no column {f}")
        if g.crs is None:
            raise PrepError(f"GEOGLOWS streams: {src} has no coordinate system")
        systems[vpu] = g.crs
        for f in STREAM_FIELDS[:2]:
            if len(g) and not pd.api.types.is_integer_dtype(g[f]):
                raise PrepError(f"GEOGLOWS streams: {f} of {src} is not a column of whole "
                                f"numbers")
        return g[list(STREAM_FIELDS) + ["geometry"]].assign(VPU=vpu)

    def one_crs():
        crs = list(systems.values())
        if any(c != crs[0] for c in crs):
            raise PrepError(f"GEOGLOWS streams: the streams files of VPU "
                            f"{', '.join(sorted(systems))} are not on one coordinate system")
        return crs[0]

    at_dom = vpus_at(dom, grid.crs)
    if not at_dom:
        raise PrepError("GEOGLOWS streams: no VPU of the model holds the domain")
    firsts, systems = [], {}
    for vpu in at_dom:
        log(f"GEOGLOWS streams: the reaches of VPU {vpu} at the domain")
        g = read(vpu, dom, grid.crs)
        here = _on(dom, grid.crs, g.crs)
        firsts.append(g[[s is not None and s.intersects(here) for s in g.geometry]])
    crs = one_crs()
    first = pd.concat([f for f in firsts if len(f)] or firsts[:1], ignore_index=True)
    vpus, forked, free, cut, out = at_dom, [], [], [], None
    if len(first):
        here = _on(dom, grid.crs, crs)
        tol = pad * here.length / dom.length         # pad in the units of the streams files
        # a neighbour touches an end of a reach, which lies within that reach's bounds;
        # it can be in the file of the next VPU
        b = first.total_bounds
        around = box(b[0] - tol, b[1] - tol, b[2] + tol, b[3] + tol)
        vpus = sorted(set(at_dom) | set(vpus_at(around, crs)))
        frames = [read(vpu, around, crs) for vpu in vpus]
        one_crs()
        g2 = pd.concat([f for f in frames if len(f)],
                       ignore_index=True).drop_duplicates("LINKNO")
        ids, downs = set(first["LINKNO"]), set(first["DSLINKNO"])
        by = dict(zip(g2["LINKNO"], g2.geometry))
        above = {}
        for i, d in zip(g2["LINKNO"], g2["DSLINKNO"]):
            if d != i:
                above.setdefault(d, []).append(by[i])
        out = g2[[i in ids or i in downs or d in ids
                  for i, d in zip(g2["LINKNO"], g2["DSLINKNO"])]]
        lines = []
        for i, d, s in zip(out["LINKNO"], out["DSLINKNO"], out.geometry):
            line, rest, kind = main_stem(s, by.get(d) if d != i else None, above.get(i, ()),
                                         tol, f"GEOGLOWS reach {i}")
            if kind is not None:
                (forked if kind == "linked" else free).append(int(i))
                if rest.intersects(here):
                    cut.append(int(i))
            lines.append(line)
        out = out.set_geometry(gpd.GeoSeries(lines, index=out.index, crs=crs))
    tmp = _tmp(path)
    try:
        if out is not None:
            gpd.GeoDataFrame(out, geometry="geometry", crs=crs).to_file(tmp, driver="GPKG")
        else:
            tmp.write_bytes(b"")               # the model holds no reach here: an empty file
    except Exception as e:
        tmp.unlink(missing_ok=True)
        raise PrepError(f"--data {path.parent}: writing {path.name} failed: {e}")
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    n = 0 if out is None else len(out)
    _put(path, tmp, request=streams_request(grid, pad), source=base, vpus=vpus, reaches=n,
         forked=sorted(forked), forked_free=sorted(free), cut_at_domain=sorted(cut),
         crc=_crc(tmp, "GEOGLOWS streams"), downloaded=_today(), credit=GEOGLOWS_CREDIT)
    return n


def check_streams(path, grid, pad):
    """The record of a streams file, if it was made for this request and the
    file is the one written then; else stop."""
    what = "GEOGLOWS streams"
    rec = _read_record(path, what)
    if rec.get("request") != streams_request(grid, pad):
        raise PrepError(f"{what} {path}: downloaded for another grid or --snap "
                        f"({rec.get('request')}); run again with --download")
    if type(rec.get("reaches")) is not int or rec["reaches"] < 0:
        raise PrepError(f"{what} {path}: its record has no count of reaches; run again with "
                        f"--download")
    for k in ("forked", "forked_free", "cut_at_domain"):
        if not (isinstance(rec.get(k), list) and all(type(i) is int for i in rec[k])):
            raise PrepError(f"{what} {path}: its record has no list '{k}'; run again with "
                            f"--download")
    if not (isinstance(rec.get("vpus"), list) and rec["vpus"]
            and all(isinstance(v, str) for v in rec["vpus"])
            and isinstance(rec.get("source"), str)):
        raise PrepError(f"{what} {path}: its record has no VPU or no address; run again with "
                        f"--download")
    _whole_record(rec, path, what, _crc)
    return rec


# ---------------------------------------------------------------- HUC-8 of a site

def huc8_of(bounds, log=print, url=None):
    """[(HUC-8, name)] of the USGS Watershed Boundary Dataset subbasins that
    meet the box bounds = (lon0, lat0, lon1, lat1), sorted. A box the size
    of a site meets a few, far below the service's limit of one answer."""
    q = {"geometry": ",".join(repr(float(v)) for v in bounds),
         "geometryType": "esriGeometryEnvelope", "inSR": 4326,
         "spatialRel": "esriSpatialRelIntersects", "outFields": "huc8,name",
         "returnGeometry": "false", "f": "json"}
    raw = _open((url or WBD) + "?" + urllib.parse.urlencode(q))
    try:
        doc = json.loads(raw)
        feats = doc["features"]
        found = sorted((str(f["attributes"]["huc8"]), str(f["attributes"]["name"]))
                       for f in feats)
    except (ValueError, KeyError, TypeError):
        raise PrepError(f"USGS Watershed Boundary Dataset: the answer has no list of subbasins "
                        f"({raw[:200]!r})")
    for huc, _ in found:
        if not (len(huc) == 8 and huc.isdigit()):
            raise PrepError(f"USGS Watershed Boundary Dataset: '{huc}' is not a HUC-8")
    return found


# ---------------------------------------------------------------- Iowa DNR depth grids

class _RangeFile(io.RawIOBase):
    """A file on a web server read with range requests, for zipfile."""

    def __init__(self, url):
        self.url, self.pos, self.fetched = url, 0, 0
        try:
            req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": AGENT})
            with urllib.request.urlopen(req, timeout=120) as r:
                self.size = int(r.headers.get("Content-Length") or -1)
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                raise PrepError(f"no file at {url} (HTTP {e.code})")
            raise PrepError(f"download from {url} failed: {e}")
        except (urllib.error.URLError, OSError, ValueError, http.client.HTTPException) as e:
            raise PrepError(f"download from {url} failed: {e}")
        if self.size <= 0:
            raise PrepError(f"download from {url} failed: the server gives no length")

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        pos = offset if whence == 0 else (self.pos if whence == 1 else self.size) + offset
        if pos < 0:
            raise ValueError(f"seek before the start of {self.url}")
        self.pos = pos
        return self.pos

    def _range(self, first, last):
        req = urllib.request.Request(self.url, headers={
            "User-Agent": AGENT, "Range": f"bytes={first}-{last}"})
        with urllib.request.urlopen(req, timeout=300) as r:
            if r.status != 206:
                raise PrepError(f"download from {self.url} failed: the server does not "
                                f"answer range requests (HTTP {r.status})")
            got = r.headers.get("Content-Range")
            if got is not None and got.split("/")[0].split() != ["bytes", f"{first}-{last}"]:
                raise PrepError(f"download from {self.url} failed: asked for bytes "
                                f"{first}-{last}, the answer is '{got}'")
            return r.read()

    def readinto(self, b):
        if self.pos >= self.size or len(b) == 0:
            return 0
        last = min(self.pos + len(b), self.size) - 1
        want = last - self.pos + 1
        for left in range(TRIES - 1, -1, -1):
            try:
                data = self._range(self.pos, last)
                fault = None if len(data) == want else f"{len(data)} bytes of {want} came"
            except (urllib.error.URLError, OSError, ValueError,
                    http.client.HTTPException) as e:
                fault = str(e)
            if fault is None:
                break
            if left == 0:
                raise PrepError(f"download from {self.url} failed {TRIES} times at byte "
                                f"{self.pos}: {fault}")
            time.sleep(RETRY_WAIT)
        b[:want] = data
        self.pos += want
        self.fetched += want
        return want


def depth_member(huc, event):
    return f"{huc}_{DNR_EVENTS[event]}.jp2"


def depth_request(huc, event, zip_url):
    return {"source": "iowa-dnr-2d-ble", "huc8": huc, "event": event, "zip": zip_url,
            "member": depth_member(huc, event)}


def download_depth(huc, event, path, zip_url=None, log=print):
    """Take the depth raster of one flood out of the HUC's zip into `path`."""
    zip_url = zip_url or DNR_ZIP.format(huc=huc)
    member = depth_member(huc, event)
    try:
        src = _RangeFile(zip_url)
    except PrepError as e:
        if "no file at" in str(e):
            raise PrepError(f"Iowa DNR publishes no depth grids for HUC {huc}: {e}")
        raise
    tmp = _tmp(path)
    try:
        with zipfile.ZipFile(io.BufferedReader(src, BLOCK)) as z:
            names = z.namelist()
            if member not in names:
                raise PrepError(f"Iowa DNR depth grids of HUC {huc}: no {member} in {zip_url}; "
                                f"it holds {', '.join(names)}")
            info = z.getinfo(member)
            log(f"Iowa DNR depth grid {member}: {info.compress_size / 1e6:.0f} MB to download")
            try:
                out = open(tmp, "wb")
            except OSError as e:
                raise PrepError(f"--data {path.parent}: {e}")
            with z.open(member) as zin, out:
                while True:
                    chunk = zin.read(BLOCK)        # zipfile checks the member's checksum
                    if not chunk:
                        break
                    try:
                        out.write(chunk)
                    except OSError as e:
                        raise PrepError(f"--data {path.parent}: {e}")
    except (zipfile.BadZipFile, zlib.error, EOFError, NotImplementedError, RuntimeError,
            OSError, ValueError) as e:
        tmp.unlink(missing_ok=True)
        raise PrepError(f"Iowa DNR depth grids of HUC {huc}: {zip_url} did not read as a zip "
                        f"with a whole {member} ({e})")
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    _put(path, tmp, request=depth_request(huc, event, zip_url), size=info.file_size,
         crc=info.CRC, downloaded=_today(), credit=DNR_CREDIT)


def check_depth(path, huc, event, zip_url=None):
    """The record of a depth raster, if it is the one asked for and the file
    is whole (its size and checksum are those of the zip's member)."""
    what = "Iowa DNR depth grid"
    zip_url = zip_url or DNR_ZIP.format(huc=huc)
    rec = _read_record(path, what)
    if rec.get("request") != depth_request(huc, event, zip_url):
        raise PrepError(f"{what} {path}: downloaded for another request "
                        f"({rec.get('request')}); run again with --download")
    try:
        size = path.stat().st_size
    except OSError as e:
        raise PrepError(f"{what} {path}: {e}")
    if size != rec.get("size"):
        raise PrepError(f"{what} {path}: {size} bytes, its record says {rec.get('size')}; run "
                        f"again with --download")
    _whole_record(rec, path, what, _crc)
    return rec
