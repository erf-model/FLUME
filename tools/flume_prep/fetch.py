"""Downloads from public US services, each written once into a data directory.

- USGS 3D Elevation Program (3DEP), bare-earth elevation through its
  ImageServer, on the coordinate system of the run (public domain);
- MRLC National Land Cover Database (NLCD), land-cover classes through the
  MRLC GeoServer WCS, on its own Albers grid of 30 m (public domain);
- NRCS Soil Survey Geographic Database (SSURGO), map-unit polygons and the
  texture of their surface horizons through Soil Data Access (public domain).

The services are live, so a later download can differ from an earlier one;
each file holds what the service gave on the day (rasters.txt records it).
Only the standard library is used for the requests.
"""
import hashlib
import http.client
import json
import math
import urllib.error
import urllib.parse
import urllib.request

import numpy as np

from .files import temporary, tmp_path
from .grid import PrepError

DEM_URL = ("https://elevation.nationalmap.gov/arcgis/rest/services/"
           "3DEPElevation/ImageServer/exportImage")
DEM_MAX_PIXELS = 8000      # maxImageWidth and maxImageHeight of the service
NLCD_URL = "https://www.mrlc.gov/geoserver/mrlc_download/wcs"
NLCD_YEARS = (2001, 2004, 2006, 2008, 2011, 2013, 2016, 2019, 2021)
NLCD_CRS = 5070            # CONUS Albers, NAD83
NLCD_CELL = 30.0
SDA_URL = "https://sdmdataaccess.sc.egov.usda.gov/Tabular/post.rest"
SDA_CHUNK = 400            # map units per texture query
AGENT = "flume-prep/1"


def _open(url, data=None, timeout=300, headers=None, content_type="application/json"):
    try:
        req = urllib.request.Request(url, data=data,
                                     headers={"User-Agent": AGENT, **(headers or {})})
        if data is not None:
            req.add_header("Content-Type", content_type)
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.read()
    except (urllib.error.URLError, OSError, ValueError, http.client.HTTPException) as e:
        raise PrepError(f"download from {url.split('?')[0]} failed: {e}")


def epsg_of(crs):
    from pyproj import CRS
    code = CRS.from_user_input(crs).to_epsg()
    if code is None:
        raise PrepError(f"--crs {crs}: the downloads need a coordinate system with an EPSG code")
    return code


def record_path(path):
    return path.with_name(path.name + ".request.json")


def request_hash(request):
    """8 hex digits of the SHA-1 of `request` as JSON, for a file name."""
    return hashlib.sha1(json.dumps(request, sort_keys=True,
                                   default=str).encode()).hexdigest()[:8]


def record(path, grid, **request):
    """Write, beside a download, the grid and the request it was made for."""
    with open(record_path(path), "w") as f:
        json.dump({"grid": grid.fields(), "request": request}, f, indent=1)


def _commit(part, path):
    """Rename the complete download `part` to `path`. Its old record goes
    first: a run that stops before record() leaves the new file with none."""
    record_path(path).unlink(missing_ok=True)
    part.replace(path)


def check_record(path, grid, what, **request):
    """Stop unless `path` was downloaded by --download for this grid and request.

    A file left in --data by a run on another grid, another year or another
    DEM cell would otherwise be read as if it were this one.
    """
    rp = record_path(path)
    try:
        with open(rp) as f:
            rec = json.load(f)
    except (OSError, ValueError):
        raise PrepError(f"{what} {path}: no record of its download ({rp.name}); "
                        f"run again with --download")
    if not grid.same_as(rec.get("grid", {})) or rec.get("request") != request:
        raise PrepError(f"{what} {path}: downloaded for another grid or request "
                        f"({rec.get('grid')}, {rec.get('request')}); run again with --download")


def _write_part(part, path, write, mode):
    """Write `part` with write(file), then rename it to `path` (_commit); on
    a failure remove it and leave `path` and its record as they were."""
    try:
        with open(part, mode) as f:
            write(f)
        _commit(part, path)
    finally:
        part.unlink(missing_ok=True)


def tiles(n, most):
    """Split n pixels into runs of at most `most`: a list of (start, count)."""
    if n < 1 or most < 1:
        raise PrepError(f"tiles: {n} pixels in runs of {most}")
    return [(s, min(most, n - s)) for s in range(0, n, most)]


def dem_3dep(grid, dem_cell, path, log=print):
    """Bare earth (m, NAVD88 in the conterminous US) over the grid, cells of dem_cell.

    The grid cell must be a whole multiple of dem_cell, so that the bed is
    the mean of whole DEM cells (terrain.bed_from_raster). The service is
    asked for tiles of at most 8000 x 8000 cells, joined into one GeoTIFF on
    the coordinate system of the run, its corner at the grid's corner.
    """
    k = grid.cell / dem_cell
    if not math.isfinite(k) or k < 1.0 - 1e-9 or abs(k - round(k)) > 1e-9:
        raise PrepError(f"--dem-cell {dem_cell:g}: the grid cell {grid.cell:g} m must be a "
                        f"whole multiple of it")
    k = int(round(k))
    code = epsg_of(grid.crs)
    nx, ny = grid.nx * k, grid.ny * k
    parts = [(a, b) for a in tiles(ny, DEM_MAX_PIXELS) for b in tiles(nx, DEM_MAX_PIXELS)]
    with temporary(path) as part:
        _dem_tiles(part, parts, grid, dem_cell, code, nx, ny, log)
        _commit(part, path)
    record(path, grid, source="3dep", dem_cell=dem_cell)


def _dem_tiles(part, parts, grid, dem_cell, code, nx, ny, log):
    """The tiles of dem_3dep, each written into `part` as it comes, so that
    memory holds one tile."""
    import rasterio
    from rasterio.io import MemoryFile
    from rasterio.transform import from_origin
    from rasterio.windows import Window
    with rasterio.open(part, "w", driver="GTiff", width=nx, height=ny, count=1,
                       dtype="float32", crs=f"EPSG:{code}", nodata=np.nan, tiled=True,
                       BIGTIFF="IF_SAFER",
                       transform=from_origin(grid.x0, grid.y1, dem_cell, dem_cell)) as w:
        for n, ((r0, nr), (c0, nc)) in enumerate(parts):
            x0 = grid.x0 + c0 * dem_cell
            y1 = grid.y1 - r0 * dem_cell
            x1, y0 = x0 + nc * dem_cell, y1 - nr * dem_cell
            q = {"bbox": f"{x0!r},{y0!r},{x1!r},{y1!r}", "bboxSR": code, "imageSR": code,
                 "size": f"{nc},{nr}", "format": "tiff", "pixelType": "F32",
                 "interpolation": "RSP_BilinearInterpolation", "f": "image"}
            log(f"3DEP tile {n + 1} of {len(parts)}: {nc} x {nr} cells of {dem_cell:g} m")
            raw = _open(DEM_URL + "?" + urllib.parse.urlencode(q))
            try:
                with MemoryFile(raw) as mem, mem.open() as r:
                    t, a, nodata = r.transform, r.read(1), r.nodata
            except rasterio.errors.RasterioIOError:
                raise PrepError(f"3DEP tile {n + 1}: the service did not return a GeoTIFF "
                                f"({raw[:200]!r})")
            if (a.shape != (nr, nc) or abs(t.c - x0) > 1e-6 * dem_cell
                    or abs(t.f - y1) > 1e-6 * dem_cell or abs(t.a - dem_cell) > 1e-9 * dem_cell
                    or abs(t.e + dem_cell) > 1e-9 * dem_cell):
                raise PrepError(f"3DEP tile {n + 1}: {a.shape} cells from ({t.c}, {t.f}) of "
                                f"{t.a} m, not {(nr, nc)} from ({x0}, {y1}) of {dem_cell} m")
            a = a.astype(np.float32)
            if nodata is not None:
                a[a == nodata] = np.nan
            w.write(a, 1, window=Window(c0, r0, nc, nr))


def _bounds_in(grid, code, pad):
    """The grid's bounds in EPSG `code`, edges densified, `pad` metres added."""
    from pyproj import Transformer
    t = Transformer.from_crs(grid.crs, code, always_xy=True)
    x0, y0, x1, y1 = t.transform_bounds(grid.x0, grid.y0, grid.x1, grid.y1, densify_pts=41)
    return x0 - pad, y0 - pad, x1 + pad, y1 + pad


def nlcd(grid, year, path, log=print):
    """NLCD land cover of `year` over the grid and 2 cells of 30 m around it."""
    if year not in NLCD_YEARS:
        raise PrepError(f"--nlcd-year {year}: must be one of {', '.join(map(str, NLCD_YEARS))}")
    x0, y0, x1, y1 = _bounds_in(grid, NLCD_CRS, 2 * NLCD_CELL)
    q = [("service", "WCS"), ("version", "2.0.1"), ("request", "GetCoverage"),
         ("coverageId", f"mrlc_download__NLCD_{year}_Land_Cover_L48"),
         ("subset", f"X({x0:.1f},{x1:.1f})"), ("subset", f"Y({y0:.1f},{y1:.1f})"),
         ("format", "image/geotiff")]
    log(f"NLCD {year}: {x1 - x0:.0f} x {y1 - y0:.0f} m of EPSG:{NLCD_CRS}")
    raw = _open(NLCD_URL + "?" + urllib.parse.urlencode(q))
    if not raw.startswith((b"II*\x00", b"MM\x00*", b"II+\x00", b"MM\x00+")):
        raise PrepError(f"NLCD {year}: the service did not return a GeoTIFF ({raw[:200]!r})")
    _write_part(tmp_path(path), path, lambda f: f.write(raw), "wb")
    record(path, grid, source="nlcd", year=year)


def _sda(query):
    body = json.dumps({"format": "JSON+COLUMNNAME", "query": query}).encode()
    raw = _open(SDA_URL, data=body)
    try:
        table = json.loads(raw).get("Table", [])
    except ValueError:
        raise PrepError(f"Soil Data Access: the answer is not JSON ({raw[:200]!r})")
    if not table:
        return []
    head = table[0]
    return [dict(zip(head, r)) for r in table[1:]]


def ssurgo(grid, path, log=print):
    """SSURGO map units over the grid and 2 cells around it, with their soil keys.

    Writes a GeoJSON in longitude and latitude (WGS 84) with, for each map
    unit polygon, its mukey and the key, component name and percentage of
    its dominant component (soil.dominant_keys).
    """
    from shapely import wkt
    from shapely.geometry import box, mapping
    from .soil import dominant_keys
    x0, y0, x1, y1 = _bounds_in(grid, 4326, 0.0)
    # 2 grid cells, in degrees at this latitude, rounded up
    pad = 2.0 * grid.cell / 111000.0 / max(math.cos(math.radians(max(abs(y0), abs(y1)))), 0.1)
    aoi = box(x0 - pad, y0 - pad, x1 + pad, y1 + pad).wkt
    log("SSURGO: map unit polygons from Soil Data Access")
    rows = _sda(f"SELECT P.mukey AS mukey, P.mupolygongeo.STIntersection("
                f"geometry::STGeomFromText('{aoi}', 4326)).STAsText() AS wkt "
                f"FROM mupolygon P WHERE P.mupolygongeo.STIntersects("
                f"geometry::STGeomFromText('{aoi}', 4326)) = 1")
    if not rows:
        raise PrepError("SSURGO: no map unit over the grid (outside the survey?)")
    keys = sorted({str(r["mukey"]) for r in rows})
    bad = [k for k in keys if not k.isdigit()]
    if bad:   # the keys go into the next query, so only whole numbers are taken
        raise PrepError(f"SSURGO: map unit keys that are not whole numbers: {bad[:5]}")
    comps = []
    for s in range(0, len(keys), SDA_CHUNK):
        part = ",".join(keys[s:s + SDA_CHUNK])
        comps += _sda("SELECT c.mukey AS mukey, c.cokey AS cokey, c.comppct_r AS comppct_r, "
                      "c.compname AS compname, tg.texdesc AS texdesc, tx.texcl AS texcl "
                      "FROM component c LEFT JOIN chorizon ch ON ch.cokey = c.cokey "
                      "AND ch.hzdept_r = 0 LEFT JOIN chtexturegrp tg ON tg.chkey = ch.chkey "
                      "AND tg.rvindicator = 'Yes' LEFT JOIN chtexture tx "
                      f"ON tx.chtgkey = tg.chtgkey WHERE c.mukey IN ({part})")
    dom = dominant_keys(comps)
    feats = []
    for r in rows:
        g = wkt.loads(r["wkt"])
        if g.is_empty or g.area == 0.0:
            continue
        mk = str(r["mukey"])
        key, name, pct = dom.get(mk, ("none", "", 0))
        feats.append({"type": "Feature", "geometry": mapping(g),
                      "properties": {"mukey": mk, "key": key, "compname": name,
                                     "comppct": pct}})
    _write_part(tmp_path(path), path, lambda f: json.dump({"type": "FeatureCollection",
                                                           "features": feats}, f), "w")
    record(path, grid, source="ssurgo")
