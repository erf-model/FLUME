#!/usr/bin/env python3
"""Write the Las Flores Canyon case: the Eaton Fire scar under the storm of
13-14 February 2025 and under the 2-year design storm (README.md).

    prepare_las_flores.py --data DIR --out DIR [--download]

--data holds the downloads; with --download the script fetches what is
missing there (open US public data, about 1.5 GB with MRMS). Without it
every file must already be there. --out receives the case:

  * bed.asc, manning.asc (tools/prepare_rasters.py from USGS 3DEP and NLCD
    2021 with manning_nlcd.csv of this folder);
  * conductivity.asc, suction.asc, deficit.asc: Green-Ampt soil of each
    SSURGO map unit (below);
  * capacity.asc: canopy store, 0 mm in the basin and HOLD_MM outside it,
    so that only the basin's rain reaches the ground (below);
  * severity.asc (tools/prepare_burn.py --source barc) and burn_table;
  * rain_<name>/ or rain_<name>.txt and rain_<name>.inputs for the four
    rains (RAINS);
  * case.inputs (grids, gauges), case.txt (sources and numbers).

Soil. For each SSURGO map unit of the grid, the components and the
texture of their surface horizon come from Soil Data Access. A component
with no surface horizon (rock outcrop, urban land, pits, dams) takes no
water: conductivity 0. A soil component takes the Green-Ampt conductivity
and suction of its texture class in Table 4-7 of the EPA SWMM Hydrology
Reference Manual (Rossman and Huber 2016, from Rawls et al. 1983); words
of coarse fragments (gravelly, cobbly, ...) are dropped from the texture.
The deficit of a soil component is that of field capacity, the standard
of the Los Angeles County Hydrology Manual (2006, Sec. 6.2): its porosity
less its water content at 1/3 bar, both of the whole soil of the surface
horizon. SSURGO gives the bulk density rho_b of the fine earth (< 2 mm)
and the water at 1/3 bar as a percentage of the whole soil, so the
porosity is (1 - rho_b / 2.65)(1 - fragments), with the volume fraction of
coarse fragments of the horizon (chfrags; none listed counts as 0).

The map unit takes the mean over its components weighted by their
percentages: conductivity and deficit over all of them, rock counting as
0 for both; suction over the soil components. A cell of soil fraction a,
whose soil has conductivity K and suction times deficit M, then takes
a K (1 + a M / F) at a cell-mean depth F infiltrated: the Green-Ampt
capacity of its soil, a K (1 + M / F_soil) with F_soil = F / a. This
holds where the rock's runoff reaches soil in the same cell.

Basin. The cells that drain to OUTLET (the Las Flores debris basin, WERT
site LFC-03) on the D8 directions of the bed after a priority flood
(Barnes, Lehman and Mulla 2014); the outlet is snapped to the cell of
largest drainage area in the square of half-width SNAP_M around it (up to
SNAP_M times sqrt 2 away on the diagonal); the snapped cell must drain at
least MIN_BASIN_KM2, so a window that misses the channel fails. The basin
must not touch the edge.

Rain on the basin only. A canopy store of HOLD_MM mm on every cell outside
the basin keeps all the rain that falls there (the largest storm here is
far below it), and none inside, so the rain grids can stay uniform or on
MRMS cells. The water balance counts that rain as intercepted.

Needs numpy, rasterio, pyproj, shapely and the tools of the repository.
"""
import argparse
import csv
import datetime as dt
import heapq
import io
import json
import math
import re
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TOOLS = REPO / "tools"

CRS = "EPSG:26911"                 # UTM zone 11N, NAD83
X0, Y0, NX, NY, CELL = 395900.0, 3784950.0, 180, 490, 5.0
OUTLET = (396175.3, 3785108.7)     # WERT LFC-03, Las Flores debris basin (34.201829, -118.126924)
CROSSING = (396082.0, 3785255.2)   # WERT LFC-01, road crossing (34.203140, -118.127954)
SNAP_M = 40.0
MIN_BASIN_KM2 = 0.5                # the snapped outlet must drain at least this
# The runs start at the lower face of the grid row through CROSSING: water
# leaves across that side, so FLUME's out_south is the exact discharge
# through the valley at the crossing. The rows below it (the debris basin)
# serve only to find the basin.
HOLD_MM = 1.0e5                    # canopy store outside the basin, mm

START = dt.datetime(2025, 2, 13, 18, 0)   # UTC, time 0 of the February runs
END = dt.datetime(2025, 2, 14, 3, 0)      # UTC, end of their rain and of the run
DESIGN_HOURS = 1                          # 2-year storm of DESIGN_HOURS h, run for twice that

# EPA SWMM Hydrology Reference Manual Vol. I (EPA/600/R-15/162A, 2016),
# Table 4-7 (Rawls et al. 1983): suction head (in) and conductivity (in/h).
RAWLS = {
    "sand": (1.95, 4.74), "loamy sand": (2.41, 1.18), "sandy loam": (4.33, 0.43),
    "loam": (3.50, 0.13), "silt loam": (6.57, 0.26), "sandy clay loam": (8.60, 0.06),
    "clay loam": (8.22, 0.04), "silty clay loam": (10.75, 0.04), "sandy clay": (9.41, 0.02),
    "silty clay": (11.50, 0.02), "clay": (12.45, 0.01),
}
INCH = 25.4
FRAGMENTS = re.compile(r"\b(very|extremely)?\s*(gravelly|cobbly|stony|bouldery|channery|flaggy|"
                       r"cherty|shaly|slaty|rocky|paragravelly)\b\s*")
PARTICLE_DENSITY = 2.65            # g/cm3, for porosity from bulk density

# K = 0.677 I^-0.102 (I in in/h) of the LA County Hydrology Manual (2006),
# Eq. 6.3.3, at the basin's peak 15-minute MRMS intensity (README.md).
BURN_K = 0.75

SBS_SERVICE = ("https://imagery.geoplatform.gov/iipp/rest/services/Fire_Aviation/"
               "USFS_EDW_BAER_SoilBurnSeverityClassification/ImageServer")
SBS_ITEM = 3894                    # eaton_ca3419211810520250108_sbs
SBS_BOX = (393334.2776, 3781232.6936, 406633.2776, 3788920.6936)   # the item's extent, EPSG:26911
SBS_SIZE = (429, 248)              # its 31 m cells
DEM_SERVICE = "https://elevation.nationalmap.gov/arcgis/rest/services/3DEPElevation/ImageServer/exportImage"
SDA = "https://sdmdataaccess.sc.egov.usda.gov/Tabular/post.rest"
HADS = "https://mesonet.agron.iastate.edu/cgi-bin/request/hads.py"
# LA County ALERT gauges through the NWS HADS feed archived by the Iowa
# Environmental Mesonet: (id, name, SHEF code of the accumulated rain).
GAUGES = (("EATC1", "Eaton Canyon ALERT 343", "PCIRRZZ"),
          ("DVLC1", "Devils Gate Dam ALERT 337", "PCIRRZZ"))
RAINS = ("mrms", "eatc1", "dvlc1", "design2yr")


def fail(msg):
    sys.exit(f"prepare_las_flores.py: {msg}")


def run(cmd):
    print("+", " ".join(str(c) for c in cmd), flush=True)
    r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True)
    if r.returncode:
        fail(f"{Path(str(cmd[1])).name} failed:\n{r.stdout}{r.stderr}")
    return r.stdout


def fetch(url, data=None, headers=None, tries=4, timeout=180):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=headers or {})
            return urllib.request.urlopen(req, timeout=timeout).read()
        except Exception as e:  # noqa: BLE001 - retried, then reported
            if k == tries - 1:
                fail(f"download from {url.split('?')[0]} failed: {e}")
            time.sleep(5 * (k + 1))


# ---------------------------------------------------------------- grids

def read_asc(path):
    import numpy as np
    head = {}
    with open(path) as f:
        while True:
            pos = f.tell()
            line = f.readline()
            key = line.split()[0].lower() if line.split() else ""
            if key in ("ncols", "nrows", "xllcorner", "yllcorner", "cellsize", "nodata_value"):
                head[key] = float(line.split()[1])
            else:
                f.seek(pos)
                break
        a = np.loadtxt(f, ndmin=2)
    if a.shape != (int(head["nrows"]), int(head["ncols"])):
        fail(f"{path}: {a.shape} values for {int(head['nrows'])} x {int(head['ncols'])}")
    return a[::-1].copy(), head            # row 0 = south


def write_asc(path, a, fmt="%.4f"):
    """a with row 0 = south, on the run grid."""
    import numpy as np
    with open(path, "w") as f:
        f.write(f"ncols {NX}\nnrows {NY}\nxllcorner {X0}\nyllcorner {Y0}\ncellsize {CELL}\n")
        np.savetxt(f, a[::-1], fmt=fmt)


def priority_flood_basin(z, cell, outlet_ij, snap_cells):
    """Basin draining to the snapped outlet on D8 after a priority flood.

    z has row 0 = south. Each cell drains to the steepest of the neighbours
    the flood reached before it, so a filled flat drains along the order of
    the flood. Returns the mask, the snapped (j, i) and the drainage area in
    cells of every cell."""
    import numpy as np
    ny, nx = z.shape
    rank = np.full(z.shape, -1, dtype=np.int64)
    w = z.astype(float).copy()
    pq = []
    for j in range(ny):
        for i in range(nx):
            if j in (0, ny - 1) or i in (0, nx - 1):
                heapq.heappush(pq, (w[j, i], j, i))
                rank[j, i] = -2
    nb = ((-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1))
    order = []
    while pq:
        e, j, i = heapq.heappop(pq)
        rank[j, i] = len(order)
        order.append((j, i))
        for dj, di in nb:
            jj, ii = j + dj, i + di
            if 0 <= jj < ny and 0 <= ii < nx and rank[jj, ii] == -1:
                rank[jj, ii] = -2
                w[jj, ii] = max(w[jj, ii], e)
                heapq.heappush(pq, (w[jj, ii], jj, ii))
    rec = {}
    for j, i in order:
        best = None
        for dj, di in nb:
            jj, ii = j + dj, i + di
            if 0 <= jj < ny and 0 <= ii < nx and rank[jj, ii] < rank[j, i]:
                key = ((w[j, i] - w[jj, ii]) / (cell * math.hypot(dj, di)), -rank[jj, ii])
                if best is None or key > best[0]:
                    best = (key, jj, ii)
        if best:
            rec[(j, i)] = (best[1], best[2])
    acc = np.ones(z.shape)
    for j, i in reversed(order):
        if (j, i) in rec:
            acc[rec[(j, i)]] += acc[j, i]
    cj, ci = outlet_ij
    r = snap_cells
    sub = acc[cj - r:cj + r + 1, ci - r:ci + r + 1]
    a, b = np.unravel_index(int(sub.argmax()), sub.shape)
    oj, oi = cj - r + a, ci - r + b
    basin = np.zeros(z.shape, bool)
    basin[oj, oi] = True
    for j, i in order:          # a cell comes after its receiver in the flood order
        if (j, i) in rec and basin[rec[(j, i)]]:
            basin[j, i] = True
    return basin, (oj, oi), acc


# ---------------------------------------------------------------- soil

def texture_class(desc):
    """Rawls class of an SSURGO texture description, coarse fragments dropped."""
    if desc is None:
        return None
    t = FRAGMENTS.sub(" ", desc.lower())
    t = " ".join(t.replace("-", " ").split())
    t = {"coarse sandy loam": "sandy loam", "fine sandy loam": "sandy loam",
         "very fine sandy loam": "sandy loam", "loamy coarse sand": "loamy sand",
         "loamy fine sand": "loamy sand", "coarse sand": "sand", "fine sand": "sand"}.get(t, t)
    if t not in RAWLS:
        fail(f"texture '{desc}' has no class in Table 4-7 (RAWLS)")
    return t


def map_unit_soil(components):
    """Green-Ampt conductivity (mm/h), suction (mm) and field-capacity
    deficit of one map unit from its components: dicts with pct, texdesc,
    db (fine-earth bulk density, g/cm3), w3 (water at 1/3 bar, % of the
    whole soil) and frag (coarse fragments, % of the volume). Conductivity
    and deficit are means over all components with rock as 0, suction over
    the soil components (module docstring)."""
    total = sum(c["pct"] for c in components)
    if total <= 0:
        fail("a map unit with no component percentages")
    k = s = d = soil = 0.0
    for c in components:
        if c["texdesc"] is None and c["db"] is not None:
            fail("a component with a surface horizon but no texture")
        cls = texture_class(c["texdesc"])
        if cls is None:
            continue                 # rock outcrop, urban land, pits, dams: no infiltration
        if c["db"] is None or c["w3"] is None:
            fail(f"component of texture '{c['texdesc']}' has no bulk density or 1/3-bar water")
        psi, ks = RAWLS[cls]
        k += c["pct"] * ks * INCH
        s += c["pct"] * psi * INCH
        if not 0.0 <= c["frag"] < 100.0:
            fail(f"component of texture '{c['texdesc']}' has {c['frag']} % coarse fragments")
        porosity = (1.0 - c["db"] / PARTICLE_DENSITY) * (1.0 - c["frag"] / 100.0)
        dc = porosity - c["w3"] / 100.0
        if not dc > 0.0:
            fail(f"component of texture '{c['texdesc']}' holds more water at 1/3 bar than its porosity")
        d += c["pct"] * dc
        soil += c["pct"]
    if soil == 0:
        return 0.0, None, None
    return k / total, s / soil, d / total


def sda_components(mukeys):
    q = ("SELECT c.mukey, c.cokey, c.compname, c.comppct_r, tg.texdesc, ch.dbthirdbar_r, "
         "ch.wthirdbar_r, (SELECT SUM(f.fragvol_r) FROM chfrags f WHERE f.chkey = ch.chkey) "
         "AS fragvol FROM component c "
         "LEFT JOIN chorizon ch ON ch.cokey = c.cokey AND ch.hzdept_r = 0 "
         "LEFT JOIN chtexturegrp tg ON tg.chkey = ch.chkey AND tg.rvindicator = 'Yes' "
         f"WHERE c.mukey IN ({','.join(repr(str(m)) for m in sorted(mukeys))}) "
         "ORDER BY c.mukey, c.comppct_r DESC, c.cokey")
    body = json.dumps({"query": q, "format": "JSON+COLUMNNAME"}).encode()
    t = json.loads(fetch(SDA, body, {"Content-Type": "application/json"}))["Table"]
    return [dict(zip(t[0], r)) for r in t[1:]]


# ---------------------------------------------------------------- rain

def window_peak(t, depth, window):
    """Largest mean rate (mm/h) over `window` s of a cumulative record
    depth(t) (mm) taken linear between records, and its start (s)."""
    import numpy as np
    t = np.asarray(t, float)
    c = np.maximum.accumulate(np.asarray(depth, float))
    best = (0.0, t[0])
    for a in np.concatenate([t, t - window]):
        if a < t[0] or a + window > t[-1]:
            continue
        v = (np.interp(a + window, t, c) - np.interp(a, t, c)) * 3600.0 / window
        if v > best[0]:
            best = (v, a)
    return best


def hyetograph(t, depth, t_end):
    """Held rates (mm/h) between records of a cumulative depth (mm): lines
    (time s, rate), the depth kept exactly. Times from 0; a record at 0 is
    added with the depth before the first record taken as 0 rain."""
    lines = []
    prev_t, prev_c = 0.0, None
    for ti, ci in zip(t, depth):
        if ti < 0 or ti > t_end:
            continue
        if prev_c is None:
            prev_t, prev_c = ti, ci
            if ti > 0:
                lines.append((0.0, 0.0))
            continue
        if ti > prev_t:
            lines.append((prev_t, max(ci - prev_c, 0.0) * 3600.0 / (ti - prev_t)))
            prev_t, prev_c = ti, max(ci, prev_c)
    lines.append((prev_t, 0.0))
    return lines


def read_hads(path, station, code):
    rows = []
    with open(path) as f:
        for r in csv.DictReader(f):
            if r["station"] == station and r.get(code) not in (None, "", "M"):
                when = dt.datetime.fromisoformat(r["utc_valid"])
                rows.append(((when - START).total_seconds(), float(r[code]) * INCH))
    if len(rows) < 10:
        fail(f"{path}: {len(rows)} records of {station} {code}")
    rows.sort()
    return [r[0] for r in rows], [r[1] for r in rows]


# ---------------------------------------------------------------- downloads

def fetch_dem(path):
    """3DEP 1 m bare earth over the grid, in tiles of 1000 x 1000 m (one
    request of the whole grid is refused by the service)."""
    import numpy as np
    import rasterio
    from rasterio.transform import from_origin
    nx, ny = int(NX * CELL), int(NY * CELL)
    z = np.full((ny, nx), np.nan, np.float32)
    for j0 in range(0, ny, 1000):
        for i0 in range(0, nx, 1000):
            w, h = min(1000, nx - i0), min(1000, ny - j0)
            top = Y0 + ny - j0
            q = dict(bbox=f"{X0 + i0},{top - h},{X0 + i0 + w},{top}", bboxSR=26911, imageSR=26911,
                     size=f"{w},{h}", format="tiff", pixelType="F32", noData="-9999",
                     interpolation="RSP_BilinearInterpolation", f="image")
            body = fetch(DEM_SERVICE + "?" + urllib.parse.urlencode(q))
            try:
                with rasterio.open(io.BytesIO(body)) as r:
                    a = r.read(1).astype(np.float32)
            except rasterio.errors.RasterioIOError:
                fail(f"3DEP tile is not a GeoTIFF: {body[:200]!r}")
            if a.shape != (h, w):
                fail(f"3DEP tile of {a.shape} for {h} x {w}")
            a[a <= -9000] = np.nan
            z[j0:j0 + h, i0:i0 + w] = a
    if np.isnan(z).any():
        fail("3DEP returned no data inside the grid")
    tmp = path.with_name(path.name + ".part")
    with rasterio.open(tmp, "w", driver="GTiff", width=nx, height=ny, count=1, dtype="float32",
                       crs=CRS, transform=from_origin(X0, Y0 + ny, 1, 1), compress="deflate") as d:
        d.write(z, 1)
    tmp.replace(path)


def fetch_sbs(path):
    q = dict(bbox=",".join(str(v) for v in SBS_BOX), bboxSR=26911, imageSR=26911,
             size=f"{SBS_SIZE[0]},{SBS_SIZE[1]}", format="tiff", pixelType="U8",
             interpolation="RSP_NearestNeighbor", noData=0, f="image",
             mosaicRule=json.dumps({"mosaicMethod": "esriMosaicLockRaster", "lockRasterIds": [SBS_ITEM]}))
    body = fetch(SBS_SERVICE + "/exportImage?" + urllib.parse.urlencode(q))
    import rasterio
    try:
        with rasterio.open(io.BytesIO(body)) as r:
            if (r.width, r.height) != SBS_SIZE:
                fail(f"severity raster of {r.width} x {r.height}, not {SBS_SIZE[0]} x {SBS_SIZE[1]}")
    except rasterio.errors.RasterioIOError:
        fail(f"the severity service sent no GeoTIFF: {body[:200]!r}")
    write_once(path, body)


def fetch_hads(path):
    q = [("network", "CA_DCP")] + [("stations", g[0]) for g in GAUGES] + [
        ("sts", "2025-02-13T00:00Z"), ("ets", "2025-02-15T00:00Z"), ("what", "txt"), ("delim", "comma")]
    body = fetch(HADS + "?" + urllib.parse.urlencode(q))
    head = body.split(b"\n", 1)[0].decode(errors="replace")
    if not head.startswith("station,utc_valid"):
        fail(f"the HADS archive sent no records: {body[:200]!r}")
    write_once(path, body)


def write_once(path, body):
    """Write a download whole or not at all (need() skips a file that exists)."""
    tmp = path.with_name(path.name + ".part")
    tmp.write_bytes(body)
    tmp.replace(path)


def need(path, download, how):
    if not path.exists():
        if not download:
            fail(f"{path} is missing: run with --download")
        how(path)
    return path


# ---------------------------------------------------------------- main

def main():
    import numpy as np
    import rasterio
    import rasterio.features
    from pyproj import Transformer
    from rasterio.transform import from_origin
    from shapely.geometry import shape
    from shapely.ops import transform as shp_transform

    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--data", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--download", action="store_true")
    a = p.parse_args()
    data, out = a.data.resolve(), a.out.resolve()
    if any(ch.isspace() for ch in str(out)):
        fail(f"--out {out}: the input files name it unquoted, so it must hold no spaces")
    data.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    here = Path(__file__).resolve().parent
    py = sys.executable
    grid = ["--crs", CRS, "--lower", X0, Y0, "--cells", NX, NY, "--cell", CELL]
    dl = ["--download"] if a.download else []

    # Bed, land cover and SSURGO polygons.
    dem = need(data / "dem_3dep_1m.tif", a.download, fetch_dem)
    run([py, TOOLS / "prepare_rasters.py", *grid, "--bed", dem, "--data", data / "landsoil", *dl,
         "--landcover", "nlcd", "--manning-table", here / "manning_nlcd.csv",
         "--soil", "ssurgo", "--soil-missing-key", "none", "--out", out / "rasters"])
    bed, _ = read_asc(out / "rasters" / "bed.asc")
    for f in ("bed.asc", "manning.asc"):
        (out / f).write_text((out / "rasters" / f).read_text())

    # Basin.
    oi, oj = int((OUTLET[0] - X0) // CELL), int((OUTLET[1] - Y0) // CELL)
    basin, (bj, bi), _ = priority_flood_basin(bed, CELL, (oj, oi), int(SNAP_M // CELL))
    if basin.sum() * CELL * CELL < MIN_BASIN_KM2 * 1e6:
        fail(f"the outlet snapped to a cell that drains {basin.sum() * CELL * CELL / 1e6:.4f} km2, "
             f"below {MIN_BASIN_KM2} km2: the window of SNAP_M misses the channel")
    if basin[0].any() or basin[-1].any() or basin[:, 0].any() or basin[:, -1].any():
        fail("the basin reaches the edge of the grid")
    area = basin.sum() * CELL * CELL

    # Soil of each map unit, on the cells whose centre is inside it.
    gj = json.loads((data / "landsoil" / "ssurgo.geojson").read_text())
    to_utm = Transformer.from_crs(4326, 26911, always_xy=True).transform
    shapes = []
    for f in gj["features"]:
        g = shape(f["geometry"])
        if max(abs(v) for v in g.bounds) <= 180:
            g = shp_transform(to_utm, g)
        shapes.append((g, int(f["properties"]["mukey"])))
    mukey = rasterio.features.rasterize(shapes, out_shape=(NY, NX), dtype="int64", fill=0,
                                        transform=from_origin(X0, Y0 + NY * CELL, CELL, CELL))[::-1]
    if (mukey == 0).any():
        fail("cells of the grid are in no SSURGO map unit")
    comps_file = data / "sda_components.json"
    keys = sorted({int(k) for k in np.unique(mukey)})
    if (not comps_file.exists() or sorted(json.loads(comps_file.read_text())["mukeys"]) != keys
            or any("fragvol" not in r for r in json.loads(comps_file.read_text())["rows"])):
        if not a.download:
            fail(f"{comps_file} is missing or for other map units: run with --download")
        comps_file.write_text(json.dumps({"mukeys": keys, "rows": sda_components(keys)}, indent=1))
    rows = json.loads(comps_file.read_text())["rows"]
    cokeys = [r["cokey"] for r in rows]
    if len(cokeys) != len(set(cokeys)):
        fail(f"{comps_file}: a component with two surface horizons or texture groups")
    soil = {}
    for k in keys:
        comps = [dict(pct=float(r["comppct_r"] or 0), texdesc=r["texdesc"],
                      db=None if r["dbthirdbar_r"] is None else float(r["dbthirdbar_r"]),
                      w3=None if r["wthirdbar_r"] is None else float(r["wthirdbar_r"]),
                      frag=float(r["fragvol"] or 0))
                 for r in rows if int(r["mukey"]) == k]
        if not comps:
            fail(f"map unit {k} has no components in Soil Data Access")
        soil[k] = map_unit_soil(comps)
    in_basin = {k: int((basin & (mukey == k)).sum()) for k in keys}
    soil_basin = [k for k in keys if in_basin[k] and soil[k][1] is not None]
    psi_b = sum(in_basin[k] * soil[k][1] for k in soil_basin) / sum(in_basin[k] for k in soil_basin)
    def_b = sum(in_basin[k] * soil[k][2] for k in soil_basin) / sum(in_basin[k] for k in soil_basin)
    cond = np.vectorize(lambda k: soil[k][0])(mukey)
    suction = np.vectorize(lambda k: psi_b if soil[k][1] is None else soil[k][1])(mukey)
    deficit = np.vectorize(lambda k: def_b if soil[k][2] is None else soil[k][2])(mukey)
    write_asc(out / "conductivity.asc", cond)
    write_asc(out / "suction.asc", suction)
    write_asc(out / "deficit.asc", deficit, "%.5f")
    write_asc(out / "capacity.asc", np.where(basin, 0.0, HOLD_MM), "%.1f")

    # Burn severity: BAER SBS codes 1-4 (unburned/very low, low, moderate,
    # high) to FLUME classes 0-3; 0 outside the fire perimeter.
    sbs = need(data / "eaton_sbs_utm11n.tif", a.download, fetch_sbs)
    (out / "sbs_class_map.csv").write_text("code,class\n0,0\n1,0\n2,1\n3,2\n4,3\n")
    run([py, TOOLS / "prepare_burn.py", *grid, "--severity", sbs, "--source", "barc",
         "--class-map", out / "sbs_class_map.csv", "--out", out / "burn"])
    (out / "severity.asc").write_text((out / "burn" / "burn_severity.asc").read_text())
    sev, _ = read_asc(out / "severity.asc")
    (out / "burn_table").write_text(
        "# Burn factors of the Las Flores case (README.md): conductivity times\n"
        f"# K = {BURN_K} (LA County Hydrology Manual 2006, Eq. 6.3.3, at the basin's\n"
        "# peak 15-minute MRMS intensity, 9.55 mm/h)\n"
        "# on moderate and high severity; Manning and canopy unchanged (no source).\n"
        "# class  conductivity  manning  canopy\n"
        f"1 1 1 1\n2 {BURN_K} 1 1\n3 {BURN_K} 1 1\n")

    # Rains. time 0 is START for the February runs, 0 for the design storm.
    T = (END - START).total_seconds()
    for prod in ("PrecipRate",):
        run([py, TOOLS / "prepare_rain.py", *grid, "--rain-cell", 100,
             "--start", f"{START:%Y-%m-%dT%H:%M}", "--end", f"{END:%Y-%m-%dT%H:%M}",
             "--product", prod, "--data", data / "mrms", *dl, "--out", out / "rain_mrms"])
    (out / "rain_mrms.inputs").write_text(
        "flume.rain.type = gridded\n"
        f"flume.rain.file = {out / 'rain_mrms' / 'rain' / 'index.txt'}\n"
        f"flume.rain.interpolation = step\nflume.stop_time = {T:.1f}\n")
    hads = need(data / "hads_feb2025.csv", a.download, fetch_hads)
    rain_info = {}
    for gid, name, code in GAUGES:
        t, c = read_hads(hads, gid, code)
        lines = hyetograph(t, c, T)
        with open(out / f"rain_{gid.lower()}.txt", "w") as f:
            f.write(f"# {name} ({gid}), NWS HADS via the Iowa Environmental Mesonet, "
                    f"time 0 = {START:%Y-%m-%dT%H:%M} UTC\n# time (s)  rate (mm/h)\n")
            for ti, r in lines:
                f.write(f"{ti:.0f} {r:.6g}\n")
        (out / f"rain_{gid.lower()}.inputs").write_text(
            "flume.rain.type = hyetograph\n"
            f"flume.rain.file = {out / f'rain_{gid.lower()}.txt'}\n"
            f"flume.rain.interpolation = step\nflume.stop_time = {T:.1f}\n")
        dep = sum(r * (t2 - t1) / 3600.0 for (t1, r), (t2, _) in zip(lines, lines[1:]))
        # Peaks of the rain the run holds: its own lines, not the 48 h record.
        lt = [x for x, _ in lines]
        lc = [0.0]
        for (t1, r), (t2, _) in zip(lines, lines[1:]):
            lc.append(lc[-1] + r * (t2 - t1) / 3600.0)
        rain_info[gid] = (dep, window_peak(lt, lc, 900)[0], window_peak(lt, lc, 1800)[0])
    pfds = data / "atlas14" / "pfds_las_flores.csv"
    if not pfds.exists() and not a.download:
        fail(f"{pfds} is missing: run with --download")
    lon, lat = Transformer.from_crs(26911, 4326, always_xy=True).transform(
        X0 + (np.nonzero(basin)[1].mean() + 0.5) * CELL, Y0 + (np.nonzero(basin)[0].mean() + 0.5) * CELL)
    pfds.parent.mkdir(exist_ok=True)
    where = ["--download", "--lat", f"{lat:.4f}", "--lon", f"{lon:.4f}"] if a.download else []
    run([py, TOOLS / "prepare_design_storm.py", "--pfds", pfds, *where, "--ari", 2, "--duration", DESIGN_HOURS, "--pattern", "nrcs",
         "--out", out / "rain_design2yr"])
    (out / "rain_design2yr.inputs").write_text(
        "flume.rain.type = hyetograph\n"
        f"flume.rain.file = {out / 'rain_design2yr' / 'hyetograph.txt'}\n"
        f"flume.rain.interpolation = step\nflume.stop_time = {2 * 3600 * DESIGN_HOURS:.1f}\n")

    # The run domain, from the row of the road crossing to the top of the
    # grid, and its gauge at the crossing.
    ox, oy = X0 + (bi + 0.5) * CELL, Y0 + (bj + 0.5) * CELL
    sj = int((CROSSING[1] - Y0) // CELL)
    if not bj < sj < NY:
        fail("the road crossing is not above the outlet of the basin")
    sec_area = basin[sj:].sum() * CELL * CELL
    (out / "case.inputs").write_text(
        f"flume.prob_lo = {X0} {Y0 + sj * CELL}\n"
        f"flume.prob_hi = {X0 + NX * CELL} {Y0 + NY * CELL}\n"
        f"flume.n_cell = {NX} {NY - sj}\n"
        f"flume.bed.file = {out / 'bed.asc'}\n"
        f"flume.friction.manning_file = {out / 'manning.asc'}\n"
        f"flume.infiltration.green_ampt.conductivity_file = {out / 'conductivity.asc'}\n"
        f"flume.infiltration.green_ampt.suction_file = {out / 'suction.asc'}\n"
        f"flume.infiltration.green_ampt.deficit_file = {out / 'deficit.asc'}\n"
        f"flume.interception.capacity_file = {out / 'capacity.asc'}\n"
        "flume.gauges.names = crossing\n"
        f"flume.gauges.crossing.location = {CROSSING[0]:.1f} {CROSSING[1]:.1f}\n")
    (out / "burn.inputs").write_text(
        f"flume.burn.severity_file = {out / 'severity.asc'}\nflume.burn.table = {out / 'burn_table'}\n")

    cls = {c: round(100.0 * float((basin & (sev == c)).sum()) / basin.sum(), 1) for c in range(4)}
    kb = cond[basin]
    kburn = np.where(sev[basin] >= 2, BURN_K, 1.0) * kb
    lines = [
        f"date {dt.date.today()}", f"crs {CRS}", f"x0 {X0}", f"y0 {Y0}", f"nx {NX}", f"ny {NY}",
        f"cell {CELL}", f"outlet {ox:.1f} {oy:.1f} bed {bed[bj, bi]:.2f}",
        f"basin_area_km2 {area / 1e6:.4f}", f"basin_area_mi2 {area / 2589988.11:.4f}",
        f"run_lower_y {Y0 + sj * CELL:.1f} rows {NY - sj} basin_above_km2 {sec_area / 1e6:.4f}",
        f"basin_relief_ft {(bed[basin].max() - bed[bj, bi]) / 0.3048:.0f}",
        f"basin_mean_elevation_ft {bed[basin].mean() / 0.3048:.0f}",
        "basin_severity_percent " + " ".join(f"{c}:{v}" for c, v in cls.items()),
        "basin_map_units " + " ".join(f"{k}:{100 * in_basin[k] / basin.sum():.1f}%"
                                      for k in keys if in_basin[k]),
        f"basin_conductivity_mm_h unburned {kb.mean():.3f} burned {kburn.mean():.3f}",
        f"basin_suction_mm {psi_b:.2f}", f"basin_deficit {def_b:.4f}",
        f"basin_manning_mean {read_asc(out / 'manning.asc')[0][basin].mean():.4f}",
    ]
    for gid, (dep, i15, i30) in rain_info.items():
        lines.append(f"rain_{gid.lower()} depth_mm {dep:.2f} peak_i15_mm_h {i15:.2f} peak_i30_mm_h {i30:.2f}")
    (out / "case.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
