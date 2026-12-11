#!/usr/bin/env python3
"""Write the Bear Creek case: the basin of USGS gauge 06710385, Bear Creek
above Evergreen, Colorado, under the storm of 12-14 September 2013
(README.md).

    prepare_bear_creek.py --data DIR --out DIR [--download]

--data holds the downloads; with --download the script fetches what is
missing there (open US public data, about 230 MB, 190 MB of it the
National Water Model file). Without it every file must already be there. --out receives
the case:

  * bed.asc, manning.asc (tools/prepare_rasters.py from USGS 3DEP and NLCD
    2013 with manning_nlcd.csv of this folder);
  * conductivity.asc, suction.asc, porosity.asc: Green-Ampt soil of each
    SSURGO map unit (tools/flume_prep/greenampt.py), read at the first
    mineral horizon of each component, below any forest litter;
  * deficit.asc: the starting moisture deficit from the National Water
    Model retrospective soil moisture at START (tools/prepare_moisture.py
    on porosity.asc), times the soil fraction of the map unit;
  * capacity.asc: canopy store, 0 mm in the basin and HOLD_MM outside it,
    so that only the basin's rain reaches the ground;
  * rain/ (tools/prepare_rain.py --aorc, AORC hourly rain);
  * observed.txt: the discharge of the gauge (USGS Water Data APIs), time
    from START (s) and m3/s;
  * case.inputs (domain, bed, Manning, canopy store, rain, gauge, stop
    time), soil.inputs (Green-Ampt on the three soil grids; left out for
    the run with no infiltration), case.txt (sources and numbers).

Basin. The cells that drain to the gauge on the D8 directions of the bed
after a priority flood (tools/flume_prep/basin.py); the gauge is snapped to
the cell of largest drainage area within SNAP_M of it. The run domain ends
on the east face of the column of that cell: the creek leaves the domain
there, so FLUME's out_east is the discharge at the gauge. The basin must
lie west of that face and away from the other sides.

Needs numpy, rasterio, pyproj, shapely and the tools of the repository.
"""
import argparse
import datetime as dt
import json
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TOOLS = REPO / "tools"
sys.path.insert(0, str(TOOLS))
from flume_prep import usgs  # noqa: E402
from flume_prep.basin import priority_flood_basin  # noqa: E402
from flume_prep.greenampt import (map_unit_porosity, map_unit_soil,  # noqa: E402
                                  sda_components, texture_class)
from flume_prep.grid import PrepError  # noqa: E402

CRS = "EPSG:26913"                 # UTM zone 13N, NAD83
X0, Y0, NX, NY, CELL = 443000.0, 4377000.0, 1000, 540, 30.0
DEM_CELL = 10.0                    # 3DEP 1/3 arc-second, averaged over each cell
NLCD_YEAR = 2013
SITE = "USGS-06710385"             # Bear Creek above Evergreen, CO
USGS_AREA_MI2 = 103.0              # drainage area of the gauge (NWIS site file)
SNAP_M = 90.0
MIN_BASIN_KM2 = 200.0              # the snapped outlet must drain at least this
MARGIN = 5                         # cells of the run domain beyond the basin, west, south, north
HOLD_MM = 1.0e5                    # canopy store outside the basin, mm
UTC = dt.timezone.utc
START = dt.datetime(2013, 9, 12, 18, 0, tzinfo=UTC)   # time 0 of the run
END = dt.datetime(2013, 9, 14, 12, 0, tzinfo=UTC)     # end of its rain and of the run
MOISTURE_DEPTH = 0.4               # m of NWM soil moisture: its top two layers
KM2_PER_MI2 = 2.589988110336


def fail(msg):
    sys.exit(f"prepare_bear_creek.py: {msg}")


def run(cmd):
    print("+", " ".join(str(c) for c in cmd), flush=True)
    r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True)
    if r.returncode:
        fail(f"{Path(str(cmd[1])).name} failed:\n{r.stdout}{r.stderr}")
    return r.stdout


def fetch(url, data=None, headers=None, tries=4, timeout=300):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=headers or {})
            return urllib.request.urlopen(req, timeout=timeout).read()
        except Exception as e:  # noqa: BLE001 - retried, then reported
            if k == tries - 1:
                fail(f"download from {url.split('?')[0]} failed: {e}")
            time.sleep(5 * (k + 1))


def read_asc(path):
    """An ESRI ASCII grid on the case grid, row 0 = south."""
    import numpy as np
    head = {}
    with open(path) as f:
        for _ in range(6):
            pos = f.tell()
            w = f.readline().split()
            if w and w[0].lower() in ("ncols", "nrows", "xllcorner", "yllcorner", "cellsize",
                                      "nodata_value"):
                head[w[0].lower()] = float(w[1])
            else:
                f.seek(pos)
                break
        a = np.loadtxt(f, ndmin=2)
    if (a.shape != (NY, NX) or head.get("xllcorner") != X0 or head.get("yllcorner") != Y0
            or head.get("cellsize") != CELL):
        fail(f"{path}: not on the case grid")
    return a[::-1].copy()


def write_asc(path, a, fmt="%.4f"):
    """a with row 0 = south, on the case grid."""
    import numpy as np
    with open(path, "w") as f:
        f.write(f"ncols {NX}\nnrows {NY}\nxllcorner {X0}\nyllcorner {Y0}\ncellsize {CELL}\n")
        np.savetxt(f, a[::-1], fmt=fmt)


def components_by_unit(rows):
    """{mukey: [component dicts for greenampt]} from the rows of sda_components."""
    out = {}
    for r in rows:
        out.setdefault(int(r["mukey"]), []).append(dict(
            pct=float(r["comppct_r"] or 0), texdesc=r["texdesc"],
            db=None if r["dbthirdbar_r"] is None else float(r["dbthirdbar_r"]),
            w3=None if r["wthirdbar_r"] is None else float(r["wthirdbar_r"]),
            frag=float(r["fragvol"] or 0)))
    return out


def run_domain(basin, bi):
    """Rows j0 to j1 (exclusive) and the first column i0 of the run domain:
    the basin with MARGIN cells west, south and north, ending on the east
    face of the outlet's column bi."""
    import numpy as np
    jj, ii = np.nonzero(basin)
    if ii.max() > bi:
        fail(f"{int((ii > bi).sum())} basin cells lie east of the gauge's column: the domain "
             f"cannot end on its east face")
    j0, j1 = jj.min() - MARGIN, jj.max() + MARGIN + 1
    i0 = ii.min() - MARGIN
    if j0 < 0 or j1 > basin.shape[0] or i0 < 0:
        fail("the basin with its margin reaches the edge of the grid")
    return j0, j1, i0


def soil_grids(mukey, keys, units, basin):
    """Conductivity (mm/h), suction (mm), soil fraction and porosity of every
    cell from its map unit (mukey, 0 for none), the units' components
    (components_by_unit) and the basin mask. A map unit with no soil takes
    the basin's mean suction and porosity (it takes no water: conductivity
    and soil fraction 0); so does a cell in no map unit. Also returns those
    means and the basin cells of each map unit."""
    import numpy as np
    try:
        soil = {k: map_unit_soil(units[k], deficit=False) for k in keys}
        poro = {k: map_unit_porosity(units[k]) for k in keys}
    except PrepError as e:
        fail(str(e))
    in_basin = {k: int((basin & (mukey == k)).sum()) for k in keys}
    soil_b = [k for k in keys if in_basin[k] and soil[k][1] is not None]
    w_b = sum(in_basin[k] for k in soil_b)
    if w_b == 0:
        fail("no soil in the basin")
    psi_b = sum(in_basin[k] * soil[k][1] for k in soil_b) / w_b
    phi_b = sum(in_basin[k] * poro[k][1] for k in soil_b) / w_b
    known = np.array([0] + sorted(keys))
    lut = {name: np.array([0.0] + [f(k) for k in sorted(keys)]) for name, f in (
        ("k", lambda k: soil[k][0]),
        ("psi", lambda k: psi_b if soil[k][1] is None else soil[k][1]),
        ("frac", lambda k: poro[k][0]),
        ("phi", lambda k: phi_b if poro[k][1] is None else poro[k][1]))}
    if not np.isin(mukey[mukey > 0], keys).all():
        fail("a map unit of the grid has no components")
    pos = np.searchsorted(known, mukey)
    outside = mukey == 0
    cond = np.where(outside, 0.0, lut["k"][pos])
    suction = np.where(outside, psi_b, lut["psi"][pos])
    frac = np.where(outside, 0.0, lut["frac"][pos])
    porosity = np.where(outside, phi_b, lut["phi"][pos])
    return cond, suction, frac, porosity, psi_b, phi_b, in_basin


def gauge_record(data, download):
    """Location (lon, lat) and the discharge record of SITE over [START, END]."""
    folder = data / "usgs"
    path = folder / usgs.record_name(SITE, usgs.DISCHARGE, START, END)
    if not path.is_file():
        if not download:
            fail(f"{path} is missing: run with --download")
        folder.mkdir(parents=True, exist_ok=True)
        usgs.download(SITE, usgs.DISCHARGE, START, END, path)
    rec = usgs.load(path, SITE, usgs.DISCHARGE, START, END)
    t, q, provisional, qualified = usgs.series(rec, path, START)
    return rec, t, q, provisional, qualified


def main():
    import numpy as np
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
    run([py, TOOLS / "prepare_rasters.py", *grid, "--data", data / "landsoil", *dl,
         "--bed", "3dep", "--dem-cell", DEM_CELL,
         "--landcover", "nlcd", "--nlcd-year", NLCD_YEAR,
         "--manning-table", here / "manning_nlcd.csv",
         "--soil", "ssurgo", "--soil-missing-key", "none", "--out", out / "rasters"])
    bed = read_asc(out / "rasters" / "bed.asc")
    for f in ("bed.asc", "manning.asc"):
        (out / f).write_text((out / "rasters" / f).read_text())

    # The gauge and its basin.
    rec, tq, q, provisional, qualified = gauge_record(data, a.download)
    to_utm = Transformer.from_crs(4326, 26913, always_xy=True).transform
    gx, gy = to_utm(rec["location"]["lon"], rec["location"]["lat"])
    gi, gj = int((gx - X0) // CELL), int((gy - Y0) // CELL)
    basin, (bj, bi), acc = priority_flood_basin(bed, CELL, (gj, gi), int(SNAP_M // CELL))
    area = basin.sum() * CELL * CELL
    if area < MIN_BASIN_KM2 * 1e6:
        fail(f"the gauge snapped to a cell that drains {area / 1e6:.2f} km2, below "
             f"{MIN_BASIN_KM2} km2: the window of SNAP_M misses the creek")
    j0, j1, i0 = run_domain(basin, bi)
    run_box = (X0 + i0 * CELL, Y0 + j0 * CELL, X0 + (bi + 1) * CELL, Y0 + j1 * CELL)

    # Soil of each map unit, on the cells whose centre is inside it.
    gj_ = json.loads((data / "landsoil" / "ssurgo.geojson").read_text())
    shapes = []
    for f in gj_["features"]:
        g = shape(f["geometry"])
        if max(abs(v) for v in g.bounds) <= 180:
            g = shp_transform(to_utm, g)
        shapes.append((g, int(f["properties"]["mukey"])))
    mukey = rasterio.features.rasterize(shapes, out_shape=(NY, NX), dtype="int64", fill=0,
                                        transform=from_origin(X0, Y0 + NY * CELL, CELL, CELL))[::-1]
    if (mukey[basin] == 0).any():
        fail("cells of the basin are in no SSURGO map unit")
    keys = sorted({int(k) for k in np.unique(mukey) if k})
    comps_file = data / "sda_components_mineral.json"
    if (not comps_file.exists()
            or sorted(json.loads(comps_file.read_text())["mukeys"]) != keys):
        if not a.download:
            fail(f"{comps_file} is missing or for other map units: run with --download")
        rows = sda_components(keys, fetch, organic=False)
        comps_file.write_text(json.dumps({"mukeys": keys, "rows": rows}, indent=1))
    units = components_by_unit(json.loads(comps_file.read_text())["rows"])
    missing = [k for k in keys if k not in units]
    if missing:
        fail(f"map units {missing[:5]} have no components in Soil Data Access")
    cond, suction, frac, porosity, psi_b, phi_b, in_basin = soil_grids(mukey, keys, units,
                                                                        basin)
    write_asc(out / "conductivity.asc", cond)
    write_asc(out / "suction.asc", suction)
    write_asc(out / "porosity.asc", porosity, "%.5f")
    write_asc(out / "capacity.asc", np.where(basin, 0.0, HOLD_MM), "%.1f")

    # Starting moisture: NWM soil moisture at START against that porosity,
    # times the soil fraction (rock takes no water: module docstring of greenampt).
    if a.download:
        source = [*dl, "--data", data / "nwm", "--source", "retrospective",
                  "--time", f"{START:%Y-%m-%dT%H:%M}Z"]
    else:
        nwm_file = data / "nwm" / f"nwm_retrospective_land_{START:%Y%m%d%H}.nc"
        if not nwm_file.is_file():
            fail(f"no {nwm_file}; give --download")
        source = ["--moisture", nwm_file]
    run([py, TOOLS / "prepare_moisture.py", *grid, *source,
         "--porosity-file", out / "porosity.asc", "--depth", MOISTURE_DEPTH,
         "--wet-as-saturated", "--out", out / "moisture"])
    soil_deficit = read_asc(out / "moisture" / "deficit.asc")
    deficit = frac * soil_deficit
    write_asc(out / "deficit.asc", deficit, "%.5f")

    # Rain: AORC hourly over (START, END], on cells of 120 m.
    run([py, TOOLS / "prepare_rain.py", *grid, "--rain-cell", 4 * CELL,
         "--start", f"{START:%Y-%m-%dT%H:%M}", "--end", f"{END:%Y-%m-%dT%H:%M}",
         "--aorc", "--data", data, *dl, "--out", out / "rain"])

    # The observed discharge.
    T = (END - START).total_seconds()
    with open(out / "observed.txt", "w") as f:
        f.write(f"# {SITE} {rec['location']['name']}, discharge (USGS Water Data APIs, "
                f"read {rec['downloaded']}), time 0 = {START:%Y-%m-%dT%H:%M} UTC\n"
                "# time (s)  discharge (m3/s)\n")
        for ti, qi in zip(tq, q):
            f.write(f"{ti:.0f} {qi:.6g}\n")

    ox, oy = X0 + (bi + 0.5) * CELL, Y0 + (bj + 0.5) * CELL
    (out / "case.inputs").write_text(
        f"flume.prob_lo = {run_box[0]} {run_box[1]}\n"
        f"flume.prob_hi = {run_box[2]} {run_box[3]}\n"
        f"flume.n_cell = {bi + 1 - i0} {j1 - j0}\n"
        f"flume.stop_time = {T:.1f}\n"
        f"flume.bed.file = {out / 'bed.asc'}\n"
        f"flume.friction.manning_file = {out / 'manning.asc'}\n"
        f"flume.interception.capacity_file = {out / 'capacity.asc'}\n"
        f"FILE = {out / 'rain' / 'rain.inputs'}\n"
        "flume.gauges.names = evergreen\n"
        f"flume.gauges.evergreen.location = {ox:.1f} {oy:.1f}\n")
    (out / "soil.inputs").write_text(
        "flume.infiltration.type = green_ampt\n"
        f"flume.infiltration.green_ampt.conductivity_file = {out / 'conductivity.asc'}\n"
        f"flume.infiltration.green_ampt.suction_file = {out / 'suction.asc'}\n"
        f"flume.infiltration.green_ampt.deficit_file = {out / 'deficit.asc'}\n")

    kb, db_ = cond[basin], deficit[basin]
    lines = [
        f"date {dt.date.today()}", f"crs {CRS}", f"x0 {X0}", f"y0 {Y0}", f"nx {NX}", f"ny {NY}",
        f"cell {CELL}", f"start {START:%Y-%m-%dT%H:%M}Z", f"end {END:%Y-%m-%dT%H:%M}Z",
        f"gauge {SITE} {gx:.1f} {gy:.1f}",
        f"outlet {ox:.1f} {oy:.1f} bed {bed[bj, bi]:.2f} "
        f"distance_m {np.hypot(ox - gx, oy - gy):.1f}",
        f"basin_area_km2 {area / 1e6:.3f}", f"basin_area_mi2 {area / 1e6 / KM2_PER_MI2:.2f} "
        f"usgs_mi2 {USGS_AREA_MI2}",
        f"basin_relief_m {bed[basin].max() - bed[bj, bi]:.0f}",
        f"basin_mean_elevation_m {bed[basin].mean():.0f}",
        f"run_box {' '.join(f'{v:.1f}' for v in run_box)} cells {bi + 1 - i0} {j1 - j0}",
        f"basin_conductivity_mm_h mean {kb.mean():.3f} zero_percent {100 * (kb == 0).mean():.1f}",
        f"basin_suction_mm {psi_b:.2f}", f"basin_porosity {phi_b:.4f}",
        f"basin_deficit mean {db_.mean():.4f} min {db_.min():.4f} max {db_.max():.4f}",
        f"basin_manning_mean {read_asc(out / 'manning.asc')[basin].mean():.4f}",
        f"observed_values {len(q)} provisional {provisional} qualifiers {qualified}",
        f"observed_peak_m3s {max(q):.3f} at_s {tq[int(np.argmax(q))]:.0f}",
        f"observed_start_m3s {q[0]:.3f}",
    ]
    textures = {}
    for k in keys:
        for c in units[k]:
            t = texture_class(c["texdesc"])
            textures[t or "none"] = textures.get(t or "none", 0) + in_basin[k] * c["pct"] / 100
    lines.append("basin_texture_percent " + " ".join(
        f"{t.replace(' ', '_')}:{100 * v / basin.sum():.1f}"
        for t, v in sorted(textures.items(), key=lambda kv: -kv[1])))
    (out / "case.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    try:
        main()
    except PrepError as e:
        fail(str(e))
