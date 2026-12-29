"""Write the case of a gauged basin under a storm, by default that of
September 2013 in the Colorado Front Range: the workflow shared by Tests/BearCreek and
Tests/NorthClearCreek. A case script gives its site to configure() and
calls main(); the options are the same for every site:

    prepare_<case>.py --data DIR --out DIR [--download]
                          [--window peak|storm | --start TIME --end TIME]
                          [--soil-water [--capacity drainable|porosity]
                           [--capacity-factor F] [--initial-saturation S]
                           [--percolation P] [--return-time K] [--deep-fraction D]]
                          [--stream-area KM2 [--breach-streams]
                           [--stream-manning N] [--stream-slopes [--seal-streams]]]
                          [--conductivity texture|ssurgo] [--ssurgo-tables DIR]
                          [--coarsen N]

--data holds the downloads; with --download the script fetches what is
missing there (open US public data, about 230 MB, 190 MB of it the
National Water Model file; --window storm takes the model's file of its
own start, 178 MB more). Without it every file must already be there.
--start and --end (UTC, as 2006-07-05T00:00; whole hours, the start on 00,
03, ... 21) take another storm in place of --window: the rain, the record
of the gauge and the starting moisture are those of its dates, with the
start within the National Water Model retrospective (February 1979 to 1
February 2023); the land cover stays that of 2013. Each start takes a model file of its own. The
options in the inner brackets need --soil-water; --ssurgo-tables needs
--soil-water or --conductivity ssurgo. --coarsen N (1, 2 or 3; default 1)
writes the case on cells N times the site's, over the same area, for a
check of how a result depends on the grid; the downloads of --data are
those of one grid, so each N needs its own --data (a folder of another
grid stops the run). The margin of the run domain and the basin cells a
site allows beyond the outlet's face are counts of cells, so they cover N
times the length and N * N times the area. --out receives the case:

  * bed.asc, manning.asc (tools/prepare_rasters.py from USGS 3DEP and NLCD
    2013 with manning_nlcd.csv of the case's folder);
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
    the run with no infiltration), case.txt (sources and numbers);
  * with --soil-water: soil_capacity.asc (mm, the drainable water of each
    SSURGO component, porosity less the water at 1/3 bar, times its depth
    to a restrictive layer, times --capacity-factor; the depths from Soil
    Data Access or, with --ssurgo-tables DIR, from the tabular folder of a
    Web Soil Survey download that holds every map unit of the basin; the
    same folder gives the ksat of --conductivity ssurgo),
    soil_initial.asc (mm, --initial-saturation of the capacity inside the
    basin, default 0, and 0 outside it) and soil_water.inputs
    (flume.soil_water.type = column with those grids, --percolation mm/h,
    default 82.9, the weathered-bedrock value Woolridge 2019 used in every
    basin, --return-time h and --deep-fraction); with --stream-slopes also
    stream_slopes.asc.

Soil layer. The store of flume.soil_water has no field capacity: all its
water drains. Its capacity is therefore the drainable water, and it starts
empty (the soil at field capacity), which leaves out the rain a drier soil
would hold back at the start of the storm. --capacity porosity gives the
whole pore space, for comparison only: with it a start above 0 is water
that real soil holds against gravity, and it would drain to the creek.

Conductivity. --conductivity ssurgo takes the Green-Ampt conductivity of
each soil component from SSURGO's own saturated hydraulic conductivity of
the horizon it is read at (chorizon.ksat_r; from Soil Data Access, kept in
<data>/sda_ksat.json, or from --ssurgo-tables), in place of the value of
its texture class in Table 4-7 of the SWMM manual, which is one mean per
class and not specific to forest soils. SSURGO's value is the survey's
representative value, the middle of a permeability class, not a field
measurement. The suction, the porosity and the deficit do not
change. A map unit of the basin with a soil component that the source
does not hold, or whose horizon has no ksat above 0 there, stops. One
outside the basin, where no rain reaches the ground, keeps the table in
those two cases, and case.txt counts them (a --ssurgo-tables folder of an
area smaller than the grid does not hold every component). Default:
texture. (tools/flume_prep/greenampt.py
calls the two choices "texture" and "ksat".)

Streams. --stream-area KM2 with one or more of --breach-streams,
--stream-manning N and --stream-slopes (off by default) are the stream options of tools/prepare_rasters.py: the
stream cells are those that at least KM2 drains through; with
--breach-streams bed.asc has no stream cell higher than the one upstream of
it; with --stream-manning the stream cells of manning.asc take N in place
of the value of their land cover. streams.asc stays in <out>/rasters. With
--stream-slopes (needs --soil-water) soil_water.inputs also gives
flume.soil_water.stream_file: the lower store of a cell drains to the stream
cell its slope drains to, inside the basin and the run domain. With
--seal-streams as well those stream cells have no soil layer (0 in
soil_capacity.asc): they take no water in, and return what the soil beside
them hands over. Without it, the water of the lower stores can soak into the
bed of the creek again and part of it is lost through --deep-fraction. The
basin below is found on the bed as written, so on the breached bed when
--breach-streams is given; case.txt gives its area either way.

Basin. The cells that drain to the gauge on the D8 directions of the bed
after a priority flood (tools/flume_prep/basin.py); the gauge is snapped to
the cell of largest drainage area within SNAP_M of it. The run domain ends
at that cell, on the side the site names (outlet): on the east face of
its column (east) or on the south face of its row (south). The creek
leaves the domain there, so FLUME's out_east (out_south) is the discharge
at the gauge. The basin must lie inside that face and away from the other
sides, but for at most max_cut_cells cells of the site (0 unless given):
those are left out of the run, case.txt counts them, and
basin_area_km2 is the area without them.

A site (configure) gives: prog (the script's name, for messages), crs (a
UTM zone), x0, y0, nx, ny, cell (the grid the data are prepared on), site
(the USGS gauge), usgs_area_mi2, min_basin_km2, gauge (the name of the
FLUME gauge at the outlet), outlet, max_cut_cells and manning_table.

Needs numpy, rasterio, pyproj, shapely and the tools of the repository.
"""
import argparse
import datetime as dt
import json
import math
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

TOOLS = Path(__file__).resolve().parents[1]
from . import moisture, usgs  # noqa: E402
from .basin import priority_flood_basin  # noqa: E402
from .greenampt import (component_ksat, map_unit_capacity,  # noqa: E402
                        map_unit_porosity, map_unit_soil, sda_components,
                        sda_depths, sda_ksat, ssurgo_table_depths,
                        ssurgo_table_ksat, texture_class, usable_ksat)
from .grid import PrepError, iso_time  # noqa: E402

# The site, set by configure(): the script's name, the grid, the gauge.
PROG = "gauged_basin"
CRS = None                         # a UTM zone, for example EPSG:26913
X0 = Y0 = NX = NY = CELL = None
SITE = None                        # the USGS gauge, USGS-<number>
USGS_AREA_MI2 = None               # drainage area of the gauge (NWIS site file)
MIN_BASIN_KM2 = None               # the snapped outlet must drain at least this
GAUGE = None                       # name of the FLUME gauge at the outlet
OUTLET = None                      # side of the run domain at the gauge
MAX_CUT_CELLS = 0                  # basin cells allowed beyond that side
MANNING_TABLE = None               # Manning's n of each NLCD class
OUTLETS = ("east", "south")
SITE_KEYS = ("prog", "crs", "x0", "y0", "nx", "ny", "cell", "site", "usgs_area_mi2",
             "min_basin_km2", "gauge", "outlet", "manning_table")
DEM_CELL = 10.0                    # 3DEP 1/3 arc-second, averaged over each cell
NLCD_YEAR = 2013
SNAP_M = 90.0
COARSEN_MAX = 3                    # --coarsen; the cells must also stay within SNAP_M
MARGIN = 5                         # cells of the run domain beyond the basin, west, south, north
HOLD_MM = 1.0e5                    # canopy store outside the basin, mm
UTC = dt.timezone.utc
# Time 0 of the run and the end of its rain and of the run (--window):
# peak, the 42 h around the peak of record; storm, the whole storm of
# 9-16 September, the 180 h Woolridge (2019) modelled.
WINDOWS = {"peak": (dt.datetime(2013, 9, 12, 18, 0, tzinfo=UTC),
                    dt.datetime(2013, 9, 14, 12, 0, tzinfo=UTC)),
           "storm": (dt.datetime(2013, 9, 9, 0, 0, tzinfo=UTC),
                     dt.datetime(2013, 9, 16, 12, 0, tzinfo=UTC))}
START, END = WINDOWS["peak"]
PERCOLATION_MM_H = 82.9            # Woolridge (2019), every basin: weathered bedrock (Ebel 2016)
MOISTURE_DEPTH = 0.4               # m of NWM soil moisture: its top two layers
KM2_PER_MI2 = 2.589988110336


def configure(site):
    """Set the site of the case (module docstring) from a dict with
    SITE_KEYS and, optionally, max_cut_cells."""
    global PROG, CRS, X0, Y0, NX, NY, CELL, SITE, USGS_AREA_MI2, MIN_BASIN_KM2
    global GAUGE, OUTLET, MAX_CUT_CELLS, MANNING_TABLE
    lost = [k for k in SITE_KEYS if k not in site]
    extra = sorted(set(site) - set(SITE_KEYS) - {"max_cut_cells"})
    if lost or extra:
        raise ValueError(f"site: missing {lost}, not known {extra}")

    def number(k, whole=False):
        v = site.get(k, 0)
        if isinstance(v, bool) or not isinstance(v, int if whole else (int, float)):
            raise ValueError(f"site {k} {v!r}: a {'whole ' if whole else ''}number")
        if not math.isfinite(v):
            raise ValueError(f"site {k} {v!r}: finite")
        return v

    for k in ("prog", "crs", "site", "gauge", "outlet"):
        if not (isinstance(site[k], str) and site[k]):
            raise ValueError(f"site {k} {site[k]!r}: a name")
    if site["outlet"] not in OUTLETS:
        raise ValueError(f"site outlet {site['outlet']!r}: one of {OUTLETS}")
    if not site["gauge"].isidentifier():
        raise ValueError(f"site gauge {site['gauge']!r}: letters, digits and _ only")
    if not site["site"].startswith("USGS-"):
        raise ValueError(f"site site {site['site']!r}: a USGS site, USGS-<number>")
    if not site["crs"].startswith("EPSG:"):
        raise ValueError(f"site crs {site['crs']!r}: EPSG:<code> of a projection in metres")
    cut = number("max_cut_cells", whole=True)
    if cut < 0:
        raise ValueError(f"site max_cut_cells {cut!r}: a whole number, at least 0")
    x0, y0 = float(number("x0")), float(number("y0"))
    nx, ny = number("nx", whole=True), number("ny", whole=True)
    cell, usgs, least = (float(number(k)) for k in ("cell", "usgs_area_mi2", "min_basin_km2"))
    for k, v in (("nx", nx), ("ny", ny), ("cell", cell), ("usgs_area_mi2", usgs),
                 ("min_basin_km2", least)):
        if v <= 0:
            raise ValueError(f"site {k} {v!r}: above 0")
    try:
        table = Path(site["manning_table"])
    except TypeError:
        raise ValueError(f"site manning_table {site['manning_table']!r}: a path")
    if not table.is_file():
        raise ValueError(f"site manning_table {table}: no such file")
    # every value is checked before any is set
    PROG, CRS, SITE, GAUGE = site["prog"], site["crs"], site["site"], site["gauge"]
    X0, Y0, NX, NY, CELL = x0, y0, nx, ny, cell
    USGS_AREA_MI2, MIN_BASIN_KM2 = usgs, least
    OUTLET, MAX_CUT_CELLS, MANNING_TABLE = site["outlet"], cut, table


def fail(msg):
    sys.exit(f"{PROG}: {msg}")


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


def components_by_unit(rows, ksat=None):
    """{mukey: [component dicts for greenampt]} from the rows of
    sda_components. With `ksat` (sda_ksat or ssurgo_table_ksat) each dict
    also has ksat, the conductivity SSURGO gives for the row's horizon
    (mm/h), or None."""
    out = {}
    for r in rows:
        c = dict(
            pct=float(r["comppct_r"] or 0), texdesc=r["texdesc"],
            db=None if r["dbthirdbar_r"] is None else float(r["dbthirdbar_r"]),
            w3=None if r["wthirdbar_r"] is None else float(r["wthirdbar_r"]),
            frag=float(r["fragvol"] or 0), cokey=str(r["cokey"]))
        if ksat is not None:
            if "hzdept_r" not in r:
                fail("the stored components do not give the top depth of their horizon "
                     "(hzdept_r): delete sda_components_mineral.json and run with --download")
            c["ksat"] = component_ksat(ksat, r["cokey"], r["hzdept_r"])
            c["in_ksat"] = str(r["cokey"]) in ksat
        out.setdefault(int(r["mukey"]), []).append(c)
    return out


def units_without_ksat(units, keys):
    """The map units of `keys` with a soil component that has no usable
    ksat (greenampt.usable_ksat), as two lists: those with a soil component
    the ksat table does not hold at all, and the others (the table holds
    the component, but no value above 0 for the horizon it is read at)."""
    absent, empty = [], []
    for k in keys:
        soil = [c for c in units[k] if texture_class(c["texdesc"]) is not None]
        if any(not c["in_ksat"] for c in soil):
            absent.append(k)
        elif any(not usable_ksat(c["ksat"]) for c in soil):
            empty.append(k)
    return absent, empty


def load_ksat(data, keys, tables, download, fetch):
    """The ksat table of --conductivity ssurgo, its source for case.txt and
    the cache file to write once the basin has passed its check (or None):
    from the tabular folder `tables` when given, else from
    <data>/sda_ksat.json when it is for the map units `keys`, else from Soil
    Data Access (with `download`)."""
    if tables is not None:
        try:
            return ssurgo_table_ksat(tables), f"ssurgo_tables {tables}", None
        except PrepError as e:
            fail(str(e))
    ksat_file = Path(data) / "sda_ksat.json"
    try:
        d = json.loads(ksat_file.read_text())
        ksat = d["ksat"] if sorted(d["mukeys"]) == keys and isinstance(d["ksat"], dict) else None
    except (OSError, ValueError, KeyError, TypeError):
        ksat = None
    if ksat is not None:
        return ksat, f"Soil_Data_Access {ksat_file}", None
    if not download:
        fail(f"{ksat_file} is missing, not readable or for other map units: run "
             "with --download or give --ssurgo-tables")
    try:
        ksat = sda_ksat(keys, fetch)
    except PrepError as e:
        fail(str(e))
    return ksat, f"Soil_Data_Access {ksat_file}", ksat_file


def conductivity_line(source, kc, kb, absent, empty):
    """The line of case.txt for --conductivity ssurgo: the source, the ksat
    of the basin's soil components (mm/h, sorted), the conductivity of the
    basin's cells, and the map units outside the basin that keep the
    texture table (those the source does not hold, and those with a horizon
    without a value)."""
    import numpy as np
    return (f"conductivity ssurgo_ksat source {source} "
            f"soil_components_in_basin {len(kc)} ksat_mm_h min {kc[0]:.2f} max {kc[-1]:.2f} "
            f"basin_cells_mm_h median {np.median(kb):.2f} below_10_percent "
            f"{100 * (kb < 10).mean():.1f} units_outside_basin_from_texture "
            f"{len(absent) + len(empty)} not_in_source {len(absent)} no_value {len(empty)}")


def run_domain(basin, bj, bi, order=None, rec=None):
    """The run domain, rows j0 to j1 and columns i0 to i1 (j1, i1
    exclusive), and the basin inside it. OUTLET east: the basin with
    MARGIN cells west, south and north, ending on the east face of the
    outlet's column bi. OUTLET south: MARGIN cells west, east and north,
    starting on the south face of the outlet's row bj. Basin cells beyond
    that face are left out of the returned basin; more than MAX_CUT_CELLS
    of them stop. With `order` and `rec` (the flood order and the
    receivers of basin.drainage), a kept cell that drains through a cell
    left out stops too: its water would cross the face away from the
    gauge."""
    import numpy as np
    beyond = (np.arange(basin.shape[1])[None, :] > bi if OUTLET == "east"
              else np.arange(basin.shape[0])[:, None] < bj)
    left = basin & beyond
    cut = int(left.sum())
    if cut > MAX_CUT_CELLS:
        fail(f"{cut} basin cells lie {OUTLET} of the gauge's "
             f"{'column' if OUTLET == 'east' else 'row'}: the domain cannot end on its "
             f"{OUTLET} face" + (f" (the site allows {MAX_CUT_CELLS})" if MAX_CUT_CELLS else ""))
    kept = basin & ~beyond
    if cut and rec is not None:
        through = np.zeros(basin.shape, bool)
        for c in order:                # a cell comes after its receiver
            r = rec.get(c)
            if r is not None and (left[r] or through[r]):
                through[c] = True
        n = int((through & kept).sum())
        if n:
            fail(f"{n} basin cells drain through the {cut} cells {OUTLET} of the gauge's "
                 f"{'column' if OUTLET == 'east' else 'row'}: the domain cannot end on its "
                 f"{OUTLET} face")
    jj, ii = np.nonzero(kept)
    if OUTLET == "east":
        j0, j1 = jj.min() - MARGIN, jj.max() + MARGIN + 1
        i0, i1 = ii.min() - MARGIN, bi + 1
    else:
        j0, j1 = bj, jj.max() + MARGIN + 1
        i0, i1 = ii.min() - MARGIN, ii.max() + MARGIN + 1
    if j0 < 0 or j1 > basin.shape[0] or i0 < 0 or i1 > basin.shape[1]:
        fail("the basin with its margin reaches the edge of the grid")
    return (j0, j1, i0, i1), kept, cut


def soil_grids(mukey, keys, units, basin, conductivity="texture", from_texture=()):
    """Conductivity (mm/h), suction (mm), soil fraction and porosity of every
    cell from its map unit (mukey, 0 for none), the units' components
    (components_by_unit) and the basin mask. A map unit with no soil takes
    the basin's mean suction and porosity (it takes no water: conductivity
    and soil fraction 0); so does a cell in no map unit. Also returns those
    means and the basin cells of each map unit. `conductivity` as
    map_unit_soil; the map units of `from_texture` keep the texture table."""
    import numpy as np
    try:
        soil = {k: map_unit_soil(units[k], deficit=False,
                                 conductivity="texture" if k in from_texture else conductivity)
                for k in keys}
        poro = {k: map_unit_porosity(units[k]) for k in keys}
    except PrepError as e:
        fail(f"--conductivity ssurgo: {e}" if conductivity == "ksat" else str(e))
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
    rec = usgs.without_removed(usgs.load(path, SITE, usgs.DISCHARGE, START, END))
    t, q, provisional, qualified = usgs.series(rec, path, START)
    return rec, t, q, provisional, qualified


def soil_layer(mukey, keys, cap_unit, basin, factor, saturation):
    """Capacity and starting water of the soil layer, mm, on the grid of
    `mukey`. A cell takes `factor` times the capacity of its map unit
    (cap_unit[key], mm); a cell in no map unit, or in one with no capacity
    (None: no component with a depth), takes the mean of the basin's cells
    whose unit has one. The layer starts at `saturation` of its capacity
    inside the basin and empty outside it, where no rain reaches the
    ground."""
    import numpy as np
    known = np.array([cap_unit[k] is not None for k in keys], dtype=bool)
    idx = np.searchsorted(np.array(keys), mukey)
    idx_ok = np.clip(idx, 0, len(keys) - 1)
    in_unit = (np.array(keys)[idx_ok] == mukey) & known[idx_ok]
    values = np.array([0.0 if cap_unit[k] is None else cap_unit[k] for k in keys])
    cap = np.where(in_unit, values[idx_ok], 0.0)
    if not (basin & in_unit).any():
        fail("no map unit of the basin has a soil depth")
    cap = np.where(in_unit, cap, cap[basin & in_unit].mean())
    cap = factor * cap
    return cap, np.where(basin, saturation * cap, 0.0)


def period(window, start, end):
    """(start, end) of the run: of --window, or the dates --start and --end.
    Only --start is held to the moisture archive, which is read there alone."""
    if start is None and end is None:
        return WINDOWS[window or "peak"]
    if start is None or end is None:
        fail("--start and --end go together")
    if window is not None:
        fail("--window is not used with --start and --end")
    times = []
    for name, text in (("--start", start), ("--end", end)):
        try:
            t = iso_time(text)
        except (ValueError, TypeError, AttributeError):
            fail(f"{name} {text!r}: not an ISO 8601 time (as 2006-07-05T00:00)")
        t = t.replace(tzinfo=UTC) if t.tzinfo is None else t.astimezone(UTC)
        if (t.minute, t.second, t.microsecond) != (0, 0, 0):
            fail(f"{name} {text}: must be on a whole hour")
        times.append(t)
    if times[1] <= times[0]:
        fail(f"--end {end}: must be after --start {start}")
    try:
        moisture.url_of("retrospective", times[0])       # its range and its 3-hour steps
    except PrepError as e:
        fail(str(e).replace("--time", "--start", 1))
    return tuple(times)


def run_slopes(out, box, basin):
    """Write <out>/stream_slopes.asc: the slopes of rasters/stream_slopes.asc
    for the run domain (rows and columns `box`), 0 outside the basin and where
    the stream cell of a slope is outside the box or the basin. Returns them."""
    import numpy as np
    from . import streams
    number = np.where(basin, read_asc(out / "rasters" / "stream_slopes.asc").astype(int), 0)
    number = streams.slopes_inside(number, box)
    streams.check_slopes(number, "the basin and the run domain")
    write_asc(out / "stream_slopes.asc", number, "%d")
    return number


def seal(layer, slopes):
    """The grid `layer` of the soil layer (its capacity or its water) with 0 in
    the stream cells of `slopes` (below 0)."""
    import numpy as np
    return np.where(slopes < 0, 0.0, layer)


def write_soil_water(out, a, cap, init, slopes):
    """soil_capacity.asc, soil_initial.asc and soil_water.inputs from the options
    `a`; the stream cells of `slopes` have no soil layer with --seal-streams.
    Returns the capacity and the starting water as written."""
    if a.seal_streams:
        cap, init = seal(cap, slopes), seal(init, slopes)
    write_asc(out / "soil_capacity.asc", cap, "%.3f")
    write_asc(out / "soil_initial.asc", init, "%.3f")
    (out / "soil_water.inputs").write_text(
        "flume.soil_water.type = column\n"
        f"flume.soil_water.capacity_file = {out / 'soil_capacity.asc'}\n"
        f"flume.soil_water.initial_file = {out / 'soil_initial.asc'}\n"
        f"flume.soil_water.percolation = {a.percolation}\n"
        f"flume.soil_water.return_time = {a.return_time}\n"
        f"flume.soil_water.deep_fraction = {a.deep_fraction}\n"
        + (f"flume.soil_water.stream_file = {out / 'stream_slopes.asc'}\n"
           if a.stream_slopes else ""))
    return cap, init


def stream_args(a):
    """The stream options of `a` as those of tools/prepare_rasters.py."""
    return [*([] if a.stream_area is None else ["--stream-area", a.stream_area]),
            *(["--breach-streams"] if a.breach_streams else []),
            *([] if a.stream_manning is None else ["--stream-manning", a.stream_manning]),
            *(["--stream-slopes"] if a.stream_slopes else [])]


def options(argv=None):
    """The command line, with every range checked."""
    p = argparse.ArgumentParser(prog=PROG, description=f"Write the case of {SITE}.")
    p.add_argument("--data", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--download", action="store_true")
    p.add_argument("--window", choices=sorted(WINDOWS),
                   help="a window of the storm of September 2013 (default peak)")
    p.add_argument("--start", metavar="TIME",
                   help="start of the run and its rain, UTC (as 2006-07-05T00:00), in place "
                        "of --window; needs --end")
    p.add_argument("--end", metavar="TIME", help="end of the run and its rain, UTC")
    p.add_argument("--soil-water", action="store_true",
                   help="also write soil_water.inputs (flume.soil_water.type = column)")
    p.add_argument("--ssurgo-tables", type=Path,
                   help="tabular folder of a Web Soil Survey download, for the soil depths "
                        "and the SSURGO conductivity (in place of Soil Data Access)")
    p.add_argument("--conductivity", choices=("texture", "ssurgo"), default="texture",
                   help="Green-Ampt conductivity: of the texture class (Table 4-7 of the "
                        "SWMM manual) or SSURGO's own ksat of the same horizon")
    p.add_argument("--capacity", choices=("drainable", "porosity"), default="drainable")
    p.add_argument("--capacity-factor", type=float, default=1.0)
    p.add_argument("--initial-saturation", type=float, default=0.0,
                   help="starting water of the soil layer, as a fraction of its capacity")
    p.add_argument("--percolation", type=float, default=PERCOLATION_MM_H, help="mm/h")
    p.add_argument("--return-time", type=float, default=24.0, help="h")
    p.add_argument("--deep-fraction", type=float, default=0.0)
    p.add_argument("--stream-area", type=float, metavar="KM2",
                   help="stream cells: those that at least KM2 drains through")
    p.add_argument("--breach-streams", action="store_true",
                   help="no stream cell of the bed higher than the one upstream of it")
    p.add_argument("--stream-manning", type=float, metavar="N",
                   help="Manning's n of the stream cells")
    p.add_argument("--stream-slopes", action="store_true",
                   help="the lower store of a cell drains to the stream cell below it")
    p.add_argument("--seal-streams", action="store_true",
                   help="no soil layer in those stream cells: the creek does not soak in")
    p.add_argument("--coarsen", type=int, default=1, metavar="N",
                   help="cells N times the site's over the same area (1, 2 or 3)")
    a = p.parse_args(argv)
    a.period = period(a.window, a.start, a.end)
    a.window = "dates" if a.start is not None else a.window or "peak"
    if not 1 <= a.coarsen <= COARSEN_MAX:
        fail(f"--coarsen {a.coarsen}: must be from 1 to {COARSEN_MAX}")
    if NX % a.coarsen or NY % a.coarsen:
        fail(f"--coarsen {a.coarsen}: the site's {NX} x {NY} cells do not divide by it")
    if CELL * a.coarsen > SNAP_M:
        fail(f"--coarsen {a.coarsen}: cells of {CELL * a.coarsen:g} m are above the "
             f"{SNAP_M:g} m within which the gauge is snapped")
    if a.seal_streams and not a.stream_slopes:
        fail("--seal-streams is used only with --stream-slopes")
    cell = CELL * a.coarsen
    if a.stream_area is None:
        for name, given in (("--breach-streams", a.breach_streams),
                            ("--stream-manning", a.stream_manning is not None),
                            ("--stream-slopes", a.stream_slopes)):
            if given:
                fail(f"{name} is used only with --stream-area")
    else:
        from . import streams
        if not a.breach_streams and a.stream_manning is None and not a.stream_slopes:
            fail("--stream-area needs --breach-streams, --stream-manning or --stream-slopes")
        if a.stream_slopes and not a.soil_water:
            fail("--stream-slopes is used only with --soil-water")
        if a.stream_area * 1.0e6 > NX * NY * CELL * CELL:
            fail(f"--stream-area {a.stream_area:g}: above the area of the grid, "
                 f"{NX * NY * CELL * CELL / 1e6:g} km2")
        try:
            streams.check_area(a.stream_area, cell)
            if a.stream_manning is not None:
                streams.check_manning(a.stream_manning)
        except PrepError as e:
            fail(str(e))
    if a.ssurgo_tables is not None and not a.soil_water and a.conductivity != "ssurgo":
        fail("--ssurgo-tables is used only with --soil-water or --conductivity ssurgo")
    soil_options = (("--capacity", a.capacity, "drainable"),
                    ("--capacity-factor", a.capacity_factor, 1.0),
                    ("--initial-saturation", a.initial_saturation, 0.0),
                    ("--percolation", a.percolation, PERCOLATION_MM_H),
                    ("--return-time", a.return_time, 24.0),
                    ("--deep-fraction", a.deep_fraction, 0.0))
    if not a.soil_water:
        for name, value, default in soil_options:
            if value != default:
                fail(f"{name} is used only with --soil-water")
    for name, value, ok, rule in (
            ("--capacity-factor", a.capacity_factor, a.capacity_factor > 0, "above 0"),
            ("--initial-saturation", a.initial_saturation,
             0 <= a.initial_saturation <= 1, "from 0 to 1"),
            ("--percolation", a.percolation, a.percolation >= 0, "at least 0"),
            ("--return-time", a.return_time, a.return_time > 0, "above 0"),
            ("--deep-fraction", a.deep_fraction, 0 <= a.deep_fraction <= 1, "from 0 to 1")):
        if not (math.isfinite(value) and ok):
            fail(f"{name} {value}: must be finite and {rule}")
    return a


def coarsened(n):
    """(nx, ny, cell) of the site's grid on cells n times as wide, over the
    same area."""
    return NX // n, NY // n, CELL * n


def case_note(n):
    """The line of case.txt that records --coarsen n on the coarse grid; none
    for n = 1, so that a case of the site's own grid is unchanged."""
    return [] if n == 1 else [f"coarsen {n} site_cell {CELL / n:g} rain_cell {4 * CELL:g}"]


def main(argv=None):
    if SITE is None:
        raise RuntimeError("gauged_basin.main: configure(site) first")
    a = options(argv)
    global NX, NY, CELL
    NX, NY, CELL = coarsened(a.coarsen)
    import numpy as np
    import rasterio.features
    from pyproj import Transformer
    from rasterio.transform import from_origin
    from shapely.geometry import shape
    from shapely.ops import transform as shp_transform
    global START, END
    START, END = a.period
    data, out = a.data.resolve(), a.out.resolve()
    if any(ch.isspace() for ch in str(out)):
        fail(f"--out {out}: the input files name it unquoted, so it must hold no spaces")
    data.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    py = sys.executable
    grid = ["--crs", CRS, "--lower", X0, Y0, "--cells", NX, NY, "--cell", CELL]
    dl = ["--download"] if a.download else []

    # Bed, land cover and SSURGO polygons; fetched only when one is missing
    # (prepare_rasters.py checks that those there are for this grid).
    have = all((data / "landsoil" / f).is_file()
               for f in ("dem_3dep.tif", f"nlcd_{NLCD_YEAR}.tif", "ssurgo.geojson"))
    run([py, TOOLS / "prepare_rasters.py", *grid, "--data", data / "landsoil",
         *([] if have else dl),
         "--bed", "3dep", "--dem-cell", DEM_CELL,
         "--landcover", "nlcd", "--nlcd-year", NLCD_YEAR,
         "--manning-table", MANNING_TABLE,
         *stream_args(a),
         "--soil", "ssurgo", "--soil-missing-key", "none", "--out", out / "rasters"])
    bed = read_asc(out / "rasters" / "bed.asc")
    for f in ("bed.asc", "manning.asc"):
        (out / f).write_text((out / "rasters" / f).read_text())

    # The gauge and its basin.
    rec, tq, q, provisional, qualified = gauge_record(data, a.download)
    to_utm = Transformer.from_crs(4326, CRS, always_xy=True).transform
    gx, gy = to_utm(rec["location"]["lon"], rec["location"]["lat"])
    gi, gj = int((gx - X0) // CELL), int((gy - Y0) // CELL)
    basin, (bj, bi), acc, order, rec_of = priority_flood_basin(
        bed, CELL, (gj, gi), int(SNAP_M // CELL), with_drainage=True)
    area = basin.sum() * CELL * CELL
    if area < MIN_BASIN_KM2 * 1e6:
        fail(f"the gauge snapped to a cell that drains {area / 1e6:.2f} km2, below "
             f"{MIN_BASIN_KM2} km2: the window of SNAP_M misses the creek")
    (j0, j1, i0, i1), basin, cut = run_domain(basin, bj, bi, order, rec_of)
    area = basin.sum() * CELL * CELL
    run_box = (X0 + i0 * CELL, Y0 + j0 * CELL, X0 + i1 * CELL, Y0 + j1 * CELL)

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
    # --conductivity ssurgo: SSURGO's ksat of the horizon each component is
    # read at. A map unit of the basin must have it for every soil
    # component; one outside the basin (no rain reaches its ground) keeps
    # the texture table if it has not, and case.txt counts those.
    ksat = ksat_cache = None
    if a.conductivity == "ssurgo":
        ksat, ksat_source, ksat_cache = load_ksat(data, keys, a.ssurgo_tables, a.download, fetch)
    units = components_by_unit(json.loads(comps_file.read_text())["rows"], ksat)
    missing = [k for k in keys if k not in units]
    if missing:
        fail(f"map units {missing[:5]} have no components in Soil Data Access")
    absent, empty = [], []
    if a.conductivity == "ssurgo":
        absent, empty = units_without_ksat(units, keys)
        stale = ("" if a.ssurgo_tables is not None else
                 f"; if {comps_file.name} and sda_ksat.json were stored at different times, "
                 f"delete both and run with --download")
        for found, what in (
                (absent, "have a soil component that the source does not hold" + stale),
                (empty, "have a soil component whose horizon has no ksat above 0")):
            lost = [k for k in found if (basin & (mukey == k)).any()]
            if lost:
                fail(f"--conductivity ssurgo: {len(lost)} map unit(s) of the basin (first "
                     f"{lost[0]}) {what}; source: {ksat_source}")
        if ksat_cache is not None:
            ksat_cache.write_text(json.dumps({"mukeys": keys, "ksat": ksat}, indent=1))
    from_texture = absent + empty
    cond, suction, frac, porosity, psi_b, phi_b, in_basin = soil_grids(
        mukey, keys, units, basin, "ksat" if a.conductivity == "ssurgo" else "texture",
        from_texture)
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

    # The soil layer (--soil-water): the drainable water (or, with
    # --capacity porosity, the pore space) of each map unit over its depth
    # to a restrictive layer, times --capacity-factor; at the start
    # --initial-saturation of it inside the basin and empty outside, where
    # no rain reaches the ground.
    if a.soil_water:
        if a.ssurgo_tables is not None:
            try:
                depths = ssurgo_table_depths(a.ssurgo_tables)
            except PrepError as e:
                fail(str(e))
            basin_units = [k for k in keys if in_basin[k]]
            lost = [k for k in basin_units
                    if any(c["cokey"] not in depths for c in units[k])]
            if lost:
                fail(f"--ssurgo-tables {a.ssurgo_tables}: {len(lost)} map unit(s) of the basin "
                     f"(first {lost[0]}) have components it does not hold")
        else:
            depth_file = data / "sda_depths.json"

            def stored():
                try:
                    d = json.loads(depth_file.read_text())
                    return d["depths"] if sorted(d["mukeys"]) == keys else None
                except (OSError, ValueError, KeyError, TypeError):
                    return None
            depths = stored()
            if depths is None:
                if not a.download:
                    fail(f"{depth_file} is missing, not readable or for other map units: run "
                         "with --download or give --ssurgo-tables")
                try:
                    depths = sda_depths(keys, fetch)
                except PrepError as e:
                    fail(str(e))
                depth_file.write_text(json.dumps({"mukeys": keys, "depths": depths}, indent=1))
            lost = [k for k in keys if in_basin[k]
                    and any(str(c["cokey"]) not in depths for c in units[k])]
            if lost:
                fail(f"{depth_file}: {len(lost)} map unit(s) of the basin (first {lost[0]}) "
                     "have components it does not hold")
        try:
            cap_unit = {k: map_unit_capacity(units[k], depths, a.capacity == "drainable")
                        for k in keys}
        except PrepError as e:
            fail(str(e))
        soil_cap, soil_init = soil_layer(mukey, keys, cap_unit, basin, a.capacity_factor,
                                         a.initial_saturation)
        no_w3 = [(c, in_basin[k] * c["pct"]) for k in keys if in_basin[k] for c in units[k]
                 if texture_class(c["texdesc"]) is not None]
        w3_left_out = (sum(1 for c, _ in no_w3 if c["w3"] is None), len(no_w3),
                       100.0 * sum(w for c, w in no_w3 if c["w3"] is None)
                       / sum(w for _, w in no_w3))
        if a.stream_slopes:
            slopes = run_slopes(out, (j0, j1, i0, i1), basin)
        soil_cap, soil_init = write_soil_water(out, a, soil_cap, soil_init,
                                               slopes if a.stream_slopes else None)

    # Rain: AORC hourly over (START, END], on cells of 4 solver cells (120 m at 30 m).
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
        f"flume.n_cell = {i1 - i0} {j1 - j0}\n"
        f"flume.stop_time = {T:.1f}\n"
        f"flume.bed.file = {out / 'bed.asc'}\n"
        f"flume.friction.manning_file = {out / 'manning.asc'}\n"
        f"flume.interception.capacity_file = {out / 'capacity.asc'}\n"
        f"FILE = {out / 'rain' / 'rain.inputs'}\n"
        f"flume.gauges.names = {GAUGE}\n"
        f"flume.gauges.{GAUGE}.location = {ox:.1f} {oy:.1f}\n")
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
        f"run_box {' '.join(f'{v:.1f}' for v in run_box)} cells {i1 - i0} {j1 - j0}",
        f"outlet_side {OUTLET} gauge_name {GAUGE} basin_cells_beyond_the_face {cut}",
        f"basin_conductivity_mm_h mean {kb.mean():.3f} zero_percent {100 * (kb == 0).mean():.1f}",
        f"basin_suction_mm {psi_b:.2f}", f"basin_porosity {phi_b:.4f}",
        f"basin_deficit mean {db_.mean():.4f} min {db_.min():.4f} max {db_.max():.4f}",
        f"window {a.window}",
        f"basin_manning_mean {read_asc(out / 'manning.asc')[basin].mean():.4f}",
        f"observed_values {len(q)} provisional {provisional} qualifiers {qualified}",
        f"observed_peak_m3s {max(q):.3f} at_s {tq[int(np.argmax(q))]:.0f}",
        f"observed_start_m3s {q[0]:.3f}",
    ]
    if a.stream_area is not None:
        made = dict(ln.split(" ", 1) for ln in
                    (out / "rasters" / "rasters.txt").read_text().splitlines() if " " in ln)
        if a.breach_streams:
            lost = [k for k in ("breach_cells_lowered", "breach_deepest_cut_m",
                                "depression_volume_before_m3", "depression_volume_after_m3")
                    if k not in made]
            if lost:
                fail(f"{out / 'rasters' / 'rasters.txt'} has no line {lost[0]}")
        in_basin_streams = int((read_asc(out / "rasters" / "streams.asc")[basin] > 0).sum())
        lines.append(
            f"streams area_km2 {a.stream_area} cells_in_basin {in_basin_streams} "
            f"manning {a.stream_manning if a.stream_manning is not None else 'land cover'} "
            + (f"breached cells_lowered {made['breach_cells_lowered']} deepest_cut_m "
               f"{made['breach_deepest_cut_m']} depression_m3_grid before "
               f"{made['depression_volume_before_m3']} after "
               f"{made['depression_volume_after_m3']}" if a.breach_streams
               else "not breached"))
    if a.conductivity == "ssurgo":
        kc = sorted(c["ksat"] for k in keys if in_basin[k] for c in units[k]
                    if texture_class(c["texdesc"]) is not None)
        lines.append(conductivity_line(ksat_source, kc, kb, absent, empty))
    textures = {}
    for k in keys:
        for c in units[k]:
            t = texture_class(c["texdesc"])
            textures[t or "none"] = textures.get(t or "none", 0) + in_basin[k] * c["pct"] / 100
    lines.append("basin_texture_percent " + " ".join(
        f"{t.replace(' ', '_')}:{100 * v / basin.sum():.1f}"
        for t, v in sorted(textures.items(), key=lambda kv: -kv[1])))
    if a.soil_water:
        cb, ib = soil_cap[basin], soil_init[basin]
        without = sum(1 for k in keys if in_basin[k] and cap_unit[k] is None)
        lines.append(
            f"soil_water capacity {a.capacity} capacity_mm mean {cb.mean():.1f} zero_percent "
            f"{100 * (cb == 0).mean():.1f} initial_mm mean {ib.mean():.1f} "
            f"factor {a.capacity_factor} initial_saturation {a.initial_saturation} "
            f"percolation_mm_h {a.percolation} return_time_h {a.return_time} "
            f"deep_fraction {a.deep_fraction} units_without_depth {without} "
            f"soil_components_without_third_bar_water {w3_left_out[0]} of {w3_left_out[1]} "
            f"percent_of_soil_area {w3_left_out[2]:.1f}")
    if a.stream_slopes:
        lines.append(f"stream_slopes cells_in_basin {int((slopes[basin] != 0).sum())} of "
                     f"{int(basin.sum())} stream_cells_in_basin {int((slopes[basin] < 0).sum())}"
                     + (" sealed" if a.seal_streams else ""))
    lines += case_note(a.coarsen)
    (out / "case.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


def run_case(site, argv=None):
    """configure(site) and main(), with a PrepError as the script's message."""
    configure(site)
    try:
        main(argv)
    except PrepError as e:
        fail(str(e))
