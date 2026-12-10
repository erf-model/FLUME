#!/usr/bin/env python3
"""Prepare the Montecito case (row PF-10) from local files.

Step `bed`: the 5 m bed in UTM 11N (EPSG 26911), NAVD88, from the USGS
1 m bare-earth DEM of the post-event survey (CA_Montecito_2018, flown
11 Jan 2018), averaged onto 5 m cells; cells it leaves empty take the
CA_SoCal_Wildfires_B4_2018 DEM (flown May to Oct 2018). Then the deposit
surface (inverse distance of the deposit depths of Kean et al. 2019, 0
outside the mapped inundation) is subtracted, as PF-10 decision 1 says.
Writes bed_post.tif (no subtraction), deposit.tif and bed.tif.

Step `layout`: the three domains of Barnhart et al. (2021), each the convex
hull of its creeks' mapped inundation grown by --grow m; a priority-flood
drainage on the USGS 10 m DEM; an inflow where a channel of more than
--min-area km2 enters a domain, its basin's area, relief and area burned at
moderate or high severity, and the Gartner et al. (2014) shares. Writes
domains.geojson, basins.geojson and inflows.json.

Step `decks`: one folder per domain with bed.asc, case.inputs, an inflow
line across each channel, and runs A to E (README.md) with a triangle
hydrograph per inflow. --no-deposit, --upstream-inflows, --line-length and
--peak-factor write variants in folders of their own.

Needs rasterio, geopandas and pyogrio (GDAL with OpenFileGDB); see README.md.
"""
import argparse
import glob
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import montecito_lib as L  # noqa: E402

CELL = 5.0
EPSG = 26911
GDB_REL = "usgs_kean2019/extracted/GIS_9January2018_Montecito_Debris-Flow_Event/MontecitoDF.gdb"


def fail(msg):
    sys.exit(f"prepare_montecito.py: {msg}")


def grid_from_polygon(gdb, margin, north):
    import geopandas as gpd
    poly = gpd.read_file(gdb, layer="Montecito_Inundation_poly", engine="pyogrio").to_crs(EPSG)
    x0, y0, x1, y1 = poly.total_bounds
    x0 = np.floor((x0 - margin) / CELL) * CELL
    y0 = np.floor((y0 - margin) / CELL) * CELL
    x1 = np.ceil((x1 + margin) / CELL) * CELL
    y1 = np.ceil((y1 + north) / CELL) * CELL
    return poly, (x0, y0, x1, y1)


def average_dems(files, bounds):
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.transform import from_origin
    from rasterio.warp import reproject
    x0, y0, x1, y1 = bounds
    nx = int(round((x1 - x0) / CELL))
    ny = int(round((y1 - y0) / CELL))
    transform = from_origin(x0, y1, CELL, CELL)
    out = np.full((ny, nx), np.nan, np.float32)
    for f in files:
        with rasterio.open(f) as src:
            if src.crs.to_epsg() != EPSG:
                fail(f"{f}: expected EPSG {EPSG}, found {src.crs}")
            dst = np.full((ny, nx), np.nan, np.float32)
            reproject(rasterio.band(src, 1), dst, src_transform=src.transform,
                      src_crs=src.crs, src_nodata=src.nodata,
                      dst_transform=transform, dst_crs=src.crs, dst_nodata=np.nan,
                      resampling=Resampling.average)
        fill = np.isnan(out) & np.isfinite(dst)
        out[fill] = dst[fill]
    return out, transform


def write_tif(path, a, transform):
    import rasterio
    with rasterio.open(path, "w", driver="GTiff", height=a.shape[0], width=a.shape[1],
                       count=1, dtype="float32", crs=f"EPSG:{EPSG}", transform=transform,
                       nodata=np.nan, compress="deflate") as dst:
        dst.write(a.astype(np.float32), 1)


def deposit_points(gdb):
    import geopandas as gpd
    xs, ys, vs = [], [], []
    for layer in ("Inundation", "Boundary"):
        df = gpd.read_file(gdb, layer=layer, engine="pyogrio").to_crs(EPSG)
        d = df["Sed_Depth_m"]
        keep = d.notna() & (d >= 0)
        df = df[keep]
        xs.append(df.geometry.x.to_numpy())
        ys.append(df.geometry.y.to_numpy())
        vs.append(df["Sed_Depth_m"].to_numpy(float))
    return np.concatenate(xs), np.concatenate(ys), np.concatenate(vs)


def step_bed(a):
    from rasterio.features import rasterize
    data = Path(a.data)
    gdb = data / GDB_REL
    poly, bounds = grid_from_polygon(gdb, a.margin, a.north)
    first = sorted(glob.glob(str(data / "dem_1m" / "*CA_Montecito_2018.tif")))
    fill = sorted(glob.glob(str(data / "dem_1m" / "*CA_SoCal_Wildfires_B4_2018.tif")))
    if not first:
        fail(f"no CA_Montecito_2018 DEM tiles in {data / 'dem_1m'}")
    bed, transform = average_dems(first, bounds)
    n_first = int(np.isfinite(bed).sum())
    if fill:
        b2, _ = average_dems(fill, bounds)
        take = np.isnan(bed) & np.isfinite(b2)
        bed[take] = b2[take]
    n_fill = int(np.isfinite(bed).sum()) - n_first
    # Cells neither 1 m survey covers: the USGS 10 m DEM, bilinear, on land;
    # the sea (10 m DEM at or below 0 m, or empty) at OCEAN_BED.
    dem10 = data / "dem_10m" / "USGS_13_n35w120.tif"
    if not dem10.exists():
        fail(f"{dem10} is missing (README.md, How to run)")
    coarse, _ = dem10_utm(dem10, bounds, res=CELL)
    gap = np.isnan(bed)
    land = gap & np.isfinite(coarse) & (coarse > 0.0)
    sea = gap & ~land
    bed[land] = coarse[land]
    bed[sea] = OCEAN_BED
    ny, nx = bed.shape
    mask = rasterize(((g, 1) for g in poly.geometry), out_shape=(ny, nx),
                     transform=transform, fill=0, dtype="uint8").astype(bool)
    x = bounds[0] + CELL * (np.arange(nx) + 0.5)
    y = bounds[3] - CELL * (np.arange(ny) + 0.5)
    xc, yc = np.meshgrid(x, y)
    px, py, pv = deposit_points(gdb)
    dep = L.idw_surface(xc, yc, mask, px, py, pv, power=2.0)
    out = Path(a.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    write_tif(out / "bed_post.tif", bed, transform)
    write_tif(out / "deposit.tif", dep, transform)
    write_tif(out / "bed.tif", bed - dep, transform)
    print(f"grid {nx} x {ny} cells of {CELL:g} m, x {bounds[0]:.0f}-{bounds[2]:.0f}, "
          f"y {bounds[1]:.0f}-{bounds[3]:.0f}")
    print(f"cells from CA_Montecito_2018: {n_first}; filled from SoCal 2018: {n_fill}; "
          f"from the 10 m DEM: {int(land.sum())}; sea at {OCEAN_BED:g} m: {int(sea.sum())}")
    print(f"inundated cells: {mask.sum()} ({mask.sum() * CELL * CELL / 1e6:.2f} km2); "
          f"from the 10 m DEM among them: {int(land[mask].sum())}; sea: {int(sea[mask].sum())}")
    print(f"deposit points: {pv.size}; surface in the polygon mean {dep[mask].mean():.3f} m, "
          f"max {dep[mask].max():.2f} m; volume {dep[mask].sum() * CELL * CELL:.0f} m3")


# The parts of the mapped inundation polygon (exploded, in the order the
# release stores them) that belong to each of the three domains of Barnhart
# et al. (2021): Montecito Creek; San Ysidro and Oak; Romero and Buena
# Vista. Their areas (PART_M2, m2 in UTM 11N) agree with Kean et al. (2019b)
# Table 5; group_parts stops if a part's area differs by more than 0.1 %, so
# another storage order cannot change the groups silently. Toro Canyon and
# the Carpinteria flows (parts 8 to 14) are not in Barnhart's domains.
GROUPS = {"Montecito": [0], "SanYsidro": [4, 2, 3], "Romero": [1, 5, 6, 7]}
PART_M2 = {0: 998572.0, 4: 1056046.0, 2: 10448.0, 3: 14792.0, 1: 758747.0, 5: 35409.0,
           6: 1016.0, 7: 393.0}
# Barnhart et al. (2021), Sections 2 and 5.3.
VOLUME = {"Montecito": 531000.0, "SanYsidro": 522000.0, "Romero": 332000.0}
CONC = {"Montecito": 0.435, "SanYsidro": 0.588, "Romero": 0.425}
BARNHART_AREA = {"Montecito": 7.0, "SanYsidro": 5.7, "Romero": 5.6}
BARNHART_BASIN = {"Montecito": 12.1, "SanYsidro": 8.7, "Romero": 7.7}


def polygon_parts(gdb):
    import geopandas as gpd
    p = gpd.read_file(gdb, layer="Montecito_Inundation_poly", engine="pyogrio").to_crs(EPSG)
    return p.explode(index_parts=False).reset_index(drop=True)


def group_parts(parts, name):
    """The mapped polygons of one domain, each checked by its area."""
    out = []
    for i in GROUPS[name]:
        if i >= len(parts):
            fail(f"the inundation layer has {len(parts)} parts; part {i} of {name} is missing")
        g = parts.geometry[i]
        if abs(g.area - PART_M2[i]) > 1e-3 * PART_M2[i]:
            fail(f"part {i} of {name} is {g.area:.0f} m2, not {PART_M2[i]:.0f} m2: "
                 f"the release stores its parts in another order")
        out.append(g)
    return out


def dem10_utm(path, bounds, res=10.0):
    """The 3DEP 1/3 arc-second DEM on a UTM grid of res metres."""
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.transform import from_origin
    from rasterio.warp import reproject
    x0, y0, x1, y1 = bounds
    nx = int(round((x1 - x0) / res))
    ny = int(round((y1 - y0) / res))
    t = from_origin(x0, y1, res, res)
    out = np.full((ny, nx), np.nan, np.float32)
    with rasterio.open(path) as src:
        reproject(rasterio.band(src, 1), out, src_transform=src.transform, src_crs=src.crs,
                  src_nodata=src.nodata, dst_transform=t, dst_crs=f"EPSG:{EPSG}",
                  dst_nodata=np.nan, resampling=Resampling.bilinear)
    return out, t


def step_layout(a):
    """Domains (convex hull of each group's polygons grown by --grow m),
    inflow points where a channel of more than --min-area km2 enters a
    domain, and the basin above each inflow with its area, relief and the
    area burned at moderate or high soil burn severity."""
    import json
    import rasterio
    from shapely.geometry import mapping
    from shapely.ops import unary_union
    from rasterio.features import rasterize, shapes
    from rasterio.warp import reproject
    from rasterio.enums import Resampling

    data = Path(a.data)
    parts = polygon_parts(data / GDB_REL)
    bounds = (254000.0, 3810500.0, 264000.0, 3822000.0)
    dem, t = dem10_utm(data / "dem_10m" / "USGS_13_n35w120.tif", bounds)
    if np.isnan(dem).any():
        # an empty cell would be an outlet and cut the basins short
        fail(f"the 10 m DEM leaves {int(np.isnan(dem).sum())} cells of the drainage grid empty")
    edge = np.zeros(dem.shape, bool)
    edge[0, :] = edge[-1, :] = edge[:, 0] = edge[:, -1] = True
    ny, nx = dem.shape
    order, recv = L.drainage_tree(dem)
    cell_km2 = abs(t.a * t.e) / 1e6
    A = (L.accumulation(order, recv) * cell_km2).reshape(dem.shape)
    # soil burn severity on the same grid
    sbs = np.zeros(dem.shape, np.uint8)
    with rasterio.open(data / "sbs" / "sbs_thomas_10m.tif") as src:
        reproject(rasterio.band(src, 1), sbs, src_transform=src.transform, src_crs=src.crs,
                  dst_transform=t, dst_crs=f"EPSG:{EPSG}", resampling=Resampling.nearest)
    modhigh = (sbs == 3) | (sbs == 4)
    out = Path(a.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    domains, inflows, basins = {}, [], []
    for name in GROUPS:
        domains[name] = unary_union(group_parts(parts, name)).convex_hull.buffer(a.grow)
    masks = {k: rasterize([(h, 1)], out_shape=dem.shape, transform=t, fill=0,
                          dtype="uint8").astype(bool).ravel() for k, h in domains.items()}
    for name in GROUPS:
        inside = masks[name]
        others = np.zeros_like(inside)
        for k, m in masks.items():
            if k != name:
                others |= m
        # entry cells: inside the domain, reached from a channel cell of
        # more than --min-area outside it
        src_cells = np.flatnonzero((~inside) & (A.ravel() > a.min_area) & (recv >= 0))
        entry = sorted({int(recv[k]) for k in src_cells if inside[recv[k]]},
                       key=lambda q: -A.ravel()[q])
        catches = {q: L.catchment(order, recv, q) for q in entry}
        # drop an entry that drains another entry (the channel re-entered),
        # one whose basin reaches into another domain (a neighbour's fan),
        # and one whose basin burned at moderate or high severity on less
        # than --min-burned of its area (no debris source)
        keep = [q for q in entry
                if not any(catches[q][p] for p in entry if p != q)
                and not (catches[q] & others).any()
                and modhigh.ravel()[catches[q]].mean() >= a.min_burned]
        for k, q in enumerate(keep):
            i, j = divmod(q, nx)
            x = t.c + (j + 0.5) * t.a
            y = t.f + (i + 0.5) * t.e
            catch = catches[q].reshape(dem.shape)
            if (catch & edge).any():
                fail(f"{name}_{k + 1}: its basin reaches the edge of the drainage grid")
            relief = float(np.nanmax(dem[catch]) - dem[i, j])
            bmh = float(modhigh[catch].sum()) * cell_km2
            r = int(recv[q])
            if r < 0:
                fail(f"{name}_{k + 1}: the entry cell is an outlet; no flow direction")
            di, dj = r // nx - i, r % nx - j
            # the same channel --upstream m up-canyon: follow the donor
            # with the largest drainage area
            u, walked = q, 0.0
            while walked < a.upstream:
                donors = np.flatnonzero(recv == u)
                if donors.size == 0:
                    fail(f"{name}_{k + 1}: the channel ends {walked:.0f} m above the inflow")
                v = int(donors[np.argmax(A.ravel()[donors])])
                walked += t.a * np.hypot(v // nx - u // nx, v % nx - u % nx)
                u = v
            ui, uj = divmod(u, nx)
            ur = int(recv[u])
            inflows.append(dict(domain=name, name=f"{name}_{k + 1}", x=x, y=y,
                                area_km2=float(catch.sum()) * cell_km2, relief_m=relief,
                                bmh_km2=bmh, flow_di=int(di), flow_dj=int(dj),
                                up_m=walked, up_x=t.c + (uj + 0.5) * t.a,
                                up_y=t.f + (ui + 0.5) * t.e, up_di=int(ur // nx - ui),
                                up_dj=int(ur % nx - uj)))
            for geom, v in shapes(catch.astype(np.uint8), mask=catch, transform=t):
                basins.append(dict(type="Feature", geometry=geom,
                                   properties=dict(domain=name, name=f"{name}_{k + 1}")))
    # volume shares, hydrographs
    for name in GROUPS:
        rows = [f for f in inflows if f["domain"] == name]
        if not rows:
            fail(f"no inflow found for {name}; lower --min-area")
        w = L.gartner_weights([f["bmh_km2"] for f in rows], [f["relief_m"] for f in rows])
        for f, wi in zip(rows, w):
            f["share"] = float(wi)
            f["volume_m3"] = float(wi * VOLUME[name])
    with open(out / "domains.geojson", "w") as fh:
        json.dump(dict(type="FeatureCollection", crs=dict(type="name", properties=dict(name=f"EPSG:{EPSG}")),
                       features=[dict(type="Feature", geometry=mapping(h), properties=dict(domain=k,
                                 area_km2=h.area / 1e6)) for k, h in domains.items()]), fh)
    with open(out / "basins.geojson", "w") as fh:
        json.dump(dict(type="FeatureCollection", features=basins), fh)
    with open(out / "inflows.json", "w") as fh:
        json.dump(inflows, fh, indent=1)
    for name, h in domains.items():
        rows = [f for f in inflows if f["domain"] == name]
        print(f"{name}: domain {h.area / 1e6:.2f} km2 (Barnhart {BARNHART_AREA[name]}); "
              f"{len(rows)} inflows, basins {sum(f['area_km2'] for f in rows):.2f} km2 "
              f"(Barnhart {BARNHART_BASIN[name]})")
        for f in rows:
            print(f"   {f['name']}: x {f['x']:.0f} y {f['y']:.0f} area {f['area_km2']:.2f} km2 "
                  f"relief {f['relief_m']:.0f} m Bmh {f['bmh_km2']:.2f} km2 share {f['share']:.3f} "
                  f"V {f['volume_m3']:.0f} m3")


# Barnhart et al. (2021) Section 2: water volume per domain (rain minus
# 10 mm/h of infiltration), the clear-water run A.
WATER = {"Montecito": 300000.0, "SanYsidro": 215000.0, "Romero": 191000.0}
# Barnhart et al. (2021) Table 1 (expert opinion) and Table 2 (best overall
# simulation per domain), as given there (log10 where the table gives log).
FLO2D_EXPERT = dict(log_mu=1.0, log_ys=2.0, log_k=3.36, n=0.027)
FLO2D_BEST = {"Montecito": dict(log_vt=5.59, log_mu=1.000, log_ys=0.150, log_k=2.43, n=0.1500),
              "SanYsidro": dict(log_vt=5.47, log_mu=-0.437, log_ys=0.919, log_k=2.55, n=0.0774),
              "Romero": dict(log_vt=5.38, log_mu=1.130, log_ys=-0.336, log_k=2.99, n=0.0282)}
RAMMS_EXPERT = dict(mu=0.05, xi=1000.0)
RAMMS_BEST = {"Montecito": dict(log_vt=5.62, mu=0.00274, xi=232.0),
              "SanYsidro": dict(log_vt=5.57, mu=0.00187, xi=1560.0),
              "Romero": dict(log_vt=5.54, mu=0.01070, xi=707.0)}
OCEAN_BED = -2.0     # m NAVD88, the sea: cells no DEM covers above 0 m (step bed)
LINE_LENGTH = 40.0   # m, each inflow line across its channel


def runs_for(name):
    """(label, total volume, concentration or None, friction keys)."""
    c = CONC[name]
    fe, fb = FLO2D_EXPERT, FLO2D_BEST[name]
    re_, rb = RAMMS_EXPERT, RAMMS_BEST[name]

    def quad(p):
        return ("flume.friction.model = quadratic\n"
                f"flume.friction.yield_stress = {10 ** p['log_ys']:.6g} 0\n"
                f"flume.friction.viscosity = {10 ** p['log_mu']:.6g} 0\n"
                f"flume.friction.laminar_resistance = {10 ** p['log_k']:.6g}\n"
                f"flume.friction.manning = {p['n']:.6g}\n"
                f"flume.debris.concentration = {c:.6g}\n")

    def voel(p):
        return ("flume.friction.model = voellmy\n"
                f"flume.friction.voellmy_mu = {p['mu']:.6g}\n"
                f"flume.friction.voellmy_xi = {p['xi']:.6g}\n")
    return [
        ("A", WATER[name], None, "flume.friction.model = manning\nflume.friction.manning = 0.027\n"),
        ("B", VOLUME[name], c, quad(fe)),
        ("C", 10 ** fb["log_vt"], c, quad(fb)),
        ("D", VOLUME[name], None, voel(re_)),
        ("E", 10 ** rb["log_vt"], None, voel(rb)),
    ]


def write_asc(path, a, x0, y0, cell):
    ny, nx = a.shape
    with open(path, "w") as f:
        f.write(f"ncols {nx}\nnrows {ny}\nxllcorner {x0:.3f}\nyllcorner {y0:.3f}\n"
                f"cellsize {cell:g}\nNODATA_value -9999\n")
        np.savetxt(f, a, fmt="%.3f")


def step_decks(a):
    """One folder per domain: bed.asc on the domain's rectangle (its hull's
    bounds plus 100 m), an inflow line across each channel with a triangle
    hydrograph per run, case.inputs and run_A..E.inputs."""
    import json
    import geopandas as gpd
    import rasterio
    out = Path(a.out).resolve()
    bedfile = out / ("bed_post.tif" if a.no_deposit else "bed.tif")
    with rasterio.open(bedfile) as r:
        bed = r.read(1)
        t = r.transform
    inflows = json.load(open(out / "inflows.json"))
    dom = gpd.read_file(out / "domains.geojson")
    for _, row in dom.iterrows():
        name = row["domain"]
        if name not in a.domains:
            continue
        x0, y0, x1, y1 = row.geometry.bounds
        rows = [f for f in inflows if f["domain"] == name]
        if a.upstream_inflows:
            # the moved lines must lie inside the rectangle
            for f in rows:
                x0, x1 = min(x0, f["up_x"] - a.line_length), max(x1, f["up_x"] + a.line_length)
                y0, y1 = min(y0, f["up_y"] - a.line_length), max(y1, f["up_y"] + a.line_length)
        x0 = np.floor((x0 - 100) / CELL) * CELL
        y0 = np.floor((y0 - 100) / CELL) * CELL
        x1 = np.ceil((x1 + 100) / CELL) * CELL
        y1 = min(np.ceil((y1 + 100) / CELL) * CELL, t.f)
        j0 = int(round((x0 - t.c) / CELL))
        j1 = int(round((x1 - t.c) / CELL))
        i0 = int(round((t.f - y1) / CELL))
        i1 = int(round((t.f - y0) / CELL))
        if j0 < 0 or i0 < 0 or j1 > bed.shape[1] or i1 > bed.shape[0]:
            fail(f"{name}: the domain's rectangle leaves the bed grid")
        b = bed[i0:i1, j0:j1].copy()
        if np.isnan(b).any():
            fail(f"{name}: the bed has empty cells; run step bed again")
        sea = int((b <= 0.0).sum())
        tag = ("_nodeposit" if a.no_deposit else "") + ("_up" if a.upstream_inflows else "") \
            + ("" if a.line_length == LINE_LENGTH else f"_w{a.line_length:g}") \
            + ("" if a.peak_factor == 1 else f"_p{a.peak_factor:g}")
        d = out / (name + tag)
        d.mkdir(exist_ok=True)
        write_asc(d / "bed.asc", b, x0, y0, CELL)
        lines = []
        for f in rows:
            if a.upstream_inflows:
                f = dict(f, x=f["up_x"], y=f["up_y"], flow_di=f["up_di"], flow_dj=f["up_dj"])
            # The points are centres of 10 m cells, on corners of the 5 m
            # grid; half a cell moves the line's centre to a 5 m cell centre.
            f = dict(f, x=f["x"] + 0.5 * CELL, y=f["y"] + 0.5 * CELL)
            # across the flow: the flow vector (dx, dy) = (dj, -di)
            fx, fy = f["flow_dj"], -f["flow_di"]
            nrm = np.hypot(fx, fy)
            px, py = -fy / nrm, fx / nrm
            h = 0.5 * a.line_length
            lx0, ly0, lx1, ly1 = f["x"] - h * px, f["y"] - h * py, f["x"] + h * px, f["y"] + h * py
            for v, lo, hi in ((lx0, x0, x1), (lx1, x0, x1), (ly0, y0, y1), (ly1, y0, y1)):
                if not lo <= v <= hi:
                    fail(f"{f['name']}: its inflow line leaves the domain's rectangle")
            lines.append((f, (lx0, ly0, lx1, ly1)))
        case = [f"# {name}: written by prepare_montecito.py decks from {bedfile.name}",
                f"flume.prob_lo = {x0:.1f} {y0:.1f}",
                f"flume.prob_hi = {x1:.1f} {y1:.1f}",
                f"flume.n_cell = {b.shape[1]} {b.shape[0]}",
                f"flume.bed.file = {d / 'bed.asc'}",
                "flume.inflows.names = " + " ".join(f["name"] for f, _ in lines)]
        for f, (lx0, ly0, lx1, ly1) in lines:
            case.append(f"flume.inflows.{f['name']}.line = {lx0:.2f} {ly0:.2f} {lx1:.2f} {ly1:.2f}")
        (d / "case.inputs").write_text("\n".join(case) + "\n")
        summary = [f"{name}: rectangle {b.shape[1]} x {b.shape[0]} cells, {sea} sea cells"]
        for label, vt, c, fric in runs_for(name):
            txt = [f"# run {label} of {name}: total volume {vt:.0f} m3"
                   + (f", C = {c}" if c else ", no bulking"), fric.rstrip()]
            for f, _ in lines:
                hyd = L.triangle_hydrograph(f["share"] * vt, peak_factor=a.peak_factor)
                if c:
                    hyd = L.water_part(hyd, c)
                hf = d / f"hyd_{label}_{f['name']}.txt"
                hf.write_text(f"# {f['name']} run {label}: share {f['share']:.4f} of {vt:.0f} m3"
                              + (f", times (1 - C) = {1 - c:.3f}" if c else "") + "\n"
                              + "".join(f"{tt:.3f} {q:.6g}\n" for tt, q in hyd))
                txt.append(f"flume.inflows.{f['name']}.file = {hf}")
            (d / f"run_{label}.inputs").write_text("\n".join(txt) + "\n")
            peak = a.peak_factor * max(L.rickenmann_peak(f["share"] * vt) for f, _ in lines)
            summary.append(f"   run {label}: Vt {vt:.0f} m3, largest inflow peak {peak:.0f} m3/s")
        print("\n".join(summary))


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("step", choices=["bed", "layout", "decks"])
    p.add_argument("--upstream", type=float, default=200.0,
                   help="layout: m up-canyon of each inflow for the moved inflow")
    p.add_argument("--upstream-inflows", action="store_true",
                   help="decks: put each inflow line --upstream m up-canyon")
    p.add_argument("--line-length", type=float, default=LINE_LENGTH,
                   help="decks: m, length of each inflow line")
    p.add_argument("--peak-factor", type=float, default=1.0,
                   help="decks: scale each Rickenmann peak by this, in (0, 1]; duration grows by its inverse")
    p.add_argument("--domains", nargs="+", choices=list(GROUPS), default=list(GROUPS),
                   help="decks: domains to write")
    p.add_argument("--no-deposit", action="store_true",
                   help="decks: use the bed without the deposit subtraction")
    p.add_argument("--grow", type=float, default=100.0, help="m around each domain's hull")
    p.add_argument("--min-area", type=float, default=0.5,
                   help="km2: smallest channel that gets an inflow")
    p.add_argument("--min-burned", type=float, default=0.25,
                   help="smallest fraction of a basin at moderate or high severity")
    p.add_argument("--data", help="data folder of the downloads (README.md); bed and layout")
    p.add_argument("--out", required=True, help="output folder")
    p.add_argument("--margin", type=float, default=500.0, help="m around the polygon")
    p.add_argument("--north", type=float, default=1500.0, help="m above the polygon")
    a = p.parse_args()
    if a.step in ("bed", "layout") and not a.data:
        fail(f"step {a.step} needs --data")
    for opt, v, ok, rule in (
            ("--margin", a.margin, a.margin >= 0, "at least 0"),
            ("--north", a.north, a.north >= 0, "at least 0"),
            ("--grow", a.grow, a.grow >= 0, "at least 0"),
            ("--min-area", a.min_area, a.min_area > 0, "above 0"),
            ("--min-burned", a.min_burned, 0 <= a.min_burned <= 1, "in [0, 1]"),
            ("--upstream", a.upstream, 0 <= a.upstream <= 2000, "in [0, 2000]"),
            ("--line-length", a.line_length, 5 <= a.line_length <= 500, "in [5, 500]"),
            ("--peak-factor", a.peak_factor, 0 < a.peak_factor <= 1, "above 0 and at most 1")):
        if not ok:
            fail(f"{opt} must be {rule}, got {v}")
    {"bed": step_bed, "layout": step_layout, "decks": step_decks}[a.step](a)


if __name__ == "__main__":
    main()
