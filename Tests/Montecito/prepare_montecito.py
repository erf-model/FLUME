#!/usr/bin/env python3
"""Prepare the Montecito case (row PF-10) from local files.

Step `bed`: the 5 m bed in UTM 11N (EPSG 26911), NAVD88, from the USGS
1 m bare-earth DEM of the post-event survey (CA_Montecito_2018, flown
11 Jan 2018), averaged onto 5 m cells; cells it leaves empty take the
CA_SoCal_Wildfires_B4_2018 DEM (flown May to Oct 2018). Then the deposit
surface (inverse distance of the deposit depths of Kean et al. 2019, 0
outside the mapped inundation) is subtracted, as PF-10 decision 1 says.
Writes bed_post.tif (no subtraction), deposit.tif and bed.tif.

Needs rasterio and pyogrio (GDAL with OpenFileGDB); see README.md.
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
    ny, nx = bed.shape
    mask = rasterize(((g, 1) for g in poly.geometry), out_shape=(ny, nx),
                     transform=transform, fill=0, dtype="uint8").astype(bool)
    x = bounds[0] + CELL * (np.arange(nx) + 0.5)
    y = bounds[3] - CELL * (np.arange(ny) + 0.5)
    xc, yc = np.meshgrid(x, y)
    px, py, pv = deposit_points(gdb)
    dep = L.idw_surface(xc, yc, mask, px, py, pv, power=2.0)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    write_tif(out / "bed_post.tif", bed, transform)
    write_tif(out / "deposit.tif", dep, transform)
    write_tif(out / "bed.tif", bed - dep, transform)
    empty = int(np.isnan(bed).sum())
    print(f"grid {nx} x {ny} cells of {CELL:g} m, x {bounds[0]:.0f}-{bounds[2]:.0f}, "
          f"y {bounds[1]:.0f}-{bounds[3]:.0f}")
    print(f"cells from CA_Montecito_2018: {n_first}; filled from SoCal 2018: {n_fill}; "
          f"empty: {empty} ({100.0 * empty / bed.size:.1f} %)")
    print(f"inundated cells: {mask.sum()} ({mask.sum() * CELL * CELL / 1e6:.2f} km2); "
          f"empty among them: {int(np.isnan(bed[mask]).sum())}")
    print(f"deposit points: {pv.size}; surface in the polygon mean {dep[mask].mean():.3f} m, "
          f"max {dep[mask].max():.2f} m; volume {dep[mask].sum() * CELL * CELL:.0f} m3")


# The parts of the mapped inundation polygon (exploded, in the order the
# release stores them) that belong to each of the three domains of Barnhart
# et al. (2021): Montecito Creek; San Ysidro and Oak; Romero and Buena
# Vista. Checked by area against Kean et al. (2019) Table 5. Toro Canyon and
# the Carpinteria flows (parts 8 to 14 except 2, 3, 5, 6, 7) are not in
# Barnhart's domains.
GROUPS = {"Montecito": [0], "SanYsidro": [4, 2, 3], "Romero": [1, 5, 6, 7]}
# Barnhart et al. (2021), Sections 2 and 5.3.
VOLUME = {"Montecito": 531000.0, "SanYsidro": 522000.0, "Romero": 332000.0}
CONC = {"Montecito": 0.435, "SanYsidro": 0.588, "Romero": 0.425}
BARNHART_AREA = {"Montecito": 7.0, "SanYsidro": 5.7, "Romero": 5.6}
BARNHART_BASIN = {"Montecito": 12.1, "SanYsidro": 8.7, "Romero": 7.7}


def polygon_parts(gdb):
    import geopandas as gpd
    p = gpd.read_file(gdb, layer="Montecito_Inundation_poly", engine="pyogrio").to_crs(EPSG)
    return p.explode(index_parts=False).reset_index(drop=True)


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
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    domains, inflows, basins = {}, [], []
    for name, ids in GROUPS.items():
        domains[name] = unary_union(parts.geometry[ids]).convex_hull.buffer(a.grow)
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
            relief = float(np.nanmax(dem[catch]) - dem[i, j])
            bmh = float(modhigh[catch].sum()) * cell_km2
            r = int(recv[q])
            di, dj = (r // nx - i, r % nx - j) if r >= 0 else (1, 0)
            inflows.append(dict(domain=name, name=f"{name}_{k + 1}", x=x, y=y,
                                area_km2=float(catch.sum()) * cell_km2, relief_m=relief,
                                bmh_km2=bmh, flow_di=int(di), flow_dj=int(dj)))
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


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("step", choices=["bed", "layout"])
    p.add_argument("--grow", type=float, default=100.0, help="m around each domain's hull")
    p.add_argument("--min-area", type=float, default=0.5,
                   help="km2: smallest channel that gets an inflow")
    p.add_argument("--min-burned", type=float, default=0.25,
                   help="smallest fraction of a basin at moderate or high severity")
    p.add_argument("--data", required=True, help="data folder (FLUME-pf10-data)")
    p.add_argument("--out", required=True, help="output folder")
    p.add_argument("--margin", type=float, default=500.0, help="m around the polygon")
    p.add_argument("--north", type=float, default=1500.0, help="m above the polygon")
    a = p.parse_args()
    if not (a.margin >= 0 and a.north >= 0):
        fail("--margin and --north must be at least 0")
    if not (a.grow >= 0 and a.min_area > 0 and 0 <= a.min_burned <= 1):
        fail("--grow must be at least 0, --min-area above 0, --min-burned in [0, 1]")
    {"bed": step_bed, "layout": step_layout}[a.step](a)


if __name__ == "__main__":
    main()
