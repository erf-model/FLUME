#!/usr/bin/env python3
"""Score a Montecito run (row PF-10) the way Barnhart et al. (2021) did.

Reads max_depth from the last plotfile of a run (flume.flood_maps = 1) and
compares it on the run's 5 m grid with the mapped inundation polygon and
the peak-depth points of Kean et al. (2019):
  scored cells: the domain (domains.geojson), less the polygons of the
  other domains' creeks and the basins above the inflows (basins.geojson),
  so only the fan below the inflows counts, as in Barnhart Section 6.
Prints TP, FP, FN, Omega_Tm, the threat score, Delta_o, Delta_u (our
reading of Barnhart Eqs 5-6, montecito_lib.depth_deltas), Cm, the number of
depth points, their mean residual, and Barnhart Table 2 beside them.

Barnhart's paper does not agree with itself on two points, so both are
printed and labelled: (1) Eq 8 weights extent and depth equally, but all
18 Cm values of Table 2 follow 0.5 Omega_Tm + 0.125 (Delta_o + Delta_u)
(within 0.0007); compare with Table 2 using "Cm Tab 2". (2) The text
normalizes Delta_o and Delta_u by the sum of all residuals, which would
make them add to 1; Table 2 rows do not, so we divide by the sum of
observed depths (montecito_lib.depth_deltas), our reading.

Needs geopandas, rasterio and pyogrio (README.md).
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tools"))
import montecito_lib as L  # noqa: E402
import prepare_montecito as P  # noqa: E402
from flume_prep import plotfile  # noqa: E402

# Barnhart et al. (2021) Table 2, best overall simulation: Omega_Tm, Delta_o,
# Delta_u, Cm.
TABLE2 = {
    "Montecito": {"RAMMS": (0.482, 0.252, 0.202, 0.298), "FLO-2D": (0.418, 0.317, 0.209, 0.275),
                  "D-Claw": (0.461, 0.138, 0.317, 0.288)},
    "SanYsidro": {"RAMMS": (0.514, 0.299, 0.396, 0.344), "FLO-2D": (0.526, 0.516, 0.249, 0.359),
                  "D-Claw": (0.487, 0.281, 0.382, 0.327)},
    "Romero": {"RAMMS": (0.639, 0.331, 0.424, 0.414), "FLO-2D": (0.615, 0.312, 0.470, 0.405),
               "D-Claw": (0.614, 0.313, 0.398, 0.396)},
}
NM = {"Montecito": 223, "SanYsidro": 143, "Romero": 258}


def last_plotfile(run):
    plts = sorted((p for p in run.glob("plt*") if (p / "Header").exists()),
                  key=lambda p: int("".join(c for c in p.name if c.isdigit()) or -1))
    if not plts:
        sys.exit(f"compare_montecito.py: no plotfile in {run}")
    return plts[-1]


def score(case, data, name, run, end_time=7200.0):
    """Barnhart's scores of the last plotfile of run, which must be at
    end_time s or later (0 accepts any)."""
    import geopandas as gpd
    from rasterio.features import rasterize
    from rasterio.transform import from_origin
    for what, path in (("--case", case / "domains.geojson"), ("--data", data / P.GDB_REL),
                       ("--run", run)):
        if not path.exists():
            sys.exit(f"compare_montecito.py: {what}: {path} does not exist")
    plt = last_plotfile(run)
    head, f = plotfile.read(plt, only=["max_depth", "bed_elevation"])
    if head["time"] < end_time - 1e-6:
        sys.exit(f"compare_montecito.py: {plt} is at {head['time']:.1f} s, before {end_time:g} s; "
                 f"the run has not finished (--time 0 scores it anyway)")
    d = f["max_depth"][::-1, :]  # north row first, as the rasters
    x0, y0 = head["prob_lo"][:2]
    ny, nx = d.shape
    for k, n in ((0, nx), (1, ny)):
        size = (head["prob_hi"][k] - head["prob_lo"][k]) / n
        if abs(size - P.CELL) > 1e-6 * P.CELL:
            sys.exit(f"compare_montecito.py: {plt} has cells of {size:g} m; the case is on {P.CELL:g} m")
    t = from_origin(x0, y0 + ny * P.CELL, P.CELL, P.CELL)
    parts = P.polygon_parts(data / P.GDB_REL)
    own = P.group_parts(parts, name)
    other = [g for k in P.GROUPS if k != name for g in P.group_parts(parts, k)]
    dom = gpd.read_file(case / "domains.geojson")
    hull = dom.geometry[dom["domain"] == name].iloc[0]
    bas = gpd.read_file(case / "basins.geojson").set_crs(P.EPSG, allow_override=True)
    bas = list(bas.geometry)

    def r(geoms):
        if not geoms:
            return np.zeros((ny, nx), bool)
        return rasterize([(g, 1) for g in geoms], out_shape=(ny, nx), transform=t, fill=0,
                         dtype="uint8").astype(bool)
    bed = f["bed_elevation"][::-1, :]
    # the sea (bed at or below 0 m NAVD88; prepare_montecito.py OCEAN_BED) is not scored
    scored = r([hull]) & ~r(other) & ~r(bas) & (bed > 0.0)
    observed = r(own)
    tp, fp, fn = L.confusion(d, observed, scored)
    om = L.omega_tm(tp, fp, fn)
    ts = L.threat_score(tp, fp, fn)
    # peak-depth points in the scored area
    pts = gpd.read_file(data / P.GDB_REL, layer="Inundation", engine="pyogrio").to_crs(P.EPSG)
    pts = pts[pts["Max_Flow_Depth_m"].notna() & (pts["Max_Flow_Depth_m"] > 0)]
    j = np.floor((pts.geometry.x.to_numpy() - x0) / P.CELL).astype(int)
    i = np.floor((y0 + ny * P.CELL - pts.geometry.y.to_numpy()) / P.CELL).astype(int)
    ok = (i >= 0) & (i < ny) & (j >= 0) & (j < nx)
    ok[ok] = scored[i[ok], j[ok]]
    dobs = pts["Max_Flow_Depth_m"].to_numpy(float)[ok]
    dmod = d[i[ok], j[ok]]
    do, du = L.depth_deltas(dobs, dmod)
    c = L.cm(om, do, du)
    c2 = L.cm_table2(om, do, du)
    grids = dict(depth=d, bed=bed, scored=scored, observed=observed,
                 extent=(x0, x0 + nx * P.CELL, y0, y0 + ny * P.CELL),
                 px=pts.geometry.x.to_numpy()[ok], py=pts.geometry.y.to_numpy()[ok],
                 dobs=dobs, dmod=dmod)
    return dict(grids=grids, cm2=c2, plotfile=plt.name, time=head["time"], tp=tp, fp=fp, fn=fn, omega=om, ts=ts,
                do=do, du=du, cm=c, n=int(ok.sum()), bias=float(np.mean(dmod - dobs)),
                area_sim=float((d[scored] > L.DEPTH_THRESHOLD).sum() * P.CELL ** 2 / 1e6),
                area_obs=float(observed[scored].sum() * P.CELL ** 2 / 1e6))


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--case", required=True, help="case folder of prepare_montecito.py")
    p.add_argument("--data", required=True, help="data folder (FLUME-pf10-data)")
    p.add_argument("--domain", required=True, choices=list(P.GROUPS))
    p.add_argument("--run", required=True, help="run folder with the plotfiles")
    p.add_argument("--label", default="FLUME", help="name of the run in the table")
    p.add_argument("--time", type=float, default=7200.0,
                   help="s: the last plotfile must be at this time or later (0: any)")
    a = p.parse_args()
    if not a.time >= 0:
        sys.exit(f"compare_montecito.py: --time must be at least 0, got {a.time}")
    s = score(Path(a.case), Path(a.data), a.domain, Path(a.run), a.time)
    print(f"{a.domain} {a.label}: {s['plotfile']} at {s['time']:.0f} s")
    print(f"  inundated > 0.5 m: simulated {s['area_sim']:.3f} km2, mapped {s['area_obs']:.3f} km2; "
          f"TP {s['tp']} FP {s['fp']} FN {s['fn']} cells")
    print(f"  depth points {s['n']} (Barnhart {NM[a.domain]}); mean d_mod - d_obs {s['bias']:+.2f} m")
    print("  Cm Eq 8 is (2 Omega_Tm + Delta_o + Delta_u)/4 as printed; Cm Tab 2 is")
    print("  0.5 Omega_Tm + 0.125 (Delta_o + Delta_u), the weights Barnhart's Table 2 values")
    print("  follow (montecito_lib.cm_table2). Compare Cm Tab 2 with Table 2.")
    print(f"  {'model':10s} {'Omega_Tm':>9s} {'Delta_o':>8s} {'Delta_u':>8s} {'Cm Eq 8':>8s} {'Cm Tab 2':>9s} {'TS':>6s}")
    print(f"  {a.label:10s} {s['omega']:9.3f} {s['do']:8.3f} {s['du']:8.3f} {s['cm']:8.3f} {s['cm2']:9.3f} {s['ts']:6.3f}")
    for m, (om, do, du, c) in TABLE2[a.domain].items():
        print(f"  {m:10s} {om:9.3f} {do:8.3f} {du:8.3f} {L.cm(om, do, du):8.3f} {c:9.3f} {1 - om:6.3f}")


if __name__ == "__main__":
    main()
