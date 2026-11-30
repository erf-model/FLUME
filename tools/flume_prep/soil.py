"""Soil keys on the grid of the run, and a Green-Ampt conductivity map from a table.

A soil key is a word for the surface soil of a map unit, here its texture.
For SSURGO it is that of the dominant component (dominant_keys). The
conductivity of each key comes from the user's own CSV
(`texture,conductivity`, mm/h); no table is built in. Suction and deficit
stay one value each in the deck (flume.infiltration.green_ampt.suction and
.deficit).
"""
import numpy as np

from .grid import PrepError, apply_table, read_table


def _pct(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return -1.0


def dominant_keys(rows):
    """mukey -> (key, component name, percent) of the dominant component.

    `rows` are the components of Soil Data Access, one per component and
    texture: mukey, cokey, comppct_r, compname, texdesc, texcl. The dominant
    component has the largest comppct_r; a tie goes to the smallest cokey.
    Its key is the texture class of its representative texture group at the
    surface (texcl, as 'sandy loam'); without one, the description of that
    group (texdesc, as 'cemented material'); without a surface horizon,
    'none'. Several classes in one group are joined by ' / ' in sorted order.
    Keys are in lower case.
    """
    comps = {}
    for r in rows:
        mk, ck = str(r["mukey"]), str(r["cokey"])
        c = comps.setdefault((mk, ck), {"pct": _pct(r.get("comppct_r")),
                                        "name": r.get("compname") or "",
                                        "texcl": set(), "texdesc": set()})
        if r.get("texcl"):
            c["texcl"].add(str(r["texcl"]).strip().lower())
        if r.get("texdesc"):
            c["texdesc"].add(str(r["texdesc"]).strip().lower())
    best = {}
    for (mk, ck), c in comps.items():
        rank = (c["pct"], -int(ck) if ck.isdigit() else 0)
        if mk not in best or rank > best[mk][0]:
            best[mk] = (rank, c)
    out = {}
    for mk, (_, c) in best.items():
        key = " / ".join(sorted(c["texcl"])) or " / ".join(sorted(c["texdesc"])) or "none"
        out[mk] = (key, c["name"], c["pct"])
    return out


def keys_on_grid(grid, path, field, missing_key=None):
    """The soil key of each grid cell, as indices into a sorted list of keys.

    `path` is a vector file of polygons (the GeoJSON of fetch.ssurgo, or the
    user's own) and `field` the field that holds the key. A cell takes the
    polygon that holds its centre (GDAL's rasterize, which decides a centre
    on an edge between two polygons). A cell in no polygon takes
    `missing_key` when one is given, and stops otherwise; when no cell at
    all is in a polygon, it stops either way. A polygon with no key stops.

    Returns ids (rows, columns; north first, int32), the keys, and the
    number of cells in no polygon.
    """
    import geopandas as gpd
    from rasterio.features import rasterize
    try:
        df = gpd.read_file(path)
    except Exception as e:  # fiona and pyogrio raise their own types
        raise PrepError(f"--soil {path}: not a vector file ({e})")
    if df.crs is None:
        raise PrepError(f"--soil {path}: no coordinate system")
    if field not in df.columns:
        raise PrepError(f"--soil-field {field}: not a field of {path} "
                        f"(fields: {', '.join(c for c in df.columns if c != 'geometry')})")
    df = df[df.geometry.notna() & ~df.geometry.is_empty]
    if len(df) == 0:
        raise PrepError(f"--soil {path}: no polygons in the file")
    raw = df[field]
    text = raw.astype(str).str.strip()
    blank = raw.isna().to_numpy() | (text == "").to_numpy()
    if blank.any():
        raise PrepError(f"--soil-field {field}: {int(blank.sum())} polygons of {path} have "
                        f"no key")
    key = text.str.lower().to_numpy()
    df = df.to_crs(grid.crs)
    names = sorted(set(key))
    index = {k: n for n, k in enumerate(names)}
    ids = rasterize(((g, index[k]) for g, k in zip(df.geometry, key)),
                    out_shape=grid.shape, transform=grid.transform,
                    fill=-1, all_touched=False, dtype="int32")
    empty = ids < 0
    n_empty = int(empty.sum())
    if empty.all():
        raise PrepError(f"--soil {path}: no grid cell is in a polygon (another area, or "
                        f"the file's coordinate system is wrong?)")
    if n_empty:
        if missing_key is None:
            raise PrepError(f"--soil {path}: {n_empty} grid cells are in no polygon; "
                            f"give --soil-missing-key for them")
        mk = missing_key.strip().lower()
        if mk not in index:
            index[mk] = len(names)
            names.append(mk)
        ids[empty] = index[mk]
    # keep only the keys on the grid, in sorted order
    used = np.unique(ids)
    keep = sorted(used, key=lambda n: names[n])
    remap = np.zeros(len(names), dtype=np.int32)
    remap[keep] = np.arange(len(keep), dtype=np.int32)
    return remap[ids], [names[n] for n in keep], n_empty


def conductivity_from_table(ids, names, table_path):
    """Saturated conductivity (mm/h) of each cell from a CSV `texture,conductivity`."""
    table = read_table(table_path, "texture", "conductivity", str, 0.0, "--conductivity-table")
    return apply_table(ids, names, table, "--conductivity-table", table_path)
