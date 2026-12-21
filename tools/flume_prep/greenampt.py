"""Green-Ampt soil of SSURGO map units from the texture of their components.

A soil component takes the Green-Ampt suction head and saturated
conductivity of its texture class in Table 4-7 of the EPA SWMM Hydrology
Reference Manual (Rossman and Huber 2016, from Rawls, Brakensiek and Miller
1983); words of coarse fragments (gravelly, cobbly, ...) are dropped from
the texture. A component with no soil horizon at the depth read (rock
outcrop, urban land, pits) or whose horizon there is bedrock or boulders
takes no water; so do rubble (boulders, fragmental material) and the
'variable' horizons of pits and urban land. A map unit takes the mean
over its components weighted by their percentages: conductivity and
deficit over all of them, those that take no water counting as 0, and
suction over the soil components. Then a
cell of soil fraction a, whose soil has conductivity K and suction times
deficit M, takes a K (1 + a M / F) at a cell-mean depth F infiltrated: the
Green-Ampt capacity of its soil, a K (1 + M / F_soil) with F_soil = F / a.

The porosity of a soil component is that of its whole soil, (1 - rho_b /
2.65)(1 - fragments): SSURGO gives the bulk density rho_b of the fine earth
(< 2 mm) and the volume fraction of coarse fragments (chfrags; none listed
counts as 0). For map_unit_porosity, a component with no bulk density takes
the porosity of its class in Table 4-7 in place of 1 - rho_b / 2.65.

With conductivity="ksat" (map_unit_soil) a soil component takes, in place
of the conductivity of its texture class, the saturated hydraulic
conductivity SSURGO gives for the same horizon (chorizon.ksat_r, um/s;
1 um/s = 3.6 mm/h): sda_ksat or ssurgo_table_ksat. The texture table
gives one mean per texture class (Rawls et al. 1983) and is not specific to
forest soils; SSURGO's value is the survey's representative value for the
horizon, the middle of a permeability class it assigned, not a field
measurement. Rock and components with no horizon count as 0, as before.
The suction stays that of the texture class.

The components and their horizons come from Soil Data Access (NRCS):
sda_components. Standard library and the urllib of fetch.py.
"""
import json
import math
import re

from .grid import PrepError

# EPA SWMM Hydrology Reference Manual Vol. I (EPA/600/R-15/162A, 2016),
# Table 4-7 (Rawls et al. 1983): suction head (in) and conductivity (in/h).
RAWLS = {
    "sand": (1.95, 4.74), "loamy sand": (2.41, 1.18), "sandy loam": (4.33, 0.43),
    "loam": (3.50, 0.13), "silt loam": (6.57, 0.26), "sandy clay loam": (8.60, 0.06),
    "clay loam": (8.22, 0.04), "silty clay loam": (10.75, 0.04), "sandy clay": (9.41, 0.02),
    "silty clay": (11.50, 0.02), "clay": (12.45, 0.01),
}
# The same table: porosity of each class.
RAWLS_POROSITY = {
    "sand": 0.437, "loamy sand": 0.437, "sandy loam": 0.453, "loam": 0.463, "silt loam": 0.501,
    "sandy clay loam": 0.398, "clay loam": 0.464, "silty clay loam": 0.471, "sandy clay": 0.430,
    "silty clay": 0.479, "clay": 0.475,
}
INCH = 25.4
FRAGMENTS = re.compile(r"\b(very|extremely)?\s*(gravelly|cobbly|stony|bouldery|channery|flaggy|"
                       r"cherty|shaly|slaty|rocky|paragravelly)\b\s*")
PARTICLE_DENSITY = 2.65            # g/cm3, for porosity from bulk density
SAND_VARIANTS = {"coarse sandy loam": "sandy loam", "fine sandy loam": "sandy loam",
                 "very fine sandy loam": "sandy loam", "loamy coarse sand": "loamy sand",
                 "loamy fine sand": "loamy sand", "coarse sand": "sand", "fine sand": "sand"}
# horizons that take no water: bedrock, and the rubble, pits and urban land of
# SSURGO, whose horizons have no texture class of Table 4-7
NO_SOIL = {"bedrock", "unweathered bedrock", "weathered bedrock", "boulders",
           "fragmental material", "variable"}
DEPTH_CHUNK = 20                   # map units per depth query of sda_depths
UM_S = 3.6                         # mm/h in 1 um/s (chorizon.ksat_r)
CONDUCTIVITY = ("texture", "ksat")
# organic horizons (litter and peat), skipped by sda_components(organic=False)
ORGANIC = re.compile(r"plant material|\bpeat\b|\bmuck\b")


def texture_class(desc):
    """Rawls class of an SSURGO texture description, coarse fragments dropped;
    None for no horizon or one of NO_SOIL."""
    if desc is None:
        return None
    t = FRAGMENTS.sub(" ", desc.lower())
    t = " ".join(t.replace("-", " ").split())
    if t in NO_SOIL:
        return None
    t = SAND_VARIANTS.get(t, t)
    if t not in RAWLS:
        raise PrepError(f"texture '{desc}' has no class in Table 4-7 (RAWLS)")
    return t


def component_porosity(c, cls=None):
    """Whole-soil porosity of a component dict (db, frag), checked; with no
    bulk density, that of Table 4-7 for the class `cls` when given."""
    if not 0.0 <= c["frag"] < 100.0:
        raise PrepError(f"component of texture '{c['texdesc']}' has {c['frag']} % coarse "
                        f"fragments")
    if c["db"] is None:
        if cls is None:
            raise PrepError(f"component of texture '{c['texdesc']}' has no bulk density")
        fine = RAWLS_POROSITY[cls]
    else:
        fine = 1.0 - c["db"] / PARTICLE_DENSITY
    return fine * (1.0 - c["frag"] / 100.0)


def usable_ksat(k):
    """Whether `k` can be a Green-Ampt conductivity: a finite number above 0."""
    return k is not None and math.isfinite(k) and k > 0.0


def map_unit_soil(components, deficit=True, conductivity="texture"):
    """Green-Ampt conductivity (mm/h), suction (mm) and field-capacity
    deficit of one map unit from its components: dicts with pct, texdesc,
    db (fine-earth bulk density, g/cm3), w3 (water at 1/3 bar, % of the
    whole soil) and frag (coarse fragments, % of the volume). Conductivity
    and deficit are means over all components with rock as 0, suction over
    the soil components (module docstring). deficit=False leaves the
    deficit out (None) and needs no bulk density or 1/3-bar water.
    conductivity="ksat" takes each soil component's own ksat (mm/h, in the
    dict) in place of the value of its texture class; a soil component
    whose ksat is missing, not finite or not above 0 stops."""
    if conductivity not in CONDUCTIVITY:
        raise PrepError(f"conductivity '{conductivity}': must be one of "
                        f"{', '.join(CONDUCTIVITY)}")
    total = sum(c["pct"] for c in components)
    if total <= 0:
        raise PrepError("a map unit with no component percentages")
    k = s = d = soil = 0.0
    for c in components:
        if c["texdesc"] is None and c["db"] is not None:
            raise PrepError("a component with a surface horizon but no texture")
        cls = texture_class(c["texdesc"])
        if cls is None:
            continue                 # rock outcrop, urban land, pits, dams: no infiltration
        psi, ks = RAWLS[cls]
        if conductivity == "ksat":
            kc = c.get("ksat")
            if not usable_ksat(kc):
                raise PrepError(f"component {c.get('cokey')} of texture '{c['texdesc']}' has "
                                f"ksat {kc}: must be finite and above 0")
            k += c["pct"] * kc
        else:
            k += c["pct"] * ks * INCH
        s += c["pct"] * psi * INCH
        soil += c["pct"]
        if not deficit:
            continue
        if c["db"] is None or c["w3"] is None:
            raise PrepError(f"component of texture '{c['texdesc']}' has no bulk density or "
                            f"1/3-bar water")
        dc = component_porosity(c) - c["w3"] / 100.0
        if not dc > 0.0:
            raise PrepError(f"component of texture '{c['texdesc']}' holds more water at 1/3 "
                            f"bar than its porosity")
        d += c["pct"] * dc
    if soil == 0:
        return 0.0, None, None
    return k / total, s / soil, (d / total if deficit else None)


def map_unit_porosity(components):
    """Soil fraction a (percent of the soil components over all) and the mean
    whole-soil porosity of the soil components, weighted by their percentages;
    (0, None) for a map unit with no soil."""
    total = sum(c["pct"] for c in components)
    if total <= 0:
        raise PrepError("a map unit with no component percentages")
    p = soil = 0.0
    for c in components:
        cls = texture_class(c["texdesc"])
        if cls is None:
            continue
        p += c["pct"] * component_porosity(c, cls)
        soil += c["pct"]
    if soil == 0:
        return 0.0, None
    return soil / total, p / soil


def map_unit_capacity(components, depths, drainable=False):
    """Water a map unit's soil holds when full, mm: the mean over its
    components, weighted by their percentages, of porosity times depth, a
    component with no soil (texture_class None) counting as 0. With
    `drainable` the water held at 1/3 bar (w3, the field capacity) is taken
    off the porosity: the water that drains by gravity, which is what a
    store with no field capacity (flume.soil_water) can hold and release.
    `depths` maps each cokey to its soil depth in cm (sda_depths) or None; a
    soil component with no depth (or, with `drainable`, no 1/3-bar water)
    is left out of the mean. None when no component is left. Used by flume.soil_water.capacity (Tests/BearCreek)."""
    w = total = 0.0
    for c in components:
        cls = texture_class(c["texdesc"])
        if cls is None:
            total += c["pct"]
            continue
        d = depths.get(str(c["cokey"]))
        if d is None:
            continue
        water = component_porosity(c, cls)
        if drainable:
            if c["w3"] is None:
                continue             # no 1/3-bar water: left out, as one with no depth
            water -= c["w3"] / 100.0
            if not water > 0.0:
                raise PrepError(f"component {c['cokey']} of texture '{c['texdesc']}' holds "
                                f"more water at 1/3 bar than its porosity")
        w += c["pct"] * water * d * 10.0
        total += c["pct"]
    return w / total if total > 0 else None


def sda_depths(mukeys, fetch):
    """Soil depth of every component of the map units `mukeys`, cm, from
    Soil Data Access: the top of its shallowest restrictive layer
    (corestrictions.resdept_r, bedrock or any other), else the bottom of
    its deepest horizon (chorizon.hzdepb_r), else None. Returns
    {cokey: depth}. `fetch(url, body, headers)` returns the response bytes."""
    url = "https://sdmdataaccess.sc.egov.usda.gov/Tabular/post.rest"
    ordered = sorted(str(m) for m in mukeys)
    out = {}
    for s in range(0, len(ordered), DEPTH_CHUNK):     # small queries: the service times out
        keys = ",".join(repr(m) for m in ordered[s:s + DEPTH_CHUNK])
        q = ("SELECT c.cokey, "
             "(SELECT MIN(r.resdept_r) FROM corestrictions r WHERE r.cokey = c.cokey) "
             "AS resdept, "
             "(SELECT MAX(ch.hzdepb_r) FROM chorizon ch WHERE ch.cokey = c.cokey) AS bottom "
             f"FROM component c WHERE c.mukey IN ({keys})")
        body = json.dumps({"query": q, "format": "JSON+COLUMNNAME"}).encode()
        try:
            t = json.loads(fetch(url, body, {"Content-Type": "application/json"})).get("Table")
        except (ValueError, AttributeError):
            raise PrepError("Soil Data Access did not answer in JSON for map units "
                            f"{ordered[s:s + 3]}...") from None
        if not t:
            raise PrepError("Soil Data Access returned no component for map units "
                            f"{ordered[s:s + 3]}...")
        head = t[0]
        for row in t[1:]:
            r = dict(zip(head, row))
            d = r["resdept"] if r["resdept"] is not None else r["bottom"]
            out[str(r["cokey"])] = None if d is None else float(d)
    return out


def _ssurgo_tables(folder):
    """Readers of the tabular folder of a SSURGO download (Web Soil Survey):
    table(name, *columns) gives the rows of a table as lists of those
    columns, number(v) a float or None for an empty field. The text files
    have no header: the column order is read from mstab.txt and
    mstabcol.txt of the same folder."""
    import csv
    from pathlib import Path
    folder = Path(folder)

    def rows(name):
        path = folder / name
        if not path.is_file():
            raise PrepError(f"{path} is missing: not the tabular folder of a SSURGO download")
        with open(path, newline="", encoding="utf-8", errors="replace") as f:
            return list(csv.reader(f, delimiter="|", quotechar='"'))

    files = {r[0]: r[-1] for r in rows("mstab.txt") if r}
    cols = {}
    for r in rows("mstabcol.txt"):
        if r:
            try:
                cols.setdefault(r[0], []).append((int(r[1]), r[2]))
            except (ValueError, IndexError):
                raise PrepError(f"{folder / 'mstabcol.txt'}: a row that is not table, "
                                f"column number, column name") from None

    def table(name, *want):
        if name not in files or name not in cols:
            raise PrepError(f"{folder}: mstab.txt or mstabcol.txt does not describe {name}")
        order = [c for _, c in sorted(cols[name])]
        missing = [w for w in want if w not in order]
        if missing:
            raise PrepError(f"{folder}: table {name} has no column {missing[0]}")
        idx = [order.index(w) for w in want]
        out = []
        for r in rows(files[name] + ".txt"):
            if not r:
                continue
            if len(r) != len(order):
                raise PrepError(f"{folder / (files[name] + '.txt')}: a row of {len(r)} fields, "
                                f"{len(order)} expected")
            out.append([r[i] for i in idx])
        return out

    def number(v, what="depth"):
        try:
            return float(v) if v.strip() else None
        except ValueError:
            raise PrepError(f"{folder}: a {what} that is not a number: '{v}'") from None

    return table, number


def ssurgo_table_depths(folder):
    """The soil depth of every component in a SSURGO download (Web Soil
    Survey: the tabular folder of an area of interest or a survey area), cm,
    by the rule of sda_depths: the top of the shallowest restrictive layer
    (corestrictions.resdept_r), else the bottom of the deepest horizon
    (chorizon.hzdepb_r), else None. Returns {cokey: depth}."""
    table, number = _ssurgo_tables(folder)
    res, bottom = {}, {}
    for cokey, d in table("corestrictions", "cokey", "resdept_r"):
        d = number(d)
        if d is not None and (cokey not in res or d < res[cokey]):
            res[cokey] = d
    for cokey, d in table("chorizon", "cokey", "hzdepb_r"):
        d = number(d)
        if d is not None and (cokey not in bottom or d > bottom[cokey]):
            bottom[cokey] = d
    return {cokey: res.get(cokey, bottom.get(cokey))
            for (cokey,) in table("component", "cokey")}


def horizon_key(top):
    """The key of a horizon in the ksat tables: its top depth in cm, as text."""
    return f"{float(top):g}"


def ssurgo_table_ksat(folder):
    """The saturated hydraulic conductivity of every horizon in a SSURGO
    download (chorizon.ksat_r), um/s: {cokey: {horizon_key(top): ksat or
    None}}."""
    table, number = _ssurgo_tables(folder)
    out = {}
    for cokey, top, k in table("chorizon", "cokey", "hzdept_r", "ksat_r"):
        top = number(top)
        if top is not None:
            out.setdefault(cokey, {})[horizon_key(top)] = number(k, "ksat")
    return out


def sda_ksat(mukeys, fetch):
    """As ssurgo_table_ksat, from Soil Data Access, for the components of
    the map units `mukeys`. `fetch(url, body, headers)` returns the response
    bytes."""
    url = "https://sdmdataaccess.sc.egov.usda.gov/Tabular/post.rest"
    ordered = sorted(str(m) for m in mukeys)
    out = {}
    for s in range(0, len(ordered), DEPTH_CHUNK):
        keys = ",".join(repr(m) for m in ordered[s:s + DEPTH_CHUNK])
        q = ("SELECT c.cokey, ch.hzdept_r, ch.ksat_r FROM component c "
             "INNER JOIN chorizon ch ON ch.cokey = c.cokey "
             f"WHERE c.mukey IN ({keys})")
        body = json.dumps({"query": q, "format": "JSON+COLUMNNAME"}).encode()
        try:
            t = json.loads(fetch(url, body, {"Content-Type": "application/json"})).get("Table")
        except (ValueError, AttributeError):
            raise PrepError("Soil Data Access did not answer in JSON for map units "
                            f"{ordered[s:s + 3]}...") from None
        if not t:
            continue                 # map units whose components have no horizon
        head = t[0]
        for row in t[1:]:
            r = dict(zip(head, row))
            if r["hzdept_r"] is None:
                continue
            k = r["ksat_r"]
            out.setdefault(str(r["cokey"]), {})[horizon_key(r["hzdept_r"])] = (
                None if k is None else float(k))
    if not out:
        raise PrepError("Soil Data Access returned no horizon for map units "
                        f"{ordered[:3]}...")
    return out


def component_ksat(ksat, cokey, top):
    """Conductivity (mm/h) of the horizon of component `cokey` whose top is
    at `top` cm, from a table of sda_ksat or ssurgo_table_ksat; None when
    the table has no value for it."""
    if top is None:
        return None
    k = ksat.get(str(cokey), {}).get(horizon_key(top))
    if k is None:
        return None
    try:
        return UM_S * float(k)
    except (TypeError, ValueError):
        raise PrepError(f"component {cokey}: a ksat that is not a number: '{k}'") from None


def sda_components(mukeys, fetch, organic=True):
    """The components of the map units `mukeys` and one horizon of each, from
    Soil Data Access: dicts of mukey, cokey, compname, comppct_r, texdesc,
    dbthirdbar_r, wthirdbar_r and fragvol (summed over chfrags).

    organic=True: the surface horizon (top at 0). organic=False: the
    shallowest horizon whose representative texture is not organic (plant
    material, peat, muck), as under a forest litter layer; its top depth is
    in hzdept_r. A component with no horizon gives one row with texdesc None.
    `fetch(url, body, headers)` returns the response bytes."""
    keys = ",".join(repr(str(m)) for m in sorted(mukeys))
    frag = ("(SELECT SUM(f.fragvol_r) FROM chfrags f WHERE f.chkey = ch.chkey) AS fragvol")
    if organic:
        q = ("SELECT c.mukey, c.cokey, c.compname, c.comppct_r, tg.texdesc, ch.dbthirdbar_r, "
             f"ch.wthirdbar_r, {frag} FROM component c "
             "LEFT JOIN chorizon ch ON ch.cokey = c.cokey AND ch.hzdept_r = 0 "
             "LEFT JOIN chtexturegrp tg ON tg.chkey = ch.chkey AND tg.rvindicator = 'Yes' "
             f"WHERE c.mukey IN ({keys}) "
             "ORDER BY c.mukey, c.comppct_r DESC, c.cokey")
    else:
        q = ("SELECT c.mukey, c.cokey, c.compname, c.comppct_r, ch.hzdept_r, tg.texdesc, "
             f"ch.dbthirdbar_r, ch.wthirdbar_r, {frag} FROM component c "
             "LEFT JOIN chorizon ch ON ch.cokey = c.cokey "
             "LEFT JOIN chtexturegrp tg ON tg.chkey = ch.chkey AND tg.rvindicator = 'Yes' "
             f"WHERE c.mukey IN ({keys}) "
             "ORDER BY c.mukey, c.comppct_r DESC, c.cokey, ch.hzdept_r")
    url = "https://sdmdataaccess.sc.egov.usda.gov/Tabular/post.rest"
    body = json.dumps({"query": q, "format": "JSON+COLUMNNAME"}).encode()
    t = json.loads(fetch(url, body, {"Content-Type": "application/json"})).get("Table")
    if not t:
        raise PrepError(f"Soil Data Access returned no components for {len(mukeys)} map units")
    rows = [dict(zip(t[0], r)) for r in t[1:]]
    if organic:
        return rows
    return first_mineral(rows)


def first_mineral(rows):
    """Of the horizons of each component (ordered by top depth), the
    shallowest whose texture is not organic; a component with only organic
    horizons, or none, keeps one row with texdesc None."""
    out, seen = [], {}
    for r in rows:
        ck = r["cokey"]
        if ck in seen:
            continue
        desc = r.get("texdesc")
        if desc is not None and ORGANIC.search(desc.lower()):
            continue
        if desc is None and r.get("hzdept_r") is not None:
            continue                 # a horizon with no texture group: look deeper
        seen[ck] = True
        out.append(r)
    for r in rows:
        if r["cokey"] not in seen:
            seen[r["cokey"]] = True
            out.append(dict(r, texdesc=None, dbthirdbar_r=None, wthirdbar_r=None, fragvol=None,
                            hzdept_r=None))
    return out
