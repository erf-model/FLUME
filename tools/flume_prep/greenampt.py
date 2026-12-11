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

The components and their horizons come from Soil Data Access (NRCS):
sda_components. Standard library and the urllib of fetch.py.
"""
import json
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


def map_unit_soil(components, deficit=True):
    """Green-Ampt conductivity (mm/h), suction (mm) and field-capacity
    deficit of one map unit from its components: dicts with pct, texdesc,
    db (fine-earth bulk density, g/cm3), w3 (water at 1/3 bar, % of the
    whole soil) and frag (coarse fragments, % of the volume). Conductivity
    and deficit are means over all components with rock as 0, suction over
    the soil components (module docstring). deficit=False leaves the
    deficit out (None) and needs no bulk density or 1/3-bar water."""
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
