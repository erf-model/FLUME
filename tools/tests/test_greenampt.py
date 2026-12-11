"""Tests of tools/flume_prep/greenampt.py and tools/flume_prep/basin.py.

No network. The map-unit values are worked by hand from Table 4-7 of the
EPA SWMM Hydrology Reference Manual (Rossman and Huber 2016); the
Las Flores map unit 465340 is also checked in Tests/EatonLasFlores.
Run from the repository: python3 -m pytest tools/tests
"""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

from flume_prep import greenampt as G  # noqa: E402
from flume_prep.basin import priority_flood_basin  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402

INCH = 25.4


def comp(pct, tex, db=None, w3=None, frag=0.0):
    return dict(pct=pct, texdesc=tex, db=db, w3=w3, frag=frag)


def test_table_4_7_porosity():
    # the rows of Table 4-7, porosity column
    assert G.RAWLS_POROSITY["sandy loam"] == 0.453
    assert G.RAWLS_POROSITY["silt loam"] == 0.501
    assert G.RAWLS_POROSITY["loamy sand"] == 0.437
    assert set(G.RAWLS_POROSITY) == set(G.RAWLS)


def test_no_soil_horizons():
    for t in ("Unweathered bedrock", "Bedrock", "Boulders", "Fragmental material", "Variable",
              None):
        assert G.texture_class(t) is None, t
    assert G.texture_class("Very gravelly loamy coarse sand") == "loamy sand"
    with pytest.raises(PrepError, match="no class in Table 4-7"):
        G.texture_class("Slightly decomposed plant material")


def test_map_unit_without_deficit():
    # 60 % gravelly sandy loam, 25 % silt loam, 15 % rock outcrop
    cs = [comp(60, "Gravelly sandy loam"), comp(25, "Silt loam"),
          comp(15, "Unweathered bedrock")]
    k, s, d = G.map_unit_soil(cs, deficit=False)
    assert d is None
    assert k == pytest.approx((60 * 0.43 + 25 * 0.26) * INCH / 100, rel=1e-14)
    assert s == pytest.approx((60 * 4.33 + 25 * 6.57) * INCH / 85, rel=1e-14)
    with pytest.raises(PrepError, match="no bulk density or 1/3-bar water"):
        G.map_unit_soil(cs)                  # the field-capacity deficit needs them


def test_map_unit_porosity():
    cs = [comp(60, "Gravelly sandy loam", db=1.50, frag=20.0), comp(25, "Silt loam"),
          comp(15, None)]               # rock outcrop: no horizon
    a, phi = G.map_unit_porosity(cs)
    p1 = (1 - 1.50 / 2.65) * 0.80          # from the bulk density, whole soil
    p2 = 0.501                             # no bulk density: Table 4-7, no fragments
    assert a == pytest.approx(0.85, rel=1e-14)
    assert phi == pytest.approx((60 * p1 + 25 * p2) / 85, rel=1e-14)
    assert G.map_unit_porosity([comp(100, "Bedrock")]) == (0.0, None)
    with pytest.raises(PrepError, match="coarse fragments"):
        G.map_unit_porosity([comp(100, "Loam", db=1.4, frag=100.0)])


def test_first_mineral_horizon():
    rows = [
        # a forest soil: litter, then a gravelly sandy loam at 3 cm
        dict(mukey="1", cokey="10", hzdept_r="0", texdesc="Slightly decomposed plant material",
             dbthirdbar_r=None, wthirdbar_r=None, fragvol=None),
        dict(mukey="1", cokey="10", hzdept_r="3", texdesc="Gravelly sandy loam",
             dbthirdbar_r="1.5", wthirdbar_r="12", fragvol="20"),
        dict(mukey="1", cokey="10", hzdept_r="30", texdesc="Loam",
             dbthirdbar_r="1.4", wthirdbar_r="20", fragvol=None),
        # rock outcrop: no horizon at all
        dict(mukey="1", cokey="11", hzdept_r=None, texdesc=None, dbthirdbar_r=None,
             wthirdbar_r=None, fragvol=None),
        # a horizon with no texture group, then a loam
        dict(mukey="1", cokey="12", hzdept_r="0", texdesc=None, dbthirdbar_r="1.3",
             wthirdbar_r="25", fragvol=None),
        dict(mukey="1", cokey="12", hzdept_r="10", texdesc="Loam", dbthirdbar_r="1.4",
             wthirdbar_r="22", fragvol=None),
        # organic only (a peat): no mineral horizon
        dict(mukey="1", cokey="13", hzdept_r="0", texdesc="Peat", dbthirdbar_r="0.3",
             wthirdbar_r="60", fragvol=None),
    ]
    got = {r["cokey"]: r for r in G.first_mineral(rows)}
    assert set(got) == {"10", "11", "12", "13"}
    assert got["10"]["texdesc"] == "Gravelly sandy loam" and got["10"]["hzdept_r"] == "3"
    assert got["11"]["texdesc"] is None
    assert got["12"]["texdesc"] == "Loam" and got["12"]["hzdept_r"] == "10"
    assert got["13"]["texdesc"] is None and got["13"]["dbthirdbar_r"] is None


def test_sda_queries():
    seen = []

    def fake(url, body, headers):
        seen.append(json.loads(body)["query"])
        return json.dumps({"Table": [["mukey", "cokey", "hzdept_r", "texdesc"],
                                     ["1", "10", "0", "Moderately decomposed plant material"],
                                     ["1", "10", "5", "Sandy loam"]]}).encode()
    rows = G.sda_components([1], fake, organic=False)
    assert [r["texdesc"] for r in rows] == ["Sandy loam"]
    assert "ch.hzdept_r = 0" not in seen[-1] and "ORDER BY c.mukey, c.comppct_r DESC, c.cokey, " \
        "ch.hzdept_r" in seen[-1]
    rows = G.sda_components([1], fake, organic=True)
    assert len(rows) == 2 and "ch.hzdept_r = 0" in seen[-1]
    with pytest.raises(PrepError, match="no components"):
        G.sda_components([1], lambda *a: b'{"Table": []}')


def test_basin_of_a_plane_is_its_row():
    # a plane falling east at 0.02: east is steeper than either diagonal
    # (0.02 / sqrt 2 along it), so every cell drains straight east and the
    # basin of a cell is the cells west of it in its row
    ny, nx = 21, 15
    j, i = np.mgrid[0:ny, 0:nx]
    z = 10.0 - 0.02 * i * 30.0
    # one cell in from the east edge (the edge cells drain along the edge)
    basin, (oj, oi), acc = priority_flood_basin(z, 30.0, (5, nx - 2), 0)
    assert (oj, oi) == (5, nx - 2)
    assert basin[5, :nx - 1].all() and basin.sum() == nx - 1
    assert acc[5, nx - 2] == nx - 1
    # snapping is checked on a valley in Tests/EatonLasFlores/test_las_flores.py


def test_snap_at_the_edges_of_the_grid():
    # z = j + i: every cell drains south-west to (0, 0); the largest drainage
    # area near any cell is toward the south-west corner
    z = np.add.outer(np.arange(10.0), np.arange(10.0))
    _, (oj, oi), _ = priority_flood_basin(z, 1.0, (1, 5), 3)
    assert oj >= 0 and oi >= 0 and (oj, oi) != (1, 5)
    _, (oj, oi), _ = priority_flood_basin(z, 1.0, (0, 0), 3)
    assert (oj, oi) == (0, 0)
    with pytest.raises(PrepError, match="outside the grid"):
        priority_flood_basin(z, 1.0, (-1, 5), 0)
    with pytest.raises(PrepError, match="outside the grid"):
        priority_flood_basin(z, 1.0, (3, 10), 0)
