#!/usr/bin/env python3
"""Build the Brooklyn validation basin of Annis, Badas and Mascaro (2026).

usage: prepare_brooklyn.py <data directory> <case directory> <storm> <sewer> [cell]
                           [--rain <rain directory> | --gauge-label start|end]

  storm   ophelia (29 Sep 2023), henri (21 Aug 2021) or ida (1 Sep 2021)
  sewer   none     no sewer (No-SW of the paper)
          design   44 mm/h taken from the rain (Sim-SW)
          inlets   a sink at each stormwater inlet (Out-SW)
  cell    the cell size in m: 2 (default) or 1, the size of the paper
  --rain  take the rain from the grids that tools/prepare_rain.py wrote into
          this directory (radar rain, for one), not from the gauge BKNYRD.
          They must be in EPSG:26918, from the lower left corner of the
          terrain, on cells of whole metres, and start with the storm (UTC).
          After their end the run is dry; a line says so when that is before
          the 18 h.
  --gauge-label
          which end of its 5 min the time of a gauge depth is. start
          (default): the depth falls in the 5 min after its time, as in the
          authors' rain file. end: in the 5 min before it, as the New York
          State Mesonet describes its 5 min data.

The data directory holds the files of the authors' HydroShare record
(README.md, "Data and acknowledgements"):

  Data_NP_VB/BKNYRD.csv, BuildingsBasinRaster.tif, LAI_StudyBasin.tif,
             LC_Basin_Infiltration.tif, Bacino.shp (.shx, .dbf)
  LISFLOOD_FP_Setup_Annis_et_al_2025/dem_buildings_VB.dem,
             manning_VB.n.asc, NY_VB.bci

The case directory receives bed.asc, buildings.asc, basin.asc (1 in the
basin; for plot_ida.py, not read by FLUME), manning.asc, conductivity.asc, capacity.asc, rain/ (an index and its grids), inlets.txt,
brooklyn.inputs and case.txt. Needs numpy, scipy, rasterio, pyshp and pyproj.

The data are on cells of 1 m. On cells of 2 m, a cell is a building when
more than half of it is; its bed and its roughness are the means of its open
1 m cells; the soil, the canopy and the rain are the means of the four. The
rain that then falls on a building cell goes to the nearest open cell. An
inlet or a sensor on a building cell moves to the centre of the nearest open
cell.
"""
import csv
import datetime as dt
import sys
from pathlib import Path

import numpy as np

# The run of the paper: 18 h in steps of 5 min, from these local times (EDT).
STORMS = {
    "ophelia": dt.datetime(2023, 9, 29, 0, 0),
    "henri": dt.datetime(2021, 8, 21, 17, 0),
    "ida": dt.datetime(2021, 9, 1, 17, 0),
}
SEWERS = ("none", "design", "inlets")
EDT_TO_UTC = dt.timedelta(hours=4)
HOURS = 18
STEP = 300.0                 # s, the step of the gauge record
DESIGN_RATE = 44.0           # mm/h, the 5-year 1-hour storm (Eq. 2)
CONDUCTIVITY = 3.6           # mm/h = 1e-6 m/s on grass, bare soil and tree pits
PERVIOUS = (2, 3)            # classes of LC_Basin_Infiltration.tif that infiltrate
# The soil of the authors' script: the defaults of Landlab's
# SoilInfiltrationGreenAmpt. Sandy loam, pore-size index 0.378 and bubbling
# pressure 0.1466 m, gives the head (2 + 3 l) / (1 + 3 l) * h_b / 2.
# Porosity 1 - 1590/2650 less the initial moisture 0.15 gives the deficit.
SUCTION = (2.0 + 3.0 * 0.378) / (1.0 + 3.0 * 0.378) * 0.1466 / 2.0 * 1000.0  # mm
DEFICIT = (1.0 - 1590.0 / 2650.0) - 0.15
LEAF_STORAGE = 0.2           # mm per unit of leaf area index (Eq. A2)
BUILDING_HEIGHT = 10.0       # m; the paper's buildings are walls of no height
INLET_AREA = 0.4             # m2
INLET_COEFFICIENT = 0.226    # k of Eq. 3 after calibration (0.75 x 0.302)
INLET_EXPONENT = -0.816
# FloodNet sensors of the basin (Sensor Deployment Metadata, read 28 Nov 2026).
SENSORS = (
    ("sensor7", "BK-4th-av-garfield-pl-0erv80", -73.983944, 40.675855),
    ("sensor8", "BK-carroll-st-4th-av-0ery00", -73.984089, 40.676281),
)


HEADER = ("ncols", "nrows", "xllcorner", "yllcorner", "cellsize", "dx", "dy", "nodata_value")


def fail(msg):
    sys.exit("prepare_brooklyn.py: " + msg)


def read_asc(path, optional=False):
    """An ESRI ASCII grid: the header and the values, north row first. With
    `optional`, the header may have no NODATA_value line."""
    if not Path(path).is_file():
        fail(f"{path} is missing")
    lines = 6
    if optional:
        with open(path) as f:
            lines = next((i for i, ln in enumerate(f)
                          if (ln.split() or [""])[0].lower() not in HEADER), 0)
        if lines == 0:
            fail(f"{path} is not an ESRI ASCII grid")
    head = {}
    with open(path) as f:
        for _ in range(lines):
            k, v = f.readline().split()
            head[k.lower()] = float(v)
        a = np.loadtxt(f, ndmin=2)
    if a.shape != (int(head["nrows"]), int(head["ncols"])):
        fail(f"{path}: {a.shape} values for a header of {head['nrows']:g} x {head['ncols']:g}")
    return head, a


def write_asc(path, a, x0, y0, cell, fmt):
    rows, cols = a.shape
    with open(path, "w") as f:
        f.write(f"ncols {cols}\nnrows {rows}\nxllcorner {x0!r}\nyllcorner {y0!r}\n"
                f"cellsize {cell}\n")
        np.savetxt(f, a, fmt=fmt)


def read_tif(path, shape, x0, y1):
    import rasterio
    with rasterio.open(path) as r:
        a = r.read(1)
        t = r.transform
    if a.shape != shape or abs(t.c - x0) > 1e-6 or abs(t.f - y1) > 1e-6 or t.a != 1.0 or t.e != -1.0:
        fail(f"{path} is not on the grid of the terrain")
    return a


def read_rain(path, start, label="start"):
    """Rain depth in mm of each 5 min of the run, from the gauge record.
    `label`: the time of a record is the "start" or the "end" of its 5 min."""
    first = 1 if label == "end" else 0
    want = [start + dt.timedelta(seconds=STEP * (k + first))
            for k in range(int(HOURS * 3600 / STEP))]
    found = {}
    lo, hi = want[0], want[-1]
    with open(path, newline="") as f:
        rows = csv.reader(f)
        head = next(rows)
        if head[2] != "precip_incremental [mm]":
            fail(f"{path}: the third column is '{head[2]}', not 'precip_incremental [mm]'")
        for r in rows:
            t = dt.datetime.strptime(r[1][:19], "%Y-%m-%d %H:%M:%S")
            if lo <= t <= hi:
                if not r[1].endswith("EDT"):
                    fail(f"{path}: {r[1]} is not in EDT")
                if r[2] == "":
                    fail(f"{path}: no rain value at {r[1]}")
                found[t] = float(r[2])
    missing = [t for t in want if t not in found]
    if missing:
        fail(f"{path}: no record at {missing[0]}")
    p = np.array([found[t] for t in want])
    if (p < 0).any():
        fail(f"{path}: a rain depth below 0")
    return p


def rain_facts(path):
    """The first value of each line `name value` of a rain.txt."""
    if not path.is_file():
        fail(f"{path} is missing: is this a directory written by tools/prepare_rain.py?")
    out = {}
    for line in path.read_text().split("\n"):
        w = line.split(None, 1)
        if len(w) == 2 and not w[0].startswith("#"):
            out.setdefault(w[0], w[1].strip())
    return out


def read_gridded_rain(folder, start, shape, x0, y0):
    """The rain that tools/prepare_rain.py wrote into `folder`: its facts and
    the list of (time s, length s, grid file) from the start of the storm.

    `start` is in EDT, `shape` the rows and columns of the 1 m terrain and
    (x0, y0) its lower left corner. Stops unless the grids are on that
    terrain and start with the storm.
    """
    facts = rain_facts(folder / "rain.txt")
    for k in ("crs", "x0", "y0", "nx", "ny", "cell", "start", "rain_cell"):
        if k not in facts:
            fail(f"{folder / 'rain.txt'} has no line '{k}'")
    if facts["crs"].upper() != "EPSG:26918":
        fail(f"--rain {folder}: the grids are in {facts['crs']}, not EPSG:26918")
    if abs(float(facts["x0"]) - x0) > 1e-3 or abs(float(facts["y0"]) - y0) > 1e-3:
        fail(f"--rain {folder}: the corner is ({facts['x0']}, {facts['y0']}), "
             f"not ({x0}, {y0}) of the terrain")
    size = (float(facts["ny"]) * float(facts["cell"]), float(facts["nx"]) * float(facts["cell"]))
    if size != (float(shape[0]), float(shape[1])):
        fail(f"--rain {folder}: the grids cover {size[1]:g} x {size[0]:g} m, not the "
             f"{shape[1]} x {shape[0]} m of the terrain")
    if float(facts["rain_cell"]) % 1.0 or float(facts["rain_cell"]) < 1.0:
        fail(f"--rain {folder}: rain cells of {facts['rain_cell']} m are not whole metres")
    want = (start + EDT_TO_UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
    if facts["start"] != want:
        fail(f"--rain {folder}: the rain starts at {facts['start']}, not {want}, "
             f"the start of the storm")
    index = folder / "rain" / "index.txt"
    if not index.is_file():
        fail(f"{index} is missing")
    rows = [ln.split("#")[0].split() for ln in index.read_text().split("\n")]
    rows = [(float(w[0]), folder / "rain" / w[1]) for w in rows if w]
    if len(rows) < 2 or rows[0][0] != 0.0:
        fail(f"{index}: no grid at time 0, or no end")
    if any(b[0] <= a[0] for a, b in zip(rows, rows[1:])):
        fail(f"{index}: the times do not increase")
    if rows[-1][0] > HOURS * 3600.0:
        fail(f"{index}: the rain ends at {rows[-1][0]:g} s, after the {HOURS} h of the run")
    return facts, [(a[0], b[0] - a[0], a[1]) for a, b in zip(rows, rows[1:])]


def check_rain_grid(path, head, facts):
    """Stops unless a rain grid is on the cells that rain.txt gives."""
    d = float(facts["rain_cell"])
    want = {"ncols": -(-float(facts["nx"]) * float(facts["cell"]) // d),
            "nrows": -(-float(facts["ny"]) * float(facts["cell"]) // d),
            "xllcorner": float(facts["x0"]), "yllcorner": float(facts["y0"]), "cellsize": d}
    for k, v in want.items():
        if abs(head.get(k, float("nan")) - v) <= 1e-3:
            continue
        fail(f"{path}: {k} is {head.get(k)}, not the {v:g} of rain.txt")


def on_terrain(rain, rain_cell, shape):
    """A rain grid (north first, from the lower left corner) on the 1 m cells."""
    a = np.repeat(np.repeat(rain, rain_cell, axis=0), rain_cell, axis=1)
    if a.shape[0] < shape[0] or a.shape[1] < shape[1]:
        fail(f"a rain grid of {a.shape[1]} x {a.shape[0]} m does not cover the terrain")
    return a[a.shape[0] - shape[0]:, :shape[1]]


def roof_groups(building):
    """The buildings (groups of cells joined by their sides) by number, and
    the open cells that touch each by a side, by the number of the building.
    An open cell between two buildings belongs to the larger number."""
    from scipy import ndimage
    cross = ndimage.generate_binary_structure(2, 1)
    lab, n = ndimage.label(building, structure=cross)
    return lab, ndimage.grey_dilation(lab, footprint=cross) - lab, n


def shed_roofs(rain, lab, ring, n):
    """The rain grid once each building has shed its rain, in equal shares, to
    the open cells that touch it. As roof_factor, for rain that varies."""
    total = np.bincount(lab.ravel(), weights=rain.ravel(), minlength=n + 1)
    cells = np.bincount(ring.ravel(), minlength=n + 1).astype(float)
    total[0] = cells[0] = 0.0
    share = np.divide(total, cells, out=np.zeros_like(total), where=cells > 0)
    return np.where(lab > 0, 0.0, rain + share[ring])


def roof_factor(building):
    """What 1 mm of rain becomes on each cell once the roofs shed it.

    As in the authors' NetP_1_Buildings.py: a building is a group of cells
    joined by their sides. Its rain goes, in equal shares, to the open cells
    that touch it by a side (roof_groups). Returns the factor, the number of
    buildings and the share of the roof rain that finds no open cell.
    """
    lab, ring, n = roof_groups(building)
    area = np.bincount(lab.ravel(), minlength=n + 1).astype(float)
    cells = np.bincount(ring.ravel(), minlength=n + 1).astype(float)
    area[0] = cells[0] = 0.0
    share = np.divide(area, cells, out=np.zeros_like(area), where=cells > 0)
    factor = 1.0 + share[ring]
    factor[building] = 0.0
    lost = area[cells == 0].sum() / max(area.sum(), 1.0)
    return factor, n, lost


def main():
    argv, rain_dir, label = sys.argv[1:], None, None
    if "--rain" in argv:
        k = argv.index("--rain")
        if k + 1 >= len(argv):
            fail("--rain needs a directory")
        rain_dir = Path(argv[k + 1]).resolve()
        del argv[k:k + 2]
    if "--gauge-label" in argv:
        k = argv.index("--gauge-label")
        label = argv[k + 1] if k + 1 < len(argv) else ""
        if label not in ("start", "end"):
            fail("--gauge-label must be start or end")
        if rain_dir is not None:
            fail("--gauge-label is for the gauge rain, not for --rain")
        del argv[k:k + 2]
    if len(argv) not in (4, 5):
        sys.exit(__doc__)
    cell = argv[4] if len(argv) == 5 else "2"
    if cell not in ("1", "2"):
        fail("the cell size must be 1 or 2")
    cell = int(cell)
    data, case = Path(argv[0]).resolve(), Path(argv[1]).resolve()
    storm, sewer = argv[2], argv[3]
    if storm not in STORMS:
        fail(f"the storm must be one of {', '.join(STORMS)}")
    if sewer not in SEWERS:
        fail(f"the sewer must be one of {', '.join(SEWERS)}")
    gis, setup = data / "Data_NP_VB", data / "LISFLOOD_FP_Setup_Annis_et_al_2025"
    need = [gis / n for n in ("BKNYRD.csv", "BuildingsBasinRaster.tif", "LAI_StudyBasin.tif",
                              "LC_Basin_Infiltration.tif", "Bacino.shp", "Bacino.shx",
                              "Bacino.dbf")]
    need += [setup / n for n in ("dem_buildings_VB.dem", "manning_VB.n.asc", "NY_VB.bci")]
    for p in need:
        if not p.is_file():
            fail(f"{p} is missing (README.md, 'Data and acknowledgements')")
    if rain_dir is not None and rain_dir == case:
        fail("--rain is the case directory: its rain would be overwritten")
    (case / "rain").mkdir(parents=True, exist_ok=True)
    # Nothing of an earlier case stays beside a stop: without these the
    # directory cannot be run.
    for p in [case / "brooklyn.inputs", case / "case.txt", case / "rain" / "index.txt",
              *(case / "rain").glob("rain_[0-9]*.asc")]:
        p.unlink(missing_ok=True)

    # Terrain. The buildings of the basin are NODATA cells: walls in
    # LISFLOOD-FP, blocks of raised bed here. The bed under a block is that
    # of the nearest open cell, so that the block stands on its street.
    from scipy import ndimage
    head, dem = read_asc(setup / "dem_buildings_VB.dem")
    if head["cellsize"] != 1.0:
        fail("the terrain is not on cells of 1 m")
    rows, cols = dem.shape
    x0, y0 = head["xllcorner"], head["yllcorner"]
    block = dem == head["nodata_value"]
    if rows % cell or cols % cell:
        fail(f"{cols} x {rows} cells of 1 m do not make whole cells of {cell} m")

    def groups(a):
        """The 1 m cells of each cell of the run, on axes 1 and 3."""
        return a.reshape(rows // cell, cell, cols // cell, cell)

    # A cell of the run is a building when more than half of it is. Its bed
    # is the mean of its open 1 m cells.
    count = groups(~block).sum(axis=(1, 3))
    wall = 2 * count < cell * cell
    bed = groups(np.where(block, 0.0, dem)).sum(axis=(1, 3)) / np.maximum(count, 1)
    near = ndimage.distance_transform_edt(count == 0, return_distances=False, return_indices=True)
    bed = bed[tuple(near)]
    # The open cell nearest to each cell (itself, when open).
    to_open = ndimage.distance_transform_edt(wall, return_distances=False, return_indices=True)

    def open_mean(a):
        m = groups(np.where(block, 0.0, a)).sum(axis=(1, 3)) / np.maximum(count, 1)
        return np.where(count > 0, m, groups(a).mean(axis=(1, 3)))

    def shed(a):
        """The mean of a 1 m grid on the cells of the run, building cells emptied."""
        m = groups(a).mean(axis=(1, 3))
        out = np.zeros_like(m)
        np.add.at(out, (to_open[0].ravel(), to_open[1].ravel()), m.ravel())
        return out
    mhead, manning = read_asc(setup / "manning_VB.n.asc")
    if manning.shape != dem.shape or mhead["xllcorner"] != x0 or mhead["yllcorner"] != y0:
        fail("the Manning grid is not on the grid of the terrain")
    if manning.min() <= 0.0:
        fail("a Manning coefficient is not above 0")

    y1 = y0 + rows
    building = read_tif(gis / "BuildingsBasinRaster.tif", dem.shape, x0, y1) == 1
    lai = read_tif(gis / "LAI_StudyBasin.tif", dem.shape, x0, y1)
    cover = read_tif(gis / "LC_Basin_Infiltration.tif", dem.shape, x0, y1)
    if (block & ~building).any():
        fail("a NODATA cell of the terrain is not a building of BuildingsBasinRaster.tif")

    # The basin: the cells whose centre is inside the outline.
    import rasterio.features
    import rasterio.transform
    import shapefile
    outline = shapefile.Reader(str(gis / "Bacino")).shapes()
    if len(outline) != 1:
        fail(f"Bacino.shp holds {len(outline)} outlines, not 1")
    basin = ~rasterio.features.geometry_mask(
        [outline[0].__geo_interface__], dem.shape,
        rasterio.transform.from_origin(x0, y1, 1.0, 1.0))

    # Soil and canopy, inside the basin only: the paper takes its losses
    # from the rain, and no rain falls outside the basin.
    conductivity = np.where(basin & np.isin(cover, PERVIOUS), CONDUCTIVITY, 0.0)
    capacity = np.where(basin & (lai > 0), LEAF_STORAGE * np.where(lai > 0, lai, 0.0), 0.0)

    # Rain. One grid of rates for each depth of the record (or each grid of
    # --rain), zero outside the basin and on the roofs. `design` takes 44 mm/h
    # from every cell after the roofs have shed, as the authors' script does.
    factor, buildings, lost = roof_factor(building)
    if rain_dir is None:
        depth = read_rain(gis / "BKNYRD.csv", STORMS[storm], label or "start")
        steps = [(k * STEP, STEP, p) for k, p in enumerate(depth)]
        rain_end = len(depth) * STEP
        source = (f"rain_source gauge_BKNYRD\ngauge_rain_mm {depth.sum():.2f}\n"
                  f"gauge_label {label or 'start'}\n")
    else:
        facts, steps = read_gridded_rain(rain_dir, STORMS[storm], dem.shape, x0, y0)
        rain_end = steps[-1][0] + steps[-1][1]
        if rain_end < HOURS * 3600.0:
            print(f"the rain ends at {rain_end / 3600.0:.2f} h of {HOURS} h: dry after that")
        roofs = roof_groups(building)
    gross = 0.0              # --rain: the depth over the basin before the roofs shed
    zero = case / "rain" / "zero.asc"
    zero.write_text(f"ncols 1\nnrows 1\nxllcorner {x0!r}\nyllcorner {y0!r}\n"
                    f"dx {cols}\ndy {rows}\n0\n")
    # Open cells that buildings cut off from the rest: their rain cannot leave.
    lab, _ = ndimage.label(~wall, structure=ndimage.generate_binary_structure(2, 1))
    size = np.bincount(lab.ravel())
    size[0] = 0
    pocket = (lab > 0) & (lab != size.argmax())
    pockets = int((size > 0).sum()) - 1
    names, total, lines, in_pocket, outside = {}, 0.0, [], 0.0, 0.0
    off_basin = groups(basin).sum(axis=(1, 3)) == 0
    for t, length, p in steps:
        cut = DESIGN_RATE * length / 3600.0 if sewer == "design" else 0.0
        if rain_dir is None:
            fallen = p * factor
        else:
            rain_head, rate = read_asc(p, optional=True)
            check_rain_grid(p, rain_head, facts)
            if not np.isfinite(rate).all() or (rate < 0.0).any():
                fail(f"{p}: a rate below 0 or not finite")
            on_cells = on_terrain(rate, int(float(facts["rain_cell"])), dem.shape)
            gross += on_cells[basin].mean() * length / 3600.0
            fallen = shed_roofs(on_cells * (length / 3600.0), *roofs)
        grid = np.where(basin, np.clip(fallen - cut, 0.0, None), 0.0)
        mean = grid[basin].mean()
        total += mean
        if mean > 0.0:
            moved = shed(grid) * cell * cell / basin.sum()
            in_pocket += moved[pocket].sum()
            outside += moved[off_basin].sum()
        if mean == 0.0:
            name = zero.name
        else:
            name = names.get(p)
            if name is None:
                name = names[p] = f"rain_{len(names):03d}.asc"
                write_asc(case / "rain" / name, shed(grid) * 3600.0 / length, x0, y0, cell, "%.7g")
        lines.append(f"{t:g} {name}\n")
    lines.append(f"{rain_end:g} {zero.name}\n")
    if rain_dir is not None:
        source = (f"rain_source {facts.get('product', 'gridded').replace(' ', '_')}\n"
                  f"gridded_rain_mm {gross:.2f}\nrain_end {rain_end:g}\n")
    (case / "rain" / "index.txt").write_text(
        "# time (s)  grid of the rate (mm/h), held until the next time\n" + "".join(lines))

    write_asc(case / "bed.asc", bed, x0, y0, cell, "%.4f")
    write_asc(case / "buildings.asc", wall.astype(int), x0, y0, cell, "%d")
    write_asc(case / "basin.asc", (2 * groups(basin).sum(axis=(1, 3)) > cell * cell).astype(int),
              x0, y0, cell, "%d")
    write_asc(case / "manning.asc", open_mean(manning), x0, y0, cell, "%.6g")
    write_asc(case / "conductivity.asc", groups(conductivity).mean(axis=(1, 3)), x0, y0, cell, "%g")
    write_asc(case / "capacity.asc", groups(capacity).mean(axis=(1, 3)), x0, y0, cell, "%g")

    def place(x, y, what):
        """The point itself, or the centre of the nearest open cell."""
        i, j = int(np.floor((x - x0) / cell)), int(np.floor((y1 - y) / cell))
        if not (0 <= i < cols // cell and 0 <= j < rows // cell):
            fail(f"{what} at ({x}, {y}) is outside the grid")
        if not wall[j, i]:
            return x, y, j, i, False
        j, i = int(to_open[0][j, i]), int(to_open[1][j, i])
        return x0 + (i + 0.5) * cell, y1 - (j + 0.5) * cell, j, i, True

    # Inlets: the points of the LISFLOOD-FP boundary file.
    inlets = []
    for line in (setup / "NY_VB.bci").read_text().split("\n"):
        w = line.split()
        if w and w[0][0] == "P" and w[0][1:].isdigit():
            if w[3] != "QFIX" or w[4] != "999":
                fail(f"NY_VB.bci: the point {w[0]} is not an inlet (QFIX 999)")
            inlets.append((float(w[1]), float(w[2])))
    for x, y in inlets:
        i, j = int(np.floor(x - x0)), int(np.floor(y1 - y))
        if not (0 <= i < cols and 0 <= j < rows) or block[j, i]:
            fail(f"the inlet at ({x}, {y}) is outside the grid or on a building")
    placed = [place(x, y, "the inlet") for x, y in inlets]
    inlets = [(q[0], q[1]) for q in placed]
    inlets_moved = sum(q[4] for q in placed)
    in_cell = np.bincount([q[2] * (cols // cell) + q[3] for q in placed])
    if in_cell.max() * INLET_AREA > cell * cell:
        fail(f"{in_cell.max()} inlets of {INLET_AREA} m2 in one cell of {cell * cell} m2")
    (case / "inlets.txt").write_text(
        "# x (m)  y (m), UTM zone 18N; from NY_VB.bci of Annis, Badas and Mascaro (2026)\n"
        + "".join(f"{x!r} {y!r}\n" for x, y in inlets))

    # Gauges at the FloodNet sensors, in the cell that holds each.
    from pyproj import Transformer
    to_utm = Transformer.from_crs(4326, 26918, always_xy=True)
    gauges = []
    for name, ident, lon, lat in SENSORS:
        sx, sy = to_utm.transform(lon, lat)
        gx, gy, j, i, moved = place(sx, sy, f"the sensor {ident}")
        inside = bool(basin[int(np.floor(y1 - gy)), int(np.floor(gx - x0))])
        gauges.append((name, ident, gx, gy, bed[j, i], inside, moved))

    deck = (f"flume.prob_lo = {x0!r} {y0!r}\n"
            f"flume.prob_hi = {x0 + cols!r} {y0 + rows!r}\n"
            f"flume.n_cell = {cols // cell} {rows // cell}\n"
            f"flume.stop_time = {HOURS * 3600:g}\n"
            f"flume.bed.file = \"{case / 'bed.asc'}\"\n"
            f"flume.buildings.file = \"{case / 'buildings.asc'}\"\n"
            f"flume.buildings.height = {BUILDING_HEIGHT:g}\n"
            f"flume.friction.manning_file = \"{case / 'manning.asc'}\"\n"
            f"flume.rain.file = \"{case / 'rain' / 'index.txt'}\"\n"
            f"flume.infiltration.green_ampt.conductivity_file = \"{case / 'conductivity.asc'}\"\n"
            f"flume.infiltration.green_ampt.suction = {SUCTION:.2f}\n"
            f"flume.infiltration.green_ampt.deficit = {DEFICIT:g}\n"
            f"flume.interception.capacity_file = \"{case / 'capacity.asc'}\"\n"
            f"flume.gauges.names = {' '.join(g[0] for g in gauges)}\n"
            + "".join(f"flume.gauges.{g[0]}.location = {g[2]:.2f} {g[3]:.2f}\n" for g in gauges))
    if sewer == "inlets":
        deck += ("flume.drains.names = street\n"
                 "flume.drains.street.type = approach_flow\n"
                 f"flume.drains.street.file = \"{case / 'inlets.txt'}\"\n"
                 f"flume.drains.street.area = {INLET_AREA:g}\n"
                 f"flume.drains.street.coefficient = {INLET_COEFFICIENT:g}\n"
                 f"flume.drains.street.froude_exponent = {INLET_EXPONENT:g}\n")
    (case / "brooklyn.inputs").write_text(deck)

    area = int(basin.sum())
    (case / "case.txt").write_text(
        f"storm {storm}\nsewer {sewer}\nstart_edt {STORMS[storm]:%Y-%m-%dT%H:%M:%S}\n"
        f"x0 {x0!r}\ny0 {y0!r}\ncell_m {cell}\ncols {cols // cell}\nrows {rows // cell}\n"
        f"basin_area_m2 {area}\nbasin_open_area_m2 {int((basin & ~block).sum())}\n"
        f"building_area_m2 {int(block.sum())}\n"
        f"building_area_on_grid_m2 {int(wall.sum()) * cell * cell}\n"
        f"buildings_in_raster {buildings}\n"
        f"roof_rain_without_open_cell {lost:.6f}\n"
        f"pervious_cells {int((conductivity > 0).sum())}\n"
        f"canopy_cells {int((capacity > 0).sum())}\n"
        f"canopy_store_mm {capacity[basin].mean():.4f}\n"
        f"{source}basin_rain_mm {total:.2f}\n"
        f"cut_off_groups {pockets}\ncut_off_area_m2 {int(pocket.sum()) * cell * cell}\n"
        f"rain_in_cut_off_mm {in_pocket:.3f}\nrain_outside_basin_mm {outside:.3f}\n"
        f"stop_time {HOURS * 3600:g}\n"
        f"rain_grids {len(names)}\ninlets {len(inlets)}\ninlets_moved {inlets_moved}\n"
        f"most_inlets_in_a_cell {int(in_cell.max())}\n"
        + "".join(f"gauge {g[0]} {g[1]} {g[2]:.2f} {g[3]:.2f} bed {g[4]:.3f} "
                  f"in_basin {int(g[5])} moved {int(g[6])}\n" for g in gauges))
    print((case / "case.txt").read_text(), end="")


if __name__ == "__main__":
    main()
