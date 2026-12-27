#!/usr/bin/env python3
"""Write the rasters of a FLUME run from public US data or the user's own files.

usage: prepare_rasters.py --crs EPSG:26918 --lower X0 Y0 --cells NX NY --cell DX
                          --out DIR [--data DIR [--download]]
                          [--bed 3dep|FILE [--dem-cell M] [--bed-z-scale S] [--bed-var V]]
                          [--stream-area KM2 [--breach-streams] [--stream-manning N]
                                             [--stream-slopes]]
                          [--buildings FILE [--height-field F] [--height-scale S]
                                            [--min-height M] [--gap-cells N]
                                            [--gap-close-at-edge]]
                          [--landcover nlcd|FILE [--nlcd-year Y] [--manning-table CSV]
                                                 [--landcover-var V]
                                                 [--canopy-table CSV]]
                          [--soil ssurgo|FILE [--soil-field F] [--soil-missing-key K]
                                              [--conductivity-table CSV]]

Every raster is written on the grid of the run: NX x NY cells of DX m from
the lower left corner (X0, Y0) in --crs, a projected system in metres. The
out directory receives the ESRI ASCII grids, rasters.inputs (the FLUME keys
that name them) and rasters.txt (the sources, the counts and the date), all
written as .part files and renamed at the end: a run that stops changes no
file of --out.

--download fetches the public data into the data directory first:
dem_3dep.tif (USGS 3DEP), nlcd_<year>.tif (MRLC NLCD) and ssurgo.geojson
(NRCS SSURGO through Soil Data Access), each with a record of the grid and
the request. Without it those files must be there, downloaded for the same
grid and request.
Footprints are always a local file (GeoJSON, shapefile, GeoPackage).

A bed or land-cover FILE is any raster GDAL reads (GeoTIFF and others), or
a CF NetCDF file, read with the netCDF4 library rather than GDAL; --bed-var
and --landcover-var name its variable when it holds more than one.

--stream-area marks as stream cells those that at least KM2 of the grid
drains through (four-neighbour drainage of the bed after a priority flood
from the edges of the grid) and writes them to streams.asc. With
--breach-streams no stream cell of bed.asc is left higher than the stream
cell upstream of it; with --stream-manning the stream cells of manning.asc
take N in place of the value of their land cover. With --stream-slopes
stream_slopes.asc gives every stream cell a number, as -n, and the cells that
drain to it the same number, as n, for flume.soil_water.stream_file: the lower
soil store of a cell then drains to that stream cell. Building cells of
--buildings are not stream cells there. Without --stream-area the files are as
before.

--canopy-table writes canopy.asc, the storage capacity of the canopy (mm) of
each cell by its land-cover class, 0 in the building cells of --buildings.

No Manning, canopy or conductivity table is built in: give your own CSV
(class,manning; class,capacity or texture,conductivity). See tools/README.md.
"""
import argparse
import datetime as dt
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flume_prep import fetch  # noqa: E402
from flume_prep.grid import Grid, PrepError, write_asc  # noqa: E402

SSURGO_FIELD = "key"


def parse(argv):
    p = argparse.ArgumentParser(prog="prepare_rasters.py", description=__doc__.split("\n")[0])
    p.add_argument("--crs", required=True)
    p.add_argument("--lower", nargs=2, type=float, required=True, metavar=("X0", "Y0"))
    p.add_argument("--cells", nargs=2, type=int, required=True, metavar=("NX", "NY"))
    p.add_argument("--cell", type=float, required=True, metavar="DX")
    p.add_argument("--data", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--download", action="store_true")
    p.add_argument("--bed")
    p.add_argument("--dem-cell", type=float)
    p.add_argument("--bed-z-scale", type=float)
    p.add_argument("--bed-var")
    p.add_argument("--stream-area", type=float, metavar="KM2")
    p.add_argument("--breach-streams", action="store_true", default=None)
    p.add_argument("--stream-manning", type=float, metavar="N")
    p.add_argument("--stream-slopes", action="store_true", default=None)
    p.add_argument("--buildings", type=Path)
    p.add_argument("--height-field")
    p.add_argument("--height-scale", type=float)
    p.add_argument("--min-height", type=float)
    p.add_argument("--gap-cells", type=int)
    p.add_argument("--gap-close-at-edge", action="store_true", default=None)
    p.add_argument("--landcover")
    p.add_argument("--nlcd-year", type=int)
    p.add_argument("--manning-table", type=Path)
    p.add_argument("--landcover-var")
    p.add_argument("--canopy-table", type=Path)
    p.add_argument("--soil")
    p.add_argument("--soil-field")
    p.add_argument("--soil-missing-key")
    p.add_argument("--conductivity-table", type=Path)
    return p.parse_args(argv)


def check(a):
    """Options that only mean something with another one."""
    needs = (("dem_cell", "bed", "3dep"), ("bed_z_scale", "bed", None),
             ("bed_var", "bed", None), ("landcover_var", "landcover", None),
             ("stream_area", "bed", None), ("breach_streams", "stream_area", None),
             ("stream_manning", "stream_area", None), ("stream_slopes", "stream_area", None),
             ("stream_manning", "manning_table", None),
             ("height_field", "buildings", None), ("gap_close_at_edge", "gap_cells", None),
             ("height_scale", "height_field", None), ("min_height", "height_field", None),
             ("gap_cells", "buildings", None), ("nlcd_year", "landcover", "nlcd"),
             ("manning_table", "landcover", None), ("canopy_table", "landcover", None),
             ("soil_field", "soil", None),
             ("soil_missing_key", "soil", None), ("conductivity_table", "soil", None))
    for opt, base, value in needs:
        if getattr(a, opt) is None:
            continue
        have = getattr(a, base)
        if have is None or (value is not None and have != value):
            want = f"--{base.replace('_', '-')}" + (f" {value}" if value else "")
            raise PrepError(f"--{opt.replace('_', '-')} needs {want}")
    if a.soil is not None and a.soil != "ssurgo" and a.soil_field is None:
        raise PrepError("--soil FILE needs --soil-field, the field that holds the key")
    if a.soil == "ssurgo" and a.soil_field is not None:
        raise PrepError(f"--soil-field: --soil ssurgo uses the field '{SSURGO_FIELD}'")
    if a.soil_missing_key is not None and not a.soil_missing_key.strip():
        raise PrepError("--soil-missing-key must not be empty")
    if a.stream_area is not None:
        from flume_prep import streams
        streams.check_area(a.stream_area, a.cell)
    if a.stream_manning is not None:
        from flume_prep import streams
        streams.check_manning(a.stream_manning)
    if not any((a.bed, a.buildings, a.landcover, a.soil)):
        raise PrepError("nothing to write: give --bed, --buildings, --landcover or --soil")
    if a.bed == "3dep" and a.bed_z_scale is not None:
        raise PrepError("--bed-z-scale: --bed 3dep is in metres")
    if a.bed == "3dep" and a.bed_var is not None:
        raise PrepError("--bed-var is for a NetCDF FILE, not --bed 3dep")
    if a.landcover == "nlcd" and a.landcover_var is not None:
        raise PrepError("--landcover-var is for a NetCDF FILE, not --landcover nlcd")
    for opt, v in (("--bed-var", a.bed_var), ("--landcover-var", a.landcover_var)):
        if v is not None and not v.strip():
            raise PrepError(f"{opt} must not be empty")
    if a.nlcd_year is not None and a.nlcd_year not in fetch.NLCD_YEARS:
        raise PrepError(f"--nlcd-year {a.nlcd_year}: must be one of "
                        f"{', '.join(map(str, fetch.NLCD_YEARS))}")
    public = [o for o, v in (("--bed", a.bed), ("--landcover", a.landcover), ("--soil", a.soil))
              if v in ("3dep", "nlcd", "ssurgo")]
    if public and a.data is None:
        raise PrepError(f"{public[0]} from a public service needs --data, where it is kept")
    if a.download and not public:
        raise PrepError("--download needs --bed 3dep, --landcover nlcd or --soil ssurgo")
    if a.data is not None and not public:
        raise PrepError("--data is only for --bed 3dep, --landcover nlcd or --soil ssurgo")


def local(path, what):
    p = Path(path)
    if not p.is_file():
        raise PrepError(f"{what} {p}: no such file")
    return p.resolve()


def summary(a, what):
    a = np.asarray(a, dtype=float)
    return f"{what}_min {a.min():.6g}\n{what}_max {a.max():.6g}\n{what}_mean {a.mean():.6g}\n"


def run(a, log=print):
    check(a)
    grid = Grid(a.crs, a.lower[0], a.lower[1], a.cells[0], a.cells[1], a.cell)
    out = a.out.resolve()
    data = None
    if a.data is not None:
        data = a.data.resolve()
        data.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    # Every file is written as <name>.part and the set renamed at the end, so
    # that a run that stops leaves --out as it was: no new grid beside the
    # rasters.inputs and rasters.txt of an earlier run.
    parts = {}

    def put(name):
        parts[name] = out / (name + ".part")
        return parts[name]

    try:
        _write(a, grid, out, data, put, log)
        # rasters.txt last: it is the record that the set is complete
        (out / "rasters.txt").unlink(missing_ok=True)
        if a.bed is not None and a.stream_area is None:
            # the streams of an earlier run are not those of this bed.asc
            (out / "streams.asc").unlink(missing_ok=True)
        if a.bed is not None and a.stream_slopes is None:
            (out / "stream_slopes.asc").unlink(missing_ok=True)
        for name in sorted(parts, key=lambda n: n == "rasters.txt"):
            parts[name].replace(out / name)
    except BaseException:
        for part in parts.values():
            part.unlink(missing_ok=True)
        raise
    return out


def _write(a, grid, out, data, put, log):
    """The grids, rasters.inputs and rasters.txt of run(), each written to put(name)."""
    deck = [f"# Written by tools/prepare_rasters.py on {dt.date.today().isoformat()}\n",
            grid.deck()]
    report = [f"date {dt.date.today().isoformat()}\ncrs {grid.crs}\nx0 {grid.x0!r}\n"
              f"y0 {grid.y0!r}\nnx {grid.nx}\nny {grid.ny}\ncell {grid.cell!r}\n"]

    if a.bed is not None:
        from flume_prep import terrain
        if a.bed == "3dep":
            dem_cell = 1.0 if a.dem_cell is None else a.dem_cell
            terrain.check_dem_cell(dem_cell)
            src = data / "dem_3dep.tif"
            if a.download:
                fetch.dem_3dep(grid, dem_cell, src, log)
            else:
                fetch.check_record(local(src, "--bed"), grid, "--bed", source="3dep",
                                   dem_cell=dem_cell)
            report.append(f"bed_source USGS 3DEP {fetch.DEM_URL}\ndem_cell {dem_cell:g}\n"
                          f"bed_vertical_datum NAVD88 (3DEP, conterminous US)\n")
        else:
            src = Path(a.bed)
            report.append(f"bed_source {src.resolve()}\n"
                          f"bed_vertical_datum that of the file\n")
        bed, how = terrain.bed_from_raster(grid, local(src, "--bed"), a.bed_z_scale,
                                           a.bed_var)
        if a.bed_z_scale is not None:
            report.append(f"bed_z_scale {a.bed_z_scale!r}\n")
        if a.stream_area is not None:
            from flume_prep import streams
            # the streams of the bed as bed.asc holds it (4 decimals)
            held = np.char.mod("%.4f", bed).astype(float)
            stream, (filled, order, rec) = streams.stream_cells(held, grid.cell, a.stream_area)
            write_asc(put("streams.asc"), stream.astype(int), grid, "%d")
            report.append(f"stream_area_km2 {a.stream_area!r}\nstream_cells {int(stream.sum())}\n"
                          f"stream_drainage four neighbours, priority flood from the grid edge\n")
            if a.breach_streams:
                before = streams.depression_volume(held, grid.cell, filled)
                on = streams.depression_volume(held, grid.cell, filled, stream)
                breached = streams.breach(held, stream, order, rec)
                cut = held - breached
                bed = np.where(cut > 0, breached, bed)       # other cells as they were
                after = streams.depression_volume(breached, grid.cell)
                report.append(
                    f"breach_cells_lowered {int((cut > 0).sum())}\n"
                    f"breach_deepest_cut_m {cut.max():.4f}\n"
                    f"breach_volume_cut_m3 {cut.sum() * grid.cell ** 2:.6g}\n"
                    f"depression_volume_before_m3 {before:.6g}\n"
                    f"depression_volume_on_streams_before_m3 {on:.6g}\n"
                    f"depression_volume_after_m3 {after:.6g}\n")
        write_asc(put("bed.asc"), bed, grid, "%.4f")
        deck.append(f"flume.bed.file = \"{out / 'bed.asc'}\"\n")
        report.append(f"bed_method {how}\n" + summary(bed, "bed"))

    if a.buildings is not None:
        from flume_prep import buildings
        src = local(a.buildings, "--buildings")
        geoms, h, no_height = buildings.read_footprints(
            src, grid, a.height_field, 1.0 if a.height_scale is None else a.height_scale,
            0.0 if a.min_height is None else a.min_height)
        height, hit = buildings.rasterize(grid, geoms, h)
        height, closed = buildings.fill_gaps(height, 0 if a.gap_cells is None else a.gap_cells,
                                             bool(a.gap_close_at_edge))
        mask = a.height_field is None
        low = int(((height > 0.0) & (height < 0.005)).sum())
        if low:
            raise PrepError(f"--height-field {a.height_field}: {low} building cells are lower "
                            f"than 0.005 m and would be written as 0.00; give --min-height")
        write_asc(put("buildings.asc"), height, grid, "%d" if mask else "%.2f")
        deck.append(f"flume.buildings.file = \"{out / 'buildings.asc'}\"\n")
        if mask:
            # FLUME stops on this value until it is set: a mask read as heights is 1 m
            deck.append("# a mask: set the height of every building (m)\n"
                        "flume.buildings.height = SET_BUILDING_HEIGHT\n")
        report.append(f"buildings_source {src}\nbuildings_mode {'mask' if mask else 'height'}\n"
                      f"footprints_over_grid {len(geoms)}\nfootprints_holding_a_centre {hit}\n"
                      f"footprints_without_height {no_height}\n"
                      f"gaps_at_domain_edge {'closed' if a.gap_close_at_edge else 'left open'}\n"
                      f"building_cells {int((height > 0).sum())}\n"
                      f"building_fraction {(height > 0).mean():.4f}\ngap_cells_closed {closed}\n")
        if not mask and (height > 0).any():
            report.append(summary(height[height > 0], "building_height"))

    if a.stream_slopes:
        # A building takes no water: its slope drains to the next stream cell below.
        number = streams.slopes(stream if a.buildings is None else stream & ~(height > 0.0),
                                order, rec)
        streams.check_slopes(number, "the grid that is no building cell")
        write_asc(put("stream_slopes.asc"), number, grid, "%d")
        deck.append("# with flume.soil_water.type = column or lateral:\n"
                    f"# flume.soil_water.stream_file = \"{out / 'stream_slopes.asc'}\"\n")
        report.append(f"slopes {int((number < 0).sum())}\n"
                      f"slope_cells_of_none {int((number == 0).sum())}\n")

    if a.landcover is not None:
        from flume_prep import landcover
        if a.landcover == "nlcd":
            year = 2021 if a.nlcd_year is None else a.nlcd_year
            src = data / f"nlcd_{year}.tif"
            if a.download:
                fetch.nlcd(grid, year, src, log)
            else:
                fetch.check_record(local(src, "--landcover"), grid, "--landcover",
                                   source="nlcd", year=year)
            report.append(f"landcover_source MRLC NLCD {year} {fetch.NLCD_URL}\n")
        else:
            src = Path(a.landcover)
            report.append(f"landcover_source {src.resolve()}\n")
        classes, how = landcover.classes_on_grid(grid, local(src, "--landcover"),
                                                 a.landcover_var)
        write_asc(put("landcover.asc"), classes, grid, "%d")
        u, c = np.unique(classes, return_counts=True)
        report.append(f"landcover_method {how}\n"
                      + "".join(f"landcover_class {k} cells {n}\n" for k, n in zip(u, c)))
        if a.manning_table is not None:
            table = local(a.manning_table, "--manning-table")
            n = landcover.manning_from_table(classes, table)
            if a.stream_manning is not None:
                n = np.where(stream, a.stream_manning, n)
                report.append(f"stream_manning {a.stream_manning!r}\n")
            write_asc(put("manning.asc"), n, grid, "%.6g")
            deck.append(f"flume.friction.manning_file = \"{out / 'manning.asc'}\"\n")
            report.append(f"manning_table {table}\n" + summary(n, "manning"))

        if a.canopy_table is not None:
            table = local(a.canopy_table, "--canopy-table")
            c = landcover.canopy_from_table(classes, table)
            report.append(f"canopy_table {table}\n")
            if a.buildings is not None:
                roof = height > 0.0
                report.append(f"canopy_building_cells_set_to_0 {int((c[roof] > 0.0).sum())}\n")
                c = np.where(roof, 0.0, c)
            write_asc(put("canopy.asc"), c, grid, "%.6g")
            deck.append(f"flume.interception.capacity_file = \"{out / 'canopy.asc'}\"\n"
                        "# the canopy needs rain: set flume.rain.type\n")
            report.append(summary(c, "canopy_capacity_mm"))

    if a.soil is not None:
        from flume_prep import soil
        if a.soil == "ssurgo":
            src, field = data / "ssurgo.geojson", SSURGO_FIELD
            if a.download:
                fetch.ssurgo(grid, src, log)
            else:
                fetch.check_record(local(src, "--soil"), grid, "--soil", source="ssurgo")
            report.append(f"soil_source NRCS SSURGO {fetch.SDA_URL}\n")
        else:
            src, field = Path(a.soil), a.soil_field
            report.append(f"soil_source {src.resolve()}\n")
        ids, names, empty = soil.keys_on_grid(grid, local(src, "--soil"), field,
                                              a.soil_missing_key)
        write_asc(put("soil.asc"), ids, grid, "%d")
        put("soil_keys.txt").write_text(
            "# value in soil.asc, then the soil key\n"
            + "".join(f"{n} {k}\n" for n, k in enumerate(names)))
        count = np.bincount(ids.ravel(), minlength=len(names))
        report.append(f"soil_field {field}\nsoil_cells_in_no_polygon {empty}\n"
                      + "".join(f"soil_key '{k}' cells {int(c)}\n"
                                for k, c in zip(names, count)))
        if a.conductivity_table is not None:
            table = local(a.conductivity_table, "--conductivity-table")
            k = soil.conductivity_from_table(ids, names, table)
            write_asc(put("conductivity.asc"), k, grid, "%.6g")
            deck.append("flume.infiltration.type = green_ampt\n"
                        f"flume.infiltration.green_ampt.conductivity_file = "
                        f"\"{out / 'conductivity.asc'}\"\n"
                        "# set flume.infiltration.green_ampt.suction (mm) and .deficit\n")
            report.append(f"conductivity_table {table}\n" + summary(k, "conductivity"))

    put("rasters.inputs").write_text("".join(deck))
    put("rasters.txt").write_text("".join(report))


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    try:
        out = run(a)
    except PrepError as e:
        sys.exit(f"prepare_rasters.py: {e}")
    print((out / "rasters.txt").read_text(), end="")


if __name__ == "__main__":
    main()
