#!/usr/bin/env python3
"""Write a synthetic NWM land file, run tools/prepare_moisture.py on it, check the grid.

    run_moisture_prep.py TOOLS OUT uniform|half_wet

The NWM file (OUT/land.nc) is written here with netCDF4 alone, not with
tools/flume_prep, in the layout of the real files: the Lambert conformal
grid of 1 km on a sphere of 6370 km (crs:GeoTransform -2303999.17655 1000
0 1919999.66329 0 -1000), x and y float32 values stored as float64, SOIL_M
int32 packed by 0.01 in (time, y, soil_layers_stag, x). It covers 4 x 3 NWM
cells around column 1615 and row 1954 from the south (near Boulder,
Colorado).

The run's grid is 8 x 8 cells of 10 m in that same Lambert system, with
--crs given as its PROJ string, so its cells lie on NWM cells exactly:
(x0, y0) = (-688039, 34400): the edge between NWM columns 1615 and 1616
is 39.82 m east of x0, between the centres of grid columns 3 and 4 (35 and
45 m), so the west 4 columns are in column 1615 and the east 4 in column
1616; the grid lies 400 to 480 m north of the south edge of row 1954.

uniform: SOIL_M 0.15 in the top layer of every NWM cell, porosity 0.45:
the deficit is 0.300000 in every cell (the value of
Tests/Infiltration/inputs_rain_green_ampt).
half_wet: top layer 0.40 in column 1615 and 0.15 in column 1616 (the
layers below are 0.05 and must not be read at --depth 0.1), porosity
0.453 (sandy loam, Rossman and Huber 2016, Table 4-7): deficit 0.053000
in the west half and 0.303000 in the east half. Also writes OUT/bed.asc,
0 m in the west half and 1 m in the east half, for the FLUME run.

The deficit expected in every cell is written out here by hand; the grid
the tool writes must hold it to the last digit written.
"""
import subprocess
import sys
from pathlib import Path

import numpy as np

GX0, GCELL, GY1, NWM_NY = -2303999.17655, 1000.0, 1919999.66329, 3840
LCC = ("+proj=lcc +lat_1=30 +lat_2=60 +lat_0=40 +lon_0=-97 +x_0=0 +y_0=0 "
       "+a=6370000 +b=6370000 +units=m +no_defs")
WKT = ('PROJCS["Lambert_Conformal_Conic",GEOGCS["GCS_Sphere",DATUM["D_Sphere",'
       'SPHEROID["Sphere",6370000.0,0.0]],PRIMEM["Greenwich",0.0],'
       'UNIT["Degree",0.0174532925199433]],PROJECTION["Lambert_Conformal_Conic_2SP"],'
       'PARAMETER["false_easting",0.0],PARAMETER["false_northing",0.0],'
       'PARAMETER["central_meridian",-97.0],PARAMETER["standard_parallel_1",30.0],'
       'PARAMETER["standard_parallel_2",60.0],PARAMETER["latitude_of_origin",40.0],'
       'UNIT["Meter",1.0]]')
I0, J0, NI, NJ = 1614, 1953, 4, 3          # window: columns and rows from the south
EDGE_X = GX0 + 1616 * GCELL                # between NWM columns 1615 and 1616
ROW_S = GY1 - (NWM_NY - 1954) * GCELL      # south edge of NWM row 1954
X0, Y0, NX, CELL = -688039.0, 34400.0, 8, 10.0
assert X0 + 35.0 < EDGE_X < X0 + 45.0 and ROW_S < Y0 and Y0 + 80.0 < ROW_S + GCELL
FILL = -999900


def land_file(path, top):
    """top[column] = packed SOIL_M of the top layer; the others 5 (0.05)."""
    import netCDF4
    with netCDF4.Dataset(path, "w") as ds:
        ds.NWM_version_number = "v3.1"
        ds.createDimension("time", None)
        ds.createDimension("x", NI)
        ds.createDimension("y", NJ)
        ds.createDimension("soil_layers_stag", 4)
        t = ds.createVariable("time", "i4", ("time",))
        t.units = "minutes since 1970-01-01 00:00:00 UTC"
        t[:] = [22913280]                     # 2013-07-26T00:00Z
        x = ds.createVariable("x", "f8", ("x",))
        x.setncatts({"standard_name": "projection_x_coordinate", "units": "m"})
        x[:] = np.float32(GX0 + (I0 + np.arange(NI) + 0.5) * GCELL).astype(np.float64)
        y = ds.createVariable("y", "f8", ("y",))
        y.setncatts({"standard_name": "projection_y_coordinate", "units": "m"})
        y[:] = np.float32(GY1 - (NWM_NY - 1 - (J0 + np.arange(NJ)) + 0.5) * GCELL
                          ).astype(np.float64)
        c = ds.createVariable("crs", "S1")
        c.setncatts({"grid_mapping_name": "lambert_conformal_conic",
                     "standard_parallel": [30.0, 60.0],
                     "longitude_of_central_meridian": -97.0,
                     "latitude_of_projection_origin": 40.0, "false_easting": 0.0,
                     "false_northing": 0.0, "earth_radius": 6370000.0, "spatial_ref": WKT})
        v = ds.createVariable("SOIL_M", "i4", ("time", "y", "soil_layers_stag", "x"),
                              fill_value=FILL)
        v.setncatts({"units": "m3 m-3", "grid_mapping": "crs", "missing_value": FILL,
                     "scale_factor": np.float32(0.01), "add_offset": np.float32(0.0),
                     "valid_range": np.int32([0, 100])})
        v.set_auto_maskandscale(False)
        a = np.full((1, NJ, 4, NI), 5, np.int32)
        for i, val in enumerate(top):
            a[0, :, 0, i] = val
        v[:] = a


def main():
    tools, out, mode = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    out.mkdir(parents=True, exist_ok=True)
    if mode == "uniform":
        top, porosity = [15, 15, 15, 15], 0.45
        want = np.full((NX, NX), "0.300000")
    else:
        top, porosity = [40, 40, 15, 15], 0.453        # columns 1614 to 1617
        want = np.full((NX, NX), "0.053000")
        want[:, 4:] = "0.303000"
        bed = np.zeros((NX, NX))
        bed[:, 4:] = 1.0
        with open(out / "bed.asc", "w") as f:
            f.write(f"ncols {NX}\nnrows {NX}\nxllcorner {X0!r}\nyllcorner {Y0!r}\n"
                    f"cellsize {CELL!r}\n")
            np.savetxt(f, bed, fmt="%.1f")
    land_file(out / "land.nc", top)
    cmd = [sys.executable, str(tools / "prepare_moisture.py"), "--crs", LCC,
           "--lower", repr(X0), repr(Y0), "--cells", str(NX), str(NX), "--cell", repr(CELL),
           "--out", str(out / "out"), "--moisture", str(out / "land.nc"),
           "--porosity", repr(porosity), "--depth", "0.1"]
    print(" ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)
    lines = (out / "out" / "deficit.asc").read_text().split("\n")
    head = {ln.split()[0]: ln.split()[1] for ln in lines[:5]}
    ok_head = (head["ncols"], head["nrows"], float(head["xllcorner"]),
               float(head["yllcorner"]), float(head["cellsize"])) == (str(NX), str(NX), X0, Y0,
                                                                      CELL)
    got = np.array([ln.split() for ln in lines[5:] if ln.strip()])
    bad = int((got != want).sum())
    report = (out / "out" / "moisture.txt").read_text()
    need = ["moisture_valid_time 2013-07-26T00:00Z\n", "nwm_cells 2\n", "layer 1 moisture_min",
            "cells_wetter_than_porosity 0\n"]
    missing = [n for n in need if n not in report] + (
        ["layer 2 is not read at --depth 0.1"] if "layer 2 " in report else [])
    print(f"{bad} cells differ from the deficit written by hand; header "
          f"{'as the grid' if ok_head else head}")
    if bad or missing or not ok_head:
        print("FAIL" + (f": moisture.txt: {missing}" if missing else ""))
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
