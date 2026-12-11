#!/usr/bin/env python3
"""Write synthetic HRRR rain messages, run tools/prepare_rain.py --hrrr on them, check.

    run_hrrr_prep.py TOOLS OUT hourly|quarter|members

The messages are written here with rasterio (GDAL) alone, not with
tools/flume_prep, in the layout of the real files of the NOAA bucket: one
GRIB2 message of template 4.8 (APCP, an accumulation over one interval,
the reference time the cycle) on HRRR's Lambert conformal grid on a sphere
of 6371229 m, 3 km cells, a window of 7 x 6 cells of the CONUS grid from
column 268 and row 615 (from the north) around the run's grid, which is
24 x 16 cells of 2 m in UTM zone 11N from (395000, 3783000) (Altadena,
California). The cycle is 2025-02-13T12:00Z and the run starts at 13:00Z.

hourly:  the depth of 13:00 to 14:00 (lead 2 h) is 36 mm in every HRRR
         cell: every rain cell must hold 36 mm/h.
quarter: 15-minute rain, 9 mm from 13:00 to 13:15 and 18 mm from 13:15 to
         13:30: 36 then 72 mm/h, written by hand to OUT/hyetograph.txt
         (0 36, 900 72, 1800 0) for Tests/Rain/check_rain.py.
members: the cycles 12, 11 and 10Z, each 2, 4 and 6 mm over 13:00 to
         14:00 in every cell: one folder per member and members.csv, the
         table of tools/run_scenarios.py, compared with the text written
         here by hand.

Every value the tool writes must be the one written here by hand, to the
last digit written.
"""
import datetime as dt
import subprocess
import sys
from pathlib import Path

import numpy as np

LCC = ("+proj=lcc +lat_0=38.5 +lon_0=-97.5 +lat_1=38.5 +lat_2=38.5 +x_0=0 +y_0=0 "
       "+R=6371229 +units=m +no_defs")
GX0, GY1 = -2699020.142, 1588193.847
C0, R0, NC, NR = 268, 615, 7, 6
CYCLE = dt.datetime(2025, 2, 13, 12, tzinfo=dt.timezone.utc)
X0, Y0, NX, NY, CELL = 395000.0, 3783000.0, 24, 16, 2.0


def message(path, depth, cycle, m0, m1):
    """One APCP message: `depth` mm in every cell over minutes m0 to m1 of `cycle`."""
    import rasterio.shutil
    from affine import Affine
    from rasterio.io import MemoryFile
    unit = 60 if m0 % 60 == 0 and m1 % 60 == 0 else 1
    code = 1 if unit == 60 else 0
    t1 = cycle + dt.timedelta(minutes=m1)
    vals = (f"1 8 2 0 83 0 0 {code} {m0 // unit} 1 0 0 255 0 0 {t1.year} {t1.month} "
            f"{t1.day} {t1.hour} {t1.minute} 0 1 0 1 2 {code} {(m1 - m0) // unit} 255 0")
    tr = Affine(3000.0, 0.0, GX0 + 3000.0 * C0, 0.0, -3000.0, GY1 - 3000.0 * R0)
    path.parent.mkdir(parents=True, exist_ok=True)
    with MemoryFile() as m:
        with m.open(driver="GTiff", width=NC, height=NR, count=1, dtype="float32",
                    crs=LCC, transform=tr) as d:
            d.write(np.full((NR, NC), depth, np.float32), 1)
        with m.open() as d:
            rasterio.shutil.copy(
                d, path, driver="GRIB", DISCIPLINE="0",
                IDS=f"CENTER=7 SUBCENTER=0 MASTER_TABLE=2 LOCAL_TABLE=1 SIGNF_REF_TIME=1 "
                    f"REF_TIME={cycle:%Y-%m-%dT%H:%M:%S}Z PROD_STATUS=0 TYPE=1",
                PDS_PDTN="8", PDS_TEMPLATE_ASSEMBLED_VALUES=vals,
                DATA_ENCODING="SIMPLE_PACKING", NBITS="24", DECIMAL_SCALE_FACTOR="3")
    for extra in path.parent.glob(path.name + ".aux.xml"):
        extra.unlink()


def name(cycle, step, m1):
    return f"hrrr.{cycle:%Y%m%d}.t{cycle:%H}z.apcp{step:02d}m.m{m1:04d}.grib2"


def grid_values(path):
    lines = path.read_text().split("\n")
    head = {ln.split()[0]: ln.split()[1] for ln in lines[:5]}
    ok = (head["ncols"], head["nrows"], float(head["xllcorner"]), float(head["yllcorner"]),
          float(head["cellsize"])) == (str(NX), str(NY), X0, Y0, CELL)
    return ok, np.array([ln.split() for ln in lines[5:] if ln.strip() and not
                         ln.startswith("NODATA")])


def check_rain_dir(out, want, errors):
    """want: [(time s, value text)] of rain/index.txt and the value of every cell."""
    rows = [ln.split() for ln in (out / "rain" / "index.txt").read_text().splitlines()
            if ln and not ln.startswith("#")]
    if [float(r[0]) for r in rows] != [t for t, _ in want]:
        errors.append(f"{out}: times {[r[0] for r in rows]}, not {[t for t, _ in want]}")
        return
    for r, (t, v) in zip(rows, want):
        ok, got = grid_values(out / "rain" / r[1])
        bad = int((got != v).sum()) if got.shape == (NY, NX) else NX * NY
        print(f"{out.name}/rain/{r[1]} at {t:g} s: {bad} cells differ from {v}")
        if bad or not ok:
            errors.append(f"{r[1]}: {bad} cells differ from {v}" + ("" if ok else ", header"))


def main():
    tools, out, mode = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    out.mkdir(parents=True, exist_ok=True)
    data = out / "data" / "hrrr"
    common = [sys.executable, str(tools / "prepare_rain.py"), "--crs", "EPSG:26911",
              "--lower", repr(X0), repr(Y0), "--cells", str(NX), str(NY), "--cell", repr(CELL),
              "--start", "2025-02-13T13:00Z", "--data", str(out / "data"),
              "--out", str(out / "out")]
    errors = []
    if mode == "hourly":
        message(data / name(CYCLE, 60, 120), 36.0, CYCLE, 60, 120)
        cmd = common + ["--end", "2025-02-13T14:00Z", "--hrrr", "2025-02-13T12:00Z"]
    elif mode == "quarter":
        message(data / name(CYCLE, 15, 75), 9.0, CYCLE, 60, 75)
        message(data / name(CYCLE, 15, 90), 18.0, CYCLE, 75, 90)
        cmd = common + ["--end", "2025-02-13T13:30Z", "--hrrr", "2025-02-13T12:00Z",
                        "--hrrr-step", "15"]
        (out / "hyetograph.txt").write_text("# written by hand\n0 36\n900 72\n1800 0\n")
    else:
        for i, h in enumerate((12, 11, 10)):
            c = CYCLE.replace(hour=h)
            m1 = (14 - h) * 60
            message(data / name(c, 60, m1), 2.0 * (i + 1), c, m1 - 60, m1)
        cmd = common + ["--end", "2025-02-13T14:00Z", "--hrrr", "2025-02-13T12:00Z",
                        "--members", "3"]
    print(" ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)
    o = out / "out"
    if mode == "hourly":
        check_rain_dir(o, [(0.0, "36"), (3600.0, "0")], errors)
    elif mode == "quarter":
        check_rain_dir(o, [(0.0, "36"), (900.0, "72"), (1800.0, "0")], errors)
    else:
        for i, h in enumerate((12, 11, 10)):
            check_rain_dir(o / f"hrrr_t20250213{h:02d}",
                           [(0.0, f"{2 * (i + 1)}"), (3600.0, "0")], errors)
        want = ("name,group,files,tag_cycle,tag_first_lead_h\n"
                "hrrr_t2025021312,hrrr,hrrr_t2025021312/rain.inputs,2025-02-13T12:00Z,2\n"
                "hrrr_t2025021311,hrrr,hrrr_t2025021311/rain.inputs,2025-02-13T11:00Z,3\n"
                "hrrr_t2025021310,hrrr,hrrr_t2025021310/rain.inputs,2025-02-13T10:00Z,4\n")
        if (o / "members.csv").read_text() != want:
            errors.append("members.csv differs from the table written by hand")
        sys.path.insert(0, str(tools))
        from flume_prep import scenarios
        rows = scenarios.read_table(o / "members.csv", o)
        if [r["files"] for r in rows] != [[str(o / f"hrrr_t20250213{h}" / "rain.inputs")]
                                          for h in (12, 11, 10)]:
            errors.append(f"run_scenarios.py reads members.csv as {rows}")
    if mode != "members":
        inputs = (o / "rain.inputs").read_text()
        for need in ("flume.rain.type = gridded\n", "flume.rain.interpolation = step\n"):
            if need not in inputs:
                errors.append(f"rain.inputs lacks {need!r}")
    if errors:
        print("FAIL: " + "; ".join(errors))
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
