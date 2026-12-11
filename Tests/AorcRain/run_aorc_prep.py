#!/usr/bin/env python3
"""Write a synthetic AORC store, run tools/prepare_rain.py --aorc on it, check.

    run_aorc_prep.py TOOLS OUT hourly|two_hours

The store is written here with numpy and json alone, not with
tools/flume_prep, in the layout of the stores of the NOAA bucket
noaa-nws-aorc-v1-1-1km: a Zarr version 2 group <year>.zarr with the arrays
time (seconds since 1970, the end of each hour), latitude and longitude
(cell centres, 0.008333 degrees apart) and APCP_surface (time, latitude,
longitude) of 16-bit integers times 0.1, in kg/m^2, missing -32767, in
chunks of 2 x 8 x 8 (the real store's chunks are larger and compressed with
zstd; this one has no compressor). It covers 20 x 20 cells from 34.13 N,
118.18 W, around the run's grid: 24 x 16 cells of 2 m in UTM zone 11N from
(395000, 3783000) (Altadena, California). The run starts at
2025-02-13T13:00Z.

The store holds four hours, the same depth in every cell: 99 mm in the hour
ending 13:00 (before the run), 36 mm in the hour ending 14:00, 72 mm in the
hour ending 15:00 and 5 mm in the hour ending 16:00 (after the run).

hourly:    --end 14:00Z: every rain cell must hold 36 mm/h, then 0.
two_hours: --end 15:00Z: 36 then 72 mm/h, then 0, written by hand to
           OUT/hyetograph.txt (0 36, 3600 72, 7200 0) for
           Tests/Rain/check_rain.py.

Every value the tool writes must be the one written here by hand, to the
last digit written.
"""
import datetime as dt
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

LAT0, LON0, N, D = 34.13, -118.18, 20, 0.008333
CHUNK = (2, 8, 8)
FIRST_END = dt.datetime(2025, 2, 13, 13, tzinfo=dt.timezone.utc)
DEPTHS = (99.0, 36.0, 72.0, 5.0)
X0, Y0, NX, NY, CELL = 395000.0, 3783000.0, 24, 16, 2.0


def array(root, name, a, chunks, dims, attrs=None):
    d = root / name
    d.mkdir(parents=True)
    (d / ".zarray").write_text(json.dumps({
        "chunks": list(chunks), "compressor": None, "dtype": a.dtype.str, "fill_value": None,
        "filters": None, "order": "C", "shape": list(a.shape), "zarr_format": 2}))
    (d / ".zattrs").write_text(json.dumps({"_ARRAY_DIMENSIONS": dims, **(attrs or {})}))
    counts = [-(-n // c) for n, c in zip(a.shape, chunks)]
    for idx in np.ndindex(*counts):
        block = np.zeros(chunks, a.dtype)
        part = a[tuple(slice(k * c, (k + 1) * c) for k, c in zip(idx, chunks))]
        block[tuple(slice(0, s) for s in part.shape)] = part
        (d / ".".join(str(k) for k in idx)).write_bytes(block.tobytes(order="C"))


def write_store(root):
    root.mkdir(parents=True)
    (root / ".zgroup").write_text('{"zarr_format": 2}')
    (root / ".zattrs").write_text("{}")
    nt = len(DEPTHS)
    t = FIRST_END.timestamp() + 3600.0 * np.arange(nt)
    array(root, "time", t.astype("<f8"), (CHUNK[0],), ["time"],
          {"units": "seconds since 1970-01-01"})
    array(root, "latitude", (LAT0 + D * np.arange(N)).astype("<f8"), (CHUNK[1],), ["latitude"])
    array(root, "longitude", (LON0 + D * np.arange(N)).astype("<f8"), (CHUNK[2],), ["longitude"])
    raw = np.empty((nt, N, N), "<i2")
    for k, depth in enumerate(DEPTHS):
        raw[k] = int(round(depth * 10))
    array(root, "APCP_surface", raw, CHUNK, ["time", "latitude", "longitude"],
          {"units": "kg/m^2", "scale_factor": 0.1, "missing_value": -32767,
           "_FillValue": -32767})


def grid_values(path):
    lines = path.read_text().split("\n")
    head = {ln.split()[0]: ln.split()[1] for ln in lines[:5]}
    ok = (head["ncols"], head["nrows"], float(head["xllcorner"]), float(head["yllcorner"]),
          float(head["cellsize"])) == (str(NX), str(NY), X0, Y0, CELL)
    return ok, np.array([ln.split() for ln in lines[5:] if ln.strip() and not
                         ln.startswith("NODATA")])


def main():
    tools, out, mode = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    if mode not in ("hourly", "two_hours"):
        print(f"FAIL: mode {mode}")
        sys.exit(1)
    out.mkdir(parents=True, exist_ok=True)
    store = out / "data" / "aorc" / "2025.zarr"
    if store.exists():
        shutil.rmtree(store)               # written afresh every run
    write_store(store)
    end = "2025-02-13T14:00Z" if mode == "hourly" else "2025-02-13T15:00Z"
    cmd = [sys.executable, str(tools / "prepare_rain.py"), "--crs", "EPSG:26911",
           "--lower", repr(X0), repr(Y0), "--cells", str(NX), str(NY), "--cell", repr(CELL),
           "--start", "2025-02-13T13:00Z", "--end", end, "--aorc",
           "--data", str(out / "data"), "--out", str(out / "out")]
    print(" ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)
    want = [(0.0, "36"), (3600.0, "0")] if mode == "hourly" else \
        [(0.0, "36"), (3600.0, "72"), (7200.0, "0")]
    if mode == "two_hours":
        (out / "hyetograph.txt").write_text("# written by hand\n0 36\n3600 72\n7200 0\n")
    o = out / "out"
    errors = []
    rows = [ln.split() for ln in (o / "rain" / "index.txt").read_text().splitlines()
            if ln and not ln.startswith("#")]
    if [float(r[0]) for r in rows] != [t for t, _ in want]:
        errors.append(f"times {[r[0] for r in rows]}, not {[t for t, _ in want]}")
    else:
        for r, (t, v) in zip(rows, want):
            ok, got = grid_values(o / "rain" / r[1])
            bad = int((got != v).sum()) if got.shape == (NY, NX) else NX * NY
            print(f"rain/{r[1]} at {t:g} s: {bad} cells differ from {v}")
            if bad or not ok:
                errors.append(f"{r[1]}: {bad} cells differ from {v}" + ("" if ok else ", header"))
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
