#!/usr/bin/env python3
"""Write two days of rain and a soil, run tools/prepare_soil_start.py on them.

    run_soil_start_prep.py TOOLS OUT

Rain (OUT/rain/index.txt): grids of 2 x 1 cells of 40 m over the 8 x 8 cells
of 10 m of inputs_weeks: 6 and 3 mm/h (west, east) for 6 h, none for 18 h, 2
and 8 mm/h for 3 h, none to the end. OUT/capacity.asc: 100 mm in the south
half, 60 mm in the north. OUT/return_time.asc: 24 h and 48 h, west and east.
The tool steps 60 s, from an empty layer (--tolerance is wide: the start is
known here, both runs begin at time 0 with no water).
"""
import subprocess
import sys
from pathlib import Path

HEAD = "ncols {}\nnrows {}\nxllcorner 500000\nyllcorner 4400000\ncellsize 40\n"
RAIN = ((0, "6 3"), (21600, "0 0"), (86400, "2 8"), (97200, "0 0"), (172800, "0 0"))


def main():
    tools, out = Path(sys.argv[1]), Path(sys.argv[2])
    (out / "rain").mkdir(parents=True, exist_ok=True)
    index = []
    for n, (t, row) in enumerate(RAIN):
        (out / "rain" / f"r{n}.asc").write_text(HEAD.format(2, 2) + f"{row}\n{row}\n")
        index.append(f"{t} r{n}.asc\n")
    (out / "rain" / "index.txt").write_text("".join(index))
    (out / "capacity.asc").write_text(HEAD.format(2, 2) + "60 60\n100 100\n")
    (out / "return_time.asc").write_text(HEAD.format(2, 2) + "24 48\n24 48\n")
    r = subprocess.run(
        [sys.executable, str(tools / "prepare_soil_start.py"), "--crs", "EPSG:26913",
         "--lower", "500000", "4400000", "--cells", "8", "8", "--cell", "10",
         "--rain", str(out / "rain" / "index.txt"), "--out", str(out / "out"),
         "--capacity", str(out / "capacity.asc"), "--percolation", "2",
         "--return-time", str(out / "return_time.asc"), "--deep-fraction", "0.25",
         "--evaporation", "0.5", "--depletion-fraction", "0.5", "--returned", "soaks",
         "--step", "60", "--tolerance", "1000"])
    if r.returncode != 0:
        sys.exit("FAIL: prepare_soil_start.py")
    print("PASS: the starting stores are written")


if __name__ == "__main__":
    main()
