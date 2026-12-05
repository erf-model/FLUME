#!/usr/bin/env python3
"""Check a FLUME run of a design storm of Tests/DesignStorm.

    check_design_storm.py PREFIX HYETOGRAPH DEPTH_MM

Runs Tests/Rain/check_rain.py PREFIX --hyetograph HYETOGRAPH --uniform:
every cell of every plotfile holds the rain of the hyetograph fallen by its
time, and the discharges are 0. Then the last plotfile, at or after the end
of the storm, must hold DEPTH_MM (the Atlas 14 depth, given by the test) in
every cell within 1e-6 of it in double precision and 1e-3 in single.
"""
import math
import re
import subprocess
import sys
from pathlib import Path

TESTS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(TESTS))
import check_dam_break as cd  # noqa: E402


def main():
    prefix, hyetograph, depth_mm = sys.argv[1], sys.argv[2], float(sys.argv[3])
    r = subprocess.run([sys.executable, str(TESTS / "Rain" / "check_rain.py"), prefix,
                        "--hyetograph", hyetograph, "--uniform", "--n-plotfiles", "3"])
    if r.returncode != 0:
        sys.exit("FAIL: check_rain.py")
    end = max(float(ln.split("#")[0].split()[0]) for ln in Path(hyetograph).read_text()
              .splitlines() if ln.split("#")[0].strip())
    found = [d for d in Path(".").iterdir()
             if d.is_dir() and re.fullmatch(re.escape(prefix) + r"\d{5,}", d.name)]
    last = max(found, key=lambda d: int(d.name[len(prefix):]))
    head, cells, size = cd.read(last)
    if head["time"] < end:
        sys.exit(f"FAIL: {last.name} at t = {head['time']} s, before the storm ends at {end} s")
    tol = (1e-6 if size == 8 else 1e-3) * depth_mm
    # A NaN would not raise max(); math.inf makes it fail the bound.
    worst = max(abs(v[0] * 1e3 - depth_mm) if v[0] == v[0] else math.inf
                for v in cells.values())
    print(f"{last.name}: t = {head['time']} s, largest difference from {depth_mm} mm: "
          f"{worst:.3g} mm (tol {tol:.3g})")
    if not worst <= tol:
        sys.exit("FAIL: the depth after the storm is not the Atlas 14 depth")
    print("PASS")


if __name__ == "__main__":
    main()
