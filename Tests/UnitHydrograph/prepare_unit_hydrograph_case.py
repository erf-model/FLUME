#!/usr/bin/env python3
"""Write the two inflows of Tests/UnitHydrograph with tools/prepare_unit_hydrograph.py.

    prepare_unit_hydrograph_case.py OUT TOOLS

- OUT/block: one block of rain, 4 mm in 48 s (hyetograph_block.txt), on a
  basin of 0.1 km2 with a time of concentration of 0.1 h and no losses
  (curve number 100). The block is the tool's own (2/15 of 360 s), so the
  inflow is one unit hydrograph: its peak is at Tp = 24 + 0.6 x 360 = 240 s
  and is (484 / 645.33) A Q / Tp = 1.25 m3/s times the volume factor the
  tool reports, and it holds A Q = 400 m3.
- OUT/plane: the burst of hyetograph_burst.txt (50 mm/h for 180 s) on the
  plane of inputs_plane as a basin: 200 m2, no losses, and the time the
  kinematic wave takes to reach equilibrium under 50 mm/h as its time of
  concentration, (L n / (sqrt(S0) i^(2/3)))^(3/5) = 349.1 s; once with the
  standard curve (plane) and once with a peak rate factor of 300
  (plane300). Each holds 0.5 m3.

Each table is checked here, from the file: the volume FLUME takes from it
(linear between the times) within 1e-12, a first and a last discharge of
0, and for the block the time and the value of the peak.
"""
import math
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def table(path):
    rows = [line.split() for line in path.read_text().splitlines()
            if line.strip() and not line.startswith("#")]
    return [float(r[0]) for r in rows], [float(r[1]) for r in rows]


def volume(t, q):
    return math.fsum(0.5 * (q[k] + q[k + 1]) * (t[k + 1] - t[k]) for k in range(len(t) - 1))


def run_tool(tools, out, basins, hyetograph):
    # the basins file goes beside the out folder: the tool takes only a folder of its own
    out.parent.mkdir(parents=True, exist_ok=True)
    listed = out.parent / f"basins_{out.name}.txt"
    listed.write_text(basins)
    r = subprocess.run([sys.executable, str(tools / "prepare_unit_hydrograph.py"), "--basins",
                        str(listed), "--hyetograph", str(HERE / hyetograph),
                        "--out", str(out)], capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"FAIL: prepare_unit_hydrograph.py: {r.stderr.strip()}")
    return r.stdout


def main():
    out, tools = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
    fails = []

    def check(ok, text):
        print(("ok   " if ok else "FAIL ") + text)
        if not ok:
            fails.append(text)

    # one block of rain
    report = run_tool(tools, out / "block", "up point 11 21 area_km2=0.1 tc_h=0.1 cn=100\n",
                      "hyetograph_block.txt")
    t, q = table(out / "block" / "inflow_up.txt")
    factor = float(re.search(r"volume factor ([0-9.]+)", report).group(1))
    k = max(range(len(q)), key=q.__getitem__)
    v = volume(t, q)
    check(q[0] == 0.0 and q[-1] == 0.0, f"block: first and last discharge 0 ({len(q)} values)")
    check(abs(v - 400.0) <= 1e-12 * 400.0, f"block: volume {v!r} m3 against 400")
    check(abs(t[k] - 240.0) <= 1e-9, f"block: peak at {t[k]!r} s against Tp = 240")
    check(abs(q[k] - 1.25 * factor) <= 2e-6 * 1.25,
          f"block: peak {q[k]!r} m3/s against 1.25 x {factor} = {1.25 * factor!r}")
    check(abs(factor - 0.99953) <= 5e-6, f"block: volume factor {factor} against 0.99953")
    check(abs(t[-1] - 1200.0) <= 1e-9, f"block: ends at {t[-1]!r} s against 5 Tp = 1200")
    deck = (out / "block" / "unit_hydrograph.inputs").read_text()
    check("flume.inflows.up.location = 11.0 21.0\n" in deck
          and "flume.inflows.up.interpolation = linear\n" in deck, "block: the FLUME keys")

    # the plane as a basin
    rate = 50.0 / 3.6e6
    tc = (100.0 * 0.01 / (math.sqrt(0.01) * rate ** (2.0 / 3.0))) ** 0.6
    check(abs(tc - 349.1) < 0.05, f"plane: time of concentration {tc:.2f} s against 349.1")
    basin = f"point 0 0 area_km2=0.0002 tc_h={tc / 3600.0!r} cn=100"
    run_tool(tools, out / "plane", f"plane {basin}\nplane300 {basin} prf=300\n",
             "hyetograph_burst.txt")
    for name in ("plane", "plane300"):
        t, q = table(out / "plane" / f"inflow_{name}.txt")
        v = volume(t, q)
        check(q[0] == 0.0 and q[-1] == 0.0,
              f"{name}: first and last discharge 0 ({len(q)} values)")
        check(abs(v - 0.5) <= 1e-12 * 0.5, f"{name}: volume {v!r} m3 against 0.5")
    if fails:
        sys.exit(f"FAIL: {len(fails)} check(s)")
    print("PASS")


if __name__ == "__main__":
    main()
