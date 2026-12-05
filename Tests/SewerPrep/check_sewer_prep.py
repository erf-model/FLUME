#!/usr/bin/env python3
"""Check a FLUME run on the network of tools/prepare_sewer.py.

usage: check_sewer_prep.py overflow|head PREP_DIR

Run in the directory of the run (Tests/run_case.py keeps what the run
printed as run.out). PREP_DIR/<mode> is what prepare_sewer.py wrote.

  * every junction of nodes.txt is coupled in its cell with 1 inlet cell
    (FLUME prints 'sewer node Jn in cell (i, j), 1 inlet cell(s)'), and in
    head mode its rim outfall JnT in the same cell; the junction in the
    building cell is not coupled;
  * the residual of the water balance is within 1e-9 of the rain (64
    float epsilons of it in single precision);
  * the inlets take water and SWMM sends it out of the outfall O1 (External
    Outflow of sewer.rpt above 1 m3), with a flow routing continuity error of
    SWMM below 2 % (SWMM's own dynamic-wave error: -1.21 % in overflow mode
    and -1.07 % in head mode; the coupled volumes are checked to 1e-9 below);
  * the volumes FLUME prints match its water balance (as in
    Tests/Sewer/check_sewer.py): the volume taken is `drained`, the volume
    returned is `sewer_return`, SWMM is given no more than the inlets took,
    and nothing is lost at nodes off the surface;
  * overflow mode: the pipes are sized for the rain, so no junction floods
    (nothing returned), what waits to be given is about one routing step's
    inflow, and the volume given to SWMM, less half the last
    step's inflow, is SWMM's External Inflow to the 1 m3 of its report;
  * head mode: the rates of sewer_exchange.txt sum to the net volume out of
    the rim outfalls, and that net volume is between -90 and -75 m3 (the
    README gives -83.2 m3: the ponded cells feed the manholes).
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "Sewer"))
import check_sewer as cs  # noqa: E402

X0, Y0, CELL = 500000.0, 4500000.0, 5.0
BUILDING = (20, 8)


def fail(msg):
    sys.exit("FAIL: " + msg)


def cells_of(prep):
    """Cell of each node of network.inp, from [COORDINATES]."""
    coords, sec = {}, None
    for ln in (prep / "network.inp").read_text().splitlines():
        if ln.startswith("["):
            sec = ln
        elif sec == "[COORDINATES]" and ln and not ln.startswith(";;"):
            n, x, y = ln.split()
            coords[n] = (int((float(x) - X0) // CELL), int((float(y) - Y0) // CELL))
    return coords


def main():
    mode, prep = sys.argv[1], Path(sys.argv[2]).resolve() / sys.argv[1]
    out = Path("run.out").read_text(encoding="utf-8", errors="replace")
    cells = cells_of(prep)
    listed = [ln.split()[0] for ln in (prep / "nodes.txt").read_text().splitlines()
              if ln.strip() and not ln.startswith("#")]
    junctions = [n for n in listed if not n.endswith("T")]
    for n in junctions:
        i, j = cells[n]
        if not re.search(rf"FLUME: sewer node {n} in cell \({i}, {j}\), 1 inlet cell\(s\)", out):
            fail(f"FLUME does not couple {n} in cell ({i}, {j}) with 1 inlet cell")
        if mode == "head" and not re.search(rf"FLUME: sewer node {n}T in cell \({i}, {j}\), 0 "
                                            rf"inlet cell\(s\), an outfall", out):
            fail(f"FLUME does not couple the rim outfall {n}T in cell ({i}, {j})")
    inside = [n for n, c in cells.items() if c == BUILDING]
    if not inside or any(n in listed for n in inside):
        fail(f"the nodes {inside} of the building cell must exist and not be in nodes.txt")
    for n in inside:
        if re.search(rf"FLUME: sewer node {n} ", out):
            fail(f"FLUME couples {n}, the junction in the building cell")
    print(f"{len(junctions)} junctions coupled in their cells; {inside} in the building cell "
          f"is not")

    b = cs.read_balance()
    rain, res = b["rain"][-1], b["residual"][-1]
    tol = max(1e-9, 64.0 * cs.state_epsilon()) * rain
    print(f"rain {rain} m3, residual {res} m3")
    if not (rain > 0.0 and abs(res) <= tol):
        fail(f"the residual of the water balance, {res} m3, is above {tol} m3")

    rpt = Path("sewer.rpt").read_text(encoding="utf-8", errors="replace")
    outflow = cs.report_volume(rpt, "External Outflow")
    m = re.search(r"Flow Routing Continuity.*?Continuity Error \(%\) \.+\s+(" + cs.NUM[1:-1]
                  + r")", rpt, re.S)
    if not m:
        fail("sewer.rpt has no flow routing continuity error")
    err = float(m.group(1))
    print(f"SWMM: {outflow} m3 out of the outfalls, continuity error {err} %")
    if not (outflow > 1.0 and abs(err) < 2.0):
        fail(f"{outflow} m3 out of the outfalls and a continuity error of {err} %")

    found = cs.SUMMARY.findall(out)
    if len(found) != 1:
        fail("run.out does not hold one network summary")
    taken, given, held, ahead, returned, owed, lost, last_dt, last_in, last_over = \
        map(float, found[0])
    scale = max(abs(taken), abs(returned), 1.0)
    rtol = max(1e-9, 64.0 * cs.state_epsilon())
    for x, y, what in ((b["drained"][-1], taken, "drained and the volume taken"),
                       (b["sewer_return"][-1], returned, "sewer_return and the volume returned")):
        if not abs(x - y) <= rtol * scale:
            fail(f"{what}: {x} and {y} differ")
    if not (held >= -1e-9 * scale and ahead <= 1e-9 * scale and owed == 0.0 and lost == 0.0):
        fail(f"given ahead {ahead}, not yet given {held}, not yet returned {owed}, lost {lost}")
    if not taken > 1.0:
        fail(f"the inlets take only {taken} m3")
    if mode == "overflow":
        # The pipes are sized for the rain: no junction floods, and SWMM
        # was given all the inlets took but the last routing step's inflow.
        if returned != 0.0 or last_over != 0.0:
            fail(f"{returned} m3 returned to the surface: a junction floods at the design rain")
        # What waits is what the inlets took since the last SWMM step (the
        # rate changes little over a step: 1.5 of it allowed).
        if not held <= 1.5 * last_in * last_dt + 1e-9 * scale:
            fail(f"{held} m3 waits, more than the inlets take in a step ({last_in * last_dt})")
        theirs = cs.report_volume(rpt, "External Inflow")
        mine = (given - last_in * last_dt / 2) * cs.MLD_PER_CFS / cs.SEC_PER_DAY / cs.QCF * 1e3
        print(f"External Inflow: SWMM {theirs} m3, from the run {mine!r} m3")
        if not abs(theirs - mine) <= 0.5 + 1e-9 * mine:
            fail(f"External Inflow of sewer.rpt, {theirs} m3, is not {mine} m3 to 1 m3")
        print(f"taken {taken} m3, none returned")
        print("PASS: the network of prepare_sewer.py, coupled by overflow")
        return
    net = cs.HEAD_LINE.findall(out)
    if len(net) != 1:
        fail("run.out does not hold one line 'by head'")
    net = float(net[0][0])
    x = cs.read_exchange()
    t, qs = x["time"], [k for k in x if k.startswith("q_")]
    total = sum(x[q][k] * ((t[k + 1] - t[k]) if k + 1 < len(t) else last_dt)
                for k in range(len(t)) for q in qs)
    if not abs(total - net) <= rtol * scale:
        fail(f"the rates of sewer_exchange.txt sum to {total}, not {net} m3")
    # ponded cells feed the manholes through their orifices (README: -83.2 m3);
    # a run where the openings carry nothing would pass the sum above with 0 = 0
    if not -90.0 <= net <= -75.0:
        fail(f"{net} m3 net out of the rim outfalls, not about -83 m3: the manhole "
             f"openings do not carry water as they should")
    print(f"taken {taken}, returned {returned} m3 ({net} out of the rim outfalls)")
    print("PASS: the network of prepare_sewer.py, coupled by head")


if __name__ == "__main__":
    main()
