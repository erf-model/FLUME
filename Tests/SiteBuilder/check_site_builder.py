#!/usr/bin/env python3
"""Check the layout that tools/prepare_site.py wrote and the FLUME run on it
(Tests/SiteBuilder/README.md).

usage: check_site_builder.py <prep directory> <tools directory> [whole | width | gauge]

Run in the directory of the FLUME run. The crossings of rivers.geojson
with the domain edge are known by construction; the run must take 2 and
1 m3/s in at them and, once steady, let 3 m3/s out through the east side:
through the whole side (the default), or with `width` through the 60 m
segment that --outflow-width 60 puts about the river. With `gauge` the
inflow of reach 760000001 comes from the synthetic USGS gauge on reach
760000002, its 2 / 0.9 m3/s times the area ratio 0.9, so the volumes are
those of `whole`; reach 760000004 keeps its GEOGLOWS inflow (ratio 0.1),
and the gauge, inside the domain, is a FLUME gauge.

The 3 m3/s hold for any outflow slope, so the volume stored at the end,
which the slope sets, is pinned too: a regression value of this code, on
this grid and at flume.order 1.

Tolerances that compare sums of volumes are 1e-9 of the volume in double
precision and 1000 machine epsilons (water_balance.txt gives the epsilon
of the state) in single.
"""
import sys
from pathlib import Path

CELL = 5.0
X0, Y0, NX, NY = 719900.0, 4786900.0, 40, 40
# kind, name, reach, side, x, y: where the reaches of make_site_case.py meet the edge
CROSSINGS = [("inflow", "in_760000001", 760000001, "xlo", 719900.0, 4787020.0),
             ("inflow", "in_760000004", 760000004, "yhi", 719960.0, 4787100.0),
             ("outflow", "out_760000002", 760000002, "xhi", 720100.0, 4786990.0)]
Q = {"inflow_in_760000001": 2.0, "inflow_in_760000004": 1.0}     # m3/s
T_END = 3600.0
TOL_PLACE = 1e-3                # m: the reaches pass through longitude and latitude
TOL_STEADY = 0.005              # of the 3 m3/s
TOL_STORED = 0.01               # of the volume stored at the end
# mode: the segment, its line in site.txt, its range key in site.inputs, m3 stored at 3600 s
MODES = {"whole": ("out_xhi", "segment out_xhi side xhi whole slope 0.005", None, 1430.51),
         "width": ("out_760000002",
                   "segment out_760000002 side xhi range 4786960.0 4787020.0 slope 0.005",
                   "flume.bc.out_760000002.range = 4786960.0 4787020.0", 1914.92),
         "gauge": ("out_xhi", "segment out_xhi side xhi whole slope 0.005", None, 1430.51)}
GAUGE = "USGS-99000001"

failures = []


def need(what, ok):
    print(f"{'ok  ' if ok else 'FAIL'} {what}")
    if not ok:
        failures.append(what)


def main():
    prep, tools = Path(sys.argv[1]), Path(sys.argv[2])
    mode = sys.argv[3] if len(sys.argv) > 3 else "whole"
    if mode not in MODES:
        sys.exit(f"check_site_builder.py: '{mode}' is not one of {', '.join(MODES)}")
    seg, seg_line, range_key, stored = MODES[mode]
    sys.path.insert(0, str(tools))
    from flume_prep import plotfile

    rec = (prep / "site" / "site.txt").read_text().splitlines()
    need(f"site.txt: {NX} x {NY} cells of {CELL:g} m from ({X0:g}, {Y0:g})",
         all(s in rec for s in (f"x0 {X0!r}", f"y0 {Y0!r}", f"nx {NX}", f"ny {NY}",
                                f"cell {CELL!r}")))
    got = [s.split() for s in rec if s.startswith(("inflow ", "outflow "))]
    need(f"site.txt: {len(CROSSINGS)} crossings", len(got) == len(CROSSINGS)
         and "inflows 2" in rec and "outflows 1" in rec)
    for kind, name, reach, side, x, y in CROSSINGS:
        w = next((g for g in got if g[1] == name), None)
        ok = (w is not None and w[0] == kind and int(w[3]) == reach and w[5] == side
              and abs(float(w[7]) - x) <= TOL_PLACE and abs(float(w[8]) - y) <= TOL_PLACE)
        need(f"{kind} {name}: reach {reach} through {side} at ({x:g}, {y:g}) within "
             f"{TOL_PLACE:g} m" + ("" if w is None else f", got ({w[7]}, {w[8]})"), ok)
    need(f"site.txt: {seg_line}", seg_line in rec)
    deck = (prep / "run.inputs").read_text().splitlines()
    keys = [f"flume.bc.segments = {seg}", f"flume.bc.{seg}.side = xhi",
            f"flume.bc.{seg}.type = normal_depth", f"flume.bc.{seg}.slope = 0.005"]
    need(f"run.inputs: segment {seg} on xhi, normal_depth, slope 0.005"
         + ("" if range_key is None else ", " + range_key.split(".")[-1]),
         all(k in deck for k in keys + ([range_key] if range_key else []))
         and (range_key is not None or not any(".range" in k for k in deck)))
    sites = [s.split() for s in (prep / "site" / "sites.txt").read_text().splitlines()
             if s and not s.startswith("#")]
    if mode != "gauge":
        need("sites.txt: each inflow is its reach's own GEOGLOWS id, along a line",
             [(s[0], s[1], s[2], s[3]) for s in sites]
             == [("in_760000001", "GEOGLOWS-760000001", "inflow", "line"),
                 ("in_760000004", "GEOGLOWS-760000004", "inflow", "line")])
    else:
        need(f"sites.txt: in_760000001 from {GAUGE} with scale=0.9, in_760000004 from "
             f"GEOGLOWS, a stage line for {GAUGE}",
             [(s[0], s[1], s[2]) + ((s[3], s[-1]) if s[2] == "inflow" else ()) for s in sites]
             == [("in_760000001", GAUGE, "inflow", "line", "scale=0.9"),
                 ("in_760000004", "GEOGLOWS-760000004", "inflow", "line", "4787097.5"),
                 ("usgs_99000001", GAUGE, "stage")])
        # along the river: 80 m on reach 760000001 from x = 719900 to its end at
        # 719980, then hypot(70, 17.5) = 72.2 m on reach 760000002 to the gauge
        need("site.txt: the gauge downstream, 0.152 km along the river, area ratio 0.9; "
             "760000004 keeps GEOGLOWS",
             any(s.startswith(f"gauge_choice in_760000001: GEOGLOWS area 90 km2; gauge {GAUGE} "
                              f"downstream, 0.152 km along the river, area ratio 0.9,")
                 for s in rec)
             and any(s.startswith("gauge_choice in_760000004: GEOGLOWS area 10 km2; no gauge passes")
                     for s in rec))
        need("run.inputs: a FLUME gauge usgs_99000001",
             "flume.gauges.names = usgs_99000001" in deck)

    # the run: columns of water_balance.txt by name
    lines = Path("water_balance.txt").read_text().splitlines()
    names = [s for s in lines if s.startswith("# step ")][0][2:].split()
    rows = [dict(zip(names, map(float, s.split()))) for s in lines if s and s[0] != "#"]
    last, prev = rows[-1], rows[-2]
    eps = float([s for s in lines if s.startswith("# epsilon ")][0].split()[2])
    tol = max(1e-9, 1000.0 * eps)
    col_out = "out_" + seg
    need(f"the run ends at {T_END:g} s", abs(last["time"] - T_END) <= 1e-9 * T_END)
    for col, q in Q.items():
        need(f"{col}: {last[col]!r} m3, expected {q * T_END!r} (the hydrograph held)",
             abs(last[col] - q * T_END) <= tol * q * T_END)
    dt = last["time"] - prev["time"]
    out = (last[col_out] - prev[col_out]) / dt
    need(f"steady: {out:.5f} m3/s leave through segment {seg} over the last {dt:.2f} s, "
         f"expected 3 within {100 * TOL_STEADY:g} %", abs(out - 3.0) <= TOL_STEADY * 3.0)
    need(f"the water balance closes: residual {last['residual']:.2e} m3",
         abs(last["residual"]) <= tol * (last[col_out] + last["stored"]))
    need(f"stored at the end: {last['stored']:.2f} m3, expected {stored:.2f} within "
         f"{100 * TOL_STORED:g} % (the outflow slope sets it)",
         abs(last["stored"] - stored) <= TOL_STORED * stored)

    # where the water is: at the inflow lines, not elsewhere on the high side
    plots = sorted((p for p in Path(".").glob("plt[0-9]*") if p.name[3:].isdigit()),
                   key=lambda p: int(p.name[3:]))
    head, f = plotfile.read(plots[-1])
    h = f["depth"]                                  # [j, i] from the south-west
    need(f"the plotfile is on the grid of site.txt ({h.shape[1]} x {h.shape[0]} cells)",
         h.shape == (NY, NX) and head["prob_lo"][:2] == [X0, Y0])
    need(f"wet at the west inflow, cell (0, 24): {h[24, 0]:.4f} m", h[24, 0] > 1e-3)
    need(f"wet at the north inflow, cell (12, 39): {h[39, 12]:.4f} m", h[39, 12] > 1e-3)
    # the plane is level across the flow, so a film spreads there; no stream does
    need(f"no stream in the south-west corner, cell (0, 5): {h[5, 0]:.2e} m (below 1e-3)",
         h[5, 0] < 1e-3)
    need(f"water at the east side, cell (39, 18): {h[18, 39]:.4f} m", h[18, 39] > 1e-3)

    if failures:
        sys.exit(f"check_site_builder.py: {len(failures)} check(s) failed")
    print("check_site_builder.py: all checks passed")


if __name__ == "__main__":
    main()
