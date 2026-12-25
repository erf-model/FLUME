#!/usr/bin/env python3
"""Check FLUME runs with the soil water (flume.soil_water.type = column)
against closed forms computed from the keys (--fill, --drain,
--drain-files), and for the consistency of its own fields (--ledger).

    check_soil_water.py <prefix> MODE [options]

Every plotfile <prefix><step> in the directory is read (at least N with
--n-plotfiles). Rates are in mm/h, depths in mm and times in h, as in the
inputs. A value v is compared with its closed form x within
TOL = eps * (|x| + scale) * max(step, 1) * K, eps the machine epsilon of the
plotfile's reals, scale the largest depth of the check and K --tol-eps: each
step is exact, so the error is the rounding of the steps.

Modes:

--fill R C S0
    A closed, flat domain under rain R from t = 0 on a soil that takes all
    the rain (Green-Ampt K >= R) and does not percolate: the soil layer holds
    min(S0 + R t, C) and the surface min(0, S0 + R t - C) less, so the depth
    is max(0, S0 + R t - C); no discharge.

--drain C S0 P K D
    No rain and no infiltration (K = 0 in Green-Ampt): the soil layer starts
    with S0 of its capacity C and percolates at P S / C; the lower store
    drains in K hours, the fraction D of it deep. With a = P / C, b = 1 / K:
    S = S0 e^(-a t), G = a S0 (e^(-a t) - e^(-b t)) / (b - a) (a S0 t e^(-a t)
    when a = b; through expm1 otherwise), outflow O = S0 - S - G; the depth is (1 - D) O and
    soil_returned_depth too, deep_loss_depth D O; no discharge. With
    --lower G0 the lower store starts with G0: G gains G0 e^(-b t) and
    O = S0 + G0 - S - G.

--drain-files CAPACITY INITIAL PERCOLATION RETURN_TIME DEEP_FRACTION
    As --drain with the five parameters of each cell from ESRI ASCII grids
    (the files of the *_file keys). Each cell's soil_storage, lower_storage,
    soil_returned_depth and deep_loss_depth follow the closed form of its
    own parameters, and infiltrated_depth is 0. The depth and the discharge
    are not checked: the returned water differs from cell to cell and flows.
    With --lower-file FILE the lower store of each cell starts with the
    file's G0.

--ledger S0
    Any run: in every cell infiltrated_depth equals the water the stores
    gained plus what left them, (soil_storage - S0) + lower_storage +
    soil_returned_depth + deep_loss_depth, within the tolerance. With
    --lower G0 the lower store starts with G0 (lower_storage - G0). With
    --buildings FILE the building cells (value > 0) start empty and hold,
    take and return nothing: every soil field is 0 there. With --capacity C
    every other cell holds 0 <= soil_storage <= C mm and lower_storage >= 0.
    With --evaporates the layer also loses soil_evaporated_depth
    (flume.soil_water.depletion_fraction), which must be above 0 in at least
    one cell; the field is refused without the option.

Every mode fails on a value that is not finite.
"""
import argparse
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import check_plotfile as cp  # noqa: E402
from flume_test_io import read_asc  # noqa: E402

MM = 1.0e-3
FIELDS = ("infiltrated_depth", "soil_storage", "lower_storage", "soil_returned_depth",
          "deep_loss_depth")


def drained(s0, g0, ka, kb, d, t):
    """The stores of one cell that drains from S0 and G0 with no inflow, at time t."""
    s = s0 * math.exp(-ka * t)
    # (e^(-a t) - e^(-b t)) / (b - a) = e^(-a t) (1 - e^(-(b - a) t)) / (b - a),
    # through expm1, so rates that differ by a little lose nothing.
    if kb == ka:
        gl = ka * s0 * t * math.exp(-ka * t)
    else:
        # With the slower rate in front, no exponent is positive.
        gl = ka * s0 * math.exp(-min(ka, kb) * t) * -math.expm1(-abs(kb - ka) * t) / abs(kb - ka)
    gl += g0 * math.exp(-kb * t)
    out = s0 + g0 - s - gl
    return {"soil_storage": s, "lower_storage": gl, "soil_returned_depth": (1.0 - d) * out,
            "deep_loss_depth": d * out, "infiltrated_depth": 0.0}


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("prefix")
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--fill", nargs=3, type=float, metavar=("R", "C", "S0"))
    g.add_argument("--drain", nargs=5, type=float, metavar=("C", "S0", "P", "K", "D"))
    g.add_argument("--drain-files", nargs=5,
                   metavar=("CAPACITY", "INITIAL", "PERCOLATION", "RETURN_TIME", "DEEP_FRACTION"))
    g.add_argument("--ledger", type=float, metavar="S0")
    p.add_argument("--lower", type=float, default=0.0, metavar="G0",
                   help="with --drain and --ledger: the lower store at the start, mm")
    p.add_argument("--lower-file", metavar="FILE", help="with --drain-files: the same, a grid")
    p.add_argument("--buildings")
    p.add_argument("--capacity", type=float, metavar="C",
                   help="with --ledger: every cell holds 0 <= soil_storage <= C mm and "
                        "lower_storage >= 0")
    p.add_argument("--evaporates", action="store_true",
                   help="with --ledger: the layer also loses soil_evaporated_depth")
    p.add_argument("--n-plotfiles", type=int, default=2)
    p.add_argument("--tol-eps", type=float, default=8.0)
    a = p.parse_args()
    if a.lower and not (a.drain or a.ledger is not None):
        p.error("--lower goes with --drain or --ledger")
    if a.lower_file and not a.drain_files:
        p.error("--lower-file goes with --drain-files")
    if a.evaporates and a.ledger is None:
        p.error("--evaporates goes with --ledger")
    g0 = a.lower * MM

    found = sorted(d for d in Path(".").iterdir()
                   if d.is_dir() and re.fullmatch(re.escape(a.prefix) + r"\d{5,}", d.name))
    if len(found) < a.n_plotfiles:
        sys.exit(f"FAIL: {len(found)} plotfile(s) {a.prefix}NNNNN, expected at least "
                 f"{a.n_plotfiles}")
    names = cp.read_header(found[0] / "Header")["vars"]
    for f in ("depth", "discharge_x", "discharge_y") + FIELDS:
        if f not in names:
            sys.exit(f"FAIL: {found[0]}: no field {f} in {names}")
    if a.evaporates != ("soil_evaporated_depth" in names):
        sys.exit(f"FAIL: {found[0]}: soil_evaporated_depth goes with --evaporates")
    fields = FIELDS + (("soil_evaporated_depth",) if a.evaporates else ())
    ix = {n: names.index(n) for n in names}
    dried = 0.0

    errors = []
    worst = 0.0
    if a.fill:
        rate, cap, s0 = a.fill[0] * MM / 3600.0, a.fill[1] * MM, a.fill[2] * MM
        scale = cap + rate * 7200.0
    elif a.drain:
        cap, s0 = a.drain[0] * MM, a.drain[1] * MM
        ka = a.drain[2] * MM / 3600.0 / cap if cap > 0.0 else 0.0
        kb = 1.0 / (a.drain[3] * 3600.0)
        d = a.drain[4]
        scale = s0 + g0
    elif a.drain_files:
        grids = [read_asc(f) for f in a.drain_files]
        if a.lower_file:
            grids.append(read_asc(a.lower_file))
    else:
        s0 = a.ledger * MM
        scale = None
    bld = None
    if a.buildings:
        bld = read_asc(a.buildings)
    for f in found:
        head, cells, size = cp.read_plotfile(f, names)
        eps = 2.0 ** -52 if size == 8 else 2.0 ** -23
        t, step = head["time"], head["step"]
        grow = max(step, 1)
        expect = {}
        if a.fill:
            stored = min(s0 + rate * t, cap)
            expect = {"depth": max(0.0, s0 + rate * t - cap), "soil_storage": stored,
                      "infiltrated_depth": stored - s0, "lower_storage": 0.0,
                      "soil_returned_depth": 0.0, "deep_loss_depth": 0.0,
                      "discharge_x": 0.0, "discharge_y": 0.0}
        elif a.drain:
            expect = drained(s0, g0, ka, kb, d, t)
            expect.update({"depth": expect["soil_returned_depth"], "discharge_x": 0.0,
                           "discharge_y": 0.0})
        for (i, j), v in cells.items():
            bad = [n for n in names if not math.isfinite(v[ix[n]])]
            if bad:
                if len(errors) < 20:
                    errors.append(f"{f.name} ({i}, {j}): {', '.join(bad)} not finite")
                continue
            if a.drain_files:
                x = (i + 0.5) * head["dx"][0] + head["prob_lo"][0]
                y = (j + 0.5) * head["dx"][1] + head["prob_lo"][1]
                cap, s0, perc, ret, d, g0 = [
                    grid[(hd["ny"] - 1 - int((y - hd["y0"]) // hd["dy"])) * hd["nx"]
                         + int((x - hd["x0"]) // hd["dx"])] for hd, grid in grids] + [0.0] * (6 - len(grids))
                cap, s0, g0 = cap * MM, s0 * MM, g0 * MM
                ka = perc * MM / 3600.0 / cap if cap > 0.0 else 0.0
                expect = drained(s0, g0, ka, 1.0 / (ret * 3600.0), d, t)
                scale = s0 + g0
            if a.ledger is not None:
                in_building = False
                if bld is not None:
                    hd, grid = bld
                    x = (i + 0.5) * head["dx"][0] + head["prob_lo"][0]
                    y = (j + 0.5) * head["dx"][1] + head["prob_lo"][1]
                    col = int((x - hd["x0"]) // hd["dx"])
                    row = hd["ny"] - 1 - int((y - hd["y0"]) // hd["dy"])
                    in_building = grid[row * hd["nx"] + col] > 0
                if in_building:
                    for n in fields:
                        if v[ix[n]] != 0.0 and len(errors) < 20:
                            errors.append(f"{f.name} ({i}, {j}): building cell {n} "
                                          f"{v[ix[n]]!r}, expected 0")
                    continue
                if a.capacity is not None:
                    cap_m = a.capacity * MM
                    st, lo = v[ix["soil_storage"]], v[ix["lower_storage"]]
                    if not (0.0 <= st <= cap_m * (1.0 + a.tol_eps * eps) and lo >= 0.0) \
                            and len(errors) < 20:
                        errors.append(f"{f.name} ({i}, {j}): soil_storage {st!r}, "
                                      f"lower_storage {lo!r} outside [0, {cap_m!r}] and [0, inf)")
                gained = (v[ix["soil_storage"]] - s0) + (v[ix["lower_storage"]] - g0) \
                    + v[ix["soil_returned_depth"]] + v[ix["deep_loss_depth"]]
                if a.evaporates:
                    gained += v[ix["soil_evaporated_depth"]]
                    dried = max(dried, v[ix["soil_evaporated_depth"]])
                inf = v[ix["infiltrated_depth"]]
                sc = max(abs(inf), abs(v[ix["soil_storage"]]), s0, g0, 1e-3)
                # 2 eps for S0 and G0 as stored (rounded from mm), then tol_eps per step.
                tol = eps * sc * (2.0 + a.tol_eps * grow)
                err = abs(gained - inf)
                worst = max(worst, err / tol)
                if not err <= tol and len(errors) < 20:
                    errors.append(f"{f.name} ({i}, {j}): infiltrated {inf!r}, stores gained "
                                  f"{gained!r} (tol {tol:.3g})")
                continue
            for n, x in expect.items():
                tol = a.tol_eps * eps * (abs(x) + scale) * grow
                err = abs(v[ix[n]] - x)
                worst = max(worst, err / tol)
                if not err <= tol and len(errors) < 20:
                    errors.append(f"{f.name} t={t:.6g} ({i}, {j}): {n} {v[ix[n]]!r}, "
                                  f"expected {x!r} (tol {tol:.3g})")
    if a.evaporates and not dried > 0.0:
        errors.append("no layer lost water to evaporation")
    if errors:
        for e in errors:
            print("FAIL:", e)
        sys.exit(1)
    print(f"PASS: {len(found)} plotfiles, worst error {worst:.3g} of the tolerance")


if __name__ == "__main__":
    main()
