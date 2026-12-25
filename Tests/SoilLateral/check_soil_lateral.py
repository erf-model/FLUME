#!/usr/bin/env python3
"""Check FLUME runs with lateral flow of the soil water
(flume.soil_water.type = lateral) against closed forms computed from the
keys, on a plane bed.

    check_soil_lateral.py <prefix> --capacity C --transmissivity T
                          --slope SX SY MODE [options]

Every plotfile <prefix><step> in the directory is read (at least N with
--n-plotfiles). C is in mm, T in m2/h, the slopes are those of
flume.bed.slope (rise over run), rates are in mm/h and depths in mm, as in
the inputs. With v = T / C (m/s) a soil layer hands water across the face
towards its lower neighbour in x at lam_x = v |SX| / dx and in y at
lam_y = v |SY| / dy; lam = lam_x + lam_y.

Modes:

--pulse INITIAL DT
    No rain, an impervious surface (Green-Ampt K = 0), no percolation; the
    soil layers start with the water of the ESRI ASCII grid INITIAL (mm) and
    never fill. The surface stays dry, so every step is DT s
    (flume.max_dt), which the check requires (time = step * DT). One step
    leaves the fraction 1 - w of a layer's water in place, w = 1 - e^(-lam
    DT), and hands w lam_x / lam and w lam_y / lam to the two lower
    neighbours. After n steps the water of a cell is therefore spread over
    the cells (di, dj) below it as the trinomial

        n! / (di! dj! (n - di - dj)!) px^di py^dj (1 - w)^(n - di - dj),

    px = w lam_x / lam, py = w lam_y / lam. Every cell is compared with the
    sum of that over the cells of INITIAL, within
    K eps (S0max + |x|) max(n, 1), eps the machine epsilon of the plotfile's
    reals and K --tol-eps: each step is exact, so the error is the rounding
    of the steps. With --max-growth G the tolerance is K (S0max + |x|)
    (eps_double n + eps min(n, G)): the layers are summed in double
    precision and stored as a value and its rounding, so a single-precision
    run of many small steps is held to G roundings of a real, not n (where
    the rounding of a layer held as one value would hide).
    Left out: the last cells down the slope on a side that is
    not periodic (they hand nothing on, and collect). With --periodic X Y
    (1 or 0 each) the plane continues across the periodic sides
    (flume.bed.continue_slope = 1) and the sum wraps around.
    Also: the water of the soil adds up to that of INITIAL; without
    --periodic, while no more than 1e-13 of it has reached the last cells
    down the slope (in at least one plotfile), its centre moves by n w (lam_x / lam) dx and n w (lam_y /
    lam) dy, which is the Darcy speed v |S| times the time, less at most
    the fraction lam DT / 2 (the time error of the step), within the rounding of the stored
    values (K eps of the domain's length, 64 K eps of the distance); the depth, the
    discharge, the lower store and the exfiltrated depth are 0.

--foot S0 DT
    No rain, an impervious surface, no percolation, a closed domain, bed
    falling towards x+ only; every soil layer starts with S0 mm. The layers
    of the foot column (the last in x) hand nothing on. Each receives
    lam S0 per unit time from the column above while that column still
    holds S0, fills at t_f = (C - S0) / (lam S0), and then returns what it
    receives to the surface. With --foot-capacity CF the foot column holds
    CF mm when full and starts with min(S0, CF): CF = 0 is a column with no
    soil layer, a seepage face, which returns all it receives from the
    first step (t_f = 0). The check: no water on the surface and no
    exfiltration up to the step before n_f = ceil((C - S0) / (w S0)) (steps
    of DT while the surface is dry); in every plotfile and every row,
    the water of the soil layers plus the exfiltrated depth equals what
    the row started with (to round-off: nothing else leaves the soil); exfiltration only in the
    foot column; and, while the column above the foot still holds S0 to
    1e-9 of it (4 eps in single precision), the exfiltrated depth of a foot cell is lam S0 (t - t_f)
    within one step of inflow and the fraction lam DT (DT is also
    flume.max_dt, the longest step). The surface water is the exfiltrated
    water: sum of depth = sum of soil_exfiltrated_depth, to round-off.

--hillslope R DTMAX
    Rain R mm/h for ever on a soil that takes it where it has room
    (Green-Ampt K > R), bed falling towards x+ only, an outflow side at
    xhi, steps of at most DTMAX s (flume.max_dt). Steady state of the soil:
    the layer of column i (from the top, i = 0) hands on the rain that fell
    on the columns 0..i, lam S_i = (i + 1) R, so S_i = (i + 1) R / lam =
    R x_i C / (T |SX|) with x_i the distance of its lower face from the
    top, up to the first column where that reaches C. From there down the
    layers are full and the rain runs off. The step puts the rain in
    before the layers hand water on, and takes a layer's loss as
    1 - e^(-lam dt): S_i lies between that value less R DTMAX and that
    value times (1 + lam DTMAX), which the check uses as its bounds
    (a full layer between C (1 - lam DTMAX) and C). The foot column
    receives lam C and hands nothing on: between the last two plotfiles
    its exfiltrated depth rises at lam C = T |SX| / dx, less at most the
    fraction lam DTMAX; the other columns exfiltrate no more than the
    rounding of what a full layer receives (64 K eps lam C). Only the last plotfile (and the one before it, for
    the rate) is checked.

--ledger INITIAL
    Any run: the water of the soil adds up. Over all cells,
    sum(infiltrated_depth) + sum(INITIAL) = sum(soil_storage + lower_storage
    + soil_returned_depth + deep_loss_depth + soil_exfiltrated_depth),
    within K eps scale steps. INITIAL is one value (mm) or an ESRI ASCII
    grid. With --buildings FILE the building cells (value > 0) are left out
    of the initial water and every soil field is 0 there. Every cell holds
    soil_storage >= 0 and at most C (1 + K eps), and in the last plotfile
    at least one cell has soil_exfiltrated_depth above 0 (the soil water
    moved). With --evaporates, soil_evaporated_depth
    (flume.soil_water.depletion_fraction) is part of the sum. With
    --no-exfiltration
    soil_exfiltrated_depth is exactly 0 in every cell (a flat bed: nothing
    moves, so nothing is returned, also where Green-Ampt left a layer above
    C by the rounding of the water depth), and none is required.

--step-bound S0 CFL HDRY
    A dry plane in x and y with S0 mm in every layer. The first step
    (the time of the plotfile of step 1) is the largest dt with
    dt Sg (sqrt(HDRY) + sqrt(r dt)) <= CFL, Sg = sqrt(g) (1/dx + 1/dy),
    the rain-limited step of FLUME with the rate r = 4 S0 max(lam_x, lam_y)
    that the lateral flow adds: four times the most a layer hands across
    one face. Within 1e-6 of it. CFL is flume.cfl and HDRY flume.dry_depth
    (m); flume.max_dt must not limit the step.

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
SOIL = ("infiltrated_depth", "soil_storage", "lower_storage", "soil_returned_depth",
        "deep_loss_depth", "soil_exfiltrated_depth")


def raster_value(raster, x, y):
    """The value of the raster cell that holds the point (x, y)."""
    hd, grid = raster
    col = int((x - hd["x0"]) // hd["dx"])
    row = hd["ny"] - 1 - int((y - hd["y0"]) // hd["dy"])
    return grid[row * hd["nx"] + col]


def trinomial(n, di, dj, px, py, log_stay):
    """n! / (di! dj! m!) px^di py^dj e^(m log_stay), m = n - di - dj."""
    m = n - di - dj
    if di < 0 or dj < 0 or m < 0:
        return 0.0
    if (di > 0 and px == 0.0) or (dj > 0 and py == 0.0):
        return 0.0
    if di + dj <= 64:
        # n! / m! as a product: no difference of two large logarithms.
        lg = math.fsum(math.log(n - k) for k in range(di + dj))
        lg -= math.lgamma(di + 1) + math.lgamma(dj + 1)
    else:
        lg = (math.lgamma(n + 1) - math.lgamma(di + 1) - math.lgamma(dj + 1)
              - math.lgamma(m + 1))
    lg += m * log_stay
    if di > 0:
        lg += di * math.log(px)
    if dj > 0:
        lg += dj * math.log(py)
    return math.exp(lg)


def images(d, n_cells, periodic, n, mean, sigma):
    """The offsets down the slope that land on a cell `d` cells below the
    source: d itself, and with a periodic side d plus whole domains, as far
    as the trinomial has weight (12 standard deviations about its mean)."""
    if not periodic:
        return [d] if d >= 0 else []
    lo = max(0.0, mean - 12.0 * sigma - 1.0)
    hi = min(float(n), mean + 12.0 * sigma + 1.0)
    first = d % n_cells
    out = []
    k = first + n_cells * max(0, math.floor((lo - first) / n_cells))
    while k <= hi:
        if k >= lo:
            out.append(k)
        k += n_cells
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("prefix")
    p.add_argument("--capacity", type=float, required=True, metavar="C")
    p.add_argument("--transmissivity", type=float, required=True, metavar="T")
    p.add_argument("--slope", type=float, nargs=2, required=True, metavar=("SX", "SY"))
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--pulse", nargs=2, metavar=("INITIAL", "DT"))
    g.add_argument("--foot", nargs=2, type=float, metavar=("S0", "DT"))
    g.add_argument("--hillslope", nargs=2, type=float, metavar=("R", "DTMAX"))
    g.add_argument("--ledger", metavar="INITIAL")
    g.add_argument("--step-bound", nargs=3, type=float, metavar=("S0", "CFL", "HDRY"))
    p.add_argument("--periodic", nargs=2, type=int, default=(0, 0), metavar=("X", "Y"))
    p.add_argument("--foot-capacity", type=float, metavar="CF")
    p.add_argument("--max-growth", type=int, metavar="G")
    p.add_argument("--buildings")
    p.add_argument("--no-exfiltration", action="store_true")
    p.add_argument("--evaporates", action="store_true")
    p.add_argument("--n-plotfiles", type=int, default=2)
    p.add_argument("--tol-eps", type=float, default=8.0)
    a = p.parse_args()

    found = sorted(d for d in Path(".").iterdir()
                   if d.is_dir() and re.fullmatch(re.escape(a.prefix) + r"\d{5,}", d.name))
    if len(found) < a.n_plotfiles:
        sys.exit(f"FAIL: {len(found)} plotfile(s) {a.prefix}NNNNN, expected at least "
                 f"{a.n_plotfiles}")
    names = cp.read_header(found[0] / "Header")["vars"]
    soil = SOIL + (("soil_evaporated_depth",) if a.evaporates else ())
    for f in ("depth", "discharge_x", "discharge_y") + soil:
        if f not in names:
            sys.exit(f"FAIL: {found[0]}: no field {f} in {names}")
    ix = {n: names.index(n) for n in names}

    cap = a.capacity * MM
    speed = a.transmissivity / 3600.0 / cap
    sx, sy = a.slope
    errors = []

    def err(msg):
        if len(errors) < 20:
            errors.append(msg)

    files = []
    for f in found:
        head, cells, size = cp.read_plotfile(f, names)
        eps = 2.0 ** -52 if size == 8 else 2.0 ** -23
        for (i, j), v in cells.items():
            bad = [n for n in names if not math.isfinite(v[ix[n]])]
            if bad:
                err(f"{f.name} ({i}, {j}): {', '.join(bad)} not finite")
        files.append((f, head, cells, eps))
    if errors:
        for e in errors:
            print("FAIL:", e)
        sys.exit(1)

    head = files[0][1]
    dx, dy = head["dx"][0], head["dx"][1]
    nx = max(i for i, _ in files[0][2]) + 1
    ny = max(j for _, j in files[0][2]) + 1
    lam_x = speed * abs(sx) / dx
    lam_y = speed * abs(sy) / dy
    lam = lam_x + lam_y
    # The way the water moves: towards the lower bed.
    dir_x = 1 if sx < 0 else -1
    dir_y = 1 if sy < 0 else -1
    worst = 0.0

    def centre(i, j):
        return ((i + 0.5) * dx + head["prob_lo"][0], (j + 0.5) * dy + head["prob_lo"][1])

    if a.pulse:
        raster = read_asc(a.pulse[0])
        dt = float(a.pulse[1])
        start = {}
        for (i, j) in files[0][2]:
            s = raster_value(raster, *centre(i, j)) * MM
            if s > 0.0:
                start[(i, j)] = s
        s_max = max(start.values())
        total0 = math.fsum(start.values())
        w = -math.expm1(-lam * dt)
        px, py = w * lam_x / lam, w * lam_y / lam
        per_x, per_y = bool(a.periodic[0]), bool(a.periodic[1])
        # The cells that hand nothing on across a closed side.
        wall_i = None if (per_x or sx == 0.0) else (nx - 1 if dir_x > 0 else 0)
        wall_j = None if (per_y or sy == 0.0) else (ny - 1 if dir_y > 0 else 0)
        centred = per_x or per_y
        for f, hd, cells, eps in files:
            n, t = hd["step"], hd["time"]
            if abs(t - n * dt) > 4.0 * eps * max(t, dt) * max(n, 1):
                err(f"{f.name}: time {t!r} is not {n} steps of {dt} s: the closed form "
                    "needs equal steps")
                continue
            grow = max(n, 1)
            if a.max_growth is not None:
                # The sums are formed in double: n roundings of a double,
                # and G of the real the layers are stored as.
                grow = (2.0 ** -52 * grow + eps * min(grow, a.max_growth)) / eps
            mean_x, mean_y = n * px, n * py
            sig_x = math.sqrt(max(n * px * (1.0 - px), 0.0))
            sig_y = math.sqrt(max(n * py * (1.0 - py), 0.0))
            for (i, j), v in cells.items():
                for name in ("depth", "discharge_x", "discharge_y", "lower_storage",
                             "soil_returned_depth", "deep_loss_depth", "infiltrated_depth",
                             "soil_exfiltrated_depth"):
                    if v[ix[name]] != 0.0:
                        err(f"{f.name} ({i}, {j}): {name} {v[ix[name]]!r}, expected 0")
                if i == wall_i or j == wall_j:
                    continue
                x = 0.0
                for (i0, j0), s0 in start.items():
                    for di in images((i - i0) * dir_x, nx, per_x, n, mean_x, sig_x):
                        for dj in images((j - j0) * dir_y, ny, per_y, n, mean_y, sig_y):
                            x += s0 * trinomial(n, di, dj, px, py, -lam * dt)
                tol = a.tol_eps * eps * (s_max + abs(x)) * grow
                e = abs(v[ix["soil_storage"]] - x)
                worst = max(worst, e / tol)
                if not e <= tol:
                    err(f"{f.name} t={t:.6g} ({i}, {j}): soil_storage "
                        f"{v[ix['soil_storage']]!r}, expected {x!r} (tol {tol:.3g})")
            total = math.fsum(v[ix["soil_storage"]] for v in cells.values())
            tol = a.tol_eps * eps * total0 * grow
            if not abs(total - total0) <= tol:
                err(f"{f.name}: soil water {total!r} m summed over the cells, expected "
                    f"{total0!r} (tol {tol:.3g})")
            # The centre of the water against the Darcy speed, while no more
            # than 1e-13 of it has reached the cells that collect it at a
            # closed side (far below the 1e-9 of a cell the bounds allow).
            held = math.fsum(v[ix["soil_storage"]] for (i, j), v in cells.items()
                             if i == wall_i or j == wall_j)
            if not (per_x or per_y) and n > 0 and held <= 1e-13 * total0:
                centred = True
                for axis, d, lam_a, sgn, name in ((0, dx, lam_x, dir_x, "x"),
                                                  (1, dy, lam_y, dir_y, "y")):
                    c0 = math.fsum(s * centre(*c)[axis] for c, s in start.items()) / total0
                    c1 = math.fsum(v[ix["soil_storage"]] * centre(*c)[axis]
                                   for c, v in cells.items()) / total
                    moved = (c1 - c0) * sgn
                    darcy = lam_a * d * t
                    # The rounding of the stored layers moves the centre by
                    # that of the domain's length; that of the bed and of
                    # T / C as stored changes the speed by a few roundings.
                    length = (nx * dx, ny * dy)[axis]
                    slack = a.tol_eps * eps * length
                    rel = 64.0 * a.tol_eps * eps
                    lo = darcy * (1.0 - 0.5 * lam * dt) * (1.0 - rel) - slack
                    hi = darcy * (1.0 + rel) + slack
                    if not lo <= moved <= hi:
                        err(f"{f.name}: the centre of the soil water moved {moved!r} m in "
                            f"{name}, expected between {lo!r} and {hi!r} (Darcy {darcy!r})")
        if not centred:
            err("no plotfile after step 0 with all the water away from the closed sides: "
                "the centre of the water was not checked")
    elif a.foot:
        s0, dt = a.foot[0] * MM, a.foot[1]
        if sy != 0.0 or dir_x < 0:
            sys.exit("FAIL: --foot needs a bed that falls towards x+ only")
        w = -math.expm1(-lam * dt)
        cap_f = cap if a.foot_capacity is None else a.foot_capacity * MM
        room = cap_f - min(s0, cap_f)
        row0 = (nx - 1) * s0 + min(s0, cap_f)
        n_f = math.ceil(room / (w * s0))
        t_f = room / (lam * s0)
        # A foot that starts full returns water from the first step.
        seen_before = n_f <= 1
        seen_after = False
        for f, hd, cells, eps in files:
            n, t = hd["step"], hd["time"]
            grow = max(n, 1)
            dry = n < n_f
            seen_before |= dry and n > 0
            sum_h = sum_e = 0.0
            for j in range(ny):
                row = [cells[(i, j)] for i in range(nx)]
                kept = math.fsum(v[ix["soil_storage"]] + v[ix["soil_exfiltrated_depth"]]
                                 for v in row)
                tol = a.tol_eps * eps * row0 * grow
                e = abs(kept - row0)
                worst = max(worst, e / tol)
                if not e <= tol:
                    err(f"{f.name} row {j}: soil water plus exfiltrated {kept!r} m, expected "
                        f"{row0!r} (tol {tol:.3g})")
                for i, v in enumerate(row):
                    ex = v[ix["soil_exfiltrated_depth"]]
                    sum_h += v[ix["depth"]]
                    sum_e += ex
                    if (dry or i < nx - 1) and ex != 0.0:
                        err(f"{f.name} ({i}, {j}): soil_exfiltrated_depth {ex!r}, expected 0"
                            + (f" before step {n_f}" if dry else " away from the foot"))
                    if dry and v[ix["depth"]] != 0.0:
                        err(f"{f.name} ({i}, {j}): depth {v[ix['depth']]!r} before step {n_f}")
                    for name in ("lower_storage", "soil_returned_depth", "deep_loss_depth",
                                 "infiltrated_depth"):
                        if v[ix[name]] != 0.0:
                            err(f"{f.name} ({i}, {j}): {name} {v[ix[name]]!r}, expected 0")
                above = row[nx - 2][ix["soil_storage"]]
                if not dry and abs(above - s0) <= max(1e-9, 4.0 * eps) * s0:
                    seen_after = True
                    ex = row[nx - 1][ix["soil_exfiltrated_depth"]]
                    x = lam * s0 * (t - t_f)
                    tol = lam * s0 * dt + lam * dt * x + a.tol_eps * eps * cap * grow
                    if not abs(ex - x) <= tol:
                        err(f"{f.name} t={t:.6g} foot cell of row {j}: exfiltrated {ex!r} m, "
                            f"expected {x!r} (tol {tol:.3g})")
            tol = a.tol_eps * eps * max(sum_e, s0) * grow
            if not abs(sum_h - sum_e) <= tol:
                err(f"{f.name}: depth summed over the cells {sum_h!r} m, exfiltrated "
                    f"{sum_e!r} m (tol {tol:.3g})")
        if not (seen_before and seen_after):
            err(f"no plotfile before step {n_f} after step 0, or none after it with the "
                "column above the foot still at S0: the check did not see both")
    elif a.hillslope:
        rain, dt_max = a.hillslope[0] * MM / 3600.0, a.hillslope[1]
        if sy != 0.0 or dir_x < 0:
            sys.exit("FAIL: --hillslope needs a bed that falls towards x+ only")
        (f, hd, cells, eps), (fp, hdp, cellsp, _) = files[-1], files[-2]
        n_full = 0
        for (i, j), v in cells.items():
            s = v[ix["soil_storage"]]
            x = (i + 1) * rain / lam
            if x < cap:
                lo, hi = x - rain * dt_max, x * (1.0 + lam * dt_max)
            else:
                n_full += 1
                lo, hi = cap * (1.0 - lam * dt_max), cap * (1.0 + a.tol_eps * eps)
            if i == nx - 1:
                lo = cap * (1.0 - a.tol_eps * eps)
            if not lo <= s <= hi:
                err(f"{f.name} ({i}, {j}): soil_storage {s!r}, expected between {lo!r} and "
                    f"{hi!r} (steady value {min(x, cap)!r})")
            ex = v[ix["soil_exfiltrated_depth"]]
            exp_ = cellsp[(i, j)][ix["soil_exfiltrated_depth"]]
            rate = (ex - exp_) / (hd["time"] - hdp["time"])
            # The rounding of the bed and of T / C as stored, and of the
            # parts, which are stored as reals.
            rel = 64.0 * a.tol_eps * eps
            if i == nx - 1:
                lo, hi = lam * cap * (1.0 - lam * dt_max) * (1.0 - rel), lam * cap * (1.0 + rel)
            else:
                # Elsewhere a full layer may return the rounding of what it
                # receives, and no more.
                lo, hi = 0.0, lam * cap * rel
            if not lo <= rate <= hi:
                err(f"{f.name} ({i}, {j}): exfiltration rate {rate!r} m/s since {fp.name}, "
                    f"expected between {lo!r} and {hi!r}")
        if n_full < 2 * ny or n_full > (nx - 2) * ny:
            err(f"{n_full} cell(s) are full in the closed form: the case must have both "
                "layers that are not full and full layers above the foot")
    elif a.step_bound:
        s0, cfl, h_dry = a.step_bound[0] * MM, a.step_bound[1], a.step_bound[2]
        rate = 4.0 * s0 * max(lam_x, lam_y)
        s_g = math.sqrt(9.81) * (1.0 / dx + 1.0 / dy)
        lo, hi = 0.0, 1.0e12
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if mid * (s_g * math.sqrt(h_dry) + s_g * math.sqrt(rate * mid)) <= cfl:
                lo = mid
            else:
                hi = mid
        first = [hd for _, hd, _, _ in files if hd["step"] == 1]
        if not first:
            err("no plotfile of step 1")
        for hd in first:
            e = abs(hd["time"] - lo) / (1.0e-6 * lo)
            worst = max(worst, e)
            if not e <= 1.0:
                err(f"the first step is {hd['time']!r} s, expected {lo!r} s within 1e-6 of it "
                    f"(the rate of the bound is {rate!r} m/s)")
    else:
        try:
            uniform = float(a.ledger) * MM
            raster = None
        except ValueError:
            uniform, raster = None, read_asc(a.ledger)
        bld = read_asc(a.buildings) if a.buildings else None
        for f, hd, cells, eps in files:
            grow = max(hd["step"], 1)
            start, now, inf = [], [], []
            for (i, j), v in cells.items():
                x, y = centre(i, j)
                if bld is not None and raster_value(bld, x, y) > 0:
                    for name in soil:
                        if v[ix[name]] != 0.0:
                            err(f"{f.name} ({i}, {j}): building cell {name} "
                                f"{v[ix[name]]!r}, expected 0")
                    continue
                start.append(uniform if raster is None else raster_value(raster, x, y) * MM)
                s = v[ix["soil_storage"]]
                if not 0.0 <= s <= cap * (1.0 + a.tol_eps * eps):
                    err(f"{f.name} ({i}, {j}): soil_storage {s!r} outside [0, {cap!r}]")
                if a.no_exfiltration and v[ix["soil_exfiltrated_depth"]] != 0.0:
                    err(f"{f.name} ({i}, {j}): soil_exfiltrated_depth "
                        f"{v[ix['soil_exfiltrated_depth']]!r}, expected 0")
                if v[ix["lower_storage"]] < 0.0 or v[ix["soil_exfiltrated_depth"]] < 0.0:
                    err(f"{f.name} ({i}, {j}): a store or a total below 0")
                now.append(math.fsum(v[ix[name]] for name in soil[1:]))
                inf.append(v[ix["infiltrated_depth"]])
            if f is files[-1][0] and not a.no_exfiltration:
                n_ex = sum(1 for v in cells.values() if v[ix["soil_exfiltrated_depth"]] > 0.0)
                if n_ex == 0:
                    err(f"{f.name}: no cell has soil_exfiltrated_depth above 0: the run does "
                        "not show that the soil water moved")
            have = math.fsum(now)
            want = math.fsum(inf) + math.fsum(start)
            tol = a.tol_eps * eps * max(want, 1e-3) * (2.0 + grow)
            e = abs(have - want)
            worst = max(worst, e / tol)
            if not e <= tol:
                err(f"{f.name}: the soil holds and has passed on {have!r} m summed over the "
                    f"cells; infiltrated plus initial is {want!r} (tol {tol:.3g})")
    if errors:
        for e in errors:
            print("FAIL:", e)
        sys.exit(1)
    print(f"PASS: {len(files)} plotfile(s), {nx} x {ny} cells, largest error "
          f"{worst:.3g} of its tolerance")


if __name__ == "__main__":
    main()
