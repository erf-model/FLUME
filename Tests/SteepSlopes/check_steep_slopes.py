#!/usr/bin/env python3
"""Check rain on steep planes and still water in a steep bowl (README.md).

    check_steep_slopes.py plane --deck FILE --slope S [--break XB S2]
        [--storage-max E] [--rise-max E] [--end-band LO HI]
        [--depth-l1-max E] [--speed-max E] [--speed-min E]
        [--equilibrium-rtol E]
    check_steep_slopes.py grids --runs COARSE MIDDLE FINE
        (--ratio-min R | --ratio-max R) [--finest-max E]
    check_steep_slopes.py rest --surface ETA --bowl-depth D --bowl-radius R
        --steps N [--tol-eps K]
    check_steep_slopes.py same --deck FILE --slope S --reference DIR
    check_steep_slopes.py mirror --reference DIR --map (flip_x | swap_xy | swap_flip)
        [--rtol E]

Run plane, rest, same and mirror in the directory of the run; grids reads the
summaries that plane writes in three run directories. Every check fails
with a line starting FAIL: on a missing or malformed file, a value that
is not finite, or a bound not met.

plane: rain on a dry plane of length L falling along x at slope S (with
--break, at slope S above x = XB and S2 below it) down to a bed of 0 m at
x = L, Manning n, a wall at x = 0 and the outflow at x = L. The rain rate, L (the first value of
flume.prob_hi) and n are read from FILE, the deck the run used; L is
checked against the plotfile's domain. With alpha = S^(1/2) / n and i the
rate in m/s, the kinematic-wave solution (Docs/sphinx_doc/Verification.rst)
gives, per metre of width:

    depth   h(x, t) = i t before t_x = (x / (alpha i^(2/3)))^(3/5),
            (i x / alpha)^(3/5) after; t_e = t_L;
    stored  V(t) = (i / alpha)^(3/5) x_c^(8/5) / (8/5) + i t (L - x_c),
            x_c = min(L, alpha i^(2/3) t^(5/3)).

The rain on the plane is exact, so the outflow error is -V_error and adds
no check of its own. With --break the equilibrium is the same with alpha
of the slope at x (the discharge i x is continuous across the break); only
the equilibrium is checked, and the run must last at least t_e of the
gentler slope over the whole plane, plus 60 s.

Checked against water_balance.txt (a line every step, steps 0, 1, 2, ...)
and the last plotfile, which must be of the last step of the log:
  storage      the largest |stored - V(t)| over the lines of the log, over
               V(t_e) (--storage-max; with --break the error at the end);
               the same over the lines with t <= t_e, the rise
               (--rise-max); with --end-band the stored volume at the end
               over V(t_e), minus 1, must lie between LO and HI: to pin a
               scheme whose error is known to be larger, with its sign;
  equilibrium  the outflow over the last 60 s of the run, per second,
               within E times i L of i L (--equilibrium-rtol);
  depth        L1 error of the last plotfile against the equilibrium depth
               at the cell centres, over the L1 norm of that depth
               (--depth-l1-max);
  outlet speed discharge over depth of the last column of cells against
               alpha h^(2/3) at its centre, relative (--speed-max bounds
               its size; --speed-min E requires it below -E, to pin a
               scheme whose speed is known to be low). The last column
               must hold water.
At least one of these is required. The bed of every cell of the last
plotfile must be that of the plane (with --break, of the two planes) at the
cell centre within 8 epsilons of max(1 m, the highest bed), so that a wrong
bed file or slope fails here. Writes steep_summary.txt with the cell size,
the slope and the largest storage error, which grids reads.

grids: three runs on cells of dx, dx / 2 and dx / 4 at one slope (checked
from their summaries). With --ratio-min R the largest storage error must
fall by at least R from each grid to the next. With --ratio-max R it must
fall by less than R: to pin a scheme that is known not to converge on these
grids. --finest-max bounds the error of the finest.

rest: still water at the level ETA in the paraboloid bowl of flume.bed.
bowl_depth D and bowl_radius R (bed D ((r / R)^2 - 1) about the centre of
the domain), run for N steps. In the last plotfile, of step N, every cell
holds max(0, ETA - bed) within K epsilons of D, and both discharges are
within K epsilons of D times sqrt(g D) (zero to round-off). The bed must be
the formula within 8 epsilons of D.

same: the plotfiles plane<step> here and in DIR must be the same steps at
the same times, with the same depth and the same two discharges in every
cell, to the last bit. The bed here must be the plane of slope S (as in
plane) and must differ from the bed in DIR, so that a run that lost its
slope does not compare with itself. At order 1 without the subcell term a
bed step per cell well above the depth makes the run blind to the slope
(README.md): this pins it.

mirror: the plane run here falls the other way, or along y, and its last
plotfile must be that of the run in DIR, mapped. --map flip_x: cell
(k, j) here is cell (nx - 1 - k, j) there, with the discharge along x
negated (a plane falling to x = 0, the outflow at x = 0); swap_xy: cell
(k, j) here is cell (j, k) there, with the two discharges swapped (a plane
falling to y = L); swap_flip: cell (k, j) here is cell (nx - 1 - j, k)
there, hu here is hv there and hv here is -hu there (a plane falling to
y = 0). Depth, both discharges and the bed must agree within E
times the largest value of each in DIR (the bed within E times max(1 m,
its largest value); default 1e-9): the beds are computed from other
formulas, so the runs agree to round-off, not to the last bit. The last
plotfiles must be of the same step and time. This checks the faces on the
low sides of the cells, which a plane falling to x = L does not load.
"""
import argparse
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import check_plotfile as cp  # noqa: E402

SUMMARY = "steep_summary.txt"
EQ_WINDOW = 60.0


class Fail(Exception):
    pass


def finite(what, x):
    if not math.isfinite(x):
        raise Fail(f"{what} is {x}, not a finite number")
    return x


def above(x, bound):
    """True unless x <= bound (a NaN is above every bound)."""
    return not (x <= bound)


def deck_value(deck, key):
    """The first number of key in the deck file."""
    path = Path(deck)
    if not path.is_file():
        raise Fail(f"deck {deck} does not exist")
    for line in path.read_text().splitlines():
        m = re.match(r"\s*" + re.escape(key) + r"\s*=\s*(\S+)", line)
        if m:
            return finite(f"{key} in {deck}", float(m.group(1)))
    raise Fail(f"{key} not found in {deck}")


def read_log():
    """Lines of water_balance.txt as (step, time, stored, rain, out) and the
    machine epsilon of the run."""
    path = Path("water_balance.txt")
    if not path.is_file():
        raise Fail("water_balance.txt does not exist")
    eps = None
    names = None
    rows = []
    for no, line in enumerate(path.read_text().splitlines(), 1):
        if line.startswith("# epsilon"):
            eps = float(line.split()[2])
        elif line.startswith("# step"):
            names = line[1:].split()
        elif line.strip() and not line.startswith("#"):
            try:
                rows.append([finite(f"water_balance.txt line {no}", float(v)) for v in line.split()])
            except ValueError:
                raise Fail(f"water_balance.txt line {no} is not numbers: {line[:60]!r}")
    if names is None or eps is None:
        raise Fail("water_balance.txt has no '# step' or '# epsilon' line")
    want = ["step", "time", "stored", "rain", "out_out"]
    if names[:5] != want:
        raise Fail(f"water_balance.txt columns {names[:5]}, expected {want}")
    if len(rows) < 3 or any(len(r) < 5 for r in rows):
        raise Fail("water_balance.txt has fewer than 3 full lines of data")
    steps = [r[0] for r in rows]
    if steps != [float(k) for k in range(len(rows))]:
        raise Fail("water_balance.txt must hold a line every step (flume.log_int = 1), from step 0")
    return rows, eps


def plotfiles(prefix, where=Path(".")):
    """The plotfile directories prefix<step> in where, sorted by step."""
    pat = re.compile(re.escape(prefix) + r"(\d{5,})$")
    found = sorted((int(m.group(1)), d) for d in Path(where).iterdir()
                   if d.is_dir() and (m := pat.match(d.name)))
    if not found:
        raise Fail(f"no plotfile {prefix}<step> in {Path(where).resolve()}")
    return [d for _, d in found]


def plane_bed(length, s_up, xb, s_down):
    def bed(x):
        if x < xb:
            return s_up * (xb - x) + s_down * (length - xb)
        return s_down * (length - x)
    return bed


def bed_error(head, cells, bed):
    lo, dx = head["prob_lo"], head["dx"]
    return max(abs(v[3] - bed(lo[0] + (k + 0.5) * dx[0])) for (k, _), v in cells.items())


def check_plane(a):
    errors = []
    length = deck_value(a.deck, "flume.prob_hi")
    n = deck_value(a.deck, "flume.friction.manning")
    i = deck_value(a.deck, "flume.rain.rate") / 3.6e6
    s_up = a.slope
    xb, s_down = (a.break_at[0], a.break_at[1]) if a.break_at else (length, a.slope)
    bed = plane_bed(length, s_up, xb, s_down)

    def alpha(x):
        return math.sqrt(s_up if x < xb else s_down) / n

    def h_eq(x):
        return (i * x / alpha(x)) ** 0.6

    v_e = (i / alpha(0.0)) ** 0.6 * xb ** 1.6 / 1.6
    if xb < length:
        v_e += (i / alpha(length)) ** 0.6 * (length ** 1.6 - xb ** 1.6) / 1.6
    a1 = alpha(0.0)
    t_e = (length / (a1 * i ** (2.0 / 3.0))) ** 0.6
    # The equilibrium of two planes comes no later than that of the gentler
    # slope over the whole length.
    a_min = math.sqrt(min(s_up, s_down)) / n
    t_late = (length / (a_min * i ** (2.0 / 3.0))) ** 0.6

    def stored(t):
        xc = min(length, a1 * i ** (2.0 / 3.0) * t ** (5.0 / 3.0))
        return (i / a1) ** 0.6 * xc ** 1.6 / 1.6 + i * t * (length - xc)

    rows, eps = read_log()
    t_end = rows[-1][1]
    if t_end < t_late + EQ_WINDOW:
        raise Fail(f"the run ends at {t_end} s, before equilibrium ({t_late:.1f} s at the latest) "
                   f"plus {EQ_WINDOW} s")
    head, cells, _ = cp.read_plotfile(plotfiles("plane")[-1])
    if head["step"] != int(rows[-1][0]) or abs(head["time"] - t_end) > 1e-9 * t_end:
        raise Fail(f"the last plotfile is of step {head['step']} at {head['time']} s; the log ends "
                   f"at step {int(rows[-1][0])}, {t_end} s")
    lo, hi, dx = head["prob_lo"], head["prob_hi"], head["dx"]
    nx = head["domain_hi"][0] + 1
    ny = head["domain_hi"][1] + 1
    if abs(lo[0]) > 1e-12 or abs(hi[0] - length) > 1e-9 * length:
        raise Fail(f"the plotfile spans x = {lo[0]} to {hi[0]}, the deck {length} m")
    for (k, j), v in cells.items():
        for c in range(4):
            finite(f"cell ({k}, {j}) variable {c} of the last plotfile", v[c])
    width = hi[1] - lo[1]
    worst_bed = bed_error(head, cells, bed)
    tol_bed = 8.0 * eps * max(1.0, bed(0.0))
    print(f"bed: largest difference from the plane(s) {worst_bed:.3g} m (tol {tol_bed:.3g})")
    if above(worst_bed, tol_bed):
        errors.append(f"the bed differs from the plane(s) by {worst_bed:.3g} m")

    st_end = rows[-1][2] / width / v_e - 1.0
    print(f"stored at equilibrium {v_e:.6g} m3/m, at the end {rows[-1][2] / width:.6g} m3/m "
          f"({st_end:+.4f})")
    if a.break_at is None:
        errs = [(r[1], abs(r[2] / width - stored(r[1])) / v_e) for r in rows]
        storage_err = max(e for _, e in errs)
        rise_err = max(e for t, e in errs if t <= t_e)
        print(f"t_e = {t_e:.2f} s; largest storage error {storage_err:.5f} of V(t_e), "
              f"{rise_err:.5f} up to t_e")
        if a.rise_max is not None and above(rise_err, a.rise_max):
            errors.append(f"storage error up to t_e {rise_err:.5f} above {a.rise_max}")
    else:
        storage_err = abs(st_end)
        print(f"storage error at the end {storage_err:.5f} of V at equilibrium")
    if a.storage_max is not None and above(storage_err, a.storage_max):
        errors.append(f"storage error {storage_err:.5f} above {a.storage_max}")
    if a.end_band is not None and not a.end_band[0] <= st_end <= a.end_band[1]:
        errors.append(f"stored volume at the end {st_end:+.4f} of V at equilibrium, "
                      f"expected between {a.end_band[0]:+} and {a.end_band[1]:+}")

    k0 = max(k for k, r in enumerate(rows) if r[1] <= t_end - EQ_WINDOW)
    rate = (rows[-1][4] - rows[k0][4]) / (rows[-1][1] - rows[k0][1]) / width
    rel = abs(rate - i * length) / (i * length)
    print(f"outflow over the last {rows[-1][1] - rows[k0][1]:.4g} s: {rate:.10g} m2/s, "
          f"i L = {i * length:.10g} ({rel:.3g})")
    if a.equilibrium_rtol is not None and above(rel, a.equilibrium_rtol):
        errors.append(f"outflow at equilibrium differs from i L by {rel:.3g}, above {a.equilibrium_rtol}")

    num = den = 0.0
    for (k, j), v in cells.items():
        e = h_eq(lo[0] + (k + 0.5) * dx[0])
        num += abs(v[0] - e)
        den += e
    l1 = num / den
    x_last = lo[0] + (nx - 0.5) * dx[0]
    h_last = sum(cells[(nx - 1, j)][0] for j in range(ny)) / ny
    q_last = sum(cells[(nx - 1, j)][1] for j in range(ny)) / ny
    if not h_last > 0.0:
        raise Fail(f"the last column of cells holds no water (depth {h_last})")
    u_exact = alpha(x_last) * h_eq(x_last) ** (2.0 / 3.0)
    du = q_last / h_last / u_exact - 1.0
    print(f"equilibrium depth L1 {l1:.5f}; outlet speed {q_last / h_last:.5g} m/s, "
          f"kinematic {u_exact:.5g} m/s ({du:+.4f})")
    if a.depth_l1_max is not None and above(l1, a.depth_l1_max):
        errors.append(f"depth L1 error {l1:.5f} above {a.depth_l1_max}")
    if a.speed_max is not None and above(abs(du), a.speed_max):
        errors.append(f"outlet speed error {du:+.4f}, size above {a.speed_max}")
    if a.speed_min is not None and not du < -a.speed_min:
        errors.append(f"outlet speed error {du:+.4f}, expected below -{a.speed_min}")

    Path(SUMMARY).write_text(f"dx {dx[0]!r}\nslope {a.slope!r}\nstorage_error {storage_err!r}\n")
    return errors


def read_summary(d):
    path = Path(d) / SUMMARY
    if not path.is_file():
        raise Fail(f"{path} does not exist (run that test first)")
    vals = {}
    for line in path.read_text().splitlines():
        parts = line.split()
        if len(parts) != 2:
            raise Fail(f"{path}: malformed line {line!r}")
        try:
            vals[parts[0]] = finite(f"{path}: {parts[0]}", float(parts[1]))
        except ValueError:
            raise Fail(f"{path}: {parts[0]} is not a number")
    for k in ("dx", "slope", "storage_error"):
        if k not in vals:
            raise Fail(f"{path} has no {k}")
    return vals


def check_grids(a):
    errors = []
    s = [read_summary(d) for d in a.runs]
    if len({v["slope"] for v in s}) != 1:
        raise Fail(f"the three runs have slopes {[v['slope'] for v in s]}")
    for c, f in zip(s, s[1:]):
        if abs(c["dx"] / f["dx"] - 2.0) > 1e-12:
            raise Fail(f"cells of {c['dx']} and {f['dx']} m: each run must halve the cell")
        if not f["storage_error"] > 0.0:
            raise Fail(f"storage error {f['storage_error']} on {f['dx']} m: a ratio needs it above 0")
    for c, f in zip(s, s[1:]):
        r = c["storage_error"] / f["storage_error"]
        print(f"dx {c['dx']} -> {f['dx']}: storage error {c['storage_error']:.5f} -> "
              f"{f['storage_error']:.5f}, ratio {r:.3f}")
        if a.ratio_min is not None and not r >= a.ratio_min:
            errors.append(f"dx {c['dx']} -> {f['dx']}: ratio {r:.3f} below {a.ratio_min}")
        if a.ratio_max is not None and above(r, a.ratio_max):
            errors.append(f"dx {c['dx']} -> {f['dx']}: ratio {r:.3f} above {a.ratio_max}")
    if a.finest_max is not None and above(s[-1]["storage_error"], a.finest_max):
        errors.append(f"finest storage error {s[-1]['storage_error']:.5f} above {a.finest_max}")
    return errors


def check_rest(a):
    errors = []
    plots = plotfiles("bowl")
    head, cells, real_size = cp.read_plotfile(plots[-1])
    if len(plots) < 2 or head["step"] != a.steps:
        raise Fail(f"the last plotfile is of step {head['step']}; the run must reach step {a.steps}")
    eps = 2.0 ** -52 if real_size == 8 else 2.0 ** -23
    g = 9.81
    lo, hi, dx = head["prob_lo"], head["prob_hi"], head["dx"]
    cx, cy = 0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])
    d, r0 = a.bowl_depth, a.bowl_radius
    tol_h = a.tol_eps * eps * d
    tol_q = tol_h * math.sqrt(g * d)
    worst_bed = worst_h = worst_q = 0.0
    wet = 0
    for (i, j), v in cells.items():
        x = lo[0] + (i + 0.5) * dx[0]
        y = lo[1] + (j + 0.5) * dx[1]
        z = d * (((x - cx) ** 2 + (y - cy) ** 2) / r0 ** 2 - 1.0)
        for c in range(4):
            finite(f"cell ({i}, {j}) variable {c}", v[c])
        worst_bed = max(worst_bed, abs(v[3] - z))
        want = max(0.0, a.surface - v[3])
        wet += want > 0.0
        worst_h = max(worst_h, abs(v[0] - want))
        worst_q = max(worst_q, abs(v[1]), abs(v[2]))
    print(f"{plots[-1].name}: step {head['step']}, t = {head['time']:.6g} s, {wet} wet cells of "
          f"{len(cells)}; largest depth change {worst_h:.3g} m (tol {tol_h:.3g}), largest "
          f"discharge {worst_q:.3g} m2/s (tol {tol_q:.3g}), bed {worst_bed:.3g} m")
    if wet == 0:
        errors.append("no cell holds water")
    if above(worst_bed, 8.0 * eps * d):
        errors.append(f"bed differs from the bowl by {worst_bed:.3g} m")
    if above(worst_h, tol_h):
        errors.append(f"depth changed by {worst_h:.3g} m, above {tol_h:.3g}")
    if above(worst_q, tol_q):
        errors.append(f"discharge {worst_q:.3g} m2/s, above {tol_q:.3g}")
    return errors


def check_same(a):
    errors = []
    ref = Path(a.reference)
    if not ref.is_dir():
        raise Fail(f"{ref} is not a directory")
    if ref.resolve() == Path(".").resolve():
        raise Fail("--reference is the directory of this run")
    here = [p.name for p in plotfiles("plane")]
    there = [p.name for p in plotfiles("plane", ref)]
    if here != there:
        raise Fail(f"plotfiles {here} here, {there} in {ref}")
    if len(here) < 3:
        raise Fail("fewer than three plotfiles")
    length = deck_value(a.deck, "flume.prob_hi")
    bed = plane_bed(length, a.slope, length, a.slope)
    for name in here:
        h1, c1, size = cp.read_plotfile(name)
        h2, c2, _ = cp.read_plotfile(ref / name)
        if set(c1) != set(c2):
            raise Fail(f"{name}: the two runs have other cells")
        if (h1["time"], h1["step"]) != (h2["time"], h2["step"]):
            errors.append(f"{name}: time and step {h1['time']}, {h1['step']} against "
                          f"{h2['time']}, {h2['step']}")
            continue
        eps = 2.0 ** -52 if size == 8 else 2.0 ** -23
        tol_bed = 8.0 * eps * max(1.0, bed(0.0))
        if above(bed_error(h1, c1, bed), tol_bed):
            errors.append(f"{name}: the bed here is not the plane of slope {a.slope}")
        bed_diff = max(abs(c1[k][3] - c2[k][3]) for k in c1)
        if not bed_diff > tol_bed:
            errors.append(f"{name}: the bed here is that of {ref} (largest difference {bed_diff:.3g} m)")
        differ = sum(c1[k][:3] != c2[k][:3] for k in c1)
        print(f"{name}: t = {h1['time']:.6g} s, step {h1['step']}: {differ} of {len(c1)} cells "
              f"differ in depth or discharge; beds differ by up to {bed_diff:.3g} m")
        if differ:
            errors.append(f"{name}: {differ} cells differ in depth or discharge")
    return errors


def check_mirror(a):
    """The last plotfile here against that of --reference, mapped by --map."""
    errors = []
    ref = Path(a.reference)
    if not ref.is_dir():
        raise Fail(f"{ref} is not a directory")
    if ref.resolve() == Path(".").resolve():
        raise Fail("--reference is the directory of this run")
    here = plotfiles("plane")
    there = plotfiles("plane", ref)
    if not here or not there:
        raise Fail(f"no plotfile here or in {ref}")
    h1, c1, size = cp.read_plotfile(here[-1])
    h2, c2, _ = cp.read_plotfile(there[-1])
    if (h1["time"], h1["step"]) != (h2["time"], h2["step"]):
        raise Fail(f"last plotfiles at {h1['time']} s, step {h1['step']}, and at {h2['time']} s, "
                   f"step {h2['step']}")
    nx1, ny1 = h1["domain_hi"][0] + 1, h1["domain_hi"][1] + 1
    nx2, ny2 = h2["domain_hi"][0] + 1, h2["domain_hi"][1] + 1
    if a.map == "flip_x":
        if (nx1, ny1) != (nx2, ny2):
            raise Fail(f"{nx1} x {ny1} cells here, {nx2} x {ny2} in {ref}")

        def other(k, j, v):
            w = c2[(nx2 - 1 - k, j)]
            return (w[0], -w[1], w[2], w[3])
    else:
        if (nx1, ny1) != (ny2, nx2):
            raise Fail(f"{nx1} x {ny1} cells here, {nx2} x {ny2} in {ref}: not the transpose")
        flip = a.map == "swap_flip"

        def other(k, j, v):
            w = c2[(nx2 - 1 - j, k)] if flip else c2[(j, k)]
            return (w[0], w[2], -w[1] if flip else w[1], w[3])
    scale = [max(abs(v[c]) for v in c2.values()) for c in range(4)]
    names = ("depth", "hu", "hv", "bed")
    worst = [0.0] * 4
    for (k, j), v in c1.items():
        w = other(k, j, v)
        for c in range(4):
            finite(f"cell ({k}, {j}) variable {c}", v[c])
            worst[c] = max(worst[c], abs(v[c] - w[c]))
    # hu and hv here are hu and hv there for flip_x, hv and hu for the others.
    order = (0, 1, 2, 3) if a.map == "flip_x" else (0, 2, 1, 3)
    for c in range(4):
        tol = a.rtol * max(scale[order[c]], 1.0 if c == 3 else 0.0)
        print(f"{names[c]}: largest difference {worst[c]:.3g} (tol {tol:.3g})")
        if above(worst[c], tol):
            errors.append(f"{names[c]} differs by {worst[c]:.3g}, above {tol:.3g}")
    if not scale[0] > 0.0:
        errors.append("the reference holds no water")
    return errors


def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="mode", required=True)
    pl = sub.add_parser("plane")
    pl.add_argument("--deck", required=True)
    pl.add_argument("--slope", type=float, required=True)
    pl.add_argument("--break", dest="break_at", type=float, nargs=2, metavar=("XB", "S2"))
    pl.add_argument("--end-band", type=float, nargs=2, metavar=("LO", "HI"))
    for k in ("storage-max", "rise-max", "depth-l1-max", "speed-max", "speed-min", "equilibrium-rtol"):
        pl.add_argument("--" + k, type=float)
    gr = sub.add_parser("grids")
    gr.add_argument("--runs", nargs=3, required=True)
    m = gr.add_mutually_exclusive_group(required=True)
    m.add_argument("--ratio-min", type=float)
    m.add_argument("--ratio-max", type=float)
    gr.add_argument("--finest-max", type=float)
    rs = sub.add_parser("rest")
    rs.add_argument("--surface", type=float, required=True)
    rs.add_argument("--bowl-depth", type=float, required=True)
    rs.add_argument("--bowl-radius", type=float, required=True)
    rs.add_argument("--steps", type=int, required=True)
    rs.add_argument("--tol-eps", type=float, default=64.0)
    sm = sub.add_parser("same")
    sm.add_argument("--deck", required=True)
    sm.add_argument("--slope", type=float, required=True)
    sm.add_argument("--reference", required=True)
    mi = sub.add_parser("mirror")
    mi.add_argument("--reference", required=True)
    mi.add_argument("--map", choices=("flip_x", "swap_xy", "swap_flip"), required=True)
    mi.add_argument("--rtol", type=float, default=1e-9)
    a = p.parse_args()
    try:
        if a.mode == "plane":
            if not a.slope > 0.0 or (a.break_at and not a.break_at[1] > 0.0):
                raise Fail("slopes must be above 0")
            if a.end_band and not a.end_band[0] < a.end_band[1]:
                raise Fail("--end-band LO HI needs LO < HI")
            if a.break_at and a.rise_max is not None:
                raise Fail("--rise-max is not checked with --break (equilibrium only)")
            bounds = (a.storage_max, a.rise_max, a.end_band, a.depth_l1_max, a.speed_max,
                      a.speed_min, a.equilibrium_rtol)
            if all(b is None for b in bounds):
                raise Fail("plane needs at least one bound")
            errors = check_plane(a)
        elif a.mode == "grids":
            errors = check_grids(a)
        elif a.mode == "rest":
            errors = check_rest(a)
        elif a.mode == "same":
            errors = check_same(a)
        else:
            if not a.rtol > 0.0:
                raise Fail("--rtol must be above 0")
            errors = check_mirror(a)
    except Fail as e:
        print("FAIL:", e)
        sys.exit(1)
    except (OSError, ValueError, KeyError, IndexError) as e:
        print(f"FAIL: cannot read the run: {type(e).__name__}: {e}")
        sys.exit(1)
    if errors:
        for e in errors:
            print("FAIL:", e)
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
