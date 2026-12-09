#!/usr/bin/env python3
"""Check FLUME runs with a suspended sediment (flume.sediment.*) against
closed forms.

    check_sediment.py <prefix> [checks] [--n-plotfiles N] [--tol-eps K]

Every plotfile <prefix><step> in the directory is read (at least N), and
sediment_balance.txt. The plotfiles must hold concentration and bed_change.
The answers are computed here from the keys given on the command line, not
from the run. Tolerances are K epsilons of the precision of the run (from
the header of sediment_balance.txt) times the size of the number compared
and the number of steps, unless a check says otherwise.

Always: the residual of sediment_balance.txt stays within K eps n (the
largest volume of its lines), and is 0 at step 0.

--settling H C0 OMEGA M P
    Still water of depth H everywhere, closed, with no erosion, from c = C0.
    With a = 2 OMEGA / H the concentration is
        c(t) = C0 exp(-a t)                          (M = 0)
        c / (1 - 2c) = C0 / (1 - 2 C0) exp(-a t)     (M = 1)
    (D = OMEGA (1 - 2c)^M 2c, 2c <= 1 - P). For M = 0 the update of FLUME is
    exact; for M = 1 it holds the rate of a step, and the error is first
    order in the step: the bound is the largest step times the time times
    the largest |c''| of the closed form. The suspended volume of each line
    of the log, and concentration and bed_change = (C0 - c) H / (1 - P) in
    every cell of every plotfile, are checked.

--equilibrium OMEGA M PHI THETA_C D S
    Uniform flow that has reached its steady state, with Manning
    coefficient --manning N. In every cell of the last plotfile, from its
    depth h and discharge q: theta = N^2 |u|^2 / (h^(1/3) S D),
    E = PHI (theta - THETA_C) |u| D^-0.2 / h, and the concentration must be
    c = E / (2 OMEGA) (M = 0) or (1 - sqrt(1 - 4 E / OMEGA)) / 4 (M = 1),
    within --rtol (default 1e-9) or, if larger, K eps q / (dx k h): the
    round-off of the transport of a step, about eps q c dt / dx, against
    the relaxation k c dt toward the equilibrium, k = D / hc. With --row-factors F0 F1 ..., PHI is
    multiplied by F_j in the cells of row j (from the south): the factors
    of the burn severity classes of a map with one class per row.

--uniform C0
    No erosion and no settling: in every plotfile every cell deeper than
    --dry (default 1e-6 m) holds concentration C0.

--still P
    No velocity: water at rest over any bed with bed_change = 1. In every
    plotfile the surface stays that of the first plotfile in every wet cell
    and the discharge 0 (both within K eps n times the depth), and every
    cell keeps its sediment: c h + (1 - P) bed_change = c0 h0 of the first
    plotfile.

--bounds C0
    Every cell of every plotfile holds 0 <= concentration <= C0 (plus K eps
    n C0): with no erosion the sediment only moves, and a cell takes the
    concentration of the cells its water comes from.

--expect-out V
    The column out of the last line of sediment_balance.txt is at least V,
    m3: sediment left through the edge of the domain.

--conserve P
    Closed domain: the sediment in the water plus (1 - P) times bed_change,
    summed over the cells of each plotfile, stays that of the first, within
    K eps n times the largest sum of the sediment in the water and
    (1 - P) |bed_change|.
"""
import argparse
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import check_plotfile as cp  # noqa: E402


def fail(msg):
    sys.exit(f"FAIL: {msg}")


def read_cells(plotfile):
    """Header and {(i, j): {variable: value}} of a plotfile."""
    h = cp.read_header(plotfile / "Header")
    _, fab_on_disk = cp.read_cell_h(plotfile / "Level_0" / "Cell_H")
    cells, _ = cp.read_cell_data(plotfile / "Level_0", fab_on_disk)
    nx, ny = h["domain_hi"][0] + 1, h["domain_hi"][1] + 1
    if len(cells) != nx * ny:
        fail(f"{plotfile}: {len(cells)} cells, expected {nx * ny}")
    for v in ("concentration", "bed_change"):
        if v not in h["vars"]:
            fail(f"{plotfile} holds no {v}: {h['vars']}")
    return h, {c: dict(zip(h["vars"], v)) for c, v in cells.items()}


def cell_area(h):
    nx, ny = h["domain_hi"][0] + 1, h["domain_hi"][1] + 1
    return ((h["prob_hi"][0] - h["prob_lo"][0]) / nx) * ((h["prob_hi"][1] - h["prob_lo"][1]) / ny)


def read_balance(path="sediment_balance.txt"):
    """Epsilon of the run and the rows [step, time, suspended, from_bed, out,
    residual] of sediment_balance.txt."""
    eps, rows = None, []
    for line in Path(path).read_text().splitlines():
        if line.startswith("# epsilon"):
            eps = float(line.split()[2])
        elif line.strip() and not line.startswith("#"):
            rows.append([float(x) for x in line.split()])
    if eps is None or not rows:
        fail(f"{path}: no epsilon line or no data")
    if any(len(r) != 6 for r in rows):
        fail(f"{path}: a line without 6 columns")
    return eps, rows


def settling(t, c0, a, m, por):
    """Closed form of still-water settling from c0 at the rate a = 2 omega / h.
    Above 2c = 1 - P the deposition is omega P^M (1 - P): a straight line down
    to 2c = 1 - P, then the law below the cap."""
    c_cap = 0.5 * (1.0 - por)
    if c0 > c_cap:
        slope = 0.5 * a * por ** m * (1.0 - por)
        t_cap = (c0 - c_cap) / slope
        if t <= t_cap:
            return c0 - slope * t
        c0, t = c_cap, t - t_cap
    if m == 0:
        return c0 * math.exp(-a * t)
    r = c0 / (1.0 - 2.0 * c0) * math.exp(-a * t)
    return r / (1.0 + 2.0 * r)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("prefix")
    p.add_argument("--n-plotfiles", type=int, default=1)
    p.add_argument("--tol-eps", type=float, default=64.0)
    p.add_argument("--dry", type=float, default=1.0e-6)
    p.add_argument("--rtol", type=float, default=1.0e-9)
    p.add_argument("--manning", type=float, default=None)
    p.add_argument("--row-factors", nargs="+", type=float, default=None)
    p.add_argument("--settling", nargs=5, type=float, metavar=("H", "C0", "OMEGA", "M", "P"))
    p.add_argument("--equilibrium", nargs=6, type=float,
                   metavar=("OMEGA", "M", "PHI", "THETA_C", "D", "S"))
    p.add_argument("--uniform", type=float, metavar="C0")
    p.add_argument("--sheet", nargs=7, type=float,
                   metavar=("OMEGA", "M", "PHI", "THETA_C", "D", "S", "P"))
    p.add_argument("--still", type=float, metavar="P")
    p.add_argument("--conserve", type=float, metavar="P")
    p.add_argument("--bounds", type=float, metavar="C0")
    p.add_argument("--expect-out", type=float, metavar="V")
    a = p.parse_args()

    eps, rows = read_balance()
    files = cp.plotfile_dirs(a.prefix)
    if len(files) < a.n_plotfiles:
        fail(f"{len(files)} plotfile(s) {a.prefix}*, expected at least {a.n_plotfiles}")
    k = a.tol_eps

    # The balance of the log.
    if rows[0][5] != 0.0:
        fail(f"the residual of step 0 is {rows[0][5]!r}, not 0")
    scale = max(max(abs(x) for x in r[2:5]) for r in rows)
    worst = 0.0
    for r in rows:
        bound = k * eps * max(r[0], 1.0) * scale
        if not abs(r[5]) <= bound:
            fail(f"sediment_balance.txt step {r[0]:.0f}: residual {r[5]:.3e} m3 above {bound:.3e}")
        worst = max(worst, abs(r[5]) / (eps * max(r[0], 1.0) * scale) if scale > 0 else 0.0)
    print(f"PASS: sediment balance: {len(rows)} lines, largest residual {worst:.2f} eps n V")

    if a.expect_out is not None:
        if not rows[-1][4] >= a.expect_out:
            fail(f"sediment_balance.txt: out {rows[-1][4]!r} m3 at the end, expected at least"
                 f" {a.expect_out}")
        print(f"PASS: {rows[-1][4]:.6g} m3 of sediment left through the edge (at least"
              f" {a.expect_out})")

    first = read_cells(files[0])
    if a.settling:
        hd, c0, omega, m, por = a.settling
        if m not in (0.0, 1.0):
            fail("--settling takes M = 0 or 1")
        rate = 2.0 * omega / hd
        h0 = first[0]
        n_cells = len(first[1])
        area = cell_area(h0)
        # The largest step from the log and the bound of a first-order
        # update (M = 1): dt T max|c''|.
        dt = max((b[1] - x[1]) / (b[0] - x[0]) for x, b in zip(rows, rows[1:]))
        t_end = rows[-1][1]
        cpp = 0.0
        if m == 1.0:
            hstep = 1.0e-3 / rate
            for i in range(1, 2001):
                t = t_end * i / 2001
                cpp = max(cpp, abs(settling(t + hstep, c0, rate, m, por) - 2 * settling(t, c0, rate, m, por)
                                   + settling(t - hstep, c0, rate, m, por)) / hstep ** 2)
        for r in rows:
            want_c = settling(r[1], c0, rate, m, por)
            want = want_c * hd * area * n_cells
            tol = k * eps * max(r[0], 1.0) * c0 * hd * area * n_cells
            if m == 1.0:
                tol += dt * r[1] * cpp * hd * area * n_cells
            if not abs(r[2] - want) <= tol:
                fail(f"step {r[0]:.0f}, t = {r[1]}: suspended {r[2]!r} m3, closed form {want!r}"
                     f" (difference {r[2] - want:.3e}, allowed {tol:.3e})")
        print(f"PASS: suspended volume of {len(rows)} lines follows the closed form (M = {m:g})")
        for f in files:
            h, cells = read_cells(f)
            want_c = settling(h["time"], c0, rate, m, por)
            tol_c = k * eps * max(h["step"], 1) * c0 + (dt * h["time"] * cpp if m == 1.0 else 0.0)
            for ij, v in cells.items():
                if not abs(v["concentration"] - want_c) <= tol_c:
                    fail(f"{f.name} cell {ij}: concentration {v['concentration']!r}, closed form"
                         f" {want_c!r}")
                want_b = (c0 - want_c) * hd / (1.0 - por)
                if not abs(v["bed_change"] - want_b) <= tol_c * hd / (1.0 - por):
                    fail(f"{f.name} cell {ij}: bed_change {v['bed_change']!r}, closed form"
                         f" {want_b!r}")
        print(f"PASS: concentration and bed_change of {len(files)} plotfile(s), every cell")

    if a.equilibrium:
        omega, m, phi, theta_c, d, s = a.equilibrium
        if a.manning is None:
            fail("--equilibrium needs --manning N")
        n = a.manning
        h, cells = read_cells(files[-1])
        worst = 0.0
        ny = h["domain_hi"][1] + 1
        dx = min((h["prob_hi"][0] - h["prob_lo"][0]) / (h["domain_hi"][0] + 1),
                 (h["prob_hi"][1] - h["prob_lo"][1]) / ny)
        if a.row_factors is not None and len(a.row_factors) != ny:
            fail(f"--row-factors needs {ny} factors, one per row")
        for ij, v in cells.items():
            f_row = a.row_factors[ij[1]] if a.row_factors is not None else 1.0
            dep = v["depth"]
            u2 = (v["discharge_x"] ** 2 + v["discharge_y"] ** 2) / dep ** 2
            theta = n * n * u2 / (dep ** (1.0 / 3.0) * s * d)
            e = phi * f_row * max(theta - theta_c, 0.0) * math.sqrt(u2) * d ** -0.2 / dep
            if m == 1.0 and not 4.0 * e <= omega:
                fail(f"{files[-1].name} cell {ij}: E {e:.6g} m/s above omega / 4: no equilibrium"
                     " below the cap for M = 1")
            want = e / (2.0 * omega) if m == 0.0 else (1.0 - math.sqrt(1.0 - 4.0 * e / omega)) / 4.0
            got = v["concentration"]
            rate = 2.0 * omega * (1.0 - 2.0 * want) ** m / dep
            q = math.hypot(v["discharge_x"], v["discharge_y"])
            rtol = max(a.rtol, k * eps * q / (dx * rate * dep))
            if want <= 0.0 or not abs(got - want) <= rtol * want:
                fail(f"{files[-1].name} cell {ij}: concentration {got!r}, equilibrium {want!r}"
                     f" (theta {theta:.6g}, E {e:.6g} m/s)")
            worst = max(worst, abs(got - want) / want)
        print(f"PASS: equilibrium concentration in every cell of {files[-1].name}, largest relative"
              f" difference {worst:.2e} (allowed {a.rtol:g})")

    if a.sheet:
        omega, m, phi, theta_c, d, s_rel, por = a.sheet
        if a.manning is None:
            fail("--sheet needs --manning N")
        n, g = a.manning, 9.81
        h1, c1 = first
        v0 = next(iter(c1.values()))
        dep, hc, qx = v0["depth"], v0["concentration"] * v0["depth"], v0["discharge_x"]
        if any(abs(v["depth"] - dep) > 0.0 or abs(v["discharge_y"]) > 0.0 for v in c1.values()):
            fail(f"{files[0].name}: --sheet needs a uniform start with no discharge along y")
        steps = [r[0] for r in rows]
        if steps != [float(i) for i in range(len(rows))]:
            fail("--sheet needs a line of the log every step (flume.log_int = 1)")

        def rates(dh, dhc, q):
            u = q / dh
            theta = n * n * u * u / (dh ** (1.0 / 3.0) * s_rel * d)
            e = phi * (theta - theta_c) * abs(u) * d ** -0.2 / dh if theta > theta_c else 0.0
            ca = min(2.0 * dhc / dh, 1.0 - por)
            x = e - omega * (1.0 - ca) ** m * ca
            return x / (1.0 - por), x

        # Each step: the implicit Manning friction of FLUME at the depth of
        # the start of the step, then the exchange at the discharge it
        # leaves, integrated by RK4 in 4000 parts.
        for r0, r1 in zip(rows, rows[1:]):
            dt = r1[1] - r0[1]
            stiff = 4.0 * dt * g * n * n * abs(qx) / (dep * dep * dep ** (1.0 / 3.0))
            qx *= 2.0 / (1.0 + math.sqrt(1.0 + stiff))
            t = dt / 4000
            for _ in range(4000):
                k1 = rates(dep, hc, qx)
                k2 = rates(dep + 0.5 * t * k1[0], hc + 0.5 * t * k1[1], qx)
                k3 = rates(dep + 0.5 * t * k2[0], hc + 0.5 * t * k2[1], qx)
                k4 = rates(dep + t * k3[0], hc + t * k3[1], qx)
                dep += t / 6.0 * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
                hc += t / 6.0 * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
        h, cells = read_cells(files[-1])
        if h["step"] != int(rows[-1][0]):
            fail(f"{files[-1].name} is not at the last line of the log")
        want = {"depth": dep, "concentration": hc / dep, "discharge_x": qx,
                "bed_change": (v0["depth"] - dep)}
        worst = 0.0
        for ij, v in cells.items():
            for key, w in want.items():
                diff = abs(v[key] - w)
                if not diff <= a.rtol * abs(w):
                    fail(f"{files[-1].name} cell {ij}: {key} {v[key]!r}, reference {w!r}"
                         f" (relative difference {diff / abs(w):.3e}, allowed {a.rtol:g})")
                worst = max(worst, diff / abs(w))
        print(f"PASS: eroding sheet: depth {dep:.6g} m, concentration {hc / dep:.6g}, discharge"
              f" {qx:.6g} m2/s and bed change in every cell of {files[-1].name}, largest relative"
              f" difference {worst:.2e}")

    if a.uniform is not None:
        c0 = a.uniform
        worst, wet = 0.0, 0
        for f in files:
            h, cells = read_cells(f)
            tol = k * eps * max(h["step"], 1) * c0
            for ij, v in cells.items():
                if v["depth"] <= a.dry:
                    continue
                wet += 1
                d = abs(v["concentration"] - c0)
                if not d <= tol:
                    fail(f"{f.name} cell {ij}: concentration {v['concentration']!r}, not {c0}"
                         f" (difference {d:.3e}, allowed {tol:.3e})")
                worst = max(worst, d / (eps * max(h["step"], 1) * c0))
        if wet == 0:
            fail("--uniform: no wet cell in any plotfile")
        print(f"PASS: concentration {c0} in {wet} wet cell(s) of {len(files)} plotfile(s), largest"
              f" difference {worst:.2f} eps n c0")

    if a.still is not None:
        por = a.still
        _, c1 = first
        for f in files[1:]:
            h, cells = read_cells(f)
            n = max(h["step"], 1)
            for ij, v in cells.items():
                v0 = c1[ij]
                if v0["depth"] <= a.dry:
                    continue
                tol = k * eps * n * max(v0["depth"], abs(v0["surface_elevation"]))
                if not abs(v["surface_elevation"] - v0["surface_elevation"]) <= tol:
                    fail(f"{f.name} cell {ij}: surface {v['surface_elevation']!r}, at the start"
                         f" {v0['surface_elevation']!r}")
                for q in ("discharge_x", "discharge_y"):
                    if not abs(v[q]) <= tol:
                        fail(f"{f.name} cell {ij}: {q} {v[q]!r}, not 0")
                held = v["concentration"] * v["depth"] + (1.0 - por) * v["bed_change"]
                want = v0["concentration"] * v0["depth"]
                if not abs(held - want) <= k * eps * n * max(want, eps):
                    fail(f"{f.name} cell {ij}: c h + (1 - p) bed_change = {held!r}, at the start"
                         f" {want!r}")
                if v["bed_change"] < 0.0:
                    fail(f"{f.name} cell {ij}: bed_change {v['bed_change']!r} below 0 in still water")
        print(f"PASS: still water: surface, zero discharge and the sediment of each cell held in"
              f" {len(files) - 1} plotfile(s)")

    if a.bounds is not None:
        c0 = a.bounds
        lo = hi = None
        for f in files:
            h, cells = read_cells(f)
            tol = k * eps * max(h["step"], 1) * c0
            for ij, v in cells.items():
                c = v["concentration"]
                if not (c >= 0.0 and c <= c0 + tol):
                    fail(f"{f.name} cell {ij}: concentration {c!r} outside [0, {c0}]")
                lo = c if lo is None else min(lo, c)
                hi = c if hi is None else max(hi, c)
        print(f"PASS: concentration within [0, {c0}] in {len(files)} plotfile(s): {lo!r} to {hi!r}")

    if a.conserve is not None:
        por = a.conserve
        totals = []
        for f in files:
            h, cells = read_cells(f)
            ar = cell_area(h)
            totals.append((f.name, h["step"], ar * math.fsum(v["concentration"] * v["depth"]
                                                       + (1.0 - por) * v["bed_change"]
                                                       for v in cells.values()),
                           ar * math.fsum(v["concentration"] * v["depth"]
                                    + (1.0 - por) * abs(v["bed_change"])
                                    for v in cells.values())))
        v0 = totals[0][2]
        # The scale: the most sediment in the water and in the bed changes.
        moved = max(t[3] for t in totals)
        for name, step, v, _ in totals:
            tol = k * eps * max(step, 1) * max(moved, eps)
            if not abs(v - v0) <= tol:
                fail(f"{name}: sediment in the water and the bed {v!r} m3, at the start {v0!r}")
        print(f"PASS: sediment in the water and the bed held over {len(files)} plotfile(s):"
              f" {v0!r} m3")


if __name__ == "__main__":
    main()
