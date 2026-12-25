#!/usr/bin/env python3
"""Compare the soil stores of a FLUME plotfile with the grids of prepare_soil_start.py.

    check_soil_start.py PREFIX DIR first|last --tol MM [--film]

first: the first plotfile (step 0) holds soil_initial.asc and
soil_lower_initial.asc of DIR in every cell. last: the last plotfile does,
with the water on the surface (what the lower store returned in the last
step) counted with the lower store, as the tool does. With --film every cell
must have such water; without it each grid must hold four values or more.
The grids must be above 0, so an empty run cannot pass.
"""
import argparse
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import check_plotfile as cp  # noqa: E402


def main():
    p = argparse.ArgumentParser()
    p.add_argument("prefix")
    p.add_argument("dir", type=Path)
    p.add_argument("which", choices=("first", "last"))
    p.add_argument("--tol", type=float, required=True)
    p.add_argument("--film", action="store_true")
    a = p.parse_args()
    found = sorted(d for d in Path(".").iterdir()
                   if d.is_dir() and re.fullmatch(re.escape(a.prefix) + r"\d{5,}", d.name))
    if not found:
        sys.exit(f"FAIL: no plotfile {a.prefix}NNNNN")
    f = found[0 if a.which == "first" else -1]
    names = cp.read_header(f / "Header")["vars"]
    ix = {n: names.index(n) for n in ("depth", "soil_storage", "lower_storage")}
    _, cells, _ = cp.read_plotfile(f, names)
    worst = 0.0
    if a.film and not min(v[ix["depth"]] for v in cells.values()) * 1.0e3 > 10 * a.tol:
        sys.exit("FAIL: a cell has no returned water on the surface, not a test of it")
    for name, field in (("soil_initial.asc", "soil_storage"),
                        ("soil_lower_initial.asc", "lower_storage")):
        rows = [[float(v) for v in line.split()]
                for line in (a.dir / name).read_text().splitlines()[5:]]
        flat = [v for r in rows for v in r]
        if len(flat) != len(cells) or min(flat) <= 0.0 or (len(set(flat)) < 4 and not a.film):
            sys.exit(f"FAIL: {name}: {len(flat)} values from {min(flat)}, not a test")
        for (i, j), v in cells.items():
            have = v[ix[field]]
            if field == "lower_storage" and a.which == "last":
                have += v[ix["depth"]]
            e = abs(have * 1.0e3 - rows[len(rows) - 1 - j][i])
            worst = max(worst, e)
            if not e <= a.tol:
                sys.exit(f"FAIL: {f.name} cell ({i}, {j}): {field} {have * 1.0e3!r} mm, "
                         f"{name} {rows[len(rows) - 1 - j][i]!r} mm (tol {a.tol:g})")
    print(f"PASS: {f.name}: both stores of {len(cells)} cells, largest difference "
          f"{worst:.3g} mm")


if __name__ == "__main__":
    main()
