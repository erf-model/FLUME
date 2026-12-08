"""A FLUME plotfile (AMReX format, one level) read into numpy arrays.

A FLARE fire plotfile (erf.fire.plot_file) has the same layout: one level,
one cell in z, its region's position in the Header; `kind` names it in
messages.

The text Header gives the variables, the time and the domain; Level_0/Cell_H
gives each box's data file and offset; each box is a FAB of 4- or 8-byte
reals, x fastest, one cell in z.
"""
import re

import numpy as np

from .grid import PrepError

BOX = re.compile(r"\(\((-?\d+),(-?\d+),(-?\d+)\) \((-?\d+),(-?\d+),(-?\d+)\) \(0,0,0\)\)")
FAB = re.compile(rb"FAB \(\((\d+), \(([\d ]+)\)\),\((\d+), \(([\d ]+)\)\)\)"
                 rb"\(\((-?\d+),(-?\d+),(-?\d+)\) \((-?\d+),(-?\d+),(-?\d+)\) "
                 rb"\((-?\d+),(-?\d+),(-?\d+)\)\) (\d+)\n")


def read(path, kind="FLUME", only=None):
    """Header fields and {variable: array [j, i] from the south-west}.

    `only`, a list of names, keeps just those variables in memory (a FLARE
    fire plotfile holds about 22); a name not in the plotfile is left out.
    """
    try:
        lines = (path / "Header").read_text().splitlines()
        nv = int(lines[1])
        names = [s.strip() for s in lines[2:2 + nv]]
        k = 2 + nv
        head = {"time": float(lines[k + 1]), "finest_level": int(lines[k + 2]),
                "prob_lo": [float(v) for v in lines[k + 3].split()],
                "prob_hi": [float(v) for v in lines[k + 4].split()]}
        m = BOX.search(lines[k + 6])
        cell_h = (path / "Level_0" / "Cell_H").read_text().splitlines()
    except (OSError, ValueError, IndexError) as e:
        raise PrepError(f"{path}: not a {kind} plotfile ({e})")
    if not m or head["finest_level"] != 0:
        raise PrepError(f"{path}: not a one-level {kind} plotfile")
    lo = [int(v) for v in m.groups()[:3]]
    hi = [int(v) for v in m.groups()[3:]]
    if lo[2] != 0 or hi[2] != 0 or hi[0] < lo[0] or hi[1] < lo[1]:
        raise PrepError(f"{path}: the domain {lo} {hi} is not one cell in z")
    ni, nj = hi[0] - lo[0] + 1, hi[1] - lo[1] + 1
    try:
        fabs = [(s.split()[1], int(s.split()[2])) for s in cell_h if s.startswith("FabOnDisk: ")]
    except (IndexError, ValueError):
        raise PrepError(f"{path / 'Level_0' / 'Cell_H'}: a FabOnDisk line without a file "
                        f"and an offset")
    if any(offset < 0 for _, offset in fabs):
        raise PrepError(f"{path / 'Level_0' / 'Cell_H'}: a FabOnDisk line with a negative offset")
    if [c.strip() for c in cell_h[:1]] != ["1"]:
        raise PrepError(f"{path / 'Level_0' / 'Cell_H'}: VisMF header version "
                        f"{cell_h[0] if cell_h else 'missing'}, not 1 (FAB headers in the data)")
    keep = [k for k, n in enumerate(names) if only is None or n in only]
    a = np.zeros((len(keep), nj, ni))
    seen = np.zeros((nj, ni), dtype=int)
    sizes = set()
    for name, offset in fabs:
        try:
            f = open(path / "Level_0" / name, "rb")
        except OSError as e:
            raise PrepError(f"{path / 'Level_0' / name}: cannot be read ({e})")
        with f:
            f.seek(offset)
            h = FAB.fullmatch(f.readline())
            if not h:
                raise PrepError(f"{path / 'Level_0' / name}: cannot read a FAB header")
            size = int(h.group(3))
            order = [int(v) for v in h.group(4).split()]
            if size not in (4, 8) or order not in (list(range(size, 0, -1)),
                                                   list(range(1, size + 1))):
                raise PrepError(f"{path / 'Level_0' / name}: unknown real format")
            blo = [int(h.group(c)) for c in (5, 6, 7)]
            bhi = [int(h.group(c)) for c in (8, 9, 10)]
            if (blo[2] != 0 or bhi[2] != 0 or any(h.group(c) != b"0" for c in (11, 12, 13))
                    or not all(lo[d] <= blo[d] <= bhi[d] <= hi[d] for d in (0, 1))):
                raise PrepError(f"{path / 'Level_0' / name}: box {blo} {bhi} is not a box "
                                f"of cells inside the domain")
            nc = int(h.group(14))
            bi, bj = bhi[0] - blo[0] + 1, bhi[1] - blo[1] + 1
            raw = f.read(bi * bj * nc * size)
            if len(raw) != bi * bj * nc * size or nc != nv:
                raise PrepError(f"{path / 'Level_0' / name}: box {blo} {bhi} cut short")
            sizes.add(size)
            dtype = ("<" if order[0] == size else ">") + ("f8" if size == 8 else "f4")
            v = np.frombuffer(raw, dtype=dtype).reshape(nc, bj, bi)
            sj = slice(blo[1] - lo[1], bhi[1] - lo[1] + 1)
            si = slice(blo[0] - lo[0], bhi[0] - lo[0] + 1)
            a[:, sj, si] = v[keep]
            seen[sj, si] += 1
    if (seen != 1).any():
        raise PrepError(f"{path}: the boxes do not cover the domain once "
                        f"({int((seen == 0).sum())} cells missed, {int((seen > 1).sum())} "
                        f"read twice)")
    if len(sizes) != 1:
        raise PrepError(f"{path}: boxes of {sorted(sizes)} byte reals; one build writes "
                        f"one size")
    head["shape"] = (nj, ni)
    head["real_size"] = sizes.pop()      # 4 from a FLUME built in single precision
    return head, dict(zip([names[k] for k in keep], a))
