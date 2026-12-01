#!/usr/bin/env python3
"""Digitise the measured outlet hydrographs of three runs from Fig. 2 of Zhang et al. (2020).

    digitise_fig2.py FIG2.jpg [--out measured_fig2.txt] [--check FILE]

FIG2.jpg is the image of Fig. 2 as embedded in the PDF of the paper
(Frontiers in Earth Science 8:305, doi:10.3389/feart.2020.00305, CC BY),
1500 x 1053 pixels, extracted without change with poppler's

    pdfimages -f 5 -l 5 -j feart-08-00305.pdf fig2

which writes fig2-000.jpg (MD5 0d538a69492192291ed9351dfa924642). The script reads the star markers, measured
values, of the three runs with the highest rain: B-77.43 (no buildings),
I-79.56 (in-line buildings) and S-73.35 (staggered buildings), over the left
part of the figure (0 to 500 s), and writes one line per marker: run, time
(s), runoff (mL/s).

How:

  * Axes: the pixel positions of the ticks of the image (x = 0, 200 and
    400 s at 126.5, 345 and 563.5; y = 0 and 120 mL/s at 933.5 and 16).
  * Markers: each colour (black, red, blue) is a mask; the legend markers of
    the figure are the templates. A template scores the share of its inner
    pixels that are inked, less 0.8 times the share of a ring 2 to 3 pixels
    outside it that is inked (a larger marker inks that ring). The best
    match of any template of the colour is taken, its pixels removed from
    the mask, and the search repeated while the best score is at least 0.6.
    A star overlapped by a marker of another shape is found this way; one of
    the same colour may not be.
  * Three rules, from a check of every star by eye at three to four times
    the size: after 100 s a star below 80 mL/s is a square, circle or
    triangle of the same colour taken for a star (every run is above
    83 mL/s there), and is dropped; two red stars hidden behind blue stars,
    at 74 and 90 s, are added by hand (ADDED below); a black mark at 31 s
    and 10 mL/s, under red and blue marks and 1 s from a clear black star
    at 21 mL/s, is dropped (REMOVED below).

Without --out the points are printed. With --check FILE the script fails
unless FILE holds the same points to the digits written. Needs numpy,
scipy and Pillow.
"""
import argparse
import sys

import numpy as np
from PIL import Image
from scipy import ndimage
from scipy.signal import fftconvolve

RUNS = ("B-77.43", "I-79.56", "S-73.35")
COLOUR = {"B-77.43": "k", "I-79.56": "r", "S-73.35": "b"}
LEGEND_ROW = {"B-77.43": 310, "I-79.56": 530, "S-73.35": 749}  # pixel rows
OTHERS = {"k": (145, 200, 255), "r": (365, 419, 475), "b": (583, 639, 694)}  # other shapes
ADDED = [("I-79.56", 207, 375), ("I-79.56", 225, 328)]  # (run, px, py), checked by eye
REMOVED = [("B-77.43", 30.7)]  # (run, time s), checked by eye
T_SPLIT, Q_MIN = 100.0, 80.0


def x_of(px):
    return (px - 126.5) / 1.0925  # s, left part of the broken axis


def y_of(py):
    return (933.5 - py) / 7.6458  # mL/s


def masks(a):
    r, g, b = a[..., 0], a[..., 1], a[..., 2]
    return {"k": (r + g + b < 330) & (abs(r - b) < 70) & (abs(r - g) < 70),
            "r": (r > 130) & (g < 130) & (b < 130) & (r - g > 60),
            "b": (b > 130) & (r < 130) & (b - r > 60)}


def template(m, row):
    win = m[row - 15:row + 16, 1060:1100].astype(float)
    cy, cx = ndimage.center_of_mass(win)
    cy, cx = int(round(row - 15 + cy)), int(round(1060 + cx))
    t = m[cy - 12:cy + 13, cx - 12:cx + 13]
    core = ndimage.binary_erosion(t).astype(float)
    ring = (ndimage.binary_dilation(t, iterations=3) & ~ndimage.binary_dilation(t, iterations=1)).astype(float)
    return t, core, ring


def digitise(path):
    a = np.asarray(Image.open(path).convert("RGB")).astype(float)
    if a.shape[:2] != (1053, 1500):
        sys.exit(f"FAIL: {path} is {a.shape[1]} x {a.shape[0]} pixels, expected 1500 x 1053")
    mk = masks(a)
    h, w = a.shape[:2]
    yy, xx = np.mgrid[0:h, 0:w]
    plot = (xx > 133) & (xx < 680) & (yy < 929)  # inside the axes, left of the break
    pts = []
    for run in RUNS:
        c = COLOUR[run]
        rows = [LEGEND_ROW[run]] + list(OTHERS[c])
        tpl = [template(mk[c], r) for r in rows]
        m = (mk[c] & plot).astype(float)

        def score(sub):
            return [fftconvolve(sub, core[::-1, ::-1], mode="same") / core.sum()
                    - 0.8 * fftconvolve(sub, ring[::-1, ::-1], mode="same") / ring.sum()
                    for _, core, ring in tpl]

        s = score(m)
        while True:
            k = int(np.argmax([v.max() for v in s]))
            py, px = np.unravel_index(np.argmax(s[k]), s[k].shape)
            if s[k][py, px] < 0.6:
                break
            t = tpl[k][0]
            y0, x0 = py - 12, px - 12
            m[y0:y0 + 25, x0:x0 + 25] *= 1 - ndimage.binary_dilation(t, iterations=1)
            ys, ye, xs, xe = max(0, y0 - 30), min(h, y0 + 55), max(0, x0 - 30), min(w, x0 + 55)
            loc = score(m[ys:ye, xs:xe])
            for kk in range(len(tpl)):
                s[kk][ys:ye, xs:xe] = loc[kk]
            if k == 0:  # the star of this run
                pts.append((run, int(px), int(py)))
    pts += ADDED
    out = []
    for run, px, py in pts:
        t, q = x_of(px), y_of(py)
        if t > T_SPLIT and q < Q_MIN:
            continue
        if (run, round(t, 1)) in REMOVED:
            continue
        out.append((run, round(t, 1), round(q, 2)))
    return sorted(out, key=lambda p: (RUNS.index(p[0]), p[1]))


def text(pts):
    lines = ["# Zhang et al. (2020), Front. Earth Sci. 8:305, Fig. 2: measured outlet runoff,",
             "# star markers, 0 to 500 s, digitised by digitise_fig2.py (CC BY).",
             "# run time_s runoff_mL_per_s"]
    lines += [f"{r} {t:.1f} {q:.2f}" for r, t, q in pts]
    return "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("image")
    ap.add_argument("--out")
    ap.add_argument("--check")
    a = ap.parse_args()
    pts = digitise(a.image)
    body = text(pts)
    if a.out:
        open(a.out, "w").write(body)
        print(f"Wrote {len(pts)} points to {a.out}")
    elif not a.check:
        sys.stdout.write(body)
    if a.check:
        if open(a.check).read() != body:
            sys.exit(f"FAIL: {a.check} differs from the points digitised from {a.image}")
        print(f"{a.check} holds the {len(pts)} points digitised from {a.image}")


if __name__ == "__main__":
    main()
