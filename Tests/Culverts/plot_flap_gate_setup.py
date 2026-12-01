#!/usr/bin/env python3
"""Draw the basins of the flap-gate tests: Docs/sphinx_doc/figures/culvert_flap_gate.png.

    plot_flap_gate_setup.py [OUT.png]

Left: plan of inputs_basins with bed_basins.asc, 16 x 8 cells of 1 m, and
the culvert c from cell (2, 3) (end1) to cell (13, 5) (end2). Right: the
section through the two ends, with the starting levels of the shut tests
(low basin 2 m, high basin 3 m) and of the open tests (3 m and 2.5 m),
with the barrel of the run tests (floor 1 m, 0.1 m high; the one-step
tests use a barrel 5 m high).
Needs matplotlib.
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle

LOW, BANK, HIGH = "#d9c7a3", "#8c7a5b", "#c4ad80"
WATER, CULVERT, GATE = "#6fa8dc", "#444444", "#cc0000"
END1, END2 = (2, 3), (13, 5)          # cells of the two ends
INVERT, BARREL = 1.0, 0.1             # m, the barrel of the run tests


def bed(i):
    return 0.0 if i <= 8 else (8.0 if i <= 10 else 1.0)


def plan(ax):
    for i in range(16):
        c = LOW if i <= 8 else (BANK if i <= 10 else HIGH)
        ax.add_patch(Rectangle((i, 0), 1, 8, color=c, lw=0))
    for k in range(17):
        ax.plot([k, k], [0, 8], color="white", lw=0.5)
    for k in range(9):
        ax.plot([0, 16], [k, k], color="white", lw=0.5)
    (x1, y1), (x2, y2) = [(i + 0.5, j + 0.5) for i, j in (END1, END2)]
    ax.plot([x1, x2], [y1, y2], color=CULVERT, lw=3, ls="--")
    for (i, j), name in ((END1, "end1"), (END2, "end2")):
        ax.add_patch(Rectangle((i, j), 1, 1, fill=False, ec="black", lw=1.5))
        ax.annotate(name, (i + 0.5, j + 1.05), ha="center", va="bottom", fontsize=9)
    ax.plot([x2 - 0.45, x2 - 0.45], [y2 - 0.4, y2 + 0.4], color=GATE, lw=3)
    ax.text(4.5, 0.4, "low basin\nbed 0 m, 72 m$^2$", ha="center", fontsize=8)
    ax.text(10, 0.4, "bank\n8 m", ha="center", fontsize=8, color="white")
    ax.text(13.5, 0.4, "high basin\nbed 1 m, 40 m$^2$", ha="center", fontsize=8)
    ax.set_xlim(0, 16)
    ax.set_ylim(0, 8)
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title("Plan: inputs_basins, culvert c, flap gate (red) at end2", fontsize=9)


def section(ax, low, high, title, shut):
    xs = [0, 9, 9, 11, 11, 16]
    zs = [0, 0, 8, 8, 1, 1]
    ax.add_patch(Polygon([(0, -0.5)] + list(zip(xs, zs)) + [(16, -0.5)], color=LOW, lw=0))
    ax.add_patch(Rectangle((9, 0), 2, 8, color=BANK, lw=0))
    ax.add_patch(Rectangle((0, 0), 9, low, color=WATER, alpha=0.7, lw=0))
    ax.add_patch(Rectangle((11, 1), 5, high - 1, color=WATER, alpha=0.7, lw=0))
    ax.add_patch(Rectangle((2.5, INVERT), 11, BARREL, color=CULVERT, lw=0))
    ax.plot([13.5, 13.5], [INVERT - 0.15, INVERT + BARREL + 0.15], color=GATE, lw=3)
    ax.text(0.3, low + 0.15, f"$\\eta_1$ = {low:g} m", fontsize=8)
    ax.text(11.3, high + 0.15, f"$\\eta_2$ = {high:g} m", fontsize=8)
    if shut:
        ax.text(8, INVERT - 0.55, "$\\eta_2 > \\eta_1$: gate shut, nothing moves",
                ha="center", fontsize=8, color=GATE)
    else:
        ax.annotate("", xy=(13.2, INVERT + 0.5), xytext=(7, INVERT + 0.5),
                    arrowprops=dict(arrowstyle="->", lw=1.5))
        ax.text(8, INVERT - 0.55, "$\\eta_1 > \\eta_2$: gate open, flow end1 to end2",
                ha="center", fontsize=8)
    ax.set_xlim(0, 16)
    ax.set_ylim(-0.5, 4.5)
    ax.set_ylabel("z (m)")
    ax.set_title(title, fontsize=9)


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "culvert_flap_gate.png"
    fig = plt.figure(figsize=(11, 4.2))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.1, 1])
    plan(fig.add_subplot(gs[:, 0]))
    a = fig.add_subplot(gs[0, 1])
    section(a, 2.0, 3.0, "Section through the ends: levels of the gate_shut tests", True)
    a.tick_params(labelbottom=False)
    b = fig.add_subplot(gs[1, 1])
    section(b, 3.0, 2.5, "levels of the gate_open tests", False)
    b.set_xlabel("x (m), embankment z = 8 m cut off")
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    print(f"plot_flap_gate_setup: wrote {out}")


if __name__ == "__main__":
    main()
