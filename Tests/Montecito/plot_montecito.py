#!/usr/bin/env python3
"""Draw the Montecito figure (row PF-10): for each domain, the cells
inundated deeper than 0.5 m in a run and on the map of Kean et al. (2019),
and the peak-depth points coloured by model minus observed depth.

    plot_montecito.py --case <case> --data <data> \\
        --runs Montecito:<run> SanYsidro:<run> Romero:<run> [--out file.png]

Without --out it writes Docs/sphinx_doc/figures/montecito.png. Needs
matplotlib besides what compare_montecito.py needs.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import compare_montecito as C  # noqa: E402
import montecito_lib as L  # noqa: E402
import prepare_montecito as P  # noqa: E402

TITLES = {"Montecito": "Montecito Creek", "SanYsidro": "San Ysidro and Oak Creeks",
          "Romero": "Romero and Buena Vista Creeks"}


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--case", required=True)
    p.add_argument("--data", required=True)
    p.add_argument("--runs", nargs="+", required=True, help="domain:run folder, one per domain")
    p.add_argument("--label", default="run B (FLO-2D expert values)")
    p.add_argument("--out", default=str(HERE.parents[1] / "Docs" / "sphinx_doc" / "figures" / "montecito.png"))
    a = p.parse_args()
    runs = {}
    for r in a.runs:
        name, _, folder = r.partition(":")
        if name not in P.GROUPS or not folder:
            sys.exit(f"plot_montecito.py: --runs takes domain:folder with domain one of {list(P.GROUPS)}, got {r}")
        if name in runs:
            sys.exit(f"plot_montecito.py: --runs gives {name} twice")
        runs[name] = Path(folder)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch
    fig, axs = plt.subplots(1, len(runs), figsize=(5.2 * len(runs), 8.2), squeeze=False)
    cls = ListedColormap(["#4a7fb5", "#e08a3c", "#9a9a9a"])  # both, model only, map only
    for ax, (name, run) in zip(axs[0], runs.items()):
        s = C.score(Path(a.case), Path(a.data), name, run)
        g = s["grids"]
        b = g["bed"]
        gy, gx = np.gradient(b, P.CELL)
        ax.imshow(-gx - gy, extent=g["extent"], cmap="gray", vmin=-1.5, vmax=1.5)
        sim = (g["depth"] > L.DEPTH_THRESHOLD) & g["scored"]
        obs = g["observed"] & g["scored"]
        k = np.full(b.shape, np.nan)
        k[sim & obs] = 0
        k[sim & ~obs] = 1
        k[~sim & obs] = 2
        ax.imshow(k, extent=g["extent"], cmap=cls, vmin=-0.5, vmax=2.5, alpha=0.75,
                  interpolation="nearest")
        sc = ax.scatter(g["px"], g["py"], c=g["dmod"] - g["dobs"], cmap="RdBu_r", vmin=-3, vmax=3,
                        s=14, edgecolors="k", linewidths=0.3)
        rows, cols = np.nonzero(g["scored"])
        x0, _, _, y1 = g["extent"]
        ax.set_xlim(x0 + cols.min() * P.CELL - 100, x0 + (cols.max() + 1) * P.CELL + 100)
        ax.set_ylim(y1 - (rows.max() + 1) * P.CELL - 100, y1 - rows.min() * P.CELL + 100)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(f"{TITLES[name]}\nthreat score {s['ts']:.3f}, Cm {s['cm2']:.3f} "
                     f"(Table 2 weights)", fontsize=10)
    axs[0][0].legend(handles=[Patch(color="#4a7fb5", label="inundated in both"),
                              Patch(color="#e08a3c", label="model only"),
                              Patch(color="#9a9a9a", label="map only")],
                     loc="lower left", fontsize=8, framealpha=0.9)
    fig.colorbar(sc, ax=axs[0].tolist(), shrink=0.5, label="peak depth, model minus observed (m)")
    fig.suptitle(f"Montecito, 9 January 2018: {a.label}, peak depth > 0.5 m after 2 h", fontsize=12)
    fig.savefig(a.out, dpi=90, bbox_inches="tight")
    print(f"plot_montecito.py: wrote {a.out}")


if __name__ == "__main__":
    main()
