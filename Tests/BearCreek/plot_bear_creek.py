#!/usr/bin/env python3
"""Draw the figure of the Bear Creek case from its runs (README.md).

    plot_bear_creek.py --case DIR --runs DIR [DIR ...] [--out FILE]

--case and --runs as for compare_bear_creek.py. Writes FILE (default
Docs/sphinx_doc/figures/bear_creek.png, or bear_creek_storm.png for a case
of --window storm). The figure is drawn by tools/flume_prep/basin_plot.py,
which Tests/NorthClearCreek shares. Needs numpy and matplotlib.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from flume_prep import basin_plot  # noqa: E402

if __name__ == "__main__":
    basin_plot.main("plot_bear_creek.py", "bear_creek")
