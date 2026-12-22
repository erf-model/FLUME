#!/usr/bin/env python3
"""Score the runs of the Bear Creek case against USGS gauge 06710385 (README.md).

    compare_bear_creek.py --case DIR --runs DIR [DIR ...] [--table FILE]

Each run directory holds water_balance.txt and gauge_evergreen.txt of a run
of inputs_bear_creek; --case is the directory prepare_bear_creek.py wrote.
The scores, and the checks that make the script fail, are in
tools/flume_prep/basin_scores.py, which Tests/NorthClearCreek shares.
Needs numpy.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from flume_prep import basin_scores  # noqa: E402

if __name__ == "__main__":
    basin_scores.main("compare_bear_creek.py")
