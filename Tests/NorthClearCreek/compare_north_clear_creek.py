#!/usr/bin/env python3
"""Score the runs of the North Clear Creek case against USGS gauge 06718550
(README.md).

    compare_north_clear_creek.py --case DIR --runs DIR [DIR ...] [--table FILE]

Each run directory holds water_balance.txt and gauge_black_hawk.txt of a
run of inputs_north_clear_creek; --case is the directory
prepare_north_clear_creek.py wrote. The scores, and the checks that make
the script fail, are those of the Bear Creek case
(tools/flume_prep/basin_scores.py), on the water that leaves across the
south side. Needs numpy.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from flume_prep import basin_scores  # noqa: E402

if __name__ == "__main__":
    basin_scores.main("compare_north_clear_creek.py")
