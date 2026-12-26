#!/usr/bin/env python3
"""Write the Bear Creek case: the basin of USGS gauge 06710385, Bear Creek
above Evergreen, Colorado, under the storm of September 2013 (README.md).

    prepare_bear_creek.py --data DIR --out DIR [--download]
                          [--window peak|storm | --start TIME --end TIME]
                          [--soil-water [--capacity drainable|porosity]
                           [--capacity-factor F] [--initial-saturation S]
                           [--percolation P] [--return-time K] [--deep-fraction D]]
                          [--stream-area KM2 [--breach-streams]
                           [--stream-manning N] [--stream-slopes]]
                          [--conductivity texture|ssurgo] [--ssurgo-tables DIR]

The workflow, the files it writes and every option are in
tools/flume_prep/gauged_basin.py, which Tests/NorthClearCreek shares; this
script gives it the site: the grid the data are prepared on (1000 x 540
cells of 30 m in UTM zone 13N), the gauge, and a run domain that ends on
the east face of the gauge's column, so FLUME's out_east is the discharge
at the gauge. --download fetches about 230 MB of open US public data (190
MB of it the National Water Model file; --window storm takes the model's
file of its own start, 178 MB more).

Needs numpy, rasterio, pyproj, shapely and the tools of the repository.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from flume_prep import gauged_basin  # noqa: E402

SITE = dict(
    prog="prepare_bear_creek.py",
    crs="EPSG:26913",              # UTM zone 13N, NAD83
    x0=443000.0, y0=4377000.0, nx=1000, ny=540, cell=30.0,
    site="USGS-06710385",          # Bear Creek above Evergreen, CO
    usgs_area_mi2=103.0,           # drainage area of the gauge (NWIS site file)
    min_basin_km2=200.0,           # the snapped outlet must drain at least this
    gauge="evergreen", outlet="east",
    manning_table=HERE / "manning_nlcd.csv")

if __name__ == "__main__":
    gauged_basin.run_case(SITE)
