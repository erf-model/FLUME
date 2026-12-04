#!/usr/bin/env python3
"""Write the synthetic inputs of Tests/SiteBuilder: rivers.geojson and the
GEOGLOWS records of data/geoglows/ (Tests/SiteBuilder/README.md).

usage: make_site_case.py <tools directory>

Run in Tests/SiteBuilder. The files it writes are in the repository; run it
again only to change the case. Nothing is downloaded.

The network, on EPSG:26914 (UTM zone 14N) and written in longitude and
latitude: reach 760000001 comes from the west and meets reach 760000004,
which comes from the north, at (719980, 4787020); reach 760000002 takes
both east and leaves; 760000003 carries on. Reaches 760000002 and
760000004 are stored with their vertices running upstream, the others
downstream: the links give the direction.
"""
import datetime as dt
import json
import sys
from pathlib import Path

import geopandas as gpd
from shapely.geometry import LineString

sys.path.insert(0, sys.argv[1])
from flume_prep import geoglows  # noqa: E402

CRS = "EPSG:26914"
REACHES = [  # id, downstream id, order, vertices as stored
    (760000001, 760000002, 2, [(719700, 4787020), (719980, 4787020)]),
    (760000002, 760000003, 3, [(720300, 4786940), (719980, 4787020)]),
    (760000003, -1, 3, [(720300, 4786940), (720900, 4786940)]),
    (760000004, 760000002, 1, [(719980, 4787020), (719960, 4787060), (719960, 4787400)])]
DISCHARGE = {760000001: 2.0, 760000004: 1.0}      # m3/s, held over the run
START, END = dt.datetime(2024, 6, 22, 0, 0), dt.datetime(2024, 6, 22, 1, 0)


def main():
    g = gpd.GeoDataFrame({"LINKNO": [r[0] for r in REACHES], "DSLINKNO": [r[1] for r in REACHES],
                          "strmOrder": [r[2] for r in REACHES]},
                         geometry=[LineString(r[3]) for r in REACHES], crs=CRS)
    g.to_crs("EPSG:4326").to_file("rivers.geojson", driver="GeoJSON")
    folder = Path("data/geoglows")
    folder.mkdir(parents=True, exist_ok=True)
    for rid, q in DISCHARGE.items():
        req = geoglows.retro_request(rid, START, END)
        rows = [f"time,{rid}"] + [f"2024-06-{d:02d} {h:02d}:00:00+00:00,{q}"
                                  for d in (21, 22) for h in range(24)]
        (folder / geoglows.record_name(req)).write_text(json.dumps(
            {"request": req, "api": geoglows.API,
             "downloaded": "synthetic, written for Tests/SiteBuilder",
             "csv": "\n".join(rows) + "\n"}, indent=1) + "\n")


if __name__ == "__main__":
    main()
