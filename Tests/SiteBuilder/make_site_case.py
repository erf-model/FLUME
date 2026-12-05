#!/usr/bin/env python3
"""Write the synthetic inputs of Tests/SiteBuilder: rivers.geojson and the
GEOGLOWS records of data/geoglows/ (Tests/SiteBuilder/README.md).

usage: make_site_case.py <tools directory>

Also written: the contributing areas of each reach (USContArea and
DSContArea, m2, the same at both ends) and, for the gauge mode, the USGS
files of data/usgs-gauges/ and data/usgs/: one synthetic gauge, USGS-99000001,
on reach 760000002 inside the domain, with a discharge of 2 / 0.9 m3/s
(in ft3/s) and a gage height over 22 June 2024 00:00 to 01:00 UTC. The
area of reach 760000001 over that of 760000002 is 0.9, so the gauge gives
the inflow of 760000001 as 2 m3/s again; that of 760000004 over it is
0.1, outside the window, so 760000004 keeps its GEOGLOWS inflow.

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
AREA = {760000001: 90e6, 760000002: 100e6, 760000003: 100e6, 760000004: 10e6}   # m2
GAUGE = "USGS-99000001"
GAUGE_XY = (720050.0, 4787002.5)       # on reach 760000002, inside the domain
GAUGE_Q = 2.0 / 0.9                    # m3/s
GAUGE_AREA_MI2 = 38.61                 # 100.0006 km2
GAUGE_ALTITUDE_FT = 30.0               # gauge datum, NAVD88
GAUGE_STAGE_FT = 1.0                   # gage height
# the domain of run_site_tools.py: site (720000, 4787000), margin 100, cells of 5 m
DOMAIN = (719900.0, 4786900.0, 40, 40, 5.0)


def main():
    g = gpd.GeoDataFrame({"LINKNO": [r[0] for r in REACHES], "DSLINKNO": [r[1] for r in REACHES],
                          "strmOrder": [r[2] for r in REACHES],
                          "USContArea": [AREA[r[0]] for r in REACHES],
                          "DSContArea": [AREA[r[0]] for r in REACHES]},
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
    gauge_files()


def gauge_files():
    """The USGS files of the gauge mode, in the forms --download keeps."""
    from pyproj import Transformer
    from flume_prep import sitegauges as sg
    from flume_prep import usgs
    from flume_prep.grid import Grid
    lon, lat = Transformer.from_crs(CRS, "EPSG:4326", always_xy=True).transform(*GAUGE_XY)
    x0, y0, nx, ny, cell = DOMAIN
    grid = Grid(CRS, x0, y0, nx, ny, cell)
    span = ["2024-06-01T00:00:00+00:00", "2024-07-01T00:00:00+00:00"]
    rec = {"request": sg.gauges_request(grid, 0.0),
           "bbox": list(sg.search_box(grid, 0.0)), "api": sg.API,
           "downloaded": "synthetic, written for Tests/SiteBuilder", "credit": sg.USGS_CREDIT,
           "series": {sg.DISCHARGE: [[GAUGE, *span, sg.DISCHARGE, sg.INSTANT]],
                      sg.GAGE_HEIGHT: [[GAUGE, *span, sg.GAGE_HEIGHT, sg.INSTANT]]},
           "locations": [{"id": GAUGE, "name": "Synthetic gauge on reach 760000002",
                          "coordinates": [lon, lat], "drainage_area_mi2": GAUGE_AREA_MI2,
                          "altitude_ft": GAUGE_ALTITUDE_FT, "vertical_datum": "NAVD88"}]}
    folder = Path("data/usgs-gauges")
    folder.mkdir(parents=True, exist_ok=True)
    for old in folder.glob("gauges_*.json"):
        old.unlink()
    (folder / sg.gauges_name(grid, 0.0)).write_text(json.dumps(rec, indent=1) + "\n")
    folder = Path("data/usgs")
    folder.mkdir(parents=True, exist_ok=True)
    s, e = START.replace(tzinfo=dt.timezone.utc), END.replace(tzinfo=dt.timezone.utc)
    times = [s + dt.timedelta(minutes=15 * k) for k in range(5)]
    for param, value, unit in ((usgs.DISCHARGE, GAUGE_Q / usgs.FT3, "ft^3/s"),
                               (usgs.GAGE_HEIGHT, GAUGE_STAGE_FT, "ft")):
        out = {"request": usgs.request_of(GAUGE, param, s, e), "api": usgs.API,
               "downloaded": "synthetic, written for Tests/SiteBuilder",
               "location": {"id": GAUGE, "name": "Synthetic gauge on reach 760000002",
                            "lon": lon, "lat": lat, "altitude_ft": GAUGE_ALTITUDE_FT,
                            "vertical_datum": "NAVD88"},
               "values": [[f"{t:%Y-%m-%dT%H:%M:%S}+00:00", repr(value), unit, "Approved", None]
                          for t in times]}
        (folder / usgs.record_name(GAUGE, param, s, e)).write_text(json.dumps(out, indent=1)
                                                                   + "\n")


if __name__ == "__main__":
    main()
