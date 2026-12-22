#!/usr/bin/env python3
"""Lay out a FLUME run around a site: the domain, where rivers enter and leave.

usage: prepare_site.py --crs EPSG:26914 --cell DX --margin M --out DIR
                       (--site X Y | --site-lonlat LON LAT | --footprint FILE)
                       [(--rivers FILE | --rivers-source geoglows)
                        [--id-field LINKNO] [--down-field DSLINKNO]
                        [--order-field strmOrder] [--min-order N] [--snap M]
                        [--inflow-width W] [--outflow-slope S] [--outflow-width W]]
                       [(--screen-depth FILE |
                         --screen-source iowa-dnr --screen-event E [--screen-huc HUC])
                        [--screen-depth-scale F] [--screen-min-depth H]
                        [--screen-buffer B]]
                       [--gauges-source usgs [--gauge-ratio R] [--gauge-snap M]
                        [--gauge-search M] [--gauge-period START END]
                        [--gauge-celerity C]]
                       [--data DIR [--download]]

The site is a point on --crs (--site), a point in degrees on WGS 84
(--site-lonlat) or the features of a vector file (--footprint). The domain
is the site's bounding box with --margin (m) on every side, its corners
moved outward to whole multiples of --cell (m).

--rivers is a vector file of river reaches as lines, each with the id of
the reach and of the reach downstream of it, as the streams files of the
GEOGLOWS Hydrological Model Version 2 hold them (LINKNO, DSLINKNO). Where
a reach enters the domain the script writes an inflow of that reach's own
GEOGLOWS river id for tools/prepare_gauges.py; where one leaves, a
normal_depth boundary of slope --outflow-slope.

--screen-depth is a raster of flood depths in one band (a published flood
map). If it shows no depth above --screen-min-depth at the site, the site
is recorded as dry (the line "screen dry" in site.txt), nothing but
site.txt is written and the exit status is 0; the river options are not
read then.

--rivers-source geoglows takes the reaches from the streams files of the
GEOGLOWS model itself: only those at the domain and their neighbours are
read, into DIR/geoglows-streams/. --screen-source iowa-dnr takes the
draft flood depth grid of Iowa DNR's 2D Base Level Engineering for the
flood --screen-event (10pct, 04pct, 02pct, 01pct, 01plus or 0_2pct annual
chance) and the HUC-8 of the site, one raster (106 MB for the 1 % flood of
HUC 10170204) kept in DIR/iowa-dnr/ for every site of that HUC. With
--download a file that is not in --data, or not there whole with its
record, is fetched; without it the files must be there, and the HUC-8 is
given with --screen-huc and not checked against the site. A forked
GEOGLOWS reach is cut to one line, with a note in site.txt.

--gauges-source usgs looks for a USGS stream gauge with a record of
instantaneous discharge on the river of each inflow, and writes the
inflow from the gauge where one qualifies (the rule is in
flume_prep/sitegauges.py): the gauge lies on the inflow reach, upstream
of it, or downstream of it inside the domain, and the GEOGLOWS
contributing area at the crossing over that at the gauge lies within
1/R to R (--gauge-ratio, default 1.25). Its discharge is scaled by that
ratio (scale= in sites.txt). A gauge inside the domain that qualifies
also gets a stage line. Gauges are looked for within --gauge-search
(default 30000 m) of the domain and placed on the reach within
--gauge-snap (default 500 m) whose area matches the gauge's USGS
drainage area best, within the same window. With --gauge-period the
series must cover it. --gauge-celerity C (m/s, finite and above 0; no
default, and without it no lag) moves the gauge's record by the travel
time of the flood wave, the distance along the river over C: later for a
gauge upstream of the edge, earlier for one downstream (lag= in
sites.txt, s). The shift is a pure translation, with no attenuation and
no inflow between the gauge and the edge; C is the speed of the flood
wave, not of the water. The reaches and their areas come from --rivers
(it needs the columns USContArea and DSContArea, m2) or are read for the
search box into DIR/geoglows-network/; the gauges are kept in
DIR/usgs-gauges/.

A run that passes the option checks and makes --out, then stops on a
checked error (a message that names the option or file), removes the
files below that an earlier run left in --out, so --out holds no layout
of an earlier run beside the error. An option error, or an --out that
cannot be made, leaves --out as it was.

--out gets
  site.txt       the record: the grid, the site, every crossing, the screen
  site.inputs    the FLUME keys of the domain and of the outflow segments
  sites.txt      the sites file of prepare_gauges.py (when a river enters)
  site.geojson   the domain, the site, the crossings, the inflow lines and,
                 with --gauges-source, the gauges in the domain or used (kind
                 "gauge"), in longitude and latitude, to look at in GIS
  commands.txt   the grid options to give prepare_rasters.py and the others
"""
import argparse
import datetime as dt
import json
import math
import shlex
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flume_prep import site as st  # noqa: E402
from flume_prep import sitedata  # noqa: E402
from flume_prep import sitegauges as sg  # noqa: E402
from flume_prep.gauges import inside  # noqa: E402
from flume_prep.mrms import parse_time  # noqa: E402
from flume_prep.geoglows import river_id  # noqa: E402
from flume_prep.grid import PrepError, check_metric_crs  # noqa: E402

FILES = ("site.inputs", "sites.txt", "site.geojson", "commands.txt", "site.txt")


def parse(argv):
    p = argparse.ArgumentParser(prog="prepare_site.py", description=__doc__.split("\n")[0])
    p.add_argument("--crs", required=True)
    p.add_argument("--cell", type=float, required=True, metavar="DX")
    p.add_argument("--margin", type=float, required=True, metavar="M")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--site", nargs=2, type=float, metavar=("X", "Y"))
    p.add_argument("--site-lonlat", nargs=2, type=float, metavar=("LON", "LAT"))
    p.add_argument("--footprint", type=Path)
    p.add_argument("--rivers", type=Path)
    p.add_argument("--rivers-source", choices=("geoglows",))
    p.add_argument("--id-field")
    p.add_argument("--down-field")
    p.add_argument("--order-field")
    p.add_argument("--min-order", type=int)
    p.add_argument("--snap", type=float)
    p.add_argument("--inflow-width", type=float)
    p.add_argument("--outflow-slope", type=float)
    p.add_argument("--outflow-width", type=float)
    p.add_argument("--screen-depth", type=Path)
    p.add_argument("--screen-source", choices=("iowa-dnr",))
    p.add_argument("--screen-event", choices=tuple(sitedata.DNR_EVENTS))
    p.add_argument("--screen-huc")
    p.add_argument("--data", type=Path)
    p.add_argument("--download", action="store_true")
    p.add_argument("--screen-depth-scale", type=float)
    p.add_argument("--screen-min-depth", type=float)
    p.add_argument("--screen-buffer", type=float)
    p.add_argument("--gauges-source", choices=("usgs",))
    p.add_argument("--gauge-ratio", type=float)
    p.add_argument("--gauge-snap", type=float)
    p.add_argument("--gauge-search", type=float)
    p.add_argument("--gauge-period", nargs=2, metavar=("START", "END"))
    p.add_argument("--gauge-celerity", type=float, metavar="C")
    return p.parse_args(argv)


def _positive(name, value, zero=False):
    ok = math.isfinite(value) and (value >= 0.0 if zero else value > 0.0)
    if not ok:
        raise PrepError(f"{name} must be finite and {'at least' if zero else 'greater than'} 0 "
                        f"(got {value!r})")


def checks(a):
    """The option checks; fills the defaults. Returns nothing."""
    check_metric_crs(a.crs, "--crs")
    _positive("--cell", a.cell)
    _positive("--margin", a.margin)
    if a.margin < 2.0 * a.cell:
        raise PrepError(f"--margin must be at least two cells ({2.0 * a.cell:g} m; got "
                        f"{a.margin!r})")
    given = [n for n, v in (("--site", a.site), ("--site-lonlat", a.site_lonlat),
                            ("--footprint", a.footprint)) if v is not None]
    if len(given) != 1:
        raise PrepError("give exactly one of --site, --site-lonlat and --footprint")
    for name, v in (("--site", a.site), ("--site-lonlat", a.site_lonlat)):
        if v is not None and not all(math.isfinite(c) for c in v):
            raise PrepError(f"{name} must be two finite numbers (got {v[0]!r} {v[1]!r})")
    if a.site_lonlat is not None and not (-180.0 <= a.site_lonlat[0] <= 180.0
                                          and -90.0 <= a.site_lonlat[1] <= 90.0):
        raise PrepError(f"--site-lonlat must be a longitude from -180 to 180 and a latitude "
                        f"from -90 to 90 (got {a.site_lonlat[0]!r} {a.site_lonlat[1]!r})")
    river_only = (("--id-field", a.id_field), ("--down-field", a.down_field),
                  ("--order-field", a.order_field), ("--min-order", a.min_order),
                  ("--snap", a.snap), ("--inflow-width", a.inflow_width),
                  ("--outflow-slope", a.outflow_slope), ("--outflow-width", a.outflow_width))
    if a.rivers is not None and a.rivers_source is not None:
        raise PrepError("give --rivers or --rivers-source, not both")
    if a.rivers is None and a.rivers_source is None:
        for name, v in river_only:
            if v is not None:
                raise PrepError(f"{name} is only for --rivers or --rivers-source")
    else:
        if a.rivers_source is not None:          # the columns of a download are known
            for name, v in river_only[:3]:
                if v is not None:
                    raise PrepError(f"{name} is only for --rivers")
        a.id_field = a.id_field or "LINKNO"
        a.down_field = a.down_field or "DSLINKNO"
        if a.min_order is None:
            if a.order_field is not None:
                raise PrepError("--order-field is only for --min-order")
        else:
            a.order_field = a.order_field or "strmOrder"
            if a.min_order < 1:
                raise PrepError(f"--min-order must be at least 1 (got {a.min_order})")
        a.snap = 1.0 if a.snap is None else a.snap
        _positive("--snap", a.snap, zero=True)
        a.inflow_width = 5.0 * a.cell if a.inflow_width is None else a.inflow_width
        _positive("--inflow-width", a.inflow_width)
        if a.inflow_width < a.cell:
            raise PrepError(f"--inflow-width must be at least one cell ({a.cell:g} m; got "
                            f"{a.inflow_width!r})")
        if a.outflow_slope is not None and not (math.isfinite(a.outflow_slope)
                                                and 0.0 < a.outflow_slope <= 1.0):
            raise PrepError(f"--outflow-slope must be above 0 and at most 1 (got "
                            f"{a.outflow_slope!r})")
        if a.outflow_width is not None:
            _positive("--outflow-width", a.outflow_width)
            if a.outflow_width < 2.0 * a.cell:
                raise PrepError(f"--outflow-width must be at least two cells "
                                f"({2.0 * a.cell:g} m; got {a.outflow_width!r})")
    screen_only = (("--screen-depth-scale", a.screen_depth_scale),
                   ("--screen-min-depth", a.screen_min_depth),
                   ("--screen-buffer", a.screen_buffer))
    if a.screen_depth is not None and a.screen_source is not None:
        raise PrepError("give --screen-depth or --screen-source, not both")
    if a.screen_source is None:
        for name, v in (("--screen-event", a.screen_event), ("--screen-huc", a.screen_huc)):
            if v is not None:
                raise PrepError(f"{name} is only for --screen-source")
    else:
        if a.screen_event is None:
            raise PrepError("--screen-source needs --screen-event, the flood of the depth "
                            f"grid: one of {', '.join(sitedata.DNR_EVENTS)}")
        if a.screen_huc is not None and not (len(a.screen_huc) == 8
                                             and a.screen_huc.isascii()
                                             and a.screen_huc.isdigit()):
            raise PrepError(f"--screen-huc must be the 8 digits of a HUC-8 (got "
                            f"'{a.screen_huc}')")
        if a.screen_huc is None and not a.download:
            raise PrepError("--screen-source without --download needs --screen-huc, the HUC-8 "
                            "of the site: its lookup is a download")
    gauge_only = (("--gauge-ratio", a.gauge_ratio), ("--gauge-snap", a.gauge_snap),
                  ("--gauge-search", a.gauge_search), ("--gauge-period", a.gauge_period),
                  ("--gauge-celerity", a.gauge_celerity))
    if a.gauges_source is None:
        for name, v in gauge_only:
            if v is not None:
                raise PrepError(f"{name} is only for --gauges-source")
    else:
        if a.rivers is None and a.rivers_source is None:
            raise PrepError("--gauges-source needs --rivers or --rivers-source: the gauges "
                            "replace the inflows of the rivers")
        a.gauge_ratio = 1.25 if a.gauge_ratio is None else a.gauge_ratio
        if not (math.isfinite(a.gauge_ratio) and 1.0 < a.gauge_ratio <= 4.0):
            raise PrepError(f"--gauge-ratio must be above 1 and at most 4 (got "
                            f"{a.gauge_ratio!r})")
        a.gauge_snap = 500.0 if a.gauge_snap is None else a.gauge_snap
        _positive("--gauge-snap", a.gauge_snap)
        a.gauge_search = 30000.0 if a.gauge_search is None else a.gauge_search
        _positive("--gauge-search", a.gauge_search, zero=True)
        if a.gauge_celerity is not None:
            _positive("--gauge-celerity", a.gauge_celerity)
        a.period = None
        if a.gauge_period is not None:
            a.period = (parse_time(a.gauge_period[0], "--gauge-period START"),
                        parse_time(a.gauge_period[1], "--gauge-period END"))
            if a.period[1] <= a.period[0]:
                raise PrepError(f"--gauge-period: END {a.gauge_period[1]} must be after START "
                                f"{a.gauge_period[0]}")
    if a.rivers_source is None and a.screen_source is None and a.gauges_source is None:
        if a.data is not None:
            raise PrepError("--data is only for --rivers-source, --screen-source or "
                            "--gauges-source")
        if a.download:
            raise PrepError("--download is only for --rivers-source, --screen-source or "
                            "--gauges-source")
    elif a.data is None:
        raise PrepError("--rivers-source, --screen-source and --gauges-source need --data, the "
                        "directory of the downloads")
    elif a.data.exists() and not a.data.is_dir():
        raise PrepError(f"--data {a.data}: not a directory")
    if a.screen_depth is None and a.screen_source is None:
        for name, v in screen_only:
            if v is not None:
                raise PrepError(f"{name} is only for --screen-depth or --screen-source")
    else:
        a.scale_inferred = a.screen_depth_scale is None and a.screen_source is not None
        if a.screen_depth_scale is None:
            # the Iowa DNR rasters hold hundredths of a foot
            a.screen_depth_scale = 1.0 if a.screen_source is None else sitedata.DEPTH_SCALE
        a.screen_min_depth = 0.0 if a.screen_min_depth is None else a.screen_min_depth
        a.screen_buffer = 0.0 if a.screen_buffer is None else a.screen_buffer
        _positive("--screen-depth-scale", a.screen_depth_scale)
        _positive("--screen-min-depth", a.screen_min_depth, zero=True)
        _positive("--screen-buffer", a.screen_buffer, zero=True)
    if a.out.exists() and not a.out.is_dir():
        raise PrepError(f"--out {a.out}: not a directory")


def site_geometry(a):
    """The site as a shapely geometry on --crs, and a line for the record."""
    from pyproj import Transformer
    from shapely.geometry import Point
    if a.site is not None:
        return Point(a.site), f"point {a.site[0]!r} {a.site[1]!r}"
    if a.site_lonlat is not None:
        x, y = Transformer.from_crs("EPSG:4326", a.crs, always_xy=True).transform(*a.site_lonlat)
        if not (math.isfinite(x) and math.isfinite(y)):
            raise PrepError(f"--site-lonlat {a.site_lonlat[0]!r} {a.site_lonlat[1]!r} has no "
                            f"place on --crs {a.crs}")
        return Point(x, y), (f"lonlat {a.site_lonlat[0]!r} {a.site_lonlat[1]!r} "
                             f"({x!r} {y!r} on --crs)")
    g = _read_vector(a.footprint, "--footprint", a.crs)
    geoms = [s for s in g.geometry if s is not None and not s.is_empty]
    if not geoms:
        raise PrepError(f"--footprint {a.footprint}: no feature with a geometry")
    import shapely
    union = shapely.unary_union(geoms)
    if not all(math.isfinite(v) for v in union.bounds):
        raise PrepError(f"--footprint {a.footprint}: a coordinate has no place on --crs {a.crs}")
    return union, f"footprint {a.footprint.resolve()} ({len(geoms)} features)"


def _read_vector(path, what, crs):
    import geopandas as gpd
    try:
        g = gpd.read_file(path)
    except Exception as e:
        raise PrepError(f"{what} {path}: {e}")
    if g.crs is None:
        raise PrepError(f"{what} {path}: the file has no coordinate system")
    return g.to_crs(crs)


def read_reaches(a):
    """Every reach of --rivers on --crs, with its order when --min-order is
    given."""
    import shapely
    from shapely.geometry import LineString
    g = _read_vector(a.rivers, "--rivers", a.crs)
    for name, f in (("--id-field", a.id_field), ("--down-field", a.down_field),
                    ("--order-field", a.order_field)):
        if f is not None and f not in g.columns:
            raise PrepError(f"--rivers {a.rivers}: no column '{f}' ({name}); it has "
                            f"{', '.join(c for c in g.columns if c != 'geometry')}")
    orders = g[a.order_field] if a.order_field is not None else [None] * len(g)
    reaches, seen = [], set()
    for n, (i, d, o, line) in enumerate(zip(g[a.id_field], g[a.down_field], orders,
                                            g.geometry), 1):
        what = f"--rivers {a.rivers} feature {n}"
        try:
            rid, down = st.whole(i), st.whole(d)
        except (TypeError, ValueError, OverflowError):
            raise PrepError(f"{what}: {a.id_field} '{i}' and {a.down_field} '{d}' must be "
                            f"whole numbers")
        river_id(f"GEOGLOWS-{rid}", what)
        if rid in seen:
            raise PrepError(f"{what}: reach {rid} is in the file twice")
        seen.add(rid)
        order = None
        if a.order_field is not None:
            try:
                order = st.whole(o)
            except (TypeError, ValueError, OverflowError):
                raise PrepError(f"{what}: {a.order_field} '{o}' is not a whole number")
        if line is not None and line.geom_type == "MultiLineString":
            line = shapely.line_merge(line)
        if (line is None or line.is_empty or not isinstance(line, LineString)
                or not all(math.isfinite(v) for v in line.bounds) or line.length <= 0.0):
            raise PrepError(f"{what}: reach {rid} is not one line with a place on --crs")
        if line.has_z:
            line = shapely.force_2d(line)
        reaches.append(st.Reach(rid, down, line, order))
    if not reaches:
        raise PrepError(f"--rivers {a.rivers}: no reach in the file")
    if a.min_order is not None and not any(r.order >= a.min_order for r in reaches):
        raise PrepError(f"--rivers {a.rivers}: no reach of order {a.min_order} or above")
    return reaches


def _stored(a, path, check, fetch):
    """The record of `path` in --data. With --download a file that is
    missing, or that its record does not vouch for, is fetched."""
    if path.exists():
        try:
            return check()
        except PrepError:
            if not a.download:
                raise
    elif not a.download:
        raise PrepError(f"--data {path.parent}: no {path.name}; give --download")
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
    except OSError as e:
        raise PrepError(f"--data {a.data}: {e}")
    fetch()
    return check()


def fetch_depth(a, geom, log):
    """The Iowa DNR depth raster of --screen-event for the HUC-8 of the
    site, from --data or downloaded into it. (path, lines for the record)."""
    from pyproj import Transformer
    from shapely.ops import transform as shp_transform
    huc, how = a.screen_huc, "--screen-huc, not checked against the site"
    if a.download:                               # the lookup is a download too
        area = geom.buffer(a.screen_buffer) if a.screen_buffer > 0 else geom
        to = Transformer.from_crs(a.crs, "EPSG:4326", always_xy=True).transform
        hucs = sitedata.huc8_of(shp_transform(to, area).bounds, log)
        listed = ", ".join(f"{h} {n}" for h, n in hucs)
        if not hucs:
            raise PrepError("--screen-source: the site with its buffer lies in no HUC-8 "
                            "subbasin of the USGS Watershed Boundary Dataset")
        if huc is None:
            if len(hucs) != 1:
                raise PrepError(f"--screen-source: the site with its buffer lies in "
                                f"{len(hucs)} HUC-8 subbasins ({listed}); a depth grid covers "
                                f"one, so give the one to use with --screen-huc")
            huc, how = hucs[0][0], "USGS Watershed Boundary Dataset"
        elif huc not in [h for h, _ in hucs]:
            raise PrepError(f"--screen-huc {huc}: the site with its buffer lies in {listed} "
                            f"(USGS Watershed Boundary Dataset)")
        else:
            how = "--screen-huc, one of the site's in the USGS Watershed Boundary Dataset"
    path = a.data / "iowa-dnr" / sitedata.depth_member(huc, a.screen_event)
    rec = _stored(a, path, lambda: sitedata.check_depth(path, huc, a.screen_event),
                  lambda: sitedata.download_depth(huc, a.screen_event, path, log=log))
    lines = [f"screen_source iowa-dnr huc8 {huc} event {a.screen_event} downloaded "
             f"{rec['downloaded']}", f"screen_huc8_from {how}",
             f"screen_address {rec['request']['zip']}", f"screen_credit {sitedata.DNR_CREDIT}"]
    if a.scale_inferred:
        lines.append(f"note screen_depth_scale {sitedata.DEPTH_SCALE!r} is inferred for "
                     f"--screen-source iowa-dnr (hundredths of a foot); the rasters name no "
                     f"unit")
    return path, lines


def fetch_streams(a, grid, log):
    """The GEOGLOWS reaches at the domain, from --data or downloaded into
    it. (path, number of reaches, record lines)."""
    pad = max(a.snap, grid.cell)
    path = a.data / "geoglows-streams" / sitedata.streams_name(grid, pad)
    rec = _stored(a, path, lambda: sitedata.check_streams(path, grid, pad),
                  lambda: sitedata.download_streams(grid, pad, path, log=log))
    lines = [f"rivers_source geoglows vpu {' '.join(rec['vpus'])} downloaded "
             f"{rec['downloaded']}", f"rivers_address {rec['source']}",
             f"rivers_credit {sitedata.GEOGLOWS_CREDIT}"]

    def ids(k):
        return " ".join(str(i) for i in rec[k])
    if rec["forked"]:
        lines.append(f"note {len(rec['forked'])} GEOGLOWS reach(es) fork; the longest path "
                     f"from the end at a linked reach is kept: {ids('forked')}")
    if rec["forked_free"]:
        lines.append(f"note {len(rec['forked_free'])} GEOGLOWS reach(es) fork with no linked "
                     f"reach read; the longest path is kept: {ids('forked_free')}")
    if rec["cut_at_domain"]:
        lines.append(f"note a branch that is left out of GEOGLOWS reach(es) "
                     f"{ids('cut_at_domain')} meets the domain: the reach's discharge enters "
                     f"on the kept line only, or not at all when that line does not cross "
                     f"the edge")
    return path, rec["reaches"], lines


def fetch_gauges(a, grid, ins, reaches, log):
    """The USGS gauges for the inflow crossings `ins`: (picks, stages,
    gauges, record lines). `reaches` are those of the crossings, whose lines
    (a forked reach cut to one) give the direction of the inflow reaches.
    See flume_prep/sitegauges.py."""
    bbox = sg.search_box(grid, a.gauge_search)
    lines = [f"gauges_source usgs ratio {a.gauge_ratio!r} snap {a.gauge_snap!r} search "
             f"{a.gauge_search!r} box {' '.join(f'{v:.4f}' for v in bbox)}"
             + ("" if a.period is None else
                f" period {a.period[0]:%Y-%m-%dT%H:%M:%S}Z {a.period[1]:%Y-%m-%dT%H:%M:%S}Z")
             + ("" if a.gauge_celerity is None else f" celerity {a.gauge_celerity!r}")]
    if a.rivers_source is not None:
        npath = a.data / "geoglows-network" / sg.network_name(grid, a.gauge_search)
        nrec = _stored(a, npath, lambda: sg.check_network(npath, grid, a.gauge_search),
                       lambda: sg.download_network(grid, a.gauge_search, npath, log=log))
        lines += [f"gauges_network geoglows vpu {' '.join(nrec['vpus'])} downloaded "
                  f"{nrec['downloaded']}, {nrec['reaches']} reaches"]
        net, net_notes = sg.read_network(npath, a.crs, "GEOGLOWS network")
    else:
        lines.append(f"gauges_network {a.rivers.resolve()}")
        net, net_notes = sg.read_network(a.rivers, a.crs, "--rivers", a.id_field, a.down_field)
    gpath = a.data / "usgs-gauges" / sg.gauges_name(grid, a.gauge_search)

    def fetch():
        sg.download_gauges(grid, a.gauge_search, gpath, log=log)
    grec = _stored(a, gpath, lambda: sg.check_gauges(gpath, grid, a.gauge_search), fetch)
    day = sg.downloaded_day(grec)
    stale = (a.period is not None and day is not None
             and a.period[1] > day + dt.timedelta(days=1))
    if stale and a.download:                     # the series' ends are those of that day
        fetch()
        grec = sg.check_gauges(gpath, grid, a.gauge_search)
    gauges, notes = sg.read_gauges(grec, gpath, a.crs)
    lines += [f"gauges_file {gpath.resolve()} downloaded {grec['downloaded']}, "
              f"{len(gauges)} discharge gauges", f"gauges_credit {sg.USGS_CREDIT}"]
    if stale and not a.download:
        lines.append(f"note the list of gauge series was downloaded on {grec['downloaded']}, "
                     f"before the end of --gauge-period: a series that has gone on since then "
                     f"reads as ending that day; give --download to fetch the list again")
    if a.period is None:
        lines.append("note no --gauge-period: a gauge is used whatever the span of its record; "
                     "prepare_gauges.py stops if its record does not reach the run")
    lines += [f"note {n}" for n in net_notes + notes]
    by_id, ups = st._links(reaches)
    own = {}
    for c in ins:
        if c.reach in by_id and c.reach not in own:
            own[c.reach] = st._orient(by_id[c.reach], by_id, ups, a.snap)
    picks, stages, rec = sg.choose(grid, ins, net, gauges, a.gauge_ratio, a.gauge_snap,
                                   a.period, tol=a.snap, lines=own,
                                   downloaded=grec["downloaded"], celerity=a.gauge_celerity)
    return picks, stages, gauges, lines + rec


def sites_file(ins, lines, picks, stages, celerity=None):
    """The text of sites.txt."""
    out = ["# written by tools/prepare_site.py: each river that enters the domain, for",
           "# tools/prepare_gauges.py --sites"]
    for c, ln in zip(ins, lines):
        where = f"line {' '.join(_fmt(v) for v in ln)}"
        geo = f"{c.name}  GEOGLOWS-{c.reach}  inflow  {where}"
        pk = picks.get(c.name)
        if pk is None:
            out.append(geo)
            continue
        g = pk["gauge"]
        out.append(f"# {c.name}: USGS gauge {g.id} ({g.name}), {pk['where']}; discharge times "
                   f"the ratio of the GEOGLOWS areas")
        lag = ""
        if pk.get("lag") is not None:
            out.append(f"# {c.name}: lag {pk['lag']!r} s ({pk['lag'] / 3600.0:.6g} h) = "
                       f"{'-' if pk['lag'] < 0.0 else ''}{pk['along']!r} m along the river / "
                       f"{celerity!r} m/s (--gauge-celerity): the gauge's value of time T is "
                       f"written at T + lag")
            lag = f"  lag={pk['lag']!r}"
        out += [f"{c.name}  {g.id}  inflow  {where}  scale={pk['ratio']!r}{lag}",
                f"# without the gauge: {geo}"]
    for g in stages:
        out.append(f"{sg.gauge_name(g.id)}  {g.id}  stage")
    return "\n".join(out) + "\n"


def _fmt(v):
    return repr(float(v))


def run(a, log=print):
    checks(a)
    try:
        a.out.mkdir(parents=True, exist_ok=True)
    except OSError as e:
        raise PrepError(f"--out {a.out}: {e}")
    try:
        return _run(a, log)
    except PrepError:
        for name in FILES:                       # no layout of an earlier run stays behind
            try:
                (a.out / name).unlink()
            except OSError:
                pass
        raise


def _run(a, log):
    geom, site_line = site_geometry(a)
    grid = st.domain(a.crs, geom.bounds, a.margin, a.cell)
    rec = [f"date {dt.date.today().isoformat()}", f"crs {grid.crs}", f"x0 {grid.x0!r}",
           f"y0 {grid.y0!r}", f"nx {grid.nx}", f"ny {grid.ny}", f"cell {grid.cell!r}",
           f"site {site_line}", f"margin {a.margin!r}"]

    if a.screen_source is not None:
        a.screen_depth, lines = fetch_depth(a, geom, log)
        rec += lines
    if a.screen_depth is not None:
        wet, top, n, valued = st.screen(a.screen_depth, a.crs, geom, a.screen_buffer,
                                        a.screen_depth_scale, a.screen_min_depth)
        rec += [f"screen_depth {a.screen_depth.resolve()}", f"screen_buffer {a.screen_buffer!r}",
                f"screen_min_depth {a.screen_min_depth!r}",
                f"screen_depth_scale {a.screen_depth_scale!r}", f"screen_cells {n}",
                f"screen_cells_with_a_value {valued}",
                f"screen_largest_depth {'none' if top is None else repr(top)}",
                f"screen {'wet' if wet else 'dry'}"]
        if valued == 0:
            rec.append("note every cell of the screen raster at the site is no-data: no flood "
                       "there, or the raster's data do not reach the site")
        if not wet:
            if a.gauges_source is not None:
                rec.append("gauges_source usgs not run: the site is dry on the screen")
            write(a.out, {"site.txt": "\n".join(rec) + "\n"})
            log(f"prepare_site.py: the site is dry on {a.screen_depth} (largest depth "
                f"{'none: every cell is no-data' if top is None else format(top, 'g') + ' m'}); "
                f"only site.txt written: {a.out}")
            return {"grid": grid, "wet": False, "crossings": []}

    found, lines, segs = [], [], []
    picks, stages, gauges = {}, [], []
    no_reach = False
    if a.rivers_source is not None:
        a.rivers, count, src_lines = fetch_streams(a, grid, log)
        rec += src_lines
        no_reach = count == 0
    if no_reach:
        rec += [f"rivers {a.rivers.resolve()}", "reaches 0", f"snap {a.snap!r}", "inflows 0",
                "outflows 0",
                "note the GEOGLOWS model holds no reach at the domain"]
        if a.gauges_source is not None:
            rec.append("gauges_source usgs not run: no river enters the domain")
    elif a.rivers is not None:
        reaches = read_reaches(a)
        found, notes = st.crossings(grid, reaches, a.snap, a.min_order)
        ins = [c for c in found if c.kind == "inflow"]
        outs = [c for c in found if c.kind == "outflow"]
        if outs and a.outflow_slope is None:
            raise PrepError(f"{len(outs)} river crossing(s) leave the domain (reach "
                            f"{outs[0].reach} first): give --outflow-slope, the slope of the "
                            f"river there")
        lines = [st.inflow_line(grid, c, a.inflow_width) for c in ins]
        segs = st.outflow_segments(grid, outs, a.outflow_width)
        st.check_apart(grid, ins, lines, segs)
        none = "none"
        rec += [f"rivers {a.rivers.resolve()}", f"reaches {len(reaches)}",
                f"id_field {a.id_field}", f"down_field {a.down_field}",
                f"order_field {a.order_field or none}",
                f"min_order {a.min_order if a.min_order is not None else none}",
                f"snap {a.snap!r}", f"inflow_width {a.inflow_width!r}",
                f"outflow_width {none if a.outflow_width is None else repr(a.outflow_width)}",
                f"outflow_slope {none if a.outflow_slope is None else repr(a.outflow_slope)}",
                f"inflows {len(ins)}", f"outflows {len(outs)}"]
        for c, ln in zip(ins, lines):
            rec.append(f"inflow {c.name} reach {c.reach} side {c.side} at {c.x!r} {c.y!r} "
                       f"line {' '.join(_fmt(v) for v in ln)}")
        for c in outs:
            rec.append(f"outflow {c.name} reach {c.reach} side {c.side} at {c.x!r} {c.y!r}")
        for name, side, rng in segs:
            rec.append(f"segment {name} side {side} "
                       + ("whole" if rng is None else f"range {rng[0]!r} {rng[1]!r}")
                       + f" slope {a.outflow_slope!r}")
        if not found:
            notes.append("no river crosses the domain edge")
        elif not outs:
            notes.append(f"{len(ins)} river(s) enter and none leaves: every side is a wall, "
                         f"so the water stays in the domain")
        rec += [f"note {n}" for n in notes]
        if a.gauges_source is not None and not ins:
            rec.append("gauges_source usgs not run: no river enters the domain")
        elif a.gauges_source is not None:
            picks, stages, gauges, glines = fetch_gauges(a, grid, ins, reaches, log)
            rec += glines
            rec.append(f"gauges {len(picks)} of {len(ins)} inflow(s) from a USGS gauge, "
                       f"{len(stages)} stage line(s)")

    deck = ["# written by tools/prepare_site.py", grid.deck().rstrip("\n")]
    if segs:
        deck.append("# normal_depth needs Manning friction above 0 in every cell of a segment; "
                    "the sides\n# and parts of sides without a segment are walls")
        deck.append("flume.bc.segments = " + " ".join(s[0] for s in segs))
        for name, side, rng in segs:
            deck += [f"flume.bc.{name}.side = {side}", f"flume.bc.{name}.type = normal_depth",
                     f"flume.bc.{name}.slope = {a.outflow_slope!r}"]
            if rng is not None:
                deck.append(f"flume.bc.{name}.range = {rng[0]!r} {rng[1]!r}")
    else:
        deck.append("# no outflow segment: every side is a wall")
    opts = (f"--crs {shlex.quote(str(grid.crs))} --lower {grid.x0!r} {grid.y0!r} "
            f"--cells {grid.nx} {grid.ny} --cell {grid.cell!r}")
    ins = [c for c in found if c.kind == "inflow"]
    files = {"site.inputs": "\n".join(deck) + "\n"}
    if ins:
        files["sites.txt"] = sites_file(ins, lines, picks, stages, a.gauge_celerity)
    files.update({
        "site.geojson": json.dumps(geojson(a, grid, geom, found, lines, gauges, picks),
                                   indent=1) + "\n",
        "commands.txt": "# the grid options of this site for tools/prepare_rasters.py, "
                        "prepare_rain.py,\n# prepare_gauges.py (with --sites sites.txt "
                        "when it is written) and the others\n" + opts + "\n",
        "site.txt": "\n".join(rec) + "\n"})
    write(a.out, files)
    log(f"prepare_site.py: {grid.nx} x {grid.ny} cells of {grid.cell:g} m from "
        f"({grid.x0:.10g}, {grid.y0:.10g}); {len(ins)} inflow(s), {len(found) - len(ins)} "
        f"outflow(s)" + (f", {len(picks)} from a USGS gauge" if a.gauges_source else "")
        + f": {a.out}")
    return {"grid": grid, "wet": True, "crossings": found, "lines": lines, "segments": segs,
            "picks": picks, "stages": stages}


def geojson(a, grid, geom, found, lines, gauges=(), picks=None):
    """The layout in longitude and latitude (WGS 84), for GIS."""
    from pyproj import Transformer
    from shapely.geometry import LineString, Point, box, mapping
    from shapely.ops import transform as shp_transform
    to = Transformer.from_crs(a.crs, "EPSG:4326", always_xy=True).transform
    feats = [("domain", box(grid.x0, grid.y0, grid.x1, grid.y1), {}), ("site", geom, {})]
    k = 0
    for c in found:
        feats.append((c.kind, Point(c.x, c.y), {"name": c.name, "reach": c.reach,
                                                "side": c.side}))
        if c.kind == "inflow":
            ln = lines[k]
            k += 1
            feats.append(("inflow_line", LineString([ln[:2], ln[2:]]), {"name": c.name}))
    used = {pk["gauge"].id: n for n, pk in (picks or {}).items()}
    for g in gauges:
        if inside(grid, g.x, g.y) or g.id in used:
            feats.append(("gauge", Point(g.x, g.y), {"id": g.id, "name": g.name,
                                                     "inflow": used.get(g.id, "")}))
    return {"type": "FeatureCollection",
            "features": [{"type": "Feature", "properties": {"kind": kind, **props},
                          "geometry": mapping(shp_transform(to, g))}
                         for kind, g, props in feats]}


def write(out, files):
    """The files of this run, each written as .part; then renamed one after
    the other, the record site.txt last, and the files of an earlier run
    that this one does not write removed. A run stopped between the renames
    leaves a set without a new site.txt."""
    parts = []
    try:
        for name in FILES:
            if name in files:
                p = out / (name + ".part")
                p.write_text(files[name])
                parts.append(p)
        (out / "site.txt").unlink(missing_ok=True)   # no record while the set changes
        for p in parts:
            p.replace(p.with_suffix(""))
        for name in FILES:
            if name not in files:
                (out / name).unlink(missing_ok=True)
    except OSError as e:
        raise PrepError(f"--out {out}: {e}")
    finally:                                         # an interrupt too: no .part left
        for p in parts:
            p.unlink(missing_ok=True)


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    try:
        run(a)
    except PrepError as e:
        sys.exit(f"prepare_site.py: {e}")


if __name__ == "__main__":
    main()
