"""Design storms from NOAA Atlas 14 depths: a cumulative rain curve per return period.

Sources (read from the documents themselves):

- NOAA Atlas 14 precipitation-frequency estimates, as the Precipitation
  Frequency Data Server (PFDS) gives them in a CSV file for one point
  (Perica et al. 2013, NOAA Atlas 14 Volume 8 Version 2, and the other
  volumes in the same layout). Partial-duration series in inches only:
  the metric file rounds to whole millimetres.
- NRCS National Engineering Handbook part 630, chapter 4 (Amend. 88, 2019),
  section 630.0407: the 24-hour nested distribution built from the 5-minute
  to 24-hour depths of one return period, at 0.1 h; and Example 4-5 of
  630.0405: a shorter duration taken from the middle of it.
- NOAA Atlas 14 temporal distributions (appendix A.5 of each volume): the
  cumulative percentages of quartile cases and of all cases, by decile,
  as the PFDS gives them in a CSV file per area and duration.

Three misprints of NEH 630.0407 are read as follows, each checked against
the tables of the worked example (figures 4-65 to 4-69):

- step 5 prints c3 = 11 - 121 a3 - 11 b3; it is CRR(11) - 121 a3 - 11 b3
  (figure 4-67: 0.1818 at 10.6 h);
- step 6 uses Factor(11.7) = 0.7607 and then prints 0.7067 in CRR(11.7);
  0.7607 gives the 0.2903 printed (figure 4-68);
- figure 4-65 prints 8.1 h twice; the curve is on 0.1 h steps.

Every check that fails raises PrepError with a message that names the
option or the file.
"""
import json
import math
import re

import numpy as np

from .fetch import record_path
from .files import temporary
from .grid import PrepError

PFDS_URL = "https://hdsc.nws.noaa.gov/cgi-bin/new/fe_text_mean.csv"
TEMPORAL_URL = "https://hdsc.nws.noaa.gov/pub/hdsc/data/mw/mw_{area}_{hours}h_temporal.csv"
MM_PER_IN = 25.4

# The PFDS rows from 5 minutes to 24 hours, in hours, as NEH 630.0407 takes them.
NRCS_LABELS = ("5-min", "10-min", "15-min", "30-min", "60-min", "2-hr", "3-hr", "6-hr",
               "12-hr", "24-hr")
NRCS_HOURS = (5 / 60, 10 / 60, 15 / 60, 0.5, 1.0, 2.0, 3.0, 6.0, 12.0, 24.0)
# The durations of the PFDS rows a design storm may take, in hours.
PFDS_ROW = {1: "60-min", 2: "2-hr", 3: "3-hr", 6: "6-hr", 12: "12-hr", 24: "24-hr",
            96: "4-day"}
NRCS_DURATIONS = (1, 2, 3, 6, 12, 24)
ATLAS14_DURATIONS = (6, 12, 24, 96)
QUARTILES = ("first", "second", "third", "fourth", "all")
PERCENTS = (90, 80, 70, 60, 50, 40, 30, 20, 10)
NRCS_STEPS = 240           # 0.1 h over 24 h


class Pfds:
    """The depths (inches) of a PFDS CSV file: depth[label][ari]."""

    def __init__(self, path):
        self.path = path
        try:
            text = path.read_text(encoding="utf-8-sig")
        except (OSError, UnicodeDecodeError) as e:
            raise PrepError(f"--pfds {path}: cannot read it ({e})")
        lines = text.splitlines()
        head = {}
        for ln in lines:
            m = re.match(r"\s*([A-Za-z][A-Za-z ()]*):\s*(.*?)\s*$", ln)
            if m and "," not in ln:
                head[m.group(1).strip()] = m.group(2)
        first = lines[0].strip() if lines else ""
        if not first.startswith("Point precipitation frequency estimates"):
            raise PrepError(f"--pfds {path}: not a PFDS file (the first line is "
                            f"{first[:60]!r})")
        if "(inches)" not in first:
            raise PrepError(f"--pfds {path}: the depths must be in inches (the first line "
                            f"is {first!r}); the metric file rounds them to whole mm")
        if head.get("Data type") != "Precipitation depth":
            raise PrepError(f"--pfds {path}: the data type must be 'Precipitation depth' "
                            f"(got {head.get('Data type')!r})")
        if head.get("Time series type") != "Partial duration":
            raise PrepError(f"--pfds {path}: the series must be 'Partial duration' "
                            f"(got {head.get('Time series type')!r})")
        self.title = lines[1].strip() if len(lines) > 1 else ""
        self.volume = _volume(self.title)
        self.lat = head.get("Latitude", "").replace(" Degree", "")
        self.lon = head.get("Longitude", "").replace(" Degree", "")
        aris = None
        depth = {}
        for ln in lines:
            if ln.startswith("by duration for ARI (years):"):
                if aris is not None:
                    raise PrepError(f"--pfds {path}: two lines 'by duration for ARI (years):'")
                aris = [_number(c, path, "ARI") for c in ln.split(",")[1:]]
                if len(set(aris)) != len(aris):
                    raise PrepError(f"--pfds {path}: a return period is there twice "
                                    f"({', '.join(f'{x:g}' for x in aris)})")
                continue
            m = re.match(r"\s*([0-9]+-(?:min|hr|day)):,(.*)$", ln)
            if m and aris is not None:
                if m.group(1) in depth:
                    raise PrepError(f"--pfds {path}: the row {m.group(1)} is there twice")
                vals = [_number(c, path, m.group(1)) for c in m.group(2).split(",")]
                if len(vals) != len(aris):
                    raise PrepError(f"--pfds {path}: the row {m.group(1)} has {len(vals)} "
                                    f"values for {len(aris)} return periods")
                depth[m.group(1)] = dict(zip(aris, vals))
        if aris is None:
            raise PrepError(f"--pfds {path}: no line 'by duration for ARI (years):'")
        self.aris = aris
        self.depth = depth

    def get(self, label, ari):
        if label not in self.depth:
            raise PrepError(f"--pfds {self.path}: no row {label}")
        v = self.depth[label][ari]
        if not v > 0.0:
            raise PrepError(f"--pfds {self.path}: the {label} depth of {ari:g} years must "
                            f"be greater than 0 (got {v!r})")
        return v

    def check_ari(self, ari):
        if ari not in self.aris:
            raise PrepError(f"--ari {ari:g}: not a return period of --pfds {self.path} "
                            f"({', '.join(f'{a:g}' for a in self.aris)})")


def _volume(title):
    """The volume of an Atlas 14 title ('NOAA Atlas 14 Volume 8 Version 2'), or ''."""
    m = re.search(r"Atlas 14 Volume ([0-9]+)", title)
    return m.group(1) if m else ""


def fall_reason(t):
    """Which piece of the NEH 630.0407 curve falls first, from the time (h) it falls."""
    if t < 9.0 - 1e-9:
        return "the parabola of step 3 from 0 to 9 h, where the 6- to 12-hour depth is " \
               "large against the 12- to 24-hour depth"
    if t < 10.5 - 1e-9:
        return "the parabola of step 4 from 9 to 10.5 h"
    return "the parabola of step 5 from 10.5 to 11.5 h, where the 2- to 3-hour depth is " \
           "small against the 1- to 2-hour depth"


def _number(text, path, what):
    try:
        v = float(text)
    except ValueError:
        raise PrepError(f"--pfds {path}: {what}: {text.strip()[:40]!r} is not a number")
    if not math.isfinite(v):
        raise PrepError(f"--pfds {path}: {what}: {text.strip()!r} is not finite")
    return v


def nrcs_depths(pfds, ari):
    """The 5-minute to 24-hour depths (inches) of one return period."""
    return [pfds.get(lab, ari) for lab in NRCS_LABELS]


def rises(depths):
    """The durations at which the incremental intensity (NEH 630.0406 B(2)) rises.

    The incremental intensity of a duration is its depth minus that of the
    previous duration, over the difference of the durations (in/h). A list
    of (label, intensity of the shorter, intensity of the longer).
    """
    out = []
    prev_d, prev_h, prev_i = 0.0, 0.0, None
    for lab, d, h in zip(NRCS_LABELS, depths, NRCS_HOURS):
        i = (d - prev_d) / (h - prev_h)
        if prev_i is not None and i > prev_i:
            out.append((lab, prev_i, i))
        prev_d, prev_h, prev_i = d, h, i
    return out


def nrcs_curve(depths):
    """NEH 630.0407: the cumulative rain ratio of 24 h at 0.1 h (241 values).

    `depths` are the 5-, 10-, 15-, 30-, 60-minute and 2-, 3-, 6-, 12-,
    24-hour depths of one return period, in any one unit.
    """
    if any(b <= a for a, b in zip(depths, depths[1:])):
        listed = ", ".join(f"{lab} {d:g}" for lab, d in zip(NRCS_LABELS, depths))
        raise PrepError(f"the depths must increase with the duration ({listed})")
    r = [d / depths[-1] for d in depths]                    # step 1
    r5, r10, r15, r30, r60, r2, r3, r6, r12 = r[:9]
    # step 2: the preliminary curve before 12 h, 0.5 - ratio / 2
    pre = {6.0: r12, 9.0: r6, 10.5: r3, 11.0: r2, 11.5: r60, 11.75: r30,
           11.875: r15, 11.9167: r10}
    c = {t: 0.5 - v / 2.0 for t, v in pre.items()}
    t = np.round(np.arange(NRCS_STEPS + 1) * 0.1, 10)
    crr = np.full(t.size, np.nan)
    # step 3: 0 to 9 h
    a = (2.0 / 3.0 * c[9.0] - c[6.0]) / 18.0
    b = (c[6.0] - 36.0 * a) / 6.0
    k = t <= 9.0
    crr[k] = a * t[k] ** 2 + b * t[k]
    # step 4: 9 to 10.5 h
    a2 = (9.0 / 10.5 * c[10.5] - c[9.0]) / 13.5
    b2 = (c[9.0] - 81.0 * a2) / 9.0
    k = (t > 9.0) & (t <= 10.5)
    crr[k] = a2 * t[k] ** 2 + b2 * t[k]
    # step 5: 10.5 to 11.5 h (c3 from CRR(11): the text prints 11)
    a3 = 2.0 * (c[11.5] - 2.0 * c[11.0] + c[10.5])
    b3 = c[11.5] - c[10.5] - 22.0 * a3
    c3 = c[11.0] - 121.0 * a3 - 11.0 * b3
    k = (t > 10.5) & (t <= 11.5)
    crr[k] = a3 * t[k] ** 2 + b3 * t[k] + c3
    # step 6: 11.6 to 11.9 h
    i115 = (crr[115] - crr[114]) / 0.1
    f116 = min(-0.867 * i115 + 0.4337, 0.399)
    f117 = min(-0.4917 * i115 + 0.8182, 0.799)
    crr[116] = crr[115] + f116 * (c[11.75] - crr[115])
    crr[117] = crr[115] + f117 * (c[11.75] - crr[115])
    crr[118] = c[11.75] + 0.4 * (c[11.875] - c[11.75])
    crr[119] = c[11.875] + 0.6 * (c[11.9167] - c[11.875])
    # step 7: 12.1 to 24 h mirror 11.9 to 0 h
    crr[121:] = 1.0 - crr[119::-1]
    # step 8: 12.0 h, the 6-minute ratio before 12.1 h
    crr[120] = crr[121] - (r5 + 0.2 * (r10 - r5))
    return t, crr


def extract(t, crr, hours):
    """NEH Example 4-5: the `hours` in the middle of a 24-hour curve, 0 to 1.

    `t` (h) must hold 12 - hours/2 and 12 + hours/2.
    """
    lo, hi = 12.0 - hours / 2.0, 12.0 + hours / 2.0
    i0 = int(np.argmin(np.abs(t - lo)))
    i1 = int(np.argmin(np.abs(t - hi)))
    if abs(t[i0] - lo) > 1e-9 or abs(t[i1] - hi) > 1e-9:
        raise PrepError(f"--duration {hours:g}: {lo:g} h and {hi:g} h must be times of "
                        f"the 24-hour curve")
    w = crr[i0:i1 + 1]
    return t[i0:i1 + 1] - lo, (w - w[0]) / (w[-1] - w[0])


class Temporal:
    """An Atlas 14 temporal distribution file: cumulative percentages by case."""

    HEAD = re.compile(r"CUMULATIVE PERCENTAGES OF TOTAL PRECIPITATION FOR "
                      r"(FIRST|SECOND|THIRD|FOURTH)-QUARTILE CASES|"
                      r"CUMULATIVE PERCENTAGES OF TOTAL PRECIPITATION FOR ALL CASES")

    def __init__(self, path, hours):
        self.path = path
        try:
            lines = path.read_text(encoding="utf-8-sig").splitlines()
        except (OSError, UnicodeDecodeError) as e:
            raise PrepError(f"--temporal {path}: cannot read it ({e})")
        self.title = lines[0].strip() if lines else ""
        self.volume = _volume(self.title)
        if not self.title.startswith("Tabulated temporal distribution data for NOAA Atlas 14"):
            raise PrepError(f"--temporal {path}: not an Atlas 14 temporal distribution "
                            f"file (the first line is {self.title[:60]!r})")
        said = re.search(r"for the ([0-9]+)-hour duration", "\n".join(lines[:4]))
        if said is None or int(said.group(1)) != hours:
            raise PrepError(f"--temporal {path}: for "
                            f"{said.group(1) + ' h' if said else 'an unnamed duration'}, "
                            f"not --duration {hours:g}")
        self.sections = {}
        name, cols, rows = None, None, None
        for n, ln in enumerate(lines, 1):
            m = self.HEAD.search(ln)
            if m:
                name = (m.group(1) or "ALL").lower()
                if name in self.sections:
                    raise PrepError(f"--temporal {path}: line {n}: the {name} cases twice")
                cols, rows = None, []
                self.sections[name] = (None, rows)
                continue
            if name is None:
                continue
            cells = [c.strip() for c in ln.split(",")]
            if cells[0] == "hours":
                cols = [_percent(c, path, n) for c in cells[1:]]
                self.sections[name] = (cols, rows)
            elif cols is not None and re.match(r"^[0-9.]+$", cells[0]):
                try:
                    vals = [float(c) for c in cells]
                except ValueError:
                    raise PrepError(f"--temporal {path}: line {n}: not numbers: {ln[:60]!r}")
                if len(vals) != len(cols) + 1:
                    raise PrepError(f"--temporal {path}: line {n}: {len(vals) - 1} values "
                                    f"for {len(cols)} percents")
                rows.append(vals)

    def curve(self, quartile, percent, hours):
        """Times (h) and the cumulative fraction, 0 to 1, of one case and decile."""
        if quartile not in self.sections:
            raise PrepError(f"--temporal {self.path}: no {quartile} cases")
        cols, rows = self.sections[quartile]
        if cols is None or not rows:
            raise PrepError(f"--temporal {self.path}: the {quartile} cases have no table")
        if percent not in cols:
            raise PrepError(f"--percent {percent}: not a column of the {quartile} cases of "
                            f"--temporal {self.path}")
        a = np.array(rows)
        t, p = a[:, 0], a[:, 1 + cols.index(percent)]
        dt = t[1] - t[0] if t.size > 1 else 0.0
        if (t[0] != 0.0 or not dt > 0.0 or abs(t[-1] - hours) > 1e-9
                or np.any(np.abs(np.diff(t) - dt) > 1e-9)):
            raise PrepError(f"--temporal {self.path}: the {quartile} cases must run from 0 "
                            f"to {hours:g} h in equal steps")
        if (not np.all(np.isfinite(p)) or p[0] != 0.0 or abs(p[-1] - 100.0) > 0.01
                or np.any(np.diff(p) < 0.0)):
            raise PrepError(f"--temporal {self.path}: the {quartile} cases, {percent} %: "
                            f"the percentages must rise from 0 to 100")
        return t, p / p[-1]


def _percent(text, path, n):
    m = re.match(r"^([0-9]+)%$", text)
    if m is None:
        raise PrepError(f"--temporal {path}: line {n}: {text!r} is not a percent")
    return int(m.group(1))


def check_record(path, what, request):
    """Stop unless `path` was downloaded by --download for this request."""
    rp = record_path(path)
    try:
        with open(rp) as f:
            rec = json.load(f)
    except (OSError, ValueError):
        raise PrepError(f"{what} {path}: no record of its download ({rp.name}); remove "
                        f"the file or give it without --download")
    if rec.get("request") != request:
        raise PrepError(f"{what} {path}: downloaded for another request "
                        f"({rec.get('request')}, not {request}); remove the file")


def server_error(data):
    """The message of a PFDS error answer, or None.

    For a point outside every Atlas 14 project area the PFDS answers with
    HTTP 200 and two lines, result = 'none'; and ErrorMsg = '...'; (checked
    on 4 December 2026: 'Error 3.0: Selected location is not within a
    project area').
    """
    m = re.search(rb"ErrorMsg\s*=\s*'([^\r\n]{1,200}?)'\s*;", data[:4096])
    return None if m is None else m.group(1).decode("ascii", "replace").strip()


def download(path, what, url, request, open_url, log, check):
    """Write `url` to `path` once, with a record of the request beside it.

    The answer is written to a temporary file beside `path` (files.temporary)
    and read by `check` first: an answer that is not the file (an error
    page) is removed, not kept.
    """
    if path.exists():
        check_record(path, what, request)
        return False
    log(f"download {url}")
    data = open_url(url, timeout=120)
    made = []                          # the folders this call makes, deepest first
    d = path.parent
    while not d.exists():
        made.append(d)
        d = d.parent
    with temporary(path) as part:
        try:
            path.parent.mkdir(parents=True, exist_ok=True)
            part.write_bytes(data)
        except OSError as e:
            raise PrepError(f"{what} {path}: cannot write it ({e})")
        try:
            check(part)
        except PrepError as e:
            part.unlink()
            for d in made:             # folders made for this file only (one per site)
                try:
                    d.rmdir()
                except OSError:
                    break
            said = server_error(data)
            if said is not None:
                raise PrepError(f"{what}: the server answered '{said}' to {url}, nothing kept")
            raise PrepError(f"{what}: the download from {url} is not the file, nothing kept: "
                            f"{str(e).replace(str(part), 'it')}")
        part.replace(path)
    with open(record_path(path), "w") as f:
        json.dump({"request": request, "url": url}, f, indent=1)
    return True
