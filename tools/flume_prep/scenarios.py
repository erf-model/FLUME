"""Scenario runs of FLUME: decks from a table, and one table of the results.

A scenario table is a CSV file with one row per run:

- ``name`` (required): the folder of the run, letters, digits, ``_`` and
  ``-``; each name once, regardless of case (the folders of ``Run1`` and
  ``run1`` are one on macOS and Windows).
- ``group`` (optional): the runs whose results are spread together, for
  example one return period. Empty or absent: ``all``.
- ``tag_<word>`` (optional): any label carried to the result tables, for
  example ``tag_ari`` or ``tag_sample``.
- ``storm_<option>`` (optional): a design storm of
  ``tools/prepare_design_storm.py`` for the row: ``storm_ari`` (required
  for a storm), ``storm_duration``, ``storm_pattern``, ``storm_quartile``,
  ``storm_percent``, ``storm_step``, ``storm_start``,
  ``storm_areal_reduction`` and ``storm_temporal``.
- ``files`` (optional): inputs files for the row, separated by spaces,
  relative to the table, each included with ``FILE =``.
- ``weight`` (optional): the weight of the run in the exceedance fractions
  of its group (flume_prep/exceedance.py): a finite number above 0 in every
  row. Without the column every run weighs 1.
- any column whose name starts with ``flume.`` or ``amrex.``: a FLUME key
  for the row, given its cell as the value; an empty cell gives nothing.
- ``site`` (optional, with a sites table only): the site of the row. Empty:
  the row runs at every site. A name is once per site: a row for every
  site and a row for one site may not share it.

A sites table (``write --sites``) is a CSV file with one row per site:

- ``name`` (required): the folder of the site, the rule of scenario names.
- ``deck`` (required): the FLUME deck of the site, relative to the table.
- ``pfds``, ``temporal`` (optional): the files ``--pfds`` and ``--temporal``
  of ``tools/prepare_design_storm.py`` for the storms of the site.
- ``files`` (optional): inputs files for every run of the site, separated by
  spaces, included after the common files and before the row's.
- ``tag_<word>`` (optional): labels carried to the result tables; a tag of
  the site and of a scenario may not share a name.

Every check that fails raises PrepError with a message that names the
option, the file, the row or the column.
"""
import csv
import hashlib
import json
import math
import re
import statistics
from pathlib import Path

from .exceedance import parse_weight
from .grid import PrepError

NAME = re.compile(r"^[A-Za-z0-9_-]+$")
KEY = re.compile(r"^(flume|amrex)\.[A-Za-z0-9_.<>-]+$")
TAG = re.compile(r"^tag_[A-Za-z0-9_]+$")
STORM = ("storm_ari", "storm_duration", "storm_pattern", "storm_quartile", "storm_percent",
         "storm_step", "storm_start", "storm_areal_reduction", "storm_temporal")
MANIFEST = "scenarios.json"
# the columns of asset_levels.txt that gather reads
ASSET_COLUMNS = ("name", "critical_elevation", "above_now", "first_above", "last_above",
                 "time_above", "times_above", "max_surface_elevation", "max_time",
                 "max_over_level", "max_depth")
FINISHED = re.compile(r"^FLUME: (\d+) step\(s\), time (\S+) s\s*$", re.M)


def _value(text, where):
    if "\n" in text or "\r" in text:
        raise PrepError(f"{where}: a value cannot hold a line break")
    return text.strip()


def _read_csv(path, what):
    """The rows of a CSV table that are not blank, and its header (stripped).
    `what` is the option that gave it, for the messages."""
    # comment lines go before the CSV is parsed, so that a quote in a
    # comment cannot open a field that runs over the next lines
    try:
        with open(path, newline="", encoding="utf-8-sig") as f:
            text = [ln for ln in f if not ln.lstrip().startswith("#")]
        rows = list(csv.reader(text))
    except (OSError, UnicodeDecodeError, csv.Error) as e:
        raise PrepError(f"{what} {path}: cannot read it ({e})")
    rows = [r for r in rows if any(c.strip() for c in r)]
    if not rows:
        raise PrepError(f"{what} {path}: no header line")
    return rows, [c.strip() for c in rows[0]]


def read_table(path, base):
    """The rows of a scenario table, checked. `base` resolves relative paths."""
    rows, head = _read_csv(path, "--scenarios")
    for c in head:
        if not (c in ("name", "group", "files", "site", "weight") or c in STORM
                or KEY.match(c) or TAG.match(c)):
            raise PrepError(f"--scenarios {path}: column {c!r} is not name, group, site, files, "
                            f"weight, tag_<word>, storm_<option> ({', '.join(STORM)}) or a key "
                            f"flume.* or amrex.*")
    seen = set()
    for c in head:
        if c in seen:
            raise PrepError(f"--scenarios {path}: column {c!r} twice")
        seen.add(c)
    if "name" not in head:
        raise PrepError(f"--scenarios {path}: no column 'name'")
    if len(rows) < 2:
        raise PrepError(f"--scenarios {path}: no scenario")
    out, names = [], {}       # name (lower case) -> the sites of its rows ('' for every site)
    for n, r in enumerate(rows[1:], 2):
        if len(r) > len(head):
            raise PrepError(f"--scenarios {path}: row {n} has {len(r)} cells for "
                            f"{len(head)} columns")
        cells = {c: _value(v, f"--scenarios {path}: row {n}, column {c}")
                 for c, v in zip(head, r + [""] * (len(head) - len(r)))}
        name = cells["name"]
        if not NAME.match(name):
            raise PrepError(f"--scenarios {path}: row {n}: name {name!r}: letters, digits, "
                            f"_ and - only")
        site = cells.get("site", "")
        if site and not NAME.match(site):
            raise PrepError(f"--scenarios {path}: row {n} ({name}): site {site!r}: letters, "
                            f"digits, _ and - only")
        had = names.setdefault(name.lower(), set())
        if had and ("" in had or not site or site.lower() in had):
            raise PrepError(f"--scenarios {path}: row {n}: name {name} twice"
                            f"{' at site ' + site if site else ''} (names are compared "
                            f"regardless of case; a row with no site runs at every site)")
        had.add(site.lower())
        storm = {c[len("storm_"):]: v for c, v in cells.items() if c in STORM and v}
        if storm and "ari" not in storm:
            raise PrepError(f"--scenarios {path}: row {n} ({name}): storm_ari is required "
                            f"with {', '.join('storm_' + k for k in storm)}")
        if "temporal" in storm:
            storm["temporal"] = str((base / storm["temporal"]).resolve())
        files = [str((base / p).resolve()) for p in cells.get("files", "").split()]
        for p in files:
            if '"' in p:
                raise PrepError(f"--scenarios {path}: row {n} ({name}): file {p}: a path "
                                f"with a double quote cannot go in a FLUME deck")
            if not Path(p).is_file():
                raise PrepError(f"--scenarios {path}: row {n} ({name}), column files: "
                                f"{p}: no such file")
        if "temporal" in storm and not Path(storm["temporal"]).is_file():
            raise PrepError(f"--scenarios {path}: row {n} ({name}), column storm_temporal: "
                            f"{storm['temporal']}: no such file")
        weight = None
        if "weight" in cells:
            weight = parse_weight(cells["weight"], f"--scenarios {path}: row {n} ({name})")
        out.append({
            "name": name,
            "site": site,
            "weight": weight,          # None without the column: every run weighs 1
            "group": cells.get("group") or "all",
            "tags": {c: v for c, v in cells.items() if TAG.match(c)},
            "storm": storm,
            "files": files,
            "keys": [(c, v) for c, v in cells.items() if KEY.match(c) and v],
        })
    return out


SITE_COLUMNS = ("name", "deck", "pfds", "temporal", "files")


def read_sites(path):
    """The rows of a sites table, checked; paths relative to the table, resolved."""
    rows, head = _read_csv(path, "--sites")
    for c in head:
        if not (c in SITE_COLUMNS or TAG.match(c)):
            raise PrepError(f"--sites {path}: column {c!r} is not name, deck, pfds, temporal, "
                            f"files or tag_<word>")
    if len(set(head)) != len(head):
        raise PrepError(f"--sites {path}: a column is there twice")
    for need in ("name", "deck"):
        if need not in head:
            raise PrepError(f"--sites {path}: no column '{need}'")
    if len(rows) < 2:
        raise PrepError(f"--sites {path}: no site")
    base = Path(path).parent
    out, names = [], set()
    for n, r in enumerate(rows[1:], 2):
        if len(r) > len(head):
            raise PrepError(f"--sites {path}: row {n} has {len(r)} cells for {len(head)} "
                            f"columns")
        cells = {c: _value(v, f"--sites {path}: row {n}, column {c}")
                 for c, v in zip(head, r + [""] * (len(head) - len(r)))}
        name = cells["name"]
        if not NAME.match(name):
            raise PrepError(f"--sites {path}: row {n}: name {name!r}: letters, digits, _ and "
                            f"- only")
        if name.lower() in names:
            raise PrepError(f"--sites {path}: row {n}: name {name} twice (names are compared "
                            f"regardless of case)")
        names.add(name.lower())

        def one(col, v, required=False):
            if not v:
                if required:
                    raise PrepError(f"--sites {path}: row {n} ({name}): no {col}")
                return None
            p = (base / v).resolve()
            if '"' in str(p):
                raise PrepError(f"--sites {path}: row {n} ({name}), column {col}: {p}: a "
                                f"path with a double quote cannot go in a FLUME deck")
            if not p.is_file():
                raise PrepError(f"--sites {path}: row {n} ({name}), column {col}: {p}: no "
                                f"such file")
            return str(p)
        files = [one("files", v) for v in cells.get("files", "").split()]
        out.append({"name": name, "deck": one("deck", cells["deck"], True),
                    "pfds": one("pfds", cells.get("pfds", "")),
                    "temporal": one("temporal", cells.get("temporal", "")), "files": files,
                    "tags": {c: v for c, v in cells.items() if TAG.match(c)}})
    return out


def parse_set(items):
    """--set KEY=VALUE, in order; each key once."""
    keys = []
    for s in items:
        if "=" not in s:
            raise PrepError(f"--set {s}: give KEY=VALUE")
        k, v = s.split("=", 1)
        k = k.strip()
        if not KEY.match(k):
            raise PrepError(f"--set {s}: the key must start with flume. or amrex.")
        if k in (x for x, _ in keys):
            raise PrepError(f"--set {k}: given twice")
        v = _value(v, f"--set {k}")
        if not v:
            raise PrepError(f"--set {k}: no value")
        keys.append((k, v))
    return keys


def inputs_text(common_files, common_keys, row, storm_inputs, site_files=()):
    """The scenario's inputs file: the common files and keys, the site's files,
    then the row's."""
    lines = []
    for p in common_files:
        lines.append(f'FILE = "{p}"\n' if " " in p else f"FILE = {p}\n")
    lines += [f"{k} = {v}\n" for k, v in common_keys]
    for p in site_files:
        lines.append(f'FILE = "{p}"\n' if " " in p else f"FILE = {p}\n")
    if storm_inputs is not None:
        lines.append(f'FILE = "{storm_inputs}"\n' if " " in str(storm_inputs)
                     else f"FILE = {storm_inputs}\n")
    for p in row["files"]:
        lines.append(f'FILE = "{p}"\n' if " " in p else f"FILE = {p}\n")
    lines += [f"{k} = {v}\n" for k, v in row["keys"]]
    return "".join(lines)


def check_overlap(common_keys, row):
    common = {k for k, _ in common_keys}
    both = [k for k, _ in row["keys"] if k in common]
    if both:
        raise PrepError(f"scenario {row['name']}: {', '.join(both)} given by --set and by "
                        f"the table")
    if row["storm"]:
        rain = [k for k, _ in list(common_keys) + row["keys"] if k.startswith("flume.rain.")]
        if rain:
            raise PrepError(f"scenario {row['name']}: a storm and {', '.join(rain)}: the "
                            f"storm writes the rain keys")


def write_manifest(out, data):
    with open(out / MANIFEST, "w") as f:
        json.dump(data, f, indent=1)


def read_manifest(out):
    p = out / MANIFEST
    try:
        with open(p) as f:
            return json.load(f)
    except (OSError, ValueError) as e:
        raise PrepError(f"--out {out}: no {MANIFEST} written by 'write' ({e})")


def inputs_hash(deck, folder):
    """A hash of what a run reads: the deck, scenario.inputs and every file
    named by a FILE line of scenario.inputs (one level), with the storm."""
    h = hashlib.sha256()
    inputs = folder / "scenario.inputs"
    paths = [Path(deck), inputs]
    try:
        for ln in inputs.read_text().splitlines():
            if ln.startswith("FILE = "):
                paths.append(Path(ln[len("FILE = "):].strip().strip('"')))
        if (folder / "storm" / "hyetograph.txt").is_file():
            paths.append(folder / "storm" / "hyetograph.txt")
        for p in paths:
            h.update(str(p).encode() + b"\0" + p.read_bytes() + b"\0")
    except OSError as e:
        raise PrepError(f"{folder}: cannot read an input of the run ({e})")
    return h.hexdigest()


RUN_HASH = "run.hash"         # the hash of the inputs of the last finished run
INPUTS_HASH = "inputs.hash"   # the hash written by write, copied by run_all.sh


def current(deck, folder):
    """True when run.out holds FLUME's last line and run.hash the hash of the
    inputs as they are now: the results of the folder belong to its deck."""
    if finished(folder / "run.out") is None:
        return False
    try:
        return (folder / RUN_HASH).read_text().strip() == inputs_hash(deck, folder)
    except OSError:
        return False


def finished(run_out):
    """(steps, time) of the last line 'FLUME: N step(s), time T s' of run.out, or None."""
    try:
        text = run_out.read_text(errors="replace")
    except OSError:
        return None
    m = None
    for m in FINISHED.finditer(text):
        pass
    return None if m is None else (int(m.group(1)), float(m.group(2)))


def _numbers(path, line_no, cells, names):
    vals = {}
    for k, c in zip(names, cells):
        try:
            v = float(c)
        except ValueError:
            vals[k] = c
            continue
        if not math.isfinite(v):
            raise PrepError(f"{path}: line {line_no}: {k} is {c}")
        vals[k] = v
    return vals


def read_asset_levels(path):
    """The rows of asset_levels.txt: a list of dicts by the header's names."""
    try:
        lines = path.read_text().splitlines()
    except OSError as e:
        raise PrepError(f"{path}: cannot read it ({e}); FLUME writes it only for gauges "
                        f"with flume.gauges.<name>.critical_elevation")
    names, rows = None, []
    for n, ln in enumerate(lines, 1):
        if ln.startswith("# name "):
            names = ln[2:].split()
        elif ln.strip() and not ln.startswith("#"):
            if names is None:
                raise PrepError(f"{path}: line {n} before the header '# name ...'")
            cells = ln.split()
            if len(cells) != len(names):
                raise PrepError(f"{path}: line {n}: {len(cells)} values for {len(names)} "
                                f"columns")
            rows.append(_numbers(path, n, cells, names))
    if names is None:
        raise PrepError(f"{path}: no header '# name ...'")
    for need in ASSET_COLUMNS:
        if need not in names:
            raise PrepError(f"{path}: no column {need}")
    return rows


def read_balance(path):
    """The column names and the last line of water_balance.txt."""
    try:
        lines = path.read_text().splitlines()
    except OSError as e:
        raise PrepError(f"{path}: cannot read it ({e})")
    names, last, last_no = None, None, 0
    for n, ln in enumerate(lines, 1):
        if ln.startswith("# step time "):
            names = ln[2:].split()
        elif ln.strip() and not ln.startswith("#"):
            last, last_no = ln.split(), n
    if names is None or last is None:
        raise PrepError(f"{path}: no header '# step time ...' or no line")
    if len(last) != len(names):
        raise PrepError(f"{path}: line {last_no}: {len(last)} values for {len(names)} columns")
    return names, _numbers(path, last_no, last, names)


def spread(values):
    """n, min, median, mean and max of a list of numbers (None for an empty list)."""
    if not values:
        return {"n": 0, "min": None, "median": None, "mean": None, "max": None}
    return {"n": len(values), "min": min(values), "median": statistics.median(values),
            "mean": statistics.fmean(values), "max": max(values)}


def fmt(v):
    """A cell of a result table: the number in full, or empty."""
    if v is None:
        return ""
    if isinstance(v, float):
        return repr(v) if not v.is_integer() or abs(v) >= 1e16 else str(int(v))
    return str(v)


def write_csv(path, head, rows):
    try:
        with open(path, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(head)
            for r in rows:
                w.writerow([fmt(r.get(h)) for h in head])
    except OSError as e:
        raise PrepError(f"cannot write {path} ({e})")
