#!/usr/bin/env python3
"""Hurricane Ida over the Brooklyn basin: what FLASH showed, the rain and the
depth in the street, in one figure and two tables.

usage: plot_ida.py <events.csv> <flash.csv> <figure.png> <case>:<run>:<label> ...

  events.csv  the FloodNet events, as for compare_brooklyn.py
  flash.csv   the table of tools/read_flash.py over the FLASH cells that hold
              the basin, with the products CREST_UNITQ, SAC_UNITQ and FFG01H
  case        a directory written by prepare_brooklyn.py
  run         the directory FLUME ran in for that case; its last plotfile
              gives the map of the largest depth (the first run is drawn)

Left, over time (EDT): the rain of each run, the highest CREST and SAC unit
flow of FLASH in the cells of the table, and the depth at sensor 8,
measured and simulated. Right: the largest depth of the first run.

Prints the times at which FLASH's rain first exceeded the flash flood
guidance and its unit flow was highest, and at which each depth first passed
0.15 m, 0.3 m and 0.5 m; and the open ground of the basin deeper than 0.1,
0.3, 0.5 and 1 m at any time. FLASH's cells are 1 km and it does not give
street depth: the two are shown beside each other and not scored against
each other. Needs numpy and matplotlib.
"""
import csv
import datetime as dt
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tools"))
import compare_brooklyn as C  # noqa: E402
from prepare_brooklyn import read_asc  # noqa: E402

SENSOR = "sensor8"
LEVELS = (0.1, 0.3, 0.5, 1.0)       # m, of the area table
PASSED = (0.15, 0.3, 0.5)           # m, of the time table
FIRST, LAST = 19.0, 25.0            # h after midnight of the first day, on the axis
INK, SOFT = "#191919", "#666666"
MEASURED = "#9c9c9c"
COLORS = ("#257de0", "#f47230")     # the runs, in order
BLUES = ("#84b9f3", "#519ced", "#257de0", "#1757ac", "#0e3d7e")


def fail(msg):
    sys.exit("plot_ida.py: " + msg)


def read_flash(path):
    """{column: array} of a table of tools/read_flash.py; times in EDT."""
    if not path.is_file():
        fail(f"{path} is missing")
    with open(path) as f:
        rows = list(csv.DictReader(ln for ln in f if not ln.startswith("#")))
    need = ("time_utc", "CREST_UNITQ_max", "SAC_UNITQ_max", "FFG01H_max")
    if not rows or any(k not in rows[0] for k in need):
        fail(f"{path} has no row or lacks one of {', '.join(need)}")
    if not all(any(r[k] for r in rows) for k in need[1:]):
        fail(f"{path}: a column of {', '.join(need[1:])} has no value")
    t = [dt.datetime.strptime(r["time_utc"], "%Y-%m-%dT%H:%M:%SZ") + C.EDT for r in rows]
    return t, {k: np.array([float(r[k]) if r[k] else np.nan for r in rows]) for k in need[1:]}


def first_time(t, v, level):
    """The first time at which `v` is at or above `level`, or None."""
    k = np.nonzero(np.asarray(v) >= level)[0]
    return t[k[0]] if k.size else None


def last_plotfile(run):
    found = [p for p in run.glob("flood[0-9]*") if p.is_dir() and p.name[5:].isdigit()]
    if not found:
        fail(f"{run} has no plotfile flood<step>")
    return max(found, key=lambda p: int(p.name[5:]))


def largest_depth(run, info, stop_time):
    """The largest depth of the run on its grid, north row first."""
    from flume_prep import plotfile
    from flume_prep.grid import PrepError
    path = last_plotfile(run)
    try:
        head, a = plotfile.read(path, only=["max_depth"])
    except PrepError as e:
        fail(f"{path}: {e}")
    if "max_depth" not in a:
        fail(f"{path} has no max_depth: was flume.flood_maps on?")
    if head["time"] < stop_time * (1.0 - 1e-9):
        fail(f"{path} is of {head['time']:g} s, before the end of the run")
    m = a["max_depth"][::-1]
    if m.shape != (int(info["rows"]), int(info["cols"])):
        fail(f"{path} is on {m.shape[1]} x {m.shape[0]} cells, not those of its case")
    return m


def basin_rain(case, cell_area, basin_area, index="index.txt"):
    """The steps (s) and the mean rate over the basin (mm/h) of a case's rain."""
    t, r, seen = [], [], {}
    for ln in (case / "rain" / index).read_text().split("\n"):
        w = ln.split("#")[0].split()
        if not w:
            continue
        if w[1] not in seen:
            seen[w[1]] = (0.0 if w[1] == "zero.asc" else
                          read_asc(case / "rain" / w[1], optional=True)[1].sum()
                          * cell_area / basin_area)
        t.append(float(w[0]))
        r.append(seen[w[1]])
    return np.array(t), np.array(r)


def deeper_than(depth, ground, cell_area, levels=LEVELS):
    """The area (ha) of `ground` where the depth is above each level."""
    return [float((ground & (depth > v)).sum()) * cell_area / 1e4 for v in levels]


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    csv.field_size_limit(10 ** 9)
    if not Path(sys.argv[1]).is_file():
        fail(f"{sys.argv[1]} is missing")
    with open(sys.argv[1], newline="") as f:
        events = list(csv.DictReader(f))
    flash_t, flash = read_flash(Path(sys.argv[2]))
    runs = []
    for a in sys.argv[4:]:
        w = C.split_run(a)
        if len(w) != 3:
            fail(f"'{a}' is not <case>:<run>:<label>")
        info, gauges = C.read_case(Path(w[0]) / "case.txt")
        if info["storm"] != "ida":
            fail(f"{w[0]} is of the storm {info['storm']}, not ida")
        if not (Path(w[0]) / "basin.asc").is_file():
            fail(f"{w[0]} has no basin.asc: write the case again with prepare_brooklyn.py")
        C.balance(Path(w[1]), float(info["basin_area_m2"]), float(info["stop_time"]),
                  float(info["basin_rain_mm"]))     # stops for a run of another case
        runs.append((Path(w[0]), Path(w[1]), w[2], info, dict(gauges)))
    if len(runs) > len(COLORS):
        fail(f"{len(runs)} runs; at most {len(COLORS)}")
    start = dt.datetime.strptime(runs[0][3]["start_edt"], "%Y-%m-%dT%H:%M:%S")
    stop_time = float(runs[0][3]["stop_time"])
    midnight = start.replace(hour=0)

    def clock(s):
        return start + dt.timedelta(seconds=float(s))

    def hours(times):
        return [(t - midnight).total_seconds() / 3600.0 for t in times]

    t_obs, h_obs, used = C.observed(events, runs[0][4][SENSOR], start, stop_time)
    if not used:
        fail(f"{sys.argv[1]} has no event of {SENSOR} in the run")
    series = [("measured", [clock(s) for s in t_obs], h_obs)]
    for case, run, label, info, _ in runs:
        _, g = C.simulated(run, SENSOR, t_obs, stop_time)
        series.append((label, [clock(s) for s in g[:, 1]], g[:, 2]))

    def hm(t):
        return "-" if t is None else f"{t:%H:%M}"
    print("| FLASH, highest cell of the table, valid time (EDT) | |\n| --- | --- |")
    print(f"| rain of 1 h first at the flash flood guidance (100 %) | "
          f"{hm(first_time(flash_t, flash['FFG01H_max'], 100.0))} |")
    for k in ("CREST", "SAC"):
        v = flash[f"{k}_UNITQ_max"]
        top = np.nanmax(v)
        print(f"| highest {k} unit flow, {top:.1f} m3/s/km2 | {hm(first_time(flash_t, v, top))} |")
    print("\n| Depth at " + SENSOR + " first at | " + " | ".join(f"{v:g} m" for v in PASSED)
          + " | peak | peak at |\n| --- |" + " --- |" * (len(PASSED) + 2))
    for label, t, h in series:
        k = int(np.argmax(h))
        print(f"| {label} | " + " | ".join(hm(first_time(t, h, v)) for v in PASSED)
              + f" | {h[k]:.2f} m | {hm(t[k])} |")
    maps = []
    print("\n| Open ground of the basin deeper than | " + " | ".join(f"{v:g} m" for v in LEVELS)
          + " |\n| --- |" + " --- |" * len(LEVELS))
    for case, run, label, info, _ in runs:
        cell_area = float(info["cell_m"]) ** 2
        m = largest_depth(run, info, stop_time)
        wall = read_asc(case / "buildings.asc", optional=True)[1] > 0
        basin = read_asc(case / "basin.asc", optional=True)[1] > 0
        maps.append((m, wall, basin))
        print(f"| {label} (ha of {(basin & ~wall).sum() * cell_area / 1e4:.1f}) | "
              + " | ".join(f"{a:.2f}" for a in deeper_than(m, basin & ~wall, cell_area)) + " |")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import BoundaryNorm, ListedColormap
    plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": SOFT,
                         "xtick.color": SOFT, "ytick.color": SOFT, "axes.edgecolor": "#c2c2c2"})
    fig = plt.figure(figsize=(12.0, 7.2))
    gs = fig.add_gridspec(3, 2, width_ratios=(1.0, 1.15), hspace=0.32, wspace=0.12)
    rain_ax, flash_ax, depth_ax = (fig.add_subplot(gs[k, 0]) for k in range(3))
    for (case, run, label, info, _), color in zip(runs, COLORS):
        t, r = basin_rain(case, float(info["cell_m"]) ** 2, float(info["basin_area_m2"]))
        rain_ax.step(hours(clock(s) for s in t), r, where="post", color=color, lw=1.4, label=label)
    rain_ax.set_title("Rain on the basin, mm/h", loc="left")
    for k, color in (("CREST", "#00b894"), ("SAC", "#6a4ce2")):
        flash_ax.plot(hours(flash_t), flash[f"{k}_UNITQ_max"], color=color, lw=2, marker="o",
                      ms=3, label=f"{k} water balance")
    flash_ax.set_title("FLASH: unit flow in the 1 km cells of the basin, m³/s/km²", loc="left")
    for (label, t, h), color, lw in zip(series, (MEASURED,) + COLORS, (3.5, 1.6, 1.6)):
        depth_ax.plot(hours(t), h, color=color, lw=lw, label="FloodNet, measured"
                      if label == "measured" else f"FLUME, {label}")
    depth_ax.set_title("Depth in the street at Carroll St / 4th Av, m", loc="left")
    depth_ax.set_xlabel("1 September 2021, EDT")
    for ax in (rain_ax, flash_ax, depth_ax):
        ax.set_xlim(FIRST, LAST)
        ax.set_ylim(bottom=0)
        ticks = np.arange(FIRST, LAST + 0.5)
        ax.set_xticks(ticks, [f"{int(h) % 24:02d}:00" for h in ticks])
        ax.grid(color="#e7e7e7", lw=0.6)
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False, fontsize=8, loc="upper left")

    ax = fig.add_subplot(gs[:, 1])
    m, wall, basin = maps[0]
    info = runs[0][3]
    x0, y0, d = float(info["x0"]), float(info["y0"]), float(info["cell_m"])
    extent = (0.0, m.shape[1] * d, 0.0, m.shape[0] * d)
    back = np.ones(m.shape + (3,))
    back[basin] = (0.965, 0.961, 0.945)
    back[wall & basin] = (0.80, 0.79, 0.76)
    ax.imshow(back, extent=extent)
    bounds = (0.05, 0.1, 0.3, 0.5, 1.0, max(5.0, float(m.max())))
    shown = np.ma.masked_where(~basin | wall | (m < bounds[0]), m)
    im = ax.imshow(shown, extent=extent, cmap=ListedColormap(BLUES),
                   norm=BoundaryNorm(bounds, len(BLUES)), interpolation="nearest")
    for line in (runs[0][0] / "case.txt").read_text().split("\n"):
        w = line.split()
        if w and w[0] == "gauge" and w[1] == SENSOR:
            ax.plot(float(w[3]) - x0, float(w[4]) - y0, "o", ms=9, mfc=INK, mec="white",
                    mew=1.5)
            ax.annotate("FloodNet\nsensor", (float(w[3]) - x0, float(w[4]) - y0),
                        xytext=(-10, 14), textcoords="offset points", ha="right", fontsize=9,
                        bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.5))
    ax.set_title(f"Largest depth, FLUME, {runs[0][2]}; cells of {d:g} m", loc="left")
    ax.set_xlabel("m east of the corner of the grid")
    ax.tick_params(labelleft=False, labelright=True, left=False, right=True)
    ax.spines[:].set_visible(False)
    bar = fig.colorbar(im, ax=ax, orientation="horizontal", shrink=0.7, pad=0.09, aspect=30)
    bar.set_ticks(bounds[:-1], labels=[f"{b:g}" for b in bounds[:-1]])
    bar.set_label("m (cells below 0.05 m not coloured; buildings grey)")
    fig.savefig(sys.argv[3], dpi=130, bbox_inches="tight")
    print(f"\nwrote {sys.argv[3]}")


if __name__ == "__main__":
    main()
