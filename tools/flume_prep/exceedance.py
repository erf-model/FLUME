"""Member weights and exceedance fractions over the runs of one group.

The runs of a group of tools/run_scenarios.py, for example the time-lagged
HRRR members of tools/prepare_rain.py --members, each carry a weight w_i
above 0 (1 without a column ``weight``). The exceedance fraction of a
group is the weighted share of its runs in which a value was above a
threshold,

    F = sum_i w_i e_i / sum_i w_i,   e_i = 1 if x_i > c else 0,

per asset (the asset was above its critical level) and per cell (the
largest depth of the run was above a depth). When every weight of the
group is the same, F is the count of such runs over the number of runs,
k / N, computed as that one division.

F is a share of the members. It is a probability only as far as the
members are an independent, calibrated sample, which time-lagged cycles of
one model are not.

Every check that fails raises PrepError with a message that names the
option, the file, the row or the column.
"""
import math

from .grid import PrepError

FOLDER = "exceedance"          # where run_scenarios.py exceedance writes, under --out
NODATA = -9999.0


def parse_weight(text, where):
    """The weight of a row of the scenario table: a finite number above 0."""
    try:
        w = float(text)
    except ValueError:
        w = math.nan
    if not math.isfinite(w) or w <= 0.0:
        raise PrepError(f"{where}, column weight: {text!r}: a finite number above 0 (an "
                        f"empty cell is not taken as 1)")
    return w


def fraction(weights, hits):
    """sum(w_i e_i) / sum(w_i) over the runs of a group; `hits` are booleans.
    Equal weights give the plain count over the number, k / N."""
    if not weights or len(weights) != len(hits):
        raise PrepError(f"exceedance fraction: {len(weights)} weights for {len(hits)} runs")
    if len(set(weights)) == 1:
        return sum(1 for e in hits if e) / len(hits)
    # the two sums add the same weights in the same order, so that a value
    # exceeded in every run gives 1 exactly
    total = above = 0.0
    for w, e in zip(weights, hits):
        total += w
        if e:
            above += w
    return above / total


class CellFractions:
    """`fraction` per cell and threshold, one run at a time: only one array
    per threshold is kept, not the runs. Equal weights count as 1 each, so
    that the result is the count over the number of runs."""

    def __init__(self, weights, thresholds):
        self.weights, self.thresholds = list(weights), list(thresholds)
        self.equal = len(set(self.weights)) == 1
        self.n, self.total, self.above = 0, 0.0, None

    def add(self, depth):
        """The next run, in the order of the weights: its array of depths."""
        import numpy as np
        if self.n >= len(self.weights):
            raise PrepError(f"exceedance fraction: {len(self.weights)} weights for more runs")
        if self.above is None:
            self.above = [np.zeros(depth.shape) for _ in self.thresholds]
        w = 1.0 if self.equal else self.weights[self.n]
        for a, h in zip(self.above, self.thresholds):
            a += np.where(depth > h, w, 0.0)
        self.total += w
        self.n += 1

    def result(self):
        """One array per threshold."""
        if self.n == 0 or self.n != len(self.weights):
            raise PrepError(f"exceedance fraction: {len(self.weights)} weights for {self.n} "
                            f"runs")
        return [a / self.total for a in self.above]


def cell_fraction(weights, depths, threshold):
    """`fraction` per cell: the weighted share of the arrays `depths` (one
    per run, one shape) that are above `threshold`."""
    if len(weights) != len(depths):
        raise PrepError(f"exceedance fraction: {len(weights)} weights for {len(depths)} runs")
    c = CellFractions(weights, [threshold])
    for d in depths:
        c.add(d)
    return c.result()[0]


def age_weights(n, half_life):
    """The weights of `n` time-lagged members, the newest first, one hour
    apart: w_i = 2^(-a_i / T), a_i = i hours behind the newest cycle and T
    the half-life in hours (--weight-half-life)."""
    if not math.isfinite(half_life) or half_life <= 0.0:
        raise PrepError(f"--weight-half-life {half_life!r}: hours, finite and above 0")
    w = [2.0 ** (-i / half_life) for i in range(n)]
    if w[-1] <= 0.0:
        raise PrepError(f"--weight-half-life {half_life!r}: the weight of the oldest of the "
                        f"{n} members, 2^(-{n - 1}/{half_life!r}), is 0 in double precision; "
                        f"give a longer half-life")
    return w


def depth_label(h):
    """The name of a depth threshold in a file name: 0.3 -> '0.3'."""
    return f"{h:g}"


def check_depths(depths):
    """--depth: each finite and above 0 (m), each file name once."""
    seen = {}
    for h in depths:
        if not math.isfinite(h) or h <= 0.0:
            raise PrepError(f"--depth {h!r}: m, finite and above 0")
        label = depth_label(h)
        if label in seen:
            raise PrepError(f"--depth {seen[label]!r} and {h!r}: both would be written as "
                            f"depth_above_{label}m.tif; give each depth once")
        seen[label] = h
    return list(depths)


def write_maps(folder, grid, maps, tags, record):
    """Each array of `maps` ({file stem: array [j, i] from the south}) as
    folder/<stem>.tif, float32, north up, with the tags of its stem, and
    `record` as
    folder/exceedance.txt, written last: a run that stops leaves no record
    beside maps of another run."""
    import numpy as np
    import rasterio
    try:
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "exceedance.txt").unlink(missing_ok=True)
        for old in folder.glob("depth_above_*m.tif"):
            old.unlink()
        for stem, a in maps.items():
            with rasterio.open(folder / f"{stem}.tif", "w", driver="GTiff", width=grid.nx,
                               height=grid.ny, count=1, dtype="float32", crs=grid.crs,
                               transform=grid.transform, nodata=NODATA,
                               compress="deflate") as dst:
                dst.write(np.flipud(a).astype(np.float32), 1)      # north first
                dst.update_tags(**tags[stem])
        (folder / "exceedance.txt").write_text(record)
    except (OSError, rasterio.errors.RasterioError) as e:
        raise PrepError(f"{folder}: writing the maps failed ({e})")
