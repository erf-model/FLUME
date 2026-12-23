"""Areal reduction of a point rain depth: the area-depth curves of TP-40.

Source (read from the document itself): D. M. Hershfield (1961), Rainfall
Frequency Atlas of the United States, U.S. Weather Bureau Technical Paper
No. 40, figure 15 and its text (printed pages 6 and 7). The figure gives the
mean depth over an area as a percentage of the point depth of the same
duration and frequency, for 30 minutes and 1, 3, 6 and 24 hours. It has no
table and no equation: PERCENT was traced from the 300-dpi scan that the
NOAA National Weather Service serves (the 30-minute curve is left out, as no
storm of the tool is that short). A value of PERCENT is within 0.2 of the
traced line, and the straight lines between the areas within 0.3.

The curves come from 20 dense gauge networks of up to 400 square miles; the
paper found no regional pattern in them and takes the return period not to
matter "tentatively".
"""
import math

from .grid import PrepError

KM2_PER_SQ_MI = 1.609344 ** 2
SQ_MI = (0, 5, 10, 15, 20, 30, 40, 50, 60, 75, 100, 125, 150, 200, 250, 300, 350, 400)
# hours -> percent of the point depth at SQ_MI, as far as the curve is drawn
PERCENT = {
    1: (100.0, 97.0, 94.2, 91.5, 89.4, 85.7, 82.5, 80.0, 77.8, 75.2, 72.1, 70.0, 68.6, 66.8,
        65.9, 65.3),
    3: (100.0, 98.7, 97.4, 96.1, 95.0, 93.0, 91.2, 89.8, 88.5, 86.9, 84.6, 82.8, 81.4, 79.8, 79.0,
        78.5, 78.2),
    6: (100.0, 99.0, 98.0, 97.1, 96.3, 94.8, 93.6, 92.6, 91.8, 90.6, 89.1, 87.9, 86.8, 85.2, 84.2,
        83.7, 83.3, 83.1),
    24: (100.0, 99.2, 98.5, 97.8, 97.2, 96.3, 95.5, 95.1, 94.6, 94.0, 93.3, 92.8, 92.3, 91.8, 91.5,
         91.2, 91.1, 91.0),
}


def curves_of(hours):
    """The durations of the curves that a storm of `hours` uses: one, or the two
    on either side of it; none outside 1 to 24 hours."""
    if hours in PERCENT:
        return (hours,)
    below = [h for h in PERCENT if h < hours]
    above = [h for h in PERCENT if h > hours]
    return (max(below), min(above)) if below and above else ()


def largest_sq_mi(hours):
    """The largest area (square miles) to which every curve of the storm is drawn."""
    return min(SQ_MI[len(PERCENT[h]) - 1] for h in curves_of(hours))


def _reduction(hours, sq_mi):
    """1 - factor on one curve, straight between the areas of SQ_MI."""
    p = PERCENT[hours]
    k = next(i for i in range(1, len(p)) if sq_mi <= SQ_MI[i])
    w = (sq_mi - SQ_MI[k - 1]) / (SQ_MI[k] - SQ_MI[k - 1])
    return 1.0 - (p[k - 1] + w * (p[k] - p[k - 1])) / 100.0


def factor(hours, km2, option):
    """The mean depth over `km2` over the point depth, for a storm of `hours`.

    Between two curves the reduction (1 - factor) is a power of the duration
    through both. `option` names the input in the messages.
    """
    if not curves_of(hours):
        raise PrepError(f"{option}: the curves of TP-40 are for 1 to 24 hours, and the storm "
                        f"lasts {hours:g} h")
    top = largest_sq_mi(hours)
    if not 0.0 < km2 <= top * KM2_PER_SQ_MI:                     # NaN fails too
        shown = math.floor(100.0 * top * KM2_PER_SQ_MI) / 100.0     # not past the end
        raise PrepError(f"{option} {km2!r}: above 0 and at most {shown:.2f} km2, "
                        f"where the curves of TP-40 for a storm of {hours:g} h end")
    sq_mi = km2 / KM2_PER_SQ_MI
    r = [_reduction(h, sq_mi) for h in curves_of(hours)]
    if len(r) == 1:
        return 1.0 - r[0]
    lo, hi = curves_of(hours)
    w = math.log(hours / lo) / math.log(hi / lo)
    return 1.0 - r[0] ** (1.0 - w) * r[1] ** w
