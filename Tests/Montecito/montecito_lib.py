"""Helpers of the Montecito case (row PF-10): inflow hydrographs, the split
of volume among basins, the deposit surface and the scores of Barnhart et
al. (2021). numpy only, so the unit tests run without GDAL.

Sources (read from the PDFs):
  Rickenmann (1999), Natural Hazards 19:47-77, Eq 1: Qp = 0.1 M^(5/6).
  Gartner, Cannon and Santi (2014), Eng. Geol. 176:45-56, Eq 3:
      ln V = 4.22 + 0.39 sqrt(i15) + 0.36 ln Bmh + 0.13 sqrt(R).
  Barnhart et al. (2021), JGR Earth Surface 126, e2021JF006245, Eqs 2-8.

Each function stops with a message naming its input when an input is out
of range; none clamps.
"""
import math
import sys

import numpy as np

# Barnhart et al. (2021), Section 6: a cell is inundated where the peak
# depth is above 0.5 m.
DEPTH_THRESHOLD = 0.5


def fail(msg):
    sys.exit(f"montecito: {msg}")


# ---------------------------------------------------------------- inflows

def rickenmann_peak(volume):
    """Peak discharge (m3/s) of a debris flow of volume (m3), Rickenmann
    (1999) Eq 1 in absolute form, Qp = 0.1 M^(5/6)."""
    if not (math.isfinite(volume) and volume > 0):
        fail(f"volume must be finite and above 0, got {volume}")
    return 0.1 * volume ** (5.0 / 6.0)


def triangle_hydrograph(volume, start=0.0, peak_factor=1.0):
    """The triangle Barnhart et al. (2021, Section 5.3) gave RAMMS and
    FLO-2D: zero at start, the Rickenmann peak at mid-duration, zero at the
    end, duration 2 V / Qp. peak_factor in (0, 1] scales the peak down and
    the duration up by its inverse (a sensitivity test, not Barnhart's).
    With linear interpolation between the three lines its integral is V
    exactly. Returns [(t, Q), ...]."""
    if not (math.isfinite(start) and start >= 0):
        fail(f"start must be finite and at least 0, got {start}")
    if not (math.isfinite(peak_factor) and 0 < peak_factor <= 1):
        fail(f"peak_factor must be above 0 and at most 1, got {peak_factor}")
    qp = peak_factor * rickenmann_peak(volume)
    duration = 2.0 * volume / qp
    return [(start, 0.0), (start + 0.5 * duration, qp), (start + duration, 0.0)]


def water_part(hydrograph, concentration):
    """The hydrograph to give FLUME so that the inflow after its bulking by
    1 / (1 - C) (flume.debris.concentration, PF-08) carries the total
    volume: each discharge times (1 - C)."""
    if not (math.isfinite(concentration) and 0 < concentration <= 0.7):
        fail(f"concentration must be above 0 and at most 0.7 "
             f"(flume.debris.concentration), got {concentration}")
    return [(t, q * (1.0 - concentration)) for t, q in hydrograph]


def hydrograph_volume(hydrograph):
    """Integral of a piecewise-linear hydrograph (trapezoid rule, exact)."""
    v = 0.0
    for (t0, q0), (t1, q1) in zip(hydrograph, hydrograph[1:]):
        if not t1 > t0:
            fail(f"hydrograph times must increase, got {t0} then {t1}")
        v += 0.5 * (q0 + q1) * (t1 - t0)
    return v


def gartner_weights(bmh, relief):
    """Shares of a domain's volume for its basins, in proportion to
    Gartner et al. (2014) Eq 3. The peak 15-min intensity is the same for
    every basin of one storm, so its term cancels; only the ratio is used.
    bmh: area burned at moderate and high severity per basin (km2, > 0);
    relief: watershed relief per basin (m, > 0)."""
    bmh = np.asarray(bmh, dtype=float)
    relief = np.asarray(relief, dtype=float)
    if bmh.shape != relief.shape or bmh.ndim != 1 or bmh.size == 0:
        fail("bmh and relief must be lists of the same length, one per basin")
    if not (np.all(np.isfinite(bmh)) and np.all(bmh > 0)):
        fail(f"bmh (km2 burned at moderate and high severity) must be above 0, got {bmh}")
    if not (np.all(np.isfinite(relief)) and np.all(relief > 0)):
        fail(f"relief (m) must be above 0, got {relief}")
    lnv = 0.36 * np.log(bmh) + 0.13 * np.sqrt(relief)
    w = np.exp(lnv - lnv.max())
    return w / w.sum()


# ---------------------------------------------------------------- drainage

def drainage_tree(dem):
    """Priority-flood drainage on a grid (Barnes et al. 2014 style): cells
    are taken lowest first from the domain edge inward; each cell drains to
    the neighbour (of 8) that reached it, so pits and flats drain through
    their spill point without changing the DEM. NaN cells are outlets, like
    the edge. Returns (order, receiver): order lists the flat indices from
    outlets upward; receiver[k] is the flat index cell k drains to (-1 for
    an outlet)."""
    import heapq
    z = np.asarray(dem, float)
    if z.ndim != 2 or min(z.shape) < 2:
        fail("the DEM must be a 2-D grid of at least 2 x 2 cells")
    ny, nx = z.shape
    n = ny * nx
    zf = z.ravel()
    done = np.zeros(n, bool)
    recv = np.full(n, -1, np.int64)
    order = np.empty(n, np.int64)
    heap = []
    cnt = 0
    edge = np.zeros((ny, nx), bool)
    edge[0, :] = edge[-1, :] = edge[:, 0] = edge[:, -1] = True
    edge |= np.isnan(z)
    for k in np.flatnonzero(edge.ravel()):
        zk = zf[k] if np.isfinite(zf[k]) else -np.inf
        heap.append((zk, cnt, k))
        cnt += 1
        done[k] = True
    heapq.heapify(heap)
    nb = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
    m = 0
    while heap:
        zk, _, k = heapq.heappop(heap)
        order[m] = k
        m += 1
        i, j = divmod(k, nx)
        for di, dj in nb:
            ii, jj = i + di, j + dj
            if 0 <= ii < ny and 0 <= jj < nx:
                q = ii * nx + jj
                if not done[q]:
                    done[q] = True
                    recv[q] = k
                    heapq.heappush(heap, (max(zf[q], zk), cnt, q))
                    cnt += 1
    return order, recv


def accumulation(order, receiver):
    """Number of cells draining through each cell, itself included."""
    acc = np.ones(order.size, np.int64)
    for k in order[::-1]:
        r = receiver[k]
        if r >= 0:
            acc[r] += acc[k]
    return acc


def catchment(order, receiver, cell):
    """Bool array (flat) of the cells that drain through cell."""
    inc = np.zeros(order.size, bool)
    inc[cell] = True
    for k in order:
        r = receiver[k]
        if r >= 0 and inc[r]:
            inc[k] = True
    return inc


# ---------------------------------------------------------------- deposit

def idw_surface(xc, yc, mask, px, py, pv, power=2.0, chunk=20000):
    """Inverse-distance surface of the point values pv at (px, py) on the
    cell centres (xc, yc) where mask is True; 0 elsewhere. A cell centre on
    a point takes that point's value. Used for the deposit depth to
    subtract from the post-event bed (PF-10 decision 1)."""
    px = np.asarray(px, float)
    py = np.asarray(py, float)
    pv = np.asarray(pv, float)
    if px.size == 0 or not (px.shape == py.shape == pv.shape):
        fail("deposit points: x, y and depth must be lists of the same length, not empty")
    if not np.all(np.isfinite(pv)) or np.any(pv < 0):
        fail("deposit depths must be finite and at least 0")
    if not (math.isfinite(power) and power > 0):
        fail(f"power must be above 0, got {power}")
    out = np.zeros(mask.shape)
    idx = np.flatnonzero(mask)
    x = xc.ravel()[idx]
    y = yc.ravel()[idx]
    vals = np.empty(idx.size)
    for s in range(0, idx.size, chunk):
        dx = x[s:s + chunk, None] - px[None, :]
        dy = y[s:s + chunk, None] - py[None, :]
        d2 = dx * dx + dy * dy
        on = d2 == 0.0
        with np.errstate(divide="ignore"):
            w = np.where(on, 0.0, d2 ** (-0.5 * power))
        v = (w * pv).sum(axis=1) / w.sum(axis=1)
        hit = on.any(axis=1)
        if hit.any():
            v[hit] = pv[on[hit].argmax(axis=1)]
        vals[s:s + chunk] = v
    out.ravel()[idx] = vals
    return out


# ---------------------------------------------------------------- scores

def confusion(peak_depth, observed, scored, threshold=DEPTH_THRESHOLD):
    """TP, FP and FN cell counts (Barnhart et al. 2021, Section 6) over the
    cells where scored is True. Simulated inundation is peak_depth >
    threshold (strictly); observed is the mapped polygon as a bool grid."""
    peak_depth = np.asarray(peak_depth, float)
    observed = np.asarray(observed, bool)
    scored = np.asarray(scored, bool)
    if not (peak_depth.shape == observed.shape == scored.shape):
        fail("peak depth, observed and scored grids must have the same shape")
    if not np.all(np.isfinite(peak_depth[scored])):
        fail("peak depth is not finite in a scored cell")
    sim = (peak_depth > threshold) & scored
    obs = observed & scored
    tp = int(np.count_nonzero(sim & obs))
    fp = int(np.count_nonzero(sim & ~obs))
    fn = int(np.count_nonzero(~sim & obs))
    return tp, fp, fn


def omega_tm(tp, fp, fn):
    """Eqs 2-3: Omega_T = (TP - FP - FN)/(TP + FP + FN), Omega_Tm =
    (1 - Omega_T)/2, which is one minus the threat score. 0 is best."""
    n = tp + fp + fn
    if n <= 0:
        fail("no cell is inundated, observed or simulated: Omega_T undefined")
    return 0.5 * (1.0 - (tp - fp - fn) / n)


def threat_score(tp, fp, fn):
    n = tp + fp + fn
    if n <= 0:
        fail("no cell is inundated, observed or simulated: threat score undefined")
    return tp / n


def depth_deltas(d_obs, d_mod):
    """Delta_o and Delta_u: the sums of d_mod - d_obs where the model is
    deeper and of d_obs - d_mod where it is shallower, each divided by the
    sum of the observed depths.

    Our reading of Barnhart et al. (2021) Eqs 5-6 (PF-10 decision 4): as
    printed, they count r = d_o - d_m > 0 as over-prediction and divide by
    sum |r|, which makes Delta_o + Delta_u = 1, against the text (Delta_o
    unbounded, Delta_u at most 1) and Table 2 (sums 0.45 to 1.04)."""
    d_obs = np.asarray(d_obs, float)
    d_mod = np.asarray(d_mod, float)
    if d_obs.shape != d_mod.shape or d_obs.ndim != 1 or d_obs.size == 0:
        fail("observed and modelled depths must be lists of the same length, not empty")
    if not np.all(np.isfinite(d_obs)) or np.any(d_obs <= 0):
        fail("observed depths must be finite and above 0")
    if not np.all(np.isfinite(d_mod)) or np.any(d_mod < 0):
        fail("modelled depths must be finite and at least 0")
    total = d_obs.sum()
    over = np.where(d_mod > d_obs, d_mod - d_obs, 0.0).sum() / total
    under = np.where(d_mod < d_obs, d_obs - d_mod, 0.0).sum() / total
    return over, under


def cm(omega, delta_o, delta_u):
    """Eqs 7-8: Cm = (2 Omega_Tm + min(Delta_o, 1) + Delta_u)/4."""
    return 0.25 * (2.0 * omega + min(delta_o, 1.0) + delta_u)


def cm_table2(omega, delta_o, delta_u):
    """Cm as Barnhart et al. (2021) Table 2 reports it: all 18 columns
    there fit 0.5 Omega_Tm + 0.125 min(Delta_o, 1) + 0.125 Delta_u to
    within 0.0007 (the rounding of three-digit inputs), while Eq 8 as
    printed gives the depth terms twice that weight (0.06 to 0.13 more).
    It equals Eq 8 with the depth term halved, (Delta_o + Delta_u) / 2.
    Use this one to compare with Table 2."""
    return 0.5 * omega + 0.125 * (min(delta_o, 1.0) + delta_u)
