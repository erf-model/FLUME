#ifndef FLUME_RECONSTRUCT_H_
#define FLUME_RECONSTRUCT_H_

#include "FLUME_State.H"

#include <AMReX_Algorithm.H>
#include <AMReX_Array4.H>
#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_IntVect.H>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <limits>

namespace flume {

/**
 * The minmod limiter: zero where `a` and `b` differ in sign (or one is zero),
 * otherwise the one of smaller magnitude.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
minmod (amrex::Real a, amrex::Real b) noexcept
{
    const amrex::Real zero = amrex::Real(0.0);
    if (a > zero && b > zero) { return (a < b) ? a : b; }
    if (a < zero && b < zero) { return (a > b) ? a : b; }
    return zero;
}

/**
 * The van Albada limiter: zero where `a` and `b` differ in sign (or one is
 * zero), otherwise a b (a + b) / (a^2 + b^2), which lies between the smaller
 * of the two and 1.21 times it. Unlike minmod it changes smoothly where |a|
 * and |b| cross: the sub-grid channels use it (FLUME_Channels.cpp), whose
 * steady transcritical flows minmod's switch there kept from settling.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
van_albada (amrex::Real a, amrex::Real b) noexcept
{
    // The divisor is kept above 0 so that a vectorised loop, which computes
    // both sides of the select, does not form 0 / 0 where a = b = 0.
    const amrex::Real ab = a * b;
    const amrex::Real den = amrex::max(a * a + b * b, std::numeric_limits<amrex::Real>::min());
    return (ab > amrex::Real(0.0)) ? ab * (a + b) / den : amrex::Real(0.0);
}

//! What a cell presents on its low and on its high side along one direction.
struct CellSides
{
    amrex::Real h_lo;  //!< depth on the low side, m
    amrex::Real h_hi;  //!< depth on the high side, m
    amrex::Real z_lo;  //!< bed on the low side minus the bed of the cell, m
    amrex::Real z_hi;  //!< bed on the high side minus the bed of the cell, m
    amrex::Real un_lo; //!< velocity along the direction on the low side, m/s
    amrex::Real un_hi; //!< and on the high side
    amrex::Real ut_lo; //!< velocity across the direction on the low side, m/s
    amrex::Real ut_hi; //!< and on the high side
    amrex::Real d_eta; //!< limited difference of the surface elevation over the cell, m
};

/**
 * Piecewise-linear reconstruction of cell `c` along the direction of the unit
 * vector `e` (Docs/sphinx_doc/theory/Discretization.rst). `a` is the state, `z` the bed;
 * `i_norm` and `i_tang` are the components of the discharge along and across
 * the direction. Reads the cells c - e, c and c + e.
 *
 * The surface elevation and the two velocities each get a minmod difference
 * from the two one-sided differences. With `wet_bed_slope`
 * (flume.wet_bed_slope = 1) and both neighbours wet, the bed gets the minmod
 * difference of the bed alone and the depth the rest of the surface,
 * d_h = d_eta - d_z, as long as |d_h| <= h: the bed on the sides then does
 * not change with the state, and a steady flow over a sloping bed is not
 * disturbed by a bed that follows the depth from step to step. Otherwise
 * (a dry neighbour, a step of the bed larger than the depth, or
 * wet_bed_slope false) the depth gets its own minmod difference and the bed
 * follows from the surface and the depth. The depth on a side is the depth
 * of the cell plus or minus half its difference, and is >= 0. In both forms
 * a level surface stays level on both sides whatever the bed does. Only
 * differences of bed elevations enter, so no digits are lost when the
 * elevations are large.
 *
 * The velocity on a side is weighted with the depth on the other side, so
 * that the mean of depth times velocity over the two sides is the discharge
 * of the cell.
 *
 * A cell whose depth is at or below `dry_depth` is not reconstructed: both
 * sides hold its own depth and bed and no velocity. The velocity of a dry
 * neighbour counts as zero.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE CellSides
reconstruct (const amrex::Array4<const amrex::Real>& a, const amrex::Array4<const amrex::Real>& z,
             const amrex::IntVect& c, const amrex::IntVect& e, int i_norm, int i_tang,
             amrex::Real dry_depth, bool wet_bed_slope) noexcept
{
    const amrex::Real zero = amrex::Real(0.0);
    const amrex::Real half = amrex::Real(0.5);
    const amrex::Real h0 = a(c, State::h);
    if (!(h0 > dry_depth)) { return {h0, h0, zero, zero, zero, zero, zero, zero, zero}; }

    const amrex::IntVect m = c - e;
    const amrex::IntVect p = c + e;
    const amrex::Real hm = a(m, State::h);
    const amrex::Real hp = a(p, State::h);
    const amrex::Real dh_m = h0 - hm;
    const amrex::Real dh_p = hp - h0;
    const amrex::Real dz_m = z(c) - z(m);
    const amrex::Real dz_p = z(p) - z(c);
    const amrex::Real d_eta = minmod(dh_m + dz_m, dh_p + dz_p);
    // Where the three cells are wet the bed gets its own minmod difference,
    // from the bed alone, and the depth takes the rest of the surface: the
    // bed on the sides does not change with the state. Where that depth
    // difference exceeds the depth of the cell (a step of the bed), next to
    // a dry cell, or with wet_bed_slope false, the depth gets its own minmod
    // difference instead.
    const amrex::Real dz_bed = minmod(dz_m, dz_p);
    const bool wet = wet_bed_slope && hm > dry_depth && hp > dry_depth;
    const amrex::Real dh = (wet && amrex::Math::abs(d_eta - dz_bed) <= h0) ? d_eta - dz_bed
                                                                   : minmod(dh_m, dh_p);
    const amrex::Real dz = d_eta - dh;

    const amrex::Real un0 = a(c, i_norm) / h0;
    const amrex::Real ut0 = a(c, i_tang) / h0;
    const amrex::Real un_m = (hm > dry_depth) ? a(m, i_norm) / hm : zero;
    const amrex::Real ut_m = (hm > dry_depth) ? a(m, i_tang) / hm : zero;
    const amrex::Real un_p = (hp > dry_depth) ? a(p, i_norm) / hp : zero;
    const amrex::Real ut_p = (hp > dry_depth) ? a(p, i_tang) / hp : zero;
    const amrex::Real dun = minmod(un0 - un_m, un_p - un0);
    const amrex::Real dut = minmod(ut0 - ut_m, ut_p - ut0);

    CellSides s{};
    s.h_lo = h0 - half * dh;
    s.h_hi = h0 + half * dh;
    s.z_lo = -half * dz;
    s.z_hi = half * dz;
    // |dh| <= h0, so the two weights lie between 1/4 and 3/4.
    const amrex::Real w_lo = half * s.h_hi / h0;
    const amrex::Real w_hi = half * s.h_lo / h0;
    s.un_lo = un0 - w_lo * dun;
    s.un_hi = un0 + w_hi * dun;
    s.ut_lo = ut0 - w_lo * dut;
    s.ut_hi = ut0 + w_hi * dut;
    s.d_eta = d_eta;
    return s;
}

} // namespace flume

#endif
