#ifndef FLUME_RATINGCURVE_H_
#define FLUME_RATINGCURVE_H_

#include "FLUME_Inputs.H"
#include "FLUME_Stage.H"

#include <AMReX_Algorithm.H>
#include <AMReX_Array.H>
#include <AMReX_Box.H>
#include <AMReX_Extension.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace flume {

/**
 * The depth-discharge law of the face of one boundary cell: the discharge
 * per unit width that leaves, q (m2/s, >= 0), for the depth h (m) at the
 * face.
 *
 *   n == 0   Manning's law of uniform flow, q = kappa h^(5/3), with
 *            kappa = sqrt(S) / n_M: S the slope of the friction line
 *            (flume.bc.<name>.slope) and n_M the Manning coefficient of the
 *            cell (a normal_depth segment).
 *   n > 0    q = h Q(e) / A(e) at the surface elevation e = z + h, z the bed
 *            of the cell (a rating_curve segment). Q(e), m3/s, is the curve
 *            of the segment and A(e), m2, its wet section,
 *            the sum over its cells of width * max(e - bed, 0): every face
 *            takes the mean velocity Q / A of the section at its own level.
 *            Under one level e over the segment the faces sum to Q(e). Both
 *            are linear between the nodes eta[0] < ... < eta[n-1] (the
 *            elevations of the file and the beds of the cells), with the
 *            values q[] and area[]. Below eta[0], and at it, Q is 0. Above
 *            eta[n-1] they go on with the slopes dq_top and da_top.
 *
 * The pointers are to device memory that the RatingCurve object owns.
 */
struct RatingLaw
{
    amrex::Real kappa = amrex::Real(0.0);
    int n = 0;
    const amrex::Real* eta = nullptr;
    const amrex::Real* q = nullptr;
    const amrex::Real* area = nullptr;
    amrex::Real dq_top = amrex::Real(0.0);
    amrex::Real da_top = amrex::Real(0.0);
    //! 1 / width of a cell along the side, 1/m: no face takes more than the
    //! whole of Q (h / A is at most this, but for rounding).
    amrex::Real inv_width = amrex::Real(0.0);
    amrex::Real z = amrex::Real(0.0);
};

//! The discharge per unit width of `law` for the depth h (m, >= 0) at the face.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
rating_unit_discharge (const RatingLaw& law, amrex::Real h) noexcept
{
    const amrex::Real zero = amrex::Real(0.0);
    if (!(h > zero)) { return zero; }
    if (law.n == 0) { return law.kappa * h * std::cbrt(h * h); }
    const amrex::Real e = law.z + h;
    if (!(e > law.eta[0])) { return zero; }
    // The last node at or below e.
    int lo = 0;
    int hi = law.n - 1;
    while (hi > lo) {
        const int mid = lo + (hi - lo + 1) / 2;
        if (law.eta[mid] <= e) { lo = mid; } else { hi = mid - 1; }
    }
    amrex::Real q = zero;
    amrex::Real a = zero;
    if (lo == law.n - 1) {
        q = law.q[lo] + law.dq_top * (e - law.eta[lo]);
        a = law.area[lo] + law.da_top * (e - law.eta[lo]);
    } else {
        const amrex::Real w = (e - law.eta[lo]) / (law.eta[lo + 1] - law.eta[lo]);
        q = law.q[lo] + w * (law.q[lo + 1] - law.q[lo]);
        a = law.area[lo] + w * (law.area[lo + 1] - law.area[lo]);
    }
    if (!(a > zero)) { return zero; }
    return q * amrex::min(h / a, law.inv_width);
}

//! The state outside a normal_depth or rating_curve segment (rating_ghost).
struct RatingGhost
{
    amrex::Real h;   //!< depth, m
    amrex::Real un;  //!< velocity along the normal that points out, m/s
    //! Whether the law lets no water out and the state is the mirror of the
    //! boundary cell, as at a wall.
    bool wall;
    //! The depth at the face at which the law was read to set this state,
    //! m: the depth the law holds, or the critical depth where the law asks
    //! for more than the critical flow. 0 where the law does not act (a dry
    //! cell, a wall, water that leaves faster than the waves).
    amrex::Real held;
};

/**
 * The state outside the side of a normal_depth or rating_curve segment, for
 * the law of the face and the boundary cell: depth `h` (m; pass 0 for a cell
 * at or below the dry depth) and velocity `un` (m/s) along the normal that
 * points out of the domain (Docs/sphinx_doc/theory/Boundaries.rst). With
 * c = sqrt(g h) and R = un + 2 c, which the characteristic of speed un + c
 * carries out of the domain:
 *
 *   The face state (h_s, u_s) keeps R and lies on the law:
 *   u_s = R - 2 c_s, c_s = sqrt(g h_s), and h_s u_s = q(h_s). Along R the
 *   discharge h_s u_s rises from 0 at c_s = R / 2 to the critical discharge
 *   at c_s = R / 3; the tranquil branch is c_s in [R / 3, R / 2]. Where q
 *   rises with the depth the two cross once there, and bisection on c_s
 *   finds the crossing (one halving per bit of the mantissa). Where the
 *   share of a face of a rating curve falls as the level rises
 *   (count_falling_shares in FLUME_RatingCurve.cpp) there can be more than
 *   one crossing, and bisection finds one of them.
 *
 *   The state outside is then that of a stage segment whose level is
 *   z + h_s: stage_ghost(h_s, h, un), with its rules for water that leaves
 *   faster than the waves.
 *
 *   q above the critical discharge at c_s = R / 3: the law would draw more
 *   than the critical flow. The state is the critical point, as for a stage
 *   below the critical depth: the water falls freely off the side.
 *
 *   q = 0 at c_s = R / 2 (the level is at or below the first elevation of a
 *   curve): no water leaves. The state is the mirror of the cell, (h, -un),
 *   and `wall` is set: RatingCurve::fill then mirrors the cells inside layer
 *   by layer, so the face is a wall at both orders and water at rest stays
 *   at rest to round-off.
 *
 *   A dry cell, or R <= 0 (the water moves away from the side faster than
 *   twice its wave speed): the state is dry.
 *
 * u_s >= 0 by construction. The flux of the solver between the cell and
 * this state can still point in where the held depth is far above that of
 * the cell; RatingCurve::close_inflow sets such a flux to zero.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
RatingGhost
rating_ghost (const RatingLaw& law, amrex::Real h, amrex::Real un, amrex::Real g,
              amrex::Real dry) noexcept
{
    const amrex::Real zero = amrex::Real(0.0);
    if (!(h > zero)) { return {zero, zero, false, zero}; }
    const amrex::Real c = std::sqrt(g * h);
    const amrex::Real r = un + amrex::Real(2.0) * c;
    if (!(r > zero)) { return {zero, zero, false, zero}; }
    const amrex::Real c_rest = amrex::Real(0.5) * r;
    // Water at rest: its own depth, which sqrt and square would not give
    // back to the last bit, so a level at the first elevation is a wall.
    const amrex::Real h_rest = (un == zero) ? h : c_rest * c_rest / g;
    if (!(rating_unit_discharge(law, h_rest) > zero)) {
        return {h, -un, true, zero};
    }
    const amrex::Real c_crit = r / amrex::Real(3.0);
    const amrex::Real h_crit = c_crit * c_crit / g;
    if (!(h_crit * c_crit > rating_unit_discharge(law, h_crit))) {
        // The law asks for the critical flow or more: the critical point,
        // which stage_ghost gives for a level at the bed.
        const StageGhost s = stage_ghost(zero, h, un, g, dry);
        return {s.h, amrex::max(s.un, zero), false, h_crit};
    }
    amrex::Real held = zero;
    {
        // The flow of R is above the law at c_lo and at or below it at c_hi.
        amrex::Real c_lo = c_crit;
        amrex::Real c_hi = c_rest;
        for (int it = 0; it < std::numeric_limits<amrex::Real>::digits; ++it) {
            const amrex::Real c_mid = amrex::Real(0.5) * (c_lo + c_hi);
            const amrex::Real h_mid = c_mid * c_mid / g;
            if (h_mid * (r - amrex::Real(2.0) * c_mid) > rating_unit_discharge(law, h_mid)) {
                c_lo = c_mid;
            } else {
                c_hi = c_mid;
            }
        }
        held = c_lo * c_lo / g;
    }
    const StageGhost s = stage_ghost(held, h, un, g, dry);
    // The critical point of stage_ghost (water that leaves faster than the
    // waves) is not a state of the law.
    const bool on_law = held > dry && s.h == held;
    return {s.h, amrex::max(s.un, zero), false, on_law ? held : zero};
}

/**
 * Outflow by a depth-discharge law on boundary segments:
 *
 *   flume.bc.<name>.type = normal_depth   the flow leaves as uniform flow on
 *       the slope flume.bc.<name>.slope with the Manning coefficient of each
 *       boundary cell: q = sqrt(S) h^(5/3) / n per unit width.
 *   flume.bc.<name>.type = rating_curve   the segment passes the discharge
 *       Q(e) of the curve flume.bc.<name>.file, lines of a surface elevation
 *       e (m, on the datum of the bed) and a discharge (m3/s), shared among
 *       its faces by their depth (RatingLaw).
 *
 * The ghost cells of the segment take the state of rating_ghost, or the
 * mirror of the cells inside where the law lets no water out. The ghost bed
 * continues the slope of the bed (Boundary::fill_bed), and
 * Boundary::keep_surface then holds the level and the discharge over it
 * (with flume.bc.extrapolate_bed = 0 the ghost bed is that of the boundary
 * cell and the state stays as filled). The velocity along
 * the side is that of the boundary cell. The fluxes of the faces then come
 * from the solver as for any face, but that a mass flux that points in is
 * set to zero (close_inflow), and the water balance counts them
 * (column out_<name>). Water leaves and does not enter.
 *
 * The law depends on the state alone, so a checkpoint holds nothing of its
 * own.
 */
class RatingCurve
{
public:
    /**
     * The normal_depth and rating_curve segments of `in` on the grid of
     * `geom`. `bed` holds the bed of the run with its ghost cells filled.
     * `manning` is the Manning coefficient of the cells (no ghost cells), or
     * null without friction. Reads each curve (collective), checks it and
     * prints it; aborts where a normal_depth segment has a boundary cell
     * whose Manning coefficient is not above 0.
     */
    RatingCurve (const Inputs& in, const amrex::Geometry& geom, const amrex::MultiFab& bed,
                 const amrex::MultiFab* manning);

    //! Whether there is no normal_depth and no rating_curve segment.
    [[nodiscard]] bool empty () const { return m_segments.empty(); }

    //! The cells beside the faces whose fluxes close_inflow writes
    //! (FLUME_DryBoxes.H: their boxes are never left out of a stage).
    [[nodiscard]] std::vector<amrex::Box> face_cells () const;

    /**
     * Fill the ghost cells of `state` outside each segment, from the
     * boundary cells of `state` and of `bed` (which holds at least the ghost
     * layers of `state`). Call after Boundary::fill_state, as Stage::fill.
     */
    void fill (amrex::MultiFab& state, const amrex::MultiFab& bed) const;

    /**
     * Keep the faces of each segment one-way in the fluxes `flux` of a
     * stage (flux[d] across direction d): where the mass flux of the solver
     * points into the domain, it and the flux of momentum along the side
     * are set to zero. The state of rating_ghost lies on the invariant of
     * the cell; where the law holds a depth far above that of the cell
     * (thin water that arrives faster than the law lets it leave), the flux
     * of the solver between the two can point in. Call after the fluxes
     * are computed and before the outflow limit and the water balance.
     */
    void close_inflow (amrex::Array<amrex::MultiFab, 2>& flux) const;

    /**
     * The largest wave rate, 1/s, of the states outside the segments,
     * (|u_g| + c_g) / dn + c_g / dt as Stage::max_rate counts it. Zero
     * without a segment. Aborts when the level a rating curve holds at a
     * face is above the last elevation of its file. Collective.
     */
    [[nodiscard]] amrex::Real max_rate (const amrex::MultiFab& state,
                                        const amrex::MultiFab& bed) const;

private:
    struct Segment
    {
        std::string name;
        int d = 0;
        int high = 0;
        int lo = 0;
        int hi = -1;
        bool curve = false;    //!< rating_curve; else normal_depth
        amrex::Real root_slope = amrex::Real(0.0);  //!< sqrt(slope), normal_depth
        std::string file;      //!< the curve file, for messages
        amrex::Real top = amrex::Real(0.0);  //!< last elevation of the file, m
        amrex::Gpu::DeviceVector<amrex::Real> eta;
        amrex::Gpu::DeviceVector<amrex::Real> q;
        amrex::Gpu::DeviceVector<amrex::Real> area;
        amrex::Real dq_top = amrex::Real(0.0);
        amrex::Real da_top = amrex::Real(0.0);
    };

    //! The law of segment `s` but for what changes from cell to cell.
    [[nodiscard]] RatingLaw law (const Segment& s) const;

    amrex::Geometry m_geom;
    amrex::Real m_gravity = amrex::Real(9.81);
    amrex::Real m_dry_depth = amrex::Real(0.0);
    //! The Manning coefficient with the ghost layers of the bed, filled
    //! between boxes and across periodic sides; defined with a normal_depth
    //! segment only.
    amrex::MultiFab m_manning;
    std::vector<Segment> m_segments;
};

} // namespace flume

#endif
