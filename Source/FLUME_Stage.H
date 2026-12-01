#ifndef FLUME_STAGE_H_
#define FLUME_STAGE_H_

#include "FLUME_Inputs.H"
#include "FLUME_TimeTable.H"

#include <AMReX_Algorithm.H>
#include <AMReX_Extension.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace flume {

//! The state outside a stage segment: depth, m, and velocity along the
//! normal that points out of the domain, m/s.
struct StageGhost
{
    amrex::Real h;
    amrex::Real un;
};

/**
 * The state outside the side of a stage segment, for the prescribed depth
 * `d` = level - bed of the boundary cell (m, of either sign) and the
 * boundary cell: depth `h` (m; pass 0 for a cell at or below the dry depth)
 * and velocity `un` (m/s) along the normal that points out of the domain
 * (Docs/sphinx_doc/theory/Boundaries.rst). With c = sqrt(g h):
 *
 *   The prescribed depth h_g is d, or 0 when d <= dry. The characteristic of
 *   speed un + c leaves the domain and carries un + 2 c from inside. The
 *   state outside keeps it: u_g = un + 2 (c - c_g), c_g = sqrt(g h_g). The
 *   two-rarefaction state of the solver between the cell and this state is
 *   this state itself, so the depth at the face is h_g.
 *
 *   u_g > c_g (the level is below the critical depth of the water that
 *   leaves): the level cannot hold the water back. The state is the
 *   critical point of the rarefaction from the cell: c_s = (un + 2 c) / 3,
 *   depth c_s^2 / g, velocity c_s. A level below the bed is the case
 *   h_g = 0: the water falls freely off the side.
 *
 *   u_g < -c_g (the level would drive the water in faster than the waves):
 *   the level alone does not set such a flow; the velocity is kept at -c_g,
 *   the critical speed at the prescribed depth. A dry cell beside a
 *   level above its bed is the case h = 0.
 *
 *   Water that leaves faster than the waves (un >= c) passes any level
 *   below its conjugate depth, h (sqrt(1 + 8 un^2 / (g h)) - 1) / 2: a jump
 *   to such a level would move out of the domain. The state is then the
 *   critical point above, whose two-rarefaction state has u - c = 0: the
 *   solver takes the flux of the cell, and the level does not act. Under a
 *   level above the conjugate depth the state is (h_g, u_g), and the solver
 *   sends a jump into the domain.
 *
 * Water at rest under the level (un = 0, h = d) gives h_g = h, u_g = 0
 * exactly.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
StageGhost
stage_ghost (amrex::Real d, amrex::Real h, amrex::Real un, amrex::Real g,
             amrex::Real dry) noexcept
{
    const amrex::Real zero = amrex::Real(0.0);
    const amrex::Real hg = (d > dry) ? d : zero;
    const amrex::Real cg = std::sqrt(g * hg);
    if (!(h > zero)) { return {hg, -cg}; }
    const amrex::Real c = std::sqrt(g * h);
    const amrex::Real ug = un + amrex::Real(2.0) * (c - cg);
    // Water that leaves faster than the waves passes any level below its
    // conjugate depth: a jump to that level would move out of the domain.
    // The compiler may evaluate the division below before the return above
    // (h = 0 in a dry cell would then give 0/0 and trip
    // amrex.fpe_trap_invalid), and it may drop a test of h made only for
    // that. The floor below holds on every path and leaves g * h unchanged
    // for any depth above the smallest normal number.
    const amrex::Real gh = amrex::max(g * h, std::numeric_limits<amrex::Real>::min());
    const bool passes = un >= c
        && amrex::Real(2.0) * hg < h * (std::sqrt(amrex::Real(1.0) + amrex::Real(8.0) * un * un / gh) - amrex::Real(1.0));
    if (ug > cg || passes) {
        const amrex::Real cs = (un + amrex::Real(2.0) * c) / amrex::Real(3.0);
        return {cs * cs / g, cs};
    }
    return {hg, amrex::max(ug, -cg)};
}

/**
 * Prescribed water levels on boundary segments (flume.bc.<name>.type =
 * stage): the surface elevation eta(t), m, on the datum of the bed, from one
 * value (flume.bc.<name>.level) or a file (flume.bc.<name>.file), holds at
 * the faces of the segment. Water enters or leaves as the level and the
 * flow inside decide: a tide or a river level at an outlet, a level that
 * backs water up into the domain.
 *
 * The ghost cells of the segment take the state of stage_ghost for the
 * depth eta(t) - z, z the bed of the boundary cell. The ghost bed continues
 * the slope of the bed (Boundary::fill_bed), and Boundary::keep_surface then
 * holds the level over it, with the discharge where the ghost cell is deeper
 * than filled and the velocity where it is shallower (with
 * flume.bc.extrapolate_bed = 0 the ghost bed is that of the boundary cell
 * and the state stays as filled). The momentum along the side is
 * that of the boundary cell where the water leaves and zero where it enters.
 * The fluxes of the faces then come from the solver as for any face, so the
 * hydrostatic reconstruction and the outflow limit act as inside, and the
 * water balance counts the faces (column out_<name>, below 0 for water that
 * entered).
 *
 * Nothing changes from step to step but the time, so a checkpoint holds
 * nothing of its own.
 */
class Stage
{
public:
    //! The stage segments of `in` on the grid of `geom`: reads each file
    //! (collective) and prints the level.
    Stage (const Inputs& in, const amrex::Geometry& geom);

    //! Whether there is no stage segment.
    [[nodiscard]] bool empty () const { return m_segments.empty(); }

    /**
     * Fill the ghost cells of `state` outside each stage segment for the
     * level at `time` (s), from the boundary cells of `state` and of `bed`
     * (which holds at least the ghost layers of `state`). Call after
     * Boundary::fill_state: in a box that does not touch the side the
     * boundary cell is a ghost cell, which that call has filled.
     */
    void fill (amrex::MultiFab& state, const amrex::MultiFab& bed, double time) const;

    /**
     * The largest wave rate, 1/s, of the states outside the stage segments
     * with any level from `t0` to `t1` (t1 may be +infinity):
     * (|u_g| + c_g) / dn + c_g / dt, dn the cell size along the normal and
     * dt along the side, as max_wave_rate of FLUME_TimeStep.H counts a cell.
     * |u_g| + c_g is largest at the lowest or at the highest level of the
     * span (it falls and then rises with the level), and the second term at
     * the highest, so both ends are taken. Zero without a stage segment.
     * Collective.
     */
    [[nodiscard]] amrex::Real max_rate (const amrex::MultiFab& state, const amrex::MultiFab& bed,
                                        double t0, double t1) const;

private:
    struct Segment
    {
        std::string name;
        int d = 0;
        int high = 0;
        int lo = 0;
        int hi = -1;
        TimeTable level;  //!< surface elevation, m
    };

    amrex::Geometry m_geom;
    amrex::Real m_gravity = amrex::Real(9.81);
    amrex::Real m_dry_depth = amrex::Real(0.0);
    std::vector<Segment> m_segments;
};

} // namespace flume

#endif
