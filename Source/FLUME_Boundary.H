#ifndef FLUME_BOUNDARY_H_
#define FLUME_BOUNDARY_H_

#include "FLUME_Inputs.H"

#include <AMReX_Array.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <string>
#include <vector>

namespace flume {

/**
 * The sides of the domain and how their ghost cells are filled.
 *
 * Between boxes and across a periodic side of the domain a ghost cell takes
 * the value of the cell it covers. A side that is not periodic is made of
 * segments (flume.bc.*), each a run of boundary cells with one type; the
 * cells no segment covers are walls. So without flume.bc.segments every side
 * that is not periodic is a wall.
 *
 *   wall      the ghost cells mirror the cells inside (the second layer the
 *             second cell), with the discharge normal to the side negated:
 *             no water crosses it.
 *   outflow   water leaves and does not enter. Beside a boundary cell whose
 *             discharge along the normal is zero or points out of the domain,
 *             every ghost layer takes that cell (zero gradient, also of the
 *             bed): water leaves as the flow at the side carries it, and a
 *             wave leaves with little reflection. Beside a boundary cell
 *             whose discharge points into the domain the ghost layers are
 *             those of a wall, so the mass flux of the face is zero. Still
 *             water over a boundary cell lower than the cell inside is
 *             weakly unstable (FLUME_Boundary.cpp); here the disturbance can
 *             only drain the water. At second order the limited slope of the
 *             first ghost layer of a copy is zero (minmod of a zero
 *             difference), so what the second layer holds changes no result;
 *             it is a copy so that it is finite.
 *   zero_gradient
 *             every ghost layer takes the boundary cell, whatever the
 *             direction of the flow: water leaves or enters. The ghost cells
 *             rise with the boundary cell, so nothing bounds the water that
 *             enters (Docs/sphinx_doc/theory/Boundaries.rst): for flow that
 *             is known to leave, and for comparison with outflow.
 *   discharge the ghost cells are filled as for zero_gradient; the fluxes on the
 *             faces of the side then come from the inflow hydrograph of the
 *             segment, not from the ghost cells (FLUME_Inflow.H).
 *   stage     the ghost cells are filled as for zero_gradient, and the bed
 *             stays so; Stage::fill then writes the state of the prescribed
 *             level over the ghost cells of the state (FLUME_Stage.H).
 *   normal_depth, rating_curve
 *             the ghost cells are filled as for zero_gradient, and the bed
 *             stays so; RatingCurve::fill then writes the state of the
 *             depth-discharge law over the ghost cells of the state
 *             (FLUME_RatingCurve.H).
 *
 * The bed outside every piece but a wall or a zero_gradient piece (the
 * plain copy, bed included) continues the slope of the bed
 * next to the side (flume.bc.extrapolate_bed = 1, the default): ghost layer
 * m takes z_b + m s, z_b the bed of the boundary cell and s the minmod of
 * the two differences of the bed between the boundary cell and the two
 * cells inside it (outward: z_b - z_1 and z_1 - z_2). A plane bed goes on as
 * a plane, and a step or a spike of the bed at the side gives s = 0, the
 * copy. The ghost cells of the state of a zero_gradient or a discharge
 * piece stay a copy of the boundary cell: the flow goes on with its depth
 * (along the continued bed for a discharge piece). So do those of every other piece where the
 * water of the boundary cell leaves faster than a wave (q_n^2 >= g h^3): no
 * wave comes back in, and they stay as the side filled them. Elsewhere,
 * where a ghost cell and the boundary cell hold water (keep_surface), the
 * ghost cells of a stage, a normal_depth or a rating_curve piece keep the
 * level of the side over the continued bed, with its discharge where the
 * ghost cell is deeper and its velocity where it is shallower. Those of an
 * outflow piece keep the velocity, and the surface of the cell they mirror
 * where the water would enter; where it leaves or is still, the surface goes
 * on with the minmod slope of the surface of the boundary cell and the two
 * cells inside it, bounded by that of the continued bed and never rising
 * outward. Still water stays still, uniform flow down a plane stays uniform,
 * and on a level bed the ghost cell is the copy.
 * Without the slope the first and last faces of a sloping
 * channel see a level bed, and the cells next to them half the slope of the
 * bed (Docs/sphinx_doc/theory/Boundaries.rst). A domain fewer than three
 * cells long across the side keeps the copy. With
 * flume.bc.extrapolate_bed = 0 the bed is copied, as written above.
 *
 * No kernel reads a corner ghost cell (one that is outside the box in both x
 * and y). Those outside a side that is not periodic are not filled.
 */
class Boundary
{
public:
    //! A run of boundary cells of one side, cells lo to hi along the side.
    struct Piece
    {
        int lo = 0;
        int hi = -1;
        BoundaryType type = BoundaryType::wall;
    };

    //! Resolve the segments of `in` on the grid of `geom` (flume.bc.*; the
    //! cells of each segment were checked by read_inputs) and print them.
    Boundary (const Inputs& in, const amrex::Geometry& geom);

    //! Fill the ghost cells of the state (h, hu, hv): one layer, or two for
    //! the second-order scheme.
    void fill_state (amrex::MultiFab& state) const;

    /**
     * Fill the ghost cells of the bed elevation: as the state, with no sign
     * change at a wall.
     *
     * Across a periodic side in direction d with continued_slope[d] not 0, a
     * ghost cell then adds continued_slope[d] times its distance from the cell
     * it covers (flume.bed.continue_slope): the plane of the bed goes on beyond
     * the side. Pass 0 0 for a bed that repeats. With flume.bc.extrapolate_bed
     * = 1 the ghost cells outside every piece but a wall or a zero_gradient
     * piece continue the slope
     * of the bed next to the side (above).
     */
    void fill_bed (amrex::MultiFab& bed, const amrex::Array<amrex::Real, 2>& continued_slope) const;

    /**
     * With flume.bc.extrapolate_bed = 1, where a ghost cell and its
     * boundary cell both hold more than `dry_depth`: outside every stage,
     * normal_depth and rating_curve piece set the depth to
     * max(h + z_b - z_g, 0) and keep the discharge where the ghost cell
     * gets deeper, the velocity where it gets shallower. Outside an outflow piece
     * keep the velocity and set the depth to max(h + z_s - z_g, 0) where the
     * water would enter (z_s the bed of the cell mirrored), and to
     * max(h + m (min(minmod(s_eta, s_z), 0) - s_z), 0) where it leaves or is
     * still: m the ghost layer, s_z the slope of the continued bed outward,
     * s_eta the minmod of the two outward differences of the surface over
     * the boundary cell and the two cells inside it (0 if one of those two
     * is dry).
     * Leave the ghost cells of a boundary cell whose water leaves with
     * q_n^2 >= `gravity` h^3 as they are. z_b is the bed of the boundary
     * cell and z_g that of the ghost cell (both of `bed`, filled by
     * fill_bed). Call after fill_state
     * and the fills of the stage and rating segments, with the bed the
     * fluxes take. Does nothing with flume.bc.extrapolate_bed = 0.
     */
    void keep_surface (amrex::MultiFab& state, const amrex::MultiFab& bed,
                       amrex::Real gravity, amrex::Real dry_depth) const;

    //! The pieces of side `side` (0 low, 1 high) across direction d, in order
    //! along the side, covering every boundary cell. Empty for a periodic
    //! direction.
    [[nodiscard]] const std::vector<Piece>& pieces (int d, int side) const
    {
        return m_pieces[d][side];
    }

private:
    amrex::Geometry m_geom;
    amrex::Array<amrex::Array<std::vector<Piece>, 2>, 2> m_pieces;
    //! flume.bc.extrapolate_bed
    bool m_extrapolate_bed = true;
};

} // namespace flume

#endif
