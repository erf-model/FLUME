#ifndef FLUME_FACELINE_H_
#define FLUME_FACELINE_H_

#include "FLUME_Checkpoint.H"
#include "FLUME_Reconstruct.H"
#include "FLUME_Riemann.H"
#include "FLUME_State.H"

#include <AMReX_Array.H>
#include <AMReX_Box.H>
#include <AMReX_Extension.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_IntVect.H>
#include <AMReX_MFIter.H>
#include <AMReX_MultiFab.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_REAL.H>

#include <string>

namespace flume {

/**
 * What the weirs (FLUME_Weirs.H) and the bridges (FLUME_Bridges.H) share: a
 * straight line of cell faces along x or along y, placed from two points of
 * the inputs, and the kernels that read the cells on its two sides.
 */

/**
 * The depths the scheme presents to the face between cell `L` and cell
 * `R = L + e`: the calls of compute_fluxes (order 1) and of
 * compute_fluxes_second_order (order 2), which the bed-slope terms repeat.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE FaceDepths
scheme_face_depths (const amrex::Array4<const amrex::Real>& a,
                    const amrex::Array4<const amrex::Real>& z, const amrex::IntVect& L,
                    const amrex::IntVect& R, const amrex::IntVect& e, int i_norm, int i_tang,
                    amrex::Real dry_depth, int order, bool wet_bed_slope) noexcept
{
    if (order == 2) {
        const CellSides lo = reconstruct(a, z, L, e, i_norm, i_tang, dry_depth, wet_bed_slope);
        const CellSides hi = reconstruct(a, z, R, e, i_norm, i_tang, dry_depth, wet_bed_slope);
        const amrex::Real dz = (z(R) - z(L)) + (hi.z_lo - lo.z_hi);
        return face_depths(lo.h_hi, amrex::Real(0.0), hi.h_lo, dz, dry_depth);
    }
    return face_depths(a(L, State::h), z(L), a(R, State::h), z(R), dry_depth);
}

//! The faces of one line and the cells on its two sides.
struct FaceLine
{
    int d = 0;            //!< the faces lie across direction d
    amrex::Box faces;     //!< the faces, of the type of flux[d]
    amrex::Box high;      //!< the cells on the high side of the faces
    amrex::Box low;       //!< the cells on the low side
};

/**
 * Places the line of `kind` ("weir" or "bridge") `name` from `start` to `end`
 * (which share x or y, not both, inside the domain) on the faces of `geom`:
 * the faces of the grid line nearest to the two points, beside the cells
 * whose centre lies between them. `key` is the prefix of its keys
 * ("flume.weirs.<name>."). Aborts, naming the keys, when the points lie
 * midway between two grid lines, the line is on the edge of the domain, or
 * it holds no face. In double precision with a tolerance, so single and
 * double precision give the same faces. Writes the position in `where` for
 * the start-up line.
 */
FaceLine place_face_line (const std::string& kind, const std::string& key,
                          const std::string& name, const amrex::Array<amrex::Real, 2>& start,
                          const amrex::Array<amrex::Real, 2>& end, const amrex::Geometry& geom,
                          std::string& where);

/**
 * Aborts when `line` shares a face with `other` (same kind, `kind`) or lies
 * on a neighbouring grid line across the same direction, with one cell
 * between them. `key` is the prefix of the keys of `line`, `family` that of
 * the kind ("flume.weirs.").
 */
void check_same_kind (const std::string& kind, const std::string& key, const std::string& family,
                      const std::string& name, const FaceLine& line,
                      const std::string& other_name, const FaceLine& other);

/**
 * The highest bed (with the buildings) of the cells on the two sides of
 * `line`. Aborts when a building cell is beside it. Collective.
 */
amrex::Real bed_beside (const std::string& kind, const std::string& key, const std::string& name,
                        const FaceLine& line, const amrex::MultiFab& bed,
                        const amrex::MultiFab* buildings);

//! Add 1 to `count` in the cells on the two sides of `line`, also in the
//! ghost cells (which need no exchange: each box sets its own).
void add_face_count (amrex::iMultiFab& count, const FaceLine& line);

//! The sum of the mass flux of the faces of `line` on this rank. A face
//! belongs to the box of the cell on its high side, so a face on the edge of
//! two boxes counts once.
double face_line_flux_sum (const amrex::MultiFab& flux_d, const FaceLine& line);

//! Write the faces of `line` under `key`/faces; read them back and fail,
//! naming the keys `family`<name>.start and .end, when they differ.
void write_face_line (const FaceLine& line, const std::string& key, CheckpointWriter& chk);
void check_face_line (const std::string& kind, const std::string& family, const std::string& name,
                      const FaceLine& line, const std::string& key, const CheckpointReader& chk);

//! `v` with no more digits than a value read in the precision of the run holds.
std::string face_line_digits (double v);

//! The bed-slope term of the cells `low`, on the low side of the faces of
//! one line across direction `d`, when their flux holds the pressure of the
//! high side: adds `weight` (1, or the blend of a bridge) times the difference.
//! `weight` is computed per cell by `w(L)`, given as a device lambda.
template <typename Weight>
void
fix_low_bed_source (amrex::MultiFab& source, const amrex::MultiFab& state,
                    const amrex::MultiFab& bed, const amrex::Box& low, int d,
                    amrex::Real gravity, amrex::Real dry_depth, int order, bool wet_bed_slope,
                    Weight weight)
{
    const amrex::Real half_g = amrex::Real(0.5) * gravity;
    const int i_norm = State::hu + d;
    const int i_tang = State::hu + 1 - d;
    const amrex::IntVect e = amrex::IntVect::TheDimensionVector(d);
    for (amrex::MFIter mfi(source); mfi.isValid(); ++mfi) {
        const amrex::Box b = mfi.validbox() & low;
        if (!b.ok()) { continue; }
        const auto& src = source.array(mfi);
        const auto& a = state.const_array(mfi);
        const auto& z = bed.const_array(mfi);
        amrex::ParallelFor(b,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                const amrex::IntVect L(i, j, k);
                const amrex::Real w = weight(a, z, L, L + e);
                if (!(w > amrex::Real(0.0))) { return; }
                const FaceDepths hs =
                    scheme_face_depths(a, z, L, L + e, e, i_norm, i_tang, dry_depth, order, wet_bed_slope);
                // The flux of the face holds the pressure of hs.hi; the
                // bed-slope term of this cell counts on that of hs.lo.
                src(i, j, k, d) += w * (half_g * ((hs.hi - hs.lo) * (hs.hi + hs.lo)));
            });
    }
}

} // namespace flume

#endif
