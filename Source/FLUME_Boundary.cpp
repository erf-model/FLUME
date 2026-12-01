#include "FLUME_Boundary.H"
#include "FLUME_Reconstruct.H"
#include "FLUME_State.H"

#include <AMReX.H>
#include <AMReX_Array.H>
#include <AMReX_Array4.H>
#include <AMReX_Box.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_IntVect.H>
#include <AMReX_MFIter.H>
#include <AMReX_Print.H>
#include <AMReX_REAL.H>

#include <algorithm>
#include <cstdlib>

namespace flume {

namespace {

//! One sign per component for each direction of the wall normal.
using WallSigns = amrex::Array<amrex::GpuArray<amrex::Real, State::ncomp>, 2>;

using Pieces = amrex::Array<amrex::Array<std::vector<Boundary::Piece>, 2>, 2>;

/**
 * Fill the ghost layers outside every side that is not periodic, piece by
 * piece. Layer m (1 is next to the side) of a wall piece takes the m-th cell
 * inside, times `sign[d][n]` for component n at a side whose normal is
 * direction d. Every layer of a zero_gradient, a discharge, a stage, a
 * normal_depth or a rating_curve piece takes the boundary cell. So does an
 * outflow piece, except, with `one_way` (the state),
 * beside a boundary cell whose discharge along the normal points into the
 * domain: there its layers are filled as those of a wall, so the face carries
 * no water in. A discharge of exactly zero takes the copy, so still water
 * sees what it saw with zero_gradient.
 *
 * The plain copy keeps still water still to round-off, but where the bed of
 * the boundary cell is lower than that of the cell inside, still water there
 * is weakly unstable: the face to the outside carries the whole discharge of
 * the boundary cell and the face inside, after the hydrostatic
 * reconstruction, only a part of it, and a disturbance grows by a fraction of
 * a percent per step (Docs/sphinx_doc/theory/Boundaries.rst).
 *
 * Every fab whose ghost cells reach outside the side is filled, not only
 * those whose box touches it: a box one cell short of the side holds the
 * first layer outside it in its second ghost layer.
 *
 * The cell copied is in the same fab: a valid cell, or, in a box thinner
 * than the ghost layers, a ghost cell that FillBoundary has filled (call it
 * first). In a domain thinner than the ghost layers the mirror of an outer
 * wall layer is the inner layer beyond the other side, which is filled
 * before it: the layers are done in order.
 */
void
fill_sides (amrex::MultiFab& mf, const amrex::Geometry& geom, const Pieces& pieces,
            const WallSigns& sign, bool one_way)
{
    const amrex::Box& domain = geom.Domain();
    const int ncomp = mf.nComp();
    AMREX_ALWAYS_ASSERT(ncomp <= State::ncomp);
    for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const amrex::Box& valid = mfi.validbox();
        const auto& a = mf.array(mfi);
        for (int d = 0; d < 2; ++d) {
            if (geom.isPeriodic(d)) { continue; }
            const int t = 1 - d; // along the side
            const auto sgn = sign[d];
            const int n_grow = mf.nGrowVect()[d];
            for (int layer = 1; layer <= n_grow; ++layer) {
                for (int side = 0; side < 2; ++side) {
                    const int face = (side == 0) ? domain.smallEnd(d) : domain.bigEnd(d);
                    // The ghost strip outside the side.
                    const int ghost = (side == 0) ? face - layer : face + layer;
                    const bool held = (side == 0) ? ghost >= valid.smallEnd(d) - n_grow
                                                  : ghost <= valid.bigEnd(d) + n_grow;
                    if (!held) { continue; }
                    const amrex::IntVect e = amrex::IntVect::TheDimensionVector(d);
                    // From a ghost cell to its mirror, and to the boundary cell.
                    const amrex::IntVect to_mirror = e * ((side == 0) ? 2 * layer - 1 : 1 - 2 * layer);
                    const amrex::IntVect to_face = e * (face - ghost);
                    for (const auto& piece : pieces[d][side]) {
                        amrex::Box strip = valid;
                        strip.setSmall(d, ghost);
                        strip.setBig(d, ghost);
                        strip.setSmall(t, std::max(valid.smallEnd(t), piece.lo));
                        strip.setBig(t, std::min(valid.bigEnd(t), piece.hi));
                        if (!strip.ok()) { continue; }
                        if (piece.type == BoundaryType::wall) {
                            amrex::ParallelFor(strip, ncomp,
                                [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
                                {
                                    const amrex::IntVect m = amrex::IntVect(i, j, k) + to_mirror;
                                    a(i, j, k, n) = sgn[n] * a(m, n);
                                });
                        } else if (piece.type == BoundaryType::outflow && one_way) {
                            // The discharge of the boundary cell along the
                            // normal, times `into`, is above zero where it
                            // points into the domain.
                            const int normal = State::hu + d;
                            const amrex::Real into = (side == 0) ? amrex::Real(1.0)
                                                                 : amrex::Real(-1.0);
                            amrex::ParallelFor(strip, ncomp,
                                [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
                                {
                                    const amrex::IntVect c(i, j, k);
                                    const bool enters = into * a(c + to_face, normal)
                                                        > amrex::Real(0.0);
                                    a(i, j, k, n) = enters ? sgn[n] * a(c + to_mirror, n)
                                                           : a(c + to_face, n);
                                });
                        } else {
                            amrex::ParallelFor(strip, ncomp,
                                [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
                                {
                                    const amrex::IntVect m = amrex::IntVect(i, j, k) + to_face;
                                    a(i, j, k, n) = a(m, n);
                                });
                        }
                    }
                }
            }
        }
    }
    amrex::Gpu::streamSynchronize();
}

/**
 * Add slope * (distance to the image cell) to every ghost cell of `bed`
 * beyond a periodic side in direction d. The image is the cell inside the
 * domain that FillBoundary copied: p whole periods of the domain away, with
 * p = floor((i - lo) / n) for the index i along d, lo the first index of the
 * domain and n its number of cells. Cells inside the domain have p = 0.
 */
void
continue_slope (amrex::MultiFab& bed, const amrex::Geometry& geom, int d, amrex::Real slope)
{
    const int lo = geom.Domain().smallEnd(d);
    const int n = geom.Domain().length(d);
    const amrex::Real period = slope * geom.CellSize(d) * static_cast<amrex::Real>(n);
    for (amrex::MFIter mfi(bed); mfi.isValid(); ++mfi) {
        // Only cells beyond the periodic sides: a corner ghost cell beyond
        // a periodic side and another side has no image (fill_sides fills
        // it later, or nothing reads it), so it is not touched.
        const amrex::Box gbx = mfi.fabbox() & geom.growPeriodicDomain(bed.nGrowVect());
        const auto& a = bed.array(mfi);
        amrex::ParallelFor(gbx,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                const int c = amrex::IntVect(i, j, k)[d];
                const int p = (c >= lo) ? (c - lo) / n : -((lo - c + n - 1) / n);
                if (p != 0) { a(i, j, k) += static_cast<amrex::Real>(p) * period; }
            });
    }
    amrex::Gpu::streamSynchronize();
}

/**
 * The strips of ghost cells of `mf` outside the pieces of `pieces` that are
 * not walls, layer by layer: calls `f(mfi, strip, to_face, inward)` with the
 * ghost strip (in the valid range of the box along the side), the shift
 * from a ghost cell to its boundary cell, the unit vector from the
 * boundary cell into the domain and the type of the piece. Only directions that are not periodic and
 * at least three cells long.
 */
template <typename F>
void
for_open_ghosts (const amrex::MultiFab& mf, const amrex::Geometry& geom, const Pieces& pieces,
                 F&& f)
{
    const amrex::Box& domain = geom.Domain();
    for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const amrex::Box& valid = mfi.validbox();
        for (int d = 0; d < 2; ++d) {
            if (geom.isPeriodic(d) || domain.length(d) < 3) { continue; }
            const int t = 1 - d;
            const int n_grow = mf.nGrowVect()[d];
            const amrex::IntVect e = amrex::IntVect::TheDimensionVector(d);
            for (int side = 0; side < 2; ++side) {
                const int face = (side == 0) ? domain.smallEnd(d) : domain.bigEnd(d);
                const amrex::IntVect inward = (side == 0) ? e : -e;
                for (int layer = 1; layer <= n_grow; ++layer) {
                    const int ghost = (side == 0) ? face - layer : face + layer;
                    const bool held = (side == 0) ? ghost >= valid.smallEnd(d) - n_grow
                                                  : ghost <= valid.bigEnd(d) + n_grow;
                    if (!held) { continue; }
                    const amrex::IntVect to_face = e * (face - ghost);
                    for (const auto& piece : pieces[d][side]) {
                        if (piece.type == BoundaryType::wall) { continue; }
                        amrex::Box strip = valid;
                        strip.setSmall(d, ghost);
                        strip.setBig(d, ghost);
                        strip.setSmall(t, std::max(valid.smallEnd(t), piece.lo));
                        strip.setBig(t, std::min(valid.bigEnd(t), piece.hi));
                        if (!strip.ok()) { continue; }
                        f(mfi, strip, to_face, inward, piece.type);
                    }
                }
            }
        }
    }
}

/**
 * Write z_b + m s into ghost layer m outside every piece that is neither a
 * wall nor zero_gradient,
 * z_b the bed of the boundary cell and s the minmod of z_b - z_1 and
 * z_1 - z_2, z_1 and z_2 the beds of the next two cells inward (Boundary.H).
 * The beds are read from a copy of the valid cells with two more ghost
 * layers, so that the three cells are at hand in every box, however thin.
 */
void
extrapolate_sides (amrex::MultiFab& bed, const amrex::Geometry& geom, const Pieces& pieces)
{
    amrex::IntVect grow = bed.nGrowVect();
    grow[0] += 2;
    grow[1] += 2;
    amrex::MultiFab wide(bed.boxArray(), bed.DistributionMap(), 1, grow);
    wide.setVal(amrex::Real(0.0));
    amrex::MultiFab::Copy(wide, bed, 0, 0, 1, 0);
    wide.FillBoundary(geom.periodicity());
    for_open_ghosts(bed, geom, pieces,
        [&] (const amrex::MFIter& mfi, const amrex::Box& strip, const amrex::IntVect& to_face,
             const amrex::IntVect& inward, BoundaryType type)
        {
            // zero_gradient is the plain copy of the boundary cell, bed
            // included: over a continued bed a copy of water that runs into
            // the domain feeds itself without bound.
            if (type == BoundaryType::zero_gradient) { return; }
            const auto& z = bed.array(mfi);
            const auto& w = wide.const_array(mfi);
            // The number of the layer: the distance to the boundary cell.
            const auto m = static_cast<amrex::Real>(std::abs(to_face[0] + to_face[1]));
            amrex::ParallelFor(strip,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    const amrex::IntVect b = amrex::IntVect(i, j, k) + to_face;
                    const amrex::Real zb = w(b);
                    const amrex::Real z1 = w(b + inward);
                    const amrex::Real z2 = w(b + inward + inward);
                    z(i, j, k) = zb + m * minmod(zb - z1, z1 - z2);
                });
        });
    amrex::Gpu::streamSynchronize();
}

const char*
type_name (BoundaryType t)
{
    if (t == BoundaryType::outflow) { return "outflow"; }
    if (t == BoundaryType::zero_gradient) { return "zero_gradient"; }
    if (t == BoundaryType::discharge) { return "discharge"; }
    if (t == BoundaryType::stage) { return "stage"; }
    if (t == BoundaryType::normal_depth) { return "normal_depth"; }
    if (t == BoundaryType::rating_curve) { return "rating_curve"; }
    return "wall";
}

} // namespace

Boundary::Boundary (const Inputs& in, const amrex::Geometry& geom)
    : m_geom(geom), m_extrapolate_bed(in.bc_extrapolate_bed == 1)
{
    const char* const side_name[2][2] = {{"xlo", "xhi"}, {"ylo", "yhi"}};
    const char* const dir_name[2] = {"x", "y"};
    for (const auto& s : in.bc_segments) {
        amrex::Print() << "FLUME: boundary segment " << s.name << ": " << type_name(s.type)
                       << " on " << side_name[s.direction][s.high] << ", cells " << s.cell_lo
                       << " to " << s.cell_hi << " in " << dir_name[1 - s.direction] << "\n";
    }
    for (int d = 0; d < 2; ++d) {
        if (geom.isPeriodic(d)) { continue; }
        const int t = 1 - d;
        const int n_along = geom.Domain().length(t);
        for (int side = 0; side < 2; ++side) {
            // The segments of this side, in order along it. read_inputs has
            // checked that they lie on the side, hold a cell each and do not
            // overlap.
            std::vector<Piece> seg;
            for (const auto& s : in.bc_segments) {
                if (s.direction == d && s.high == side) {
                    seg.push_back(Piece{s.cell_lo, s.cell_hi, s.type});
                }
            }
            std::sort(seg.begin(), seg.end(),
                      [] (const Piece& a, const Piece& b) { return a.lo < b.lo; });
            // The cells between the segments are walls.
            auto& out = m_pieces[d][side];
            int next = 0;
            for (const auto& p : seg) {
                if (p.lo > next) { out.push_back(Piece{next, p.lo - 1, BoundaryType::wall}); }
                out.push_back(p);
                next = p.hi + 1;
            }
            if (next < n_along) { out.push_back(Piece{next, n_along - 1, BoundaryType::wall}); }
        }
    }
}

void
Boundary::fill_state (amrex::MultiFab& state) const
{
    state.FillBoundary(m_geom.periodicity());
    const amrex::Real p = amrex::Real(1.0);
    const amrex::Real m = amrex::Real(-1.0);
    // Component order: h, hu, hv. A wall across x negates hu; across y, hv.
    const WallSigns sign{{{p, m, p}, {p, p, m}}};
    fill_sides(state, m_geom, m_pieces, sign, true);
}

void
Boundary::fill_bed (amrex::MultiFab& bed, const amrex::Array<amrex::Real, 2>& continued_slope) const
{
    bed.FillBoundary(m_geom.periodicity());
    for (int d = 0; d < 2; ++d) {
        if (m_geom.isPeriodic(d) && continued_slope[d] != amrex::Real(0.0)) {
            continue_slope(bed, m_geom, d, continued_slope[d]);
        }
    }
    const amrex::Real p = amrex::Real(1.0);
    const WallSigns sign{{{p, p, p}, {p, p, p}}};
    fill_sides(bed, m_geom, m_pieces, sign, false);
    if (m_extrapolate_bed) { extrapolate_sides(bed, m_geom, m_pieces); }
}

void
Boundary::keep_surface (amrex::MultiFab& state, const amrex::MultiFab& bed,
                        amrex::Real gravity, amrex::Real dry_depth) const
{
    if (!m_extrapolate_bed) { return; }
    AMREX_ALWAYS_ASSERT(bed.nGrowVect().allGE(state.nGrowVect()));
    // The depth and the bed of the valid cells with two more ghost layers,
    // so that the boundary cell and the next two cells inward are at hand in
    // every box, however thin: the slope of the surface outside an outflow
    // piece comes from them.
    bool any_outflow = false;
    for (const auto& by_dir : m_pieces) {
        for (const auto& by_side : by_dir) {
            for (const auto& piece : by_side) {
                any_outflow = any_outflow || piece.type == BoundaryType::outflow;
            }
        }
    }
    amrex::MultiFab wide;
    if (any_outflow) {
        amrex::IntVect grow = state.nGrowVect();
        grow[0] += 2;
        grow[1] += 2;
        wide.define(state.boxArray(), state.DistributionMap(), 2, grow);
        wide.setVal(amrex::Real(0.0));
        amrex::MultiFab::Copy(wide, state, State::h, 0, 1, 0);
        amrex::MultiFab::Copy(wide, bed, 0, 1, 1, 0);
        wide.FillBoundary(m_geom.periodicity());
    }
    for_open_ghosts(state, m_geom, m_pieces,
        [&] (const amrex::MFIter& mfi, const amrex::Box& strip, const amrex::IntVect& to_face,
             const amrex::IntVect& inward, BoundaryType type)
        {
            // A copy of the boundary cell keeps its depth: the flow goes on
            // along the continued bed.
            if (type == BoundaryType::zero_gradient || type == BoundaryType::discharge) { return; }
            const bool outflow = type == BoundaryType::outflow;
            const auto& a = state.array(mfi);
            const auto& z = bed.const_array(mfi);
            const amrex::Array4<const amrex::Real> w =
                outflow ? wide.const_array(mfi) : amrex::Array4<const amrex::Real>{};
            const int d = (to_face[0] != 0) ? 0 : 1;
            const int normal = State::hu + d;
            // The sign of the normal into the domain, the number of the
            // layer and the shift from a ghost cell to the cell it mirrors.
            const amrex::Real into = static_cast<amrex::Real>(inward[d]);
            const int layer = std::abs(to_face[d]);
            const auto m = static_cast<amrex::Real>(layer);
            const amrex::IntVect to_mirror = to_face + inward * (layer - 1);
            amrex::ParallelFor(strip,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    const amrex::IntVect c(i, j, k);
                    const amrex::IntVect b = c + to_face;
                    const amrex::Real h = a(c, State::h);
                    const amrex::Real hb = a(b, State::h);
                    if (!(h > dry_depth && hb > dry_depth)) { return; }
                    // Where the water of the boundary cell leaves faster
                    // than a wave, no wave comes back in: the ghost cell
                    // stays as the side filled it (a copy of an outflow
                    // cell, the critical state of a stage or a law).
                    const amrex::Real qn = into * a(b, normal);
                    if (qn < amrex::Real(0.0) && qn * qn >= gravity * hb * hb * hb) { return; }
                    // Differences of the bed and the depth only, so no
                    // digits are lost.
                    amrex::Real hn = h;
                    if (!outflow) {
                        // A stage or a law: its level over the continued
                        // bed, with its discharge.
                        hn = h + (z(b) - z(c));
                    } else if (qn > amrex::Real(0.0)) {
                        // An outflow cell is a mirror where the water would
                        // enter (fill_sides): the surface of the cell it
                        // mirrors.
                        hn = h + (z(c + to_mirror) - z(c));
                    } else {
                        // A copy where the water leaves: the surface goes on
                        // with the minmod slope of the surface inside,
                        // bounded by the slope of the continued bed, s_z.
                        // The depth then lies between that of the level
                        // (still water stays still) and that of the copy
                        // (uniform flow on a plane stays uniform, and on a
                        // level bed the ghost cell is the copy). The surface
                        // never rises outward, so still or leaving water is
                        // not pushed back in where the bed rises outward
                        // (no uniform flow climbs a bed). Next to a dry
                        // cell, level.
                        const amrex::IntVect p1 = b + inward;
                        const amrex::IntVect p2 = p1 + inward;
                        const amrex::Real s_z = (z(c) - z(b)) / m;
                        amrex::Real s_eta = amrex::Real(0.0);
                        if (w(p1, 0) > dry_depth && w(p2, 0) > dry_depth) {
                            s_eta = minmod((w(b, 0) - w(p1, 0)) + (w(b, 1) - w(p1, 1)),
                                           (w(p1, 0) - w(p2, 0)) + (w(p1, 1) - w(p2, 1)));
                        }
                        hn = h + m * (amrex::min(minmod(s_eta, s_z), amrex::Real(0.0)) - s_z);
                    }
                    hn = amrex::max(hn, amrex::Real(0.0));
                    // An outflow cell keeps the velocity. A stage or a law
                    // keeps its discharge where the ghost cell is deeper
                    // (a bed that falls outward), and its velocity where the
                    // ghost cell is shallower (a bed that rises outward), so
                    // that a thin ghost layer over a rising bed carries no
                    // more than the velocity of the side. A dry ghost cell
                    // carries nothing.
                    amrex::Real r = outflow ? hn / h : amrex::min(hn / h, amrex::Real(1.0));
                    if (hn <= dry_depth) { r = amrex::Real(0.0); }
                    a(c, State::h) = hn;
                    a(c, State::hu) *= r;
                    a(c, State::hv) *= r;
                });
        });
    amrex::Gpu::streamSynchronize();
}

} // namespace flume
