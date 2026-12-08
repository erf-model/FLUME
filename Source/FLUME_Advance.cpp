#include "FLUME_Advance.H"
#include "FLUME_DryBoxes.H"
#include "FLUME_Reconstruct.H"
#include "FLUME_Riemann.H"
#include "FLUME_State.H"

#include <AMReX_BLassert.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_IntVect.H>
#include <AMReX_MFParallelFor.H>

#include <limits>

namespace flume {

namespace {

/**
 * Whether a cell of depth `h` holds no water for the step: 0 <= h <=
 * `dry_depth`. A depth below zero or one that is not a number is not counted:
 * such a cell takes the full arithmetic.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool
holds_no_water (amrex::Real h, amrex::Real dry_depth) noexcept
{
    return h >= amrex::Real(0.0) && h <= dry_depth;
}

} // namespace

void
compute_fluxes (amrex::Array<amrex::MultiFab, 2>& flux, const amrex::MultiFab& state,
                const amrex::MultiFab& bed, amrex::Real gravity, amrex::Real dry_depth,
                bool skip_dry, const int* boxes)
{
    // The stencil reads one ghost layer of the state and the bed.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        state.nGrowVect().allGE(amrex::IntVect(1, 1, 0))
            && bed.nGrowVect().allGE(amrex::IntVect(1, 1, 0)),
        "compute_fluxes: the state and the bed need 1 ghost layer");
    const auto& s = state.const_arrays();
    const auto& zb = bed.const_arrays();
    for (int d = 0; d < 2; ++d) {
        // Momentum normal to the face and along it.
        const int i_norm = State::hu + d;
        const int i_tang = State::hu + 1 - d;
        const amrex::IntVect e = amrex::IntVect::TheDimensionVector(d);
        const auto& f = flux[d].arrays();
        // A box left out of the stage (FLUME_DryBoxes.H): its fluxes are
        // zero, written once when it becomes idle.
        for_boxes(flux[d], boxes, DryBoxes::idle_zero,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            {
                for (int n = 0; n < State::ncomp; ++n) {
                    f[box_no](i, j, k, n) = amrex::Real(0.0);
                }
            });
        for_boxes(flux[d], boxes, DryBoxes::active,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            {
                // Face (i, j) across direction d lies between cell (i, j) - e
                // and cell (i, j).
                const amrex::IntVect R(i, j, k);
                const amrex::IntVect L = R - e;
                const auto& a = s[box_no];
                const amrex::Real hL = a(L, State::h);
                const amrex::Real hR = a(R, State::h);
                // Neither cell presents a depth to the face: face_depths
                // gives zero on both sides and hllc_flux no flux.
                if (skip_dry && holds_no_water(hL, dry_depth) && holds_no_water(hR, dry_depth)) {
                    for (int n = 0; n < State::ncomp; ++n) {
                        f[box_no](i, j, k, n) = amrex::Real(0.0);
                    }
                    return;
                }
                const amrex::Real zL = zb[box_no](L);
                const amrex::Real zR = zb[box_no](R);
                // The velocity of a dry cell is not defined: zero.
                const amrex::Real zero = amrex::Real(0.0);
                const amrex::Real unL = (hL > dry_depth) ? a(L, i_norm) / hL : zero;
                const amrex::Real utL = (hL > dry_depth) ? a(L, i_tang) / hL : zero;
                const amrex::Real unR = (hR > dry_depth) ? a(R, i_norm) / hR : zero;
                const amrex::Real utR = (hR > dry_depth) ? a(R, i_tang) / hR : zero;
                const FaceDepths hs = face_depths(hL, zL, hR, zR, dry_depth);
                const FaceFlux F = hllc_flux(hs.lo, unL, utL, hs.hi, unR, utR, gravity);
                f[box_no](i, j, k, State::h) = F.mass;
                f[box_no](i, j, k, i_norm) = F.normal;
                f[box_no](i, j, k, i_tang) = F.tangent;
            });
    }
    amrex::Gpu::streamSynchronize();
}

void
compute_fluxes_second_order (amrex::Array<amrex::MultiFab, 2>& flux, const amrex::MultiFab& state,
                             const amrex::MultiFab& bed, amrex::Real gravity,
                             amrex::Real dry_depth, bool wet_bed_slope, bool skip_dry,
                             const int* boxes)
{
    // The stencil reads two ghost layers of the state and the bed.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        state.nGrowVect().allGE(amrex::IntVect(2, 2, 0))
            && bed.nGrowVect().allGE(amrex::IntVect(2, 2, 0)),
        "compute_fluxes_second_order: the state and the bed need 2 ghost layers");
    const auto& s = state.const_arrays();
    const auto& zb = bed.const_arrays();
    for (int d = 0; d < 2; ++d) {
        const int i_norm = State::hu + d;
        const int i_tang = State::hu + 1 - d;
        const amrex::IntVect e = amrex::IntVect::TheDimensionVector(d);
        const auto& f = flux[d].arrays();
        // A box left out of the stage (FLUME_DryBoxes.H): its fluxes are
        // zero, written once when it becomes idle.
        for_boxes(flux[d], boxes, DryBoxes::idle_zero,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            {
                for (int n = 0; n < State::ncomp; ++n) {
                    f[box_no](i, j, k, n) = amrex::Real(0.0);
                }
            });
        for_boxes(flux[d], boxes, DryBoxes::active,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            {
                const amrex::IntVect R(i, j, k);
                const amrex::IntVect L = R - e;
                const auto& a = s[box_no];
                const auto& z = zb[box_no];
                // A cell that holds no water is not reconstructed and
                // presents its own depth: with two of them, face_depths
                // gives zero on both sides and hllc_flux no flux.
                if (skip_dry && holds_no_water(a(L, State::h), dry_depth)
                    && holds_no_water(a(R, State::h), dry_depth)) {
                    for (int n = 0; n < State::ncomp; ++n) {
                        f[box_no](i, j, k, n) = amrex::Real(0.0);
                    }
                    return;
                }
                // The high side of the cell below the face and the low side
                // of the cell above it.
                const CellSides lo = reconstruct(a, z, L, e, i_norm, i_tang, dry_depth, wet_bed_slope);
                const CellSides hi = reconstruct(a, z, R, e, i_norm, i_tang, dry_depth, wet_bed_slope);
                // Step of the bed across the face, from differences only.
                const amrex::Real dz = (z(R) - z(L)) + (hi.z_lo - lo.z_hi);
                const FaceDepths hs = face_depths(lo.h_hi, amrex::Real(0.0), hi.h_lo, dz, dry_depth);
                const FaceFlux F = hllc_flux(hs.lo, lo.un_hi, lo.ut_hi, hs.hi, hi.un_lo, hi.ut_lo,
                                             gravity);
                f[box_no](i, j, k, State::h) = F.mass;
                f[box_no](i, j, k, i_norm) = F.normal;
                f[box_no](i, j, k, i_tang) = F.tangent;
            });
    }
    amrex::Gpu::streamSynchronize();
}

void
limit_outflow (amrex::Array<amrex::MultiFab, 2>& flux, amrex::MultiFab& factor,
               const amrex::MultiFab& state, const amrex::Geometry& geom, amrex::Real dt,
               bool skip_dry, const int* boxes)
{
    // The low face of a box reads the factor of the ghost cell below it.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(factor.nGrowVect().allGE(amrex::IntVect(1, 1, 0)),
                                     "limit_outflow: the factor needs one ghost layer");
    const amrex::Real dtdx = dt / geom.CellSize(0);
    const amrex::Real dtdy = dt / geom.CellSize(1);
    // Ghost cells outside the domain keep 1. Through an outflow, a
    // zero_gradient, a stage, a normal_depth or a rating_curve piece, water
    // leaving is limited by the factor of the cell inside. Water entering
    // through a zero_gradient or a stage piece takes the ghost cell's 1 (no
    // limit); an outflow piece lets none in (FLUME_Boundary.H). The faces of
    // a discharge segment carry only water entering (FLUME_Inflow.cpp), so
    // they keep their flux
    // as long as these ghost cells keep 1. The mass flux through a wall is
    // zero, or the rounding of one product where the compiler contracts the
    // flux into a fused multiply-add: mass then leaves the cell inside, and
    // the factor of the ghost cell is not the one used.
    factor.setVal(amrex::Real(1.0));
    {
        const auto& s = state.const_arrays();
        const auto& fx = flux[0].const_arrays();
        const auto& fy = flux[1].const_arrays();
        const auto& p = factor.arrays();
        for_boxes(state, boxes, DryBoxes::active,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            {
                const amrex::Real zero = amrex::Real(0.0);
                const auto& f = fx[box_no];
                const auto& g = fy[box_no];
                const amrex::Real out =
                    dtdx * (amrex::max(f(i + 1, j, k, State::h), zero)
                            + amrex::max(-f(i, j, k, State::h), zero))
                    + dtdy * (amrex::max(g(i, j + 1, k, State::h), zero)
                              + amrex::max(-g(i, j, k, State::h), zero));
                const amrex::Real h = s[box_no](i, j, k, State::h);
                if (out > h && out > zero) { p[box_no](i, j, k) = amrex::max(h, zero) / out; }
            });
        amrex::Gpu::streamSynchronize();
    }
    factor.FillBoundary(geom.periodicity());
    const auto& p = factor.const_arrays();
    for (int d = 0; d < 2; ++d) {
        const amrex::IntVect e = amrex::IntVect::TheDimensionVector(d);
        const auto& f = flux[d].arrays();
        for_boxes(flux[d], boxes, DryBoxes::active,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            {
                const amrex::IntVect R(i, j, k);
                const amrex::Real mass = f[box_no](R, State::h);
                amrex::Real scale = amrex::Real(1.0);
                if (mass > amrex::Real(0.0)) {
                    scale = p[box_no](R - e);
                } else if (mass < amrex::Real(0.0)) {
                    scale = p[box_no](R);
                }
                // A product with 1 is the number itself: it need not be
                // written. (A build that flushes subnormal numbers to zero
                // would make of a subnormal flux a zero only in the product.)
                if (skip_dry && scale == amrex::Real(1.0)) { return; }
                for (int n = 0; n < State::ncomp; ++n) { f[box_no](R, n) *= scale; }
            });
    }
    amrex::Gpu::streamSynchronize();
}

void
compute_bed_source (amrex::MultiFab& source, const amrex::MultiFab& state,
                    const amrex::MultiFab& bed, amrex::Real gravity, amrex::Real dry_depth,
                    bool subcell, bool skip_dry, const int* boxes)
{
    // The stencil reads one ghost layer of the state and the bed.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        state.nGrowVect().allGE(amrex::IntVect(1, 1, 0))
            && bed.nGrowVect().allGE(amrex::IntVect(1, 1, 0)),
        "compute_bed_source: the state and the bed need 1 ghost layer");
    const auto& s = state.const_arrays();
    const auto& zb = bed.const_arrays();
    const auto& src = source.arrays();
    const amrex::Real half_g = amrex::Real(0.5) * gravity;
    for_boxes(source, boxes, DryBoxes::active,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const auto& a = s[box_no];
            const auto& z = zb[box_no];
            const amrex::Real h = a(i, j, k, State::h);
            // The cell presents no depth to any of its four faces.
            if (skip_dry && holds_no_water(h, dry_depth)) {
                src[box_no](i, j, k, 0) = amrex::Real(0.0);
                src[box_no](i, j, k, 1) = amrex::Real(0.0);
                return;
            }
            const amrex::Real zc = z(i, j, k);
            // The same calls as in compute_fluxes: low cell first.
            const amrex::Real h_xlo =
                face_depths(a(i - 1, j, k, State::h), z(i - 1, j, k), h, zc, dry_depth).hi;
            const amrex::Real h_xhi =
                face_depths(h, zc, a(i + 1, j, k, State::h), z(i + 1, j, k), dry_depth).lo;
            const amrex::Real h_ylo =
                face_depths(a(i, j - 1, k, State::h), z(i, j - 1, k), h, zc, dry_depth).hi;
            const amrex::Real h_yhi =
                face_depths(h, zc, a(i, j + 1, k, State::h), z(i, j + 1, k), dry_depth).lo;
            // h_hi^2 - h_lo^2 as a product: exactly zero for equal depths,
            // also where the compiler contracts a * a - b * b into a fused
            // multiply-add (which would leave the rounding error of b * b).
            amrex::Real sx = half_g * ((h_xhi - h_xlo) * (h_xhi + h_xlo));
            amrex::Real sy = half_g * ((h_yhi - h_ylo) * (h_yhi + h_ylo));
            // The subcell term (FLUME_Riemann.H): towards a lower neighbour
            // whose surface is at or below the bed of this cell. Without
            // the option the term above is written unchanged.
            if (subcell) {
                sx += gravity
                      * (subcell_drop(h_xhi, zc - z(i + 1, j, k), a(i + 1, j, k, State::h))
                         - subcell_drop(h_xlo, zc - z(i - 1, j, k), a(i - 1, j, k, State::h)));
                sy += gravity
                      * (subcell_drop(h_yhi, zc - z(i, j + 1, k), a(i, j + 1, k, State::h))
                         - subcell_drop(h_ylo, zc - z(i, j - 1, k), a(i, j - 1, k, State::h)));
            }
            src[box_no](i, j, k, 0) = sx;
            src[box_no](i, j, k, 1) = sy;
        });
    amrex::Gpu::streamSynchronize();
}

void
compute_bed_source_second_order (amrex::MultiFab& source, const amrex::MultiFab& state,
                                 const amrex::MultiFab& bed, amrex::Real gravity,
                                 amrex::Real dry_depth, bool wet_bed_slope, bool skip_dry,
                                 const int* boxes)
{
    // The stencil reads two ghost layers of the state and the bed.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        state.nGrowVect().allGE(amrex::IntVect(2, 2, 0))
            && bed.nGrowVect().allGE(amrex::IntVect(2, 2, 0)),
        "compute_bed_source_second_order: the state and the bed need 2 ghost layers");
    const auto& s = state.const_arrays();
    const auto& zb = bed.const_arrays();
    const auto& src = source.arrays();
    const amrex::Real half_g = amrex::Real(0.5) * gravity;
    for (int d = 0; d < 2; ++d) {
        const int i_norm = State::hu + d;
        const int i_tang = State::hu + 1 - d;
        const amrex::IntVect e = amrex::IntVect::TheDimensionVector(d);
        for_boxes(source, boxes, DryBoxes::active,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            {
                const amrex::IntVect c(i, j, k);
                const auto& a = s[box_no];
                const auto& z = zb[box_no];
                // The cell is not reconstructed (its d_eta is zero) and
                // presents no depth to its two faces.
                if (skip_dry && holds_no_water(a(c, State::h), dry_depth)) {
                    src[box_no](c, d) = amrex::Real(0.0);
                    return;
                }
                const CellSides below = reconstruct(a, z, c - e, e, i_norm, i_tang, dry_depth, wet_bed_slope);
                const CellSides here = reconstruct(a, z, c, e, i_norm, i_tang, dry_depth, wet_bed_slope);
                const CellSides above = reconstruct(a, z, c + e, e, i_norm, i_tang, dry_depth, wet_bed_slope);
                // The same calls as in compute_fluxes_second_order.
                const amrex::Real dz_lo = (z(c) - z(c - e)) + (here.z_lo - below.z_hi);
                const amrex::Real dz_hi = (z(c + e) - z(c)) + (above.z_lo - here.z_hi);
                const amrex::Real zero = amrex::Real(0.0);
                const amrex::Real h_lo = face_depths(below.h_hi, zero, here.h_lo, dz_lo, dry_depth).hi;
                const amrex::Real h_hi = face_depths(here.h_hi, zero, above.h_lo, dz_hi, dry_depth).lo;
                // The steps of the bed at the two faces and the slope of the
                // bed inside the cell add up to the first-order term with the
                // depths of the sides, minus g h d_eta
                // (Docs/sphinx_doc/theory/Discretization.rst).
                src[box_no](c, d) = half_g * ((h_hi - h_lo) * (h_hi + h_lo))
                                    - gravity * a(c, State::h) * here.d_eta;
            });
    }
    amrex::Gpu::streamSynchronize();
}

void
update_state (amrex::MultiFab& state, const amrex::Array<amrex::MultiFab, 2>& flux,
              const amrex::MultiFab& source, const amrex::Geometry& geom,
              amrex::Real dry_depth, amrex::Real dt, bool skip_dry, const int* boxes)
{
    const auto& s = state.arrays();
    const auto& sb = source.const_arrays();
    const auto& fx = flux[0].const_arrays();
    const auto& fy = flux[1].const_arrays();
    const amrex::Real dtdx = dt / geom.CellSize(0);
    const amrex::Real dtdy = dt / geom.CellSize(1);
    const amrex::Real round_off = amrex::Real(16.0) * std::numeric_limits<amrex::Real>::epsilon();
    // A cell reads its own state, its bed-slope term (computed from the
    // state before the step) and the fluxes on its four faces, and writes
    // its own state: the update is in place and needs no atomics.
    for_boxes(state, boxes, DryBoxes::active,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const auto& a = s[box_no];
            const auto& f = fx[box_no];
            const auto& g = fy[box_no];
            const amrex::Real h = a(i, j, k, State::h);
            // The depth first: the momentum is not needed where it stays dry.
            a(i, j, k, State::h) -= dtdx * (f(i + 1, j, k, State::h) - f(i, j, k, State::h))
                                    + dtdy * (g(i, j + 1, k, State::h) - g(i, j, k, State::h));
            // The rounding of a cell that limit_outflow emptied. A depth
            // further below zero is left for the check of the state to stop.
            const amrex::Real h_new = a(i, j, k, State::h);
            if (h_new < amrex::Real(0.0) && h_new >= -round_off * h) {
                a(i, j, k, State::h) = amrex::Real(0.0);
            }
            // A cell that is dry after the step holds no momentum, whatever
            // its momentum fluxes are: they are not read.
            if (skip_dry && a(i, j, k, State::h) <= dry_depth) {
                a(i, j, k, State::hu) = amrex::Real(0.0);
                a(i, j, k, State::hv) = amrex::Real(0.0);
                return;
            }
            for (int n = State::hu; n < State::ncomp; ++n) {
                a(i, j, k, n) -= dtdx * (f(i + 1, j, k, n) - f(i, j, k, n))
                                 + dtdy * (g(i, j + 1, k, n) - g(i, j, k, n));
            }
            a(i, j, k, State::hu) += dtdx * sb[box_no](i, j, k, 0);
            a(i, j, k, State::hv) += dtdy * sb[box_no](i, j, k, 1);
            // A dry cell holds no momentum. A depth that is not finite is
            // kept for the check of the state (or stops here, where invalid
            // operations trap).
            if (a(i, j, k, State::h) <= dry_depth) {
                a(i, j, k, State::hu) = amrex::Real(0.0);
                a(i, j, k, State::hv) = amrex::Real(0.0);
            }
        });
    amrex::Gpu::streamSynchronize();
}

void
average_with (amrex::MultiFab& state, const amrex::MultiFab& old, amrex::Real dry_depth)
{
    const auto& s = state.arrays();
    const auto& o = old.const_arrays();
    amrex::ParallelFor(state,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const auto& a = s[box_no];
            for (int n = 0; n < State::ncomp; ++n) {
                a(i, j, k, n) = amrex::Real(0.5) * (o[box_no](i, j, k, n) + a(i, j, k, n));
            }
            if (a(i, j, k, State::h) <= dry_depth) {
                a(i, j, k, State::hu) = amrex::Real(0.0);
                a(i, j, k, State::hv) = amrex::Real(0.0);
            }
        });
    amrex::Gpu::streamSynchronize();
}

void
add_change (amrex::MultiFab& old, const amrex::MultiFab& after, const amrex::MultiFab& before)
{
    const auto& o = old.arrays();
    const auto& a = after.const_arrays();
    const auto& b = before.const_arrays();
    // Each cell reads and writes only itself.
    amrex::ParallelFor(old, amrex::IntVect(0), State::ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            o[box_no](i, j, k, n) += a[box_no](i, j, k, n) - b[box_no](i, j, k, n);
        });
    amrex::Gpu::streamSynchronize();
}

} // namespace flume
