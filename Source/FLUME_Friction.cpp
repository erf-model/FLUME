#include "FLUME_Friction.H"
#include "FLUME_Burn.H"
#include "FLUME_Buildings.H"
#include "FLUME_DryBoxes.H"
#include "FLUME_FaceLine.H"
#include "FLUME_Raster.H"
#include "FLUME_Riemann.H"
#include "FLUME_State.H"

#include <AMReX.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Print.H>

#include <cmath>

namespace flume {

Friction::Friction (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
                    const amrex::DistributionMapping& dm, const Burn* burn)
    : m_model(in.friction_model), m_gravity(in.gravity), m_dry_depth(in.dry_depth)
{
    if (has_manning()) {
        m_manning.define(ba, dm, 1, 0);
        if (!in.friction_manning_file.empty()) {
            const std::string& file = in.friction_manning_file;
            const Raster r = read_raster("friction.manning_file", file, geom);
            sample_nearest(m_manning, 0, r, geom);
            const amrex::Long below = count_below_zero(m_manning);
            if (below > 0) {
                amrex::Abort("flume.friction.manning_file (" + file + "): "
                             + std::to_string(below)
                             + " cell(s) of the domain take a Manning coefficient below 0");
            }
            amrex::Print() << "FLUME: Manning friction from " << file << ", n from "
                           << m_manning.min(0) << " to " << m_manning.max(0) << " s/m^(1/3)\n";
        } else {
            AMREX_ALWAYS_ASSERT(in.friction_manning > amrex::Real(0.0));
            m_manning.setVal(in.friction_manning);
            amrex::Print() << "FLUME: Manning friction, n = " << in.friction_manning
                           << " s/m^(1/3)\n";
        }
        if (burn != nullptr) { burn->scale(m_manning, Burn::manning); }
    }
    if (m_model == FrictionModel::quadratic) {
        m_yield_alpha = static_cast<amrex::Real>(in.friction_yield_stress[0]);
        m_yield_beta = static_cast<amrex::Real>(in.friction_yield_stress[1]);
        m_visc_alpha = static_cast<amrex::Real>(in.friction_viscosity[0]);
        m_visc_beta = static_cast<amrex::Real>(in.friction_viscosity[1]);
        m_laminar_k = static_cast<amrex::Real>(in.friction_laminar_resistance);
        amrex::Print() << "FLUME: quadratic friction (O'Brien et al. 1993): tau_y = "
                       << in.friction_yield_stress[0] << " exp(" << in.friction_yield_stress[1]
                       << " C) Pa, eta = " << in.friction_viscosity[0] << " exp("
                       << in.friction_viscosity[1] << " C) Pa s, K = "
                       << in.friction_laminar_resistance << "\n";
        if (in.debris_concentration) {
            m_fixed_concentration = true;
            m_concentration = static_cast<amrex::Real>(*in.debris_concentration);
            m_relative_density = static_cast<amrex::Real>(in.debris_relative_density);
            amrex::Print() << "FLUME: quadratic friction: C = " << *in.debris_concentration
                           << " in every cell, s = " << in.debris_relative_density << "\n";
        }
    } else if (m_model == FrictionModel::voellmy) {
        m_mu = static_cast<amrex::Real>(in.friction_voellmy_mu);
        m_xi = static_cast<amrex::Real>(in.friction_voellmy_xi);
        amrex::Print() << "FLUME: Voellmy friction: mu = " << in.friction_voellmy_mu
                       << ", xi = " << in.friction_voellmy_xi << " m/s2\n";
    }
    if (m_model != FrictionModel::manning && in.order == 1) {
        amrex::Print() << "FLUME: note: at flume.order = 1 the bed drives a layer on a slope S"
                          " with g S (h - S dx / 2), not g h S; with a yield this decides"
                          " whether a layer starts and where it stops. flume.order = 2 is"
                          " exact on a plane.\n";
    }
}

std::string
Friction::name () const
{
    switch (m_model) {
    case FrictionModel::quadratic: return "quadratic_friction";
    case FrictionModel::voellmy: return "voellmy_friction";
    default: return "manning_friction";
    }
}

const amrex::MultiFab&
Friction::manning () const
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(has_manning(), "Friction::manning: the law has no Manning field");
    return m_manning;
}

void
Friction::use_sediment (const amrex::MultiFab& hc, double relative_density)
{
    AMREX_ALWAYS_ASSERT(needs_sediment());
    m_hc = &hc;
    m_relative_density = static_cast<amrex::Real>(relative_density);
    amrex::Print() << "FLUME: quadratic friction: C from the transported sediment, s = "
                   << relative_density << "\n";
}

void
Friction::apply (amrex::MultiFab& state, const SourceContext& /*ctx*/, amrex::Real dt)
{
    switch (m_model) {
    case FrictionModel::manning:
        apply_manning_friction(state, m_manning, m_gravity, m_dry_depth, dt);
        break;
    case FrictionModel::quadratic: {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_fixed_concentration || m_hc != nullptr,
                                         "Friction: the quadratic law has no concentration");
        const QuadraticLaw law{m_yield_alpha, m_yield_beta, m_visc_alpha, m_visc_beta,
                               m_laminar_k, m_relative_density, m_concentration};
        apply_quadratic_friction(state, m_manning, m_fixed_concentration ? nullptr : m_hc, law,
                                 m_gravity, m_dry_depth, dt);
        break;
    }
    case FrictionModel::voellmy:
        apply_voellmy_friction(state, m_mu, m_xi, m_gravity, m_dry_depth, dt);
        break;
    }
}

void
Friction::lock_faces (amrex::Array<amrex::MultiFab, 2>& flux, const amrex::MultiFab& state,
                      const amrex::MultiFab& bed, const amrex::Geometry& geom, int order,
                      bool wet_bed_slope, const int* boxes) const
{
    const bool quadratic = m_model == FrictionModel::quadratic;
    AMREX_ALWAYS_ASSERT(locks_faces() && (!quadratic || m_fixed_concentration || m_hc != nullptr));
    const QuadraticLaw law{m_yield_alpha, m_yield_beta, m_visc_alpha, m_visc_beta,
                           m_laminar_k, m_relative_density, m_concentration};
    const amrex::Real kappa = quadratic ? amrex::Real(0.0) : m_mu * m_gravity;
    lock_yield_faces(flux, state, bed, (quadratic && !m_fixed_concentration) ? m_hc : nullptr,
                     law, quadratic, kappa, geom, m_gravity, m_dry_depth, order, wet_bed_slope,
                     boxes);
}

namespace {

//! tau_y / rho_m of the quadratic law at concentration `c`, m2/s2.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
quadratic_yield (const QuadraticLaw& p, amrex::Real c) noexcept
{
    const amrex::Real rho_m = amrex::Real(1000.0) * (amrex::Real(1.0) + p.relative_density * c);
    return p.yield_alpha * std::exp(p.yield_beta * c) / rho_m;
}

//! The concentration hc / h in [0, 1] of a cell of depth h > 0.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
cell_concentration (amrex::Real hc, amrex::Real h) noexcept
{
    const amrex::Real c = hc / h;
    return c > amrex::Real(0.0) ? (c < amrex::Real(1.0) ? c : amrex::Real(1.0))
                                : amrex::Real(0.0);
}

} // namespace

void
lock_yield_faces (amrex::Array<amrex::MultiFab, 2>& flux, const amrex::MultiFab& state,
                  const amrex::MultiFab& bed, const amrex::MultiFab* hc,
                  const QuadraticLaw& law, bool quadratic, amrex::Real kappa,
                  const amrex::Geometry& geom, amrex::Real gravity, amrex::Real dry_depth,
                  int order, bool wet_bed_slope, const int* boxes)
{
    // At order 2 the face depths are reconstructed from a second cell on
    // each side.
    const amrex::IntVect ng(order, order, 0);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        state.nGrowVect().allGE(ng) && bed.nGrowVect().allGE(ng)
            && (hc == nullptr || hc->nGrowVect().allGE(amrex::IntVect(1, 1, 0))),
        "lock_yield_faces: the state and the bed need `order` ghost layers, the sediment 1");
    const auto& s = state.const_arrays();
    const auto& zb = bed.const_arrays();
    const bool field = hc != nullptr;
    // A stand-in that is not read when the concentration is fixed.
    const auto& cf = field ? hc->const_arrays() : bed.const_arrays();
    const QuadraticLaw p = law;
    const amrex::Real zero = amrex::Real(0.0);
    for (int d = 0; d < 2; ++d) {
        const amrex::IntVect e = amrex::IntVect::TheDimensionVector(d);
        const int i_norm = State::hu + d;
        const int i_tang = State::hu + 1 - d;
        const amrex::Real inv_2dx = amrex::Real(0.5) / static_cast<amrex::Real>(geom.CellSize(d));
        const auto& f = flux[d].arrays();
        for_boxes(flux[d], boxes, DryBoxes::active,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            {
                const amrex::IntVect R(i, j, k);
                const amrex::IntVect L = R - e;
                const auto& a = s[box_no];
                if (a(L, State::hu) != zero || a(L, State::hv) != zero
                    || a(R, State::hu) != zero || a(R, State::hv) != zero) {
                    return;
                }
                const amrex::Real hL = a(L, State::h);
                const amrex::Real hR = a(R, State::h);
                const bool wetL = hL > dry_depth;
                const bool wetR = hR > dry_depth;
                if (!wetL && !wetR) { return; }
                const FaceDepths hs = scheme_face_depths(a, zb[box_no], L, R, e, i_norm, i_tang,
                                                         dry_depth, order, wet_bed_slope);
                amrex::Real y0 = zero;
                if (quadratic) {
                    amrex::Real yl = zero;
                    amrex::Real yr = zero;
                    if (field) {
                        if (wetL) { yl = quadratic_yield(p, cell_concentration(cf[box_no](L), hL)); }
                        if (wetR) { yr = quadratic_yield(p, cell_concentration(cf[box_no](R), hR)); }
                    } else {
                        yl = quadratic_yield(p, p.concentration);
                        yr = yl;
                    }
                    y0 = (wetL && wetR) ? amrex::min(yl, yr) : (wetL ? yl : yr);
                }
                const amrex::Real yf = y0 + kappa * amrex::Real(0.5) * (hs.lo + hs.hi);
                const amrex::Real push = gravity * amrex::Math::abs(hs.hi * hs.hi - hs.lo * hs.lo)
                                         * inv_2dx;
                if (push <= yf) {
                    f[box_no](i, j, k, State::h) = zero;
                    f[box_no](i, j, k, i_tang) = zero;
                }
            });
    }
    amrex::Gpu::streamSynchronize();
}

void
apply_manning_friction (amrex::MultiFab& state, const amrex::MultiFab& manning,
                        amrex::Real gravity, amrex::Real dry_depth, amrex::Real dt)
{
    const auto& s = state.arrays();
    const auto& mn = manning.const_arrays();
    const amrex::Real one = amrex::Real(1.0);
    // Each cell reads and writes only itself.
    amrex::ParallelFor(state,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const auto& a = s[box_no];
            const amrex::Real h = a(i, j, k, State::h);
            // A dry cell holds no discharge, and a depth that is not finite
            // is left for the check of the state.
            if (!(h > dry_depth)) { return; }
            const amrex::Real qx = a(i, j, k, State::hu);
            const amrex::Real qy = a(i, j, k, State::hv);
            const amrex::Real q = std::sqrt(qx * qx + qy * qy);
            const amrex::Real n = mn[box_no](i, j, k);
            const amrex::Real h73 = h * h * std::cbrt(h);
            // The root in (0, 1] of dt g n^2 |q| / h^(7/3) r^2 + r - 1 = 0.
            // Written without h^(14/3), which can overflow; a ratio that
            // overflows gives r = 0, its limit.
            amrex::Real r = amrex::Real(0.0);
            if (h73 > amrex::Real(0.0)) {
                const amrex::Real stiff = amrex::Real(4.0) * dt * gravity * n * n * q / h73;
                r = amrex::Real(2.0) / (one + std::sqrt(one + stiff));
            }
            a(i, j, k, State::hu) = r * qx;
            a(i, j, k, State::hv) = r * qy;
        });
    amrex::Gpu::streamSynchronize();
}

void
apply_quadratic_friction (amrex::MultiFab& state, const amrex::MultiFab& manning,
                          const amrex::MultiFab* hc, const QuadraticLaw& law,
                          amrex::Real gravity, amrex::Real dry_depth, amrex::Real dt)
{
    const auto& s = state.arrays();
    const auto& mn = manning.const_arrays();
    // A device kernel cannot read through a null MultiFab: the fixed
    // concentration takes the Manning arrays as a stand-in that is not read.
    const bool field = hc != nullptr;
    const auto& cf = field ? hc->const_arrays() : manning.const_arrays();
    const amrex::Real rho_w = amrex::Real(1000.0);
    const QuadraticLaw p = law;
    amrex::ParallelFor(state,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const auto& a = s[box_no];
            const amrex::Real h = a(i, j, k, State::h);
            if (!(h > dry_depth)) { return; }
            const amrex::Real qx = a(i, j, k, State::hu);
            const amrex::Real qy = a(i, j, k, State::hv);
            const amrex::Real q = std::sqrt(qx * qx + qy * qy);
            const amrex::Real h2 = h * h;
            const amrex::Real h73 = h2 * std::cbrt(h);
            amrex::Real r = amrex::Real(0.0);
            if (h73 > amrex::Real(0.0)) {
                amrex::Real c = p.concentration;
                if (field) { c = cell_concentration(cf[box_no](i, j, k), h); }
                const amrex::Real rho_m = rho_w * (amrex::Real(1.0) + p.relative_density * c);
                const amrex::Real Y = p.yield_alpha * std::exp(p.yield_beta * c) / rho_m;
                const amrex::Real eta = p.visc_alpha * std::exp(p.visc_beta * c);
                const amrex::Real av = p.laminar_k * eta / (amrex::Real(8.0) * rho_m * h2);
                const amrex::Real n = mn[box_no](i, j, k);
                const amrex::Real bt = gravity * n * n / h73;
                r = friction_factor(q, dt, Y, av, bt);
            }
            a(i, j, k, State::hu) = r * qx;
            a(i, j, k, State::hv) = r * qy;
        });
    amrex::Gpu::streamSynchronize();
}

void
apply_voellmy_friction (amrex::MultiFab& state, amrex::Real mu, amrex::Real xi,
                        amrex::Real gravity, amrex::Real dry_depth, amrex::Real dt)
{
    const auto& s = state.arrays();
    amrex::ParallelFor(state,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const auto& a = s[box_no];
            const amrex::Real h = a(i, j, k, State::h);
            if (!(h > dry_depth)) { return; }
            const amrex::Real qx = a(i, j, k, State::hu);
            const amrex::Real qy = a(i, j, k, State::hv);
            const amrex::Real q = std::sqrt(qx * qx + qy * qy);
            const amrex::Real h2 = h * h;
            amrex::Real r = amrex::Real(0.0);
            if (h2 > amrex::Real(0.0)) {
                const amrex::Real Y = mu * gravity * h;
                const amrex::Real bt = gravity / (xi * h2);
                r = friction_factor(q, dt, Y, amrex::Real(0.0), bt);
            }
            a(i, j, k, State::hu) = r * qx;
            a(i, j, k, State::hv) = r * qy;
        });
    amrex::Gpu::streamSynchronize();
}

} // namespace flume
