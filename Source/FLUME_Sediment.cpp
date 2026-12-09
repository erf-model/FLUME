#include "FLUME_Sediment.H"
#include "FLUME_Burn.H"
#include "FLUME_Checkpoint.H"
#include "FLUME_State.H"
#include "FLUME_WaterBalance.H"

#include <AMReX_Algorithm.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_Print.H>
#include <AMReX_Reduce.H>

#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

namespace flume {

namespace {

//! x, or the smallest normal number where x is below it: a divisor that is
//! x wherever x is normal and is never 0, also where denormals are flushed
//! to zero (fast-math builds). A vectorizing compiler evaluates both
//! sides of a choice such as (h > 0) ? hc / h : 0 in every lane, and a
//! guard inside the division, (h > 0 ? h : 1), it folds away; 0 / 0 then
//! traps with amrex.fpe_trap_invalid = 1 (seen with Apple clang on arm64).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
divisor (amrex::Real x) noexcept
{
    return amrex::max(x, std::numeric_limits<amrex::Real>::min());
}

//! The concentration of a cell with depth h and sediment hc: 0 where the
//! cell holds no water.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
concentration (amrex::Real h, amrex::Real hc) noexcept
{
    return (h > amrex::Real(0.0)) ? hc / divisor(h) : amrex::Real(0.0);
}

//! The physical parameters of the exchange, copied into the kernels.
struct Law
{
    amrex::Real theta_c;    //!< critical Shields parameter
    amrex::Real sd;         //!< s d, m
    amrex::Real d_pow;      //!< d^-0.2, m^-0.2
    amrex::Real omega;      //!< settling velocity, m/s
    amrex::Real m;          //!< hindered-settling exponent
    amrex::Real one_p;      //!< 1 - p
    amrex::Real p;          //!< p
    amrex::Real dry_depth;  //!< m
    bool bed_change;
};

//! Entrainment by the Shields excess (Benkhaldoun et al. 2012, Eq. 7), with
//! u*^2 = g n^2 |u|^2 / h^(1/3): theta = n^2 |u|^2 / (h^(1/3) s d). Called
//! only for h > dry_depth >= 0, but a compiler may evaluate it for the dry
//! cells too and drop the result: every divisor goes through divisor().
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
erosion (amrex::Real h, amrex::Real qx, amrex::Real qy, amrex::Real n, amrex::Real phi,
         const Law& L) noexcept
{
    const amrex::Real hd = divisor(h);
    // Velocities first: (q / hd)^2 stays 0 where q = 0, where q^2 / hd^2
    // would be 0 / 0 once hd^2 underflows.
    const amrex::Real ux = qx / hd;
    const amrex::Real uy = qy / hd;
    const amrex::Real u2 = ux * ux + uy * uy;
    const amrex::Real theta = n * n * u2 / divisor(std::cbrt(hd) * L.sd);
    if (phi > amrex::Real(0.0) && theta > L.theta_c) {
        return phi * (theta - L.theta_c) * std::sqrt(u2) * L.d_pow / hd;
    }
    return amrex::Real(0.0);
}

/**
 * hc after a time tau at depth h, with the entrainment E held:
 * hc_t = E - D(hc), D = omega (1 - C_a)^m C_a, C_a = min(2 hc / h, 1 - p)
 * (Simpson and Castelltort 2006, Eq. 10). Above C_a = 1 - p, D is
 * omega p^m (1 - p) whatever hc is, and hc moves on a straight line until
 * 2 hc / h = 1 - p. Below it D = k hc, with k = 2 omega (1 - 2 c_k)^m / h
 * held, and hc moves exactly along hc_t = E - k hc. c_k is the
 * concentration the hindrance is taken at (at most the cap): hc / h at the
 * start gives an update exact for m = 0 (while hc stays below the cap or E
 * is below the deposition there) and first order in tau otherwise; the
 * concentration of the middle of tau gives second order. Never below 0.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
settle (amrex::Real h, amrex::Real hc, amrex::Real E, const Law& L, amrex::Real tau,
        amrex::Real c_k) noexcept
{
    const amrex::Real zero = amrex::Real(0.0);
    const amrex::Real one = amrex::Real(1.0);
    if (!(L.omega > zero)) { return hc + E * tau; }
    const amrex::Real hd = divisor(h);
    const amrex::Real h_cap = amrex::Real(0.5) * L.one_p * h;  // 2 hc / h = 1 - p
    if (hc > h_cap) {
        const amrex::Real d_cap = L.omega * ((L.m == zero) ? one : std::pow(L.p, L.m)) * L.one_p;
        const amrex::Real rate = E - d_cap;
        if (!(rate < zero)) { return hc + rate * tau; }
        const amrex::Real t_cap = (hc - h_cap) / (-rate);
        if (tau <= t_cap) { return amrex::max(hc + rate * tau, zero); }
        hc = h_cap;
        tau -= t_cap;
    }
    const amrex::Real base =
        amrex::max(one - amrex::Real(2.0) * amrex::min(c_k, amrex::Real(0.5) * L.one_p), zero);
    const amrex::Real hind = (L.m == zero) ? one : std::pow(base, L.m);
    const amrex::Real kdt = amrex::Real(2.0) * L.omega * hind / hd * tau;
    if (!(kdt > zero)) { return hc + E * tau; }
    // hc + (E / k - hc) frac, written so that nothing overflows when k is
    // tiny: frac / kdt is in (0, 1].
    const amrex::Real frac = -std::expm1(-kdt);
    return amrex::max(hc - hc * frac + E * tau * (frac / kdt), zero);
}

//! Largest number of sub-steps of the exchange in a step with the bed
//! changing, and the largest relative change of the depth in each.
constexpr int max_sub_steps = 1000;
constexpr amrex::Real sub_step_depth = amrex::Real(0.01);

/**
 * The exchange of one cell over `dt`. Returns X, the net volume per area
 * that goes from the bed into the water (below 0 for a deposit), and
 * updates hc (and h with bed_change).
 *
 * With the bed held, h does not change and settle() is applied once; the
 * sediment is kept at or below (1 - p) h. With the bed changing, h gains
 * X / (1 - p), and the entrainment, which goes as h^(-13/3) at a given
 * discharge, changes with it: the step is cut into sub-steps in each of
 * which h changes by about 1 % at most (up to max_sub_steps), and E and the
 * rate of deposition are taken at the depth of the middle of each, from a
 * predictor at its start.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
exchange_cell (amrex::Real& h, amrex::Real qx, amrex::Real qy, amrex::Real& hc,
               amrex::Real n, amrex::Real phi, const Law& L, amrex::Real dt) noexcept
{
    const amrex::Real zero = amrex::Real(0.0);
    const amrex::Real hc0 = hc;
    if (!L.bed_change) {
        amrex::Real hc_new = settle(h, hc, erosion(h, qx, qy, n, phi, L), L, dt,
                                    hc / divisor(h));
        // No more sediment than the water can hold: (1 - p) h.
        const amrex::Real hold = L.one_p * h;
        if (hc_new > hold && hc_new > hc) { hc_new = amrex::max(hc, hold); }
        hc = hc_new;
        return hc - hc0;
    }
    amrex::Real left = dt;
    for (int it = 0; it < max_sub_steps && left > zero && h > zero; ++it) {
        // Predictor at the depth of the start of the sub-step, which also
        // sets its length.
        const amrex::Real E = erosion(h, qx, qy, n, phi, L);
        amrex::Real tau = left;
        amrex::Real hc_new = settle(h, hc, E, L, tau, hc / divisor(h));
        const amrex::Real x_most = sub_step_depth * L.one_p * h;
        if (it + 1 < max_sub_steps && amrex::Math::abs(hc_new - hc) > x_most) {
            tau = left * x_most / amrex::Math::abs(hc_new - hc);
            hc_new = settle(h, hc, E, L, tau, hc / divisor(h));
        }
        // Corrector at the depth of the middle of the sub-step: second
        // order in the sub-step. Not where the predictor takes the whole
        // depth into the bed.
        const amrex::Real h_mid = h + amrex::Real(0.5) * (hc_new - hc) / L.one_p;
        if (h_mid > amrex::Real(0.5) * h) {
            const amrex::Real c_mid = amrex::Real(0.5) * (hc + hc_new) / h_mid;
            hc_new = settle(h_mid, hc, erosion(h_mid, qx, qy, n, phi, L), L, tau, c_mid);
        }
        amrex::Real X = hc_new - hc;
        // The depth gains X / (1 - p); a deposit leaves it at 0 or above.
        // At the limit it is set to 0 exactly: h + (-(1 - p) h) / (1 - p)
        // rounds to -1 ulp in about one case in twenty.
        const amrex::Real x_min = -L.one_p * h;
        if (X <= x_min) {
            X = x_min;
            hc_new = hc + X;
            h = zero;
        } else {
            h += X / L.one_p;
        }
        hc = hc_new;
        left = (tau < left) ? left - tau : zero;
    }
    return hc - hc0;
}

// The kernels of the constructor and of private members are free functions:
// nvcc refuses an extended __device__ lambda in a constructor or in a
// private member function.

//! The erosion coefficient of each cell: phi times the factor of its burn
//! severity class (class 0 keeps phi).
void
fill_erosion (amrex::MultiFab& erode, const amrex::MultiFab& classes, amrex::Real phi,
              amrex::Real f1, amrex::Real f2, amrex::Real f3)
{
    const auto& cls = classes.const_arrays();
    const auto& e = erode.arrays();
    amrex::ParallelFor(erode,
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
        {
            const amrex::Real c = cls[b](i, j, k);
            const amrex::Real f = (c == amrex::Real(1.0)) ? f1
                                : (c == amrex::Real(2.0)) ? f2
                                : (c == amrex::Real(3.0)) ? f3 : amrex::Real(1.0);
            e[b](i, j, k) = phi * f;
        });
    amrex::Gpu::streamSynchronize();
}

//! The sediment of the start: c0 h in every cell that holds water.
void
fill_initial (amrex::MultiFab& hc, const amrex::MultiFab& state, amrex::Real c0)
{
    const auto& s = state.const_arrays();
    const auto& q = hc.arrays();
    amrex::ParallelFor(hc,
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
        {
            const amrex::Real h = s[b](i, j, k, State::h);
            q[b](i, j, k) = (h > amrex::Real(0.0)) ? c0 * h : amrex::Real(0.0);
        });
    amrex::Gpu::streamSynchronize();
}

//! The plotted concentration hc / h (0 where the cell holds no water).
void
fill_concentration (amrex::MultiFab& conc, const amrex::MultiFab& state, const amrex::MultiFab& hc)
{
    const auto& s = state.const_arrays();
    const auto& q = hc.const_arrays();
    const auto& c = conc.arrays();
    amrex::ParallelFor(conc,
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
        {
            c[b](i, j, k) = concentration(s[b](i, j, k, State::h), q[b](i, j, k));
        });
    amrex::Gpu::streamSynchronize();
}

} // namespace

Sediment::Sediment (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
                    const amrex::DistributionMapping& dm, amrex::MultiFab& bed,
                    const amrex::MultiFab& state, const amrex::MultiFab* manning,
                    const Burn* burn)
    : m_geom(geom), m_bed(&bed), m_manning(manning),
      m_critical_shields(in.sediment_critical_shields),
      m_grain_diameter(in.sediment_grain_diameter),
      m_relative_density(in.sediment_relative_density),
      m_settling_velocity(in.sediment_settling_velocity),
      m_hindered_exponent(in.sediment_hindered_exponent), m_porosity(in.sediment_porosity),
      m_erosion_coefficient(in.sediment_erosion_coefficient),
      m_bed_change(in.sediment_bed_change == 1), m_dry_depth(in.dry_depth),
      m_log_int(in.log_int)
{
    if (m_erosion_coefficient > 0.0 && m_manning == nullptr) {
        amrex::Abort("flume.sediment.erosion_coefficient above 0 needs Manning friction"
                     " (flume.friction.manning or flume.friction.manning_file)");
    }
    m_hc.define(ba, dm, 1, amrex::IntVect(1, 1, 0));
    m_hc.setVal(amrex::Real(0.0));
    m_deposit.define(ba, dm, 1, 0);
    m_deposit.setVal(amrex::Real(0.0));
    m_conc.define(ba, dm, 1, 0);
    m_erode.define(ba, dm, 1, 0);
    m_erode.setVal(static_cast<amrex::Real>(m_erosion_coefficient));
    for (int d = 0; d < 2; ++d) {
        m_sflux[d].define(amrex::convert(ba, amrex::IntVect::TheDimensionVector(d)), dm, 1, 0);
        m_sflux[d].setVal(amrex::Real(0.0));
    }
    if (m_bed_change) {
        m_bed0.define(ba, dm, 1, 0);
        amrex::MultiFab::Copy(m_bed0, bed, 0, 0, 1, 0);
    }
    if (in.sediment_burn_erosion_factors.has_value() && burn != nullptr) {
        m_burn = true;
        m_burn_factors = *in.sediment_burn_erosion_factors;
        const amrex::Real phi = static_cast<amrex::Real>(m_erosion_coefficient);
        const amrex::Real f1 = static_cast<amrex::Real>(m_burn_factors[0]);
        const amrex::Real f2 = static_cast<amrex::Real>(m_burn_factors[1]);
        const amrex::Real f3 = static_cast<amrex::Real>(m_burn_factors[2]);
        fill_erosion(m_erode, burn->classes(), phi, f1, f2, f3);
    }
    // The sediment of the start: the concentration in every cell that holds
    // water.
    {
        fill_initial(m_hc, state, static_cast<amrex::Real>(in.sediment_initial_concentration));
    }
    update_conc(state);

    std::ostringstream msg;
    msg << std::setprecision(10) << "FLUME: sediment: erosion coefficient "
        << m_erosion_coefficient << " m^1.2, critical Shields " << m_critical_shields
        << ", grain " << m_grain_diameter << " m, s " << m_relative_density << ", settling "
        << m_settling_velocity << " m/s, hindered exponent " << m_hindered_exponent
        << ", porosity " << m_porosity << ", initial concentration "
        << in.sediment_initial_concentration
        << (m_bed_change ? "; the bed changes" : "; the bed is held") << "\n";
    if (m_burn) {
        msg << "FLUME: sediment: erosion coefficient times " << m_burn_factors[0] << ", "
            << m_burn_factors[1] << ", " << m_burn_factors[2]
            << " on burn severity classes 1, 2, 3\n";
    }
    amrex::Print() << msg.str();
}

std::vector<double>
Sediment::parameters () const
{
    return {m_erosion_coefficient, m_critical_shields, m_grain_diameter, m_relative_density,
            m_settling_velocity, m_hindered_exponent, m_porosity, m_bed_change ? 1.0 : 0.0,
            m_burn ? m_burn_factors[0] : 0.0, m_burn ? m_burn_factors[1] : 0.0,
            m_burn ? m_burn_factors[2] : 0.0};
}

void
Sediment::update_conc (const amrex::MultiFab& state)
{
    fill_concentration(m_conc, state, m_hc);
}

void
Sediment::fill_ghost_cells ()
{
    m_hc.setBndry(amrex::Real(0.0));
    m_hc.FillBoundary(m_geom.periodicity());
}

void
Sediment::advect (const amrex::Array<amrex::MultiFab, 2>& flux, const amrex::MultiFab& state,
                  amrex::Real dt, double dt_weight)
{
    // Ghost cells outside the domain hold no sediment: water that enters
    // through the edge is clear. Ghost cells inside it, and across a
    // periodic side, hold the sediment of the cell they copy.
    fill_ghost_cells();
    const auto& s = state.const_arrays();
    const auto& q = m_hc.const_arrays();
    const amrex::Box& domain = m_geom.Domain();
    const double area_dt[2] = {static_cast<double>(m_geom.CellSize(1)) * dt_weight,
                               static_cast<double>(m_geom.CellSize(0)) * dt_weight};
    for (int d = 0; d < 2; ++d) {
        const amrex::IntVect e = amrex::IntVect::TheDimensionVector(d);
        const auto& f = flux[d].const_arrays();
        const auto& g = m_sflux[d].arrays();
        amrex::ParallelFor(m_sflux[d],
            [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
            {
                const amrex::IntVect R(i, j, k);
                const amrex::IntVect L = R - e;
                const amrex::Real mass = f[b](R, State::h);
                amrex::Real c = amrex::Real(0.0);
                if (mass > amrex::Real(0.0)) {
                    c = concentration(s[b](L, State::h), q[b](L));
                } else if (mass < amrex::Real(0.0)) {
                    c = concentration(s[b](R, State::h), q[b](R));
                }
                g[b](R) = mass * c;
            });
        // The sediment that leaves through the edge of the domain (none
        // enters). A periodic side has no edge.
        if (!m_geom.isPeriodic(d)) {
            const int lo = domain.smallEnd(d);
            const int hi = domain.bigEnd(d) + 1;
            const auto& gc = m_sflux[d].const_arrays();
            amrex::ReduceOps<amrex::ReduceOpSum> op;
            amrex::ReduceData<double> data(op);
            op.eval(m_sflux[d], amrex::IntVect(0), data,
                [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept -> amrex::GpuTuple<double>
                {
                    const int idx = (d == 0) ? i : j;
                    const auto v = static_cast<double>(gc[b](i, j, k));
                    if (idx == hi) { return {v}; }
                    if (idx == lo) { return {-v}; }
                    return {0.0};
                });
            compensated_add(m_out, m_out_carry, amrex::get<0>(data.value(op)) * area_dt[d]);
        }
    }
    amrex::Gpu::streamSynchronize();
    const amrex::Real dtdx = dt / m_geom.CellSize(0);
    const amrex::Real dtdy = dt / m_geom.CellSize(1);
    const auto& fx = m_sflux[0].const_arrays();
    const auto& fy = m_sflux[1].const_arrays();
    const auto& w = m_hc.arrays();
    amrex::ParallelFor(m_hc,
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
        {
            const amrex::Real old = w[b](i, j, k);
            const amrex::Real v = old - (dtdx * (fx[b](i + 1, j, k) - fx[b](i, j, k))
                                         + dtdy * (fy[b](i, j + 1, k) - fy[b](i, j, k)));
            // A cell gives at most what it holds; below 0 only by rounding.
            w[b](i, j, k) = (v < amrex::Real(0.0)) ? amrex::Real(0.0) : v;
        });
    amrex::Gpu::streamSynchronize();
}

void
Sediment::save_old ()
{
    if (!m_hc_old.ok()) { m_hc_old.define(m_hc.boxArray(), m_hc.DistributionMap(), 1, 0); }
    amrex::MultiFab::Copy(m_hc_old, m_hc, 0, 0, 1, 0);
}

void
Sediment::average ()
{
    const auto& w = m_hc.arrays();
    const auto& o = m_hc_old.const_arrays();
    amrex::ParallelFor(m_hc_old,
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
        {
            w[b](i, j, k) = amrex::Real(0.5) * (o[b](i, j, k) + w[b](i, j, k));
        });
    amrex::Gpu::streamSynchronize();
}

void
Sediment::apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real dt)
{
    const double one_p = 1.0 - m_porosity;
    const Law law{static_cast<amrex::Real>(m_critical_shields),
                  static_cast<amrex::Real>(m_relative_density * m_grain_diameter),
                  static_cast<amrex::Real>(std::pow(m_grain_diameter, -0.2)),
                  static_cast<amrex::Real>(m_settling_velocity),
                  static_cast<amrex::Real>(m_hindered_exponent),
                  static_cast<amrex::Real>(one_p), static_cast<amrex::Real>(m_porosity),
                  m_dry_depth, m_bed_change};
    const auto& s = state.arrays();
    const auto& q = m_hc.arrays();
    const auto& dep = m_deposit.arrays();
    const auto& er = m_erode.const_arrays();
    const bool has_n = (m_manning != nullptr);
    const auto nn = has_n ? m_manning->const_arrays() : er;  // read only when has_n
    const amrex::Real r_one_p = law.one_p;
    amrex::ReduceOps<amrex::ReduceOpSum, amrex::ReduceOpSum> op;
    amrex::ReduceData<double, double> data(op);
    op.eval(state, amrex::IntVect(0), data,
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
            -> amrex::GpuTuple<double, double>
        {
            amrex::Real h = s[b](i, j, k, State::h);
            amrex::Real hc = q[b](i, j, k);
            if (!(h > law.dry_depth)) {
                // A dry cell neither erodes nor settles: its sediment moves
                // with its water. What its water cannot hold, above (1 - p)
                // h (all of it once the cell is empty), lies on the bed.
                const amrex::Real hold = (h > amrex::Real(0.0)) ? r_one_p * h : amrex::Real(0.0);
                if (hc > hold) {
                    dep[b](i, j, k) += (hc - hold) / r_one_p;
                    q[b](i, j, k) = hold;
                    return {static_cast<double>(hold - hc), 0.0};
                }
                return {0.0, 0.0};
            }
            const amrex::Real n = has_n ? nn[b](i, j, k) : amrex::Real(0.0);
            const amrex::Real h0 = h;
            const amrex::Real X = exchange_cell(h, s[b](i, j, k, State::hu),
                                                s[b](i, j, k, State::hv), hc, n,
                                                er[b](i, j, k), law, dt);
            q[b](i, j, k) = hc;
            dep[b](i, j, k) -= X / r_one_p;
            if (law.bed_change) {
                s[b](i, j, k, State::h) = h;
                // A cell a deposit has dried holds no momentum, as after
                // update_state.
                if (!(h > law.dry_depth)) {
                    s[b](i, j, k, State::hu) = amrex::Real(0.0);
                    s[b](i, j, k, State::hv) = amrex::Real(0.0);
                }
            }
            return {static_cast<double>(X), static_cast<double>(h - h0)};
        });
    const auto sums = data.value(op);
    const double area = cell_area(ctx.geom);
    compensated_add(m_from_bed, m_from_bed_carry, amrex::get<0>(sums) * area);
    compensated_add(m_water_volume, m_water_carry, amrex::get<1>(sums) * area);
    if (m_bed_change) {
        // The bed is the bed of the start plus the net deposit, so that a
        // restart rebuilds it to the bit.
        const auto& z = m_bed->arrays();
        const auto& z0 = m_bed0.const_arrays();
        const auto& dd = m_deposit.const_arrays();
        amrex::ParallelFor(m_bed0,
            [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
            {
                z[b](i, j, k) = z0[b](i, j, k) + dd[b](i, j, k);
            });
        amrex::Gpu::streamSynchronize();
    }
    update_conc(state);
}

void
Sediment::check_parameters (const CheckpointReader& chk) const
{
    if (!chk.has("sediment/parameters")) {
        chk.fail("it holds no sediment, but the inputs have flume.sediment.* keys");
    }
    const std::vector<double> want = parameters();
    if (chk.get("sediment/parameters", want.size()) != want) {
        chk.fail("its sediment parameters (flume.sediment.erosion_coefficient,"
                 " critical_shields, grain_diameter, relative_density, settling_velocity,"
                 " hindered_exponent, porosity, bed_change and burn_erosion_factors) differ"
                 " from those of the inputs");
    }
}

void
Sediment::restore_bed (const CheckpointReader& chk, amrex::MultiFab& bed)
{
    check_parameters(chk);
    if (!m_bed_change) { return; }
    chk.get_multifab("sediment_bed_change", m_deposit);
    const auto& z = bed.arrays();
    const auto& z0 = m_bed0.const_arrays();
    const auto& dd = m_deposit.const_arrays();
    amrex::ParallelFor(m_bed0,
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
        {
            z[b](i, j, k) = z0[b](i, j, k) + dd[b](i, j, k);
        });
    amrex::Gpu::streamSynchronize();
}

void
Sediment::write_checkpoint (CheckpointWriter& chk) const
{
    chk.put("sediment/parameters", parameters());
    chk.put_multifab("sediment_hc", m_hc);
    chk.put_multifab("sediment_bed_change", m_deposit);
    chk.put("sediment/suspended0", {m_suspended0});
    chk.put_per_rank("sediment/totals", {m_from_bed, m_from_bed_carry, m_out, m_out_carry,
                                         m_water_volume, m_water_carry});
}

void
Sediment::read_checkpoint (const CheckpointReader& chk)
{
    check_parameters(chk);
    chk.get_multifab("sediment_hc", m_hc);
    chk.get_multifab("sediment_bed_change", m_deposit);
    m_suspended0 = chk.get("sediment/suspended0", 1)[0];
    const std::vector<double> t = chk.get_per_rank("sediment/totals", 6);
    m_from_bed = t[0];
    m_from_bed_carry = t[1];
    m_out = t[2];
    m_out_carry = t[3];
    m_water_volume = t[4];
    m_water_carry = t[5];
}

void
Sediment::open_file (int resume_step, bool keep_step)
{
    if (!amrex::ParallelDescriptor::IOProcessor()) { return; }
    const std::string path = "sediment_balance.txt";
    if (resume_step >= 0 && rewind_log(path, resume_step, keep_step)) {
        m_file.open(path, std::ios::app);
        if (!m_file) { amrex::Abort("FLUME: cannot open " + path + " for writing"); }
        return;
    }
    m_file.open(path);
    if (!m_file) { amrex::Abort("FLUME: cannot open " + path + " for writing"); }
    m_file << "# FLUME sediment balance: volumes of sediment in m3, cumulative from step 0\n"
           << "# epsilon " << std::setprecision(17)
           << std::numeric_limits<amrex::Real>::epsilon() << " (machine epsilon of the"
           << (sizeof(amrex::Real) == sizeof(double) ? " double" : " single")
           << "-precision state)\n"
           << "# residual = suspended - suspended at step 0 - from_bed + out\n"
           << "# step time suspended from_bed out residual\n";
}

void
Sediment::write_line (int step, double time)
{
    double t[3] = {local_sum(m_hc) * cell_area(m_geom), m_from_bed, m_out};
    amrex::ParallelDescriptor::ReduceRealSum(t, 3);
    if (amrex::ParallelDescriptor::IOProcessor()) {
        const double r = t[0] - m_suspended0 - t[1] + t[2];
        m_file << step << " " << std::setprecision(17) << time << " " << t[0] << " " << t[1]
               << " " << t[2] << " " << r << "\n";
        m_file.flush();
    }
}

void
Sediment::start (double t0)
{
    double v = local_sum(m_hc) * cell_area(m_geom);
    amrex::ParallelDescriptor::ReduceRealSum(v);
    m_suspended0 = v;
    if (m_log_int <= 0) { return; }
    open_file(-1, false);
    write_line(0, t0);
}

void
Sediment::log (int step, double time)
{
    if (m_log_int <= 0) { return; }
    write_line(step, time);
}

void
Sediment::resume (int step, bool keep_step)
{
    if (m_log_int <= 0) { return; }
    open_file(step, keep_step);
}

} // namespace flume
