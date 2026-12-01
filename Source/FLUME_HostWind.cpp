#include "FLUME_HostWind.H"
#include "FLUME_State.H"
#include "FLUME_SurgeField.H"

#include <AMReX.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_ParReduce.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

namespace flume {

HostWind::HostWind (const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
                    double factor)
    : m_factor(factor), m_wind(ba, dm, 2, 0), m_stress(ba, dm, 2, 0)
{
    m_wind.setVal(amrex::Real(0.0));
    m_stress.setVal(amrex::Real(0.0));
}

void
HostWind::set_step (double t0, double t1, const std::string& host)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(t1 > t0,
        "flume.surge.erf_wind: the step of the host has no length (t1 <= t0)");
    // contains_nan() is collective, so every rank stops.
    if (m_wind.contains_nan(0, 2)) {
        amrex::Abort("flume.surge.erf_wind: the wind of " + host
                     + " at 10 m is not a number in a cell");
    }
    const auto& w = m_wind.const_arrays();
    const auto r = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpMax>{},
                                    amrex::TypeList<amrex::Real>{}, m_wind, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept -> amrex::GpuTuple<amrex::Real>
        {
            return {amrex::max(std::abs(w[b](i, j, k, 0)), std::abs(w[b](i, j, k, 1)))};
        });
    double v = static_cast<double>(r);
    amrex::ParallelDescriptor::ReduceRealMax(v);
    // Not finite (an infinity) or too large: every rank holds the same v.
    if (!(v <= host_wind_max)) {
        std::ostringstream msg;
        msg << std::setprecision(std::numeric_limits<double>::max_digits10)
            << "flume.surge.erf_wind: the wind of " << host << " at 10 m must be >= "
            << -host_wind_max << " and <= " << host_wind_max
            << " m/s in x and in y; its largest size is " << v << " m/s in the step from "
            << t0 << " s to " << t1 << " s";
        amrex::Abort(msg.str());
    }
    wind_stress_of(m_wind, m_stress, m_factor);
    m_t0 = t0;
    m_t1 = t1;
}

void
HostWind::add_impulse (amrex::MultiFab& state, double t0, double t1, amrex::Real dry_depth) const
{
    // The overlap of [t0, t1] with the host step, as the cumulative weight
    // of a held entry of SurgeField (FLUME_RainField.cpp) gives it.
    const double w = (std::clamp(t1, m_t0, m_t1) - m_t0) - (std::clamp(t0, m_t0, m_t1) - m_t0);
    if (!(w > 0.0)) { return; }
    const auto a = static_cast<amrex::Real>(w);
    const auto& s = state.arrays();
    const auto& st = m_stress.const_arrays();
    // Each cell reads and writes only itself.
    amrex::ParallelFor(state,
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
        {
            const auto& q = s[b];
            // A dry cell holds no discharge, and a depth that is not finite
            // is left for the check of the state.
            if (!(q(i, j, k, State::h) > dry_depth)) { return; }
            // The impulse first, then the sum, as SurgeField adds it.
            const amrex::Real ix = a * st[b](i, j, k, 0);
            const amrex::Real iy = a * st[b](i, j, k, 1);
            q(i, j, k, State::hu) += ix;
            q(i, j, k, State::hv) += iy;
        });
    amrex::Gpu::streamSynchronize();
}

} // namespace flume
