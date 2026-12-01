#include "FLUME_HostPressure.H"
#include "FLUME_SurgeField.H"

#include <AMReX.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_ParReduce.H>
#include <AMReX_ParallelDescriptor.H>

#include <iomanip>
#include <limits>
#include <sstream>

namespace flume {

HostPressure::HostPressure (const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
                            double head_factor)
    : m_head_factor(head_factor), m_pressure(ba, dm, 1, 0), m_head(ba, dm, 1, 0)
{
    m_pressure.setVal(amrex::Real(surge_reference_pressure));
    m_head.setVal(amrex::Real(0.0));
}

void
HostPressure::set_step (double t0, double t1, const std::string& host)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(t1 > t0,
        "flume.surge.erf_pressure: the step of the host has no length (t1 <= t0)");
    // contains_nan() is collective, so every rank stops.
    if (m_pressure.contains_nan(0, 1)) {
        amrex::Abort("flume.surge.erf_pressure: the air pressure of " + host
                     + " at the datum is not a number in a cell");
    }
    const auto& p = m_pressure.const_arrays();
    const auto r = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpMin, amrex::ReduceOpMax>{},
                                    amrex::TypeList<amrex::Real, amrex::Real>{}, m_pressure,
                                    amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
            -> amrex::GpuTuple<amrex::Real, amrex::Real>
        {
            return {p[b](i, j, k), p[b](i, j, k)};
        });
    double lo = static_cast<double>(amrex::get<0>(r));
    double hi = static_cast<double>(amrex::get<1>(r));
    amrex::ParallelDescriptor::ReduceRealMin(lo);
    amrex::ParallelDescriptor::ReduceRealMax(hi);
    // Not finite (an infinity) or out of range: every rank holds the same
    // lo and hi.
    if (!(lo >= surge_grid_pressure_min && hi <= surge_grid_pressure_max)) {
        std::ostringstream msg;
        msg << std::setprecision(std::numeric_limits<double>::max_digits10)
            << "flume.surge.erf_pressure: the air pressure of " << host
            << " at the datum must be >= " << surge_grid_pressure_min << " and <= "
            << surge_grid_pressure_max << " Pa, as that of the pressure grids; it is from " << lo
            << " to " << hi << " Pa in the step from " << t0 << " s to " << t1 << " s";
        amrex::Abort(msg.str());
    }
    pressure_head_of(m_pressure, m_head, m_head_factor);
    m_set = true;
    m_filled = false;
}

bool
HostPressure::fill_head (amrex::MultiFab& eff, const amrex::MultiFab& bed)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_set, "HostPressure::fill_head before set_step");
    if (m_filled) { return false; }
    const auto& e = eff.arrays();
    const auto& z = bed.const_arrays();
    const auto& head = m_head.const_arrays();
    // As SurgeField::fill_head adds the head of a held frame.
    amrex::ParallelFor(eff, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
        {
            e[b](i, j, k) = z[b](i, j, k) + head[b](i, j, k);
        });
    amrex::Gpu::streamSynchronize();
    m_filled = true;
    return true;
}

void
pressure_head_of (const amrex::MultiFab& pressure, amrex::MultiFab& head, double head_factor)
{
    const double p_ref = surge_reference_pressure;
    const auto& p = pressure.const_arrays();
    const auto& h = head.arrays();
    amrex::ParallelFor(head, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
        {
            h[b](i, j, k) = static_cast<amrex::Real>(
                (static_cast<double>(p[b](i, j, k)) - p_ref) * head_factor);
        });
    // The caller's `pressure` may go out of scope.
    amrex::Gpu::streamSynchronize();
}

} // namespace flume
