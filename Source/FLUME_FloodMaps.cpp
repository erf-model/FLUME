#include "FLUME_FloodMaps.H"
#include "FLUME_State.H"

#include <AMReX_GpuDevice.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_Math.H>
#include <AMReX_Print.H>

#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>

namespace flume {

namespace {
enum : int { max_depth = 0, max_speed, max_depth_speed, arrival_time, n_maps };

//! A real as text with every digit it holds.
std::string
all_digits (amrex::Real v)
{
    std::ostringstream s;
    s << std::setprecision(std::numeric_limits<amrex::Real>::max_digits10) << v;
    return s.str();
}
} // namespace

FloodMaps::FloodMaps (const Inputs& in, const amrex::BoxArray& ba,
                      const amrex::DistributionMapping& dm)
    : m_maps(ba, dm, n_maps, 0), m_dry_depth(in.dry_depth), m_arrival_depth(in.arrival_depth)
{
    m_maps.setVal(amrex::Real(0.0), 0, arrival_time);
    m_maps.setVal(amrex::Real(-1.0), arrival_time, 1);
    m_alias.reserve(n_maps);
    for (int n = 0; n < n_maps; ++n) {
        m_alias.emplace_back(m_maps, amrex::make_alias, n, 1);
    }
}

void
FloodMaps::start (const amrex::MultiFab& state, double time)
{
    m_maps.setVal(amrex::Real(0.0), 0, arrival_time);
    m_maps.setVal(amrex::Real(-1.0), arrival_time, 1);
    update(state, time);
}

void
FloodMaps::write_checkpoint (CheckpointWriter& chk) const
{
    chk.put_multifab("flood_maps", m_maps);
    // The depths the maps were made with; amrex::Real goes through double
    // and back without change.
    chk.put("flood_maps/depths", {static_cast<double>(m_dry_depth),
                                  static_cast<double>(m_arrival_depth)});
}

void
FloodMaps::read_checkpoint (const CheckpointReader& chk)
{
    if (!chk.has("multifab/flood_maps")) {
        chk.fail("written with flume.flood_maps = 0: it holds no maps to continue");
    }
    // The maxima and arrival times already in the maps were set with the
    // depths of the checkpoint run; other depths would mix two definitions
    // of wet and of arrival in one map.
    // A checkpoint written before the depths were kept cannot be checked:
    // the maps go on with the depths of the inputs.
    if (!chk.has("flood_maps/depths")) {
        amrex::Print() << "FLUME: flood maps: note: the checkpoint does not hold the depths"
                       << " its maps were made with (it was written before they were kept);"
                       << " they are taken to be flume.dry_depth and"
                       << " flume.flood_maps.arrival_depth of the inputs\n";
        chk.get_multifab("flood_maps", m_maps);
        return;
    }
    const std::vector<double> d = chk.get("flood_maps/depths", 2);
    const auto was_dry = static_cast<amrex::Real>(d[0]);
    const auto was_arrival = static_cast<amrex::Real>(d[1]);
    if (was_dry != m_dry_depth) {
        chk.fail("its flood maps were made with flume.dry_depth = " + all_digits(was_dry)
                 + ", not the " + all_digits(m_dry_depth) + " of the inputs");
    }
    if (was_arrival != m_arrival_depth) {
        chk.fail("its flood maps were made with flume.flood_maps.arrival_depth = "
                 + all_digits(was_arrival) + ", not the " + all_digits(m_arrival_depth)
                 + " of the inputs");
    }
    // In place: m_alias stays a view of m_maps.
    chk.get_multifab("flood_maps", m_maps);
}

void
FloodMaps::update (const amrex::MultiFab& state, double time)
{
    update_flood_maps(m_maps, state, m_dry_depth, m_arrival_depth,
                      static_cast<amrex::Real>(time));
}

std::vector<PlotField>
FloodMaps::plot_fields () const
{
    return {{"max_depth", &m_alias[max_depth]},
            {"max_speed", &m_alias[max_speed]},
            {"max_depth_speed", &m_alias[max_depth_speed]},
            {"arrival_time", &m_alias[arrival_time]}};
}

void
update_flood_maps (amrex::MultiFab& maps, const amrex::MultiFab& state, amrex::Real dry_depth,
                   amrex::Real arrival_depth, amrex::Real time)
{
    const auto& m = maps.arrays();
    const auto& s = state.const_arrays();
    // Each cell reads and writes only itself.
    amrex::ParallelFor(maps,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const auto& a = s[box_no];
            const auto& b = m[box_no];
            const amrex::Real h = a(i, j, k, State::h);
            const amrex::Real zero = amrex::Real(0.0);
            amrex::Real q = zero;
            amrex::Real speed = zero;
            if (h > dry_depth) {
                const amrex::Real hu = a(i, j, k, State::hu);
                const amrex::Real hv = a(i, j, k, State::hv);
                q = std::sqrt(hu * hu + hv * hv);
                speed = q / h;
            }
            b(i, j, k, max_depth) = amrex::max(b(i, j, k, max_depth), h);
            b(i, j, k, max_speed) = amrex::max(b(i, j, k, max_speed), speed);
            b(i, j, k, max_depth_speed) = amrex::max(b(i, j, k, max_depth_speed), q);
            if (b(i, j, k, arrival_time) < zero && h > arrival_depth) {
                b(i, j, k, arrival_time) = time;
            }
        });
    amrex::Gpu::streamSynchronize();
}

} // namespace flume
