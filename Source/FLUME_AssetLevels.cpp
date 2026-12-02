#include "FLUME_AssetLevels.H"
#include "FLUME_Gauges.H"
#include "FLUME_State.H"

#include <AMReX.H>
#include <AMReX_Array4.H>
#include <AMReX_Box.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>

#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>

namespace flume {

namespace {
//! Digits that print an amrex::Real, and a double, exactly.
constexpr int real_digits = std::numeric_limits<amrex::Real>::max_digits10;
constexpr int double_digits = std::numeric_limits<double>::max_digits10;

std::string
all_digits (amrex::Real v)
{
    std::ostringstream s;
    s << std::setprecision(real_digits) << v;
    return s.str();
}

//! Per gauge cell: the sum over the ranks of `nv` values per cell, of which
//! only the owner of the cell writes its own (the others hold 0). `fill`
//! sets the values of cell `iv`, the cell of entry `g`, of box `mfi` at `p`.
//! Collective.
template <typename F>
std::vector<double>
gather (const amrex::MultiFab& mf, const std::vector<amrex::IntVect>& cells, int nv, F fill)
{
    const int ng = static_cast<int>(cells.size());
    amrex::Gpu::DeviceVector<amrex::Real> d_vals(static_cast<std::size_t>(nv * ng),
                                                 amrex::Real(0.0));
    amrex::Real* p = d_vals.data();
    for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const amrex::Box& vb = mfi.validbox();
        for (int g = 0; g < ng; ++g) {
            const amrex::IntVect iv = cells[static_cast<std::size_t>(g)];
            if (vb.contains(iv)) { fill(mfi, iv, g, p + nv * g); }
        }
    }
    amrex::Vector<amrex::Real> vals(static_cast<std::size_t>(nv * ng));
    amrex::Gpu::copy(amrex::Gpu::deviceToHost, d_vals.begin(), d_vals.end(), vals.begin());
    amrex::Gpu::streamSynchronize();
    if (nv * ng > 0) { amrex::ParallelDescriptor::ReduceRealSum(vals.data(), nv * ng); }
    return {vals.begin(), vals.end()};
}

// The two kernels below are free functions: nvcc refuses an extended
// __device__ lambda inside a constructor or a private member function.

//! p[0] = the bed z of cell iv.
void
copy_bed (const amrex::Array4<const amrex::Real>& z, const amrex::IntVect& iv, amrex::Real* p)
{
    amrex::ParallelFor(amrex::Box(iv, iv),
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept { p[0] = z(i, j, k); });
}

//! p[0..3] = depth, surface (zb + depth), hu, hv of cell iv.
void
copy_state (const amrex::Array4<const amrex::Real>& a, amrex::Real zb, const amrex::IntVect& iv,
            amrex::Real* p)
{
    amrex::ParallelFor(amrex::Box(iv, iv),
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            p[0] = a(i, j, k, State::h);
            p[1] = zb + a(i, j, k, State::h);
            p[2] = a(i, j, k, State::hu);
            p[3] = a(i, j, k, State::hv);
        });
}
} // namespace

AssetLevels::AssetLevels (const Inputs& in, const Gauges& gauges, const amrex::MultiFab& bed)
    : m_dry_depth(in.dry_depth)
{
    for (std::size_t n = 0; n < in.gauges.size(); ++n) {
        const GaugePoint& g = in.gauges[n];
        if (!g.critical_elevation.has_value()) { continue; }
        m_names.push_back(g.name);
        m_cells.push_back(gauges.cell(n));
        m_level.push_back(*g.critical_elevation);
    }
    const std::vector<double> zb = gather(bed, m_cells, 1,
        [&bed] (const amrex::MFIter& mfi, const amrex::IntVect& iv, int /*g*/, amrex::Real* p)
        {
            copy_bed(bed.const_array(mfi), iv, p);
        });
    m_bed = zb;
    for (std::size_t n = 0; n < m_names.size(); ++n) {
        // The bed is in the precision of the build; compared in it.
        const auto z = static_cast<amrex::Real>(m_bed[n]);
        if (m_level[n] < z) {
            amrex::Abort("flume.gauges." + m_names[n] + ".critical_elevation must not be below"
                         " the bed of the gauge's cell (" + std::to_string(m_cells[n][0]) + ", "
                         + std::to_string(m_cells[n][1]) + "), " + all_digits(z) + " m; it is "
                         + all_digits(m_level[n]));
        }
        amrex::Print() << "FLUME: gauge " << m_names[n] << " watches the critical elevation "
                       << all_digits(m_level[n]) << " m (bed " << all_digits(z) << " m)\n";
    }
    const std::size_t na = m_names.size();
    m_excess.assign(na, 0.0);
    m_first.assign(na, -1.0);
    m_last.assign(na, -1.0);
    m_duration.assign(na, 0.0);
    m_count.assign(na, 0);
    m_max_surface.assign(na, -std::numeric_limits<double>::infinity());
    m_max_time.assign(na, -1.0);
    m_max_depth.assign(na, 0.0);
    m_max_speed.assign(na, 0.0);
}

void
AssetLevels::sample (const amrex::MultiFab& state, std::vector<double>& depth,
                     std::vector<double>& surface, std::vector<double>& speed) const
{
    constexpr int nv = 4;  // depth, surface, hu, hv
    const std::size_t na = m_names.size();
    const std::vector<double> v = gather(state, m_cells, nv,
        [&state, this] (const amrex::MFIter& mfi, const amrex::IntVect& iv, int g, amrex::Real* p)
        {
            const auto& a = state.const_array(mfi);
            // The bed of the cell as the gauge files take it: in the
            // precision of the build, and the surface as bed + depth in it.
            const auto zb = static_cast<amrex::Real>(m_bed[static_cast<std::size_t>(g)]);
            copy_state(a, zb, iv, p);
        });
    depth.resize(na);
    surface.resize(na);
    speed.resize(na);
    for (std::size_t n = 0; n < na; ++n) {
        depth[n] = v[nv * n + 0];
        surface[n] = v[nv * n + 1];
        const bool wet = static_cast<amrex::Real>(depth[n]) > m_dry_depth;
        speed[n] = wet ? std::hypot(v[nv * n + 2], v[nv * n + 3]) / depth[n] : 0.0;
    }
}

double
AssetLevels::excess (std::size_t n, double depth, double surface) const
{
    const double e = surface - static_cast<double>(m_level[n]);
    const bool wet = static_cast<amrex::Real>(depth) > m_dry_depth;
    return wet ? e : std::min(e, 0.0);
}

void
AssetLevels::start (const amrex::MultiFab& state, double time)
{
    std::vector<double> h, eta, s;
    sample(state, h, eta, s);
    m_time = time;
    for (std::size_t n = 0; n < m_names.size(); ++n) {
        m_excess[n] = excess(n, h[n], eta[n]);
        const bool above = m_excess[n] > 0.0;
        m_first[n] = above ? time : -1.0;
        m_last[n] = above ? time : -1.0;
        m_duration[n] = 0.0;
        m_count[n] = above ? 1 : 0;
        m_max_surface[n] = eta[n];
        m_max_time[n] = time;
        m_max_depth[n] = h[n];
        m_max_speed[n] = s[n];
    }
}

void
AssetLevels::update (const amrex::MultiFab& state, double time)
{
    std::vector<double> h, eta, s;
    sample(state, h, eta, s);
    const double t0 = m_time;
    const double dt = time - t0;
    for (std::size_t n = 0; n < m_names.size(); ++n) {
        const double e0 = m_excess[n];
        const double e1 = excess(n, h[n], eta[n]);
        if (e0 > 0.0 && e1 > 0.0) {
            m_duration[n] += dt;
        } else if (e1 > 0.0) {
            // Up through the level inside the step (e1 - e0 > 0).
            const double tc = t0 + dt * (-e0 / (e1 - e0));
            m_duration[n] += time - tc;
            if (m_first[n] < 0.0) { m_first[n] = tc; }
            ++m_count[n];
        } else if (e0 > 0.0) {
            // Down through the level inside the step (e0 - e1 > 0).
            const double tc = t0 + dt * (e0 / (e0 - e1));
            m_duration[n] += tc - t0;
            m_last[n] = tc;
        }
        if (e1 > 0.0) { m_last[n] = time; }
        m_excess[n] = e1;
        if (eta[n] > m_max_surface[n]) {
            m_max_surface[n] = eta[n];
            m_max_time[n] = time;
            m_max_depth[n] = h[n];
            m_max_speed[n] = s[n];
        }
    }
    m_time = time;
}

void
AssetLevels::write (int step, double time) const
{
    if (m_names.empty() || !amrex::ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream f("asset_levels.txt");
    if (!f) { amrex::Abort("FLUME: cannot open asset_levels.txt for writing"); }
    f << "# FLUME asset levels at step " << step << ", time " << std::setprecision(17) << time
      << " s (flume.gauges.<name>.critical_elevation)\n"
      << "# name i j bed critical_elevation above_now first_above last_above time_above"
         " times_above max_surface_elevation max_time max_over_level max_depth speed_at_max\n";
    for (std::size_t n = 0; n < m_names.size(); ++n) {
        const double level = static_cast<double>(m_level[n]);
        f << m_names[n] << " " << m_cells[n][0] << " " << m_cells[n][1] << " "
          << std::setprecision(real_digits) << static_cast<amrex::Real>(m_bed[n]) << " "
          << m_level[n] << " " << (m_excess[n] > 0.0 ? 1 : 0) << " "
          << std::setprecision(double_digits) << m_first[n] << " " << m_last[n] << " "
          << m_duration[n] << " " << m_count[n] << " " << std::setprecision(real_digits)
          << static_cast<amrex::Real>(m_max_surface[n]) << " " << std::setprecision(double_digits)
          << m_max_time[n] << " " << std::setprecision(real_digits)
          << static_cast<amrex::Real>(m_max_surface[n] - level) << " "
          << static_cast<amrex::Real>(m_max_depth[n]) << " "
          << static_cast<amrex::Real>(m_max_speed[n]) << "\n";
    }
    if (!f) { amrex::Abort("FLUME: cannot write asset_levels.txt"); }
}

void
AssetLevels::print_summary () const
{
    for (std::size_t n = 0; n < m_names.size(); ++n) {
        std::ostringstream s;
        s << std::setprecision(10) << "FLUME: asset level " << m_names[n] << ": ";
        if (m_count[n] == 0) {
            s << "never above " << m_level[n] << " m";
        } else {
            s << "above " << m_level[n] << " m for " << m_duration[n] << " s (" << m_count[n]
              << " time(s)), first at " << m_first[n] << " s";
        }
        s << "; highest " << m_max_surface[n] << " m at " << m_max_time[n] << " s\n";
        amrex::Print() << s.str();
    }
}

std::vector<std::string>
AssetLevels::words () const
{
    std::vector<std::string> w;
    for (std::size_t n = 0; n < m_names.size(); ++n) {
        w.push_back(m_names[n] + ":" + std::to_string(m_cells[n][0]) + ":"
                    + std::to_string(m_cells[n][1]) + ":" + all_digits(m_level[n]));
    }
    return w;
}

void
AssetLevels::write_checkpoint (CheckpointWriter& chk) const
{
    chk.put_words("asset_levels/gauges", words());
    chk.put("asset_levels/time", {m_time});
    chk.put("asset_levels/excess", m_excess);
    chk.put("asset_levels/first", m_first);
    chk.put("asset_levels/last", m_last);
    chk.put("asset_levels/duration", m_duration);
    chk.put_ints("asset_levels/count", m_count);
    chk.put("asset_levels/max_surface", m_max_surface);
    chk.put("asset_levels/max_time", m_max_time);
    chk.put("asset_levels/max_depth", m_max_depth);
    chk.put("asset_levels/max_speed", m_max_speed);
}

void
AssetLevels::read_checkpoint (const CheckpointReader& chk)
{
    if (!chk.has("asset_levels/gauges")) {
        chk.fail("it holds no asset levels (it was written without"
                 " flume.gauges.<name>.critical_elevation, or before they were kept)");
    }
    const std::vector<std::string> was = chk.get_words("asset_levels/gauges");
    if (was != words()) {
        std::string a;
        std::string b;
        for (const auto& w : was) { a += (a.empty() ? "" : " ") + w; }
        for (const auto& w : words()) { b += (b.empty() ? "" : " ") + w; }
        chk.fail("its asset levels (" + a + ") differ from those of the inputs (" + b
                 + "): name:i:j:critical_elevation of each, from flume.gauges.*");
    }
    const std::size_t na = m_names.size();
    m_time = chk.get("asset_levels/time", 1)[0];
    m_excess = chk.get("asset_levels/excess", na);
    m_first = chk.get("asset_levels/first", na);
    m_last = chk.get("asset_levels/last", na);
    m_duration = chk.get("asset_levels/duration", na);
    m_count = chk.get_ints("asset_levels/count", na);
    m_max_surface = chk.get("asset_levels/max_surface", na);
    m_max_time = chk.get("asset_levels/max_time", na);
    m_max_depth = chk.get("asset_levels/max_depth", na);
    m_max_speed = chk.get("asset_levels/max_speed", na);
}

} // namespace flume
