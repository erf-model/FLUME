#include "FLUME_Gauges.H"
#include "FLUME_Channels.H"
#include "FLUME_Checkpoint.H"
#include "FLUME_State.H"

#include <AMReX.H>
#include <AMReX_Box.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>

namespace flume {

namespace {
//! Digits that print an amrex::Real exactly.
constexpr int digits = std::numeric_limits<amrex::Real>::max_digits10;

//! p[0..3] = depth, bed, hu, hv of cell iv. A free function: nvcc refuses
//! an extended __device__ lambda inside a lambda.
void
copy_gauge (const amrex::Array4<const amrex::Real>& a, const amrex::Array4<const amrex::Real>& z,
            const amrex::IntVect& iv, amrex::Real* p)
{
    amrex::ParallelFor(amrex::Box(iv, iv),
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            p[0] = a(i, j, k, State::h);
            p[1] = z(i, j, k);
            p[2] = a(i, j, k, State::hu);
            p[3] = a(i, j, k, State::hv);
        });
}
} // namespace

amrex::IntVect
gauge_cell (double x0, double x1, const amrex::Geometry& geom)
{
    const double x[2] = {x0, x1};
    amrex::IntVect iv(0, 0, 0);
    const amrex::Box& domain = geom.Domain();
    for (int d = 0; d < 2; ++d) {
        // In double: the point and the corner are within the domain, and
        // the quotient is at most the number of cells.
        const double lo = static_cast<double>(geom.ProbLo(d));
        const double hi = static_cast<double>(geom.ProbHi(d));
        const int n = domain.length(d);
        const double f = (x[d] - lo) / (hi - lo) * static_cast<double>(n);
        // A point within rounding of a face is on the face: 4 machine
        // epsilons of the build of the largest coordinate involved, in
        // cells, and never more than 1e-3 of a cell (with coordinates far
        // from 0 in single precision the rounding is a large part of a
        // cell, and a point in the upper part of a cell would be moved up).
        const double eps = static_cast<double>(std::numeric_limits<amrex::Real>::epsilon());
        const double big = std::max({std::abs(x[d]), std::abs(lo), std::abs(hi)});
        const double tol = std::min(4.0 * eps * big / (hi - lo) * static_cast<double>(n), 1e-3);
        const double r = std::round(f);
        const int c = (std::abs(f - r) <= tol) ? static_cast<int>(r)
                                               : static_cast<int>(std::floor(f));
        iv[d] = std::clamp(c, 0, n - 1);
    }
    return iv;
}

Gauges::Gauges (const Inputs& in, const amrex::Geometry& geom, const Channels* channels)
    : m_channels(channels), m_dry_depth(in.dry_depth)
{
    for (const auto& g : in.gauges) {
        m_names.push_back(g.name);
        m_locations.push_back(g.location);
        m_cells.push_back(gauge_cell(g.location, geom));
        m_channel_cell.push_back(channels ? channels->cell_index(m_cells.back()[0], m_cells.back()[1])
                                          : -1);
        amrex::Print() << "FLUME: gauge " << g.name << " at (" << g.location[0] << ", "
                       << g.location[1] << ") m reads cell (" << m_cells.back()[0] << ", "
                       << m_cells.back()[1] << ")\n";
    }
}

void
Gauges::start ()
{
    open(-1, false);
}

void
Gauges::resume (int step, bool keep_step)
{
    open(step, keep_step);
}

std::vector<std::string>
Gauges::words () const
{
    std::vector<std::string> w;
    for (std::size_t n = 0; n < m_names.size(); ++n) {
        w.push_back(m_names[n] + ":" + std::to_string(m_cells[n][0]) + ":"
                    + std::to_string(m_cells[n][1]));
    }
    return w;
}

void
Gauges::open (int resume_step, bool keep_step)
{
    if (!amrex::ParallelDescriptor::IOProcessor()) { return; }
    m_files.clear();
    for (std::size_t n = 0; n < m_names.size(); ++n) {
        const std::string file = "gauge_" + m_names[n] + ".txt";
        if (resume_step >= 0 && rewind_log(file, resume_step, keep_step)) {
            auto f = std::make_unique<std::ofstream>(file, std::ios::app);
            if (!*f) { amrex::Abort("FLUME: cannot open " + file + " for writing"); }
            m_files.push_back(std::move(f));
            continue;
        }
        auto f = std::make_unique<std::ofstream>(file);
        if (!*f) { amrex::Abort("FLUME: cannot open " + file + " for writing"); }
        *f << "# FLUME gauge " << m_names[n] << " at x = " << std::setprecision(digits)
           << m_locations[n][0] << " m, y = " << m_locations[n][1] << " m, cell ("
           << m_cells[n][0] << ", " << m_cells[n][1] << ")\n"
           << "# step time depth surface_elevation velocity_x velocity_y"
           << (m_channel_cell[n] >= 0 ? " channel_depth channel_surface_elevation" : "") << "\n";
        f->flush();
        m_files.push_back(std::move(f));
    }
}

void
Gauges::log (const amrex::MultiFab& state, const amrex::MultiFab& bed, int step, double time)
{
    if (m_names.empty()) { return; }
    constexpr int nv = 4;  // depth, bed, hu, hv
    const int ng = static_cast<int>(m_names.size());
    const int io = amrex::ParallelDescriptor::IOProcessorNumber();
    const std::vector<double> vals = gather_cells(state, m_cells, nv,
        [&state, &bed] (const amrex::MFIter& mfi, const amrex::IntVect& iv, int /*g*/,
                        amrex::Real* p)
        {
            copy_gauge(state.const_array(mfi), bed.const_array(mfi), iv, p);
        }, io);
    if (!amrex::ParallelDescriptor::IOProcessor()) { return; }
    for (int g = 0; g < ng; ++g) {
        // The values are those of the build's precision, held in double.
        const auto h = static_cast<amrex::Real>(vals[nv * g + 0]);
        const auto zb = static_cast<amrex::Real>(vals[nv * g + 1]);
        const bool wet = h > m_dry_depth;
        // A dry cell divides by 1, not by its depth, so that no 0/0 is
        // formed even when the compiler evaluates both sides of the select.
        const amrex::Real hd = wet ? h : amrex::Real(1.0);
        const amrex::Real u = wet ? static_cast<amrex::Real>(vals[nv * g + 2]) / hd
                                  : amrex::Real(0.0);
        const amrex::Real v = wet ? static_cast<amrex::Real>(vals[nv * g + 3]) / hd
                                  : amrex::Real(0.0);
        auto& f = *m_files[static_cast<std::size_t>(g)];
        f << step << " " << std::setprecision(17) << time << " " << std::setprecision(digits) << h
          << " " << zb + h << " " << u << " " << v;
        const int c = m_channel_cell[static_cast<std::size_t>(g)];
        if (c >= 0) { f << " " << m_channels->cell_depth(c) << " " << m_channels->cell_surface(c); }
        f << "\n";
        f.flush();
    }
}

} // namespace flume
