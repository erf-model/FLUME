#include "FLUME_Surge.H"
#include "FLUME_State.H"

#include <AMReX.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>

namespace flume {

namespace {

//! Whether a table holds a value that is not zero.
bool
any_value (const std::vector<double>& v)
{
    return std::any_of(v.begin(), v.end(), [] (double x) { return x != 0.0; });
}

//! The largest size of the values of a table.
double
largest (const std::vector<double>& v)
{
    double r = 0.0;
    for (const double x : v) { r = std::max(r, std::abs(x)); }
    return r;
}

} // namespace

Surge::Surge (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
              const amrex::DistributionMapping& dm)
{
    AMREX_ALWAYS_ASSERT(in.surge);
    std::vector<double> time{0.0};
    // Wind in x and y, m/s, then the pressure gradient in x and y, Pa/m.
    std::vector<std::vector<double>> v{{in.surge_wind[0]}, {in.surge_wind[1]},
                                       {in.surge_pressure_gradient[0]},
                                       {in.surge_pressure_gradient[1]}};
    RainInterpolation mode = RainInterpolation::step;
    if (!in.surge_file.empty()) {
        // The limits of flume.surge.wind and flume.surge.pressure_gradient.
        read_time_columns("flume.surge.file", in.surge_file,
                          {{"wind in x", "m/s", 200.0}, {"wind in y", "m/s", 200.0},
                           {"pressure gradient in x", "Pa/m", 100.0},
                           {"pressure gradient in y", "Pa/m", 100.0}},
                          time, v);
        mode = in.surge_interpolation;
    }
    double speed_max = 0.0;
    std::vector<double> sx(time.size(), 0.0);
    std::vector<double> sy(time.size(), 0.0);
    // The wind of the table: flume.surge.wind or the file, not the grids or
    // the host's wind.
    const bool table_wind = in.surge_has_wind && in.surge_wind_grids.empty() && !in.surge_erf_wind;
    if (table_wind) {
        const double c = in.surge_air_density / in.surge_water_density * in.surge_drag_coefficient;
        for (std::size_t k = 0; k < time.size(); ++k) {
            const double speed = std::hypot(v[0][k], v[1][k]);
            speed_max = std::max(speed_max, speed);
            sx[k] = c * speed * v[0][k];
            sy[k] = c * speed * v[1][k];
        }
    }
    const double head = 1.0 / (in.surge_water_density * static_cast<double>(in.gravity));
    double g_max = 0.0;
    for (std::size_t k = 0; k < time.size(); ++k) {
        g_max = std::max(g_max, std::hypot(v[2][k], v[3][k]));
    }
    for (int d = 0; d < 2; ++d) {
        for (auto& g : v[2 + d]) { g *= head; }
    }
    // The wind stress is a source whenever a wind is given, also a wind of
    // zero: the list of sources, which a restart compares, then follows from
    // the keys and not from the values.
    m_has_wind = in.surge_has_wind;
    const bool any_wind = any_value(sx) || any_value(sy);
    m_has_pressure = any_value(v[2]) || any_value(v[3]);
    m_slope_max = {{largest(v[2]), largest(v[3])}};
    m_stress.emplace_back(time, std::move(sx), mode);
    m_stress.emplace_back(time, std::move(sy), mode);
    m_slope.emplace_back(time, std::move(v[2]), mode);
    m_slope.emplace_back(time, std::move(v[3]), mode);

    // The line of the table: what flume.surge.wind, .pressure_gradient and
    // .file give. Grids alone print only their own lines.
    const bool table = !in.surge_file.empty() || table_wind || m_has_pressure
                       || (in.surge_wind_grids.empty() && in.surge_pressure_grids.empty()
                           && !in.surge_erf_wind && !in.surge_erf_pressure);
    if (table) {
        if (in.surge_file.empty()) {
            amrex::Print() << "FLUME: surge: constant";
        } else {
            amrex::Print() << "FLUME: surge: table from " << in.surge_file << ", "
                           << (mode == RainInterpolation::linear ? "linear" : "step") << " in time";
        }
        if (table_wind) {
            amrex::Print() << ", wind up to " << speed_max << " m/s (drag coefficient "
                           << in.surge_drag_coefficient << ", air " << in.surge_air_density
                           << " kg/m3)";
        }
        if (!in.surge_file.empty() || m_has_pressure) {
            amrex::Print() << ", pressure gradient up to " << g_max << " Pa/m";
        }
        amrex::Print() << ", water " << in.surge_water_density << " kg/m3\n";
    }
    const char* const in_time =
        (in.surge_interpolation == RainInterpolation::linear) ? "linear" : "step";
    if (!in.surge_wind_grids.empty()) {
        m_wind_field = std::make_unique<SurgeField>(SurgeField::Kind::wind, in, geom, ba, dm);
        amrex::Print() << "FLUME: surge: wind from " << m_wind_field->size() << " grid pair(s) of "
                       << in.surge_wind_grids << ", " << in_time << " in time, up to "
                       << m_wind_field->max_speed() << " m/s (drag coefficient "
                       << in.surge_drag_coefficient << ", air " << in.surge_air_density
                       << " kg/m3), water " << in.surge_water_density << " kg/m3\n";
    }
    if (!in.surge_pressure_grids.empty()) {
        m_pressure_field = std::make_unique<SurgeField>(SurgeField::Kind::pressure, in, geom, ba,
                                                        dm);
        const auto pr = m_pressure_field->pressure_range();
        amrex::Print() << "FLUME: surge: air pressure from " << m_pressure_field->size()
                       << " grid(s) of " << in.surge_pressure_grids << ", " << in_time
                       << " in time, from " << pr[0] << " to " << pr[1] << " Pa, water "
                       << in.surge_water_density << " kg/m3\n";
    }
    if (in.surge_erf_wind) {
        m_host_wind = std::make_unique<HostWind>(
            ba, dm, in.surge_air_density / in.surge_water_density * in.surge_drag_coefficient);
        amrex::Print() << "FLUME: surge: wind from the host model at 10 m, held over each host"
                          " step (drag coefficient "
                       << in.surge_drag_coefficient << ", air " << in.surge_air_density
                       << " kg/m3), water " << in.surge_water_density << " kg/m3\n";
    }
    if (in.surge_erf_pressure) {
        m_host_pressure = std::make_unique<HostPressure>(
            ba, dm, 1.0 / (in.surge_water_density * static_cast<double>(in.gravity)));
        amrex::Print() << "FLUME: surge: air pressure from the host model, brought to the datum"
                          " with air "
                       << in.surge_air_density << " kg/m3 and held over each host step, water "
                       << in.surge_water_density << " kg/m3\n";
    }
    // The host's wind and pressure are not known before the run: they are
    // taken to act.
    const bool field_acts = (m_wind_field && !m_wind_field->all_zero()) || m_pressure_field
                            || m_host_wind || m_host_pressure;
    if (!any_wind && !m_has_pressure && !field_acts) {
        amrex::Print() << "FLUME: surge: note: the wind and the pressure gradient are zero at"
                          " every time: nothing acts on the water\n";
    }
}

amrex::Array<double, 2>
Surge::stress_impulse (double t0, double t1) const
{
    return {{m_stress[0].integral(t1) - m_stress[0].integral(t0),
             m_stress[1].integral(t1) - m_stress[1].integral(t0)}};
}

amrex::Array<amrex::Real, 2>
Surge::pressure_slope (double t0, double t1) const
{
    amrex::Array<amrex::Real, 2> s;
    for (int d = 0; d < 2; ++d) {
        const TimeTable& table = m_slope[static_cast<std::size_t>(d)];
        // One entry: the value itself, free of the rounding of a mean.
        const bool mean = table.times().size() > 1 && t1 > t0;
        s[d] = static_cast<amrex::Real>(
            mean ? (table.integral(t1) - table.integral(t0)) / (t1 - t0) : table.value(t0));
    }
    return s;
}

WindStress::WindStress (const Surge& surge, amrex::Real dry_depth)
    : m_surge(surge), m_dry_depth(dry_depth)
{}

void
WindStress::apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real /*dt*/)
{
    // The ends of the step in double precision, as the rain (Rain::apply).
    const auto imp = m_surge.stress_impulse(ctx.time, ctx.time_end);
    if (imp[0] != 0.0 || imp[1] != 0.0) {
        apply_wind_stress(state,
                          {{static_cast<amrex::Real>(imp[0]), static_cast<amrex::Real>(imp[1])}},
                          m_dry_depth);
    }
    if (const SurgeField* f = m_surge.wind_field()) {
        f->add_impulse(state, ctx.time, ctx.time_end, m_dry_depth);
    }
    if (const HostWind* w = m_surge.host_wind()) {
        w->add_impulse(state, ctx.time, ctx.time_end, m_dry_depth);
    }
}

void
apply_wind_stress (amrex::MultiFab& state, const amrex::Array<amrex::Real, 2>& impulse,
                   amrex::Real dry_depth)
{
    const auto& s = state.arrays();
    const amrex::Real ix = impulse[0];
    const amrex::Real iy = impulse[1];
    // Each cell reads and writes only itself.
    amrex::ParallelFor(state,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const auto& a = s[box_no];
            // A dry cell holds no discharge, and a depth that is not finite
            // is left for the check of the state.
            if (!(a(i, j, k, State::h) > dry_depth)) { return; }
            a(i, j, k, State::hu) += ix;
            a(i, j, k, State::hv) += iy;
        });
    amrex::Gpu::streamSynchronize();
}

void
add_pressure_head (amrex::MultiFab& eff, const amrex::MultiFab& bed, const amrex::Geometry& geom,
                   const amrex::Array<amrex::Real, 2>& slope)
{
    const auto& e = eff.arrays();
    const auto& z = bed.const_arrays();
    const amrex::Box& domain = geom.Domain();
    const int ilo = domain.smallEnd(0);
    const int jlo = domain.smallEnd(1);
    const amrex::Real half = amrex::Real(0.5);
    // The distance of a cell centre from the centre of the domain, in cells.
    const amrex::Real ic = half * static_cast<amrex::Real>(domain.length(0)) - half;
    const amrex::Real jc = half * static_cast<amrex::Real>(domain.length(1)) - half;
    const amrex::Real rise_x = slope[0] * geom.CellSize(0);
    const amrex::Real rise_y = slope[1] * geom.CellSize(1);
    amrex::ParallelFor(eff,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            e[box_no](i, j, k) = z[box_no](i, j, k)
                                 + rise_x * (static_cast<amrex::Real>(i - ilo) - ic)
                                 + rise_y * (static_cast<amrex::Real>(j - jlo) - jc);
        });
    amrex::Gpu::streamSynchronize();
}

} // namespace flume
