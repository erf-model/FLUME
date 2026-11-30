#include "FLUME_SurgeField.H"
#include "FLUME_RainField.H"
#include "FLUME_Raster.H"
#include "FLUME_State.H"

#include <AMReX.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_ParReduce.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <tuple>

namespace flume {

namespace {

//! A double as text with every digit.
std::string
all_digits (double v)
{
    std::ostringstream s;
    s << std::setprecision(std::numeric_limits<double>::max_digits10) << v;
    return s.str();
}

//! Where the raster cell m of `r` is, for messages.
std::string
raster_cell (const Raster& r, std::size_t m)
{
    const auto i = static_cast<double>(m % static_cast<std::size_t>(r.nx));
    const auto j = static_cast<double>(m / static_cast<std::size_t>(r.nx));
    return "in the cell whose west edge is at x = " + all_digits(r.x0 + i * r.dx)
           + " and south edge at y = " + all_digits(r.y0 + j * r.dy);
}

// The kernels of SurgeField are free functions: nvcc does not accept a
// device lambda in a constructor or in a private member function.

//! The largest size of the stress (x, y) of any valid cell of `mf`, on this
//! rank.
double
max_stress (const amrex::MultiFab& mf)
{
    const auto& a = mf.const_arrays();
    const auto r = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpMax>{},
                                    amrex::TypeList<amrex::Real>{}, mf, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int kk) noexcept
            -> amrex::GpuTuple<amrex::Real>
        {
            return {std::hypot(a[b](i, j, kk, 0), a[b](i, j, kk, 1))};
        });
    return static_cast<double>(r);
}

//! The lowest and highest head of the valid cells of `mf`, and the largest
//! rise from a cell to the next in x and in y, on this rank. `mf` needs one
//! filled ghost layer; ihi and jhi are the high cells of the domain.
amrex::Array<double, 4>
head_range_and_rise (const amrex::MultiFab& mf, int ihi, int jhi)
{
    const auto& a = mf.const_arrays();
    const auto r = amrex::ParReduce(
        amrex::TypeList<amrex::ReduceOpMin, amrex::ReduceOpMax, amrex::ReduceOpMax,
                        amrex::ReduceOpMax>{},
        amrex::TypeList<amrex::Real, amrex::Real, amrex::Real, amrex::Real>{}, mf,
        amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int kk) noexcept
            -> amrex::GpuTuple<amrex::Real, amrex::Real, amrex::Real, amrex::Real>
        {
            const auto& h = a[b];
            // Not across the high side: that neighbour is a ghost
            // cell, across a periodic seam or outside the domain.
            const amrex::Real rx = (i < ihi) ? std::abs(h(i + 1, j, kk) - h(i, j, kk))
                                             : amrex::Real(0.0);
            const amrex::Real ry = (j < jhi) ? std::abs(h(i, j + 1, kk) - h(i, j, kk))
                                             : amrex::Real(0.0);
            return {h(i, j, kk), h(i, j, kk), rx, ry};
        });
    return {{static_cast<double>(amrex::get<0>(r)), static_cast<double>(amrex::get<1>(r)),
             static_cast<double>(amrex::get<2>(r)), static_cast<double>(amrex::get<3>(r))}};
}

//! dst = c |W| W of the wind W (x, y) of `uv`, in every valid cell.
void
stress_of_wind (amrex::MultiFab& dst, const amrex::MultiFab& uv, amrex::Real c)
{
    const auto& w = uv.const_arrays();
    const auto& d = dst.arrays();
    amrex::ParallelFor(dst,
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int kk) noexcept
        {
            const amrex::Real wx = w[b](i, j, kk, 0);
            const amrex::Real wy = w[b](i, j, kk, 1);
            const amrex::Real speed = std::hypot(wx, wy);
            d[b](i, j, kk, 0) = c * speed * wx;
            d[b](i, j, kk, 1) = c * speed * wy;
        });
}

//! dst += a src, components 0 to nc - 1, in every valid cell.
void
add_scaled (amrex::MultiFab& dst, const amrex::MultiFab& src, amrex::Real a, int nc)
{
    const auto& s = src.const_arrays();
    const auto& d = dst.arrays();
    amrex::ParallelFor(dst, amrex::IntVect(0), nc,
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int kk, int n) noexcept
        {
            d[b](i, j, kk, n) += a * s[b](i, j, kk, n);
        });
}

} // namespace

std::vector<std::pair<int, double>>
point_weights (const std::vector<double>& time, RainInterpolation mode, double t)
{
    const int n = static_cast<int>(time.size());
    AMREX_ALWAYS_ASSERT(n >= 1);
    // The last entry at or before t, or 0 before the first.
    const int k = std::max(
        static_cast<int>(std::upper_bound(time.begin(), time.end(), t) - time.begin()) - 1, 0);
    if (mode == RainInterpolation::step || k == n - 1 || t <= time[0]) { return {{k, 1.0}}; }
    const auto ku = static_cast<std::size_t>(k);
    const double u = (t - time[ku]) / (time[ku + 1] - time[ku]);
    std::vector<std::pair<int, double>> w;
    if (u < 1.0) { w.emplace_back(k, 1.0 - u); }
    if (u > 0.0) { w.emplace_back(k + 1, u); }
    return w;
}

SurgeField::SurgeField (Kind kind, const Inputs& in, const amrex::Geometry& geom,
                        const amrex::BoxArray& ba, const amrex::DistributionMapping& dm)
    : m_kind(kind),
      m_key(kind == Kind::wind ? "flume.surge.wind_grids" : "flume.surge.pressure_grids"),
      m_index(kind == Kind::wind ? in.surge_wind_grids : in.surge_pressure_grids),
      m_mode(in.surge_interpolation), m_geom(geom), m_ba(ba), m_dm(dm),
      m_stress_factor(in.surge_air_density / in.surge_water_density * in.surge_drag_coefficient),
      m_head_factor(1.0 / (in.surge_water_density * static_cast<double>(in.gravity)))
{
    AMREX_ALWAYS_ASSERT(!m_index.empty());
    if (m_kind == Kind::wind) {
        read_grid_index(m_key, m_index,
                        "a time in s and the paths of two ESRI ASCII grids, of the wind in x and"
                        " of the wind in y in m/s",
                        2, m_time, m_grid);
    } else {
        read_grid_index(m_key, m_index,
                        "a time in s and the path of an ESRI ASCII grid of the air pressure in Pa",
                        1, m_time, m_grid);
    }
    m_sum.define(m_ba, m_dm, ncomp(), 0);

    // Every entry once: the checks, and the sizes the run prints and checks.
    // The frame of the pressure gets one ghost layer for the rise.
    amrex::MultiFab tmp(m_ba, m_dm, ncomp(), m_kind == Kind::pressure ? 1 : 0);
    m_max.assign(m_time.size(), 0.0);
    m_p_range = {{std::numeric_limits<double>::infinity(),
                  -std::numeric_limits<double>::infinity()}};
    const amrex::Box domain = m_geom.Domain();
    const int ihi = domain.bigEnd(0);
    const int jhi = domain.bigEnd(1);
    for (int k = 0; k < size(); ++k) {
        load(k, tmp);
        if (m_kind == Kind::wind) {
            // The stress is c |W| W, so |W| = sqrt(|stress| / c).
            double s = max_stress(tmp);
            amrex::ParallelDescriptor::ReduceRealMax(s);
            m_max[static_cast<std::size_t>(k)] = s;
            m_speed_max = std::max(m_speed_max, std::sqrt(s / m_stress_factor));
        } else {
            tmp.FillBoundary(m_geom.periodicity());
            amrex::Array<double, 4> v = head_range_and_rise(tmp, ihi, jhi);
            amrex::ParallelDescriptor::ReduceRealMin(v[0]);
            amrex::ParallelDescriptor::ReduceRealMax(&v[1], 3);
            m_p_range[0] = std::min(m_p_range[0], surge_reference_pressure + v[0] / m_head_factor);
            m_p_range[1] = std::max(m_p_range[1], surge_reference_pressure + v[1] / m_head_factor);
            m_rise_max[0] = std::max(m_rise_max[0], v[2]);
            m_rise_max[1] = std::max(m_rise_max[1], v[3]);
        }
    }
}

bool
SurgeField::all_zero () const
{
    return std::all_of(m_max.begin(), m_max.end(), [] (double s) { return s == 0.0; });
}

void
SurgeField::load (int k, amrex::MultiFab& dst) const
{
    const auto ku = static_cast<std::size_t>(k);
    const int nc = ncomp();
    const char* const comp_name[2] = {"wind in x", "wind in y"};
    amrex::MultiFab uv;
    if (m_kind == Kind::wind) { uv.define(m_ba, m_dm, 2, 0); }
    for (int c = 0; c < nc; ++c) {
        const std::string& path = m_grid[static_cast<std::size_t>(nc) * ku + static_cast<std::size_t>(c)];
        const std::string what = (m_kind == Kind::wind) ? comp_name[c] : "air pressure";
        // read_raster prefixes "flume." to the key.
        const std::string key = m_key.substr(6) + " (" + m_index + "), entry " + std::to_string(k + 1)
                                + " at " + all_digits(m_time[ku]) + " s: grid of the " + what;
        Raster r = read_raster(key, path, m_geom);
        // Every rank holds the same values, so every rank aborts with the
        // same message.
        for (std::size_t m = 0; m < r.value.size(); ++m) {
            if (r.nodata[m] != 0) { continue; }
            const double v = r.value[m];
            if (m_kind == Kind::wind && !(std::abs(v) <= surge_grid_wind_max)) {
                amrex::Abort("flume." + key + " (" + path + "): the wind must be >= "
                             + all_digits(-surge_grid_wind_max) + " and <= "
                             + all_digits(surge_grid_wind_max) + " m/s; it is " + all_digits(v)
                             + " " + raster_cell(r, m));
            }
            if (m_kind == Kind::pressure
                && !(v >= surge_grid_pressure_min && v <= surge_grid_pressure_max)) {
                amrex::Abort("flume." + key + " (" + path + "): the air pressure must be >= "
                             + all_digits(surge_grid_pressure_min) + " and <= "
                             + all_digits(surge_grid_pressure_max) + " Pa; it is " + all_digits(v)
                             + " " + raster_cell(r, m));
            }
        }
        if (m_kind == Kind::wind) {
            sample_bilinear(uv, c, r, m_geom);
        } else {
            // The head, in double, then interpolated: the same as the head
            // of the interpolated pressure.
            for (std::size_t m = 0; m < r.value.size(); ++m) {
                if (r.nodata[m] == 0) {
                    r.value[m] = (r.value[m] - surge_reference_pressure) * m_head_factor;
                }
            }
            sample_bilinear(dst, 0, r, m_geom);
        }
    }
    if (m_kind == Kind::wind) {
        // The stress of each cell, as Surge computes that of a table.
        stress_of_wind(dst, uv, static_cast<amrex::Real>(m_stress_factor));
        // `uv` goes out of scope.
        amrex::Gpu::streamSynchronize();
    }
}

const amrex::MultiFab&
SurgeField::frame (int k) const
{
    auto it = m_held.find(k);
    if (it == m_held.end()) {
        it = m_held.emplace(std::piecewise_construct, std::forward_as_tuple(k),
                            std::forward_as_tuple(m_ba, m_dm, ncomp(), 0)).first;
        load(k, it->second);
    }
    return it->second;
}

void
SurgeField::drop_before (int keep) const
{
    for (auto it = m_held.begin(); it != m_held.end() && it->first < keep;) {
        it = m_held.erase(it);
    }
}

void
SurgeField::accumulate (amrex::MultiFab& dst, const std::vector<std::pair<int, double>>& w,
                        int keep) const
{
    const int nc = ncomp();
    std::unique_ptr<amrex::MultiFab> once;
    dst.setVal(amrex::Real(0.0), 0, nc, 0);
    for (const auto& [k, wk] : w) {
        if (m_kind == Kind::wind && m_max[static_cast<std::size_t>(k)] == 0.0) { continue; }
        // A frame no later step uses is mapped into `once` and not kept.
        const amrex::MultiFab* mf = nullptr;
        if (k >= keep || m_held.count(k) != 0) {
            mf = &frame(k);
        } else {
            if (!once) { once = std::make_unique<amrex::MultiFab>(m_ba, m_dm, nc, 0); }
            load(k, *once);
            mf = once.get();
        }
        add_scaled(dst, *mf, static_cast<amrex::Real>(wk), nc);
        // `once` is overwritten by the next frame: finish with it first.
        amrex::Gpu::streamSynchronize();
    }
    drop_before(keep);
}

void
SurgeField::add_impulse (amrex::MultiFab& state, double t0, double t1, amrex::Real dry_depth) const
{
    AMREX_ALWAYS_ASSERT(m_kind == Kind::wind);
    const auto w = entry_weights(m_time, m_mode, t0, t1);
    const int keep = entry_span(m_time, m_mode, t1, t1).first;
    const bool any = std::any_of(w.begin(), w.end(), [&] (const std::pair<int, double>& e) {
        return m_max[static_cast<std::size_t>(e.first)] != 0.0;
    });
    if (!any) {
        drop_before(keep);
        return;
    }
    accumulate(m_sum, w, keep);
    const auto& s = state.arrays();
    const auto& imp = m_sum.const_arrays();
    // Each cell reads and writes only itself.
    amrex::ParallelFor(state,
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
        {
            const auto& a = s[b];
            // A dry cell holds no discharge, and a depth that is not finite
            // is left for the check of the state.
            if (!(a(i, j, k, State::h) > dry_depth)) { return; }
            a(i, j, k, State::hu) += imp[b](i, j, k, 0);
            a(i, j, k, State::hv) += imp[b](i, j, k, 1);
        });
    amrex::Gpu::streamSynchronize();
}

bool
SurgeField::fill_head (amrex::MultiFab& eff, const amrex::MultiFab& bed, double t0, double t1) const
{
    AMREX_ALWAYS_ASSERT(m_kind == Kind::pressure);
    std::vector<std::pair<int, double>> w;
    if (size() > 1 && t1 > t0) {
        w = entry_weights(m_time, m_mode, t0, t1);
        // One entry over the whole step: its frame itself, free of the
        // rounding of a mean, so a held frame builds the bed once.
        if (w.size() == 1) {
            w[0].second = 1.0;
        } else {
            for (auto& e : w) { e.second /= (t1 - t0); }
        }
    } else {
        w = point_weights(m_time, m_mode, t0);
    }
    const int keep = entry_span(m_time, m_mode, std::max(t0, t1), std::max(t0, t1)).first;
    if (m_filled && w == m_last) {
        drop_before(keep);
        return false;
    }
    accumulate(m_sum, w, keep);
    const auto& e = eff.arrays();
    const auto& z = bed.const_arrays();
    const auto& head = m_sum.const_arrays();
    amrex::ParallelFor(eff, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
        {
            e[b](i, j, k) = z[b](i, j, k) + head[b](i, j, k);
        });
    amrex::Gpu::streamSynchronize();
    m_last = std::move(w);
    m_filled = true;
    return true;
}

} // namespace flume
