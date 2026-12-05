/**
 * @file FLUME_ERFFloodEngine.cpp
 * @brief FLUME as a flood engine of ERF (erf.flood.engine = flume)
 *
 * ERF builds the flood grid (ERF_FloodGrid.H): the region its anchor level's
 * boxes cover (the whole domain on level 0, the refined region, such as a
 * catchment, on a finer level), refined in x and y by erf.flood.grid_ratio.
 * Its boxes are those of the anchor level and have the same owners, so a
 * flood box sits on the rank of the atmospheric columns above it. FLUME runs
 * on that grid with its own inputs (flume.*, as in a stand-alone run, less
 * the keys ERF sets: read_inputs, FLUME_Inputs.H). The bed is FLUME's own
 * (flume.bed.*), or with flume.bed.erf_terrain = 1 ERF's terrain: each flood
 * cell takes the bilinear surface through the four ground nodes of its
 * column at its centre (terrain_bed, terrain_to_flood).
 *
 * Each ERF step of the anchor level, advance() takes FLUME steps, each set by
 * FLUME's CFL number, rain and flume.max_dt, until FLUME lands on the end of
 * the ERF step. The rain is FLUME's own (flume.rain.*), or, with
 * flume.rain.type = microphysics, the surface precipitation of ERF's
 * microphysics over the ERF step: liquid and frozen (snow, graupel, hail) as
 * liquid water, each column's on the flood cells under it, at a rate held
 * constant over the ERF step (HostRain, FLUME_Forcing.H). With
 * flume.surge.erf_wind = 1 the wind of the storm surge is ERF's: the
 * velocity at the centre of the lowest cell of each column after the ERF
 * step, brought to 10 m by the neutral log law with the roughness length
 * flume.surge.roughness_length, on the flood cells under the column and held
 * over the ERF step (HostWind, FLUME_HostWind.H). With
 * flume.surge.erf_pressure = 1 the air pressure of the storm surge is ERF's:
 * the pressure at the ground of each column after the ERF step, brought to
 * FLUME's datum with flume.surge.air_density, interpolated bilinearly
 * between the column centres to the flood cells and held over the ERF step
 * (HostPressure, FLUME_HostPressure.H). With ERF's fixed step equal to
 * flume.max_dt, and FLUME's own step not shorter, every ERF step is one
 * FLUME step, and with prescribed rain the run is that of the stand-alone run
 * with the same flume.max_dt, to the last bit.
 *
 * ERF writes the flood plotfiles (erf.flood.plot_file, plot_int, plot_per):
 * FLUME's plotfile, named with ERF's step. ERF's checkpoints carry FLUME's
 * (under Level_<lev>/FLUME), and erf.restart continues from them. The ERF
 * plotfile can carry flood_depth, flood_discharge_x, flood_discharge_y,
 * flood_bed_elevation and flood_surface_elevation, averaged over each
 * atmospheric column. FLUME's water-balance and gauge files are written as in
 * a stand-alone run, every flume.log_int FLUME steps.
 */
#include <ERF.H>
#include <ERF_FloodEngineRegistry.H>
#include <ERF_FloodGrid.H>

#include "FLUME_Flood.H"
#include "FLUME_Inputs.H"
#include "FLUME_State.H"

#include <AMReX.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_Utility.H>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

//! The fields the ERF plotfile can carry, and where each comes from:
//! a component of the state, the bed, or the bed plus the depth.
enum class Field : int { depth, discharge_x, discharge_y, bed, surface };

const std::map<std::string, Field>& plot_fields ()
{
    static const std::map<std::string, Field> fields{
        {"flood_depth", Field::depth},
        {"flood_discharge_x", Field::discharge_x},
        {"flood_discharge_y", Field::discharge_y},
        {"flood_bed_elevation", Field::bed},
        {"flood_surface_elevation", Field::surface},
    };
    return fields;
}

// The kernels are free functions: nvcc does not take a device lambda in a
// private member function.

//! depth = (rain + snow) / 1000, in m, from the two components of `precip`
//! (kg/m2) on the flood grid.
void precip_depth (amrex::MultiFab& depth, const amrex::MultiFab& precip)
{
    const amrex::Real kg_per_m2_to_m = amrex::Real(1.0e-3);
    const auto& p = precip.const_arrays();
    const auto& d = depth.arrays();
    amrex::ParallelFor(depth, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
    {
        d[b](i, j, k) = (p[b](i, j, k, 0) + p[b](i, j, k, 1)) * kg_per_m2_to_m;
    });
    amrex::Gpu::streamSynchronize();
}

//! ground = the mean of the four nodes at the bottom of each cell of the
//! slab, from ERF's heights of the nodes.
void column_ground (amrex::MultiFab& ground, const amrex::MultiFab& z_nd)
{
    for (amrex::MFIter mfi(ground); mfi.isValid(); ++mfi) {
        const auto z = z_nd.const_array(mfi);
        const auto g = ground.array(mfi);
        amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            g(i, j, k) = amrex::Real(0.25) * (z(i, j, k) + z(i + 1, j, k) + z(i, j + 1, k)
                                              + z(i + 1, j + 1, k));
        });
    }
    amrex::Gpu::streamSynchronize();
}

//! f = zc - ground: the height of the centre of the lowest cell above the
//! ground of its column.
void height_above_ground (amrex::MultiFab& f, const amrex::MultiFab& zc,
                          const amrex::MultiFab& ground)
{
    for (amrex::MFIter mfi(f); mfi.isValid(); ++mfi) {
        const auto c = zc.const_array(mfi);
        const auto g = ground.const_array(mfi);
        const auto a = f.array(mfi);
        amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            a(i, j, k) = c(i, j, k) - g(i, j, k);
        });
    }
    amrex::Gpu::streamSynchronize();
}

//! f = ln(10 / z0) / ln(f / z0): the factor of the neutral log law, from
//! the height f.
void log_law_factor (amrex::MultiFab& f, amrex::Real z0)
{
    const amrex::Real ln10 = std::log(amrex::Real(10.0) / z0);
    for (amrex::MFIter mfi(f); mfi.isValid(); ++mfi) {
        const auto a = f.array(mfi);
        amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            a(i, j, k) = ln10 / std::log(a(i, j, k) / z0);
        });
    }
    amrex::Gpu::streamSynchronize();
}

//! w = f times the velocity at the centre of the lowest cell: the mean of
//! the two faces in x (component 0) and of the two in y (component 1).
void wind_at_ten (amrex::MultiFab& w, const amrex::MultiFab& xvel, const amrex::MultiFab& yvel,
                  const amrex::MultiFab& factor)
{
    const amrex::Real half = amrex::Real(0.5);
    for (amrex::MFIter mfi(w); mfi.isValid(); ++mfi) {
        const auto u = xvel.const_array(mfi);
        const auto v = yvel.const_array(mfi);
        const auto f = factor.const_array(mfi);
        const auto a = w.array(mfi);
        amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real uc = half * (u(i, j, k) + u(i + 1, j, k));
            const amrex::Real vc = half * (v(i, j, k) + v(i, j + 1, k));
            a(i, j, k, 0) = f(i, j, k) * uc;
            a(i, j, k, 1) = f(i, j, k) * vc;
        });
    }
    amrex::Gpu::streamSynchronize();
}

//! p = ps + rho_g ground: the pressure at the ground of each column brought
//! to the datum, z = 0, with the hydrostatic gradient rho_g (Pa/m).
void pressure_at_datum (amrex::MultiFab& p, const amrex::MultiFab& ps,
                        const amrex::MultiFab& ground, amrex::Real rho_g)
{
    for (amrex::MFIter mfi(p); mfi.isValid(); ++mfi) {
        const auto s = ps.const_array(mfi);
        const auto g = ground.const_array(mfi);
        const auto a = p.array(mfi);
        amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            a(i, j, k) = s(i, j, k) + rho_g * g(i, j, k);
        });
    }
    amrex::Gpu::streamSynchronize();
}

//! The ghost columns of `p` that lie beyond the flood region `region` (in x
//! and y) in a direction d with fill[d] false take the value of the nearest
//! column inside it. The others are the valid columns of a neighbouring box
//! (or of one across a periodic side), which FillBoundary has filled. The
//! nearest column inside is a valid column or one of those, so the result
//! does not depend on how the region is cut into boxes.
void hold_beyond_region (amrex::MultiFab& p, const amrex::Box& region,
                         const amrex::GpuArray<int, 2>& fill)
{
    const int ilo = region.smallEnd(0);
    const int ihi = region.bigEnd(0);
    const int jlo = region.smallEnd(1);
    const int jhi = region.bigEnd(1);
    const auto& a = p.arrays();
    amrex::ParallelFor(p, p.nGrowVect(), [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
    {
        const int is = fill[0] ? i : amrex::Clamp(i, ilo, ihi);
        const int js = fill[1] ? j : amrex::Clamp(j, jlo, jhi);
        // Only cells beyond the region are written, from cells inside it.
        if (is != i || js != j) { a[b](i, j, k) = a[b](is, js, k); }
    });
    amrex::Gpu::streamSynchronize();
}

//! Fill component 0 of the flood cells of `flood` from the column values of
//! `p` (one filled ghost column) by bilinear interpolation between the
//! column centres. The flood grid refines the columns by `ratio` in x and
//! y, flood cell (0, 0) lies in column `atm_lo`, and box n of `flood` lies
//! under box n of `p` on the same rank. With an odd ratio the flood cell at
//! the centre of a column takes the column's value; with ratio 1 every cell
//! does.
void bilinear_to_flood (amrex::MultiFab& flood, const amrex::MultiFab& p, int ratio,
                        const amrex::IntVect& atm_lo, int k_atm)
{
    const int two_r = 2 * ratio;
    const amrex::Real inv_two_r = amrex::Real(1.0) / static_cast<amrex::Real>(two_r);
    const amrex::Real one = amrex::Real(1.0);
    const int ilo = atm_lo[0];
    const int jlo = atm_lo[1];
    const auto& a = p.const_arrays();
    const auto& f = flood.arrays();
    amrex::ParallelFor(flood, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
    {
        // The centre of flood cell i is at (2 i + 1 - ratio) / (2 ratio)
        // column widths from the centre of the region's first column.
        const int nx = 2 * i + 1 - ratio;
        const int ny = 2 * j + 1 - ratio;
        // Floor divisions: nx and ny are negative in the first half column.
        const int ix = (nx >= 0) ? nx / two_r : -((-nx + two_r - 1) / two_r);
        const int jy = (ny >= 0) ? ny / two_r : -((-ny + two_r - 1) / two_r);
        const amrex::Real wx = static_cast<amrex::Real>(nx - two_r * ix) * inv_two_r;
        const amrex::Real wy = static_cast<amrex::Real>(ny - two_r * jy) * inv_two_r;
        const int i0 = ix + ilo;
        const int j0 = jy + jlo;
        const auto& c = a[b];
        f[b](i, j, k) = (one - wx) * (one - wy) * c(i0, j0, k_atm)
                        + wx * (one - wy) * c(i0 + 1, j0, k_atm)
                        + (one - wx) * wy * c(i0, j0 + 1, k_atm)
                        + wx * wy * c(i0 + 1, j0 + 1, k_atm);
    });
    amrex::Gpu::streamSynchronize();
}

//! Fill the flood cells of `bed` from ERF's heights of the mesh nodes `z_nd`
//! at node level `k_nd` (the ground): each flood cell takes the bilinear
//! surface through the four ground nodes of the column it lies under, at its
//! centre. The flood grid refines the columns by `ratio` in x and y, flood
//! cell (0, 0) lies in column `atm_lo`, and box n of `bed` lies under box n
//! of `z_nd` on the same rank. Flood cell q of a column (0 <= q < ratio) has
//! its centre (2 q + 1) / (2 ratio) of a column width from the column's
//! lower node. The surface is continuous from column to column, holds a
//! plane exactly, and its mean over the ratio x ratio cells of a column is
//! the mean of the column's four ground nodes (column_ground).
void terrain_to_flood (amrex::MultiFab& bed, const amrex::MultiFab& z_nd, int ratio,
                       const amrex::IntVect& atm_lo, int k_nd)
{
    const amrex::Real inv_two_r = amrex::Real(1.0) / static_cast<amrex::Real>(2 * ratio);
    const amrex::Real one = amrex::Real(1.0);
    const int ilo = atm_lo[0];
    const int jlo = atm_lo[1];
    for (amrex::MFIter mfi(bed); mfi.isValid(); ++mfi) {
        const auto z = z_nd.const_array(mfi);
        const auto f = bed.array(mfi);
        amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // Flood indices start at 0, so the divisions are floors.
            const int ic = i / ratio;
            const int jc = j / ratio;
            const amrex::Real wx = static_cast<amrex::Real>(2 * (i - ic * ratio) + 1) * inv_two_r;
            const amrex::Real wy = static_cast<amrex::Real>(2 * (j - jc * ratio) + 1) * inv_two_r;
            const int i0 = ic + ilo;
            const int j0 = jc + jlo;
            f(i, j, k) = (one - wx) * (one - wy) * z(i0, j0, k_nd)
                         + wx * (one - wy) * z(i0 + 1, j0, k_nd)
                         + (one - wx) * wy * z(i0, j0 + 1, k_nd)
                         + wx * wy * z(i0 + 1, j0 + 1, k_nd);
        });
    }
    amrex::Gpu::streamSynchronize();
}

//! Abort, naming `key`, unless ERF's terrain stands still and lies under the
//! mesh (erf.terrain_type = None or StaticFittedMesh): then the bottom nodes
//! of the mesh are the ground and do not move. `why` ends the message.
void require_static_terrain (const std::string& erf_prefix, const std::string& key,
                             const std::string& why)
{
    std::string terrain = "None";
    amrex::ParmParse(erf_prefix).query("terrain_type", terrain);
    std::string t = terrain;
    std::transform(t.begin(), t.end(), t.begin(),
                   [] (unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (t != "none" && t != "staticfittedmesh") {
        amrex::Abort("[FLOOD] flume: " + key + " needs " + erf_prefix
                     + ".terrain_type = None or StaticFittedMesh (it is " + terrain + "): "
                     + why);
    }
}

//! The k = 0 slabs of the cells of ERF's nodal heights `z_nd`, one per box,
//! on the same owners: the columns of the flood grid's level. A new list of
//! boxes: BoxArray::set() would write into the boxes the copy shares with
//! ERF's grids.
amrex::BoxArray column_slabs (const amrex::MultiFab& z_nd)
{
    const amrex::BoxArray cells = amrex::convert(z_nd.boxArray(), amrex::IntVect(0));
    const int klo = cells.minimalBox().smallEnd(2);
    amrex::BoxList bl;
    for (int n = 0; n < cells.size(); ++n) {
        amrex::Box b = cells[n];
        b.setSmall(2, klo);
        b.setBig(2, klo);
        bl.push_back(b);
    }
    return amrex::BoxArray(std::move(bl));
}

class FLUMEFloodEngine : public FloodEngine
{
public:
    const char* name () const override { return "flume"; }

    // FLUME needs no more of ERF than the flood grid, which the coupling has
    // checked (verify_flood_prerequisites).
    void verify_prerequisites (const ERF& /*erf*/, int /*lev*/) override {}

    void initialize (const ERF& erf, int lev, const FloodGrid& fg,
                     const amrex::MultiFab* z_phys_nd_atm) override
    {
        m_lev = lev;
        m_grid = fg;
        m_in = flume::read_inputs(&fg.geom);
        std::unique_ptr<amrex::MultiFab> bed;
        if (m_in.bed_erf_terrain) { bed = terrain_bed(erf.pp_prefix, fg, z_phys_nd_atm); }
        m_flood = std::make_unique<flume::Flood>(m_in, fg.ba, fg.dm, bed.get());
        if (m_in.surge_erf_wind || m_in.surge_erf_pressure) {
            start_columns(erf.pp_prefix, z_phys_nd_atm);
        }
        if (m_in.surge_erf_wind) {
            m_log_factor = std::make_unique<amrex::MultiFab>(m_ground->boxArray(),
                                                             m_ground->DistributionMap(), 1, 0);
            m_wind_atm = std::make_unique<amrex::MultiFab>(m_ground->boxArray(),
                                                           m_ground->DistributionMap(), 2, 0);
        }
        if (m_in.surge_erf_pressure) { start_pressure(erf); }
        // Before the plotfile ERF writes at step 0, as a stand-alone run
        // updates the maps before its first plotfile. A restart replaces them.
        m_flood->start_maps();
    }

    void start_run (amrex::Real stop_time, int max_step, int steps_per_coarse_step) override
    {
        if (stop_time < std::numeric_limits<amrex::Real>::max()) {
            m_stop_time = static_cast<double>(stop_time);
        }
        if (max_step < std::numeric_limits<int>::max()) {
            m_max_steps = static_cast<long long>(max_step) * steps_per_coarse_step;
        }
        m_steps_per_coarse_step = steps_per_coarse_step;
        // On a restart ERF counts its steps on from the checkpoint's, and
        // max_step counts them from the start of the first run. A checkpoint
        // with flood state hands the step over (read_checkpoint); one without
        // does not, so it is read here from ERF's checkpoint header.
        std::string chk;
        amrex::ParmParse("erf").query("restart", chk);
        amrex::ParmParse("amr").query("restart", chk);
        if (!chk.empty()) {
            m_restart_step = erf_checkpoint_step(chk);
            m_steps = m_restart_step;
        }
    }

    // ERF's precipitation with flume.rain.type = microphysics (ERF then stops
    // at start-up unless its microphysics accumulates surface precipitation);
    // otherwise FLUME's own rain (flume.rain.*) drives it.
    bool wants_surface_precip () const override
    {
        return m_in.rain_type == flume::RainType::microphysics;
    }

    // ERF's surface pressure with flume.surge.erf_pressure = 1.
    bool wants_surface_pressure () const override { return m_in.surge_erf_pressure; }

    void advance (const FloodForcing& forcing) override
    {
        if (!m_started) {
            // A clean start, or a restart from a checkpoint without flood
            // state: FLUME starts from its initial state at ERF's time.
            // Its maps start again at that time: the arrival time of a cell
            // wet at the start is ERF's time, not 0.
            if (!m_flood->restarted()) {
                m_flood->set_time(forcing.time);
                m_flood->start_maps();
                m_flood->start_logs();
            }
            m_started = true;
        }
        follow_clock(forcing);

        // ERF's time at the end of its step (in double, as ERF keeps it).
        const double t_end = forcing.time + static_cast<double>(forcing.dt);
        if (flume::HostRain* rain = m_flood->host_rain()) {
            set_rain(*rain, forcing);
            m_flood->set_host_rain_step(forcing.time, t_end, "ERF's microphysics");
        }
        if (flume::HostWind* wind = m_flood->host_wind()) {
            set_wind(*wind, forcing);
            m_flood->set_host_wind_step(forcing.time, t_end, "ERF");
        }
        if (flume::HostPressure* pressure = m_flood->host_pressure()) {
            set_pressure(*pressure, forcing);
            m_flood->set_host_pressure_step(forcing.time, t_end, "ERF");
        }
        while (m_flood->time() < t_end) { m_flood->step_to(t_end); }
        ++m_steps;

        const bool last_step = (m_max_steps >= 0 && m_steps >= m_max_steps)
            || (m_stop_time >= 0.0 && t_end >= m_stop_time - stop_tolerance(forcing));
        if (last_step && !m_finished) {
            m_flood->finish(false);
            m_finished = true;
        }
    }

    void write_checkpoint (const std::string& checkpointname) const override
    {
        m_flood->write_checkpoint(checkpoint_dir(checkpointname));
    }

    void read_checkpoint (const std::string& restart_chkfile, int step) override
    {
        // The step read from ERF's header (start_run) must be the one ERF
        // hands over: otherwise the header is not laid out as
        // erf_checkpoint_step reads it, and a restart from a checkpoint
        // without flood state would count its steps wrong.
        if (m_restart_step != step) {
            amrex::Abort("[FLOOD] flume: ERF's checkpoint " + restart_chkfile + "/Header gives step "
                         + std::to_string(m_restart_step) + " on level " + std::to_string(m_lev)
                         + ", but ERF restarts at step " + std::to_string(step)
                         + ": the header is not laid out as FLUME reads it");
        }
        m_flood->restart(checkpoint_dir(restart_chkfile));
        m_started = true;
        m_steps = step;
    }

    void write_plotfile (const std::string& plotfile_prefix, amrex::Real /*time*/,
                         int step) const override
    {
        // FLUME's time and step go into the header; the name carries ERF's step.
        m_flood->check_state();
        m_flood->write_plotfile(amrex::Concatenate(plotfile_prefix, step, 5));
    }

    std::vector<std::string> plot_var_names () const override
    {
        std::vector<std::string> names;
        for (const auto& f : plot_fields()) { names.push_back(f.first); }
        return names;
    }

    const amrex::MultiFab* plot_var (const std::string& name) const override
    {
        const auto it = plot_fields().find(name);
        if (it == plot_fields().end() || !m_flood) { return nullptr; }
        const amrex::MultiFab& state = m_flood->state();
        const amrex::MultiFab& bed = m_flood->bed();
        auto& out = m_plot[name];
        if (!out) { out = std::make_unique<amrex::MultiFab>(state.boxArray(), state.DistributionMap(), 1, 0); }
        switch (it->second) {
        case Field::depth:
            amrex::MultiFab::Copy(*out, state, flume::State::h, 0, 1, 0);
            break;
        case Field::discharge_x:
            amrex::MultiFab::Copy(*out, state, flume::State::hu, 0, 1, 0);
            break;
        case Field::discharge_y:
            amrex::MultiFab::Copy(*out, state, flume::State::hv, 0, 1, 0);
            break;
        case Field::bed:
            amrex::MultiFab::Copy(*out, bed, 0, 0, 1, 0);
            break;
        case Field::surface:
            amrex::MultiFab::LinComb(*out, amrex::Real(1.0), bed, 0, amrex::Real(1.0), state,
                                     flume::State::h, 0, 1, 0);
            break;
        }
        return out.get();
    }

private:
    /**
     * Fill rain.depth() with the rain of this ERF step on the flood grid: the precipitation of each
     * column (kg/m2, the liquid and the frozen part) on every flood cell under
     * it, as a depth of liquid water, m (1 kg/m2 is 1 mm).
     */
    void set_rain (flume::HostRain& rain, const FloodForcing& forcing)
    {
        if (forcing.precip_k0 == nullptr) {
            amrex::Abort("[FLOOD] flume: flume.rain.type = microphysics, but ERF handed over no"
                         " surface precipitation");
        }
        if (forcing.precip_k0->nComp() != 2) {
            amrex::Abort("[FLOOD] flume: ERF's surface precipitation has "
                         + std::to_string(forcing.precip_k0->nComp())
                         + " component(s); 2 (liquid, frozen) expected");
        }
        amrex::MultiFab& depth = rain.depth();
        if (!m_precip) {
            m_precip = std::make_unique<amrex::MultiFab>(depth.boxArray(), depth.DistributionMap(), 2, 0);
        }
        fill_flood_from_atm_k0(*m_precip, *forcing.precip_k0, m_grid, 0, 0);
        fill_flood_from_atm_k0(*m_precip, *forcing.precip_k0, m_grid, 1, 1);
        precip_depth(depth, *m_precip);
    }

    /**
     * The bed with flume.bed.erf_terrain = 1, at start-up: ERF's terrain, on
     * the flood grid (terrain_to_flood). The terrain must stand still and
     * lie under the mesh (erf.terrain_type = None or StaticFittedMesh), so
     * the bottom nodes of the mesh are the ground; with None they are flat,
     * at the bottom of ERF's domain.
     */
    std::unique_ptr<amrex::MultiFab> terrain_bed (const std::string& erf_prefix,
                                                  const FloodGrid& fg,
                                                  const amrex::MultiFab* z_phys_nd) const
    {
        const std::string key = "flume.bed.erf_terrain = 1";
        require_static_terrain(erf_prefix, key,
                               "the bed is taken from the bottom nodes of the mesh, which must"
                               " follow the ground and not move (EB and ImmersedForcing"
                               " terrain lies inside the mesh, not under it)");
        if (z_phys_nd == nullptr) {
            amrex::Abort("[FLOOD] flume: " + key + ", but ERF handed over no heights of the"
                         " mesh nodes");
        }
        auto bed = std::make_unique<amrex::MultiFab>(fg.ba, fg.dm, 1, 0);
        // Box b of the flood grid refines box b of the columns in x and y,
        // on the same rank (ERF's own test of the pairing).
        const amrex::BoxArray slab = column_slabs(*z_phys_nd);
        const amrex::MultiFab columns(slab, z_phys_nd->DistributionMap(), 1, 0,
                                      amrex::MFInfo().SetAlloc(false));
        if (!flood_pairs_with_atm(*bed, columns, fg)) {
            amrex::Abort("[FLOOD] flume: the flood grid does not pair box for box with the"
                         " columns of level " + std::to_string(m_lev));
        }
        terrain_to_flood(*bed, *z_phys_nd, fg.C, fg.atm_lo, slab.minimalBox().smallEnd(2));
        return bed;
    }

    /**
     * The wind or the pressure from ERF (flume.surge.erf_wind = 1 or
     * flume.surge.erf_pressure = 1), at start-up: the terrain must stand
     * still and lie under the mesh (erf.terrain_type None or
     * StaticFittedMesh), so the lowest cell of each column is its first cell
     * above the ground and stays so. Keeps the height of the ground of each
     * column, the mean of the four nodes at the bottom of its lowest cell,
     * on the k = 0 slabs of the flood grid's level: the wind is brought to
     * 10 m above it, and the pressure from it to the datum.
     */
    void start_columns (const std::string& erf_prefix, const amrex::MultiFab* z_phys_nd)
    {
        const std::string key = (m_in.surge_erf_wind && m_in.surge_erf_pressure)
                                    ? "flume.surge.erf_wind = 1 (and flume.surge.erf_pressure = 1)"
                                : m_in.surge_erf_wind ? "flume.surge.erf_wind = 1"
                                                      : "flume.surge.erf_pressure = 1";
        require_static_terrain(erf_prefix, key,
                               "the wind is taken at the centre of the lowest cell of each"
                               " column, and the pressure is brought to the datum from the"
                               " ground of each column, which must be a ground that does not"
                               " move");
        if (z_phys_nd == nullptr) {
            amrex::Abort("[FLOOD] flume: " + key + ", but ERF handed over no"
                         " heights of the mesh nodes");
        }
        const amrex::BoxArray slab = column_slabs(*z_phys_nd);
        const amrex::DistributionMapping& dm = z_phys_nd->DistributionMap();
        m_ground = std::make_unique<amrex::MultiFab>(slab, dm, 1, 0);
        column_ground(*m_ground, *z_phys_nd);
    }

    /**
     * The pressure with flume.surge.erf_pressure = 1, at start-up: the
     * column values with one ghost column in x and y, how their ghost
     * columns are filled (across a periodic side where the flood region
     * spans the domain, otherwise held from the nearest column inside the
     * region), and a note when a finer level can cover the flood grid's
     * level.
     */
    void start_pressure (const ERF& erf)
    {
        const amrex::BoxArray& slab = m_ground->boxArray();
        m_pressure_atm = std::make_unique<amrex::MultiFab>(slab, m_ground->DistributionMap(), 1,
                                                           amrex::IntVect(1, 1, 0));
        m_pressure_atm->setVal(amrex::Real(0.0));
        m_region = slab.minimalBox();
        const amrex::Geometry& g = erf.Geom(m_lev);
        amrex::IntVect period(0);
        for (int d = 0; d < 2; ++d) {
            const bool across = g.isPeriodic(d)
                                && m_region.length(d) == g.Domain().length(d);
            m_fill_across[d] = across ? 1 : 0;
            if (across) { period[d] = g.Domain().length(d); }
        }
        m_period = amrex::Periodicity(period);
        // Box b of the flood grid refines box b of the columns in x and y,
        // on the same rank, as bilinear_to_flood reads them (ERF's own test
        // of the pairing, as for the precipitation and the wind).
        const amrex::MultiFab& fp = m_flood->host_pressure()->pressure();
        if (!flood_pairs_with_atm(fp, *m_pressure_atm, m_grid)) {
            amrex::Abort("[FLOOD] flume: the flood grid does not pair box for box with the"
                         " columns of level " + std::to_string(m_lev));
        }
        // As ERF's own note on the flood region: a level that exists, not
        // one amr.max_level allows.
        if (m_lev < erf.finestLevel()) {
            amrex::Print() << "FLUME: surge: note: the flood grid is on level " << m_lev
                           << " and the finest level is " << erf.finestLevel() << ": under a finer"
                           << " level ERF hands over the surface pressure of level " << m_lev
                           << " before the finer level averages down onto it, which can differ"
                           << " from it by a few Pa or more (100 Pa is 1 cm of head); leave "
                           << erf.pp_prefix << ".flood.anchor_level unset to put the flood"
                           << " grid on the finest level\n";
        }
    }

    /**
     * At the first ERF step: the factor of the neutral log law of each
     * column, ln(10 / z0) / ln(z1 / z0), with z0 the roughness length and z1
     * the height of the centre of the column's lowest cell above its ground.
     * Aborts, naming flume.surge.roughness_length, when z1 < 10 z0 in a column.
     */
    void start_log_law (const FloodForcing& forcing)
    {
        check_pairs(forcing.z_phys_cc, "the heights of the cell centres");
        const amrex::Real z0 = static_cast<amrex::Real>(m_in.surge_roughness_length);
        // The height of the centre above the ground first, for the check, in
        // Real as the factor is: the log law holds well above z0, and its
        // factor grows without bound as z1 comes down to z0.
        height_above_ground(*m_log_factor, forcing.z_phys_cc, *m_ground);
        const amrex::Real z1_lo = m_log_factor->min(0);
        const amrex::Real z1_hi = m_log_factor->max(0);
        if (!(z1_lo >= amrex::Real(10.0) * z0)) {
            std::ostringstream msg;
            msg << std::setprecision(17) << "flume.surge.roughness_length (" << m_in.surge_roughness_length
                << " m) must be at most a tenth of the height of the centre of ERF's lowest cell"
                   " above the ground in every column, which is as low as "
                << z1_lo << " m: the log law that brings the wind there to 10 m holds well above"
                   " the roughness length";
            amrex::Abort(msg.str());
        }
        log_law_factor(*m_log_factor, z0);
        amrex::Print() << "FLUME: surge: ERF's wind at the centre of its lowest cell, " << z1_lo
                       << " to " << z1_hi << " m above the ground, brought to 10 m by the"
                       << " neutral log law with roughness length " << m_in.surge_roughness_length
                       << " m: times " << m_log_factor->min(0) << " to " << m_log_factor->max(0)
                       << "\n";
        m_log_law = true;
    }

    //! Stop unless `mf` pairs box for box with the k = 0 slabs (same boxes
    //! in x and y, same owners).
    void check_pairs (const amrex::MultiFab& mf, const char* what) const
    {
        const amrex::BoxArray& a = mf.boxArray();
        bool ok = a.size() == m_ground->boxArray().size()
                  && mf.DistributionMap() == m_ground->DistributionMap();
        for (int n = 0; ok && n < a.size(); ++n) {
            const amrex::Box b = amrex::enclosedCells(a[n]);
            const amrex::Box s = m_ground->boxArray()[n];
            ok = b.smallEnd(0) == s.smallEnd(0) && b.bigEnd(0) == s.bigEnd(0)
                 && b.smallEnd(1) == s.smallEnd(1) && b.bigEnd(1) == s.bigEnd(1)
                 && b.smallEnd(2) <= s.smallEnd(2) && b.bigEnd(2) >= s.smallEnd(2);
        }
        if (!ok) {
            amrex::Abort(std::string("[FLOOD] flume: ") + what
                         + " ERF handed over are not on the boxes of the flood grid's level");
        }
    }

    /**
     * Fill wind.wind() with ERF's wind at 10 m on the flood grid: in each
     * column the velocity at the centre of its lowest cell, the mean of the
     * two faces in x and of the two in y, times the factor of the log law,
     * on every flood cell under the column.
     */
    void set_wind (flume::HostWind& wind, const FloodForcing& forcing)
    {
        if (!m_log_law) { start_log_law(forcing); }
        check_pairs(forcing.xvel, "the velocities in x");
        check_pairs(forcing.yvel, "the velocities in y");
        wind_at_ten(*m_wind_atm, forcing.xvel, forcing.yvel, *m_log_factor);
        fill_flood_from_atm_k0(wind.wind(), *m_wind_atm, m_grid, 0, 0);
        fill_flood_from_atm_k0(wind.wind(), *m_wind_atm, m_grid, 1, 1);
        amrex::Gpu::streamSynchronize();
    }

    /**
     * Fill pressure.pressure() with ERF's air pressure at the datum on the
     * flood grid: in each column the pressure at its ground plus
     * rho_a g times the height of its ground (the hydrostatic pressure of
     * air of density flume.surge.air_density between the ground and z = 0),
     * interpolated bilinearly between the column centres to each flood cell.
     */
    void set_pressure (flume::HostPressure& pressure, const FloodForcing& forcing)
    {
        if (forcing.surface_pressure_k0 == nullptr) {
            amrex::Abort("[FLOOD] flume: flume.surge.erf_pressure = 1, but ERF handed over no"
                         " surface pressure");
        }
        check_pairs(*forcing.surface_pressure_k0, "the surface pressures");
        const auto rho_g = static_cast<amrex::Real>(m_in.surge_air_density
                                                    * static_cast<double>(m_in.gravity));
        pressure_at_datum(*m_pressure_atm, *forcing.surface_pressure_k0, *m_ground, rho_g);
        m_pressure_atm->FillBoundary(m_period);
        hold_beyond_region(*m_pressure_atm, m_region, m_fill_across);
        bilinear_to_flood(pressure.pressure(), *m_pressure_atm, m_grid.C, m_grid.atm_lo,
                          m_region.smallEnd(2));
    }

    /**
     * The step of the flood grid's level in ERF's checkpoint chk, from its
     * Header (ERF::WriteCheckpointFile): a title line "Checkpoint file for
     * ERF", the finest level, four lines of component counts, then the step
     * of each level. Read on the I/O rank; a header laid out otherwise
     * stops the run.
     */
    int erf_checkpoint_step (const std::string& chk) const
    {
        const std::string file = chk + "/Header";
        // {the step, or -1; what is wrong: 0 nothing, 1 not opened, 2 title,
        //  3 finest level, 4 steps; the finest level}
        std::array<int, 3> got{-1, 0, -1};
        if (amrex::ParallelDescriptor::IOProcessor()) {
            std::ifstream is(file);
            std::string line;
            int& finest = got[2];
            if (!is) {
                got[1] = 1;
            } else if (!std::getline(is, line) || line != "Checkpoint file for ERF") {
                got[1] = 2;
            } else if (!(std::getline(is, line) && (std::istringstream(line) >> finest)
                         && finest >= m_lev)) {
                got[1] = 3;
            } else {
                for (int n = 0; n < 4 && std::getline(is, line); ++n) {}
                std::istringstream steps(std::getline(is, line) ? line : std::string());
                std::vector<int> v;
                for (int x = 0; steps >> x;) { v.push_back(x); }
                if (!steps.eof() || static_cast<int>(v.size()) <= finest
                    || v[static_cast<std::size_t>(m_lev)] < 0) {
                    got[1] = 4;
                } else {
                    got[0] = v[static_cast<std::size_t>(m_lev)];
                }
            }
        }
        amrex::ParallelDescriptor::Bcast(got.data(), got.size(),
                                         amrex::ParallelDescriptor::IOProcessorNumber());
        if (got[1] != 0) {
            const std::string why[] = {
                "", "cannot be opened",
                "does not start with the line \"Checkpoint file for ERF\"",
                "has no finest level of at least " + std::to_string(m_lev) + " on its second line",
                "has no step of each of its " + std::to_string(got[2] + 1)
                    + " level(s) on its seventh line"};
            amrex::Abort("[FLOOD] flume: ERF's checkpoint header " + file + " "
                         + why[got[1]] + ": FLUME reads the step of the restart from it");
        }
        return got[0];
    }

    //! FLUME's checkpoint inside ERF's, on the flood grid's level.
    std::string checkpoint_dir (const std::string& checkpointname) const
    {
        return checkpointname + "/Level_" + std::to_string(m_lev) + "/FLUME";
    }

    /**
     * How far short of the stop time ERF's last step can end. ERF stops once
     * its coarse level is within 1e-6 of its step of the stop time, so a sum
     * of steps that do not add exactly in binary (0.1 s) can end that much
     * short. ERF hands over its stop time as Real: in single precision it is
     * rounded to float, by at most eps * stop, which is kept below half a
     * step so that the step before the last one does not end the run.
     */
    double stop_tolerance (const FloodForcing& forcing) const
    {
        const double dt = static_cast<double>(forcing.dt);
        const double eps = static_cast<double>(std::numeric_limits<amrex::Real>::epsilon());
        return 1.0e-6 * dt * m_steps_per_coarse_step + std::min(eps * m_stop_time, 0.5 * dt);
    }

    /**
     * FLUME's time must be ERF's at the start of each ERF step: FLUME landed
     * on it at the end of the last one. In single precision ERF hands over
     * its step rounded to float, so the end FLUME landed on can differ from
     * ERF's by the rounding of the last step, which can be much longer than
     * this one (ERF shortens its last step onto the stop time); FLUME then
     * takes ERF's time. A larger difference means a step was missed or
     * repeated, and stops the run.
     */
    void follow_clock (const FloodForcing& forcing)
    {
        const double t = m_flood->time();
        const double dt_last = m_last_dt;
        m_last_dt = static_cast<double>(forcing.dt);
        if (t == forcing.time) { return; }
        const double tol = 1.0e-6 * std::max(dt_last, m_last_dt)
                           + 4.0 * std::numeric_limits<double>::epsilon() * std::abs(forcing.time);
        if (std::abs(t - forcing.time) > tol) {
            std::ostringstream msg;
            msg << std::setprecision(17) << "[FLOOD] flume: ERF's step starts at " << forcing.time
                << " s, but FLUME's time is " << t
                << " s: the flood engine missed or repeated a step of ERF";
            amrex::Abort(msg.str());
        }
        m_flood->set_time(forcing.time);
    }

    int m_lev = 0;
    flume::Inputs m_in;
    std::unique_ptr<flume::Flood> m_flood;
    bool m_started = false;   //!< whether the first advance (or a restart) has happened
    bool m_finished = false;  //!< whether the end of the run has been written
    long long m_steps = 0;    //!< steps of the flood grid's level so far
    int m_restart_step = 0;   //!< that count at the checkpoint ERF restarts from
    long long m_max_steps = -1;  //!< the last of them, from ERF's max_step, or -1
    double m_stop_time = -1.0;   //!< ERF's stop time, elapsed, s, or -1
    int m_steps_per_coarse_step = 1;  //!< steps of the flood grid's level in one of level 0
    double m_last_dt = 0.0;      //!< ERF's step before this one, s
    //! The flood grid ERF built (flume.rain.type = microphysics reads through it)
    FloodGrid m_grid;
    //! This ERF step's precipitation on the flood grid, kg/m2: liquid, frozen
    std::unique_ptr<amrex::MultiFab> m_precip;
    //! On the k = 0 slabs of the flood grid's level: the height of the
    //! ground, m (with flume.surge.erf_wind = 1 or erf_pressure = 1); with
    //! erf_wind = 1, the factor of the log law and the wind at 10 m of this
    //! ERF step, m/s, in x and in y
    std::unique_ptr<amrex::MultiFab> m_ground;
    std::unique_ptr<amrex::MultiFab> m_log_factor;
    std::unique_ptr<amrex::MultiFab> m_wind_atm;
    bool m_log_law = false;  //!< whether m_log_factor holds the factor
    //! With flume.surge.erf_pressure = 1: the pressure of each column at the
    //! datum, Pa, with one ghost column in x and y; the columns of the flood
    //! region; whether the ghost columns beyond it in x and in y are filled
    //! across a periodic side; that periodicity
    std::unique_ptr<amrex::MultiFab> m_pressure_atm;
    amrex::Box m_region;
    amrex::GpuArray<int, 2> m_fill_across{{0, 0}};
    amrex::Periodicity m_period;
    //! The fields plot_var hands out, one per name, valid until the next advance
    mutable std::map<std::string, std::unique_ptr<amrex::MultiFab>> m_plot;
};

} // namespace

ERF_REGISTER_FLOOD_ENGINE(FLUMEFloodEngine, "flume")
