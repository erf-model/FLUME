#include "FLUME_Flood.H"
#include "FLUME_Advance.H"
#include "FLUME_Boundary.H"
#include "FLUME_Buildings.H"
#include "FLUME_Friction.H"
#include "FLUME_Init.H"
#include "FLUME_Raster.H"
#include "FLUME_State.H"
#include "FLUME_Surge.H"
#include "FLUME_TimeStep.H"

#include <AMReX.H>
#include <AMReX_Box.H>
#include <AMReX_CoordSys.H>
#include <AMReX_IntVect.H>
#include <AMReX_Print.H>
#include <AMReX_RealBox.H>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <optional>
#include <sstream>
#include <string>

namespace flume {

namespace {

//! The grid of the run. One cell in z: the flood grid is two-dimensional.
amrex::Geometry
make_geometry (const Inputs& in)
{
    const amrex::Box domain(amrex::IntVect(0, 0, 0),
                            amrex::IntVect(in.n_cell[0] - 1, in.n_cell[1] - 1, 0));
    const amrex::RealBox real_box({in.prob_lo[0], in.prob_lo[1], amrex::Real(0.0)},
                                  {in.prob_hi[0], in.prob_hi[1], amrex::Real(1.0)});
    const amrex::Array<int, 3> is_periodic{{in.periodic[0], in.periodic[1], 0}};
    return amrex::Geometry(domain, real_box, amrex::CoordSys::cartesian, is_periodic);
}

//! Abort if flume.<list>.names is used with an air pressure that varies:
//! the `things` read the bed itself, not the bed with the pressure head.
void
forbid_varying_pressure (const Surge* surge, const char* list, const char* things)
{
    if (surge != nullptr && (surge->has_pressure() || surge->pressure_field() != nullptr
                             || surge->host_pressure() != nullptr)) {
        amrex::Abort(std::string("flume.") + list + ".names cannot be used with an air pressure"
                     " that varies (flume.surge.pressure_gradient, the table of"
                     " flume.surge.file, flume.surge.erf_pressure = 1 or"
                     " flume.surge.pressure_grids): the " + things
                     + " do not take the pressure head");
    }
}

} // namespace

Flood::Flood (const Inputs& in) : m_in(in), m_boundary(in, make_geometry(in))
{
    m_geom = make_geometry(in);
    m_ba.define(m_geom.Domain());
    m_ba.maxSize(amrex::IntVect(in.max_grid_size, in.max_grid_size, 1));
    m_dm.define(m_ba);
    build();
    if (!in.restart.empty()) { restart(in.restart); }
}

Flood::Flood (const Inputs& in, const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
              const amrex::MultiFab* host_bed)
    : m_in(in), m_boundary(in, make_geometry(in))
{
    m_geom = make_geometry(in);
    const amrex::Box& domain = m_geom.Domain();
    // The host's boxes: one cell thick, inside the domain and covering it
    // without overlap, as the boxes of a stand-alone run do.
    if (!ba.ixType().cellCentered() || ba.minimalBox() != domain || ba.numPts() != domain.numPts()
        || !ba.isDisjoint() || dm.size() != static_cast<int>(ba.size())) {
        amrex::Abort("FLUME: the boxes the host model gives do not cover the flood grid "
                     "once, one cell thick, or do not each have an owner");
    }
    m_ba = ba;
    m_dm = dm;
    build(host_bed);
}

void
Flood::build (const amrex::MultiFab* host_bed)
{
    const Inputs& in = m_in;
    // Ghost cells in x and y, none in z: a face reads the cell on each side
    // of it, and at second order also the neighbours of those two cells.
    const amrex::IntVect n_ghost(in.order, in.order, 0);
    m_bed.define(m_ba, m_dm, 1, n_ghost);
    m_state.define(m_ba, m_dm, State::ncomp, n_ghost);
    if (in.order == 2) {
        m_state_old.define(m_ba, m_dm, State::ncomp, 0);
    }
    m_outflow_factor.define(m_ba, m_dm, 1, amrex::IntVect(1, 1, 0));
    m_bed_source.define(m_ba, m_dm, 2, 0);
    for (int d = 0; d < 2; ++d) {
        m_flux[d].define(amrex::convert(m_ba, amrex::IntVect::TheDimensionVector(d)), m_dm,
                         State::ncomp, 0);
    }

    // The bed is checked before the state is built from it: a depth from a
    // bed that is not finite gives inf * 0 in the discharge.
    if (in.bed_erf_terrain) {
        if (host_bed == nullptr || host_bed->boxArray() != m_ba
            || host_bed->DistributionMap() != m_dm) {
            amrex::Abort("FLUME: flume.bed.erf_terrain = 1, but the host model gives no bed on"
                         " the boxes of the flood grid");
        }
        amrex::MultiFab::Copy(m_bed, *host_bed, 0, 0, 1, 0);
        amrex::Print() << "FLUME: bed from ERF's terrain (flume.bed.erf_terrain = 1)\n";
    } else if (!in.bed_file.empty()) {
        const Raster dem = read_raster("bed.file", in.bed_file, m_geom);
        sample_bilinear(m_bed, 0, dem, m_geom);
        amrex::Print() << "FLUME: bed from " << in.bed_file << " (" << dem.nx << " x " << dem.ny
                       << " raster cells read)\n";
    } else {
        fill_plane_bed(m_bed, m_geom, in.bed_elevation, in.bed_slope);
        if (in.bed_bowl_depth != amrex::Real(0.0)) {
            add_bed_bowl(m_bed, m_geom, in.bed_bowl_depth, in.bed_bowl_radius);
        }
        if (in.bed_noise > amrex::Real(0.0)) { add_bed_noise(m_bed, m_geom, in.bed_noise); }
    }
    if (!in.buildings_file.empty()) {
        const Raster b = read_raster("buildings.file", in.buildings_file, m_geom);
        m_buildings.define(m_ba, m_dm, 1, 0);
        amrex::MultiFab& height = m_buildings;
        sample_nearest(height, 0, b, m_geom);
        const amrex::Long below = count_below_zero(height);
        if (below > 0) {
            amrex::Abort("flume.buildings.file (" + in.buildings_file + "): "
                         + std::to_string(below) + " cell(s) of the domain take a building height"
                         " below 0");
        }
        const amrex::Long n_building = in.buildings_height.has_value()
            ? add_building_footprints(m_bed, height, *in.buildings_height)
            : add_building_heights(m_bed, height);
        amrex::Print() << "FLUME: buildings from " << in.buildings_file << ": " << n_building
                       << " cell(s) raised\n";
    }
    const amrex::Long bad_bed = count_not_finite(m_bed);
    if (bad_bed > 0) {
        std::string msg = "The bed elevation is not finite in ";
        msg += std::to_string(bad_bed);
        msg += " cell(s): check flume.bed.elevation, flume.bed.slope, flume.bed.bowl_depth,"
               " flume.bed.bowl_radius and flume.bed.noise against the size of the domain"
               " (or the values of flume.bed.file, ERF's terrain with"
               " flume.bed.erf_terrain = 1, and flume.buildings.file)";
        amrex::Abort(msg);
    }
    // The bed does not change: its ghost cells are filled once.
    const amrex::Real zero = amrex::Real(0.0);
    m_continued_slope =
        (in.bed_continue_slope == 1) ? in.bed_slope : amrex::Array<amrex::Real, 2>{{zero, zero}};
    m_boundary.fill_bed(m_bed, m_continued_slope);

    if (in.init_dam_position.has_value()) {
        fill_state_dam(m_state, m_bed, m_geom, in.init_dam_direction, *in.init_dam_position,
                       *in.init_surface_elevation, in.init_dam_surface_elevation,
                       in.init_velocity, in.init_dam_velocity);
    } else if (in.init_wave_amplitude != amrex::Real(0.0)) {
        fill_state_wave(m_state, m_bed, m_geom, in.init_wave_direction,
                        *in.init_surface_elevation, in.init_wave_amplitude, in.init_velocity,
                        in.gravity);
    } else if (in.init_surface_elevation.has_value()) {
        const bool level = in.init_surface_slope[0] == amrex::Real(0.0)
                           && in.init_surface_slope[1] == amrex::Real(0.0)
                           && in.init_surface_curvature == amrex::Real(0.0);
        if (level) {
            fill_state_from_surface(m_state, m_bed, *in.init_surface_elevation, in.init_velocity);
        } else {
            fill_state_from_curved_surface(m_state, m_bed, m_geom, *in.init_surface_elevation,
                                           in.init_surface_slope, in.init_surface_curvature,
                                           in.init_velocity);
        }
    } else {
        m_state.setVal(amrex::Real(0.0)); // dry
    }
    const amrex::Long bad_state = count_not_finite(m_state);
    if (bad_state > 0) {
        std::string msg = "The initial depth or discharge is not finite in ";
        msg += std::to_string(bad_state);
        msg += " cell(s): check flume.init.surface_elevation, flume.init.surface_slope"
               ", flume.init.surface_curvature, flume.init.wave_amplitude"
               ", flume.init.dam_surface_elevation"
               ", flume.init.velocity and flume.init.dam_velocity against the bed"
               " (flume.bed.elevation, flume.bed.slope, flume.bed.bowl_depth,"
               " flume.bed.bowl_radius, flume.bed.noise)";
        amrex::Abort(msg);
    }

    amrex::Print() << "FLUME: " << in.n_cell[0] << " x " << in.n_cell[1] << " cells in "
                   << m_ba.size() << " box(es)\n";

    m_forcing = make_forcing(in, m_geom, m_ba, m_dm);
    if (in.surge) {
        m_surge = std::make_unique<Surge>(in, m_geom, m_ba, m_dm);
        const SurgeField* pf = m_surge->pressure_field();
        const bool host = m_surge->host_pressure() != nullptr;
        if (m_surge->has_pressure() || pf != nullptr || host) {
            m_bed_pressure.define(m_ba, m_dm, 1, m_bed.nGrowVect());
        }
        if (host && sizeof(amrex::Real) < sizeof(double)) {
            // The host's pressure is not known before the run, so the rise
            // of its head cannot be checked against the rounding of the bed.
            amrex::Print() << "FLUME: surge: note: in single precision a rise of the pressure"
                              " head from cell to cell below "
                           << 100.0 * static_cast<double>(std::numeric_limits<amrex::Real>::epsilon())
                                  * static_cast<double>(m_bed.norminf(0, 0))
                           << " m (100 times the rounding of the bed elevation) is not held\n";
        }
        if (m_surge->has_pressure() || pf != nullptr) {
            // The head is added to the bed elevation, so the rise of the head
            // from cell to cell must be well above the rounding of the bed:
            // a high datum in single precision does not hold a small rise.
            const double z_max = static_cast<double>(m_bed.norminf(0, 0));
            const double eps = static_cast<double>(std::numeric_limits<amrex::Real>::epsilon());
            const auto s_max = m_surge->max_pressure_slope();
            for (int d = 0; d < 2; ++d) {
                const double rise = (pf != nullptr)
                    ? pf->max_head_rise()[d]
                    : s_max[d] * static_cast<double>(m_geom.CellSize(d));
                if (rise > 0.0 && rise < 100.0 * eps * z_max) {
                    std::ostringstream msg;
                    msg << std::setprecision(10)
                        << ((pf != nullptr) ? "flume.surge.pressure_grids:"
                                            : "flume.surge.pressure_gradient (or the table of"
                                              " flume.surge.file):")
                        << " the pressure head rises by at most " << rise << " m per cell in "
                        << (d == 0 ? "x" : "y") << "; it must rise by " << 100.0 * eps * z_max
                        << " m or more, 100 times the rounding of the bed elevation, which is"
                           " up to " << z_max << " m in size: lower the datum of the bed and of"
                           " the levels"
                        << (sizeof(amrex::Real) < sizeof(double) ? ", or use a double-precision build" : "");
                    amrex::Abort(msg.str());
                }
            }
        }
    }
    if (!in.weirs.empty()) {
        // A weir reads the bed itself, not the bed with the pressure head.
        forbid_varying_pressure(m_surge.get(), "weirs", "weirs");
        m_weirs = std::make_unique<Weirs>(in, m_geom, m_bed,
                                          m_buildings.ok() ? &m_buildings : nullptr);
    }
    if (!in.bridges.empty()) {
        // A bridge reads the bed itself, not the bed with the pressure head.
        forbid_varying_pressure(m_surge.get(), "bridges", "bridges");
        m_bridges = std::make_unique<Bridges>(in, m_geom, m_bed,
                                              m_buildings.ok() ? &m_buildings : nullptr,
                                              m_weirs.get());
    }
    if (!in.channels.empty()) {
        // A channel reads the bed itself, not the bed with the pressure head.
        forbid_varying_pressure(m_surge.get(), "channels", "channels");
        m_channels = std::make_unique<Channels>(in, m_geom, m_ba, m_dm, m_bed, m_state,
                                                m_buildings.ok() ? &m_buildings : nullptr,
                                                m_weirs.get(), m_bridges.get());
    }
    if (!in.burn_severity_file.empty()) {
        m_burn = std::make_unique<Burn>(in, m_geom, m_ba, m_dm);
    }
    m_sources = make_sources(in, m_geom, m_ba, m_dm, m_forcing.get(),
                             m_buildings.ok() ? &m_buildings : nullptr, m_bed, m_surge.get(),
                             m_weirs.get(), m_bridges.get(), m_channels.get(), m_burn.get());
    m_inflow = std::make_unique<Inflow>(in, m_geom);
    m_stage = std::make_unique<Stage>(in, m_geom);
    {
        // A normal_depth segment takes the Manning coefficient of its cells.
        // The Voellmy law has none.
        const amrex::MultiFab* manning = nullptr;
        Friction* friction = nullptr;
        for (const auto& s : m_sources) {
            if (auto* f = dynamic_cast<Friction*>(s.get())) {
                friction = f;
                if (f->has_manning()) { manning = &f->manning(); }
            }
        }
        m_rating = std::make_unique<RatingCurve>(in, m_geom, m_bed, manning);
        // The sediment acts last, after friction, on the state at the end of
        // the step (FLUME_Sediment.H).
        if (in.sediment) {
            auto sed = std::make_unique<Sediment>(in, m_geom, m_ba, m_dm, m_bed, m_state, manning,
                                                  m_burn.get());
            m_sediment = sed.get();
            m_sources.push_back(std::move(sed));
            amrex::Print() << "FLUME: sources: sediment acts after the others\n";
        }
        // The quadratic law takes the concentration of the sediment.
        m_friction = friction;
        if (friction != nullptr && friction->needs_sediment()) {
            AMREX_ALWAYS_ASSERT(m_sediment != nullptr);
            friction->use_sediment(m_sediment->sediment_volume(), in.sediment_relative_density);
        }
    }
    if (in.skip_dry_cells != 0) {
        // The boxes whose face fluxes a boundary segment, a weir or a bridge
        // writes are never left out.
        std::vector<amrex::Box> forced = m_inflow->face_cells();
        for (const amrex::Box& c : m_rating->face_cells()) { forced.push_back(c); }
        if (m_weirs) {
            for (int w = 0; w < m_weirs->size(); ++w) {
                forced.push_back(m_weirs->line(w).low);
                forced.push_back(m_weirs->line(w).high);
            }
        }
        if (m_bridges) {
            for (int b = 0; b < m_bridges->size(); ++b) {
                forced.push_back(m_bridges->line(b).low);
                forced.push_back(m_bridges->line(b).high);
            }
        }
        m_dry_boxes = std::make_unique<DryBoxes>(m_ba, m_dm, forced);
    }
    m_balance = std::make_unique<WaterBalance>(in, m_geom);
    if (in.flood_maps == 1) { m_maps = std::make_unique<FloodMaps>(in, m_ba, m_dm); }
    m_gauges = std::make_unique<Gauges>(in, m_geom, m_channels.get());
    {
        auto assets = std::make_unique<AssetLevels>(in, *m_gauges, m_bed);
        if (!assets->empty()) { m_assets = std::move(assets); }
    }
    if (!in.rain_replay_file.empty()) {
        m_replay = std::make_unique<RainReplay>(in.rain_replay_file, m_geom, m_ba, m_dm);
    }
    if (!in.surge_wind_replay_file.empty()) {
        m_wind_replay = std::make_unique<WindReplay>(in.surge_wind_replay_file, m_geom, m_ba,
                                                     m_dm);
    }
    if (!in.surge_pressure_replay_file.empty()) {
        m_pressure_replay = std::make_unique<PressureReplay>(in.surge_pressure_replay_file, m_geom,
                                                             m_ba, m_dm);
    }
}

amrex::Real
Flood::check_state () const
{
    const WaveRate w = max_wave_rate(m_state, m_geom, m_in.gravity, m_in.dry_depth);
    if (w.bad_cells > 0) {
        std::string msg = "The depth is negative or not finite, or the wave speed is not finite, in ";
        msg += std::to_string(w.bad_cells);
        msg += " cell(s) at step ";
        msg += std::to_string(m_step);
        msg += ": at step 0 the initial depth or velocity (flume.init.surface_elevation,"
               " flume.init.dam_surface_elevation, flume.init.velocity, flume.init.dam_velocity)"
               " or flume.gravity is too large (with a tilted or curved surface also"
               " flume.init.surface_slope, flume.init.surface_curvature, and with a wave"
               " flume.init.wave_amplitude); later, the outflow"
               " limit should have kept the depth at zero or above: lower flume.cfl and"
               " report the deck";
        amrex::Abort(msg);
    }
    return w.rate;
}

void
Flood::advance_stage (amrex::Real dt, double dt_weight, double time_end, double time_bc)
{
    // The water above the bank fills a channel that is not full, before the
    // ghost cells are filled; then the channel fluxes of the stage.
    if (m_channels) { m_channels->start_stage(m_state, m_time, time_end); }
    // The update leaves the ghost cells of the state out of date.
    m_boundary.fill_state(m_state);
    if (!m_stage->empty()) { m_stage->fill(m_state, m_bed, time_bc); }
    if (!m_rating->empty()) { m_rating->fill(m_state, m_bed); }
    // Under a pressure gradient the fluxes and the bed-slope term take the
    // bed plus the pressure head of the mean gradient of the step, the same
    // in each stage. The stage and rating segments above keep the bed itself.
    const amrex::MultiFab* bed_stage = &m_bed;
    if (m_bed_pressure.ok() && m_surge->host_pressure() != nullptr) {
        // The head of the host step, built once per host step; a periodic
        // side copies it from the other side, as for the grids.
        if (m_surge->host_pressure()->fill_head(m_bed_pressure, m_bed)) {
            m_boundary.fill_bed(m_bed_pressure, m_continued_slope);
        }
        bed_stage = &m_bed_pressure;
    } else if (m_bed_pressure.ok() && m_surge->pressure_field() != nullptr) {
        // The mean head of the grids over the step; a periodic side copies
        // it from the other side, with the continued slope of the bed only.
        if (m_surge->pressure_field()->fill_head(m_bed_pressure, m_bed, m_time, time_end)) {
            m_boundary.fill_bed(m_bed_pressure, m_continued_slope);
        }
        bed_stage = &m_bed_pressure;
    } else if (m_bed_pressure.ok()) {
        const auto slope = m_surge->pressure_slope(m_time, time_end);
        // A constant gradient gives the same bed in every stage.
        if (!m_bed_pressure_set || slope != m_bed_pressure_slope) {
            add_pressure_head(m_bed_pressure, m_bed, m_geom, slope);
            m_boundary.fill_bed(m_bed_pressure, {{m_continued_slope[0] + slope[0],
                                                  m_continued_slope[1] + slope[1]}});
            m_bed_pressure_slope = slope;
            m_bed_pressure_set = true;
        }
        bed_stage = &m_bed_pressure;
    }
    const amrex::MultiFab& bed = *bed_stage;
    // Over a bed that the ghost cells continue, the ghost states keep the
    // surface the sides gave them (Boundary.H).
    m_boundary.keep_surface(m_state, bed, m_in.gravity, m_in.dry_depth);
    const bool skip = m_in.skip_dry_cells != 0;
    const bool wet_bed_slope = m_in.wet_bed_slope != 0;
    // The boxes left out of this stage: from the state with its ghost cells
    // filled, as the fluxes read it.
    const int* boxes = nullptr;
    if (m_dry_boxes) {
        m_dry_boxes->mark(m_state, m_in.dry_depth);
        boxes = m_dry_boxes->states();
    }
    if (m_in.order == 2) {
        compute_fluxes_second_order(m_flux, m_state, bed, m_in.gravity, m_in.dry_depth,
                                    wet_bed_slope, skip, boxes);
    } else {
        compute_fluxes(m_flux, m_state, bed, m_in.gravity, m_in.dry_depth, skip, boxes);
    }
    // A law with a yield holds still water at a face the pressure cannot
    // push past it, before the laws of segments, weirs and bridges.
    if (m_friction != nullptr && m_friction->locks_faces()) {
        if (m_friction->needs_sediment()) { m_sediment->fill_ghost_cells(); }
        m_friction->lock_faces(m_flux, m_state, bed, m_geom, m_in.order, wet_bed_slope, boxes);
    }
    if (!m_rating->empty()) { m_rating->close_inflow(m_flux); }
    // Before the outflow limit, which leaves water that enters as it is.
    if (!m_inflow->empty()) {
        m_inflow->set_fluxes(m_flux, m_state, bed, m_time, time_end, static_cast<double>(dt));
    }
    // The law of a weir takes the place of the flux of its faces, before the
    // outflow limit, which acts on it as on the others. A crest table is read
    // at the time of the stage, as the stage segments are.
    if (m_weirs) {
        m_weirs->set_fluxes(m_flux, m_state, bed, m_in.gravity, m_in.dry_depth, dt, time_bc,
                            m_in.order, wet_bed_slope);
    }
    // A bridge blends its law into the flux of the scheme, at the same place.
    if (m_bridges) {
        m_bridges->set_fluxes(m_flux, m_state, bed, m_in.gravity, m_in.dry_depth, dt, m_in.order,
                              wet_bed_slope);
    }
    // The floodplain water crosses a face between two channel cells over
    // the cell size less the channel width.
    if (m_channels) { m_channels->scale_fluxes(m_flux); }
    limit_outflow(m_flux, m_outflow_factor, m_state, m_geom, dt, skip, boxes);
    m_balance->add_outflow(m_flux, dt_weight);
    if (m_weirs) { m_weirs->add_volume(m_flux, dt_weight); }
    if (m_bridges) { m_bridges->add_volume(m_flux, dt_weight); }
    if (m_channels) { m_channels->limit(m_flux, dt, dt_weight); }
    if (m_in.order == 2) {
        compute_bed_source_second_order(m_bed_source, m_state, bed, m_in.gravity,
                                        m_in.dry_depth, wet_bed_slope, skip, boxes);
    } else {
        compute_bed_source(m_bed_source, m_state, bed, m_in.gravity, m_in.dry_depth,
                           m_in.subcell_reconstruction != 0, skip, boxes);
    }
    if (m_weirs) {
        m_weirs->fix_bed_source(m_bed_source, m_state, bed, m_in.gravity, m_in.dry_depth,
                                m_in.order, wet_bed_slope);
    }
    if (m_bridges) {
        m_bridges->fix_bed_source(m_bed_source, m_state, bed, m_in.gravity, m_in.dry_depth,
                                  m_in.order, wet_bed_slope);
    }
    // The sediment moves with the limited mass fluxes, from the state before
    // its update.
    if (m_sediment) { m_sediment->advect(m_flux, m_state, dt, dt_weight); }
    update_state(m_state, m_flux, m_bed_source, m_geom, m_in.dry_depth, dt, skip, boxes);
    if (m_channels) { m_channels->finish_stage(m_state, dt); }
}

double
Flood::compute_dt (bool& lands, bool& dry, const std::optional<double>& target) const
{
    lands = false;
    dry = false;
    amrex::Real rate = check_state();
    // The longest the step can be without rain: to the target time, no
    // longer than flume.max_dt, and no longer than the CFL step.
    double dt_max = std::numeric_limits<double>::infinity();
    if (target.has_value()) { dt_max = *target - m_time; }
    if (m_in.max_dt.has_value()) { dt_max = std::min(dt_max, *m_in.max_dt); }
    // The face states of the discharge segments, with the largest discharge
    // up to then, take part as cells do: a face state is deeper and faster
    // with more discharge, so the bound holds over any shorter step. A
    // discharge to come makes the domain wet.
    if (!m_inflow->empty()) {
        if (rate > amrex::Real(0.0)) {
            dt_max = std::min(dt_max, static_cast<double>(m_in.cfl / rate));
        }
        rate = std::max(rate, m_inflow->max_rate(m_state, m_time, m_time + dt_max));
    }
    // The states outside the stage segments take part in the same way, with
    // the lowest and the highest level up to then. A level above the bed of
    // a boundary cell makes the domain wet.
    if (!m_stage->empty()) {
        if (rate > amrex::Real(0.0)) {
            dt_max = std::min(dt_max, static_cast<double>(m_in.cfl / rate));
        }
        // A step that lands on a target time may be longer than dt_max by
        // the landing tolerance, and the second stage takes the level at
        // its end: the span is widened to hold that time.
        rate = std::max(rate, m_stage->max_rate(m_state, m_bed, m_time,
                                                m_time + dt_max * (1.0 + 2.0e-6)));
    }
    // The states outside the normal_depth and rating_curve segments depend
    // on the state alone. They hold no water beside a dry cell, so they do
    // not make a dry domain wet.
    if (!m_rating->empty()) { rate = std::max(rate, m_rating->max_rate(m_state, m_bed)); }
    // The channel cells, and the water entering a channel up to then, take
    // part as the discharge segments do: water to come makes the domain wet.
    if (m_channels) {
        if (rate > amrex::Real(0.0)) {
            dt_max = std::min(dt_max, static_cast<double>(m_in.cfl / rate));
        }
        rate = std::max(rate, m_channels->max_rate(m_state, m_time, m_time + dt_max));
    }
    dry = !(rate > amrex::Real(0.0));
    if (!dry) { dt_max = std::min(dt_max, static_cast<double>(m_in.cfl / rate)); }
    // The largest rain rate over that span bounds the rain of the step, which
    // is no longer; the inflows inside the domain, the pumps with an outlet
    // and the drainage network add their fastest change of a depth
    // (Source::max_depth_rate; 0 for the other sources, so a run without
    // them is unchanged). A pump moves water that is there: on
    // a dry domain its rate is left out.
    double r_max = (m_forcing != nullptr)
        ? m_forcing->max_rain_rate(m_time, m_time + dt_max) : 0.0;
    for (const auto& s : m_sources) {
        if (dry && s->depth_rate_needs_water()) { continue; }
        r_max += s->max_depth_rate(m_time, m_time + dt_max);
    }
    // Water a source moves from the surface of some cells to others needs
    // water: there is some on a wet domain, or where any of the above adds it.
    if (!dry || r_max > 0.0) {
        for (const auto& s : m_sources) { r_max += s->max_moved_rate(m_time, m_time + dt_max); }
    }
    double dt = dt_max;
    if (r_max > 0.0) {
        dt = std::min(dt_max, rain_limited_step(static_cast<double>(rate), r_max,
                                                static_cast<double>(m_in.gravity),
                                                static_cast<double>(m_in.dry_depth),
                                                static_cast<double>(m_geom.InvCellSize(0)),
                                                static_cast<double>(m_geom.InvCellSize(1)),
                                                static_cast<double>(m_in.cfl)));
    } else if (dry) {
        if (!target.has_value() && !m_in.max_dt.has_value()) {
            amrex::Abort("No cell has a wave speed above zero (no depth is above flume.dry_depth),"
                         " and no rain falls and no water enters through a discharge segment,"
                         " a stage segment, an inflow (flume.inflows.names) or a sub-grid"
                         " channel (flume.channels.names) from this time on, so nothing"
                         " sets the time step: set flume.stop_time or flume.max_dt");
        }
        // To the target time, or a step of flume.max_dt.
        if (!m_in.max_dt.has_value()) {
            lands = true;
            return *target - m_time;
        }
    }
    if (!(std::isfinite(dt) && m_time + dt > m_time)) {
        std::ostringstream msg;
        msg << std::setprecision(17) << "The time step, " << dt
            << " s, is zero, not finite or too small to advance the time, " << m_time
            << " s, at step " << m_step
            << ": check flume.cfl, flume.max_dt, the cell size, flume.gravity and the initial"
               " state";
        amrex::Abort(msg.str());
    }
    if (target.has_value()) {
        // Land on the target time when the step reaches it, or falls short
        // by round-off of the summed steps or by under 1e-6 of the step (as
        // ERF ends its run: a host's step rounded to float, or flume.max_dt a
        // hair below it): otherwise a last step of that size would follow.
        const double stop = *target;
        const double tol = std::max(4.0 * std::numeric_limits<double>::epsilon() * stop,
                                    1.0e-6 * dt);
        if (m_time + dt >= stop - tol) {
            dt = stop - m_time;
            lands = true;
        }
    }
    return dt;
}

void
Flood::write_logs ()
{
    m_balance->log(m_state, m_sources, m_step, m_time);
    m_gauges->log(m_state, m_bed, m_step, m_time);
    if (m_assets) { m_assets->write(m_step, m_time); }
    if (m_sediment) { m_sediment->log(m_step, m_time); }
}

void
Flood::start_maps ()
{
    if (m_maps) { m_maps->start(m_state, m_time); }
    if (m_assets) { m_assets->start(m_state, m_time); }
}

void
Flood::start_logs ()
{
    m_balance->start(m_state, m_sources, m_time);
    if (m_sediment) { m_sediment->start(m_time); }
    if (m_replay) { m_replay->start(m_time); }
    if (m_wind_replay) { m_wind_replay->start(m_time); }
    if (m_pressure_replay) { m_pressure_replay->start(m_time); }
    if (m_in.log_int > 0) {
        m_gauges->start();
        m_gauges->log(m_state, m_bed, m_step, m_time);
        // Gauges need flume.log_int > 0, so a gauge with a level is here;
        // start_maps() has started its record.
        if (m_assets) { m_assets->write(m_step, m_time); }
    }
}

void
Flood::set_host_rain_step (double t0, double t1, const std::string& host)
{
    HostRain* rain = host_rain();
    if (rain == nullptr) {
        amrex::Abort("flume.rain.type: the host handed over rain, but the type is not microphysics");
    }
    rain->set_step(t0, t1, host);
    if (m_replay) { m_replay->record(rain->depth(), t0, t1); }
}

void
Flood::set_host_wind_step (double t0, double t1, const std::string& host)
{
    HostWind* wind = host_wind();
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(wind != nullptr,
                                     "set_host_wind_step: flume.surge.erf_wind is not 1");
    wind->set_step(t0, t1, host);
    if (m_wind_replay) { m_wind_replay->record(wind->wind(), t0, t1); }
}

void
Flood::set_host_pressure_step (double t0, double t1, const std::string& host)
{
    HostPressure* pressure = host_pressure();
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(pressure != nullptr,
                                     "set_host_pressure_step: flume.surge.erf_pressure is not 1");
    pressure->set_step(t0, t1, host);
    if (m_pressure_replay) { m_pressure_replay->record(pressure->pressure(), t0, t1); }
}

void
Flood::set_time (double t)
{
    if (!std::isfinite(t) || t < 0.0) {
        std::ostringstream msg;
        msg << std::setprecision(17) << "FLUME: the host model's time, " << t
            << " s, is not finite or below 0";
        amrex::Abort(msg.str());
    }
    m_time = t;
}

void
Flood::step_to (const std::optional<double>& target)
{
    // A source may set a time the step lands on (the end of the step of the
    // drainage network): the earlier of it and the target.
    std::optional<double> land = target;
    for (auto& s : m_sources) {
        const std::optional<double> t = s->start_step(m_time, m_state, m_bed);
        if (t.has_value() && (!land.has_value() || *t < *land)) { land = t; }
    }
    bool lands = false;
    bool dry = false;
    const double dt = compute_dt(lands, dry, land);

    // The fluxes leave a dry domain as it is: only the sources act on it.
    // Otherwise the state advances with the step in its own precision;
    // in single precision that differs from dt by rounding.
    const auto dt_real = static_cast<amrex::Real>(dt);
    const double time_end = lands ? *land : m_time + dt;
    const SourceContext ctx{m_bed, m_geom, m_time, time_end};
    const bool stages = !dry && m_in.order == 2 && m_in.sources_in_stages == 1;
    if (!dry) {
        if (m_in.order == 2) {
            // Two stages from the state, then the mean with it.
            // The step in the precision of the state, as the update
            // uses it, for the outflow of the balance.
            const double half = 0.5 * static_cast<double>(dt_real);
            amrex::MultiFab::Copy(m_state_old, m_state, 0, 0, State::ncomp, 0);
            if (m_channels) { m_channels->save_old(); }
            if (m_sediment) { m_sediment->save_old(); }
            advance_stage(dt_real, half, time_end, m_time);
            // With flume.sources_in_stages = 1, on the first stage, in the
            // order of the sources: what the rain and the wind stress add
            // over the whole step, also added (and not counted again) to the
            // state the mean is taken with; then friction, implicit, with the
            // whole step. A state that the
            // explicit terms, the rain and friction hold in balance is then
            // kept by both stages for any step, and on the mean the implicit
            // half step of friction below still takes most of a stiff film's
            // excess discharge (Docs/sphinx_doc/theory/SourceTerms.rst).
            for (auto& s : m_sources) {
                if (!stages) { break; }
                if (s->stage_role() == StageRole::first_stage) {
                    // Defined on first use: only a run with rain or wind
                    // stress in the stages needs it.
                    if (!m_state_before.ok()) {
                        m_state_before.define(m_ba, m_dm, State::ncomp, 0);
                    }
                    amrex::MultiFab::Copy(m_state_before, m_state, 0, 0, State::ncomp, 0);
                    s->apply(m_state, ctx, dt_real);
                    add_change(m_state_old, m_state, m_state_before);
                } else if (s->stage_role() == StageRole::implicit_in_stages) {
                    s->apply(m_state, ctx, dt_real);
                }
            }
            // The second stage does not start from a state that a step
            // would stop on. It is at the end of the step: the stage
            // segments take their level there.
            check_state();
            advance_stage(dt_real, half, time_end, time_end);
            average_with(m_state, m_state_old, m_in.dry_depth);
            if (m_channels) { m_channels->average(m_state); }
            if (m_sediment) { m_sediment->average(); }
            for (auto& s : m_sources) {
                if (stages && s->stage_role() == StageRole::implicit_in_stages) {
                    s->apply(m_state, ctx, amrex::Real(0.5) * dt_real);
                }
            }
        } else {
            advance_stage(dt_real, static_cast<double>(dt_real), time_end, m_time);
        }
    } else {
        // Every cell is dry: zero its discharges, as a step with fluxes
        // does in dry cells, so that a cell the rain makes wet starts
        // still (the initial state may hold a discharge in a dry cell).
        m_state.setVal(amrex::Real(0.0), State::hu, 2, 0);
        if (!m_was_dry) {
            amrex::Print() << "No depth is above flume.dry_depth (" << m_in.dry_depth
                           << " m): the fluxes are not computed until one is\n";
        }
    }
    m_was_dry = dry;
    // The other sources act once, after the explicit terms of the whole
    // step, in order, from the start to the end of the step (at first
    // order or with flume.sources_in_stages = 0, those of the stages too:
    // friction implicit in the discharge, with the depth at the end of the
    // step, FLUME_Friction.H). They act on a dry domain
    // too: rain falls on it, and friction leaves a dry cell as it is.
    for (auto& s : m_sources) {
        if (!stages || s->stage_role() == StageRole::after_stages) {
            s->apply(m_state, ctx, dt_real);
        }
    }
    // The water the sources left above the bank of a channel that is not
    // full fills it.
    if (m_channels) { m_channels->exchange(m_state); }
    // Erosion and deposition moved the bed: its ghost cells again.
    if (m_sediment && m_sediment->changes_bed()) {
        m_boundary.fill_bed(m_bed, m_continued_slope);
    }

    m_time = time_end;
    ++m_step;
    amrex::Print() << "Step " << m_step << ": time " << m_time << " s, dt " << dt << " s\n";
    // A breach on a head over the crest starts at the end of the step that
    // reaches it; the next step reads its falling crest.
    if (m_weirs && m_weirs->has_trigger()) {
        m_weirs->check_breach(m_state, m_bed, m_in.dry_depth, m_time, m_step);
    }

    // A state that the next step would stop on is not read: the maps and
    // logs would take the square root of, or divide, an overflowed depth.
    const bool log_now = m_in.log_int > 0 && m_step % m_in.log_int == 0;
    const bool plot_now = m_in.plot_int > 0 && m_step % m_in.plot_int == 0;
    const bool check_now = m_in.check_int > 0 && m_step % m_in.check_int == 0;
    if (m_maps || m_assets || log_now || plot_now || check_now) { check_state(); }
    if (m_maps) { m_maps->update(m_state, m_time); }
    if (m_assets) { m_assets->update(m_state, m_time); }
    if (log_now) {
        write_logs();
        m_last_log = m_step;
    }

    if (plot_now) {
        write_plotfile();
        m_last_plot = m_step;
    }
    if (check_now) {
        write_checkpoint();
        m_last_check = m_step;
    }
}

void
Flood::finish (bool write_plot)
{
    if (write_plot && m_last_plot != m_step) {
        check_state();
        write_plotfile();
        m_last_plot = m_step;
    }
    if (m_in.log_int > 0 && m_last_log != m_step) {
        write_logs();
        m_last_log = m_step;
    }
    if (m_in.check_int > 0 && m_last_check != m_step) {
        write_checkpoint();
        m_last_check = m_step;
    }
    for (auto& s : m_sources) { s->finish_run(); }
    m_balance->print_summary();
    if (m_assets) { m_assets->print_summary(); }
    if (m_dry_boxes) { m_dry_boxes->print_summary(); }
    amrex::Print() << "FLUME: " << m_step << " step(s), time " << m_time << " s\n";
}

void
Flood::evolve ()
{
    // A restart has written its logs, plotfile and checkpoint at this step.
    if (!restarted()) {
        start_maps();
        write_plotfile();
        start_logs();
    }

    const bool limited = m_in.max_step.has_value() || m_in.stop_time.has_value();
    if (!limited) {
        amrex::Print() << "Neither flume.stop_time nor flume.max_step is set: no step is taken\n";
    }
    while (limited && (!m_in.max_step.has_value() || m_step < *m_in.max_step)
           && (!m_in.stop_time.has_value() || m_time < *m_in.stop_time)) {
        step_to(m_in.stop_time);
    }
    finish(true);
}

} // namespace flume
