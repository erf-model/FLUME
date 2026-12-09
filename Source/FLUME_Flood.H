#ifndef FLUME_FLOOD_H_
#define FLUME_FLOOD_H_

#include "FLUME_Boundary.H"
#include "FLUME_DryBoxes.H"
#include "FLUME_AssetLevels.H"
#include "FLUME_Burn.H"
#include "FLUME_FloodMaps.H"
#include "FLUME_Forcing.H"
#include "FLUME_Gauges.H"
#include "FLUME_Inflow.H"
#include "FLUME_Inputs.H"
#include "FLUME_PressureReplay.H"
#include "FLUME_RainReplay.H"
#include "FLUME_WindReplay.H"
#include "FLUME_Source.H"
#include "FLUME_RatingCurve.H"
#include "FLUME_Sediment.H"
#include "FLUME_Stage.H"
#include "FLUME_Surge.H"
#include "FLUME_WaterBalance.H"
#include "FLUME_Bridges.H"
#include "FLUME_Channels.H"
#include "FLUME_Weirs.H"

#include <AMReX_Array.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace flume {

class Friction;

/**
 * The flood model on one level: grid, state, bed, time loop and plotfiles.
 *
 * The grid is two-dimensional: nx by ny cells and one cell in z. The z extent
 * of the domain is 0 to 1 m and carries no meaning.
 *
 * The state (FLUME_State.H) and the bed elevation carry ghost cells in x and
 * y (FLUME_Boundary.H): one layer at first order, two at second order. The
 * bed does not change, so its ghost cells are filled once; those of the
 * state are filled at the start of each stage. A stage is HLLC fluxes on the
 * faces from the hydrostatic reconstruction, scaled where a cell would give
 * away more water than it holds, then a forward-Euler update
 * (FLUME_Advance.H). With flume.order = 1 a step is one stage from the cell
 * values. With flume.order = 2 the faces take a piecewise-linear
 * reconstruction of the cells, and a step is the mean of the state and of
 * two stages from it. The step ends with the source terms
 * (FLUME_Source.H), each over the whole step, among them rain from the
 * forcing provider (FLUME_Forcing.H, FLUME_Rain.H), infiltration
 * (FLUME_Infiltration.H), the storm-drain inlets (FLUME_Drains.H) and
 * Manning friction, implicit in the discharge (FLUME_Friction.H). They act
 * in the order of make_sources(); at second order with
 * flume.sources_in_stages = 1 (the default) the rain, the wind stress and
 * friction act inside the stages instead (StageRole, FLUME_Source.H).
 *
 * After each step the flood maps take the new state (FLUME_FloodMaps.H),
 * and every flume.log_int steps, and at the last step, the water balance
 * (FLUME_WaterBalance.H) and the gauges (FLUME_Gauges.H) write a line, and
 * the critical levels at gauges (FLUME_AssetLevels.H), which take every
 * step, write asset_levels.txt.
 */
class Flood
{
public:
    //! Build the grid and fill the bed and the initial state. Aborts if any
    //! initial value is not finite. With flume.restart, then continue from
    //! that checkpoint (restart()).
    explicit Flood (const Inputs& in);

    /**
     * Build on the boxes and owners of a host model (ERF,
     * FLUME_ERFFloodEngine.cpp) instead of chopping the domain by
     * flume.max_grid_size. The boxes must cover the domain of `in` once, one
     * cell thick (aborts otherwise). No restart: the host calls restart().
     * With flume.bed.erf_terrain = 1, `host_bed` is the bed the host gives,
     * on `ba` and `dm`, no ghost cells needed (aborts if it is missing or on
     * other boxes); flume.buildings.* then raise it as they raise any bed.
     */
    Flood (const Inputs& in, const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
           const amrex::MultiFab* host_bed = nullptr);

    //! Write the initial plotfile (not on a restart), run the time loop,
    //! write the last plotfile, and the checkpoints with flume.check_int.
    //! The stand-alone run: start_maps(), write_plotfile(), start_logs(),
    //! step_to(flume.stop_time) until the end, then finish(true).
    void evolve ();

    //! The flood maps (with flume.flood_maps = 1) and the asset levels
    //! (with a flume.gauges.<name>.critical_elevation) start from the state
    //! at the current time; called again, they start over. ERF calls it
    //! before its checkpoint of step 0, so that checkpoint holds them started.
    void start_maps ();

    //! The water balance takes the initial state, and the gauge files are
    //! started with the line of the current step (with flume.log_int > 0),
    //! and so is asset_levels.txt (after start_maps()).
    void start_logs ();

    /**
     * Take one step, set by compute_dt() with `target` as the time to land
     * on (flume.stop_time in a stand-alone run, the end of the host's step
     * inside a host model). The maps take the new state; the logs, plotfile
     * and checkpoint are written every flume.log_int, plot_int and check_int
     * steps.
     */
    void step_to (const std::optional<double>& target);

    //! The end of the run: the last plotfile (with `write_plot`), log lines
    //! and checkpoint where the last step did not write them, and the
    //! water-balance summary.
    void finish (bool write_plot);

    //! Set the time, s, to the host model's (finite, >= 0; aborts otherwise).
    void set_time (double t);

    //! Whether the run continues from a checkpoint (restart()).
    [[nodiscard]] bool restarted () const { return m_restart_step >= 0; }

    /**
     * Continue from the checkpoint `dir`: the time, step, state, sources,
     * balance and maps; the logs are cut back to its step and appended to.
     * Aborts, naming flume.restart, when the checkpoint does not match the
     * inputs: another precision, grid, periodicity, bed, list of sources
     * or of outflow and discharge segments, or no maps with flume.flood_maps = 1.
     */
    void restart (const std::string& dir);

    /**
     * Write <check_file><step>: the time and step, the state, the bed, what
     * each source carries from step to step, the water-balance totals and
     * the flood maps. Collective.
     */
    void write_checkpoint () const;

    //! write_checkpoint() into the directory `name`.
    void write_checkpoint (const std::string& name) const;

    /**
     * The next time step, s: cfl / max_wave_rate(), or with rain falling
     * during it, or a source that raises a depth (Source::max_depth_rate:
     * inflows inside the domain, pumps with an outlet, the drainage
     * network), rain_limited_step() (FLUME_TimeStep.H), and no longer than
     * flume.max_dt. The stage, normal_depth and rating_curve segments and
     * the sub-grid channels also bound the rate. With discharge
     * segments the rate is at least that of their face states
     * (Inflow::max_rate), with the largest discharge from now to the end of
     * the longest step allowed: the target time or flume.max_dt, or sooner
     * the CFL step of the
     * cells; over a dry domain with neither, the rest of the hydrograph,
     * so that a later peak sets the step from the start (safe, and smaller
     * than needed). A domain with a discharge above 0 to come is not dry. A step that reaches
     * `target` (flume.stop_time in a stand-alone run, the end of the host's
     * step inside a host model), or falls short of it by round-off only (4
     * machine epsilons of the target, or 1e-6 of the step if larger), is set
     * to end on it. With no wave anywhere
     * (a dry domain; an inflow of a sub-grid channel to come makes it wet)
     * `dry` is set: the step is the rain-limited one if rain falls or a
     * source has a depth rate (a pump's is left out on a dry domain) before
     * the target (or ever, without one), and
     * otherwise goes straight to the target, or takes flume.max_dt; with
     * neither rain, a target nor flume.max_dt it aborts. Aborts as
     * check_state() does, and on a step that
     * is zero, not finite or too small to advance the time. `lands` is set
     * when the step ends at the target.
     */
    double compute_dt (bool& lands, bool& dry, const std::optional<double>& target) const;

    //! Abort if a depth is negative or not finite, or a wave speed is not
    //! finite, in any cell. Returns the largest wave rate (FLUME_TimeStep.H).
    amrex::Real check_state () const;

    //! Write <plot_file><step>: depth, discharge_x, discharge_y,
    //! bed_elevation, surface_elevation (bed + depth), then the fields of the
    //! sources (Source::plot_fields; infiltrated_depth with infiltration,
    //! drained_depth with drain inlets),
    //! then the flood maps (with flume.flood_maps = 1).
    void write_plotfile () const;

    //! write_plotfile() into the plotfile `name`.
    void write_plotfile (const std::string& name) const;

    [[nodiscard]] double time () const { return m_time; }
    [[nodiscard]] const amrex::MultiFab& state () const { return m_state; }
    [[nodiscard]] const amrex::MultiFab& bed () const { return m_bed; }
    //! The rain a host model hands over (flume.rain.type = microphysics), or
    //! nullptr with any other rain.
    [[nodiscard]] HostRain* host_rain () { return dynamic_cast<HostRain*>(m_forcing.get()); }

    //! The host step from `t0` to `t1` (s) that host_rain()->depth() holds:
    //! HostRain::set_step(), then, with flume.rain.replay_file, the rain is
    //! written for a replay (RainReplay::record). Collective.
    void set_host_rain_step (double t0, double t1, const std::string& host);

    //! The wind a host model hands over (flume.surge.erf_wind = 1), or
    //! nullptr without it.
    [[nodiscard]] HostWind* host_wind () { return m_surge ? m_surge->host_wind() : nullptr; }

    //! The host step from `t0` to `t1` (s) that host_wind()->wind() holds:
    //! HostWind::set_step(), then, with flume.surge.wind_replay_file, the
    //! wind is written for a replay (WindReplay::record). Collective.
    void set_host_wind_step (double t0, double t1, const std::string& host);

    //! The air pressure a host model hands over (flume.surge.erf_pressure =
    //! 1), or nullptr without it.
    [[nodiscard]] HostPressure* host_pressure ()
    {
        return m_surge ? m_surge->host_pressure() : nullptr;
    }

    //! The host step from `t0` to `t1` (s) that host_pressure()->pressure()
    //! holds: HostPressure::set_step(), then, with
    //! flume.surge.pressure_replay_file, the pressure is written for a replay
    //! (PressureReplay::record). Collective.
    void set_host_pressure_step (double t0, double t1, const std::string& host);

private:
    //! One forward-Euler stage of `dt` on m_state, at the order of the run,
    //! in the step that ends at `time_end`, s (the inflow hydrographs give the
    //! mean discharge of the step), with the levels of the stage segments and
    //! the crests of the weir tables at `time_bc`, s. The water balance counts the outflow of
    //! the stage over `dt_weight`, s: the step, or half of it for each stage
    //! of the two-stage step.
    void advance_stage (amrex::Real dt, double dt_weight, double time_end, double time_bc);

    //! The water-balance line and the gauge lines of the current step.
    void write_logs ();

    //! Allocate the fields, fill the bed (from `host_bed` with
    //! flume.bed.erf_terrain = 1) and the initial state, and set up the
    //! forcing, sources, inflow, balance, maps and gauges on m_ba, m_dm.
    void build (const amrex::MultiFab* host_bed = nullptr);

    Inputs m_in;
    amrex::Geometry m_geom;
    amrex::BoxArray m_ba;
    amrex::DistributionMapping m_dm;
    amrex::MultiFab m_state; //!< State::ncomp components, ghost layers in x and y
    amrex::MultiFab m_bed;   //!< bed elevation, m, ghost layers in x and y
    //! The state before the step (flume.order = 2 only), no ghost cells
    amrex::MultiFab m_state_old;
    //! At second order, the state before a StageRole::first_stage source.
    amrex::MultiFab m_state_before;
    //! Fluxes on the faces across x and across y, State::ncomp components
    amrex::Array<amrex::MultiFab, 2> m_flux;
    //! Work space of limit_outflow: one component, one ghost layer in x and y
    amrex::MultiFab m_outflow_factor;
    //! Bed-slope term in x and in y (compute_bed_source), no ghost cells
    amrex::MultiFab m_bed_source;
    //! Building height of each cell, m (flume.buildings.file), one
    //! component, no ghost cells; not defined without buildings
    amrex::MultiFab m_buildings;
    //! The sides that are not periodic (flume.periodic, flume.bc.*)
    Boundary m_boundary;
    //! What drives the flood from outside (flume.rain.*), or null; declared
    //! before m_sources, which may hold a reference to it
    std::unique_ptr<Forcing> m_forcing;
    //! The wind and the air pressure of a surge (flume.surge.*), or null;
    //! declared before m_sources, which may hold a reference to it
    std::unique_ptr<Surge> m_surge;
    //! The weirs (flume.weirs.*), or null; declared before m_sources, which
    //! hold references to it
    std::unique_ptr<Weirs> m_weirs;
    //! The bridges (flume.bridges.*), or null; declared before m_sources,
    //! which hold references to it
    std::unique_ptr<Bridges> m_bridges;
    //! The sub-grid channels (flume.channels.*), or null; declared before
    //! m_sources, which hold references to it
    std::unique_ptr<Channels> m_channels;
    //! The bed plus the height of water the air pressure equals
    //! (add_pressure_head, SurgeField::fill_head for pressure grids, or
    //! HostPressure::fill_head for the host's pressure),
    //! with the ghost layers of the bed: what the explicit stage takes as
    //! the bed under a pressure gradient. Not defined without one.
    amrex::MultiFab m_bed_pressure;
    //! The slope of the pressure head that m_bed_pressure holds, once set
    amrex::Array<amrex::Real, 2> m_bed_pressure_slope{{amrex::Real(0.0), amrex::Real(0.0)}};
    bool m_bed_pressure_set = false;
    //! The slope the bed continues with beyond a periodic side
    //! (flume.bed.continue_slope), in x and in y
    amrex::Array<amrex::Real, 2> m_continued_slope{{amrex::Real(0.0), amrex::Real(0.0)}};
    //! The source terms, applied in order at the end of each step
    std::vector<std::unique_ptr<Source>> m_sources;
    //! The suspended sediment (flume.sediment.*), or null; the last of
    //! m_sources, which owns it
    Sediment* m_sediment = nullptr;
    //! The friction source (in m_sources; null without friction): a law
    //! with a yield locks faces in each stage (Friction::lock_faces).
    Friction* m_friction = nullptr;
    //! The inflow hydrographs of the discharge segments (flume.bc.*)
    std::unique_ptr<Inflow> m_inflow;
    //! The water levels of the stage segments (flume.bc.*)
    std::unique_ptr<Stage> m_stage;
    //! The depth-discharge laws of the normal_depth and rating_curve
    //! segments (flume.bc.*)
    std::unique_ptr<RatingCurve> m_rating;
    //! The boxes left out of each stage while they hold no water
    //! (flume.skip_dry_cells = 1), or null
    std::unique_ptr<DryBoxes> m_dry_boxes;
    //! The water-balance log (flume.log_int)
    std::unique_ptr<WaterBalance> m_balance;
    //! The flood maps (flume.flood_maps = 1), or null
    std::unique_ptr<FloodMaps> m_maps;
    //! The gauge points (flume.gauges.*)
    std::unique_ptr<Gauges> m_gauges;
    //! The critical levels at gauges (flume.gauges.<name>.critical_elevation),
    //! or null when no gauge has one
    std::unique_ptr<AssetLevels> m_assets;
    //! The burn severity classes (flume.burn.*), or null.
    std::unique_ptr<Burn> m_burn;
    //! The writer of the host's rain for a replay (flume.rain.replay_file),
    //! or null
    std::unique_ptr<RainReplay> m_replay;
    //! The writer of the host's wind for a replay
    //! (flume.surge.wind_replay_file), or null
    std::unique_ptr<WindReplay> m_wind_replay;
    //! The writer of the host's air pressure for a replay
    //! (flume.surge.pressure_replay_file), or null
    std::unique_ptr<PressureReplay> m_pressure_replay;
    //! Time, s. In double precision in every build: a single-precision sum of
    //! steps stops growing after about 2^24 steps.
    double m_time = 0.0;
    int m_step = 0;
    //! The step of the checkpoint the run continues from, or -1
    int m_restart_step = -1;
    //! The steps of the last plotfile, log line and checkpoint: step 0 for
    //! the plotfile and log line (written at the start), -1 (none) for the
    //! checkpoint; after a restart, its step for all three
    int m_last_plot = 0;
    int m_last_log = 0;
    int m_last_check = -1;
    //! Whether the last step found the domain dry (the message for a dry
    //! domain is printed once per dry spell)
    bool m_was_dry = false;
};

} // namespace flume

#endif
