#ifndef FLUME_SOURCE_H_
#define FLUME_SOURCE_H_

#include "FLUME_Checkpoint.H"
#include "FLUME_Forcing.H"
#include "FLUME_Inputs.H"

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace flume {

//! A field a source adds to the plotfiles: its name and the field (one
//! component, the boxes of the state, no ghost cells needed).
using PlotField = std::pair<std::string, const amrex::MultiFab*>;

//! What a source may read besides the state. The references live as long as
//! the call to Source::apply.
struct SourceContext
{
    const amrex::MultiFab& bed;   //!< bed elevation, m, with filled ghost cells
    const amrex::Geometry& geom;  //!< the grid
    double time;                  //!< time at the start of the step, s
    double time_end;              //!< time at the end of the step, s
};

class Surge;
class Weirs;
class Bridges;
class Channels;
class Burn;

/**
 * Where a source acts in a second-order step (Flood::step_to,
 * Docs/sphinx_doc/theory/SourceTerms.rst). A steady state that the explicit
 * terms and a source of the two stage roles hold in balance is kept by the
 * step whatever its length.
 */
enum class StageRole {
    //! Once, after the mean of the two stages, from the start to the end of
    //! the step.
    after_stages,
    //! On the first stage with the whole step, and on the mean of the two
    //! stages with half the step: an implicit source that acts on each cell
    //! alone and adds no water (friction).
    implicit_in_stages,
    //! Once, on the first stage, with what it adds over the whole step; the
    //! same change is made to the state the mean is taken with, without
    //! being counted again, so that the mean holds it once: a change over
    //! the step that does not depend on the state (rain, wind stress).
    first_stage
};

/**
 * A source term: a change of the state that is not a flux between cells.
 *
 * Each source acts once per step, after the fluxes and the bed slope of all
 * the stages of the step, on the valid cells of the state at the end of the
 * step (Docs/sphinx_doc/theory/SourceTerms.rst), except, at second order
 * with flume.sources_in_stages = 1, friction, rain and the wind stress,
 * which act inside the stages (StageRole). Sources act one after
 * another in the order of the list that make_sources() returns. A source
 * keeps any field it needs (a coefficient map, a running total) and switches
 * itself on from its own inputs.
 *
 * The bed-slope term is not a source in this sense: it is part of the
 * explicit stage, where it balances the flux of still water exactly
 * (FLUME_Advance.H).
 *
 * The device kernels of a source live in free functions, not in member
 * functions, so no kernel captures `this`.
 */
class Source
{
public:
    Source () = default;
    virtual ~Source () = default;
    Source (const Source&) = delete;
    Source& operator= (const Source&) = delete;
    Source (Source&&) = delete;
    Source& operator= (Source&&) = delete;

    //! The name printed at start-up and in messages, for example
    //! "manning_friction".
    [[nodiscard]] virtual std::string name () const = 0;

    //! One step of `dt`, s, on the valid cells of `state`. The ghost cells of
    //! `state` are not filled and must not be read.
    virtual void apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real dt) = 0;

    //! The column of this source in the water-balance log
    //! (FLUME_WaterBalance.H), or empty when the source neither adds nor
    //! removes water (friction).
    [[nodiscard]] virtual std::string balance_name () const { return {}; }

    //! Whether the column counts water removed (a sink, such as
    //! infiltration) instead of water added (rain).
    [[nodiscard]] virtual bool balance_removes () const { return false; }

    //! The volume, m3, this source has added to the surface water of this
    //! rank's cells since the start of the run, in double precision; below 0
    //! for water removed. Called on every rank; the caller sums the ranks.
    [[nodiscard]] virtual double balance_volume () const { return 0.0; }

    //! Whether the column follows water held outside the state (the water
    //! of a sub-grid channel below its bank): the column is the rise of that
    //! water since step 0, and balance_held_at_start() the water at step 0.
    //! The log lists both in its header ("# held at step 0:") so that the
    //! round-off bound of Tests/check_balance.py counts that water.
    [[nodiscard]] virtual bool balance_holds () const { return false; }

    //! The water held outside the state at step 0, m3 (balance_holds());
    //! the same on every rank.
    [[nodiscard]] virtual double balance_held_at_start () const { return 0.0; }

    //! The fastest this source can raise the depth of one cell from time t0
    //! to t1 (t1 may be infinite), m/s, for the time step (Flood::compute_dt
    //! adds it to the largest rain rate); 0 by default, for a source that
    //! adds no water.
    [[nodiscard]] virtual double max_depth_rate (double /*t0*/, double /*t1*/) const { return 0.0; }

    //! The same for water that this source takes from the surface during the
    //! step and gives to another cell in the same step (infiltration that
    //! reaches a stream, FLUME_SoilStream.H). Flood::compute_dt leaves it out
    //! where the domain is dry and nothing brings water; 0 by default.
    [[nodiscard]] virtual double max_moved_rate (double /*t0*/, double /*t1*/) const { return 0.0; }

    //! Whether the rate of max_depth_rate() is water this source moves from
    //! another cell (a pump) and not water it brings into the domain (an
    //! inflow): Flood::compute_dt leaves such a rate out while no cell holds
    //! water above the dry depth. False by default.
    [[nodiscard]] virtual bool depth_rate_needs_water () const { return false; }

    //! The fields this source adds to the plotfiles, after the fields of the
    //! state, in this order (none by default).
    [[nodiscard]] virtual std::vector<PlotField> plot_fields () const { return {}; }

    //! Write what this source carries from step to step (none by default),
    //! under keys and field names that start with name(). Collective.
    virtual void write_checkpoint (CheckpointWriter& /*chk*/) const {}

    //! Read back what write_checkpoint wrote. Collective.
    virtual void read_checkpoint (const CheckpointReader& /*chk*/) {}

    //! Called by Flood::step_to at the start of every step, at `time`,
    //! before the time step is chosen, with the state and the bed elevation
    //! at that time (read only). A source may return a time the step must
    //! not pass and lands on when it reaches it (the end of the step of the
    //! drainage network, FLUME_Sewer.H); none by default, so a run without
    //! such a source takes the same steps. Collective.
    virtual std::optional<double> start_step (double /*time*/,
                                              const amrex::MultiFab& /*state*/,
                                              const amrex::MultiFab& /*bed*/)
    {
        return std::nullopt;
    }

    //! Called once by Flood::finish, at the end of the run. Collective.
    virtual void finish_run () {}

    //! Where this source acts in a second-order step (Flood::step_to);
    //! StageRole::after_stages by default. At first order, and at second
    //! order with flume.sources_in_stages = 0, every source acts once, after
    //! the explicit terms.
    [[nodiscard]] virtual StageRole stage_role () const { return StageRole::after_stages; }
};

/**
 * The sources the inputs switch on, in the order they act: rain when
 * `forcing` is not null (flume.rain.type), with the canopy interception
 * (flume.interception.capacity) that takes its part of the rain before the
 * cells get it, then one inflow inside the domain
 * per name of flume.inflows.names, in that order, then infiltration
 * (flume.infiltration.type), which so sees the rain and the inflows of the
 * step, then the soil water (flume.soil_water.type = column or lateral; column
 * soil_return, FLUME_SoilWater.H), which moves what the infiltration put in
 * the soil and returns part of it to the surface, then the
 * storm-drain inlets (flume.drains.names), which take what the soil left,
 * then, in a build with FLUME_WITH_SWMM, the drainage network
 * (flume.sewer.inp_file; column sewer_return, FLUME_Sewer.H), which returns
 * the overflow of its nodes (with flume.sewer.exchange = head, also takes
 * water in at the outfalls), then one pump per name of flume.pumps.names,
 * in that order (with an outlet
 * also the source of its returned_<name> column, which changes nothing),
 * then one culvert per name of flume.culverts.names, in that order (each
 * with the source of the column of its second end, which changes nothing),
 * then the two columns of each weir of `weirs` (flume.weirs.names), in that
 * order, which change nothing: a weir acts in the stages of the step
 * (FLUME_Weirs.H),
 * then the two columns of each bridge of `bridges` (flume.bridges.names), in
 * that order, which change nothing either (FLUME_Bridges.H),
 * then the three columns of each channel of `channels` (flume.channels.names:
 * _inflow, _outflow, _storage), in that order, which change nothing: a
 * channel acts in the stages of the step (FLUME_Channels.H),
 * then evaporation (flume.evaporation.rate or .file), which takes from what
 * they left, then that of the soil layer
 * (flume.soil_water.depletion_fraction, FLUME_SoilEvaporation.H), which meets
 * the rest of the demand and changes no surface water, then the wind stress
 * when `surge` is not null and holds a wind (flume.surge.*), then
 * friction (flume.friction.manning > 0, flume.friction.manning_file, or
 * flume.friction.model = voellmy; FLUME_Friction.H), which sees the depth after all of them and the
 * discharge with the stress added.
 * `forcing`, `surge`, `weirs`, `bridges` and `channels` (may be null) must outlive the sources. `buildings` (may be null) is the
 * building height of each cell (flume.buildings.file): building cells
 * infiltrate nothing and hold no inlet, no inflow and no end of a pump or of a culvert.
 * `bed` (filled ghost cells) is read only here: it marks the valley cells of
 * flume.soil_water.valley_width.
 * `burn` (may be null) scales the Green-Ampt conductivity, the canopy
 * storage and the Manning coefficient by the factors of each cell's burn
 * severity class (flume.burn.*, FLUME_Burn.H). Prints the names, or
 * "none", at start-up.
 */
std::vector<std::unique_ptr<Source>> make_sources (const Inputs& in, const amrex::Geometry& geom,
                                                   const amrex::BoxArray& ba,
                                                   const amrex::DistributionMapping& dm,
                                                   const Forcing* forcing,
                                                   const amrex::MultiFab* buildings,
                                                   const amrex::MultiFab& bed,
                                                   const Surge* surge = nullptr,
                                                   Weirs* weirs = nullptr,
                                                   Bridges* bridges = nullptr,
                                                   Channels* channels = nullptr,
                                                   const Burn* burn = nullptr);

} // namespace flume

#endif
