#ifndef FLUME_EVAPORATION_H_
#define FLUME_EVAPORATION_H_

#include "FLUME_Inputs.H"
#include "FLUME_Source.H"
#include "FLUME_TimeTable.H"

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <string>
#include <vector>

namespace flume {

/**
 * Evaporation of the water on the surface at a prescribed rate
 * (flume.evaporation.rate or .file, Docs/sphinx_doc/theory/SourceTerms.rst).
 *
 * The rate E(t) is the same in every cell: one value, or a table of times
 * and rates (TimeTable, FLUME_TimeTable.H). Each step a cell loses the
 * integral of E over the step, and never more than the water it holds:
 *
 *     h(t1) = max(h(t0) - (J(t1) - J(t0)), 0) ,
 *
 * with J the integral of E, exact for the table. A dry cell loses nothing,
 * and what it could not lose is not kept for later. The water that leaves
 * takes its share of the discharge with it (remove_water,
 * FLUME_RemoveWater.H): the velocity does not change. The depth each cell
 * has lost since the start is written to the plotfiles as `evaporated_depth`
 * and is a column of the water-balance log.
 *
 * The rate is an input: it is not computed from the weather, and the store of
 * the canopy (FLUME_Interception.H) does not evaporate. With
 * flume.soil_water.depletion_fraction the soil layer meets what the surface
 * water leaves of the demand (unmet(), FLUME_SoilEvaporation.H).
 */
class Evaporation : public Source
{
public:
    //! The rate of flume.evaporation.rate, or the table of
    //! flume.evaporation.file (read here; collective).
    Evaporation (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
                 const amrex::DistributionMapping& dm);

    [[nodiscard]] std::string name () const override { return "evaporation"; }
    void apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real dt) override;

    [[nodiscard]] std::vector<PlotField> plot_fields () const override
    {
        return {{"evaporated_depth", &m_evaporated}};
    }

    [[nodiscard]] std::string balance_name () const override { return "evaporated"; }
    [[nodiscard]] bool balance_removes () const override { return true; }

    //! Minus the evaporated volume of this rank's cells, m3: the cell area
    //! times the sum of the evaporated depth and the rounding carried in it.
    [[nodiscard]] double balance_volume () const override;

    //! The evaporated depth, the rounding carried in it, and the part of the
    //! demand that the subtraction rounded away.
    void write_checkpoint (CheckpointWriter& chk) const override;
    void read_checkpoint (const CheckpointReader& chk) override;

    //! The part of the demand of the last step, m, that the water on the
    //! surface of each cell did not meet. Held only with
    //! flume.soil_water.depletion_fraction.
    [[nodiscard]] const amrex::MultiFab& unmet () const { return m_unmet; }

private:
    TimeTable m_table;  //!< E, m/s
    amrex::MultiFab m_evaporated;
    amrex::MultiFab m_evaporated_carry;  //!< rounding carried in the sum m_evaporated
    amrex::MultiFab m_pending;  //!< demand a wet cell has not lost yet (rounding), m
    amrex::MultiFab m_unmet;    //!< unmet(); not defined where nothing reads it
    amrex::Real m_dry_depth = amrex::Real(0.0);
    double m_cell_area = 0.0;  //!< m2
};

//! The step of Evaporation::apply on the valid cells of `state`: each wet
//! cell loses `depth` (m; below 0 only by rounding, which then waits in
//! `pending` like the rest) plus its `pending`, and never more than it
//! holds; adds the depth removed to `evaporated` (rounding carried in
//! `evaporated_carry`). `pending` keeps the demand that the subtraction from
//! the depth rounded away (above or below 0), for the next step; a cell that
//! is dry or left dry keeps none above 0. `unmet` (may be null) gets the part
//! of the demand the cell could not lose, m, >= 0. The ghost cells of `state`
//! are not read.
void apply_evaporation (amrex::MultiFab& state, amrex::Real depth, amrex::MultiFab& evaporated,
                        amrex::MultiFab& evaporated_carry, amrex::MultiFab& pending,
                        amrex::Real dry_depth, amrex::MultiFab* unmet = nullptr);

} // namespace flume

#endif
