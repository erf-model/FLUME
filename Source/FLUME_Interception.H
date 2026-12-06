#ifndef FLUME_INTERCEPTION_H_
#define FLUME_INTERCEPTION_H_

#include "FLUME_Inputs.H"
#include "FLUME_Source.H"

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <string>
#include <vector>

namespace flume {

/**
 * Canopy interception: rain held on leaves and branches before any reaches
 * the ground (flume.interception.capacity, Docs/sphinx_doc/theory/SourceTerms.rst).
 *
 * Each cell has a storage capacity C (m; one value or an ESRI ASCII grid, each
 * cell taking the raster cell that holds its centre) and a store S that starts
 * empty. The rain of a step first fills the store; only what the store cannot
 * take reaches the ground:
 *
 *     S(t) = min(P(t), C) ,   throughfall = P(t) - S(t) ,
 *
 * with P the rain fallen on the cell since the start. The result does not
 * depend on the steps. The store does not drain and does not evaporate: a
 * run is one storm, as with the Green-Ampt infiltration. C = 0 is a cell
 * with no canopy.
 *
 * The water never enters the state, so no discharge is touched. The rain
 * source (FLUME_Rain.H) calls take() on the rain depth of the step before it
 * adds it to the cells, and the curve-number infiltration then sees the
 * throughfall. apply() does nothing. The store is written to the plotfiles
 * as `intercepted_depth` and is a column of the water-balance log, so the
 * water on the surface plus the intercepted water is the rain, less the
 * other losses.
 */
class Interception : public Source
{
public:
    //! Fill C from flume.interception.capacity or .capacity_file (mm); with
    //! `burn` (may be null) C times the canopy factor of each cell's burn
    //! severity class (FLUME_Burn.H). Aborts, naming the key and the file,
    //! when a cell takes a value out of range.
    Interception (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
                  const amrex::DistributionMapping& dm, const Burn* burn);

    [[nodiscard]] std::string name () const override { return "interception"; }

    //! Nothing: the store is filled by take(), called by the rain source.
    void apply (amrex::MultiFab& /*state*/, const SourceContext& /*ctx*/,
                amrex::Real /*dt*/) override {}

    //! Move from `rain` (component 0: the rain depth of a step, m, same boxes)
    //! to the store what the store can still take; `rain` is left holding the
    //! throughfall. A depth at or below 0 is passed on as it is.
    void take (amrex::MultiFab& rain);

    [[nodiscard]] std::vector<PlotField> plot_fields () const override
    {
        return {{"intercepted_depth", &m_stored}};
    }

    [[nodiscard]] std::string balance_name () const override { return "intercepted"; }
    [[nodiscard]] bool balance_removes () const override { return true; }

    //! Minus the stored volume of this rank's cells, m3: the cell area times
    //! the sum of the store and the rounding carried in it.
    [[nodiscard]] double balance_volume () const override;

    //! The store and the rounding carried in it.
    void write_checkpoint (CheckpointWriter& chk) const override;
    void read_checkpoint (const CheckpointReader& chk) override;

private:
    amrex::MultiFab m_capacity;      //!< C, m
    amrex::MultiFab m_stored;        //!< S, m
    amrex::MultiFab m_stored_carry;  //!< rounding carried in S, and of the throughfall of the step that fills it
    double m_cell_area = 0.0;        //!< m2
};

//! The step of Interception::take on the valid cells of `rain`: each cell
//! moves min(rain, capacity - stored) from `rain` to `stored` (to one
//! rounding of the capacity: `stored` can end one ulp above it; rounding
//! carried in `stored_carry`), so that rain before = rain after + the rise
//! of stored + carry, to round-off of the carry.
void intercept_rain (amrex::MultiFab& rain, const amrex::MultiFab& capacity,
                     amrex::MultiFab& stored, amrex::MultiFab& stored_carry);

} // namespace flume

#endif
