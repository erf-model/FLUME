#ifndef FLUME_SOILEVAPORATION_H_
#define FLUME_SOILEVAPORATION_H_

#include "FLUME_Evaporation.H"
#include "FLUME_SoilWater.H"
#include "FLUME_Source.H"

#include <AMReX_Algorithm.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace flume {

/**
 * Evaporation (and the water plants take) from the soil layer of
 * flume.soil_water (flume.soil_water.depletion_fraction,
 * Docs/sphinx_doc/theory/SourceTerms.rst).
 *
 * The demand of a step is that of flume.evaporation.rate or .file. The
 * water on the surface meets it first (Evaporation); the soil layer S meets
 * what is left, at a rate that falls once the layer holds less than
 * (1 - p) C, with C its capacity and p the depletion fraction: the water
 * stress coefficient of Allen et al. (1998, FAO Irrigation and Drainage
 * Paper 56, equation 84),
 *
 *     dS/dt = -K_s E ,   K_s = min(S / ((1 - p) C), 1) .
 *
 * Each step takes the exact solution over its demand (soil_evaporation_step).
 * In a valley cell of flume.soil_water.valley_width the demand is that of the
 * strip the layer covers. The lower store does not evaporate.
 *
 * This source changes the soil layer only, not the water on the surface, so
 * it has no column in the water balance. It acts right after Evaporation.
 * The depth each cell has lost is written to the plotfiles as
 * `soil_evaporated_depth`.
 */
class SoilEvaporation : public Source
{
public:
    //! `depletion_fraction` is p, from 0 to 1. `evaporation` (which must
    //! keep its unmet demand) and `soil` must outlive this source.
    SoilEvaporation (amrex::Real depletion_fraction, const amrex::BoxArray& ba,
                     const amrex::DistributionMapping& dm, const Evaporation& evaporation,
                     SoilWater& soil);

    [[nodiscard]] std::string name () const override { return "soil_evaporation"; }
    void apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real dt) override;

    [[nodiscard]] std::vector<PlotField> plot_fields () const override
    {
        return {{"soil_evaporated_depth", &m_evaporated}};
    }

    //! The depth lost since the start and the rounding carried in it. The
    //! layer itself is in the checkpoint of the soil water.
    void write_checkpoint (CheckpointWriter& chk) const override;
    void read_checkpoint (const CheckpointReader& chk) override;

private:
    const Evaporation& m_evaporation;
    SoilWater& m_soil;
    double m_part = 1.0;           //!< 1 - p
    amrex::MultiFab m_evaporated;  //!< depth lost by the layer since the start, m
    amrex::MultiFab m_evaporated_carry;  //!< rounding carried in m_evaporated
};

/**
 * The depth, m, a layer that holds `s` (m) loses to a demand of `demand` (m,
 * >= 0), in double precision: all of it while the layer holds more than
 * `limit` = (1 - p) C, and below that dS = -(S / limit) dD, so what the
 * layer holds falls as e^(-D / limit). Exact for any demand, also one that
 * takes the layer through `limit`; it depends on the demand of the step
 * only, not on how the rate ran within it. Never more than the layer holds.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE double
soil_evaporation_step (double s, double limit, double demand) noexcept
{
    if (!(s > 0.0) || !(demand > 0.0)) { return 0.0; }
    const double full = amrex::max(s - limit, 0.0);  // met in full
    const double rest = demand - full;
    if (!(rest > 0.0)) { return demand; }
    // The divisor is at least rest / 700, so the quotient is at most 700
    // (e^(-700) is 0 next to 1), and is never 0: a layer with no limit
    // (p = 1, or a capacity of 0) loses all it holds, as does any layer
    // under a demand beyond the largest Real.
    if (rest > std::numeric_limits<double>::max()) { return s; }
    const double y = rest / amrex::max(amrex::max(limit, rest / 700.0),
                                       std::numeric_limits<double>::min());
    return amrex::min(full + amrex::min(s, limit) * -std::expm1(-y), s);
}

} // namespace flume

#endif
