#ifndef FLUME_SMAINFILTRATION_H_
#define FLUME_SMAINFILTRATION_H_

#include "FLUME_Infiltration.H"
#include "FLUME_Inputs.H"
#include "FLUME_SoilWater.H"
#include "FLUME_Source.H"

#include <AMReX_Algorithm.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Extension.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <limits>
#include <string>

namespace flume {

/**
 * Infiltration at a capacity that falls as the soil layer fills
 * (flume.infiltration.type = sma, Docs/sphinx_doc/theory/SourceTerms.rst):
 * the linear law of the soil moisture accounting of HEC-HMS (Technical
 * Reference Manual, export of 18 October 2023, section 8.11, equation 29),
 *
 *   f = f_max (1 - S / C) ,
 *
 * with S the water of the soil layer and C its capacity (FLUME_SoilWater.H)
 * and f_max the capacity of an empty layer (flume.infiltration.sma.max_rate).
 * It needs flume.soil_water.type = column or lateral: the layer it fills.
 *
 * The step is FLUME's own. With R = C - S the room of the layer, a = f_max / C
 * and W the water the cell holds at the end of the step (rain of the step and
 * ponded water), counted as arriving at the steady rate i = W / dt as
 * Green-Ampt does, the room follows R' = -min(i, a R): the cell takes all of
 * W while i <= a R, and from then on R falls as e^(-a t) (sma_step). This is
 * exact for any step, so under steady rain the time of ponding and the water
 * taken do not depend on the step. The layer never fills completely: the
 * capacity falls to 0 with the room.
 *
 * The depth the state loses is added to S with its rounding carried, as with
 * Green-Ampt. Building cells and cells with no soil layer (C = 0) take
 * nothing.
 */
class SmaInfiltration : public Infiltration
{
public:
    //! Fill a = f_max / C (1/s) from flume.infiltration.sma.max_rate and the
    //! capacity of `soil`; a = 0 where C = 0 and in the cells where
    //! `buildings` (may be null) is above 0. Aborts, naming the keys, when
    //! a cell takes a value out of range or a rate above 1e30 1/s. `soil`
    //! must outlive this source. Collective.
    SmaInfiltration (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
                     const amrex::DistributionMapping& dm, const amrex::MultiFab* buildings,
                     SoilWater& soil);

    [[nodiscard]] std::string name () const override { return "sma_infiltration"; }
    void apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real dt) override;

    //! Those of Infiltration, and a: a restart with another
    //! flume.infiltration.sma.max_rate or capacity stops (read_checkpoint).
    void write_checkpoint (CheckpointWriter& chk) const override;
    void read_checkpoint (const CheckpointReader& chk) override;

private:
    amrex::MultiFab m_rate;  //!< a = f_max / C, 1/s (0: the cell takes nothing)
    SoilWater& m_soil;
};

/**
 * The depth, m, a soil layer with the room `room` > 0 (m) and the rate
 * `a` > 0 (1/s) takes in the step `tau` > 0 (s) from the water `w` > 0 (m)
 * that arrives at the steady rate i = w / tau: the integral of min(i, a R)
 * with R' = -min(i, a R), R(0) = room. In double precision.
 *
 *   - i <= a (room - w): the capacity stays above i; all of w.
 *   - i >= a room: the capacity limits from the start;
 *     room (1 - e^(-a tau)).
 *   - otherwise all the water until the room is R_s = i / a, at
 *     t_s = (room - R_s) / i, and the capacity after:
 *     room - R_s e^(-a (tau - t_s)).
 *
 * The result is at most w and at most room in exact arithmetic; the caller
 * guards the first against rounding. In the limit of a large a the result is
 * min(w, room), saturation excess alone; near w = room it is approached as
 * 0.37 / (a tau), and for a of 1e20 1/s or more it is reached to the bit.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE double
sma_step (double w, double room, double a, double tau) noexcept
{
    const double rate = w / tau;
    if (w <= room && rate <= a * (room - w)) { return w; }
    if (rate >= a * room) { return -room * std::expm1(-a * tau); }
    // Here 0 < rate < a room, so neither divisor is 0; the floors keep
    // them from 0 where a compiler divides before it branches.
    const double tiny = std::numeric_limits<double>::min();
    const double r_s = rate / amrex::max(a, tiny);
    const double t_s = (room - r_s) / amrex::max(rate, tiny);
    const double left = (tau > t_s) ? tau - t_s : 0.0;
    return room - r_s * std::exp(-a * left);
}

//! The step of SmaInfiltration::apply on the valid cells of `state`, with
//! a (`rate`, 1/s) per cell: a cell removes sma_step of its water and of
//! its room capacity - (soil + soil_carry), never more than it holds, adds the
//! depth removed to `infiltrated` (rounding carried in `infiltrated_carry`)
//! and to `soil` (rounding carried in `soil_carry`). The ghost cells of
//! `state` are not read.
void apply_sma (amrex::MultiFab& state, const amrex::MultiFab& rate,
                const amrex::MultiFab& capacity, amrex::MultiFab& soil,
                amrex::MultiFab& soil_carry, amrex::MultiFab& infiltrated,
                amrex::MultiFab& infiltrated_carry, amrex::Real dry_depth, amrex::Real dt);

} // namespace flume

#endif
