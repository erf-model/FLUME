#ifndef FLUME_GREENAMPTRECOVERY_H_
#define FLUME_GREENAMPTRECOVERY_H_

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <string>

namespace flume {

class CheckpointReader;
class CheckpointWriter;

/**
 * The recovery of the Green-Ampt infiltration capacity between storms
 * (flume.infiltration.green_ampt.recovery = swmm), after Rossman and Huber
 * (2016, sections 4.4.2 and 4.4.3): EPA SWMM Reference Manual, Volume I,
 * EPA/600/R-15/162A.
 *
 * Three lengths and times come from the conductivity K of the cell alone,
 * with s = sqrt(K in in/h):
 *
 *   L_u = 4 s in          the upper soil zone (eq. 4-33),
 *   k_r = s / 75 1/h      the recovery constant (eq. 4-36),
 *   T_r = 4.5 / s h       the shortest dry time between two storms (eq. 4-37).
 *
 * Each cell keeps, beside the infiltrated depth of the run:
 *
 *   F  the infiltration of the storm in progress, m (`event`),
 *   D  the water the upper zone still lacks, L_u theta_du, m (`upper`),
 *      between 0 and D_max = L_u theta_dmax (`upper_max`),
 *   M  psi theta_d of the storm in progress, m (`storage`),
 *   T  the time left before a dry cell starts a new storm, s (`wait`).
 *
 * At the start F = 0, D = D_max, M = psi theta_dmax, T = 0. A step of dt:
 *
 *   - T falls by dt, not below 0;
 *   - a cell with no water recovers: with r = k_r D_max dt, D rises by r,
 *     not above D_max, and F falls by r, not below 0; if T = 0 a new storm
 *     starts: M = psi theta_dmax D / D_max and F = 0;
 *   - a cell with water infiltrates as without recovery (FLUME_Infiltration.H)
 *     with this F and M; if the water available as a rate is above K, T is
 *     set to T_r; F rises and D falls by the depth infiltrated, D not
 *     below 0.
 *
 * F, D and T are each held as a value and the rounding of it (0 in double
 * precision), as the stores of FLUME_SoilWater.H. All fields have no ghost
 * cells.
 */
struct GreenAmptRecovery
{
    //! `conductivity` is K, m/s, as the infiltration uses it (0 in building
    //! cells, scaled by the burn factors); `deficit` is theta_dmax and
    //! `storage_max` is psi theta_dmax, m. Prints the range of L_u, 1 / k_r
    //! and T_r over the cells with K > 0.
    GreenAmptRecovery (const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
                       const amrex::MultiFab& conductivity, const amrex::MultiFab& deficit,
                       const amrex::MultiFab& storage_max);

    //! The state, and upper_max with K and psi theta_dmax (`conductivity`,
    //! `storage_max`) so that a restart can tell other soil parameters.
    void write_checkpoint (CheckpointWriter& chk, const amrex::MultiFab& conductivity,
                           const amrex::MultiFab& storage_max) const;
    //! Aborts (chk.fail) when K, psi theta_dmax or D_max of the checkpoint
    //! differ from those of the inputs in any cell.
    void read_checkpoint (const CheckpointReader& chk, const amrex::MultiFab& conductivity,
                          const amrex::MultiFab& storage_max);

    //! True when the checkpoint holds the state of a run with recovery.
    [[nodiscard]] static bool in_checkpoint (const CheckpointReader& chk);

    amrex::MultiFab upper_max;     //!< D_max = L_u theta_dmax, m
    amrex::MultiFab event;         //!< F, m (with event_carry)
    amrex::MultiFab event_carry;   //!< F less `event` as stored, m
    amrex::MultiFab upper;         //!< D, m (with upper_carry)
    amrex::MultiFab upper_carry;   //!< D less `upper` as stored, m
    amrex::MultiFab wait;          //!< T, s (with wait_carry)
    amrex::MultiFab wait_carry;    //!< T less `wait` as stored, s
    amrex::MultiFab storage;       //!< M = psi theta_d of the storm in progress, m
};

//! s = sqrt(K in in/h) for K in m/s: the one number the recovery takes from
//! the soil.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE double
green_ampt_root_k (double k_m_per_s) noexcept
{
    return std::sqrt(k_m_per_s * (3600.0 / 0.0254));
}

//! L_u, m (eq. 4-33: 4 s inches).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE double
green_ampt_upper_zone (double root_k) noexcept
{
    return 4.0 * 0.0254 * root_k;
}

//! k_r, 1/s (eq. 4-36: s / 75 per hour).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE double
green_ampt_recovery_rate (double root_k) noexcept
{
    return root_k / (75.0 * 3600.0);
}

//! T_r, s (eq. 4-37: 4.5 / s hours). `root_k` > 0.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE double
green_ampt_dry_time (double root_k) noexcept
{
    return (4.5 * 3600.0) / root_k;
}

//! The step of GreenAmpt::apply with recovery, on the valid cells of
//! `state`: as apply_green_ampt (FLUME_Infiltration.H), with F and M of each
//! cell taken from and kept in `rec`, and the dry cells recovering.
//! `infiltrated` stays the depth removed since the start of the run.
void apply_green_ampt_recovery (amrex::MultiFab& state, const amrex::MultiFab& conductivity,
                                const amrex::MultiFab& storage_max, GreenAmptRecovery& rec,
                                amrex::MultiFab& infiltrated,
                                amrex::MultiFab& infiltrated_carry, amrex::Real dry_depth,
                                amrex::Real dt, const amrex::MultiFab* capacity = nullptr,
                                amrex::MultiFab* soil = nullptr,
                                amrex::MultiFab* soil_carry = nullptr);

} // namespace flume

#endif
