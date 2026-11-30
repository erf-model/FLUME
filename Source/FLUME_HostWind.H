#ifndef FLUME_HOSTWIND_H_
#define FLUME_HOSTWIND_H_

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <string>

namespace flume {

//! The limit of the size of a component of the wind a host hands over, m/s
//! (that of the wind grids, surge_grid_wind_max).
inline constexpr double host_wind_max = 200.0;

/**
 * The wind at 10 m that a host model hands over (flume.surge.erf_wind = 1,
 * Docs/sphinx_doc/theory/Surge.rst), the same over each host step and per
 * cell. The host fills wind() for its next step and calls set_step(); the
 * kinematic stress (rho_a / rho_w) C_d |W| W of each cell is then computed
 * once, with wind_stress_of as for the wind grids, and add_impulse() adds
 * its integral over a flood step to the discharge.
 *
 * The weight of a flood step from t0 to t1 in the host step from T0 to T1 is
 * the length of their overlap, as SurgeField gives it to the entry of a grid
 * held from T0 to T1 (flume.surge.interpolation = step): a replay of the
 * wind (WindReplay) gives the same impulse. A flood step outside the host
 * step gains nothing.
 *
 * The host sets the wind before each of its steps, so a checkpoint holds
 * nothing of this class.
 */
class HostWind
{
public:
    //! `factor` = (rho_a / rho_w) C_d.
    HostWind (const amrex::BoxArray& ba, const amrex::DistributionMapping& dm, double factor);

    //! The wind at 10 m, m/s, in x and in y (two components, no ghost
    //! cells), for the host to fill before set_step().
    [[nodiscard]] amrex::MultiFab& wind () { return m_wind; }
    [[nodiscard]] const amrex::MultiFab& wind () const { return m_wind; }

    //! The host step that wind() covers, from `t0` to `t1` (s, t1 > t0).
    //! Aborts, naming `host`, when a component of the wind is not finite or
    //! is above host_wind_max in size. Collective.
    void set_step (double t0, double t1, const std::string& host);

    //! Add the integral of the stress from t0 to t1, m2/s, to the discharge
    //! of every valid cell of `state` deeper than `dry_depth`.
    void add_impulse (amrex::MultiFab& state, double t0, double t1, amrex::Real dry_depth) const;

private:
    double m_factor = 0.0;
    amrex::MultiFab m_wind;    //!< m/s
    amrex::MultiFab m_stress;  //!< m2/s2
    double m_t0 = 0.0;         //!< start of the host step, s
    double m_t1 = 0.0;         //!< end of the host step, s; m_t1 == m_t0 before set_step()
};

} // namespace flume

#endif
