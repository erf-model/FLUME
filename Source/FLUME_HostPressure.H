#ifndef FLUME_HOSTPRESSURE_H_
#define FLUME_HOSTPRESSURE_H_

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_MultiFab.H>

#include <string>

namespace flume {

/**
 * The air pressure at FLUME's datum that a host model hands over
 * (flume.surge.erf_pressure = 1, Docs/sphinx_doc/theory/Surge.rst), the same
 * over each host step and per cell. The host fills pressure() for its next
 * step and calls set_step(); the head (p - p_ref) / (rho_w g) of each cell is
 * then computed once, with pressure_head_of as for the pressure grids, and
 * fill_head() adds it to the bed the explicit stages take.
 *
 * Every flood step lies inside one host step, so each stage takes the head
 * of that step: the mean of a head held over the host step. This is the head
 * a pressure grid held over the host step gives with
 * flume.surge.interpolation = step, so a replay of the pressure
 * (PressureReplay) gives the same bed.
 *
 * The host sets the pressure before each of its steps, so a checkpoint
 * holds nothing of this class.
 */
class HostPressure
{
public:
    //! `head_factor` = 1 / (rho_w g), m/Pa.
    HostPressure (const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
                  double head_factor);

    //! The air pressure at the datum, Pa (one component, no ghost cells),
    //! for the host to fill before set_step().
    [[nodiscard]] amrex::MultiFab& pressure () { return m_pressure; }
    [[nodiscard]] const amrex::MultiFab& pressure () const { return m_pressure; }

    //! The host step that pressure() covers, from `t0` to `t1` (s, t1 > t0).
    //! Aborts, naming `host`, when the pressure of a cell is not finite or
    //! is outside the range of the pressure grids (surge_grid_pressure_min
    //! to surge_grid_pressure_max). Collective.
    void set_step (double t0, double t1, const std::string& host);

    /**
     * Fill the valid cells of `eff` with `bed` plus the head of the host
     * step. Does nothing and returns false when `eff` already holds the
     * head of this step; returns true when it filled `eff`. The ghost cells
     * are not touched.
     */
    bool fill_head (amrex::MultiFab& eff, const amrex::MultiFab& bed);

private:
    double m_head_factor = 0.0;
    amrex::MultiFab m_pressure;  //!< Pa
    amrex::MultiFab m_head;      //!< m
    bool m_set = false;          //!< whether set_step() was called
    bool m_filled = false;       //!< whether fill_head() used this step's head
};

/**
 * The head (p - p_ref) / (rho_w g), m, of the air pressure p, Pa (component
 * 0 of `pressure`, valid cells), into component 0 of `head`, on the same
 * boxes, with p_ref = surge_reference_pressure and `head_factor` =
 * 1 / (rho_w g). The difference and the product are taken in double, as
 * the pressure grids (SurgeField) take them; the pressure grids and ERF's
 * pressure (HostPressure) both give their head in this way.
 */
void pressure_head_of (const amrex::MultiFab& pressure, amrex::MultiFab& head, double head_factor);

} // namespace flume

#endif
