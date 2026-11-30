#ifndef FLUME_SURGE_H_
#define FLUME_SURGE_H_

#include "FLUME_Inputs.H"
#include "FLUME_Source.H"
#include "FLUME_TimeTable.H"

#include <AMReX_Array.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <string>
#include <vector>

namespace flume {

/**
 * The wind and the air pressure of a storm surge (flume.surge.*), the same
 * in every cell and functions of time (Docs/sphinx_doc/theory/Surge.rst).
 *
 * With W = (W_x, W_y) the wind at 10 m, m/s, G = (G_x, G_y) the gradient of
 * the air pressure at the surface, Pa/m, C_d the drag coefficient, rho_a the
 * density of the air and rho_w that of the water, the discharge q = (hu, hv)
 * of a cell of depth h gains
 *
 *   dq/dt = (rho_a / rho_w) C_d |W| W - (h / rho_w) G .
 *
 * The two terms are kept as tables in time (FLUME_TimeTable.H):
 *
 *   the kinematic stress (rho_a / rho_w) C_d |W| W, m2/s2, in x and in y. It
 *   is computed at each entry of the table and runs between the entries as
 *   flume.surge.interpolation says, so its integral over a step is exact.
 *   WindStress adds it to the discharge.
 *
 *   the slope G / (rho_w g), no unit, in x and in y: the slope of the height
 *   of water that the pressure equals. It is not a source: add_pressure_head
 *   adds the plane of this slope to the bed that the explicit stage sees, so
 *   the bed-slope term carries -(h / rho_w) G and still water under a
 *   pressure gradient, with the surface slope -G / (rho_w g), stays at rest
 *   as still water over a bed does.
 *
 * Nothing changes from step to step but the time, so a checkpoint holds
 * nothing of this class.
 */
class Surge
{
public:
    //! The tables of `in`: reads flume.surge.file (collective) and prints
    //! what acts.
    explicit Surge (const Inputs& in);

    //! Whether a wind is given (flume.surge.wind or flume.surge.file), also
    //! one that is zero at every time.
    [[nodiscard]] bool has_wind () const { return m_has_wind; }
    //! Whether the pressure gradient is not zero at some time.
    [[nodiscard]] bool has_pressure () const { return m_has_pressure; }
    //! The largest size at any time of the slope G / (rho_w g), in x and in y.
    [[nodiscard]] amrex::Array<double, 2> max_pressure_slope () const { return m_slope_max; }

    //! The integral of the kinematic stress from t0 to t1, m2/s, in x and
    //! in y.
    [[nodiscard]] amrex::Array<double, 2> stress_impulse (double t0, double t1) const;

    //! The mean from time t0 to t1 of the slope G / (rho_w g), in x and in
    //! y: the integral of the table over the step, as the stress. A constant
    //! gradient gives its value, and so does t1 <= t0 (the value at t0).
    [[nodiscard]] amrex::Array<amrex::Real, 2> pressure_slope (double t0, double t1) const;

private:
    std::vector<TimeTable> m_stress;  //!< x and y, m2/s2
    std::vector<TimeTable> m_slope;   //!< x and y, no unit
    bool m_has_wind = false;
    bool m_has_pressure = false;
    amrex::Array<double, 2> m_slope_max{{0.0, 0.0}};
};

/**
 * The wind stress on the water, a source on the discharge: over a step from
 * t0 to t1 every cell deeper than the dry depth gains the integral of the
 * kinematic stress of Surge from t0 to t1. The gain does not depend on the
 * depth or on the flow (the velocity of the water is left out of the wind),
 * so the step is exact for the stress and needs no limit.
 *
 * make_sources() places it before Manning friction: the implicit friction
 * step then starts from the discharge with the stress added, which is the
 * backward Euler step of dq/dt = stress - g n^2 |q| q / h^(7/3), and its
 * fixed point is the exact balance of the two.
 *
 * A cell at or below the dry depth gains nothing. A thin layer of water
 * without friction gains speed without limit, as the equations say: use
 * friction where the wind blows over shallow water.
 */
class WindStress : public Source
{
public:
    //! `surge` must outlive this source.
    WindStress (const Surge& surge, amrex::Real dry_depth);

    [[nodiscard]] std::string name () const override { return "wind_stress"; }

    void apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real dt) override;

private:
    const Surge& m_surge;
    amrex::Real m_dry_depth = amrex::Real(0.0);
};

/**
 * Add `impulse` (m2/s, in x and in y) to the discharge of every valid cell
 * of `state` deeper than `dry_depth`: the step of WindStress::apply.
 */
void apply_wind_stress (amrex::MultiFab& state, const amrex::Array<amrex::Real, 2>& impulse,
                        amrex::Real dry_depth);

/**
 * Fill the valid cells of `eff` with the bed plus the height of water the
 * air pressure equals, bed + slope_x (x - x_c) + slope_y (y - y_c), with
 * (x_c, y_c) the centre of the domain and `slope` = Surge::pressure_slope.
 * The ghost cells are not touched: Boundary::fill_bed fills them as it does
 * those of the bed, with the continued slope of a periodic direction raised
 * by `slope`.
 */
void add_pressure_head (amrex::MultiFab& eff, const amrex::MultiFab& bed,
                        const amrex::Geometry& geom, const amrex::Array<amrex::Real, 2>& slope);

} // namespace flume

#endif
