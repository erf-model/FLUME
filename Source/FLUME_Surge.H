#ifndef FLUME_SURGE_H_
#define FLUME_SURGE_H_

#include "FLUME_HostPressure.H"
#include "FLUME_HostWind.H"
#include "FLUME_Inputs.H"
#include "FLUME_Source.H"
#include "FLUME_SurgeField.H"
#include "FLUME_TimeTable.H"

#include <AMReX_Array.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <memory>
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
 * The wind and the pressure may instead vary in space, from indexes of
 * grids (flume.surge.wind_grids, flume.surge.pressure_grids): SurgeField
 * holds each. The stress of the wind grids is added after that of the
 * table, which is then zero; the head of the pressure grids takes the place
 * of the plane of the gradient, which is then zero.
 *
 * The wind may instead come from a host model, per cell and held over each
 * host step (flume.surge.erf_wind = 1): HostWind holds it, and its stress
 * is added after that of the table, which is then zero.
 *
 * The air pressure may instead come from a host model, per cell and held
 * over each host step (flume.surge.erf_pressure = 1): HostPressure holds
 * it, and its head takes the place of the plane of the gradient, which is
 * then zero.
 *
 * Nothing changes from step to step but the time and the host's wind and
 * pressure, which the host sets before each of its steps, so a checkpoint
 * holds nothing of this class.
 */
class Surge
{
public:
    //! The tables of `in`: reads flume.surge.file and the indexes of grids
    //! with their grids (collective) and prints what acts.
    Surge (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
           const amrex::DistributionMapping& dm);

    //! Whether a wind is given (flume.surge.wind, flume.surge.file,
    //! flume.surge.wind_grids or flume.surge.erf_wind), also one that is
    //! zero at every time.
    [[nodiscard]] bool has_wind () const { return m_has_wind; }
    //! Whether the uniform pressure gradient is not zero at some time.
    [[nodiscard]] bool has_pressure () const { return m_has_pressure; }
    //! The wind grids, or null.
    [[nodiscard]] const SurgeField* wind_field () const { return m_wind_field.get(); }
    //! The wind of the host model (flume.surge.erf_wind = 1), or null.
    [[nodiscard]] HostWind* host_wind () { return m_host_wind.get(); }
    [[nodiscard]] const HostWind* host_wind () const { return m_host_wind.get(); }
    //! The pressure grids, or null.
    [[nodiscard]] const SurgeField* pressure_field () const { return m_pressure_field.get(); }
    //! The air pressure of the host model (flume.surge.erf_pressure = 1), or
    //! null.
    [[nodiscard]] HostPressure* host_pressure () { return m_host_pressure.get(); }
    [[nodiscard]] const HostPressure* host_pressure () const { return m_host_pressure.get(); }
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
    std::unique_ptr<SurgeField> m_wind_field;
    std::unique_ptr<SurgeField> m_pressure_field;
    std::unique_ptr<HostWind> m_host_wind;
    std::unique_ptr<HostPressure> m_host_pressure;
    bool m_has_wind = false;
    bool m_has_pressure = false;
    amrex::Array<double, 2> m_slope_max{{0.0, 0.0}};
};

/**
 * The wind stress on the water, a source on the discharge: over a step from
 * t0 to t1 every cell deeper than the dry depth gains the integral of the
 * kinematic stress of Surge from t0 to t1, that of the table and that of the
 * wind grids or of the host's wind of the cell. The gain does not depend on the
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

    //! At second order the stress of the step is added to the first stage,
    //! as the rain (Flood::step_to): it does not depend on the state, and a
    //! balance with friction is then kept by both stages.
    [[nodiscard]] StageRole stage_role () const override { return StageRole::first_stage; }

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
