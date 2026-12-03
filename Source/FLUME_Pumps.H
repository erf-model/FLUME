#ifndef FLUME_PUMPS_H_
#define FLUME_PUMPS_H_

#include "FLUME_Inputs.H"
#include "FLUME_Source.H"

#include <AMReX_Geometry.H>
#include <AMReX_IntVect.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <string>
#include <vector>

namespace flume {

/**
 * The discharge, m3/s, of a pump curve at the level difference `head`, m:
 * linear between the entries (`h` strictly increasing, m; `q` in m3/s), and
 * the first or the last discharge outside them.
 */
double pump_curve_value (const std::vector<double>& h, const std::vector<double>& q, double head);

/**
 * The time, s, from t0 to t1 that lies outside every span of `outage`
 * (pairs of a start and an end time, s, strictly increasing): t1 - t0, less
 * the overlap of each span. Exactly t1 - t0 when no span overlaps the step.
 */
double pump_time_in_service (const std::vector<double>& outage, double t0, double t1);

/**
 * A pump (flume.pumps.<name>.*, Docs/sphinx_doc/theory/SourceTerms.rst):
 * water taken from the cell that holds the intake and returned to the cell
 * that holds the outlet, or removed from the domain when the pump has no
 * outlet.
 *
 * The discharge Q is a fixed rate (flume.pumps.<name>.rate), or the value of
 * a curve (flume.pumps.<name>.file) at the level difference
 *
 *   H = (z + h)_outlet - (z + h)_intake,
 *
 * the height the pump lifts the water, at the start of the pump's step:
 * linear between the entries of the curve, and the first or the last
 * discharge outside them. The discharge of the curve does not increase with
 * H, so 0 <= Q <= the first discharge of the curve, whatever the step. The
 * levels are those of the two cells, not of the water bodies around them:
 * a running pump holds a drawdown in its intake cell and a mound in its
 * outlet cell, of the order of 0.15 to 0.3 Q / (sqrt(g h) dx), so the level
 * difference the pump sees is the larger by that, and the off level is met
 * early. This does not go to 0 with the step (SourceTerms.rst, Limitations).
 *
 * With flume.pumps.<name>.on_level and .off_level the pump starts when the
 * surface elevation z + h of the intake cell is at or above on_level, and
 * stops when it is at or below off_level; between the two it stays as it
 * is, and it is off at the start of a run. The state is in the checkpoint;
 * a pump that had no levels in the checkpoint and has them at the restart
 * is off. An off level below the bed of the intake cell stops the run in
 * the first step (the bed is known then).
 *
 * With flume.pumps.<name>.outage (pairs of a start and an end time) the
 * pump is out of service over each span: a failure or a shut-down for part
 * of the event. Over a step from t0 to t1 the pump moves Q t_s, with t_s
 * the part of the step outside every span (pump_time_in_service), so the
 * volume does not depend on where the steps fall. The on and off levels
 * still switch the pump while it is out of service, as a float switch
 * would: when the span ends the pump runs if it is on. The spans are times,
 * not a state, so nothing of them is in the checkpoint; a restart may give
 * other spans.
 *
 * Over a step the intake cell loses the depth
 *
 *   dh = min(Q dt / (dx dy), h),
 *
 * so the pump takes no more than the cell holds, as the inlets do; the cell
 * keeps its velocity, and a cell left at or below the dry depth holds no
 * discharge (remove_water). The outlet cell gains the depth the intake cell
 * lost, with no momentum, as the inflows inside the domain add theirs. Both
 * depths are changed with a compensated sum.
 *
 * The pumps act after the storm-drain inlets and before the evaporation, in
 * the order of flume.pumps.names (make_sources); a pump sees the water the
 * pumps before it have moved. The column of a pump in the water balance is
 * pumped_<name>, the volume taken at the intake; with an outlet the source
 * PumpReturn adds the column returned_<name>.
 *
 * Every rank holds the same numbers of a pump: the depths of the two cells
 * are sent to every rank each step, and the arithmetic is done on the host
 * of every rank. A restart on another rank count so continues to the bit in
 * the pump's own totals.
 */
class Pump : public Source
{
public:
    //! Find the cells and read the curve (collective). Aborts, naming the
    //! key, when the intake and the outlet are one cell, when one of them is
    //! a building cell (`buildings` above 0; may be null), or when the
    //! discharge of the curve increases with the level difference.
    Pump (const PumpSpec& spec, const amrex::Geometry& geom, const amrex::MultiFab* buildings,
          amrex::Real dry_depth);

    [[nodiscard]] std::string name () const override { return "pump_" + m_name; }

    //! Move the water of the step from ctx.time to ctx.time_end.
    void apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real dt) override;

    [[nodiscard]] std::string balance_name () const override { return "pumped_" + m_name; }
    [[nodiscard]] bool balance_removes () const override { return true; }

    //! Minus the volume taken at the intake since the start, m3, on the I/O
    //! rank and 0 on the others: every rank holds the total.
    [[nodiscard]] double balance_volume () const override;

    //! The largest discharge over the cell area with an outlet: the fastest
    //! the pump raises the depth of the outlet cell, m/s, on or off, in
    //! service or not. 0 without an outlet.
    [[nodiscard]] double max_depth_rate (double t0, double t1) const override;

    //! A pump moves water that is there and adds none: on a dry domain its
    //! rate does not set the time step.
    [[nodiscard]] bool depth_rate_needs_water () const override;

    //! The cells, whether the pump is on, the totals and the rounding
    //! carried in the two depths.
    void write_checkpoint (CheckpointWriter& chk) const override;
    void read_checkpoint (const CheckpointReader& chk) override;

    [[nodiscard]] const std::string& pump_name () const { return m_name; }
    [[nodiscard]] bool has_outlet () const { return m_has_outlet; }
    //! The volume added at the outlet since the start, m3 (every rank).
    [[nodiscard]] double returned () const { return m_returned; }
    //! Whether the pump is on (always, without on and off levels).
    [[nodiscard]] bool on () const { return m_on; }

private:
    std::string m_name;
    amrex::IntVect m_intake;
    amrex::IntVect m_outlet;
    bool m_has_outlet = false;
    double m_rate = 0.0;            //!< m3/s, the fixed rate
    std::vector<double> m_curve_h;  //!< level differences of the curve, m; empty: fixed rate
    std::vector<double> m_curve_q;  //!< discharges of the curve, m3/s
    double m_rate_max = 0.0;        //!< the largest discharge, m3/s
    bool m_switched = false;
    double m_on_level = 0.0;   //!< m
    double m_off_level = 0.0;  //!< m
    bool m_on = true;          //!< off at the start with on and off levels
    std::vector<double> m_outage;  //!< spans out of service, s: start, end, ...
    amrex::Real m_dry_depth = amrex::Real(0.0);
    double m_cell_area = 0.0;  //!< m2
    bool m_bed_known = false;  //!< the bed of the two cells is read (first step)
    double m_bed_intake = 0.0;  //!< m
    double m_bed_outlet = 0.0;  //!< m
    double m_pumped = 0.0;          //!< volume taken at the intake, m3
    double m_pumped_carry = 0.0;    //!< rounding carried in the sum m_pumped
    double m_returned = 0.0;        //!< volume added at the outlet, m3
    double m_returned_carry = 0.0;  //!< rounding carried in the sum m_returned
    double m_carry_intake = 0.0;  //!< depth asked for and not yet taken (rounding), m
    double m_carry_outlet = 0.0;  //!< depth taken and not yet added (rounding), m
    //! name:i:j:out or name:i:j:io:jo, in the checkpoint; a restart with
    //! other cells stops.
    std::vector<std::string> m_words;
};

/**
 * The column returned_<name> of a pump with an outlet: the volume the pump
 * has added at its outlet. The pump itself does the step (Pump::apply); this
 * source changes nothing and keeps nothing. `pump` must outlive it.
 */
class PumpReturn : public Source
{
public:
    explicit PumpReturn (const Pump& pump) : m_pump(pump) {}

    [[nodiscard]] std::string name () const override { return m_pump.name() + "_return"; }
    void apply (amrex::MultiFab& /*state*/, const SourceContext& /*ctx*/,
                amrex::Real /*dt*/) override {}
    [[nodiscard]] std::string balance_name () const override
    {
        return "returned_" + m_pump.pump_name();
    }
    //! The volume added at the outlet, m3, on the I/O rank and 0 on the others.
    [[nodiscard]] double balance_volume () const override;

private:
    const Pump& m_pump;
};

} // namespace flume

#endif
