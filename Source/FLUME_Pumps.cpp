#include "FLUME_Pumps.H"
#include "FLUME_Gauges.H"
#include "FLUME_State.H"
#include "FLUME_TimeTable.H"
#include "FLUME_WaterBalance.H"

#include <AMReX.H>
#include <AMReX_Box.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>
#include <AMReX_Reduce.H>

#include <algorithm>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <sstream>

namespace flume {

namespace {

//! Component `comp` of `a` in the cell `iv` when a box of this rank holds
//! the cell, else 0. No MPI reduction: the sum over the ranks is the value.
amrex::Real
local_cell_value (const amrex::MultiFab& a, const amrex::IntVect& iv, int comp)
{
    amrex::ReduceOps<amrex::ReduceOpSum> op;
    amrex::ReduceData<amrex::Real> data(op);
    for (amrex::MFIter mfi(a); mfi.isValid(); ++mfi) {
        if (!mfi.validbox().contains(iv)) { continue; }
        const auto& arr = a.const_array(mfi);
        op.eval(amrex::Box(iv, iv), data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> amrex::GpuTuple<amrex::Real>
            {
                return {arr(i, j, k, comp)};
            });
    }
    return amrex::get<0>(data.value(op));
}

//! Set the depth of the intake cell `iv` to `h_new` (at most the depth it
//! has, which is above 0) on the rank that holds it. The discharge keeps the
//! velocity, and a cell left at or below `dry_depth` holds none, as
//! remove_water.
void
set_intake_depth (amrex::MultiFab& state, const amrex::IntVect& iv, amrex::Real h_new,
                  amrex::Real dry_depth)
{
    for (amrex::MFIter mfi(state); mfi.isValid(); ++mfi) {
        if (!mfi.validbox().contains(iv)) { continue; }
        const auto& s = state.array(mfi);
        amrex::ParallelFor(amrex::Box(iv, iv), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real h = s(i, j, k, State::h);
            s(i, j, k, State::h) = h_new;
            if (h_new > dry_depth) {
                const amrex::Real r = h_new / h;
                s(i, j, k, State::hu) *= r;
                s(i, j, k, State::hv) *= r;
            } else {
                s(i, j, k, State::hu) = amrex::Real(0.0);
                s(i, j, k, State::hv) = amrex::Real(0.0);
            }
        });
    }
}

//! Set the depth of the outlet cell `iv` to `h_new` on the rank that holds
//! it. The discharge is not changed: the water enters with no momentum.
void
set_outlet_depth (amrex::MultiFab& state, const amrex::IntVect& iv, amrex::Real h_new)
{
    for (amrex::MFIter mfi(state); mfi.isValid(); ++mfi) {
        if (!mfi.validbox().contains(iv)) { continue; }
        const auto& s = state.array(mfi);
        amrex::ParallelFor(amrex::Box(iv, iv), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            s(i, j, k, State::h) = h_new;
        });
    }
}

} // namespace

double
pump_curve_value (const std::vector<double>& h, const std::vector<double>& q, double head)
{
    if (!(head > h.front())) { return q.front(); }
    if (!(head < h.back())) { return q.back(); }
    // The first entry above `head`: 1 to size - 1.
    const auto n = static_cast<std::size_t>(std::upper_bound(h.begin(), h.end(), head)
                                            - h.begin());
    const double w = (head - h[n - 1]) / (h[n] - h[n - 1]);
    return q[n - 1] + w * (q[n] - q[n - 1]);
}

Pump::Pump (const PumpSpec& spec, const amrex::Geometry& geom, const amrex::MultiFab* buildings,
            amrex::Real dry_depth)
    : m_name(spec.name), m_intake(gauge_cell(spec.intake, geom)),
      m_outlet(spec.has_outlet ? gauge_cell(spec.outlet, geom) : amrex::IntVect(0, 0, 0)),
      m_has_outlet(spec.has_outlet), m_rate(static_cast<double>(spec.rate)),
      m_switched(spec.switched), m_on_level(static_cast<double>(spec.on_level)),
      m_off_level(static_cast<double>(spec.off_level)), m_on(!spec.switched),
      m_dry_depth(dry_depth), m_cell_area(cell_area(geom))
{
    const std::string key = "flume.pumps." + m_name + ".";
    if (m_has_outlet && m_outlet == m_intake) {
        amrex::Abort(key + "outlet is in the cell of " + key + "intake, ("
                     + std::to_string(m_intake[0]) + ", " + std::to_string(m_intake[1])
                     + "): a pump moves water from one cell to another");
    }
    if (buildings != nullptr) {
        amrex::Real b[2] = {local_cell_value(*buildings, m_intake, 0), amrex::Real(0.0)};
        if (m_has_outlet) { b[1] = local_cell_value(*buildings, m_outlet, 0); }
        amrex::ParallelDescriptor::ReduceRealSum(b, 2);
        for (int n = 0; n < 2; ++n) {
            if (b[n] > amrex::Real(0.0)) {
                const amrex::IntVect& iv = (n == 0) ? m_intake : m_outlet;
                amrex::Abort(key + (n == 0 ? "intake" : "outlet") + " puts pump " + m_name
                             + " in a building cell (" + std::to_string(iv[0]) + ", "
                             + std::to_string(iv[1]) + ") (flume.buildings.file)");
            }
        }
    }
    m_rate_max = m_rate;
    if (!spec.file.empty()) {
        read_table(key + "file", spec.file, "level difference", "m", "discharge", "m3/s",
                   m_curve_h, m_curve_q);
        for (std::size_t n = 1; n < m_curve_q.size(); ++n) {
            if (m_curve_q[n] > m_curve_q[n - 1]) {
                std::ostringstream msg;
                msg << std::setprecision(17) << key << "file (" << spec.file
                    << "): the discharge must not increase with the level difference: entry "
                    << n + 1 << " (" << m_curve_q[n] << " m3/s at " << m_curve_h[n]
                    << " m) is above entry " << n << " (" << m_curve_q[n - 1] << " m3/s at "
                    << m_curve_h[n - 1] << " m)";
                amrex::Abort(msg.str());
            }
        }
        m_rate_max = m_curve_q.front();
    }

    std::ostringstream w;
    w << m_name << ':' << m_intake[0] << ':' << m_intake[1];
    if (m_has_outlet) {
        w << ':' << m_outlet[0] << ':' << m_outlet[1];
    } else {
        w << ":out";
    }
    m_words.push_back(w.str());

    // The coordinates to the digits amrex::Real holds, as for the inflows.
    std::ostringstream msg;
    msg << std::setprecision(std::numeric_limits<amrex::Real>::digits10);
    msg << "FLUME: pump " << m_name << ": ";
    if (m_curve_h.empty()) {
        msg << m_rate << " m3/s";
    } else {
        msg << "curve from " << spec.file << ", " << m_curve_h.size() << " entries, up to "
            << m_rate_max << " m3/s";
    }
    msg << " from cell (" << m_intake[0] << ", " << m_intake[1] << "), at (" << spec.intake[0]
        << ", " << spec.intake[1] << ") m, ";
    if (m_has_outlet) {
        msg << "to cell (" << m_outlet[0] << ", " << m_outlet[1] << "), at (" << spec.outlet[0]
            << ", " << spec.outlet[1] << ") m";
    } else {
        msg << "out of the domain";
    }
    if (m_switched) {
        msg << "; on at " << spec.on_level << " m, off at " << spec.off_level
            << " m at the intake";
    }
    amrex::Print() << msg.str() << "\n";
}

void
Pump::apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real /*dt*/)
{
    // The bed of the two cells does not change: read once, on every rank.
    if (!m_bed_known) {
        amrex::Real z[2] = {local_cell_value(ctx.bed, m_intake, 0), amrex::Real(0.0)};
        if (m_has_outlet) { z[1] = local_cell_value(ctx.bed, m_outlet, 0); }
        amrex::ParallelDescriptor::ReduceRealSum(z, 2);
        m_bed_intake = static_cast<double>(z[0]);
        m_bed_outlet = static_cast<double>(z[1]);
        m_bed_known = true;
        // A level below the bed of the intake cell is never met: the pump
        // would not stop. Most likely a depth given for an elevation.
        if (m_switched && m_off_level < m_bed_intake) {
            std::ostringstream msg;
            msg << std::setprecision(std::numeric_limits<amrex::Real>::digits10)
                << "flume.pumps." << m_name << ".off_level must be at or above the bed of the"
                << " intake cell (" << m_intake[0] << ", " << m_intake[1] << "), " << m_bed_intake
                << " m: the on and off levels are surface elevations, not depths; it is "
                << m_off_level;
            amrex::Abort(msg.str());
        }
    }
    // The depths of the two cells, on every rank: all that follows is the
    // same arithmetic on each.
    amrex::Real d[2] = {local_cell_value(state, m_intake, State::h), amrex::Real(0.0)};
    if (m_has_outlet) { d[1] = local_cell_value(state, m_outlet, State::h); }
    amrex::ParallelDescriptor::ReduceRealSum(d, 2);
    const amrex::Real h_in = d[0];
    const amrex::Real h_out = d[1];

    const double level = m_bed_intake + static_cast<double>(h_in);
    if (m_switched) {
        const bool was = m_on;
        if (was) {
            if (level <= m_off_level) { m_on = false; }
        } else {
            if (level >= m_on_level) { m_on = true; }
        }
        if (m_on != was) {
            std::ostringstream msg;
            msg << std::setprecision(std::numeric_limits<double>::max_digits10)
                << "FLUME: pump " << m_name << ": " << (m_on ? "on" : "off") << " at "
                << ctx.time_end << " s, level " << level << " m\n";
            amrex::Print() << msg.str();
        }
    }
    if (!m_on) { return; }

    // The ends of the step in double precision, as for the inflows.
    const double dt = ctx.time_end - ctx.time;
    double q = m_rate;
    if (!m_curve_h.empty()) {
        const double head = (m_bed_outlet + static_cast<double>(h_out)) - level;
        q = pump_curve_value(m_curve_h, m_curve_q, head);
    }

    // The depth to take, with what the last steps rounded away; no more
    // than the cell holds. Water the cell does not hold is not owed.
    // A cell with no depth above 0 (or a depth that is not a number, which
    // check_state stops at the next step) gives nothing.
    double removed = 0.0;
    if (h_in > amrex::Real(0.0)) {
        const double want = q * dt / m_cell_area + m_carry_intake;
        auto loss = static_cast<amrex::Real>(want);
        if (!(loss > amrex::Real(0.0))) { loss = amrex::Real(0.0); }
        const bool all = !(loss < h_in);
        if (all) { loss = h_in; }
        const amrex::Real h_new = h_in - loss;
        // Exact: h_new is between 0 and h_in.
        removed = static_cast<double>(h_in) - static_cast<double>(h_new);
        m_carry_intake = all ? 0.0 : want - removed;
        if (removed > 0.0) {
            set_intake_depth(state, m_intake, h_new, m_dry_depth);
            compensated_add(m_pumped, m_pumped_carry, volume(m_cell_area, removed));
        }
    } else {
        m_carry_intake = 0.0;
    }
    if (!m_has_outlet) { return; }

    // The outlet gains the depth the intake lost, with a compensated sum: a
    // negative rest waits while the cell holds less. `added` is the gain of
    // the cell rounded to double, so the column follows the cell to half an
    // ulp of the depth added in a step, and can fall by that in a step that
    // only settles the rest.
    const double y = removed + m_carry_outlet;
    const amrex::Real h_up = h_out + static_cast<amrex::Real>(y);
    if (!(h_up >= amrex::Real(0.0))) {
        m_carry_outlet = y;
        return;
    }
    const double added = static_cast<double>(h_up) - static_cast<double>(h_out);
    m_carry_outlet = y - added;
    if (added != 0.0) {
        set_outlet_depth(state, m_outlet, h_up);
        compensated_add(m_returned, m_returned_carry, volume(m_cell_area, added));
    }
}

double
Pump::balance_volume () const
{
    // -0.0 on the other ranks: the sum over the ranks is then -m_pumped to
    // the sign of a zero, and the column reads 0, not -0, on any rank count.
    return amrex::ParallelDescriptor::IOProcessor() ? -m_pumped : -0.0;
}

double
Pump::max_depth_rate (double /*t0*/, double /*t1*/) const
{
    return m_has_outlet ? m_rate_max / m_cell_area : 0.0;
}

bool
Pump::depth_rate_needs_water () const
{
    return true;
}

void
Pump::write_checkpoint (CheckpointWriter& chk) const
{
    chk.put_words(name() + "_cells", m_words);
    chk.put_ints(name() + "/on", {static_cast<std::int64_t>(m_on ? 1 : 0),
                                  static_cast<std::int64_t>(m_switched ? 1 : 0)});
    chk.put(name() + "/sums", {m_pumped, m_pumped_carry, m_returned, m_returned_carry,
                               m_carry_intake, m_carry_outlet});
}

void
Pump::read_checkpoint (const CheckpointReader& chk)
{
    // The totals and the state belong to the cells of the pump.
    const std::vector<std::string> was = chk.get_words(name() + "_cells");
    if (was != m_words) {
        chk.fail("its pump " + (was.empty() ? std::string("(none)") : was[0])
                 + " differs from that of the inputs (" + m_words[0]
                 + "): name:i:j of the intake, then i:j of the outlet or \"out\", from"
                   " flume.pumps." + m_name + ".intake and .outlet");
    }
    // A pump without on and off levels is on, whatever the checkpoint holds.
    // A pump that had none and has them now is off, as at the start of a run:
    // the checkpoint holds no state of the switch.
    const std::vector<std::int64_t> was_on = chk.get_ints(name() + "/on", 2);
    if (m_switched) {
        m_on = (was_on[1] != 0) && (was_on[0] != 0);
        amrex::Print() << "FLUME: pump " << m_name << ": " << (m_on ? "on" : "off")
                       << " at the restart"
                       << (was_on[1] != 0 ? "" : " (the checkpoint has no on and off levels)")
                       << "\n";
    }
    const std::vector<double> v = chk.get(name() + "/sums", 6);
    m_pumped = v[0];
    m_pumped_carry = v[1];
    m_returned = v[2];
    m_returned_carry = v[3];
    m_carry_intake = v[4];
    m_carry_outlet = v[5];
}

double
PumpReturn::balance_volume () const
{
    return amrex::ParallelDescriptor::IOProcessor() ? m_pump.returned() : 0.0;
}

} // namespace flume
