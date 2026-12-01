#include "FLUME_Culverts.H"
#include "FLUME_CellExchange.H"
#include "FLUME_Gauges.H"
#include "FLUME_State.H"
#include "FLUME_WaterBalance.H"

#include <AMReX.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <sstream>

namespace flume {

double
culvert_discharge (double head, double tail, double width, double height, double coefficient,
                   double gravity)
{
    if (!(head > 0.0)) { return 0.0; }
    const double y = std::min(std::max(tail, 2.0 * head / 3.0), height);
    const double drop = head - std::max(tail, y);
    if (!(drop > 0.0)) { return 0.0; }
    return coefficient * width * y * std::sqrt(2.0 * gravity * drop);
}

Culvert::Culvert (const CulvertSpec& spec, const amrex::Geometry& geom,
                  const amrex::MultiFab* buildings, amrex::Real dry_depth, amrex::Real gravity)
    : m_name(spec.name), m_cell{gauge_cell(spec.end1, geom), gauge_cell(spec.end2, geom)},
      m_width(static_cast<double>(spec.width)), m_height(static_cast<double>(spec.height)),
      m_invert(static_cast<double>(spec.invert)),
      m_coefficient(static_cast<double>(spec.coefficient)), m_flap_gate(spec.flap_gate == 1),
      m_gravity(static_cast<double>(gravity)), m_dry_depth(dry_depth),
      m_cell_area(cell_area(geom))
{
    const std::string key = "flume.culverts." + m_name + ".";
    if (m_cell[0] == m_cell[1]) {
        amrex::Abort(key + "end2 is in the cell of " + key + "end1, ("
                     + std::to_string(m_cell[0][0]) + ", " + std::to_string(m_cell[0][1])
                     + "): a culvert joins two cells");
    }
    if (buildings != nullptr) {
        amrex::Real b[2] = {local_cell_value(*buildings, m_cell[0], 0),
                            local_cell_value(*buildings, m_cell[1], 0)};
        amrex::ParallelDescriptor::ReduceRealSum(b, 2);
        for (int e = 0; e < 2; ++e) {
            if (b[e] > amrex::Real(0.0)) {
                amrex::Abort(key + (e == 0 ? "end1" : "end2") + " puts culvert " + m_name
                             + " in a building cell (" + std::to_string(m_cell[e][0]) + ", "
                             + std::to_string(m_cell[e][1]) + ") (flume.buildings.file)");
            }
        }
    }

    std::ostringstream w;
    w << m_name << ':' << m_cell[0][0] << ':' << m_cell[0][1] << ':' << m_cell[1][0] << ':'
      << m_cell[1][1];
    m_words.push_back(w.str());

    // The numbers to the digits amrex::Real holds, as for the pumps.
    std::ostringstream msg;
    msg << std::setprecision(std::numeric_limits<amrex::Real>::digits10);
    msg << "FLUME: culvert " << m_name << ": " << spec.width << " m wide, " << spec.height
        << " m high, floor at " << spec.invert << " m, coefficient " << spec.coefficient
        << ", between cell (" << m_cell[0][0] << ", " << m_cell[0][1] << "), at ("
        << spec.end1[0] << ", " << spec.end1[1] << ") m, and cell (" << m_cell[1][0] << ", "
        << m_cell[1][1] << "), at (" << spec.end2[0] << ", " << spec.end2[1] << ") m";
    if (m_flap_gate) { msg << ", flap gate at the second end: from the first to the second only"; }
    amrex::Print() << msg.str() << "\n";
}

void
Culvert::apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real /*dt*/)
{
    // The bed of the two cells does not change: read once, on every rank.
    if (!m_bed_known) {
        amrex::Real z[2] = {local_cell_value(ctx.bed, m_cell[0], 0),
                            local_cell_value(ctx.bed, m_cell[1], 0)};
        amrex::ParallelDescriptor::ReduceRealSum(z, 2);
        m_bed[0] = static_cast<double>(z[0]);
        m_bed[1] = static_cast<double>(z[1]);
        m_bed_known = true;
        // A floor below the bed of a cell would take water the cell cannot
        // give at that level. Most likely a depth given for an elevation.
        for (int e = 0; e < 2; ++e) {
            if (m_invert < m_bed[e]) {
                std::ostringstream msg;
                msg << std::setprecision(std::numeric_limits<amrex::Real>::digits10)
                    << "flume.culverts." << m_name << ".invert must be at or above the bed of"
                    << " the cell of end" << e + 1 << ", (" << m_cell[e][0] << ", "
                    << m_cell[e][1] << "), " << m_bed[e]
                    << " m: it is the elevation of the floor of the barrel, not a depth; it is "
                    << m_invert;
                amrex::Abort(msg.str());
            }
        }
    }
    // The depths of the two cells, on every rank: all that follows is the
    // same arithmetic on each.
    amrex::Real d[2] = {local_cell_value(state, m_cell[0], State::h),
                        local_cell_value(state, m_cell[1], State::h)};
    amrex::ParallelDescriptor::ReduceRealSum(d, 2);
    const double level[2] = {m_bed[0] + static_cast<double>(d[0]),
                             m_bed[1] + static_cast<double>(d[1])};

    // From the higher surface to the lower; equal levels move nothing.
    const int from = (level[0] >= level[1]) ? 0 : 1;
    const int to = 1 - from;
    // What a flow the other way left to take is not owed.
    if (from != m_from) { m_carry_take = 0.0; }
    m_from = from;
    // A flap gate at the second end shuts when that side is the higher
    // (the line above has cleared what a flow from the first end left).
    if (m_flap_gate && from == 1) { return; }
    const double head = level[from] - m_invert;
    const double q = culvert_discharge(head, level[to] - m_invert, m_width, m_height,
                                       m_coefficient, m_gravity);
    const amrex::Real h_from = d[from];
    // A depth that is not a number gives nothing: check_state stops the run
    // at the next step.
    if (!(q > 0.0) || !(h_from > amrex::Real(0.0))) {
        m_carry_take = 0.0;
        return;
    }

    // The ends of the step in double precision, as for the pumps. The depth
    // to take, with what the last steps rounded away: no more than brings
    // the higher surface to the floor of the barrel or the two surfaces
    // level, and no more than the cell holds.
    const double dt = ctx.time_end - ctx.time;
    const double limit = std::min(head, 0.5 * (level[from] - level[to]));
    double want = q * dt / m_cell_area + m_carry_take;
    const bool limited = !(want < limit);
    if (limited) { want = limit; }
    auto loss = static_cast<amrex::Real>(want);
    if (!(loss > amrex::Real(0.0))) { loss = amrex::Real(0.0); }
    const bool all = !(loss < h_from);
    if (all) { loss = h_from; }
    const amrex::Real h_new = h_from - loss;
    // Exact: h_new is between 0 and h_from.
    const double removed = static_cast<double>(h_from) - static_cast<double>(h_new);
    m_carry_take = (limited || all) ? 0.0 : want - removed;
    if (!(removed > 0.0)) { return; }
    set_intake_depth(state, m_cell[from], h_new, m_dry_depth);
    compensated_add(m_gained[from], m_gained_carry[from], -volume(m_cell_area, removed));

    // The lower cell gains the depth the higher one lost, with a compensated
    // sum, as the outlet of a pump: a negative rest waits while the cell
    // holds less.
    const double y = removed + m_owed[to];
    const amrex::Real h_to = d[to];
    const amrex::Real h_up = h_to + static_cast<amrex::Real>(y);
    if (!(h_up >= amrex::Real(0.0))) {
        m_owed[to] = y;
        return;
    }
    const double added = static_cast<double>(h_up) - static_cast<double>(h_to);
    m_owed[to] = y - added;
    if (added != 0.0) {
        set_outlet_depth(state, m_cell[to], h_up);
        compensated_add(m_gained[to], m_gained_carry[to], volume(m_cell_area, added));
    }
}

double
Culvert::balance_volume () const
{
    return amrex::ParallelDescriptor::IOProcessor() ? m_gained[0] : 0.0;
}

void
Culvert::write_checkpoint (CheckpointWriter& chk) const
{
    chk.put_words(name() + "_cells", m_words);
    chk.put_ints(name() + "/from", {static_cast<std::int64_t>(m_from)});
    chk.put(name() + "/sums", {m_gained[0], m_gained_carry[0], m_gained[1], m_gained_carry[1],
                               m_owed[0], m_owed[1], m_carry_take});
}

void
Culvert::read_checkpoint (const CheckpointReader& chk)
{
    // The totals belong to the cells of the culvert.
    const std::vector<std::string> was = chk.get_words(name() + "_cells");
    if (was != m_words) {
        chk.fail("its culvert " + (was.empty() ? std::string("(none)") : was[0])
                 + " differs from that of the inputs (" + m_words[0]
                 + "): name:i:j of the first end, then i:j of the second, from"
                   " flume.culverts." + m_name + ".end1 and .end2");
    }
    m_from = static_cast<int>(chk.get_ints(name() + "/from", 1)[0]);
    const std::vector<double> v = chk.get(name() + "/sums", 7);
    m_gained[0] = v[0];
    m_gained_carry[0] = v[1];
    m_gained[1] = v[2];
    m_gained_carry[1] = v[3];
    m_owed[0] = v[4];
    m_owed[1] = v[5];
    m_carry_take = v[6];
}

double
CulvertEnd2::balance_volume () const
{
    return amrex::ParallelDescriptor::IOProcessor() ? m_culvert.gained(1) : 0.0;
}

} // namespace flume
