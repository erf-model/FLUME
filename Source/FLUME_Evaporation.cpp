#include "FLUME_Evaporation.H"
#include "FLUME_Forcing.H"
#include "FLUME_RemoveWater.H"
#include "FLUME_State.H"
#include "FLUME_WaterBalance.H"

#include <AMReX_GpuDevice.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <utility>

namespace flume {

namespace {

//! The table of the inputs, in m/s: one entry for flume.evaporation.rate,
//! or the file of flume.evaporation.file. Prints what it is.
TimeTable
evaporation_table (const Inputs& in)
{
    if (in.evaporation_file.empty()) {
        amrex::Print() << "FLUME: evaporation: constant, " << in.evaporation_rate << " mm/h\n";
        return TimeTable(std::vector<double>{0.0},
                         std::vector<double>{in.evaporation_rate * mm_per_h},
                         RainInterpolation::step);
    }
    std::vector<double> time;
    std::vector<double> rate;
    read_time_table("flume.evaporation.file", in.evaporation_file, "rate of evaporation", "mm/h",
                    time, rate);
    const double r_max = *std::max_element(rate.begin(), rate.end());
    if (time.front() > 0.0 && rate.front() > 0.0) {
        amrex::Print() << "FLUME: evaporation: note: the first time of " << in.evaporation_file
                       << " is " << time.front() << " s; its rate, " << rate.front()
                       << " mm/h, acts from the start of the run (a line \"0 0\" first"
                          " starts the evaporation at " << time.front() << " s)\n";
    }
    for (auto& r : rate) { r *= mm_per_h; }
    const bool linear = in.evaporation_interpolation == RainInterpolation::linear;
    amrex::Print() << "FLUME: evaporation: table from " << in.evaporation_file << ", "
                   << (linear ? "linear" : "step") << " in time, up to " << r_max << " mm/h\n";
    return TimeTable(std::move(time), std::move(rate), in.evaporation_interpolation);
}

} // namespace

Evaporation::Evaporation (const Inputs& in, const amrex::Geometry& geom,
                          const amrex::BoxArray& ba, const amrex::DistributionMapping& dm)
    : m_table(evaporation_table(in)), m_evaporated(ba, dm, 1, 0), m_evaporated_carry(ba, dm, 1, 0),
      m_pending(ba, dm, 1, 0), m_dry_depth(in.dry_depth), m_cell_area(cell_area(geom))
{
    m_evaporated.setVal(amrex::Real(0.0));
    m_evaporated_carry.setVal(amrex::Real(0.0));
    m_pending.setVal(amrex::Real(0.0));
    if (in.sw_depletion_fraction) {
        m_unmet.define(ba, dm, 1, 0);
        m_unmet.setVal(amrex::Real(0.0));
    }
}

void
Evaporation::apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real /*dt*/)
{
    // The ends of the step in double precision, as the rain (Rain::apply).
    const double depth = m_table.integral(ctx.time_end) - m_table.integral(ctx.time);
    apply_evaporation(state, static_cast<amrex::Real>(depth), m_evaporated, m_evaporated_carry,
                      m_pending, m_dry_depth, m_unmet.ok() ? &m_unmet : nullptr);
}

double
Evaporation::balance_volume () const
{
    return -(volume(m_cell_area, local_sum(m_evaporated))
             + volume(m_cell_area, local_sum(m_evaporated_carry)));
}

void
Evaporation::write_checkpoint (CheckpointWriter& chk) const
{
    chk.put_multifab(name() + "_depth", m_evaporated);
    chk.put_multifab(name() + "_depth_carry", m_evaporated_carry);
    chk.put_multifab(name() + "_pending", m_pending);
}

void
Evaporation::read_checkpoint (const CheckpointReader& chk)
{
    chk.get_multifab(name() + "_depth", m_evaporated);
    chk.get_multifab(name() + "_depth_carry", m_evaporated_carry);
    chk.get_multifab(name() + "_pending", m_pending);
}

void
apply_evaporation (amrex::MultiFab& state, amrex::Real depth, amrex::MultiFab& evaporated,
                   amrex::MultiFab& evaporated_carry, amrex::MultiFab& pending,
                   amrex::Real dry_depth, amrex::MultiFab* unmet)
{
    const auto& s = state.arrays();
    const auto& ee = evaporated.arrays();
    const auto& ec = evaporated_carry.arrays();
    const auto& pp = pending.arrays();
    // Without `unmet` this points at `pending` and is not written: the
    // arrays of a kernel must exist.
    const bool keep = unmet != nullptr;
    const auto& uu = keep ? unmet->arrays() : pending.arrays();
    // Each cell reads and writes only itself.
    amrex::ParallelFor(state,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const auto& a = s[box_no];
            const amrex::Real h = a(i, j, k, State::h);
            const amrex::Real p = pp[box_no](i, j, k);
            // A wet cell that stays wet meets the whole demand.
            if (keep) { uu[box_no](i, j, k) = amrex::Real(0.0); }
            // No water, or a depth that is not finite (left for the check of
            // the state): the demand of the step is not kept. A pending
            // amount below 0 (a loss rounded up) waits.
            if (!(h > amrex::Real(0.0))) {
                if (keep) { uu[box_no](i, j, k) = amrex::max(depth, amrex::Real(0.0)); }
                if (p > amrex::Real(0.0)) { pp[box_no](i, j, k) = amrex::Real(0.0); }
                return;
            }
            // The demand: the step's and what earlier subtractions rounded
            // away. The demand of a step can be below the rounding of the
            // depth (single precision on deep water).
            const amrex::Real want = depth + p;
            if (!(want > amrex::Real(0.0))) {
                pp[box_no](i, j, k) = want;
                return;
            }
            if (want < h) {
                remove_water(a, ee[box_no](i, j, k), ec[box_no](i, j, k), i, j, k, h, want,
                             dry_depth);
                // remove_water took h - h_new as stored.
                pp[box_no](i, j, k) = want - (h - a(i, j, k, State::h));
            } else {
                // The cell dries: it loses what it holds, and no more.
                if (keep) { uu[box_no](i, j, k) = want - h; }
                remove_water(a, ee[box_no](i, j, k), ec[box_no](i, j, k), i, j, k, h, h,
                             dry_depth);
                pp[box_no](i, j, k) = amrex::Real(0.0);
            }
        });
    amrex::Gpu::streamSynchronize();
}

} // namespace flume
