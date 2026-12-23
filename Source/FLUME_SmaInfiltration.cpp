#include "FLUME_SmaInfiltration.H"
#include "FLUME_CellParameter.H"
#include "FLUME_Forcing.H"
#include "FLUME_RemoveWater.H"
#include "FLUME_State.H"

#include <AMReX.H>
#include <AMReX_Algorithm.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_ParReduce.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>

#include <limits>
#include <string>
#include <utility>

namespace flume {

namespace {

//! The largest rate a = f_max / C a cell may have, 1/s, as the rates of the
//! soil stores (FLUME_SoilWater.cpp): every product of it with a step and a
//! depth in sma_step stays finite in both precisions.
constexpr double max_sma_rate = 1.0e30;

//! Replace f_max (mm/h) in `f` by a = f_max / C (1/s), with C (m) from
//! `capacity`; a = 0 where C = 0 and in the cells where `buildings` (may be
//! null) is above 0. Returns the numbers of cells, over all ranks, in
//! buildings and whose a is above max_sma_rate. A free function: nvcc does
//! not accept a device lambda in a constructor.
std::pair<amrex::Long, amrex::Long>
rate_from_max_rate (amrex::MultiFab& f, const amrex::MultiFab& capacity,
                    const amrex::MultiFab* buildings)
{
    const auto& ff = f.arrays();
    const auto& cc = capacity.const_arrays();
    // Without buildings this points at the capacity and is not read: the
    // arrays of a kernel must exist.
    const bool has_buildings = buildings != nullptr;
    const auto& bb = has_buildings ? buildings->const_arrays() : capacity.const_arrays();
    const double big = max_sma_rate;
    const double per_s = mm_per_h;
    auto r = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpSum, amrex::ReduceOpSum>{},
                              amrex::TypeList<amrex::Long, amrex::Long>{}, f, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            -> amrex::GpuTuple<amrex::Long, amrex::Long>
        {
            if (has_buildings && bb[box_no](i, j, k) > amrex::Real(0.0)) {
                ff[box_no](i, j, k) = amrex::Real(0.0);
                return {amrex::Long(1), amrex::Long(0)};
            }
            const double f_max = static_cast<double>(ff[box_no](i, j, k)) * per_s;  // m/s
            const double cap = static_cast<double>(cc[box_no](i, j, k));
            if (!(cap > 0.0)) {
                ff[box_no](i, j, k) = amrex::Real(0.0);
                return {amrex::Long(0), amrex::Long(0)};
            }
            // Whether a is at most `big`, decided without forming a rate
            // that is not: the divisor is at least the capacity that gives
            // `big` and at least the smallest normal double, so the
            // quotient is finite, also where the compiler divides before it
            // selects (FP traps on overflow and division by zero stay quiet).
            const double c_floor = f_max / big;
            const bool fits = c_floor <= cap;
            const double a = f_max / amrex::max(amrex::max(cap, c_floor),
                                                std::numeric_limits<double>::min());
            ff[box_no](i, j, k) = static_cast<amrex::Real>(a);
            return {amrex::Long(0), amrex::Long(fits ? 0 : 1)};
        });
    amrex::Long n[2] = {amrex::get<0>(r), amrex::get<1>(r)};
    amrex::ParallelDescriptor::ReduceLongSum(n, 2);
    return {n[0], n[1]};
}

} // namespace

SmaInfiltration::SmaInfiltration (const Inputs& in, const amrex::Geometry& geom,
                                  const amrex::BoxArray& ba,
                                  const amrex::DistributionMapping& dm,
                                  const amrex::MultiFab* buildings, SoilWater& soil)
    : Infiltration(ba, dm, geom, in.dry_depth), m_rate(ba, dm, 1, 0), m_soil(soil)
{
    const amrex::Real zero = amrex::Real(0.0);
    const amrex::Real inf = std::numeric_limits<amrex::Real>::infinity();
    const std::string f = fill_cell_parameter(m_rate, in.sma_max_rate,
                                              "infiltration.sma.max_rate", geom, zero, true,
                                              inf, false, ">= 0 (mm/h)");
    const auto [n_building, too_fast] = rate_from_max_rate(m_rate, m_soil.capacity, buildings);
    if (too_fast > 0) {
        amrex::Abort("flume.infiltration.sma.max_rate / flume.soil_water.capacity: "
                     + std::to_string(too_fast) + " cell(s) give a rate above 1e30 1/s "
                     "(the rate is too large for the capacity, which"
                     " flume.soil_water.valley_width lowers in valley cells)");
    }
    amrex::Print() << "FLUME: SMA infiltration: max rate " << f << " mm/h";
    if (n_building > 0) { amrex::Print() << "; " << n_building << " building cell(s) impervious"; }
    amrex::Print() << "\n";
}

void
SmaInfiltration::apply (amrex::MultiFab& state, const SourceContext& /*ctx*/, amrex::Real dt)
{
    apply_sma(state, m_rate, m_soil.capacity, m_soil.soil, m_soil.soil_carry, m_infiltrated,
              m_infiltrated_carry, m_dry_depth, dt);
}

void
SmaInfiltration::write_checkpoint (CheckpointWriter& chk) const
{
    Infiltration::write_checkpoint(chk);
    chk.put_multifab(name() + "_rate", m_rate);
}

void
SmaInfiltration::read_checkpoint (const CheckpointReader& chk)
{
    Infiltration::read_checkpoint(chk);
    // The rate of the checkpoint must be that of the inputs, cell by cell,
    // to the bit: with another the run would not be the run continued.
    amrex::MultiFab saved(m_rate.boxArray(), m_rate.DistributionMap(), 1, 0);
    chk.get_multifab(name() + "_rate", saved);
    amrex::MultiFab::Subtract(saved, m_rate, 0, 0, 1, 0);
    if (saved.norm0(0, 0) != amrex::Real(0.0)) {
        chk.fail("its infiltration rate (flume.infiltration.sma.max_rate over"
                 " flume.soil_water.capacity, which flume.soil_water.valley_width lowers"
                 " in valley cells) differs from that of the inputs");
    }
}

void
apply_sma (amrex::MultiFab& state, const amrex::MultiFab& rate, const amrex::MultiFab& capacity,
           amrex::MultiFab& soil, amrex::MultiFab& soil_carry, amrex::MultiFab& infiltrated,
           amrex::MultiFab& infiltrated_carry, amrex::Real dry_depth, amrex::Real dt)
{
    const auto& s = state.arrays();
    const auto& aa = rate.const_arrays();
    const auto& cc = capacity.const_arrays();
    const auto& sl = soil.arrays();
    const auto& sk = soil_carry.arrays();
    const auto& ff = infiltrated.arrays();
    const auto& fc = infiltrated_carry.arrays();
    // Each cell reads and writes only itself. In double precision.
    amrex::ParallelFor(state,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const auto& st = s[box_no];
            const amrex::Real h = st(i, j, k, State::h);
            const double w = static_cast<double>(h);
            const double a = static_cast<double>(aa[box_no](i, j, k));
            const double tau = static_cast<double>(dt);
            // No water, a depth that is not finite (left for the check of
            // the state), a cell that takes nothing, or no step.
            if (!(w > 0.0) || !(a > 0.0) || !(tau > 0.0)) { return; }
            const double room = static_cast<double>(cc[box_no](i, j, k))
                                - (static_cast<double>(sl[box_no](i, j, k))
                                   + static_cast<double>(sk[box_no](i, j, k)));
            if (!(room > 0.0)) { return; }
            const double df = sma_step(w, room, a, tau);
            if (!(df > 0.0)) { return; }
            // Never more than the water the cell holds: sma_step gives at
            // most w in exact arithmetic, so this guards against rounding
            // only. It also gives at most the room, in double; as a Real
            // the loss can round above it by half a rounding, so S can end
            // above C by that much, as with Green-Ampt (FLUME_SoilWater.H);
            // such a cell takes no more water.
            const amrex::Real loss = (df < w) ? static_cast<amrex::Real>(df) : h;
            const amrex::Real f_before = ff[box_no](i, j, k);
            const amrex::Real c_before = fc[box_no](i, j, k);
            remove_water(st, ff[box_no](i, j, k), fc[box_no](i, j, k), i, j, k, h, loss,
                         dry_depth);
            // The depth the state lost, as remove_water counted it, added
            // to S with its rounding carried (FLUME_SoilWater.H).
            const double t = static_cast<double>(sl[box_no](i, j, k))
                             + static_cast<double>(sk[box_no](i, j, k))
                             + (static_cast<double>(ff[box_no](i, j, k))
                                - static_cast<double>(f_before))
                             + (static_cast<double>(fc[box_no](i, j, k))
                                - static_cast<double>(c_before));
            const auto t_r = static_cast<amrex::Real>(t);
            sl[box_no](i, j, k) = t_r;
            sk[box_no](i, j, k) = static_cast<amrex::Real>(t - static_cast<double>(t_r));
        });
    amrex::Gpu::streamSynchronize();
}

} // namespace flume
