#include "FLUME_SoilEvaporation.H"
#include "FLUME_Checkpoint.H"

#include <AMReX_GpuDevice.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <limits>

namespace flume {

namespace {

//! One step of the layer of every cell (soil_evaporation_step): `unmet` is
//! the demand the surface left, m, `part` is 1 - p; adds the depth lost to
//! `total` (rounding carried in `total_carry`).
void
evaporate_soil (SoilWater& w, const amrex::MultiFab& unmet, double part, amrex::MultiFab& total,
                amrex::MultiFab& total_carry)
{
    const auto& ss = w.soil.arrays();
    const auto& sc = w.soil_carry.arrays();
    const auto& cc = w.capacity.const_arrays();
    const auto& vv = w.cover.const_arrays();
    const auto& uu = unmet.const_arrays();
    const auto& tt = total.arrays();
    const auto& tc = total_carry.arrays();
    // Each cell reads and writes only itself. In double precision, on the
    // layer with its carry.
    amrex::ParallelFor(w.soil,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const double s = static_cast<double>(ss[box_no](i, j, k))
                             + static_cast<double>(sc[box_no](i, j, k));
            // The layer is a depth over the whole cell; where it covers a
            // strip, only the demand of the strip acts on it.
            const double demand = static_cast<double>(uu[box_no](i, j, k))
                                  * static_cast<double>(vv[box_no](i, j, k));
            const double limit = part * static_cast<double>(cc[box_no](i, j, k));
            const double loss = soil_evaporation_step(s, limit, demand);
            if (!(loss > 0.0)) { return; }
            const double s1 = s - loss;
            const auto s_r = static_cast<amrex::Real>(s1);
            ss[box_no](i, j, k) = s_r;
            sc[box_no](i, j, k) = static_cast<amrex::Real>(s1 - static_cast<double>(s_r));
            const amrex::Real t0 = tt[box_no](i, j, k);
            const amrex::Real y = static_cast<amrex::Real>(loss) + tc[box_no](i, j, k);
            const amrex::Real t1 = t0 + y;
            tc[box_no](i, j, k) = y - (t1 - t0);
            tt[box_no](i, j, k) = t1;
        });
    amrex::Gpu::streamSynchronize();
}

} // namespace

SoilEvaporation::SoilEvaporation (amrex::Real depletion_fraction, const amrex::BoxArray& ba,
                                  const amrex::DistributionMapping& dm,
                                  const Evaporation& evaporation, SoilWater& soil)
    : m_evaporation(evaporation), m_soil(soil),
      m_part(1.0 - static_cast<double>(depletion_fraction)), m_evaporated(ba, dm, 1, 0),
      m_evaporated_carry(ba, dm, 1, 0)
{
    m_evaporated.setVal(amrex::Real(0.0));
    m_evaporated_carry.setVal(amrex::Real(0.0));
    // To the digits amrex::Real holds, as the curve number.
    amrex::Print().SetPrecision(std::min(10, std::numeric_limits<amrex::Real>::digits10))
        << "FLUME: soil evaporation: the soil layer meets the demand the surface water leaves,"
           " depletion fraction " << depletion_fraction << "\n";
}

void
SoilEvaporation::apply (amrex::MultiFab& /*state*/, const SourceContext& /*ctx*/,
                        amrex::Real /*dt*/)
{
    evaporate_soil(m_soil, m_evaporation.unmet(), m_part, m_evaporated, m_evaporated_carry);
}

void
SoilEvaporation::write_checkpoint (CheckpointWriter& chk) const
{
    chk.put_multifab(name() + "_depth", m_evaporated);
    chk.put_multifab(name() + "_depth_carry", m_evaporated_carry);
}

void
SoilEvaporation::read_checkpoint (const CheckpointReader& chk)
{
    chk.get_multifab(name() + "_depth", m_evaporated);
    chk.get_multifab(name() + "_depth_carry", m_evaporated_carry);
}

} // namespace flume
