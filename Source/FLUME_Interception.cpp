#include "FLUME_Interception.H"
#include "FLUME_Burn.H"
#include "FLUME_CellParameter.H"
#include "FLUME_WaterBalance.H"

#include <AMReX_GpuDevice.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_Print.H>

#include <limits>

namespace flume {

Interception::Interception (const Inputs& in, const amrex::Geometry& geom,
                            const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
                            const Burn* burn)
    : m_capacity(ba, dm, 1, 0), m_stored(ba, dm, 1, 0), m_stored_carry(ba, dm, 1, 0),
      m_cell_area(cell_area(geom))
{
    const std::string c = fill_cell_parameter(m_capacity, in.interception_capacity,
                                              "interception.capacity", geom, amrex::Real(0.0),
                                              true, std::numeric_limits<amrex::Real>::infinity(),
                                              false, ">= 0 (mm)");
    m_capacity.mult(amrex::Real(1.0e-3));  // mm to m
    m_stored.setVal(amrex::Real(0.0));
    m_stored_carry.setVal(amrex::Real(0.0));
    amrex::Print() << "FLUME: interception: capacity " << c << " mm\n";
    if (burn != nullptr) { burn->scale(m_capacity, Burn::canopy); }
}

void
Interception::take (amrex::MultiFab& rain)
{
    intercept_rain(rain, m_capacity, m_stored, m_stored_carry);
}

double
Interception::balance_volume () const
{
    return -(volume(m_cell_area, local_sum(m_stored))
             + volume(m_cell_area, local_sum(m_stored_carry)));
}

void
Interception::write_checkpoint (CheckpointWriter& chk) const
{
    chk.put_multifab(name() + "_depth", m_stored);
    chk.put_multifab(name() + "_depth_carry", m_stored_carry);
}

void
Interception::read_checkpoint (const CheckpointReader& chk)
{
    chk.get_multifab(name() + "_depth", m_stored);
    chk.get_multifab(name() + "_depth_carry", m_stored_carry);
}

void
intercept_rain (amrex::MultiFab& rain, const amrex::MultiFab& capacity, amrex::MultiFab& stored,
                amrex::MultiFab& stored_carry)
{
    const auto& r = rain.arrays();
    const auto& cc = capacity.const_arrays();
    const auto& ss = stored.arrays();
    const auto& sc = stored_carry.arrays();
    // Each cell reads and writes only itself.
    amrex::ParallelFor(rain,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const amrex::Real dr = r[box_no](i, j, k);
            const amrex::Real s = ss[box_no](i, j, k);
            const amrex::Real room = cc[box_no](i, j, k) - s;
            // No rain (or a correction of the host's rain below 0, which the
            // rain source holds back), a rain that is not finite (left for
            // the check of the state), no canopy or a full store.
            if (!(dr > amrex::Real(0.0)) || !(room > amrex::Real(0.0))) { return; }
            if (dr <= room) {
                // All the rain of the step. S is a compensated sum, as the
                // depth in add_rain_depth: the rain of a step can be below
                // the rounding of S.
                const amrex::Real y = dr + sc[box_no](i, j, k);
                const amrex::Real s_new = s + y;
                sc[box_no](i, j, k) = y - (s_new - s);
                ss[box_no](i, j, k) = s_new;
                r[box_no](i, j, k) = amrex::Real(0.0);
            } else {
                // The step that fills the store: the store takes `room` and
                // the rest falls through. What the two roundings (of the
                // throughfall and of the store) leave goes to the carry.
                const amrex::Real through = dr - room;
                const amrex::Real s_new = s + room;
                sc[box_no](i, j, k) += ((dr - through) - room) + (room - (s_new - s));
                ss[box_no](i, j, k) = s_new;
                r[box_no](i, j, k) = through;
            }
        });
    amrex::Gpu::streamSynchronize();
}

} // namespace flume
