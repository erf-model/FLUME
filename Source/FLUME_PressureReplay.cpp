#include "FLUME_PressureReplay.H"
#include "FLUME_SurgeField.H"

#include <AMReX_Print.H>

#include <utility>
#include <vector>

namespace flume {

PressureReplay::PressureReplay (std::string index_path, const amrex::Geometry& geom,
                                const amrex::BoxArray& ba, const amrex::DistributionMapping& dm)
    : m_index("flume.surge.pressure_replay_file", std::move(index_path), 1, "ERF's air pressure",
              "grids of air pressure", "step of air pressure", "pressure_replay", "reference"),
      m_geom(geom), m_ba(ba), m_dm(dm)
{
    amrex::Print() << "FLUME: surge: writing the air pressure of the host model for a replay to "
                   << m_index.index() << "\n";
}

std::string
PressureReplay::who () const
{
    return "flume.surge.pressure_replay_file: " + m_index.index();
}

void
PressureReplay::write_reference () const
{
    amrex::MultiFab ref(m_ba, m_dm, 1, 0);
    ref.setVal(amrex::Real(surge_reference_pressure));
    write_esri_grid(ref, 0, m_geom, m_index.path(m_index.zero_names()[0]), 1.0, who());
}

void
PressureReplay::start (double t)
{
    m_index.start(t, [this] { write_reference(); });
}

void
PressureReplay::resume (const CheckpointReader& chk)
{
    m_index.resume(chk);
    // The grid of the reference pressure, as the run before wrote it.
    write_reference();
}

void
PressureReplay::record (const amrex::MultiFab& pressure, double t0, double t1)
{
    AMREX_ASSERT(pressure.boxArray() == m_ba && pressure.DistributionMap() == m_dm);
    const std::vector<std::string> names = m_index.next_names();
    write_esri_grid(pressure, 0, m_geom, m_index.path(names[0]), 1.0, who());
    m_index.add(t0, t1);
}

void
PressureReplay::write_checkpoint (CheckpointWriter& chk) const
{
    m_index.write_checkpoint(chk);
}

} // namespace flume
