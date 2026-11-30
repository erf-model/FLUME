#include "FLUME_WindReplay.H"

#include <AMReX_Print.H>

#include <utility>
#include <vector>

namespace flume {

WindReplay::WindReplay (std::string index_path, const amrex::Geometry& geom,
                        const amrex::BoxArray& ba, const amrex::DistributionMapping& dm)
    : m_index("flume.surge.wind_replay_file", std::move(index_path), 2, "ERF's wind",
              "pairs of grids of wind", "step of wind",
              "wind_replay"),
      m_geom(geom), m_ba(ba), m_dm(dm)
{
    amrex::Print() << "FLUME: surge: writing the wind of the host model for a replay to "
                   << m_index.index() << "\n";
}

std::string
WindReplay::who () const
{
    return "flume.surge.wind_replay_file: " + m_index.index();
}

void
WindReplay::write_zero () const
{
    amrex::MultiFab zero(m_ba, m_dm, 1, 0);
    zero.setVal(amrex::Real(0.0));
    // One grid for both components.
    write_esri_grid(zero, 0, m_geom, m_index.path(m_index.zero_names()[0]), 1.0, who());
}

void
WindReplay::start (double t)
{
    m_index.start(t, [this] { write_zero(); });
}

void
WindReplay::resume (const CheckpointReader& chk)
{
    m_index.resume(chk);
    // The grid of no wind, as the run before wrote it.
    write_zero();
}

void
WindReplay::record (const amrex::MultiFab& wind, double t0, double t1)
{
    AMREX_ASSERT(wind.boxArray() == m_ba && wind.DistributionMap() == m_dm);
    AMREX_ALWAYS_ASSERT(wind.nComp() >= 2);
    const std::vector<std::string> names = m_index.next_names();
    for (int c = 0; c < 2; ++c) {
        write_esri_grid(wind, c, m_geom, m_index.path(names[static_cast<std::size_t>(c)]), 1.0,
                        who());
    }
    m_index.add(t0, t1);
}

void
WindReplay::write_checkpoint (CheckpointWriter& chk) const
{
    m_index.write_checkpoint(chk);
}

} // namespace flume
