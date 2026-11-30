#include "FLUME_RainReplay.H"

#include <AMReX_GpuContainers.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>

#include <utility>

namespace flume {

RainReplay::RainReplay (std::string index_path, const amrex::Geometry& geom,
                        const amrex::BoxArray& ba, const amrex::DistributionMapping& dm)
    : m_index("flume.rain.replay_file", std::move(index_path), 1, "the rain", "grids of rain",
              "step with rain", "rain_replay"),
      m_geom(geom), m_ba(ba), m_dm(dm), m_held(ba, dm, 1, 0)
{
    m_held.setVal(amrex::Real(0.0));
    amrex::Print() << "FLUME: rain: writing the rain of the host model for a replay to "
                   << m_index.index() << "\n";
}

void
RainReplay::write_zero () const
{
    amrex::MultiFab zero(m_ba, m_dm, 1, 0);
    zero.setVal(amrex::Real(0.0));
    write_esri_grid(zero, 0, m_geom, m_index.path(m_index.zero_names()[0]), 1.0,
                    "flume.rain.replay_file: " + m_index.index());
}

void
RainReplay::start (double t)
{
    m_held.setVal(amrex::Real(0.0));
    m_index.start(t, [this] { write_zero(); });
}

void
RainReplay::resume (const CheckpointReader& chk)
{
    if (!chk.has("multifab/rain_replay_held")) {
        chk.fail("it was written without flume.rain.replay_file; a run that writes the rain"
                 " for a replay writes it from its start");
    }
    chk.get_multifab("rain_replay_held", m_held);
    m_index.resume(chk);
    // The grid of no rain, as the run before wrote it.
    write_zero();
}

void
RainReplay::record (const amrex::MultiFab& depth, double t0, double t1)
{
    AMREX_ASSERT(depth.boxArray() == m_ba && depth.DistributionMap() == m_dm);
    // contains_nan() is collective, so every rank stops.
    if (depth.contains_nan(0, 1)) {
        m_index.fail("the rain of the host step is not a number in a cell");
    }
    // What is written: the depth and what is held back, where it is above 0;
    // the rest is held back.
    amrex::MultiFab w(m_ba, m_dm, 1, 0);
    {
        const auto& d = depth.const_arrays();
        const auto& h = m_held.arrays();
        const auto& o = w.arrays();
        amrex::ParallelFor(w, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
        {
            const amrex::Real x = d[b](i, j, k) + h[b](i, j, k);
            o[b](i, j, k) = amrex::max(x, amrex::Real(0.0));
            h[b](i, j, k) = amrex::min(x, amrex::Real(0.0));
        });
        amrex::Gpu::streamSynchronize();
    }
    // max() is collective; a step of no rain adds no line.
    if (!(w.max(0) > amrex::Real(0.0))) { return; }

    // The rate in mm/h, in double: depth / (t1 - t0) * 3.6e6.
    const double scale = 3.6e6 / (t1 - t0);
    write_esri_grid(w, 0, m_geom, m_index.path(m_index.next_names()[0]), scale,
                    "flume.rain.replay_file: " + m_index.index());
    m_index.add(t0, t1);
}

void
RainReplay::write_checkpoint (CheckpointWriter& chk) const
{
    chk.put_multifab("rain_replay_held", m_held);
    m_index.write_checkpoint(chk);
}

} // namespace flume
