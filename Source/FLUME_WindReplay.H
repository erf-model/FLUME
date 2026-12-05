#ifndef FLUME_WINDREPLAY_H_
#define FLUME_WINDREPLAY_H_

#include "FLUME_Checkpoint.H"
#include "FLUME_ReplayIndex.H"

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <string>

namespace flume {

/**
 * Writes the wind at 10 m that ERF hands over (flume.surge.erf_wind = 1,
 * HostWind) as wind grids (flume.surge.wind_grids, SurgeField), so that a
 * stand-alone run can read it back without ERF (flume.surge.wind_replay_file).
 *
 * The index file holds lines of a time in s and the names of two ESRI ASCII
 * grids of the wind in x and in y in m/s, in the index file's directory
 * (ReplayIndex). Each host step from t0 to t1 adds the line
 * "t0 <stem>_<n>_x.asc <stem>_<n>_y.asc", n counting the steps from 000001,
 * and the index always ends with the line "t <stem>_zero.asc <stem>_zero.asc",
 * no wind at the end of the last step (or at the start of the run); a run
 * that starts at t > 0 first writes the line of no wind at 0 s. Read with
 * flume.surge.interpolation = step, the wind grids give ERF's wind step by
 * step, and no wind after the last step.
 *
 * The wind is written with 17 significant digits. The grids are on the flood
 * grid, so the stand-alone run maps each one back to the same cells, and
 * gives the stress of the coupled run to round-off. The index is written in
 * place and the checkpoint holds its state (wind_replay_index,
 * wind_replay_close), as for RainReplay.
 */
class WindReplay
{
public:
    //! For the cells of `geom` (one box, the union of `ba`) in the boxes
    //! `ba` on the ranks `dm`, writing the index file `index_path`. Aborts,
    //! naming flume.surge.wind_replay_file, when the path does not end in a
    //! file name, or the name holds a blank or a '#'.
    WindReplay (std::string index_path, const amrex::Geometry& geom, const amrex::BoxArray& ba,
                const amrex::DistributionMapping& dm);

    //! A run that starts at time `t`, s: write the grid of no wind and an
    //! index of its closing line at `t`, after a line at 0 s when t > 0
    //! (ReplayIndex::start). Collective.
    void start (double t);

    //! A run that continues from the checkpoint `chk`: cut the index back to
    //! what the run had written when it wrote the checkpoint (ReplayIndex).
    //! Collective.
    void resume (const CheckpointReader& chk);

    //! The host step from `t0` to `t1` (s, t1 > t0) with the wind `wind`,
    //! m/s, on the cells of `ba` (components 0 and 1, valid cells): write its
    //! two grids and its line. Collective.
    void record (const amrex::MultiFab& wind, double t0, double t1);

    //! The state of the index. Collective.
    void write_checkpoint (CheckpointWriter& chk) const;

private:
    //! Write the grid of no wind. Collective.
    void write_zero () const;
    //! What a grid that cannot be written names.
    [[nodiscard]] std::string who () const;

    ReplayIndex m_index;
    amrex::Geometry m_geom;
    amrex::BoxArray m_ba;
    amrex::DistributionMapping m_dm;
};

} // namespace flume

#endif
