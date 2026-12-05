#ifndef FLUME_PRESSUREREPLAY_H_
#define FLUME_PRESSUREREPLAY_H_

#include "FLUME_Checkpoint.H"
#include "FLUME_ReplayIndex.H"

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <string>

namespace flume {

/**
 * Writes the air pressure at the datum that ERF hands over
 * (flume.surge.erf_pressure = 1, HostPressure) as pressure grids
 * (flume.surge.pressure_grids, SurgeField), so that a stand-alone run can
 * read it back without ERF (flume.surge.pressure_replay_file).
 *
 * The index file holds lines of a time in s and the name of one ESRI ASCII
 * grid of the air pressure in Pa, in the index file's directory
 * (ReplayIndex). Each host step from t0 to t1 adds the line
 * "t0 <stem>_<n>.asc", n counting the steps from 000001, and the index
 * always ends with the line "t <stem>_reference.asc", a grid of the
 * reference pressure surge_reference_pressure (no head) at the end of the
 * last step (or at the start of the run). Read with
 * flume.surge.interpolation = step, the grids give ERF's pressure step by
 * step.
 *
 * The pressure is written with 17 significant digits. The grids are on the
 * flood grid, so the stand-alone run maps each one back to the same cells
 * and takes its head as HostPressure does (pressure_head_of), and gives the
 * bed of the coupled run to the bit. The index is written in place and the
 * checkpoint holds its state (pressure_replay_index,
 * pressure_replay_close), as for RainReplay.
 */
class PressureReplay
{
public:
    //! For the cells of `geom` (one box, the union of `ba`) in the boxes
    //! `ba` on the ranks `dm`, writing the index file `index_path`. Aborts,
    //! naming flume.surge.pressure_replay_file, when the path does not end in
    //! a file name, or the name holds a blank or a '#'.
    PressureReplay (std::string index_path, const amrex::Geometry& geom,
                    const amrex::BoxArray& ba, const amrex::DistributionMapping& dm);

    //! A run that starts at time `t`, s: write the grid of the reference
    //! pressure and an index of its closing line at `t`, after a line at
    //! 0 s when t > 0 (ReplayIndex::start). Collective.
    void start (double t);

    //! A run that continues from the checkpoint `chk`: cut the index back to
    //! what the run had written when it wrote the checkpoint (ReplayIndex).
    //! Collective.
    void resume (const CheckpointReader& chk);

    //! The host step from `t0` to `t1` (s, t1 > t0) with the air pressure
    //! `pressure`, Pa, on the cells of `ba` (component 0, valid cells): write
    //! its grid and its line. Collective.
    void record (const amrex::MultiFab& pressure, double t0, double t1);

    //! The state of the index. Collective.
    void write_checkpoint (CheckpointWriter& chk) const;

private:
    //! Write the grid of the reference pressure. Collective.
    void write_reference () const;
    //! What a grid that cannot be written names.
    [[nodiscard]] std::string who () const;

    ReplayIndex m_index;
    amrex::Geometry m_geom;
    amrex::BoxArray m_ba;
    amrex::DistributionMapping m_dm;
};

} // namespace flume

#endif
