#ifndef FLUME_ASSETLEVELS_H_
#define FLUME_ASSETLEVELS_H_

#include "FLUME_Checkpoint.H"
#include "FLUME_Inputs.H"

#include <AMReX_IntVect.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <cstdint>
#include <string>
#include <vector>

namespace flume {

class Gauges;

/**
 * Critical levels at gauges (flume.gauges.<name>.critical_elevation): for
 * each gauge with one, when and for how long the water at the gauge's cell
 * stood above that surface elevation, and how high it rose
 * (Docs/sphinx_doc/Running.rst). Written to asset_levels.txt.
 *
 * The level is read every step, from the state at the start of the run and
 * at the end of each step, not at the gauge output interval. The cell is
 * above the level when it is wet (depth above flume.dry_depth) and its
 * surface, bed plus depth, is above the level. Between two steps the excess
 * of the surface over the level is taken as linear in time, so the time the
 * level is crossed is placed inside the step, and a surface that rises or
 * falls at a constant rate gives the crossing time to round-off. The
 * excess of a dry cell is taken as at most 0.
 *
 * Kept per gauge: the first and the last time the cell was above the level
 * (-1 if never; the last is the current time while it is above), the total
 * time above, the number of times it went above, and the largest surface
 * with its time, the depth then and the speed then (the step ends only).
 * All of it is in the checkpoint, so a restart writes the same file.
 *
 * The depth and surface are those of the floodplain (the gauge columns
 * depth and surface_elevation, FLUME_Gauges.H); water inside the banks of
 * a sub-grid channel does not count.
 */
class AssetLevels
{
public:
    /**
     * The gauges of `in` that have a critical elevation, read at the cells
     * `gauges` found for them. Aborts, naming the key, if a level is below
     * the bed `bed` of its cell. Collective.
     */
    AssetLevels (const Inputs& in, const Gauges& gauges, const amrex::MultiFab& bed);

    [[nodiscard]] bool empty () const { return m_names.empty(); }

    //! Start from the state `state` at time `time`, s: a cell above its level
    //! now was first above it at `time`. Collective.
    void start (const amrex::MultiFab& state, double time);

    //! Take the state `state` at the end of a step, time `time`, s.
    //! Collective (one reduction).
    void update (const amrex::MultiFab& state, double time);

    //! Write asset_levels.txt on the I/O rank, for step `step` at time `time`,
    //! s (replacing the file).
    void write (int step, double time) const;

    //! One line per gauge with a level on the screen.
    void print_summary () const;

    //! What is kept per gauge, as "asset_levels/*". Values the same on every
    //! rank.
    void write_checkpoint (CheckpointWriter& chk) const;
    //! Read it back; aborts if the checkpoint holds no asset levels or other
    //! gauges or levels than the inputs.
    void read_checkpoint (const CheckpointReader& chk);

private:
    //! Per gauge: the depth, the surface and the speed at its cell (the sum
    //! over the ranks of what the owner of the cell holds). Collective.
    void sample (const amrex::MultiFab& state, std::vector<double>& depth,
                 std::vector<double>& surface, std::vector<double>& speed) const;

    //! The excess of the surface over the level of gauge `n`, m: at most 0
    //! in a dry cell.
    [[nodiscard]] double excess (std::size_t n, double depth, double surface) const;

    //! name:i:j:level of each gauge, for the checkpoint
    [[nodiscard]] std::vector<std::string> words () const;

    std::vector<std::string> m_names;
    std::vector<amrex::IntVect> m_cells;
    std::vector<amrex::Real> m_level;  //!< critical elevation, m
    std::vector<double> m_bed;         //!< bed of the cell, m
    amrex::Real m_dry_depth = amrex::Real(0.0);

    double m_time = 0.0;                //!< time of the last state taken, s
    std::vector<double> m_excess;       //!< excess at m_time, m
    std::vector<double> m_first;        //!< first time above, s, or -1
    std::vector<double> m_last;         //!< last time above, s, or -1
    std::vector<double> m_duration;     //!< time above, s
    std::vector<std::int64_t> m_count;  //!< times it went above
    std::vector<double> m_max_surface;  //!< largest surface, m
    std::vector<double> m_max_time;     //!< its time, s
    std::vector<double> m_max_depth;    //!< depth then, m
    std::vector<double> m_max_speed;    //!< speed then, m/s
};

} // namespace flume

#endif
