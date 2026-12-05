#ifndef FLUME_GAUGES_H_
#define FLUME_GAUGES_H_

#include "FLUME_Inputs.H"

#include <AMReX_Geometry.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_IntVect.H>
#include <AMReX_MFIter.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Vector.H>

#include <fstream>
#include <memory>
#include <string>
#include <vector>

namespace flume {

class Channels;

/**
 * Time series at gauge points (flume.gauges.*), one file per gauge,
 * gauge_<name>.txt (Docs/sphinx_doc/Running.rst).
 *
 * A gauge reads the cell that holds its point; there is no interpolation.
 * A point on a face between two cells (within 4 machine epsilons of the
 * largest coordinate, and at most 1e-3 of a cell) takes the cell above it in
 * that direction, and a point on
 * the high edge of the domain the last cell. Each
 * line holds the step, the time (s), the depth (m), the surface elevation
 * (m), and the velocity in x and y (m/s; 0 in a dry cell, depth at or below
 * flume.dry_depth). The lines are written with those of the water-balance
 * log (flume.log_int). The depth and surface are those of the floodplain;
 * when a sub-grid channel (flume.channels.*) runs through the cell, two
 * more columns hold the depth over the channel bed and the surface of the
 * channel, m, which below the bank is the water level of the cell.
 */
class Gauges
{
public:
    //! Find the cell of each gauge of `in`, and its channel cell in
    //! `channels` (may be null), which must outlive the gauges.
    Gauges (const Inputs& in, const amrex::Geometry& geom, const Channels* channels);

    //! Open the files on the I/O rank, each new with its header.
    void start ();

    //! Open the files on the I/O rank to continue a run from step `step`:
    //! each file cut back to that step (rewind_log; the line of `step` itself
    //! is kept only with `keep_step`) and appended to, or new with its header
    //! when there is none.
    void resume (int step, bool keep_step);

    //! Each gauge as <name>:<i>:<j>, its cell: kept in a checkpoint.
    [[nodiscard]] std::vector<std::string> words () const;

    //! One line per gauge at step `step`, time `time`, s. Every rank calls
    //! it (one reduction).
    void log (const amrex::MultiFab& state, const amrex::MultiFab& bed, int step, double time);

    [[nodiscard]] bool empty () const { return m_names.empty(); }

    //! The cell of gauge n.
    [[nodiscard]] const amrex::IntVect& cell (std::size_t n) const { return m_cells[n]; }

private:
    void open (int resume_step, bool keep_step);

    std::vector<std::string> m_names;
    std::vector<amrex::Array<amrex::Real, 2>> m_locations;
    std::vector<amrex::IntVect> m_cells;
    const Channels* m_channels = nullptr;
    std::vector<int> m_channel_cell;  //!< per gauge: Channels::cell_index, or -1
    amrex::Real m_dry_depth = amrex::Real(0.0);
    std::vector<std::unique_ptr<std::ofstream>> m_files;  //!< open on the I/O rank only
};

//! The cell that holds the point (`x`, `y`), m, on the grid of `geom` (as
//! Gauges). The coordinates are taken in double, so that those of a file,
//! read in double, are not rounded to the build's precision first.
amrex::IntVect gauge_cell (double x, double y, const amrex::Geometry& geom);

//! The same for a point of the inputs, read in the build's precision.
inline amrex::IntVect gauge_cell (const amrex::Array<amrex::Real, 2>& p, const amrex::Geometry& geom)
{
    return gauge_cell(static_cast<double>(p[0]), static_cast<double>(p[1]), geom);
}

/**
 * Per cell of `cells`: the sum over the ranks of `nv` values per cell, of
 * which only the owner of the cell writes its own (the others hold 0), so
 * the sum is the value. `fill` sets the values of cell `iv`, entry `g` of
 * `cells`, in box `mfi`, at `p` (on the device). The sum goes to every rank,
 * or to rank `root` only when root >= 0; it is summed in amrex::Real and
 * returned as double. Collective.
 */
template <typename F>
std::vector<double>
gather_cells (const amrex::MultiFab& mf, const std::vector<amrex::IntVect>& cells, int nv, F fill,
              int root = -1)
{
    const int ng = static_cast<int>(cells.size());
    amrex::Gpu::DeviceVector<amrex::Real> d_vals(static_cast<std::size_t>(nv * ng),
                                                 amrex::Real(0.0));
    amrex::Real* p = d_vals.data();
    for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const amrex::Box& vb = mfi.validbox();
        for (int g = 0; g < ng; ++g) {
            const amrex::IntVect iv = cells[static_cast<std::size_t>(g)];
            if (vb.contains(iv)) { fill(mfi, iv, g, p + nv * g); }
        }
    }
    amrex::Vector<amrex::Real> vals(static_cast<std::size_t>(nv * ng));
    amrex::Gpu::copy(amrex::Gpu::deviceToHost, d_vals.begin(), d_vals.end(), vals.begin());
    amrex::Gpu::streamSynchronize();
    if (nv * ng > 0) {
        if (root >= 0) {
            amrex::ParallelDescriptor::ReduceRealSum(vals.data(), nv * ng, root);
        } else {
            amrex::ParallelDescriptor::ReduceRealSum(vals.data(), nv * ng);
        }
    }
    return {vals.begin(), vals.end()};
}

} // namespace flume

#endif
