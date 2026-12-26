#ifndef FLUME_SOILSTREAM_H_
#define FLUME_SOILSTREAM_H_

#include "FLUME_Checkpoint.H"

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_INT.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>
#include <AMReX_iMultiFab.H>

#include <string>
#include <vector>

namespace flume {

class SoilWater;

/**
 * The way of the lower store's water to the streams
 * (flume.soil_water.stream_file, Docs/sphinx_doc/theory/SourceTerms.rst):
 * the outflow of the lower store of a cell (SoilWater::lower,
 * FLUME_SoilWater.H) enters the surface water of the stream cell its slope
 * drains to, on the same step, and not that of the cell itself.
 *
 * The file holds a whole number per cell. Cells with the numbers L and -L
 * (L > 0) form one slope: the cells with -L are its stream cells and share
 * the outflow of all its cells, their own included, in equal depths. 0 is a
 * cell of no slope, which returns its water to itself as without the file.
 *
 * The sum over a slope is one of whole numbers: each depth is counted in a
 * unit that is a power of 2, taken from the largest depth of the step, and
 * the part below one unit stays in the lower store. So the sum, and the
 * run, do not depend on the order of the cells, on the boxes or on the
 * number of ranks, and no water is lost in it.
 *
 * The object keeps the slope of each cell and the number of stream cells of
 * each slope. Its kernels are free functions (FLUME_SoilStream.cpp).
 */
class SoilStream
{
public:
    //! Read the numbers from `file`; aborts, naming the key, where one is
    //! not whole or is beyond 2^24, where a slope has no stream cell in the
    //! domain, and where a stream cell is a building (`buildings`, may be
    //! null, above 0). `w` gives the parameters of the stores, final (after
    //! SoilLateral::narrow_valleys). Collective.
    SoilStream (const std::string& file, const amrex::Geometry& geom, const amrex::BoxArray& ba,
                const amrex::DistributionMapping& dm, const amrex::MultiFab* buildings,
                const SoilWater& w);

    //! Turn SoilWater::step_return from the outflow of each cell's own lower
    //! store into the depth that enters the surface water of each cell. The
    //! parts below one unit go back to the lower stores. Collective.
    void route (SoilWater& w);

    //! A bound on the rate, m/s, at which a stream cell receives water, from
    //! the stores at the start of a step of any length. Collective.
    [[nodiscard]] double max_rate (const SoilWater& w);

    //! The rate, m/s, to add to that of max_rate over a step of at most
    //! `span` s (may be infinite) for the water that infiltrates on a slope
    //! in the step and reaches its stream cells in the same step: a bound
    //! that needs the capacity of the layers only.
    [[nodiscard]] double max_moved_rate (double span) const;

    //! Whether the checkpoint holds the field of write_checkpoint under
    //! `prefix`.
    [[nodiscard]] static bool in_checkpoint (const CheckpointReader& chk,
                                             const std::string& prefix);
    void write_checkpoint (CheckpointWriter& chk, const std::string& prefix) const;
    //! Aborts where the numbers of the checkpoint are not those of the file.
    void read_checkpoint (const CheckpointReader& chk, const std::string& prefix) const;

    amrex::MultiFab number;   //!< the numbers of the file
    amrex::iMultiFab slope;   //!< 1 + the slope of a cell, counted from 0; negative in stream cells; 0 for none

private:
    //! What sum_bounds adds up.
    enum class Bound { stores, moved, moved_growth };

    //! The sum of a bound over each slope, divided by its number of stream
    //! cells (its kernel is bounds of FLUME_SoilStream.cpp). Collective.
    std::vector<double> sum_bounds (const SoilWater& w, Bound what);

    //! The number of cells of the largest slope.
    amrex::Long m_most_cells = 0;
    std::vector<amrex::Long> m_stream_cells;       //!< stream cells of each slope
    std::vector<double> m_moved;          //!< max_moved_rate of a slope at any span, m/s
    std::vector<double> m_moved_growth;   //!< and its growth with a short span, m/s2
    amrex::Gpu::DeviceVector<amrex::Long> m_sum;   //!< units of each slope
    amrex::Gpu::DeviceVector<double> m_share;      //!< depth of each stream cell of a slope, m
};

} // namespace flume

#endif
