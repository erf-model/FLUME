#ifndef FLUME_BURN_H_
#define FLUME_BURN_H_

#include "FLUME_Inputs.H"
#include "FLUME_Source.H"

#include <AMReX_Array.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <string>
#include <vector>

namespace flume {

class CheckpointReader;
class CheckpointWriter;

/**
 * Burn severity as a land-surface input (flume.burn.severity_file and
 * flume.burn.table, Docs/sphinx_doc/theory/SourceTerms.rst).
 *
 * Each cell takes a severity class from an ESRI ASCII grid (the raster cell
 * that holds its centre): 0 unburned, 1 low, 2 moderate, 3 high. The table
 * gives, for each of the classes 1 to 3, a factor on each of three
 * parameters of the land surface:
 *
 *   - the saturated hydraulic conductivity K of Green-Ampt infiltration;
 *   - the Manning coefficient n of the friction;
 *   - the storage of the canopy (interception).
 *
 * Each factor is above 0 and at most 1. Class 0 keeps every parameter. The
 * factors act once, when the sources are built (make_sources), on the
 * fields that the inputs gave: the parameter of a cell of class c becomes
 * its value times the factor of c. A factor of 1 leaves the value as it
 * was, to the bit.
 *
 * The run must have the process a factor other than 1 acts on, else it
 * stops. A run with curve-number infiltration stops (read_inputs). The
 * class grid and the factors are in the checkpoint; a restart with another
 * class in any cell, or another factor, stops. The class of each cell is
 * written to the plotfiles as `burn_severity`.
 */
class Burn
{
public:
    //! The parameters a factor acts on, in the order of the table's columns.
    enum Column : int { conductivity = 0, manning = 1, canopy = 2 };
    static constexpr int n_columns = 3;
    //! Classes 0 (unburned) to 3 (high).
    static constexpr int n_classes = 4;

    //! Read the class grid and the table of flume.burn.*. Aborts, naming
    //! the key and the file, when a cell is not of a class 0 to 3, when a
    //! line of the table is not valid, and when a factor other than 1 acts
    //! on a process the run does not have. Collective.
    Burn (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
          const amrex::DistributionMapping& dm);

    //! Multiply component 0 of the valid cells of `field` (on the boxes of
    //! the class grid) by the factor of column `c` of each cell's class.
    void scale (amrex::MultiFab& field, Column c) const;

    //! The class of each cell, written to the plotfiles.
    [[nodiscard]] std::vector<PlotField> plot_fields () const
    {
        return {{"burn_severity", &m_class}};
    }

    //! The class grid and the factors.
    void write_checkpoint (CheckpointWriter& chk) const;
    //! Stops unless the checkpoint holds the same class in every cell and
    //! the same factors.
    void read_checkpoint (const CheckpointReader& chk) const;

private:
    amrex::MultiFab m_class;
    amrex::Array<amrex::Array<amrex::Real, n_columns>, n_classes> m_factor{};
    std::string m_file;
    std::string m_table;
};

} // namespace flume

#endif
