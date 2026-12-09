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
 * Recovery (flume.burn.recovery, .recovery_table, .time_since_fire; all
 * three or none). Each factor f0 of the table relaxes toward 1 with the
 * time t since the fire (days) and a recovery time T of its class and
 * column (days, from the recovery table):
 *
 *   f = f0 + (1 - f0) r,   r = 1 - exp(-t / T)   (exponential)
 *                          r = min(t / T, 1)      (linear)
 *
 * r is computed as -expm1(-t / T) and f in double precision, then rounded
 * to the precision of the build once. At t = 0 r is 0 and f is f0 to the
 * bit, the run without recovery. Linear recovery gives exactly 1 from
 * t = T on; exponential recovery gives exactly 1 once exp(-t / T) <= 2^-54,
 * i.e. t >= ln(2^54) T, about 37.43 T (sooner for f0 >= 0.5). In binary
 * floating point with rounding to nearest, f0 + (1 - f0) is 1 to the bit
 * for every f0 in (0, 1], so r = 1 gives 1. The time is held for the whole
 * run; a restart must give the same law, times and time since the fire.
 *
 * The run must have the process a factor other than 1 acts on, else it
 * stops. The check takes the factors of the table, before recovery. A run
 * with curve-number infiltration stops (read_inputs). The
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
    //! The severity class of each cell, 0 to 3 (no ghost cells).
    [[nodiscard]] const amrex::MultiFab& classes () const { return m_class; }

    void write_checkpoint (CheckpointWriter& chk) const;
    //! Stops unless the checkpoint holds the same class in every cell and
    //! the same factors.
    void read_checkpoint (const CheckpointReader& chk) const;

private:
    amrex::MultiFab m_class;
    //! The factors that act: those of the table after recovery.
    amrex::Array<amrex::Array<amrex::Real, n_columns>, n_classes> m_factor{};
    //! The factors of the table, as the build rounds them.
    amrex::Array<amrex::Array<amrex::Real, n_columns>, n_classes> m_table_factor{};
    //! Recovery times of classes 1 to 3, days (0 without recovery).
    amrex::Array<amrex::Array<double, n_columns>, n_classes> m_recovery_time{};
    BurnRecovery m_recovery = BurnRecovery::none;
    double m_time_since_fire = 0.0;
    std::string m_file;
    std::string m_table;
    std::string m_recovery_table;

    //! Read flume.burn.recovery_table and set m_factor from the table
    //! factors (kept in double in `f0`).
    void apply_recovery (
        const amrex::Array<amrex::Array<double, n_columns>, n_classes>& f0);
};

} // namespace flume

#endif
