#ifndef FLUME_CELLPARAMETER_H_
#define FLUME_CELLPARAMETER_H_

#include "FLUME_Inputs.H"

#include <AMReX_Geometry.H>
#include <AMReX_INT.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <string>

namespace flume {

//! Number of valid cells of component 0 of `mf`, over all ranks, whose value
//! is outside the range from `lo` to `hi` (each end allowed or not), or not
//! finite. Collective.
amrex::Long count_outside (const amrex::MultiFab& mf, amrex::Real lo, bool lo_in, amrex::Real hi,
                           bool hi_in);

/**
 * Fill component 0 of the valid cells of `dst` with the per-cell parameter
 * `p` of the input flume.<key>: its value, or its file (flume.<key>_file, an
 * ESRI ASCII grid) sampled at each cell centre. A file whose cells take a
 * value outside the range aborts, naming the key and the file; `range` says
 * the range in words, for example ">= 0 (mm)". Returns a description of what
 * was used, in the units of the input, for the start-up message. Used by
 * the soil parameters of the infiltration (FLUME_Infiltration.H) and the
 * storage of the canopy (FLUME_Interception.H). Collective.
 */
std::string fill_cell_parameter (amrex::MultiFab& dst, const SoilParameter& p,
                                 const std::string& key, const amrex::Geometry& geom,
                                 amrex::Real lo, bool lo_in, amrex::Real hi, bool hi_in,
                                 const std::string& range);

} // namespace flume

#endif
