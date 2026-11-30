#ifndef FLUME_CELL_EXCHANGE_H_
#define FLUME_CELL_EXCHANGE_H_

#include <AMReX_IntVect.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

namespace flume {

/**
 * The cell operations of the sources that move water from one cell to
 * another (the pumps, FLUME_Pumps.H; the culverts, FLUME_Culverts.H). Each
 * acts on the rank that holds the cell and does nothing on the others; the
 * kernels are free functions and capture no object.
 */

//! Component `comp` of `a` in the cell `iv` when a box of this rank holds
//! the cell, else 0. No MPI reduction: the sum over the ranks is the value.
amrex::Real local_cell_value (const amrex::MultiFab& a, const amrex::IntVect& iv, int comp);

//! Set the depth of the cell `iv`, which loses water, to `h_new` (at most
//! the depth it has, which is above 0). The discharge keeps the velocity,
//! and a cell left at or below `dry_depth` holds none, as remove_water.
void set_intake_depth (amrex::MultiFab& state, const amrex::IntVect& iv, amrex::Real h_new,
                       amrex::Real dry_depth);

//! Set the depth of the cell `iv`, which gains water, to `h_new`. The
//! discharge is not changed: the water enters with no momentum.
void set_outlet_depth (amrex::MultiFab& state, const amrex::IntVect& iv, amrex::Real h_new);

} // namespace flume

#endif
