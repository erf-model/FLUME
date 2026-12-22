#ifndef FLUME_SOILLATERAL_H_
#define FLUME_SOILLATERAL_H_

#include "FLUME_Checkpoint.H"
#include "FLUME_Inputs.H"

#include <AMReX_Algorithm.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Extension.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <limits>
#include <string>

namespace flume {

class SoilWater;

/**
 * The fraction of its water a soil layer loses to its lower neighbours over
 * a step of `dt` (s) when it drains at the rate `lam` (1/s):
 * 1 - e^(-lam dt), the exact solution of S' = -lam S. It is at most
 * `most` < 1, a margin for the parts handed to the neighbours, which are
 * each rounded on their own (the caller checks their sum).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE double
lateral_fraction (double lam, double dt, double most) noexcept
{
    return amrex::min(-std::expm1(-lam * dt), most);
}

/**
 * The rate, 1/s, at which a soil layer hands its water to the neighbour
 * across one face: Darcy flow of the saturated part of the layer down the
 * slope of the bed. `speed` is T / C, m/s (the transmissivity of the full
 * layer over its capacity), `z` and `z_nb` the bed of the cell and of the
 * neighbour, m, `inv_d2` one over the square of the cell size along the
 * face normal, 1/m2, and `open` 1 where the neighbour may take water and 0
 * where it may not (a building, the outside of the domain). 0 towards a
 * neighbour that is not lower.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE double
lateral_rate (double speed, double z, double z_nb, double inv_d2, double open) noexcept
{
    return speed * amrex::max(z - z_nb, 0.0) * inv_d2 * open;
}

//! Whether the bed `z_nb` of a neighbour is above `z` by more than the
//! rounding of the bed (16 units in the last place of a Real): a level row
//! read from a raster by interpolation differs from cell to cell by that.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool
bed_higher (double z_nb, double z) noexcept
{
    constexpr double tol = 16.0 * static_cast<double>(std::numeric_limits<amrex::Real>::epsilon());
    return z_nb - z > tol * amrex::max(amrex::Math::abs(z_nb), amrex::Math::abs(z));
}

/**
 * The part of its width the soil layer of a cell covers with
 * flume.soil_water.valley_width = `width` (m, > 0): 1, or in a valley cell
 * width / (the cell size across the valley), at most 1. A cell is a valley
 * across x where both its x neighbours are higher (bed_higher), and across y where both
 * its y neighbours are (`z` the bed of the cell, `xm`, `xp`, `ym`, `yp`
 * those of its neighbours, m). The `open_*` are 1 for a neighbour that may
 * hold soil and 0 for one that may not (a building, the outside of a side
 * that is not periodic), which is not counted as higher. A cell that is a valley across
 * both (a pit) takes the smaller part.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE double
valley_part (double width, double dx, double dy, double z, double xm, double xp, double ym,
             double yp, double open_xm, double open_xp, double open_ym, double open_yp) noexcept
{
    const bool across_x = bed_higher(xm, z) && bed_higher(xp, z) && open_xm > 0.0 && open_xp > 0.0;
    const bool across_y = bed_higher(ym, z) && bed_higher(yp, z) && open_ym > 0.0 && open_yp > 0.0;
    double part = 1.0;
    if (across_x) { part = amrex::min(part, width / amrex::max(width, dx)); }
    if (across_y) { part = amrex::min(part, width / amrex::max(width, dy)); }
    return part;
}

/**
 * Lateral flow of the soil water (flume.soil_water.type = lateral,
 * Docs/sphinx_doc/theory/SourceTerms.rst): the soil layer of each cell
 * (SoilWater::soil, FLUME_SoilWater.H) hands water to the lower of its four
 * neighbours, and a layer that receives more than it can hold returns the
 * excess to the surface (exfiltration).
 *
 * The flux per unit width through a face is that of Darcy in the saturated
 * part of the layer of the higher cell, with the slope of the bed between
 * the two cell centres as the gradient:
 *
 *   q = T (S / C) (z - z_nb) / d,   m2/s,
 *
 * T the transmissivity of the full layer (flume.soil_water.transmissivity:
 * lateral conductivity times soil depth), S / C the part of the layer that
 * is saturated. The layer so loses water at the rate lam S, lam the sum of
 * (T / C)(z - z_nb) / d^2 over its lower neighbours.
 *
 * One step: every layer loses S (1 - e^(-lam dt)) (lateral_fraction), split
 * between its lower neighbours in proportion to their rates; the neighbours
 * gain those parts; then a layer that received water and holds more than C
 * returns the excess to the surface. Stable for any step, and no layer goes
 * below 0 (a layer whose rounded parts would add up to more than it holds
 * hands nothing on that step); a
 * part is one number, taken from one layer and given to the other, so the
 * water of the soil adds up to round-off. First order in time and space
 * (donor cell).
 *
 * No water crosses a side of the domain that is not periodic, and none
 * enters a building cell. A cell with no soil layer (C = 0) hands nothing
 * on, and returns all it receives to the surface: a seepage face.
 *
 * The object keeps the parameter T / C, the mask of the cells that take
 * water, the parts of the step, and the depth exfiltrated since the start
 * (a compensated sum, as the totals of FLUME_SoilWater.H). Its kernels are
 * free functions (FLUME_SoilLateral.cpp).
 */
class SoilLateral
{
public:
    //! Fill T / C from flume.soil_water.transmissivity and `capacity` (C, m;
    //! SoilWater::capacity); aborts, naming the key, where T / C is above
    //! 1e30 m/s. In the cells where `buildings` (may be null) is above 0
    //! the layer hands nothing on and takes nothing. Collective.
    SoilLateral (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
                 const amrex::DistributionMapping& dm, const amrex::MultiFab& capacity,
                 const amrex::MultiFab* buildings);

    //! flume.soil_water.valley_width: in the valley cells of `bed` (filled
    //! ghost cells) the soil layer covers a strip of `width`, m, and not the
    //! whole cell (valley_part). The capacity and the starting water of `w`
    //! are multiplied by that part; the rates P / C and T / C are not, so the
    //! percolation and the lateral flux of a full layer are those of the
    //! strip. Called once, after the constructor and before the first step;
    //! the valley cells stay those of the bed at the start. Prints their
    //! number. Collective.
    void narrow_valleys (SoilWater& w, const amrex::MultiFab& bed, const amrex::Geometry& geom,
                         amrex::Real width) const;

    //! One step of `dt`, s, on the soil layers of `w`, with the bed `bed`
    //! (filled ghost cells). On return `step_exfiltrated` holds the depth
    //! each cell returns to the surface. Collective.
    void move (SoilWater& w, const amrex::MultiFab& bed, const amrex::Geometry& geom,
               amrex::Real dt);

    //! A bound on the rate, m/s, at which a cell can receive water from its
    //! neighbours, and so on the rate it can exfiltrate: four times the
    //! largest rate at which a layer hands water across one face.
    //! Collective.
    [[nodiscard]] double max_rate (const SoilWater& w, const amrex::MultiFab& bed,
                                   const amrex::Geometry& geom) const;

    //! Whether the checkpoint holds the fields of write_checkpoint under
    //! `prefix`.
    [[nodiscard]] static bool in_checkpoint (const CheckpointReader& chk,
                                             const std::string& prefix);
    void write_checkpoint (CheckpointWriter& chk, const std::string& prefix) const;
    //! Aborts where T / C of the checkpoint is not that of the inputs.
    void read_checkpoint (const CheckpointReader& chk, const std::string& prefix);

    amrex::MultiFab speed;             //!< T / C, m/s (0 where C = 0 and in buildings)
    amrex::MultiFab open;              //!< 1 where a cell takes water, else 0; one ghost cell
    amrex::MultiFab parts;             //!< depth handed to x-, x+, y-, y+ this step, m; one ghost cell
    amrex::MultiFab exfiltrated;       //!< depth returned to the surface since the start, m
    amrex::MultiFab exfiltrated_carry; //!< rounding carried in `exfiltrated`
    amrex::MultiFab step_exfiltrated;  //!< the depth returned by the last step, m
};

} // namespace flume

#endif
