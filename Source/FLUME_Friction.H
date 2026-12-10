#ifndef FLUME_FRICTION_H_
#define FLUME_FRICTION_H_

#include "FLUME_Source.H"

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Extension.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <string>

namespace flume {

/**
 * Bed friction on the discharge, implicit in the discharge, one cell at a
 * time (flume.friction.*, Docs/sphinx_doc/theory/SourceTerms.rst).
 *
 * flume.friction.model selects the law. With h the depth, q = (hu, hv) the
 * discharge, V = |q| / h and g gravity, friction alone changes the discharge
 * by dq/dt = -g h S_f q / |q| with the friction slope S_f of the law:
 *
 *  manning (the default; Manning coefficient n):
 *    g h S_f = g n^2 |q|^2 / h^(7/3) .
 *
 *  quadratic (O'Brien, Julien and Fullerton 1993, Eq. 9): the yield,
 *  viscous and turbulent-dispersive slopes of a mixture of density rho_m,
 *    g h S_f = tau_y / rho_m + K eta |q| / (8 rho_m h^2)
 *              + g n^2 |q|^2 / h^(7/3) ,
 *  with tau_y = alpha_y exp(beta_y C) and eta = alpha_v exp(beta_v C)
 *  (O'Brien and Julien 1988, Eqs. 3 and 4), rho_m = rho_w (1 + s C),
 *  rho_w = 1000 kg/m3 and C the volumetric concentration of the cell: that
 *  of the transported sediment (FLUME_Sediment.H, s = flume.sediment.
 *  relative_density), or flume.debris.concentration in every cell (s =
 *  flume.debris.relative_density). With K = 24 the viscous term is the
 *  Bingham stress tau_y + 3 eta V / h that HEC-RAS uses (Gibson et al. 2022,
 *  Eq. 5).
 *
 *  voellmy (Christen, Kowalski and Bartelt 2010, Eq. 5 as corrected in
 *  their 2011 erratum; Hungr and McDougall 2009, Eq. 20):
 *    g h S_f = mu g h + g |q|^2 / (xi h^2) .
 *  The normal stress is taken as g h: FLUME's coordinates are horizontal,
 *  so cos(theta) = 1 on the slopes it is meant for.
 *
 * Each law is Y + a |q| + b |q|^2 with Y, a and b >= 0 fixed in the cell
 * over the step (depth and concentration of the start of the update). The
 * step of `dt` is backward Euler in |q| with the direction of q held: |q|
 * becomes
 *
 *   0                                           if |q| <= dt Y ,
 *   2 e / (A + sqrt(A^2 + 4 b dt e))            otherwise,
 *
 * with e = |q| - dt Y and A = 1 + a dt (friction_factor). So friction never
 * reverses the flow and needs no limit on the step, and the yield term
 * stops it: a cell whose driving force in a step is at most dt Y keeps no
 * discharge. A steady state that the explicit terms hold against friction
 * is kept for any step. At second order with flume.sources_in_stages = 1
 * (the default) the update acts in each stage; at first order, and with
 * flume.sources_in_stages = 0, it acts once over the whole step, after the
 * fluxes and the bed slope of all its stages.
 *
 * The Manning coefficient is a per-cell field (s/m^(1/3)), filled from
 * flume.friction.manning or from the map flume.friction.manning_file, and
 * multiplied by the Manning factor of the burn severity class of a cell
 * (FLUME_Burn.H). The Voellmy law has no Manning field. make_sources()
 * builds this source for flume.friction.manning above 0, for any map (a
 * map of zeros builds it and changes nothing with the Manning law), and for
 * the quadratic and Voellmy laws.
 */
class Friction : public Source
{
public:
    //! The friction of the inputs on the boxes of `ba` and `dm`. With the
    //! Manning or quadratic law the coefficient field is filled from
    //! flume.friction.manning or from the map flume.friction.manning_file
    //! (each cell takes the raster cell that holds its centre; aborts if a
    //! cell takes NODATA or a value below 0). With `burn` (may be null) each
    //! cell's coefficient is then multiplied by the Manning factor of its
    //! burn severity class.
    Friction (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
              const amrex::DistributionMapping& dm, const Burn* burn);

    [[nodiscard]] std::string name () const override;

    //! One implicit friction step of `dt` on the valid cells of `state`.
    void apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real dt) override;

    //! At second order friction acts within the stages (Flood::step_to).
    [[nodiscard]] StageRole stage_role () const override { return StageRole::implicit_in_stages; }

    //! Whether the law has a Manning coefficient field (not the Voellmy law).
    [[nodiscard]] bool has_manning () const { return m_model != FrictionModel::voellmy; }

    //! The coefficient field, s/m^(1/3): one component, no ghost cells.
    //! Only with has_manning().
    [[nodiscard]] const amrex::MultiFab& manning () const;

    //! Whether the quadratic law takes the concentration of the transported
    //! sediment (the flume.sediment.* keys) and so needs use_sediment().
    [[nodiscard]] bool needs_sediment () const
    {
        return m_model == FrictionModel::quadratic && !m_fixed_concentration;
    }

    //! The quadratic law takes the concentration hc / h of each cell from
    //! `hc`, the sediment volume per area of FLUME_Sediment.H (same boxes,
    //! one component), with `relative_density` the s of the sediment. `hc`
    //! must outlive this source.
    void use_sediment (const amrex::MultiFab& hc, double relative_density);

    //! Whether the law has a yield (quadratic and Voellmy): then a face
    //! between two cells at rest that the pressure cannot push past the
    //! yield passes no water (lock_faces).
    [[nodiscard]] bool locks_faces () const { return m_model != FrictionModel::manning; }

    /**
     * The yield lock of the faces (see lock_yield_faces), on `flux` as the
     * scheme computed it from `state` and `bed` (their ghost cells filled),
     * before the laws of boundary segments and weirs replace the flux of
     * their faces (a bridge blends its law with the locked flux). With the concentration of the sediment its ghost cells must be
     * filled (Sediment::fill_ghost_cells). `boxes` as for compute_fluxes.
     */
    void lock_faces (amrex::Array<amrex::MultiFab, 2>& flux, const amrex::MultiFab& state,
                     const amrex::MultiFab& bed, const amrex::Geometry& geom, int order,
                     bool wet_bed_slope, const int* boxes) const;

private:
    FrictionModel m_model = FrictionModel::manning;
    amrex::MultiFab m_manning;
    amrex::Real m_gravity = amrex::Real(0.0);
    amrex::Real m_dry_depth = amrex::Real(0.0);
    // The law (quadratic and Voellmy), in the precision of the state.
    amrex::Real m_yield_alpha = amrex::Real(0.0);  // Pa
    amrex::Real m_yield_beta = amrex::Real(0.0);
    amrex::Real m_visc_alpha = amrex::Real(0.0);   // Pa s
    amrex::Real m_visc_beta = amrex::Real(0.0);
    amrex::Real m_laminar_k = amrex::Real(24.0);
    amrex::Real m_relative_density = amrex::Real(0.0);
    amrex::Real m_concentration = amrex::Real(0.0);
    bool m_fixed_concentration = false;
    amrex::Real m_mu = amrex::Real(0.0);
    amrex::Real m_xi = amrex::Real(0.0);           // m/s2
    const amrex::MultiFab* m_hc = nullptr;
};

/**
 * The factor r in [0, 1] that the backward-Euler step of `dt` of
 * dq/dt = -(Y + a |q| + b |q|^2) q / |q| multiplies q by, for |q| = `m`
 * (see Friction). `Y`, `a` and `b` are >= 0 and may be +infinity (a ratio
 * that overflowed): r is then 0. r = 0 when m <= dt Y, in particular when
 * m = 0.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
friction_factor (amrex::Real m, amrex::Real dt, amrex::Real Y, amrex::Real a,
                 amrex::Real b) noexcept
{
    const amrex::Real e = m - dt * Y;
    // Also when dt Y is infinite or e is not a number.
    if (!(e > amrex::Real(0.0))) { return amrex::Real(0.0); }
    const amrex::Real A = amrex::Real(1.0) + a * dt;
    const amrex::Real root = A + std::sqrt(A * A + amrex::Real(4.0) * b * dt * e);
    // An infinite A or b gives an infinite root and r = 0. e <= m, and the
    // root is at least 2, so r <= 1 up to rounding: capped.
    const amrex::Real r = amrex::Real(2.0) * (e / m) / root;
    return r < amrex::Real(1.0) ? r : amrex::Real(1.0);
}

/**
 * The step of the Manning law on the valid cells of `state`, with the
 * coefficient of each cell from `manning` (same boxes, one component).
 *
 * A cell whose depth is at or below `dry_depth` (or not finite) is not
 * touched: update_state has already set its discharge to zero. A depth whose
 * power 7/3 underflows to zero gives a zero discharge. A cell without
 * discharge keeps it at zero. The ghost cells of `state` are not read.
 */
void apply_manning_friction (amrex::MultiFab& state, const amrex::MultiFab& manning,
                             amrex::Real gravity, amrex::Real dry_depth, amrex::Real dt);

//! The parameters of the quadratic law (see Friction), in the precision of
//! the state.
struct QuadraticLaw
{
    amrex::Real yield_alpha;       //!< Pa
    amrex::Real yield_beta;
    amrex::Real visc_alpha;        //!< Pa s
    amrex::Real visc_beta;
    amrex::Real laminar_k;
    amrex::Real relative_density;  //!< s = rho_s / rho_w - 1
    amrex::Real concentration;     //!< C of every cell when `hc` is null
};

/**
 * The step of the quadratic law on the valid cells of `state`, with the
 * Manning coefficient of each cell from `manning` and the concentration of
 * each cell hc / h from `hc` (same boxes, one component; may be null: then
 * law.concentration in every cell). The concentration is kept in [0, 1].
 * Dry cells and depths that underflow as for apply_manning_friction.
 */
void apply_quadratic_friction (amrex::MultiFab& state, const amrex::MultiFab& manning,
                               const amrex::MultiFab* hc, const QuadraticLaw& law,
                               amrex::Real gravity, amrex::Real dry_depth, amrex::Real dt);

/**
 * The yield lock of the faces of a law with a yield. The cell update alone
 * cannot hold a deposit at rest: the flux between two still cells of
 * different depth moves water whatever friction does to the discharge
 * after it, so a deposit would creep without end. A face across direction
 * d between cells L and R is locked when
 *
 *  - both cells hold no discharge (hu = hv = 0; a dry cell holds none), and
 *    at least one is wet (above `dry_depth`);
 *  - the pressure force across the face, g |h_R^2 - h_L^2| / (2 dx_d), with
 *    h_L and h_R the depths the scheme presents to it (scheme_face_depths
 *    at `order`, as the fluxes take them), is at most the yield Y_f of the
 *    face.
 *
 * Y_f = Y0 + kappa h_f, h_f = (h_L + h_R) / 2, with Y0 the least of the
 * yields tau_y / rho_m of the wet cells (quadratic, `law`, concentration
 * from `hc` as in apply_quadratic_friction; Y0 = 0 for Voellmy) and kappa =
 * mu g (Voellmy; 0 for quadratic). A locked face passes no mass and no
 * momentum along it; its normal momentum flux is left as the scheme gave it
 * (the pressure of still water, which friction then holds). A deposit whose
 * surface the yield holds at every face and in every cell stays as it is,
 * to the bit. Where the cell forces of the scheme differ from the face
 * test (next to a wall at order 2, a film thinner than the drop of the bed
 * with the subcell reconstruction) a cell can start; its faces then open
 * in the next stage. The lock does not change a face where water moves,
 * and it moves no water: a locked flux is zero for both cells.
 */
void lock_yield_faces (amrex::Array<amrex::MultiFab, 2>& flux, const amrex::MultiFab& state,
                       const amrex::MultiFab& bed, const amrex::MultiFab* hc,
                       const QuadraticLaw& law, bool quadratic, amrex::Real kappa,
                       const amrex::Geometry& geom, amrex::Real gravity, amrex::Real dry_depth,
                       int order, bool wet_bed_slope, const int* boxes);

/**
 * The step of the Voellmy law with coefficients `mu` and `xi` (m/s2) on the
 * valid cells of `state`. Dry cells and depths that underflow as for
 * apply_manning_friction.
 */
void apply_voellmy_friction (amrex::MultiFab& state, amrex::Real mu, amrex::Real xi,
                             amrex::Real gravity, amrex::Real dry_depth, amrex::Real dt);

} // namespace flume

#endif
