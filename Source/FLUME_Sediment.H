#ifndef FLUME_SEDIMENT_H_
#define FLUME_SEDIMENT_H_

#include "FLUME_Inputs.H"
#include "FLUME_Source.H"

#include <AMReX_Array.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <fstream>
#include <string>
#include <vector>

namespace flume {

class Burn;
class CheckpointReader;
class CheckpointWriter;

/**
 * A suspended sediment carried by the water (flume.sediment.*,
 * Docs/sphinx_doc/theory/Sediment.rst).
 *
 * The state of the sediment is hc, the volume of sediment per unit area, m,
 * in each cell; c = hc / h is the volumetric concentration. It obeys
 *
 *   (hc)_t + div(hc u) = E - D
 *
 * (Simpson and Castelltort 2006, Eq. 4; Benkhaldoun, Sari and Seaid 2012,
 * Eq. 4). Suspended load and bed load are one mode, as in those papers.
 *
 * Transport. In each stage the sediment crosses a face with the limited
 * mass flux of the water times the concentration of the cell the water
 * leaves (Simpson and Castelltort 2006, Eq. 36). A uniform concentration
 * so stays uniform, and a cell never gives more sediment than it holds:
 * limit_outflow keeps the water out of a cell at most its depth. Water that
 * enters through the edge of the domain carries no sediment. At second
 * order the concentration of the donor cell is not reconstructed: the
 * transport of the sediment is first order in space.
 *
 * Exchange with the bed, once per step after the other sources:
 *
 *   E = phi_E (theta - theta_c) |u| d^-0.2 / h  for theta > theta_c, else 0
 *   D = omega (1 - C_a)^m C_a,   C_a = min(2 c, 1 - p)
 *
 * (Benkhaldoun et al. 2012, Eqs. 5 and 7; Simpson and Castelltort 2006,
 * Eq. 10), with theta = u*^2 / (s g d) and u*^2 = g n^2 |u|^2 / h^(1/3) from
 * the Manning coefficient n of each cell (the papers take u* from a Darcy
 * factor). With k = D / hc at the start of the step, held over the step,
 * hc moves exactly along hc_t = E - k hc: the update is exact when k does not
 * change in the step (m = 0 with 2 c <= 1 - p), keeps hc at 0 or above, and
 * needs no bound on the step.
 *
 * Bed. The net exchange X of the step (volume per area into the water) is
 * held in the field bed_change, -X / (1 - p) per step, m. With
 * flume.sediment.bed_change = 1 the bed is the bed of the start plus that
 * field, and the depth gains X / (1 - p) (Simpson and Castelltort 2006,
 * Eqs. 1 and 5): the surface does not move in the exchange itself. The
 * deposition of a step is limited so that the depth stays at 0 or above.
 * The momentum stays that of clear water.
 *
 * A cell whose depth h is at or below flume.dry_depth at the end of a step
 * neither erodes nor settles: its sediment moves on with its water, so that
 * a uniform concentration stays uniform at a wet-dry front. Sediment above
 * (1 - p) h, all of it once the cell is empty, lies on the bed (in
 * bed_change; with bed_change = 1 the bed rises by that volume over 1 - p
 * and the depth is left as it is).
 *
 * The balance of the sediment is written to sediment_balance.txt.
 */
class Sediment : public Source
{
public:
    //! The sediment of `in` on the boxes of `ba` and `dm`. `bed` is the bed
    //! of the flood (its valid cells are the bed of the start); with
    //! flume.sediment.bed_change = 1 apply() changes it, and the caller fills
    //! its ghost cells again. `manning` is the Manning coefficient of each
    //! cell (may be null when flume.sediment.erosion_coefficient is 0).
    //! `burn` (may be null) gives the severity class of each cell for
    //! flume.sediment.burn_erosion_factors. `state` gives the depth of the
    //! start for flume.sediment.initial_concentration.
    Sediment (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
              const amrex::DistributionMapping& dm, amrex::MultiFab& bed,
              const amrex::MultiFab& state, const amrex::MultiFab* manning, const Burn* burn);

    [[nodiscard]] std::string name () const override { return "sediment"; }

    //! The exchange with the bed over the step (see the class comment).
    void apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real dt) override;

    //! With bed_change = 1 the depth gains the pores of the eroded bed.
    [[nodiscard]] std::string balance_name () const override
    {
        return m_bed_change ? "sediment_exchange" : std::string();
    }
    [[nodiscard]] double balance_volume () const override { return m_water_volume; }

    [[nodiscard]] std::vector<PlotField> plot_fields () const override
    {
        return {{"concentration", &m_conc}, {"bed_change", &m_deposit}};
    }

    void write_checkpoint (CheckpointWriter& chk) const override;
    void read_checkpoint (const CheckpointReader& chk) override;

    //! Whether erosion and deposition change the bed.
    [[nodiscard]] bool changes_bed () const { return m_bed_change; }

    //! hc, the sediment volume per area of each cell, m (one component, one
    //! ghost cell): hc / h is the concentration that the quadratic friction
    //! law takes (FLUME_Friction.H).
    [[nodiscard]] const amrex::MultiFab& sediment_volume () const { return m_hc; }

    //! Fill the ghost cells of hc as advect() does: those inside the domain
    //! and across a periodic side copy their cell, those outside hold none.
    void fill_ghost_cells ();

    //! The transport of a stage of `dt`, s: the sediment crosses each face
    //! with the mass flux of `flux` (after limit_outflow) times the
    //! concentration of the cell it leaves, from `state` before its update.
    //! `dt_weight` is the part of the step the stage counts for in the
    //! balance (half the step for a stage of the two-stage step).
    void advect (const amrex::Array<amrex::MultiFab, 2>& flux, const amrex::MultiFab& state,
                 amrex::Real dt, double dt_weight);

    //! Keep hc at the start of a two-stage step.
    void save_old ();

    //! The mean of hc with the hc save_old() kept, after the second stage.
    void average ();

    //! Before the bed of the checkpoint is compared with the bed of the
    //! inputs: check that `chk` holds the sediment of these inputs (fails
    //! otherwise), and with bed_change = 1 set the valid cells of `bed` to
    //! the bed of the start plus the bed_change of `chk`. The caller fills
    //! the ghost cells.
    void restore_bed (const CheckpointReader& chk, amrex::MultiFab& bed);
    //! The concentration field from the restored state and sediment, after
    //! read_checkpoint.
    void restored (const amrex::MultiFab& state) { update_conc(state); }

    //! The volume of sediment in the water at the start and the header and
    //! line of step 0 of sediment_balance.txt, at time t0.
    void start (double t0);

    //! One line of sediment_balance.txt at step `step`, time `time`, s.
    //! Collective.
    void log (int step, double time);

    //! Continue sediment_balance.txt from step `step` (see
    //! WaterBalance::resume). Collective.
    void resume (int step, bool keep_step);

private:
    amrex::Geometry m_geom;
    amrex::MultiFab m_hc;      //!< sediment volume per area, m (ghost cells: 1)
    amrex::MultiFab m_hc_old;  //!< hc at the start of a two-stage step
    amrex::MultiFab m_deposit; //!< bed_change: net deposit since the start, m
    amrex::MultiFab m_bed0;    //!< the bed of the start (bed_change = 1)
    amrex::MultiFab m_erode;   //!< phi_E of each cell, m^1.2
    amrex::MultiFab m_conc;    //!< concentration for the plotfiles
    amrex::Array<amrex::MultiFab, 2> m_sflux;  //!< sediment flux on faces, m2/s
    amrex::MultiFab* m_bed = nullptr;
    const amrex::MultiFab* m_manning = nullptr;

    double m_critical_shields = 0.0;
    double m_grain_diameter = 0.0;
    double m_relative_density = 0.0;
    double m_settling_velocity = 0.0;
    double m_hindered_exponent = 0.0;
    double m_porosity = 0.0;
    double m_erosion_coefficient = 0.0;
    amrex::Array<double, 3> m_burn_factors{{1.0, 1.0, 1.0}};
    bool m_burn = false;
    bool m_bed_change = false;
    amrex::Real m_dry_depth = amrex::Real(0.0);
    int m_log_int = 0;

    // Totals of this rank, m3, since the start (compensated sums).
    double m_from_bed = 0.0;       //!< net sediment from the bed into the water
    double m_from_bed_carry = 0.0;
    double m_out = 0.0;            //!< sediment out through the edge of the domain
    double m_out_carry = 0.0;
    double m_water_volume = 0.0;   //!< water added by the exchange (bed_change = 1)
    double m_water_carry = 0.0;
    double m_suspended0 = 0.0;     //!< sediment in the water at the start (all ranks)
    std::ofstream m_file;          //!< open on the I/O rank only

    //! The parameters checked on restart, in a fixed order.
    [[nodiscard]] std::vector<double> parameters () const;
    //! Fail unless `chk` holds a sediment with these parameters.
    void check_parameters (const CheckpointReader& chk) const;
    //! The concentration field of the plotfiles from hc and the depth.
    void update_conc (const amrex::MultiFab& state);
    void write_line (int step, double time);
    void open_file (int resume_step, bool keep_step);
};

} // namespace flume

#endif
