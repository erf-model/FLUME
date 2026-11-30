#ifndef FLUME_WEIRS_H_
#define FLUME_WEIRS_H_

#include "FLUME_Checkpoint.H"
#include "FLUME_Inputs.H"
#include "FLUME_Source.H"

#include <AMReX_Array.H>
#include <AMReX_Box.H>
#include <AMReX_Extension.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Math.H>
#include <AMReX_MultiFab.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <string>
#include <vector>

namespace flume {

/**
 * Discharge over a weir per metre of crest, m2/s, from the head `head` and
 * the tail water `tail`, both over the crest, m (the tail water is below 0
 * when the lower surface is under the crest), with the discharge coefficient
 * `coefficient` (Docs/sphinx_doc/theory/Weirs.rst):
 *
 *   q = C y sqrt(2 g (H - y)) ,   y = max(T, 2 H / 3) .
 *
 * y is the depth over the crest: the critical depth 2 H / 3 unless the tail
 * water stands above it. With T <= 2 H / 3 this is the broad-crested weir,
 * C (2/3)^(3/2) sqrt(g) H^(3/2); above, the drowned weir C T sqrt(2 g (H - T)).
 * Zero when the head is not above 0 and when the tail water is not below the
 * head. A head or a tail water that is not a number gives zero.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
weir_discharge (amrex::Real head, amrex::Real tail, amrex::Real coefficient,
                amrex::Real gravity) noexcept
{
    const amrex::Real zero = amrex::Real(0.0);
    if (!(head > zero) || !(tail < head)) { return zero; }
    const amrex::Real critical = amrex::Real(2.0) * head / amrex::Real(3.0);
    const amrex::Real y = (tail > critical) ? tail : critical;
    const amrex::Real drop = head - y;
    if (!(drop > zero)) { return zero; }
    return coefficient * y * std::sqrt(amrex::Real(2.0) * gravity * drop);
}

/**
 * The weirs of the run (flume.weirs.*): on the faces of each weir the
 * discharge law of weir_discharge takes the place of the flux of the scheme.
 *
 * A weir is a straight line of cell faces along x or along y, inside the
 * domain, with a crest elevation and a discharge coefficient. On each of its
 * faces, in every stage of the step:
 *
 *  - the mass flux is the discharge of the law per metre, from the cell with
 *    the higher surface to the other, read from the two cells themselves (at
 *    both orders of the scheme). It is no more than a quarter of the
 *    level difference of the two cells in the stage, over the largest
 *    number of weir faces either cell has (1, or 2 where weirs cross or
 *    turn a corner): about what a face of the scheme moves at the largest
 *    step, so the weirs ask no shorter step. (The law alone takes less than the
 *    water over the crest in a stage: at most 0.55 C cfl of it, with the
 *    coefficient C <= 1.5 and flume.cfl <= 1.) A cell at or below the dry
 *    depth gives nothing;
 *  - the water carries the velocity of the cell it leaves, in both
 *    directions: that cell keeps its velocity;
 *  - the pressure of each side acts on the weir and not on the other side:
 *    the face is a wall for it. The flux holds the pressure of the cell on
 *    the high side of the face, and the bed-slope term of the cell on the
 *    low side is corrected by the difference (fix_bed_source), with the
 *    depths the scheme itself presents to the face, so water at rest stays
 *    at rest as it does without the weir.
 *
 * The outflow limit of the scheme (limit_outflow) then acts on these fluxes
 * as on the others, so no depth falls below 0.
 *
 * Each weir keeps the volume that has crossed it towards higher coordinates
 * (add_volume), per rank, with a compensated sum. The sources WeirSide put it
 * in the water-balance log and in the checkpoint.
 *
 * The kernels are in free functions of FLUME_Weirs.cpp and capture no member.
 * The placement in the constructor is done in double precision with a
 * tolerance, so single and double precision give the same faces.
 */
class Weirs
{
public:
    //! Places the weirs of `in` on the faces of `geom`. `bed` is the bed with
    //! the buildings added and `buildings` (may be null) the building height.
    //! Aborts, naming the key, when a weir is not along x or y, lies on the
    //! edge of the domain or outside it, or midway between two grid lines,
    //! holds no face, shares a face with another weir or lies one cell from
    //! one across the same direction, has a building cell beside it or has its crest below
    //! the bed of a cell beside it. Collective. Prints one line per weir.
    Weirs (const Inputs& in, const amrex::Geometry& geom, const amrex::MultiFab& bed,
           const amrex::MultiFab* buildings);

    [[nodiscard]] bool empty () const { return m_weirs.empty(); }
    [[nodiscard]] int size () const { return static_cast<int>(m_weirs.size()); }

    //! The cells beside the faces whose fluxes set_fluxes writes
    //! (FLUME_DryBoxes.H: their boxes are never left out of a stage).
    [[nodiscard]] std::vector<amrex::Box> face_cells () const;
    [[nodiscard]] const std::string& name (int w) const { return m_weirs[static_cast<std::size_t>(w)].name; }

    //! Replace the fluxes of the faces of the weirs. `state` and `bed` are
    //! those compute_fluxes took (with their filled ghost cells), `order`
    //! the order of the scheme (flume.order) and `dt` the step of the stage.
    void set_fluxes (amrex::Array<amrex::MultiFab, 2>& flux, const amrex::MultiFab& state,
                     const amrex::MultiFab& bed, amrex::Real gravity, amrex::Real dry_depth,
                     amrex::Real dt, int order) const;

    //! Correct the bed-slope term of the cells on the low side of the faces
    //! of the weirs, after compute_bed_source of the same `order`.
    void fix_bed_source (amrex::MultiFab& source, const amrex::MultiFab& state,
                         const amrex::MultiFab& bed, amrex::Real gravity, amrex::Real dry_depth,
                         int order) const;

    //! Add the volume that crosses each weir in a stage of weight
    //! `dt_weight`, s, from the limited fluxes.
    void add_volume (const amrex::Array<amrex::MultiFab, 2>& flux, double dt_weight);

    //! The volume, m3, that has crossed weir `w` towards higher coordinates
    //! through the faces of this rank since the start of the run.
    [[nodiscard]] double volume (int w) const;

    //! Write and read back the faces and the volume of weir `w`. Collective.
    void write_checkpoint (int w, CheckpointWriter& chk) const;
    void read_checkpoint (int w, const CheckpointReader& chk);

private:
    struct Weir
    {
        std::string name;
        int d = 0;                 //!< the faces lie across direction d
        amrex::Box faces;          //!< the faces, of the type of flux[d]
        amrex::Box high;           //!< the cells on the high side of the faces
        amrex::Box low;            //!< the cells on the low side
        amrex::Real crest = amrex::Real(0.0);        //!< m
        amrex::Real coefficient = amrex::Real(0.0);  //!< -
        double volume = 0.0;       //!< m3 towards higher coordinates, this rank
        double carry = 0.0;        //!< rounding of `volume`
    };

    amrex::Geometry m_geom;
    std::vector<Weir> m_weirs;
    amrex::iMultiFab m_count;  //!< the number of weir faces of each cell, 1 ghost cell
};

/**
 * One of the two water-balance columns of a weir: weir_<name>_lo, the volume
 * the cells on the side of the lower coordinate have gained through the weir
 * (below 0 for a loss), or weir_<name>_hi, that of the other side. The two
 * sum to 0. The source changes nothing in the state: the weir acts in the
 * stages of the step (Weirs). The source of the lower side holds the
 * checkpoint of the weir.
 */
class WeirSide final : public Source
{
public:
    //! `weirs` must outlive the source; `w` is the weir, `high` the side.
    WeirSide (Weirs& weirs, int w, bool high) : m_weirs(weirs), m_w(w), m_high(high) {}

    [[nodiscard]] std::string name () const override
    {
        return "weir_" + m_weirs.name(m_w) + (m_high ? "_hi" : "_lo");
    }
    void apply (amrex::MultiFab& /*state*/, const SourceContext& /*ctx*/, amrex::Real /*dt*/) override {}
    [[nodiscard]] std::string balance_name () const override { return name(); }
    [[nodiscard]] double balance_volume () const override
    {
        const double v = m_weirs.volume(m_w);
        // 0 and not -0 before any water has crossed.
        return (m_high || v == 0.0) ? v : -v;
    }
    void write_checkpoint (CheckpointWriter& chk) const override
    {
        if (!m_high) { m_weirs.write_checkpoint(m_w, chk); }
    }
    void read_checkpoint (const CheckpointReader& chk) override
    {
        if (!m_high) { m_weirs.read_checkpoint(m_w, chk); }
    }

private:
    Weirs& m_weirs;
    int m_w;
    bool m_high;
};

} // namespace flume

#endif
