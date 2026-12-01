#ifndef FLUME_BRIDGES_H_
#define FLUME_BRIDGES_H_

#include "FLUME_Checkpoint.H"
#include "FLUME_FaceLine.H"
#include "FLUME_Inputs.H"
#include "FLUME_Source.H"

#include <AMReX_Array.H>
#include <AMReX_Extension.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MultiFab.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <string>
#include <vector>

namespace flume {

class Weirs;

/**
 * Discharge through the opening of a bridge per metre of face, m2/s, from the
 * head `head` and the tail water `tail` over the bed of the face, m, the
 * height of the opening `opening` (low chord over the bed of the face, m)
 * and the coefficient `coefficient` (Docs/sphinx_doc/theory/Bridges.rst):
 *
 *   q = C y sqrt(2 g (H - max(T, y))) ,   y = min(max(T, 2 H / 3), D) .
 *
 * The law of a culvert (culvert_discharge, FLUME_Culverts.H) with a width of
 * 1 m: critical flow under the deck, a drowned opening, or a full opening.
 * Zero when the head is not above 0 and when the tail water is not below the
 * head. A head or a tail water that is not a number gives zero.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
bridge_opening_discharge (amrex::Real head, amrex::Real tail, amrex::Real opening,
                          amrex::Real coefficient, amrex::Real gravity) noexcept
{
    const amrex::Real zero = amrex::Real(0.0);
    if (!(head > zero) || !(tail < head)) { return zero; }
    const amrex::Real critical = amrex::Real(2.0) * head / amrex::Real(3.0);
    const amrex::Real y_free = (tail > critical) ? tail : critical;
    const amrex::Real y = (y_free < opening) ? y_free : opening;
    const amrex::Real drop = head - ((tail > y) ? tail : y);
    if (!(drop > zero)) { return zero; }
    return coefficient * y * std::sqrt(amrex::Real(2.0) * gravity * drop);
}

/**
 * The weight of the law of the bridge in the flux of a face, from the head
 * `head` (the higher surface over the bed of the face, m) and the height of
 * the opening `opening` (> 0, m):
 *
 *   w = min(max((H - D) / (D / 2), 0), 1) .
 *
 * 0 while the water is below the low chord (the face keeps the flux of the
 * scheme), 1 once it stands half the opening above it. A head that is not a
 * number gives 0.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
bridge_weight (amrex::Real head, amrex::Real opening) noexcept
{
    const amrex::Real zero = amrex::Real(0.0);
    const amrex::Real one = amrex::Real(1.0);
    const amrex::Real w = (head - opening) / (amrex::Real(0.5) * opening);
    if (!(w > zero)) { return zero; }
    return (w < one) ? w : one;
}

/**
 * The bridges of the run (flume.bridges.*): a line of cell faces under a
 * deck, from the low chord to the high chord.
 *
 * On each face, in every stage of the step, with z_f the higher bed of the
 * two cells, D = low chord - z_f the height of the opening and H and T the
 * higher and the lower surface over z_f:
 *
 *  - while H <= D, the face keeps the flux of the scheme, bit for bit: a
 *    bridge whose deck the water does not reach changes nothing;
 *  - above, the flux is (1 - w) times that of the scheme plus w times that
 *    of the law (bridge_weight): w rises from 0 at the low chord to 1 at
 *    half the opening above it, so the flux is continuous in the depth;
 *  - the law is the discharge through the opening (bridge_opening_discharge,
 *    with .opening_coefficient) plus that over the deck (weir_discharge, with
 *    the crest at the high chord and .deck_coefficient), per metre, from the
 *    cell with the higher surface. It is no more than a quarter of the level
 *    difference of the two cells in the stage, over the largest number of
 *    bridge faces either cell has, as for a weir (FLUME_Weirs.H);
 *  - in the law, the water carries the velocity of the cell it leaves, and
 *    the flux holds the pressure of the high side; the bed-slope term of the
 *    cell on the low side is corrected by w times the difference.
 *
 * The outflow limit of the scheme then acts on these fluxes as on the others.
 * Piers are not modelled, and the velocity of approach is not in the head.
 *
 * Each bridge keeps the volume that has crossed it towards higher
 * coordinates (add_volume), per rank, with a compensated sum. The sources
 * BridgeSide put it in the water-balance log and in the checkpoint.
 */
class Bridges
{
public:
    //! Places the bridges of `in` on the faces of `geom`, as weirs are
    //! placed (place_face_line). `bed` is the bed with the buildings added,
    //! `buildings` (may be null) the building height and `weirs` (may be
    //! null) the weirs of the run. Aborts, naming the key, also when a bridge
    //! shares a face with another or lies one cell from one across the same
    //! direction, when a cell beside a bridge is also beside a weir (unless
    //! the two lie on one grid line and share no face), when a building cell
    //! is beside it or when the low chord is not above the bed of a cell
    //! beside it. Collective. Prints one line per bridge.
    Bridges (const Inputs& in, const amrex::Geometry& geom, const amrex::MultiFab& bed,
             const amrex::MultiFab* buildings, const Weirs* weirs);

    [[nodiscard]] bool empty () const { return m_bridges.empty(); }
    [[nodiscard]] int size () const { return static_cast<int>(m_bridges.size()); }
    [[nodiscard]] const std::string& name (int b) const { return m_bridges[static_cast<std::size_t>(b)].name; }
    //! The faces of bridge `b` and the cells beside them.
    [[nodiscard]] const FaceLine& line (int b) const { return m_bridges[static_cast<std::size_t>(b)].line; }

    //! Blend the law into the fluxes the scheme left on the faces of the
    //! bridges. `state` and `bed` are those compute_fluxes took (with their
    //! filled ghost cells), `order` the order of the scheme and `dt` the step
    //! of the stage.
    void set_fluxes (amrex::Array<amrex::MultiFab, 2>& flux, const amrex::MultiFab& state,
                     const amrex::MultiFab& bed, amrex::Real gravity, amrex::Real dry_depth,
                     amrex::Real dt, int order, bool wet_bed_slope) const;

    //! Correct the bed-slope term of the cells on the low side of the faces,
    //! after compute_bed_source of the same `order`, by the weight of the law.
    void fix_bed_source (amrex::MultiFab& source, const amrex::MultiFab& state,
                         const amrex::MultiFab& bed, amrex::Real gravity, amrex::Real dry_depth,
                         int order, bool wet_bed_slope) const;

    //! Add the volume that crosses each bridge in a stage of weight
    //! `dt_weight`, s, from the limited fluxes.
    void add_volume (const amrex::Array<amrex::MultiFab, 2>& flux, double dt_weight);

    //! The volume, m3, that has crossed bridge `b` towards higher coordinates
    //! through the faces of this rank since the start of the run.
    [[nodiscard]] double volume (int b) const;

    //! Write and read back the faces and the volume of bridge `b`. Collective.
    void write_checkpoint (int b, CheckpointWriter& chk) const;
    void read_checkpoint (int b, const CheckpointReader& chk);

private:
    struct Bridge
    {
        std::string name;
        FaceLine line;                                      //!< the faces and the cells beside them
        amrex::Real low_chord = amrex::Real(0.0);           //!< m
        amrex::Real high_chord = amrex::Real(0.0);          //!< m
        amrex::Real opening_coefficient = amrex::Real(0.0); //!< -
        amrex::Real deck_coefficient = amrex::Real(0.0);    //!< -
        double volume = 0.0;       //!< m3 towards higher coordinates, this rank
        double carry = 0.0;        //!< rounding of `volume`
    };

    amrex::Geometry m_geom;
    std::vector<Bridge> m_bridges;
    amrex::iMultiFab m_count;  //!< the number of bridge faces of each cell, 1 ghost cell
};

/**
 * One of the two water-balance columns of a bridge: bridge_<name>_lo, the
 * volume the cells on the side of the lower coordinate have gained through
 * the bridge (below 0 for a loss), or bridge_<name>_hi, that of the other
 * side. The two sum to 0. The source changes nothing in the state: the
 * bridge acts in the stages of the step (Bridges). The source of the lower
 * side holds the checkpoint of the bridge.
 */
class BridgeSide final : public Source
{
public:
    //! `bridges` must outlive the source; `b` is the bridge, `high` the side.
    BridgeSide (Bridges& bridges, int b, bool high) : m_bridges(bridges), m_b(b), m_high(high) {}

    [[nodiscard]] std::string name () const override
    {
        return "bridge_" + m_bridges.name(m_b) + (m_high ? "_hi" : "_lo");
    }
    void apply (amrex::MultiFab& /*state*/, const SourceContext& /*ctx*/, amrex::Real /*dt*/) override {}
    [[nodiscard]] std::string balance_name () const override { return name(); }
    [[nodiscard]] double balance_volume () const override
    {
        const double v = m_bridges.volume(m_b);
        // 0 and not -0 before any water has crossed.
        return (m_high || v == 0.0) ? v : -v;
    }
    void write_checkpoint (CheckpointWriter& chk) const override
    {
        if (!m_high) { m_bridges.write_checkpoint(m_b, chk); }
    }
    void read_checkpoint (const CheckpointReader& chk) override
    {
        if (!m_high) { m_bridges.read_checkpoint(m_b, chk); }
    }

private:
    Bridges& m_bridges;
    int m_b;
    bool m_high;
};

} // namespace flume

#endif
