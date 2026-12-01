#ifndef FLUME_CULVERTS_H_
#define FLUME_CULVERTS_H_

#include "FLUME_Inputs.H"
#include "FLUME_Source.H"

#include <AMReX_Geometry.H>
#include <AMReX_IntVect.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <string>
#include <vector>

namespace flume {

/**
 * The discharge, m3/s, of a rectangular barrel `width` wide and `height`
 * high, m, with the discharge coefficient `coefficient`, under the gravity
 * `gravity`, m/s2. `head` is the surface elevation of the higher end above
 * the floor of the barrel, m, and `tail` that of the lower end (below 0 when
 * the lower surface is under the floor; never above `head`).
 *
 *   y = min(max(tail, 2 head / 3), height)       depth of the flow in the barrel
 *   Q = coefficient width y sqrt(2 g (head - max(tail, y)))
 *
 * 0 when `head` is not above 0. The four cases of
 * Docs/sphinx_doc/theory/SourceTerms.rst (critical flow at a free outlet, a
 * drowned outlet, a full barrel with a free outlet, a full barrel under
 * water at both ends) are the branches of the min and the two max, so Q is
 * continuous, rises with `head` and falls as `tail` rises, and is 0 when the
 * two levels are equal.
 */
double culvert_discharge (double head, double tail, double width, double height,
                          double coefficient, double gravity);

/**
 * A culvert (flume.culverts.<name>.*, Docs/sphinx_doc/theory/SourceTerms.rst):
 * a rectangular barrel between the cell that holds its first end and the
 * cell that holds its second end, for example under a road or rail
 * embankment that the bed raster shows as a dam.
 *
 * At the start of the culvert's step the surface elevations z + h of the two
 * cells give the direction, from the higher to the lower, and the discharge
 * Q of culvert_discharge(), with the head and the tail measured from
 * flume.culverts.<name>.invert, the floor of the barrel at its highest
 * point. The invert is at or above the bed of both cells; a lower one stops
 * the run in the first step (the bed is known then).
 *
 * Over a step the higher cell loses the depth
 *
 *   dh = min(Q dt / (dx dy), head, (level difference) / 2),
 *
 * so the culvert takes no water below its floor and does not carry the two
 * cells past equal levels, whatever the step. The cell keeps its velocity,
 * and a cell left at or below the dry depth holds no discharge
 * (remove_water). The lower cell gains the depth the higher one lost, with
 * no momentum, as the outlet of a pump. Both depths are changed with a
 * compensated sum.
 *
 * The culverts act after the pumps and before the evaporation, in the order
 * of flume.culverts.names (make_sources); a culvert sees the water the
 * culverts before it have moved. The column of a culvert in the water
 * balance is culvert_<name>_end1, the volume the cell of its first end has
 * gained (below 0: lost); the source CulvertEnd2 adds the column
 * culvert_<name>_end2. The two sum to 0 to round-off.
 *
 * With flume.culverts.<name>.flap_gate = 1 a flap gate at the second end
 * lets water out of the barrel there and shuts against water from that
 * side: in a step whose second cell is the higher, nothing moves. The gate
 * has no head loss of its own (the coefficient holds it) and no leak.
 *
 * The levels are those of the two cells, not of the water bodies around
 * them: a flowing culvert holds a drawdown in the cell it takes from and a
 * mound in the cell it fills, so it reads a smaller level difference than
 * that of the water bodies and passes less (SourceTerms.rst, Limitations).
 * The rise of the lower cell is not in the bound of the time step.
 *
 * Every rank holds the same numbers of a culvert: the depths of the two
 * cells are sent to every rank each step, and the arithmetic is done on the
 * host of every rank, in double precision.
 */
class Culvert : public Source
{
public:
    //! Find the cells (collective). Aborts, naming the key, when the two
    //! ends are one cell or when one of them is a building cell (`buildings`
    //! above 0; may be null).
    Culvert (const CulvertSpec& spec, const amrex::Geometry& geom,
             const amrex::MultiFab* buildings, amrex::Real dry_depth, amrex::Real gravity);

    [[nodiscard]] std::string name () const override { return "culvert_" + m_name; }

    //! Move the water of the step from ctx.time to ctx.time_end.
    void apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real dt) override;

    [[nodiscard]] std::string balance_name () const override { return name() + "_end1"; }

    //! The volume the cell of the first end has gained since the start, m3,
    //! on the I/O rank and 0 on the others: every rank holds the total.
    [[nodiscard]] double balance_volume () const override;

    //! The cells, the direction of the last flow, the totals and the
    //! rounding carried in the depths.
    void write_checkpoint (CheckpointWriter& chk) const override;
    void read_checkpoint (const CheckpointReader& chk) override;

    [[nodiscard]] const std::string& culvert_name () const { return m_name; }
    //! The volume the cell of end `e` (0 or 1) has gained since the start,
    //! m3 (every rank).
    [[nodiscard]] double gained (int e) const { return m_gained[e]; }

private:
    std::string m_name;
    amrex::IntVect m_cell[2];
    double m_width = 0.0;        //!< m
    double m_height = 0.0;       //!< m
    double m_invert = 0.0;       //!< m
    double m_coefficient = 0.0;
    bool m_flap_gate = false;    //!< water passes only from end 1 to end 2
    double m_gravity = 0.0;      //!< m/s2
    amrex::Real m_dry_depth = amrex::Real(0.0);
    double m_cell_area = 0.0;  //!< m2
    bool m_bed_known = false;  //!< the bed of the two cells is read (first step)
    double m_bed[2] = {0.0, 0.0};  //!< m
    int m_from = -1;  //!< the end the last flow came from; -1: no flow yet
    double m_gained[2] = {0.0, 0.0};        //!< volume each cell has gained, m3
    double m_gained_carry[2] = {0.0, 0.0};  //!< rounding carried in the sums m_gained
    double m_carry_take = 0.0;  //!< depth asked for and not yet taken (rounding), m
    double m_owed[2] = {0.0, 0.0};  //!< depth taken and not yet added to each cell (rounding), m
    //! name:i1:j1:i2:j2, in the checkpoint; a restart with other cells stops.
    std::vector<std::string> m_words;
};

/**
 * The column culvert_<name>_end2 of a culvert: the volume the cell of its
 * second end has gained. The culvert itself does the step (Culvert::apply);
 * this source changes nothing and keeps nothing. `culvert` must outlive it.
 */
class CulvertEnd2 : public Source
{
public:
    explicit CulvertEnd2 (const Culvert& culvert) : m_culvert(culvert) {}

    [[nodiscard]] std::string name () const override { return m_culvert.name() + "_end2"; }
    void apply (amrex::MultiFab& /*state*/, const SourceContext& /*ctx*/,
                amrex::Real /*dt*/) override {}
    [[nodiscard]] std::string balance_name () const override { return name(); }
    //! The volume the second cell has gained, m3, on the I/O rank and 0 on
    //! the others.
    [[nodiscard]] double balance_volume () const override;

private:
    const Culvert& m_culvert;
};

} // namespace flume

#endif
