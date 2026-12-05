#ifndef FLUME_SEWER_H_
#define FLUME_SEWER_H_

#include "FLUME_Drains.H"
#include "FLUME_Inputs.H"
#include "FLUME_Source.H"

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_IntVect.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <map>
#include <optional>
#include <string>
#include <vector>

namespace flume {

/**
 * The drainage network (flume.sewer.*, Docs/sphinx_doc/theory/SourceTerms.rst):
 * the pipes, manholes and outfalls of a SWMM input file, routed by EPA SWMM
 * 5.2 (the Storm Water Management Model of the US Environmental Protection
 * Agency, public domain), coupled to the surface through the storm-drain
 * inlets (FLUME_Drains.H) and the node cells.
 *
 * Each node that takes part has a surface cell, given by the nodes file
 * (flume.sewer.nodes_file, lines of a node name, x and y in m). The inlets
 * of a name with flume.drains.<name>.node send the water they take to that
 * node; the others still take it out of the model.
 *
 * SWMM steps first and the surface follows. At the time T, where the last
 * SWMM step ended (or the start of the run), SWMM takes its next routing
 * step, to T + dT, with the inflow of each coupled node
 *
 *   Q_in = (C - D) / dT_route,
 *
 * C the volume its inlets have taken since the start, D the volume given
 * to SWMM so far, dT_route the routing step of the .inp, which no SWMM step
 * exceeds. SWMM books Q_in dT, which is added to D: the water reaches SWMM
 * one step late, D never passes C, and a rest carries to the next step. An inflow that SWMM would zero (below its FLOW_TOL, 1e-5 cfs) is
 * not given and waits. The rate of water a full node cannot hold at the end
 * of the step, Q_ov (SWMM's node overflow, which it books as flooding,
 * Q_ov dT), is returned to the node's cell over the surface steps from T to
 * T + dT, which land on T + dT (start_step): each step adds Q_ov dt, and
 * the last adds the rest, so the cell gains Q_ov dT. The water enters with
 * no momentum, as at a pump outlet, with a compensated sum of the depth.
 *
 * SWMM runs on the I/O rank. Per SWMM step, the depths drained by the
 * coupled inlet cells are summed to the I/O rank (one value per cell, from
 * the rank that holds it, so the sum does not depend on the ranks), and the
 * overflow rates are sent to every rank.
 *
 * The water balance has the column `sewer_return`, the volume returned to
 * the surface; the water the coupled inlets take stays in the column
 * `drained`. The run prints SWMM's flow-routing continuity error and the
 * volumes given, returned and held back at the end.
 *
 * With flume.sewer.exchange = head (needs FLOW_ROUTING DYNWAVE), at the
 * start of each SWMM step:
 *
 *   - each outfall of the nodes file takes the water level eta = h + z of
 *     its cell as a fixed stage (swmm_setValue(swmm_NODE_HEAD)); its cell
 *     gains, over the step, the net flow of the outfall's links into it at
 *     the end of the step, and loses it when that flow runs back into the
 *     network. An outfall may share its cell with a junction: a manhole
 *     opening is an ORIFICE link of the .inp from the junction to an outfall
 *     at the rim, and SWMM moves the water both ways by its orifice law, in
 *     the same solve as the pipes (Docs/sphinx_doc/theory/SourceTerms.rst);
 *   - each coupled inlet cell drains by its own law, but not below the head
 *     H of its node (SWMM's, at the end of the step before): no lower than
 *     the depth H - z when H stands above its bed z (Drains::head_limit).
 * Each SWMM step then adds a line to sewer_exchange.txt: per node the head,
 * the level and the bed of its cell, and the net flow out of its links onto
 * the cell (outfalls only, 0 otherwise); then the level of each coupled
 * inlet cell.
 *
 * A restart replays SWMM from its start with the inflows (and outfall
 * stages) of every step the checkpoint holds, and stops unless SWMM reaches
 * the same times to the bit.
 * The checkpoint also keeps a hash of the .inp file, the node cells and the
 * node of each inlet name, and a restart with others stops.
 *
 * SWMM keeps its state in global variables: one network per process.
 */
class Sewer : public Source
{
public:
    //! Read the nodes file, open SWMM and start it (collective). Aborts
    //! when the SWMM built is not 5.2.x, and, naming the key, when the .inp
    //! file does not open, SWMM cannot open or start it, its flow units are
    //! not CMS, its routing step or duration is not above 0, it allows
    //! ponding at nodes or uses SWMM's own street inlets ([INLET_USAGE]) or
    //! an [EVENTS] section, a node of the nodes file is not in the
    //! network, lies outside the domain or in a building cell (`buildings`
    //! above 0; may be null), two nodes share a cell, or an inlet names a
    //! node the nodes file does not list. With flume.sewer.exchange = head
    //! any nodes may share a cell, and it stops when
    //! the .inp does not route by dynamic wave, an inlet names an outfall,
    //! or no inlet names a node and no node of the nodes file is an outfall;
    //! the limit of the inlets is set in `drains`. `drains` is null when the
    //! run has no inlets, which only head allows (an outfall then couples
    //! the network).
    Sewer (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
           const amrex::DistributionMapping& dm, Drains* drains,
           const amrex::MultiFab* buildings);
    ~Sewer () override;
    Sewer (const Sewer&) = delete;
    Sewer& operator= (const Sewer&) = delete;
    Sewer (Sewer&&) = delete;
    Sewer& operator= (Sewer&&) = delete;

    [[nodiscard]] std::string name () const override { return "sewer"; }

    //! Return the overflow (and with head the outfall flow) of the step from
    //! ctx.time to ctx.time_end to the node cells.
    void apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real dt) override;

    [[nodiscard]] std::string balance_name () const override { return "sewer_return"; }

    //! The volume returned to the node cells of this rank since the start, m3.
    [[nodiscard]] double balance_volume () const override;

    //! The largest rate a node cell gains or loses in the current SWMM step
    //! over the cell area, m/s.
    [[nodiscard]] double max_depth_rate (double t0, double t1) const override;

    //! At the end of a SWMM step, take the next one (collective), with the
    //! levels of `state` and `bed`. Returns the time it ends, which the
    //! surface steps land on.
    std::optional<double> start_step (double time, const amrex::MultiFab& state,
                                      const amrex::MultiFab& bed) override;

    //! Close SWMM, write its report and print the volumes (collective).
    void finish_run () override;

    void write_checkpoint (CheckpointWriter& chk) const override;
    void read_checkpoint (const CheckpointReader& chk) override;

    //! A cell and the index it is gathered into or scattered from.
    struct Pick
    {
        int i;
        int j;
        int slot;
    };

private:
    //! Abort when flume.stop_time is after the end of the SWMM run.
    void check_stop_time () const;
    //! One SWMM step from `time` (collective).
    void take_step (double time, const amrex::MultiFab& state, const amrex::MultiFab& bed);
    //! Set the limit of each coupled inlet cell in Drains::head_limit from
    //! m_limit (collective in nothing; each rank sets its own cells).
    void set_head_limit ();
    //! The volume each coupled node's inlets have taken since the start, m3,
    //! on the I/O rank (0 elsewhere). Collective.
    [[nodiscard]] std::vector<double> captured () const;

    const amrex::MultiFab* m_drained = nullptr;        //!< Drains::drained(); null without inlets
    const amrex::MultiFab* m_drained_carry = nullptr;  //!< Drains::drained_carry(); null without inlets
    Drains* m_drains = nullptr;  //!< for Drains::head_limit, with head and inlets only
    std::string m_inp;
    std::optional<double> m_stop_time;
    double m_area = 0.0;  //!< cell area, m2
    std::vector<std::string> m_names;   //!< nodes, in the order of the nodes file
    std::vector<amrex::IntVect> m_cell;  //!< surface cell of each node
    std::vector<int> m_index;            //!< SWMM index of each node (I/O rank)
    std::vector<char> m_owned;           //!< the node's cell is on this rank
    std::map<int, std::vector<Pick>> m_node_bins;   //!< by box: owned node cells
    std::map<int, std::vector<Pick>> m_inlet_bins;  //!< by box: coupled inlet cells
    std::vector<int> m_slot_node;  //!< node of each coupled inlet cell
    std::vector<std::string> m_words;  //!< inp:<hash>, then name:i:j per node

    // flume.sewer.exchange = head
    bool m_head = false;
    std::vector<char> m_outfall;  //!< the node is an outfall (every rank)
    std::vector<int> m_outfalls;  //!< the nodes that are outfalls, in order
    //! Per outfall of m_outfalls, its links: SWMM index and +1 when the link
    //! runs into the outfall in the .inp, -1 when out of it (I/O rank)
    std::vector<std::vector<std::pair<int, int>>> m_outfall_links;
    //! Per node, the first node listed before it in its cell, or -1: the
    //! water of both goes to the cell through that node (every rank)
    std::vector<int> m_cell_first;
    //! Per coupled inlet cell, the depth it does not drain below, m (every rank)
    std::vector<double> m_limit;
    std::vector<double> m_q_x;  //!< net flow of each outfall onto its cell, m3/s (every rank)
    double m_outfall_net = 0.0;  //!< net volume out of the outfalls, m3 (I/O rank)
    amrex::Real m_dry_depth = amrex::Real(0.0);  //!< flume.dry_depth, m
    std::string m_nodes_path;  //!< flume.sewer.nodes_file
    bool m_log_started = false;  //!< sewer_exchange.txt is begun (I/O rank)

    bool m_open = false;  //!< SWMM is open (I/O rank)
    double m_duration = 0.0;    //!< the SWMM run, s
    double m_route_step = 0.0;  //!< the routing step of the .inp, s

    bool m_started = false;  //!< the first SWMM step is taken
    bool m_ended = false;    //!< SWMM has reached the end of its run
    double m_t0 = 0.0;    //!< the time of the start of the SWMM run, s
    //! The start of the current SWMM step, s: written to the checkpoint and
    //! read back with the other times of sewer/time, and not used otherwise
    double m_prev = 0.0;
    double m_next = 0.0;  //!< its end, s
    double m_dt_prev = 0.0;  //!< the last SWMM step, s
    std::vector<double> m_q_out;   //!< overflow rate of each node, m3/s (every rank)
    std::vector<double> m_owed;    //!< volume still to return in this step, m3 (owner)
    std::vector<double> m_carry;   //!< depth not yet added (rounding), m (owner)
    std::vector<double> m_returned;        //!< volume returned, m3 (owner)
    std::vector<double> m_returned_carry;  //!< rounding carried in m_returned (owner)
    std::vector<double> m_given;   //!< volume given to SWMM, m3 (I/O rank)
    double m_lost = 0.0;  //!< overflow of the nodes not in the nodes file, m3 (I/O rank)
    //! The largest volume given to SWMM ahead of a node's inlets, m3 (I/O rank).
    double m_ahead = 0.0;
    //! Per SWMM step: SWMM's time at its end, ms, then the inflow of each
    //! node, m3/s, then with head the stage of each outfall, m (I/O rank).
    std::vector<double> m_history;
    long long m_steps = 0;
};

} // namespace flume

#endif
