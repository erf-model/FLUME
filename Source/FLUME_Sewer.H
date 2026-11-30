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
 * `drained`. The run prints SWMM's continuity errors and the volumes given,
 * returned and held back at the end.
 *
 * A restart replays SWMM from its start with the inflows of every step the
 * checkpoint holds, and stops unless SWMM reaches the same times to the bit.
 * The checkpoint also keeps a hash of the .inp file, the node cells and the
 * node of each inlet name, and a restart with others stops.
 *
 * SWMM keeps its state in global variables: one network per process.
 */
class Sewer : public Source
{
public:
    //! Read the nodes file, open SWMM and start it (collective). Aborts,
    //! naming the key, when the .inp file does not open or its flow units
    //! are not CMS, it allows ponding at nodes or uses SWMM's own street
    //! inlets ([INLET_USAGE]), a node of the nodes file is not in the
    //! network, lies outside the domain or in a building cell (`buildings`
    //! above 0; may be null), two nodes share a cell, or an inlet names a
    //! node the nodes file does not list.
    Sewer (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
           const amrex::DistributionMapping& dm, const Drains& drains,
           const amrex::MultiFab* buildings);
    ~Sewer () override;
    Sewer (const Sewer&) = delete;
    Sewer& operator= (const Sewer&) = delete;
    Sewer (Sewer&&) = delete;
    Sewer& operator= (Sewer&&) = delete;

    [[nodiscard]] std::string name () const override { return "sewer"; }

    //! Return the overflow of the step from ctx.time to ctx.time_end to the
    //! node cells.
    void apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real dt) override;

    [[nodiscard]] std::string balance_name () const override { return "sewer_return"; }

    //! The volume returned to the node cells of this rank since the start, m3.
    [[nodiscard]] double balance_volume () const override;

    //! The largest overflow rate of the current SWMM step over the cell
    //! area, m/s.
    [[nodiscard]] double max_depth_rate (double t0, double t1) const override;

    //! At the end of a SWMM step, take the next one (collective). Returns
    //! the time it ends, which the surface steps land on.
    std::optional<double> start_step (double time) override;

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
    void take_step (double time);
    //! The volume each coupled node's inlets have taken since the start, m3,
    //! on the I/O rank (0 elsewhere). Collective.
    [[nodiscard]] std::vector<double> captured () const;

    const amrex::MultiFab* m_drained = nullptr;        //!< Drains::drained()
    const amrex::MultiFab* m_drained_carry = nullptr;  //!< Drains::drained_carry()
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

    bool m_open = false;  //!< SWMM is open (I/O rank)
    double m_duration = 0.0;    //!< the SWMM run, s
    double m_route_step = 0.0;  //!< the routing step of the .inp, s

    bool m_started = false;  //!< the first SWMM step is taken
    bool m_ended = false;    //!< SWMM has reached the end of its run
    double m_t0 = 0.0;    //!< the time of the start of the SWMM run, s
    double m_prev = 0.0;  //!< the start of the current SWMM step, s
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
    //! node, m3/s (I/O rank).
    std::vector<double> m_history;
    long long m_steps = 0;
};

} // namespace flume

#endif
