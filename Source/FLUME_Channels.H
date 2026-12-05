#ifndef FLUME_CHANNELS_H_
#define FLUME_CHANNELS_H_

#include "FLUME_Checkpoint.H"
#include "FLUME_Inputs.H"
#include "FLUME_Source.H"
#include "FLUME_TimeTable.H"

#include <AMReX_Array.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace flume {

class Weirs;
class Bridges;

//! A cell of a channel on one box: its place in the list of all channel
//! cells and its index.
struct ChannelCell
{
    int p = 0;
    int i = 0;
    int j = 0;
};

//! A face between two cells of a channel, on the faces of one box: the
//! mass flux of the floodplain across it is scaled by `psi`.
struct ChannelFace
{
    int d = 0;  //!< the face lies across direction d
    int i = 0;  //!< face (i, j) of flux[d], between cell (i, j) - e_d and (i, j)
    int j = 0;
    amrex::Real psi = amrex::Real(1.0);
};

/**
 * Sub-grid channels (flume.channels.*; Neal, Schumann and Bates 2012,
 * Docs/sphinx_doc/theory/Channels.rst): rivers narrower than a cell.
 *
 * A channel is a path of cells, upstream first, each holding a rectangular
 * channel of width w (below the cell size) and bed elevation z_c (below the
 * bed z of the cell, its bank). The water of a channel cell has one level:
 *
 *  - below the bank the water stands in the channel only, with the depth D
 *    (0 <= D <= d = z - z_c) and the volume w dx D;
 *  - above the bank the channel is full (D = d) and the water above the bank
 *    covers the whole cell: the depth h of the state, the volume dx^2 h.
 *
 * The flow depth of the channel is H = D + h. The discharge Q along the path
 * (m3/s, positive downstream) and D are held here; h, hu and hv stay in the
 * state, where the floodplain scheme moves them.
 *
 * The channels follow the one-dimensional shallow-water equations with a
 * varying width, in the scheme of the floodplain: HLLC fluxes from the
 * hydrostatic reconstruction of the two sides of a face (second order at
 * flume.order = 2, with a ghost neighbour beyond each end), times the mean
 * face width w_f = (w_L + w_R) / 2; the bed-slope and width terms as the
 * pressure each cell presents to its faces, so that still water stays
 * still; Manning friction, solved exactly at the new Q, with
 * R = w H / (w + 2 H). The water of the floodplain on
 * a face between two cells of a channel crosses dx - w_f and not dx: its
 * mass flux is scaled by psi = 1 - w_f / dx (Neal et al. 2012, Eq. 13). The
 * momentum fluxes and the bed-slope term stay those of a unit width, so the
 * unit discharge of the floodplain follows the same balance as elsewhere and
 * still water stays still.
 *
 * One stage of the step (Flood::advance_stage):
 *
 *  - start_stage: the water of the floodplain of a cell whose channel is not
 *    full fills the channel (exchange), then the channel fluxes from the
 *    state at the start of the stage;
 *  - scale_fluxes: the floodplain mass fluxes on the channel faces, before
 *    limit_outflow;
 *  - limit: after limit_outflow, a channel cell gives no more water than it
 *    holds less what its floodplain gives away (both use the same volume);
 *  - finish_stage: after update_state, the new volume of each channel cell
 *    is shared again between channel and floodplain at one level, and Q
 *    takes its fluxes and friction.
 *
 * At second order the channel takes the two stages and the mean of the
 * step (save_old, average), as the state does. The sources act on the floodplain only; the water they
 * leave on a channel cell whose channel is not full fills it at the end of
 * the step (exchange).
 *
 * The cells of all the channels are in one list, the same on every rank:
 * each rank gathers the depth h of the cells of its boxes (a sum over the
 * ranks, to which only the owner of each cell gives a value, so the result
 * is the same to the bit on any number of ranks), and the channels advance
 * on every rank alike. Each rank writes back the cells of its own boxes.
 * The kernels are free functions of FLUME_Channels.cpp and capture no
 * member.
 */
class Channels
{
public:
    /**
     * Place the channels of `in` on the grid of `geom`, read their files and
     * set their water from the level surface of flume.init.surface_elevation
     * (or dry), sharing it with the floodplain of `state`. `bed` is the bed
     * with the buildings added and `buildings` (may be null) the building
     * height. Aborts, naming the key, the file and the row, when the cells
     * are not square, a row is outside the domain or on a cell edge, two
     * rows in a row are not in cells beside each other, a cell is used twice
     * (in one channel or in two), a channel holds fewer than 2 cells, a width
     * is not above 0 and below the cell size, a channel bed is not below the
     * bed of its cell, a cell is a building cell, or a face between two
     * cells of a channel is the face of a weir or of a bridge. Collective.
     * Prints one line per channel.
     */
    Channels (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
              const amrex::DistributionMapping& dm, const amrex::MultiFab& bed,
              amrex::MultiFab& state, const amrex::MultiFab* buildings, const Weirs* weirs,
              const Bridges* bridges);

    [[nodiscard]] int size () const { return static_cast<int>(m_reaches.size()); }
    [[nodiscard]] const std::string& name (int r) const
    {
        return m_reaches[static_cast<std::size_t>(r)].name;
    }

    //! The water above the bank of each channel cell whose channel is not
    //! full fills the channel, as far as it goes. A cell already at one
    //! level is left as it is. Collective.
    void exchange (amrex::MultiFab& state);

    //! exchange(), then the channel fluxes of a stage of the step from
    //! `t0` to `t1`, s (the inflow is the mean discharge of the step).
    //! Collective.
    void start_stage (amrex::MultiFab& state, double t0, double t1);

    //! Scale the mass fluxes of the floodplain on the faces between two
    //! cells of a channel by psi = 1 - w_f / dx. No MPI.
    void scale_fluxes (amrex::Array<amrex::MultiFab, 2>& flux) const;

    //! After limit_outflow: scale the channel fluxes where a cell would give
    //! more than it holds less what the limited floodplain fluxes `flux`
    //! take from it in `dt`, and add the water that enters and leaves each
    //! channel in a stage of weight `dt_weight`, s. Collective.
    void limit (const amrex::Array<amrex::MultiFab, 2>& flux, amrex::Real dt, double dt_weight);

    //! After update_state: the volume of each channel cell after the stage
    //! of `dt`, shared at one level, and the discharge Q. Collective.
    void finish_stage (amrex::MultiFab& state, amrex::Real dt);

    //! Keep D and Q at the start of a second-order step.
    void save_old ();

    //! The mean of D and Q with those of save_old(), after average_with,
    //! then exchange(). Collective.
    void average (amrex::MultiFab& state);

    //! The largest wave rate of the channel cells, 1/s: (|u| + sqrt(g H))
    //! (w_f / w) / dx, with w the width of the cell, u = Q / (w_min H),
    //! w_min the narrowest of the cell and its neighbours, and w_f the
    //! largest of w and its face widths (each the mean of two cells)
    //! (Docs/sphinx_doc/theory/Channels.rst);
    //! with an inflow from `t0` to `t1`, s, also that of the water entering
    //! at its largest discharge then (at critical depth, or at
    //! .inflow_depth). Collective.
    [[nodiscard]] amrex::Real max_rate (const amrex::MultiFab& state, double t0, double t1) const;

    //! The volumes of channel `r`, m3, since the start of the run: entered at
    //! the upstream end, left at the downstream end, and the change of the
    //! water below the bank.
    [[nodiscard]] double inflow_volume (int r) const;
    [[nodiscard]] double outflow_volume (int r) const;
    [[nodiscard]] double storage_change (int r) const;
    //! The water below the bank of channel r at step 0, m3.
    [[nodiscard]] double storage_at_start (int r) const
    {
        return m_reaches[static_cast<std::size_t>(r)].storage0;
    }

    //! The place of cell (i, j) in the list of all channel cells, or -1
    //! when no channel runs through it. No MPI (the lists are the same on
    //! every rank).
    [[nodiscard]] int cell_index (int i, int j) const;
    //! The depth over the channel bed, H = D + h, m, and the surface
    //! elevation z_c + H, m, of channel cell `p` (cell_index), as of the
    //! last exchange or stage. No MPI.
    [[nodiscard]] amrex::Real cell_depth (int p) const;
    [[nodiscard]] amrex::Real cell_surface (int p) const;

    //! channel_depth (H, m) and channel_discharge (Q, m3/s) in the channel
    //! cells, 0 elsewhere.
    [[nodiscard]] std::vector<PlotField> plot_fields ();

    //! Write and read back the state and the volumes of all the channels
    //! (the same on every rank). Collective.
    void write_checkpoint (CheckpointWriter& chk) const;
    void read_checkpoint (const CheckpointReader& chk);

private:
    struct Reach
    {
        std::string name;
        std::string file;  //!< flume.channels.<name>.file, for the messages
        int offset = 0;  //!< the first cell in the list of all cells
        int n = 0;       //!< the number of cells
        amrex::Real manning = amrex::Real(0.0);
        std::unique_ptr<TimeTable> inflow;  //!< null: a closed end
        std::optional<amrex::Real> inflow_depth;
        ChannelOutlet outlet = ChannelOutlet::free;
        amrex::Real outlet_level = amrex::Real(0.0);
        amrex::Real q_in = amrex::Real(0.0);  //!< the discharge entering in this step
        //! n + 1 faces: face k between cell k - 1 and cell k; 0 and n are the ends
        std::vector<amrex::Real> f_mass;   //!< m3/s
        std::vector<amrex::Real> f_mom;    //!< m4/s2
        std::vector<amrex::Real> p_lo;     //!< pressure the cell before presents, m4/s2
        std::vector<amrex::Real> p_hi;     //!< pressure the cell after presents, m4/s2
        //! n cells: the slope of the surface inside each cell times g w H,
        //! the centred bed-slope term of the second order, m4/s2
        std::vector<amrex::Real> src;
        double inflow_vol = 0.0;
        double inflow_carry = 0.0;
        double outflow_vol = 0.0;
        double outflow_carry = 0.0;
        double storage0 = 0.0;  //!< the water below the bank at the start, m3
    };

    //! The cells of one box of this rank.
    struct BoxCells
    {
        std::vector<ChannelCell> host;
        amrex::Gpu::DeviceVector<ChannelCell> cells;
        amrex::Gpu::DeviceVector<ChannelFace> faces;
    };

    //! The water below the bank of channel `r`, m3.
    [[nodiscard]] double storage (int r) const;
    //! Component `comp` of `mf` in each channel cell. Collective.
    void gather (const amrex::MultiFab& mf, int comp, std::vector<amrex::Real>& out) const;
    //! Write the depth `h_new` into the cells where `changed` is set, and
    //! scale their discharges by `ratio`. No MPI.
    void scatter (amrex::MultiFab& state, const std::vector<amrex::Real>& h_new,
                  const std::vector<amrex::Real>& ratio, const std::vector<int>& changed) const;
    //! The channel fluxes from D, Q and m_h.
    void compute_fluxes ();

    amrex::Real m_dx = amrex::Real(0.0);
    amrex::Real m_gravity = amrex::Real(9.81);
    amrex::Real m_dry_depth = amrex::Real(0.0);
    int m_order = 1;              //!< flume.order
    bool m_wet_bed_slope = true;  //!< flume.wet_bed_slope
    std::vector<Reach> m_reaches;
    // One entry per channel cell, in the list of all cells.
    std::vector<int> m_ci;
    std::vector<int> m_cj;
    std::vector<amrex::Real> m_w;     //!< width, m
    std::vector<amrex::Real> m_zc;    //!< channel bed, m
    std::vector<amrex::Real> m_bank;  //!< depth of the channel below the bank, d = z - z_c, m
    std::vector<amrex::Real> m_D;     //!< water depth below the bank, m
    std::vector<amrex::Real> m_Q;     //!< discharge, m3/s
    std::vector<amrex::Real> m_D_old;
    std::vector<amrex::Real> m_Q_old;
    std::vector<amrex::Real> m_h;     //!< floodplain depth at the last exchange or stage
    std::map<int, BoxCells> m_boxes;  //!< by box number, the boxes of this rank
    amrex::MultiFab m_plot_depth;      //!< channel_depth
    amrex::MultiFab m_plot_discharge;  //!< channel_discharge
};

//! What a water-balance column of a channel counts.
enum class ChannelColumnKind
{
    inflow,   //!< the water entered at the upstream end
    outflow,  //!< the water left at the downstream end (a sink)
    storage   //!< the rise of the water below the bank (a sink)
};

/**
 * A water-balance column of a channel: channel_<name>_inflow (water added),
 * channel_<name>_outflow and channel_<name>_storage (water removed: what
 * left at the downstream end, and the rise of the water in the channel
 * below the bank, which the state does not hold). The source changes
 * nothing in the state: the channel acts in the stages of the step
 * (Channels). The storage column of the first channel holds the checkpoint
 * and the plot fields of all the channels. The volumes are the same on
 * every rank: the I/O rank gives them, the others 0.
 */
class ChannelColumn final : public Source
{
public:
    //! `channels` must outlive the source.
    ChannelColumn (Channels& channels, int r, ChannelColumnKind kind)
        : m_channels(channels), m_r(r), m_kind(kind) {}

    [[nodiscard]] std::string name () const override;
    void apply (amrex::MultiFab& /*state*/, const SourceContext& /*ctx*/, amrex::Real /*dt*/) override {}
    [[nodiscard]] std::string balance_name () const override { return name(); }
    [[nodiscard]] bool balance_removes () const override
    {
        return m_kind != ChannelColumnKind::inflow;
    }
    [[nodiscard]] double balance_volume () const override;
    [[nodiscard]] bool balance_holds () const override
    {
        return m_kind == ChannelColumnKind::storage;
    }
    [[nodiscard]] double balance_held_at_start () const override;
    [[nodiscard]] std::vector<PlotField> plot_fields () const override;
    void write_checkpoint (CheckpointWriter& chk) const override;
    void read_checkpoint (const CheckpointReader& chk) override;

private:
    [[nodiscard]] bool holds_all () const
    {
        return m_r == 0 && m_kind == ChannelColumnKind::storage;
    }

    Channels& m_channels;
    int m_r;
    ChannelColumnKind m_kind;
};

} // namespace flume

#endif
