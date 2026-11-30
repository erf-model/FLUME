#ifndef FLUME_SURGE_FIELD_H_
#define FLUME_SURGE_FIELD_H_

#include "FLUME_Inputs.H"

#include <AMReX_Array.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <map>
#include <string>
#include <utility>
#include <vector>

namespace flume {

/**
 * The air pressure that the head of a pressure grid is measured from, Pa:
 * the head is (p - p_ref) / (rho_w g). A pressure that is the same in every
 * cell moves no water, so p_ref changes the results by round-off only; it
 * keeps the head small next to the bed elevation it is added to.
 */
inline constexpr double surge_reference_pressure = 101325.0;

//! The limits of a value of a wind grid, m/s, and of a pressure grid, Pa.
inline constexpr double surge_grid_wind_max = 200.0;
inline constexpr double surge_grid_pressure_min = 80000.0;
inline constexpr double surge_grid_pressure_max = 110000.0;

/**
 * Wind or air pressure that varies in space and in time, from an index of
 * ESRI ASCII grids (flume.surge.wind_grids, flume.surge.pressure_grids;
 * Docs/sphinx_doc/theory/Surge.rst). Each entry of the index is a time and
 * its grids: two of the wind (x and y, m/s) or one of the pressure (Pa).
 * The grids need not be on the solver's grid, nor the same for every entry.
 *
 * Each entry is mapped to the solver's cells once, by bilinear interpolation
 * at the cell centres (sample_bilinear): a weather grid is coarse next to
 * the cells, and the interpolated field has no steps at the edges of its
 * cells. The mapped entry, a frame, is
 *
 *   wind:     the kinematic stress (rho_a / rho_w) C_d |W| W, m2/s2, in x and
 *             y, from the interpolated wind W of each cell;
 *   pressure: the head (p - p_ref) / (rho_w g), m, of the interpolated
 *             pressure p (the grid less p_ref is interpolated, which is the
 *             same as interpolating p, as interpolation is linear).
 *
 * In time the frames are held or run linearly between the entries
 * (flume.surge.interpolation) with the weights of entry_weights, as the
 * table of flume.surge.file runs: the stress, not the wind, is linear in
 * time, so the integral of the stress over a step is exact for the frames.
 *
 * At start-up every entry is read and mapped once: each grid must hold the
 * domain, hold no NODATA value that a cell reads, and hold wind of at most
 * 200 m/s in size in x and in y or a pressure from 80000 to 110000 Pa. The
 * largest wind speed, the range of the pressure and the largest rise of the
 * head from cell to cell are kept. During the run a frame is read and mapped
 * again when a step needs it, and the frames a later step can use are kept,
 * as GriddedRain keeps its grids. Nothing changes from step to step but the
 * time, so a checkpoint holds nothing of this class.
 */
class SurgeField
{
public:
    enum class Kind { wind, pressure };

    //! Reads the index of `in` for `kind` and every grid in it (collective).
    SurgeField (Kind kind, const Inputs& in, const amrex::Geometry& geom,
                const amrex::BoxArray& ba, const amrex::DistributionMapping& dm);

    [[nodiscard]] Kind kind () const { return m_kind; }
    //! Number of entries in the index.
    [[nodiscard]] int size () const { return static_cast<int>(m_time.size()); }
    //! The index file.
    [[nodiscard]] const std::string& index () const { return m_index; }

    //! Wind: the largest wind speed of any cell at any entry, m/s.
    [[nodiscard]] double max_speed () const { return m_speed_max; }
    //! Pressure: the lowest and the highest pressure of any cell at any
    //! entry, Pa.
    [[nodiscard]] amrex::Array<double, 2> pressure_range () const { return m_p_range; }
    //! Pressure: the largest rise of the head from a cell to the next, at
    //! any entry, m, in x and in y (not across a periodic side).
    [[nodiscard]] amrex::Array<double, 2> max_head_rise () const { return m_rise_max; }
    //! Wind: whether the stress is zero in every cell at every entry.
    [[nodiscard]] bool all_zero () const;

    /**
     * Wind: add the integral of the stress from t0 to t1, m2/s, to the
     * discharge of every valid cell of `state` deeper than `dry_depth`. The
     * integral is summed over the entries first, then added once.
     */
    void add_impulse (amrex::MultiFab& state, double t0, double t1, amrex::Real dry_depth) const;

    /**
     * Pressure: fill the valid cells of `eff` with `bed` plus the mean of
     * the head from t0 to t1 (the value at t0 for t1 <= t0 or one entry).
     * Does nothing and returns false when the weights of the entries are
     * those of the last call, so `eff` already holds the result; returns
     * true when it filled `eff`. The ghost cells are not touched.
     */
    bool fill_head (amrex::MultiFab& eff, const amrex::MultiFab& bed, double t0, double t1) const;

private:
    //! Number of components of a frame: 2 (wind), 1 (pressure).
    [[nodiscard]] int ncomp () const { return m_kind == Kind::wind ? 2 : 1; }
    //! Read entry k's grids and map them to the solver's cells.
    void load (int k, amrex::MultiFab& dst) const;
    //! Entry k's frame, read and mapped when not held.
    const amrex::MultiFab& frame (int k) const;
    //! dst = sum of a_k times frame k over `w`, frames before `keep` not kept.
    void accumulate (amrex::MultiFab& dst, const std::vector<std::pair<int, double>>& w,
                     int keep) const;
    //! Drop the frames held before entry `keep`.
    void drop_before (int keep) const;

    Kind m_kind;
    std::string m_key;    //!< the input, for messages
    std::string m_index;
    RainInterpolation m_mode = RainInterpolation::linear;
    amrex::Geometry m_geom;
    amrex::BoxArray m_ba;
    amrex::DistributionMapping m_dm;
    double m_stress_factor = 0.0;  //!< (rho_a / rho_w) C_d
    double m_head_factor = 0.0;    //!< 1 / (rho_w g), m/Pa
    std::vector<double> m_time;
    std::vector<std::string> m_grid;  //!< ncomp() paths per entry
    std::vector<double> m_max;        //!< wind: largest stress size of each frame
    double m_speed_max = 0.0;
    amrex::Array<double, 2> m_p_range{{0.0, 0.0}};
    amrex::Array<double, 2> m_rise_max{{0.0, 0.0}};
    mutable std::map<int, amrex::MultiFab> m_held;
    mutable amrex::MultiFab m_sum;    //!< the weighted sum of the frames of a step
    mutable std::vector<std::pair<int, double>> m_last;  //!< pressure: weights of the last fill
    mutable bool m_filled = false;
};

/**
 * The kinematic stress (rho_a / rho_w) C_d |W| W, m2/s2, in x and in y
 * (components 0 and 1 of `stress`, valid cells), of the wind W at 10 m,
 * m/s (components 0 and 1 of `wind`, on the same boxes), with `factor` =
 * (rho_a / rho_w) C_d. The wind grids (SurgeField) and ERF's wind
 * (HostWind) both compute their stress with it.
 */
void wind_stress_of (const amrex::MultiFab& wind, amrex::MultiFab& stress, double factor);

/**
 * The weights of the entries of a table of times in the value at time t,
 * with the interpolation of entry_weights: held from the entry at or before
 * t, or linear between the two entries about t; before the first entry and
 * from the last on, that entry. The weights sum to 1; only those above 0
 * are returned.
 */
std::vector<std::pair<int, double>> point_weights (const std::vector<double>& time,
                                                   RainInterpolation mode, double t);

} // namespace flume

#endif
