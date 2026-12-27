#ifndef FLUME_SOILWATER_H_
#define FLUME_SOILWATER_H_

#include "FLUME_Inputs.H"
#include "FLUME_SoilLateral.H"
#include "FLUME_SoilStream.H"
#include "FLUME_Source.H"

#include <AMReX_Algorithm.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Extension.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace flume {

/**
 * The water of the soil below each cell (flume.soil_water.type = column or
 * lateral, Docs/sphinx_doc/theory/SourceTerms.rst): two stores per cell, after the
 * soil and groundwater layers of the soil moisture accounting of HEC-HMS as
 * Woolridge (2019) used it in the Colorado Front Range.
 *
 *   - The soil layer holds S, m, up to its capacity C (porosity times the
 *     depth to a restrictive layer; 0 for a cell with no soil, which takes
 *     no water). Green-Ampt infiltration
 *     (FLUME_Infiltration.H) fills it and takes no more than C - S: a full
 *     soil makes runoff (saturation excess). SMA infiltration
 *     (FLUME_SmaInfiltration.H) fills it at a capacity that falls with
 *     C - S. The depth the state loses is
 *     the loss as the depth rounds it, so S can end above C by half the
 *     rounding of the water depth; such a cell takes no more water.
 *   - S drains to the lower store at the rate P S / C (P the percolation
 *     rate of a saturated layer, m/s).
 *   - The lower store holds G, m (empty at the start unless
 *     flume.soil_water.lower_initial gives its water), and drains at the
 *     rate G / k (k the return time, s). A fraction d of that outflow leaves to deep
 *     groundwater; the rest returns to the surface water of the same cell
 *     (subsurface stormflow), or of the stream cell of its slope (SoilStream).
 *
 * S and G are each held as a value and the rounding of it (soil_carry,
 * lower_carry; 0 in double precision, where every sum is formed in double
 * and stored as it is), so that in single precision small steps neither
 * stall a store nor let water appear or vanish between the stores and the
 * outflow.
 *
 * The two stores are linear with constant coefficients, so each step is
 * their exact solution over the step (soil_column_step), for any step:
 * stable for any step, and the water of the soil adds up to round-off. Returned
 * water falls on the cell as rain does (depth added, discharge kept), and
 * can infiltrate again where the soil has room; it runs off where the soil
 * is full. It is the `soil_return` column of the water balance; the stores
 * are not part of the surface water, as the infiltrated water was not before.
 *
 * One object holds the stores; GreenAmpt (GreenAmpt::set_soil_water) or
 * SmaInfiltration fills S and the SoilReturn source (below) moves the water after it, in the same
 * step. With flume.soil_water.type = lateral the soil layers also hand
 * water to their lower neighbours (FLUME_SoilLateral.H), after the step of
 * the two stores. With flume.soil_water.stream_file the outflow of the lower
 * store enters the stream cell of its slope and not the cell itself
 * (SoilStream, FLUME_SoilStream.H). With flume.soil_water.depletion_fraction the soil layer
 * also evaporates (SoilEvaporation, FLUME_SoilEvaporation.H).
 */
class SoilWater
{
public:
    //! Fill C, S_0, G_0, P, k and d from flume.soil_water.*; aborts, naming
    //! the keys, where a cell starts with more water than its capacity. In
    //! the cells where `buildings` (may be null) is above 0 both stores start
    //! empty and the soil does not percolate: a building neither takes nor returns
    //! water. Collective.
    SoilWater (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
               const amrex::DistributionMapping& dm, const amrex::MultiFab* buildings);

    amrex::MultiFab capacity;      //!< C, m
    amrex::MultiFab soil;          //!< S, m (with soil_carry)
    amrex::MultiFab soil_carry;    //!< S less `soil` as stored: the rounding of S, m
    amrex::MultiFab lower;         //!< G, m (with lower_carry)
    amrex::MultiFab lower_carry;   //!< G less `lower` as stored, m
    amrex::MultiFab percolation;   //!< P / C, 1/s (0 where C = 0: no soil layer)
    amrex::MultiFab outflow_rate;  //!< 1 / k, 1/s
    amrex::MultiFab deep_fraction; //!< d
    amrex::MultiFab returned;      //!< depth returned to the surface since the start, m
    amrex::MultiFab returned_carry;//!< rounding carried in `returned`
    amrex::MultiFab deep;          //!< depth lost to deep groundwater since the start, m
    amrex::MultiFab deep_carry;    //!< rounding carried in `deep`
    amrex::MultiFab add_carry;     //!< returned water not yet added to the state (add_rain_depth)
    amrex::MultiFab step_return;   //!< the depth returned by the last step, m
    //! The part of the cell the soil layer covers: 1, or less in the valley
    //! cells of flume.soil_water.valley_width (SoilLateral::narrow_valleys).
    amrex::MultiFab cover;
};

/**
 * The source that moves the water of the soil (SoilWater) once per step,
 * after the infiltration, and returns the outflow of the lower store to the
 * surface: column `soil_return` of the water balance (water added). With
 * flume.soil_water.type = lateral it then moves the water of the soil
 * layers between the cells (SoilLateral) and returns what a full layer
 * cannot take, in the same column.
 */
class SoilReturn : public Source
{
public:
    //! `bed` (filled ghost cells) gives the valley cells of
    //! flume.soil_water.valley_width; it is not kept.
    SoilReturn (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
                const amrex::DistributionMapping& dm, const amrex::MultiFab* buildings,
                const amrex::MultiFab& bed);

    [[nodiscard]] SoilWater& soil_water () { return m_soil; }

    [[nodiscard]] std::string name () const override { return "soil_water"; }
    void apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real dt) override;

    [[nodiscard]] std::string balance_name () const override { return "soil_return"; }
    //! The volume returned to this rank's cells and added to the state, m3.
    [[nodiscard]] double balance_volume () const override;

    //! The largest (1 - d)(a S + b G) at the start of the step (start_step):
    //! a bound on the rate the stores return water over the step. With
    //! lateral flow, plus the bound of SoilLateral::max_rate on what a cell
    //! exfiltrates; with streams, plus that of SoilStream::max_rate on what
    //! a stream cell receives.
    [[nodiscard]] double max_depth_rate (double t0, double t1) const override;
    //! With streams, SoilStream::max_moved_rate: water that infiltrates on a
    //! slope during the step and reaches a stream cell in the same step.
    [[nodiscard]] double max_moved_rate (double t0, double t1) const override;
    std::optional<double> start_step (double time, const amrex::MultiFab& state,
                                      const amrex::MultiFab& bed) override;

    [[nodiscard]] std::vector<PlotField> plot_fields () const override
    {
        std::vector<PlotField> f = {{"soil_storage", &m_soil.soil},
                                    {"lower_storage", &m_soil.lower},
                                    {"soil_returned_depth", &m_soil.returned},
                                    {"deep_loss_depth", &m_soil.deep}};
        if (m_lateral) { f.emplace_back("soil_exfiltrated_depth", &m_lateral->exfiltrated); }
        return f;
    }

    void write_checkpoint (CheckpointWriter& chk) const override;
    void read_checkpoint (const CheckpointReader& chk) override;

private:
    SoilWater m_soil;
    std::unique_ptr<SoilLateral> m_lateral;  //!< flume.soil_water.type = lateral, else null
    std::unique_ptr<SoilStream> m_stream;    //!< flume.soil_water.stream_file, else null
    amrex::Geometry m_geom;
    double m_cell_area = 0.0;
    double m_max_rate = 0.0;  //!< the bound of max_depth_rate at the start of the step, m/s
};

/**
 * One step of `dt` (s) of the two linear stores of one cell, in double
 * precision: S' = -a S, G' = a S - b G, with a = P / C and b = 1 / k. On
 * return `s` and `g` hold the stores at the end of the step and the function
 * gives the outflow of the lower store over the step, s_0 + g_0 - s - g >= 0
 * (of which the caller returns 1 - d to the surface).
 *
 * The exact solution: s = s_0 e^(-a dt) and
 * g = g_0 e^(-b dt) + a s_0 (e^(-a dt) - e^(-b dt)) / (b - a). With
 * x = (b - a) dt and psi(y) = (1 - e^(-y)) / y, the last term is
 * a s_0 dt e^(-a dt) psi(x) for x >= 0 and a s_0 dt e^(-b dt) psi(-x) for
 * x < 0: it holds for a = b too, loses nothing when a and b are close
 * (expm1), and stays finite for the rates the inputs allow (at most
 * 1e30 1/s, FLUME_SoilWater.cpp).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE double
soil_column_step (double& s, double& g, double a, double b, double dt) noexcept
{
    const double s0 = s;
    const double g0 = g;
    const double ea = std::exp(-a * dt);
    const double eb = std::exp(-b * dt);
    const double x = (b - a) * dt;
    const double y = std::abs(x);
    // The divisor is never 0 (a = b exactly gives y = 0): both arms may be
    // computed before the select, and an FP trap would stop 0 / 0.
    const double psi = (y < 1.0e-8) ? 1.0 - 0.5 * y
                                    : -std::expm1(-y) / amrex::max(y, 1.0e-8);
    s = s0 * ea;
    g = g0 * eb + a * s0 * dt * ((x >= 0.0) ? ea : eb) * psi;
    // The outflow is what the two stores lost; it is >= 0 in exact
    // arithmetic, and is kept so against rounding (the guard acts only
    // where the outflow is below the rounding of s + g; g then takes that
    // rounding).
    const double out = (s0 - s) + (g0 - g);
    if (out < 0.0) {
        g = s0 + g0 - s;
        return 0.0;
    }
    return out;
}

} // namespace flume

#endif
