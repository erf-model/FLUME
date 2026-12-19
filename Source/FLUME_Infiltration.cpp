#include "FLUME_Infiltration.H"
#include "FLUME_Burn.H"
#include "FLUME_CellParameter.H"
#include "FLUME_Forcing.H"
#include "FLUME_GreenAmptRecovery.H"
#include "FLUME_RemoveWater.H"
#include "FLUME_SoilWater.H"
#include "FLUME_State.H"
#include "FLUME_WaterBalance.H"

#include <AMReX.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_ParReduce.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <limits>

namespace flume {

namespace {

//! Set `field` to `value` in the cells where `buildings` (may be null) is
//! above 0. Returns the number of such cells over all ranks.
amrex::Long
zero_in_buildings (amrex::MultiFab& field, const amrex::MultiFab* buildings, amrex::Real value)
{
    if (buildings == nullptr) { return 0; }
    const auto& f = field.arrays();
    const auto& b = buildings->const_arrays();
    amrex::Long n = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpSum>{},
                                     amrex::TypeList<amrex::Long>{}, field, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            -> amrex::GpuTuple<amrex::Long>
        {
            if (b[box_no](i, j, k) > amrex::Real(0.0)) {
                f[box_no](i, j, k) = value;
                return {amrex::Long(1)};
            }
            return {amrex::Long(0)};
        });
    amrex::ParallelDescriptor::ReduceLongSum(n);
    return n;
}

} // namespace

Infiltration::Infiltration (const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
                            const amrex::Geometry& geom, amrex::Real dry_depth)
    : m_infiltrated(ba, dm, 1, 0), m_infiltrated_carry(ba, dm, 1, 0), m_dry_depth(dry_depth),
      m_cell_area(cell_area(geom))
{
    m_infiltrated.setVal(amrex::Real(0.0));
    m_infiltrated_carry.setVal(amrex::Real(0.0));
}

double
Infiltration::balance_volume () const
{
    // Each cell has lost its total plus the carry of remove_water: with the
    // carry the volume follows the state to round-off of a double, also in
    // a single-precision build.
    return -(volume(m_cell_area, local_sum(m_infiltrated))
             + volume(m_cell_area, local_sum(m_infiltrated_carry)));
}

void
Infiltration::write_checkpoint (CheckpointWriter& chk) const
{
    chk.put_multifab(name() + "_depth", m_infiltrated);
    chk.put_multifab(name() + "_depth_carry", m_infiltrated_carry);
}

void
Infiltration::read_checkpoint (const CheckpointReader& chk)
{
    chk.get_multifab(name() + "_depth", m_infiltrated);
    chk.get_multifab(name() + "_depth_carry", m_infiltrated_carry);
}

void
CurveNumber::write_checkpoint (CheckpointWriter& chk) const
{
    Infiltration::write_checkpoint(chk);
    chk.put_multifab(name() + "_rain", m_rain_total);
    chk.put_multifab(name() + "_rain_carry", m_rain_carry);
}

void
CurveNumber::read_checkpoint (const CheckpointReader& chk)
{
    Infiltration::read_checkpoint(chk);
    chk.get_multifab(name() + "_rain", m_rain_total);
    chk.get_multifab(name() + "_rain_carry", m_rain_carry);
}

GreenAmpt::GreenAmpt (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
                      const amrex::DistributionMapping& dm, const amrex::MultiFab* buildings,
                      const Burn* burn)
    : Infiltration(ba, dm, geom, in.dry_depth), m_conductivity(ba, dm, 1, 0), m_storage(ba, dm, 1, 0)
{
    const amrex::Real zero = amrex::Real(0.0);
    const amrex::Real inf = std::numeric_limits<amrex::Real>::infinity();
    const std::string k = fill_cell_parameter(m_conductivity, in.ga_conductivity,
                                              "infiltration.green_ampt.conductivity", geom,
                                              zero, true, inf, false, ">= 0 (mm/h)");
    amrex::MultiFab deficit(ba, dm, 1, 0);
    const std::string psi = fill_cell_parameter(m_storage, in.ga_suction,
                                                "infiltration.green_ampt.suction", geom, zero,
                                                true, inf, false, ">= 0 (mm)");
    const std::string theta = fill_cell_parameter(deficit, in.ga_deficit,
                                                  "infiltration.green_ampt.deficit", geom, zero,
                                                  true, amrex::Real(1.0), true, ">= 0 and <= 1");
    // mm/h to m/s; M = psi theta, mm to m.
    m_conductivity.mult(static_cast<amrex::Real>(mm_per_h));
    amrex::MultiFab::Multiply(m_storage, deficit, 0, 0, 1, 0);
    m_storage.mult(amrex::Real(1.0e-3));
    const amrex::Long n_building = zero_in_buildings(m_conductivity, buildings, zero);
    amrex::Print() << "FLUME: Green-Ampt infiltration: conductivity " << k << " mm/h, suction "
                   << psi << " mm, deficit " << theta;
    if (n_building > 0) { amrex::Print() << "; " << n_building << " building cell(s) impervious"; }
    amrex::Print() << "\n";
    if (burn != nullptr) { burn->scale(m_conductivity, Burn::conductivity); }
    // After the burn factors: the recovery takes K as the infiltration does.
    if (in.ga_recovery == GreenAmptRecoveryType::swmm) {
        m_recovery = std::make_unique<GreenAmptRecovery>(ba, dm, m_conductivity, deficit,
                                                         m_storage);
    }
}

GreenAmpt::~GreenAmpt () = default;

std::vector<PlotField>
GreenAmpt::plot_fields () const
{
    std::vector<PlotField> fields = Infiltration::plot_fields();
    if (m_recovery) {
        fields.push_back({"green_ampt_event_depth", &m_recovery->event});
        fields.push_back({"green_ampt_upper_deficit", &m_recovery->upper});
        fields.push_back({"green_ampt_suction_storage", &m_recovery->storage});
        fields.push_back({"green_ampt_dry_time_left", &m_recovery->wait});
    }
    return fields;
}

void
GreenAmpt::write_checkpoint (CheckpointWriter& chk) const
{
    Infiltration::write_checkpoint(chk);
    if (m_recovery) { m_recovery->write_checkpoint(chk, m_conductivity, m_storage); }
}

void
GreenAmpt::read_checkpoint (const CheckpointReader& chk)
{
    Infiltration::read_checkpoint(chk);
    const bool had = GreenAmptRecovery::in_checkpoint(chk);
    if (had && !m_recovery) {
        chk.fail("it was written with flume.infiltration.green_ampt.recovery = swmm, and the"
                 " inputs have no recovery");
    }
    if (!had && m_recovery) {
        chk.fail("it was written without flume.infiltration.green_ampt.recovery, and the"
                 " inputs have swmm");
    }
    if (m_recovery) { m_recovery->read_checkpoint(chk, m_conductivity, m_storage); }
}

void
GreenAmpt::apply (amrex::MultiFab& state, const SourceContext& /*ctx*/, amrex::Real dt)
{
    if (m_recovery) {
        if (m_soil != nullptr) {
            apply_green_ampt_recovery(state, m_conductivity, m_storage, *m_recovery,
                                      m_infiltrated, m_infiltrated_carry, m_dry_depth, dt,
                                      &m_soil->capacity, &m_soil->soil, &m_soil->soil_carry);
        } else {
            apply_green_ampt_recovery(state, m_conductivity, m_storage, *m_recovery,
                                      m_infiltrated, m_infiltrated_carry, m_dry_depth, dt);
        }
        return;
    }
    if (m_soil != nullptr) {
        apply_green_ampt(state, m_conductivity, m_storage, m_infiltrated, m_infiltrated_carry,
                         m_dry_depth, dt, &m_soil->capacity, &m_soil->soil, &m_soil->soil_carry);
    } else {
        apply_green_ampt(state, m_conductivity, m_storage, m_infiltrated, m_infiltrated_carry,
                         m_dry_depth, dt);
    }
}

namespace {

//! Replace each curve number by the potential retention S = (1000 / CN - 10)
//! inches, in m. A free function: nvcc does not accept a device lambda in a
//! constructor.
void
retention_from_curve_number (amrex::MultiFab& mf)
{
    const auto& s = mf.arrays();
    amrex::ParallelFor(mf,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const amrex::Real c = s[box_no](i, j, k);
            const amrex::Real inches = amrex::Real(1000.0) / c - amrex::Real(10.0);
            s[box_no](i, j, k) = amrex::max(inches, amrex::Real(0.0)) * amrex::Real(0.0254);
        });
    amrex::Gpu::streamSynchronize();
}

} // namespace

CurveNumber::CurveNumber (const Inputs& in, const amrex::Geometry& geom,
                          const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
                          const amrex::MultiFab* buildings, const Rain& rain)
    : Infiltration(ba, dm, geom, in.dry_depth), m_rain(rain), m_retention(ba, dm, 1, 0),
      m_rain_total(ba, dm, 1, 0), m_rain_carry(ba, dm, 1, 0), m_ia_ratio(in.cn_ia_ratio)
{
    const std::string cn = fill_cell_parameter(m_retention, in.cn_number,
                                               "infiltration.cn.number", geom, amrex::Real(0.0),
                                               false, amrex::Real(100.0), true,
                                               "> 0 and <= 100");
    retention_from_curve_number(m_retention);
    m_rain_total.setVal(amrex::Real(0.0));
    m_rain_carry.setVal(amrex::Real(0.0));
    const amrex::Long n_building = zero_in_buildings(m_retention, buildings, amrex::Real(0.0));
    // To the digits amrex::Real holds, as the drain inlets: at AMReX's 10
    // digits a single-precision 0.2 prints as 0.200000003.
    amrex::Print().SetPrecision(std::min(10, std::numeric_limits<amrex::Real>::digits10))
        << "FLUME: curve-number infiltration: CN " << cn << ", Ia / S = " << m_ia_ratio;
    if (n_building > 0) { amrex::Print() << "; " << n_building << " building cell(s) impervious"; }
    amrex::Print() << "\n";
}

void
CurveNumber::apply (amrex::MultiFab& state, const SourceContext& /*ctx*/, amrex::Real /*dt*/)
{
    apply_curve_number(state, m_rain.step_depth(), m_retention, m_rain_total, m_rain_carry,
                       m_infiltrated, m_infiltrated_carry, m_ia_ratio, m_dry_depth);
}

void
apply_green_ampt (amrex::MultiFab& state, const amrex::MultiFab& conductivity,
                  const amrex::MultiFab& storage, amrex::MultiFab& infiltrated,
                  amrex::MultiFab& infiltrated_carry, amrex::Real dry_depth, amrex::Real dt,
                  const amrex::MultiFab* capacity, amrex::MultiFab* soil,
                  amrex::MultiFab* soil_carry)
{
    AMREX_ALWAYS_ASSERT((capacity == nullptr) == (soil == nullptr)
                        && (soil == nullptr) == (soil_carry == nullptr));
    const auto& s = state.arrays();
    const auto& kk = conductivity.const_arrays();
    const auto& mm = storage.const_arrays();
    const auto& ff = infiltrated.arrays();
    const auto& fc = infiltrated_carry.arrays();
    // Without a soil layer these point at the infiltrated depth and are not
    // read: the arrays of a kernel must exist.
    const bool layer = soil != nullptr;
    const auto& cc = layer ? capacity->const_arrays() : infiltrated.const_arrays();
    const auto& sl = layer ? soil->arrays() : infiltrated_carry.arrays();
    const auto& sk = layer ? soil_carry->arrays() : infiltrated_carry.arrays();
    // Each cell reads and writes only itself. In double precision.
    amrex::ParallelFor(state,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const auto& a = s[box_no];
            const amrex::Real h = a(i, j, k, State::h);
            const double w = static_cast<double>(h);
            const double kc = static_cast<double>(kk[box_no](i, j, k));
            // No water, a depth that is not finite (left for the check of
            // the state), or an impervious cell.
            if (!(w > 0.0) || !(kc > 0.0)) { return; }
            const double m = static_cast<double>(mm[box_no](i, j, k));
            const double f = static_cast<double>(ff[box_no](i, j, k));
            const double tau = static_cast<double>(dt);
            const double rate = w / tau;  // the water available, as a rate
            double df = w;
            if (rate > kc) {
                const double fs = kc * m / (rate - kc);  // eq. 4-29
                if (f >= fs) {
                    df = green_ampt_ponded_step(f, kc, m, tau);
                } else if (f + w >= fs) {
                    // Saturated after (F_s - F) / i of the step.
                    const double t_sat = (fs - f) / rate;
                    df = (fs - f) + green_ampt_ponded_step(fs, kc, m, tau - t_sat);
                }
            }
            // Never more than the water the cell holds. When i <= K the cell
            // loses W; when ponded the rate K (1 + M / F) is at most i (F >= F_s),
            // so the loss is at most i dt = W in exact arithmetic: this guards
            // against rounding only.
            amrex::Real loss = (df < w) ? static_cast<amrex::Real>(df) : h;
            if (layer) {
                // No more than the room of the soil layer (saturation excess).
                const double room = static_cast<double>(cc[box_no](i, j, k))
                                    - (static_cast<double>(sl[box_no](i, j, k))
                                       + static_cast<double>(sk[box_no](i, j, k)));
                if (!(room > 0.0)) { return; }
                if (static_cast<double>(loss) > room) { loss = static_cast<amrex::Real>(room); }
            }
            const amrex::Real f_before = ff[box_no](i, j, k);
            const amrex::Real c_before = fc[box_no](i, j, k);
            remove_water(a, ff[box_no](i, j, k), fc[box_no](i, j, k), i, j, k, h, loss, dry_depth);
            if (layer) {
                // The depth the state lost, as remove_water counted it.
                // Added to S with its rounding carried (FLUME_SoilWater.H).
                const double t = static_cast<double>(sl[box_no](i, j, k))
                                 + static_cast<double>(sk[box_no](i, j, k))
                                 + (static_cast<double>(ff[box_no](i, j, k))
                                    - static_cast<double>(f_before))
                                 + (static_cast<double>(fc[box_no](i, j, k))
                                    - static_cast<double>(c_before));
                const auto t_r = static_cast<amrex::Real>(t);
                sl[box_no](i, j, k) = t_r;
                sk[box_no](i, j, k) = static_cast<amrex::Real>(t - static_cast<double>(t_r));
            }
        });
    amrex::Gpu::streamSynchronize();
}

void
apply_curve_number (amrex::MultiFab& state, const amrex::MultiFab& rain,
                    const amrex::MultiFab& retention, amrex::MultiFab& rain_total,
                    amrex::MultiFab& rain_carry, amrex::MultiFab& infiltrated,
                    amrex::MultiFab& infiltrated_carry, amrex::Real ia_ratio,
                    amrex::Real dry_depth)
{
    const auto& s = state.arrays();
    const auto& r = rain.const_arrays();
    const auto& ss = retention.const_arrays();
    const auto& pp = rain_total.arrays();
    const auto& pc = rain_carry.arrays();
    const auto& ff = infiltrated.arrays();
    const auto& fc = infiltrated_carry.arrays();
    // Each cell reads and writes only itself.
    amrex::ParallelFor(state,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            // P is a compensated sum, as the depth in add_rain_depth: the
            // rain of a step can be below the rounding of P (single
            // precision, many steps).
            const amrex::Real p0 = pp[box_no](i, j, k);
            const amrex::Real y = r[box_no](i, j, k) + pc[box_no](i, j, k);
            const amrex::Real p1 = p0 + y;
            pc[box_no](i, j, k) = y - (p1 - p0);
            pp[box_no](i, j, k) = p1;
            const amrex::Real sr = ss[box_no](i, j, k);
            const amrex::Real ia = ia_ratio * sr;
            const amrex::Real want = curve_number_loss(p1, sr, ia) - curve_number_loss(p0, sr, ia);
            const auto& a = s[box_no];
            const amrex::Real h = a(i, j, k, State::h);
            if (!(want > amrex::Real(0.0)) || !(h > amrex::Real(0.0))) { return; }
            // The loss of a step is at most its rain (dL/dP <= 1), which the
            // cell holds after the rain source; the cap guards against rounding.
            const amrex::Real loss = (want < h) ? want : h;
            remove_water(a, ff[box_no](i, j, k), fc[box_no](i, j, k), i, j, k, h, loss, dry_depth);
        });
    amrex::Gpu::streamSynchronize();
}

} // namespace flume
