#include "FLUME_GreenAmptRecovery.H"
#include "FLUME_Checkpoint.H"
#include "FLUME_Infiltration.H"
#include "FLUME_RemoveWater.H"
#include "FLUME_State.H"

#include <AMReX.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_ParReduce.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>

#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <utility>

namespace flume {

namespace {

//! D_max = L_u theta_dmax, m, in every cell; 0 where K = 0. Returns the
//! least and the largest K above 0 over all ranks, m/s (infinity and 0 when
//! no cell has K > 0). A free function: nvcc does not accept a device lambda
//! in a constructor.
std::pair<double, double>
fill_upper_max (amrex::MultiFab& upper_max, const amrex::MultiFab& conductivity,
                const amrex::MultiFab& deficit)
{
    const auto& dm = upper_max.arrays();
    const auto& kk = conductivity.const_arrays();
    const auto& th = deficit.const_arrays();
    auto r = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpMin, amrex::ReduceOpMax>{},
                              amrex::TypeList<double, double>{}, upper_max, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            -> amrex::GpuTuple<double, double>
        {
            const double kc = static_cast<double>(kk[box_no](i, j, k));
            if (!(kc > 0.0)) {
                dm[box_no](i, j, k) = amrex::Real(0.0);
                return {std::numeric_limits<double>::infinity(), 0.0};
            }
            const double zone = green_ampt_upper_zone(green_ampt_root_k(kc));
            dm[box_no](i, j, k) = static_cast<amrex::Real>(
                zone * static_cast<double>(th[box_no](i, j, k)));
            return {kc, kc};
        });
    double k_min = amrex::get<0>(r);
    double k_max = amrex::get<1>(r);
    amrex::ParallelDescriptor::ReduceRealMin(k_min);
    amrex::ParallelDescriptor::ReduceRealMax(k_max);
    return {k_min, k_max};
}

//! True when `a` and `b` differ in any valid cell.
bool
differ (const amrex::MultiFab& a, const amrex::MultiFab& b)
{
    amrex::MultiFab d(a.boxArray(), a.DistributionMap(), 1, 0);
    amrex::MultiFab::Copy(d, a, 0, 0, 1, 0);
    amrex::MultiFab::Subtract(d, b, 0, 0, 1, 0);
    return d.norm0(0, 0) != amrex::Real(0.0);
}

const char* const prefix = "green_ampt_recovery_";

//! "a" or "a to b", to 6 digits.
std::string
range (double a, double b)
{
    std::ostringstream o;
    o << std::setprecision(6) << a;
    if (a != b) { o << " to " << b; }
    return o.str();
}

//! Store `x` as a value and the rounding of it.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
keep (amrex::Real& v, amrex::Real& c, double x) noexcept
{
    v = static_cast<amrex::Real>(x);
    c = static_cast<amrex::Real>(x - static_cast<double>(v));
}

} // namespace

GreenAmptRecovery::GreenAmptRecovery (const amrex::BoxArray& ba,
                                      const amrex::DistributionMapping& dm,
                                      const amrex::MultiFab& conductivity,
                                      const amrex::MultiFab& deficit,
                                      const amrex::MultiFab& storage_max)
    : upper_max(ba, dm, 1, 0), event(ba, dm, 1, 0), event_carry(ba, dm, 1, 0),
      upper(ba, dm, 1, 0), upper_carry(ba, dm, 1, 0), wait(ba, dm, 1, 0),
      wait_carry(ba, dm, 1, 0), storage(ba, dm, 1, 0)
{
    const auto [k_min, k_max] = fill_upper_max(upper_max, conductivity, deficit);
    const amrex::Real zero = amrex::Real(0.0);
    event.setVal(zero);
    event_carry.setVal(zero);
    amrex::MultiFab::Copy(upper, upper_max, 0, 0, 1, 0);
    upper_carry.setVal(zero);
    wait.setVal(zero);
    wait_carry.setVal(zero);
    amrex::MultiFab::Copy(storage, storage_max, 0, 0, 1, 0);
    amrex::Print() << "FLUME: Green-Ampt recovery (swmm): ";
    if (k_max > 0.0) {
        const double lo = green_ampt_root_k(k_min);
        const double hi = green_ampt_root_k(k_max);
        amrex::Print() << "upper zone " << range(1.0e3 * green_ampt_upper_zone(lo),
                                                 1.0e3 * green_ampt_upper_zone(hi))
                       << " mm, time to recover "
                       << range(1.0 / (3600.0 * green_ampt_recovery_rate(hi)),
                                1.0 / (3600.0 * green_ampt_recovery_rate(lo)))
                       << " h, least dry time between storms "
                       << range(green_ampt_dry_time(hi) / 3600.0,
                                green_ampt_dry_time(lo) / 3600.0)
                       << " h\n";
    } else {
        amrex::Print() << "no cell infiltrates\n";
    }
}

void
GreenAmptRecovery::write_checkpoint (CheckpointWriter& chk, const amrex::MultiFab& conductivity,
                                     const amrex::MultiFab& storage_max) const
{
    const std::string p = prefix;
    chk.put_multifab(p + "event", event);
    chk.put_multifab(p + "event_carry", event_carry);
    chk.put_multifab(p + "upper", upper);
    chk.put_multifab(p + "upper_carry", upper_carry);
    chk.put_multifab(p + "wait", wait);
    chk.put_multifab(p + "wait_carry", wait_carry);
    chk.put_multifab(p + "storage", storage);
    chk.put_multifab(p + "upper_max", upper_max);
    chk.put_multifab(p + "conductivity", conductivity);
    chk.put_multifab(p + "storage_max", storage_max);
}

bool
GreenAmptRecovery::in_checkpoint (const CheckpointReader& chk)
{
    return chk.has(std::string("multifab/") + prefix + "event");
}

void
GreenAmptRecovery::read_checkpoint (const CheckpointReader& chk,
                                    const amrex::MultiFab& conductivity,
                                    const amrex::MultiFab& storage_max)
{
    const std::string p = prefix;
    // The soil of the checkpoint must be that of the inputs, cell by cell,
    // to the bit: F, D and M were made with it.
    const char* const keys[3] = {"conductivity", "storage_max", "upper_max"};
    const amrex::MultiFab* const fields[3] = {&conductivity, &storage_max, &upper_max};
    for (int n = 0; n < 3; ++n) {
        amrex::MultiFab saved(upper_max.boxArray(), upper_max.DistributionMap(), 1, 0);
        chk.get_multifab(p + keys[n], saved);
        if (differ(saved, *fields[n])) {
            chk.fail("its Green-Ampt parameters (flume.infiltration.green_ampt.conductivity,"
                     " suction and deficit, and the burn factors) differ from those of the"
                     " inputs, and flume.infiltration.green_ampt.recovery = swmm keeps a"
                     " state made with them");
        }
    }
    chk.get_multifab(p + "event", event);
    chk.get_multifab(p + "event_carry", event_carry);
    chk.get_multifab(p + "upper", upper);
    chk.get_multifab(p + "upper_carry", upper_carry);
    chk.get_multifab(p + "wait", wait);
    chk.get_multifab(p + "wait_carry", wait_carry);
    chk.get_multifab(p + "storage", storage);
}

void
apply_green_ampt_recovery (amrex::MultiFab& state, const amrex::MultiFab& conductivity,
                           const amrex::MultiFab& storage_max, GreenAmptRecovery& rec,
                           amrex::MultiFab& infiltrated, amrex::MultiFab& infiltrated_carry,
                           amrex::Real dry_depth, amrex::Real dt,
                           const amrex::MultiFab* capacity, amrex::MultiFab* soil,
                           amrex::MultiFab* soil_carry)
{
    AMREX_ALWAYS_ASSERT((capacity == nullptr) == (soil == nullptr)
                        && (soil == nullptr) == (soil_carry == nullptr));
    const auto& s = state.arrays();
    const auto& kk = conductivity.const_arrays();
    const auto& mx = storage_max.const_arrays();
    const auto& ff = infiltrated.arrays();
    const auto& fc = infiltrated_carry.arrays();
    const auto& dx = rec.upper_max.const_arrays();
    const auto& ev = rec.event.arrays();
    const auto& ec = rec.event_carry.arrays();
    const auto& up = rec.upper.arrays();
    const auto& uc = rec.upper_carry.arrays();
    const auto& wt = rec.wait.arrays();
    const auto& wc = rec.wait_carry.arrays();
    const auto& me = rec.storage.arrays();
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
            // An impervious cell, or a depth that is negative or not finite
            // (left for the check of the state).
            if (!(kc > 0.0) || !(w >= 0.0)) { return; }
            const double tau = static_cast<double>(dt);
            const double root_k = green_ampt_root_k(kc);
            double t_left = static_cast<double>(wt[box_no](i, j, k))
                            + static_cast<double>(wc[box_no](i, j, k)) - tau;
            if (!(t_left > 0.0)) { t_left = 0.0; }
            double f = static_cast<double>(ev[box_no](i, j, k))
                       + static_cast<double>(ec[box_no](i, j, k));
            double d = static_cast<double>(up[box_no](i, j, k))
                       + static_cast<double>(uc[box_no](i, j, k));
            const double d_max = static_cast<double>(dx[box_no](i, j, k));
            if (!(w > 0.0)) {
                // No water: the upper zone dries and F falls with it.
                const double r = green_ampt_recovery_rate(root_k) * d_max * tau;
                d = (d + r < d_max) ? d + r : d_max;
                f = (f - r > 0.0) ? f - r : 0.0;
                if (!(t_left > 0.0)) {
                    // Dry for T_r or more: the next water starts a new storm.
                    const double m_max = static_cast<double>(mx[box_no](i, j, k));
                    me[box_no](i, j, k) = (d_max > 0.0)
                        ? static_cast<amrex::Real>(m_max * (d / d_max))
                        : static_cast<amrex::Real>(m_max);
                    f = 0.0;
                }
                keep(ev[box_no](i, j, k), ec[box_no](i, j, k), f);
                keep(up[box_no](i, j, k), uc[box_no](i, j, k), d);
                keep(wt[box_no](i, j, k), wc[box_no](i, j, k), t_left);
                return;
            }
            const double m = static_cast<double>(me[box_no](i, j, k));
            const double rate = w / tau;  // the water available, as a rate
            double df = w;
            if (rate > kc) {
                t_left = green_ampt_dry_time(root_k);
                const double fs = kc * m / (rate - kc);  // eq. 4-29
                if (f >= fs) {
                    df = green_ampt_ponded_step(f, kc, m, tau);
                } else if (f + w >= fs) {
                    // Saturated after (F_s - F) / i of the step.
                    const double t_sat = (fs - f) / rate;
                    df = (fs - f) + green_ampt_ponded_step(fs, kc, m, tau - t_sat);
                }
            }
            keep(wt[box_no](i, j, k), wc[box_no](i, j, k), t_left);
            // Never more than the water the cell holds (apply_green_ampt).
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
            // The depth the state lost, as remove_water counted it.
            const double taken = (static_cast<double>(ff[box_no](i, j, k))
                                  - static_cast<double>(f_before))
                                 + (static_cast<double>(fc[box_no](i, j, k))
                                    - static_cast<double>(c_before));
            keep(ev[box_no](i, j, k), ec[box_no](i, j, k), f + taken);
            keep(up[box_no](i, j, k), uc[box_no](i, j, k), (d - taken > 0.0) ? d - taken : 0.0);
            if (layer) {
                const double t = static_cast<double>(sl[box_no](i, j, k))
                                 + static_cast<double>(sk[box_no](i, j, k)) + taken;
                keep(sl[box_no](i, j, k), sk[box_no](i, j, k), t);
            }
        });
    amrex::Gpu::streamSynchronize();
}

} // namespace flume
