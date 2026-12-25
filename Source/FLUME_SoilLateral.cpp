#include "FLUME_SoilLateral.H"
#include "FLUME_CellParameter.H"
#include "FLUME_SoilWater.H"

#include <AMReX.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_ParReduce.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>

#include <limits>
#include <string>

namespace flume {

namespace {

//! The largest T / C a cell may have, m/s: far above any soil, and small
//! enough that it fits a Real in both precisions.
constexpr double max_lateral_speed = 1.0e30;

//! The largest fraction of its water a layer hands on in one step
//! (lateral_fraction). The four parts are each rounded to a Real; the margin
//! keeps their sum below what the layer holds for layers in the normal
//! range, and lateral_parts checks the sum itself, which also covers the
//! smallest numbers a Real holds.
constexpr double max_fraction = 1.0 - 16.0 * static_cast<double>(
                                           std::numeric_limits<amrex::Real>::epsilon());

//! Convert T (m2/h) to T / C (m/s) in place: 0 where C = 0 (no soil layer)
//! and where `buildings` (may be null) is above 0. Returns the number of
//! cells, over all ranks, whose T / C is above max_lateral_speed. A free
//! function: nvcc does not accept a device lambda in a constructor.
amrex::Long
convert_transmissivity (amrex::MultiFab& t, const amrex::MultiFab& capacity,
                        const amrex::MultiFab* buildings)
{
    const auto& tt = t.arrays();
    const auto& cc = capacity.const_arrays();
    const bool has_b = buildings != nullptr;
    // Never read without buildings.
    const auto& bb = has_b ? buildings->const_arrays() : capacity.const_arrays();
    const double big = max_lateral_speed;
    amrex::Long n = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpSum>{},
                                     amrex::TypeList<amrex::Long>{}, t, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            -> amrex::GpuTuple<amrex::Long>
        {
            const double t_s = static_cast<double>(tt[box_no](i, j, k)) / 3600.0;
            const double cap = static_cast<double>(cc[box_no](i, j, k));
            const bool soil = cap > 0.0
                              && !(has_b && bb[box_no](i, j, k) > amrex::Real(0.0));
            // Whether T / C is at most `big`, decided without forming a
            // quotient that is not (FLUME_SoilWater.cpp, convert_soil_inputs).
            const double t_floor = t_s / big;
            const bool fits = soil ? t_floor <= cap : true;
            const double v = t_s / amrex::max(amrex::max(cap, t_floor),
                                              std::numeric_limits<double>::min());
            tt[box_no](i, j, k) = soil ? static_cast<amrex::Real>(v) : amrex::Real(0.0);
            return {amrex::Long(fits ? 0 : 1)};
        });
    amrex::ParallelDescriptor::ReduceLongSum(n);
    return n;
}

//! Set `open` to 1 in the valid cells that take water (not a building), and
//! in the ghost cells that are such cells of another box or of the other
//! end of a periodic domain; 0 elsewhere (outside a side that is not
//! periodic).
void
fill_open (amrex::MultiFab& open, const amrex::MultiFab* buildings,
           const amrex::Geometry& geom)
{
    open.setVal(amrex::Real(0.0));
    const auto& oo = open.arrays();
    const bool has_b = buildings != nullptr;
    const auto& bb = has_b ? buildings->const_arrays() : open.const_arrays();
    amrex::ParallelFor(open,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const bool building = has_b && bb[box_no](i, j, k) > amrex::Real(0.0);
            oo[box_no](i, j, k) = building ? amrex::Real(0.0) : amrex::Real(1.0);
        });
    amrex::Gpu::streamSynchronize();
    open.FillBoundary(geom.periodicity());
}

//! The depth each soil layer hands to its four neighbours over `dt`
//! (components x-, x+, y-, y+ of `parts`, valid cells).
void
lateral_parts (amrex::MultiFab& parts, const SoilWater& w, const amrex::MultiFab& speed,
               const amrex::MultiFab& open, const amrex::MultiFab& bed,
               const amrex::Geometry& geom, amrex::Real dt)
{
    const auto& pp = parts.arrays();
    const auto& ss = w.soil.const_arrays();
    const auto& sc = w.soil_carry.const_arrays();
    const auto& vv = speed.const_arrays();
    const auto& oo = open.const_arrays();
    const auto& zz = bed.const_arrays();
    const double ax = static_cast<double>(geom.InvCellSize(0))
                      * static_cast<double>(geom.InvCellSize(0));
    const double ay = static_cast<double>(geom.InvCellSize(1))
                      * static_cast<double>(geom.InvCellSize(1));
    const double step = static_cast<double>(dt);
    const double most = max_fraction;
    amrex::ParallelFor(parts,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const auto& z = zz[box_no];
            const auto& o = oo[box_no];
            const double s = static_cast<double>(ss[box_no](i, j, k))
                             + static_cast<double>(sc[box_no](i, j, k));
            const double v = static_cast<double>(vv[box_no](i, j, k));
            const double z0 = static_cast<double>(z(i, j, k));
            const double r0 = lateral_rate(v, z0, static_cast<double>(z(i - 1, j, k)), ax,
                                           static_cast<double>(o(i - 1, j, k)));
            const double r1 = lateral_rate(v, z0, static_cast<double>(z(i + 1, j, k)), ax,
                                           static_cast<double>(o(i + 1, j, k)));
            const double r2 = lateral_rate(v, z0, static_cast<double>(z(i, j - 1, k)), ay,
                                           static_cast<double>(o(i, j - 1, k)));
            const double r3 = lateral_rate(v, z0, static_cast<double>(z(i, j + 1, k)), ay,
                                           static_cast<double>(o(i, j + 1, k)));
            const double lam = r0 + r1 + r2 + r3;
            // The water lost, per unit of rate: s (1 - e^(-lam dt)) / lam.
            // The divisor is never 0, so both arms may be computed before
            // the select (an FP trap would stop 0 / 0).
            const double f = (lam > 0.0)
                ? s * lateral_fraction(lam, step, most)
                      / amrex::max(lam, std::numeric_limits<double>::min())
                : 0.0;
            const auto p0 = static_cast<amrex::Real>(f * r0);
            const auto p1 = static_cast<amrex::Real>(f * r1);
            const auto p2 = static_cast<amrex::Real>(f * r2);
            const auto p3 = static_cast<amrex::Real>(f * r3);
            // A layer never hands on more than it holds: where the parts as
            // rounded add up to more (a layer of a few of the smallest
            // numbers a Real holds), it hands nothing on this step. The sum
            // is formed as lateral_exchange forms it.
            const double out = static_cast<double>(p0) + static_cast<double>(p1)
                               + static_cast<double>(p2) + static_cast<double>(p3);
            const amrex::Real keep = (out <= s) ? amrex::Real(1.0) : amrex::Real(0.0);
            pp[box_no](i, j, k, 0) = keep * p0;
            pp[box_no](i, j, k, 1) = keep * p1;
            pp[box_no](i, j, k, 2) = keep * p2;
            pp[box_no](i, j, k, 3) = keep * p3;
        });
    amrex::Gpu::streamSynchronize();
}

//! Take from each layer the parts it hands on and give it those of its
//! neighbours (`parts` with filled ghost cells); a layer that received
//! water and holds more than its capacity returns the excess (`step`, and
//! the running total `total` with its carry).
void
lateral_exchange (SoilWater& w, const amrex::MultiFab& parts, amrex::MultiFab& step,
                  amrex::MultiFab& total, amrex::MultiFab& total_carry)
{
    const auto& pp = parts.const_arrays();
    const auto& ss = w.soil.arrays();
    const auto& sc = w.soil_carry.arrays();
    const auto& cc = w.capacity.const_arrays();
    const auto& ee = step.arrays();
    const auto& tt = total.arrays();
    const auto& tc = total_carry.arrays();
    // Each cell writes only itself, and reads the parts of its neighbours,
    // which this kernel does not change. In double precision, on the layer
    // with its carry.
    amrex::ParallelFor(w.soil,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const auto& p = pp[box_no];
            const double s = static_cast<double>(ss[box_no](i, j, k))
                             + static_cast<double>(sc[box_no](i, j, k));
            const double out = static_cast<double>(p(i, j, k, 0))
                               + static_cast<double>(p(i, j, k, 1))
                               + static_cast<double>(p(i, j, k, 2))
                               + static_cast<double>(p(i, j, k, 3));
            // From x- its part towards x+, and so on.
            const double in = static_cast<double>(p(i - 1, j, k, 1))
                              + static_cast<double>(p(i + 1, j, k, 0))
                              + static_cast<double>(p(i, j - 1, k, 3))
                              + static_cast<double>(p(i, j + 1, k, 2));
            double s1 = (s - out) + in;
            // Only a layer that received water exfiltrates: one that
            // Green-Ampt left above C by the rounding of the depth
            // (FLUME_SoilWater.H) is left as it is.
            const double cap = static_cast<double>(cc[box_no](i, j, k));
            const double excess = (in > 0.0 && s1 > cap) ? s1 - cap : 0.0;
            // The layer loses what the surface gets, as a Real that is not
            // above the excess (two roundings lower where the cast rounded
            // up), so a cell with no soil layer is not left below 0.
            auto e = static_cast<amrex::Real>(excess);
            if (static_cast<double>(e) > excess) {
                e = static_cast<amrex::Real>(
                    excess * (1.0 - 2.0 * static_cast<double>(
                                              std::numeric_limits<amrex::Real>::epsilon())));
            }
            s1 -= static_cast<double>(e);
            const auto s_r = static_cast<amrex::Real>(s1);
            ss[box_no](i, j, k) = s_r;
            sc[box_no](i, j, k) = static_cast<amrex::Real>(s1 - static_cast<double>(s_r));
            ee[box_no](i, j, k) = e;
            const amrex::Real t0 = tt[box_no](i, j, k);
            const amrex::Real y = e + tc[box_no](i, j, k);
            const amrex::Real t1 = t0 + y;
            tc[box_no](i, j, k) = y - (t1 - t0);
            tt[box_no](i, j, k) = t1;
        });
    amrex::Gpu::streamSynchronize();
}

//! The largest rate, m/s, at which a layer hands water across one face,
//! over the cells of all ranks.
double
max_face_rate (const SoilWater& w, const amrex::MultiFab& speed, const amrex::MultiFab& open,
               const amrex::MultiFab& bed, const amrex::Geometry& geom)
{
    const auto& ss = w.soil.const_arrays();
    const auto& sc = w.soil_carry.const_arrays();
    const auto& vv = speed.const_arrays();
    const auto& oo = open.const_arrays();
    const auto& zz = bed.const_arrays();
    const double ax = static_cast<double>(geom.InvCellSize(0))
                      * static_cast<double>(geom.InvCellSize(0));
    const double ay = static_cast<double>(geom.InvCellSize(1))
                      * static_cast<double>(geom.InvCellSize(1));
    double r = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpMax>{},
                                amrex::TypeList<double>{}, w.soil, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            -> amrex::GpuTuple<double>
        {
            const auto& z = zz[box_no];
            const auto& o = oo[box_no];
            const double s = static_cast<double>(ss[box_no](i, j, k))
                             + static_cast<double>(sc[box_no](i, j, k));
            const double v = static_cast<double>(vv[box_no](i, j, k));
            const double z0 = static_cast<double>(z(i, j, k));
            const double r0 = lateral_rate(v, z0, static_cast<double>(z(i - 1, j, k)), ax,
                                           static_cast<double>(o(i - 1, j, k)));
            const double r1 = lateral_rate(v, z0, static_cast<double>(z(i + 1, j, k)), ax,
                                           static_cast<double>(o(i + 1, j, k)));
            const double r2 = lateral_rate(v, z0, static_cast<double>(z(i, j - 1, k)), ay,
                                           static_cast<double>(o(i, j - 1, k)));
            const double r3 = lateral_rate(v, z0, static_cast<double>(z(i, j + 1, k)), ay,
                                           static_cast<double>(o(i, j + 1, k)));
            return {s * amrex::max(amrex::max(r0, r1), amrex::max(r2, r3))};
        });
    amrex::ParallelDescriptor::ReduceRealMax(r);
    return r;
}

//! valley_part of the cell (i, j, k), from the bed `z` and the mask `o`.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE double
part_at (double width, double dx, double dy, const amrex::Array4<const amrex::Real>& z,
         const amrex::Array4<const amrex::Real>& o, int i, int j, int k) noexcept
{
    return valley_part(width, dx, dy, static_cast<double>(z(i, j, k)),
                       static_cast<double>(z(i - 1, j, k)), static_cast<double>(z(i + 1, j, k)),
                       static_cast<double>(z(i, j - 1, k)), static_cast<double>(z(i, j + 1, k)),
                       static_cast<double>(o(i - 1, j, k)), static_cast<double>(o(i + 1, j, k)),
                       static_cast<double>(o(i, j - 1, k)), static_cast<double>(o(i, j + 1, k)));
}

//! Multiply the capacity, the water and the cover of the soil layers of `w`
//! by valley_part. Returns the numbers of cells with a soil layer, over all
//! ranks, that are valleys and whose layer is narrower than the cell, and
//! the capacity taken away, m3.
amrex::GpuTuple<amrex::Long, amrex::Long, double>
narrow_valley_layers (SoilWater& w, const amrex::MultiFab& open, const amrex::MultiFab& bed,
                      const amrex::Geometry& geom, amrex::Real width)
{
    const auto& cc = w.capacity.arrays();
    const auto& ss = w.soil.arrays();
    const auto& vv = w.cover.arrays();
    const auto& oo = open.const_arrays();
    const auto& zz = bed.const_arrays();
    const double dx = static_cast<double>(geom.CellSize(0));
    const double dy = static_cast<double>(geom.CellSize(1));
    const double wide = static_cast<double>(width);
    auto r = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpSum, amrex::ReduceOpSum,
                                              amrex::ReduceOpSum>{},
                              amrex::TypeList<amrex::Long, amrex::Long, double>{}, w.capacity,
                              amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            -> amrex::GpuTuple<amrex::Long, amrex::Long, double>
        {
            const double part = part_at(wide, dx, dy, zz[box_no], oo[box_no], i, j, k);
            const double cap = static_cast<double>(cc[box_no](i, j, k));
            const bool soil = cap > 0.0 && oo[box_no](i, j, k) > amrex::Real(0.0);
            if (soil && part < 1.0) {
                // The water as rounded stays at most the capacity as rounded:
                // both are the product with one number, and rounding keeps
                // their order.
                cc[box_no](i, j, k) = static_cast<amrex::Real>(cap * part);
                ss[box_no](i, j, k) = static_cast<amrex::Real>(
                    static_cast<double>(ss[box_no](i, j, k)) * part);
                vv[box_no](i, j, k) = static_cast<amrex::Real>(part);
            }
            // A strip of 0 width marks every valley cell.
            const bool valley = soil
                                && part_at(0.0, dx, dy, zz[box_no], oo[box_no], i, j, k) < 1.0;
            return {amrex::Long(valley ? 1 : 0), amrex::Long(soil && part < 1.0 ? 1 : 0),
                    soil ? cap * (1.0 - part) : 0.0};
        });
    amrex::Long n[2] = {amrex::get<0>(r), amrex::get<1>(r)};
    amrex::ParallelDescriptor::ReduceLongSum(n, 2);
    double less = amrex::get<2>(r) * dx * dy;
    amrex::ParallelDescriptor::ReduceRealSum(less);
    return {n[0], n[1], less};
}

} // namespace

SoilLateral::SoilLateral (const Inputs& in, const amrex::Geometry& geom,
                          const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
                          const amrex::MultiFab& capacity, const amrex::MultiFab* buildings)
    : speed(ba, dm, 1, 0), open(ba, dm, 1, amrex::IntVect(1, 1, 0)),
      parts(ba, dm, 4, amrex::IntVect(1, 1, 0)), exfiltrated(ba, dm, 1, 0),
      exfiltrated_carry(ba, dm, 1, 0), step_exfiltrated(ba, dm, 1, 0)
{
    const amrex::Real zero = amrex::Real(0.0);
    const amrex::Real inf = std::numeric_limits<amrex::Real>::infinity();
    const std::string t = fill_cell_parameter(speed, in.sw_transmissivity,
                                              "soil_water.transmissivity", geom, zero, true,
                                              inf, false, ">= 0 (m2/h)");
    const amrex::Long too_fast = convert_transmissivity(speed, capacity, buildings);
    if (too_fast > 0) {
        amrex::Abort("flume.soil_water.transmissivity / capacity: " + std::to_string(too_fast)
                     + " cell(s) give a speed above 1e30 m/s (the transmissivity is too large for the"
                       " capacity)");
    }
    fill_open(open, buildings, geom);
    // The ghost cells outside a side that is not periodic stay 0: no part
    // comes in from there (lateral_exchange).
    parts.setVal(zero);
    exfiltrated.setVal(zero);
    exfiltrated_carry.setVal(zero);
    step_exfiltrated.setVal(zero);
    amrex::Print() << "FLUME: soil water (lateral): transmissivity " << t
                   << " m2/h; the soil layers hand water down the slope of the bed\n";
}

void
SoilLateral::narrow_valleys (SoilWater& w, const amrex::MultiFab& bed,
                             const amrex::Geometry& geom, amrex::Real width) const
{
    const auto r = narrow_valley_layers(w, open, bed, geom, width);
    amrex::Print() << "FLUME: soil water (lateral): valley width " << width << " m: "
                   << amrex::get<0>(r) << " valley cell(s), " << amrex::get<1>(r)
                   << " with a soil layer narrower than the cell; the layers hold "
                   << amrex::get<2>(r) << " m3 less when full\n";
}

void
SoilLateral::move (SoilWater& w, const amrex::MultiFab& bed, const amrex::Geometry& geom,
                   amrex::Real dt)
{
    lateral_parts(parts, w, speed, open, bed, geom, dt);
    parts.FillBoundary(geom.periodicity());
    lateral_exchange(w, parts, step_exfiltrated, exfiltrated, exfiltrated_carry);
}

double
SoilLateral::max_rate (const SoilWater& w, const amrex::MultiFab& bed,
                       const amrex::Geometry& geom) const
{
    return 4.0 * max_face_rate(w, speed, open, bed, geom);
}

bool
SoilLateral::in_checkpoint (const CheckpointReader& chk, const std::string& prefix)
{
    return chk.has("multifab/" + prefix + "_lateral_speed");
}

void
SoilLateral::write_checkpoint (CheckpointWriter& chk, const std::string& prefix) const
{
    // The parameter, so that a restart with another stops (read_checkpoint).
    chk.put_multifab(prefix + "_lateral_speed", speed);
    chk.put_multifab(prefix + "_exfiltrated", exfiltrated);
    chk.put_multifab(prefix + "_exfiltrated_carry", exfiltrated_carry);
}

void
SoilLateral::read_checkpoint (const CheckpointReader& chk, const std::string& prefix)
{
    amrex::MultiFab saved(speed.boxArray(), speed.DistributionMap(), 1, 0);
    chk.get_multifab(prefix + "_lateral_speed", saved);
    amrex::MultiFab::Subtract(saved, speed, 0, 0, 1, 0);
    if (saved.norm0(0, 0) != amrex::Real(0.0)) {
        chk.fail("its flume.soil_water.transmissivity over capacity differs from that of the"
                 " inputs");
    }
    chk.get_multifab(prefix + "_exfiltrated", exfiltrated);
    chk.get_multifab(prefix + "_exfiltrated_carry", exfiltrated_carry);
}

} // namespace flume
