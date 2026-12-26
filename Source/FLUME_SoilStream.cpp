#include "FLUME_SoilStream.H"
#include "FLUME_Raster.H"
#include "FLUME_SoilWater.H"

#include <AMReX.H>
#include <AMReX_Algorithm.H>
#include <AMReX_GpuAtomic.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_ParReduce.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace flume {

namespace {

//! The largest number of a slope: every whole number up to it is exact in a
//! float.
constexpr amrex::Real max_number = amrex::Real(16777216.0);

//! The sum of the units of a slope stays below 2 to this power, one bit
//! short of what a Long holds, so that parts rounded up fit too.
constexpr int sum_bits = 61;

//! The number of cells, over all ranks, whose number is not whole or is
//! beyond max_number either way.
amrex::Long
count_not_whole (const amrex::MultiFab& number)
{
    const auto& a = number.const_arrays();
    const amrex::Real big = max_number;
    amrex::Long n = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpSum>{},
                                     amrex::TypeList<amrex::Long>{}, number, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            -> amrex::GpuTuple<amrex::Long>
        {
            const amrex::Real v = a[box_no](i, j, k);
            const bool in = amrex::Math::abs(v) <= big;   // false for a nan
            return {amrex::Long(in && amrex::Math::floor(v) == v ? 0 : 1)};
        });
    amrex::ParallelDescriptor::ReduceLongSum(n);
    return n;
}

//! Count the cells of each number L in `all` (L and -L) and `stream` (-L),
//! over all ranks; both have a place for every L up to the largest. Returns
//! the number of stream cells that are buildings, over all ranks.
amrex::Long
count_cells (const amrex::MultiFab& number, const amrex::MultiFab* buildings,
             amrex::Gpu::DeviceVector<amrex::Long>& all,
             amrex::Gpu::DeviceVector<amrex::Long>& stream)
{
    const auto& a = number.const_arrays();
    const bool has_b = buildings != nullptr;
    // Never read without buildings.
    const auto& bb = has_b ? buildings->const_arrays() : number.const_arrays();
    amrex::Long* const n_all = all.data();
    amrex::Long* const n_stream = stream.data();
    amrex::Long bad = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpSum>{},
                                       amrex::TypeList<amrex::Long>{}, number,
                                       amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            -> amrex::GpuTuple<amrex::Long>
        {
            const int v = static_cast<int>(a[box_no](i, j, k));
            if (v == 0) { return {amrex::Long(0)}; }
            amrex::Gpu::Atomic::Add(n_all + amrex::Math::abs(v), amrex::Long(1));
            if (v > 0) { return {amrex::Long(0)}; }
            amrex::Gpu::Atomic::Add(n_stream - v, amrex::Long(1));
            return {amrex::Long(has_b && bb[box_no](i, j, k) > amrex::Real(0.0) ? 1 : 0)};
        });
    amrex::ParallelDescriptor::ReduceLongSum(bad);
    return bad;
}

//! `v` of the device, summed over the ranks, on the host.
std::vector<amrex::Long>
sum_over_ranks (const amrex::Gpu::DeviceVector<amrex::Long>& v)
{
    std::vector<amrex::Long> h(v.size());
    amrex::Gpu::copy(amrex::Gpu::deviceToHost, v.begin(), v.end(), h.begin());
    amrex::ParallelDescriptor::ReduceLongSum(h.data(), static_cast<int>(h.size()));
    return h;
}

//! slope = 1 + place[|number|], with the sign of the number; 0 where it is 0.
void
set_slopes (amrex::iMultiFab& slope, const amrex::MultiFab& number,
            const amrex::Gpu::DeviceVector<int>& place)
{
    const auto& s = slope.arrays();
    const auto& a = number.const_arrays();
    const int* const p = place.data();
    amrex::ParallelFor(number, [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const int v = static_cast<int>(a[box_no](i, j, k));
            const int at = p[amrex::Math::abs(v)] + 1;
            s[box_no](i, j, k) = (v == 0) ? 0 : (v > 0 ? at : -at);
        });
    amrex::Gpu::streamSynchronize();
}

//! The unit in which numbers of at most `largest` > 0 are counted, so that
//! `cells` of them add up to less than 2^sum_bits units: a power of 2, never
//! below the smallest normal double.
double
unit_for (double largest, amrex::Long cells)
{
    int e = 0;
    std::frexp(largest * static_cast<double>(cells), &e);     // the product is below 2^e
    return std::ldexp(1.0, std::max(e - sum_bits, std::numeric_limits<double>::min_exponent));
}

//! The largest depth of `ret` in the cells of a slope, over all ranks, m.
double
largest_return (const amrex::MultiFab& ret, const amrex::iMultiFab& slope)
{
    const auto& rr = ret.const_arrays();
    const auto& s = slope.const_arrays();
    double m = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpMax>{},
                                amrex::TypeList<double>{}, ret, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            -> amrex::GpuTuple<double>
        {
            return {s[box_no](i, j, k) != 0 ? static_cast<double>(rr[box_no](i, j, k)) : 0.0};
        });
    amrex::ParallelDescriptor::ReduceRealMax(m);
    return m;
}

//! Add the whole units of `ret` of every cell of a slope to `sum`, put the
//! rest back into the lower store, and set `ret` to 0 there.
void
take_units (SoilWater& w, const amrex::iMultiFab& slope, double unit,
            amrex::Gpu::DeviceVector<amrex::Long>& sum)
{
    const auto& rr = w.step_return.arrays();
    const auto& gg = w.lower.arrays();
    const auto& gc = w.lower_carry.arrays();
    const auto& s = slope.const_arrays();
    amrex::Long* const total = sum.data();
    amrex::ParallelFor(w.step_return,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const int at = s[box_no](i, j, k);
            if (at == 0) { return; }
            // Division by a power of 2, and the difference, are exact.
            const double r = static_cast<double>(rr[box_no](i, j, k));
            const double n = std::floor(r / unit);
            const double g = static_cast<double>(gg[box_no](i, j, k))
                             + static_cast<double>(gc[box_no](i, j, k)) + (r - n * unit);
            const auto g_r = static_cast<amrex::Real>(g);
            gg[box_no](i, j, k) = g_r;
            gc[box_no](i, j, k) = static_cast<amrex::Real>(g - static_cast<double>(g_r));
            rr[box_no](i, j, k) = amrex::Real(0.0);
            amrex::Gpu::Atomic::Add(total + (amrex::Math::abs(at) - 1),
                                    static_cast<amrex::Long>(n));
        });
    amrex::Gpu::streamSynchronize();
}

//! Set `ret` of the stream cells to the share of their slope, m.
void
give_shares (amrex::MultiFab& ret, const amrex::iMultiFab& slope,
             const amrex::Gpu::DeviceVector<double>& share)
{
    const auto& rr = ret.arrays();
    const auto& s = slope.const_arrays();
    const double* const depth = share.data();
    amrex::ParallelFor(ret, [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const int at = s[box_no](i, j, k);
            if (at < 0) { rr[box_no](i, j, k) = static_cast<amrex::Real>(depth[-at - 1]); }
        });
    amrex::Gpu::streamSynchronize();
}

/**
 * A bound on the rate, m/s, at which the lower store of a cell returns water
 * over a step of any length, from the stores S and G at its start:
 * (1 - d)(min(a, b) S + b G). The store drains at b g, and g is at most G
 * plus the water that has come from S: at most S, and at most a S t.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE double
return_bound (double s, double g, double a, double b, double d) noexcept
{
    return (1.0 - d) * (amrex::min(a, b) * s + b * g);
}

//! The largest return_bound in the cells of a slope, over all ranks; with
//! `sum`, instead add the bounds, in units rounded up, to it.
double
return_bounds (const SoilWater& w, const amrex::iMultiFab& slope, double unit,
               amrex::Gpu::DeviceVector<amrex::Long>* sum)
{
    const auto& ss = w.soil.const_arrays();
    const auto& sc = w.soil_carry.const_arrays();
    const auto& gg = w.lower.const_arrays();
    const auto& gc = w.lower_carry.const_arrays();
    const auto& aa = w.percolation.const_arrays();
    const auto& bb = w.outflow_rate.const_arrays();
    const auto& dd = w.deep_fraction.const_arrays();
    const auto& sl = slope.const_arrays();
    amrex::Long* const total = (sum != nullptr) ? sum->data() : nullptr;
    double m = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpMax>{},
                                amrex::TypeList<double>{}, w.soil, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            -> amrex::GpuTuple<double>
        {
            const int at = sl[box_no](i, j, k);
            if (at == 0) { return {0.0}; }
            const double r = return_bound(static_cast<double>(ss[box_no](i, j, k))
                                              + static_cast<double>(sc[box_no](i, j, k)),
                                          static_cast<double>(gg[box_no](i, j, k))
                                              + static_cast<double>(gc[box_no](i, j, k)),
                                          static_cast<double>(aa[box_no](i, j, k)),
                                          static_cast<double>(bb[box_no](i, j, k)),
                                          static_cast<double>(dd[box_no](i, j, k)));
            if (total != nullptr) {
                amrex::Gpu::Atomic::Add(total + (amrex::Math::abs(at) - 1),
                                        static_cast<amrex::Long>(std::ceil(r / unit)));
            }
            return {r};
        });
    if (sum == nullptr) { amrex::ParallelDescriptor::ReduceRealMax(m); }
    return m;
}

void
set_zero (amrex::Gpu::DeviceVector<amrex::Long>& v)
{
    amrex::Long* const p = v.data();
    amrex::ParallelFor(static_cast<amrex::Long>(v.size()),
                       [=] AMREX_GPU_DEVICE (amrex::Long n) noexcept { p[n] = 0; });
    amrex::Gpu::streamSynchronize();
}

} // namespace

SoilStream::SoilStream (const std::string& file, const amrex::Geometry& geom,
                        const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
                        const amrex::MultiFab* buildings)
    : number(ba, dm, 1, 0), slope(ba, dm, 1, 0)
{
    const std::string key = "flume.soil_water.stream_file (" + file + "): ";
    sample_nearest(number, 0, read_raster("soil_water.stream_file", file, geom), geom);
    const amrex::Long odd = count_not_whole(number);
    if (odd > 0) {
        amrex::Abort(key + std::to_string(odd) + " cell(s) of the domain take a value that is not"
                     " a whole number from -16777216 to 16777216");
    }
    // The numbers of the file may have gaps: the slopes are counted without.
    const auto largest = static_cast<std::size_t>(number.norm0(0, 0));
    amrex::Gpu::DeviceVector<amrex::Long> d_all(largest + 1);
    amrex::Gpu::DeviceVector<amrex::Long> d_stream(largest + 1);
    set_zero(d_all);
    set_zero(d_stream);
    const amrex::Long in_building = count_cells(number, buildings, d_all, d_stream);
    const std::vector<amrex::Long> all = sum_over_ranks(d_all);
    const std::vector<amrex::Long> stream = sum_over_ranks(d_stream);
    std::vector<int> place(largest + 1, 0);
    amrex::Long n_lost = 0, n_cells = 0, n_stream = 0;
    std::size_t first_lost = 0;
    for (std::size_t n = 1; n <= largest; ++n) {
        if (all[n] == 0) { continue; }
        if (stream[n] == 0) {
            if (n_lost == 0) { first_lost = n; }
            ++n_lost;
        }
        place[n] = static_cast<int>(m_stream_cells.size());
        m_stream_cells.push_back(stream[n]);
        m_most_cells = std::max(m_most_cells, all[n]);
        n_cells += all[n];
        n_stream += stream[n];
    }
    if (n_cells == 0) {
        amrex::Abort(key + "every cell of the domain takes 0, so no water would go to a stream");
    }
    if (n_lost > 0) {
        amrex::Abort(key + std::to_string(n_lost) + " slope(s) have no stream cell in the domain;"
                     " the first is " + std::to_string(first_lost) + ", with no cell of -"
                     + std::to_string(first_lost));
    }
    if (in_building > 0) {
        amrex::Abort(key + std::to_string(in_building) + " stream cell(s) are building cells");
    }
    amrex::Gpu::DeviceVector<int> d_place(place.size());
    amrex::Gpu::copy(amrex::Gpu::hostToDevice, place.begin(), place.end(), d_place.begin());
    set_slopes(slope, number, d_place);
    m_sum.resize(m_stream_cells.size());
    m_share.resize(m_stream_cells.size());
    amrex::Print() << "FLUME: soil water: the lower stores of " << n_cells << " cell(s), "
                   << m_stream_cells.size() << " slope(s), drain to " << n_stream
                   << " stream cell(s) (" << file << ")\n";
}

void
SoilStream::route (SoilWater& w)
{
    const double largest = largest_return(w.step_return, slope);
    if (!(largest > 0.0)) { return; }
    const double unit = unit_for(largest, m_most_cells);
    set_zero(m_sum);
    take_units(w, slope, unit, m_sum);
    const std::vector<amrex::Long> units = sum_over_ranks(m_sum);
    std::vector<double> share(units.size());
    for (std::size_t n = 0; n < units.size(); ++n) {
        share[n] = static_cast<double>(units[n]) * unit / static_cast<double>(m_stream_cells[n]);
    }
    amrex::Gpu::copy(amrex::Gpu::hostToDevice, share.begin(), share.end(), m_share.begin());
    give_shares(w.step_return, slope, m_share);
}

double
SoilStream::max_rate (const SoilWater& w)
{
    const double largest = return_bounds(w, slope, 1.0, nullptr);
    if (!(largest > 0.0)) { return 0.0; }
    const double unit = unit_for(largest, m_most_cells);
    set_zero(m_sum);
    return_bounds(w, slope, unit, &m_sum);
    amrex::Gpu::streamSynchronize();
    const std::vector<amrex::Long> units = sum_over_ranks(m_sum);
    double r = 0.0;
    for (std::size_t n = 0; n < units.size(); ++n) {
        r = std::max(r, static_cast<double>(units[n]) * unit
                            / static_cast<double>(m_stream_cells[n]));
    }
    return r;
}

bool
SoilStream::in_checkpoint (const CheckpointReader& chk, const std::string& prefix)
{
    return chk.has("multifab/" + prefix + "_stream");
}

void
SoilStream::write_checkpoint (CheckpointWriter& chk, const std::string& prefix) const
{
    chk.put_multifab(prefix + "_stream", number);
}

void
SoilStream::read_checkpoint (const CheckpointReader& chk, const std::string& prefix) const
{
    amrex::MultiFab saved(number.boxArray(), number.DistributionMap(), 1, 0);
    chk.get_multifab(prefix + "_stream", saved);
    amrex::MultiFab::Subtract(saved, number, 0, 0, 1, 0);
    if (saved.norm0(0, 0) != amrex::Real(0.0)) {
        chk.fail("its slopes and stream cells differ from those of flume.soil_water.stream_file");
    }
}

} // namespace flume
