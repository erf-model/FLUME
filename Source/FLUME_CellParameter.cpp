#include "FLUME_CellParameter.H"
#include "FLUME_Raster.H"

#include <AMReX.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_ParReduce.H>
#include <AMReX_ParallelDescriptor.H>

#include <sstream>

namespace flume {

amrex::Long
count_outside (const amrex::MultiFab& mf, amrex::Real lo, bool lo_in, amrex::Real hi, bool hi_in)
{
    const auto& a = mf.const_arrays();
    amrex::Long n = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpSum>{},
                                     amrex::TypeList<amrex::Long>{}, mf, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            -> amrex::GpuTuple<amrex::Long>
        {
            const amrex::Real v = a[box_no](i, j, k);
            const bool ok = (lo_in ? v >= lo : v > lo) && (hi_in ? v <= hi : v < hi);
            return {ok ? amrex::Long(0) : amrex::Long(1)};
        });
    amrex::ParallelDescriptor::ReduceLongSum(n);
    return n;
}

std::string
fill_cell_parameter (amrex::MultiFab& dst, const SoilParameter& p, const std::string& key,
                     const amrex::Geometry& geom, amrex::Real lo, bool lo_in, amrex::Real hi,
                     bool hi_in, const std::string& range)
{
    std::ostringstream what;
    if (p.file.empty()) {
        dst.setVal(p.value);
        what << p.value;
        return what.str();
    }
    const Raster r = read_raster(key + "_file", p.file, geom);
    sample_nearest(dst, 0, r, geom);
    const amrex::Long bad = count_outside(dst, lo, lo_in, hi, hi_in);
    if (bad > 0) {
        amrex::Abort("flume." + key + "_file (" + p.file + "): " + std::to_string(bad)
                     + " cell(s) of the domain take a value that is not " + range);
    }
    what << "from " << dst.min(0) << " to " << dst.max(0) << " (" << p.file << ")";
    return what.str();
}

} // namespace flume
