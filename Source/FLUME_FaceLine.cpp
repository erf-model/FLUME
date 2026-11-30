#include "FLUME_FaceLine.H"

#include <AMReX.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Reduce.H>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <sstream>
#include <vector>

namespace flume {

namespace {

//! A cell centre within this part of a cell of a point is at the point: far
//! above the round-off of a coordinate in single precision, far below what
//! an input means.
constexpr double place_tolerance = 1.0e-6;

const char* const dir_name[2] = {"x", "y"};

//! The largest value of component 0 of `mf` on the valid cells of this rank
//! inside `cells`, or the lowest number when it has none there.
amrex::Real
local_max (const amrex::MultiFab& mf, const amrex::Box& cells)
{
    amrex::ReduceOps<amrex::ReduceOpMax> op;
    amrex::ReduceData<amrex::Real> data(op);
    for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const amrex::Box b = mfi.validbox() & cells;
        if (!b.ok()) { continue; }
        const auto& a = mf.const_array(mfi);
        op.eval(b, data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> amrex::GpuTuple<amrex::Real>
            {
                return {a(i, j, k)};
            });
    }
    return amrex::get<0>(data.value(op));
}

//! Add 1 to `count` in the cells of `cells`, also in the ghost cells.
void
add_one (amrex::iMultiFab& count, const amrex::Box& cells)
{
    for (amrex::MFIter mfi(count); mfi.isValid(); ++mfi) {
        const amrex::Box b = mfi.fabbox() & cells;
        if (!b.ok()) { continue; }
        const auto& c = count.array(mfi);
        amrex::ParallelFor(b,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                c(i, j, k) += 1;
            });
    }
}

std::vector<std::int64_t>
line_ints (const FaceLine& x)
{
    const int t = 1 - x.d;
    return {std::int64_t{x.d}, std::int64_t{x.faces.smallEnd(x.d)},
            std::int64_t{x.faces.smallEnd(t)}, std::int64_t{x.faces.bigEnd(t)}};
}

} // namespace

std::string
face_line_digits (double v)
{
    std::ostringstream s;
    // No more digits than a value read in the precision of the run holds.
    s << std::setprecision(std::min(10, std::numeric_limits<amrex::Real>::digits10)) << v;
    return s.str();
}

FaceLine
place_face_line (const std::string& kind, const std::string& key, const std::string& name,
                 const amrex::Array<amrex::Real, 2>& start,
                 const amrex::Array<amrex::Real, 2>& end, const amrex::Geometry& geom,
                 std::string& where)
{
    const auto& digits = face_line_digits;
    const amrex::Box& domain = geom.Domain();
    FaceLine w;
    // read_inputs leaves start and end with the same x or the same y, not
    // both: the faces lie across the direction they share.
    w.d = (start[0] == end[0]) ? 0 : 1;
    const int d = w.d;
    const int t = 1 - d;
    const double lo_d = static_cast<double>(geom.ProbLo(d));
    const double dx_d = static_cast<double>(geom.CellSize(d));
    const double lo_t = static_cast<double>(geom.ProbLo(t));
    const double dx_t = static_cast<double>(geom.CellSize(t));
    // The grid line nearest to the two points.
    const double at_line = (static_cast<double>(start[d]) - lo_d) / dx_d;
    const long line = std::lround(at_line);
    // A point midway between two lines would take one or the other by
    // round-off, and not the same one in single and in double precision.
    if (std::abs(std::abs(at_line - static_cast<double>(line)) - 0.5) < place_tolerance) {
        amrex::Abort(key + "start and " + key + "end put " + kind + " " + name
                     + " midway between two grid lines in " + dir_name[d] + " ("
                     + dir_name[d] + " = " + digits(static_cast<double>(start[d]))
                     + " m is a cell centre; the cells are " + digits(dx_d)
                     + " m): give the " + dir_name[d] + " of a cell edge");
    }
    const int n_d = domain.length(d);
    if (line < 1 || line > n_d - 1) {
        amrex::Abort(key + "start and " + key + "end put " + kind + " " + name
                     + " on the edge of the domain in " + dir_name[d] + " (the grid line"
                     " nearest to " + dir_name[d] + " = "
                     + digits(static_cast<double>(start[d])) + " m is line "
                     + std::to_string(line) + " of 0 to " + std::to_string(n_d)
                     + "): a " + kind + " lies between two cells of the domain, on lines 1 to "
                     + std::to_string(n_d - 1));
    }
    // The cells whose centre lies between the two points.
    const double a = static_cast<double>(std::min(start[t], end[t]));
    const double b = static_cast<double>(std::max(start[t], end[t]));
    // A centre at one of the two points is between them.
    const long first = static_cast<long>(std::ceil((a - lo_t) / dx_t - 0.5 - place_tolerance));
    const long last = static_cast<long>(std::floor((b - lo_t) / dx_t - 0.5 + place_tolerance));
    if (last < first) {
        amrex::Abort(key + "start and " + key + "end hold no cell face: no cell centre lies"
                     " between " + dir_name[t] + " = " + digits(a) + " m and " + digits(b)
                     + " m (the cells are " + digits(dx_t) + " m in " + dir_name[t] + ")");
    }
    // read_inputs keeps the points inside the domain.
    AMREX_ALWAYS_ASSERT(first >= 0 && last <= domain.length(t) - 1);
    amrex::IntVect lo(0, 0, 0);
    amrex::IntVect hi(0, 0, 0);
    lo[d] = domain.smallEnd(d) + static_cast<int>(line);
    hi[d] = lo[d];
    lo[t] = domain.smallEnd(t) + static_cast<int>(first);
    hi[t] = domain.smallEnd(t) + static_cast<int>(last);
    w.faces = amrex::Box(lo, hi, amrex::IntVect::TheDimensionVector(d));
    w.high = amrex::Box(lo, hi);
    w.low = amrex::shift(w.high, d, -1);
    const double at = lo_d + static_cast<double>(line) * dx_d;
    where = std::to_string(last - first + 1) + " face(s) at " + dir_name[d] + " = " + digits(at)
            + " m, " + dir_name[t] + " from "
            + digits(lo_t + static_cast<double>(first) * dx_t) + " to "
            + digits(lo_t + static_cast<double>(last + 1) * dx_t) + " m";
    return w;
}

void
check_same_kind (const std::string& kind, const std::string& key, const std::string& family,
                 const std::string& name, const FaceLine& w, const std::string& other_name,
                 const FaceLine& other)
{
    const int d = w.d;
    if (other.d == d && other.faces.intersects(w.faces)) {
        amrex::Abort(key + "start and " + key + "end: " + kind + " " + name
                     + " shares a cell face with " + kind + " " + other_name + " (" + family
                     + other_name + ".start and .end)");
    }
    // A cell between two lines across the same direction has no face that
    // takes its discharge in that direction.
    if (other.d == d && (other.low.intersects(w.high) || other.high.intersects(w.low))) {
        amrex::Abort(key + "start and " + key + "end: " + kind + " " + name + " and " + kind + " "
                     + other_name + " (" + family + other_name + ".start and .end)"
                     " lie on neighbouring grid lines in " + dir_name[d]
                     + ", with one cell between them: a cell may have a " + kind
                     + " on one of its two sides in " + dir_name[d] + " only");
    }
}

amrex::Real
bed_beside (const std::string& kind, const std::string& key, const std::string& name,
            const FaceLine& w, const amrex::MultiFab& bed, const amrex::MultiFab* buildings)
{
    const amrex::Real lowest = std::numeric_limits<amrex::Real>::lowest();
    amrex::Real top[2] = {amrex::max(local_max(bed, w.low), local_max(bed, w.high)), lowest};
    if (buildings != nullptr) {
        top[1] = amrex::max(local_max(*buildings, w.low), local_max(*buildings, w.high));
    }
    amrex::ParallelDescriptor::ReduceRealMax(top, 2);
    if (top[1] > amrex::Real(0.0)) {
        amrex::Abort(key + "start and " + key + "end put " + kind + " " + name
                     + " beside a building cell (flume.buildings.file)");
    }
    return top[0];
}

void
add_face_count (amrex::iMultiFab& count, const FaceLine& line)
{
    add_one(count, line.low);
    add_one(count, line.high);
}

double
face_line_flux_sum (const amrex::MultiFab& flux_d, const FaceLine& line)
{
    amrex::ReduceOps<amrex::ReduceOpSum> op;
    amrex::ReduceData<double> data(op);
    for (amrex::MFIter mfi(flux_d); mfi.isValid(); ++mfi) {
        const amrex::Box b = amrex::enclosedCells(mfi.validbox()) & line.high;
        if (!b.ok()) { continue; }
        const auto& f = flux_d.const_array(mfi);
        op.eval(b, data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> amrex::GpuTuple<double>
            {
                return {static_cast<double>(f(i, j, k, State::h))};
            });
    }
    return amrex::get<0>(data.value(op));
}

void
write_face_line (const FaceLine& line, const std::string& key, CheckpointWriter& chk)
{
    chk.put_ints(key + "/faces", line_ints(line));
}

void
check_face_line (const std::string& kind, const std::string& family, const std::string& name,
                 const FaceLine& line, const std::string& key, const CheckpointReader& chk)
{
    const std::vector<std::int64_t> was = chk.get_ints(key + "/faces", 4);
    const std::vector<std::int64_t> is = line_ints(line);
    if (was != is) {
        const auto text = [&] (const std::vector<std::int64_t>& v) {
            const int vd = (v[0] == 0) ? 0 : 1;
            return std::string("grid line ") + std::to_string(v[1]) + " in " + dir_name[vd]
                   + ", cells " + std::to_string(v[2]) + " to " + std::to_string(v[3]) + " in "
                   + dir_name[1 - vd];
        };
        chk.fail(kind + " " + name + " is on " + text(is) + " and was on " + text(was)
                 + " when the checkpoint was written (" + family + name + ".start and .end)");
    }
}

} // namespace flume
