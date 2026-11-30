#include "FLUME_Weirs.H"
#include "FLUME_DryBoxes.H"
#include "FLUME_Reconstruct.H"
#include "FLUME_Riemann.H"
#include "FLUME_State.H"
#include "FLUME_WaterBalance.H"

#include <AMReX.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_IntVect.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>
#include <AMReX_Reduce.H>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <sstream>

namespace flume {

namespace {

/**
 * The depths the scheme presents to the face between cell `L` and cell
 * `R = L + e`: the calls of compute_fluxes (order 1) and of
 * compute_fluxes_second_order (order 2), which the bed-slope terms repeat.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE FaceDepths
scheme_face_depths (const amrex::Array4<const amrex::Real>& a,
                    const amrex::Array4<const amrex::Real>& z, const amrex::IntVect& L,
                    const amrex::IntVect& R, const amrex::IntVect& e, int i_norm, int i_tang,
                    amrex::Real dry_depth, int order) noexcept
{
    if (order == 2) {
        const CellSides lo = reconstruct(a, z, L, e, i_norm, i_tang, dry_depth);
        const CellSides hi = reconstruct(a, z, R, e, i_norm, i_tang, dry_depth);
        const amrex::Real dz = (z(R) - z(L)) + (hi.z_lo - lo.z_hi);
        return face_depths(lo.h_hi, amrex::Real(0.0), hi.h_lo, dz, dry_depth);
    }
    return face_depths(a(L, State::h), z(L), a(R, State::h), z(R), dry_depth);
}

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

//! The fluxes of the faces `faces` (across direction `d`) of one weir.
//! `count` holds the number of weir faces of each cell and `cap` the cell
//! size across the weir over the step of the stage.
void
set_weir_fluxes (amrex::MultiFab& flux_d, const amrex::MultiFab& state,
                 const amrex::MultiFab& bed, const amrex::iMultiFab& count,
                 const amrex::Box& faces, int d, amrex::Real crest, amrex::Real coefficient,
                 amrex::Real cap, amrex::Real gravity, amrex::Real dry_depth, int order)
{
    const int i_norm = State::hu + d;
    const int i_tang = State::hu + 1 - d;
    const amrex::IntVect e = amrex::IntVect::TheDimensionVector(d);
    // A face on the edge of a box is in the two boxes: both are set.
    for (amrex::MFIter mfi(flux_d); mfi.isValid(); ++mfi) {
        const amrex::Box b = mfi.validbox() & faces;
        if (!b.ok()) { continue; }
        const auto& f = flux_d.array(mfi);
        const auto& a = state.const_array(mfi);
        const auto& z = bed.const_array(mfi);
        const auto& cnt = count.const_array(mfi);
        amrex::ParallelFor(b,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                const amrex::Real zero = amrex::Real(0.0);
                const amrex::Real half = amrex::Real(0.5);
                const amrex::Real quarter = amrex::Real(0.25);
                const amrex::IntVect R(i, j, k);
                const amrex::IntVect L = R - e;
                const amrex::Real hL = a(L, State::h);
                const amrex::Real hR = a(R, State::h);
                // The surface of each side over the crest, from the
                // height of the crest over the bed of the cell.
                const amrex::Real headL = hL - (crest - z(L));
                const amrex::Real headR = hR - (crest - z(R));
                const bool from_low = headL > headR;
                const amrex::Real head = from_low ? headL : headR;
                const amrex::Real tail = from_low ? headR : headL;
                const amrex::IntVect U = from_low ? L : R;
                const amrex::Real h_up = a(U, State::h);
                amrex::Real q = zero;
                amrex::Real un = zero;
                amrex::Real ut = zero;
                if (h_up > dry_depth) {
                    q = weir_discharge(head, tail, coefficient, gravity);
                    // No more than a quarter of the level difference,
                    // shared with the other weir faces of the two cells:
                    // what the faces of the scheme move at the largest
                    // step, so a weir face asks no shorter step.
                    const int n = amrex::max(cnt(L), cnt(R));
                    q = amrex::min(q, quarter * (head - tail) * cap / amrex::Real(n));
                    un = a(U, i_norm) / h_up;
                    ut = a(U, i_tang) / h_up;
                }
                const amrex::Real mass = from_low ? q : -q;
                // The pressure of the high side; the low side takes its
                // own in fix_weir_bed_source.
                const FaceDepths hs =
                    scheme_face_depths(a, z, L, R, e, i_norm, i_tang, dry_depth, order);
                f(i, j, k, State::h) = mass;
                f(i, j, k, i_norm) = mass * un + half * gravity * hs.hi * hs.hi;
                f(i, j, k, i_tang) = mass * ut;
            });
    }
}

//! The bed-slope term of the cells `low`, on the low side of the faces of
//! one weir across direction `d`.
void
fix_weir_bed_source (amrex::MultiFab& source, const amrex::MultiFab& state,
                     const amrex::MultiFab& bed, const amrex::Box& low, int d,
                     amrex::Real gravity, amrex::Real dry_depth, int order)
{
    const amrex::Real half_g = amrex::Real(0.5) * gravity;
    const int i_norm = State::hu + d;
    const int i_tang = State::hu + 1 - d;
    const amrex::IntVect e = amrex::IntVect::TheDimensionVector(d);
    for (amrex::MFIter mfi(source); mfi.isValid(); ++mfi) {
        const amrex::Box b = mfi.validbox() & low;
        if (!b.ok()) { continue; }
        const auto& src = source.array(mfi);
        const auto& a = state.const_array(mfi);
        const auto& z = bed.const_array(mfi);
        amrex::ParallelFor(b,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                const amrex::IntVect L(i, j, k);
                const FaceDepths hs =
                    scheme_face_depths(a, z, L, L + e, e, i_norm, i_tang, dry_depth, order);
                // The flux of the face holds the pressure of hs.hi; the
                // bed-slope term of this cell counts on that of hs.lo.
                src(i, j, k, d) += half_g * ((hs.hi - hs.lo) * (hs.hi + hs.lo));
            });
    }
}

//! The sum of the mass flux of the faces on the low side of the cells
//! `high`, on this rank. A face belongs to the box of the cell on its high
//! side, so a face on the edge of two boxes counts once.
double
weir_flux_sum (const amrex::MultiFab& flux_d, const amrex::Box& high)
{
    amrex::ReduceOps<amrex::ReduceOpSum> op;
    amrex::ReduceData<double> data(op);
    for (amrex::MFIter mfi(flux_d); mfi.isValid(); ++mfi) {
        const amrex::Box b = amrex::enclosedCells(mfi.validbox()) & high;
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

//! A cell centre within this part of a cell of a point is at the point: far
//! above the round-off of a coordinate in single precision, far below what
//! an input means.
constexpr double place_tolerance = 1.0e-6;

std::string
digits (double v)
{
    std::ostringstream s;
    // No more digits than a value read in the precision of the run holds.
    s << std::setprecision(std::min(10, std::numeric_limits<amrex::Real>::digits10)) << v;
    return s.str();
}

} // namespace

Weirs::Weirs (const Inputs& in, const amrex::Geometry& geom, const amrex::MultiFab& bed,
              const amrex::MultiFab* buildings)
    : m_geom(geom)
{
    const amrex::Box& domain = geom.Domain();
    const char* const dir_name[2] = {"x", "y"};
    for (const auto& spec : in.weirs) {
        const std::string key = "flume.weirs." + spec.name + ".";
        Weir w;
        w.name = spec.name;
        w.crest = spec.crest;
        w.coefficient = spec.coefficient;
        // read_inputs leaves start and end with the same x or the same y,
        // not both: the faces lie across the direction they share.
        w.d = (spec.start[0] == spec.end[0]) ? 0 : 1;
        const int d = w.d;
        const int t = 1 - d;
        const double lo_d = static_cast<double>(geom.ProbLo(d));
        const double dx_d = static_cast<double>(geom.CellSize(d));
        const double lo_t = static_cast<double>(geom.ProbLo(t));
        const double dx_t = static_cast<double>(geom.CellSize(t));
        // The grid line nearest to the two points.
        const double at_line = (static_cast<double>(spec.start[d]) - lo_d) / dx_d;
        const long line = std::lround(at_line);
        // A point midway between two lines would take one or the other by
        // round-off, and not the same one in single and in double precision.
        if (std::abs(std::abs(at_line - static_cast<double>(line)) - 0.5) < place_tolerance) {
            amrex::Abort(key + "start and " + key + "end put weir " + spec.name
                         + " midway between two grid lines in " + dir_name[d] + " ("
                         + dir_name[d] + " = " + digits(static_cast<double>(spec.start[d]))
                         + " m is a cell centre; the cells are " + digits(dx_d)
                         + " m): give the " + dir_name[d] + " of a cell edge");
        }
        const int n_d = domain.length(d);
        if (line < 1 || line > n_d - 1) {
            amrex::Abort(key + "start and " + key + "end put weir " + spec.name
                         + " on the edge of the domain in " + dir_name[d] + " (the grid line"
                         " nearest to " + dir_name[d] + " = "
                         + digits(static_cast<double>(spec.start[d])) + " m is line "
                         + std::to_string(line) + " of 0 to " + std::to_string(n_d)
                         + "): a weir lies between two cells of the domain, on lines 1 to "
                         + std::to_string(n_d - 1));
        }
        // The cells whose centre lies between the two points.
        const double a = static_cast<double>(std::min(spec.start[t], spec.end[t]));
        const double b = static_cast<double>(std::max(spec.start[t], spec.end[t]));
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
        for (const auto& other : m_weirs) {
            if (other.d == d && other.faces.intersects(w.faces)) {
                amrex::Abort(key + "start and " + key + "end: weir " + spec.name
                             + " shares a cell face with weir " + other.name
                             + " (flume.weirs." + other.name + ".start and .end)");
            }
            // A cell between two weirs across the same direction has no
            // face that takes its discharge in that direction.
            if (other.d == d && (other.low.intersects(w.high) || other.high.intersects(w.low))) {
                amrex::Abort(key + "start and " + key + "end: weir " + spec.name + " and weir "
                             + other.name + " (flume.weirs." + other.name + ".start and .end)"
                             " lie on neighbouring grid lines in " + dir_name[d]
                             + ", with one cell between them: a cell may have a weir on one"
                             " of its two sides in " + dir_name[d] + " only");
            }
        }
        // The bed (with the buildings) and the building height beside the weir.
        const amrex::Real lowest = std::numeric_limits<amrex::Real>::lowest();
        amrex::Real top[2] = {amrex::max(local_max(bed, w.low), local_max(bed, w.high)), lowest};
        if (buildings != nullptr) {
            top[1] = amrex::max(local_max(*buildings, w.low), local_max(*buildings, w.high));
        }
        amrex::ParallelDescriptor::ReduceRealMax(top, 2);
        if (top[1] > amrex::Real(0.0)) {
            amrex::Abort(key + "start and " + key + "end put weir " + spec.name
                         + " beside a building cell (flume.buildings.file)");
        }
        if (!(w.crest >= top[0])) {
            amrex::Abort(key + "crest must be at or above the bed of the cells on the two"
                         " sides of the weir, which is up to "
                         + digits(static_cast<double>(top[0])) + " m; it is "
                         + digits(static_cast<double>(w.crest)));
        }
        const double at = lo_d + static_cast<double>(line) * dx_d;
        amrex::Print() << "FLUME: weir " << w.name << ": " << (last - first + 1)
                       << " face(s) at " << dir_name[d] << " = " << digits(at) << " m, "
                       << dir_name[t] << " from " << digits(lo_t + static_cast<double>(first) * dx_t)
                       << " to " << digits(lo_t + static_cast<double>(last + 1) * dx_t)
                       << " m, crest " << digits(static_cast<double>(w.crest))
                       << " m, discharge coefficient "
                       << digits(static_cast<double>(w.coefficient)) << "\n";
        m_weirs.push_back(w);
    }
    // The number of weir faces of each cell, for the limit of a stage.
    m_count.define(bed.boxArray(), bed.DistributionMap(), 1, 1);
    m_count.setVal(0);
    for (const auto& w : m_weirs) {
        add_one(m_count, w.low);
        add_one(m_count, w.high);
    }
    amrex::Gpu::streamSynchronize();
}

std::vector<amrex::Box>
Weirs::face_cells () const
{
    std::vector<amrex::Box> cells;
    for (const auto& w : m_weirs) {
        cells.push_back(cells_beside_faces(w.faces, w.d, m_geom.Domain()));
    }
    return cells;
}

void
Weirs::set_fluxes (amrex::Array<amrex::MultiFab, 2>& flux, const amrex::MultiFab& state,
                   const amrex::MultiFab& bed, amrex::Real gravity, amrex::Real dry_depth,
                   amrex::Real dt, int order) const
{
    for (const auto& w : m_weirs) {
        // The depth a flux of 1 m2/s takes from a cell in the stage, inverted.
        const amrex::Real cap = (dt > amrex::Real(0.0)) ? m_geom.CellSize(w.d) / dt
                                                        : std::numeric_limits<amrex::Real>::max();
        set_weir_fluxes(flux[w.d], state, bed, m_count, w.faces, w.d, w.crest, w.coefficient,
                        cap, gravity, dry_depth, order);
    }
    amrex::Gpu::streamSynchronize();
}

void
Weirs::fix_bed_source (amrex::MultiFab& source, const amrex::MultiFab& state,
                       const amrex::MultiFab& bed, amrex::Real gravity, amrex::Real dry_depth,
                       int order) const
{
    for (const auto& w : m_weirs) {
        fix_weir_bed_source(source, state, bed, w.low, w.d, gravity, dry_depth, order);
    }
    amrex::Gpu::streamSynchronize();
}

void
Weirs::add_volume (const amrex::Array<amrex::MultiFab, 2>& flux, double dt_weight)
{
    for (auto& w : m_weirs) {
        const double sum = weir_flux_sum(flux[w.d], w.high);
        compensated_add(w.volume, w.carry,
                        sum * static_cast<double>(m_geom.CellSize(1 - w.d)) * dt_weight);
    }
}

double
Weirs::volume (int w) const
{
    return m_weirs[static_cast<std::size_t>(w)].volume;
}

void
Weirs::write_checkpoint (int w, CheckpointWriter& chk) const
{
    const Weir& x = m_weirs[static_cast<std::size_t>(w)];
    const std::string key = "weir_" + x.name + "_lo";
    const int t = 1 - x.d;
    chk.put_ints(key + "/faces", {std::int64_t{x.d}, std::int64_t{x.faces.smallEnd(x.d)},
                                  std::int64_t{x.faces.smallEnd(t)},
                                  std::int64_t{x.faces.bigEnd(t)}});
    chk.put_per_rank(key + "/volume", {x.volume, x.carry});
}

void
Weirs::read_checkpoint (int w, const CheckpointReader& chk)
{
    Weir& x = m_weirs[static_cast<std::size_t>(w)];
    const std::string key = "weir_" + x.name + "_lo";
    const int t = 1 - x.d;
    const std::vector<std::int64_t> was = chk.get_ints(key + "/faces", 4);
    const std::vector<std::int64_t> is = {std::int64_t{x.d}, std::int64_t{x.faces.smallEnd(x.d)},
                                          std::int64_t{x.faces.smallEnd(t)},
                                          std::int64_t{x.faces.bigEnd(t)}};
    if (was != is) {
        const char* const dir_name[2] = {"x", "y"};
        const auto line = [&] (const std::vector<std::int64_t>& v) {
            const int vd = (v[0] == 0) ? 0 : 1;
            return std::string("grid line ") + std::to_string(v[1]) + " in " + dir_name[vd]
                   + ", cells " + std::to_string(v[2]) + " to " + std::to_string(v[3]) + " in "
                   + dir_name[1 - vd];
        };
        chk.fail("weir " + x.name + " is on " + line(is) + " and was on " + line(was)
                 + " when the checkpoint was written (flume.weirs." + x.name
                 + ".start and .end)");
    }
    const std::vector<double> v = chk.get_per_rank(key + "/volume", 2);
    x.volume = v[0];
    x.carry = v[1];
}

} // namespace flume
