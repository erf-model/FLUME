#include "FLUME_RatingCurve.H"
#include "FLUME_DryBoxes.H"
#include "FLUME_State.H"
#include "FLUME_TimeTable.H"

#include <AMReX.H>
#include <AMReX_Array4.H>
#include <AMReX_Box.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_IntVect.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_Print.H>
#include <AMReX_Reduce.H>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <cstddef>
#include <utility>
#include <vector>

namespace flume {

namespace {

const char*
rating_side_name (int d, int high)
{
    const char* const n[2][2] = {{"xlo", "xhi"}, {"ylo", "yhi"}};
    return n[d][high];
}

//! The boundary cells lo to hi of the side (high = 1: the high side) across
//! direction d.
amrex::Box
segment_cells (const amrex::Box& domain, int d, int high, int lo, int hi)
{
    const int t = 1 - d;
    const int face = (high == 0) ? domain.smallEnd(d) : domain.bigEnd(d);
    amrex::Box cells = domain;
    cells.setSmall(d, face);
    cells.setBig(d, face);
    cells.setSmall(t, lo);
    cells.setBig(t, hi);
    return cells;
}

/**
 * The bed of the boundary cells lo to hi of the side, in order along it, on
 * every rank. Each rank writes the cells of its boxes on the device, copies
 * them to the host, and the ranks take the largest. Collective.
 */
std::vector<double>
segment_beds (const amrex::MultiFab& bed, const amrex::Box& domain, int d, int high, int lo,
              int hi)
{
    const int t = 1 - d;
    const int n = hi - lo + 1;
    const amrex::Box cells = segment_cells(domain, d, high, lo, hi);
    const amrex::Real lowest = std::numeric_limits<amrex::Real>::lowest();
    amrex::Gpu::DeviceVector<amrex::Real> dv(static_cast<std::size_t>(n), lowest);
    amrex::Real* const p = dv.data();
    for (amrex::MFIter mfi(bed); mfi.isValid(); ++mfi) {
        const amrex::Box b = mfi.validbox() & cells;
        if (!b.ok()) { continue; }
        const auto& z = bed.const_array(mfi);
        amrex::ParallelFor(b,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                p[amrex::IntVect(i, j, k)[t] - lo] = z(i, j, k);
            });
    }
    amrex::Gpu::streamSynchronize();
    std::vector<amrex::Real> hv(static_cast<std::size_t>(n));
    amrex::Gpu::copy(amrex::Gpu::deviceToHost, dv.begin(), dv.end(), hv.begin());
    amrex::ParallelDescriptor::ReduceRealMax(hv.data(), n);
    return {hv.begin(), hv.end()};
}

//! The number of boundary cells lo to hi of the side whose `manning` is not
//! above 0. Collective.
amrex::Long
count_no_friction (const amrex::MultiFab& manning, const amrex::Box& domain, int d, int high,
                   int lo, int hi)
{
    const amrex::Box cells = segment_cells(domain, d, high, lo, hi);
    amrex::ReduceOps<amrex::ReduceOpSum> op;
    amrex::ReduceData<amrex::Long> data(op);
    for (amrex::MFIter mfi(manning); mfi.isValid(); ++mfi) {
        const amrex::Box b = mfi.validbox() & cells;
        if (!b.ok()) { continue; }
        const auto& n = manning.const_array(mfi);
        op.eval(b, data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> amrex::GpuTuple<amrex::Long>
            {
                return {(n(i, j, k) > amrex::Real(0.0)) ? amrex::Long(0) : amrex::Long(1)};
            });
    }
    amrex::Long bad = amrex::get<0>(data.value(op));
    amrex::ParallelDescriptor::ReduceLongSum(bad);
    return bad;
}

/**
 * Fill the ghost layers of `state` outside the boundary cells lo to hi of
 * the side across direction d with the state of rating_ghost. Every layer
 * takes the same state, from the boundary cell beside it, which is in the
 * same fab: a valid cell, or a ghost cell that Boundary::fill_state has
 * filled. Where the law lets no water out, layer m takes instead the mirror
 * of the m-th cell inside, as Boundary::fill_state fills a wall: with the
 * mirror of the first cell in every layer the slopes of the two sides of
 * the face would differ at second order, and the face would pass water.
 * `manning` (with the ghost layers of the bed) is read with the law of
 * Manning only (law.n == 0); the law then takes sqrt(S) from `law.kappa`.
 */
void
fill_segment (amrex::MultiFab& state, const amrex::MultiFab& bed, const amrex::MultiFab* manning,
              const amrex::Box& domain, int d, int high, int lo, int hi, const RatingLaw& law,
              amrex::Real g, amrex::Real dry)
{
    const int t = 1 - d;
    const int n_grow = state.nGrowVect()[d];
    const int face = (high == 0) ? domain.smallEnd(d) : domain.bigEnd(d);
    // The sign of the normal that points out of the domain, along +d.
    const amrex::Real out = (high == 0) ? amrex::Real(-1.0) : amrex::Real(1.0);
    const int normal = State::hu + d;
    const int along = State::hu + t;
    const bool uniform = law.n == 0;
    for (amrex::MFIter mfi(state); mfi.isValid(); ++mfi) {
        const amrex::Box& valid = mfi.validbox();
        const auto& a = state.array(mfi);
        const auto& z = bed.const_array(mfi);
        const auto& nm = uniform ? manning->const_array(mfi) : bed.const_array(mfi);
        for (int layer = 1; layer <= n_grow; ++layer) {
            const int ghost = (high == 0) ? face - layer : face + layer;
            const bool held = (high == 0) ? ghost >= valid.smallEnd(d) - n_grow
                                          : ghost <= valid.bigEnd(d) + n_grow;
            if (!held) { continue; }
            amrex::Box strip = valid;
            strip.setSmall(d, ghost);
            strip.setBig(d, ghost);
            strip.setSmall(t, std::max(valid.smallEnd(t), lo));
            strip.setBig(t, std::min(valid.bigEnd(t), hi));
            if (!strip.ok()) { continue; }
            const amrex::IntVect to_face = amrex::IntVect::TheDimensionVector(d) * (face - ghost);
            // From a ghost cell to its mirror in the side.
            const amrex::IntVect to_mirror = amrex::IntVect::TheDimensionVector(d)
                * ((high == 0) ? 2 * layer - 1 : 1 - 2 * layer);
            amrex::ParallelFor(strip,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    const amrex::IntVect c = amrex::IntVect(i, j, k) + to_face;
                    amrex::Real h = a(c, State::h);
                    amrex::Real un = amrex::Real(0.0);
                    amrex::Real ut = amrex::Real(0.0);
                    if (h > dry) {
                        un = out * a(c, normal) / h;
                        ut = a(c, along) / h;
                    } else {
                        h = amrex::Real(0.0);
                    }
                    RatingLaw cell = law;
                    if (uniform) {
                        cell.kappa = law.kappa / nm(c);
                    } else {
                        cell.z = z(c);
                    }
                    const RatingGhost s = rating_ghost(cell, h, un, g, dry);
                    if (s.wall) {
                        const amrex::IntVect m = amrex::IntVect(i, j, k) + to_mirror;
                        const amrex::Real hm = a(m, State::h);
                        const amrex::Real qn = a(m, normal);
                        const amrex::Real qt = a(m, along);
                        a(i, j, k, State::h) = hm;
                        a(i, j, k, normal) = -qn;
                        a(i, j, k, along) = qt;
                    } else {
                        a(i, j, k, State::h) = s.h;
                        a(i, j, k, normal) = out * s.h * s.un;
                        // The water that leaves carries its momentum along
                        // the side.
                        a(i, j, k, along) = s.h * ut;
                    }
                });
        }
    }
    amrex::Gpu::streamSynchronize();
}

//! Over the boundary cells lo to hi of the side, on this rank: the largest
//! (|u_g| + c_g) * dni + c_g * dti of the states outside, and the highest
//! surface elevation a law holds at a face (the lowest Real where none does).
std::pair<amrex::Real, amrex::Real>
segment_rate (const amrex::MultiFab& state, const amrex::MultiFab& bed,
              const amrex::MultiFab* manning, const amrex::Box& domain, int d, int high, int lo,
              int hi, const RatingLaw& law, amrex::Real g, amrex::Real dry, amrex::Real dni,
              amrex::Real dti)
{
    const amrex::Real out = (high == 0) ? amrex::Real(-1.0) : amrex::Real(1.0);
    const int normal = State::hu + d;
    const bool uniform = law.n == 0;
    const amrex::Box cells = segment_cells(domain, d, high, lo, hi);
    amrex::ReduceOps<amrex::ReduceOpMax, amrex::ReduceOpMax> op;
    amrex::ReduceData<amrex::Real, amrex::Real> data(op);
    for (amrex::MFIter mfi(state); mfi.isValid(); ++mfi) {
        const amrex::Box b = mfi.validbox() & cells;
        if (!b.ok()) { continue; }
        const auto& s = state.const_array(mfi);
        const auto& z = bed.const_array(mfi);
        const auto& nm = uniform ? manning->const_array(mfi) : bed.const_array(mfi);
        op.eval(b, data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                -> amrex::GpuTuple<amrex::Real, amrex::Real>
            {
                amrex::Real h = s(i, j, k, State::h);
                amrex::Real un = amrex::Real(0.0);
                if (h > dry) {
                    un = out * s(i, j, k, normal) / h;
                } else {
                    h = amrex::Real(0.0);
                }
                RatingLaw cell = law;
                if (uniform) {
                    cell.kappa = law.kappa / nm(i, j, k);
                } else {
                    cell.z = z(i, j, k);
                }
                const RatingGhost gs = rating_ghost(cell, h, un, g, dry);
                const amrex::Real c = std::sqrt(g * gs.h);
                const amrex::Real level = (gs.held > amrex::Real(0.0))
                    ? z(i, j, k) + gs.held : std::numeric_limits<amrex::Real>::lowest();
                return {(std::abs(gs.un) + c) * dni + c * dti, level};
            });
    }
    const auto v = data.value(op);
    return {amrex::get<0>(v), amrex::get<1>(v)};
}

/**
 * Where the share of a face falls as the level rises. `node` are the nodes
 * of a rating curve (rising), `q` and `area` the discharge and the wet
 * section at them, both linear between nodes, and `z` the beds of the cells
 * of the segment (sorted). The face of a cell of bed z_j passes
 * (e - z_j) Q(e) / A(e) per unit width at the level e. With d = e - z_j its
 * derivative has the sign of
 *
 *   N = (Q + d Q') A - d Q A',
 *
 * which rises with e between two nodes, so its sign at the lower node of
 * each interval decides; it is below zero where cells higher on the section
 * take a growing share of a discharge that grows more slowly.
 * Returns the number of distinct beds with such a stretch, and sets `lo`
 * and `hi` to the lowest and highest node that bound one.
 */
int
count_falling_shares (const std::vector<double>& node, const std::vector<double>& q,
                      const std::vector<double>& area, const std::vector<double>& z, double& lo,
                      double& hi)
{
    int count = 0;
    lo = std::numeric_limits<double>::max();
    hi = std::numeric_limits<double>::lowest();
    for (std::size_t j = 0; j < z.size(); ++j) {
        if (j > 0 && z[j] == z[j - 1]) { continue; }
        bool falls = false;
        for (std::size_t k = 0; k + 1 < node.size(); ++k) {
            if (node[k] < z[j] || !(q[k + 1] > 0.0)) { continue; }
            const double de = node[k + 1] - node[k];
            const double dq = q[k + 1] - q[k];
            const double da = area[k + 1] - area[k];
            const double d0 = node[k] - z[j];
            // N at the lower node, with the slopes of this interval. N rises
            // along the interval (its terms in the distance are
            // 2 de dq A and de dq dA, none below zero), so it is lowest there.
            const double worst = (de * q[k] + d0 * dq) * area[k] - d0 * q[k] * da;
            const double scale = std::abs(de * q[k] * area[k]) + std::abs(d0 * dq * area[k])
                                 + std::abs(d0 * q[k] * da);
            if (worst < -1.0e-12 * scale) {
                falls = true;
                lo = std::min(lo, node[k]);
                hi = std::max(hi, node[k + 1]);
            }
        }
        if (falls) { ++count; }
    }
    return count;
}

/**
 * In the fluxes `flux` across direction d, on the boundary faces of the
 * cells lo to hi of the side: where the mass flux points into the domain,
 * set it and the flux of momentum along the side, which it carries, to
 * zero. The flux of momentum along the normal stays as the solver left it.
 */
void
close_segment (amrex::MultiFab& flux, const amrex::Box& domain, int d, int high, int lo, int hi)
{
    const int t = 1 - d;
    const int face = (high == 1) ? domain.bigEnd(d) + 1 : domain.smallEnd(d);
    amrex::IntVect a(0, 0, 0);
    amrex::IntVect b(0, 0, 0);
    a[d] = face;
    b[d] = face;
    a[t] = lo;
    b[t] = hi;
    const amrex::Box faces(a, b, amrex::IntVect::TheDimensionVector(d));
    const amrex::Real into = (high == 1) ? amrex::Real(-1.0) : amrex::Real(1.0);
    const int along = State::hu + t;
    for (amrex::MFIter mfi(flux); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.validbox() & faces;
        if (!bx.ok()) { continue; }
        const auto& f = flux.array(mfi);
        amrex::ParallelFor(bx,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                if (into * f(i, j, k, State::h) > amrex::Real(0.0)) {
                    f(i, j, k, State::h) = amrex::Real(0.0);
                    f(i, j, k, along) = amrex::Real(0.0);
                }
            });
    }
    amrex::Gpu::streamSynchronize();
}

} // namespace

RatingCurve::RatingCurve (const Inputs& in, const amrex::Geometry& geom, const amrex::MultiFab& bed,
                          const amrex::MultiFab* manning)
    : m_geom(geom), m_gravity(in.gravity), m_dry_depth(in.dry_depth)
{
    bool any_normal = false;
    for (const auto& s : in.bc_segments) {
        if (s.type != BoundaryType::normal_depth && s.type != BoundaryType::rating_curve) {
            continue;
        }
        Segment seg;
        seg.name = s.name;
        seg.d = s.direction;
        seg.high = s.high;
        seg.lo = s.cell_lo;
        seg.hi = s.cell_hi;
        const char* const side = rating_side_name(s.direction, s.high);
        if (s.type == BoundaryType::normal_depth) {
            // read_inputs has checked that the run has Manning friction.
            AMREX_ALWAYS_ASSERT(manning != nullptr);
            const amrex::Long bad = count_no_friction(*manning, geom.Domain(), seg.d, seg.high,
                                                      seg.lo, seg.hi);
            if (bad > 0) {
                amrex::Abort("flume.bc." + s.name + ".type = normal_depth: "
                             + std::to_string(bad) + " boundary cell(s) of the segment have a"
                             " Manning coefficient of 0 (flume.friction.manning_file): without"
                             " friction there is no normal depth");
            }
            seg.root_slope = static_cast<amrex::Real>(std::sqrt(s.slope));
            any_normal = true;
            amrex::Print() << "FLUME: normal depth " << s.name << ": slope " << s.slope << " on "
                           << side << "\n";
        } else {
            seg.curve = true;
            seg.file = s.file;
            const std::string key = "flume.bc." + s.name + ".file";
            std::vector<double> level;
            std::vector<double> q;
            read_table(key, s.file, "surface elevation", "m", "discharge", "m3/s", level, q);
            const std::string w = key + " (" + s.file + ")";
            std::ostringstream msg;
            msg << std::setprecision(17) << w << ": ";
            if (level.size() < 2) {
                msg << "a rating curve needs at least two lines; the file holds " << level.size();
                amrex::Abort(msg.str());
            }
            // read_table already asks for rising elevations; the slope of the
            // last two lines (above the curve) divides by their difference.
            for (std::size_t k = 1; k < level.size(); ++k) {
                if (!(level[k] > level[k - 1])) {
                    msg << "the surface elevations must rise strictly; line " << k + 1
                        << " holds " << level[k] << " after " << level[k - 1];
                    amrex::Abort(msg.str());
                }
            }
            if (!(level.front() >= -stage_level_max && level.back() <= stage_level_max)) {
                msg << "the surface elevations must be from -1e5 to 1e5 m; they run from "
                    << level.front() << " to " << level.back();
                amrex::Abort(msg.str());
            }
            if (q.front() != 0.0) {
                msg << "the discharge of the first line must be 0 (its elevation is the level"
                       " at and below which no water leaves); it is " << q.front();
                amrex::Abort(msg.str());
            }
            for (std::size_t k = 1; k < q.size(); ++k) {
                if (!(q[k] >= q[k - 1])) {
                    msg << "the discharge must not fall as the elevation rises; entry " << k + 1
                        << " holds " << q[k] << " m3/s after " << q[k - 1];
                    amrex::Abort(msg.str());
                }
            }
            if (!(q.back() > 0.0)) {
                msg << "the discharge is 0 on every line: no water would leave (a wall)";
                amrex::Abort(msg.str());
            }
            // The wet section of the segment under one level e: the sum of
            // width * max(e - bed, 0) over its cells, linear between the
            // beds. With the beds in rising order and k of them below e it
            // is width * (k e - the sum of those k beds).
            std::vector<double> z = segment_beds(bed, geom.Domain(), seg.d, seg.high, seg.lo,
                                                 seg.hi);
            std::sort(z.begin(), z.end());
            const auto width = static_cast<double>(geom.CellSize(1 - seg.d));
            std::vector<double> node = level;
            node.insert(node.end(), z.begin(), z.end());
            std::sort(node.begin(), node.end());
            node.erase(std::unique(node.begin(), node.end()), node.end());
            const double dq_top = (q.back() - q[q.size() - 2])
                                  / (level.back() - level[level.size() - 2]);
            std::vector<amrex::Real> eta_h;
            std::vector<amrex::Real> q_h;
            std::vector<amrex::Real> area_h;
            std::vector<double> q_node;
            std::vector<double> area_node;
            std::size_t below = 0;
            double sum_below = 0.0;
            for (const double e : node) {
                while (below < z.size() && z[below] < e) { sum_below += z[below++]; }
                double qe = 0.0;
                if (e >= level.back()) {
                    qe = q.back() + dq_top * (e - level.back());
                } else if (e > level.front()) {
                    const auto k = static_cast<std::size_t>(
                        std::upper_bound(level.begin(), level.end(), e) - level.begin()) - 1;
                    qe = q[k] + (e - level[k]) / (level[k + 1] - level[k]) * (q[k + 1] - q[k]);
                }
                q_node.push_back(qe);
                area_node.push_back(width * (static_cast<double>(below) * e - sum_below));
                eta_h.push_back(static_cast<amrex::Real>(e));
                q_h.push_back(static_cast<amrex::Real>(qe));
                area_h.push_back(static_cast<amrex::Real>(area_node.back()));
            }
            // Two nodes that are one number in the precision of the run
            // would divide by zero between them: the later one is dropped.
            std::size_t kept = 1;
            for (std::size_t k = 1; k < eta_h.size(); ++k) {
                if (eta_h[k] > eta_h[kept - 1]) {
                    eta_h[kept] = eta_h[k];
                    q_h[kept] = q_h[k];
                    area_h[kept] = area_h[k];
                    ++kept;
                }
            }
            eta_h.resize(kept);
            q_h.resize(kept);
            area_h.resize(kept);
            seg.top = static_cast<amrex::Real>(level.back());
            seg.dq_top = static_cast<amrex::Real>(dq_top);
            seg.da_top = static_cast<amrex::Real>(width * static_cast<double>(z.size()));
            seg.eta.resize(kept);
            seg.q.resize(kept);
            seg.area.resize(kept);
            amrex::Gpu::copy(amrex::Gpu::hostToDevice, eta_h.begin(), eta_h.end(),
                             seg.eta.begin());
            amrex::Gpu::copy(amrex::Gpu::hostToDevice, q_h.begin(), q_h.end(), seg.q.begin());
            amrex::Gpu::copy(amrex::Gpu::hostToDevice, area_h.begin(), area_h.end(),
                             seg.area.begin());
            amrex::Print() << "FLUME: rating curve " << s.name << ": " << level.size()
                           << " entries from " << s.file << ", elevations " << level.front()
                           << " to " << level.back() << " m, discharge up to " << q.back()
                           << " m3/s, on " << side << " (bed of its cells " << z.front() << " to "
                           << z.back() << " m)\n";
            double fall_lo = 0.0;
            double fall_hi = 0.0;
            const int n_fall = count_falling_shares(node, q_node, area_node, z, fall_lo, fall_hi);
            if (n_fall > 0) {
                amrex::Print() << "FLUME: rating curve " << s.name << ": note: between "
                               << fall_lo << " and " << fall_hi << " m the discharge of the faces"
                               " of " << n_fall << " bed level(s) falls as the level rises: cells"
                               " higher on the section take a growing share of a discharge that"
                               " grows more slowly. The state at such a face is not unique, and"
                               " its outflow can alternate from step to step about the curve"
                               " (Docs/sphinx_doc/theory/Boundaries.rst, Limitations)\n";
            }
        }
        m_segments.push_back(std::move(seg));
    }
    if (any_normal) {
        // The boundary cell beside a ghost cell may itself be a ghost cell
        // of the box (FLUME_Boundary.cpp): the coefficient is kept with the
        // ghost layers of the bed.
        m_manning.define(bed.boxArray(), bed.DistributionMap(), 1, bed.nGrowVect());
        m_manning.setVal(amrex::Real(1.0));
        amrex::MultiFab::Copy(m_manning, *manning, 0, 0, 1, 0);
        m_manning.FillBoundary(geom.periodicity());
    }
}

RatingLaw
RatingCurve::law (const Segment& s) const
{
    RatingLaw l;
    if (s.curve) {
        l.n = static_cast<int>(s.eta.size());
        l.eta = s.eta.data();
        l.q = s.q.data();
        l.area = s.area.data();
        l.dq_top = s.dq_top;
        l.da_top = s.da_top;
        l.inv_width = m_geom.InvCellSize(1 - s.d);
    } else {
        l.kappa = s.root_slope;
    }
    return l;
}

void
RatingCurve::fill (amrex::MultiFab& state, const amrex::MultiFab& bed) const
{
    AMREX_ALWAYS_ASSERT(bed.nGrowVect().allGE(state.nGrowVect()));
    for (const auto& s : m_segments) {
        fill_segment(state, bed, s.curve ? nullptr : &m_manning, m_geom.Domain(), s.d, s.high,
                     s.lo, s.hi, law(s), m_gravity, m_dry_depth);
    }
}

void
RatingCurve::close_inflow (amrex::Array<amrex::MultiFab, 2>& flux) const
{
    for (const auto& s : m_segments) {
        close_segment(flux[s.d], m_geom.Domain(), s.d, s.high, s.lo, s.hi);
    }
}

std::vector<amrex::Box>
RatingCurve::face_cells () const
{
    std::vector<amrex::Box> cells;
    const amrex::Box& domain = m_geom.Domain();
    for (const auto& s : m_segments) {
        // The faces of close_segment.
        const int t = 1 - s.d;
        const int face = (s.high == 1) ? domain.bigEnd(s.d) + 1 : domain.smallEnd(s.d);
        amrex::IntVect a(0, 0, 0);
        amrex::IntVect b(0, 0, 0);
        a[s.d] = face;
        b[s.d] = face;
        a[t] = s.lo;
        b[t] = s.hi;
        cells.push_back(cells_beside_faces(
            amrex::Box(a, b, amrex::IntVect::TheDimensionVector(s.d)), s.d, domain));
    }
    return cells;
}

amrex::Real
RatingCurve::max_rate (const amrex::MultiFab& state, const amrex::MultiFab& bed) const
{
    if (m_segments.empty()) { return amrex::Real(0.0); }
    // The rate, then the level of each segment: one reduction for all.
    std::vector<amrex::Real> v(m_segments.size() + 1, amrex::Real(0.0));
    for (std::size_t n = 0; n < m_segments.size(); ++n) {
        const auto& s = m_segments[n];
        const auto r = segment_rate(state, bed, s.curve ? nullptr : &m_manning, m_geom.Domain(),
                                    s.d, s.high, s.lo, s.hi, law(s), m_gravity, m_dry_depth,
                                    m_geom.InvCellSize(s.d), m_geom.InvCellSize(1 - s.d));
        v[0] = std::max(v[0], r.first);
        v[n + 1] = r.second;
    }
    amrex::ParallelAllReduce::Max(v.data(), static_cast<int>(v.size()),
                                  amrex::ParallelDescriptor::Communicator());
    for (std::size_t n = 0; n < m_segments.size(); ++n) {
        const auto& s = m_segments[n];
        if (s.curve && v[n + 1] > s.top) {
            std::ostringstream msg;
            msg << "flume.bc." << s.name << ".file (" << s.file << "): the water at the"
                " segment has risen to "
                << std::setprecision(std::numeric_limits<amrex::Real>::max_digits10) << v[n + 1]
                << " m, above the last elevation of the curve, " << std::setprecision(6)
                << s.top << " m: add lines to the curve for higher levels";
            amrex::Abort(msg.str());
        }
    }
    return v[0];
}

} // namespace flume
