#include "FLUME_Channels.H"
#include "FLUME_Bridges.H"
#include "FLUME_FaceLine.H"
#include "FLUME_Reconstruct.H"
#include "FLUME_Riemann.H"
#include "FLUME_State.H"
#include "FLUME_WaterBalance.H"
#include "FLUME_Weirs.H"

#include <AMReX.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_IntVect.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>
#include <utility>

namespace flume {

namespace {

//! A double as text with every digit.
std::string
digits (double v)
{
    std::ostringstream s;
    s << std::setprecision(std::numeric_limits<double>::max_digits10) << v;
    return s.str();
}

//! b[m] = component `comp` of the cells c (n of them).
void
read_cells (const ChannelCell* c, int n, const amrex::Array4<const amrex::Real>& a, int comp,
            amrex::Real* b)
{
    amrex::ParallelFor(n, [=] AMREX_GPU_DEVICE (int m) noexcept
    {
        b[m] = a(c[m].i, c[m].j, 0, comp);
    });
}

//! b[m] = the depth the floodplain fluxes `fx`, `fy` take out of cell c[m] in
//! the step: as limit_outflow sums it.
void
read_outflow (const ChannelCell* c, int n, const amrex::Array4<const amrex::Real>& fx,
              const amrex::Array4<const amrex::Real>& fy, amrex::Real dtdx, amrex::Real dtdy,
              amrex::Real* b)
{
    amrex::ParallelFor(n, [=] AMREX_GPU_DEVICE (int m) noexcept
    {
        const int i = c[m].i;
        const int j = c[m].j;
        const amrex::Real zero = amrex::Real(0.0);
        b[m] = dtdx * (amrex::max(fx(i + 1, j, 0, State::h), zero)
                       + amrex::max(-fx(i, j, 0, State::h), zero))
               + dtdy * (amrex::max(fy(i, j + 1, 0, State::h), zero)
                         + amrex::max(-fy(i, j, 0, State::h), zero));
    });
}

//! In each cell c[m] with changed[m] set: the depth h_new[m], and the
//! discharges times ratio[m] (zero for a ratio of 0).
void
write_cells (const ChannelCell* c, int n, const amrex::Array4<amrex::Real>& a,
             const amrex::Real* h_new, const amrex::Real* ratio, const int* changed)
{
    amrex::ParallelFor(n, [=] AMREX_GPU_DEVICE (int m) noexcept
    {
        if (changed[m] == 0) { return; }
        const int i = c[m].i;
        const int j = c[m].j;
        a(i, j, 0, State::h) = h_new[m];
        if (ratio[m] == amrex::Real(0.0)) {
            a(i, j, 0, State::hu) = amrex::Real(0.0);
            a(i, j, 0, State::hv) = amrex::Real(0.0);
        } else if (ratio[m] != amrex::Real(1.0)) {
            a(i, j, 0, State::hu) *= ratio[m];
            a(i, j, 0, State::hv) *= ratio[m];
        }
    });
}

//! The two plot fields in the cells c.
void
write_plot (const ChannelCell* c, int n, const amrex::Array4<amrex::Real>& depth_out,
            const amrex::Array4<amrex::Real>& discharge_out, const amrex::Real* depth,
            const amrex::Real* discharge)
{
    amrex::ParallelFor(n, [=] AMREX_GPU_DEVICE (int m) noexcept
    {
        depth_out(c[m].i, c[m].j, 0) = depth[m];
        discharge_out(c[m].i, c[m].j, 0) = discharge[m];
    });
}

//! Scale the mass flux of the n floodplain faces f across direction `d`
//! (the faces of the other direction are left as they are). The momentum
//! fluxes stay those of a unit width.
void
scale_faces (const ChannelFace* f, int n, int d, const amrex::Array4<amrex::Real>& flux)
{
    amrex::ParallelFor(n, [=] AMREX_GPU_DEVICE (int m) noexcept
    {
        if (f[m].d != d) { return; }
        flux(f[m].i, f[m].j, 0, State::h) *= f[m].psi;
    });
}

//! The cell of the grid line coordinate x lies in along direction d, or -1
//! outside the domain, or -2 on a cell edge (within 1e-6 of a cell).
int
row_cell (double x, int d, const amrex::Geometry& geom)
{
    const double lo = static_cast<double>(geom.ProbLo(d));
    const double hi = static_cast<double>(geom.ProbHi(d));
    const int n = geom.Domain().length(d);
    const double f = (x - lo) / (hi - lo) * static_cast<double>(n);
    if (!(f > 0.0 && f < static_cast<double>(n))) { return -1; }
    if (std::abs(f - std::round(f)) < 1.0e-6) { return -2; }
    return static_cast<int>(std::floor(f));
}

//! The critical depth of the discharge q, m3/s, in a channel of width w, m.
amrex::Real
critical_depth (amrex::Real q, amrex::Real w, amrex::Real g)
{
    return std::cbrt(q * q / (g * w * w));
}

//! A divisor that is never 0: x, or the smallest normal number. The loops
//! below guard each division with a test, but a vectorised loop computes
//! both sides of the test in every lane, and 0 / 0 in a lane that the test
//! throws away still raises the invalid-operation flag, which
//! amrex.fpe_trap_invalid = 1 traps. The compiler may fold a guard written
//! as a select, so the divisor itself is kept above 0.
amrex::Real
nonzero (amrex::Real x)
{
    return amrex::max(x, std::numeric_limits<amrex::Real>::min());
}

} // namespace

Channels::Channels (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
                    const amrex::DistributionMapping& dm, const amrex::MultiFab& bed,
                    amrex::MultiFab& state, const amrex::MultiFab* buildings,
                    const Weirs* weirs, const Bridges* bridges)
    : m_gravity(in.gravity), m_dry_depth(in.dry_depth),
      m_order(in.order), m_wet_bed_slope(in.wet_bed_slope != 0)
{
    const double dx = static_cast<double>(geom.CellSize(0));
    const double dy = static_cast<double>(geom.CellSize(1));
    if (std::abs(dx - dy) > 1.0e-9 * std::max(dx, dy)) {
        amrex::Abort("flume.channels.names: a channel needs square cells; the cells are "
                     + digits(dx) + " m in x and " + digits(dy) + " m in y (flume.n_cell,"
                     " flume.prob_lo and flume.prob_hi)");
    }
    m_dx = geom.CellSize(0);
    const amrex::Box& domain = geom.Domain();
    // The cells of the channels so far, for the check that none is used twice.
    std::map<std::pair<int, int>, std::string> used;
    for (const ChannelSpec& spec : in.channels) {
        const std::string key = "flume.channels." + spec.name + ".file";
        const std::string where = key + " (" + spec.file + ")";
        std::vector<std::vector<double>> rows;
        read_columns(key, spec.file,
                     {{"x", "m", 1.0e12}, {"y", "m", 1.0e12}, {"width", "m", 1.0e6},
                      {"bed elevation", "m", 1.0e6}},
                     rows);
        const int n = static_cast<int>(rows[0].size());
        if (n < 2) {
            amrex::Abort(where + ": a channel needs at least 2 rows (cells); it has "
                         + std::to_string(n));
        }
        Reach r;
        r.name = spec.name;
        r.file = spec.file;
        r.offset = static_cast<int>(m_ci.size());
        r.n = n;
        r.manning = spec.manning;
        // A debris flow enters bulked, as at a discharge segment
        // (flume.debris.concentration).
        const double bulk = in.bulking_factor();
        if (bulk != 1.0 && (spec.inflow.has_value() || !spec.inflow_file.empty())) {
            amrex::Print() << "FLUME: channel " << spec.name << ": inflow bulked by " << bulk
                           << "\n";
        }
        if (spec.inflow.has_value()) {
            r.inflow = std::make_unique<TimeTable>(std::vector<double>{0.0},
                                                   std::vector<double>{*spec.inflow * bulk},
                                                   RainInterpolation::step);
        } else if (!spec.inflow_file.empty()) {
            std::vector<double> t;
            std::vector<double> q;
            read_time_table("flume.channels." + spec.name + ".inflow_file", spec.inflow_file,
                            "discharge", "m3/s", t, q);
            for (std::size_t k = 0; k < q.size(); ++k) {
                if (!(q[k] >= 0.0) || q[k] > 1e6) {
                    amrex::Abort("flume.channels." + spec.name + ".inflow_file (" + spec.inflow_file
                                 + "), line of time " + digits(t[k]) + " s: the discharge must be"
                                 " from 0 to 1e6 m3/s; it is " + digits(q[k]));
                }
            }
            for (double& v : q) { v *= bulk; }
            r.inflow = std::make_unique<TimeTable>(std::move(t), std::move(q), spec.interpolation);
        }
        r.inflow_depth = spec.inflow_depth;
        r.outlet = spec.outlet;
        r.outlet_level = spec.outlet_level;
        for (int k = 0; k < n; ++k) {
            const std::string row = where + ", row " + std::to_string(k + 1);
            int ij[2] = {0, 0};
            for (int d = 0; d < 2; ++d) {
                const double x = rows[d][static_cast<std::size_t>(k)];
                const int c = row_cell(x, d, geom);
                if (c == -1) {
                    amrex::Abort(row + ": the point (" + digits(rows[0][static_cast<std::size_t>(k)])
                                 + ", " + digits(rows[1][static_cast<std::size_t>(k)])
                                 + ") is outside the domain (flume.prob_lo and flume.prob_hi)");
                }
                if (c == -2) {
                    amrex::Abort(row + ": the point (" + digits(rows[0][static_cast<std::size_t>(k)])
                                 + ", " + digits(rows[1][static_cast<std::size_t>(k)])
                                 + ") is on a cell edge in " + (d == 0 ? "x" : "y")
                                 + ": give a point inside the cell, such as its centre");
                }
                ij[d] = c + domain.smallEnd(d);
            }
            const double w = rows[2][static_cast<std::size_t>(k)];
            if (!(w > 0.0 && w < dx)) {
                amrex::Abort(row + ": the width must be above 0 and below the cell size, "
                             + digits(dx) + " m; it is " + digits(w));
            }
            if (k > 0) {
                const int di = std::abs(ij[0] - m_ci.back());
                const int dj = std::abs(ij[1] - m_cj.back());
                if (di + dj != 1) {
                    amrex::Abort(row + ": the cell of a row must be beside the cell of the row"
                                 " before (sharing a face); cell (" + std::to_string(ij[0]) + ", "
                                 + std::to_string(ij[1]) + ") is not beside cell ("
                                 + std::to_string(m_ci.back()) + ", "
                                 + std::to_string(m_cj.back()) + ")");
                }
            }
            const auto cell = std::make_pair(ij[0], ij[1]);
            const auto hit = used.find(cell);
            if (hit != used.end()) {
                amrex::Abort(row + ": cell (" + std::to_string(ij[0]) + ", "
                             + std::to_string(ij[1]) + ") is already a cell of " + hit->second
                             + ": a cell holds one channel once (junctions are not supported)");
            }
            used[cell] = "channel " + spec.name + " (row " + std::to_string(k + 1) + ")";
            m_ci.push_back(ij[0]);
            m_cj.push_back(ij[1]);
            m_w.push_back(static_cast<amrex::Real>(w));
            m_zc.push_back(static_cast<amrex::Real>(rows[3][static_cast<std::size_t>(k)]));
        }
        r.f_mass.assign(static_cast<std::size_t>(n + 1), amrex::Real(0.0));
        r.f_mom = r.f_mass;
        r.p_lo = r.f_mass;
        r.p_hi = r.f_mass;
        r.src.assign(static_cast<std::size_t>(n), amrex::Real(0.0));
        m_reaches.push_back(std::move(r));
    }
    const int ncell = static_cast<int>(m_ci.size());

    // The boxes of this rank and their cells.
    const int me = amrex::ParallelDescriptor::MyProc();
    std::vector<int> box_of(static_cast<std::size_t>(ncell), -1);
    for (int p = 0; p < ncell; ++p) {
        const amrex::IntVect iv(m_ci[static_cast<std::size_t>(p)], m_cj[static_cast<std::size_t>(p)], 0);
        const auto isects = ba.intersections(amrex::Box(iv, iv));
        AMREX_ALWAYS_ASSERT(isects.size() == 1);
        box_of[static_cast<std::size_t>(p)] = isects[0].first;
        if (dm[isects[0].first] == me) {
            m_boxes[isects[0].first].host.push_back(ChannelCell{p, iv[0], iv[1]});
        }
    }
    // The faces between two cells of a channel and the scale of the mass
    // flux of the floodplain there: the floodplain crosses dx - w_f, w_f the
    // mean width of the two cells that the channel crosses the face with
    // (start_stage), so the two together cross dx.
    std::map<int, std::vector<ChannelFace>> faces;
    const auto weir_face = [&] (const FaceLine& line, int d, const amrex::IntVect& lo) {
        return line.d == d && line.low.contains(lo)
               && line.high.contains(lo + amrex::IntVect::TheDimensionVector(d));
    };
    for (const Reach& r : m_reaches) {
        for (int k = 1; k < r.n; ++k) {
            const auto a = static_cast<std::size_t>(r.offset + k - 1);
            const auto b = static_cast<std::size_t>(r.offset + k);
            const int d = (m_ci[a] != m_ci[b]) ? 0 : 1;
            const bool b_high = (d == 0) ? (m_ci[b] > m_ci[a]) : (m_cj[b] > m_cj[a]);
            const std::size_t lo_cell = b_high ? a : b;
            const std::size_t hi_cell = b_high ? b : a;
            const amrex::IntVect lo(m_ci[lo_cell], m_cj[lo_cell], 0);
            const amrex::IntVect hi(m_ci[hi_cell], m_cj[hi_cell], 0);
            const amrex::Real psi = amrex::Real(1.0) - amrex::Real(0.5) * (m_w[a] + m_w[b]) / m_dx;
            if (weirs != nullptr) {
                for (int w = 0; w < weirs->size(); ++w) {
                    if (weir_face(weirs->line(w), d, lo)) {
                        amrex::Abort("flume.channels." + r.name + ".file: rows "
                                     + std::to_string(k) + " and " + std::to_string(k + 1)
                                     + " share a face of weir " + weirs->name(w)
                                     + ": a weir does not cross a channel");
                    }
                }
            }
            if (bridges != nullptr) {
                for (int w = 0; w < bridges->size(); ++w) {
                    if (weir_face(bridges->line(w), d, lo)) {
                        amrex::Abort("flume.channels." + r.name + ".file: rows "
                                     + std::to_string(k) + " and " + std::to_string(k + 1)
                                     + " share a face of bridge " + bridges->name(w)
                                     + ": a bridge does not cross a channel");
                    }
                }
            }
            // The face is face `hi` of flux[d]; it belongs to the faces of
            // the box of each of its two cells.
            const ChannelFace f{d, hi[0], hi[1], psi};
            const int box_a = box_of[a];
            const int box_b = box_of[b];
            if (dm[box_a] == me) { faces[box_a].push_back(f); }
            if (box_b != box_a && dm[box_b] == me) { faces[box_b].push_back(f); }
        }
    }
    for (auto& [box, bc] : m_boxes) {
        bc.cells.resize(bc.host.size());
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, bc.host.begin(), bc.host.end(), bc.cells.begin());
        const auto it = faces.find(box);
        if (it != faces.end()) {
            bc.faces.resize(it->second.size());
            amrex::Gpu::copy(amrex::Gpu::hostToDevice, it->second.begin(), it->second.end(),
                             bc.faces.begin());
        }
    }

    // The bed of each cell (its bank) and the building height.
    std::vector<amrex::Real> z;
    gather(bed, 0, z);
    std::vector<amrex::Real> building(static_cast<std::size_t>(ncell), amrex::Real(0.0));
    if (buildings != nullptr) { gather(*buildings, 0, building); }
    m_bank.resize(static_cast<std::size_t>(ncell));
    for (const Reach& r : m_reaches) {
        for (int k = 0; k < r.n; ++k) {
            const auto p = static_cast<std::size_t>(r.offset + k);
            const std::string row = "flume.channels." + r.name + ".file (" + r.file + "), row "
                                    + std::to_string(k + 1);
            if (building[p] > amrex::Real(0.0)) {
                amrex::Abort(row + ": cell (" + std::to_string(m_ci[p]) + ", "
                             + std::to_string(m_cj[p]) + ") is a building cell"
                             " (flume.buildings.file)");
            }
            if (!(m_zc[p] < z[p])) {
                amrex::Abort(row + ": the bed elevation of the channel must be below the bed of"
                             " its cell, " + digits(static_cast<double>(z[p])) + " m (the bank);"
                             " it is " + digits(static_cast<double>(m_zc[p])));
            }
            m_bank[p] = z[p] - m_zc[p];
        }
    }

    // The initial water: the level surface, or dry; then one level with the
    // floodplain.
    m_D.assign(static_cast<std::size_t>(ncell), amrex::Real(0.0));
    m_Q.assign(static_cast<std::size_t>(ncell), amrex::Real(0.0));
    if (in.init_surface_elevation.has_value()) {
        const amrex::Real eta = *in.init_surface_elevation;
        for (int p = 0; p < ncell; ++p) {
            const auto q = static_cast<std::size_t>(p);
            m_D[q] = amrex::min(amrex::max(eta - m_zc[q], amrex::Real(0.0)), m_bank[q]);
        }
    }
    exchange(state);
    for (Reach& r : m_reaches) { r.storage0 = 0.0; }
    for (int r = 0; r < size(); ++r) { m_reaches[static_cast<std::size_t>(r)].storage0 = storage(r); }
    m_plot_depth.define(ba, dm, 1, 0);
    m_plot_discharge.define(ba, dm, 1, 0);

    for (const Reach& r : m_reaches) {
        const auto first = static_cast<std::size_t>(r.offset);
        const auto last = static_cast<std::size_t>(r.offset + r.n - 1);
        const auto wmin = *std::min_element(m_w.begin() + r.offset, m_w.begin() + r.offset + r.n);
        const auto wmax = *std::max_element(m_w.begin() + r.offset, m_w.begin() + r.offset + r.n);
        std::ostringstream s;
        s << "FLUME: channel " << r.name << ": " << r.n << " cells from (" << m_ci[first] << ", "
          << m_cj[first] << ") to (" << m_ci[last] << ", " << m_cj[last] << "), width " << wmin
          << " to " << wmax << " m, Manning " << r.manning << ", "
          << (r.inflow ? "inflow at the upstream end" : "closed upstream end") << ", outlet "
          << (r.outlet == ChannelOutlet::free ? "free"
              : r.outlet == ChannelOutlet::wall ? "wall" : "level " + digits(static_cast<double>(r.outlet_level)) + " m")
          << "\n";
        amrex::Print() << s.str();
    }
}

void
Channels::gather (const amrex::MultiFab& mf, int comp, std::vector<amrex::Real>& out) const
{
    out.assign(m_ci.size(), amrex::Real(0.0));
    for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const auto it = m_boxes.find(mfi.index());
        if (it == m_boxes.end()) { continue; }
        const BoxCells& bc = it->second;
        const int n = static_cast<int>(bc.host.size());
        amrex::Gpu::DeviceVector<amrex::Real> buf(static_cast<std::size_t>(n));
        read_cells(bc.cells.data(), n, mf.const_array(mfi), comp, buf.data());
        std::vector<amrex::Real> host(static_cast<std::size_t>(n));
        amrex::Gpu::copy(amrex::Gpu::deviceToHost, buf.begin(), buf.end(), host.begin());
        for (int m = 0; m < n; ++m) {
            out[static_cast<std::size_t>(bc.host[static_cast<std::size_t>(m)].p)] =
                host[static_cast<std::size_t>(m)];
        }
    }
    // One rank gives each cell; the others give 0, so the sum is exact.
    if (!out.empty()) {
        amrex::ParallelAllReduce::Sum(out.data(), static_cast<int>(out.size()),
                                      amrex::ParallelDescriptor::Communicator());
    }
}

void
Channels::scatter (amrex::MultiFab& state, const std::vector<amrex::Real>& h_new,
                   const std::vector<amrex::Real>& ratio, const std::vector<int>& changed) const
{
    for (amrex::MFIter mfi(state); mfi.isValid(); ++mfi) {
        const auto it = m_boxes.find(mfi.index());
        if (it == m_boxes.end()) { continue; }
        const BoxCells& bc = it->second;
        const auto n = bc.host.size();
        std::vector<amrex::Real> hv(n);
        std::vector<amrex::Real> rv(n);
        std::vector<int> cv(n);
        bool any = false;
        for (std::size_t m = 0; m < n; ++m) {
            const auto p = static_cast<std::size_t>(bc.host[m].p);
            hv[m] = h_new[p];
            rv[m] = ratio[p];
            cv[m] = changed[p];
            any = any || (changed[p] != 0);
        }
        if (!any) { continue; }
        amrex::Gpu::DeviceVector<amrex::Real> hd(n);
        amrex::Gpu::DeviceVector<amrex::Real> rd(n);
        amrex::Gpu::DeviceVector<int> cd(n);
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, hv.begin(), hv.end(), hd.begin());
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, rv.begin(), rv.end(), rd.begin());
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, cv.begin(), cv.end(), cd.begin());
        write_cells(bc.cells.data(), static_cast<int>(n), state.array(mfi), hd.data(), rd.data(),
                    cd.data());
        // The device vectors go out of scope here.
        amrex::Gpu::streamSynchronize();
    }
}

void
Channels::exchange (amrex::MultiFab& state)
{
    gather(state, State::h, m_h);
    const amrex::Real area = m_dx * m_dx;
    const std::size_t ncell = m_ci.size();
    std::vector<amrex::Real> h_new(m_h);
    std::vector<amrex::Real> ratio(ncell, amrex::Real(1.0));
    std::vector<int> changed(ncell, 0);
    for (std::size_t p = 0; p < ncell; ++p) {
        const amrex::Real h = m_h[p];
        if (!(h > amrex::Real(0.0)) || !(m_D[p] < m_bank[p])) { continue; }
        // Water above the bank of a channel that is not full: it fills the
        // channel, and what is left stays above the bank.
        const amrex::Real wdx = m_w[p] * m_dx;
        const amrex::Real room = wdx * (m_bank[p] - m_D[p]);
        const amrex::Real above = area * h;
        if (above <= room) {
            m_D[p] = amrex::min(m_D[p] + above / wdx, m_bank[p]);
            h_new[p] = amrex::Real(0.0);
        } else {
            m_D[p] = m_bank[p];
            h_new[p] = (above - room) / area;
        }
        ratio[p] = h_new[p] / nonzero(h);
        changed[p] = 1;
        m_h[p] = h_new[p];
    }
    scatter(state, h_new, ratio, changed);
}

void
Channels::compute_fluxes ()
{
    const amrex::Real zero = amrex::Real(0.0);
    const amrex::Real half = amrex::Real(0.5);
    const amrex::Real half_g = half * m_gravity;
    const amrex::Real g = m_gravity;
    const amrex::Real dry = m_dry_depth;
    for (Reach& r : m_reaches) {
        // The flow depth H of each cell.
        std::vector<amrex::Real> H(static_cast<std::size_t>(r.n));
        for (int k = 0; k < r.n; ++k) {
            const auto p = static_cast<std::size_t>(r.offset + k);
            H[static_cast<std::size_t>(k)] = m_D[p] + m_h[p];
        }
        // The sides of each cell. At second order a wet cell gets the
        // reconstruction of the floodplain cells (reconstruct,
        // FLUME_Reconstruct.H) along the reach, with van Albada differences
        // of the surface elevation, of the bed (while the cell and its two
        // neighbours are wet, the depth taking the rest of the surface) and
        // of the discharge Q; where the depth must take its own difference
        // it is minmod, so that |dH| <= H and both sides keep a depth >= 0.
        // On a constant slope the beds of the two sides of a face then meet
        // and the face depths are those of the cells, and a steady flow,
        // one Q along the reach, presents Q on every side. The discharge is
        // reconstructed rather than the velocity: the velocity per unit
        // width of a channel of varying width would leave the steady Q of a
        // cell off by about dw / (2 w). Each end cell has a neighbour
        // beyond the end: the bed continues the slope of the last two cells
        // (level along a reach of one cell); at an inflow it holds the depth
        // of the end cell and the inflow, at a level outlet the surface that
        // meets the outlet level halfway, at the edge, and the discharge of
        // the end cell, at a free outlet the depth and discharge of the end
        // cell, and at a wall the bed, depth and reversed discharge of the
        // end cell. At first order every cell presents its own depth and
        // discharge on both sides.
        const std::size_t nn = static_cast<std::size_t>(r.n);
        const auto first = static_cast<std::size_t>(r.offset);
        const auto last = static_cast<std::size_t>(r.offset + r.n - 1);
        const amrex::Real slope_in = (r.n > 1) ? m_zc[first + 1] - m_zc[first] : zero;
        const amrex::Real slope_out = (r.n > 1) ? m_zc[last] - m_zc[last - 1] : zero;
        std::vector<amrex::Real> H_lo(H), H_hi(H), z_lo(nn, zero), z_hi(nn, zero);
        std::vector<amrex::Real> Q_lo(nn), Q_hi(nn);
        for (int k = 0; k < r.n; ++k) {
            const auto kk = static_cast<std::size_t>(k);
            const auto p = static_cast<std::size_t>(r.offset + k);
            Q_lo[kk] = (H[kk] > dry) ? m_Q[p] : zero;
            Q_hi[kk] = Q_lo[kk];
            r.src[kk] = zero;
            if (m_order != 2 || !(H[kk] > dry)) { continue; }
            amrex::Real Hm = zero, dz_m = zero, Qm = zero;
            if (k > 0) {
                Hm = H[kk - 1];
                dz_m = m_zc[p] - m_zc[p - 1];
                Qm = m_Q[p - 1];
            } else if (r.inflow) {
                Hm = H[kk];
                dz_m = slope_in;
                Qm = r.q_in;
            } else {
                Hm = H[kk];
                Qm = -m_Q[p];
            }
            amrex::Real Hp = zero, dz_p = zero, Qp = zero;
            if (k < r.n - 1) {
                Hp = H[kk + 1];
                dz_p = m_zc[p + 1] - m_zc[p];
                Qp = m_Q[p + 1];
            } else if (r.outlet == ChannelOutlet::level) {
                dz_p = slope_out;
                // The surface beyond the end, 2 e_out - e: the depth
                // H + 2 (e_out - z_c - H) - slope_out.
                Hp = H[kk] + amrex::Real(2.0) * ((r.outlet_level - m_zc[p]) - H[kk]) - slope_out;
                Qp = m_Q[p];
            } else if (r.outlet == ChannelOutlet::free) {
                Hp = H[kk];
                dz_p = slope_out;
                Qp = m_Q[p];
            } else {
                Hp = H[kk];
                Qp = -m_Q[p];
            }
            if (!(Hm > dry)) { Qm = zero; }
            if (!(Hp > dry)) { Hp = amrex::max(Hp, zero); Qp = zero; }
            const amrex::Real dH_m = H[kk] - Hm;
            const amrex::Real dH_p = Hp - H[kk];
            const amrex::Real d_eta = van_albada(dH_m + dz_m, dH_p + dz_p);
            const amrex::Real dz_bed = van_albada(dz_m, dz_p);
            const bool wet = m_wet_bed_slope && Hm > dry && Hp > dry;
            const amrex::Real dH = (wet && std::abs(d_eta - dz_bed) <= H[kk]) ? d_eta - dz_bed
                                                                         : minmod(dH_m, dH_p);
            const amrex::Real dz = d_eta - dH;
            const amrex::Real dQ = van_albada(m_Q[p] - Qm, Qp - m_Q[p]);
            H_lo[kk] = H[kk] - half * dH;
            H_hi[kk] = H[kk] + half * dH;
            z_lo[kk] = -half * dz;
            z_hi[kk] = half * dz;
            Q_lo[kk] = m_Q[p] - half * dQ;
            Q_hi[kk] = m_Q[p] + half * dQ;
            // The slope of the bed inside the cell, with the steps of the
            // bed at its two faces (p_lo and p_hi): - g w H d_eta
            // (Docs/sphinx_doc/theory/Discretization.rst).
            r.src[kk] = -g * m_w[p] * H[kk] * d_eta;
        }
        // The faces between two cells, of the mean width w_f of the two
        // cells (the smaller width made the error in the width first order).
        // Each side presents its discharge through that width, the velocity
        // Q / (w_f H), so that the face carries the discharge of the side it
        // takes it from whatever w_f is, and a steady flow keeps one
        // discharge along a channel of varying width.
        for (int k = 1; k < r.n; ++k) {
            const auto a = static_cast<std::size_t>(r.offset + k - 1);
            const auto b = static_cast<std::size_t>(r.offset + k);
            const auto ka = static_cast<std::size_t>(k - 1);
            const auto kb = static_cast<std::size_t>(k);
            const amrex::Real wf = half * (m_w[a] + m_w[b]);
            const amrex::Real ua = (H_hi[ka] > dry) ? Q_hi[ka] / nonzero(wf * H_hi[ka]) : zero;
            const amrex::Real ub = (H_lo[kb] > dry) ? Q_lo[kb] / nonzero(wf * H_lo[kb]) : zero;
            // The step of the bed across the face, from differences only.
            const amrex::Real dz = (m_zc[b] - m_zc[a]) + (z_lo[kb] - z_hi[ka]);
            const FaceDepths fd = face_depths(H_hi[ka], zero, H_lo[kb], dz, dry);
            const FaceFlux F = hllc_flux(fd.lo, ua, zero, fd.hi, ub, zero, g);
            r.f_mass[kb] = wf * F.mass;
            r.f_mom[kb] = wf * F.normal;
            r.p_lo[kb] = half_g * wf * (fd.lo * fd.lo);
            r.p_hi[kb] = half_g * wf * (fd.hi * fd.hi);
        }
        // The upstream end: the inflow, or a wall. The end cell presents its
        // low side.
        {
            const amrex::Real w = m_w[first];
            const amrex::Real h_own = (H_lo[0] > dry) ? H_lo[0] : zero;
            const amrex::Real u_own = (h_own > zero) ? Q_lo[0] / nonzero(w * h_own) : zero;
            r.p_hi[0] = half_g * w * (h_own * h_own);
            if (r.inflow) {
                const amrex::Real q = r.q_in;
                amrex::Real hb = h_own;
                if (r.inflow_depth.has_value()) {
                    hb = *r.inflow_depth;
                } else if (q > zero) {
                    hb = amrex::max(h_own, critical_depth(q, w, g));
                }
                r.f_mass[0] = q;
                r.f_mom[0] = ((hb > zero) ? q * q / nonzero(w * hb) : zero) + half_g * w * (hb * hb);
            } else {
                const FaceFlux F = hllc_flux(h_own, -u_own, zero, h_own, u_own, zero, g);
                r.f_mass[0] = zero;
                r.f_mom[0] = w * F.normal;
            }
        }
        // The downstream end. The end cell presents its high side.
        {
            const auto kl = static_cast<std::size_t>(r.n - 1);
            const auto kn = static_cast<std::size_t>(r.n);
            const amrex::Real w = m_w[last];
            const amrex::Real h_own = (H_hi[kl] > dry) ? H_hi[kl] : zero;
            const amrex::Real u_own = (h_own > zero) ? Q_hi[kl] / nonzero(w * h_own) : zero;
            if (r.outlet == ChannelOutlet::level) {
                // The outlet level stands over the bed at the edge, which
                // at second order continues the slope of the last two cells
                // by half a cell.
                const amrex::Real z_edge = (m_order == 2) ? half * slope_out : zero;
                const amrex::Real hg = amrex::max((r.outlet_level - m_zc[last]) - z_edge, zero);
                const FaceDepths fd = face_depths(h_own, zero, hg, z_edge - z_hi[kl], dry);
                const FaceFlux F = hllc_flux(fd.lo, u_own, zero, fd.hi, u_own, zero, g);
                r.f_mass[kn] = w * F.mass;
                r.f_mom[kn] = w * F.normal;
                r.p_lo[kn] = half_g * w * (fd.lo * fd.lo);
            } else if (r.outlet == ChannelOutlet::free) {
                // At first order the bed beyond the end continues the slope
                // of the last two cells, as between two cells, so that the
                // end cell has the whole slope of its bed; at second order
                // the slope inside the cell (src) holds it and the edge
                // meets the side the end cell presents.
                const amrex::Real dz_out = (m_order == 2) ? zero : slope_out;
                const FaceDepths fd = face_depths(h_own, zero, h_own, dz_out, dry);
                const FaceFlux F = hllc_flux(fd.lo, u_own, zero, fd.hi, u_own, zero, g);
                r.f_mass[kn] = w * F.mass;
                r.f_mom[kn] = w * F.normal;
                r.p_lo[kn] = half_g * w * (fd.lo * fd.lo);
            } else {
                const FaceFlux F = hllc_flux(h_own, u_own, zero, h_own, -u_own, zero, g);
                r.f_mass[kn] = zero;
                r.f_mom[kn] = w * F.normal;
                r.p_lo[kn] = half_g * w * (h_own * h_own);
            }
        }
    }
}

void
Channels::start_stage (amrex::MultiFab& state, double t0, double t1)
{
    exchange(state);
    for (Reach& r : m_reaches) {
        if (!r.inflow) { continue; }
        // The mean discharge of the step, as the discharge segments take it.
        const double q = (t1 > t0) ? (r.inflow->integral(t1) - r.inflow->integral(t0)) / (t1 - t0)
                                   : r.inflow->value(t0);
        r.q_in = static_cast<amrex::Real>(q);
    }
    compute_fluxes();
}

void
Channels::scale_fluxes (amrex::Array<amrex::MultiFab, 2>& flux) const
{
    for (amrex::MFIter mfi(flux[0]); mfi.isValid(); ++mfi) {
        const auto it = m_boxes.find(mfi.index());
        if (it == m_boxes.end() || it->second.faces.empty()) { continue; }
        const BoxCells& bc = it->second;
        const int n = static_cast<int>(bc.faces.size());
        for (int d = 0; d < 2; ++d) { scale_faces(bc.faces.data(), n, d, flux[d].array(mfi)); }
    }
    amrex::Gpu::streamSynchronize();
}

void
Channels::limit (const amrex::Array<amrex::MultiFab, 2>& flux, amrex::Real dt, double dt_weight)
{
    const std::size_t ncell = m_ci.size();
    // The depth the limited floodplain fluxes take out of each channel cell.
    std::vector<amrex::Real> out2d(ncell, amrex::Real(0.0));
    const amrex::Real dtdx = dt / m_dx;
    for (amrex::MFIter mfi(flux[0]); mfi.isValid(); ++mfi) {
        const auto it = m_boxes.find(mfi.index());
        if (it == m_boxes.end()) { continue; }
        const BoxCells& bc = it->second;
        const int n = static_cast<int>(bc.host.size());
        amrex::Gpu::DeviceVector<amrex::Real> buf(static_cast<std::size_t>(n));
        read_outflow(bc.cells.data(), n, flux[0].const_array(mfi), flux[1].const_array(mfi), dtdx,
                     dtdx, buf.data());
        std::vector<amrex::Real> host(static_cast<std::size_t>(n));
        amrex::Gpu::copy(amrex::Gpu::deviceToHost, buf.begin(), buf.end(), host.begin());
        for (int m = 0; m < n; ++m) {
            out2d[static_cast<std::size_t>(bc.host[static_cast<std::size_t>(m)].p)] =
                host[static_cast<std::size_t>(m)];
        }
    }
    if (!out2d.empty()) {
        amrex::ParallelAllReduce::Sum(out2d.data(), static_cast<int>(out2d.size()),
                                      amrex::ParallelDescriptor::Communicator());
    }
    const amrex::Real zero = amrex::Real(0.0);
    const amrex::Real area = m_dx * m_dx;
    for (Reach& r : m_reaches) {
        // The factor of each cell: what it holds less what the floodplain
        // takes, over what the channel takes.
        std::vector<amrex::Real> factor(static_cast<std::size_t>(r.n), amrex::Real(1.0));
        for (int k = 0; k < r.n; ++k) {
            const auto p = static_cast<std::size_t>(r.offset + k);
            const auto kk = static_cast<std::size_t>(k);
            const amrex::Real held = m_w[p] * m_dx * m_D[p] + area * (m_h[p] - out2d[p]);
            const amrex::Real out = dt * (amrex::max(r.f_mass[kk + 1], zero)
                                          + ((k > 0) ? amrex::max(-r.f_mass[kk], zero) : zero));
            // The ratio is formed in every cell (see nonzero).
            const amrex::Real ratio = amrex::max(held, zero) / nonzero(out);
            if (out > held && out > zero) { factor[kk] = ratio; }
        }
        for (int k = 1; k <= r.n; ++k) {
            const auto kk = static_cast<std::size_t>(k);
            const amrex::Real m = r.f_mass[kk];
            amrex::Real s = amrex::Real(1.0);
            if (m > zero) {
                s = factor[kk - 1];
            } else if (m < zero && k < r.n) {
                s = factor[kk];
            }
            if (s != amrex::Real(1.0)) {
                r.f_mass[kk] *= s;
                r.f_mom[kk] *= s;
            }
        }
        compensated_add(r.inflow_vol, r.inflow_carry,
                        dt_weight * static_cast<double>(r.f_mass[0]));
        compensated_add(r.outflow_vol, r.outflow_carry,
                        dt_weight * static_cast<double>(r.f_mass[static_cast<std::size_t>(r.n)]));
    }
}

void
Channels::finish_stage (amrex::MultiFab& state, amrex::Real dt)
{
    // The floodplain depth after update_state.
    std::vector<amrex::Real> h_after;
    gather(state, State::h, h_after);
    const std::size_t ncell = m_ci.size();
    std::vector<amrex::Real> h_new(h_after);
    std::vector<amrex::Real> ratio(ncell, amrex::Real(1.0));
    std::vector<int> changed(ncell, 0);
    const amrex::Real zero = amrex::Real(0.0);
    const amrex::Real area = m_dx * m_dx;
    const amrex::Real dtdx = dt / m_dx;
    const amrex::Real g = m_gravity;
    const amrex::Real round_off = amrex::Real(64.0) * std::numeric_limits<amrex::Real>::epsilon();
    for (Reach& r : m_reaches) {
        const amrex::Real n2 = r.manning * r.manning;
        for (int k = 0; k < r.n; ++k) {
            const auto p = static_cast<std::size_t>(r.offset + k);
            const auto kk = static_cast<std::size_t>(k);
            const amrex::Real wdx = m_w[p] * m_dx;
            const amrex::Real full = wdx * m_bank[p];
            const amrex::Real before = wdx * m_D[p] + area * h_after[p];
            amrex::Real v = before - dt * (r.f_mass[kk + 1] - r.f_mass[kk]);
            // The rounding of a cell that the limit emptied. A volume further
            // below zero is a defect of the limit.
            if (v < zero) {
                const amrex::Real scale = wdx * m_D[p] + area * m_h[p] + dt * std::abs(r.f_mass[kk])
                                          + dt * std::abs(r.f_mass[kk + 1]);
                if (v < -round_off * scale) {
                    std::ostringstream msg;
                    msg << std::setprecision(17) << "FLUME: channel " << r.name << ", cell "
                        << (k + 1) << ": the volume fell to " << v
                        << " m3 in a stage; lower flume.cfl and report the deck";
                    amrex::Abort(msg.str());
                }
                v = zero;
            }
            amrex::Real h = zero;
            if (v <= full) {
                m_D[p] = v / wdx;
            } else {
                m_D[p] = m_bank[p];
                h = (v - full) / area;
            }
            if (h != h_after[p]) {
                h_new[p] = h;
                changed[p] = 1;
                ratio[p] = (h < h_after[p]) ? h / nonzero(h_after[p]) : amrex::Real(1.0);
            }
            m_h[p] = h;
            // The discharge: fluxes, the pressure of the cell on its two
            // faces and, at second order, the slope of the bed inside it,
            // then friction, implicit.
            amrex::Real q = m_Q[p] - dtdx * (r.f_mom[kk + 1] - r.f_mom[kk])
                            + dtdx * (r.p_lo[kk + 1] - r.p_hi[kk] + r.src[kk]);
            const amrex::Real H = m_D[p] + h;
            if (H > m_dry_depth) {
                const amrex::Real a = m_w[p] * H;
                const amrex::Real radius = a / (m_w[p] + amrex::Real(2.0) * H);
                const amrex::Real r43 = std::cbrt(radius * radius * radius * radius);
                // Manning's law at the new discharge, Q + dt c |Q| Q = q with
                // c = g n^2 / (A R^(4/3)), solved exactly as for the
                // floodplain (FLUME_Friction.H): a steady flow then balances
                // gravity and friction whatever the step.
                const amrex::Real one = amrex::Real(1.0);
                const amrex::Real stiff = amrex::Real(4.0) * dt * g * n2 * std::abs(q) / (a * r43);
                q *= amrex::Real(2.0) / (one + std::sqrt(one + stiff));
            } else {
                q = zero;
            }
            m_Q[p] = q;
        }
    }
    scatter(state, h_new, ratio, changed);
}

void
Channels::save_old ()
{
    m_D_old = m_D;
    m_Q_old = m_Q;
}

void
Channels::average (amrex::MultiFab& state)
{
    for (std::size_t p = 0; p < m_D.size(); ++p) {
        m_D[p] = amrex::Real(0.5) * (m_D_old[p] + m_D[p]);
        m_Q[p] = amrex::Real(0.5) * (m_Q_old[p] + m_Q[p]);
    }
    exchange(state);
    for (std::size_t p = 0; p < m_D.size(); ++p) {
        if (!(m_D[p] + m_h[p] > m_dry_depth)) { m_Q[p] = amrex::Real(0.0); }
    }
}

amrex::Real
Channels::max_rate (const amrex::MultiFab& state, double t0, double t1) const
{
    std::vector<amrex::Real> h;
    gather(state, State::h, h);
    amrex::Real rate = amrex::Real(0.0);
    const amrex::Real g = m_gravity;
    for (const Reach& r : m_reaches) {
        for (int k = 0; k < r.n; ++k) {
            const auto p = static_cast<std::size_t>(r.offset + k);
            const amrex::Real H = m_D[p] + h[p];
            if (!(H > m_dry_depth)) { continue; }
            // The fastest velocity the cell presents: through its narrowest
            // face. A cell narrower than a face, w_f = (w + w_n) / 2 > w,
            // takes the fluxes of that face over its own width: its waves
            // are faster by up to w_f / w, and the bound takes that ratio.
            amrex::Real w = m_w[p];
            amrex::Real wide = m_w[p];
            if (k > 0) {
                w = amrex::min(w, m_w[p - 1]);
                wide = amrex::max(wide, amrex::Real(0.5) * (m_w[p] + m_w[p - 1]));
            }
            if (k + 1 < r.n) {
                w = amrex::min(w, m_w[p + 1]);
                wide = amrex::max(wide, amrex::Real(0.5) * (m_w[p] + m_w[p + 1]));
            }
            const amrex::Real u = m_Q[p] / nonzero(w * H);
            rate = amrex::max(rate,
                              (std::abs(u) + std::sqrt(g * H)) * (wide / m_w[p]) / m_dx);
        }
        if (r.inflow) {
            const auto q = static_cast<amrex::Real>(r.inflow->max_value(t0, t1));
            if (q > amrex::Real(0.0)) {
                const amrex::Real w = m_w[static_cast<std::size_t>(r.offset)];
                const amrex::Real hb = r.inflow_depth.has_value() ? *r.inflow_depth
                                                                  : critical_depth(q, w, g);
                rate = amrex::max(rate, (q / (w * hb) + std::sqrt(g * hb)) / m_dx);
            }
        }
    }
    return rate;
}

double
Channels::storage (int r) const
{
    const Reach& x = m_reaches[static_cast<std::size_t>(r)];
    double v = 0.0;
    for (int k = 0; k < x.n; ++k) {
        const auto p = static_cast<std::size_t>(x.offset + k);
        v += static_cast<double>(m_w[p]) * static_cast<double>(m_dx) * static_cast<double>(m_D[p]);
    }
    return v;
}

double
Channels::inflow_volume (int r) const
{
    return m_reaches[static_cast<std::size_t>(r)].inflow_vol;
}

double
Channels::outflow_volume (int r) const
{
    return m_reaches[static_cast<std::size_t>(r)].outflow_vol;
}

double
Channels::storage_change (int r) const
{
    return storage(r) - m_reaches[static_cast<std::size_t>(r)].storage0;
}

int
Channels::cell_index (int i, int j) const
{
    for (std::size_t p = 0; p < m_ci.size(); ++p) {
        if (m_ci[p] == i && m_cj[p] == j) { return static_cast<int>(p); }
    }
    return -1;
}

amrex::Real
Channels::cell_depth (int p) const
{
    const auto q = static_cast<std::size_t>(p);
    return m_D[q] + m_h[q];
}

amrex::Real
Channels::cell_surface (int p) const
{
    return m_zc[static_cast<std::size_t>(p)] + cell_depth(p);
}

std::vector<PlotField>
Channels::plot_fields ()
{
    m_plot_depth.setVal(amrex::Real(0.0));
    m_plot_discharge.setVal(amrex::Real(0.0));
    for (amrex::MFIter mfi(m_plot_depth); mfi.isValid(); ++mfi) {
        const auto it = m_boxes.find(mfi.index());
        if (it == m_boxes.end()) { continue; }
        const BoxCells& bc = it->second;
        const auto n = bc.host.size();
        std::vector<amrex::Real> depth(n);
        std::vector<amrex::Real> discharge(n);
        for (std::size_t m = 0; m < n; ++m) {
            const auto p = static_cast<std::size_t>(bc.host[m].p);
            depth[m] = m_D[p] + m_h[p];
            discharge[m] = m_Q[p];
        }
        amrex::Gpu::DeviceVector<amrex::Real> dd(n);
        amrex::Gpu::DeviceVector<amrex::Real> qd(n);
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, depth.begin(), depth.end(), dd.begin());
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, discharge.begin(), discharge.end(), qd.begin());
        write_plot(bc.cells.data(), static_cast<int>(n), m_plot_depth.array(mfi),
                   m_plot_discharge.array(mfi), dd.data(), qd.data());
        amrex::Gpu::streamSynchronize();
    }
    return {{"channel_depth", &m_plot_depth}, {"channel_discharge", &m_plot_discharge}};
}

void
Channels::write_checkpoint (CheckpointWriter& chk) const
{
    for (const Reach& r : m_reaches) {
        const std::string key = "channel_" + r.name;
        std::vector<double> d;
        std::vector<double> q;
        for (int k = 0; k < r.n; ++k) {
            const auto p = static_cast<std::size_t>(r.offset + k);
            d.push_back(static_cast<double>(m_D[p]));
            q.push_back(static_cast<double>(m_Q[p]));
        }
        std::vector<std::int64_t> cells;
        for (int k = 0; k < r.n; ++k) {
            const auto p = static_cast<std::size_t>(r.offset + k);
            cells.push_back(m_ci[p]);
            cells.push_back(m_cj[p]);
        }
        std::vector<double> w;
        std::vector<double> zc;
        for (int k = 0; k < r.n; ++k) {
            const auto p = static_cast<std::size_t>(r.offset + k);
            w.push_back(static_cast<double>(m_w[p]));
            zc.push_back(static_cast<double>(m_zc[p]));
        }
        chk.put_ints(key + "/cells", cells);
        chk.put(key + "/width", w);
        chk.put(key + "/bed", zc);
        chk.put(key + "/depth", d);
        chk.put(key + "/discharge", q);
        chk.put(key + "/volumes",
                {r.inflow_vol, r.inflow_carry, r.outflow_vol, r.outflow_carry, r.storage0});
    }
}

void
Channels::read_checkpoint (const CheckpointReader& chk)
{
    for (Reach& r : m_reaches) {
        const std::string key = "channel_" + r.name;
        const auto n = static_cast<std::size_t>(r.n);
        // The checkpoint holds the cells of the channel; a channel on other
        // cells (another file) does not continue from it.
        if (!chk.has(key + "/cells")) {
            chk.fail("it holds no channel " + r.name + " (flume.channels.names)");
        }
        const std::vector<std::int64_t> cells = chk.get_ints(key + "/cells", 2 * n);
        for (int k = 0; k < r.n; ++k) {
            const auto p = static_cast<std::size_t>(r.offset + k);
            const auto kk = static_cast<std::size_t>(2 * k);
            if (cells[kk] != m_ci[p] || cells[kk + 1] != m_cj[p]) {
                chk.fail("channel " + r.name + ", row " + std::to_string(k + 1) + " is in cell ("
                         + std::to_string(m_ci[p]) + ", " + std::to_string(m_cj[p])
                         + ") and was in cell (" + std::to_string(cells[kk]) + ", "
                         + std::to_string(cells[kk + 1]) + ") when the checkpoint was written"
                           " (flume.channels." + r.name + ".file)");
            }
        }
        // The width and the bed of each row set the water a depth D holds: a
        // restart with others would change the water of the channel without
        // a column of the balance to take it.
        const std::vector<double> w = chk.get(key + "/width", n);
        const std::vector<double> zc = chk.get(key + "/bed", n);
        for (int k = 0; k < r.n; ++k) {
            const auto p = static_cast<std::size_t>(r.offset + k);
            const auto kk = static_cast<std::size_t>(k);
            const auto wp = static_cast<double>(m_w[p]);
            const auto zp = static_cast<double>(m_zc[p]);
            if (w[kk] != wp || zc[kk] != zp) {
                const bool width = w[kk] != wp;
                chk.fail("channel " + r.name + ", row " + std::to_string(k + 1) + " has the "
                         + (width ? "width " + digits(wp) + " m" : "bed " + digits(zp) + " m")
                         + " and had " + digits(width ? w[kk] : zc[kk])
                         + " m when the checkpoint was written (flume.channels." + r.name
                         + ".file): the water of the channel would change");
            }
        }
        const std::vector<double> d = chk.get(key + "/depth", n);
        const std::vector<double> q = chk.get(key + "/discharge", n);
        for (int k = 0; k < r.n; ++k) {
            const auto p = static_cast<std::size_t>(r.offset + k);
            const auto kk = static_cast<std::size_t>(k);
            const auto dv = static_cast<amrex::Real>(d[kk]);
            if (!(dv >= amrex::Real(0.0) && dv <= m_bank[p]) || !std::isfinite(q[kk])) {
                chk.fail("channel " + r.name + ", cell " + std::to_string(k + 1)
                         + ": its depth is not between 0 and the depth of the channel, or its"
                           " discharge is not finite: the checkpoint is of other channels");
            }
            m_D[p] = dv;
            m_Q[p] = static_cast<amrex::Real>(q[kk]);
        }
        const std::vector<double> v = chk.get(key + "/volumes", 5);
        r.inflow_vol = v[0];
        r.inflow_carry = v[1];
        r.outflow_vol = v[2];
        r.outflow_carry = v[3];
        r.storage0 = v[4];
    }
}

std::string
ChannelColumn::name () const
{
    const char* tail = (m_kind == ChannelColumnKind::inflow) ? "_inflow"
                       : (m_kind == ChannelColumnKind::outflow) ? "_outflow" : "_storage";
    return "channel_" + m_channels.name(m_r) + tail;
}

double
ChannelColumn::balance_volume () const
{
    // The volumes are the same on every rank; the caller sums the ranks.
    if (!amrex::ParallelDescriptor::IOProcessor()) { return 0.0; }
    switch (m_kind) {
    case ChannelColumnKind::inflow:
        return m_channels.inflow_volume(m_r);
    case ChannelColumnKind::outflow:
        return -m_channels.outflow_volume(m_r);
    case ChannelColumnKind::storage:
    default:
        return -m_channels.storage_change(m_r);
    }
}

double
ChannelColumn::balance_held_at_start () const
{
    return (m_kind == ChannelColumnKind::storage) ? m_channels.storage_at_start(m_r) : 0.0;
}

std::vector<PlotField>
ChannelColumn::plot_fields () const
{
    if (!holds_all()) { return {}; }
    return m_channels.plot_fields();
}

void
ChannelColumn::write_checkpoint (CheckpointWriter& chk) const
{
    if (holds_all()) { m_channels.write_checkpoint(chk); }
}

void
ChannelColumn::read_checkpoint (const CheckpointReader& chk)
{
    if (holds_all()) { m_channels.read_checkpoint(chk); }
}

} // namespace flume
