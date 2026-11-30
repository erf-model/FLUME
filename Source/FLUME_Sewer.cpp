#include "FLUME_Sewer.H"
#include "FLUME_CellExchange.H"
#include "FLUME_Gauges.H"
#include "FLUME_State.H"
#include "FLUME_WaterBalance.H"

#include <AMReX.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>

// The SWMM toolkit, in this file only: swmm5.h defines the macros WINDOWS
// and DLLEXPORT, removed after it.
#include <swmm5.h>
#undef WINDOWS
#undef DLLEXPORT

// SWMM's own times, in ms (globals.h of SWMM 5.2.4, the pinned submodule):
// the end of the last routing step and the duration of the run. The toolkit
// gives the elapsed time in days only, rounded, and 0 at the end of the run.
// And whether the .inp allows ponding at nodes (ALLOW_PONDING).
extern "C" {
extern double NewRoutingTime;
extern double TotalDuration;
extern int AllowPonding;
}

namespace flume {

namespace {

//! SWMM's factor from cfs to m3/s (Qcf of CMS in SWMM's units table), and its
//! FLOW_TOL, cfs: an external inflow below it is zeroed (routing.c).
constexpr double swmm_cms_per_cfs = 0.02832;
constexpr double swmm_flow_tol = 0.00001;

void
bcast_string (std::string& s, int io)
{
    long long len = static_cast<long long>(s.size());
    amrex::ParallelDescriptor::Bcast(&len, 1, io);
    s.resize(static_cast<std::size_t>(len));
    if (len > 0) { amrex::ParallelDescriptor::Bcast(s.data(), static_cast<std::size_t>(len), io); }
}

//! Abort on every rank with the message the I/O rank holds, if any.
void
abort_if (std::string msg)
{
    bcast_string(msg, amrex::ParallelDescriptor::IOProcessorNumber());
    if (!msg.empty()) { amrex::Abort(msg); }
}

std::string
all_digits (double v)
{
    std::ostringstream s;
    s << std::setprecision(std::numeric_limits<double>::max_digits10) << v;
    return s.str();
}

//! SWMM's message for the error `code`.
std::string
swmm_message (int code)
{
    char buf[1024] = {0};
    swmm_getError(buf, static_cast<int>(sizeof(buf)));
    std::string m(buf);
    while (!m.empty() && (m.back() == '\n' || m.back() == '\r' || m.back() == ' ')) { m.pop_back(); }
    while (!m.empty() && (m.front() == '\n' || m.front() == '\r' || m.front() == ' ')) {
        m.erase(0, 1);
    }
    return "SWMM error " + std::to_string(code) + (m.empty() ? std::string() : ": " + m);
}

//! The 64-bit FNV-1a hash of the bytes of a file; false when it cannot be
//! read.
bool
file_hash (const std::string& path, std::uint64_t& hash)
{
    std::ifstream f(path, std::ios::binary);
    if (!f.good()) { return false; }
    hash = 14695981039346656037ULL;
    char c = 0;
    while (f.get(c)) {
        hash ^= static_cast<std::uint64_t>(static_cast<unsigned char>(c));
        hash *= 1099511628211ULL;
    }
    return !f.bad();
}

//! The first line of a section [INLET_USAGE] that holds data, 0 for none.
//! SWMM's comments start with ';'.
int
inlet_usage_line (const std::string& path)
{
    std::ifstream f(path);
    std::string line;
    int no = 0;
    bool in_section = false;
    while (std::getline(f, line)) {
        ++no;
        const std::size_t semi = line.find(';');
        if (semi != std::string::npos) { line.erase(semi); }
        const std::size_t a = line.find_first_not_of(" \t\r");
        if (a == std::string::npos) { continue; }
        line.erase(0, a);
        if (line[0] == '[') {
            std::string head = line.substr(0, line.find(']') + 1);
            std::transform(head.begin(), head.end(), head.begin(),
                           [] (unsigned char ch) { return static_cast<char>(std::toupper(ch)); });
            in_section = (head == "[INLET_USAGE]");
            continue;
        }
        if (in_section) { return no; }
    }
    return 0;
}

//! Parse the nodes file on the I/O rank: names, x and y. Returns the message
//! of the first failed check, or an empty string.
std::string
parse_nodes (const std::string& path, const amrex::Geometry& geom, std::vector<std::string>& names,
             std::vector<double>& x, std::vector<double>& y)
{
    const std::string w = "flume.sewer.nodes_file (" + path + ")";
    std::error_code ec;
    if (!std::filesystem::is_regular_file(path, ec)) {
        std::string msg = w + ": the file cannot be opened";
        if (std::filesystem::path(path).is_relative()) {
            const auto cwd = std::filesystem::current_path(ec);
            if (!ec) { msg += " (a relative path, taken from " + cwd.string() + ")"; }
        }
        return msg;
    }
    std::ifstream f(path);
    if (!f.good()) { return w + ": the file cannot be opened"; }
    const char* const dir_name[2] = {"x", "y"};
    std::set<std::string> seen;
    std::string line;
    int line_no = 0;
    while (std::getline(f, line)) {
        ++line_no;
        if (line_no == 1 && line.compare(0, 3, "\xEF\xBB\xBF") == 0) { line.erase(0, 3); }
        const std::string where = w + ", line " + std::to_string(line_no);
        const std::size_t hash = line.find('#');
        if (hash != std::string::npos) { line.erase(hash); }
        std::istringstream in(line);
        std::vector<std::string> tok;
        std::string t;
        while (in >> t) { tok.push_back(t); }
        if (tok.empty()) { continue; }
        if (tok.size() != 3) {
            return where + ": a line holds a node name, its x and its y in m; it holds "
                   + std::to_string(tok.size()) + " item(s)";
        }
        if (!seen.insert(tok[0]).second) { return where + ": node " + tok[0] + " is listed twice"; }
        double v[2] = {0.0, 0.0};
        for (int d = 0; d < 2; ++d) {
            const std::string& s = tok[static_cast<std::size_t>(d) + 1];
            std::size_t used = 0;
            bool ok = true;
            try {
                v[d] = std::stod(s, &used);
            } catch (...) {
                ok = false;
            }
            if (!ok || used != s.size() || !std::isfinite(v[d])) {
                return where + ": " + dir_name[d] + " must be a finite number; it is \"" + s + "\"";
            }
            const double lo = static_cast<double>(geom.ProbLo(d));
            const double hi = static_cast<double>(geom.ProbHi(d));
            if (!(v[d] >= lo && v[d] <= hi)) {
                return where + ": node " + tok[0] + " must be inside the domain: from "
                       + all_digits(lo) + " to " + all_digits(hi) + " in " + dir_name[d]
                       + " (flume.prob_lo and flume.prob_hi); it is " + all_digits(v[d]);
            }
        }
        names.push_back(tok[0]);
        x.push_back(v[0]);
        y.push_back(v[1]);
    }
    if (f.bad()) { return w + ": the file cannot be read"; }
    if (names.empty()) { return w + ": the file holds no node"; }
    return {};
}

//! Bin the cells by the box of this rank that holds them.
void
bin_cell (const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
          const amrex::IntVect& iv, int slot, std::map<int, std::vector<Sewer::Pick>>& bins,
          bool& here)
{
    std::vector<std::pair<int, amrex::Box>> hits;
    ba.intersections(amrex::Box(iv, iv), hits);
    here = false;
    for (const auto& hit : hits) {
        if (dm[hit.first] == amrex::ParallelDescriptor::MyProc()) {
            bins[hit.first].push_back({iv[0], iv[1], slot});
            here = true;
        }
    }
}

//! out[slot] = component `comp` of `a` in the cell of each pick of this
//! rank's boxes, in double precision; the other entries are left as they
//! are. A free function: nvcc does not accept a device lambda in a private
//! member function.
void
gather (const amrex::MultiFab& a, int comp, const std::map<int, std::vector<Sewer::Pick>>& bins,
        std::vector<double>& out)
{
    for (amrex::MFIter mfi(a); mfi.isValid(); ++mfi) {
        const auto bin = bins.find(mfi.index());
        if (bin == bins.end()) { continue; }
        const std::vector<Sewer::Pick>& host = bin->second;
        amrex::Gpu::DeviceVector<Sewer::Pick> picks(host.size());
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, host.begin(), host.end(), picks.begin());
        amrex::Gpu::DeviceVector<double> vals(host.size());
        const Sewer::Pick* const p = picks.data();
        double* const v = vals.data();
        const auto& arr = a.const_array(mfi);
        amrex::ParallelFor(static_cast<long>(host.size()), [=] AMREX_GPU_DEVICE (long m) noexcept
        {
            v[m] = static_cast<double>(arr(p[m].i, p[m].j, 0, comp));
        });
        std::vector<double> got(host.size());
        amrex::Gpu::copy(amrex::Gpu::deviceToHost, vals.begin(), vals.end(), got.begin());
        // Before `picks` and `vals` go out of scope.
        amrex::Gpu::streamSynchronize();
        for (std::size_t m = 0; m < host.size(); ++m) {
            out[static_cast<std::size_t>(host[m].slot)] = got[m];
        }
    }
}

//! Set the depth of the cell of each pick of this rank's boxes to
//! h[slot]; the discharge is not changed (the water enters with no
//! momentum). Picks with set[slot] == 0 are left as they are.
void
scatter_depth (amrex::MultiFab& state, const std::map<int, std::vector<Sewer::Pick>>& bins,
               const std::vector<amrex::Real>& h, const std::vector<char>& set)
{
    for (amrex::MFIter mfi(state); mfi.isValid(); ++mfi) {
        const auto bin = bins.find(mfi.index());
        if (bin == bins.end()) { continue; }
        std::vector<Sewer::Pick> host;
        std::vector<amrex::Real> depth;
        for (const Sewer::Pick& pk : bin->second) {
            if (set[static_cast<std::size_t>(pk.slot)] == 0) { continue; }
            host.push_back(pk);
            depth.push_back(h[static_cast<std::size_t>(pk.slot)]);
        }
        if (host.empty()) { continue; }
        amrex::Gpu::DeviceVector<Sewer::Pick> picks(host.size());
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, host.begin(), host.end(), picks.begin());
        amrex::Gpu::DeviceVector<amrex::Real> vals(depth.size());
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, depth.begin(), depth.end(), vals.begin());
        const Sewer::Pick* const p = picks.data();
        const amrex::Real* const v = vals.data();
        const auto& s = state.array(mfi);
        amrex::ParallelFor(static_cast<long>(host.size()), [=] AMREX_GPU_DEVICE (long m) noexcept
        {
            s(p[m].i, p[m].j, 0, State::h) = v[m];
        });
        // Before `picks` and `vals` go out of scope.
        amrex::Gpu::streamSynchronize();
    }
}

//! Sum `v` over the ranks onto every rank, in double precision.
void
sum_all (std::vector<double>& v)
{
    if (v.empty()) { return; }
    amrex::ParallelAllReduce::Sum(v.data(), static_cast<int>(v.size()),
                                  amrex::ParallelContext::CommunicatorSub());
}

} // namespace

Sewer::Sewer (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
              const amrex::DistributionMapping& dm, const Drains& drains,
              const amrex::MultiFab* buildings)
    : m_drained(&drains.drained()), m_drained_carry(&drains.drained_carry()),
      m_inp(in.sewer_inp_file), m_stop_time(in.stop_time), m_area(cell_area(geom))
{
    const bool io = amrex::ParallelDescriptor::IOProcessor();
    const int io_rank = amrex::ParallelDescriptor::IOProcessorNumber();

    // The nodes file, read on the I/O rank and sent to every rank.
    std::vector<double> x;
    std::vector<double> y;
    {
        std::string error;
        if (io) { error = parse_nodes(in.sewer_nodes_file, geom, m_names, x, y); }
        abort_if(error);
        long long n = static_cast<long long>(m_names.size());
        amrex::ParallelDescriptor::Bcast(&n, 1, io_rank);
        const auto un = static_cast<std::size_t>(n);
        m_names.resize(un);
        x.resize(un);
        y.resize(un);
        for (auto& s : m_names) { bcast_string(s, io_rank); }
        amrex::ParallelDescriptor::Bcast(x.data(), un, io_rank);
        amrex::ParallelDescriptor::Bcast(y.data(), un, io_rank);
    }
    const std::size_t nn = m_names.size();

    // The node cells: one node per cell, none in a building cell.
    std::map<std::pair<int, int>, std::size_t> at;
    m_owned.assign(nn, 0);
    for (std::size_t j = 0; j < nn; ++j) {
        const amrex::IntVect iv = gauge_cell({static_cast<amrex::Real>(x[j]),
                                              static_cast<amrex::Real>(y[j])}, geom);
        const auto it = at.find({iv[0], iv[1]});
        if (it != at.end()) {
            amrex::Abort("flume.sewer.nodes_file (" + in.sewer_nodes_file + "): nodes "
                         + m_names[it->second] + " and " + m_names[j] + " are both in cell ("
                         + std::to_string(iv[0]) + ", " + std::to_string(iv[1])
                         + "): a cell holds one node");
        }
        at[{iv[0], iv[1]}] = j;
        m_cell.push_back(iv);
        bool here = false;
        bin_cell(ba, dm, iv, static_cast<int>(j), m_node_bins, here);
        m_owned[j] = here ? 1 : 0;
        m_words.push_back(m_names[j] + ":" + std::to_string(iv[0]) + ":" + std::to_string(iv[1]));
    }
    if (buildings != nullptr) {
        std::vector<double> b(nn, 0.0);
        gather(*buildings, 0, m_node_bins, b);
        sum_all(b);
        for (std::size_t j = 0; j < nn; ++j) {
            if (b[j] > 0.0) {
                amrex::Abort("flume.sewer.nodes_file (" + in.sewer_nodes_file + ") puts node "
                             + m_names[j] + " in a building cell (" + std::to_string(m_cell[j][0])
                             + ", " + std::to_string(m_cell[j][1]) + ") (flume.buildings.file)");
            }
        }
    }

    // The coupled inlet cells, each with its node.
    std::map<std::string, int> node_of;
    for (std::size_t j = 0; j < nn; ++j) { node_of[m_names[j]] = static_cast<int>(j); }
    std::vector<int> node_of_group(in.drains.size(), -1);
    for (std::size_t g = 0; g < in.drains.size(); ++g) {
        const DrainInlet& d = in.drains[g];
        if (d.node.empty()) { continue; }
        const auto it = node_of.find(d.node);
        if (it == node_of.end()) {
            amrex::Abort("flume.drains." + d.name + ".node is " + d.node
                         + ", which flume.sewer.nodes_file (" + in.sewer_nodes_file
                         + ") does not list");
        }
        node_of_group[g] = it->second;
        m_words.push_back("inlet:" + d.name + ":" + d.node);
    }
    std::vector<long long> inlets_of(nn, 0);
    for (const Drains::Cell& c : drains.cells()) {
        const int node = node_of_group[c.group];
        if (node < 0) { continue; }
        const int slot = static_cast<int>(m_slot_node.size());
        m_slot_node.push_back(node);
        ++inlets_of[static_cast<std::size_t>(node)];
        bool here = false;
        bin_cell(ba, dm, c.cell, slot, m_inlet_bins, here);
    }

    // Open SWMM on the I/O rank and check the network.
    std::uint64_t hash = 0;
    long long subcatchments = 0;
    std::string error;
    if (io) {
        const std::string key = "flume.sewer.inp_file (" + m_inp + ")";
        std::error_code ec;
        if (!std::filesystem::is_regular_file(m_inp, ec) || !file_hash(m_inp, hash)) {
            error = key + ": the file cannot be opened";
        } else if (const int line = inlet_usage_line(m_inp); line > 0) {
            error = key + ", line " + std::to_string(line) + ": the section [INLET_USAGE] uses"
                    " SWMM's own street inlets; FLUME's inlets (flume.drains.*) take the water"
                    " of the surface, so the water would be taken twice: remove the section";
        } else {
            int code = swmm_open(m_inp.c_str(), in.sewer_report_file.c_str(),
                                 in.sewer_output_file.c_str());
            if (code != 0) {
                error = key + ": " + swmm_message(code) + " (see " + in.sewer_report_file + ")";
                swmm_close();
            } else {
                m_open = true;
                if (static_cast<int>(swmm_getValue(swmm_FLOWUNITS, 0)) != swmm_CMS) {
                    error = key + ": FLOW_UNITS must be CMS (m3/s), the units of FLUME";
                } else if (AllowPonding != 0) {
                    error = key + ": ALLOW_PONDING must be NO: the water a full node cannot hold"
                            " returns to the surface cell of the node";
                }
                for (std::size_t j = 0; j < nn && error.empty(); ++j) {
                    const int k = swmm_getIndex(swmm_NODE, m_names[j].c_str());
                    if (k < 0) {
                        error = "flume.sewer.nodes_file (" + in.sewer_nodes_file + ") lists node "
                                + m_names[j] + ", which is not in the network of " + m_inp;
                    }
                    m_index.push_back(k);
                }
                bool started = false;
                if (error.empty()) {
                    code = swmm_start(1);
                    started = code == 0;
                    if (!started) { error = key + ": " + swmm_message(code); }
                }
                if (error.empty()) {
                    m_duration = TotalDuration / 1000.0;
                    m_route_step = swmm_getValue(swmm_ROUTESTEP, 0);
                    subcatchments = swmm_getCount(swmm_SUBCATCH);
                    if (!(m_route_step > 0.0) || !(m_duration > 0.0)) {
                        error = key + ": the routing step and the duration of the run must be"
                                " above 0";
                    }
                }
                if (!error.empty()) {
                    if (started) { swmm_end(); }
                    swmm_close();
                    m_open = false;
                }
            }
        }
    }
    abort_if(error);
    double par[2] = {m_duration, m_route_step};
    amrex::ParallelDescriptor::Bcast(par, 2, io_rank);
    m_duration = par[0];
    m_route_step = par[1];
    m_dt_prev = m_route_step;
    amrex::ParallelDescriptor::Bcast(&hash, 1, io_rank);
    {
        std::ostringstream w;
        w << "inp:" << std::hex << hash;
        m_words.insert(m_words.begin(), w.str());
    }

    m_q_out.assign(nn, 0.0);
    m_owed.assign(nn, 0.0);
    m_carry.assign(nn, 0.0);
    m_returned.assign(nn, 0.0);
    m_returned_carry.assign(nn, 0.0);
    m_given.assign(nn, 0.0);

    amrex::Print() << "FLUME: drainage network " << m_inp << " (EPA SWMM 5.2): " << nn
                   << " node(s) on the surface, " << m_slot_node.size()
                   << " coupled inlet cell(s), routing step " << m_route_step
                   << " s, run of " << m_duration << " s\n";
    for (std::size_t j = 0; j < nn; ++j) {
        amrex::Print() << "FLUME: sewer node " << m_names[j] << " in cell (" << m_cell[j][0]
                       << ", " << m_cell[j][1] << "), " << inlets_of[j] << " inlet cell(s)\n";
    }
    if (subcatchments > 0) {
        amrex::Print() << "FLUME: the network has " << subcatchments
                       << " subcatchment(s): SWMM computes their runoff from its own rain,"
                          " apart from the rain of FLUME\n";
    }
}

Sewer::~Sewer ()
{
    if (m_open) {
        swmm_end();
        swmm_close();
    }
}

std::vector<double>
Sewer::captured () const
{
    // One value per coupled inlet cell, from the rank that holds it: the sum
    // over the ranks adds zeros only, so it does not depend on the ranks.
    std::vector<double> depth(m_slot_node.size(), 0.0);
    std::vector<double> carry(m_slot_node.size(), 0.0);
    // The drained depth and its rounding, from the inlets (FLUME_Drains.H).
    gather(*m_drained, 0, m_inlet_bins, depth);
    gather(*m_drained_carry, 0, m_inlet_bins, carry);
    for (std::size_t s = 0; s < depth.size(); ++s) { depth[s] += carry[s]; }
    if (!depth.empty()) {
        amrex::ParallelReduce::Sum(depth.data(), static_cast<int>(depth.size()),
                                   amrex::ParallelDescriptor::IOProcessorNumber(),
                                   amrex::ParallelContext::CommunicatorSub());
    }
    std::vector<double> c(m_names.size(), 0.0);
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::vector<double> sum(m_names.size(), 0.0);
        for (std::size_t s = 0; s < depth.size(); ++s) {
            sum[static_cast<std::size_t>(m_slot_node[s])] += depth[s];
        }
        for (std::size_t j = 0; j < c.size(); ++j) { c[j] = volume(m_area, sum[j]); }
    }
    return c;
}

void
Sewer::take_step (double time)
{
    const std::vector<double> c = captured();
    const std::size_t nn = m_names.size();
    // The end of the step, whether it ends the run, then the overflow rates.
    std::vector<double> buf(nn + 2, 0.0);
    std::string error;
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::vector<double> q(nn, 0.0);
        for (std::size_t j = 0; j < nn; ++j) {
            // The water taken and not yet given, over the routing step of the
            // .inp: no SWMM step is longer (a variable step is at most it, the
            // last is cut short), so SWMM never books more than was taken, and
            // a rest carries to the next step. A toolkit inflow stays until it
            // is set again: every node is set, to 0 too.
            const double owed = c[j] - m_given[j];
            double qj = (owed > 0.0) ? owed / m_route_step : 0.0;
            // SWMM would zero it (routing.c): it waits.
            if (qj / swmm_cms_per_cfs < swmm_flow_tol) { qj = 0.0; }
            q[j] = qj;
            swmm_setValue(swmm_NODE_LATFLOW, m_index[j], qj);
        }
        const double before = NewRoutingTime;
        double elapsed = 0.0;
        const int code = swmm_step(&elapsed);
        const double after = NewRoutingTime;
        if (code != 0) {
            error = "flume.sewer.inp_file (" + m_inp + "): " + swmm_message(code)
                    + " at time " + all_digits(time) + " s";
        } else if (!(after > before)) {
            error = "flume.sewer.inp_file (" + m_inp + "): SWMM did not advance its time at "
                    + all_digits(time) + " s";
        } else {
            const double next = m_t0 + after / 1000.0;
            const double dt = next - time;
            for (std::size_t j = 0; j < nn; ++j) {
                m_given[j] += q[j] * dt;
                // Never above 0 but by rounding: SWMM's step is at most dT_route.
                m_ahead = std::max(m_ahead, m_given[j] - c[j]);
                buf[j + 2] = swmm_getValue(swmm_NODE_OVERFLOW, m_index[j]);
            }
            // The overflow of the nodes that are not on the surface: SWMM books
            // it as flooding, and it leaves the model.
            const int count = swmm_getCount(swmm_NODE);
            std::vector<char> listed(static_cast<std::size_t>(count), 0);
            for (const int k : m_index) { listed[static_cast<std::size_t>(k)] = 1; }
            for (int k = 0; k < count; ++k) {
                if (listed[static_cast<std::size_t>(k)] == 0) {
                    m_lost += swmm_getValue(swmm_NODE_OVERFLOW, k) * dt;
                }
            }
            buf[0] = next;
            buf[1] = (after >= TotalDuration) ? 1.0 : 0.0;
            m_history.push_back(after);
            m_history.insert(m_history.end(), q.begin(), q.end());
        }
    }
    abort_if(error);
    amrex::ParallelDescriptor::Bcast(buf.data(), buf.size(),
                                     amrex::ParallelDescriptor::IOProcessorNumber());
    m_prev = time;
    m_next = buf[0];
    m_dt_prev = m_next - time;
    m_ended = buf[1] != 0.0;
    ++m_steps;
    for (std::size_t j = 0; j < nn; ++j) {
        m_q_out[j] = buf[j + 2];
        // The rest of the last step is returned by its last surface step.
        m_owed[j] = (m_owned[j] != 0) ? m_q_out[j] * m_dt_prev : 0.0;
    }
}

void
Sewer::check_stop_time () const
{
    if (m_stop_time.has_value() && *m_stop_time > m_t0 + m_duration) {
        amrex::Abort("flume.stop_time, " + all_digits(*m_stop_time)
                     + " s, is after the end of the SWMM run of flume.sewer.inp_file ("
                     + m_inp + "), " + all_digits(m_duration) + " s from the start at "
                     + all_digits(m_t0) + " s: set a later END_DATE and END_TIME in the"
                       " .inp, or an earlier flume.stop_time");
    }
}

std::optional<double>
Sewer::start_step (double time)
{
    if (!m_started) {
        m_started = true;
        m_t0 = time;
        m_prev = time;
        m_next = time;
        check_stop_time();
    }
    if (time < m_next) { return m_next; }
    // A host model may set the time a hair past the end of the step (the
    // ERF engine takes ERF's time, within 1e-6 of a step): the end is
    // reached, by the rule of Flood::compute_dt.
    const double tol = std::max(4.0 * std::numeric_limits<double>::epsilon() * std::abs(m_next),
                                1.0e-6 * m_dt_prev);
    if (time > m_next && time <= m_next + tol) { time = m_next; }
    if (time > m_next) {
        amrex::Abort("FLUME: the step passed the end of the SWMM step, " + all_digits(m_next)
                     + " s, to " + all_digits(time) + " s");
    }
    if (m_ended) {
        amrex::Abort("The SWMM run of flume.sewer.inp_file (" + m_inp + ") ends at "
                     + all_digits(m_next) + " s, and the run goes on: set a later END_DATE and"
                       " END_TIME in the .inp, or an earlier flume.stop_time");
    }
    take_step(time);
    return m_next;
}

void
Sewer::apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real /*dt*/)
{
    const std::size_t nn = m_names.size();
    bool any = false;
    for (std::size_t j = 0; j < nn; ++j) {
        any = any || (m_owned[j] != 0 && (m_owed[j] > 0.0 || m_carry[j] != 0.0));
    }
    if (!any) { return; }
    std::vector<double> h(nn, 0.0);
    gather(state, State::h, m_node_bins, h);
    // The step that ends the SWMM step returns all that is left of it.
    const bool last = !(ctx.time_end < m_next);
    std::vector<amrex::Real> h_new(nn, amrex::Real(0.0));
    std::vector<char> set(nn, 0);
    for (std::size_t j = 0; j < nn; ++j) {
        if (m_owned[j] == 0) { continue; }
        double v = last ? m_owed[j]
                        : std::min(m_owed[j], m_q_out[j] * (ctx.time_end - ctx.time));
        if (!(v > 0.0)) { v = 0.0; }
        m_owed[j] = last ? 0.0 : m_owed[j] - v;
        // The depth to add, with what the last steps rounded away; a negative
        // rest waits while the cell holds less (as at a pump outlet).
        const double y = ((v > 0.0) ? v / m_area : 0.0) + m_carry[j];
        if (y == 0.0) { continue; }
        const auto h_old = static_cast<amrex::Real>(h[j]);
        const amrex::Real h_up = h_old + static_cast<amrex::Real>(y);
        if (!(h_up >= amrex::Real(0.0))) {
            m_carry[j] = y;
            continue;
        }
        const double added = static_cast<double>(h_up) - static_cast<double>(h_old);
        m_carry[j] = y - added;
        if (added != 0.0) {
            h_new[j] = h_up;
            set[j] = 1;
            compensated_add(m_returned[j], m_returned_carry[j], volume(m_area, added));
        }
    }
    scatter_depth(state, m_node_bins, h_new, set);
}

double
Sewer::balance_volume () const
{
    double sum = 0.0;
    for (std::size_t j = 0; j < m_names.size(); ++j) {
        if (m_owned[j] != 0) { sum += m_returned[j]; }
    }
    return sum;
}

double
Sewer::max_depth_rate (double /*t0*/, double /*t1*/) const
{
    double q = 0.0;
    for (const double v : m_q_out) { q = std::max(q, v); }
    return q / m_area;
}

void
Sewer::finish_run ()
{
    const std::vector<double> c = captured();
    const std::size_t nn = m_names.size();
    std::vector<double> owner(2 * nn, 0.0);
    for (std::size_t j = 0; j < nn; ++j) {
        if (m_owned[j] != 0) {
            owner[j] = m_returned[j];
            owner[nn + j] = m_owed[j];
        }
    }
    sum_all(owner);
    if (!amrex::ParallelDescriptor::IOProcessor()) { return; }
    double taken = 0.0;
    double given = 0.0;
    double returned = 0.0;
    double owed = 0.0;
    for (std::size_t j = 0; j < nn; ++j) {
        taken += c[j];
        given += m_given[j];
        returned += owner[j];
        owed += owner[nn + j];
    }
    // The rates of the last SWMM step: its report books half of that step
    // (it adds each step's flows over half a step at its end and half at the
    // start of the next, routing.c).
    double last_in = 0.0;
    double last_over = 0.0;
    if (m_steps > 0) {
        for (std::size_t j = 0; j < nn; ++j) { last_in += m_history[m_history.size() - nn + j]; }
    }
    float err[3] = {0.0F, 0.0F, 0.0F};
    if (m_open) {
        if (m_steps > 0) {
            const int count = swmm_getCount(swmm_NODE);
            for (int k = 0; k < count; ++k) { last_over += swmm_getValue(swmm_NODE_OVERFLOW, k); }
        }
        // A failure here leaves the volumes above as they are: warn.
        const int code_end = swmm_end();
        swmm_getMassBalErr(&err[0], &err[1], &err[2]);
        const int code_report = swmm_report();
        const int code_close = swmm_close();
        m_open = false;
        for (const int code : {code_end, code_report, code_close}) {
            if (code != 0) {
                amrex::Print() << "FLUME: warning: closing SWMM: " << swmm_message(code)
                               << " (see the report of flume.sewer.report_file)\n";
            }
        }
    }
    std::ostringstream msg;
    msg << std::setprecision(10) << "FLUME: drainage network: " << taken
        << " m3 taken by the coupled inlets, " << given << " m3 given to SWMM, "
        << taken - given << " m3 not yet given (at most " << m_ahead
        << " m3 given ahead of the inlets at a node); " << returned
        << " m3 returned to the surface, " << owed
        << " m3 of the last SWMM step not yet returned; " << m_lost
        << " m3 overflowed at nodes not in flume.sewer.nodes_file (SWMM books it as"
           " flooding); last SWMM step: " << m_dt_prev << " s, inflow " << last_in
        << " m3/s, overflow "
        << last_over << " m3/s (SWMM's report books half of it); SWMM continuity error of"
           " the flow routing " << err[1] << " %";
    if (m_steps > 0 && !m_ended) {
        msg << " (SWMM stepped to " << m_next << " s of its run to " << m_t0 + m_duration
            << " s: its report and continuity error cover that part only)";
    }
    msg << "\n";
    amrex::Print() << msg.str();
}

void
Sewer::write_checkpoint (CheckpointWriter& chk) const
{
    const std::size_t nn = m_names.size();
    // The values of the node cells, from the rank that holds each: the sum
    // over the ranks is exact, so a restart on another rank count keeps them.
    std::vector<double> owner(4 * nn, 0.0);
    for (std::size_t j = 0; j < nn; ++j) {
        if (m_owned[j] != 0) {
            owner[j] = m_owed[j];
            owner[nn + j] = m_carry[j];
            owner[2 * nn + j] = m_returned[j];
            owner[3 * nn + j] = m_returned_carry[j];
        }
    }
    sum_all(owner);
    chk.put_words("sewer_cells", m_words);
    chk.put_ints("sewer/steps", {static_cast<std::int64_t>(m_steps),
                                 static_cast<std::int64_t>(m_started ? 1 : 0),
                                 static_cast<std::int64_t>(m_ended ? 1 : 0)});
    chk.put("sewer/time", {m_t0, m_prev, m_next, m_dt_prev});
    chk.put("sewer/overflow", m_q_out);
    chk.put("sewer/nodes", owner);
    // The I/O rank's: the header is written there.
    chk.put("sewer/given", m_given);
    chk.put("sewer/lost", {m_lost, m_ahead});
    if (m_steps > 0) { chk.put("sewer/history", m_history); }
}

void
Sewer::read_checkpoint (const CheckpointReader& chk)
{
    const std::vector<std::string> was = chk.get_words("sewer_cells");
    if (was != m_words) {
        chk.fail("its drainage network differs from that of the inputs: the hash of"
                 " flume.sewer.inp_file, the node cells of flume.sewer.nodes_file and the node"
                 " of each inlet name, flume.drains.<name>.node (inp:<hash>, then name:i:j,"
                 " then inlet:<name>:<node>) must be the same; it has "
                 + std::to_string(was.size()) + " entries, the inputs "
                 + std::to_string(m_words.size()));
    }
    const std::size_t nn = m_names.size();
    const std::vector<std::int64_t> steps = chk.get_ints("sewer/steps", 3);
    if (steps[0] < 0) { chk.fail("sewer/steps is below 0"); }
    m_steps = static_cast<long long>(steps[0]);
    m_started = steps[1] != 0;
    m_ended = steps[2] != 0;
    const std::vector<double> t = chk.get("sewer/time", 4);
    m_t0 = t[0];
    m_prev = t[1];
    m_next = t[2];
    m_dt_prev = t[3];
    m_q_out = chk.get("sewer/overflow", nn);
    const std::vector<double> owner = chk.get("sewer/nodes", 4 * nn);
    for (std::size_t j = 0; j < nn; ++j) {
        const bool own = m_owned[j] != 0;
        m_owed[j] = own ? owner[j] : 0.0;
        m_carry[j] = own ? owner[nn + j] : 0.0;
        m_returned[j] = own ? owner[2 * nn + j] : 0.0;
        m_returned_carry[j] = own ? owner[3 * nn + j] : 0.0;
    }
    const bool io = amrex::ParallelDescriptor::IOProcessor();
    m_given = chk.get("sewer/given", nn);
    const std::vector<double> lost = chk.get("sewer/lost", 2);
    m_lost = lost[0];
    m_ahead = lost[1];
    m_history.clear();
    if (m_steps > 0) {
        const auto len = static_cast<std::size_t>(m_steps) * (nn + 1);
        std::vector<double> h = chk.get("sewer/history", len);
        if (io) { m_history = std::move(h); }
    }
    if (!io) {
        std::fill(m_given.begin(), m_given.end(), 0.0);
        m_lost = 0.0;
        m_ahead = 0.0;
    }

    // SWMM from its start again, with the inflows of every step it took: it
    // must reach the same times, and the same overflow at the end.
    std::string error;
    if (io) {
        const std::string key = "flume.restart: " + chk.dir() + ": the drainage network ("
                                + m_inp + ")";
        for (long long k = 0; k < m_steps && error.empty(); ++k) {
            const std::size_t at = static_cast<std::size_t>(k) * (nn + 1);
            for (std::size_t j = 0; j < nn; ++j) {
                swmm_setValue(swmm_NODE_LATFLOW, m_index[j], m_history[at + 1 + j]);
            }
            double elapsed = 0.0;
            const int code = swmm_step(&elapsed);
            if (code != 0) {
                error = key + ": " + swmm_message(code) + " at SWMM step " + std::to_string(k + 1);
            } else if (NewRoutingTime != m_history[at]) {
                error = key + ": SWMM step " + std::to_string(k + 1) + " ends at "
                        + all_digits(NewRoutingTime) + " ms, and in the run that wrote the"
                          " checkpoint at " + all_digits(m_history[at])
                        + " ms: the network or its build differs";
            }
        }
        for (std::size_t j = 0; j < nn && error.empty() && m_steps > 0; ++j) {
            const double q = swmm_getValue(swmm_NODE_OVERFLOW, m_index[j]);
            if (q != m_q_out[j]) {
                error = key + ": after the replay node " + m_names[j] + " overflows at "
                        + all_digits(q) + " m3/s, and in the run that wrote the checkpoint at "
                        + all_digits(m_q_out[j]) + " m3/s";
            }
        }
        if (error.empty() && m_ended != (m_steps > 0 && NewRoutingTime >= TotalDuration)) {
            error = key + ": after the replay the end of the SWMM run differs";
        }
    }
    abort_if(error);
    if (m_started) { check_stop_time(); }
    if (m_steps > 0) {
        std::ostringstream msg;
        msg << std::setprecision(std::numeric_limits<double>::max_digits10)
            << "FLUME: drainage network: replayed " << m_steps << " SWMM step(s), to "
            << m_next << " s\n";
        amrex::Print() << msg.str();
    }
}

} // namespace flume
