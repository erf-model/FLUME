#include "FLUME_ReplayIndex.H"

#include <AMReX.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <system_error>
#include <utility>

namespace flume {

std::string
digits17 (double x)
{
    std::ostringstream s;
    s.imbue(std::locale::classic());
    s << std::setprecision(std::numeric_limits<double>::max_digits10) << x;
    return s.str();
}

ReplayIndex::ReplayIndex (std::string key, std::string index, int ngrids, std::string what,
                          std::string grids, std::string step, std::string chk,
                          std::string close)
    : m_key(std::move(key)), m_index(std::move(index)), m_ngrids(ngrids),
      m_what(std::move(what)), m_grids_word(std::move(grids)), m_step_word(std::move(step)),
      m_chk(std::move(chk)), m_close(std::move(close))
{
    AMREX_ALWAYS_ASSERT(m_ngrids == 1 || m_ngrids == 2);
    const std::filesystem::path p(m_index);
    m_dir = p.parent_path().string();
    m_stem = p.stem().string();
    const std::string file = p.filename().string();
    if (m_stem.empty() || file.empty() || file == "." || file == "..") {
        fail("not the name of a file (the grids are named after it)");
    }
    // A line of the index is a time and names: a name holds no blank and
    // no '#', which starts a comment (FLUME_RainField.H).
    if (file.find_first_of(" \t#") != std::string::npos) {
        fail("its name holds a blank or a '#', which a line of the index cannot hold");
    }
}

void
ReplayIndex::fail (const std::string& msg) const
{
    amrex::Abort(m_key + ": " + m_index + ": " + msg);
    std::abort();  // amrex::Abort does not return; it is not declared [[noreturn]]
}

std::string
ReplayIndex::path (const std::string& name) const
{
    return m_dir.empty() ? name : m_dir + "/" + name;
}

std::vector<std::string>
ReplayIndex::zero_names () const
{
    return std::vector<std::string>(static_cast<std::size_t>(m_ngrids),
                                    m_stem + "_" + m_close + ".asc");
}

std::vector<std::string>
ReplayIndex::names_of (long long n) const
{
    std::ostringstream num;
    num << std::setw(6) << std::setfill('0') << n;
    const std::string base = m_stem + "_" + num.str();
    if (m_ngrids == 1) { return {base + ".asc"}; }
    return {base + "_x.asc", base + "_y.asc"};
}

std::vector<std::string>
ReplayIndex::next_names () const
{
    return names_of(m_grids + 1);
}

std::string
ReplayIndex::line (double t, const std::vector<std::string>& names) const
{
    std::string s = digits17(t);
    for (const auto& n : names) { s += " " + n; }
    return s + "\n";
}

namespace {

//! Write `lines` over the file `index` from byte `at` on, and cut it after
//! them. I/O rank.
void
write_at (const ReplayIndex& ri, std::uintmax_t at, const std::string& lines)
{
    // Write over the end of the file in place: the file never loses its
    // closing line between two steps (a step writes its line over the
    // closing line before it, and a new closing line after it).
    const std::string& index = ri.index();
    std::error_code ec;
    const std::uintmax_t now = std::filesystem::file_size(index, ec);
    if (ec) { ri.fail("cannot be read: " + ec.message()); }
    if (now < at) { ri.fail("has been cut short by something other than this run"); }
    std::fstream f(index, std::ios::in | std::ios::out | std::ios::binary);
    f.seekp(static_cast<std::streamoff>(at));
    f << lines;
    f.close();
    if (!f) { ri.fail("cannot be written"); }
    if (now > at + lines.size()) {
        std::filesystem::resize_file(index, at + lines.size(), ec);
        if (ec) { ri.fail("cannot be cut back: " + ec.message()); }
    }
}

} // namespace

void
ReplayIndex::start (double t, const std::function<void()>& write_zero)
{
    m_grids = 0;
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::error_code ec;
        if (!m_dir.empty()) {
            std::filesystem::create_directories(m_dir, ec);
            if (ec) { fail("cannot make the directory " + m_dir + ": " + ec.message()); }
        }
        if (std::filesystem::is_directory(m_index, ec)) { fail("is a directory"); }
    }
    amrex::ParallelDescriptor::Barrier();
    write_zero();
    if (amrex::ParallelDescriptor::IOProcessor()) {
        // A run that starts at t > 0 (a flood that starts later than ERF)
        // first gets the grids of zero at 0 s: a replay read back from 0 s
        // then has none of the host's data before t. Without that line it
        // would hold the first line's grids back to 0 s (FLUME_Forcing.H,
        // FLUME_RainField.H: before the first time, the first entry).
        const std::string head = t > 0.0 ? line(0.0, zero_names()) : std::string();
        const std::string close = line(t, zero_names());
        std::ofstream out(m_index, std::ios::binary | std::ios::trunc);
        out << head << close;
        out.close();
        if (!out) { fail("cannot be written"); }
        m_close_at = head.size();
        m_close_time = t;
        m_close_step = 0.0;
        m_size = head.size() + close.size();
    }
    amrex::ParallelDescriptor::Barrier();
}

void
ReplayIndex::resume (const CheckpointReader& chk)
{
    const std::string k_index = m_chk + "_index";
    const std::string k_close = m_chk + "_close";
    if (!chk.has(k_index) || !chk.has(k_close)) {
        chk.fail("it was written without " + m_key + "; a run that writes " + m_what
                 + " for a replay writes it from its start");
    }
    const std::vector<std::int64_t> ints = chk.get_ints(k_index, 3);
    const std::vector<double> close = chk.get(k_close, 2);
    if (ints[0] < 0 || ints[2] < 0 || ints[1] <= ints[2] || !std::isfinite(close[0])
        || !(close[1] >= 0.0)) {
        chk.fail(k_index + " or " + k_close + " is not valid");
    }
    m_grids = ints[0];
    const auto size = static_cast<std::uintmax_t>(ints[1]);
    const auto close_at = static_cast<std::uintmax_t>(ints[2]);

    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ifstream in(m_index, std::ios::binary);
        if (!in) {
            fail("cannot be opened: a run that continues from a checkpoint cuts back"
                 " and goes on with the index of the run before it");
        }
        // The index as the run wrote it up to the checkpoint: `m_grids` lines
        // of grids and closing lines of gaps in its first `close_at` bytes,
        // then its closing line, at the time of the checkpoint's closing
        // line. The run may since have written over the closing line (a step
        // that joined it) and gone on; that is cut off, and the closing line
        // is written again. So is a line cut short by a run that was stopped.
        std::string text(static_cast<std::size_t>(close_at), '\0');
        in.read(text.data(), static_cast<std::streamsize>(close_at));
        bool same = static_cast<std::uintmax_t>(in.gcount()) == close_at
                    && (close_at == 0 || text.back() == '\n');
        std::string next;
        same = same && static_cast<bool>(std::getline(in, next)) && !in.eof();
        in.close();
        const std::string closing = line(close[0], zero_names());
        if (same) {
            // The line at close_at: the closing line, or the line of the
            // next grids at the same time.
            same = close_at + closing.size() == size
                   && (next + "\n" == closing || next + "\n" == line(close[0], next_names()));
        }
        const std::string zero = zero_names()[0];
        long long grids = 0;
        std::size_t pos = 0;
        while (same && pos < text.size()) {
            const std::size_t eol = text.find('\n', pos);
            std::istringstream s(text.substr(pos, eol - pos));
            s.imbue(std::locale::classic());
            double time = 0.0;
            std::vector<std::string> names(static_cast<std::size_t>(m_ngrids));
            std::string extra;
            bool ok = static_cast<bool>(s >> time);
            for (auto& n : names) { ok = ok && static_cast<bool>(s >> n); }
            if (!ok || (s >> extra)) {
                same = false;
            } else if (names[0] != zero) {
                ++grids;
            }
            pos = eol + 1;
        }
        if (!same || grids != m_grids) {
            std::ostringstream msg;
            msg << std::setprecision(17) << "does not hold what the run wrote up to the checkpoint ("
                << m_grids << " " << m_grids_word << ", closed at " << close[0]
                << " s): a run that continues from a checkpoint goes on with the index of the"
                   " run that wrote the checkpoint";
            fail(msg.str());
        }
        write_at(*this, close_at, closing);
        m_size = size;
        m_close_at = close_at;
        m_close_time = close[0];
        m_close_step = close[1];
    }
    amrex::ParallelDescriptor::Barrier();
}

void
ReplayIndex::add (double t0, double t1)
{
    AMREX_ASSERT(t1 > t0);
    const std::vector<std::string> names = next_names();
    ++m_grids;
    if (!amrex::ParallelDescriptor::IOProcessor()) { return; }
    // A step that starts where the last one written ended takes the place
    // of its closing line. The tolerance is the engine's (follow_clock): in
    // single precision the host hands over its step rounded to float, so the
    // end of the last step and the start of this one can differ by that
    // rounding.
    const double tol = 1.0e-6 * std::max(t1 - t0, m_close_step)
                       + 4.0 * std::numeric_limits<double>::epsilon() * std::abs(t0);
    if (t0 < m_close_time - tol) {
        std::ostringstream msg;
        msg << std::setprecision(17) << "the host step from " << t0
            << " s starts before the end of the last " << m_step_word << ", " << m_close_time
            << " s";
        fail(msg.str());
    }
    const bool joined = t0 <= m_close_time + tol;
    const std::uintmax_t base = joined ? m_close_at : m_size;
    const std::string grid = line(joined ? m_close_time : t0, names);
    const std::string close = line(t1, zero_names());
    write_at(*this, base, grid + close);
    m_close_at = base + grid.size();
    m_close_time = t1;
    m_close_step = t1 - t0;
    m_size = m_close_at + close.size();
}

void
ReplayIndex::write_checkpoint (CheckpointWriter& chk) const
{
    // The state of the index, kept on the I/O rank.
    std::int64_t ints[2] = {static_cast<std::int64_t>(m_size),
                            static_cast<std::int64_t>(m_close_at)};
    double close[2] = {m_close_time, m_close_step};
    const int io = amrex::ParallelDescriptor::IOProcessorNumber();
    amrex::ParallelDescriptor::Bcast(ints, 2, io);
    amrex::ParallelDescriptor::Bcast(close, 2, io);
    chk.put_ints(m_chk + "_index", {static_cast<std::int64_t>(m_grids), ints[0], ints[1]});
    chk.put(m_chk + "_close", {close[0], close[1]});
}

void
write_esri_grid (const amrex::MultiFab& mf, int comp, const amrex::Geometry& geom,
                 const std::string& path, double scale, const std::string& who)
{
    // The whole grid on the I/O rank, in memory the host can read.
    const amrex::Box& domain = geom.Domain();
    const int io = amrex::ParallelDescriptor::IOProcessorNumber();
    const amrex::BoxArray one(domain);
    const amrex::DistributionMapping one_dm(amrex::Vector<int>{io});
    amrex::MultiFab all(one, one_dm, 1, 0, amrex::MFInfo().SetArena(amrex::The_Pinned_Arena()));
    all.ParallelCopy(mf, comp, 0, 1);
    amrex::Gpu::streamSynchronize();
    if (!amrex::ParallelDescriptor::IOProcessor()) { return; }

    const amrex::Real* v = all[0].dataPtr();
    const int nx = domain.length(0);
    const int ny = domain.length(1);
    const double dx = static_cast<double>(geom.CellSize(0));
    const double dy = static_cast<double>(geom.CellSize(1));
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out) { amrex::Abort(who + ": cannot write the grid " + path); }
    std::ostringstream s;
    s.imbue(std::locale::classic());
    s << "ncols " << nx << "\nnrows " << ny << "\nxllcorner "
      << digits17(static_cast<double>(geom.ProbLo(0))) << "\nyllcorner "
      << digits17(static_cast<double>(geom.ProbLo(1))) << "\n";
    if (dx == dy) {
        s << "cellsize " << digits17(dx) << "\n";
    } else {
        s << "dx " << digits17(dx) << "\ndy " << digits17(dy) << "\n";
    }
    out << s.str();
    // Rows from the top (the largest y) down, one at a time.
    for (int j = ny - 1; j >= 0; --j) {
        std::ostringstream row;
        row.imbue(std::locale::classic());
        row << std::setprecision(std::numeric_limits<double>::max_digits10);
        for (int i = 0; i < nx; ++i) {
            const double x = static_cast<double>(v[static_cast<std::size_t>(i)
                                                   + static_cast<std::size_t>(nx)
                                                         * static_cast<std::size_t>(j)])
                             * scale;
            row << (i > 0 ? " " : "") << x;
        }
        row << "\n";
        out << row.str();
    }
    out.close();
    if (!out) { amrex::Abort(who + ": cannot write the grid " + path); }
}

} // namespace flume
