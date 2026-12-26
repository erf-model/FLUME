#include "FLUME_Inputs.H"
#include "FLUME_Text.H"

#include <AMReX.H>
#include <AMReX_Geometry.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Vector.H>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace flume {

namespace {

//! Abort unless the key holds exactly `want` values.
void
require_count (const amrex::ParmParse& pp, const std::string& key, int want)
{
    const int have = pp.countval(key);
    if (have != want) {
        std::string msg = "flume.";
        msg += key;
        msg += (want == 4) ? " needs exactly 4 values (x0 y0 x1 y1); it has "
             : (want == 2) ? " needs exactly 2 values (x and y); it has "
                           : " needs exactly 1 value; it has ";
        msg += std::to_string(have);
        amrex::Abort(msg);
    }
}

//! Abort unless lo <= v <= hi. The value is read as a long integer, so a
//! value too large for an int is reported as typed and does not wrap.
int
checked_int (long long v, long long lo, long long hi, const std::string& key,
             const std::string& where)
{
    if (v < lo || v > hi) {
        std::string msg = "flume.";
        msg += key;
        msg += " must be >= ";
        msg += std::to_string(lo);
        msg += " and <= ";
        msg += std::to_string(hi);
        msg += where;
        msg += "; it is ";
        msg += std::to_string(v);
        amrex::Abort(msg);
    }
    return static_cast<int>(v);
}

//! Read one finite real (float or double) if the key is given. Returns
//! whether it was.
template <typename T>
bool
query_finite (const amrex::ParmParse& pp, const std::string& key, T& value)
{
    if (!pp.contains(key)) { return false; }
    require_count(pp, key, 1);
    T v = T(0.0);
    pp.get(key, v);
    if (!std::isfinite(v)) {
        std::string msg = "flume.";
        msg += key;
        msg += " must be finite";
        amrex::Abort(msg);
    }
    value = v;
    return true;
}

//! Read two finite reals (x and y) if the key is given. Returns whether it was.
template <typename T>
bool
query_finite_pair (const amrex::ParmParse& pp, const std::string& key, amrex::Array<T, 2>& value)
{
    if (!pp.contains(key)) { return false; }
    require_count(pp, key, 2);
    amrex::Vector<T> v;
    pp.getarr(key, v);
    for (int d = 0; d < 2; ++d) {
        if (!std::isfinite(v[d])) {
            std::string msg = "flume.";
            msg += key;
            msg += " must be finite in x and y";
            amrex::Abort(msg);
        }
        value[d] = v[d];
    }
    return true;
}

//! Read one integer in [lo, hi] if the key is given. Returns whether it was.
bool
query_int (const amrex::ParmParse& pp, const std::string& key, long long lo, long long hi,
           int& value)
{
    if (!pp.contains(key)) { return false; }
    require_count(pp, key, 1);
    long long v = 0;
    pp.get(key, v);
    value = checked_int(v, lo, hi, key, "");
    return true;
}

//! Read one file name, not empty, if the key is given. Returns whether it
//! was. `what` names the kind of file in the message.
bool
query_file (const amrex::ParmParse& pp, const std::string& key, std::string& value,
            const char* what = "an ESRI ASCII grid file")
{
    if (!pp.contains(key)) { return false; }
    require_count(pp, key, 1);
    pp.get(key, value);
    if (value.empty()) {
        amrex::Abort("flume." + key + " must not be empty: the name of " + what);
    }
    return true;
}

//! Abort unless `name`, listed in flume.<list_key>, is not empty and holds
//! only letters, digits and _.
void
check_name (const std::string& list_key, const std::string& name)
{
    const bool ok = !name.empty()
        && std::all_of(name.begin(), name.end(), [] (char c) {
               return std::isalnum(static_cast<unsigned char>(c)) != 0 || c == '_';
           });
    if (!ok) {
        amrex::Abort("flume." + list_key + ": a name may hold only letters, digits and _; "
                     "it is \"" + name + "\"");
    }
}

//! Abort unless the coordinate v of flume.<key> in direction d is inside
//! the domain (on its edge too).
void
check_inside (const Inputs& in, const std::string& key, int d, amrex::Real v)
{
    if (!(v >= in.prob_lo[d] && v <= in.prob_hi[d])) {
        const char* const dir_name[2] = {"x", "y"};
        std::string msg = "flume." + key + " must be inside the domain: from ";
        msg += all_digits(in.prob_lo[d]);
        msg += " to ";
        msg += all_digits(in.prob_hi[d]);
        msg += " in ";
        msg += dir_name[d];
        msg += " (flume.prob_lo and flume.prob_hi); it is ";
        msg += all_digits(v);
        amrex::Abort(msg);
    }
}

//! Abort unless the point xy of flume.<key> is inside the domain.
void
check_inside (const Inputs& in, const std::string& key, const amrex::Array<amrex::Real, 2>& xy)
{
    for (int d = 0; d < 2; ++d) { check_inside(in, key, d, xy[d]); }
}

//! Read flume.<key>, which is given: step or linear.
void
read_interpolation (const amrex::ParmParse& pp, const std::string& key, RainInterpolation& mode)
{
    require_count(pp, key, 1);
    std::string v;
    pp.get(key, v);
    if (v == "step") {
        mode = RainInterpolation::step;
    } else if (v == "linear") {
        mode = RainInterpolation::linear;
    } else {
        amrex::Abort("flume." + key + " must be step or linear; it is " + v);
    }
}

//! The grid of a stand-alone run: flume.n_cell, prob_lo, prob_hi and
//! periodic, with their range checks.
void
read_grid (const amrex::ParmParse& pp, Inputs& in)
{
    const char* const dir_name[2] = {"x", "y"};

    // n_cell: required, two integers, each in [1, n_cell_max]
    {
        if (!pp.contains("n_cell")) {
            amrex::Abort("flume.n_cell is required: the number of cells in x and y");
        }
        require_count(pp, "n_cell", 2);
        std::vector<long long> v;
        pp.getarr("n_cell", v);
        for (int d = 0; d < 2; ++d) {
            in.n_cell[d] = checked_int(v[d], 1, n_cell_max, "n_cell", " in x and y");
        }
    }

    // prob_lo: optional, two finite reals
    if (pp.contains("prob_lo")) {
        require_count(pp, "prob_lo", 2);
        amrex::Vector<amrex::Real> v;
        pp.getarr("prob_lo", v);
        for (int d = 0; d < 2; ++d) {
            if (!std::isfinite(v[d])) {
                amrex::Abort("flume.prob_lo must be finite in x and y");
            }
            in.prob_lo[d] = v[d];
        }
    }

    // prob_hi: required, two finite reals, each above prob_lo
    {
        if (!pp.contains("prob_hi")) {
            amrex::Abort("flume.prob_hi is required: the upper corner of the domain in x and y, m");
        }
        require_count(pp, "prob_hi", 2);
        amrex::Vector<amrex::Real> v;
        pp.getarr("prob_hi", v);
        for (int d = 0; d < 2; ++d) {
            if (!std::isfinite(v[d])) {
                amrex::Abort("flume.prob_hi must be finite in x and y");
            }
            if (!(v[d] > in.prob_lo[d])) {
                amrex::Abort("flume.prob_hi must be greater than flume.prob_lo in x and y");
            }
            in.prob_hi[d] = v[d];
        }
    }

    // The cell size (prob_hi - prob_lo) / n_cell must be one the precision of
    // the build can tell apart from the coordinates: finite, a normal number,
    // and at least machine epsilon times the largest coordinate. Below that,
    // neighbouring cell edges fall on the same floating-point number.
    for (int d = 0; d < 2; ++d) {
        const amrex::Real extent = in.prob_hi[d] - in.prob_lo[d];
        const amrex::Real dx = extent / static_cast<amrex::Real>(in.n_cell[d]);
        const amrex::Real big = std::max(std::abs(in.prob_lo[d]), std::abs(in.prob_hi[d]));
        const amrex::Real dx_min = std::max(std::numeric_limits<amrex::Real>::min(),
                                            std::numeric_limits<amrex::Real>::epsilon() * big);
        // Room for prob_hi - prob_lo and for AMReX's own sums of coordinates.
        const amrex::Real big_max = std::numeric_limits<amrex::Real>::max() / amrex::Real(8.0);
        if (big > big_max) {
            std::ostringstream msg;
            msg << "flume.prob_lo and flume.prob_hi must be at most " << big_max
                << " in magnitude in x and y";
            amrex::Abort(msg.str());
        }
        if (!(dx >= dx_min)) {
            std::ostringstream msg;
            msg << "flume.prob_lo, flume.prob_hi and flume.n_cell give a cell size in "
                << dir_name[d] << " that this build's floating-point precision cannot resolve: "
                << dx << " m; the smallest it can resolve at these coordinates is " << dx_min
                << " m";
            amrex::Abort(msg.str());
        }
    }

    // periodic: optional, two integers, each 0 or 1
    if (pp.contains("periodic")) {
        require_count(pp, "periodic", 2);
        std::vector<long long> v;
        pp.getarr("periodic", v);
        for (int d = 0; d < 2; ++d) {
            in.periodic[d] = checked_int(v[d], 0, 1, "periodic", " in x and y");
        }
    }
}

//! The keys that ERF sets when FLUME runs inside it (FLUME_ERFFloodEngine.cpp),
//! each with the ERF inputs that take its place. Giving one aborts.
void
reject_host_keys (const amrex::ParmParse& pp)
{
    const char* const grid = "the flood grid is ERF's: geometry.prob_lo and geometry.prob_hi"
                             " (or prob_extent), geometry.is_periodic, amr.n_cell,"
                             " amr.max_grid_size, erf.flood.grid_ratio and erf.flood.anchor_level"
                             " set it";
    const struct { const char* key; const char* why; } keys[] = {
        {"n_cell", grid},
        {"prob_lo", grid},
        {"prob_hi", grid},
        {"periodic", grid},
        {"max_grid_size", grid},
        {"plot_file", "ERF writes the flood plotfiles: use erf.flood.plot_file"},
        {"plot_int", "ERF writes the flood plotfiles: use erf.flood.plot_int or"
                     " erf.flood.plot_per"},
        {"check_file", "ERF writes FLUME's state into its own checkpoints: use"
                       " erf.check_file"},
        {"check_int", "ERF writes FLUME's state into its own checkpoints: use erf.check_int"
                      " or erf.check_per"},
        {"restart", "FLUME restarts with ERF: use erf.restart"},
        {"stop_time", "ERF's stop_time ends the run"},
        {"max_step", "ERF's max_step ends the run"},
    };
    for (const auto& k : keys) {
        if (pp.contains(k.key)) {
            amrex::Abort(std::string("flume.") + k.key + " cannot be set when FLUME runs inside"
                         " ERF (erf.flood.engine = flume): " + k.why);
        }
    }
}

} // namespace

Inputs
read_inputs (const amrex::Geometry* host_grid)
{
    Inputs in;
    const amrex::ParmParse pp("flume");
    const char* const dir_name[2] = {"x", "y"};

    if (host_grid == nullptr) {
        read_grid(pp, in);
    } else {
        reject_host_keys(pp);
        const amrex::Box& domain = host_grid->Domain();
        for (int d = 0; d < 2; ++d) {
            in.n_cell[d] = domain.length(d);
            in.prob_lo[d] = host_grid->ProbLo(d);
            in.prob_hi[d] = host_grid->ProbHi(d);
            in.periodic[d] = host_grid->isPeriodic(d) ? 1 : 0;
        }
    }

    const long long int_max = std::numeric_limits<int>::max();

    // A key that needs another one is reported after the check for unknown
    // keys below: the other key may be there, misspelled. `needs` holds the
    // first such message.
    std::string needs;
    const auto defer = [&needs] (const std::string& msg) { if (needs.empty()) { needs = msg; } };

    // bc.segments and bc.<name>.side, .type, .range (and .file and
    // .interpolation with type = discharge; .level, or .file and
    // .interpolation, with type = stage; .slope with type = normal_depth;
    // .file with type = rating_curve): segments of the sides that are
    // not periodic, each with its own type. Checked here against
    // the grid: on a side that is not periodic, inside it, holding at least
    // one cell centre, not overlapping another segment.
    if (pp.contains("bc.segments")) {
        // AMReX's parser stops a key with no value, so there is at least one name.
        std::vector<std::string> names;
        pp.getarr("bc.segments", names);
        for (const auto& name : names) {
            check_name("bc.segments", name);
            for (const auto& s : in.bc_segments) {
                if (s.name == name) { amrex::Abort("flume.bc.segments lists " + name + " twice"); }
            }
            BoundarySegment seg;
            seg.name = name;
            const std::string key = "bc." + name + ".";

            // A segment without its side or type is reported after the check
            // for unknown keys (the key may be there, misspelled); its other
            // keys are marked as read so that they are not reported too.
            const bool has_side = pp.contains(key + "side");
            const bool has_type = pp.contains(key + "type");
            if (!has_side || !has_type) {
                defer(!has_side ? "flume." + key + "side is required: xlo, xhi, ylo or yhi"
                                : "flume." + key + "type is required: wall, outflow,"
                                  " zero_gradient, discharge, stage, normal_depth or"
                                  " rating_curve");
                for (const char* k : {"range", "file", "interpolation", "level", "slope"}) {
                    static_cast<void>(pp.contains(key + k));
                }
                continue;
            }
            require_count(pp, key + "side", 1);
            std::string side;
            pp.get(key + "side", side);
            if (side == "xlo") {
                seg.direction = 0; seg.high = 0;
            } else if (side == "xhi") {
                seg.direction = 0; seg.high = 1;
            } else if (side == "ylo") {
                seg.direction = 1; seg.high = 0;
            } else if (side == "yhi") {
                seg.direction = 1; seg.high = 1;
            } else {
                amrex::Abort("flume." + key + "side must be xlo, xhi, ylo or yhi; it is " + side);
            }

            require_count(pp, key + "type", 1);
            std::string type;
            pp.get(key + "type", type);
            if (type == "wall") {
                seg.type = BoundaryType::wall;
            } else if (type == "outflow") {
                seg.type = BoundaryType::outflow;
            } else if (type == "zero_gradient") {
                seg.type = BoundaryType::zero_gradient;
            } else if (type == "discharge") {
                seg.type = BoundaryType::discharge;
            } else if (type == "stage") {
                seg.type = BoundaryType::stage;
            } else if (type == "normal_depth") {
                seg.type = BoundaryType::normal_depth;
            } else if (type == "rating_curve") {
                seg.type = BoundaryType::rating_curve;
            } else {
                amrex::Abort("flume." + key + "type must be wall, outflow, zero_gradient,"
                             " discharge, stage, normal_depth or rating_curve; it is " + type);
            }

            // file and interpolation: the hydrograph of a discharge segment,
            // or the water level of a stage segment, which takes one value
            // (level) in place of the file. The file of a rating_curve
            // segment is its curve, which has no time in it.
            const bool inflow = seg.type == BoundaryType::discharge;
            const bool stage = seg.type == BoundaryType::stage;
            const bool normal = seg.type == BoundaryType::normal_depth;
            const bool rating = seg.type == BoundaryType::rating_curve;
            const bool file = query_file(pp, key + "file", seg.file,
                                         stage ? "a file of the water level (a time in s and a"
                                                 " surface elevation in m per line)"
                                         : rating ? "a rating curve file (a surface elevation in"
                                                    " m and a discharge in m3/s per line)"
                                                  : "a hydrograph file (a time in s and a discharge"
                                                    " in m3/s per line)");
            if (inflow && !file) {
                defer("flume." + key + "type = discharge needs flume." + key + "file: lines of a"
                      " time in s and a discharge in m3/s");
            }
            if (rating && !file) {
                defer("flume." + key + "type = rating_curve needs flume." + key + "file: lines of"
                      " a surface elevation in m and a discharge in m3/s");
            }
            if (!inflow && !stage && !rating && file) {
                defer("flume." + key + "file is read only with flume." + key
                      + "type = discharge, stage or rating_curve");
            }
            // slope: the slope of the friction line of a normal_depth
            // segment. The type is checked before the value, as for level.
            if (pp.contains(key + "slope") && !normal) {
                static_cast<void>(query_finite(pp, key + "slope", seg.slope));
                defer("flume." + key + "slope is read only with flume." + key
                      + "type = normal_depth");
            } else if (query_finite(pp, key + "slope", seg.slope)) {
                if (!(seg.slope > 0.0 && seg.slope <= normal_depth_slope_max)) {
                    amrex::Abort("flume." + key + "slope must be above 0 and at most 1; it is "
                                 + all_digits(seg.slope));
                }
            } else if (normal) {
                defer("flume." + key + "type = normal_depth needs flume." + key + "slope: the"
                      " slope of the friction line at the side, above 0 and at most 1");
            }
            // level: the surface elevation of a stage segment, of either
            // sign, when it does not change in time.
            const bool level = query_finite(pp, key + "level", seg.level);
            if (level && stage && !(std::abs(seg.level) <= stage_level_max)) {
                amrex::Abort("flume." + key + "level must be from -1e5 to 1e5 m; it is "
                             + all_digits(seg.level));
            }
            if (level && !stage) {
                defer("flume." + key + "level is read only with flume." + key + "type = stage");
            }
            if (stage && level && file) {
                defer("flume." + key + "level and flume." + key + "file are both given: a stage"
                      " segment takes one of them, a surface elevation in m or a file of it");
            }
            if (stage && !level && !file) {
                defer("flume." + key + "type = stage needs flume." + key + "level, a surface"
                      " elevation in m, or flume." + key + "file: lines of a time in s and a"
                      " surface elevation in m");
            }
            // The type is checked before the value: on another type the
            // key itself is the fault, whatever its value.
            if (pp.contains(key + "interpolation") && !inflow && !stage) {
                defer("flume." + key + "interpolation is read only with flume." + key
                      + "type = discharge or stage");
            } else if (pp.contains(key + "interpolation") && stage && !file) {
                defer("flume." + key + "interpolation is read only with flume." + key
                      + "file: flume." + key + "level does not change in time");
            } else if (pp.contains(key + "interpolation")) {
                read_interpolation(pp, key + "interpolation", seg.interpolation);
            }

            const int d = seg.direction;
            const int t = 1 - d;
            if (in.periodic[d] == 1) {
                amrex::Abort("flume." + key + "side is " + side + ", but flume.periodic is 1 in "
                             + dir_name[d] + ": a periodic side has no boundary to set");
            }
            const amrex::Real lo = in.prob_lo[t];
            const amrex::Real hi = in.prob_hi[t];
            amrex::Real r_lo = lo;
            amrex::Real r_hi = hi;
            if (pp.contains(key + "range")) {
                const int have = pp.countval(key + "range");
                if (have != 2) {
                    amrex::Abort("flume." + key + "range needs exactly 2 values (from and to, in "
                                 + dir_name[t] + "); it has " + std::to_string(have));
                }
                amrex::Vector<amrex::Real> r;
                pp.getarr(key + "range", r);
                r_lo = r[0];
                r_hi = r[1];
                if (!std::isfinite(r_lo) || !std::isfinite(r_hi)) {
                    std::string msg = "flume." + key + "range must be finite; it is ";
                    msg += all_digits(r_lo);
                    msg += " ";
                    msg += all_digits(r_hi);
                    amrex::Abort(msg);
                }
                if (!(r_lo < r_hi && r_lo >= lo && r_hi <= hi)) {
                    std::string msg = "flume." + key + "range must be two coordinates along the side,"
                                      " in ";
                    msg += dir_name[t];
                    msg += ", the first below the second, both from ";
                    msg += all_digits(lo);
                    msg += " to ";
                    msg += all_digits(hi);
                    msg += " (flume.prob_lo and flume.prob_hi); it is ";
                    msg += all_digits(r_lo);
                    msg += " ";
                    msg += all_digits(r_hi);
                    amrex::Abort(msg);
                }
            }
            // The cells whose centre is at r_lo or above and below r_hi, with
            // the centres computed as the plotfile and the kernels place them.
            const int n = in.n_cell[t];
            const amrex::Real dx = (hi - lo) / static_cast<amrex::Real>(n);
            auto centre = [&] (long long j) {
                return lo + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx;
            };
            // The first cell whose centre is at x or above (n if none): a
            // guess from the division, moved to the exact answer.
            auto first_at_or_above = [&] (amrex::Real x) {
                long long j = static_cast<long long>(std::ceil((x - lo) / dx - amrex::Real(0.5)));
                j = std::clamp(j, 0LL, static_cast<long long>(n));
                while (j > 0 && centre(j - 1) >= x) { --j; }
                while (j < n && centre(j) < x) { ++j; }
                return static_cast<int>(j);
            };
            // An end at the side's own end is its end cell, exactly: in single
            // precision the last centre of a long side can round up to hi.
            const int first = (r_lo == lo) ? 0 : first_at_or_above(r_lo);
            const int last = (r_hi == hi) ? n - 1 : first_at_or_above(r_hi) - 1;
            if (last < first) {
                std::string msg = "flume." + key + "range holds no cell centre: a segment takes the"
                                  " cells whose centre is at the first coordinate or above and below"
                                  " the second; it is ";
                msg += all_digits(r_lo);
                msg += " ";
                msg += all_digits(r_hi);
                amrex::Abort(msg);
            }
            seg.cell_lo = first;
            seg.cell_hi = last;
            for (const auto& s : in.bc_segments) {
                if (s.direction == d && s.high == seg.high && s.cell_lo <= last
                    && first <= s.cell_hi) {
                    amrex::Abort("flume.bc." + s.name + " and flume.bc." + name
                                 + " overlap on side " + side + ": a boundary cell can belong to"
                                 " one segment only");
                }
            }
            in.bc_segments.push_back(seg);
        }
    }

    // max_grid_size: optional, one integer in [1, INT_MAX]
    query_int(pp, "max_grid_size", 1, int_max, in.max_grid_size);

    // plot_file: optional, one string, not empty
    if (pp.contains("plot_file")) {
        require_count(pp, "plot_file", 1);
        pp.get("plot_file", in.plot_file);
        if (in.plot_file.empty()) {
            amrex::Abort("flume.plot_file must not be empty");
        }
    }

    // plot_int: optional, one integer in [0, INT_MAX]
    query_int(pp, "plot_int", 0, int_max, in.plot_int);

    // log_int: optional, one integer in [0, INT_MAX]
    query_int(pp, "log_int", 0, int_max, in.log_int);

    // check_file: optional, one string, not empty
    if (pp.contains("check_file")) {
        require_count(pp, "check_file", 1);
        pp.get("check_file", in.check_file);
        if (in.check_file.empty()) {
            amrex::Abort("flume.check_file must not be empty");
        }
    }

    // check_int: optional, one integer in [0, INT_MAX]
    query_int(pp, "check_int", 0, int_max, in.check_int);
    if (pp.contains("check_file") && in.check_int == 0) {
        defer("flume.check_file needs flume.check_int > 0: no checkpoint is written");
    }
    if (in.check_int > 0 && in.check_file == in.plot_file) {
        amrex::Abort("flume.check_file and flume.plot_file are both '" + in.check_file
                     + "': they must differ, or a checkpoint takes the name of the plotfile"
                       " of its step");
    }

    // restart: optional, one string, not empty
    if (pp.contains("restart")) {
        require_count(pp, "restart", 1);
        pp.get("restart", in.restart);
        if (in.restart.empty()) {
            amrex::Abort("flume.restart must not be empty");
        }
    }

    // stop_time: optional, one finite real >= 0
    {
        double v = 0.0;
        if (query_finite(pp, "stop_time", v)) {
            if (v < 0.0) {
                amrex::Abort("flume.stop_time must be >= 0; it is " + all_digits(v));
            }
            in.stop_time = v;
        }
    }

    // max_step: optional, one integer in [0, INT_MAX]
    {
        int v = 0;
        if (query_int(pp, "max_step", 0, int_max, v)) { in.max_step = v; }
    }

    // max_dt: optional, one finite real > 0
    {
        double v = 0.0;
        if (query_finite(pp, "max_dt", v)) {
            if (!(v > 0.0)) {
                amrex::Abort("flume.max_dt must be > 0; it is " + all_digits(v));
            }
            in.max_dt = v;
        }
    }

    // cfl: optional, one real in (0, 1]
    query_finite(pp, "cfl", in.cfl);
    if (!(in.cfl > amrex::Real(0.0) && in.cfl <= amrex::Real(1.0))) {
        amrex::Abort("flume.cfl must be > 0 and <= 1; it is " + all_digits(in.cfl));
    }

    // order: optional, one integer, 1 or 2
    query_int(pp, "order", 1, 2, in.order);
    // At second order a side of a cell holds up to 1.5 times its depth, and
    // the scheme loses its order above half the first-order bound.
    if (in.order == 2 && !(in.cfl <= amrex::Real(0.5))) {
        amrex::Abort("flume.cfl must be <= 0.5 with flume.order = 2; it is " + all_digits(in.cfl));
    }
    // A stage, normal_depth or rating_curve segment writes the ghost cells
    // of its side after the sides are filled. With fewer cells across the
    // side than ghost layers, a wall on the far side mirrors those ghost
    // cells before they are written, and water would pass the wall
    // uncounted.
    for (const auto& seg : in.bc_segments) {
        const char* const written = (seg.type == BoundaryType::stage) ? "stage"
            : (seg.type == BoundaryType::normal_depth) ? "normal_depth"
            : (seg.type == BoundaryType::rating_curve) ? "rating_curve" : nullptr;
        if (written != nullptr && in.n_cell[seg.direction] < in.order) {
            amrex::Abort("flume.bc." + seg.name + ".type = " + written + " needs at least "
                         + std::to_string(in.order) + " cells across its side with flume.order = "
                         + std::to_string(in.order) + "; flume.n_cell is "
                         + std::to_string(in.n_cell[seg.direction]) + " in "
                         + (seg.direction == 0 ? "x" : "y"));
        }
    }

    // gravity: optional, one finite real > 0
    query_finite(pp, "gravity", in.gravity);
    if (!(in.gravity > amrex::Real(0.0))) {
        amrex::Abort("flume.gravity must be > 0; it is " + all_digits(in.gravity));
    }

    // dry_depth: optional, one finite real >= 0
    query_finite(pp, "dry_depth", in.dry_depth);
    if (!(in.dry_depth >= amrex::Real(0.0))) {
        amrex::Abort("flume.dry_depth must be >= 0; it is " + all_digits(in.dry_depth));
    }

    // wet_bed_slope, sources_in_stages: optional, 0 or 1; they act at
    // second order only
    if (query_int(pp, "wet_bed_slope", 0, 1, in.wet_bed_slope) && in.order != 2) {
        amrex::Abort("flume.wet_bed_slope acts at second order only: it needs flume.order = 2");
    }
    if (query_int(pp, "sources_in_stages", 0, 1, in.sources_in_stages) && in.order != 2) {
        amrex::Abort("flume.sources_in_stages acts at second order only: it needs"
                     " flume.order = 2");
    }

    // subcell_reconstruction: optional, 0 or 1; it acts at first order only
    if (query_int(pp, "subcell_reconstruction", 0, 1, in.subcell_reconstruction)
        && in.order != 1) {
        amrex::Abort("flume.subcell_reconstruction acts at first order only: it needs"
                     " flume.order = 1");
    }

    // bc.extrapolate_bed: optional, 0 or 1
    query_int(pp, "bc.extrapolate_bed", 0, 1, in.bc_extrapolate_bed);

    // skip_dry_cells: optional, 0 or 1
    query_int(pp, "skip_dry_cells", 0, 1, in.skip_dry_cells);

    // flood_maps: optional, 0 or 1; flood_maps.arrival_depth: optional,
    // finite, >= dry_depth (a shallower cell is dry, with speed 0), needs
    // flood_maps = 1, default dry_depth
    query_int(pp, "flood_maps", 0, 1, in.flood_maps);
    in.arrival_depth = in.dry_depth;
    if (query_finite(pp, "flood_maps.arrival_depth", in.arrival_depth)) {
        if (!(in.arrival_depth >= in.dry_depth)) {
            amrex::Abort("flume.flood_maps.arrival_depth must be >= flume.dry_depth ("
                         + all_digits(in.dry_depth) + "); it is " + all_digits(in.arrival_depth));
        }
        if (in.flood_maps != 1) {
            defer("flume.flood_maps.arrival_depth needs flume.flood_maps = 1");
        }
    }

    // gauges.names and gauges.<name>.location: points inside the domain
    // (on its edge too), each with a name of letters, digits and _.
    if (pp.contains("gauges.names")) {
        std::vector<std::string> names;
        pp.getarr("gauges.names", names);
        for (const auto& name : names) {
            check_name("gauges.names", name);
            for (const auto& g : in.gauges) {
                if (g.name == name) { amrex::Abort("flume.gauges.names lists " + name + " twice"); }
                if (lower(g.name) == lower(name)) {
                    amrex::Abort("flume.gauges.names lists " + g.name + " and " + name
                                 + ", which differ only in case: their files gauge_<name>.txt"
                                   " are one file on a case-insensitive file system");
                }
            }
            GaugePoint g;
            g.name = name;
            // Read before the location, so that a gauge without one is
            // reported for that alone, not also for an unknown level key.
            amrex::Real level = amrex::Real(0.0);
            if (query_finite(pp, "gauges." + name + ".critical_elevation", level)) {
                g.critical_elevation = level;
            }
            const std::string key = "gauges." + name + ".location";
            if (!query_finite_pair(pp, key, g.location)) {
                defer("flume.gauges.names lists " + name + ", which needs flume." + key
                      + ": the x and y of the point, m");
                continue;
            }
            check_inside(in, key, g.location);
            in.gauges.push_back(g);
        }
        if (in.log_int == 0) {
            defer("flume.gauges.names needs flume.log_int > 0: the gauges are written with the"
                  " water-balance log");
        }
    }

    // drains.names and drains.<name>.*: inlets inside the domain (on its edge
    // too), each with a name of letters, digits and _.
    if (pp.contains("drains.names")) {
        std::vector<std::string> names;
        pp.getarr("drains.names", names);
        double area_cell = 1.0;
        for (int d = 0; d < 2; ++d) {
            area_cell *= (static_cast<double>(in.prob_hi[d]) - static_cast<double>(in.prob_lo[d]))
                         / static_cast<double>(in.n_cell[d]);
        }
        for (const auto& name : names) {
            check_name("drains.names", name);
            for (const auto& d : in.drains) {
                if (d.name == name) { amrex::Abort("flume.drains.names lists " + name + " twice"); }
            }
            DrainInlet d;
            d.name = name;
            const std::string key = "drains." + name + ".";
            bool complete = true;
            // type: weir_orifice (default) or approach_flow
            if (pp.contains(key + "type")) {
                require_count(pp, key + "type", 1);
                std::string v;
                pp.get(key + "type", v);
                if (v == "weir_orifice") {
                    d.type = DrainType::weir_orifice;
                } else if (v == "approach_flow") {
                    d.type = DrainType::approach_flow;
                } else {
                    amrex::Abort("flume." + key + "type must be weir_orifice or approach_flow;"
                                 " it is " + v);
                }
            }
            const bool approach = (d.type == DrainType::approach_flow);
            const std::string type_name = approach ? "approach_flow" : "weir_orifice";
            // location or file: exactly one
            const bool has_location = query_finite_pair(pp, key + "location", d.location);
            const bool has_file = query_file(pp, key + "file", d.file,
                                             "a file of inlet locations (an x and a y in m per"
                                             " line)");
            if (has_location && has_file) {
                defer("flume." + key + "location and flume." + key + "file are both given: an"
                      " inlet takes one of the two");
                complete = false;
            } else if (!has_location && !has_file) {
                defer("flume.drains.names lists " + name + ", which needs flume." + key
                      + "location: the x and y of the inlet, m (or flume." + key
                      + "file: lines of an x and a y in m, one inlet each)");
                complete = false;
            } else if (has_location) {
                check_inside(in, key + "location", d.location);
            }
            if (!query_finite(pp, key + "area", d.area)) {
                defer("flume.drains.names lists " + name + ", which needs flume." + key
                      + (d.type == DrainType::approach_flow
                             ? "area: the area of the grate of the inlet, m2"
                             : "area: the open area of the inlet, m2"));
                complete = false;
            } else if (!(d.area > amrex::Real(0.0)
                         && static_cast<double>(d.area) <= area_cell)) {
                amrex::Abort("flume." + key + "area must be > 0 and <= the area of a cell ("
                             + all_digits(area_cell) + " m2); it is " + all_digits(d.area));
            }
            // The keys of the other law are faults, whatever their values.
            const auto other_law = [&] (const char* k, const char* law) {
                if (pp.contains(key + k)) {
                    defer("flume." + key + k + " is read only with flume." + key + "type = "
                          + law + "; the type is " + type_name);
                    return true;
                }
                return false;
            };
            if (approach) {
                for (const char* k : {"perimeter", "weir_coefficient", "orifice_coefficient"}) {
                    if (other_law(k, "weir_orifice")) { complete = false; }
                }
                if (query_finite(pp, key + "coefficient", d.coefficient)
                    && !(d.coefficient > amrex::Real(0.0))) {
                    amrex::Abort("flume." + key + "coefficient must be > 0; it is "
                                 + all_digits(d.coefficient));
                }
                if (query_finite(pp, key + "froude_exponent", d.froude_exponent)
                    && !(d.froude_exponent >= amrex::Real(-1.0)
                         && d.froude_exponent <= amrex::Real(0.0))) {
                    amrex::Abort("flume." + key + "froude_exponent must be >= -1 and <= 0; it is "
                                 + all_digits(d.froude_exponent));
                }
            } else {
                for (const char* k : {"coefficient", "froude_exponent"}) {
                    if (other_law(k, "approach_flow")) { complete = false; }
                }
                if (!query_finite(pp, key + "perimeter", d.perimeter)) {
                    defer("flume.drains.names lists " + name + ", which needs flume." + key
                          + "perimeter: the weir length of the inlet, m");
                    complete = false;
                } else if (!(d.perimeter > amrex::Real(0.0))) {
                    amrex::Abort("flume." + key + "perimeter must be > 0; it is "
                                 + all_digits(d.perimeter));
                }
                if (query_finite(pp, key + "weir_coefficient", d.weir_coefficient)
                    && !(d.weir_coefficient > amrex::Real(0.0))) {
                    amrex::Abort("flume." + key + "weir_coefficient must be > 0; it is "
                                 + all_digits(d.weir_coefficient));
                }
                if (query_finite(pp, key + "orifice_coefficient", d.orifice_coefficient)
                    && !(d.orifice_coefficient > amrex::Real(0.0)
                         && d.orifice_coefficient <= amrex::Real(1.0))) {
                    amrex::Abort("flume." + key + "orifice_coefficient must be > 0 and <= 1; it is "
                                 + all_digits(d.orifice_coefficient));
                }
            }
            // node: the node of the drainage network that takes the water
            if (pp.contains(key + "node")) {
                require_count(pp, key + "node", 1);
                pp.get(key + "node", d.node);
                if (d.node.empty()) {
                    amrex::Abort("flume." + key + "node must not be empty: the name of a node in"
                                 " flume.sewer.nodes_file");
                }
            }
            if (complete) { in.drains.push_back(d); }
        }
    }

    // sewer.*: the drainage network, run by EPA SWMM 5.2 (FLUME_Sewer.H).
    {
        const bool has_inp = query_file(pp, "sewer.inp_file", in.sewer_inp_file,
                                        "a SWMM input file");
        const bool has_nodes = query_file(pp, "sewer.nodes_file", in.sewer_nodes_file,
                                          "a file of nodes (a node name, an x and a y in m per"
                                          " line)");
        query_file(pp, "sewer.report_file", in.sewer_report_file, "the SWMM report file");
        query_file(pp, "sewer.output_file", in.sewer_output_file, "the SWMM output file");
        // exchange: overflow (the default) or head (FLUME_Sewer.H).
        if (pp.contains("sewer.exchange")) {
            require_count(pp, "sewer.exchange", 1);
            std::string v;
            pp.get("sewer.exchange", v);
            if (v == "overflow") {
                in.sewer_exchange = SewerExchange::overflow;
            } else if (v == "head") {
                in.sewer_exchange = SewerExchange::head;
            } else {
                amrex::Abort("flume.sewer.exchange must be overflow or head; it is " + v);
            }
        }
        if (has_inp) {
#ifndef FLUME_WITH_SWMM
            amrex::Abort("flume.sewer.inp_file is given, but this build of FLUME has no"
                         " drainage network: configure it with -DFLUME_WITH_SWMM=ON (and run"
                         " git submodule update --init Submodules/SWMM)");
#endif
            if (!has_nodes) {
                defer("flume.sewer.inp_file needs flume.sewer.nodes_file: lines of a node name,"
                      " an x and a y in m, the surface cell of each node that takes the water"
                      " of an inlet or returns its overflow");
            }
            // The files by their paths with ".", ".." and links resolved
            // (./pipe.inp is pipe.inp): SWMM writes the report and output.
            const std::string* const files[4] = {&in.sewer_inp_file, &in.sewer_nodes_file,
                                                 &in.sewer_report_file, &in.sewer_output_file};
            const char* const keys[4] = {"inp_file", "nodes_file", "report_file", "output_file"};
            std::filesystem::path paths[4];
            for (int a = 0; a < 4; ++a) {
                std::error_code ec;
                paths[a] = std::filesystem::weakly_canonical(
                    std::filesystem::absolute(*files[a], ec), ec);
                if (ec) { paths[a] = std::filesystem::path(*files[a]).lexically_normal(); }
            }
            for (int a = 0; a < 4; ++a) {
                for (int b = a + 1; b < 4; ++b) {
                    if (files[a]->empty() || files[b]->empty()) { continue; }
                    if (paths[a] == paths[b]) {
                        amrex::Abort(std::string("flume.sewer.") + keys[a] + " and flume.sewer."
                                     + keys[b] + " name one file, " + *files[a]
                                     + (b >= 2 ? ": SWMM would write over it"
                                               : ": they are two files of their own"));
                    }
                }
            }
            // With head an outfall of the nodes file also couples the
            // network (FLUME_Sewer.cpp checks that one does when no inlet
            // names a node).
            bool any_node = false;
            for (const auto& d : in.drains) { any_node = any_node || !d.node.empty(); }
            if (!any_node && in.sewer_exchange != SewerExchange::head) {
                defer("flume.sewer.inp_file is given, but no inlet names a node: set"
                      " flume.drains.<name>.node for the inlets that drain into the network");
            }
        } else {
            for (const char* k : {"nodes_file", "report_file", "output_file", "exchange"}) {
                if (pp.contains(std::string("sewer.") + k)) {
                    defer(std::string("flume.sewer.") + k + " is read only with"
                          " flume.sewer.inp_file");
                }
            }
            for (const auto& d : in.drains) {
                if (!d.node.empty()) {
                    defer("flume.drains." + d.name + ".node is read only with"
                          " flume.sewer.inp_file: the drainage network");
                }
            }
        }
    }

    // inflows.names and inflows.<name>.*: points or lines inside the domain
    // (on its edge too), each with a name of letters, digits and _, and a
    // hydrograph file.
    if (pp.contains("inflows.names")) {
        std::vector<std::string> names;
        pp.getarr("inflows.names", names);
        for (const auto& name : names) {
            check_name("inflows.names", name);
            for (const auto& f : in.inflows) {
                if (f.name == name) { amrex::Abort("flume.inflows.names lists " + name + " twice"); }
                if (lower(f.name) == lower(name)) {
                    amrex::Abort("flume.inflows.names lists " + f.name + " and " + name
                                 + ", which differ only in case: their checkpoint files"
                                   " inflow_<name>_carry are one file on a case-insensitive"
                                   " file system");
                }
            }
            InflowSpec f;
            f.name = name;
            const std::string key = "inflows." + name + ".";
            bool complete = true;
            const bool point = pp.contains(key + "location");
            const bool line = pp.contains(key + "line");
            if (point && line) {
                amrex::Abort("flume." + key + "location and flume." + key + "line cannot both be"
                             " given: an inflow is a point or a line");
            }
            // Each coordinate inside the domain, in x (even index) or y.
            const auto inside = [&] (const std::string& k, int n) {
                for (int c = 0; c < n; ++c) { check_inside(in, k, c % 2, f.coords[c]); }
            };
            if (point) {
                amrex::Array<amrex::Real, 2> xy{{amrex::Real(0.0), amrex::Real(0.0)}};
                query_finite_pair(pp, key + "location", xy);
                f.coords[0] = xy[0];
                f.coords[1] = xy[1];
                inside(key + "location", 2);
            } else if (line) {
                require_count(pp, key + "line", 4);
                amrex::Vector<amrex::Real> v;
                pp.getarr(key + "line", v);
                for (int c = 0; c < 4; ++c) {
                    if (!std::isfinite(v[c])) {
                        amrex::Abort("flume." + key + "line must be finite: x0 y0 x1 y1, m");
                    }
                    f.coords[c] = v[c];
                }
                inside(key + "line", 4);
                if (f.coords[0] == f.coords[2] && f.coords[1] == f.coords[3]) {
                    amrex::Abort("flume." + key + "line has both ends at the same point: use"
                                 " flume." + key + "location for a point");
                }
                f.line = true;
            } else {
                defer("flume.inflows.names lists " + name + ", which needs flume." + key
                      + "location (x y of a point, m) or flume." + key
                      + "line (x0 y0 x1 y1 of a line, m)");
                complete = false;
            }
            if (!query_file(pp, key + "file", f.file,
                            "a hydrograph file (a time in s and a discharge in m3/s per line)")) {
                defer("flume.inflows.names lists " + name + ", which needs flume." + key
                      + "file: lines of a time in s and a discharge in m3/s");
                complete = false;
            }
            if (pp.contains(key + "interpolation")) {
                read_interpolation(pp, key + "interpolation", f.interpolation);
            }
            if (complete) { in.inflows.push_back(f); }
        }
    }

    // pumps.names and pumps.<name>.*: an intake and optionally an outlet
    // inside the domain (on its edge too), a fixed rate or a curve file, and
    // optionally the levels that switch the pump on and off.
    if (pp.contains("pumps.names")) {
        std::vector<std::string> names;
        pp.getarr("pumps.names", names);
        for (const auto& name : names) {
            check_name("pumps.names", name);
            // Names that differ only in case are two pumps: a pump writes no
            // file of its own.
            for (const auto& f : in.pumps) {
                if (f.name == name) { amrex::Abort("flume.pumps.names lists " + name + " twice"); }
            }
            // pump_<name>_return is the source of the column returned_<name>.
            const std::string tail = "_return";
            if (ends_with(name, tail)) {
                amrex::Abort("flume.pumps.names: a name must not end in _return (the source"
                             " pump_<name>_return holds the returned water of pump <name>); it"
                             " is \"" + name + "\"");
            }
            PumpSpec p;
            p.name = name;
            const std::string key = "pumps." + name + ".";
            bool complete = true;
            if (query_finite_pair(pp, key + "intake", p.intake)) {
                check_inside(in, key + "intake", p.intake);
            } else {
                defer("flume.pumps.names lists " + name + ", which needs flume." + key
                      + "intake (x y of the point the pump takes water from, m)");
                complete = false;
            }
            p.has_outlet = query_finite_pair(pp, key + "outlet", p.outlet);
            if (p.has_outlet) { check_inside(in, key + "outlet", p.outlet); }
            const bool fixed = query_finite(pp, key + "rate", p.rate);
            const bool curve = query_file(pp, key + "file", p.file,
                                          "a pump curve file (a level difference in m and a"
                                          " discharge in m3/s per line)");
            if (fixed && curve) {
                amrex::Abort("flume." + key + "rate and flume." + key + "file cannot both be"
                             " given: a pump has a fixed rate or a curve");
            }
            if (fixed && !(p.rate >= amrex::Real(0.0))) {
                amrex::Abort("flume." + key + "rate must be >= 0 (m3/s); it is "
                             + all_digits(p.rate));
            }
            if (curve && !p.has_outlet) {
                amrex::Abort("flume." + key + "file gives the discharge against the level"
                             " difference between the outlet and the intake, so it needs flume."
                             + key + "outlet; a pump that takes water out of the domain has a"
                             " fixed rate (flume." + key + "rate)");
            }
            if (!fixed && !curve) {
                defer("flume.pumps.names lists " + name + ", which needs flume." + key
                      + "rate (m3/s) or flume." + key
                      + "file (lines of a level difference in m and a discharge in m3/s)");
                complete = false;
            }
            const bool on = query_finite(pp, key + "on_level", p.on_level);
            const bool off = query_finite(pp, key + "off_level", p.off_level);
            if (on != off) {
                amrex::Abort("flume." + key + "on_level and flume." + key + "off_level must be"
                             " given together (surface elevations at the intake, m); only flume."
                             + key + (on ? "on_level" : "off_level") + " is given");
            }
            if (on && !(p.off_level < p.on_level)) {
                amrex::Abort("flume." + key + "off_level must be below flume." + key
                             + "on_level; they are " + all_digits(p.off_level) + " and "
                             + all_digits(p.on_level));
            }
            p.switched = on;
            // outage: pairs of a start and an end time, s, strictly
            // increasing, over which the pump moves no water.
            if (pp.contains(key + "outage")) {
                const int have = pp.countval(key + "outage");
                if (have < 2 || have % 2 != 0) {
                    amrex::Abort("flume." + key + "outage needs pairs of a start and an end time"
                                 " (s): an even number of values, at least 2; it has "
                                 + std::to_string(have));
                }
                amrex::Vector<double> t;
                pp.getarr(key + "outage", t);
                for (int n = 0; n < have; ++n) {
                    if (!std::isfinite(t[n])) {
                        amrex::Abort("flume." + key + "outage must be finite; value "
                                     + std::to_string(n + 1) + " is " + all_digits(t[n]));
                    }
                    if (!(t[n] >= 0.0)) {
                        amrex::Abort("flume." + key + "outage must be >= 0 (s); value "
                                     + std::to_string(n + 1) + " is " + all_digits(t[n]));
                    }
                    if (n > 0 && !(t[n] > t[n - 1])) {
                        amrex::Abort("flume." + key + "outage must be strictly increasing (a"
                                     " start before its end, and a span after the one"
                                     " before); value " + std::to_string(n + 1) + " is "
                                     + all_digits(t[n]) + ", after " + all_digits(t[n - 1]));
                    }
                }
                p.outage.assign(t.begin(), t.end());
            }
            if (complete) { in.pumps.push_back(p); }
        }
    }

    // culverts.names and culverts.<name>.*: two ends inside the domain (on
    // its edge too), a barrel (width and height), the elevation of its floor
    // and a discharge coefficient, all required; a flap gate, optional.
    if (pp.contains("culverts.names")) {
        std::vector<std::string> names;
        pp.getarr("culverts.names", names);
        for (const auto& name : names) {
            check_name("culverts.names", name);
            for (const auto& f : in.culverts) {
                if (f.name == name) {
                    amrex::Abort("flume.culverts.names lists " + name + " twice");
                }
            }
            // culvert_<name>_end1 and culvert_<name>_end2 are the columns of the
            // two ends, and culvert_<name>_end2 is the source of the second.
            for (const std::string tail : {"_end1", "_end2"}) {
                if (ends_with(name, tail)) {
                    amrex::Abort("flume.culverts.names: a name must not end in " + tail
                                 + " (culvert_<name>" + tail + " is the column of an end of"
                                 " culvert <name>); it is \"" + name + "\"");
                }
            }
            CulvertSpec c;
            c.name = name;
            const std::string key = "culverts." + name + ".";
            bool complete = true;
            const auto end = [&] (const std::string& k, amrex::Array<amrex::Real, 2>& xy) {
                if (!query_finite_pair(pp, key + k, xy)) {
                    defer("flume.culverts.names lists " + name + ", which needs flume." + key + k
                          + " (x y of one end of the culvert, m)");
                    complete = false;
                    return;
                }
                check_inside(in, key + k, xy);
            };
            end("end1", c.end1);
            end("end2", c.end2);
            // A size of the barrel, m: required, finite, above 0.
            const auto size = [&] (const std::string& k, amrex::Real& v) {
                if (!query_finite(pp, key + k, v)) {
                    defer("flume.culverts.names lists " + name + ", which needs flume." + key + k
                          + " (the " + k + " of the barrel, m)");
                    complete = false;
                } else if (!(v > amrex::Real(0.0))) {
                    amrex::Abort("flume." + key + k + " must be > 0 (m); it is " + all_digits(v));
                }
            };
            size("width", c.width);
            size("height", c.height);
            if (!query_finite(pp, key + "invert", c.invert)) {
                defer("flume.culverts.names lists " + name + ", which needs flume." + key
                      + "invert (the elevation of the floor of the barrel, m)");
                complete = false;
            }
            if (!query_finite(pp, key + "discharge_coefficient", c.coefficient)) {
                defer("flume.culverts.names lists " + name + ", which needs flume." + key
                      + "discharge_coefficient (above 0 and at most 1; it has no default)");
                complete = false;
            } else if (!(c.coefficient > amrex::Real(0.0) && c.coefficient <= amrex::Real(1.0))) {
                amrex::Abort("flume." + key + "discharge_coefficient must be > 0 and <= 1; it is "
                             + all_digits(c.coefficient));
            }
            // flap_gate: 0 (both ways, the default) or 1 (end1 to end2 only).
            query_int(pp, key + "flap_gate", 0, 1, c.flap_gate);
            if (complete) { in.culverts.push_back(c); }
        }
    }

    // weirs.names and weirs.<name>.*: two points inside the domain (on its
    // edge too) that share x or y, a crest elevation (crest, or a table in
    // crest_file with interpolation, default linear) and a discharge
    // coefficient, none with a default; an optional breach (breach.*).
    if (pp.contains("weirs.names")) {
        std::vector<std::string> names;
        pp.getarr("weirs.names", names);
        for (const auto& name : names) {
            check_name("weirs.names", name);
            // Names that differ only in case are two weirs: a weir writes no
            // file of its own.
            for (const auto& f : in.weirs) {
                if (f.name == name) { amrex::Abort("flume.weirs.names lists " + name + " twice"); }
            }
            // weir_<name>_lo and weir_<name>_hi are the two sources of weir
            // <name>.
            for (const std::string tail : {"_lo", "_hi"}) {
                if (ends_with(name, tail)) {
                    amrex::Abort("flume.weirs.names: a name must not end in _lo or _hi (the"
                                 " sources weir_<name>_lo and weir_<name>_hi hold the two sides"
                                 " of weir <name>); it is \"" + name + "\"");
                }
            }
            WeirSpec w;
            w.name = name;
            const std::string key = "weirs." + name + ".";
            bool complete = true;
            const bool has_start = query_finite_pair(pp, key + "start", w.start);
            if (has_start) {
                check_inside(in, key + "start", w.start);
            } else {
                defer("flume.weirs.names lists " + name + ", which needs flume." + key
                      + "start (x y of one end of the weir, m)");
                complete = false;
            }
            const bool has_end = query_finite_pair(pp, key + "end", w.end);
            if (has_end) {
                check_inside(in, key + "end", w.end);
            } else {
                defer("flume.weirs.names lists " + name + ", which needs flume." + key
                      + "end (x y of the other end of the weir, m)");
                complete = false;
            }
            if (has_start && has_end) {
                const bool same_x = w.start[0] == w.end[0];
                const bool same_y = w.start[1] == w.end[1];
                if (same_x && same_y) {
                    amrex::Abort("flume." + key + "start and flume." + key + "end are the same"
                                 " point, (" + all_digits(w.start[0]) + ", "
                                 + all_digits(w.start[1]) + "): a weir has a length");
                }
                if (!same_x && !same_y) {
                    amrex::Abort("flume." + key + "start and flume." + key + "end must share x"
                                 " or y: a weir runs along the cell faces, along x or along y;"
                                 " they are (" + all_digits(w.start[0]) + ", "
                                 + all_digits(w.start[1]) + ") and (" + all_digits(w.end[0])
                                 + ", " + all_digits(w.end[1]) + ")");
                }
            }
            // crest, or crest_file and interpolation: the elevation of the
            // crest, fixed or from a table in time.
            const bool has_crest = query_finite(pp, key + "crest", w.crest);
            const bool has_crest_file =
                query_file(pp, key + "crest_file", w.crest_file,
                           "a crest table (a time in s and a crest elevation in m per line)");
            if (has_crest && has_crest_file) {
                amrex::Abort("flume." + key + "crest and flume." + key + "crest_file cannot both"
                             " be given: one gives a fixed crest, the other a crest in time");
            }
            if (!has_crest && !has_crest_file) {
                defer("flume.weirs.names lists " + name + ", which needs flume." + key
                      + "crest (the elevation of the crest, m) or flume." + key
                      + "crest_file (lines of a time in s and a crest elevation in m)");
                complete = false;
            }
            // interpolation: read only with crest_file, which is checked
            // first (the key may be misplaced, not only its value wrong).
            if (pp.contains(key + "interpolation") && !has_crest_file) {
                defer("flume." + key + "interpolation is read only with flume." + key
                      + "crest_file");
            } else if (pp.contains(key + "interpolation")) {
                read_interpolation(pp, key + "interpolation", w.interpolation);
            }
            if (query_finite(pp, key + "discharge_coefficient", w.coefficient)) {
                if (!(w.coefficient > amrex::Real(0.0))
                    || static_cast<double>(w.coefficient) > weir_coefficient_max) {
                    amrex::Abort("flume." + key + "discharge_coefficient must be above 0 and at"
                                 " most " + all_digits(weir_coefficient_max) + "; it is "
                                 + all_digits(w.coefficient));
                }
            } else {
                defer("flume.weirs.names lists " + name + ", which needs flume." + key
                      + "discharge_coefficient (above 0, at most "
                      + all_digits(weir_coefficient_max) + ")");
                complete = false;
            }
            // breach.time or breach.trigger_head, with breach.base and
            // breach.duration: the fixed crest falls to the base.
            {
                const std::string bk = key + "breach.";
                double b_time = 0.0;
                amrex::Real b_head = amrex::Real(0.0);
                const bool has_time = query_finite(pp, bk + "time", b_time);
                const bool has_head = query_finite(pp, bk + "trigger_head", b_head);
                if (has_time && has_head) {
                    amrex::Abort("flume." + bk + "time and flume." + bk + "trigger_head cannot"
                                 " both be given: a breach starts at a time or on a head over"
                                 " the crest");
                }
                if (has_time && !(b_time >= 0.0)) {
                    amrex::Abort("flume." + bk + "time must be >= 0 (s); it is "
                                 + all_digits(b_time));
                }
                if (has_head && !(b_head > amrex::Real(0.0))) {
                    amrex::Abort("flume." + bk + "trigger_head must be above 0 (m over the"
                                 " crest); it is " + all_digits(b_head));
                }
                const bool has_base = query_finite(pp, bk + "base", w.breach_base);
                const bool has_duration = query_finite(pp, bk + "duration", w.breach_duration);
                if (!has_time && !has_head) {
                    if (has_base || has_duration) {
                        defer("flume." + bk + (has_base ? "base" : "duration")
                              + " is read only with flume." + bk + "time or flume." + bk
                              + "trigger_head");
                    }
                } else {
                    if (has_crest_file) {
                        amrex::Abort("flume." + bk + (has_time ? "time" : "trigger_head")
                                     + " cannot be used with flume." + key + "crest_file: a"
                                     " breach lowers a fixed crest (flume." + key + "crest)");
                    }
                    if (has_time) { w.breach_time = b_time; }
                    if (has_head) { w.breach_trigger_head = b_head; }
                    if (!has_base) {
                        defer("flume." + bk + (has_time ? "time" : "trigger_head") + " needs"
                              " flume." + bk + "base (the crest at the end of the breach, m)");
                        complete = false;
                    } else if (has_crest && !(w.breach_base < w.crest)) {
                        amrex::Abort("flume." + bk + "base must be below flume." + key + "crest ("
                                     + all_digits(w.crest) + " m); it is "
                                     + all_digits(w.breach_base));
                    }
                    if (!has_duration) {
                        defer("flume." + bk + (has_time ? "time" : "trigger_head") + " needs"
                              " flume." + bk + "duration (the time the crest takes to fall to"
                              " the base, s)");
                        complete = false;
                    } else if (!(w.breach_duration > 0.0)) {
                        amrex::Abort("flume." + bk + "duration must be above 0 (s); it is "
                                     + all_digits(w.breach_duration));
                    }
                }
            }
            if (complete) { in.weirs.push_back(w); }
        }
    }

    // bridges.names and bridges.<name>.*: two points inside the domain (on
    // its edge too) that share x or y, the low and the high chord and two
    // discharge coefficients. Nothing has a default.
    if (pp.contains("bridges.names")) {
        std::vector<std::string> names;
        pp.getarr("bridges.names", names);
        for (const auto& name : names) {
            check_name("bridges.names", name);
            for (const auto& f : in.bridges) {
                if (f.name == name) { amrex::Abort("flume.bridges.names lists " + name + " twice"); }
            }
            // bridge_<name>_lo and bridge_<name>_hi are the two sources of
            // bridge <name>.
            for (const std::string tail : {"_lo", "_hi"}) {
                if (ends_with(name, tail)) {
                    amrex::Abort("flume.bridges.names: a name must not end in _lo or _hi (the"
                                 " sources bridge_<name>_lo and bridge_<name>_hi hold the two"
                                 " sides of bridge <name>); it is \"" + name + "\"");
                }
            }
            BridgeSpec w;
            w.name = name;
            const std::string key = "bridges." + name + ".";
            bool complete = true;
            const bool has_start = query_finite_pair(pp, key + "start", w.start);
            if (has_start) {
                check_inside(in, key + "start", w.start);
            } else {
                defer("flume.bridges.names lists " + name + ", which needs flume." + key
                      + "start (x y of one end of the bridge, m)");
                complete = false;
            }
            const bool has_end = query_finite_pair(pp, key + "end", w.end);
            if (has_end) {
                check_inside(in, key + "end", w.end);
            } else {
                defer("flume.bridges.names lists " + name + ", which needs flume." + key
                      + "end (x y of the other end of the bridge, m)");
                complete = false;
            }
            if (has_start && has_end) {
                const bool same_x = w.start[0] == w.end[0];
                const bool same_y = w.start[1] == w.end[1];
                if (same_x && same_y) {
                    amrex::Abort("flume." + key + "start and flume." + key + "end are the same"
                                 " point, (" + all_digits(w.start[0]) + ", "
                                 + all_digits(w.start[1]) + "): a bridge has a length");
                }
                if (!same_x && !same_y) {
                    amrex::Abort("flume." + key + "start and flume." + key + "end must share x"
                                 " or y: a bridge runs along the cell faces, along x or along y;"
                                 " they are (" + all_digits(w.start[0]) + ", "
                                 + all_digits(w.start[1]) + ") and (" + all_digits(w.end[0])
                                 + ", " + all_digits(w.end[1]) + ")");
                }
            }
            const bool has_low = query_finite(pp, key + "low_chord", w.low_chord);
            if (!has_low) {
                defer("flume.bridges.names lists " + name + ", which needs flume." + key
                      + "low_chord (the elevation of the underside of the deck, m)");
                complete = false;
            }
            if (query_finite(pp, key + "high_chord", w.high_chord)) {
                if (has_low && !(w.high_chord >= w.low_chord)) {
                    amrex::Abort("flume." + key + "high_chord must be at or above flume." + key
                                 + "low_chord, " + all_digits(w.low_chord) + "; it is "
                                 + all_digits(w.high_chord));
                }
            } else {
                defer("flume.bridges.names lists " + name + ", which needs flume." + key
                      + "high_chord (the elevation of the top of the deck, m)");
                complete = false;
            }
            if (query_finite(pp, key + "opening_coefficient", w.opening_coefficient)) {
                if (!(w.opening_coefficient > amrex::Real(0.0))
                    || w.opening_coefficient > amrex::Real(1.0)) {
                    amrex::Abort("flume." + key + "opening_coefficient must be above 0 and at"
                                 " most 1; it is " + all_digits(w.opening_coefficient));
                }
            } else {
                defer("flume.bridges.names lists " + name + ", which needs flume." + key
                      + "opening_coefficient (above 0, at most 1)");
                complete = false;
            }
            if (query_finite(pp, key + "deck_coefficient", w.deck_coefficient)) {
                if (!(w.deck_coefficient > amrex::Real(0.0))
                    || static_cast<double>(w.deck_coefficient) > weir_coefficient_max) {
                    amrex::Abort("flume." + key + "deck_coefficient must be above 0 and at"
                                 " most " + all_digits(weir_coefficient_max) + "; it is "
                                 + all_digits(w.deck_coefficient));
                }
            } else {
                defer("flume.bridges.names lists " + name + ", which needs flume." + key
                      + "deck_coefficient (above 0, at most "
                      + all_digits(weir_coefficient_max) + ")");
                complete = false;
            }
            if (complete) { in.bridges.push_back(w); }
        }
    }

    // Weirs and bridges replace the fluxes of their faces and correct the
    // bed-slope term of the low side for the hydrostatic reconstruction
    // alone (FLUME_FaceLine.H); the subcell term is not counted there.
    if (in.subcell_reconstruction == 1
        && (pp.contains("weirs.names") || pp.contains("bridges.names"))) {
        defer("flume.subcell_reconstruction = 1 cannot be used with flume.weirs.names or"
              " flume.bridges.names: their faces count the bed-slope term of the hydrostatic"
              " reconstruction alone");
    }
    // A discharge segment balances the pressure of its faces against the
    // same term alone (FLUME_Inflow.cpp, set_face_fluxes): still water over
    // a bed that the ghost cells continue downward would move.
    if (in.subcell_reconstruction == 1) {
        for (const auto& seg : in.bc_segments) {
            if (seg.type == BoundaryType::discharge) {
                defer("flume.subcell_reconstruction = 1 cannot be used with flume.bc." + seg.name
                      + ".type = discharge: its faces count the bed-slope term of the hydrostatic"
                        " reconstruction alone");
            }
        }
    }

    // friction.manning: optional, one finite real >= 0
    query_finite(pp, "friction.manning", in.friction_manning);
    if (!(in.friction_manning >= amrex::Real(0.0))) {
        amrex::Abort("flume.friction.manning must be >= 0; it is "
                     + all_digits(in.friction_manning));
    }

    // friction.manning_file: optional, one file name, not empty; not with
    // friction.manning, which would be read and not used
    const bool manning_value = pp.contains("friction.manning");
    if (query_file(pp, "friction.manning_file", in.friction_manning_file) && manning_value) {
        defer("flume.friction.manning_file cannot be used with flume.friction.manning: the file"
              " gives the coefficient of every cell");
    }

    // friction.model: manning (default), quadratic or voellmy. The keys of
    // the other laws are read so that the message names them.
    if (pp.contains("friction.model")) {
        require_count(pp, "friction.model", 1);
        std::string v;
        pp.get("friction.model", v);
        if (v == "manning") {
            in.friction_model = FrictionModel::manning;
            if (!(in.friction_manning > amrex::Real(0.0)) && in.friction_manning_file.empty()) {
                defer("flume.friction.model = manning needs flume.friction.manning above 0 or"
                      " flume.friction.manning_file: without either the run has no friction");
            }
        } else if (v == "quadratic") {
            in.friction_model = FrictionModel::quadratic;
        } else if (v == "voellmy") {
            in.friction_model = FrictionModel::voellmy;
        } else {
            amrex::Abort("flume.friction.model must be manning, quadratic or voellmy; it is " + v);
        }
    }
    {
        // A real in [lo, hi] (an end is left out when its flag is false).
        const auto check_range = [] (const std::string& key, double v, double lo, bool lo_in,
                                     double hi, const char* unit) {
            const bool ok = (lo_in ? v >= lo : v > lo) && v <= hi;
            if (!ok) {
                amrex::Abort("flume." + key + " must be " + (lo_in ? ">= " : "> ")
                             + all_digits(lo) + " and <= " + all_digits(hi) + " (" + unit
                             + "); it is " + all_digits(v));
            }
        };
        // alpha beta of an exponential law of the concentration.
        const auto read_exp_law = [&] (const std::string& key, amrex::Array<double, 2>& law,
                                       double alpha_hi, const char* alpha_unit) {
            if (!pp.contains(key)) { return false; }
            if (pp.countval(key.c_str()) != 2) {
                amrex::Abort("flume." + key + " needs exactly 2 values (alpha beta); it has "
                             + std::to_string(pp.countval(key.c_str())));
            }
            amrex::Vector<double> v;
            pp.getarr(key, v);
            for (int q = 0; q < 2; ++q) {
                if (!std::isfinite(v[q])) {
                    amrex::Abort("flume." + key + " must be two finite reals (alpha beta)");
                }
            }
            check_range(key + " (alpha)", v[0], 0.0, true, alpha_hi, alpha_unit);
            // exp(60) = 1.1e26 stays finite in single precision.
            check_range(key + " (beta)", v[1], 0.0, true, 60.0, "no unit");
            law = {{v[0], v[1]}};
            return true;
        };
        const bool quadratic = in.friction_model == FrictionModel::quadratic;
        const bool voellmy = in.friction_model == FrictionModel::voellmy;
        const bool has_yield = read_exp_law("friction.yield_stress", in.friction_yield_stress,
                                            1.0e5, "Pa");
        const bool has_viscosity = read_exp_law("friction.viscosity", in.friction_viscosity,
                                                1.0e4, "Pa s");
        const bool has_k = query_finite(pp, "friction.laminar_resistance",
                                        in.friction_laminar_resistance);
        if (has_k) {
            check_range("friction.laminar_resistance", in.friction_laminar_resistance, 24.0, true,
                        1.0e5, "no unit");
        }
        const bool has_mu = query_finite(pp, "friction.voellmy_mu", in.friction_voellmy_mu);
        if (has_mu) {
            check_range("friction.voellmy_mu", in.friction_voellmy_mu, 0.0, true, 1.0, "no unit");
        }
        const bool has_xi = query_finite(pp, "friction.voellmy_xi", in.friction_voellmy_xi);
        if (has_xi) {
            check_range("friction.voellmy_xi", in.friction_voellmy_xi, 0.0, false, 1.0e5, "m/s2");
        }
        const bool manning = in.friction_manning > amrex::Real(0.0)
                             || !in.friction_manning_file.empty();
        if (quadratic) {
            if (!has_yield || !has_viscosity) {
                defer("flume.friction.model = quadratic needs flume.friction.yield_stress and"
                      " flume.friction.viscosity (alpha beta of each)");
            }
            if (!manning) {
                defer("flume.friction.model = quadratic needs flume.friction.manning above 0, or"
                      " flume.friction.manning_file: the turbulent and dispersive slope is a"
                      " Manning slope");
            }
        } else if (has_yield || has_viscosity || has_k) {
            defer("flume.friction.yield_stress, viscosity and laminar_resistance are read only"
                  " with flume.friction.model = quadratic");
        }
        if (voellmy) {
            if (!has_mu || !has_xi) {
                defer("flume.friction.model = voellmy needs flume.friction.voellmy_mu and"
                      " flume.friction.voellmy_xi");
            }
            if (manning_value || !in.friction_manning_file.empty()) {
                defer("flume.friction.manning and manning_file cannot be used with"
                      " flume.friction.model = voellmy: the Voellmy law has no Manning term");
            }
        } else if (has_mu || has_xi) {
            defer("flume.friction.voellmy_mu and voellmy_xi are read only with"
                  " flume.friction.model = voellmy");
        }
    }
    // A normal_depth segment takes the Manning coefficient of its boundary
    // cells: without friction there is no normal depth. The cells of a map
    // are checked where the map is read (FLUME_RatingCurve.cpp).
    for (const auto& seg : in.bc_segments) {
        if (seg.type == BoundaryType::normal_depth && in.friction_manning_file.empty()
            && !(in.friction_manning > amrex::Real(0.0))) {
            defer("flume.bc." + seg.name + ".type = normal_depth needs Manning friction:"
                  " flume.friction.manning above 0, or flume.friction.manning_file");
        }
    }

    // rain.type: none, constant, hyetograph, gridded or moving_cell, and
    // microphysics inside ERF;
    // rain.rate (constant only), rain.file (hyetograph and gridded),
    // rain.interpolation (hyetograph and gridded), rain.replay_file
    // (microphysics only), rain.cell.* (moving_cell only)
    if (pp.contains("rain.type")) {
        require_count(pp, "rain.type", 1);
        std::string v;
        pp.get("rain.type", v);
        if (v == "none") {
            in.rain_type = RainType::none;
        } else if (v == "constant") {
            in.rain_type = RainType::constant;
        } else if (v == "hyetograph") {
            in.rain_type = RainType::hyetograph;
        } else if (v == "gridded") {
            in.rain_type = RainType::gridded;
        } else if (v == "moving_cell") {
            in.rain_type = RainType::moving_cell;
        } else if (v == "microphysics") {
            if (host_grid == nullptr) {
                amrex::Abort("flume.rain.type = microphysics takes the rain from ERF's"
                             " microphysics and needs FLUME inside ERF (erf.flood.engine ="
                             " flume); a stand-alone run takes none, constant, hyetograph,"
                             " gridded or moving_cell");
            }
            in.rain_type = RainType::microphysics;
        } else {
            amrex::Abort("flume.rain.type must be none, constant, hyetograph, gridded,"
                         " moving_cell or (inside ERF) microphysics; it is " + v);
        }
    }
    {
        const RainType type = in.rain_type;
        const bool has_file = type == RainType::hyetograph || type == RainType::gridded;
        const bool rate = query_finite(pp, "rain.rate", in.rain_rate);
        if (!(in.rain_rate >= 0.0)) {
            amrex::Abort("flume.rain.rate must be >= 0 (mm/h); it is " + all_digits(in.rain_rate));
        }
        if (type == RainType::constant && !rate) {
            defer("flume.rain.type = constant needs flume.rain.rate: the rain rate in mm/h");
        }
        if (type != RainType::constant && rate) {
            defer("flume.rain.rate is read only with flume.rain.type = constant");
        }
        const bool file = query_file(pp, "rain.file", in.rain_file,
                                     type == RainType::gridded
                                         ? "an index file (a time in s and an ESRI ASCII grid of"
                                           " the rain rate in mm/h per line)"
                                         : "a hyetograph file (a time in s and a rain rate in"
                                           " mm/h per line)");
        if (type == RainType::hyetograph && !file) {
            defer("flume.rain.type = hyetograph needs flume.rain.file: lines of a time in s and"
                  " a rain rate in mm/h");
        }
        if (type == RainType::gridded && !file) {
            defer("flume.rain.type = gridded needs flume.rain.file: an index file, lines of a"
                  " time in s and an ESRI ASCII grid of the rain rate in mm/h");
        }
        if (!has_file && file) {
            defer("flume.rain.file is read only with flume.rain.type = hyetograph or gridded");
        }
        const bool replay = query_file(pp, "rain.replay_file", in.rain_replay_file,
                                       "the index file to write the rain of ERF's"
                                       " microphysics to, for a replay with"
                                       " flume.rain.type = gridded");
        if (replay && type != RainType::microphysics) {
            defer("flume.rain.replay_file is read only with flume.rain.type = microphysics: it"
                  " writes the rain of ERF's microphysics for a stand-alone replay");
        }
        if (pp.contains("rain.interpolation")) {
            read_interpolation(pp, "rain.interpolation", in.rain_interpolation);
            if (!has_file) {
                defer("flume.rain.interpolation is read only with flume.rain.type = hyetograph"
                      " or gridded");
            }
        }

        // rain.cell.*: the moving Gaussian cell
        const bool cell = type == RainType::moving_cell;
        const bool peak = query_finite(pp, "rain.cell.peak_rate", in.rain_cell_peak_rate);
        if (!(in.rain_cell_peak_rate >= 0.0)) {
            amrex::Abort("flume.rain.cell.peak_rate must be >= 0 (mm/h); it is "
                         + all_digits(in.rain_cell_peak_rate));
        }
        const bool sigma = query_finite(pp, "rain.cell.sigma", in.rain_cell_sigma);
        if (sigma && !(in.rain_cell_sigma > 0.0)) {
            amrex::Abort("flume.rain.cell.sigma must be > 0 (m); it is "
                         + all_digits(in.rain_cell_sigma));
        }
        // The rain of the cell uses 1 / (sqrt(2) sigma) and
        // sigma sqrt(pi / 2) / dx in the build's precision
        // (FLUME_RainField.cpp): both must be finite, or a cell can take
        // inf times 0.
        if (sigma) {
            const double sg = in.rain_cell_sigma;
            bool ok = std::isfinite(static_cast<amrex::Real>(1.0 / (std::sqrt(2.0) * sg)));
            for (int d = 0; d < 2; ++d) {
                const double dx = (static_cast<double>(in.prob_hi[d])
                                   - static_cast<double>(in.prob_lo[d]))
                                  / static_cast<double>(in.n_cell[d]);
                ok = ok && std::isfinite(static_cast<amrex::Real>(
                               sg * std::sqrt(0.5 * 3.14159265358979323846) / dx));
            }
            if (!ok) {
                amrex::Abort("flume.rain.cell.sigma must give 1 / (sqrt(2) sigma) and"
                             " sigma sqrt(pi / 2) / (cell size) that are finite in this build's"
                             " precision; it is " + all_digits(in.rain_cell_sigma));
            }
        }
        const bool center = query_finite_pair(pp, "rain.cell.center", in.rain_cell_center);
        const bool velocity = query_finite_pair(pp, "rain.cell.velocity", in.rain_cell_velocity);
        if (cell && !peak) {
            defer("flume.rain.type = moving_cell needs flume.rain.cell.peak_rate: the rain rate"
                  " at the centre of the cell in mm/h");
        }
        if (cell && !sigma) {
            defer("flume.rain.type = moving_cell needs flume.rain.cell.sigma: the standard"
                  " deviation of the cell's Gaussian rate in m");
        }
        if (cell && !center) {
            defer("flume.rain.type = moving_cell needs flume.rain.cell.center: x and y of the"
                  " centre of the cell at t = 0 in m");
        }
        if (!cell && (peak || sigma || center || velocity)) {
            const char* k = peak ? "peak_rate" : sigma ? "sigma" : center ? "center" : "velocity";
            defer("flume.rain.cell." + std::string(k)
                  + " is read only with flume.rain.type = moving_cell");
        }
    }

    // bed.elevation, bed.slope: optional, finite
    const bool bed_elevation = query_finite(pp, "bed.elevation", in.bed_elevation);
    const bool bed_slope = query_finite_pair(pp, "bed.slope", in.bed_slope);

    // bed.continue_slope: optional, one integer, 0 or 1
    const bool continue_slope = query_int(pp, "bed.continue_slope", 0, 1,
                                          in.bed_continue_slope);

    // bed.noise: optional, one finite real >= 0
    const bool bed_noise = query_finite(pp, "bed.noise", in.bed_noise);
    if (!(in.bed_noise >= amrex::Real(0.0))) {
        amrex::Abort("flume.bed.noise must be >= 0; it is " + all_digits(in.bed_noise));
    }

    // init.surface_elevation: optional, finite. Without it the domain is dry,
    // and a velocity would have nothing to move.
    {
        amrex::Real v = amrex::Real(0.0);
        if (query_finite(pp, "init.surface_elevation", v)) { in.init_surface_elevation = v; }
    }
    // bed.continue_slope = 1 acts on a periodic side across which the bed
    // slopes; anywhere else it would be read and not used.
    if (continue_slope && in.bed_continue_slope == 1
        && !((in.periodic[0] == 1 && in.bed_slope[0] != amrex::Real(0.0))
             || (in.periodic[1] == 1 && in.bed_slope[1] != amrex::Real(0.0)))) {
        defer("flume.bed.continue_slope = 1 needs flume.periodic = 1 in a direction where"
              " flume.bed.slope is not 0");
    }

    // bed.bowl_depth: optional, finite; bed.bowl_radius: finite, > 0, and
    // each needs the other (a depth of 0 is no bowl, and reads no radius).
    const bool bowl_depth = query_finite(pp, "bed.bowl_depth", in.bed_bowl_depth);
    const bool bowl_radius = query_finite(pp, "bed.bowl_radius", in.bed_bowl_radius);
    if (bowl_radius && !(in.bed_bowl_radius > amrex::Real(0.0))) {
        amrex::Abort("flume.bed.bowl_radius must be > 0; it is " + all_digits(in.bed_bowl_radius));
    }
    // The bed uses 1 / radius^2.
    if (bowl_radius && !(in.bed_bowl_radius * in.bed_bowl_radius
                         >= std::numeric_limits<amrex::Real>::min())) {
        amrex::Abort("flume.bed.bowl_radius must have a square that is a normal number; it is "
                     + all_digits(in.bed_bowl_radius));
    }
    const bool bowl = bowl_depth && in.bed_bowl_depth != amrex::Real(0.0);
    if (bowl && !bowl_radius) {
        defer("flume.bed.bowl_depth needs flume.bed.bowl_radius: the distance from the centre"
              " of the domain at which the bowl crosses the plane bed");
    }
    if (bowl_radius && !bowl) {
        defer("flume.bed.bowl_radius needs flume.bed.bowl_depth (not 0)");
    }

    // bed.file: optional, one file name, not empty. It is the whole bed, so
    // the keys of the analytic bed would be read and not used.
    if (query_file(pp, "bed.file", in.bed_file)) {
        const std::pair<bool, const char*> others[] = {
            {bed_elevation, "bed.elevation"}, {bed_slope, "bed.slope"},
            {continue_slope, "bed.continue_slope"}, {bowl_depth, "bed.bowl_depth"},
            {bowl_radius, "bed.bowl_radius"}, {bed_noise, "bed.noise"}};
        for (const auto& [given, name] : others) {
            if (given) {
                defer(std::string("flume.bed.file cannot be used with flume.") + name
                      + ": the file gives the bed of every cell");
            }
        }
    }

    // bed.erf_terrain: optional, one integer, 0 or 1; 1 only inside ERF. It
    // is the whole bed, as bed.file is.
    {
        int erf_terrain = 0;
        query_int(pp, "bed.erf_terrain", 0, 1, erf_terrain);
        in.bed_erf_terrain = erf_terrain == 1;
        if (in.bed_erf_terrain && host_grid == nullptr) {
            amrex::Abort("flume.bed.erf_terrain = 1 takes the bed from ERF's terrain and needs"
                         " FLUME inside ERF (erf.flood.engine = flume); a stand-alone run takes"
                         " flume.bed.file or the plane of flume.bed.elevation and"
                         " flume.bed.slope");
        }
        if (in.bed_erf_terrain) {
            const std::pair<bool, const char*> others[] = {
                {!in.bed_file.empty(), "bed.file"}, {bed_elevation, "bed.elevation"},
                {bed_slope, "bed.slope"}, {continue_slope, "bed.continue_slope"},
                {bowl_depth, "bed.bowl_depth"}, {bowl_radius, "bed.bowl_radius"},
                {bed_noise, "bed.noise"}};
            for (const auto& [given, name] : others) {
                if (given) {
                    defer(std::string("flume.bed.erf_terrain = 1 cannot be used with flume.")
                          + name + ": ERF's terrain gives the bed of every cell");
                }
            }
        }
    }

    // buildings.file: optional, one file name, not empty; buildings.height:
    // optional, finite, > 0, needs buildings.file
    const bool buildings = query_file(pp, "buildings.file", in.buildings_file);
    {
        amrex::Real v = amrex::Real(0.0);
        if (query_finite(pp, "buildings.height", v)) {
            if (!(v > amrex::Real(0.0))) {
                amrex::Abort("flume.buildings.height must be > 0; it is " + all_digits(v));
            }
            in.buildings_height = v;
            if (!buildings) {
                defer("flume.buildings.height needs flume.buildings.file: the footprints the"
                      " height is given to");
            }
        }
    }

    // infiltration.type: none, green_ampt, curve_number or sma. Each soil
    // parameter is one value or one file (not both), required with its model
    // and read only with it; the range of each value is checked here, that of
    // each file's values when the file is read (FLUME_Infiltration.cpp,
    // FLUME_SmaInfiltration.cpp).
    if (pp.contains("infiltration.type")) {
        require_count(pp, "infiltration.type", 1);
        std::string v;
        pp.get("infiltration.type", v);
        if (v == "none") {
            in.infiltration_type = InfiltrationType::none;
        } else if (v == "green_ampt") {
            in.infiltration_type = InfiltrationType::green_ampt;
        } else if (v == "curve_number") {
            in.infiltration_type = InfiltrationType::curve_number;
        } else if (v == "sma") {
            in.infiltration_type = InfiltrationType::sma;
        } else {
            amrex::Abort("flume.infiltration.type must be none, green_ampt, curve_number or sma;"
                         " it is " + v);
        }
    }
    {
        // Read flume.infiltration.<model>.<name> and <name>_file into `p`;
        // `lo`, `hi` and whether each end is allowed give the range of the
        // value. Returns whether either key was given.
        const auto soil = [&] (const std::string& model, const std::string& name,
                               SoilParameter& p, amrex::Real lo, bool lo_in, amrex::Real hi,
                               bool hi_in, const std::string& range, bool used) {
            const std::string key = "infiltration." + model + "." + name;
            const std::string type = (model == "cn") ? std::string("curve_number") : model;
            const bool value = query_finite(pp, key, p.value);
            const bool file = query_file(pp, key + "_file", p.file);
            if (value) {
                const bool ok = (lo_in ? p.value >= lo : p.value > lo)
                                && (hi_in ? p.value <= hi : p.value < hi);
                if (!ok) {
                    amrex::Abort("flume." + key + " must be " + range + "; it is "
                                 + all_digits(p.value));
                }
            }
            if (value && file) {
                defer("flume." + key + "_file cannot be used with flume." + key
                      + ": the file gives the value of every cell");
            }
            if (used && !value && !file) {
                defer("flume.infiltration.type = " + type + " needs flume." + key + " or flume."
                      + key + "_file");
            }
            if (!used && (value || file)) {
                defer("flume." + key + (value ? "" : "_file")
                      + " is read only with flume.infiltration.type = " + type);
            }
        };
        const amrex::Real inf = std::numeric_limits<amrex::Real>::infinity();
        const amrex::Real zero = amrex::Real(0.0);
        const bool ga = in.infiltration_type == InfiltrationType::green_ampt;
        const bool cn = in.infiltration_type == InfiltrationType::curve_number;
        const bool sma = in.infiltration_type == InfiltrationType::sma;
        soil("green_ampt", "conductivity", in.ga_conductivity, zero, true, inf, false,
             ">= 0 (mm/h)", ga);
        soil("green_ampt", "suction", in.ga_suction, zero, true, inf, false, ">= 0 (mm)", ga);
        soil("green_ampt", "deficit", in.ga_deficit, zero, true, amrex::Real(1.0), true,
             ">= 0 and <= 1", ga);
        soil("cn", "number", in.cn_number, zero, false, amrex::Real(100.0), true,
             "> 0 and <= 100", cn);
        soil("sma", "max_rate", in.sma_max_rate, zero, true, inf, false, ">= 0 (mm/h)", sma);
        // green_ampt.recovery: none or swmm, read only with green_ampt.
        if (pp.contains("infiltration.green_ampt.recovery")) {
            require_count(pp, "infiltration.green_ampt.recovery", 1);
            std::string v;
            pp.get("infiltration.green_ampt.recovery", v);
            if (v == "none") {
                in.ga_recovery = GreenAmptRecoveryType::none;
            } else if (v == "swmm") {
                in.ga_recovery = GreenAmptRecoveryType::swmm;
            } else {
                amrex::Abort("flume.infiltration.green_ampt.recovery must be none or swmm; it is "
                             + v);
            }
            if (!ga) {
                defer("flume.infiltration.green_ampt.recovery is read only with"
                      " flume.infiltration.type = green_ampt");
            }
        }
        if (query_finite(pp, "infiltration.cn.ia_ratio", in.cn_ia_ratio)) {
            if (!(in.cn_ia_ratio >= zero && in.cn_ia_ratio < amrex::Real(1.0))) {
                amrex::Abort("flume.infiltration.cn.ia_ratio must be >= 0 and < 1; it is "
                             + all_digits(in.cn_ia_ratio));
            }
            if (!cn) {
                defer("flume.infiltration.cn.ia_ratio is read only with flume.infiltration.type"
                      " = curve_number");
            }
        }
        // The curve number is a loss on the rain that falls on a cell.
        if (cn && in.rain_type == RainType::none) {
            defer("flume.infiltration.type = curve_number needs rain (flume.rain.type): the"
                  " curve number takes its loss from the rain that falls on each cell");
        }
    }

    // soil_water.type: none, column or lateral. Its parameters are each
    // one value or one file (not both), read only with column and with
    // lateral and all required with them but lower_initial (default 0);
    // lateral also needs the transmissivity, read only with it. The range of each value is checked
    // here, that of each file's values when the file is read
    // (FLUME_SoilWater.cpp, FLUME_SoilLateral.cpp). The soil layer takes its
    // water from Green-Ampt or SMA infiltration, and SMA infiltration needs
    // the layer.
    if (pp.contains("soil_water.type")) {
        require_count(pp, "soil_water.type", 1);
        std::string v;
        pp.get("soil_water.type", v);
        if (v == "none") {
            in.soil_water_type = SoilWaterType::none;
        } else if (v == "column") {
            in.soil_water_type = SoilWaterType::column;
        } else if (v == "lateral") {
            in.soil_water_type = SoilWaterType::lateral;
        } else {
            amrex::Abort("flume.soil_water.type must be none, column or lateral; it is " + v);
        }
    }
    {
        const bool lateral = in.soil_water_type == SoilWaterType::lateral;
        const std::string type_name = lateral ? "lateral" : "column";
        // `used`: whether the type of the inputs reads the key; `only`: the
        // types that read it, for the message; `required`: whether they need it.
        const auto param = [&] (const std::string& name, SoilParameter& p, amrex::Real lo,
                                bool lo_in, amrex::Real hi, bool hi_in,
                                const std::string& range, bool used,
                                const std::string& only, bool required = true) {
            const std::string key = "soil_water." + name;
            const bool value = query_finite(pp, key, p.value);
            const bool file = query_file(pp, key + "_file", p.file);
            if (value) {
                const bool ok = (lo_in ? p.value >= lo : p.value > lo)
                                && (hi_in ? p.value <= hi : p.value < hi);
                if (!ok) {
                    amrex::Abort("flume." + key + " must be " + range + "; it is "
                                 + all_digits(p.value));
                }
            }
            if (value && file) {
                defer("flume." + key + "_file cannot be used with flume." + key
                      + ": the file gives the value of every cell");
            }
            if (used && required && !value && !file) {
                defer("flume.soil_water.type = " + type_name + " needs flume." + key
                      + " or flume." + key + "_file");
            }
            if (!used && (value || file)) {
                defer("flume." + key + (value ? "" : "_file")
                      + " is read only with flume.soil_water.type = " + only);
            }
        };
        const amrex::Real inf = std::numeric_limits<amrex::Real>::infinity();
        const amrex::Real zero = amrex::Real(0.0);
        const bool used = in.soil_water_type != SoilWaterType::none;
        const std::string both = "column or lateral";
        param("capacity", in.sw_capacity, zero, true, inf, false, ">= 0 (mm)", used, both);
        param("initial", in.sw_initial, zero, true, inf, false, ">= 0 (mm)", used, both);
        param("lower_initial", in.sw_lower_initial, zero, true, inf, false, ">= 0 (mm)", used,
              both, false);
        param("percolation", in.sw_percolation, zero, true, inf, false, ">= 0 (mm/h)", used,
              both);
        param("return_time", in.sw_return_time, zero, false, inf, false, "> 0 (h)", used, both);
        param("deep_fraction", in.sw_deep_fraction, zero, true, amrex::Real(1.0), true,
              ">= 0 and <= 1", used, both);
        param("transmissivity", in.sw_transmissivity, zero, true, inf, false, ">= 0 (m2/h)",
              lateral, "lateral");
        {
            amrex::Real width = zero;
            if (query_finite(pp, "soil_water.valley_width", width)) {
                if (!(width > zero)) {
                    amrex::Abort("flume.soil_water.valley_width must be > 0 (m); it is "
                                 + all_digits(width));
                }
                if (!lateral) {
                    defer("flume.soil_water.valley_width is read only with"
                          " flume.soil_water.type = lateral");
                }
                in.sw_valley_width = width;
            }
        }
        // The numbers of the file are checked when it is read
        // (FLUME_SoilStream.cpp).
        if (query_file(pp, "soil_water.stream_file", in.sw_stream_file) && !used) {
            defer("flume.soil_water.stream_file is read only with flume.soil_water.type = "
                  + both);
        }
        {
            // Whether an evaporation rate goes with it is checked with the
            // evaporation keys below.
            amrex::Real p = zero;
            if (query_finite(pp, "soil_water.depletion_fraction", p)) {
                if (!(p >= zero && p <= amrex::Real(1.0))) {
                    amrex::Abort("flume.soil_water.depletion_fraction must be >= 0 and <= 1; it is "
                                 + all_digits(p));
                }
                if (!used) {
                    defer("flume.soil_water.depletion_fraction is read only with"
                          " flume.soil_water.type = " + both);
                }
                in.sw_depletion_fraction = p;
            }
        }
        if (used && in.infiltration_type != InfiltrationType::green_ampt
            && in.infiltration_type != InfiltrationType::sma) {
            defer("flume.soil_water.type = " + type_name
                  + " needs flume.infiltration.type = green_ampt or sma:"
                  " the soil layer takes the water that the infiltration removes");
        }
        if (!used && in.infiltration_type == InfiltrationType::sma) {
            defer("flume.infiltration.type = sma needs flume.soil_water.type = column or"
                  " lateral: its capacity falls as that soil layer fills");
        }
    }

    // interception.capacity or interception.capacity_file: optional, one of
    // the two; the value finite and >= 0, the file's values checked when the
    // file is read (FLUME_Interception.cpp). The canopy takes from the rain.
    {
        SoilParameter& p = in.interception_capacity;
        const bool value = query_finite(pp, "interception.capacity", p.value);
        const bool file = query_file(pp, "interception.capacity_file", p.file);
        if (value && !(p.value >= amrex::Real(0.0))) {
            amrex::Abort("flume.interception.capacity must be >= 0 (mm); it is "
                         + all_digits(p.value));
        }
        if (value && file) {
            defer("flume.interception.capacity_file cannot be used with"
                  " flume.interception.capacity: the file gives the value of every cell");
        }
        in.interception = value || file;
        if (in.interception && in.rain_type == RainType::none) {
            defer(std::string("flume.interception.capacity") + (value ? "" : "_file")
                  + " needs rain (flume.rain.type): the canopy takes its water from the rain"
                    " that falls on each cell");
        }
    }

    // burn.severity_file and burn.table: optional, both or neither. The
    // classes and the table are checked when they are read (FLUME_Burn.cpp).
    // Curve-number infiltration has no burn factor.
    {
        const bool grid = query_file(pp, "burn.severity_file", in.burn_severity_file);
        const bool table = query_file(pp, "burn.table", in.burn_table,
                                      "a table of burn severity factors");
        if (grid && !table) {
            defer("flume.burn.severity_file needs flume.burn.table: the factors of each"
                  " severity class");
        }
        if (table && !grid) {
            defer("flume.burn.table is read only with flume.burn.severity_file");
        }
        if (grid && in.infiltration_type == InfiltrationType::curve_number) {
            defer("flume.burn.severity_file cannot be used with flume.infiltration.type ="
                  " curve_number: the burn table has factors for Green-Ampt infiltration only");
        }

        // burn.recovery, burn.recovery_table and burn.time_since_fire: all
        // three or none, only with the severity grid. The recovery table
        // is checked when it is read (FLUME_Burn.cpp).
        bool law = false;
        if (pp.contains("burn.recovery")) {
            require_count(pp, "burn.recovery", 1);
            std::string v;
            pp.get("burn.recovery", v);
            if (v == "exponential") {
                in.burn_recovery = BurnRecovery::exponential;
            } else if (v == "linear") {
                in.burn_recovery = BurnRecovery::linear;
            } else {
                amrex::Abort("flume.burn.recovery must be exponential or linear; it is " + v);
            }
            law = true;
        }
        const bool times = query_file(pp, "burn.recovery_table", in.burn_recovery_table,
                                      "a table of burn recovery times");
        const bool since = query_finite(pp, "burn.time_since_fire", in.burn_time_since_fire);
        if (since && !(in.burn_time_since_fire >= 0.0)) {
            amrex::Abort("flume.burn.time_since_fire must be at least 0 (days); it is "
                         + all_digits(in.burn_time_since_fire));
        }
        const char* const rkey[3] = {"flume.burn.recovery", "flume.burn.recovery_table",
                                     "flume.burn.time_since_fire"};
        const bool rgiven[3] = {law, times, since};
        for (int q = 0; q < 3; ++q) {
            if (rgiven[q] && !grid) {
                defer(std::string(rkey[q]) + " is read only with flume.burn.severity_file");
            }
        }
        if (law || times || since) {
            for (int q = 0; q < 3; ++q) {
                if (!rgiven[q]) {
                    defer(std::string(rkey[q]) + " is required when any of flume.burn.recovery,"
                          " flume.burn.recovery_table and flume.burn.time_since_fire is given:"
                          " the recovery needs all three");
                }
            }
        }
    }

    // evaporation.rate (finite, >= 0) or evaporation.file (a table), not
    // both; evaporation.interpolation (step or linear) only with the file.
    {
        const bool rate = query_finite(pp, "evaporation.rate", in.evaporation_rate);
        if (!(in.evaporation_rate >= 0.0)) {
            amrex::Abort("flume.evaporation.rate must be >= 0 (mm/h); it is "
                         + all_digits(in.evaporation_rate));
        }
        const bool file = query_file(pp, "evaporation.file", in.evaporation_file,
                                     "a table (a time in s and an evaporation rate in mm/h per"
                                     " line)");
        if (rate && file) {
            defer("flume.evaporation.file cannot be used with flume.evaporation.rate: the file"
                  " gives the rate at every time");
        }
        in.evaporation = rate || file;
        if (in.sw_depletion_fraction && !in.evaporation) {
            defer("flume.soil_water.depletion_fraction needs flume.evaporation.rate or"
                  " flume.evaporation.file: the rate at which the soil layer evaporates");
        }
        if (pp.contains("evaporation.interpolation")) {
            read_interpolation(pp, "evaporation.interpolation", in.evaporation_interpolation);
            if (!file) {
                defer("flume.evaporation.interpolation is read only with flume.evaporation.file");
            }
        }
    }

    // surge.wind and surge.pressure_gradient (two finite values each), or
    // surge.file (a table of both), not a file with either; surge.wind_grids
    // and surge.pressure_grids (indexes of grids) in place of the wind and of
    // the gradient, not with the file; surge.erf_wind (inside ERF only) in
    // place of the wind, not with the file, with surge.roughness_length
    // required and surge.wind_replay_file; surge.erf_pressure (inside ERF
    // only) in place of the gradient, not with the file, with
    // surge.pressure_replay_file; surge.interpolation only with a table or
    // an index; surge.drag_coefficient required with a wind,
    // surge.air_density only with one or with surge.erf_pressure,
    // surge.water_density only with any of the seven.
    {
        const double wind_max = 200.0;
        const double gradient_max = 100.0;
        const bool wind = query_finite_pair(pp, "surge.wind", in.surge_wind);
        const bool gradient = query_finite_pair(pp, "surge.pressure_gradient",
                                                in.surge_pressure_gradient);
        for (int d = 0; d < 2; ++d) {
            if (!(std::abs(in.surge_wind[d]) <= wind_max)) {
                amrex::Abort("flume.surge.wind must be >= -200 and <= 200 (m/s) in x and y; it is "
                             + all_digits(in.surge_wind[d]) + " in " + (d == 0 ? "x" : "y"));
            }
            if (!(std::abs(in.surge_pressure_gradient[d]) <= gradient_max)) {
                amrex::Abort("flume.surge.pressure_gradient must be >= -100 and <= 100 (Pa/m) in x"
                             " and y; it is " + all_digits(in.surge_pressure_gradient[d]) + " in "
                             + (d == 0 ? "x" : "y"));
            }
        }
        const bool file = query_file(pp, "surge.file", in.surge_file,
                                     "a table (a time in s, the wind in x and y in m/s and the"
                                     " pressure gradient in x and y in Pa/m per line)");
        if (file && wind) {
            defer("flume.surge.file cannot be used with flume.surge.wind: the file gives the wind"
                  " at every time");
        }
        if (file && gradient) {
            defer("flume.surge.file cannot be used with flume.surge.pressure_gradient: the file"
                  " gives the pressure gradient at every time");
        }
        const bool wind_grids = query_file(pp, "surge.wind_grids", in.surge_wind_grids,
                                           "an index of grids (a time in s and the paths of two"
                                           " ESRI ASCII grids of the wind in x and in y in m/s"
                                           " per line)");
        const bool pressure_grids = query_file(pp, "surge.pressure_grids", in.surge_pressure_grids,
                                               "an index of grids (a time in s and the path of an"
                                               " ESRI ASCII grid of the air pressure in Pa per"
                                               " line)");
        if (wind_grids && wind) {
            defer("flume.surge.wind_grids cannot be used with flume.surge.wind: the grids give the"
                  " wind in every cell");
        }
        if (wind_grids && file) {
            defer("flume.surge.wind_grids cannot be used with flume.surge.file: the file gives the"
                  " wind at every time");
        }
        if (pressure_grids && gradient) {
            defer("flume.surge.pressure_grids cannot be used with flume.surge.pressure_gradient:"
                  " the grids give the pressure in every cell");
        }
        if (pressure_grids && file) {
            defer("flume.surge.pressure_grids cannot be used with flume.surge.file: the file gives"
                  " the pressure gradient at every time");
        }
        int erf_wind = 0;
        query_int(pp, "surge.erf_wind", 0, 1, erf_wind);
        in.surge_erf_wind = erf_wind == 1;
        if (in.surge_erf_wind && host_grid == nullptr) {
            amrex::Abort("flume.surge.erf_wind = 1 takes the wind from ERF and needs FLUME inside"
                         " ERF (erf.flood.engine = flume); a stand-alone run takes"
                         " flume.surge.wind, flume.surge.file or flume.surge.wind_grids");
        }
        if (in.surge_erf_wind && wind) {
            defer("flume.surge.erf_wind = 1 cannot be used with flume.surge.wind: ERF gives the"
                  " wind");
        }
        if (in.surge_erf_wind && file) {
            defer("flume.surge.erf_wind = 1 cannot be used with flume.surge.file: the file gives"
                  " the wind at every time");
        }
        if (in.surge_erf_wind && wind_grids) {
            defer("flume.surge.erf_wind = 1 cannot be used with flume.surge.wind_grids: the"
                  " grids give the wind in every cell");
        }
        const bool roughness = query_finite(pp, "surge.roughness_length",
                                            in.surge_roughness_length);
        if (roughness && !(in.surge_roughness_length > 0.0 && in.surge_roughness_length < 10.0)) {
            amrex::Abort("flume.surge.roughness_length must be > 0 and < 10 (m); it is "
                         + all_digits(in.surge_roughness_length));
        }
        if (roughness && !in.surge_erf_wind) {
            defer("flume.surge.roughness_length is read only with flume.surge.erf_wind = 1");
        }
        if (!roughness && in.surge_erf_wind) {
            defer("flume.surge.roughness_length is required with flume.surge.erf_wind = 1: the"
                  " roughness length in m of the log law that brings ERF's wind to 10 m");
        }
        const bool wind_replay = query_file(pp, "surge.wind_replay_file",
                                            in.surge_wind_replay_file,
                                            "the index file to write ERF's wind at 10 m to, for a"
                                            " replay with flume.surge.wind_grids");
        if (wind_replay && !in.surge_erf_wind) {
            defer("flume.surge.wind_replay_file is read only with flume.surge.erf_wind = 1: it"
                  " writes ERF's wind for a stand-alone replay");
        }
        if (wind_replay && !in.rain_replay_file.empty()
            && std::filesystem::absolute(in.surge_wind_replay_file).lexically_normal()
               == std::filesystem::absolute(in.rain_replay_file).lexically_normal()) {
            amrex::Abort("flume.surge.wind_replay_file must not be flume.rain.replay_file ("
                         + in.rain_replay_file + "): the two write different indexes");
        }
        int erf_pressure = 0;
        query_int(pp, "surge.erf_pressure", 0, 1, erf_pressure);
        in.surge_erf_pressure = erf_pressure == 1;
        if (in.surge_erf_pressure && host_grid == nullptr) {
            amrex::Abort("flume.surge.erf_pressure = 1 takes the air pressure from ERF and needs"
                         " FLUME inside ERF (erf.flood.engine = flume); a stand-alone run takes"
                         " flume.surge.pressure_gradient, flume.surge.file or"
                         " flume.surge.pressure_grids");
        }
        if (in.surge_erf_pressure && gradient) {
            defer("flume.surge.erf_pressure = 1 cannot be used with"
                  " flume.surge.pressure_gradient: ERF gives the air pressure");
        }
        if (in.surge_erf_pressure && file) {
            defer("flume.surge.erf_pressure = 1 cannot be used with flume.surge.file: the file"
                  " gives the pressure gradient at every time");
        }
        if (in.surge_erf_pressure && pressure_grids) {
            defer("flume.surge.erf_pressure = 1 cannot be used with flume.surge.pressure_grids:"
                  " the grids give the pressure in every cell");
        }
        const bool pressure_replay = query_file(pp, "surge.pressure_replay_file",
                                                in.surge_pressure_replay_file,
                                                "the index file to write ERF's air pressure at the"
                                                " datum to, for a replay with"
                                                " flume.surge.pressure_grids");
        if (pressure_replay && !in.surge_erf_pressure) {
            defer("flume.surge.pressure_replay_file is read only with flume.surge.erf_pressure ="
                  " 1: it writes ERF's air pressure for a stand-alone replay");
        }
        if (pressure_replay) {
            // The grids of an index are named after its directory and stem
            // (<dir>/<stem>_<n>.asc), so two indexes with the same directory
            // and stem would write the same grids.
            const auto same = [&] (const std::string& other) {
                if (other.empty()) { return false; }
                const auto a = std::filesystem::absolute(in.surge_pressure_replay_file).lexically_normal();
                const auto b = std::filesystem::absolute(other).lexically_normal();
                return a.parent_path() == b.parent_path() && a.stem() == b.stem();
            };
            if (same(in.rain_replay_file)) {
                amrex::Abort("flume.surge.pressure_replay_file must not be flume.rain.replay_file ("
                             + in.rain_replay_file + "), nor have its directory and stem: the two"
                             " write different indexes, and their grids are named after them");
            }
            if (same(in.surge_wind_replay_file)) {
                amrex::Abort("flume.surge.pressure_replay_file must not be"
                             " flume.surge.wind_replay_file (" + in.surge_wind_replay_file
                             + "), nor have its directory and stem: the two write different"
                               " indexes, and their grids are named after them");
            }
        }
        in.surge = wind || gradient || file || wind_grids || pressure_grids || in.surge_erf_wind
                   || in.surge_erf_pressure;
        in.surge_has_wind = wind || file || wind_grids || in.surge_erf_wind;
        if (pp.contains("surge.interpolation")) {
            read_interpolation(pp, "surge.interpolation", in.surge_interpolation);
            if (!file && !wind_grids && !pressure_grids) {
                defer("flume.surge.interpolation is read only with flume.surge.file,"
                      " flume.surge.wind_grids or flume.surge.pressure_grids");
            }
        }
        const bool drag = query_finite(pp, "surge.drag_coefficient", in.surge_drag_coefficient);
        if (drag && !(in.surge_drag_coefficient > 0.0 && in.surge_drag_coefficient <= 0.1)) {
            amrex::Abort("flume.surge.drag_coefficient must be > 0 and <= 0.1; it is "
                         + all_digits(in.surge_drag_coefficient));
        }
        if (drag && !in.surge_has_wind) {
            defer("flume.surge.drag_coefficient is read only with flume.surge.wind,"
                  " flume.surge.file, flume.surge.wind_grids or flume.surge.erf_wind = 1");
        }
        if (!drag && in.surge_has_wind) {
            defer("flume.surge.drag_coefficient is required with flume.surge.wind,"
                  " flume.surge.file, flume.surge.wind_grids or flume.surge.erf_wind = 1: the"
                  " drag coefficient of the wind on the water at 10 m (no unit)");
        }
        const bool air = query_finite(pp, "surge.air_density", in.surge_air_density);
        if (!(in.surge_air_density > 0.0 && in.surge_air_density <= 10.0)) {
            amrex::Abort("flume.surge.air_density must be > 0 and <= 10 (kg/m3); it is "
                         + all_digits(in.surge_air_density));
        }
        if (air && !in.surge_has_wind && !in.surge_erf_pressure) {
            defer("flume.surge.air_density is read only with flume.surge.wind,"
                  " flume.surge.file, flume.surge.wind_grids, flume.surge.erf_wind = 1 or"
                  " flume.surge.erf_pressure = 1");
        }
        const bool water = query_finite(pp, "surge.water_density", in.surge_water_density);
        if (!(in.surge_water_density >= 500.0 && in.surge_water_density <= 2000.0)) {
            amrex::Abort("flume.surge.water_density must be >= 500 and <= 2000 (kg/m3); it is "
                         + all_digits(in.surge_water_density));
        }
        if (water && !in.surge) {
            defer("flume.surge.water_density is read only with flume.surge.wind,"
                  " flume.surge.pressure_gradient, flume.surge.file, flume.surge.wind_grids,"
                  " flume.surge.pressure_grids, flume.surge.erf_wind = 1 or"
                  " flume.surge.erf_pressure = 1");
        }
    }

    // init.surface_slope, init.surface_curvature: optional, finite
    const bool surface_slope = query_finite_pair(pp, "init.surface_slope", in.init_surface_slope);
    const bool surface_curvature = query_finite(pp, "init.surface_curvature",
                                                in.init_surface_curvature);
    if (surface_slope && !in.init_surface_elevation.has_value()) {
        defer("flume.init.surface_slope needs flume.init.surface_elevation: the elevation of"
              " the surface at the centre of the domain");
    }
    if (surface_curvature && !in.init_surface_elevation.has_value()) {
        defer("flume.init.surface_curvature needs flume.init.surface_elevation: the elevation"
              " of the surface at the centre of the domain");
    }
    // init.wave_amplitude: optional, finite; init.wave_direction: x or y
    const bool wave_amplitude = query_finite(pp, "init.wave_amplitude", in.init_wave_amplitude);
    const bool wave = wave_amplitude && in.init_wave_amplitude != amrex::Real(0.0);
    if (wave_amplitude && !in.init_surface_elevation.has_value()) {
        defer("flume.init.wave_amplitude needs flume.init.surface_elevation: the elevation"
              " of the level surface the wave is added to");
    }
    if (pp.contains("init.wave_direction")) {
        require_count(pp, "init.wave_direction", 1);
        std::string v;
        pp.get("init.wave_direction", v);
        if (v == "x") {
            in.init_wave_direction = 0;
        } else if (v == "y") {
            in.init_wave_direction = 1;
        } else {
            amrex::Abort("flume.init.wave_direction must be x or y; it is " + v);
        }
        if (!wave) { defer("flume.init.wave_direction needs flume.init.wave_amplitude (not 0)"); }
    }
    if (wave && (surface_slope || surface_curvature)) {
        defer("flume.init.wave_amplitude cannot be used with flume.init.surface_slope or"
              " flume.init.surface_curvature: the wave is added to a level surface");
    }
    if (wave && in.periodic[in.init_wave_direction] != 1) {
        defer("flume.init.wave_amplitude needs flume.periodic = 1 along"
              " flume.init.wave_direction: one wavelength spans the domain");
    }
    if (query_finite_pair(pp, "init.velocity", in.init_velocity)
        && !in.init_surface_elevation.has_value()) {
        defer("flume.init.velocity needs flume.init.surface_elevation: without a water"
              " surface the domain starts dry");
    }

    // init.dam_position, init.dam_surface_elevation, init.dam_direction: a dam
    // needs the surface on both of its sides, and the other two keys need a dam.
    {
        amrex::Real v = amrex::Real(0.0);
        if (query_finite(pp, "init.dam_position", v)) { in.init_dam_position = v; }
    }
    const bool dam = in.init_dam_position.has_value();
    const bool dam_surface = query_finite(pp, "init.dam_surface_elevation",
                                          in.init_dam_surface_elevation);
    if (pp.contains("init.dam_direction")) {
        require_count(pp, "init.dam_direction", 1);
        std::string v;
        pp.get("init.dam_direction", v);
        if (v == "x") {
            in.init_dam_direction = 0;
        } else if (v == "y") {
            in.init_dam_direction = 1;
        } else {
            amrex::Abort("flume.init.dam_direction must be x or y; it is " + v);
        }
        if (!dam) { defer("flume.init.dam_direction needs flume.init.dam_position"); }
    }
    // The velocity beyond the dam is that of the near side unless given.
    in.init_dam_velocity = in.init_velocity;
    if (query_finite_pair(pp, "init.dam_velocity", in.init_dam_velocity) && !dam) {
        defer("flume.init.dam_velocity needs flume.init.dam_position");
    }
    if (dam_surface && !dam) {
        defer("flume.init.dam_surface_elevation needs flume.init.dam_position");
    }
    if (dam && !in.init_surface_elevation.has_value()) {
        defer("flume.init.dam_position needs flume.init.surface_elevation: the water"
              " surface on the low-coordinate side of the dam");
    }
    if (dam && !dam_surface) {
        defer("flume.init.dam_position needs flume.init.dam_surface_elevation: the"
              " water surface on the high-coordinate side of the dam");
    }
    if (dam && surface_slope) {
        defer("flume.init.surface_slope cannot be used with flume.init.dam_position: the"
              " surface on each side of a dam is level");
    }
    if (dam && wave) {
        defer("flume.init.wave_amplitude cannot be used with flume.init.dam_position: the"
              " surface on each side of a dam is level");
    }
    if (dam && surface_curvature) {
        defer("flume.init.surface_curvature cannot be used with flume.init.dam_position: the"
              " surface on each side of a dam is level");
    }

    // channels.names and channels.<name>.*: a file of rows, a Manning
    // coefficient, an optional inflow at the upstream end and the outlet.
    if (pp.contains("channels.names")) {
        std::vector<std::string> names;
        pp.getarr("channels.names", names);
        for (const auto& name : names) {
            check_name("channels.names", name);
            for (const auto& f : in.channels) {
                if (f.name == name) { amrex::Abort("flume.channels.names lists " + name + " twice"); }
            }
            // channel_<name>_inflow, _outflow and _storage are the columns of
            // channel <name>: a name ending in one of them would clash.
            for (const std::string tail : {"_inflow", "_outflow", "_storage"}) {
                if (ends_with(name, tail)) {
                    amrex::Abort("flume.channels.names: a name must not end in _inflow, _outflow"
                                 " or _storage (the water-balance columns channel_<name>_inflow,"
                                 " _outflow and _storage belong to channel <name>); it is \""
                                 + name + "\"");
                }
            }
            ChannelSpec c;
            c.name = name;
            const std::string key = "channels." + name + ".";
            bool complete = true;
            if (!query_file(pp, key + "file", c.file,
                            "a file of rows x y width bed_elevation, m")) {
                defer("flume.channels.names lists " + name + ", which needs flume." + key
                      + "file: one row per cell, x y width bed_elevation in m, upstream first");
                complete = false;
            }
            if (query_finite(pp, key + "manning", c.manning)) {
                if (!(c.manning > amrex::Real(0.0)) || c.manning > amrex::Real(1.0)) {
                    amrex::Abort("flume." + key + "manning must be above 0 and at most 1 s/m^(1/3);"
                                 " it is " + all_digits(c.manning));
                }
            } else {
                defer("flume.channels.names lists " + name + ", which needs flume." + key
                      + "manning (the Manning coefficient of the channel, s/m^(1/3))");
                complete = false;
            }
            double q = 0.0;
            if (query_finite(pp, key + "inflow", q)) {
                if (!(q >= 0.0) || q > 1e6) {
                    amrex::Abort("flume." + key + "inflow must be from 0 to 1e6 m3/s; it is "
                                 + all_digits(q));
                }
                c.inflow = q;
            }
            const bool has_file = query_file(pp, key + "inflow_file", c.inflow_file,
                                             "a hydrograph file (a time in s and a discharge in"
                                             " m3/s per line)");
            if (c.inflow.has_value() && has_file) {
                amrex::Abort("flume." + key + "inflow and flume." + key + "inflow_file cannot both"
                             " be given: one discharge enters at the upstream end");
            }
            if (pp.contains(key + "interpolation")) {
                read_interpolation(pp, key + "interpolation", c.interpolation);
                if (!has_file) {
                    defer("flume." + key + "interpolation is read only with flume." + key
                          + "inflow_file");
                }
            }
            amrex::Real hb = amrex::Real(0.0);
            if (query_finite(pp, key + "inflow_depth", hb)) {
                if (!(hb > amrex::Real(0.0)) || hb > amrex::Real(1e3)) {
                    amrex::Abort("flume." + key + "inflow_depth must be above 0 and at most"
                                 " 1e3 m; it is " + all_digits(hb));
                }
                c.inflow_depth = hb;
                if (!c.inflow.has_value() && !has_file) {
                    defer("flume." + key + "inflow_depth is read only with flume." + key
                          + "inflow or flume." + key + "inflow_file");
                }
            }
            bool level = false;
            if (pp.contains(key + "outlet")) {
                require_count(pp, key + "outlet", 1);
                std::string v;
                pp.get(key + "outlet", v);
                if (v == "free") {
                    c.outlet = ChannelOutlet::free;
                } else if (v == "level") {
                    c.outlet = ChannelOutlet::level;
                    level = true;
                } else if (v == "wall") {
                    c.outlet = ChannelOutlet::wall;
                } else {
                    amrex::Abort("flume." + key + "outlet must be free, level or wall; it is " + v);
                }
            } else {
                defer("flume.channels.names lists " + name + ", which needs flume." + key
                      + "outlet (free, level or wall: how the downstream end lets water out)");
                complete = false;
            }
            const bool has_level = query_finite(pp, key + "outlet_level", c.outlet_level);
            if (has_level && std::abs(c.outlet_level) > amrex::Real(1e5)) {
                amrex::Abort("flume." + key + "outlet_level must be from -1e5 to 1e5 m; it is "
                             + all_digits(c.outlet_level));
            }
            if (has_level && !level) {
                defer("flume." + key + "outlet_level is read only with flume." + key
                      + "outlet = level");
            }
            if (level && !has_level) {
                defer("flume." + key + "outlet = level needs flume." + key
                      + "outlet_level (the water level outside the downstream end, m)");
                complete = false;
            }
            if (complete) { in.channels.push_back(c); }
        }
        // The initial state of a channel is the level surface of
        // flume.init.surface_elevation, or dry.
        if (!in.channels.empty()) {
            const bool flat = !in.init_dam_position.has_value()
                && in.init_wave_amplitude == amrex::Real(0.0)
                && in.init_surface_slope[0] == amrex::Real(0.0)
                && in.init_surface_slope[1] == amrex::Real(0.0)
                && in.init_surface_curvature == amrex::Real(0.0);
            if (!flat) {
                amrex::Abort("flume.channels.names cannot be used with flume.init.dam_position,"
                             " flume.init.wave_amplitude, flume.init.surface_slope or"
                             " flume.init.surface_curvature: a channel starts from the level"
                             " surface of flume.init.surface_elevation, or dry");
            }
            if (in.init_velocity[0] != amrex::Real(0.0) || in.init_velocity[1] != amrex::Real(0.0)) {
                amrex::Abort("flume.channels.names cannot be used with a flume.init.velocity other"
                             " than 0 0: a channel starts at rest, and a floodplain moving over it"
                             " would not");
            }
        }
    }

    // sediment.*: the seven physical keys together or none; the others only
    // with them. The sediment moves with the water of the fluxes between
    // cells; features that move water by other paths, and with bed_change =
    // 1 features that keep the bed of the start, are not allowed with it
    // (FLUME_Sediment.H).
    {
        struct Key
        {
            const char* name;
            double* value;
            double lo;
            bool lo_open;
            double hi;
            bool hi_open;
            const char* unit;
        };
        const Key keys[7] = {
            {"erosion_coefficient", &in.sediment_erosion_coefficient, 0.0, false, 1.0e6, false, "m^1.2"},
            {"critical_shields", &in.sediment_critical_shields, 0.0, true, 10.0, false, "no unit"},
            {"grain_diameter", &in.sediment_grain_diameter, 0.0, true, 1.0, false, "m"},
            {"relative_density", &in.sediment_relative_density, 0.0, true, 20.0, false, "no unit"},
            {"settling_velocity", &in.sediment_settling_velocity, 0.0, false, 10.0, false, "m/s"},
            {"hindered_exponent", &in.sediment_hindered_exponent, 0.0, false, 10.0, false, "no unit"},
            {"porosity", &in.sediment_porosity, 0.0, false, 1.0, true, "no unit"}};
        bool given[7] = {};
        bool any = false;
        for (int q = 0; q < 7; ++q) {
            const std::string key = std::string("sediment.") + keys[q].name;
            given[q] = query_finite(pp, key, *keys[q].value);
            if (!given[q]) { continue; }
            any = true;
            const double v = *keys[q].value;
            const bool ok = (keys[q].lo_open ? v > keys[q].lo : v >= keys[q].lo)
                            && (keys[q].hi_open ? v < keys[q].hi : v <= keys[q].hi);
            if (!ok) {
                amrex::Abort("flume." + key + " must be " + (keys[q].lo_open ? "> " : ">= ")
                             + all_digits(keys[q].lo) + " and " + (keys[q].hi_open ? "< " : "<= ")
                             + all_digits(keys[q].hi) + " (" + keys[q].unit + "); it is "
                             + all_digits(v));
            }
        }
        in.sediment = any;
        if (any) {
            for (int q = 0; q < 7; ++q) {
                if (!given[q]) {
                    defer(std::string("flume.sediment.") + keys[q].name
                          + " is required when any of flume.sediment.erosion_coefficient,"
                            " critical_shields, grain_diameter, relative_density,"
                            " settling_velocity, hindered_exponent and porosity is given:"
                            " the sediment needs all seven");
                }
            }
        }
        if (query_finite(pp, "sediment.initial_concentration", in.sediment_initial_concentration)) {
            if (!any) {
                defer("flume.sediment.initial_concentration is read only with the"
                      " flume.sediment.* keys");
            } else if (!(in.sediment_initial_concentration >= 0.0
                         && in.sediment_initial_concentration <= 1.0 - in.sediment_porosity)) {
                amrex::Abort("flume.sediment.initial_concentration must be >= 0 and <= 1 -"
                             " flume.sediment.porosity (" + all_digits(1.0 - in.sediment_porosity)
                             + "); it is " + all_digits(in.sediment_initial_concentration));
            }
        }
        if (query_int(pp, "sediment.bed_change", 0, 1, in.sediment_bed_change) && !any) {
            defer("flume.sediment.bed_change is read only with the flume.sediment.* keys");
        }
        if (pp.contains("sediment.burn_erosion_factors")) {
            const int have = pp.countval("sediment.burn_erosion_factors");
            if (have != 3) {
                amrex::Abort("flume.sediment.burn_erosion_factors needs exactly 3 values (classes"
                             " 1, 2 and 3); it has " + std::to_string(have));
            }
            amrex::Vector<double> v;
            pp.getarr("sediment.burn_erosion_factors", v);
            amrex::Array<double, 3> f{};
            for (int q = 0; q < 3; ++q) {
                if (!(std::isfinite(v[q]) && v[q] > 0.0 && v[q] <= 1.0e6)) {
                    amrex::Abort("flume.sediment.burn_erosion_factors: each factor must be > 0"
                                 " and <= 1e6; the factor of class " + std::to_string(q + 1)
                                 + " is " + all_digits(v[q]));
                }
                f[q] = v[q];
            }
            in.sediment_burn_erosion_factors = f;
            if (!any) {
                defer("flume.sediment.burn_erosion_factors is read only with the"
                      " flume.sediment.* keys");
            } else if (in.burn_severity_file.empty()) {
                defer("flume.sediment.burn_erosion_factors is read only with"
                      " flume.burn.severity_file: the factors act by severity class");
            } else if (!(in.sediment_erosion_coefficient > 0.0)) {
                defer("flume.sediment.burn_erosion_factors is read only with"
                      " flume.sediment.erosion_coefficient above 0: the factors multiply it");
            }
        }
        if (any) {
            // Water these features move does not carry its sediment.
            const std::pair<bool, const char*> moves[5] = {
                {!in.culverts.empty(), "flume.culverts.names"},
                {!in.pumps.empty(), "flume.pumps.names"},
                // Before the drains: a network needs inlets, and the first
                // message is the one shown.
                {!in.sewer_inp_file.empty(), "flume.sewer.inp_file"},
                {!in.drains.empty(), "flume.drains.names"},
                {!in.channels.empty(), "flume.channels.names"}};
            for (const auto& m : moves) {
                if (m.first) {
                    defer(std::string("The flume.sediment.* keys cannot be used with ") + m.second
                          + ": the water it moves would leave its sediment behind");
                }
            }
            if (in.sediment_erosion_coefficient > 0.0 && in.friction_manning <= amrex::Real(0.0)
                && in.friction_manning_file.empty()) {
                defer("flume.sediment.erosion_coefficient above 0 needs Manning friction"
                      " (flume.friction.manning or flume.friction.manning_file): the bed shear"
                      " of the erosion law is the Manning stress");
            }
        }
        if (any && in.sediment_bed_change == 1) {
            // These features keep the bed of the start.
            bool levels = false;
            for (const auto& g : in.gauges) { levels = levels || g.critical_elevation.has_value(); }
            bool segment = false;
            for (const auto& s : in.bc_segments) {
                segment = segment || s.type == BoundaryType::normal_depth
                          || s.type == BoundaryType::rating_curve;
            }
            const bool pressure = in.surge_pressure_gradient[0] != 0.0
                                  || in.surge_pressure_gradient[1] != 0.0
                                  || !in.surge_file.empty() || !in.surge_pressure_grids.empty()
                                  || in.surge_erf_pressure;
            const std::pair<bool, const char*> fixed[7] = {
                {!in.weirs.empty(), "flume.weirs.names"},
                {!in.bridges.empty(), "flume.bridges.names"},
                {!in.buildings_file.empty(), "flume.buildings.file"},
                {in.bed_erf_terrain, "flume.bed.erf_terrain = 1"},
                {levels, "flume.gauges.<name>.critical_elevation"},
                {segment, "a normal_depth or rating_curve segment (flume.bc.<name>.type)"},
                {pressure, "an air pressure (flume.surge.pressure_gradient, .file,"
                           " .pressure_grids or .erf_pressure)"}};
            for (const auto& m : fixed) {
                if (m.first) {
                    defer(std::string("flume.sediment.bed_change = 1 cannot be used with ")
                          + m.second + ": it keeps the bed elevation of the start");
                }
            }
        }
    }

    // debris.*: a concentration that is not transported. With the
    // flume.sediment.* keys the quadratic law takes the transported
    // concentration of each cell instead.
    {
        const bool quadratic = in.friction_model == FrictionModel::quadratic;
        double c = 0.0;
        if (query_finite(pp, "debris.concentration", c)) {
            if (!(c > 0.0 && c <= 0.7)) {
                amrex::Abort("flume.debris.concentration must be > 0 and <= 0.7 (no unit); it is "
                             + all_digits(c));
            }
            in.debris_concentration = c;
            bool enters = !in.inflows.empty();
            for (const auto& seg : in.bc_segments) {
                enters = enters || seg.type == BoundaryType::discharge;
            }
            for (const auto& ch : in.channels) {
                enters = enters || ch.inflow.has_value() || !ch.inflow_file.empty();
            }
            if (in.sediment) {
                defer("flume.debris.concentration cannot be used with the flume.sediment.* keys:"
                      " the sediment gives the concentration of each cell");
            } else if (!quadratic && !enters) {
                defer("flume.debris.concentration is read only with flume.friction.model ="
                      " quadratic, or with a discharge that enters (flume.bc.<name>.type ="
                      " discharge, flume.inflows.names or flume.channels.<name>.inflow or"
                      " .inflow_file) to bulk");
            }
        }
        if (query_finite(pp, "debris.relative_density", in.debris_relative_density)) {
            if (!(in.debris_relative_density > 0.0 && in.debris_relative_density <= 20.0)) {
                amrex::Abort("flume.debris.relative_density must be > 0 and <= 20 (no unit); it is "
                             + all_digits(in.debris_relative_density));
            }
            if (!quadratic || !in.debris_concentration) {
                defer("flume.debris.relative_density is read only with flume.friction.model ="
                      " quadratic and flume.debris.concentration (with the flume.sediment.* keys"
                      " the quadratic law takes flume.sediment.relative_density)");
            }
        }
        if (quadratic && !in.sediment && !in.debris_concentration) {
            defer("flume.friction.model = quadratic needs a concentration:"
                  " flume.debris.concentration, or the flume.sediment.* keys");
        }
    }

    // A key in the flume namespace that nothing above read is an error. The
    // keys go on the one line of the message: an MPI launcher can forward the
    // last line of a multi-line abort message on stdout (CI runs 47996897048
    // and 48218896668), and then stderr holds the heading without the keys.
    if (amrex::ParmParse::hasUnusedInputs("flume")) {
        std::string msg = "Unknown key(s) in the flume namespace:";
        const char* sep = " ";
        for (const auto& s : amrex::ParmParse::getUnusedInputs("flume")) {
            msg += sep;
            msg += s;
            sep = "; ";
        }
        amrex::Abort(msg);
    }
    if (!needs.empty()) { amrex::Abort(needs); }

    if (dam) {
        // A cell is on the low side when its centre is below the dam (as
        // fill_state_dam computes it). Each side must hold at least one cell:
        // otherwise the keys of the other side would be read and not used.
        const int d = in.init_dam_direction;
        const amrex::Real x = *in.init_dam_position;
        const amrex::Real dx = (in.prob_hi[d] - in.prob_lo[d]) / static_cast<amrex::Real>(in.n_cell[d]);
        const amrex::Real first = in.prob_lo[d] + amrex::Real(0.5) * dx;
        const amrex::Real last = in.prob_lo[d]
                                 + (static_cast<amrex::Real>(in.n_cell[d] - 1) + amrex::Real(0.5)) * dx;
        if (!(x > first && x <= last)) {
            std::string msg = "flume.init.dam_position must leave a cell centre on each side of the"
                              " dam: it must be > ";
            msg += all_digits(first);
            msg += " and <= ";
            msg += all_digits(last);
            msg += " in ";
            msg += dir_name[d];
            msg += " (flume.prob_lo, flume.prob_hi and flume.n_cell set these); it is ";
            msg += all_digits(x);
            amrex::Abort(msg);
        }
    }

    return in;
}

} // namespace flume
