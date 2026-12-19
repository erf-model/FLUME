#include "FLUME_Burn.H"
#include "FLUME_Checkpoint.H"
#include "FLUME_Raster.H"
#include "FLUME_Text.H"
#include "FLUME_TimeTable.H"

#include <AMReX.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_ParReduce.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <sstream>

namespace flume {

namespace {

const char* const class_name[Burn::n_classes] = {"unburned", "low", "moderate", "high"};
const char* const column_name[Burn::n_columns] = {"conductivity", "manning", "canopy"};

//! The ordinal of entry `n` (from 0) of the table, for messages.
std::string
entry (std::size_t n)
{
    return "entry " + std::to_string(n + 1);
}

//! Number of valid cells, over all ranks, that are not of a class 0 to 3.
//! Collective. A free function: nvcc does not accept a device lambda in a
//! constructor.
amrex::Long
count_not_class (const amrex::MultiFab& cls)
{
    const auto& a = cls.const_arrays();
    amrex::Long bad = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpSum>{},
                                       amrex::TypeList<amrex::Long>{}, cls, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            -> amrex::GpuTuple<amrex::Long>
        {
            const amrex::Real s = a[box_no](i, j, k);
            const bool ok = s == amrex::Real(0.0) || s == amrex::Real(1.0)
                            || s == amrex::Real(2.0) || s == amrex::Real(3.0);
            return {ok ? amrex::Long(0) : amrex::Long(1)};
        });
    amrex::ParallelDescriptor::ReduceLongSum(bad);
    return bad;
}

//! Number of this rank's valid cells of class `c`.
amrex::Long
count_class (const amrex::MultiFab& cls, int c)
{
    const auto& a = cls.const_arrays();
    const auto rc = static_cast<amrex::Real>(c);
    return amrex::ParReduce(amrex::TypeList<amrex::ReduceOpSum>{},
                            amrex::TypeList<amrex::Long>{}, cls, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            -> amrex::GpuTuple<amrex::Long>
        {
            return {a[box_no](i, j, k) == rc ? amrex::Long(1) : amrex::Long(0)};
        });
}

} // namespace

Burn::Burn (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
            const amrex::DistributionMapping& dm)
    : m_class(ba, dm, 1, 0),
      m_recovery(in.burn_recovery),
      m_time_since_fire(in.burn_time_since_fire),
      m_file(in.burn_severity_file),
      m_table(in.burn_table),
      m_recovery_table(in.burn_recovery_table)
{
    const std::string tkey = "flume.burn.table (" + m_table + ")";

    // The table: lines of a class and three factors, each checked below.
    const double big = std::numeric_limits<double>::max();
    std::vector<std::vector<double>> v(1 + n_columns);
    read_columns("flume.burn.table", m_table,
                 {{"class", "", big},
                  {"conductivity factor", "", big},
                  {"manning factor", "", big},
                  {"canopy factor", "", big}},
                 v);
    for (auto& row : m_factor) {
        for (auto& f : row) { f = amrex::Real(1.0); }
    }
    amrex::Array<amrex::Array<double, n_columns>, n_classes> f0{};
    for (auto& row : f0) {
        for (auto& f : row) { f = 1.0; }
    }
    bool seen[n_classes] = {false, false, false, false};
    for (std::size_t n = 0; n < v[0].size(); ++n) {
        const double c = v[0][n];
        if (!(c == 1.0 || c == 2.0 || c == 3.0)) {
            amrex::Abort(tkey + ", " + entry(n) + ": the class must be 1 (low), 2 (moderate) or"
                         " 3 (high); it is " + all_digits(c)
                         + (c == 0.0 ? " (class 0, unburned, keeps every parameter and has no"
                                       " entry)" : ""));
        }
        const int cls = static_cast<int>(c);
        if (seen[cls]) {
            amrex::Abort(tkey + ", " + entry(n) + ": class " + std::to_string(cls)
                         + " is given twice");
        }
        seen[cls] = true;
        for (int q = 0; q < n_columns; ++q) {
            const double f = v[1 + q][n];
            if (!(f > 0.0 && f <= 1.0)) {
                amrex::Abort(tkey + ", " + entry(n) + " (class " + std::to_string(cls) + "): the "
                             + column_name[q] + " factor must be above 0 and at most 1; it is "
                             + all_digits(f));
            }
            // A factor that the precision of the build rounds to 0 or to a
            // subnormal number (below about 1.2e-38 in single precision)
            // would switch the process off, or nearly, in the cells of the
            // class.
            const auto fr = static_cast<amrex::Real>(f);
            if (!(fr >= std::numeric_limits<amrex::Real>::min())) {
                amrex::Abort(tkey + ", " + entry(n) + " (class " + std::to_string(cls) + "): the "
                             + column_name[q] + " factor " + all_digits(f)
                             + " is below the smallest normal number of the build ("
                             + all_digits(std::numeric_limits<amrex::Real>::min()) + ")");
            }
            m_factor[cls][q] = fr;
            f0[cls][q] = f;
        }
    }
    for (int cls = 1; cls < n_classes; ++cls) {
        if (!seen[cls]) {
            amrex::Abort(tkey + ": class " + std::to_string(cls) + " (" + class_name[cls]
                         + ") has no entry: the table needs one line for each of the classes"
                           " 1, 2 and 3");
        }
    }

    // A factor other than 1 must act on a process of the run.
    const bool has_process[n_columns] = {
        in.infiltration_type == InfiltrationType::green_ampt,
        !in.friction_manning_file.empty() || in.friction_manning > amrex::Real(0.0),
        in.interception};
    const char* const process[n_columns] = {
        ("Green-Ampt infiltration (flume.infiltration.type = green_ampt; SMA infiltration"
         " has no burn factor)"),
        ("Manning friction (flume.friction.manning above 0 or flume.friction.manning_file; the"
         " Voellmy law has none)"),
        "interception (flume.interception.capacity or flume.interception.capacity_file)"};
    for (int q = 0; q < n_columns; ++q) {
        if (has_process[q]) { continue; }
        for (int cls = 1; cls < n_classes; ++cls) {
            if (m_factor[cls][q] != amrex::Real(1.0)) {
                amrex::Abort(tkey + ": class " + std::to_string(cls) + " has a " + column_name[q]
                             + " factor of " + all_digits(m_factor[cls][q])
                             + ", but the run has no " + process[q]
                             + ": give 1, or add the process");
            }
        }
    }

    m_table_factor = m_factor;
    if (m_recovery != BurnRecovery::none) {
        bool all_one = true;
        for (int cls = 1; cls < n_classes; ++cls) {
            for (int q = 0; q < n_columns; ++q) {
                all_one = all_one && m_factor[cls][q] == amrex::Real(1.0);
            }
        }
        if (all_one) {
            amrex::Abort("flume.burn.recovery: every factor of " + tkey
                         + " is 1, so recovery would change nothing: remove"
                           " flume.burn.recovery, flume.burn.recovery_table and"
                           " flume.burn.time_since_fire");
        }
        apply_recovery(f0);
    }

    // The class grid: whole numbers 0 to 3.
    const Raster r = read_raster("burn.severity_file", m_file, geom);
    sample_nearest(m_class, 0, r, geom);
    const amrex::Long bad = count_not_class(m_class);
    if (bad > 0) {
        amrex::Abort("flume.burn.severity_file (" + m_file + "): " + std::to_string(bad)
                     + " cell(s) of the domain take a value that is not a class 0 (unburned),"
                       " 1 (low), 2 (moderate) or 3 (high)");
    }
    amrex::Long count[n_classes] = {0, 0, 0, 0};
    for (int cls = 0; cls < n_classes; ++cls) { count[cls] = count_class(m_class, cls); }
    amrex::ParallelDescriptor::ReduceLongSum(count, n_classes);

    std::ostringstream msg;
    msg << "FLUME: burn: severity from " << m_file << ":";
    for (int cls = 0; cls < n_classes; ++cls) {
        msg << (cls == 0 ? " " : ", ") << count[cls] << " " << class_name[cls];
    }
    msg << " cell(s)\n";
    for (int cls = 1; cls < n_classes; ++cls) {
        msg << "FLUME: burn: class " << cls << " (" << class_name[cls] << "):";
        for (int q = 0; q < n_columns; ++q) {
            msg << (q == 0 ? " " : ", ") << column_name[q] << " x " << all_digits(m_factor[cls][q]);
            if (m_recovery != BurnRecovery::none) {
                msg << " (" << all_digits(m_table_factor[cls][q]) << " at the fire, recovery time "
                    << all_digits(m_recovery_time[cls][q]) << " days)";
            }
        }
        msg << " (" << m_table << ")\n";
    }
    if (m_recovery != BurnRecovery::none) {
        msg << "FLUME: burn: "
            << (m_recovery == BurnRecovery::exponential ? "exponential" : "linear")
            << " recovery, " << all_digits(m_time_since_fire) << " day(s) since the fire ("
            << m_recovery_table << "); held for the whole run\n";
    }
    msg << "FLUME: burn: the factors act on the values the sources print below\n";
    amrex::Print() << msg.str();
}

void
Burn::apply_recovery (const amrex::Array<amrex::Array<double, n_columns>, n_classes>& f0)
{
    const std::string tkey = "flume.burn.recovery_table (" + m_recovery_table + ")";
    const double big = std::numeric_limits<double>::max();
    std::vector<std::vector<double>> v(1 + n_columns);
    read_columns("flume.burn.recovery_table", m_recovery_table,
                 {{"class", "", big},
                  {"conductivity recovery time", "days", big},
                  {"manning recovery time", "days", big},
                  {"canopy recovery time", "days", big}},
                 v);
    bool seen[n_classes] = {false, false, false, false};
    for (std::size_t n = 0; n < v[0].size(); ++n) {
        const double c = v[0][n];
        if (!(c == 1.0 || c == 2.0 || c == 3.0)) {
            amrex::Abort(tkey + ", " + entry(n) + ": the class must be 1 (low), 2 (moderate) or"
                         " 3 (high); it is " + all_digits(c)
                         + (c == 0.0 ? " (class 0, unburned, has nothing to recover and has no"
                                       " entry)" : ""));
        }
        const int cls = static_cast<int>(c);
        if (seen[cls]) {
            amrex::Abort(tkey + ", " + entry(n) + ": class " + std::to_string(cls)
                         + " is given twice");
        }
        seen[cls] = true;
        for (int q = 0; q < n_columns; ++q) {
            const double tr = v[1 + q][n];
            if (!(tr > 0.0)) {
                amrex::Abort(tkey + ", " + entry(n) + " (class " + std::to_string(cls) + "): the "
                             + column_name[q] + " recovery time must be above 0 (days); it is "
                             + all_digits(tr));
            }
            m_recovery_time[cls][q] = tr;
        }
    }
    for (int cls = 1; cls < n_classes; ++cls) {
        if (!seen[cls]) {
            amrex::Abort(tkey + ": class " + std::to_string(cls) + " (" + class_name[cls]
                         + ") has no entry: the table needs one line for each of the classes"
                           " 1, 2 and 3");
        }
    }

    // f = f0 + (1 - f0) r in double, rounded once (FLUME_Burn.H). t / T is
    // >= 0; it overflows to +inf for a very small T and a large t, and r is
    // then 1 for both laws.
    const double t = m_time_since_fire;
    for (int cls = 1; cls < n_classes; ++cls) {
        for (int q = 0; q < n_columns; ++q) {
            const double x = t / m_recovery_time[cls][q];
            const double r = m_recovery == BurnRecovery::exponential ? -std::expm1(-x)
                                                                     : std::min(x, 1.0);
            const double f = f0[cls][q] + (1.0 - f0[cls][q]) * r;
            m_factor[cls][q] = static_cast<amrex::Real>(std::min(f, 1.0));
        }
    }
}

void
Burn::scale (amrex::MultiFab& field, Column c) const
{
    AMREX_ALWAYS_ASSERT(field.boxArray() == m_class.boxArray()
                        && field.DistributionMap() == m_class.DistributionMap());
    amrex::GpuArray<amrex::Real, n_classes> f{};
    for (int cls = 0; cls < n_classes; ++cls) { f[cls] = m_factor[cls][c]; }
    const auto& cl = m_class.const_arrays();
    const auto& p = field.arrays();
    amrex::ParallelFor(field, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            p[box_no](i, j, k) *= f[static_cast<int>(cl[box_no](i, j, k))];
        });
    amrex::Gpu::streamSynchronize();
}

void
Burn::write_checkpoint (CheckpointWriter& chk) const
{
    std::vector<double> f;
    for (int cls = 1; cls < n_classes; ++cls) {
        for (int q = 0; q < n_columns; ++q) {
            f.push_back(static_cast<double>(m_table_factor[cls][q]));
        }
    }
    chk.put("burn/factors", f);
    if (m_recovery != BurnRecovery::none) {
        // The law (1 exponential, 2 linear), the time since the fire and
        // the recovery times of classes 1 to 3.
        std::vector<double> r{m_recovery == BurnRecovery::exponential ? 1.0 : 2.0,
                              m_time_since_fire};
        for (int cls = 1; cls < n_classes; ++cls) {
            for (int q = 0; q < n_columns; ++q) { r.push_back(m_recovery_time[cls][q]); }
        }
        chk.put("burn/recovery", r);
    }
    chk.put_multifab("burn_severity", m_class);
}

void
Burn::read_checkpoint (const CheckpointReader& chk) const
{
    if (!chk.has("burn/factors")) {
        chk.fail("it holds no burn severity (it was written without flume.burn.severity_file);"
                 " a run continued from it cannot add one");
    }
    const std::vector<double> f = chk.get("burn/factors", (n_classes - 1) * n_columns);
    std::size_t n = 0;
    for (int cls = 1; cls < n_classes; ++cls) {
        for (int q = 0; q < n_columns; ++q, ++n) {
            if (f[n] != static_cast<double>(m_table_factor[cls][q])) {
                chk.fail("its burn table differs from flume.burn.table (" + m_table + "): class "
                         + std::to_string(cls) + " had a " + column_name[q] + " factor of "
                         + all_digits(f[n]) + "; the table gives "
                         + all_digits(m_table_factor[cls][q]));
            }
        }
    }
    const bool had = chk.has("burn/recovery");
    if (had && m_recovery == BurnRecovery::none) {
        chk.fail("it holds a burn recovery (flume.burn.recovery), but the inputs have none");
    }
    if (!had && m_recovery != BurnRecovery::none) {
        chk.fail("it holds no burn recovery (it was written without flume.burn.recovery);"
                 " a run continued from it cannot add one");
    }
    if (had) {
        const std::vector<double> r = chk.get("burn/recovery", 2 + (n_classes - 1) * n_columns);
        const double law = m_recovery == BurnRecovery::exponential ? 1.0 : 2.0;
        if (r[0] != 1.0 && r[0] != 2.0) {
            chk.fail("its burn recovery law code is " + all_digits(r[0])
                     + "; it must be 1 (exponential) or 2 (linear)");
        }
        if (r[0] != law) {
            chk.fail(std::string("its burn recovery law was ") + (r[0] == 1.0 ? "exponential"
                                                                              : "linear")
                     + "; flume.burn.recovery gives "
                     + (law == 1.0 ? "exponential" : "linear"));
        }
        if (r[1] != m_time_since_fire) {
            chk.fail("its time since the fire was " + all_digits(r[1])
                     + " days; flume.burn.time_since_fire gives " + all_digits(m_time_since_fire));
        }
        std::size_t k = 2;
        for (int cls = 1; cls < n_classes; ++cls) {
            for (int q = 0; q < n_columns; ++q, ++k) {
                if (r[k] != m_recovery_time[cls][q]) {
                    chk.fail("its burn recovery times differ from flume.burn.recovery_table ("
                             + m_recovery_table + "): class " + std::to_string(cls) + " had a "
                             + column_name[q] + " recovery time of " + all_digits(r[k])
                             + " days; the table gives " + all_digits(m_recovery_time[cls][q]));
                }
            }
        }
    }
    amrex::MultiFab was(m_class.boxArray(), m_class.DistributionMap(), 1, 0);
    chk.get_multifab("burn_severity", was);
    amrex::MultiFab::Subtract(was, m_class, 0, 0, 1, 0);
    if (was.norm0(0, 0) != amrex::Real(0.0)) {
        chk.fail("its burn severity differs from that of flume.burn.severity_file (" + m_file
                 + ") in at least one cell");
    }
}

} // namespace flume
