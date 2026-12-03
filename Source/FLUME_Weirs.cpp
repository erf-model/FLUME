#include "FLUME_Weirs.H"
#include "FLUME_FaceLine.H"
#include "FLUME_Riemann.H"
#include "FLUME_State.H"
#include "FLUME_TimeTable.H"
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
#include <iomanip>
#include <limits>
#include <sstream>
#include <utility>

namespace flume {

namespace {

//! The fluxes of the faces `faces` (across direction `d`) of one weir.
//! `count` holds the number of weir faces of each cell and `cap` the cell
//! size across the weir over the step of the stage.
void
set_weir_fluxes (amrex::MultiFab& flux_d, const amrex::MultiFab& state,
                 const amrex::MultiFab& bed, const amrex::iMultiFab& count,
                 const amrex::Box& faces, int d, amrex::Real crest, amrex::Real coefficient,
                 amrex::Real cap, amrex::Real gravity, amrex::Real dry_depth, int order,
                 bool wet_bed_slope)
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
                // own in fix_bed_source.
                const FaceDepths hs =
                    scheme_face_depths(a, z, L, R, e, i_norm, i_tang, dry_depth, order, wet_bed_slope);
                f(i, j, k, State::h) = mass;
                f(i, j, k, i_norm) = mass * un + half * gravity * hs.hi * hs.hi;
                f(i, j, k, i_tang) = mass * ut;
            });
    }
}

//! The largest head over the crest `crest`, h + z - crest, of the cells of
//! `cells` with a depth above `dry_depth`, on this rank; the lowest real when
//! none is.
amrex::Real
max_head (const amrex::MultiFab& state, const amrex::MultiFab& bed, const amrex::Box& cells,
          amrex::Real crest, amrex::Real dry_depth)
{
    const amrex::Real lowest = std::numeric_limits<amrex::Real>::lowest();
    amrex::ReduceOps<amrex::ReduceOpMax> op;
    amrex::ReduceData<amrex::Real> data(op);
    for (amrex::MFIter mfi(state); mfi.isValid(); ++mfi) {
        const amrex::Box b = mfi.validbox() & cells;
        if (!b.ok()) { continue; }
        const auto& a = state.const_array(mfi);
        const auto& z = bed.const_array(mfi);
        op.eval(b, data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> amrex::GpuTuple<amrex::Real>
            {
                const amrex::Real h = a(i, j, k, State::h);
                if (!(h > dry_depth)) { return {lowest}; }
                return {(h + z(i, j, k)) - crest};
            });
    }
    return amrex::get<0>(data.value(op));
}

//! `v`, s, with every digit of a double.
std::string
time_digits (double v)
{
    std::ostringstream s;
    s << std::setprecision(std::numeric_limits<double>::max_digits10) << v;
    return s.str();
}

} // namespace

Weirs::Weirs (const Inputs& in, const amrex::Geometry& geom, const amrex::MultiFab& bed,
              const amrex::MultiFab* buildings)
    : m_geom(geom)
{
    for (const auto& spec : in.weirs) {
        const std::string key = "flume.weirs." + spec.name + ".";
        Weir w;
        w.name = spec.name;
        w.crest = spec.crest;
        w.coefficient = spec.coefficient;
        if (spec.has_breach()) {
            w.breach = true;
            w.trigger = spec.breach_trigger_head.has_value();
            if (w.trigger) {
                w.trigger_head = *spec.breach_trigger_head;
            } else {
                w.breach_time = *spec.breach_time;
                w.start = w.breach_time;
            }
            w.base = spec.breach_base;
            w.duration = spec.breach_duration;
        }
        if (!spec.crest_file.empty()) {
            std::vector<double> t;
            std::vector<double> z;
            read_time_table(key + "crest_file", spec.crest_file, "crest elevation", "m", t, z,
                            true);
            w.crest_table.emplace(std::move(t), std::move(z), spec.interpolation);
        }
        std::string where;
        w.line = place_face_line("weir", key, spec.name, spec.start, spec.end, geom, where);
        for (const auto& other : m_weirs) {
            check_same_kind("weir", key, "flume.weirs.", spec.name, w.line, other.name, other.line);
        }
        // The bed (with the buildings) and the building height beside the weir.
        const amrex::Real top = bed_beside("weir", key, spec.name, w.line, bed, buildings);
        if (w.crest_table) {
            // Every entry, in the precision of the run: the crest between two
            // entries lies between them, in both modes.
            const auto& tt = w.crest_table->times();
            const auto& zz = w.crest_table->values();
            for (std::size_t k = 0; k < zz.size(); ++k) {
                if (!(static_cast<amrex::Real>(zz[k]) >= top)) {
                    amrex::Abort(key + "crest_file (" + spec.crest_file + ") holds a crest of "
                                 + face_line_digits(zz[k]) + " m at " + face_line_digits(tt[k])
                                 + " s: every crest must be at or above the bed of the cells on"
                                 " the two sides of the weir, which is up to "
                                 + face_line_digits(static_cast<double>(top)) + " m");
                }
            }
        } else if (!(w.crest >= top)) {
            amrex::Abort(key + "crest must be at or above the bed of the cells on the two"
                         " sides of the weir, which is up to "
                         + face_line_digits(static_cast<double>(top)) + " m; it is "
                         + face_line_digits(static_cast<double>(w.crest)));
        }
        if (w.breach && !(w.base >= top)) {
            amrex::Abort(key + "breach.base must be at or above the bed of the cells on the two"
                         " sides of the weir, which is up to "
                         + face_line_digits(static_cast<double>(top)) + " m; it is "
                         + face_line_digits(static_cast<double>(w.base)));
        }
        amrex::Print() << "FLUME: weir " << w.name << ": " << where << ", crest ";
        if (w.crest_table) {
            const auto& zz = w.crest_table->values();
            amrex::Print() << "from " << spec.crest_file << " (" << zz.size()
                           << (zz.size() == 1 ? " entry, " : " entries, ")
                           << (spec.interpolation == RainInterpolation::step ? "step" : "linear")
                           << ", from "
                           << face_line_digits(*std::min_element(zz.begin(), zz.end()))
                           << " to " << face_line_digits(*std::max_element(zz.begin(), zz.end()))
                           << " m)";
        } else {
            amrex::Print() << face_line_digits(static_cast<double>(w.crest)) << " m";
        }
        amrex::Print() << ", discharge coefficient "
                       << face_line_digits(static_cast<double>(w.coefficient));
        if (w.breach) {
            amrex::Print() << ", breach to "
                           << face_line_digits(static_cast<double>(w.base)) << " m over "
                           << face_line_digits(w.duration) << " s ";
            if (w.trigger) {
                amrex::Print() << "once the head over the crest reaches "
                               << face_line_digits(static_cast<double>(w.trigger_head)) << " m";
            } else {
                amrex::Print() << "from " << face_line_digits(w.breach_time) << " s";
            }
        }
        amrex::Print() << "\n";
        m_weirs.push_back(std::move(w));
    }
    // The number of weir faces of each cell, for the limit of a stage.
    m_count.define(bed.boxArray(), bed.DistributionMap(), 1, 1);
    m_count.setVal(0);
    for (const auto& w : m_weirs) { add_face_count(m_count, w.line); }
    amrex::Gpu::streamSynchronize();
}

void
Weirs::set_fluxes (amrex::Array<amrex::MultiFab, 2>& flux, const amrex::MultiFab& state,
                   const amrex::MultiFab& bed, amrex::Real gravity, amrex::Real dry_depth,
                   amrex::Real dt, double time, int order, bool wet_bed_slope) const
{
    for (int iw = 0; iw < size(); ++iw) {
        const Weir& w = m_weirs[static_cast<std::size_t>(iw)];
        // The depth a flux of 1 m2/s takes from a cell in the stage, inverted.
        const int d = w.line.d;
        const amrex::Real cap = (dt > amrex::Real(0.0)) ? m_geom.CellSize(d) / dt
                                                        : std::numeric_limits<amrex::Real>::max();
        set_weir_fluxes(flux[d], state, bed, m_count, w.line.faces, d, crest(iw, time),
                        w.coefficient, cap, gravity, dry_depth, order, wet_bed_slope);
    }
    amrex::Gpu::streamSynchronize();
}

void
Weirs::fix_bed_source (amrex::MultiFab& source, const amrex::MultiFab& state,
                       const amrex::MultiFab& bed, amrex::Real gravity, amrex::Real dry_depth,
                       int order, bool wet_bed_slope) const
{
    for (const auto& w : m_weirs) {
        fix_low_bed_source(source, state, bed, w.line.low, w.line.d, gravity, dry_depth, order,
            wet_bed_slope,
            [=] AMREX_GPU_DEVICE (const amrex::Array4<const amrex::Real>&,
                                  const amrex::Array4<const amrex::Real>&, const amrex::IntVect&,
                                  const amrex::IntVect&) noexcept { return amrex::Real(1.0); });
    }
    amrex::Gpu::streamSynchronize();
}

void
Weirs::add_volume (const amrex::Array<amrex::MultiFab, 2>& flux, double dt_weight)
{
    for (auto& w : m_weirs) {
        const double sum = face_line_flux_sum(flux[w.line.d], w.line);
        compensated_add(w.volume, w.carry,
                        sum * static_cast<double>(m_geom.CellSize(1 - w.line.d)) * dt_weight);
    }
}

amrex::Real
Weirs::crest (int w, double time) const
{
    const Weir& x = m_weirs[static_cast<std::size_t>(w)];
    if (x.crest_table) { return static_cast<amrex::Real>(x.crest_table->value(time)); }
    if (x.start.has_value() && time >= *x.start) {
        // In double, as a linear crest table with the entries t_b and
        // t_b + D reads it: over the gap of the two, which in double need
        // not be D exactly.
        const double end = *x.start + x.duration;
        if (time >= end) { return x.base; }
        const double f = (time - *x.start) / (end - *x.start);
        const auto z0 = static_cast<double>(x.crest);
        return static_cast<amrex::Real>(z0 + f * (static_cast<double>(x.base) - z0));
    }
    return x.crest;
}

bool
Weirs::has_trigger () const
{
    return std::any_of(m_weirs.begin(), m_weirs.end(), [] (const Weir& x) { return x.trigger; });
}

void
Weirs::check_breach (const amrex::MultiFab& state, const amrex::MultiFab& bed,
                     amrex::Real dry_depth, double time, int step)
{
    for (auto& x : m_weirs) {
        if (!x.trigger || x.start.has_value()) { continue; }
        // The two sides: the head of the high side must count as well as
        // that of the low side.
        amrex::Real head = amrex::max(max_head(state, bed, x.line.low, x.crest, dry_depth),
                                      max_head(state, bed, x.line.high, x.crest, dry_depth));
        amrex::ParallelDescriptor::ReduceRealMax(head);
        if (head >= x.trigger_head) {
            x.start = time;
            amrex::Print() << "FLUME: weir " << x.name << ": breach starts at "
                           << time_digits(time) << " s (step " << step << "), head over the"
                           << " crest " << face_line_digits(static_cast<double>(head))
                           << " m, trigger head "
                           << face_line_digits(static_cast<double>(x.trigger_head)) << " m\n";
        }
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
    write_face_line(x.line, key, chk);
    chk.put_per_rank(key + "/volume", {x.volume, x.carry});
    // A breach at a time is a function of the time, as a crest table: only
    // a breach on a head keeps a state.
    if (x.trigger) { chk.put(key + "/breach", breach_record(x)); }
}

std::vector<double>
Weirs::breach_record (const Weir& x)
{
    // The keys the start was found with and the crest that falls, then
    // whether it started and when.
    return {static_cast<double>(x.trigger_head), static_cast<double>(x.crest),
            static_cast<double>(x.base), x.duration,
            x.start.has_value() ? 1.0 : 0.0, x.start.value_or(0.0)};
}

void
Weirs::read_checkpoint (int w, const CheckpointReader& chk)
{
    Weir& x = m_weirs[static_cast<std::size_t>(w)];
    const std::string key = "weir_" + x.name + "_lo";
    check_face_line("weir", "flume.weirs.", x.name, x.line, key, chk);
    const std::vector<double> v = chk.get_per_rank(key + "/volume", 2);
    x.volume = v[0];
    x.carry = v[1];
    const std::string bk = "flume.weirs." + x.name + ".breach.trigger_head";
    if (!x.trigger) {
        if (chk.has(key + "/breach")) {
            chk.fail("weir " + x.name + " had a breach on a head over its crest when the"
                     " checkpoint was written, and the inputs give it none (" + bk + ")");
        }
        return;
    }
    if (!chk.has(key + "/breach")) {
        chk.fail("weir " + x.name + " has a breach on a head over its crest (" + bk + "), and"
                 " the checkpoint holds none for it (written without it, or before breaches"
                 " were kept)");
    }
    const std::vector<double> was = chk.get(key + "/breach", 6);
    const std::vector<double> is = breach_record(x);
    if (!std::equal(was.begin(), was.begin() + 4, is.begin())) {
        const auto text = [] (const std::vector<double>& r) {
            return "trigger_head " + face_line_digits(r[0]) + ", crest "
                   + face_line_digits(r[1]) + ", base " + face_line_digits(r[2])
                   + ", duration " + face_line_digits(r[3]);
        };
        chk.fail("the breach of weir " + x.name + " (" + text(is) + ") differs from the one"
                 " the checkpoint was written with (" + text(was) + "): flume.weirs."
                 + x.name + ".crest and .breach.*");
    }
    if (was[4] != 0.0) {
        x.start = was[5];
    } else {
        x.start.reset();
    }
}

} // namespace flume
