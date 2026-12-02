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
#include <limits>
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
                       << face_line_digits(static_cast<double>(w.coefficient)) << "\n";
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
    return x.crest_table ? static_cast<amrex::Real>(x.crest_table->value(time)) : x.crest;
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
}

} // namespace flume
