#include "FLUME_Bridges.H"
#include "FLUME_FaceLine.H"
#include "FLUME_Riemann.H"
#include "FLUME_State.H"
#include "FLUME_WaterBalance.H"
#include "FLUME_Weirs.H"

#include <AMReX.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_IntVect.H>
#include <AMReX_MFIter.H>
#include <AMReX_Print.H>

#include <limits>

namespace flume {

namespace {

//! The weight of the law on the face between `L` and `R` (bridge_weight),
//! from the cells themselves, with the low chord `low_chord`.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
face_weight (const amrex::Array4<const amrex::Real>& a, const amrex::Array4<const amrex::Real>& z,
             const amrex::IntVect& L, const amrex::IntVect& R, amrex::Real low_chord) noexcept
{
    const amrex::Real zf = amrex::max(z(L), z(R));
    const amrex::Real head = amrex::max(a(L, State::h) + z(L), a(R, State::h) + z(R)) - zf;
    return bridge_weight(head, low_chord - zf);
}

//! Blend the law into the fluxes of the faces `faces` (across direction `d`)
//! of one bridge. `count` holds the number of bridge faces of each cell and
//! `cap` the cell size across the bridge over the step of the stage.
void
set_bridge_fluxes (amrex::MultiFab& flux_d, const amrex::MultiFab& state,
                   const amrex::MultiFab& bed, const amrex::iMultiFab& count,
                   const amrex::Box& faces, int d, amrex::Real low_chord, amrex::Real high_chord,
                   amrex::Real c_open, amrex::Real c_deck, amrex::Real cap, amrex::Real gravity,
                   amrex::Real dry_depth, int order, bool wet_bed_slope)
{
    const int i_norm = State::hu + d;
    const int i_tang = State::hu + 1 - d;
    const amrex::IntVect e = amrex::IntVect::TheDimensionVector(d);
    // A face on the edge of a box is in the two boxes: both are set, from
    // the same flux of the scheme.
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
                const amrex::Real one = amrex::Real(1.0);
                const amrex::Real half = amrex::Real(0.5);
                const amrex::Real quarter = amrex::Real(0.25);
                const amrex::IntVect R(i, j, k);
                const amrex::IntVect L = R - e;
                const amrex::Real w = face_weight(a, z, L, R, low_chord);
                // Below the low chord the flux of the scheme stays as it is.
                if (!(w > zero)) { return; }
                const amrex::Real zf = amrex::max(z(L), z(R));
                const amrex::Real headL = a(L, State::h) + z(L) - zf;
                const amrex::Real headR = a(R, State::h) + z(R) - zf;
                const bool from_low = headL > headR;
                const amrex::Real head = from_low ? headL : headR;
                const amrex::Real tail = from_low ? headR : headL;
                const amrex::IntVect U = from_low ? L : R;
                const amrex::Real h_up = a(U, State::h);
                amrex::Real q = zero;
                amrex::Real un = zero;
                amrex::Real ut = zero;
                if (h_up > dry_depth) {
                    const amrex::Real deck = high_chord - zf;
                    q = bridge_opening_discharge(head, tail, low_chord - zf, c_open, gravity)
                        + weir_discharge(head - deck, tail - deck, c_deck, gravity);
                    // As for a weir: no more than a quarter of the level
                    // difference, shared with the other bridge faces of the
                    // two cells.
                    const int n = amrex::max(cnt(L), cnt(R));
                    q = amrex::min(q, quarter * (head - tail) * cap / amrex::Real(n));
                    un = a(U, i_norm) / h_up;
                    ut = a(U, i_tang) / h_up;
                }
                const amrex::Real mass = from_low ? q : -q;
                // The pressure of the high side; the low side takes w times
                // its own in fix_bed_source.
                const FaceDepths hs =
                    scheme_face_depths(a, z, L, R, e, i_norm, i_tang, dry_depth, order, wet_bed_slope);
                const amrex::Real law[3] = {mass, mass * un + half * gravity * hs.hi * hs.hi,
                                            mass * ut};
                const int comp[3] = {State::h, i_norm, i_tang};
                for (int c = 0; c < 3; ++c) {
                    f(i, j, k, comp[c]) = (one - w) * f(i, j, k, comp[c]) + w * law[c];
                }
            });
    }
}

} // namespace

Bridges::Bridges (const Inputs& in, const amrex::Geometry& geom, const amrex::MultiFab& bed,
                  const amrex::MultiFab* buildings, const Weirs* weirs)
    : m_geom(geom)
{
    const auto& digits = face_line_digits;
    for (const auto& spec : in.bridges) {
        const std::string key = "flume.bridges." + spec.name + ".";
        Bridge b;
        b.name = spec.name;
        b.low_chord = spec.low_chord;
        b.high_chord = spec.high_chord;
        b.opening_coefficient = spec.opening_coefficient;
        b.deck_coefficient = spec.deck_coefficient;
        std::string where;
        b.line = place_face_line("bridge", key, spec.name, spec.start, spec.end, geom, where);
        for (const auto& other : m_bridges) {
            check_same_kind("bridge", key, "flume.bridges.", spec.name, b.line, other.name,
                            other.line);
        }
        if (weirs != nullptr) {
            for (int w = 0; w < weirs->size(); ++w) {
                const FaceLine& o = weirs->line(w);
                const std::string other = " and weir " + weirs->name(w) + " (flume.weirs."
                                          + weirs->name(w) + ".start and .end)";
                const bool one_line = o.d == b.line.d
                                      && o.faces.smallEnd(o.d) == b.line.faces.smallEnd(o.d);
                if (one_line && o.faces.intersects(b.line.faces)) {
                    amrex::Abort(key + "start and " + key + "end: bridge " + spec.name + other
                                 + " share a cell face");
                }
                // The limit of a stage counts the faces of one kind: a cell
                // has the faces of one kind only, but for a weir and a bridge
                // end to end on one grid line.
                if (!one_line && (o.low.intersects(b.line.low) || o.low.intersects(b.line.high)
                                  || o.high.intersects(b.line.low)
                                  || o.high.intersects(b.line.high))) {
                    amrex::Abort(key + "start and " + key + "end: bridge " + spec.name + other
                                 + " are beside a same cell: a cell may be beside a weir or a"
                                 " bridge, not both, unless the two lie end to end on one grid"
                                 " line");
                }
            }
        }
        const amrex::Real top = bed_beside("bridge", key, spec.name, b.line, bed, buildings);
        if (!(b.low_chord > top)) {
            amrex::Abort(key + "low_chord must be above the bed of the cells on the two sides of"
                         " the bridge, which is up to " + digits(static_cast<double>(top))
                         + " m; it is " + digits(static_cast<double>(b.low_chord)));
        }
        amrex::Print() << "FLUME: bridge " << b.name << ": " << where << ", low chord "
                       << digits(static_cast<double>(b.low_chord)) << " m, high chord "
                       << digits(static_cast<double>(b.high_chord))
                       << " m, opening coefficient "
                       << digits(static_cast<double>(b.opening_coefficient))
                       << ", deck coefficient " << digits(static_cast<double>(b.deck_coefficient))
                       << "\n";
        m_bridges.push_back(b);
    }
    // The number of bridge faces of each cell, for the limit of a stage.
    m_count.define(bed.boxArray(), bed.DistributionMap(), 1, 1);
    m_count.setVal(0);
    for (const auto& b : m_bridges) { add_face_count(m_count, b.line); }
    amrex::Gpu::streamSynchronize();
}

void
Bridges::set_fluxes (amrex::Array<amrex::MultiFab, 2>& flux, const amrex::MultiFab& state,
                     const amrex::MultiFab& bed, amrex::Real gravity, amrex::Real dry_depth,
                     amrex::Real dt, int order, bool wet_bed_slope) const
{
    for (const auto& b : m_bridges) {
        const int d = b.line.d;
        // The depth a flux of 1 m2/s takes from a cell in the stage, inverted.
        const amrex::Real cap = (dt > amrex::Real(0.0)) ? m_geom.CellSize(d) / dt
                                                        : std::numeric_limits<amrex::Real>::max();
        set_bridge_fluxes(flux[d], state, bed, m_count, b.line.faces, d, b.low_chord,
                          b.high_chord, b.opening_coefficient, b.deck_coefficient, cap, gravity,
                          dry_depth, order, wet_bed_slope);
    }
    amrex::Gpu::streamSynchronize();
}

void
Bridges::fix_bed_source (amrex::MultiFab& source, const amrex::MultiFab& state,
                         const amrex::MultiFab& bed, amrex::Real gravity, amrex::Real dry_depth,
                         int order, bool wet_bed_slope) const
{
    for (const auto& b : m_bridges) {
        const amrex::Real low_chord = b.low_chord;
        fix_low_bed_source(source, state, bed, b.line.low, b.line.d, gravity, dry_depth, order,
            wet_bed_slope,
            [=] AMREX_GPU_DEVICE (const amrex::Array4<const amrex::Real>& a,
                                  const amrex::Array4<const amrex::Real>& z,
                                  const amrex::IntVect& L, const amrex::IntVect& R) noexcept {
                return face_weight(a, z, L, R, low_chord);
            });
    }
    amrex::Gpu::streamSynchronize();
}

void
Bridges::add_volume (const amrex::Array<amrex::MultiFab, 2>& flux, double dt_weight)
{
    for (auto& b : m_bridges) {
        const double sum = face_line_flux_sum(flux[b.line.d], b.line);
        compensated_add(b.volume, b.carry,
                        sum * static_cast<double>(m_geom.CellSize(1 - b.line.d)) * dt_weight);
    }
}

double
Bridges::volume (int b) const
{
    return m_bridges[static_cast<std::size_t>(b)].volume;
}

void
Bridges::write_checkpoint (int b, CheckpointWriter& chk) const
{
    const Bridge& x = m_bridges[static_cast<std::size_t>(b)];
    const std::string key = "bridge_" + x.name + "_lo";
    write_face_line(x.line, key, chk);
    chk.put_per_rank(key + "/volume", {x.volume, x.carry});
}

void
Bridges::read_checkpoint (int b, const CheckpointReader& chk)
{
    Bridge& x = m_bridges[static_cast<std::size_t>(b)];
    const std::string key = "bridge_" + x.name + "_lo";
    check_face_line("bridge", "flume.bridges.", x.name, x.line, key, chk);
    const std::vector<double> v = chk.get_per_rank(key + "/volume", 2);
    x.volume = v[0];
    x.carry = v[1];
}

} // namespace flume
