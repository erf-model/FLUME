// The second-order reconstruction of one cell (flume::reconstruct,
// FLUME_Reconstruct.H) on its own, with and without the wet bed slope
// (flume.wet_bed_slope). See Tests/Reconstruct/README.md.
//
// Usage: reconstruct_unit
//
// Three cells along x, still water (no discharge), cell 1 reconstructed.
// Every depth and bed is a sum of powers of 2, so the sides below are exact
// in double and in single precision.
//
//   smooth: beds 0, 0.5, 1; depths 1, 0.75, 0.75 (surface 1, 1.25, 1.75).
//     d_eta = minmod(0.25, 0.5) = 0.25.
//     wet bed slope: the bed takes minmod(0.5, 0.5) = 0.5, the depth the
//       rest, -0.25: depths 0.875 / 0.625, beds -0.25 / 0.25.
//     without: the depth takes minmod(-0.25, 0) = 0, the bed the rest:
//       depths 0.75 / 0.75, beds -0.125 / 0.125.
//   step: beds 0, 0.5, 1; depths 1, 0.125, 0.5 (surface 1, 0.625, 1.5).
//     d_eta = minmod(-0.375, 0.875) = 0. The bed slope 0.5 would leave the
//     depth a difference of -0.5, more than the depth of the cell (0.125),
//     and a side 0.125 - 0.25 < 0 deep. The depth then takes its own
//     difference, minmod(-0.875, 0.375) = 0, at both settings: depths
//     0.125 / 0.125, beds 0 / 0.
//   dry: beds 0, 0.5, 1; depths 1, 0.75, 0 (cell 2 dry, surface 1). The
//     wet bed slope is not used next to a dry cell: d_eta = minmod(0.25,
//     -0.25) = 0, the depth minmod(-0.25, -0.75) = -0.25, the bed the rest:
//     depths 0.875 / 0.625, beds -0.125 / 0.125, at both settings (with
//     the bed slope it would be beds -0.25 / 0.25).
//
// Prints PASS and exits with 0, or prints each failed check and exits
// with 1.

#include "FLUME_Reconstruct.H"
#include "FLUME_State.H"

#include <AMReX.H>
#include <AMReX_Array4.H>
#include <AMReX_Print.H>

#include <array>
#include <string>

namespace {

struct Case
{
    std::string name;
    std::array<amrex::Real, 3> bed;
    std::array<amrex::Real, 3> depth;
    bool wet_bed_slope;
    // h_lo, h_hi, z_lo, z_hi
    std::array<amrex::Real, 4> expected;
};

int
check (const Case& c)
{
    std::array<amrex::Real, 3 * flume::State::ncomp> state{};
    for (int i = 0; i < 3; ++i) {
        state[flume::State::h * 3 + i] = c.depth[i];
    }
    std::array<amrex::Real, 3> bed = c.bed;
    const amrex::Dim3 lo{0, 0, 0};
    const amrex::Dim3 hi{3, 1, 1};
    const amrex::Array4<const amrex::Real> a(state.data(), lo, hi, flume::State::ncomp);
    const amrex::Array4<const amrex::Real> z(bed.data(), lo, hi, 1);
    const flume::CellSides s =
        flume::reconstruct(a, z, amrex::IntVect(1, 0, 0), amrex::IntVect(1, 0, 0),
                           flume::State::hu, flume::State::hv, amrex::Real(1e-6),
                           c.wet_bed_slope);
    const std::array<amrex::Real, 4> got{s.h_lo, s.h_hi, s.z_lo, s.z_hi};
    const std::array<const char*, 4> what{"h_lo", "h_hi", "z_lo", "z_hi"};
    int fails = 0;
    for (int n = 0; n < 4; ++n) {
        if (got[n] != c.expected[n]) {
            amrex::Print() << "FAIL: " << c.name << ": " << what[n] << " " << got[n]
                           << ", expected " << c.expected[n] << "\n";
            ++fails;
        }
    }
    if (s.h_lo < amrex::Real(0.0) || s.h_hi < amrex::Real(0.0)) {
        amrex::Print() << "FAIL: " << c.name << ": a side depth is below 0\n";
        ++fails;
    }
    return fails;
}

} // namespace

int
main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv, false);
    int fails = 0;
    {
        using R = amrex::Real;
        const std::array<R, 3> slope{R(0.0), R(0.5), R(1.0)};
        const std::array<Case, 6> cases{{
            {"smooth, wet bed slope", slope, {R(1.0), R(0.75), R(0.75)}, true,
             {R(0.875), R(0.625), R(-0.25), R(0.25)}},
            {"smooth, without", slope, {R(1.0), R(0.75), R(0.75)}, false,
             {R(0.75), R(0.75), R(-0.125), R(0.125)}},
            {"step, wet bed slope", slope, {R(1.0), R(0.125), R(0.5)}, true,
             {R(0.125), R(0.125), R(0.0), R(0.0)}},
            {"step, without", slope, {R(1.0), R(0.125), R(0.5)}, false,
             {R(0.125), R(0.125), R(0.0), R(0.0)}},
            {"dry, wet bed slope", slope, {R(1.0), R(0.75), R(0.0)}, true,
             {R(0.875), R(0.625), R(-0.125), R(0.125)}},
            {"dry, without", slope, {R(1.0), R(0.75), R(0.0)}, false,
             {R(0.875), R(0.625), R(-0.125), R(0.125)}},
        }};
        for (const auto& c : cases) { fails += check(c); }
        if (fails == 0) { amrex::Print() << "PASS: " << cases.size() << " cases\n"; }
    }
    amrex::Finalize();
    return fails == 0 ? 0 : 1;
}
