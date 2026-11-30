// The rain source's addition (flume::add_rain_depth, FLUME_Rain.H) on its
// own, with step amounts below 0, as a host model's precipitation corrected
// down can give them (flume.rain.type = microphysics, a refined ERF level
// under the flood). See Tests/Rain/README.md.
//
// Usage: rain_carry_unit
//
// Four cells of 1 m in boxes of one cell, each with its own sequence of
// step amounts (m). Every depth and amount is a sum of powers of 2, so the
// expected depths below are exact in double and in single precision:
//
//   cell 0: depth 0.5,    steps -0.25, 1.0, 0       -> 1.25,   carry 0
//   cell 1: depth 0.5,    steps -0.25, 0.125, 0     -> 0.375,  carry 0
//   cell 2: depth 0.0625, steps -0.25, 0.125, 0.25  -> 0.1875, carry 0
//   cell 3: depth 0.5,    steps -0.25, -0.125, 0    -> 0.125,  carry 0
//
// After each step the depth must be as given in `expected_depth` and the
// carry as in `expected_carry`: a step amount below 0 leaves the depth as it
// is and is held whole in the carry; the next step of 0 or more adds its
// amount plus the carry when the cell holds enough water (cells 0, 1 and 3),
// and otherwise holds the sum (cell 2, second step). The discharges are
// never changed, and in every cell the depth plus the carry is the first
// depth plus the sum of the amounts. Prints PASS and exits with 0, or prints
// each failed check and exits with 1.

#include "FLUME_Rain.H"
#include "FLUME_State.H"

#include <AMReX.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_Print.H>

#include <array>
#include <cstddef>
#include <iomanip>
#include <string>

namespace {

constexpr int ncell = 4;
constexpr int nstep = 3;

constexpr std::array<double, ncell> first_depth = {0.5, 0.5, 0.0625, 0.5};
// The amount of each step in each cell; step 3 of cells 0 and 1 is 0.
constexpr std::array<std::array<double, ncell>, nstep> amount = {{
    {-0.25, -0.25, -0.25, -0.25},
    {1.0, 0.125, 0.125, -0.125},
    {0.0, 0.0, 0.25, 0.0},
}};
constexpr std::array<std::array<double, ncell>, nstep> expected_depth = {{
    {0.5, 0.5, 0.0625, 0.5},
    {1.25, 0.375, 0.0625, 0.5},
    {1.25, 0.375, 0.1875, 0.125},
}};
constexpr std::array<std::array<double, ncell>, nstep> expected_carry = {{
    {-0.25, -0.25, -0.25, -0.25},
    {0.0, 0.0, -0.125, -0.375},
    {0.0, 0.0, 0.0, 0.0},
}};
constexpr double discharge_x = 0.3;
constexpr double discharge_y = -0.2;

//! Set component 0 of `mf` in cell i to values[i].
void
set_cells (amrex::MultiFab& mf, const std::array<double, ncell>& values, int comp)
{
    amrex::GpuArray<double, ncell> v{};
    for (int i = 0; i < ncell; ++i) { v[i] = values[static_cast<std::size_t>(i)]; }
    const auto& a = mf.arrays();
    amrex::ParallelFor(mf, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
    {
        a[b](i, j, k, comp) = amrex::Real(v[i]);
    });
    amrex::Gpu::streamSynchronize();
}

//! The `ncomp` components of every cell of `mf`, on every rank.
std::array<std::array<double, 3>, ncell>
cells (const amrex::MultiFab& mf, int ncomp)
{
    std::array<std::array<double, 3>, ncell> out{};
    for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.validbox();
        amrex::FArrayBox host(bx, ncomp, amrex::The_Pinned_Arena());
        host.copy<amrex::RunOn::Device>(mf[mfi], 0, 0, ncomp);
        amrex::Gpu::streamSynchronize();
        const auto& h = host.const_array();
        for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
            for (int n = 0; n < ncomp; ++n) {
                out[static_cast<std::size_t>(i)][static_cast<std::size_t>(n)]
                    = static_cast<double>(h(i, 0, 0, n));
            }
        }
    }
    // Each cell is on one rank; the others hold 0 for it.
    for (auto& c : out) {
        amrex::ParallelAllReduce::Sum<double>(c.data(), 3,
                                              amrex::ParallelDescriptor::Communicator());
    }
    return out;
}

} // namespace

int
main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv, false);
    int failures = 0;
    {
        const amrex::Box domain(amrex::IntVect(0), amrex::IntVect(AMREX_D_DECL(ncell - 1, 0, 0)));
        amrex::BoxArray ba(domain);
        ba.maxSize(1);
        const amrex::DistributionMapping dm(ba);
        amrex::MultiFab state(ba, dm, flume::State::ncomp, 0);
        amrex::MultiFab depth(ba, dm, 1, 0);
        amrex::MultiFab carry(ba, dm, 1, 0);
        set_cells(state, first_depth, flume::State::h);
        state.setVal(amrex::Real(discharge_x), flume::State::hu, 1, 0);
        state.setVal(amrex::Real(discharge_y), flume::State::hv, 1, 0);
        carry.setVal(amrex::Real(0.0));

        std::array<double, ncell> total = first_depth;
        auto check = [&] (const std::string& what, int i, double got, double want) {
            if (got != want) {
                amrex::Print() << std::setprecision(17) << "FAIL: " << what << " of cell " << i
                               << ": " << got << ", expected " << want << "\n";
                ++failures;
            }
        };
        for (int n = 0; n < nstep; ++n) {
            const auto& a = amount[static_cast<std::size_t>(n)];
            set_cells(depth, a, 0);
            flume::add_rain_depth(state, depth, carry);
            const auto s = cells(state, flume::State::ncomp);
            const auto c = cells(carry, 1);
            const std::string step = "step " + std::to_string(n + 1) + ": ";
            for (int i = 0; i < ncell; ++i) {
                const auto u = static_cast<std::size_t>(i);
                total[u] += a[u];
                check(step + "the depth", i, s[u][0],
                      expected_depth[static_cast<std::size_t>(n)][u]);
                check(step + "the carry", i, c[u][0],
                      expected_carry[static_cast<std::size_t>(n)][u]);
                check(step + "the depth plus the carry", i, s[u][0] + c[u][0], total[u]);
                check(step + "the discharge in x", i, s[u][1],
                      static_cast<double>(amrex::Real(discharge_x)));
                check(step + "the discharge in y", i, s[u][2],
                      static_cast<double>(amrex::Real(discharge_y)));
            }
        }
        if (failures == 0) {
            amrex::Print() << "PASS: " << nstep << " steps of " << ncell
                           << " cells, step amounts below 0 held in the carry\n";
        }
    }
    amrex::Finalize();
    return failures == 0 ? 0 : 1;
}
