#include "FLUME_CellExchange.H"
#include "FLUME_State.H"

#include <AMReX_Box.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_MFIter.H>
#include <AMReX_Reduce.H>

namespace flume {

//! Component `comp` of `a` in the cell `iv` when a box of this rank holds
//! the cell, else 0. No MPI reduction: the sum over the ranks is the value.
amrex::Real
local_cell_value (const amrex::MultiFab& a, const amrex::IntVect& iv, int comp)
{
    amrex::ReduceOps<amrex::ReduceOpSum> op;
    amrex::ReduceData<amrex::Real> data(op);
    for (amrex::MFIter mfi(a); mfi.isValid(); ++mfi) {
        if (!mfi.validbox().contains(iv)) { continue; }
        const auto& arr = a.const_array(mfi);
        op.eval(amrex::Box(iv, iv), data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> amrex::GpuTuple<amrex::Real>
            {
                return {arr(i, j, k, comp)};
            });
    }
    return amrex::get<0>(data.value(op));
}

//! Set the depth of the intake cell `iv` to `h_new` (at most the depth it
//! has, which is above 0) on the rank that holds it. The discharge keeps the
//! velocity, and a cell left at or below `dry_depth` holds none, as
//! remove_water.
void
set_intake_depth (amrex::MultiFab& state, const amrex::IntVect& iv, amrex::Real h_new,
                  amrex::Real dry_depth)
{
    // The callers take water out of the cell: 0 <= h_new <= h.
    AMREX_ASSERT(h_new >= amrex::Real(0.0));
    for (amrex::MFIter mfi(state); mfi.isValid(); ++mfi) {
        if (!mfi.validbox().contains(iv)) { continue; }
        const auto& s = state.array(mfi);
        amrex::ParallelFor(amrex::Box(iv, iv), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real h = s(i, j, k, State::h);
            s(i, j, k, State::h) = h_new;
            if (h_new > dry_depth) {
                const amrex::Real r = h_new / h;
                s(i, j, k, State::hu) *= r;
                s(i, j, k, State::hv) *= r;
            } else {
                s(i, j, k, State::hu) = amrex::Real(0.0);
                s(i, j, k, State::hv) = amrex::Real(0.0);
            }
        });
    }
}

//! Set the depth of the outlet cell `iv` to `h_new` on the rank that holds
//! it. The discharge is not changed: the water enters with no momentum.
void
set_outlet_depth (amrex::MultiFab& state, const amrex::IntVect& iv, amrex::Real h_new)
{
    AMREX_ASSERT(h_new >= amrex::Real(0.0));
    for (amrex::MFIter mfi(state); mfi.isValid(); ++mfi) {
        if (!mfi.validbox().contains(iv)) { continue; }
        const auto& s = state.array(mfi);
        amrex::ParallelFor(amrex::Box(iv, iv), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            s(i, j, k, State::h) = h_new;
        });
    }
}

} // namespace flume
