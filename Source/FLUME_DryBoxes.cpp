#include "FLUME_DryBoxes.H"
#include "FLUME_State.H"

#include <AMReX_Gpu.H>
#include <AMReX_GpuAtomic.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_IntVect.H>
#include <AMReX_Math.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>

#include <iomanip>

namespace flume {

namespace {

//! 0 <= h <= dry_depth, as holds_no_water of FLUME_Advance.cpp.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool
empty_cell (amrex::Real h, amrex::Real dry_depth) noexcept
{
    return h >= amrex::Real(0.0) && h <= dry_depth;
}

//! Whether a discharge is anything but +0. The update of a cell that ends a
//! stage dry writes +0, so a -0 (hu = h*u of the initial state with h = 0 and
//! u < 0) must keep its box for one stage, or the files keep its sign bit.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool
not_plus_zero (amrex::Real q) noexcept
{
    return q != amrex::Real(0.0) || amrex::Math::copysign(amrex::Real(1.0), q) < amrex::Real(0.0);
}

//! Whether cell (i, j, k) of `a`, in `valid` grown by one cell, keeps its box
//! active: a valid cell that holds water or moves, or a ring cell beside a
//! face of the box that holds water. The four corner cells of the ring touch
//! no face of the box and are not read: outside the domain nothing fills
//! them (fill_sides of FLUME_Boundary.cpp).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool
keeps_active (const amrex::Array4<const amrex::Real>& a, const amrex::Box& valid, int i, int j,
              int k, amrex::Real dry_depth) noexcept
{
    const bool in_x = i >= valid.smallEnd(0) && i <= valid.bigEnd(0);
    const bool in_y = j >= valid.smallEnd(1) && j <= valid.bigEnd(1);
    if (!in_x && !in_y) { return false; }
    if (!empty_cell(a(i, j, k, State::h), dry_depth)) { return true; }
    return valid.contains(i, j, k)
           && (not_plus_zero(a(i, j, k, State::hu)) || not_plus_zero(a(i, j, k, State::hv)));
}

} // namespace

amrex::Box
cells_beside_faces (const amrex::Box& faces, int d, const amrex::Box& domain)
{
    // Face i across d lies between cells i - 1 and i. (amrex::convert to
    // cells would lower the big end by one and leave one face no cell.)
    amrex::Box cells(faces.smallEnd(), faces.bigEnd());
    cells.growLo(d, 1);
    return cells & domain;
}

DryBoxes::DryBoxes (const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
                    const std::vector<amrex::Box>& always_active)
    : m_n_boxes(static_cast<amrex::Long>(ba.size()))
{
    const int my_rank = amrex::ParallelDescriptor::MyProc();
    for (int b = 0; b < static_cast<int>(ba.size()); ++b) {
        if (dm[b] != my_rank) { continue; }
        bool forced = false;
        for (const amrex::Box& c : always_active) {
            if (c.ok() && ba[b].intersects(c)) { forced = true; }
        }
        m_forced.push_back(forced ? 1 : 0);
    }
    // Before the first stage every box counts as active, so a box idle in
    // its first stage has its fluxes written as zero.
    m_states.assign(m_forced.size(), active);
    m_states_d.resize(m_states.size());
    m_wet_d.resize(m_states.size());
    amrex::Gpu::copy(amrex::Gpu::hostToDevice, m_states.begin(), m_states.end(),
                     m_states_d.begin());
}

void
DryBoxes::mark (const amrex::MultiFab& state, amrex::Real dry_depth)
{
    AMREX_ALWAYS_ASSERT(static_cast<std::size_t>(state.local_size()) == m_states.size()
                        && state.nGrowVect()[0] >= 1 && state.nGrowVect()[1] >= 1);
    const amrex::IntVect ring(1, 1, 0);
    std::vector<int> wet(m_states.size(), 0);
#ifdef AMREX_USE_GPU
    int* w = m_wet_d.data();
    amrex::Gpu::htod_memcpy_async(w, wet.data(), sizeof(int) * wet.size());
    for (amrex::MFIter mfi(state); mfi.isValid(); ++mfi) {
        const int n = mfi.LocalIndex();
        if (m_forced[n] != 0) { continue; }
        const amrex::Box valid = mfi.validbox();
        const auto& a = state.const_array(mfi);
        amrex::ParallelFor(amrex::grow(valid, ring),
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                if (keeps_active(a, valid, i, j, k, dry_depth)) { w[n] = 1; }
            });
    }
    amrex::Gpu::dtoh_memcpy_async(wet.data(), w, sizeof(int) * wet.size());
    amrex::Gpu::streamSynchronize();
#else
    // On the host a box stops at its first cell that keeps it active.
    for (amrex::MFIter mfi(state); mfi.isValid(); ++mfi) {
        const int n = mfi.LocalIndex();
        if (m_forced[n] != 0) { continue; }
        const amrex::Box valid = mfi.validbox();
        const amrex::Box grown = amrex::grow(valid, ring);
        const auto& a = state.const_array(mfi);
        const auto lo = amrex::lbound(grown);
        const auto hi = amrex::ubound(grown);
        for (int k = lo.z; k <= hi.z && wet[n] == 0; ++k) {
            for (int j = lo.y; j <= hi.y && wet[n] == 0; ++j) {
                for (int i = lo.x; i <= hi.x; ++i) {
                    if (keeps_active(a, valid, i, j, k, dry_depth)) {
                        wet[n] = 1;
                        break;
                    }
                }
            }
        }
    }
#endif
    for (std::size_t n = 0; n < m_states.size(); ++n) {
        if (m_forced[n] != 0 || wet[n] != 0) {
            m_states[n] = active;
        } else {
            m_states[n] = (m_states[n] == active) ? idle_zero : idle;
            ++m_idle;
        }
    }
    ++m_stages;
    amrex::Gpu::copy(amrex::Gpu::hostToDevice, m_states.begin(), m_states.end(),
                     m_states_d.begin());
}

void
DryBoxes::print_summary () const
{
    amrex::Long n = m_idle;
    amrex::ParallelDescriptor::ReduceLongSum(n);
    const amrex::Long all = m_n_boxes * m_stages;
    amrex::Print() << "FLUME: dry boxes left out of the stages: " << n << " of " << all;
    if (all > 0) {
        amrex::Print() << " (" << std::fixed << std::setprecision(1)
                       << 100.0 * static_cast<double>(n) / static_cast<double>(all) << " %)"
                       << std::defaultfloat;
    }
    amrex::Print() << "\n";
}

} // namespace flume
