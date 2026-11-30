#ifndef FLUME_DRYBOXES_H_
#define FLUME_DRYBOXES_H_

#include <AMReX_Box.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_INT.H>
#include <AMReX_MFIter.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <vector>

namespace flume {

/**
 * Whole boxes left out of a stage of the step (flume.skip_dry_cells = 1).
 *
 * A box is *idle* in a stage when
 *
 *  - every valid cell holds no water (0 <= h <= dry_depth) and has both
 *    discharges exactly +0 (a -0 keeps the box, since the update writes +0),
 *  - every ghost cell beside a face of the box holds no water (the ring of
 *    one ghost cell without its four corners, which touch no face), and
 *  - no face of the box is set by a discharge segment, a normal_depth or
 *    rating_curve segment, a weir or a bridge (those boxes are always
 *    active).
 *
 * Then every face of the box lies between two cells that hold no water, and
 * the rules of skip_dry (FLUME_Advance.H) give: fluxes zero, bed-slope terms
 * zero, outflow factors 1, depths unchanged and discharges zero, which is
 * what the box already holds. The kernels of the step leave the box out.
 * Results are the same to the bit.
 *
 * The rule reads the ring of one cell at second order too: the skip_dry rule
 * of a face reads only the two cells beside it.
 *
 * The fluxes of an idle box are written as zero once, in the first stage it
 * is idle after a stage in which it was active (or in its first stage), and
 * not touched while it stays idle: the water balance reads them on the
 * domain sides.
 */
class DryBoxes
{
public:
    //! The state of a box in the stage, as the kernels read it.
    enum : int {
        idle = 0,       //!< left out
        active = 1,     //!< computed
        idle_zero = 2   //!< left out; its fluxes are written as zero first
    };

    //! `always_active`: cell boxes (in any number, possibly empty) whose
    //! boxes of `ba` are never idle.
    DryBoxes (const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
              const std::vector<amrex::Box>& always_active);

    /**
     * Set the state of each box of this rank for a stage. `state` has the
     * boxes of `ba` and one or more filled ghost cells. A depth below zero or
     * not finite makes the box active.
     */
    void mark (const amrex::MultiFab& state, amrex::Real dry_depth);

    //! Per local box (the box_no of a MultiFab ParallelFor), on the device.
    [[nodiscard]] const int* states () const { return m_states_d.data(); }

    //! Print how many boxes were left out, summed over the stages marked
    //! by this run (after a restart, from the restart on), against the boxes
    //! times the stages. A step in which the whole domain is dry marks no
    //! stage and is not counted. Collective.
    void print_summary () const;

private:
    std::vector<char> m_forced;   //!< per local box: never idle
    std::vector<int> m_states;    //!< per local box, on the host
    amrex::Gpu::DeviceVector<int> m_states_d;
    amrex::Gpu::DeviceVector<int> m_wet_d;
    amrex::Long m_n_boxes = 0;
    amrex::Long m_stages = 0;      //!< stages marked
    amrex::Long m_idle = 0;        //!< idle boxes of this rank, summed over them
};

/**
 * f(box_no, i, j, k) on the valid cells (or faces) of each local box of `mf`
 * whose state in `boxes` (DryBoxes::states) is `which`. With `boxes` null,
 * on every box when `which` is DryBoxes::active and on none otherwise.
 *
 * On the host the state is read once per tile, outside `f`: a test of the
 * state inside the kernels made the Brooklyn step of
 * Docs/sphinx_doc/BrooklynExample.rst about 13 % slower with no box idle.
 * On a GPU the boxes stay in one launch and each cell reads the state of
 * its box.
 */
template <typename MF, typename F>
void
for_boxes (MF const& mf, const int* boxes, int which, F const& f)
{
    if (boxes == nullptr && which != DryBoxes::active) { return; }
#ifdef AMREX_USE_GPU
    amrex::ParallelFor(mf,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            if (boxes == nullptr || boxes[box_no] == which) { f(box_no, i, j, k); }
        });
#else
    // The tiles of amrex::ParallelFor(mf, f). `f` is called from this one
    // place only: called from a second loop as well, clang stopped inlining
    // it into the loop over the cells.
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
    for (amrex::MFIter mfi(mf, amrex::MFItInfo().EnableTiling(amrex::FabArrayBase::mfiter_tile_size));
         mfi.isValid(); ++mfi) {
        const int box_no = mfi.LocalIndex();
        if (boxes != nullptr && boxes[box_no] != which) { continue; }
        const amrex::Box bx = mfi.tilebox();
        const auto lo = amrex::lbound(bx);
        const auto hi = amrex::ubound(bx);
        for (int k = lo.z; k <= hi.z; ++k) {
            for (int j = lo.y; j <= hi.y; ++j) {
                AMREX_PRAGMA_SIMD
                for (int i = lo.x; i <= hi.x; ++i) {
                    f(box_no, i, j, k);
                }
            }
        }
    }
#endif
}

/**
 * The cells on both sides of the faces `faces` (a box of faces across
 * direction `d`), cut to `domain`: the cells a face flux written there acts
 * on.
 */
amrex::Box cells_beside_faces (const amrex::Box& faces, int d, const amrex::Box& domain);

} // namespace flume

#endif
