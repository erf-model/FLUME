#include "FLUME_Stage.H"
#include "FLUME_State.H"

#include <AMReX.H>
#include <AMReX_Array4.H>
#include <AMReX_Box.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_IntVect.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_Print.H>
#include <AMReX_Reduce.H>

#include <algorithm>
#include <iomanip>
#include <sstream>
#include <utility>

namespace flume {

namespace {

const char*
stage_side_name (int d, int high)
{
    const char* const n[2][2] = {{"xlo", "xhi"}, {"ylo", "yhi"}};
    return n[d][high];
}

/**
 * Fill the ghost layers of `state` outside the boundary cells lo to hi of
 * the side (high = 1: the high side) across direction d, for the surface
 * elevation `level`. Every layer takes the same state, from the boundary
 * cell beside it, which is in the same fab: a valid cell, or a ghost cell
 * that Boundary::fill_state has filled. Every fab whose ghost cells reach
 * outside the side is filled, as in Boundary.
 */
void
fill_segment (amrex::MultiFab& state, const amrex::MultiFab& bed, const amrex::Box& domain,
              int d, int high, int lo, int hi, amrex::Real level, amrex::Real g, amrex::Real dry)
{
    const int t = 1 - d;
    const int n_grow = state.nGrowVect()[d];
    const int face = (high == 0) ? domain.smallEnd(d) : domain.bigEnd(d);
    // The sign of the normal that points out of the domain, along +d.
    const amrex::Real out = (high == 0) ? amrex::Real(-1.0) : amrex::Real(1.0);
    const int normal = State::hu + d;
    const int along = State::hu + t;
    for (amrex::MFIter mfi(state); mfi.isValid(); ++mfi) {
        const amrex::Box& valid = mfi.validbox();
        const auto& a = state.array(mfi);
        const auto& z = bed.const_array(mfi);
        for (int layer = 1; layer <= n_grow; ++layer) {
            const int ghost = (high == 0) ? face - layer : face + layer;
            const bool held = (high == 0) ? ghost >= valid.smallEnd(d) - n_grow
                                          : ghost <= valid.bigEnd(d) + n_grow;
            if (!held) { continue; }
            amrex::Box strip = valid;
            strip.setSmall(d, ghost);
            strip.setBig(d, ghost);
            strip.setSmall(t, std::max(valid.smallEnd(t), lo));
            strip.setBig(t, std::min(valid.bigEnd(t), hi));
            if (!strip.ok()) { continue; }
            const amrex::IntVect to_face = amrex::IntVect::TheDimensionVector(d) * (face - ghost);
            amrex::ParallelFor(strip,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    const amrex::IntVect c = amrex::IntVect(i, j, k) + to_face;
                    amrex::Real h = a(c, State::h);
                    amrex::Real un = amrex::Real(0.0);
                    amrex::Real ut = amrex::Real(0.0);
                    if (h > dry) {
                        un = out * a(c, normal) / h;
                        ut = a(c, along) / h;
                    } else {
                        h = amrex::Real(0.0);
                    }
                    const StageGhost s = stage_ghost(level - z(c), h, un, g, dry);
                    a(i, j, k, State::h) = s.h;
                    a(i, j, k, normal) = out * s.h * s.un;
                    // The water that leaves carries its momentum along the
                    // side; the water that enters has none.
                    a(i, j, k, along) = (s.un >= amrex::Real(0.0)) ? s.h * ut : amrex::Real(0.0);
                });
        }
    }
    amrex::Gpu::streamSynchronize();
}

//! The largest (|u_g| + c_g) * dni + c_g * dti over the boundary cells lo to
//! hi of the side, on this rank, of the states outside for the surface
//! elevations `level_lo` and `level_hi`.
amrex::Real
segment_rate (const amrex::MultiFab& state, const amrex::MultiFab& bed, const amrex::Box& domain,
              int d, int high, int lo, int hi, amrex::Real level_lo, amrex::Real level_hi,
              amrex::Real g, amrex::Real dry, amrex::Real dni, amrex::Real dti)
{
    const int t = 1 - d;
    const amrex::Real out = (high == 0) ? amrex::Real(-1.0) : amrex::Real(1.0);
    const int normal = State::hu + d;
    amrex::Box cells = domain;
    const int face = (high == 0) ? domain.smallEnd(d) : domain.bigEnd(d);
    cells.setSmall(d, face);
    cells.setBig(d, face);
    cells.setSmall(t, lo);
    cells.setBig(t, hi);
    amrex::ReduceOps<amrex::ReduceOpMax> op;
    amrex::ReduceData<amrex::Real> data(op);
    for (amrex::MFIter mfi(state); mfi.isValid(); ++mfi) {
        const amrex::Box b = mfi.validbox() & cells;
        if (!b.ok()) { continue; }
        const auto& s = state.const_array(mfi);
        const auto& z = bed.const_array(mfi);
        op.eval(b, data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> amrex::GpuTuple<amrex::Real>
            {
                amrex::Real h = s(i, j, k, State::h);
                amrex::Real un = amrex::Real(0.0);
                if (h > dry) {
                    un = out * s(i, j, k, normal) / h;
                } else {
                    h = amrex::Real(0.0);
                }
                amrex::Real rate = amrex::Real(0.0);
                for (int n = 0; n < 2; ++n) {
                    const amrex::Real level = (n == 0) ? level_lo : level_hi;
                    const StageGhost gs = stage_ghost(level - z(i, j, k), h, un, g, dry);
                    const amrex::Real c = std::sqrt(g * gs.h);
                    rate = amrex::max(rate, (std::abs(gs.un) + c) * dni + c * dti);
                }
                return {rate};
            });
    }
    return amrex::get<0>(data.value(op));
}

} // namespace

Stage::Stage (const Inputs& in, const amrex::Geometry& geom)
    : m_geom(geom), m_gravity(in.gravity), m_dry_depth(in.dry_depth)
{
    for (const auto& s : in.bc_segments) {
        if (s.type != BoundaryType::stage) { continue; }
        std::vector<double> time{0.0};
        std::vector<double> level{s.level};
        if (!s.file.empty()) {
            read_time_table("flume.bc." + s.name + ".file", s.file, "surface elevation", "m", time,
                            level, true);
            const auto range = std::minmax_element(level.begin(), level.end());
            if (!(*range.first >= -stage_level_max && *range.second <= stage_level_max)) {
                std::ostringstream msg;
                msg << std::setprecision(17) << "flume.bc." << s.name << ".file (" << s.file
                    << "): the surface elevations must be from -1e5 to 1e5 m; they run from "
                    << *range.first << " to " << *range.second;
                amrex::Abort(msg.str());
            }
            const bool linear = s.interpolation == RainInterpolation::linear;
            amrex::Print() << "FLUME: stage " << s.name << ": level from " << s.file << ", "
                           << time.size() << " entries, " << (linear ? "linear" : "step")
                           << " in time, from " << *range.first << " to " << *range.second
                           << " m on " << stage_side_name(s.direction, s.high) << "\n";
        } else {
            amrex::Print() << "FLUME: stage " << s.name << ": level " << s.level << " m on "
                           << stage_side_name(s.direction, s.high) << "\n";
        }
        m_segments.push_back(Segment{s.name, s.direction, s.high, s.cell_lo, s.cell_hi,
                                     TimeTable(std::move(time), std::move(level),
                                               s.interpolation)});
    }
}

void
Stage::fill (amrex::MultiFab& state, const amrex::MultiFab& bed, double time) const
{
    AMREX_ALWAYS_ASSERT(bed.nGrowVect().allGE(state.nGrowVect()));
    for (const auto& s : m_segments) {
        fill_segment(state, bed, m_geom.Domain(), s.d, s.high, s.lo, s.hi,
                     static_cast<amrex::Real>(s.level.value(time)), m_gravity, m_dry_depth);
    }
}

amrex::Real
Stage::max_rate (const amrex::MultiFab& state, const amrex::MultiFab& bed, double t0,
                 double t1) const
{
    amrex::Real rate = amrex::Real(0.0);
    for (const auto& s : m_segments) {
        rate = std::max(rate, segment_rate(state, bed, m_geom.Domain(), s.d, s.high, s.lo, s.hi,
                                           static_cast<amrex::Real>(s.level.min_value(t0, t1)),
                                           static_cast<amrex::Real>(s.level.max_value(t0, t1)),
                                           m_gravity, m_dry_depth, m_geom.InvCellSize(s.d),
                                           m_geom.InvCellSize(1 - s.d)));
    }
    if (!m_segments.empty()) {
        amrex::ParallelAllReduce::Max(rate, amrex::ParallelDescriptor::Communicator());
    }
    return rate;
}

} // namespace flume
