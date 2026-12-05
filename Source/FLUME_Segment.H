#ifndef FLUME_SEGMENT_H_
#define FLUME_SEGMENT_H_

#include <AMReX_Box.H>
#include <AMReX_IntVect.H>

#include <algorithm>

namespace flume {

// Boxes of a boundary segment: the cells lo to hi along a side of the
// domain, on the low (high = 0) or high (high = 1) side across direction d.

//! The name of the side: xlo, xhi, ylo or yhi.
inline const char*
side_name (int d, int high)
{
    const char* const n[2][2] = {{"xlo", "xhi"}, {"ylo", "yhi"}};
    return n[d][high];
}

//! The boundary cells lo to hi of the side.
inline amrex::Box
segment_cells (const amrex::Box& domain, int d, int high, int lo, int hi)
{
    const int t = 1 - d;
    const int face = (high == 0) ? domain.smallEnd(d) : domain.bigEnd(d);
    amrex::Box cells = domain;
    cells.setSmall(d, face);
    cells.setBig(d, face);
    cells.setSmall(t, lo);
    cells.setBig(t, hi);
    return cells;
}

//! The boundary faces of the cells lo to hi of the side: across direction
//! d, at the low edge of the domain or one past its last cell.
inline amrex::Box
segment_faces (const amrex::Box& domain, int d, int high, int lo, int hi)
{
    const int t = 1 - d;
    const int face = (high == 1) ? domain.bigEnd(d) + 1 : domain.smallEnd(d);
    amrex::IntVect a(0, 0, 0);
    amrex::IntVect b(0, 0, 0);
    a[d] = face;
    b[d] = face;
    a[t] = lo;
    b[t] = hi;
    return amrex::Box(a, b, amrex::IntVect::TheDimensionVector(d));
}

//! The ghost cells at index `ghost` across direction d of the fab of valid
//! box `valid`, cut to the cells lo to hi along the side. The box is not
//! ok() where the two do not overlap.
inline amrex::Box
ghost_strip (const amrex::Box& valid, int d, int ghost, int lo, int hi)
{
    const int t = 1 - d;
    amrex::Box strip = valid;
    strip.setSmall(d, ghost);
    strip.setBig(d, ghost);
    strip.setSmall(t, std::max(valid.smallEnd(t), lo));
    strip.setBig(t, std::min(valid.bigEnd(t), hi));
    return strip;
}

} // namespace flume

#endif
