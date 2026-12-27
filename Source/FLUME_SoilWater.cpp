#include "FLUME_SoilWater.H"
#include "FLUME_CellParameter.H"
#include "FLUME_Rain.H"
#include "FLUME_WaterBalance.H"

#include <AMReX.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_ParReduce.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>

#include <limits>
#include <string>
#include <utility>

namespace flume {

namespace {

//! The largest rate P / C or 1 / k a cell may have, 1/s: far above any soil
//! (1e30 1/s empties a store in 1e-30 s), and small enough that every
//! product of a rate, a storage and a step in soil_column_step stays finite
//! in both precisions.
constexpr double max_soil_rate = 1.0e30;

//! Convert the inputs in place: C and S_0 mm to m, P (mm/h) to P / C (1/s)
//! (0 where C = 0), k (h) to 1 / k (1/s). Returns the numbers of cells, over
//! all ranks, that start with more water than their capacity and whose P / C
//! or 1 / k is above max_soil_rate. A free function: nvcc does not accept a
//! device lambda in a constructor.
std::pair<amrex::Long, amrex::Long>
convert_soil_inputs (amrex::MultiFab& c, amrex::MultiFab& s, amrex::MultiFab& p,
                     amrex::MultiFab& b)
{
    const auto& cc = c.arrays();
    const auto& ss = s.arrays();
    const auto& pp = p.arrays();
    const auto& bb = b.arrays();
    const double big = max_soil_rate;
    // The shortest return time, h, whose 1 / k is at most `big`.
    const double k_min = 1.0 / (3600.0 * big);
    auto r = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpSum, amrex::ReduceOpSum>{},
                              amrex::TypeList<amrex::Long, amrex::Long>{}, c, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            -> amrex::GpuTuple<amrex::Long, amrex::Long>
        {
            const amrex::Real cap = cc[box_no](i, j, k);
            const amrex::Real s0 = ss[box_no](i, j, k);
            // In double: P / C of a thin layer, 1 / k of a short time.
            const double p_rate = static_cast<double>(pp[box_no](i, j, k)) / 3.6e6;
            const double cap_m = static_cast<double>(cap) * 1.0e-3;
            const double k_h = static_cast<double>(bb[box_no](i, j, k));
            cc[box_no](i, j, k) = static_cast<amrex::Real>(cap_m);
            ss[box_no](i, j, k) = static_cast<amrex::Real>(static_cast<double>(s0) * 1.0e-3);
            // Whether the rates are at most `big`, decided without forming
            // a rate that is not: no division or conversion here can
            // overflow or divide by 0, also where the compiler computes
            // both arms of a select (FP traps on overflow and on division
            // by zero stay quiet, and the run stops in the constructor
            // with a message that names the keys). A cell with no soil
            // layer (C = 0) holds nothing and does not percolate.
            const double p_floor = p_rate / big;
            const bool fits = (cap_m > 0.0 ? p_floor <= cap_m : true) && k_h >= k_min;
            // Each divisor is at least the value that gives `big`, and at
            // least the smallest normal double: the quotients are finite
            // and at most `big`, which fits a Real in both precisions.
            const double perc = p_rate / amrex::max(amrex::max(cap_m, p_floor),
                                                    std::numeric_limits<double>::min());
            const double inv_k = (1.0 / 3600.0) / amrex::max(k_h, k_min);
            pp[box_no](i, j, k) = (cap_m > 0.0) ? static_cast<amrex::Real>(perc)
                                                : amrex::Real(0.0);
            bb[box_no](i, j, k) = static_cast<amrex::Real>(inv_k);
            return {amrex::Long(s0 > cap ? 1 : 0), amrex::Long(fits ? 0 : 1)};
        });
    amrex::Long n[2] = {amrex::get<0>(r), amrex::get<1>(r)};
    amrex::ParallelDescriptor::ReduceLongSum(n, 2);
    return {n[0], n[1]};
}

//! Convert a depth in place, mm to m, in double as convert_soil_inputs does.
void
mm_to_m (amrex::MultiFab& depth)
{
    const auto& g = depth.arrays();
    amrex::ParallelFor(depth, [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            g[box_no](i, j, k) = static_cast<amrex::Real>(
                static_cast<double>(g[box_no](i, j, k)) * 1.0e-3);
        });
    amrex::Gpu::streamSynchronize();
}

//! The largest (1 - d)(a S + b G) over the cells of all ranks, 1/s times m
//! (SoilReturn::start_step). A free function: the kernels of a source
//! capture no `this` (FLUME_Source.H).
double
max_return_rate (const SoilWater& w)
{
    const auto& ss = w.soil.const_arrays();
    const auto& sc = w.soil_carry.const_arrays();
    const auto& gg = w.lower.const_arrays();
    const auto& gc = w.lower_carry.const_arrays();
    const auto& aa = w.percolation.const_arrays();
    const auto& bb = w.outflow_rate.const_arrays();
    const auto& dd = w.deep_fraction.const_arrays();
    double r = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpMax>{},
                                amrex::TypeList<double>{}, w.soil, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            -> amrex::GpuTuple<double>
        {
            return {(static_cast<double>(aa[box_no](i, j, k))
                     * (static_cast<double>(ss[box_no](i, j, k))
                        + static_cast<double>(sc[box_no](i, j, k)))
                     + static_cast<double>(bb[box_no](i, j, k))
                     * (static_cast<double>(gg[box_no](i, j, k))
                        + static_cast<double>(gc[box_no](i, j, k))))
                    * (1.0 - static_cast<double>(dd[box_no](i, j, k)))};
        });
    amrex::ParallelDescriptor::ReduceRealMax(r);
    return r;
}

//! One step of the stores of every cell (soil_column_step): the outflow of
//! the lower store goes 1 - d to `step_return` and d to `deep`.
void
move_soil_water (SoilWater& w, amrex::Real dt)
{
    const auto& ss = w.soil.arrays();
    const auto& sc = w.soil_carry.arrays();
    const auto& gg = w.lower.arrays();
    const auto& gc = w.lower_carry.arrays();
    const auto& aa = w.percolation.const_arrays();
    const auto& bb = w.outflow_rate.const_arrays();
    const auto& dd = w.deep_fraction.const_arrays();
    const auto& rr = w.step_return.arrays();
    const auto& ll = w.deep.arrays();
    const auto& lc = w.deep_carry.arrays();
    // Each cell reads and writes only itself. In double precision, on the
    // stores with their carries; the stores are stored back as a value and
    // its rounding, so the outflow is what they lost.
    amrex::ParallelFor(w.soil,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            double s = static_cast<double>(ss[box_no](i, j, k))
                       + static_cast<double>(sc[box_no](i, j, k));
            double g = static_cast<double>(gg[box_no](i, j, k))
                       + static_cast<double>(gc[box_no](i, j, k));
            const double out = soil_column_step(s, g, static_cast<double>(aa[box_no](i, j, k)),
                                                static_cast<double>(bb[box_no](i, j, k)),
                                                static_cast<double>(dt));
            const double d = static_cast<double>(dd[box_no](i, j, k));
            const double back = (1.0 - d) * out;
            const auto s_r = static_cast<amrex::Real>(s);
            const auto g_r = static_cast<amrex::Real>(g);
            ss[box_no](i, j, k) = s_r;
            sc[box_no](i, j, k) = static_cast<amrex::Real>(s - static_cast<double>(s_r));
            gg[box_no](i, j, k) = g_r;
            gc[box_no](i, j, k) = static_cast<amrex::Real>(g - static_cast<double>(g_r));
            rr[box_no](i, j, k) = static_cast<amrex::Real>(back);
            const amrex::Real l0 = ll[box_no](i, j, k);
            const amrex::Real yl = static_cast<amrex::Real>(out - back) + lc[box_no](i, j, k);
            const amrex::Real l1 = l0 + yl;
            lc[box_no](i, j, k) = yl - (l1 - l0);
            ll[box_no](i, j, k) = l1;
        });
    amrex::Gpu::streamSynchronize();
}

//! Add the return of the step to the total returned: a compensated sum of
//! what is handed to the state, so that with its carry it follows the state.
void
add_to_returned (SoilWater& w)
{
    const auto& rr = w.step_return.const_arrays();
    const auto& tt = w.returned.arrays();
    const auto& tc = w.returned_carry.arrays();
    amrex::ParallelFor(w.returned,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            const amrex::Real t0 = tt[box_no](i, j, k);
            const amrex::Real y = rr[box_no](i, j, k) + tc[box_no](i, j, k);
            const amrex::Real t1 = t0 + y;
            tc[box_no](i, j, k) = y - (t1 - t0);
            tt[box_no](i, j, k) = t1;
        });
    amrex::Gpu::streamSynchronize();
}

//! Empty both stores and stop the percolation in the cells where
//! `buildings` (may be null) is above 0. Returns the number of such cells over all ranks.
amrex::Long
no_soil_in_buildings (amrex::MultiFab& soil, amrex::MultiFab& lower, amrex::MultiFab& perc,
                      const amrex::MultiFab* buildings)
{
    if (buildings == nullptr) { return 0; }
    const auto& ss = soil.arrays();
    const auto& gg = lower.arrays();
    const auto& pp = perc.arrays();
    const auto& b = buildings->const_arrays();
    amrex::Long n = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpSum>{},
                                     amrex::TypeList<amrex::Long>{}, soil, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            -> amrex::GpuTuple<amrex::Long>
        {
            if (b[box_no](i, j, k) > amrex::Real(0.0)) {
                ss[box_no](i, j, k) = amrex::Real(0.0);
                gg[box_no](i, j, k) = amrex::Real(0.0);
                pp[box_no](i, j, k) = amrex::Real(0.0);
                return {amrex::Long(1)};
            }
            return {amrex::Long(0)};
        });
    amrex::ParallelDescriptor::ReduceLongSum(n);
    return n;
}

} // namespace

SoilWater::SoilWater (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
                      const amrex::DistributionMapping& dm, const amrex::MultiFab* buildings)
    : capacity(ba, dm, 1, 0), soil(ba, dm, 1, 0), soil_carry(ba, dm, 1, 0), lower(ba, dm, 1, 0),
      lower_carry(ba, dm, 1, 0), percolation(ba, dm, 1, 0), outflow_rate(ba, dm, 1, 0),
      deep_fraction(ba, dm, 1, 0), returned(ba, dm, 1, 0), returned_carry(ba, dm, 1, 0),
      deep(ba, dm, 1, 0), deep_carry(ba, dm, 1, 0), add_carry(ba, dm, 1, 0),
      step_return(ba, dm, 1, 0), cover(ba, dm, 1, 0)
{
    const amrex::Real zero = amrex::Real(0.0);
    const amrex::Real inf = std::numeric_limits<amrex::Real>::infinity();
    const std::string c = fill_cell_parameter(capacity, in.sw_capacity, "soil_water.capacity",
                                              geom, zero, true, inf, false, ">= 0 (mm)");
    const std::string s = fill_cell_parameter(soil, in.sw_initial, "soil_water.initial", geom,
                                              zero, true, inf, false, ">= 0 (mm)");
    const std::string g = fill_cell_parameter(lower, in.sw_lower_initial,
                                              "soil_water.lower_initial", geom, zero, true,
                                              inf, false, ">= 0 (mm)");
    const std::string p = fill_cell_parameter(percolation, in.sw_percolation,
                                              "soil_water.percolation", geom, zero, true, inf,
                                              false, ">= 0 (mm/h)");
    const std::string k = fill_cell_parameter(outflow_rate, in.sw_return_time,
                                              "soil_water.return_time", geom, zero, false, inf,
                                              false, "> 0 (h)");
    const std::string d = fill_cell_parameter(deep_fraction, in.sw_deep_fraction,
                                              "soil_water.deep_fraction", geom, zero, true,
                                              amrex::Real(1.0), true, ">= 0 and <= 1");
    // Buildings first: their stores are emptied whatever `initial` and
    // `lower_initial` give them, so a capacity of 0 under them does not stop the run.
    const amrex::Long n_building = no_soil_in_buildings(soil, lower, percolation, buildings);
    const auto [over, too_fast] = convert_soil_inputs(capacity, soil, percolation, outflow_rate);
    mm_to_m(lower);
    if (over > 0) {
        amrex::Abort("flume.soil_water.initial: " + std::to_string(over)
                     + " cell(s) start with more water than flume.soil_water.capacity");
    }
    if (too_fast > 0) {
        amrex::Abort("flume.soil_water.percolation / capacity or 1 / return_time: "
                     + std::to_string(too_fast) + " cell(s) give a rate above 1e30 1/s "
                     "(a capacity or return time near 0)");
    }
    for (amrex::MultiFab* mf : {&soil_carry, &lower_carry, &returned, &returned_carry, &deep,
                                &deep_carry, &add_carry, &step_return}) {
        mf->setVal(zero);
    }
    cover.setVal(amrex::Real(1.0));
    // With lateral flow, SoilLateral prints the key of that flow.
    amrex::Print() << "FLUME: soil water ("
                   << (in.soil_water_type == SoilWaterType::lateral ? "lateral" : "column")
                   << "): capacity " << c << " mm, initial " << s
                   << " mm, percolation " << p << " mm/h, return time " << k
                   << " h, deep fraction " << d;
    // Only where the inputs give it: the store starts empty by default.
    if (in.sw_lower_initial.value > zero || !in.sw_lower_initial.file.empty()) {
        amrex::Print() << ", lower store at the start " << g << " mm";
    }
    if (n_building > 0) { amrex::Print() << "; " << n_building << " building cell(s) hold none"; }
    amrex::Print() << "\n";
}

SoilReturn::SoilReturn (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
                        const amrex::DistributionMapping& dm,
                        const amrex::MultiFab* buildings, const amrex::MultiFab& bed)
    : m_soil(in, geom, ba, dm, buildings), m_geom(geom), m_cell_area(cell_area(geom))
{
    if (in.soil_water_type == SoilWaterType::lateral) {
        m_lateral = std::make_unique<SoilLateral>(in, geom, ba, dm, m_soil.capacity, buildings);
        // After T / C is formed with the capacity of the inputs.
        if (in.sw_valley_width) {
            m_lateral->narrow_valleys(m_soil, bed, geom, *in.sw_valley_width);
        }
    }
    if (!in.sw_stream_file.empty()) {
        m_stream = std::make_unique<SoilStream>(in.sw_stream_file, geom, ba, dm, buildings,
                                                m_soil);
    }
}

void
SoilReturn::apply (amrex::MultiFab& state, const SourceContext& ctx, amrex::Real dt)
{
    SoilWater& w = m_soil;
    move_soil_water(w, dt);
    if (m_stream) { m_stream->route(w); }
    add_to_returned(w);
    add_rain_depth(state, w.step_return, w.add_carry);
    if (m_lateral) {
        // After the two stores: the layers hand water down the slope, and
        // what a full layer cannot take falls on its cell as the returned
        // water does (the same carry: water not yet added to the state).
        m_lateral->move(w, ctx.bed, ctx.geom, dt);
        add_rain_depth(state, m_lateral->step_exfiltrated, w.add_carry);
    }
}

double
SoilReturn::balance_volume () const
{
    // What went to the state: the total handed to it, less what waits in
    // the carry of add_rain_depth.
    double v = volume(m_cell_area, local_sum(m_soil.returned))
               + volume(m_cell_area, local_sum(m_soil.returned_carry))
               - volume(m_cell_area, local_sum(m_soil.add_carry));
    if (m_lateral) {
        v += volume(m_cell_area, local_sum(m_lateral->exfiltrated))
             + volume(m_cell_area, local_sum(m_lateral->exfiltrated_carry));
    }
    return v;
}

std::optional<double>
SoilReturn::start_step (double /*time*/, const amrex::MultiFab& /*state*/,
                        const amrex::MultiFab& bed)
{
    // The outflow of a step is at most S (1 - e^(-a dt)) + G (1 - e^(-b dt))
    // <= (a S + b G) dt, of which 1 - d returns. The water x that infiltrates
    // in the step leaves the depth before any of it returns, and at most
    // (1 - d) x of it returns, so the depth gained in the step is at most
    // the rain plus (1 - d)(a S + b G) dt: the bound holds without a term
    // for x. With streams x can rise in another cell than its own: that is
    // max_moved_rate.
    m_max_rate = max_return_rate(m_soil);
    // A cell exfiltrates no more than it receives from its neighbours, and
    // a neighbour hands it at most S (1 - e^(-lam dt)) r / lam <= r S dt
    // across their face (r the rate of that face). S is the layer at the
    // start of the step: of the water x that infiltrates during the step a
    // neighbour hands on at most lam dt x, which the bound leaves out.
    if (m_lateral) { m_max_rate += m_lateral->max_rate(m_soil, bed, m_geom); }
    // What a stream cell receives comes on top of its own return, which
    // SoilStream::max_rate counts again: a bound, not the largest rate.
    if (m_stream) { m_max_rate += m_stream->max_rate(m_soil); }
    return std::nullopt;
}

double
SoilReturn::max_depth_rate (double /*t0*/, double /*t1*/) const
{
    return m_max_rate;
}

double
SoilReturn::max_moved_rate (double t0, double t1) const
{
    return m_stream ? m_stream->max_moved_rate(t1 - t0) : 0.0;
}

void
SoilReturn::write_checkpoint (CheckpointWriter& chk) const
{
    // The parameters, so that a restart with others stops (read_checkpoint).
    chk.put_multifab(name() + "_capacity", m_soil.capacity);
    chk.put_multifab(name() + "_percolation", m_soil.percolation);
    chk.put_multifab(name() + "_outflow_rate", m_soil.outflow_rate);
    chk.put_multifab(name() + "_deep_fraction", m_soil.deep_fraction);
    chk.put_multifab(name() + "_soil", m_soil.soil);
    chk.put_multifab(name() + "_soil_carry", m_soil.soil_carry);
    chk.put_multifab(name() + "_lower", m_soil.lower);
    chk.put_multifab(name() + "_lower_carry", m_soil.lower_carry);
    chk.put_multifab(name() + "_returned", m_soil.returned);
    chk.put_multifab(name() + "_returned_carry", m_soil.returned_carry);
    chk.put_multifab(name() + "_deep", m_soil.deep);
    chk.put_multifab(name() + "_deep_carry", m_soil.deep_carry);
    chk.put_multifab(name() + "_add_carry", m_soil.add_carry);
    if (m_lateral) { m_lateral->write_checkpoint(chk, name()); }
    if (m_stream) { m_stream->write_checkpoint(chk, name()); }
}

void
SoilReturn::read_checkpoint (const CheckpointReader& chk)
{
    const bool had = SoilLateral::in_checkpoint(chk, name());
    if (had && !m_lateral) {
        chk.fail("it was written with flume.soil_water.type = lateral, and the inputs have"
                 " column");
    }
    if (!had && m_lateral) {
        chk.fail("it was written with flume.soil_water.type = column, and the inputs have"
                 " lateral");
    }
    const bool had_stream = SoilStream::in_checkpoint(chk, name());
    if (had_stream != static_cast<bool>(m_stream)) {
        chk.fail(std::string("it was written ") + (had_stream ? "with" : "without")
                 + " flume.soil_water.stream_file, and the inputs have "
                 + (had_stream ? "none" : "one"));
    }
    if (m_stream) { m_stream->read_checkpoint(chk, name()); }
    // Each parameter of the checkpoint must be that of the inputs, cell by
    // cell, to the bit: with another capacity a layer could hold more than
    // it may, and with other rates the run would not be the run continued.
    const char* const keys[4] = {"capacity", "percolation", "outflow_rate", "deep_fraction"};
    const amrex::MultiFab* const fields[4] = {&m_soil.capacity, &m_soil.percolation,
                                              &m_soil.outflow_rate, &m_soil.deep_fraction};
    for (int n = 0; n < 4; ++n) {
        const amrex::MultiFab* mf = fields[n];
        amrex::MultiFab saved(mf->boxArray(), mf->DistributionMap(), 1, 0);
        chk.get_multifab(name() + "_" + keys[n], saved);
        amrex::MultiFab::Subtract(saved, *mf, 0, 0, 1, 0);
        if (saved.norm0(0, 0) != amrex::Real(0.0)) {
            chk.fail("its soil-water parameters (flume.soil_water.capacity, percolation,"
                     " return_time, deep_fraction and valley_width) differ from those of the"
                     " inputs");
        }
    }
    chk.get_multifab(name() + "_soil", m_soil.soil);
    chk.get_multifab(name() + "_soil_carry", m_soil.soil_carry);
    chk.get_multifab(name() + "_lower", m_soil.lower);
    chk.get_multifab(name() + "_lower_carry", m_soil.lower_carry);
    chk.get_multifab(name() + "_returned", m_soil.returned);
    chk.get_multifab(name() + "_returned_carry", m_soil.returned_carry);
    chk.get_multifab(name() + "_deep", m_soil.deep);
    chk.get_multifab(name() + "_deep_carry", m_soil.deep_carry);
    chk.get_multifab(name() + "_add_carry", m_soil.add_carry);
    if (m_lateral) { m_lateral->read_checkpoint(chk, name()); }
}

} // namespace flume
