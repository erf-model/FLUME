#include "FLUME_Source.H"
#include "FLUME_Drains.H"
#include "FLUME_Evaporation.H"
#include "FLUME_InflowSource.H"
#include "FLUME_Friction.H"
#include "FLUME_Infiltration.H"
#include "FLUME_Interception.H"
#include "FLUME_Culverts.H"
#include "FLUME_Pumps.H"
#include "FLUME_Rain.H"
#include "FLUME_SmaInfiltration.H"
#include "FLUME_SoilEvaporation.H"
#include "FLUME_SoilWater.H"
#ifdef FLUME_WITH_SWMM
#include "FLUME_Sewer.H"
#endif
#include "FLUME_Surge.H"
#include "FLUME_Bridges.H"
#include "FLUME_Channels.H"
#include "FLUME_Weirs.H"

#include <AMReX.H>
#include <AMReX_Print.H>

#include <utility>

namespace flume {

std::vector<std::unique_ptr<Source>>
make_sources (const Inputs& in, const amrex::Geometry& geom, const amrex::BoxArray& ba,
              const amrex::DistributionMapping& dm, const Forcing* forcing,
              const amrex::MultiFab* buildings, const amrex::MultiFab& bed,
              const Surge* surge, Weirs* weirs,
              Bridges* bridges, Channels* channels, const Burn* burn)
{
    std::vector<std::unique_ptr<Source>> sources;
    const Rain* rain = nullptr;
    if (forcing != nullptr) {
        // read_inputs requires rain with the canopy, which the rain calls.
        std::unique_ptr<Interception> canopy;
        if (in.interception) { canopy = std::make_unique<Interception>(in, geom, ba, dm, burn); }
        auto r = std::make_unique<Rain>(ba, dm, geom, *forcing, canopy.get());
        rain = r.get();
        sources.push_back(std::move(r));
        if (canopy) { sources.push_back(std::move(canopy)); }
    }
    for (const auto& spec : in.inflows) {
        sources.push_back(std::make_unique<InflowSource>(spec, geom, ba, dm, buildings,
                                                         in.bulking_factor()));
    }
    SoilWater* soil_water = nullptr;  // that of the soil water source, if any
    if (in.infiltration_type == InfiltrationType::green_ampt) {
        auto ga = std::make_unique<GreenAmpt>(in, geom, ba, dm, buildings, burn);
        // The soil water, right after the infiltration that fills it
        // (read_inputs requires green_ampt with it).
        std::unique_ptr<SoilReturn> soil;
        if (in.soil_water_type != SoilWaterType::none) {
            soil = std::make_unique<SoilReturn>(in, geom, ba, dm, buildings, bed);
            soil_water = &soil->soil_water();
            ga->set_soil_water(soil_water);
        }
        sources.push_back(std::move(ga));
        if (soil) { sources.push_back(std::move(soil)); }
    } else if (in.infiltration_type == InfiltrationType::sma) {
        // read_inputs requires the soil water with sma: the layer it fills.
        AMREX_ALWAYS_ASSERT(in.soil_water_type != SoilWaterType::none);
        auto soil = std::make_unique<SoilReturn>(in, geom, ba, dm, buildings, bed);
        soil_water = &soil->soil_water();
        sources.push_back(std::make_unique<SmaInfiltration>(in, geom, ba, dm, buildings,
                                                            *soil_water));
        sources.push_back(std::move(soil));
    } else if (in.infiltration_type == InfiltrationType::curve_number) {
        AMREX_ALWAYS_ASSERT(in.soil_water_type == SoilWaterType::none);
        // read_inputs requires rain with the curve number.
        AMREX_ALWAYS_ASSERT(rain != nullptr);
        sources.push_back(std::make_unique<CurveNumber>(in, geom, ba, dm, buildings, *rain));
    }
    Drains* drains = nullptr;
    if (!in.drains.empty()) {
        auto d = std::make_unique<Drains>(in, geom, ba, dm, buildings);
        drains = d.get();
        sources.push_back(std::move(d));
    }
#ifdef FLUME_WITH_SWMM
    // The drainage network, after the inlets that feed it. With
    // flume.sewer.exchange = head it may have no inlets: an outfall of the
    // nodes file couples it (read_inputs requires an inlet otherwise).
    if (!in.sewer_inp_file.empty()) {
        sources.push_back(std::make_unique<Sewer>(in, geom, ba, dm, drains, buildings));
    }
#else
    // read_inputs stops on flume.sewer.inp_file in a build without SWMM.
    AMREX_ALWAYS_ASSERT(in.sewer_inp_file.empty());
    amrex::ignore_unused(drains);
#endif
    for (const auto& spec : in.pumps) {
        auto p = std::make_unique<Pump>(spec, geom, buildings, in.dry_depth);
        const Pump& pump = *p;
        sources.push_back(std::move(p));
        if (pump.has_outlet()) { sources.push_back(std::make_unique<PumpReturn>(pump)); }
    }
    for (const auto& spec : in.culverts) {
        auto c = std::make_unique<Culvert>(spec, geom, buildings, in.dry_depth, in.gravity);
        const Culvert& culvert = *c;
        sources.push_back(std::move(c));
        sources.push_back(std::make_unique<CulvertEnd2>(culvert));
    }
    if (weirs != nullptr) {
        for (int w = 0; w < weirs->size(); ++w) {
            sources.push_back(std::make_unique<WeirSide>(*weirs, w, false));
            sources.push_back(std::make_unique<WeirSide>(*weirs, w, true));
        }
    }
    if (bridges != nullptr) {
        for (int b = 0; b < bridges->size(); ++b) {
            sources.push_back(std::make_unique<BridgeSide>(*bridges, b, false));
            sources.push_back(std::make_unique<BridgeSide>(*bridges, b, true));
        }
    }
    if (channels != nullptr) {
        for (int r = 0; r < channels->size(); ++r) {
            sources.push_back(std::make_unique<ChannelColumn>(*channels, r, ChannelColumnKind::inflow));
            sources.push_back(std::make_unique<ChannelColumn>(*channels, r, ChannelColumnKind::outflow));
            sources.push_back(std::make_unique<ChannelColumn>(*channels, r, ChannelColumnKind::storage));
        }
    }
    if (in.evaporation) {
        auto e = std::make_unique<Evaporation>(in, geom, ba, dm);
        const Evaporation& evaporation = *e;
        sources.push_back(std::move(e));
        // The soil layer, right after the surface water that goes first
        // (read_inputs requires the soil water and the evaporation with it).
        if (in.sw_depletion_fraction) {
            AMREX_ALWAYS_ASSERT(soil_water != nullptr);
            sources.push_back(std::make_unique<SoilEvaporation>(*in.sw_depletion_fraction, ba, dm,
                                                                evaporation, *soil_water));
        }
    }
    if (surge != nullptr && surge->has_wind()) {
        sources.push_back(std::make_unique<WindStress>(*surge, in.dry_depth));
        if (in.friction_manning_file.empty() && !(in.friction_manning > amrex::Real(0.0))
            && in.friction_model != FrictionModel::voellmy) {
            amrex::Print() << "FLUME: surge: note: wind without friction"
                              " (flume.friction.manning = 0): nothing limits the speed of thin"
                              " water at a shore, and the time step falls with it\n";
        }
    }
    // The quadratic law needs a Manning coefficient (checked in the inputs).
    if (!in.friction_manning_file.empty() || in.friction_manning > amrex::Real(0.0)
        || in.friction_model == FrictionModel::voellmy) {
        sources.push_back(std::make_unique<Friction>(in, geom, ba, dm, burn));
    }
    std::string names;
    for (const auto& s : sources) {
        if (!names.empty()) { names += ", "; }
        names += s->name();
    }
    amrex::Print() << "FLUME: sources: " << (names.empty() ? std::string("none") : names) << "\n";
    return sources;
}

} // namespace flume
