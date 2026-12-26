#ifndef FLUME_INPUTS_H_
#define FLUME_INPUTS_H_

#include <AMReX_Array.H>
#include <AMReX_Geometry.H>
#include <AMReX_REAL.H>

#include <optional>
#include <string>
#include <vector>

namespace flume {

//! Largest flume.n_cell in x or y: 2^30, which leaves room below the largest
//! int for ghost-cell and node indices.
inline constexpr int n_cell_max = 1073741824;

//! Largest size of the level of a stage segment, m (flume.bc.<name>.level
//! and the entries of flume.bc.<name>.file): well above any elevation, and
//! small enough for g * level to stay finite in single precision.
inline constexpr double stage_level_max = 1.0e5;

//! The type of a boundary segment (flume.bc.<name>.type).
enum class BoundaryType : int {
    wall, outflow, zero_gradient, discharge, stage, normal_depth, rating_curve
};

//! Largest slope of a normal_depth segment (flume.bc.<name>.slope): the
//! slope of the friction line, above 0 and at most 1.
inline constexpr double normal_depth_slope_max = 1.0;

//! Where the rain comes from (flume.rain.type).
enum class RainType : int { none, constant, hyetograph, gridded, moving_cell, microphysics };

//! How a table in time runs between its entries: a hyetograph or gridded
//! rain (flume.rain.interpolation), and every other table that takes an
//! .interpolation key (hydrographs, levels, crests, evaporation, surge).
enum class RainInterpolation : int { step, linear };

//! The capacity law of a storm-drain inlet (flume.drains.<name>.type).
enum class DrainType : int { weir_orifice, approach_flow };

//! The infiltration loss model (flume.infiltration.type).
enum class InfiltrationType : int { none, green_ampt, curve_number, sma };

//! The recovery of the Green-Ampt infiltration capacity between storms
//! (flume.infiltration.green_ampt.recovery, FLUME_GreenAmptRecovery.H).
enum class GreenAmptRecoveryType : int { none, swmm };

//! The water of the soil below each cell (flume.soil_water.type,
//! FLUME_SoilWater.H).
enum class SoilWaterType : int { none, column, lateral };

//! The friction law of the bed (flume.friction.model, FLUME_Friction.H).
enum class FrictionModel : int { manning, quadratic, voellmy };

//! How the burn factors relax toward 1 with the time since the fire
//! (flume.burn.recovery): none (no recovery keys; the factors of the table
//! act as they are), exponential or linear (FLUME_Burn.H).
enum class BurnRecovery : int { none, exponential, linear };

//! How the drainage network exchanges water with its surface cells
//! (flume.sewer.exchange): overflow returns what a full junction cannot
//! hold; head also sets the stage of each outfall of the nodes file to the
//! level of its cell and stops the inlets of a node from draining below its
//! head.
enum class SewerExchange : int { overflow, head };

/**
 * A per-cell parameter: one value for every cell, or an ESRI ASCII grid of
 * values (flume.<key> or flume.<key>_file; not both). The soil parameters of
 * the infiltration models (flume.infiltration.<model>.<name>) and the
 * storage of the canopy (flume.interception.capacity) are such parameters.
 */
struct SoilParameter
{
    amrex::Real value = amrex::Real(0.0);  //!< the value, when `file` is empty
    std::string file;                      //!< the grid, or empty
};

/**
 * A segment of a side that is not periodic (flume.bc.<name>.*): the boundary
 * cells cell_lo to cell_hi along the side, all with one type. read_inputs
 * resolves flume.bc.<name>.range to these cells and checks them.
 */
struct BoundarySegment
{
    std::string name;
    int direction = 0;  //!< direction of the normal to the side: 0 x, 1 y
    int high = 0;       //!< 0 the low side, 1 the high side
    BoundaryType type = BoundaryType::wall;
    int cell_lo = 0;    //!< first boundary cell along the side
    int cell_hi = -1;   //!< last boundary cell along the side
    //! With type = discharge: the hydrograph file, lines of a time in s and
    //! a discharge in m3/s (flume.bc.<name>.file; required; not empty).
    //! With type = stage: the file of the water level, lines of a time in s
    //! and a surface elevation in m, of either sign (flume.bc.<name>.file;
    //! this or .level; not empty), or empty for a level that does not change.
    //! With type = rating_curve: the file of the curve, lines of a surface
    //! elevation in m (rising) and the discharge of the segment in m3/s
    //! (flume.bc.<name>.file; required; not empty).
    std::string file;
    //! With type = discharge or stage: how the value runs between the
    //! entries of the file (flume.bc.<name>.interpolation; default linear;
    //! step or linear; read only with .file)
    RainInterpolation interpolation = RainInterpolation::linear;
    //! With type = stage and no file: the surface elevation at the side, m,
    //! on the datum of the bed (flume.bc.<name>.level; this or .file; finite,
    //! from -stage_level_max to stage_level_max)
    double level = 0.0;
    //! With type = normal_depth: the slope of the friction line at the side
    //! (flume.bc.<name>.slope; required; above 0, at most 1)
    double slope = 0.0;
};

//! A gauge point (flume.gauges.<name>.location): the time series of the
//! cell that holds it is written to gauge_<name>.txt.
struct GaugePoint
{
    std::string name;
    amrex::Array<amrex::Real, 2> location{{amrex::Real(0.0), amrex::Real(0.0)}};  //!< x y, m
    //! flume.gauges.<name>.critical_elevation: a surface elevation, m on the
    //! datum, that the gauge's cell is watched against (FLUME_AssetLevels.H);
    //! finite, and not below the bed of the cell (checked once the bed is
    //! built). Unset: the gauge has no level.
    std::optional<amrex::Real> critical_elevation;
};

/**
 * A storm-drain inlet, or the inlets of a list file, with one capacity law
 * and one set of parameters (flume.drains.<name>.*, FLUME_Drains.H). With
 * `file` empty it is one inlet in the cell that holds `location`; else one
 * inlet at each point of the file.
 */
struct DrainInlet
{
    std::string name;
    DrainType type = DrainType::weir_orifice;  //!< the capacity law
    amrex::Array<amrex::Real, 2> location{{amrex::Real(0.0), amrex::Real(0.0)}};  //!< x y, m
    std::string file;  //!< lines of x and y, m (flume.drains.<name>.file); empty: `location`
    amrex::Real perimeter = amrex::Real(0.0);  //!< weir length P, m (weir_orifice)
    amrex::Real area = amrex::Real(0.0);       //!< A, m2: open area (weir_orifice), grate area (approach_flow)
    amrex::Real weir_coefficient = amrex::Real(1.66);    //!< C_w, m^(1/2)/s (weir_orifice)
    amrex::Real orifice_coefficient = amrex::Real(0.67); //!< C_o, no unit (weir_orifice)
    amrex::Real coefficient = amrex::Real(0.302);        //!< k, no unit (approach_flow)
    amrex::Real froude_exponent = amrex::Real(-0.816);   //!< alpha, no unit (approach_flow)
    //! The node of the drainage network that takes the water of these inlets
    //! (flume.drains.<name>.node; needs flume.sewer.inp_file); empty: the
    //! water leaves the model
    std::string node;
};

/**
 * An inflow inside the domain (flume.inflows.<name>.*): the discharge of a
 * hydrograph file added to the cell that holds a point, or spread over the
 * cells a line crosses by the length of the line in each
 * (FLUME_InflowSource.H).
 */
struct InflowSpec
{
    std::string name;
    bool line = false;  //!< a line (flume.inflows.<name>.line), else a point (.location)
    //! The point x y, or the ends x0 y0 x1 y1 of the line, m (the point uses 0 and 1)
    amrex::Array<amrex::Real, 4> coords{{amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0),
                                         amrex::Real(0.0)}};
    //! Lines of a time in s and a discharge in m3/s (flume.inflows.<name>.file)
    std::string file;
    //! How the discharge runs between the entries of the file
    //! (flume.inflows.<name>.interpolation; default linear; step or linear)
    RainInterpolation interpolation = RainInterpolation::linear;
};

/**
 * A pump (flume.pumps.<name>.*, FLUME_Pumps.H): water taken from the cell
 * that holds `intake` and returned to the cell that holds `outlet`, or
 * removed from the domain without one, at a fixed rate or at the rate of a
 * curve against the level difference, all the time or switched by the level
 * at the intake, and optionally out of service over given times.
 */
struct PumpSpec
{
    std::string name;
    amrex::Array<amrex::Real, 2> intake{{amrex::Real(0.0), amrex::Real(0.0)}};  //!< x y, m
    bool has_outlet = false;  //!< flume.pumps.<name>.outlet is given
    amrex::Array<amrex::Real, 2> outlet{{amrex::Real(0.0), amrex::Real(0.0)}};  //!< x y, m
    amrex::Real rate = amrex::Real(0.0);  //!< m3/s, >= 0 (flume.pumps.<name>.rate); with `file` empty
    //! Lines of a level difference in m and a discharge in m3/s
    //! (flume.pumps.<name>.file); empty: the fixed `rate`
    std::string file;
    bool switched = false;  //!< on_level and off_level are given
    amrex::Real on_level = amrex::Real(0.0);   //!< surface elevation at the intake, m
    amrex::Real off_level = amrex::Real(0.0);  //!< surface elevation at the intake, m; below on_level
    //! Start and end times, s, of the spans the pump is out of service
    //! (flume.pumps.<name>.outage): pairs, finite, >= 0, strictly
    //! increasing; empty: always in service
    std::vector<double> outage;
};

/**
 * A culvert (flume.culverts.<name>.*, FLUME_Culverts.H): a rectangular
 * barrel between the cell that holds `end1` and the cell that holds `end2`.
 * Water passes from the end with the higher surface to the other, at the
 * discharge the two levels give; with `flap_gate`, only from end1 to end2.
 */
struct CulvertSpec
{
    std::string name;
    amrex::Array<amrex::Real, 2> end1{{amrex::Real(0.0), amrex::Real(0.0)}};  //!< x y, m
    amrex::Array<amrex::Real, 2> end2{{amrex::Real(0.0), amrex::Real(0.0)}};  //!< x y, m
    amrex::Real width = amrex::Real(0.0);   //!< m, > 0 (flume.culverts.<name>.width)
    amrex::Real height = amrex::Real(0.0);  //!< m, > 0 (flume.culverts.<name>.height)
    //! Elevation of the floor of the barrel at its highest point, m, on the
    //! datum of the bed (flume.culverts.<name>.invert)
    amrex::Real invert = amrex::Real(0.0);
    //! > 0 and <= 1 (flume.culverts.<name>.discharge_coefficient; no default)
    amrex::Real coefficient = amrex::Real(0.0);
    //! 0 or 1 (flume.culverts.<name>.flap_gate): 1 passes water only from
    //! end1 to end2, a flap gate at end2 that shuts against water from that
    //! side
    int flap_gate = 0;
};

/**
 * A weir (flume.weirs.<name>.*, FLUME_Weirs.H): a straight line of cell faces
 * from `start` to `end`, along x or along y, where the discharge of a weir
 * with the crest elevation `crest`, or the elevation of the table
 * `crest_file` at the time of the stage, takes the place of the flux of the
 * scheme.
 */
struct WeirSpec
{
    std::string name;
    amrex::Array<amrex::Real, 2> start{{amrex::Real(0.0), amrex::Real(0.0)}};  //!< x y, m
    amrex::Array<amrex::Real, 2> end{{amrex::Real(0.0), amrex::Real(0.0)}};    //!< x y, m
    amrex::Real crest = amrex::Real(0.0);        //!< crest elevation, m (in the datum of the bed); without crest_file
    std::string crest_file;                      //!< lines of a time in s and a crest elevation in m; empty: `crest`
    RainInterpolation interpolation = RainInterpolation::linear;  //!< of crest_file
    amrex::Real coefficient = amrex::Real(0.0);  //!< discharge coefficient, -, above 0, at most weir_coefficient_max
    //! A breach (flume.weirs.<name>.breach.*; with `crest` only): the crest
    //! falls linearly from `crest` to `breach_base` over `breach_duration`,
    //! from the time `breach_time` or from the end of the first step at
    //! which the head over the crest on either side reaches
    //! `breach_trigger_head`. Neither set: no breach.
    std::optional<double> breach_time;               //!< s, >= 0
    std::optional<amrex::Real> breach_trigger_head;  //!< m, above 0
    amrex::Real breach_base = amrex::Real(0.0);      //!< m, below `crest`, at or above the bed beside the weir
    double breach_duration = 0.0;                    //!< s, above 0
    [[nodiscard]] bool has_breach () const
    {
        return breach_time.has_value() || breach_trigger_head.has_value();
    }
};

//! How the downstream end of a sub-grid channel lets water out
//! (flume.channels.<name>.outlet).
enum class ChannelOutlet
{
    free,   //!< the water leaves as the last cell carries it (zero gradient)
    level,  //!< a water level outside the end (flume.channels.<name>.outlet_level)
    wall    //!< no water leaves
};

/**
 * A sub-grid channel (flume.channels.<name>.*, FLUME_Channels.H): a
 * rectangular channel narrower than a cell along a path of cells, each row
 * of `file` one cell (x y width bed_elevation, upstream first), with the
 * Manning coefficient `manning`, a discharge entering at the upstream end
 * (`inflow` or the hydrograph `inflow_file`; none: the end is closed) and
 * the downstream end `outlet`.
 */
struct ChannelSpec
{
    std::string name;
    std::string file;                         //!< rows x y width bed_elevation, m
    amrex::Real manning = amrex::Real(0.0);   //!< s/m^(1/3), above 0, at most 1
    std::optional<double> inflow;             //!< m3/s, from 0 to 1e6
    std::string inflow_file;                  //!< lines of a time in s and a discharge in m3/s
    RainInterpolation interpolation = RainInterpolation::linear;  //!< of inflow_file
    std::optional<amrex::Real> inflow_depth;  //!< m, above 0, at most 1e3
    ChannelOutlet outlet = ChannelOutlet::free;
    amrex::Real outlet_level = amrex::Real(0.0);  //!< m, -1e5 to 1e5; with ChannelOutlet::level
};

//! Largest flume.weirs.<name>.discharge_coefficient. 1 is critical flow over
//! the crest without loss of head.
inline constexpr double weir_coefficient_max = 1.5;

/**
 * A bridge (flume.bridges.<name>.*, FLUME_Bridges.H): a straight line of cell
 * faces from `start` to `end`, along x or along y, under a deck from the low
 * chord `low_chord` to the top of the deck `high_chord`. Below the low chord
 * the faces keep the flux of the scheme; once the water reaches the deck the
 * flow through the opening and over the deck takes its place.
 */
struct BridgeSpec
{
    std::string name;
    amrex::Array<amrex::Real, 2> start{{amrex::Real(0.0), amrex::Real(0.0)}};  //!< x y, m
    amrex::Array<amrex::Real, 2> end{{amrex::Real(0.0), amrex::Real(0.0)}};    //!< x y, m
    amrex::Real low_chord = amrex::Real(0.0);   //!< underside of the deck, m (datum of the bed)
    amrex::Real high_chord = amrex::Real(0.0);  //!< top of the deck, m, at or above low_chord
    amrex::Real opening_coefficient = amrex::Real(0.0);  //!< -, above 0, at most 1
    amrex::Real deck_coefficient = amrex::Real(0.0);     //!< -, above 0, at most weir_coefficient_max
};

/**
 * The run's inputs, all in the "flume" namespace of the inputs file.
 *
 * Every key has a range check that aborts with a message naming the key. A key
 * in the "flume" namespace that no reader asked for also aborts, so a
 * misspelled key cannot be ignored silently. A value of the wrong type (text
 * for a number, 1.5 for an integer) is stopped by AMReX's parser instead.
 */
struct Inputs
{
    //! Number of cells in x and y (flume.n_cell; required; each 1 to n_cell_max)
    amrex::Array<int, 2> n_cell{{0, 0}};

    //! Lower corner of the domain in x and y, m (flume.prob_lo; default 0 0; finite)
    amrex::Array<amrex::Real, 2> prob_lo{{amrex::Real(0.0), amrex::Real(0.0)}};

    //! Upper corner of the domain in x and y, m (flume.prob_hi; required; finite;
    //! > prob_lo; (prob_hi - prob_lo) / n_cell resolvable in amrex::Real)
    amrex::Array<amrex::Real, 2> prob_hi{{amrex::Real(0.0), amrex::Real(0.0)}};

    //! Whether the domain is periodic in x and y (flume.periodic; default 0 0;
    //! each 0 or 1). A side that is not periodic is made of the segments
    //! below, and is a wall where no segment covers it.
    amrex::Array<int, 2> periodic{{0, 0}};

    //! Segments of the sides that are not periodic (flume.bc.segments and
    //! flume.bc.<name>.side, .type, .range, with type = discharge .file and
    //! .interpolation, with type = stage .level, or .file and
    //! .interpolation, with type = normal_depth .slope, and with type =
    //! rating_curve .file; default none: every such side is a wall), in the
    //! order listed.
    std::vector<BoundarySegment> bc_segments;

    //! Largest box edge in cells (flume.max_grid_size; default 64; >= 1)
    int max_grid_size = 64;

    //! Plotfile name prefix (flume.plot_file; default "plt"; not empty)
    std::string plot_file = "plt";

    //! Steps between plotfiles (flume.plot_int; default 0; >= 0). The first
    //! and the last state are always written; 0 writes only those.
    int plot_int = 0;

    //! Steps between lines of the water-balance log and of the gauge files
    //! (flume.log_int; default 1; >= 0). The first and the last step are
    //! always logged; 0 writes neither and keeps no balance.
    int log_int = 1;

    //! Checkpoint name prefix (flume.check_file; default "chk"; not empty)
    std::string check_file = "chk";

    //! Steps between checkpoints (flume.check_int; default 0; >= 0). With a
    //! value above 0 the last step is also written; 0 writes none.
    int check_int = 0;

    //! Checkpoint to continue from (flume.restart; default none: the run
    //! starts from the initial state; not empty)
    std::string restart;

    //! Whether the plotfiles carry the flood maps: maximum depth, maximum
    //! speed, maximum depth times speed and first arrival time
    //! (flume.flood_maps; default 0; 0 or 1)
    int flood_maps = 0;

    //! Depth above which water has arrived in a cell, m
    //! (flume.flood_maps.arrival_depth; default flume.dry_depth; finite,
    //! >= flume.dry_depth; needs flume.flood_maps = 1)
    amrex::Real arrival_depth = amrex::Real(0.0);

    //! Gauge points (flume.gauges.names and flume.gauges.<name>.location;
    //! default none; no two names that differ only in case; needs
    //! flume.log_int > 0), in the order listed. Each writes gauge_<name>.txt.
    std::vector<GaugePoint> gauges;

    //! Storm-drain inlets (flume.drains.names and flume.drains.<name>.*;
    //! default none), in the order listed:
    //!   - type: weir_orifice (default) or approach_flow;
    //!   - location: x y, m (inside the domain, on its edge too), or
    //!   - file: lines of x and y, m, one inlet each (exactly one of the two);
    //!   - area: A, m2, the open area of a weir_orifice inlet and the area of the
    //!     grate of an approach_flow inlet (required; finite, > 0 and <= the area of a cell);
    //!   with weir_orifice only:
    //!   - perimeter: weir length P, m (required; finite, > 0);
    //!   - weir_coefficient: C_w, m^(1/2)/s (default 1.66; finite, > 0);
    //!   - orifice_coefficient: C_o (default 0.67; finite, > 0 and <= 1);
    //!   with approach_flow only:
    //!   - coefficient: k (default 0.302; finite, > 0);
    //!   - froude_exponent: alpha (default -0.816; finite, >= -1 and <= 0).
    //! An inlet of `location` has a cell of its own; the inlets of one file
    //! may share cells. None sits in a building cell (checked when the
    //! inlets are placed, FLUME_Drains.H).
    std::vector<DrainInlet> drains;

    //! The drainage network, run by EPA SWMM 5.2 (flume.sewer.*,
    //! FLUME_Sewer.H; needs a build with -DFLUME_WITH_SWMM=ON). On when
    //! sewer_inp_file is given (default none):
    //!   - inp_file: the SWMM input file (flow units CMS);
    //!   - nodes_file: lines of a node name, x and y in m, the surface cell
    //!     of each coupled node (required with inp_file);
    //!   - report_file: the SWMM report (default sewer.rpt);
    //!   - output_file: the SWMM binary results (default sewer.out);
    //!   no two of the four files the same file;
    //!   - exchange: overflow (default) or head (needs FLOW_ROUTING DYNWAVE).
    std::string sewer_inp_file;
    std::string sewer_nodes_file;
    std::string sewer_report_file = "sewer.rpt";
    std::string sewer_output_file = "sewer.out";
    SewerExchange sewer_exchange = SewerExchange::overflow;

    //! Inflows inside the domain (flume.inflows.names and
    //! flume.inflows.<name>.*; default none), in the order listed:
    //!   - location: x y of a point, m, or
    //!   - line: x0 y0 x1 y1 of the ends of a line, m (exactly one of the
    //!     two; inside the domain, on its edge too; a line longer than 0);
    //!   - file: lines of a time in s and a discharge in m3/s (required; not empty);
    //!   - interpolation: step or linear (default linear).
    //! No cell of an inflow is a building cell (checked when the inflows
    //! are placed, FLUME_InflowSource.H).
    std::vector<InflowSpec> inflows;

    //! Pumps (flume.pumps.names and flume.pumps.<name>.*; default none), in
    //! the order listed: each has an intake (.intake = x y, m, inside the
    //! domain or on its edge), optionally an outlet (.outlet = x y; without
    //! it the water leaves the domain), and a fixed rate (.rate, m3/s, >= 0)
    //! or a curve file (.file: a level difference in m, strictly increasing,
    //! and a discharge in m3/s, >= 0 and not increasing, per line; needs an
    //! outlet). With .on_level and .off_level (m, both or neither, off below
    //! on) the pump starts when the surface elevation at the intake reaches
    //! on_level and stops when it falls to off_level. With .outage (pairs of
    //! a start and an end time, s, >= 0, strictly increasing) the pump moves
    //! no water over those spans, whatever its levels. The intake and the
    //! outlet are different cells, and neither is a building cell (checked
    //! when the pumps are placed, FLUME_Pumps.H).
    std::vector<PumpSpec> pumps;

    //! Culverts (flume.culverts.names and flume.culverts.<name>.*; default
    //! none), in the order listed: each has two ends (.end1 and .end2 = x y,
    //! m, inside the domain or on its edge), a rectangular barrel (.width
    //! and .height, m, > 0), the elevation of its floor (.invert, m, at or
    //! above the bed of the two cells) and a discharge coefficient
    //! (.discharge_coefficient, > 0 and <= 1); all are required. The two
    //! ends are different cells, and neither is a building cell (checked
    //! when the culverts are placed, FLUME_Culverts.H).
    std::vector<CulvertSpec> culverts;

    //! Weirs (flume.weirs.names, each with flume.weirs.<name>.*; default
    //! none), in the order listed: each has two points inside the domain
    //! (.start and .end = x y, m) that share x or y and differ in the other,
    //! a crest elevation (.crest, m, finite) or a table of crest elevations
    //! in time (.crest_file, read linear or step by .interpolation, default
    //! linear), one of the two, and a discharge coefficient
    //! (.discharge_coefficient, above 0, at most weir_coefficient_max). With
    //! .crest, a breach: .breach.time (s, >= 0) or .breach.trigger_head (m,
    //! above 0), not both, each with .breach.base (m, below .crest) and
    //! .breach.duration (s, above 0); .breach.base and .breach.duration are
    //! read only with one of the first two. No
    //! other key has a default. The weir takes the cell faces of the grid line
    //! nearest to the two points, beside the cells whose centre lies between
    //! them; the line is inside the domain, holds a face, shares none with
    //! another weir, has no building cell beside it and a crest (and a
    //! breach base) at or above the bed on both sides (checked when the
    //! weirs are placed, FLUME_Weirs.H).
    std::vector<WeirSpec> weirs;

    //! Bridges (flume.bridges.names, each with flume.bridges.<name>.*;
    //! default none), in the order listed: each has two points inside the
    //! domain (.start and .end = x y, m) that share x or y and differ in the
    //! other, the elevation of the underside of the deck (.low_chord, m,
    //! finite) and of its top (.high_chord, m, at or above .low_chord), and
    //! two discharge coefficients, of the opening (.opening_coefficient,
    //! above 0, at most 1) and of the deck (.deck_coefficient, above 0, at
    //! most weir_coefficient_max). No key has a default. The faces are taken
    //! as for a weir; the line holds a face, shares none with another bridge
    //! or a weir, has no building cell beside it and its low chord above the
    //! bed on both sides (checked when the bridges are placed, FLUME_Bridges.H).
    std::vector<BridgeSpec> bridges;

    //! Sub-grid channels (flume.channels.names, each with
    //! flume.channels.<name>.*; default none), in the order listed. Each has
    //! a file of rows (.file: x y width bed_elevation, m, one row per cell,
    //! upstream first, each row in the cell beside the one before), a
    //! Manning coefficient (.manning, above 0, at most 1), at most one of a
    //! constant discharge entering at the upstream end (.inflow, m3/s, from
    //! 0 to 1e6) and a hydrograph (.inflow_file, with .interpolation = step
    //! or linear, default linear), an optional depth of the water entering
    //! (.inflow_depth, m, above 0, at most 1e3, read only with an inflow) and
    //! the downstream end (.outlet = free, level or wall, required; with
    //! level .outlet_level, m, from -1e5 to 1e5). The rows are checked when the channels are
    //! placed (FLUME_Channels.H).
    std::vector<ChannelSpec> channels;

    //! Time at which the run stops, s (flume.stop_time; no default; finite, >= 0).
    //! In double precision in every build, as the time is.
    std::optional<double> stop_time;

    //! Largest number of steps (flume.max_step; no default; >= 0). With neither
    //! stop_time nor max_step the run takes no step.
    std::optional<int> max_step;

    //! Largest time step, s (flume.max_dt; no default: the step is set by the
    //! CFL number, the rain and the depth rates of the sources alone; finite,
    //! > 0). In double precision in
    //! every build, as the time is. A step of max_dt ends at the time plus
    //! max_dt, as a step of a host model that uses the same fixed step does.
    std::optional<double> max_dt;

    //! CFL number of the time step, with the rates of the two directions
    //! added (flume.cfl; default 0.5; > 0 and <= 1; <= 0.5 with
    //! flume.order = 2)
    amrex::Real cfl = amrex::Real(0.5);

    //! Order of the scheme in space and time (flume.order; default 1; 1 or 2).
    //! 1: cell values at the faces, forward Euler. 2: piecewise-linear
    //! reconstruction with the minmod limiter, two-stage step.
    int order = 1;

    //! Whether, at second order, the bed of a cell whose two neighbours along
    //! a direction hold water takes the minmod difference of the bed alone,
    //! the depth then following from the surface (flume.wet_bed_slope;
    //! default 1; 0 or 1; given only with flume.order = 2). 0: the depth and
    //! the surface each take a minmod difference and the bed follows from
    //! them.
    //! Docs/sphinx_doc/theory/Discretization.rst.
    int wet_bed_slope = 1;

    //! Whether, at second order, the Manning friction acts in each of the two
    //! stages and the rain in the first (flume.sources_in_stages; default 1;
    //! 0 or 1; given only with flume.order = 2). 0: both act once, after the
    //! two stages.
    //! Docs/sphinx_doc/theory/SourceTerms.rst.
    int sources_in_stages = 1;

    //! Whether, at first order, a cell whose bed is above the surface of a
    //! neighbour takes the bed-slope term of the subcell reconstruction of
    //! Chen and Noelle over that face (flume.subcell_reconstruction;
    //! default 0; 0 or 1; given only with flume.order = 1, not with weirs,
    //! bridges or discharge segments). 0: the hydrostatic reconstruction of Audusse et al. alone,
    //! which drives thin flow down a bed that drops more than its depth
    //! across a cell too weakly. The fluxes are the same either way.
    //! Docs/sphinx_doc/theory/Discretization.rst.
    int subcell_reconstruction = 0;

    //! Acceleration of gravity, m/s2 (flume.gravity; default 9.81; finite, > 0)
    amrex::Real gravity = amrex::Real(9.81);

    //! Depth at or below which a cell, or the depth a cell presents to a
    //! face, counts as dry, m (flume.dry_depth; default 1e-6; finite, >= 0)
    amrex::Real dry_depth = amrex::Real(1.0e-6);
    //! Whether the step leaves out the arithmetic of faces and cells that
    //! hold no water, with the same results
    //! (flume.skip_dry_cells; default 1; 0 or 1)
    int skip_dry_cells = 1;

    //! Manning coefficient of the bed, s/m^(1/3) (flume.friction.manning;
    //! default 0: no friction; finite, >= 0). The same in every cell.
    amrex::Real friction_manning = amrex::Real(0.0);

    //! ESRI ASCII grid of the Manning coefficient, s/m^(1/3)
    //! (flume.friction.manning_file; default none; not empty; not with
    //! flume.friction.manning). Each cell takes the raster cell that holds
    //! its centre; every value a cell takes must be >= 0.
    std::string friction_manning_file;

    //! The friction law (flume.friction.model; default manning; manning,
    //! quadratic or voellmy; FLUME_Friction.H).
    FrictionModel friction_model = FrictionModel::manning;
    //! With quadratic: the yield stress tau_y = alpha exp(beta C) of the
    //! mixture at volumetric concentration C (flume.friction.yield_stress =
    //! alpha beta; alpha in Pa, >= 0 and <= 1e5; beta no unit, >= 0 and
    //! <= 60; O'Brien and Julien 1988, Eq. 4; required).
    amrex::Array<double, 2> friction_yield_stress{{0.0, 0.0}};
    //! With quadratic: the viscosity eta = alpha exp(beta C) (flume.friction.
    //! viscosity = alpha beta; alpha in Pa s, >= 0 and <= 1e4; beta no unit,
    //! >= 0 and <= 60; O'Brien and Julien 1988, Eq. 3; required).
    amrex::Array<double, 2> friction_viscosity{{0.0, 0.0}};
    //! With quadratic: the laminar resistance parameter K of the viscous
    //! slope K eta V / (8 gamma_m h^2) (flume.friction.laminar_resistance;
    //! default 24; >= 24 and <= 1e5; O'Brien, Julien and Fullerton 1993,
    //! Eq. 7).
    double friction_laminar_resistance = 24.0;
    //! With voellmy: the dry-Coulomb coefficient mu (flume.friction.
    //! voellmy_mu; >= 0 and <= 1; required).
    double friction_voellmy_mu = 0.0;
    //! With voellmy: the turbulence coefficient xi, m/s2 (flume.friction.
    //! voellmy_xi; > 0 and <= 1e5; required).
    double friction_voellmy_xi = 0.0;

    //! The volumetric concentration of solids of a debris flow whose
    //! concentration is not transported (flume.debris.concentration; > 0 and
    //! <= 0.7; not with the flume.sediment.* keys). It sets the yield stress,
    //! viscosity and density of the quadratic law, and every discharge that
    //! enters (flume.bc.<name>.type = discharge and flume.inflows.*) is
    //! bulked by 1 / (1 - C).
    std::optional<double> debris_concentration;
    //! s = rho_s / rho_w - 1 of the solids of flume.debris.concentration, for
    //! the mixture density rho_w (1 + s C) of the quadratic law
    //! (flume.debris.relative_density; default 1.65; > 0 and <= 20; only
    //! with flume.friction.model = quadratic and flume.debris.concentration).
    double debris_relative_density = 1.65;

    //! The factor by which every discharge that enters is multiplied:
    //! 1 / (1 - flume.debris.concentration), 1 without it.
    [[nodiscard]] double bulking_factor () const
    {
        return debris_concentration ? 1.0 / (1.0 - *debris_concentration) : 1.0;
    }

    //! Where the rain comes from (flume.rain.type; default none; none,
    //! constant, hyetograph, gridded or moving_cell; microphysics, the surface
    //! precipitation of ERF's microphysics, only inside ERF)
    RainType rain_type = RainType::none;

    //! Rain rate, mm/h (flume.rain.rate; finite, >= 0; required with
    //! flume.rain.type = constant and read only with it)
    double rain_rate = 0.0;

    //! With flume.rain.type = hyetograph, a hyetograph file: lines of a time
    //! in s and a rate in mm/h. With flume.rain.type = gridded, an index
    //! file: lines of a time in s and an ESRI ASCII grid of the rate in mm/h
    //! (flume.rain.file; not empty; required with these two types and read
    //! only with them)
    std::string rain_file;

    //! With flume.rain.type = microphysics, the index file to write the
    //! host's rain to, as gridded rain that a stand-alone run reads back
    //! (FLUME_RainReplay.H); empty: none (flume.rain.replay_file; default
    //! none; not empty; read only with flume.rain.type = microphysics)
    std::string rain_replay_file;

    //! How the rate runs between the entries of the hyetograph or the index
    //! (flume.rain.interpolation; default step; step or linear; read only
    //! with flume.rain.type = hyetograph or gridded)
    RainInterpolation rain_interpolation = RainInterpolation::step;

    //! Peak rain rate of the moving cell, mm/h, at its centre
    //! (flume.rain.cell.peak_rate; finite, >= 0; required with
    //! flume.rain.type = moving_cell and read only with it)
    double rain_cell_peak_rate = 0.0;

    //! Standard deviation of the moving cell's Gaussian rate, m
    //! (flume.rain.cell.sigma; finite, > 0, with 1 / (sqrt(2) sigma) and
    //! sigma sqrt(pi / 2) / (cell size) finite in amrex::Real; required with
    //! flume.rain.type = moving_cell and read only with it)
    double rain_cell_sigma = 0.0;

    //! Centre of the moving cell at t = 0, m (flume.rain.cell.center; x y;
    //! finite; required with flume.rain.type = moving_cell and read only
    //! with it)
    amrex::Array<double, 2> rain_cell_center{{0.0, 0.0}};

    //! Velocity of the moving cell, m/s (flume.rain.cell.velocity; x y;
    //! default 0 0; finite; read only with flume.rain.type = moving_cell)
    amrex::Array<double, 2> rain_cell_velocity{{0.0, 0.0}};

    //! Bed elevation at the lower corner of the domain, m, on the absolute
    //! vertical datum (flume.bed.elevation; default 0; finite)
    amrex::Real bed_elevation = amrex::Real(0.0);

    //! Bed slope dz_b/dx and dz_b/dy (flume.bed.slope; default 0 0; finite)
    amrex::Array<amrex::Real, 2> bed_slope{{amrex::Real(0.0), amrex::Real(0.0)}};

    //! Whether the plane of the bed continues across a periodic side
    //! (flume.bed.continue_slope; default 0; 0 or 1; 1 needs flume.periodic = 1
    //! in a direction where flume.bed.slope is not 0). 0: the bed repeats, so
    //! a sloping bed has a step of slope x domain length at the side. 1: the
    //! ghost cells beyond the side take the bed of the cell they cover plus
    //! slope x the distance between the two, an endless inclined channel.
    int bed_continue_slope = 0;

    //! Whether the ghost cells outside a boundary piece other than a wall or
    //! a zero_gradient piece continue the slope of the bed
    //! (flume.bc.extrapolate_bed; default 1; 0 or 1). 1: layer m takes the
    //! bed of the boundary cell plus m times the minmod of the two
    //! differences of the bed next to the side; outside an outflow, stage,
    //! normal_depth or rating_curve piece the depth then keeps the surface of
    //! the state the side gives, where the ghost and boundary cells hold
    //! water and as FLUME_Boundary.H details (FLUME_Boundary.H,
    //! Docs/sphinx_doc/theory/Boundaries.rst). 0: the ghost cells take the
    //! bed of the boundary cell.
    int bc_extrapolate_bed = 1;

    //! Depth of a paraboloid bowl added to the bed, m (flume.bed.bowl_depth;
    //! default 0: no bowl; finite; needs flume.bed.bowl_radius): the bed moves
    //! by -bowl_depth (1 - r^2 / bowl_radius^2), r the distance from the centre
    //! of the domain. A negative value makes a mound.
    amrex::Real bed_bowl_depth = amrex::Real(0.0);

    //! Radius at which the bowl crosses the plane bed, m (flume.bed.bowl_radius;
    //! finite, > 0, with a square no smaller than the smallest normal number; required with
    //! flume.bed.bowl_depth and only read with it)
    amrex::Real bed_bowl_radius = amrex::Real(0.0);

    //! Amplitude of a rough bed, m (flume.bed.noise; default 0; finite, >= 0):
    //! each cell's bed is moved by a fixed pseudo-random amount in
    //! [-noise, noise), the same on any number of ranks.
    amrex::Real bed_noise = amrex::Real(0.0);

    //! ESRI ASCII grid of the bed elevation, m, on the run's vertical datum
    //! (flume.bed.file; default none: the plane bed above; not empty; not
    //! with flume.bed.elevation, .slope, .continue_slope, .bowl_depth,
    //! .bowl_radius or .noise). Bilinear between the raster's cell centres at
    //! each cell centre; the raster must hold the domain.
    std::string bed_file;

    //! Whether the bed is ERF's terrain (flume.bed.erf_terrain; default 0;
    //! 0 or 1; 1 only inside ERF, with erf.terrain_type = None or
    //! StaticFittedMesh; not with flume.bed.file, .elevation, .slope,
    //! .continue_slope, .bowl_depth, .bowl_radius or .noise). Each cell takes
    //! the bilinear surface through the four ground nodes of the ERF column
    //! it lies under, at its centre (FLUME_ERFFloodEngine.cpp).
    bool bed_erf_terrain = false;

    //! ESRI ASCII grid of building heights above the bed, m
    //! (flume.buildings.file; default none: no buildings; not empty). Each
    //! cell takes the raster cell that holds its centre; a value > 0 raises
    //! the bed of the cell by that height (or by flume.buildings.height), 0
    //! leaves it; a value below 0 aborts.
    std::string buildings_file;

    //! Height given to every building cell, m (flume.buildings.height;
    //! default none: the heights of the file; finite, > 0; needs
    //! flume.buildings.file). With it, the file is a footprint mask: any
    //! value > 0 is a building.
    std::optional<amrex::Real> buildings_height;

    //! The infiltration loss model (flume.infiltration.type; default none;
    //! none, green_ampt, curve_number or sma). Building cells
    //! (flume.buildings.file) infiltrate nothing with any model. sma needs
    //! flume.soil_water.type = column or lateral.
    InfiltrationType infiltration_type = InfiltrationType::none;

    //! Green-Ampt saturated hydraulic conductivity, mm/h
    //! (flume.infiltration.green_ampt.conductivity or .conductivity_file;
    //! finite, >= 0; one of the two required with
    //! flume.infiltration.type = green_ampt and read only with it). 0 is an
    //! impervious cell.
    SoilParameter ga_conductivity;

    //! Green-Ampt suction head at the wetting front, mm
    //! (flume.infiltration.green_ampt.suction or .suction_file; finite,
    //! >= 0; one of the two required with green_ampt and read only with it)
    SoilParameter ga_suction;

    //! Green-Ampt initial moisture deficit, saturated minus initial moisture
    //! content (flume.infiltration.green_ampt.deficit or .deficit_file;
    //! finite, >= 0 and <= 1; one of the two required with green_ampt and
    //! read only with it)
    SoilParameter ga_deficit;

    //! Recovery of the Green-Ampt infiltration capacity in dry cells
    //! (flume.infiltration.green_ampt.recovery: none or swmm; read only with
    //! flume.infiltration.type = green_ampt). none: a run is one storm.
    GreenAmptRecoveryType ga_recovery = GreenAmptRecoveryType::none;

    //! Runoff curve number (flume.infiltration.cn.number or .number_file;
    //! finite, > 0 and <= 100; one of the two required with
    //! flume.infiltration.type = curve_number and read only with it). 100 is
    //! an impervious cell. The number must match flume.infiltration.cn.ia_ratio:
    //! handbook tables are for 0.2.
    SoilParameter cn_number;

    //! Initial abstraction over potential retention, Ia / S
    //! (flume.infiltration.cn.ia_ratio; default 0.2; finite, >= 0 and < 1;
    //! read only with flume.infiltration.type = curve_number)
    amrex::Real cn_ia_ratio = amrex::Real(0.2);

    //! Infiltration capacity of an empty soil layer, mm/h
    //! (flume.infiltration.sma.max_rate or .max_rate_file; finite, >= 0;
    //! one of the two required with flume.infiltration.type = sma and read
    //! only with it): the capacity is this times the fraction of the soil
    //! layer that is empty (FLUME_SmaInfiltration.H). 0 is an impervious cell.
    SoilParameter sma_max_rate;

    //! The water of the soil below each cell (flume.soil_water.type;
    //! default none; none, column or lateral; column and lateral need
    //! flume.infiltration.type = green_ampt or sma). The parameters below are
    //! each one value or one file (_file), read only with column and with
    //! lateral; all but lower_initial are required with them. lateral is column with flow of the
    //! soil layer between cells (FLUME_SoilLateral.H).
    SoilWaterType soil_water_type = SoilWaterType::none;

    //! Water the soil layer holds when full, mm (flume.soil_water.capacity;
    //! finite, >= 0): its porosity times its depth. 0 is a cell with no soil
    //! layer (rock), which takes no water.
    SoilParameter sw_capacity;

    //! Water in the soil layer at the start, mm (flume.soil_water.initial;
    //! finite, >= 0; at most the capacity of each cell).
    SoilParameter sw_initial;

    //! Water in the lower store at the start, mm
    //! (flume.soil_water.lower_initial; default 0: empty; finite, >= 0; the
    //! store has no capacity).
    SoilParameter sw_lower_initial;

    //! Percolation rate of the full soil layer to the lower store, mm/h
    //! (flume.soil_water.percolation; finite, >= 0); the rate is this times
    //! the fraction of the capacity the layer holds.
    SoilParameter sw_percolation;

    //! Time constant of the lower store, h (flume.soil_water.return_time;
    //! finite, > 0): it drains at its storage over this time.
    SoilParameter sw_return_time;

    //! Fraction of the outflow of the lower store lost to deep groundwater
    //! (flume.soil_water.deep_fraction; finite, >= 0 and <= 1); the rest
    //! returns to the surface water of the cell.
    SoilParameter sw_deep_fraction;

    //! Lateral transmissivity of the full soil layer, m2/h
    //! (flume.soil_water.transmissivity or .transmissivity_file; finite,
    //! >= 0; one of the two required with flume.soil_water.type = lateral
    //! and read only with it): its lateral conductivity times its depth.
    SoilParameter sw_transmissivity;

    //! Width of the soil layer in the valley cells, m
    //! (flume.soil_water.valley_width; default none: the layer covers the
    //! whole cell; finite, > 0; read only with flume.soil_water.type =
    //! lateral). A valley cell is lower than both its x or both its y
    //! neighbours; a width of the cell size or more changes nothing.
    std::optional<amrex::Real> sw_valley_width;

    //! ESRI ASCII grid of the slopes whose lower stores drain to a stream
    //! cell (flume.soil_water.stream_file; default none: the lower store
    //! returns its water to its own cell; read only with
    //! flume.soil_water.type = column or lateral). Whole numbers: L in the
    //! cells of a slope, -L in its stream cells, 0 for no slope
    //! (FLUME_SoilStream.H).
    std::string sw_stream_file;

    //! Depletion fraction p of the soil layer
    //! (flume.soil_water.depletion_fraction; default none: the soil layer
    //! does not evaporate; finite, >= 0 and <= 1; read only with
    //! flume.soil_water.type = column or lateral, and needs
    //! flume.evaporation.rate or .file): the layer meets the evaporation the
    //! surface water leaves, in full while it holds more than 1 - p of its
    //! capacity (FLUME_SoilEvaporation.H).
    std::optional<amrex::Real> sw_depletion_fraction;

    //! Whether a canopy intercepts rain: set when either key below is given.
    bool interception = false;

    //! Storage capacity of the canopy, mm of rain
    //! (flume.interception.capacity or .capacity_file, an ESRI ASCII grid;
    //! default none: no canopy; finite, >= 0; not both; needs rain,
    //! flume.rain.type). 0 is a cell with no canopy. The rain fills the
    //! store of a cell before any reaches the ground.
    SoilParameter interception_capacity;

    //! Burn severity class of each cell (flume.burn.severity_file, an ESRI
    //! ASCII grid; default none: no burn; not empty; needs
    //! flume.burn.table; not with flume.infiltration.type = curve_number).
    //! Each cell takes the raster cell that holds its centre, a class 0
    //! (unburned), 1 (low), 2 (moderate) or 3 (high), else abort
    //! (FLUME_Burn.H).
    std::string burn_severity_file;

    //! Factors of the burn severity classes (flume.burn.table; default
    //! none; not empty; needed by flume.burn.severity_file and read only
    //! with it): lines of a class 1 to 3, each once, and factors on the
    //! Green-Ampt conductivity, the Manning coefficient and the canopy
    //! storage, each above 0 and at most 1 (FLUME_Burn.H).
    std::string burn_table;

    //! Recovery of the burn factors (flume.burn.recovery = exponential or
    //! linear; default: not given, no recovery; read only with
    //! flume.burn.severity_file; needs flume.burn.recovery_table and
    //! flume.burn.time_since_fire, and they need it). FLUME_Burn.H gives
    //! the laws.
    BurnRecovery burn_recovery = BurnRecovery::none;

    //! Recovery times of the burn factors, days (flume.burn.recovery_table;
    //! default none; not empty; needed by flume.burn.recovery and read only
    //! with it): lines of a class 1 to 3, each once, and a time for each of
    //! the conductivity, Manning and canopy factors, each finite and above
    //! 0 (FLUME_Burn.H).
    std::string burn_recovery_table;

    //! Time since the fire, days (flume.burn.time_since_fire; finite,
    //! >= 0; needed by flume.burn.recovery and read only with it). It is
    //! held for the whole run: a storm of hours does not move it.
    double burn_time_since_fire = 0.0;

    //! Whether the water carries a suspended sediment concentration
    //! (FLUME_Sediment.H): set when the flume.sediment.* keys are given (all
    //! seven of erosion_coefficient, critical_shields, grain_diameter,
    //! relative_density, settling_velocity, hindered_exponent and porosity,
    //! or none).
    bool sediment = false;

    //! Erosion coefficient phi_E of E = phi_E (theta - theta_c) |u| d^-0.2
    //! / h, m^1.2 (flume.sediment.erosion_coefficient; finite, >= 0).
    double sediment_erosion_coefficient = 0.0;

    //! Critical Shields parameter theta_c (flume.sediment.critical_shields;
    //! finite, > 0).
    double sediment_critical_shields = 0.0;

    //! Grain diameter d, m (flume.sediment.grain_diameter; finite, > 0 and
    //! <= 1).
    double sediment_grain_diameter = 0.0;

    //! Submerged specific gravity s = rho_s / rho_w - 1
    //! (flume.sediment.relative_density; finite, > 0 and <= 20).
    double sediment_relative_density = 0.0;

    //! Settling velocity omega, m/s (flume.sediment.settling_velocity;
    //! finite, >= 0 and <= 10).
    double sediment_settling_velocity = 0.0;

    //! Exponent m of the hindered settling (1 - C_a)^m
    //! (flume.sediment.hindered_exponent; finite, >= 0 and <= 10).
    double sediment_hindered_exponent = 0.0;

    //! Porosity p of the bed (flume.sediment.porosity; finite, >= 0 and
    //! < 1).
    double sediment_porosity = 0.0;

    //! Volumetric concentration at the start in every cell
    //! (flume.sediment.initial_concentration; default 0; finite, >= 0 and
    //! <= 1 - porosity; read only with the sediment keys).
    double sediment_initial_concentration = 0.0;

    //! Whether erosion and deposition change the bed elevation
    //! (flume.sediment.bed_change = 0 default, or 1; read only with the
    //! sediment keys).
    int sediment_bed_change = 0;

    //! Factors on phi_E for burn severity classes 1, 2 and 3
    //! (flume.sediment.burn_erosion_factors; default none: each class 1;
    //! three values, each finite and > 0; read only with the sediment keys
    //! and flume.burn.severity_file). Class 0 keeps phi_E.
    std::optional<amrex::Array<double, 3>> sediment_burn_erosion_factors;

    //! Whether the water on the surface evaporates (and, with
    //! sw_depletion_fraction, that of the soil layer): set when
    //! flume.evaporation.rate or .file is given.
    bool evaporation = false;

    //! Evaporation rate of the water on the surface, mm/h
    //! (flume.evaporation.rate; default none: no evaporation; finite, >= 0;
    //! not with flume.evaporation.file)
    double evaporation_rate = 0.0;

    //! A table of the evaporation rate: lines of a time in s and a rate in
    //! mm/h (flume.evaporation.file; default none; not empty; not with
    //! flume.evaporation.rate)
    std::string evaporation_file;

    //! How the rate runs between the entries of the table
    //! (flume.evaporation.interpolation; default step; step or linear; read
    //! only with flume.evaporation.file)
    RainInterpolation evaporation_interpolation = RainInterpolation::step;

    //! Whether wind or air pressure acts on the water (FLUME_Surge.H): set
    //! when flume.surge.wind, .pressure_gradient, .file, .wind_grids or
    //! .pressure_grids is given, or flume.surge.erf_wind = 1 or
    //! flume.surge.erf_pressure = 1.
    bool surge = false;

    //! Whether the inputs give a wind: flume.surge.wind, flume.surge.file,
    //! flume.surge.wind_grids or flume.surge.erf_wind = 1.
    bool surge_has_wind = false;

    //! Whether the wind is ERF's, inside ERF (FLUME_HostWind.H): the wind of
    //! the centre of ERF's lowest cell, brought to 10 m by a neutral log law
    //! (flume.surge.erf_wind; default 0; 0 or 1; 1 only inside ERF; not with
    //! flume.surge.wind, flume.surge.file or flume.surge.wind_grids)
    bool surge_erf_wind = false;

    //! Roughness length of the log law that brings ERF's wind to 10 m, m
    //! (flume.surge.roughness_length; no default: required with
    //! flume.surge.erf_wind = 1; finite, > 0 and < 10; read only with it;
    //! at most a tenth of the height of the centre of ERF's lowest cell above
    //! the ground, checked at the first step)
    double surge_roughness_length = 0.0;

    //! With flume.surge.erf_wind = 1, the index file to write ERF's wind at
    //! 10 m to, for a replay with flume.surge.wind_grids
    //! (FLUME_WindReplay.H); empty: none (flume.surge.wind_replay_file;
    //! default none; not empty; read only with flume.surge.erf_wind = 1)
    std::string surge_wind_replay_file;

    //! Whether the air pressure is ERF's, inside ERF (FLUME_HostPressure.H):
    //! the pressure at the ground of each column, brought to FLUME's datum
    //! with flume.surge.air_density and interpolated to the flood cells
    //! (flume.surge.erf_pressure; default 0; 0 or 1; 1 only inside ERF; not
    //! with flume.surge.pressure_gradient, flume.surge.file or
    //! flume.surge.pressure_grids)
    bool surge_erf_pressure = false;

    //! With flume.surge.erf_pressure = 1, the index file to write ERF's air
    //! pressure at the datum to, for a replay with flume.surge.pressure_grids
    //! (FLUME_PressureReplay.H); empty: none
    //! (flume.surge.pressure_replay_file; default none; not empty; read only
    //! with flume.surge.erf_pressure = 1; not the same file as
    //! flume.rain.replay_file or flume.surge.wind_replay_file)
    std::string surge_pressure_replay_file;

    //! Wind at 10 m above the water, m/s, in x and in y, the same in every
    //! cell (flume.surge.wind; default none; two values, each finite and
    //! from -200 to 200; not with flume.surge.file, .wind_grids or
    //! .erf_wind = 1)
    amrex::Array<double, 2> surge_wind{{0.0, 0.0}};

    //! Gradient of the air pressure at the surface, Pa/m, in x and in y, the
    //! same in every cell (flume.surge.pressure_gradient; default none; two
    //! values, each finite and from -100 to 100; not with flume.surge.file,
    //! .pressure_grids or .erf_pressure = 1)
    amrex::Array<double, 2> surge_pressure_gradient{{0.0, 0.0}};

    //! A table of the wind and of the pressure gradient: lines of a time in
    //! s, the wind in x and in y in m/s, and the pressure gradient in x and
    //! in y in Pa/m (flume.surge.file; default none; not empty; not with
    //! flume.surge.wind, .pressure_gradient, .wind_grids, .pressure_grids,
    //! .erf_wind = 1 or .erf_pressure = 1)
    std::string surge_file;

    //! An index of grids of the wind that vary in space (FLUME_SurgeField.H):
    //! lines of a time in s and the paths of two ESRI ASCII grids, of the
    //! wind in x and of the wind in y in m/s (flume.surge.wind_grids;
    //! default none; not empty; not with flume.surge.wind,
    //! flume.surge.file or flume.surge.erf_wind = 1)
    std::string surge_wind_grids;

    //! An index of grids of the air pressure that vary in space: lines of a
    //! time in s and the path of an ESRI ASCII grid of the air pressure at
    //! the surface in Pa (flume.surge.pressure_grids; default none; not
    //! empty; not with flume.surge.pressure_gradient, flume.surge.file or
    //! flume.surge.erf_pressure = 1)
    std::string surge_pressure_grids;

    //! How the wind stress and the pressure run between the entries of the
    //! table and of the indexes of grids (flume.surge.interpolation; default
    //! linear; step or linear; read only with flume.surge.file,
    //! flume.surge.wind_grids or flume.surge.pressure_grids)
    RainInterpolation surge_interpolation = RainInterpolation::linear;

    //! Drag coefficient of the wind on the water, no unit
    //! (flume.surge.drag_coefficient; no default: required with
    //! flume.surge.wind, flume.surge.file, flume.surge.wind_grids or
    //! flume.surge.erf_wind = 1; finite, > 0 and <= 0.1; read only with one
    //! of them)
    double surge_drag_coefficient = 0.0;

    //! Density of the air, kg/m3: in the wind stress, and with
    //! flume.surge.erf_pressure = 1 in the reduction of ERF's pressure to
    //! the datum (flume.surge.air_density; default 1.225; finite, > 0 and
    //! <= 10; read only with flume.surge.wind, flume.surge.file,
    //! flume.surge.wind_grids, flume.surge.erf_wind = 1 or
    //! flume.surge.erf_pressure = 1)
    double surge_air_density = 1.225;

    //! Density of the water, kg/m3 (flume.surge.water_density; default
    //! 1000; finite, >= 500 and <= 2000; read only with flume.surge.wind,
    //! .pressure_gradient, .file, .wind_grids, .pressure_grids, .erf_wind
    //! = 1 or .erf_pressure = 1)
    double surge_water_density = 1000.0;

    //! Elevation of the initial, level water surface, m, on the same datum
    //! (flume.init.surface_elevation; no default: the domain starts dry; finite)
    std::optional<amrex::Real> init_surface_elevation;

    //! Slope of the initial water surface in x and y (flume.init.surface_slope;
    //! default 0 0; finite; needs flume.init.surface_elevation; not with a
    //! dam). The surface is surface_elevation + slope . (x - centre)
    //! + surface_curvature r^2, measured from the centre of the domain.
    amrex::Array<amrex::Real, 2> init_surface_slope{{amrex::Real(0.0), amrex::Real(0.0)}};

    //! Curvature of the initial water surface, 1/m (flume.init.surface_curvature;
    //! default 0; finite; needs flume.init.surface_elevation; not with a dam)
    amrex::Real init_surface_curvature = amrex::Real(0.0);

    //! Amplitude of a sine wave on the initial water surface, m
    //! (flume.init.wave_amplitude; default 0: no wave; finite; needs
    //! flume.init.surface_elevation and a periodic domain along the wave; not
    //! with a dam, a slope or a curvature). One wavelength spans the domain
    //! along flume.init.wave_direction, and the velocity along it is that of
    //! a simple wave: flume.init.velocity + 2 (sqrt(g h) - sqrt(g h_level)),
    //! with h_level the depth under the level surface.
    amrex::Real init_wave_amplitude = amrex::Real(0.0);

    //! Direction the wave runs along: 0 for x, 1 for y (flume.init.wave_direction;
    //! "x" or "y"; default x; needs flume.init.wave_amplitude)
    int init_wave_direction = 0;

    //! Initial velocity in x and y where there is water, m/s (flume.init.velocity;
    //! default 0 0; finite; needs flume.init.surface_elevation)
    amrex::Array<amrex::Real, 2> init_velocity{{amrex::Real(0.0), amrex::Real(0.0)}};

    //! Coordinate of a dam across the domain, m (flume.init.dam_position; no
    //! default: no dam; finite; inside the domain in the dam direction; needs
    //! flume.init.surface_elevation and flume.init.dam_surface_elevation).
    //! Cells whose centre is below it start under flume.init.surface_elevation,
    //! the others under flume.init.dam_surface_elevation.
    std::optional<amrex::Real> init_dam_position;

    //! Elevation of the initial water surface on the high-coordinate side of
    //! the dam, m (flume.init.dam_surface_elevation; finite; required with
    //! flume.init.dam_position and only read with it)
    amrex::Real init_dam_surface_elevation = amrex::Real(0.0);

    //! Initial velocity on the high-coordinate side of the dam, m/s
    //! (flume.init.dam_velocity; default: flume.init.velocity; finite; needs
    //! flume.init.dam_position)
    amrex::Array<amrex::Real, 2> init_dam_velocity{{amrex::Real(0.0), amrex::Real(0.0)}};

    //! Direction the dam position is measured along: 0 for x, 1 for y
    //! (flume.init.dam_direction; "x" or "y"; default x; needs
    //! flume.init.dam_position)
    int init_dam_direction = 0;
};

/**
 * Read and check the "flume" namespace. Aborts on a bad value or an unknown key.
 *
 * With `host_grid`, FLUME runs inside a host model that owns the grid, the
 * output files and the end of the run (ERF, FLUME_ERFFloodEngine.cpp): n_cell,
 * prob_lo, prob_hi and periodic are taken from `host_grid`, and the keys the
 * host sets (n_cell, prob_lo, prob_hi, periodic, max_grid_size, plot_file,
 * plot_int, check_file, check_int, restart, stop_time, max_step) abort when
 * given.
 */
Inputs read_inputs (const amrex::Geometry* host_grid = nullptr);

} // namespace flume

#endif
