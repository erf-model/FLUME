#ifndef FLUME_TIMETABLE_H_
#define FLUME_TIMETABLE_H_

#include "FLUME_Inputs.H"

#include <string>
#include <vector>

namespace flume {

/**
 * A value that is a function of time, given by a table: times
 * t_0 < t_1 < ... < t_N (s) and values v_0 ... v_N (>= 0, or of either sign
 * for the level of a stage segment, the crest of a weir and the wind stress
 * and pressure slope of a storm surge). With
 * RainInterpolation::step the value is v_k from t_k to t_{k+1}; with
 * RainInterpolation::linear it is linear in time between the entries. Before
 * t_0 the value is v_0, and from t_N on it is v_N, in both modes.
 *
 * The rate of a hyetograph (FLUME_Forcing.H), the discharge of an inflow
 * hydrograph (FLUME_Inflow.H, FLUME_InflowSource.H, FLUME_Channels.H), the
 * water level of a stage segment (FLUME_Stage.H), the crest of a weir
 * (FLUME_Weirs.H), the evaporation rate
 * (FLUME_Evaporation.H) and the wind and pressure of a storm surge
 * (FLUME_Surge.H) are such tables. The integral over an interval
 * is I(t1) - I(t0), with I the integral of the value from t_0, exact for the
 * piecewise-constant or piecewise-linear value.
 */
class TimeTable
{
public:
    //! `time` strictly increasing, `value` finite, the same size, at least
    //! one entry.
    TimeTable (std::vector<double> time, std::vector<double> value, RainInterpolation mode);

    //! The value at time t.
    [[nodiscard]] double value (double t) const;
    //! The integral of the value from t_0 to t (below 0 before t_0).
    [[nodiscard]] double integral (double t) const;
    //! The largest value at any time from t0 to t1 (t1 >= t0; t1 may be
    //! +infinity).
    [[nodiscard]] double max_value (double t0, double t1) const;
    //! The smallest value at any time from t0 to t1 (as max_value).
    [[nodiscard]] double min_value (double t0, double t1) const;

    [[nodiscard]] const std::vector<double>& times () const { return m_time; }
    [[nodiscard]] const std::vector<double>& values () const { return m_value; }

private:
    std::vector<double> m_time;
    std::vector<double> m_value;
    std::vector<double> m_cumulative;  //!< integral from t_0 to t_k
    RainInterpolation m_mode = RainInterpolation::step;
};

/**
 * Read a table file of the input `key` (for example flume.rain.file): lines
 * of two numbers, a time in s and a `quantity` in `unit` (for example "rain
 * rate" and "mm/h"), with the times strictly increasing; `#` starts a comment
 * that runs to the end of the line, and blank lines are skipped. The I/O
 * rank reads the file and sends the table to every rank. Every rank aborts
 * with the same message, naming the input, the file and the line, when the
 * file cannot be opened or is not a regular file, a line does not hold
 * exactly two finite decimal numbers (a hexadecimal number such as 0x10 is
 * not one; a token that is not a number is shown cut after 40 characters),
 * a value is below 0 (unless `any_sign`), a time is not above the one
 * before, or the file holds no entry. A time may be below 0: an entry before
 * the start of the run enters the value the run starts from (held, or
 * interpolated to the next entry). Returns the
 * times (s) and the values (as written). Collective.
 */
void read_time_table (const std::string& key, const std::string& path, const std::string& quantity,
                      const std::string& unit, std::vector<double>& time,
                      std::vector<double>& value, bool any_sign = false);

/**
 * As read_time_table, for a table whose first column is not a time: lines of
 * a `first` in `first_unit` (for example "surface elevation" and "m"),
 * strictly increasing and of either sign, and a `quantity` in `unit`. The
 * curve of a rating_curve segment (FLUME_RatingCurve.H) is such a table.
 * Collective.
 */
void read_table (const std::string& key, const std::string& path, const std::string& first,
                 const std::string& first_unit, const std::string& quantity,
                 const std::string& unit, std::vector<double>& x, std::vector<double>& y,
                 bool any_sign = false);

//! One value column of read_time_columns: its name, its unit and the
//! largest size allowed, in the unit.
struct TableColumn
{
    std::string quantity;
    std::string unit;
    double limit;
};

/**
 * As read_time_table, for a table of several quantities: lines of a time in
 * s, strictly increasing, and then one value of either sign for each entry
 * of `columns` (for example {"wind in x", "m/s", 200}), in that order. Every
 * rank aborts with the same message, naming the input, the file and the
 * line, as read_time_table does, when a line does not hold exactly
 * 1 + columns.size() finite numbers, or when a value is above the `limit`
 * of its column in size. Returns the times and, in value[q], the values of
 * column q (as written). Collective.
 */
void read_time_columns (const std::string& key, const std::string& path,
                        const std::vector<TableColumn>& columns, std::vector<double>& time,
                        std::vector<std::vector<double>>& value);

/**
 * As read_time_columns, for a table without a time column: lines of one
 * value of either sign for each entry of `columns`, in that order, each no
 * larger in size than the `limit` of its column. The rows of a channel
 * (flume.channels.<name>.file, FLUME_Channels.H) are such a table. Returns,
 * in value[q], the values of column q in the order of the lines. Collective.
 */
void read_columns (const std::string& key, const std::string& path,
                   const std::vector<TableColumn>& columns, std::vector<std::vector<double>>& value);

} // namespace flume

#endif
