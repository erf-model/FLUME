#ifndef FLUME_REPLAYINDEX_H_
#define FLUME_REPLAYINDEX_H_

#include "FLUME_Checkpoint.H"

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace flume {

/**
 * The index file of a replay of what a host model hands over: lines of a
 * time in s and the names of `ngrids` ESRI ASCII grids in the index file's
 * directory (one for the rain of RainReplay and for the air pressure of
 * PressureReplay, two for the wind in x and y of WindReplay). A replay is
 * read back with step interpolation.
 *
 * Each host step from t0 to t1 that the replay writes adds the line of grid
 * n, "t0 <names of n>", n counting from 1 (after a line "0 <closing names>"
 * when the run starts at t > 0), and the index always ends with the closing
 * line "t <closing names>", the grids of zero (of the reference pressure for
 * PressureReplay) at the end of the last step written (or at the start of
 * the run). A step that starts where
 * the last one written ended writes its line over the closing line; a step
 * after a gap leaves the closing line, which then stands for the gap.
 *
 * The index is written in place, so a run that is stopped between two steps
 * leaves an index that ends with its closing line. The checkpoint holds the
 * state of the index (<chk>_index: grids, size, start of the closing line;
 * <chk>_close: time of the closing line, length of the last step written);
 * a restart cuts the index back to that state and stops if the index does
 * not hold it.
 *
 * The caller writes the grids (write_esri_grid at path()): the grids of zero
 * after start() and resume(), and those of next_names() before add().
 */
class ReplayIndex
{
public:
    /**
     * `key` names the input in messages (flume.rain.replay_file), `index`
     * is its path, `what` is what the replay writes ("the rain") and
     * `grids` what its count of grids is ("grids of rain"), `step` what a
     * step it writes is ("step with rain"); `chk` is the stem of the
     * checkpoint entries (rain_replay); `close` names the grids of the
     * closing line, <stem>_<close>.asc ("zero" for the rain and the wind,
     * "reference" for the pressure, whose closing grid holds the reference
     * pressure). Aborts, naming `key`, when the path does not end in a file
     * name, or the name holds a blank or a '#'.
     */
    ReplayIndex (std::string key, std::string index, int ngrids, std::string what,
                 std::string grids, std::string step, std::string chk,
                 std::string close = "zero");

    //! The index file.
    [[nodiscard]] const std::string& index () const { return m_index; }
    //! The path of the grid `name`, in the index file's directory.
    [[nodiscard]] std::string path (const std::string& name) const;
    //! The names of the grids of the closing line: <stem>_<close>.asc
    //! (<stem>_zero.asc for the rain and the wind), once per grid.
    [[nodiscard]] std::vector<std::string> zero_names () const;
    //! The names of the grids of the next line: <stem>_<n>.asc for one grid,
    //! <stem>_<n>_x.asc and <stem>_<n>_y.asc for two, n with six digits.
    [[nodiscard]] std::vector<std::string> next_names () const;

    //! A run that starts at time `t`, s: make the directory, call
    //! `write_zero` (collective) to write the grid of zero, then write an
    //! index of the one closing line at `t` (an existing index is
    //! replaced), so the index never names a grid not yet written. With
    //! t > 0 a line of the grids of zero at 0 s comes first, so that a
    //! replay from 0 s has none of the host's data before t. Collective.
    void start (double t, const std::function<void()>& write_zero);

    //! A run that continues from the checkpoint `chk`: cut the index back to
    //! what the run had written when it wrote the checkpoint, and write the
    //! closing line again. Aborts, naming `key`, when the index does not
    //! exist or does not begin with what the run had written, and naming
    //! flume.restart when the checkpoint was written without `key`.
    //! Collective.
    void resume (const CheckpointReader& chk);

    //! The host step from `t0` to `t1` (s, t1 > t0), whose grids of
    //! next_names() the caller has written: add its line and a new closing
    //! line. Aborts when the step starts before the end of the last step
    //! written. Collective.
    void add (double t0, double t1);

    //! The state of the index (see the class). Collective.
    void write_checkpoint (CheckpointWriter& chk) const;

    //! Abort with `msg`, naming the input and the index file.
    [[noreturn]] void fail (const std::string& msg) const;

private:
    //! The text of a line: `t` and `names`, then a newline.
    [[nodiscard]] std::string line (double t, const std::vector<std::string>& names) const;
    //! The names of the grids of line n.
    [[nodiscard]] std::vector<std::string> names_of (long long n) const;

    std::string m_key;
    std::string m_index;
    std::string m_dir;     //!< its directory ("" for the current one)
    std::string m_stem;    //!< its name without the extension
    int m_ngrids = 1;
    std::string m_what;
    std::string m_grids_word;
    std::string m_step_word;
    std::string m_chk;
    std::string m_close;   //!< the name of the closing grids after the stem
    long long m_grids = 0;            //!< the lines of grids written so far
    // On the I/O rank only:
    std::uintmax_t m_size = 0;        //!< the index file's size, bytes
    std::uintmax_t m_close_at = 0;    //!< where its closing line starts, bytes
    double m_close_time = 0.0;        //!< the time of its closing line, s
    double m_close_step = 0.0;        //!< the length of the last step written, s
};

/**
 * Write component `comp` of the valid cells of `mf` times `scale`, on the
 * cells of `geom` (one box, the union of the boxes of `mf`), as the ESRI
 * ASCII grid `path`, with 17 significant digits, which read back to the
 * same double. Collective; the I/O rank writes. Aborts with `who` and the
 * path when the file cannot be written.
 */
void write_esri_grid (const amrex::MultiFab& mf, int comp, const amrex::Geometry& geom,
                      const std::string& path, double scale, const std::string& who);

//! `x` with 17 significant digits, which read back to the same double.
std::string digits17 (double x);

} // namespace flume

#endif
