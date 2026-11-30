// swmm_toolkit_check: runs one SWMM network twice through the SWMM 5.2
// toolkit, step by step, and writes what it saw to results.txt.
//
//   swmm_toolkit_check <api.inp> <inflows.inp> <Q> <node> <link>
//
// Run "api": the inflow Q (m3/s) at <node> is set through the toolkit
// (swmm_setValue(swmm_NODE_LATFLOW)) before every step, as FLUME's drains
// will do. Run "inflows": the same network with Q as a constant baseline in
// its [INFLOWS] section, and no toolkit call. Tests/SWMM/check_toolkit.py
// compares the two runs and checks the full-pipe flow against a closed form.
//
// Each run writes its SWMM report and binary results (<run>.rpt, <run>.out)
// into the current directory. The program stops with a non-zero code when
// SWMM reports an error or when the two runs take different steps.

#include <swmm5.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace {

struct Step
{
    double t;         // time at the end of the step, s (step count x routing step)
    double flow;      // flow in <link>, m3/s
    double overflow;  // overflow of <node>, m3/s
    double inflow;    // total inflow of <node>, m3/s
};

struct Run
{
    int flow_units = -1;
    double route_step = 0.0;
    double full_flow = 0.0;
    double slope = 0.0;
    float runoff_err = 0.0F, flow_err = 0.0F, qual_err = 0.0F;
    std::vector<Step> steps;
};

[[noreturn]] void fail (const std::string& what)
{
    char msg[1024] = {0};
    swmm_getError(msg, static_cast<int>(sizeof(msg)) - 1);
    std::fprintf(stderr, "swmm_toolkit_check: %s\n  SWMM: %s\n", what.c_str(), msg);
    std::exit(1);
}

void check (int code, const std::string& what)
{
    if (code != 0) { fail(what + " returned error " + std::to_string(code)); }
}

// One run of <inp>; with set_inflow, Q goes into <node> through the toolkit.
Run run_network (const std::string& name, const std::string& inp, bool set_inflow,
                 double q, const std::string& node, const std::string& link)
{
    Run r;
    const std::string rpt = name + ".rpt";
    const std::string out = name + ".out";
    check(swmm_open(inp.c_str(), rpt.c_str(), out.c_str()), "swmm_open(" + inp + ")");
    check(swmm_start(1), "swmm_start");

    const int j = swmm_getIndex(swmm_NODE, node.c_str());
    const int k = swmm_getIndex(swmm_LINK, link.c_str());
    if (j < 0) { fail("node " + node + " is not in " + inp); }
    if (k < 0) { fail("link " + link + " is not in " + inp); }

    r.flow_units = static_cast<int>(swmm_getValue(swmm_FLOWUNITS, 0));
    r.route_step = swmm_getValue(swmm_ROUTESTEP, 0);
    r.full_flow = swmm_getValue(swmm_LINK_FULLFLOW, k);
    r.slope = swmm_getValue(swmm_LINK_SLOPE, k);

    // swmm_step returns the elapsed time in days, and 0 after the step that
    // ends the run. That step is routed too, so it is recorded, with the
    // time counted in steps.
    double elapsed = 0.0;
    do {
        // swmm_start sets the toolkit inflow to zero, so it is set after it.
        if (set_inflow) { swmm_setValue(swmm_NODE_LATFLOW, j, q); }
        check(swmm_step(&elapsed), "swmm_step");
        const double t = r.route_step * static_cast<double>(r.steps.size() + 1);
        if (elapsed > 0.0 && std::abs(elapsed * 86400.0 - t) > 1e-6) {
            fail("step " + std::to_string(r.steps.size() + 1) + " ends at "
                 + std::to_string(elapsed * 86400.0) + " s, not " + std::to_string(t) + " s");
        }
        r.steps.push_back({t,
                           swmm_getValue(swmm_LINK_FLOW, k),
                           swmm_getValue(swmm_NODE_OVERFLOW, j),
                           swmm_getValue(swmm_NODE_INFLOW, j)});
    } while (elapsed > 0.0);

    check(swmm_end(), "swmm_end");
    check(swmm_getMassBalErr(&r.runoff_err, &r.flow_err, &r.qual_err), "swmm_getMassBalErr");
    check(swmm_report(), "swmm_report");
    check(swmm_close(), "swmm_close");
    return r;
}

} // namespace

int main (int argc, char* argv[])
{
    if (argc != 6) {
        std::fprintf(stderr, "usage: swmm_toolkit_check <api.inp> <inflows.inp> <Q> <node> <link>\n");
        return 2;
    }
    char* end = nullptr;
    const double q = std::strtod(argv[3], &end);
    if (end == argv[3] || *end != '\0' || !std::isfinite(q) || q <= 0.0) {
        std::fprintf(stderr, "swmm_toolkit_check: Q must be a finite number > 0; it is %s\n", argv[3]);
        return 2;
    }

    const Run a = run_network("api", argv[1], true, q, argv[4], argv[5]);
    const Run b = run_network("inflows", argv[2], false, q, argv[4], argv[5]);
    if (a.steps.size() != b.steps.size()) {
        std::fprintf(stderr, "swmm_toolkit_check: the runs took %zu and %zu steps\n",
                     a.steps.size(), b.steps.size());
        return 1;
    }

    std::FILE* f = std::fopen("results.txt", "w");
    if (f == nullptr) {
        std::fprintf(stderr, "swmm_toolkit_check: cannot write results.txt\n");
        return 1;
    }
    std::fprintf(f, "swmm_version %d\n", swmm_getVersion());
    std::fprintf(f, "q %.17g\n", q);
    for (const auto* p : {&a, &b}) {
        const char* n = (p == &a) ? "api" : "inflows";
        std::fprintf(f, "%s_flow_units %d\n", n, p->flow_units);
        std::fprintf(f, "%s_route_step %.17g\n", n, p->route_step);
        std::fprintf(f, "%s_full_flow %.17g\n", n, p->full_flow);
        std::fprintf(f, "%s_slope %.17g\n", n, p->slope);
        std::fprintf(f, "%s_flow_err %.9g\n", n, static_cast<double>(p->flow_err));
    }
    std::fprintf(f, "# step t_api t_inflows flow_api flow_inflows overflow_api overflow_inflows"
                    " inflow_api inflow_inflows\n");
    for (std::size_t i = 0; i < a.steps.size(); ++i) {
        const Step& sa = a.steps[i];
        const Step& sb = b.steps[i];
        std::fprintf(f, "step %zu %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", i + 1,
                     sa.t, sb.t, sa.flow, sb.flow, sa.overflow, sb.overflow, sa.inflow, sb.inflow);
    }
    std::fclose(f);
    std::printf("swmm_toolkit_check: %zu steps written to results.txt\n", a.steps.size());
    return 0;
}
