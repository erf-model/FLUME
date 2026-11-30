#!/usr/bin/env python3
"""Run the CO-UDlabs manhole tests in FLUME, fit the rig on one series, compare.

usage: run_manhole.py <flume> <manhole_ng.csv> <work directory>
                      [--coefficient C] [--loss K] [--tests NAME ...] [-j N]
       run_manhole.py <flume> <manhole_ng.csv> <work directory> --fit [-j N]

The first form writes the runs with prepare_manhole.py, runs them, N at a
time, and writes <work>/results.csv and a table of the exchange flow:

  Qe measured  Q3 - Q4 of the test (l/s)
  Qe model     net flow out of the manhole orifice onto the floodplain, the
               mean over the last AVERAGE s of the run (l/s)
  p_up         measured pressure head 0.35 m upstream, and the head of the
               junction P1 there (m)
  depth        depth of the floodplain cell over the manhole (mm)

--fit runs the NG_NSF tests (no surface inflow) on a grid of the orifice
coefficient C and the entry loss K of the downstream pipe, keeps the pair of
least root mean square error in Qe, refines it on a grid of a half the step
in C and a quarter the step in K around it, and runs every test with the
pair it ends on. The
NG_SF tests (surface inflow) are not used in the fit: they are predicted.
"""
import argparse
import concurrent.futures as cf
import csv
import math
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import prepare_manhole  # noqa: E402

AVERAGE = 30.0                       # s, the end of the run averaged
COEFFICIENTS = [0.060 + 0.005 * i for i in range(7)]     # 0.060 .. 0.090
LOSSES = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]
# The second pass: steps of a half and a quarter of the first, around its best.
FINE = [-2, -1, 0, 1, 2]


def read_exchange(path):
    """Mean over the last AVERAGE s of the outfall flow of MT, the head of P1
    and of M, and the depth of the manhole cell, from sewer_exchange.txt.

    The columns are found by the names of the second header line (time,
    then head_<node>, level_<node>, bed_<node> and q_<node> per node)."""
    lines = path.read_text().splitlines()
    names = lines[1].lstrip("#").split()
    rows = [list(map(float, ln.split())) for ln in lines if ln and not ln.startswith("#")]
    t_end = rows[-1][0]
    tail = [r for r in rows if r[0] >= t_end - AVERAGE]

    def mean(name):
        if name not in names:
            sys.exit(f"read_exchange: no column {name} in {path}")
        i = names.index(name)
        return sum(r[i] for r in tail) / len(tail)
    return {"qe": mean("q_MT"), "head_p1": mean("head_P1"), "head_m": mean("head_M"),
            "depth_mh": mean("level_MT") - mean("bed_MT")}


def run_one(flume, test_dir):
    out = test_dir / "out.txt"
    with out.open("w") as f:
        rc = subprocess.run([flume, str(HERE / "inputs_manhole"), "FILE=case.inputs",
                             f"flume.sewer.nodes_file={HERE / 'nodes_manhole.txt'}"],
                            cwd=test_dir, stdout=f, stderr=subprocess.STDOUT).returncode
    if rc != 0:
        sys.exit(f"run_manhole.py: the run in {test_dir} failed ({rc}); see {out}")
    return read_exchange(test_dir / "sewer_exchange.txt")


def run_all(flume, tests, work, coef, loss, jobs):
    """Run the tests with (coef, loss); return {test: result}."""
    for t in tests:
        prepare_manhole.write_test(t, work, coef, loss)
    with cf.ThreadPoolExecutor(max_workers=jobs) as ex:
        futs = {t["test"]: ex.submit(run_one, flume, work / t["test"]) for t in tests}
        return {k: f.result() for k, f in futs.items()}


def measured_qe(t):
    return (float(t["q3_lps"]) - float(t["q4_lps"])) / 1000.0


def rms(tests, res):
    return math.sqrt(sum((res[t["test"]]["qe"] - measured_qe(t)) ** 2 for t in tests)
                     / len(tests))


def report(tests, res, work, coef, loss):
    rows = []
    for t in tests:
        r = res[t["test"]]
        rows.append({"series": t["series"], "test": t["test"],
                     "qe_measured_lps": f"{measured_qe(t) * 1000:.3f}",
                     "qe_model_lps": f"{r['qe'] * 1000:.3f}",
                     "p_up_measured_m": f"{float(t['p_up_mm']) / 1000:.4f}",
                     "head_p1_model_m": f"{r['head_p1']:.4f}",
                     "head_m_model_m": f"{r['head_m']:.4f}",
                     "depth_manhole_cell_mm": f"{r['depth_mh'] * 1000:.2f}"})
    with (work / "results.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"coefficient {coef:.4f}, loss {loss:.3f}")
    print(f"{'test':<11} {'Qe meas':>8} {'Qe model':>8} {'p_up meas':>9} {'P1 model':>8} {'depth mm':>8}")
    for r in rows:
        print(f"{r['test']:<11} {r['qe_measured_lps']:>8} {r['qe_model_lps']:>8} "
              f"{r['p_up_measured_m']:>9} {r['head_p1_model_m']:>8} {r['depth_manhole_cell_mm']:>8}")
    for s in ("NG_NSF", "NG_SF"):
        sel = [t for t in tests if t["series"] == s]
        if sel:
            e = [res[t["test"]]["qe"] - measured_qe(t) for t in sel]
            print(f"{s}: {len(sel)} tests, Qe error mean {1000 * sum(e) / len(e):+.3f} l/s, "
                  f"rms {1000 * rms(sel, res):.3f} l/s, largest {1000 * max(e, key=abs):+.3f} l/s")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("flume")
    ap.add_argument("csv")
    ap.add_argument("work")
    ap.add_argument("--coefficient", type=float, default=prepare_manhole.COEFFICIENT)
    ap.add_argument("--loss", type=float, default=prepare_manhole.LOSS)
    ap.add_argument("--tests", nargs="*")
    ap.add_argument("--fit", action="store_true")
    ap.add_argument("-j", type=int, default=4)
    a = ap.parse_args()
    flume = str(Path(a.flume).resolve())
    work = Path(a.work).resolve()
    if a.j < 1:
        sys.exit(f"run_manhole.py: -j must be 1 or more, not {a.j}")
    if a.fit and (a.coefficient != prepare_manhole.COEFFICIENT
                  or a.loss != prepare_manhole.LOSS):
        sys.exit("run_manhole.py: --fit chooses the coefficient and the loss;"
                 " leave out --coefficient and --loss")
    prepare_manhole.check_coefficients("run_manhole.py", a.coefficient, a.loss)
    tests = prepare_manhole.select(prepare_manhole.load(a.csv), a.tests, a.csv,
                                   "run_manhole.py")
    coef, loss = a.coefficient, a.loss
    if a.fit:
        fit = [t for t in tests if t["series"] == "NG_NSF"]
        best = None

        def search(cs, ks, best):
            for k in ks:
                for c in cs:
                    e = rms(fit, run_all(flume, fit, work / "fit", c, k, a.j))
                    print(f"fit: coefficient {c:.4f}, loss {k:.3f}: rms {1000 * e:.3f} l/s",
                          flush=True)
                    if best is None or e < best[0]:
                        best = (e, c, k)
            return best
        best = search(COEFFICIENTS, LOSSES, best)
        dc = 0.5 * (COEFFICIENTS[1] - COEFFICIENTS[0])
        dk = 0.25 * (LOSSES[1] - LOSSES[0])
        best = search([round(best[1] + i * dc, 6) for i in FINE if best[1] + i * dc > 0.0],
                      [round(best[2] + i * dk, 6) for i in FINE if best[2] + i * dk >= 0.0],
                      best)
        _, coef, loss = best
    res = run_all(flume, tests, work, coef, loss, a.j)
    report(tests, res, work, coef, loss)


if __name__ == "__main__":
    main()
