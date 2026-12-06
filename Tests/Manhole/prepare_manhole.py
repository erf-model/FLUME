#!/usr/bin/env python3
"""Write the FLUME + SWMM runs of the CO-UDlabs manhole rig, one per test.

usage: prepare_manhole.py <manhole_ng.csv> <case directory>
                          [--coefficient C] [--loss K] [--tests NAME ...]

For each test of manhole_ng.csv (or of --tests), the case directory receives
<test>/rig.inp, the SWMM network, and <test>/case.inputs, the keys of the
test, read after inputs_manhole with FILE=case.inputs. A test with surface
inflow also gets <test>/q1.txt.

The network (README.md, "How the case is built"): the pump inflow Q3 at the
upstream transducer P1, 0.35 m of 75 mm pipe to the manhole junction M,
0.52 m of pipe to the downstream transducer P3, an outfall held at the
measured pressure head p_down. The manhole is a bottom orifice of 0.24 m
from M to the outfall MT at the rim (0.478 m above the invert), in the
floodplain cell over the manhole.

  --coefficient C  discharge coefficient of the manhole orifice (default 0.0725)
  --loss K         entry loss coefficient of the downstream pipe (default 0.25)
"""
import argparse
import csv
import sys
from pathlib import Path

PIPE_D = 0.075               # m, pipe diameter
MANHOLE_D = 0.240            # m, manhole diameter
RIM = 0.478                  # m, pipe invert to the manhole crest (floodplain)
UP_LENGTH = 0.350            # m, upstream transducer to the manhole centre
DOWN_LENGTH = 0.520          # m, manhole centre to the downstream transducer
MANNING_PIPE = 0.009
STOP = 120.0                 # s
COEFFICIENT = 0.0725         # fitted on NG_NSF (README.md)
LOSS = 0.25                  # fitted on NG_NSF (README.md)

INP = """[TITLE]
;;CO-UDlabs manhole rig, test {test}: written by prepare_manhole.py

[OPTIONS]
FLOW_UNITS           CMS
INFILTRATION         HORTON
FLOW_ROUTING         DYNWAVE
LINK_OFFSETS         DEPTH
ALLOW_PONDING        NO
START_DATE           01/01/2000
START_TIME           00:00:00
REPORT_START_DATE    01/01/2000
REPORT_START_TIME    00:00:00
END_DATE             01/01/2000
END_TIME             {end}
DRY_STEP             00:05:00
WET_STEP             00:05:00
ROUTING_STEP         0.01
VARIABLE_STEP        0
LENGTHENING_STEP     0
REPORT_STEP          00:01:00

[JUNCTIONS]
;;Name  Elevation  MaxDepth  InitDepth  SurDepth  Aponded
P1      0.0        {pipe_d}     {init_p1}     10.0      0
M       0.0        {rim}     {init_m}     10.0      0

[OUTFALLS]
;;Name  Elevation  Type   Stage
P3      0.0        FIXED  {p3}  NO
MT      {rim}      FREE   NO

[CONDUITS]
;;Name  From  To   Length  Roughness  InOffset  OutOffset  InitFlow  MaxFlow
C1      P1    M    {up_len}   {n}      0         0          {q3}         0
C2      M     P3   {down_len}   {n}      0         0          {q3}         0

[ORIFICES]
;;Name  From  To  Type    Offset  Qcoeff  Gated
OR1     M     MT  BOTTOM  {rim}   {coef}  NO

[XSECTIONS]
;;Link  Shape     Geom1  Geom2  Geom3  Geom4  Barrels
C1      CIRCULAR  {pipe_d}  0      0      0      1
C2      CIRCULAR  {pipe_d}  0      0      0      1
OR1     CIRCULAR  {manhole_d}   0      0      0

[LOSSES]
;;Link  Kentry  Kexit  Kavg  FlapGate  Seepage
C2      {loss}  0      0     NO        0

[INFLOWS]
;;Node  Constituent  Series  Type  Mfactor  Sfactor  Baseline
P1      FLOW         ""      FLOW  1.0      1.0      {q3}

[REPORT]
NODES ALL
LINKS ALL
"""


def load(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def write_test(t, case, coef, loss):
    d = case / t["test"]
    d.mkdir(parents=True, exist_ok=True)
    q3 = float(t["q3_lps"]) / 1000.0
    p3 = float(t["p_down_mm"]) / 1000.0
    q1 = float(t["q1_lps"]) / 1000.0
    # SWMM truncates its duration to whole seconds (00:02:00 runs 119 s), so
    # its run ends a minute after the stop time.
    end_s = int(STOP) + 60
    end = f"00:{end_s // 60:02d}:{end_s % 60:02d}"
    (d / "rig.inp").write_text(INP.format(
        test=t["test"], end=end, pipe_d=f"{PIPE_D:.3f}", rim=f"{RIM:.3f}",
        init_p1=f"{max(p3, RIM):.5f}", init_m=f"{max(p3, RIM):.5f}", p3=f"{p3:.5f}",
        up_len=f"{UP_LENGTH:.3f}", down_len=f"{DOWN_LENGTH:.3f}", n=f"{MANNING_PIPE}",
        q3=f"{q3:.7f}", coef=f"{coef:.4f}", manhole_d=f"{MANHOLE_D:.3f}",
        loss=f"{loss:.4f}"))
    lines = [f"flume.stop_time = {STOP}",
             f"flume.sewer.inp_file = {(d / 'rig.inp').resolve().as_posix()}"]
    if q1 > 0.0:
        (d / "q1.txt").write_text(f"0 {q1:.7f}\n")
        lines += ["flume.bc.segments = in out", "flume.bc.in.side = xlo",
                  "flume.bc.in.type = discharge",
                  f"flume.bc.in.file = {(d / 'q1.txt').resolve().as_posix()}"]
    (d / "case.inputs").write_text("\n".join(lines) + "\n")


def check_coefficients(prog, coef, loss):
    """Stop on a coefficient or a loss out of range."""
    if not 0.0 < coef <= 1.0:
        sys.exit(f"{prog}: --coefficient must be in (0, 1], not {coef}")
    if not 0.0 <= loss <= 10.0:
        sys.exit(f"{prog}: --loss must be in [0, 10], not {loss}")


def select(tests, names, csv_path, prog):
    """The tests of the list names (all when it is empty); stop on a name not in the CSV."""
    if not names:
        return tests
    known = {t["test"] for t in tests}
    missing = [n for n in names if n not in known]
    if missing:
        sys.exit(f"{prog}: no test {', '.join(missing)} in {csv_path}")
    return [t for t in tests if t["test"] in names]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv")
    ap.add_argument("case")
    ap.add_argument("--coefficient", type=float, default=COEFFICIENT)
    ap.add_argument("--loss", type=float, default=LOSS)
    ap.add_argument("--tests", nargs="*")
    a = ap.parse_args()
    check_coefficients("prepare_manhole.py", a.coefficient, a.loss)
    tests = select(load(a.csv), a.tests, a.csv, "prepare_manhole.py")
    case = Path(a.case)
    for t in tests:
        write_test(t, case, a.coefficient, a.loss)
    print(f"prepare_manhole.py: {len(tests)} test(s) in {case}, "
          f"coefficient {a.coefficient}, loss {a.loss}")


if __name__ == "__main__":
    main()
