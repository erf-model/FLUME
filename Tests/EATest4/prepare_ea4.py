#!/usr/bin/env python3
"""Fetch the LISFLOOD-FP 8.0 files of Environment Agency Test 4 and check the deck.

    prepare_ea4.py OUT [--zip FILE] [--resolution 5m|1m]

Downloads ea4.zip (16.8 MB) from Zenodo, record 10.5281/zenodo.4661888
(Shaw, Kesserwani, Neal, Bates and Sharifian, "LISFLOOD-FP 8.0 results of
Environment Agency and Storm Desmond simulations", CC BY 4.0), unless --zip
names a copy already downloaded, and checks its MD5. Then:

  * reads the LISFLOOD-FP setup of the test (ea4.par, ea4.bci, ea4.bdy,
    ea4.stage) and checks that inputs_ea4 and hydrograph_ea4.txt of this
    directory say the same: the run time, Manning's n, the breach (side,
    range, a discharge segment and the only one on its side, so the rest of
    the side is a wall), the free sides (open along their whole length), the
    inflow (the .bdy file gives m2/s over the breach; the
    hydrograph gives m3/s) and the six points;
  * checks that the 5 m DEM is 200 x 400 cells of 5 m from (0, 0), all 0 m;
  * writes OUT/<solver>/ea4.stage, ea4.velocity and ea4-0001.wd.sampleline
    for the solvers acc, fv1 and dg2 at the resolution asked (5 m, the
    standard grid, as in Tests/EATest4/reference; or 1 m), ready for
    compare_ea4.py --ref OUT.

With --resolution 5m the files written must be those of
Tests/EATest4/reference byte for byte; the script says whether they are.
Needs only Python 3.
"""
import argparse
import gzip
import hashlib
import io
import re
import shutil
import sys
import urllib.request
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
URL = "https://zenodo.org/api/records/4661888/files/ea4.zip/content"
MD5 = "8459ff8b657d9f59cb125b2424bac889"
BREACH_WIDTH = 20.0  # m, 990 to 1010 m on the west side
FILES = ("ea4.stage", "ea4.velocity", "ea4-0001.wd.sampleline")


def fail(msg):
    sys.exit(f"FAIL: {msg}")


def read_deck(path):
    keys = {}
    for line in path.read_text().splitlines():
        line = line.split("#", 1)[0].strip()
        if "=" in line:
            k, v = line.split("=", 1)
            keys[k.strip()] = v.split()
    return keys


def numbers(text):
    rows = []
    for line in text.splitlines():
        line = line.split("#", 1)[0].split()
        if line and all(re.fullmatch(r"[-+0-9.eE]+", w) for w in line):
            rows.append([float(w) for w in line])
    return rows


def check_setup(z):
    deck = read_deck(HERE / "inputs_ea4")
    errors = []

    def want(what, got, expected):
        if got != expected:
            errors.append(f"{what}: inputs_ea4 or hydrograph_ea4.txt has {got}, LISFLOOD-FP has {expected}")

    par = {}
    for line in z.read("ea4/ea4.par").decode().splitlines():
        w = line.split()
        if w:
            par[w[0]] = w[1:]
    want("run time (s)", float(deck["flume.stop_time"][0]), float(par["sim_time"][0]))
    want("Manning n", float(deck["flume.friction.manning"][0]), float(par["fpfric"][0]))

    bci = [line.split() for line in z.read("ea4/ea4.bci").decode().splitlines() if line.strip()]
    sides = {"W": "xlo", "E": "xhi", "S": "ylo", "N": "yhi"}
    lisflood_free = sorted(sides[b[0]] for b in bci if b[3] == "FREE")
    flume_out = sorted(deck[f"flume.bc.{s}.side"][0] for s in deck["flume.bc.segments"]
                       if deck[f"flume.bc.{s}.type"][0] == "outflow")
    want("free sides", flume_out, lisflood_free)
    qvar = [b for b in bci if b[3] == "QVAR"]
    if len(qvar) != 1:
        fail(f"ea4.bci: {len(qvar)} QVAR lines, expected 1")
    want("breach side", deck["flume.bc.breach.side"][0], sides[qvar[0][0]])
    want("breach type", deck["flume.bc.breach.type"][0], "discharge")
    # LISFLOOD-FP closes what the .bci file does not name: the breach must be
    # the only segment on its side, and each free side open along its length.
    on_side = [s for s in deck["flume.bc.segments"]
               if deck[f"flume.bc.{s}.side"][0] == sides[qvar[0][0]]]
    want("segments on the breach side", on_side, ["breach"])
    whole = [s for s in deck["flume.bc.segments"] if s != "breach" and f"flume.bc.{s}.range" not in deck]
    want("free sides open along their length", sorted(deck[f"flume.bc.{s}.side"][0] for s in whole),
         lisflood_free)
    lo, hi = float(qvar[0][1]), float(qvar[0][2])
    want("breach range (m)", [float(v) for v in deck["flume.bc.breach.range"]], [lo, hi])
    if hi - lo != BREACH_WIDTH:
        fail(f"ea4.bci: breach {lo} to {hi} m, expected {BREACH_WIDTH} m wide")

    bdy = z.read("ea4/ea4.bdy").decode().splitlines()
    if bdy[1].strip() != qvar[0][4] or bdy[2].split() != ["5", "seconds"]:
        fail(f"ea4.bdy: unexpected header {bdy[:3]}")
    lis = [(float(w[1]), float(w[0]) * BREACH_WIDTH) for w in (line.split() for line in bdy[3:]) if w]
    ours = [(r[0], r[1]) for r in numbers((HERE / "hydrograph_ea4.txt").read_text())]
    want("inflow (s, m3/s)", ours, lis)
    if deck.get("flume.bc.breach.interpolation", ["linear"])[0] != "linear":
        errors.append("the breach hydrograph must be linear in time, as in LISFLOOD-FP")

    st = numbers(z.read("ea4/ea4.stage").decode())
    if st[0] != [6.0]:
        fail(f"ea4.stage: first line {st[0]}, expected 6")
    names = deck["flume.gauges.names"]
    want("number of points", len(names), 6)
    for k, (name, pt) in enumerate(zip(names, st[1:7])):
        want(f"point {k + 1} (m)", [float(v) for v in deck[f"flume.gauges.{name}.location"]], pt)

    dem = gzip.decompress(z.read("ea4/ea4-5m.dem.gz")).decode().splitlines()
    head = {line.split()[0].lower(): float(line.split()[1]) for line in dem[:6]}
    want("5 m DEM header", (head["ncols"], head["nrows"], head["xllcorner"], head["yllcorner"],
                            head["cellsize"]), (200.0, 400.0, 0.0, 0.0, 5.0))
    values = {float(v) for line in dem[6:] for v in line.split()}
    want("5 m DEM elevations (m)", values, {0.0})
    want("bed elevation (m)", float(deck["flume.bed.elevation"][0]), 0.0)
    want("domain origin (m)", [float(v) for v in deck.get("flume.prob_lo", ["0", "0"])], [0.0, 0.0])
    want("domain (m)", [float(v) for v in deck["flume.prob_hi"]], [1000.0, 2000.0])
    want("cells", [int(v) for v in deck["flume.n_cell"]], [200, 400])

    if errors:
        for e in errors:
            print("FAIL:", e)
        sys.exit(1)
    print("inputs_ea4 and hydrograph_ea4.txt match ea4.par, ea4.bci, ea4.bdy, ea4.stage and the 5 m DEM")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("--zip", type=Path)
    ap.add_argument("--resolution", choices=("5m", "1m"), default="5m")
    a = ap.parse_args()

    if a.zip:
        data = a.zip.read_bytes()
    else:
        print(f"Downloading {URL}")
        req = urllib.request.Request(URL, headers={"User-Agent": "flume-prepare-ea4"})
        with urllib.request.urlopen(req, timeout=300) as r:
            data = r.read()
    md5 = hashlib.md5(data).hexdigest()
    if md5 != MD5:
        fail(f"ea4.zip has MD5 {md5}, expected {MD5}")
    z = zipfile.ZipFile(io.BytesIO(data))
    check_setup(z)

    same = True
    for s in ("acc", "fv1", "dg2"):
        d = a.out / s
        d.mkdir(parents=True, exist_ok=True)
        for f in FILES:
            name = f"ea4/ea4-{a.resolution}/{s}/{f}"
            with z.open(name) as src, open(d / f, "wb") as dst:
                shutil.copyfileobj(src, dst)
            if a.resolution == "5m":
                same &= (d / f).read_bytes() == (HERE / "reference" / s / f).read_bytes()
    print(f"Wrote the {a.resolution} results of acc, fv1 and dg2 to {a.out}")
    if a.resolution == "5m":
        if not same:
            fail("the files differ from Tests/EATest4/reference")
        print("They are those of Tests/EATest4/reference, byte for byte")


if __name__ == "__main__":
    main()
