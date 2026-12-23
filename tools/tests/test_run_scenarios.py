"""Tests of tools/run_scenarios.py and tools/flume_prep/scenarios.py.

The decks are checked line by line. The result tables are checked against
hand-made asset_levels.txt, water_balance.txt and run.out files in the
layout FLUME writes, with every spread worked out by hand here. FLUME is
not run: `run` is given a stand-in.
Run from the repository: python3 -m pytest tools/tests
"""
import csv
import json
import math
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

from flume_prep import exceedance as ex  # noqa: E402
from flume_prep import scenarios as sc  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402

import run_scenarios as rs  # noqa: E402

PFDS = TOOLS.parent / "Tests" / "DesignStorm" / "rock_valley_ia_pds_inches.csv"
QUIET = dict(log=lambda m: None)


def sh_path(p):
    """A folder as `pwd` in sh prints it: /c/x/y for C:\\x\\y under Git for Windows."""
    p = str(Path(p).resolve())
    if sys.platform == "win32" and len(p) > 1 and p[1] == ":":
        return "/" + p[0].lower() + p[2:].replace("\\", "/")
    return p


def setup(tmp_path, table, *extra):
    (tmp_path / "deck").write_text("flume.stop_time = 1\n")
    (tmp_path / "walls.inputs").write_text("flume.walls = 1\n")
    (tmp_path / "pump.inputs").write_text("flume.pumps = sump\n")
    (tmp_path / "s.csv").write_text(table)
    return rs.parse(["write", "--scenarios", str(tmp_path / "s.csv"), "--deck",
                     str(tmp_path / "deck"), "--out", str(tmp_path / "out"), *extra])


def body(path):
    """The lines of a scenario.inputs below its comment header."""
    return [ln for ln in path.read_text().splitlines() if not ln.startswith("#")]


def test_write_decks_in_order(tmp_path):
    a = setup(tmp_path,
              "name,group,tag_ari,files,flume.pumps.sump.outage,flume.stop_time\n"
              "# a comment line\n"
              "base,g1,25,,,\n"
              "\n"
              "outage,g1,25,pump.inputs,3600 7200,900\n",
              "--include", str(tmp_path / "walls.inputs"), "--set", "flume.cfl=0.5")
    rs.write(a, **QUIET)
    out = tmp_path / "out"
    w = (tmp_path / "walls.inputs").resolve()
    assert body(out / "base" / "scenario.inputs") == [f"FILE = {w}", "flume.cfl = 0.5"]
    assert body(out / "outage" / "scenario.inputs") == [
        f"FILE = {w}", "flume.cfl = 0.5", f"FILE = {(tmp_path / 'pump.inputs').resolve()}",
        "flume.pumps.sump.outage = 3600 7200", "flume.stop_time = 900"]
    m = json.loads((out / "scenarios.json").read_text())
    assert m["deck"] == str((tmp_path / "deck").resolve())
    assert [(s["name"], s["group"], s["tags"]) for s in m["scenarios"]] == [
        ("base", "g1", {"tag_ari": "25"}), ("outage", "g1", {"tag_ari": "25"})]
    script = (out / "run_all.sh").read_text()
    assert script.count("FILE=scenario.inputs > run.out") == 4   # two scenarios, two branches


def test_run_all_script_runs(tmp_path):
    """run_all.sh runs every scenario in its folder with the deck, and reports a failure."""
    a = setup(tmp_path, "name\nfirst\nsecond\n")
    rs.write(a, **QUIET)
    fake = tmp_path / "fake_flume"
    fake.write_text('#!/bin/sh\necho "$PWD $1 $2"\n[ "$(basename "$PWD")" = first ]\n')
    fake.chmod(0o755)
    out = tmp_path / "out"
    r = subprocess.run(["sh", str(out / "run_all.sh")], capture_output=True, text=True,
                       env={"NP": "0", "FLUME": str(fake), "PATH": "/usr/bin:/bin"})
    deck = (tmp_path / "deck").resolve()
    assert (out / "first" / "run.out").read_text().split() == [
        sh_path(out / "first"), str(deck), "FILE=scenario.inputs"]
    assert (out / "second" / "run.out").exists()
    assert r.returncode == 1 and r.stdout.splitlines() == ["scenario second failed"]
    # a finished run records the inputs it read; a failed one does not
    assert (out / "first" / "run.hash").read_text() == (out / "first" / "inputs.hash").read_text()
    assert not (out / "second" / "run.hash").exists()
    # a relative FLUME is taken from where the script starts, not from each folder
    rel = subprocess.run(["sh", str(out / "run_all.sh")], capture_output=True, text=True,
                         cwd=tmp_path, env={"NP": "0", "FLUME": "./fake_flume",
                                            "PATH": "/usr/bin:/bin"})
    assert rel.stdout.splitlines() == ["scenario second failed"]
    bad = subprocess.run(["sh", str(out / "run_all.sh")], capture_output=True, text=True,
                         env={"NP": "x", "FLUME": str(fake), "PATH": "/usr/bin:/bin"})
    assert bad.returncode == 2 and "NP=x: a whole number" in bad.stdout
    launch = tmp_path / "launch"
    launch.write_text('#!/bin/sh\necho "launched $1 $2"\nshift 2\nexec "$@"\n')
    launch.chmod(0o755)
    subprocess.run(["sh", str(out / "run_all.sh")], capture_output=True,
                   env={"NP": "2", "FLUME": str(fake), "LAUNCHER": f"{launch} -np 2",
                        "PATH": "/usr/bin:/bin"})
    assert (out / "first" / "run.out").read_text().split() == [
        "launched", "-np", "2", sh_path(out / "first"), str(deck),
        "FILE=scenario.inputs"]


def test_write_storm_row(tmp_path):
    a = setup(tmp_path, "name,storm_ari,storm_duration,storm_start\nrain,25,1,3600\n",
              "--pfds", str(PFDS))
    rs.write(a, **QUIET)
    folder = tmp_path / "out" / "rain"
    assert body(folder / "scenario.inputs") == [
        f"FILE = {(folder / 'storm' / 'rain.inputs').resolve()}"]
    facts = dict(ln.split(" ", 1) for ln in
                 (folder / "storm" / "design_storm.txt").read_text().splitlines())
    # Rock Valley, IA: 60-min, 25-year depth 2.53 in = 64.262 mm
    assert facts["depth_mm"] == "64.262" and facts["start_s"] == "3600"


def test_write_storm_row_with_areal_reduction(tmp_path):
    a = setup(tmp_path, "name,storm_ari,storm_duration,storm_areal_reduction\n"
              "point,25,1,\nbasin,25,1,129.5\n", "--pfds", str(PFDS))
    rs.write(a, **QUIET)
    text = {n: (tmp_path / "out" / n / "storm" / "design_storm.txt").read_text()
            for n in ("point", "basin")}
    assert "areal" not in text["point"]
    facts = dict(ln.split(" ", 1) for ln in text["basin"].splitlines())
    # 129.5 km2 is 50 square miles to 6 digits: 0.8 of 64.262 mm
    assert facts["areal_area_km2"] == "129.5"
    assert float(facts["areal_factor"]) == pytest.approx(0.8, abs=2e-6)
    assert float(facts["areal_depth_mm"]) == pytest.approx(51.4096, abs=2e-4)


@pytest.mark.parametrize("table,extra,message", [
    ("nme\nx\n", (), "column 'nme' is not"),
    ("name,name\nx,y\n", (), "column 'name' twice"),
    ("group\ng\n", (), "no column 'name'"),
    ("name\n", (), "no scenario"),
    ("name\nx,y\n", (), "row 2 has 2 cells for 1 columns"),
    ("name\na b\n", (), "name 'a b'"),
    ("name\nx\nx\n", (), "row 3: name x twice"),
    ('name,flume.a\nx,"1\n2"\n', (), "cannot hold a line break"),
    ("name,storm_duration\nx,1\n", (), "storm_ari is required"),
    ("name,storm_ari,storm_areal_reduction\nx,25,2000\n", ("--pfds", str(PFDS)),
     r"x: storm: --areal-reduction 2000\.0: above 0 and at most"),
    ("name,storm_ari\nx,25\n", (), "a storm needs --pfds"),
    ("name,storm_ari\nx,abc\n", ("--pfds", str(PFDS)), "x: storm: .*invalid float"),
    ("name,storm_ari,storm_temporal\nx,25,pump.inputs\n", ("--pfds", str(PFDS)),
     "x: storm: .*temporal"),
    ("name,storm_ari,storm_temporal\nx,25,none.csv\n", ("--pfds", str(PFDS)),
     "column storm_temporal: .*none.csv: no such file"),
    ("name\nRun1\nrun1\n", (), "row 3: name run1 twice"),
    ("name,files\nx,none.inputs\n", (), "row 2 \\(x\\), column files: .*none.inputs: no such"),
    ("name\nx\n", ("--set", "flume.a="), "--set flume.a: no value"),
    ("name,storm_ari,flume.rain.type\nx,25,none\n", ("--pfds", str(PFDS)),
     "a storm and flume.rain.type"),
    ("name,flume.cfl\nx,0.4\n", ("--set", "flume.cfl=0.5"), "flume.cfl given by --set"),
    ("name\nx\n", ("--set", "cfl=0.5"), "must start with flume."),
    ("name\nx\n", ("--set", "flume.cfl"), "give KEY=VALUE"),
    ("name\nx\n", ("--set", "flume.a=1", "--set", "flume.a=2"), "flume.a: given twice"),
    ("name\nx\n", ("--include", "missing.inputs"), "--include missing.inputs: no such"),
])
def test_write_errors(tmp_path, table, extra, message):
    a = setup(tmp_path, table, *extra)
    with pytest.raises(PrepError, match=message):
        rs.write(a, **QUIET)
    if "storm" in table or "--set" in extra:
        assert not (tmp_path / "out" / "x").exists()


@pytest.mark.parametrize("second,message", [
    ("abc,", "invalid float"),          # refused by the options of the storm tool
    ("7,", "7"),                        # a return period not in the PFDS file
    ("25,5", "5"),                      # not an NRCS duration
])
def test_bad_storm_in_a_later_row_writes_nothing(tmp_path, second, message):
    a = setup(tmp_path, f"name,storm_ari,storm_duration\nfirst,25,1\nsecond,{second}\n",
              "--pfds", str(PFDS))
    with pytest.raises(PrepError, match=f"second: storm.*{message}"):
        rs.write(a, **QUIET)
    assert not (tmp_path / "out").exists()


def test_comment_with_a_quote_keeps_the_rows(tmp_path):
    a = setup(tmp_path, '# a "quoted, comment\nname,flume.x\na,1\n# 12 in,"pipe\nb,2\n'
              'c,3\n')
    rs.write(a, **QUIET)
    names = [s["name"] for s in json.loads((tmp_path / "out" / "scenarios.json")
                                            .read_text())["scenarios"]]
    assert names == ["a", "b", "c"]


def test_rewrite_after_a_change_runs_again(tmp_path):
    """A run is skipped, and gathered, only with the inputs it ran with."""
    a = setup(tmp_path, "name,files,flume.x\na,walls.inputs,1\n")
    rs.write(a, **QUIET)
    out = tmp_path / "out"
    fake_run(out / "a", ["t1 1 2 0.5 1.0 0 -1 -1 0 0 0.9 10 -0.1 0.4 0.0\n"],
             "10 100 20 300 280 0\n")
    exe = tmp_path / "flume"
    exe.write_text("")
    calls = []

    def stand_in(cmd, cwd, stdout, stderr):
        calls.append(Path(cwd).name)
        stdout.write("FLUME: 5 step(s), time 10 s\n")
        return SimpleNamespace(returncode=0)

    r = rs.parse(["run", "--out", str(out), "--flume", str(exe), "--np", "0"])
    rs.run(r, runner=stand_in, **QUIET)
    assert calls == []                                  # current: skipped
    g = rs.parse(["gather", "--out", str(out)])
    rs.gather(g, **QUIET)
    (tmp_path / "s.csv").write_text("name,files,flume.x\na,walls.inputs,5\n")
    rs.write(a, **QUIET)                                # the deck changed
    with pytest.raises(PrepError, match="1 scenario.* changed since they ran.*: a"):
        rs.gather(g, **QUIET)
    rs.run(r, runner=stand_in, **QUIET)
    assert calls == ["a"]
    rs.gather(g, **QUIET)
    (tmp_path / "walls.inputs").write_text("flume.walls = 2\n")   # an included file
    with pytest.raises(PrepError, match="changed since they ran"):
        rs.gather(g, **QUIET)
    rs.run(r, runner=stand_in, **QUIET)
    assert calls == ["a", "a"]


ASSETS_HEAD = ("# name i j bed critical_elevation above_now first_above last_above "
               "time_above times_above max_surface_elevation max_time max_over_level "
               "max_depth speed_at_max\n")


def fake_run(folder, assets, balance, done=True):
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "asset_levels.txt").write_text(
        "# Asset levels at time 100 s\n" + ASSETS_HEAD + "".join(assets))
    (folder / "water_balance.txt").write_text(
        "# Water balance (m^3, cumulative)\n# step time stored rain pumped residual\n"
        "0 0 0 0 0 0\n" + balance)
    (folder / "run.out").write_text("start\n" + ("FLUME: 10 step(s), time 100 s\n"
                                                 if done else "aborted\n"))
    (folder / "run.hash").write_text((folder / "inputs.hash").read_text())


def three_runs(tmp_path):
    a = setup(tmp_path, "name,group,tag_sample\nr1,g,1\nr2,g,2\nr3,h,1\n")
    rs.write(a, **QUIET)
    out = tmp_path / "out"
    # name i j bed crit now first last time_above times max_eta max_time over depth speed
    fake_run(out / "r1", ["t1 1 2 0.5 1.0 0 10 40 30 1 1.5 20 0.5 1.0 0.1\n",
                          "door 3 4 0.2 0.8 0 -1 -1 0 0 0.7 50 -0.1 0.5 0.0\n"],
             "10 100 50 600 400 1e-9\n")
    fake_run(out / "r2", ["t1 1 2 0.5 1.0 1 30 100 70 2 1.9 60 0.9 1.4 0.2\n",
                          "door 3 4 0.2 0.8 0 0 25 5 1 0.85 22 0.05 0.65 0.3\n"],
             "10 100 80 600 200 -2e-9\n")
    fake_run(out / "r3", ["t1 1 2 0.5 1.0 0 -1 -1 0 0 0.9 10 -0.1 0.4 0.0\n",
                          "door 3 4 0.2 0.8 0 -1 -1 0 0 0.6 10 -0.2 0.4 0.0\n"],
             "10 100 20 300 280 0\n")
    return rs.parse(["gather", "--out", str(out)]), out


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def test_gather_tables(tmp_path):
    a, out = three_runs(tmp_path)
    rs.gather(a, **QUIET)
    rows = read(out / "assets.csv")
    assert list(rows[0]) == ["scenario", "group", "tag_sample", "asset", "critical_elevation",
                             "flooded", "above_now", "first_above", "last_above", "time_above",
                             "times_above", "max_surface_elevation", "max_time",
                             "max_over_level", "max_depth"]
    assert [(r["scenario"], r["asset"], r["flooded"], r["time_above"], r["max_over_level"])
            for r in rows] == [("r1", "t1", "1", "30", "0.5"), ("r1", "door", "0", "0", "-0.1"),
                               ("r2", "t1", "1", "70", "0.9"), ("r2", "door", "1", "5", "0.05"),
                               ("r3", "t1", "0", "0", "-0.1"), ("r3", "door", "0", "0", "-0.2")]
    bal = read(out / "balance.csv")
    assert [(r["scenario"], r["tag_sample"], r["pumped"], r["residual"]) for r in bal] == [
        ("r1", "1", "400", "1e-09"), ("r2", "2", "200", "-2e-09"), ("r3", "1", "280", "0")]
    spread = {(r["group"], r["asset"]): r for r in read(out / "spread_assets.csv")}
    t1 = spread[("g", "t1")]
    assert (t1["runs"], t1["flooded_runs"], t1["above_at_end_runs"]) == ("2", "2", "1")
    assert [float(t1[f"time_above_{k}"]) for k in ("min", "median", "mean", "max")] == \
        [30, 50, 50, 70]
    assert [float(t1[f"max_over_level_{k}"]) for k in ("min", "median", "max")] == \
        [0.5, 0.7, 0.9]
    assert (float(t1["first_above_min"]), float(t1["first_above_median"])) == (10, 20)
    door = spread[("g", "door")]
    assert (door["flooded_runs"], door["first_above_min"], door["first_above_median"]) == \
        ("1", "0", "0")
    assert float(door["max_surface_elevation_mean"]) == pytest.approx(0.775, abs=1e-15)
    h = spread[("h", "door")]
    assert (h["runs"], h["flooded_runs"], h["first_above_min"]) == ("1", "0", "")
    sb = {(r["group"], r["column"]): r for r in read(out / "spread_balance.csv")}
    assert ("g", "step") not in sb
    assert [float(sb[("g", "stored")][k]) for k in ("n", "min", "median", "mean", "max")] == \
        [2, 50, 65, 65, 80]
    assert float(sb[("h", "pumped")]["max"]) == 280


def test_gather_stops_on_an_unfinished_run(tmp_path):
    a, out = three_runs(tmp_path)
    (out / "r2" / "run.out").write_text("amrex::Abort\n")
    with pytest.raises(PrepError, match="1 scenario.* did not finish: r2"):
        rs.gather(a, **QUIET)
    assert not (out / "assets.csv").exists()


@pytest.mark.parametrize("edit,message", [
    (lambda t: t.replace(" max_depth", ""), "values for 14 columns"),
    (lambda t: t.replace("first_above", "first"), "no column first_above"),
    (lambda t: t.replace(" 1.5 20 ", " nan 20 "), "max_surface_elevation is nan"),
    (lambda t: t.replace(ASSETS_HEAD, ""), "before the header"),
])
def test_asset_levels_errors(tmp_path, edit, message):
    a, out = three_runs(tmp_path)
    f = out / "r1" / "asset_levels.txt"
    f.write_text(edit(f.read_text()))
    with pytest.raises(PrepError, match=message):
        rs.gather(a, **QUIET)


def test_finished_takes_the_last_line(tmp_path):
    f = tmp_path / "run.out"
    f.write_text("FLUME: 3 step(s), time 1.5 s\nmore\nFLUME: 7 step(s), time 2.25 s  \n")
    assert sc.finished(f) == (7, 2.25)
    f.write_text("FLUME: 3 step(s), time 1.5 s and more\n")
    assert sc.finished(f) is None
    assert sc.finished(tmp_path / "none") is None


def test_run_commands_skip_and_failures(tmp_path):
    a = setup(tmp_path, "name\nok\nbad\ndone\n")
    rs.write(a, **QUIET)
    out = tmp_path / "out"
    (out / "done" / "run.out").write_text("FLUME: 1 step(s), time 1 s\n")
    (out / "done" / "run.hash").write_text((out / "done" / "inputs.hash").read_text())
    exe = tmp_path / "flume"
    exe.write_text("")
    calls = []

    def stand_in(cmd, cwd, stdout, stderr):
        calls.append((cmd, Path(cwd).name))
        if Path(cwd).name == "ok":
            stdout.write("FLUME: 5 step(s), time 10 s\n")
        return SimpleNamespace(returncode=0)

    r = rs.parse(["run", "--out", str(out), "--flume", str(exe), "--np", "3",
                  "--launcher", "srun --ntasks={np} --mpi=pmix"])
    with pytest.raises(PrepError, match=r"1 scenario\(s\) failed: bad"):
        rs.run(r, runner=stand_in, **QUIET)
    deck = str((tmp_path / "deck").resolve())
    cmd = ["srun", "--ntasks=3", "--mpi=pmix", str(exe.resolve()), deck, "FILE=scenario.inputs"]
    assert calls == [(cmd, "ok"), (cmd, "bad")]
    calls.clear()
    r = rs.parse(["run", "--out", str(out), "--flume", str(exe), "--np", "0", "--again"])
    with pytest.raises(PrepError):
        rs.run(r, runner=stand_in, **QUIET)
    assert [c for c, _ in calls][0] == [str(exe.resolve()), deck, "FILE=scenario.inputs"]
    assert [n for _, n in calls] == ["ok", "bad", "done"]


def test_run_errors(tmp_path):
    with pytest.raises(PrepError, match="no scenarios.json"):
        rs.run(rs.parse(["run", "--out", str(tmp_path), "--flume", "x"]), **QUIET)
    a = setup(tmp_path, "name\nx\n")
    rs.write(a, **QUIET)
    with pytest.raises(PrepError, match="--flume missing: no such file"):
        rs.run(rs.parse(["run", "--out", str(tmp_path / "out"), "--flume", "missing"]),
               **QUIET)
    (tmp_path / "x").write_text("")
    with pytest.raises(PrepError, match="--np -1"):
        rs.run(rs.parse(["run", "--out", str(tmp_path / "out"), "--flume", str(tmp_path / "x"),
                         "--np", "-1"]), **QUIET)
    with pytest.raises(PrepError, match="cannot start no-such-launcher"):
        rs.run(rs.parse(["run", "--out", str(tmp_path / "out"), "--flume", str(tmp_path / "x"),
                         "--launcher", "no-such-launcher -n {np}"]), **QUIET)
    with pytest.raises(PrepError, match="give {np} where"):
        rs.run(rs.parse(["run", "--out", str(tmp_path / "out"), "--flume", str(tmp_path / "x"),
                         "--launcher", "mpiexec -n 4"]), **QUIET)


def test_spread_by_hand():
    assert sc.spread([3.0, 1.0, 2.0, 10.0]) == {"n": 4, "min": 1.0, "median": 2.5,
                                                "mean": 4.0, "max": 10.0}
    assert sc.spread([])["median"] is None
    assert [sc.fmt(v) for v in (None, 2.0, 0.1, 1e20, "a")] == ["", "2", "0.1", "1e+20", "a"]


# --- sites (row IA-05) ------------------------------------------------------------

def sites_setup(tmp_path, scenarios, sites, *extra):
    """Two site decks and their files, the two tables, and the parsed write."""
    for n in ("a", "b"):
        (tmp_path / f"deck_{n}").write_text(f"flume.stop_time = 1  # site {n}\n")
        (tmp_path / f"{n}.inputs").write_text(f"flume.walls = {n}\n")
    (tmp_path / "walls.inputs").write_text("flume.walls = 1\n")
    (tmp_path / "pump.inputs").write_text("flume.pumps = sump\n")
    (tmp_path / "s.csv").write_text(scenarios)
    (tmp_path / "sites.csv").write_text(sites)
    return rs.parse(["write", "--scenarios", str(tmp_path / "s.csv"), "--sites",
                     str(tmp_path / "sites.csv"), "--out", str(tmp_path / "out"), *extra])


SITES = "name,deck,files,tag_utility\nA,deck_a,a.inputs,u1\nB,deck_b,,u2\n"


def test_sites_write_a_folder_per_site_and_scenario(tmp_path):
    a = sites_setup(tmp_path, "name,group,site,tag_ari,files,flume.cfl\n"
                              "base,g,,25,pump.inputs,0.5\n"
                              "only_a,g,A,100,,\n", SITES,
                    "--include", str(tmp_path / "walls.inputs"), "--set", "flume.x=1")
    rs.write(a, **QUIET)
    out = tmp_path / "out"
    r = lambda n: str((tmp_path / n).resolve())  # noqa: E731
    assert sorted(p.relative_to(out).as_posix() for p in out.glob("*/*")) == [
        "A/base", "A/only_a", "B/base"]
    # the common files and keys, the site's files, then the row's
    assert body(out / "A" / "base" / "scenario.inputs") == [
        f"FILE = {r('walls.inputs')}", "flume.x = 1", f"FILE = {r('a.inputs')}",
        f"FILE = {r('pump.inputs')}", "flume.cfl = 0.5"]
    assert body(out / "B" / "base" / "scenario.inputs") == [
        f"FILE = {r('walls.inputs')}", "flume.x = 1", f"FILE = {r('pump.inputs')}",
        "flume.cfl = 0.5"]
    assert (out / "A" / "only_a" / "scenario.inputs").read_text().startswith(
        "# Scenario only_a at site A (group g) of s.csv")
    m = json.loads((out / "scenarios.json").read_text())
    assert m["deck"] is None and [s["name"] for s in m["sites"]] == ["A", "B"]
    assert [(s["site"], s["name"], s["deck"], s["tags"]) for s in m["scenarios"]] == [
        ("A", "base", r("deck_a"), {"tag_utility": "u1", "tag_ari": "25"}),
        ("A", "only_a", r("deck_a"), {"tag_utility": "u1", "tag_ari": "100"}),
        ("B", "base", r("deck_b"), {"tag_utility": "u2", "tag_ari": "25"})]
    # each folder's hash is of its own deck
    assert (out / "A" / "base" / "inputs.hash").read_text().strip() == \
        sc.inputs_hash(r("deck_a"), out / "A" / "base")
    script = (out / "run_all.sh").read_text()
    assert script.count(r("deck_a")) == 4 and script.count(r("deck_b")) == 2
    assert 'echo "scenario B/base failed"' in script


@pytest.mark.parametrize("rows, message", [
    ("x,A\nx,B\n", None),
    ("x,A\ny,\n", None),
    ("x,A\nx,a\n", r"row 3: name x twice at site a"),
    ("x,\nx,A\n", r"row 3: name x twice at site A"),
    ("x,A\nX,\n", r"row 3: name X twice \(names"),
    ("x,\nx,\n", r"row 3: name x twice \(names"),
])
def test_a_name_once_per_site(tmp_path, rows, message):
    a = sites_setup(tmp_path, "name,site\n" + rows, SITES)
    if message is None:
        rs.write(a, **QUIET)
        return
    with pytest.raises(PrepError, match=message):
        rs.write(a, **QUIET)
    assert not (tmp_path / "out").exists()


def test_sites_storms_from_their_own_pfds(tmp_path):
    (tmp_path / "rv").mkdir()
    (tmp_path / "rv" / "pfds.csv").write_bytes(PFDS.read_bytes())   # as prepare_design_storm --sites
    sites = "name,deck,pfds\nA,deck_a,rv/pfds.csv\nB,deck_b,\n"
    a = sites_setup(tmp_path, "name,site,storm_ari,storm_duration\nrain,A,25,1\n", sites)
    rs.write(a, **QUIET)
    one = tmp_path / "one"
    prepare_design_storm_out = rs.prepare_design_storm.parse(
        ["--pfds", str(PFDS), "--ari", "25", "--duration", "1", "--out", str(one)])
    rs.prepare_design_storm.run(prepare_design_storm_out, log=lambda m: None)
    assert (tmp_path / "out" / "A" / "rain" / "storm" / "hyetograph.txt").read_bytes() == \
        (one / "hyetograph.txt").read_bytes()
    # a storm at a site with no pfds stops before anything is written
    a = sites_setup(tmp_path, "name,storm_ari\nrain,25\n", sites, )
    a.out = tmp_path / "out2"
    with pytest.raises(PrepError, match=r"scenario B/rain: a storm needs a pfds file in the "
                                        r"column pfds of --sites"):
        rs.write(a, **QUIET)
    assert not (tmp_path / "out2").exists()


@pytest.mark.parametrize("scen, sites, extra, message", [
    ("name\nx\n", "name,deck,lon\nA,deck_a,1\n", [], r"column 'lon' is not name, deck"),
    ("name\nx\n", "name,deck,deck\nA,deck_a,deck_a\n", [], r"a column is there twice"),
    ("name\nx\n", "deck\ndeck_a\n", [], r"no column 'name'"),
    ("name\nx\n", "name\nA\n", [], r"no column 'deck'"),
    ("name\nx\n", "name,deck\n", [], r"--sites .*: no site"),
    ("name\nx\n", "name,deck\nA,\n", [], r"row 2 \(A\): no deck"),
    ("name\nx\n", "name,deck\nA,nothing\n", [], r"row 2 \(A\), column deck: .*nothing: no such"),
    ("name\nx\n", "name,deck,pfds\nA,deck_a,nothing\n", [], r"column pfds: .*: no such file"),
    ("name\nx\n", "name,deck,files\nA,deck_a,a.inputs none\n", [],
     r"column files: .*none: no such file"),
    ("name\nx\n", "name,deck\nA.1,deck_a\n", [], r"row 2: name 'A\.1': letters, digits"),
    ("name\nx\n", "name,deck\na,deck_a\nA,deck_b\n", [], r"row 3: name A twice"),
    ("name\nx\n", "name,deck\nA,deck_a,extra\n", [], r"row 2 has 3 cells for 2 columns"),
    ("name\nx\n", SITES, ["--deck", "deck_a"], r"^--deck: not with --sites"),
    ("name\nx\n", SITES, ["--pfds", "p", "--temporal", "t"], r"^--pfds, --temporal: not with"),
    ("name,site\nx,C\n", SITES, [], r"scenario x: site C is not in --sites"),
    ("name,site\nx,A/b\n", SITES, [], r"site 'A/b': letters, digits"),
    ("name,tag_utility\nx,u\n", SITES, [], r"scenario x at site A: tag_utility given by the "
                                           r"site and by the scenario"),
])
def test_sites_errors(tmp_path, scen, sites, extra, message):
    a = sites_setup(tmp_path, scen, sites, *extra)
    with pytest.raises(PrepError, match=message):
        rs.write(a, **QUIET)
    assert not (tmp_path / "out").exists()


def test_site_column_needs_sites(tmp_path):
    a = setup(tmp_path, "name,site\nx,A\n")
    with pytest.raises(PrepError, match=r"scenario x: a site \(A\) needs --sites"):
        rs.write(a, **QUIET)
    a = setup(tmp_path, "name,site\nx,\n")          # an empty site column is no site
    rs.write(a, **QUIET)
    with pytest.raises(PrepError, match=r"--deck FILE or --sites FILE is required"):
        rs.write(rs.parse(["write", "--scenarios", str(tmp_path / "s.csv"), "--out",
                           str(tmp_path / "o")]), **QUIET)


def site_runs(tmp_path):
    a = sites_setup(tmp_path, "name,group\nr1,g\nr2,g\n", SITES)
    rs.write(a, **QUIET)
    out = tmp_path / "out"
    # the same scenarios at A and B; B's door floods in r2 only
    fake_run(out / "A" / "r1", ["t1 1 2 0.5 1.0 0 10 40 30 1 1.5 20 0.5 1.0 0.1\n"],
             "10 100 50 600 400 1e-9\n")
    fake_run(out / "A" / "r2", ["t1 1 2 0.5 1.0 1 30 100 70 2 1.9 60 0.9 1.4 0.2\n"],
             "10 100 80 600 200 -2e-9\n")
    fake_run(out / "B" / "r1", ["t1 1 2 0.5 1.0 0 -1 -1 0 0 0.9 10 -0.1 0.4 0.0\n"],
             "10 100 20 300 280 0\n")
    fake_run(out / "B" / "r2", ["t1 1 2 0.5 1.0 0 5 15 10 1 1.2 12 0.2 0.7 0.1\n"],
             "10 100 30 300 270 0\n")
    return rs.parse(["gather", "--out", str(out)]), out


def test_gather_by_site(tmp_path):
    a, out = site_runs(tmp_path)
    rs.gather(a, **QUIET)
    rows = read(out / "assets.csv")
    assert list(rows[0])[:5] == ["site", "scenario", "group", "tag_utility", "asset"]
    assert [(r["site"], r["scenario"], r["tag_utility"], r["time_above"]) for r in rows] == [
        ("A", "r1", "u1", "30"), ("A", "r2", "u1", "70"), ("B", "r1", "u2", "0"),
        ("B", "r2", "u2", "10")]
    assert [(r["site"], r["scenario"], r["pumped"]) for r in read(out / "balance.csv")] == [
        ("A", "r1", "400"), ("A", "r2", "200"), ("B", "r1", "280"), ("B", "r2", "270")]
    sp = read(out / "spread_assets.csv")
    assert list(sp[0])[:3] == ["site", "group", "asset"]
    # per site: A has 2 flooded runs, time above 30 and 70; B one, 0 and 10
    assert [(r["site"], r["flooded_runs"], r["time_above_min"], r["time_above_max"],
             r["first_above_min"]) for r in sp] == [("A", "2", "30", "70", "10"),
                                                    ("B", "1", "0", "10", "5")]
    sb = {(r["site"], r["column"]): r for r in read(out / "spread_balance.csv")}
    assert (sb[("A", "pumped")]["mean"], sb[("B", "pumped")]["mean"]) == ("300", "275")
    assert ("A", "step") not in sb


def test_gather_by_site_names_the_site_of_a_missing_run(tmp_path):
    a, out = site_runs(tmp_path)
    (out / "B" / "r1" / "run.out").write_text("aborted\n")
    (out / "A" / "r2" / "a.txt").write_text("")
    (out / "A" / "r2" / "run.hash").write_text("other\n")
    with pytest.raises(PrepError, match=r"1 scenario\(s\) did not finish: B/r1"):
        rs.gather(a, **QUIET)
    (out / "B" / "r1" / "run.out").write_text("FLUME: 1 step(s), time 1 s\n")
    with pytest.raises(PrepError, match=r"1 scenario\(s\) changed since they ran.*: A/r2;"):
        rs.gather(a, **QUIET)


def test_run_by_site_uses_each_site_deck(tmp_path):
    a = sites_setup(tmp_path, "name\nok\nbad\n", SITES)
    rs.write(a, **QUIET)
    out = tmp_path / "out"
    exe = tmp_path / "flume"
    exe.write_text("")
    calls = []

    def stand_in(cmd, cwd, stdout, stderr):
        calls.append((cmd[-2], Path(cwd).relative_to(out.resolve()).as_posix()))
        if Path(cwd).name == "ok":
            stdout.write("FLUME: 5 step(s), time 10 s\n")
        return SimpleNamespace(returncode=0)

    r = rs.parse(["run", "--out", str(out), "--flume", str(exe), "--np", "0"])
    with pytest.raises(PrepError, match=r"2 scenario\(s\) failed: A/bad, B/bad"):
        rs.run(r, runner=stand_in, **QUIET)
    da, db = str((tmp_path / "deck_a").resolve()), str((tmp_path / "deck_b").resolve())
    assert calls == [(da, "A/ok"), (da, "A/bad"), (db, "B/ok"), (db, "B/bad")]
    assert (out / "B" / "ok" / "run.hash").read_text().strip() == \
        sc.inputs_hash(db, out / "B" / "ok")
    calls.clear()
    with pytest.raises(PrepError):
        rs.run(r, runner=stand_in, **QUIET)
    assert [c for _, c in calls] == ["A/bad", "B/bad"]          # the finished ones skipped


@pytest.mark.parametrize("with_sites", [False, True])
def test_run_array_script_runs_one_task(tmp_path, with_sites):
    if with_sites:
        a = sites_setup(tmp_path, "name\nfirst\nsecond\n", SITES)
        folders = ["A/first", "A/second", "B/first", "B/second"]
        decks = ["deck_a", "deck_a", "deck_b", "deck_b"]
    else:
        a = setup(tmp_path, "name\nfirst\nsecond\n")
        folders, decks = ["first", "second"], ["deck", "deck"]
    rs.write(a, **QUIET)
    out = tmp_path / "out"
    script = (out / "run_array.sh").read_text()
    assert f"sbatch --array=1-{len(folders)} " in script
    fake = tmp_path / "fake_flume"
    fake.write_text('#!/bin/sh\necho "$PWD $1 $2"\n[ "$(basename "$PWD")" = first ]\n')
    fake.chmod(0o755)
    env = {"FLUME": str(fake), "LAUNCHER": "", "PATH": "/usr/bin:/bin"}
    for task, (folder, deck) in enumerate(zip(folders, decks), 1):
        r = subprocess.run(["sh", str(out / "run_array.sh")], capture_output=True, text=True,
                           env={**env, "SLURM_ARRAY_TASK_ID": str(task)})
        f = out / folder
        assert (f / "run.out").read_text().split() == [
            sh_path(f), str((tmp_path / deck).resolve()), "FILE=scenario.inputs"]
        ok = folder.endswith("first")
        assert r.returncode == (0 if ok else 1)
        assert (f / "run.hash").exists() == ok
    bad = subprocess.run(["sh", str(out / "run_array.sh")], capture_output=True, text=True,
                         env={**env, "SLURM_ARRAY_TASK_ID": str(len(folders) + 1)})
    assert bad.returncode == 2 and f"from 1 to {len(folders)}" in bad.stdout
    none = subprocess.run(["sh", str(out / "run_array.sh")], capture_output=True, text=True,
                          env=env)
    assert none.returncode != 0 and "submit it as a Slurm job array" in none.stderr
    # the default launcher is srun; a stand-in for it takes the ranks of the task
    launch = tmp_path / "srun"
    launch.write_text('#!/bin/sh\necho "launched"\nexec "$@"\n')
    launch.chmod(0o755)
    subprocess.run(["sh", str(out / "run_array.sh")], capture_output=True,
                   env={"FLUME": str(fake), "PATH": f"{tmp_path}:/usr/bin:/bin",
                        "SLURM_ARRAY_TASK_ID": "1"})
    assert (out / folders[0] / "run.out").read_text().split()[0] == "launched"


TEMPORAL = TOOLS.parent / "Tests" / "DesignStorm" / "mw_1_24h_temporal.csv"


def test_sites_temporal_case_and_order(tmp_path):
    """The site's temporal file goes to its atlas14 storms; a site cell matches
    regardless of case; the site's files come before the storm."""
    (tmp_path / "tp.csv").write_bytes(TEMPORAL.read_bytes())
    sites = f"name,deck,pfds,temporal,files\nA,deck_a,{PFDS},tp.csv,a.inputs\nB,deck_b,{PFDS},,\n"
    a = sites_setup(tmp_path, "name,site,storm_ari,storm_duration,storm_pattern,storm_quartile\n"
                              "rain,a,25,24,atlas14,first\n", sites)
    rs.write(a, **QUIET)
    out = tmp_path / "out"
    assert sorted(p.relative_to(out).as_posix() for p in out.glob("*/*")) == ["A/rain"]
    one = tmp_path / "one"
    rs.prepare_design_storm.run(rs.prepare_design_storm.parse(
        ["--pfds", str(PFDS), "--ari", "25", "--duration", "24", "--pattern", "atlas14",
         "--quartile", "first", "--temporal", str(TEMPORAL), "--out", str(one)]),
        log=lambda m: None)
    folder = out / "A" / "rain"
    assert (folder / "storm" / "hyetograph.txt").read_bytes() == \
        (one / "hyetograph.txt").read_bytes()
    assert body(folder / "scenario.inputs") == [
        f"FILE = {(tmp_path / 'a.inputs').resolve()}",
        f"FILE = {(folder / 'storm' / 'rain.inputs').resolve()}"]
    # the same storm at site B, which has no temporal file, stops
    a = sites_setup(tmp_path, "name,site,storm_ari,storm_duration,storm_pattern,storm_quartile\n"
                              "rain,B,25,24,atlas14,first\n", sites)
    a.out = tmp_path / "out2"
    with pytest.raises(PrepError, match=r"scenario B/rain: an atlas14 storm needs "
                                        r"storm_temporal or a temporal file in the column"):
        rs.write(a, **QUIET)
    assert not (tmp_path / "out2").exists()


@pytest.mark.parametrize("script, env", [("run_all.sh", {"NP": "0"}),
                                         ("run_array.sh", {"LAUNCHER": "",
                                                           "SLURM_ARRAY_TASK_ID": "1"})])
def test_scripts_stop_on_a_relative_flume_in_no_folder(tmp_path, script, env):
    """FLUME=nodir/fake stops the script; it was made /fake before (#84)."""
    a = setup(tmp_path, "name\nfirst\n")
    rs.write(a, **QUIET)
    out = tmp_path / "out"
    (tmp_path / "bin").mkdir()
    fake = tmp_path / "bin" / "fake"
    fake.write_text('#!/bin/sh\necho "ran $0"\n')
    fake.chmod(0o755)
    base = {"PATH": "/usr/bin:/bin", **env}
    r = subprocess.run(["sh", str(out / script)], capture_output=True, text=True,
                       cwd=tmp_path, env={**base, "FLUME": "nodir/fake"})
    assert r.returncode == 2 and "FLUME=nodir/fake: no such folder" in r.stdout
    assert not (out / "first" / "run.out").exists()
    # CDPATH does not move cd to another folder that holds a bin
    (tmp_path / "cdp" / "bin").mkdir(parents=True)
    r = subprocess.run(["sh", str(out / script)], capture_output=True, text=True,
                       cwd=tmp_path, env={**base, "FLUME": "bin/fake",
                                          "CDPATH": str(tmp_path / "cdp")})
    assert r.returncode == 0, r.stdout + r.stderr
    assert (out / "first" / "run.out").read_text() == f"ran {sh_path(fake)}\n"


def test_run_array_names_a_failed_run(tmp_path):
    a = sites_setup(tmp_path, "name\nfirst\n", SITES)
    rs.write(a, **QUIET)
    r = subprocess.run(["sh", str(tmp_path / "out" / "run_array.sh")], capture_output=True,
                       text=True, env={"PATH": "/usr/bin:/bin", "FLUME": "/usr/bin/false",
                                       "LAUNCHER": "", "SLURM_ARRAY_TASK_ID": "2"})
    assert r.returncode == 1 and r.stdout == "scenario B/first failed\n"


# ------------------------------------------- member weights and exceedance fractions

def test_fraction_by_hand():
    newest = [True, False, False, False]
    # 1 of 4 runs: 0.25; with weights 4, 3, 2, 1 the newest holds 4 of 10
    assert ex.fraction([1.0] * 4, newest) == 0.25
    assert ex.fraction([4.0, 3.0, 2.0, 1.0], newest) == 0.4
    assert ex.fraction([4.0, 3.0, 2.0, 1.0], newest[::-1]) == 0.1
    assert ex.fraction([4.0, 3.0, 2.0, 1.0], [True, False, True, False]) == 0.6
    # equal weights of any size: the count over the number, one division;
    # the weighted sum would give 0.3 / (0.3 + 0.3 + 0.3), which is not 1/3
    assert 0.3 / (0.3 + 0.3 + 0.3) != 1 / 3
    assert ex.fraction([0.3] * 3, [False, True, False]) == 1 / 3
    assert ex.fraction([0.3] * 3, [True, True, False]) == 2 / 3
    # exceeded in every run, or in none: 1 and 0 exactly, with any weights
    assert ex.fraction([0.1, 0.2, 0.7], [True] * 3) == 1.0
    assert ex.fraction([0.1, 0.2, 0.7], [False] * 3) == 0.0
    with pytest.raises(PrepError, match="2 weights for 1 runs"):
        ex.fraction([1.0, 2.0], [True])
    with pytest.raises(PrepError, match="0 weights for 0 runs"):
        ex.fraction([], [])


def test_age_weights_by_hand():
    # w = 2^(-a / H): a = 0, 1, 2, 3 h and H = 1 h, then H = 2 h
    assert ex.age_weights(4, 1.0) == [1.0, 0.5, 0.25, 0.125]
    assert ex.age_weights(3, 2.0) == [1.0, 0.5 ** 0.5, 0.5]
    for bad in (0.0, -1.0, float("nan"), float("inf")):
        with pytest.raises(PrepError, match="--weight-half-life .*finite and above 0"):
            ex.age_weights(2, bad)
    with pytest.raises(PrepError, match=r"--weight-half-life 0.001: the weight of the oldest "
                                        r"of the 3 members.* is 0"):
        ex.age_weights(3, 1e-3)


@pytest.mark.parametrize("cell", ["0", "-1", "nan", "inf", "", "abc", "1,5"])
def test_weight_column_must_be_above_0(tmp_path, cell):
    a = setup(tmp_path, f'name,weight\nok,2\nx,"{cell}"\n')
    with pytest.raises(PrepError, match=r"row 3 \(x\), column weight: .*a finite number "
                                        r"above 0"):
        rs.write(a, **QUIET)
    assert not (tmp_path / "out").exists()


def test_weight_is_in_the_manifest_only_with_the_column(tmp_path):
    a = setup(tmp_path, "name,group\na,g\nb,g\n")
    rs.write(a, **QUIET)
    plain = (tmp_path / "out" / "scenarios.json").read_text()
    assert '"weight"' not in plain
    hashes = [(tmp_path / "out" / n / "inputs.hash").read_text() for n in "ab"]
    (tmp_path / "s.csv").write_text("name,group,weight\na,g,2.5\nb,g,1e-3\n")
    rs.write(a, **QUIET)
    m = json.loads((tmp_path / "out" / "scenarios.json").read_text())
    assert [s["weight"] for s in m["scenarios"]] == [2.5, 0.001]
    # the weight is not an input of FLUME: the decks and their hashes are the same
    assert [(tmp_path / "out" / n / "inputs.hash").read_text() for n in "ab"] == hashes
    for s in m["scenarios"]:
        del s["weight"]
    assert json.dumps(m, indent=1) == plain


MEMBERS = "name,group{w}\nm12,hrrr{0}\nm11,hrrr{1}\nm10,hrrr{2}\nm09,hrrr{3}\nother,alone{4}\n"


def member_runs(tmp_path, weights=None):
    """Four members, the newest first, and a run of another group. The asset pad is
    above its level in m12 only (for 40 s); roof in m12 and m10 (30 s and 70 s)."""
    cells = [""] * 5 if weights is None else [f",{w}" for w in weights]
    a = setup(tmp_path, MEMBERS.format(*cells, w="" if weights is None else ",weight"))
    rs.write(a, **QUIET)
    out = tmp_path / "out"
    # name i j bed crit now first last time_above times max_eta max_time over depth speed
    dry = "{} 1 2 0.5 1.0 0 -1 -1 0 0 0.9 10 -0.1 0.4 0.0\n"
    wet = "{} 1 2 0.5 1.0 0 10 {} {} 1 1.5 20 0.5 1.0 0.1\n"
    for name, pad, roof in (("m12", wet.format("pad", 50, 40), wet.format("roof", 40, 30)),
                            ("m11", dry.format("pad"), dry.format("roof")),
                            ("m10", dry.format("pad"), wet.format("roof", 80, 70)),
                            ("m09", dry.format("pad"), dry.format("roof")),
                            ("other", wet.format("pad", 15, 5), dry.format("roof"))):
        fake_run(out / name, [pad, roof], "10 100 50 600 400 0\n")
    return out


def gather_text(out, *extra):
    rs.gather(rs.parse(["gather", "--out", str(out), *extra]), **QUIET)
    return (out / "exceedance_assets.csv").read_text()


def test_gather_exceedance_fractions_by_hand(tmp_path):
    out = member_runs(tmp_path)
    # no weights: pad 1 of 4, roof 2 of 4; the other group is on its own
    assert gather_text(out) == (
        "group,asset,runs,weight_sum,exceeded_runs,exceeded_fraction\n"
        "hrrr,pad,4,4,1,0.25\n"
        "hrrr,roof,4,4,2,0.5\n"
        "alone,pad,1,1,1,1\n"
        "alone,roof,1,1,0,0\n")
    tables = {n: (out / n).read_text() for n in ("assets.csv", "balance.csv",
                                                 "spread_assets.csv", "spread_balance.csv")}
    # weights 4, 3, 2, 1 with the newest first: pad 4/10, roof (4 + 2)/10; the
    # weight of the other group (7) does not enter the group hrrr
    out = member_runs(tmp_path, (4, 3, 2, 1, 7))
    assert gather_text(out) == (
        "group,asset,runs,weight_sum,exceeded_runs,exceeded_fraction\n"
        "hrrr,pad,4,10,1,0.4\n"
        "hrrr,roof,4,10,2,0.6\n"
        "alone,pad,1,7,1,1\n"
        "alone,roof,1,7,0,0\n")
    # the tables of before do not hold the weights
    assert {n: (out / n).read_text() for n in tables} == tables
    # the same weights the other way round: the oldest holds 4 of 10
    out = member_runs(tmp_path, (1, 2, 3, 4, 7))
    assert gather_text(out).splitlines()[1:3] == ["hrrr,pad,4,10,1,0.1", "hrrr,roof,4,10,2,0.4"]
    # equal weights that are not 1: the plain fractions again
    out = member_runs(tmp_path, (0.3, 0.3, 0.3, 0.3, 0.3))
    assert [ln.split(",")[-1] for ln in gather_text(out).splitlines()[1:3]] == ["0.25", "0.5"]


def test_gather_time_above_fraction_by_hand(tmp_path):
    out = member_runs(tmp_path, (4, 3, 2, 1, 7))
    # roof stood above its level for 30 s (m12, weight 4) and 70 s (m10, weight 2);
    # longer than 30 s: m10 alone, 2/10 (30 s is not longer than 30 s)
    assert gather_text(out, "--time-above", "30").splitlines()[:3] == [
        "group,asset,runs,weight_sum,exceeded_runs,exceeded_fraction,time_above_s,"
        "longer_runs,longer_fraction",
        "hrrr,pad,4,10,1,0.4,30,1,0.4",
        "hrrr,roof,4,10,2,0.6,30,1,0.2"]
    assert gather_text(out, "--time-above", "29.5").splitlines()[2] == \
        "hrrr,roof,4,10,2,0.6,29.5,2,0.6"
    # 0 is allowed: every run that was above for any time
    assert gather_text(out, "--time-above", "0").splitlines()[2] == \
        "hrrr,roof,4,10,2,0.6,0,2,0.6"
    (out / "exceedance_assets.csv").unlink()
    for bad in ("-1", "nan", "inf"):
        with pytest.raises(PrepError, match="--time-above .*finite and 0 or more"):
            gather_text(out, "--time-above", bad)
        assert not (out / "exceedance_assets.csv").exists()


def test_gather_tables_of_before_are_unchanged(tmp_path):
    """assets.csv, balance.csv and the two spreads of three_runs, byte for byte as
    the version before the exceedance fractions wrote them."""
    a, out = three_runs(tmp_path)
    rs.gather(a, **QUIET)
    assert (out / "assets.csv").read_text() == (
        "scenario,group,tag_sample,asset,critical_elevation,flooded,above_now,first_above,"
        "last_above,time_above,times_above,max_surface_elevation,max_time,max_over_level,"
        "max_depth\n"
        "r1,g,1,t1,1,1,0,10,40,30,1,1.5,20,0.5,1\n"
        "r1,g,1,door,0.8,0,0,-1,-1,0,0,0.7,50,-0.1,0.5\n"
        "r2,g,2,t1,1,1,1,30,100,70,2,1.9,60,0.9,1.4\n"
        "r2,g,2,door,0.8,1,0,0,25,5,1,0.85,22,0.05,0.65\n"
        "r3,h,1,t1,1,0,0,-1,-1,0,0,0.9,10,-0.1,0.4\n"
        "r3,h,1,door,0.8,0,0,-1,-1,0,0,0.6,10,-0.2,0.4\n")
    assert (out / "balance.csv").read_text() == (
        "scenario,group,tag_sample,step,time,stored,rain,pumped,residual\n"
        "r1,g,1,10,100,50,600,400,1e-09\n"
        "r2,g,2,10,100,80,600,200,-2e-09\n"
        "r3,h,1,10,100,20,300,280,0\n")
    assert (out / "spread_assets.csv").read_text() == (
        "group,asset,runs,flooded_runs,above_at_end_runs,time_above_min,time_above_median,"
        "time_above_mean,time_above_max,max_over_level_min,max_over_level_median,"
        "max_over_level_mean,max_over_level_max,max_surface_elevation_min,"
        "max_surface_elevation_median,max_surface_elevation_mean,max_surface_elevation_max,"
        "first_above_min,first_above_median\n"
        "g,t1,2,2,1,30,50,50,70,0.5,0.7,0.7,0.9,1.5,1.7,1.7,1.9,10,20\n"
        "g,door,2,1,0,0,2.5,2.5,5,-0.1,-0.025,-0.025,0.05,0.7,0.7749999999999999,"
        "0.7749999999999999,0.85,0,0\n"
        "h,t1,1,0,0,0,0,0,0,-0.1,-0.1,-0.1,-0.1,0.9,0.9,0.9,0.9,,\n"
        "h,door,1,0,0,0,0,0,0,-0.2,-0.2,-0.2,-0.2,0.6,0.6,0.6,0.6,,\n")
    assert (out / "spread_balance.csv").read_text() == (
        "group,column,n,min,median,mean,max\n"
        "g,time,2,100,100,100,100\n"
        "g,stored,2,50,65,65,80\n"
        "g,rain,2,600,600,600,600\n"
        "g,pumped,2,200,300,300,400\n"
        "g,residual,2,-2e-09,-5e-10,-5e-10,1e-09\n"
        "h,time,1,100,100,100,100\n"
        "h,stored,1,20,20,20,20\n"
        "h,rain,1,300,300,300,300\n"
        "h,pumped,1,280,280,280,280\n"
        "h,residual,1,0,0,0,0\n")
    assert sorted(p.name for p in out.iterdir() if p.is_file()) == [
        "assets.csv", "balance.csv", "exceedance_assets.csv", "run_all.sh", "run_array.sh",
        "scenarios.json", "spread_assets.csv", "spread_balance.csv"]


def test_new_weights_do_not_run_the_members_again(tmp_path):
    out = member_runs(tmp_path, (4, 3, 2, 1, 7))
    assert gather_text(out).splitlines()[1] == "hrrr,pad,4,10,1,0.4"
    a = setup(tmp_path, MEMBERS.format(",1", ",1", ",1", ",5", ",1", w=",weight"))
    rs.write(a, **QUIET)                  # the runs stay: only scenarios.json changes
    assert gather_text(out).splitlines()[1] == "hrrr,pad,4,8,1,0.125"


def test_an_unfinished_member_stops_the_fractions(tmp_path):
    """A member without a result is never counted as not exceeded: gather stops."""
    out = member_runs(tmp_path)
    (out / "m11" / "run.out").write_text("amrex::Abort\n")
    with pytest.raises(PrepError, match=r"1 scenario\(s\) did not finish: m11"):
        gather_text(out)
    assert not (out / "exceedance_assets.csv").exists()


@pytest.mark.parametrize("bad", ["0", "-2", '"x"', "true", "NaN"])
def test_a_weight_changed_in_the_manifest_stops_gather(tmp_path, bad):
    out = member_runs(tmp_path, (4, 3, 2, 1, 7))
    p = out / "scenarios.json"
    p.write_text(p.read_text().replace('"weight": 3.0', f'"weight": {bad}'))
    with pytest.raises(PrepError, match=r"scenarios.json: scenario m11: weight .*: a finite "
                                        r"number above 0"):
        gather_text(out)


def test_gather_fractions_by_site(tmp_path):
    a, out = site_runs(tmp_path)
    rs.gather(a, **QUIET)
    # A: t1 above in both runs; B: in r2 only
    assert (out / "exceedance_assets.csv").read_text() == (
        "site,group,asset,runs,weight_sum,exceeded_runs,exceeded_fraction\n"
        "A,g,t1,2,2,2,1\n"
        "B,g,t1,2,2,1,0.5\n")


# ------------------------------------------------- the fractions per cell (numpy only)

# the largest depth (m) of four members, the newest first: 2 rows of 3 cells, rows
# from the south. Cell (0, 0) holds 0.3 exactly in the newest and is dry in the rest.
DEPTHS = [
    [[0.3, 0.5, 2.0], [0.0, 0.31, 1.5]],
    [[0.0, 0.2, 2.0], [0.0, 0.10, 0.9]],
    [[0.0, 0.2, 2.0], [0.0, 0.40, 1.0]],
    [[0.0, 0.2, 2.0], [0.0, 0.10, 0.2]],
]


def test_cell_fraction_by_hand():
    d = [np.array(x) for x in DEPTHS]
    # above 0.3 m: cell by cell, the members that are; 0.3 itself is not above 0.3
    assert (ex.cell_fraction([1.0] * 4, d, 0.3)
            == np.array([[0.0, 0.25, 1.0], [0.0, 0.5, 0.75]])).all()
    # weights 4, 3, 2, 1, the newest first
    assert (ex.cell_fraction([4.0, 3.0, 2.0, 1.0], d, 0.3)
            == np.array([[0.0, 0.4, 1.0], [0.0, 0.6, 0.9]])).all()
    assert (ex.cell_fraction([4.0, 3.0, 2.0, 1.0], d, 1.0)
            == np.array([[0.0, 0.0, 1.0], [0.0, 0.0, 0.4]])).all()
    # equal weights that are not 1: the plain count over the number
    third = [np.array([1.0]), np.array([0.0]), np.array([0.0])]
    assert ex.cell_fraction([0.3] * 3, third, 0.5)[0] == 1 / 3
    with pytest.raises(PrepError, match="1 weights for 4 runs"):
        ex.cell_fraction([1.0], d, 0.3)
    # one run at a time, two depths at once; a run too few or too many stops
    c = ex.CellFractions([4.0, 3.0, 2.0, 1.0], [0.3, 1.0])
    for x in d[:3]:
        c.add(x)
    with pytest.raises(PrepError, match="4 weights for 3 runs"):
        c.result()
    c.add(d[3])
    got = c.result()
    assert (got[0] == np.array([[0.0, 0.4, 1.0], [0.0, 0.6, 0.9]])).all()
    assert (got[1] == np.array([[0.0, 0.0, 1.0], [0.0, 0.0, 0.4]])).all()
    with pytest.raises(PrepError, match="4 weights for more runs"):
        c.add(d[0])
    with pytest.raises(PrepError, match="0 weights for 0 runs"):
        ex.cell_fraction([], [], 0.3)


def test_cell_fraction_of_a_single_precision_run():
    """A 4-byte plotfile is widened when read: float32(0.3) is 0.30000001192..., above
    the double 0.3. With `single` the depth is rounded the same way, so a cell that
    holds the depth itself is not above it; without, it would be."""
    d = [np.array(x, dtype=np.float32).astype(np.float64) for x in DEPTHS]
    for h, want in ((0.3, [[0.0, 0.25, 1.0], [0.0, 0.5, 0.75]]),
                    (0.5, [[0.0, 0.0, 1.0], [0.0, 0.0, 0.75]]),
                    (0.1, [[0.25, 1.0, 1.0], [0.0, 0.5, 1.0]])):
        c = ex.CellFractions([1.0] * 4, [h])
        for x in d:
            c.add(x, single=True)
        assert (c.result()[0] == np.array(want)).all(), h
    assert ex.cell_fraction([1.0] * 4, d, 0.3)[0, 0] == 0.25      # widened, not rounded


def test_effective_number_by_hand():
    assert ex.effective_number([1.0] * 4) == 4.0
    assert ex.effective_number([2.5]) == 1.0
    # (4 + 3 + 2 + 1)^2 / (16 + 9 + 4 + 1) = 100 / 30; one run with nearly all: 1
    assert ex.effective_number([4.0, 3.0, 2.0, 1.0]) == pytest.approx(100 / 30, rel=1e-14)
    assert ex.effective_number([1.0, 1e-12]) == pytest.approx(1.0, abs=1e-11)
    # weights whose squares overflow, but whose sum does not: from the shares
    assert ex.effective_number([1e200, 1e200]) == 2.0
    # 24 members by age: half-life 2 h and 0.5 h
    w = ex.age_weights(24, 2.0)
    assert ex.effective_number(w) == pytest.approx(5.8256, abs=5e-5)
    assert w[0] / sum(w) == pytest.approx(0.29296, abs=5e-6)
    assert ex.effective_number(ex.age_weights(24, 0.5)) == pytest.approx(5 / 3, abs=1e-9)


def exceed(out, *extra, depth=("0.3",), crs=("--crs", "EPSG:26914")):
    rs.exceedance(rs.parse(["exceedance", "--out", str(out), "--depth", *depth, *crs, *extra]),
                  **QUIET)


@pytest.mark.parametrize("depth,message", [
    (("0",), "--depth 0.0: m, finite and above 0"),
    (("-0.3",), "--depth -0.3: m, finite and above 0"),
    (("nan",), "--depth nan: m, finite and above 0"),
    (("inf",), "--depth inf: m, finite and above 0"),
    (("0.3", "0.30"), "--depth 0.3 and 0.3: both would be written as depth_above_0.3m.tif"),
    (("0.3", "0.3000000001"), "both would be written as depth_above_0.3m.tif"),
])
def test_exceedance_depths_must_be_above_0_and_once(tmp_path, depth, message):
    out = member_runs(tmp_path)
    with pytest.raises(PrepError, match=message):
        exceed(out, depth=depth)
    assert not (out / "exceedance").exists()


def test_exceedance_options_stop(tmp_path):
    out = member_runs(tmp_path)
    for crs in ((), ("--crs", "EPSG:26914", "--rasters", str(tmp_path / "r.txt"))):
        with pytest.raises(PrepError, match="exactly one of --crs and --rasters"):
            exceed(out, crs=crs)
    with pytest.raises(PrepError, match="--plot-file: not empty"):
        exceed(out, "--plot-file", "")
    # an absolute prefix, or one that leaves the run's folder, would give every run
    # the same plotfile
    for bad in (str(tmp_path / "plt"), "/plt", "../plt", "maps/../../plt"):
        with pytest.raises(PrepError, match="--plot-file .*: a prefix inside each run's "
                                            "folder, not an absolute path or one with"):
            exceed(out, "--plot-file", bad)
    ex.check_plot_file("maps/plt")                   # a folder inside the run is fine
    ex.check_plot_file("plt..a")                     # two dots in a name are not '..'
    with pytest.raises(PrepError, match="no scenarios.json"):
        exceed(tmp_path / "none")
    assert not (out / "exceedance").exists()


def test_exceedance_through_main_names_the_option(tmp_path):
    out = member_runs(tmp_path)
    with pytest.raises(SystemExit, match=r"run_scenarios.py: --depth 0.0: m, finite"):
        rs.main(["exceedance", "--out", str(out), "--depth", "0", "--crs", "EPSG:26914"])


def test_exceedance_names_that_cannot_be_folders_stop(tmp_path):
    rs.write(setup(tmp_path, "name,group\nExceedance,g\n"), **QUIET)
    with pytest.raises(PrepError, match="a scenario is named Exceedance: .* is where the "
                                        "maps go"):
        exceed(tmp_path / "out")
    rs.write(setup(tmp_path, "name,group\na,25 yr\n"), **QUIET)
    with pytest.raises(PrepError, match="scenario a: group '25 yr': .*letters, digits"):
        exceed(tmp_path / "out")
    # G and g are two groups, but one folder on macOS and Windows
    rs.write(setup(tmp_path, "name,group\na,G\nb,h\nc,g\n"), **QUIET)
    with pytest.raises(PrepError, match="groups G and g differ only in case"):
        exceed(tmp_path / "out")
    rs.write(sites_setup(tmp_path, "name,group\na,G\nc,g\n", SITES), **QUIET)
    with pytest.raises(PrepError, match="groups G and g at site A differ only in case"):
        exceed(tmp_path / "out")
    # the same spelling at two sites is one group per site
    rs.write(sites_setup(tmp_path, "name,group,site\na,G,A\nc,g,B\n", SITES), **QUIET)
    with pytest.raises(PrepError, match="did not finish"):
        exceed(tmp_path / "out")
    assert not list((tmp_path / "out").rglob("exceedance.txt"))


def test_weights_that_sum_past_the_largest_number_stop(tmp_path):
    """1e308 + 1.5e308 is inf in double precision: the fractions would be nan."""
    assert math.isinf(1e308 + 1.5e308)
    out = member_runs(tmp_path, ("1e308", "1.5e308", 1, 1, 7))
    for f in ("assets.csv", "exceedance_assets.csv"):
        (out / f).unlink(missing_ok=True)
    with pytest.raises(PrepError, match=r"column weight: the weights of group hrrr \(--out "
                                        r".*scenarios.json\) sum to inf, not a finite number"):
        gather_text(out)
    assert not (out / "assets.csv").exists() and not (out / "exceedance_assets.csv").exists()
    with pytest.raises(PrepError, match=r"column weight: the weights of group hrrr .* sum "
                                        r"to inf"):
        exceed(out)
    assert not (out / "exceedance").exists()
    # each alone is a weight like any other
    out = member_runs(tmp_path, ("1e308", "1e-308", 1, 1, 7))
    assert gather_text(out).splitlines()[1].startswith("hrrr,pad,4,1e+308,1,")


def test_remove_old_takes_only_folders_with_a_record(tmp_path):
    root = tmp_path / "exceedance"
    for d in ("old", "kept", "site/old", "mine"):
        (root / d).mkdir(parents=True)
    for d in ("old", "kept", "site/old"):
        (root / d / "exceedance.txt").write_text("x\n")
        (root / d / "depth_above_1m.tif").write_text("x\n")
    (root / "mine" / "depth_above_1m.tif").write_text("no record\n")
    (root / "exceedance.txt").write_text("not a folder of maps\n")
    ex.remove_old(root, {root / "kept"})
    assert sorted(p.relative_to(root).as_posix() for p in root.rglob("*")) == [
        "exceedance.txt", "kept", "kept/depth_above_1m.tif", "kept/exceedance.txt", "mine",
        "mine/depth_above_1m.tif"]
    ex.remove_old(tmp_path / "none", set())            # no folder: nothing to do
