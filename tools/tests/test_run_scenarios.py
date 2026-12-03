"""Tests of tools/run_scenarios.py and tools/flume_prep/scenarios.py.

The decks are checked line by line. The result tables are checked against
hand-made asset_levels.txt, water_balance.txt and run.out files in the
layout FLUME writes, with every spread worked out by hand here. FLUME is
not run: `run` is given a stand-in.
Run from the repository: python3 -m pytest tools/tests
"""
import csv
import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

from flume_prep import scenarios as sc  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402

import run_scenarios as rs  # noqa: E402

PFDS = TOOLS.parent / "Tests" / "DesignStorm" / "rock_valley_ia_pds_inches.csv"
QUIET = dict(log=lambda m: None)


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
        str((out / "first").resolve()), str(deck), "FILE=scenario.inputs"]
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
        "launched", "-np", "2", str((out / "first").resolve()), str(deck),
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
