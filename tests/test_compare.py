"""Comparison studies: reading, building replicas, running, and the statistics of the report."""

import csv
import json
import math
import os
import subprocess

import numpy as np
import pytest
import yaml

from mdbuddy import analyse, cli, compare, mcp_server, study

quiet = {"log": lambda m: None}


def write_study(tmp_path, base=None, **kw):
    data = {"name": "st", "base": base or {"name": "x", "protein": {"id": "1bl8"}}, "replicas": 2,
            "variants": {"a": {}, "b": {"solvent": {"salt_molarity": 0.3}}}, **kw}
    p = tmp_path / "study.yaml"
    p.write_text(yaml.safe_dump(data, sort_keys=False))
    return p


# --- reading --------------------------------------------------------------------------------

def test_variants_change_only_what_they_name(tmp_path):
    base = {"name": "x", "protein": {"id": "1bl8"}, "membrane": {"lipids": {"POPC": 1}, "apl": 0.62},
            "coarse_grain": {"elastic": {"force": 500}}}
    s = study.load(write_study(tmp_path, base, variants={
        "pc": {}, "chol": {"membrane": {"lipids": {"POPE": 7, "CHOL": 3}}},
        "disc": {"membrane.type": "nanodisc", "nanodisc.belt": "MSP1D1dH5"},
        "soft": {"coarse_grain": {"elastic": {"upper": 0.8}}}}))
    spec = {r.variant: r.spec.data for r in s.runs if r.replica == 1}
    assert spec["chol"]["membrane"]["lipids"] == {"POPE": 7, "CHOL": 3}  # a composition is replaced as a whole
    assert spec["chol"]["membrane"]["apl"] == 0.62
    assert spec["disc"]["membrane"]["type"] == "nanodisc" and spec["disc"]["nanodisc"]["belt"] == "MSP1D1dH5"
    assert spec["disc"]["membrane"]["lipids"] == {"POPC": 1}
    assert spec["soft"]["coarse_grain"]["elastic"] == {"force": 500, "lower": 0.5, "upper": 0.8}
    assert s.reference == "pc" and [r.label for r in s.runs[:5]] == ["pc/r1", "chol/r1", "disc/r1", "soft/r1", "pc/r2"]
    assert [r.spec.run_seed for r in s.runs if r.variant == "pc"] == [2026, 2027]
    assert {r.spec.seed for r in s.runs} == {2026}


def test_base_file_and_its_relative_paths(tmp_path):
    (tmp_path / "specs").mkdir()
    (tmp_path / "specs" / "base.yaml").write_text("name: q\nprotein: {source: file, path: p.pdb}\n")
    s = study.load(write_study(tmp_path, "specs/base.yaml"))
    assert s.runs[0].spec.resolve_path("p.pdb") == tmp_path / "specs" / "p.pdb"
    assert s.runs[0].path == tmp_path / "st" / "a" / "r1" == s.runs[0].spec.output_dir()


@pytest.mark.parametrize("kw, expect", [
    ({"variants": {"a": {}}}, "at least two"),
    ({"variants": {"a": {}, "b": {}}}, "are the same system"),
    ({"variants": {"a": {}, "b": {"nanodisc.belt": "MSP1D1dH5"}}}, "are the same system"),  # no disc, no effect
    ({"base": {"name": "x", "protein": {"id": "1bl8"}, "membrane": {"upper": {"POPC": 1}, "lower": {"POPE": 1}}},
      "variants": {"a": {}, "b": {"membrane.lipids": {"POPG": 1}}}}, "upper and lower"),
    ({"variants": {"a": {}, "b": {"replica": 3}}}, "set by the study"),
    ({"variants": {"a": {}, 310: {"simulation": {"temperature": 310}}}}, "in quotes"),
    ({"variants": {"a": {}, "b": "nanodisc"}}, "should be the settings"),
    ({"variants": {"a": {}, "b": {"membrane": {"typ": "nanodisc"}}}}, "variant b: unknown key 'membrane.typ'"),
    ({"variants": {"a": {}, "b": {"simulation": {"temperature": 37}}}}, "not Celsius"),
    ({"reference": "c"}, "not one of the variants"),
    ({"replicas": 0}, "from 1 to 50"),
    ({"replica": 3}, "did you mean 'replicas'"),
    ({"base": "nothing.yaml"}, "not found"),
])
def test_study_problems(tmp_path, kw, expect):
    with pytest.raises(study.StudyError, match=expect):
        study.load(write_study(tmp_path, **kw))


# --- building -------------------------------------------------------------------------------

@pytest.fixture
def toy(tmp_path, opm_pdb, fake_tools):
    base = {"name": "x", "protein": {"source": "file", "path": str(opm_pdb), "orientation": "opm"},
            "coarse_grain": {"dssp": "none"}, "simulation": {"production_ns": 10}}
    return lambda **kw: study.load(write_study(tmp_path, base, **kw))


def test_replicas_share_the_protein_and_nothing_else(toy):
    s = toy()
    done = study.build(s, **quiet)
    assert set(done.values()) == {"built"} and len(done) == 4
    a1, a2 = s.path / "a" / "r1", s.path / "a" / "r2"
    assert (a1 / "02_cg" / "cg.pdb").read_bytes() == (a2 / "02_cg" / "cg.pdb").read_bytes()
    seed = [json.loads((p / "03_membrane" / "coby_kwargs.json").read_text())["randseed"] for p in (a1, a2)]
    assert seed == [2026, 2027]
    for p, n in ((a1, 2026), (a2, 2027)):
        assert f"gen-seed                 = {n}" in (p / "gromacs" / "step6.2_equilibration.mdp").read_text()
    lock = json.loads((a2 / "mdbuddy.lock.json").read_text())
    assert lock["spec"]["replica"] == 1 and [x["stage"] for x in lock["stages"]][-1] == "check"
    assert [r["state"] for r in study.status(s)] == ["built"] * 4


def test_building_again_keeps_what_is_there(toy):
    s = toy()
    study.build(s, **quiet)
    xtc = s.path / "a" / "r1" / "gromacs" / "step7_production.xtc"
    xtc.write_text("days of simulation")
    assert set(study.build(s, **quiet).values()) == {"already built"}
    # one more replica: only that one is built, and it does not inherit results
    more = toy(replicas=3)
    done = study.build(more, **quiet)
    assert [k for k, v in done.items() if v == "built"] == ["a/r3", "b/r3"]
    assert xtc.exists() and not list((s.path / "a" / "r3" / "gromacs").glob("*.xtc"))
    # other settings under the same names are refused, and nothing is deleted
    changed = toy(variants={"a": {}, "b": {"solvent": {"salt_molarity": 0.5}}})
    with pytest.raises(study.StudyError, match="b/r1, b/r2.*--force"):
        study.build(changed, **quiet)
    assert [r["state"] for r in study.status(changed)][1] == "built with other settings"
    study.build(changed, force=True, **quiet)
    assert xtc.exists()  # variant a did not change
    assert "0.5" in (s.path / "b" / "r2" / "spec.resolved.yaml").read_text()


def test_an_interrupted_build_is_repeated(toy):
    s = toy()
    study.build(s, **quiet)
    lock = s.path / "b" / "r2" / "mdbuddy.lock.json"
    data = json.loads(lock.read_text())
    data["stages"] = data["stages"][:-2]
    lock.write_text(json.dumps(data))
    assert [k for k, v in study.build(s, **quiet).items() if v == "built"] == ["b/r2"]


# --- running --------------------------------------------------------------------------------

def fake_runs(s, codes):
    for r in s.runs:
        g = r.path / "gromacs"
        g.mkdir(parents=True)
        (g / "run.sh").write_text(f'#!/bin/bash\necho "{r.label} $@ maxh=${{MAXH:-}}" >> {s.path}/ran\n'
                                  f"exit {codes.get(r.label, 0)}\n")
        (g / "run.sh").chmod(0o755)
    study.write_scripts(s)


@pytest.mark.parametrize("codes, code, ran", [({}, 0, 4), ({"b/r1": 1}, 1, 4), ({"b/r1": 3}, 3, 2)])
def test_run_all(tmp_path, codes, code, ran):
    s = study.load(write_study(tmp_path))
    fake_runs(s, codes)
    p = subprocess.run([str(s.path / "run_all.sh"), "", "step6.7"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    lines = (s.path / "ran").read_text().splitlines()
    assert p.returncode == code and len(lines) == ran and lines[0].startswith("a/r1  step6.7")
    assert ("failed: b/r1" in p.stdout) == (code == 1)


@pytest.mark.parametrize("code, resubmits", [(3, True), (0, False), (1, False)])
def test_job_array(tmp_path, code, resubmits):
    s = study.load(write_study(tmp_path))
    fake_runs(s, {"b/r1": code})
    (tmp_path / "sbatch").write_text(f'#!/bin/bash\necho "$@" > {tmp_path}/sent\n')
    (tmp_path / "sbatch").chmod(0o755)
    assert "#SBATCH --array=0-3\n" in (s.path / "submit_all.sh").read_text()
    env = {**os.environ, "PATH": f"{tmp_path}{os.pathsep}{os.environ['PATH']}", "SLURM_SUBMIT_DIR": str(s.path),
           "SLURM_ARRAY_TASK_ID": "1", "SLURM_CPUS_PER_TASK": "8"}
    p = subprocess.run(["bash", str(s.path / "submit_all.sh")], env=env)
    assert (s.path / "ran").read_text() == "b/r1  maxh=23.5\n"
    assert (tmp_path / "sent").exists() == resubmits
    if resubmits:
        assert (tmp_path / "sent").read_text() == "--array=1 submit_all.sh\n"
    else:
        assert p.returncode == code


# --- statistics -----------------------------------------------------------------------------

@pytest.mark.parametrize("a, b, diff, ci", [
    ([3.71, 3.74, 3.69], [3.55, 3.60, 3.52], -0.1567, (-0.2392, -0.0741)),
    ([1.0, 1.4, 0.9, 1.2], [1.1, 1.5, 1.3], 0.175, (-0.2441, 0.5941)),
    ([10, 12, 11, 13, 9], [10.5, 30, 2], 3.1667, (-32.1357, 38.469)),
])
def test_welch_interval_agrees_with_scipy(a, b, diff, ci):
    """Intervals from scipy.stats.ttest_ind(equal_var=False). Ours may be slightly wider, never narrower,
    because degrees of freedom are rounded down."""
    d = compare.difference(a, b)
    assert d["difference"] == pytest.approx(diff, abs=1e-3)
    half, exact = (d["ci95"][1] - d["ci95"][0]) / 2, (ci[1] - ci[0]) / 2
    assert exact - 1e-3 <= half <= 1.1 * exact
    assert d["resolved"] == (ci[0] > 0 or ci[1] < 0)


def test_t_quantiles():
    for df, exact in ((1, 12.706), (2, 4.303), (5, 2.571), (30, 2.042), (31, 2.0395), (60, 2.0003), (200, 1.9719)):
        assert compare.t95(df) == pytest.approx(exact, abs=0.002)
    assert compare.t95(2.9) == compare.t95(2)


def test_no_verdict_without_replicas():
    assert compare.difference([1.0], [2.0, 2.1]) == {"difference": pytest.approx(1.05), "ci95": None, "resolved": None}


# --- one run --------------------------------------------------------------------------------

L = np.array([10.0, 10.0, 10.0])


@pytest.fixture
def run_dir(tmp_path):
    """A 10-residue protein (BB + SC1) and four two-bead lipids: 2 POPC, 2 POPG."""
    d = tmp_path / "run"
    (d / "gromacs").mkdir(parents=True)
    prot = [p for i in range(10) for p in ((5 + 0.2 * math.cos(1.7 * i), 5 + 0.2 * math.sin(1.7 * i), 4 + 0.15 * i),
                                           (5 + 0.4 * math.cos(1.7 * i), 5 + 0.4 * math.sin(1.7 * i), 4 + 0.15 * i))]
    # POPG 1 touches the protein, the others are far away
    lip = [(8, 8, 6), (8, 8, 5.5), (2, 2, 4), (2, 2, 4.5), (5.8, 5, 4.2), (5.8, 5, 4.6), (8, 2, 6), (8, 2, 5.5)]
    xyz = np.array(prot + lip, float)
    atoms = "".join(f"{2 * i + 1} P2 {i + 1} ALA BB {i} 0\n{2 * i + 2} P2 {i + 1} ALA SC1 {i} 0\n" for i in range(10))
    mol = lambda n: f"[ moleculetype ]\n{n} 1\n[ atoms ]\n1 Q5 1 {n} PO4 1 0\n2 C1 1 {n} C1A 1 0\n"
    (d / "gromacs" / "topol.top").write_text(f"[ moleculetype ]\nPROT 1\n[ atoms ]\n{atoms}{mol('POPC')}{mol('POPG')}"
                                             "[ molecules ]\nPROT 1\nPOPC 2\nPOPG 2\n")
    with open(d / "gromacs" / "step5_input.gro", "w") as fh:
        fh.write(f"x\n{len(xyz)}\n" + "".join("%5d%-5s%5s%5d%8.3f%8.3f%8.3f\n" % (1, "X", "B", 1, *p) for p in xyz)
                 + "10.0 10.0 10.0\n")
    (d / "spec.resolved.yaml").write_text(yaml.safe_dump({"name": "b", "protein": {"id": "1bl8"},
                                                          "membrane": {"lipids": {"POPC": 1, "POPG": 1}}}))
    (d / ".mdbuddy_state.json").write_text(json.dumps({"protein_molecules": [["PROT", 1]]}))
    return d, xyz


def test_contacts_and_fluctuations(run_dir, monkeypatch):
    d, xyz = run_dir

    def frames(traj, atoms):
        for k in range(40):
            x = xyz.copy()
            if k >= 10:  # the first quarter is left out, so contacts there do not count
                x[24:26] += 0 if k % 2 else [3, 0, 0]  # POPG 1 is there half of the time
            else:
                x[20:22] = x[24:26]
            x[18, 0] += 0.3 * (-1) ** (k // 2)  # the last residue moves
            yield float(k), (x[atoms] + [0.4 * k, 0, 0]) % L, L  # everything drifts across the box
    monkeypatch.setattr(analyse, "iter_frames", frames)
    e = compare.environment(d, d / "x.xtc", 0.25)
    assert e["lipids_in_contact"] == pytest.approx(0.5)
    assert e["enrichment"] == {"POPC": 0.0, "POPG": pytest.approx(2.0)}
    r = e["residues"]
    assert len(r["names"]) == 10 and max(r["lipid_contact"]) == pytest.approx(0.5) and min(r["lipid_contact"]) == 0
    assert np.argmax(r["rmsf_nm"]) == 9 and r["rmsf_nm"][9] > 3 * np.median(r["rmsf_nm"])


def test_contacts_without_scipy_are_the_same(monkeypatch):
    rng = np.random.default_rng(1)
    a, b = rng.uniform(0, 10, (300, 3)), rng.uniform(0, 10, (400, 3))
    d = a[:, None] - b[None]
    d -= 10 * np.round(d / 10)
    exact = np.sqrt((d ** 2).sum(axis=2)).min(axis=1) < 0.6
    assert (compare._close(a, b, L, 0.6) == exact).all()
    import builtins
    real = builtins.__import__
    monkeypatch.setattr(builtins, "__import__", lambda n, *a, **k: (_ for _ in ()).throw(ImportError(n))
                        if n.startswith("scipy") else real(n, *a, **k))
    assert (compare._close(a, b, L, 0.6) == exact).all()


# --- the report -----------------------------------------------------------------------------

def fake_measure(values, time=100.0, names=None):
    def measure(path, discard):
        variant, replica = path.parent.name, int(path.name[1:])
        v = values.get((variant, replica))
        if v is None:
            raise compare.CompareError("no production trajectory yet")
        return {"time_ns": time if not callable(time) else time(replica), "frames": 200, "warnings": [],
                "metrics": {"thickness_nm": v, "enrichment_POPG": 1.5},
                "residues": {"names": names or [("A", 7, "TRP"), ("A", 8, "ILE")], "rmsf_nm": [0.1, 0.2],
                             "lipid_contact": [v / 10, 0.0]}}
    return measure


def test_report(tmp_path, monkeypatch):
    s = study.load(write_study(tmp_path, replicas=3))
    s.path.mkdir()
    values = {("a", 1): 3.71, ("a", 2): 3.74, ("a", 3): 3.69, ("b", 1): 3.55, ("b", 2): 3.60, ("b", 3): 3.52}
    monkeypatch.setattr(compare, "measure", fake_measure(values))
    r = compare.report(s)
    d = r["metrics"][0]["differences"]["b"]
    assert d["difference"] == pytest.approx(-0.1567, abs=1e-3) and d["resolved"] is True
    text = compare.markdown(r)
    assert "| Bilayer thickness, all lipids | a | 3.71 ± 0.01 nm | reference |" in text
    assert "**resolved**" in text and "-0.16 (" in text and r["notes"] == []
    files = compare.write(s, r)
    assert [p.name for p in files] == ["report.md", "runs.csv", "residues.csv"]
    rows = list(csv.reader(open(files[2])))
    assert rows[0][:5] == ["chain", "residue", "name", "rmsf_nm_a_mean", "rmsf_nm_a_se"] and rows[1][:3] == ["A", "7", "TRP"]
    assert len(list(csv.reader(open(files[1])))) == 7


def test_small_errors_are_not_shown_as_zero():
    assert compare._with_error(compare.summary([3.975, 3.972]), 2) == "3.974 ± 0.002"
    assert compare._with_error(compare.summary([3.71, 3.75]), 2) == "3.73 ± 0.02"
    assert compare._with_error(compare.summary([3.71]), 2) == "3.71"
    assert compare._with_error(compare.summary([2.0, 2.0]), 1) == "2.0 ± 0.0"  # really zero


def test_report_says_what_is_missing(tmp_path, monkeypatch):
    s = study.load(write_study(tmp_path, replicas=3))
    monkeypatch.setattr(compare, "measure", fake_measure({("a", 1): 3.7, ("a", 2): 3.8, ("b", 1): 3.75, ("b", 3): 3.74},
                                                         time=lambda k: 100.0 * k))
    r = compare.report(s)
    notes = " | ".join(r["notes"])
    assert "a/r3 is left out" in notes and "different lengths" in notes and "fewer than 3 replicas" in notes
    assert r["metrics"][0]["differences"]["b"]["resolved"] is False
    assert "not that there is no difference" in compare.markdown(r)
    monkeypatch.setattr(compare, "measure", fake_measure({("a", 1): 3.7}))
    with pytest.raises(compare.CompareError, match="fewer than two variants"):
        compare.report(s)
    monkeypatch.setattr(compare, "measure", fake_measure({("b", 1): 3.7}))
    with pytest.raises(compare.CompareError, match="reference variant 'a'"):
        compare.report(s)


def test_command_line_and_mcp(tmp_path, monkeypatch, capsys):
    p = write_study(tmp_path)
    assert cli.main(["compare", "check", str(p), "--json"]) == 0
    assert len(json.loads(capsys.readouterr().out)["runs"]) == 4
    assert cli.main(["compare", "report", str(p)]) == 1 and "no finished run" in capsys.readouterr().err
    assert cli.main(["compare", "status", str(p)]) == 0 and "not built" in capsys.readouterr().out
    (tmp_path / "st").mkdir()
    monkeypatch.setattr(compare, "measure", fake_measure({(v, k): 3.0 + k / 10 for v in "ab" for k in (1, 2)}))
    assert cli.main(["compare", "report", str(p), "--json"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert "residues" not in out["runs"][0] and len(out["files"]) == 3
    r = mcp_server.t_compare("report", str(p))
    assert r["ok"] and "not resolved" in r["report"]
    assert mcp_server.t_compare("check", str(tmp_path / "none.yaml"))["ok"] is False
