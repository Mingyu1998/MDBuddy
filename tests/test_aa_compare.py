"""All-atom comparison studies: reading a study, what replicas share, progress, and the numbers compared."""

import json

import pytest
import yaml

from mdbuddy import compare, study
from mdbuddy.atomistic import ligands

BASE = {"mdbuddy_atomistic": 1, "name": "x", "structure": {"source": "file", "path": "p.pdb"},
        "simulation": {"engines": ["gromacs", "amber"]}}


def write_study(tmp_path, base=None, **kw):
    data = {"name": "st", "base": base or BASE, "replicas": 2,
            "variants": {"a": {}, "b": {"solvent": {"salt": "KCl"}}}, **kw}
    p = tmp_path / "study.yaml"
    p.write_text(yaml.safe_dump(data, sort_keys=False))
    return p


def test_an_all_atom_study_is_recognised_and_its_variants_change_only_what_they_name(tmp_path):
    s = study.load(write_study(tmp_path, variants={
        "opc": {}, "tip3p": {"forcefield": {"water": "tip3p"}},
        "membrane": {"system": "membrane", "membrane.lipids": {"POPC": 3, "CHL1": 1}, "forcefield.protein": "ff14SB"}}))
    assert s.kind == "atomistic" and [r.kind for r in s.runs] == ["atomistic"] * 6
    data = {r.variant: r.spec.data for r in s.runs if r.replica == 1}
    assert data["tip3p"]["forcefield"]["water"] == "tip3p" and data["opc"]["forcefield"]["water"] == "opc"
    assert data["tip3p"]["forcefield"]["protein"] == "ff19SB"  # the rest of the section is untouched
    assert data["membrane"]["membrane"]["lipids"] == {"POPC": 3, "CHL1": 1}
    # replicas differ in the seed of the ions and the velocities, not in the structure
    seeds = [r.spec.run_seed for r in s.runs if r.variant == "opc"]
    assert seeds == [2026, 2027] and {r.spec.seed for r in s.runs} == {2026}


def test_a_lipid_composition_is_replaced_as_a_whole(tmp_path):
    base = {**BASE, "system": "membrane", "forcefield": {"protein": "ff14SB"},
            "membrane": {"lipids": {"POPC": 3, "POPE": 1}, "padding_nm": 2.0}}
    s = study.load(write_study(tmp_path, base, variants={"mix": {}, "pure": {"membrane": {"lipids": {"POPC": 1}}}}))
    data = {r.variant: r.spec.data["membrane"] for r in s.runs if r.replica == 1}
    assert data["pure"]["lipids"] == {"POPC": 1} and data["pure"]["padding_nm"] == 2.0


@pytest.mark.parametrize("kw, expect", [
    ({"variants": {"a": {}, "b": {}}}, "are the same system"),
    ({"variants": {"a": {}, "b": {"forcefield": {"protein": "ff99"}}}}, "variant b: forcefield.protein"),
    ({"variants": {"a": {}, "b": {"solvent": {"concentration": 150}}}}, "mol/L, not mM"),
    ({"variants": {"a": {}, "b": {"replica": 2}}}, "set by the study"),
])
def test_study_problems_are_reported(tmp_path, kw, expect):
    with pytest.raises(study.StudyError, match=expect):
        study.load(write_study(tmp_path, **kw))


def test_the_run_scripts_call_the_engine_of_the_build(tmp_path):
    for engines, expect in ((["gromacs", "amber"], "gromacs/run.sh"), (["amber"], "amber/run.sh"),
                            (["openmm"], "openmm/run_openmm.py")):
        base = {**BASE, "simulation": {"engines": engines}}
        s = study.load(write_study(tmp_path, base))
        assert study.runner(s) == (expect, "python " if expect.endswith(".py") else "")
        s.path.mkdir(parents=True, exist_ok=True)
        study.write_scripts(s)
        text = (s.path / "run_all.sh").read_text()
        assert f'"$r/{expect}"' in text and ("python \"$r/" in text) == expect.endswith(".py")
        assert "a/r1 b/r1 a/r2 b/r2" in text


def test_progress_is_read_from_the_files_each_engine_writes(tmp_path):
    s = study.load(write_study(tmp_path, {**BASE, "simulation": {"engines": ["amber"]}}))
    run = s.runs[0]
    (run.path / "amber").mkdir(parents=True)
    stages = [x.name for x in __import__("mdbuddy.atomistic.engines", fromlist=["engines"]).stages(run.spec)]
    for name in stages[:2]:
        (run.path / "amber" / f"{name}.done").write_text("x")
    (run.path / "amber" / f"{stages[2]}.out").write_text("x")
    all_stages, finished, started = study._aa_progress(run)
    assert all_stages == stages and finished == stages[:2] and started == [stages[2]]
    # production is written in parts
    (run.path / "amber" / f"{stages[-1]}_001.done").write_text("x")
    assert stages[-1] in study._aa_progress(run)[1]


def test_ligand_parameters_of_the_first_replica_are_used_again(tmp_path):
    folder = tmp_path / "BNZ"
    folder.mkdir()
    lig = {"resname": "BNZ", "smiles": "c1ccccc1", "charge": 0}
    assert not ligands._already_there(folder, "BNZ", lig, 1)
    (folder / "BNZ_result.json").write_text(json.dumps({"charge": 0, "copies": 1, "forcefield": "gaff2"}))
    assert not ligands._already_there(folder, "BNZ", lig, 1)  # the parameters themselves are missing
    (folder / "BNZ.frcmod").write_text("x")
    (folder / "BNZ_1.mol2").write_text("x")
    assert ligands._already_there(folder, "BNZ", lig, 1)
    assert not ligands._already_there(folder, "BNZ", lig, 2)  # another number of copies
    assert not ligands._already_there(folder, "BNZ", {**lig, "charge": 1}, 1)
    (folder / "BNZ_result.json").write_text(json.dumps({"charge": 0, "copies": 1, "forcefield": "CGenFF 4.6"}))
    assert not ligands._already_there(folder, "BNZ", lig, 1)  # a CHARMM ligand needs its itp
    (folder / "BNZ.itp").write_text("x")
    assert ligands._already_there(folder, "BNZ", lig, 1)


def test_the_measured_numbers_of_an_all_atom_run(tmp_path, monkeypatch):
    (tmp_path / "mdbuddy.lock.json").write_text(json.dumps({"kind": "atomistic"}))
    (tmp_path / "amber").mkdir()
    (tmp_path / "amber" / "step3_production.nc").write_text("x")
    result = {"engine": "amber", "frames": 20, "time_ns": [0.0, 10.0], "warnings": ["w"],
              "density_g_cm3": {"mean": 1.01, "last": 1.0},
              "protein": {"backbone_rmsd_nm": 0.2, "rmsf_nm": {"mean": 0.08, "max": 0.3}},
              "series": {"backbone_rmsd_nm": [0.1] * 10 + [0.3] * 10, "thickness_nm": [4.0] * 20,
                         "thickness_near_nm": [None] * 20, "order_parameter": [0.2] * 20,
                         "ligand_rmsd_nm": {"BNZ": [0.1] * 20}, "ligand_contact_nm": {"BNZ": [0.3] * 20},
                         "time_ns": list(range(20))}}
    monkeypatch.setattr(compare.Path, "is_file", lambda self: True)
    from mdbuddy.atomistic import analyse as aa_analyse
    monkeypatch.setattr(aa_analyse, "trajectories", lambda b: [tmp_path / "amber" / "step3_production.nc"])
    monkeypatch.setattr(aa_analyse, "analyse", lambda b, t, series=False: dict(result))
    r = compare.measure(tmp_path, discard=0.5)
    m = r["metrics"]
    assert r["time_ns"] == 10.0 and r["warnings"] == ["w"] and r["engine"] == "amber"
    assert m["backbone_rmsd_nm"] == pytest.approx(0.3)  # the first half is left out
    assert m["density_g_cm3"] == 1.01 and m["rmsf_nm"] == 0.08 and m["order_parameter"] == pytest.approx(0.2)
    assert m["ligand_moved_BNZ"] == pytest.approx(0.1) and m["ligand_contact_BNZ"] == pytest.approx(0.3)
    assert "thickness_near_nm" not in m  # nothing was measured
    assert compare._label("ligand_moved_BNZ")[0].startswith("BNZ: how far")
    assert compare._label("ligand_contact_BNZ")[1] == "nm"


def test_the_report_says_what_replicas_share(tmp_path, monkeypatch):
    s = study.load(write_study(tmp_path))
    rows = {"a/r1": 0.30, "a/r2": 0.32, "b/r1": 0.40, "b/r2": 0.42}
    def fake(build, discard):
        label = f"{build.parent.name}/{build.name}"
        return {"time_ns": 10.0, "frames": 20, "warnings": [], "residues": None,
                "metrics": {"backbone_rmsd_nm": rows[label]}}
    monkeypatch.setattr(compare, "measure", fake)
    r = compare.report(s)
    assert any("replicas differ in the positions of the ions" in n for n in r["notes"])
    metric = r["metrics"][0]
    assert metric["key"] == "backbone_rmsd_nm" and metric["variants"]["a"]["mean"] == pytest.approx(0.31)
    assert metric["differences"]["b"]["difference"] == pytest.approx(0.10) and metric["differences"]["b"]["resolved"]
    text = compare.markdown(r)
    assert "Backbone RMSD to the start" in text and "**resolved**" in text


# --- the lipid table ---------------------------------------------------------------------------

def test_only_lipids_that_both_steps_of_the_build_can_make():
    """packmol-memgen offers about 250 lipids; the force fields can build far fewer, and CHARMM fewest."""
    from mdbuddy.atomistic import spec as aa_spec
    amber, charmm = aa_spec.lipids("amber"), aa_spec.lipids("charmm")
    assert 40 <= len(charmm) < len(amber) and set(charmm) <= set(amber)
    assert aa_spec.lipid_source()["charmm_port"].startswith("charmm36")
    for name in ("POPC", "DOPE", "DPPC", "CHL1", "SDPC"):
        assert amber[name] == charmm[name] and amber[name] in (0, -1)
    assert amber["POPS"] == -1 and amber["POPG"] == -1 and amber["POPC"] == 0
    # packmol-memgen can pack it, but charmmlipid2amber cannot turn it into Lipid21 residues
    assert "AHPC" not in amber and "AHPC" not in charmm
    # it packs this one only in AMBER naming (memgen.parm), so a CHARMM build cannot have it
    assert "PLPC" in amber and "PLPC" not in charmm
    # sphingomyelin passes both steps but does not give a sound membrane, so it is refused with a reason
    assert "PSM" not in amber and "PSM" not in charmm
    assert "1.6e-4" in aa_spec.lipid_refused()["PSM"]


def test_a_lipid_the_other_family_has_says_so():
    from mdbuddy.atomistic.spec import _no_such_lipid
    text = _no_such_lipid("PLPC", "charmm")
    assert "cannot build 'PLPC'" in text and "It is in Lipid21" in text and "lipids are available" in text
    assert "DOPC" in _no_such_lipid("XOPC", "amber").split("Close to it:")[1]  # the same head group
    assert "Close to it: POPA, POPC" in _no_such_lipid("POPX", "amber")  # the same tails
    assert "GROMACS port" in _no_such_lipid("AHPC", "charmm")
    assert "MDBuddy does not offer 'PSM'" in _no_such_lipid("PSM", "amber")
    assert "a composition does not carry over" not in _no_such_lipid("AHPC", "amber")  # neither family has it


def test_the_lipids_command(capsys):
    from mdbuddy import cli
    assert cli.main(["atomistic", "lipids"]) == 0
    text = capsys.readouterr().out
    assert "lipids for Lipid21 (AMBER)" in text and "charge +0: CHL1" in text and "POPS" in text
    assert cli.main(["atomistic", "lipids", "charmm"]) == 0
    text = capsys.readouterr().out
    assert "for CHARMM36, from charmm36-" in text and "Only in the other family (amber): PLPA" in text
    assert "Not offered: PSM - the packing leaves" in text
    assert cli.main(["atomistic", "lipids", "charmm", "--json"]) == 0
    data = json.loads(capsys.readouterr().out)
    assert data["family"] == "charmm" and data["lipids"]["POPC"] == 0 and data["sources"]["charmm_port"]
