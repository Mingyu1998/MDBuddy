"""The build folder: safe overwriting, honest resuming, and rebuilding from spec.resolved.yaml."""

import json
import shutil

import pytest
import yaml

from mdbuddy import doctor, pipeline, prepare, spec, tools, workspace

quiet = {"log": lambda m: None}


def write(tmp_path, opm_pdb, **extra):
    """A project folder with a spec that names its structure by a relative path."""
    proj = tmp_path / "proj"
    proj.mkdir(exist_ok=True)
    if not (proj / "prot.pdb").exists():
        shutil.copyfile(opm_pdb, proj / "prot.pdb")
    s = {"name": "toy", "protein": {"source": "file", "path": "prot.pdb", "orientation": "opm"},
         "coarse_grain": {"dssp": "none"}, "simulation": {"production_ns": 10}}
    for k, v in extra.items():
        s[k] = {**s[k], **v} if isinstance(v, dict) and k in s else v
    (proj / "toy.yaml").write_text(yaml.safe_dump(s))
    return spec.load(proj / "toy.yaml")


# --- deleting -------------------------------------------------------------------------------

@pytest.mark.parametrize("output_dir", [".", "..", "sub/.."])
def test_force_never_deletes_the_project(tmp_path, opm_pdb, fake_tools, output_dir):
    s = write(tmp_path, opm_pdb, output_dir=output_dir)
    before = sorted(p.name for p in (tmp_path / "proj").iterdir())
    with pytest.raises(pipeline.BuildError, match="needs as input"):
        pipeline.build(s, force=True, **quiet)
    assert sorted(p.name for p in (tmp_path / "proj").iterdir()) == before


def test_force_keeps_a_folder_that_holds_an_input_file(tmp_path, opm_pdb, fake_tools):
    s = write(tmp_path, opm_pdb)
    pipeline.build(s, until_stage="fetch", **quiet)
    s = write(tmp_path, opm_pdb, protein={"path": "toy/00_input/input.pdb"})
    with pytest.raises(pipeline.BuildError, match="needs as input"):
        pipeline.build(s, force=True, **quiet)
    assert (s.output_dir() / "00_input" / "input.pdb").exists()


def test_force_only_deletes_mdbuddy_builds(tmp_path, opm_pdb, fake_tools):
    s = write(tmp_path, opm_pdb)
    s.output_dir().mkdir()
    (s.output_dir() / "thesis.txt").write_text("x")
    with pytest.raises(pipeline.BuildError, match="did not make it"):
        pipeline.build(s, force=True, **quiet)
    assert (s.output_dir() / "thesis.txt").exists()


def test_force_does_not_delete_the_current_folder(tmp_path, opm_pdb, fake_tools, monkeypatch):
    s = write(tmp_path, opm_pdb)
    pipeline.build(s, until_stage="fetch", **quiet)
    monkeypatch.chdir(s.output_dir() / "00_input")
    with pytest.raises(pipeline.BuildError, match="current folder"):
        pipeline.build(s, force=True, **quiet)


@pytest.mark.parametrize("bad", [{"membrane": {"lipids": {"XXPC": 1}}}, "coby"])
def test_refused_build_leaves_the_old_one_alone(tmp_path, opm_pdb, fake_tools, monkeypatch, bad):
    s = write(tmp_path, opm_pdb)
    pipeline.build(s, until_stage="fetch", **quiet)
    (s.output_dir() / "run.xtc").write_text("weeks of GPU time")
    lock = (s.output_dir() / "mdbuddy.lock.json").read_text()
    if bad == "coby":
        monkeypatch.setattr(doctor, "coby_version_problem", lambda version=None: "COBY 9 is installed")
    else:
        s = write(tmp_path, opm_pdb, **bad)
    with pytest.raises(pipeline.BuildError):
        pipeline.build(s, force=True, **quiet)
    assert (s.output_dir() / "run.xtc").exists()
    assert (s.output_dir() / "mdbuddy.lock.json").read_text() == lock


@pytest.mark.parametrize("name", [".", "..", "-x", ".hidden"])
def test_name_must_be_a_plain_folder_name(name):
    with pytest.raises(spec.SpecError, match="name"):
        spec.from_dict({"name": name, "protein": {"id": "1bl8"}})


# --- resuming -------------------------------------------------------------------------------

def test_every_spec_key_has_a_first_stage():
    keys = [k for k in workspace._flatten(spec.DEFAULTS) if k.split(".")[0] not in workspace.IGNORED]
    assert [k for k in keys if workspace.first_stage(k) is None] == []
    assert set(workspace.FIRST_STAGE.values()) <= set(pipeline.STAGES)


@pytest.mark.parametrize("change, resume, needed", [
    ({"protein": {"chains": ["A"]}}, "orient", "clean"),
    ({"coarse_grain": {"dssp": "none", "position_restraints": "all"}}, "gromacs", "martinize"),
    ({"solvent": {"salt_molarity": 0.3}}, "gromacs", "membrane"),
    ({"seed": 7}, "gromacs", "membrane"),  # nothing was rebuilt, so the seed first matters to COBY
])
def test_resume_refuses_settings_of_earlier_stages(tmp_path, opm_pdb, fake_tools, change, resume, needed):
    s = write(tmp_path, opm_pdb)
    pipeline.build(s, **quiet)
    lock = (s.output_dir() / "mdbuddy.lock.json").read_text()
    changed = write(tmp_path, opm_pdb, **change)
    with pytest.raises(pipeline.BuildError, match=f"Use --from {needed}"):
        pipeline.build(changed, from_stage=resume, **quiet)
    assert (s.output_dir() / "mdbuddy.lock.json").read_text() == lock  # still describes what is there
    pipeline.build(changed, from_stage=needed, **quiet)


def test_resume_notices_a_changed_input_file(tmp_path, opm_pdb, fake_tools):
    s = write(tmp_path, opm_pdb)
    pipeline.build(s, **quiet)
    pipeline.build(s, from_stage="membrane", **quiet)  # unchanged: fine
    pdb = tmp_path / "proj" / "prot.pdb"
    pdb.write_text(pdb.read_text() + "REMARK edited\n")
    with pytest.raises(pipeline.BuildError, match="contents of prot.pdb"):
        pipeline.build(s, from_stage="membrane", **quiet)
    pdb.unlink()  # moved away: the build's own copy is what counts
    pipeline.build(s, from_stage="membrane", **quiet)


def test_resume_needs_finished_stages(tmp_path, opm_pdb, fake_tools):
    s = write(tmp_path, opm_pdb)
    with pytest.raises(pipeline.BuildError, match="nothing to resume"):
        pipeline.build(s, from_stage="gromacs", **quiet)
    assert not s.output_dir().exists()
    pipeline.build(s, until_stage="orient", **quiet)
    with pytest.raises(pipeline.BuildError, match="Use --from forcefield"):
        pipeline.build(s, from_stage="gromacs", **quiet)


# --- rebuilding from spec.resolved.yaml -----------------------------------------------------

def test_rebuild_from_a_moved_build_folder(tmp_path, opm_pdb, fake_tools):
    s = write(tmp_path, opm_pdb)
    out = pipeline.build(s, **quiet)["output_dir"]
    moved = tmp_path / "elsewhere"
    shutil.move(str(out), moved)
    shutil.rmtree(tmp_path / "proj")
    again = pipeline.build(spec.load(moved / "spec.resolved.yaml"), **quiet)["output_dir"]
    assert again == moved / "rebuild"
    for f in ("gromacs/step5_input.gro", "gromacs/topol.top", "gromacs/step7_production.mdp"):
        assert (again / f).read_bytes() == (moved / f).read_bytes()


def test_every_kind_of_input_file_is_copied(tmp_path):
    for d in ("a", "b"):
        (tmp_path / d).mkdir()
        (tmp_path / d / "mol.itp").write_text(f"[ moleculetype ]\n{d.upper()} 1\n[ atoms ]\n1 P5 1 {d.upper()} BB 1 0\n")
    (tmp_path / "a" / "isl.top").write_text('#include "mol.itp"\n[ system ]\nx\n[ molecules ]\nA 1\n')
    for f in ("isl.gro", "lip.gro", "lib.py", "ff.itp"):
        (tmp_path / f).write_text(f)
    data = {"name": "x", "protein": {"source": "none"}, "membrane": {"box": [9, 9, 9]},
            "cg_proteins": [{"structure": "isl.gro", "topology": "a/isl.top"}],
            "forcefield_files": {"extra_itps": ["b/mol.itp"], "replace": {"martini_v3.0.0.itp": "ff.itp"}},
            "coby": {"kwargs": {"molecule_import": ["file:lip.gro moleculetype:L"], "import_library": "lib.py"}}}
    s = spec.from_dict(data, source_path=tmp_path / "s.yaml")
    portable, files = workspace.collect_inputs(s)
    out = tmp_path / "out"
    out.mkdir()
    workspace.write_resolved_spec(out, portable, files)
    r = spec.load(out / "spec.resolved.yaml")
    named = workspace._input_paths(r)
    assert len(named) == 7 and all(p.is_file() and out in p.parents for p in named)
    # two different files with the same name are both kept, under that name
    texts = {p.read_text() for p in named if p.name == "mol.itp"}
    assert len(texts) == 2
    assert r.data["coby"]["kwargs"]["molecule_import"] == ["file:inputs/lip.gro moleculetype:L"]
    assert s.data["cg_proteins"][0]["structure"] == "isl.gro"  # the user's spec is not modified


# --- tools ----------------------------------------------------------------------------------

def test_only_the_tested_coby_is_accepted(monkeypatch):
    want = doctor.supported_coby()
    assert doctor.coby_version_problem(want) is None
    assert f"COBY=={want}" in doctor.coby_version_problem("1.0.17")
    monkeypatch.setattr(tools, "module_version", lambda name, dist=None: "1.0.17")
    monkeypatch.setattr(doctor.subprocess, "run", lambda *a, **k: type("P", (), {"returncode": 0, "stdout": ""})())
    check = doctor.check_coby()
    assert check.status == "unsupported" and not doctor.ready([check])
    assert "FAIL" in doctor.report([check])


def test_pyproject_pins_the_coby_the_lipid_table_was_made_with():
    from pathlib import Path
    text = (Path(__file__).parents[1] / "pyproject.toml").read_text()
    assert f'"COBY=={doctor.supported_coby()}"' in text


def test_repair_script_is_seeded_and_single_threaded():
    script = prepare.REPAIR_SCRIPT.format(seed=11)
    compile(script, "repair_pdbfixer.py", "exec")
    assert "random.seed(11)" in script and "addMissingAtoms(seed=11)" in script
    assert '"Threads", "1"' in script and '"DeterministicForces", "true"' in script
