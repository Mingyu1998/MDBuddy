"""Modified residues, ligands and ions of the input structure: converted, kept or reported."""

import json

import pytest
from conftest import make_atom

from mdbuddy import ions, martinize, mdp, pipeline, prepare, spec, topology
from mdbuddy.structure import read_pdb, write_pdb


def mkspec(**kw):
    return spec.from_dict({"name": "t", "protein": {"id": "1bl8", **kw.pop("protein", {})}, **kw})


def chain_with(resname, extra=(), record="HETATM"):
    """GLY - <resname> - GLY with real peptide-bond lengths along x, then hetero groups."""
    atoms, x = [], 0.0
    side = {"MSE": ("CB", "CG", "SE", "CE"), "SEP": ("CB", "OG", "P", "O1P", "O2P", "O3P")}.get(resname, ())
    for resid, name in ((1, "GLY"), (2, resname), (3, "GLY")):
        rec = record if name == resname else "ATOM"
        for atom in ("N", "CA", "C"):
            atoms.append(make_atom(rec, atom, name, "A", resid, x, 0.0, 0.0, element=atom[0]))
            x += 1.35
        atoms.append(make_atom(rec, "O", name, "A", resid, x - 1.35, 1.2, 0.0, element="O"))
        if name == resname:
            atoms += [make_atom(rec, a, name, "A", resid, x - 3, -1.5 * (k + 1), 0.0, element=a[:2] if a == "SE" else a[0])
                      for k, a in enumerate(side)]
    return atoms + list(extra)


def cleaned(tmp_path, atoms, **protein):
    write_pdb(tmp_path / "in.pdb", atoms)
    report = prepare.prepare(mkspec(protein=protein), tmp_path / "in.pdb", tmp_path / "out.pdb")
    return report, read_pdb(tmp_path / "out.pdb")[0]


@pytest.mark.parametrize("record", ["HETATM", "ATOM"])
def test_selenomethionine_becomes_methionine(tmp_path, record):
    report, atoms = cleaned(tmp_path, chain_with("MSE", record=record))
    met = [a for a in atoms if a.resid == 2]
    assert {a.resname for a in met} == {"MET"} and {a.record for a in met} == {"ATOM"}
    assert {a.name for a in met} == {"N", "CA", "C", "O", "CB", "CG", "SD", "CE"}
    assert next(a for a in met if a.name == "SD").element == "S"
    assert report["converted_residues"] == {"MSE -> MET": 1}
    assert report["gaps"] == [] and report["incomplete_residues"] == []


def test_other_modified_residues_are_reported_not_called_a_missing_loop(tmp_path):
    report, atoms = cleaned(tmp_path, chain_with("SEP"))
    assert [a.resid for a in atoms if a.name == "CA"] == [1, 3]
    assert report["removed_modified_residues"] == [{"chain": "A", "resid": 2, "resname": "SEP", "parent": "SER"}]
    assert report["gaps"][0]["removed_modified_residues"] == ["SEP2"]
    logs = []
    pipeline.log_removed(report, mkspec(), logs.append)
    assert any("SEP" in l and "convert_residues: {SEP: SER}" in l for l in logs)


def test_convert_residues_is_opt_in(tmp_path):
    report, atoms = cleaned(tmp_path, chain_with("SEP"), convert_residues={"SEP": "SER"})
    assert {a.name for a in atoms if a.resid == 2} == {"N", "CA", "C", "O", "CB", "OG"}  # phosphate gone
    assert report["gaps"] == [] and report["converted_residues"] == {"SEP -> SER": 1}
    with pytest.raises(spec.SpecError, match="convert_residues"):
        mkspec(protein={"convert_residues": {"SEP": "XYZ"}})


def test_removed_ligands_and_ions_are_listed(tmp_path):
    lig = [make_atom("HETATM", "K", "K", "A", 401 + i, 30.0 + 5 * i, 0, 0, element="K") for i in range(3)]
    # a free amino acid is a ligand, not part of the chain
    lig += [make_atom("HETATM", n, "ASP", "A", 500, 60.0 + i, 0, 0, element=n[0]) for i, n in enumerate(("N", "CA", "C"))]
    report, _ = cleaned(tmp_path, chain_with("MSE", lig))
    assert report["removed_hetero_groups"] == [{"resname": "K", "count": 3, "chains": ["A"]},
                                               {"resname": "ASP", "count": 1, "chains": ["A"]}]
    assert report["removed_modified_residues"] == []
    logs = []
    pipeline.log_removed(report, mkspec(), logs.append)
    text = "\n".join(logs)
    assert "3 x K (chain A)" in text and "keep_hetatm: [K]" in text and "1 x MSE -> MET" in text


def test_ions_without_a_martini_bead_are_refused(tmp_path):
    with pytest.raises(prepare.PrepareError, match="no bead for ZN"):
        cleaned(tmp_path, chain_with("MSE"), keep_hetatm=["ZN"])
    write_pdb(tmp_path / "in.pdb", chain_with("MSE"))
    s = mkspec(protein={"keep_hetatm": ["BR"]}, coarse_grain={"forcefield": "martini22"})
    with pytest.raises(prepare.PrepareError, match="no bead for BR"):
        prepare.prepare(s, tmp_path / "in.pdb", tmp_path / "out.pdb")


def test_kept_name_that_is_not_there_is_reported(tmp_path):
    report, _ = cleaned(tmp_path, chain_with("MSE"), keep_hetatm=["CA"])  # calcium, not C-alpha
    assert report["keep_hetatm_not_found"] == ["CA"]


def test_ion_models_match_the_force_fields():
    assert set(ions.MODELS["martini3"]) >= {"NA", "K", "CL", "CA"} <= set(ions.MODELS["martini2"]) | {"BR", "IOD"}
    text = ions.itp([make_atom("HETATM", "K", "K", "A", 1, 0, 0, 0)], "martini3")
    assert "K_BOUND 1" in text and "1 TQ5 1 K K 1 1.0" in text and "#ifdef POSRES" in text


def test_repair_puts_kept_groups_back_in_place(tmp_path):
    """PDBFixer never sees the hetero groups; they return unchanged, in the original order."""
    ion = make_atom("HETATM", "K", "K", "A", 401, 9, 9, 9, element="K")
    atoms = chain_with("MSE")
    atoms = [a for a in atoms if a.resid == 1] + [ion] + [a for a in atoms if a.resid == 3]
    write_pdb(tmp_path / "raw.pdb", atoms)

    class Lock:
        def run(self, entry, cmd, cwd, log_name):
            seen, header = read_pdb(cwd / cmd[2])
            assert not any(a.record == "HETATM" for a in seen)
            write_pdb(cwd / cmd[3], seen + [make_atom("ATOM", "OXT", "GLY", "A", 3, 1, 1, 1, element="O")])

    prepare.repair_with_pdbfixer(Lock(), {}, tmp_path / "raw.pdb", tmp_path / "fixed.pdb", 1)
    out = read_pdb(tmp_path / "fixed.pdb")[0]
    assert list(dict.fromkeys(a.resid for a in out)) == [1, 401, 3] and out[-1].name == "OXT"


def test_kept_ions_reach_the_topology(tmp_path, opm_pdb, fake_tools):
    atoms, header = read_pdb(opm_pdb)
    atoms += [make_atom("HETATM", "K", "K", "I", 1 + i, 5.0, 0.0, 4.0 * i, element="K") for i in range(2)]
    write_pdb(opm_pdb, atoms, header=[h for h in header if h.startswith("REMARK")])
    s = spec.from_dict({"name": "toy", "coarse_grain": {"dssp": "none"}, "protein": {
        "source": "file", "path": str(opm_pdb), "orientation": "opm", "keep_hetatm": ["K"]}},
        source_path=tmp_path / "toy.yaml")
    logs = []
    out = pipeline.build(s, log=logs.append)["output_dir"]
    assert "-merge A,B " in (out / "02_cg" / "args.txt").read_text() + " "  # the ions' chain is not passed on
    assert " K " not in (out / "02_cg" / "protein_clean.pdb").read_text()
    top = topology.parse(out / "gromacs" / "topol.top")
    assert top.molecules[:2] == [("protein_0", 1), ("K_BOUND", 2)]
    assert top.moleculetypes["K_BOUND"].charge == 1
    prot = (out / "gromacs" / "index.ndx").read_text().split("[ Protein ]")[1].split("[")[0].split()
    lock = json.loads((out / "mdbuddy.lock.json").read_text())
    assert len(prot) == 7 + 2 and "gromacs/toppar/bound_ions.itp" in lock["stages"][4]["outputs"]
    assert any("sodium bead" in l for l in logs)


# --- pair list ------------------------------------------------------------------------------

def keys(text):
    return {l.split("=")[0].strip(): l.split("=")[1].split(";")[0].strip() for l in text.splitlines()
            if "=" in l and not l.startswith(";")}


def test_md_stages_use_a_fixed_pair_list():
    s = mkspec()
    for st in mdp.stages(s):
        k = keys(mdp.render(st, s, True))
        if st.integrator == "steep":
            assert k["verlet-buffer-tolerance"] == "0.005" and "rlist" not in k
        else:
            assert (k["verlet-buffer-tolerance"], k["rlist"], k["nstlist"]) == ("-1", "1.35", "20")
        assert "nstpcouple" not in k  # the allowed interval differs between GROMACS versions


def test_pair_list_is_never_older_than_its_buffer_allows():
    s = mkspec(simulation={"timestep_fs": 30, "output_ps": 300})
    st = mdp.stages(s)[-1]
    k = keys(mdp.render(st, s, True))
    assert int(k["nstlist"]) * float(k["dt"]) <= mdp.LIST_LIFETIME + 1e-9


def test_automatic_pair_list_is_available():
    s = mkspec(simulation={"pair_list": "auto"})
    k = keys(mdp.render(mdp.stages(s)[-1], s, True))
    assert k["verlet-buffer-tolerance"] == "0.005" and "rlist" not in k
    with pytest.raises(spec.SpecError, match="pair_list"):
        mkspec(simulation={"pair_list": "fast"})
