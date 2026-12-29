"""Ligand parameters: the CGenFF translation, the place for quantum chemistry, and how they get into the systems.

The programs that assign parameters (antechamber, CGenFF) and RDKit are not used here."""

import json
import sys
import types
from pathlib import Path

import pytest

from mdbuddy.atomistic import amber, build, charmm, engines, ligands, prepare
from mdbuddy.atomistic.references import for_spec
from mdbuddy.pipeline import BuildError
from test_atomistic import atom, make, problems

SCRIPTS = Path(ligands.__file__).parent / "scripts"
sys.path.insert(0, str(SCRIPTS))
import cgenff  # noqa: E402
import charmm_convert  # noqa: E402
import ligand as gaff  # noqa: E402
import ligand_common  # noqa: E402

BNZ = {"resname": "BNZ", "smiles": "c1ccccc1", "charge": 0}
CHARMM = {"protein": "charmm36m"}

# --- spec -------------------------------------------------------------------------------------


def test_the_ligand_force_field_follows_the_protein():
    assert make().ff["ligand"] == "gaff2" and make(forcefield=CHARMM).ff["ligand"] == "cgenff"
    s = make(forcefield=CHARMM, ligands=[{**BNZ, "cgenff": "BNZ.str"}])
    assert s.notes() == []
    assert "no CGenFF stream file" in make(forcefield=CHARMM, ligands=[BNZ]).notes()[0]


@pytest.mark.parametrize("ligand, forcefield, text", [
    ({"cgenff": "BNZ.str"}, {}, "CGenFF belongs with charmm36m"),
    ({"cgenff": 3}, CHARMM, "should be the stream file"),
    ({"qm": "q.txt"}, {}, "should name result files"),
    ({"qm": {}}, {}, "should name result files"),
    ({"qm": {"charge": "q.txt"}}, {}, "did you mean 'ligands[0].qm.charges'"),
    ({"cgenf": "BNZ.str"}, CHARMM, "did you mean 'ligands[0].cgenff'"),
])
def test_ligand_mistakes_are_explained(ligand, forcefield, text):
    assert text in problems(ligands=[{**BNZ, **ligand}], forcefield=forcefield)


def test_citations_follow_the_ligand_force_field():
    cx = prepare.Complex()
    cited = lambda **kw: "\n".join(for_spec(make(**kw), cx))
    a, c = cited(ligands=[BNZ]), cited(forcefield=CHARMM, ligands=[{**BNZ, "cgenff": "x.str"}])
    assert "AM1-BCC" in a and "CGenFF" not in a and "CGenFF" in c and "AM1-BCC" not in c
    assert "AM1-BCC" not in cited(ligands=[{**BNZ, "qm": {"charges": "q.txt"}}])


def test_citations_of_lipids_and_nucleic_acids_follow_the_family():
    """CHARMM systems used to cite AMBER's Lipid21, OL21 and OL3."""
    cx = prepare.Complex([[atom("P", "DA", "A", 1)], [atom("P", "U", "B", 1)]])
    cited = lambda **kw: "\n".join(for_spec(make(system="membrane", **kw), cx))
    amber_refs, plain = cited(), cited(forcefield=CHARMM)
    mixed = cited(forcefield=CHARMM, membrane={"upper": {"PSM": 1, "CHL1": 1}, "lower": {"POPC": 1}})
    assert all(t in amber_refs for t in ("Lipid21", "acs.jctc.1c00697", "ct200162x")) and "jp101759q" not in amber_refs
    assert all(t in plain for t in ("jp101759q", "ct200723y", "jcc.21777"))
    assert not any(t in plain for t in ("Lipid21", "acs.jctc.1c00697", "ct200162x", "jp207925m", "bpj.2014"))
    assert "jp207925m" in mixed and "bpj.2014.05.034" in mixed


# --- terms ------------------------------------------------------------------------------------

def ring(n):
    return [tuple(sorted((i, (i + 1) % n))) for i in range(n)]


def test_terms_of_benzene_and_of_small_rings():
    benzene = ligand_common.terms(12, ring(6) + [(i, i + 6) for i in range(6)])
    assert {k: len(v) for k, v in benzene.items()} == {"bond": 12, "angle": 18, "dihedral": 24, "pair": 21}
    three, five = ligand_common.terms(3, ring(3)), ligand_common.terms(5, ring(5))
    assert not three["dihedral"] and not three["pair"]
    assert len(five["dihedral"]) == 5 and not five["pair"]  # the ends are also two bonds apart, the other way round


# --- CGenFF -----------------------------------------------------------------------------------

PORT = """\
[ defaults ]
1 2 yes 1.0 1.0
[ atomtypes ]
CG331  6 12.011 0.0 A 0.365 0.326
CG1N1  6 12.011 0.0 A 0.334 0.753
CG2R61 6 12.011 0.0 A 0.355 0.293
NG1T1  7 14.007 0.0 A 0.318 0.753
HGA3   1  1.008 0.0 A 0.238 0.100
CLGR1 17 35.453 0.0 A 0.331 0.962
LPH    1  0.000 0.0 A 0.0 0.0
[ bondtypes ]
CG331 HGA3  1 0.1111 269449.6
CG331 CG1N1 1 0.1470 334720.0
CG1N1 NG1T1 1 0.1160 881150.4
CG331 CLGR1 1 0.1776 184096.0
[ angletypes ]
HGA3 CG331 HGA3  5 108.4 297.064 0.1802 4518.72
HGA3 CG331 CG1N1 5 110.5 400.0 0.0 0.0
HGA3 CG331 CLGR1 5 107.0 400.0 0.0 0.0
CG331 CG1N1 NG1T1 5 180.0 175.0 0.0 0.0
"""


@pytest.fixture
def port(tmp_path):
    folder = tmp_path / "charmm36-jul2022.ff"
    folder.mkdir()
    (folder / "forcefield.itp").write_text('#include "ff.itp"\n')
    (folder / "ff.itp").write_text(PORT)
    (folder / "forcefield.doc").write_text("CHARMM36 and CGenFF 4.6\n")
    return folder


def stream(atoms, bonds, extra="", parameters="", name="LIG", version="4.6"):
    return (f"* For use with CGenFF version {version}\n*\n\nread rtf card append\n* t\n*\n36 1\n\n"
            f"RESI {name} 0.000 ! param penalty= 1.0 ; charge penalty= 12.5\nGROUP            ! CHARGE   CH_PENALTY\n"
            + "".join(f"ATOM {n:<6} {t:<6} {q:6.3f} ! {p:8.3f}\n" for n, t, q, p in atoms)
            + "".join(f"BOND {a} {b}\n" for a, b in bonds) + extra
            + "\nEND\n\nread param card flex append\n* t\n*\n\n" + parameters + "\nEND\nRETURN\n")


ACN = [("C1", "CG331", -0.17, 0), ("C2", "CG1N1", 0.36, 12.5), ("N3", "NG1T1", -0.46, 0),
       ("H1", "HGA3", 0.09, 0), ("H2", "HGA3", 0.09, 0), ("H3", "HGA3", 0.09, 0)]
ACN_BONDS = [("C1", "C2"), ("C2", "N3"), ("C1", "H1"), ("C1", "H2"), ("C1", "H3")]
MCL = [("C1", "CG331", -0.10, 0), ("CL", "CLGR1", -0.22, 0), ("H1", "HGA3", 0.09, 0), ("H2", "HGA3", 0.09, 0),
       ("H3", "HGA3", 0.09, 0), ("LP1", "LPH", 0.05, 0)]
MCL_BONDS = [("C1", "CL"), ("C1", "H1"), ("C1", "H2"), ("C1", "H3")]


@pytest.fixture
def convert(port, tmp_path, monkeypatch):
    """Runs the translation in a folder with the molecule as ligand_mol2.py describes it; returns the topology by section."""
    monkeypatch.chdir(tmp_path)

    def run(text, atoms, bonds, engines=("gromacs", "amber", "openmm"), charge=0, **extra):
        real = [a for a in atoms if a[1] != "LPH"]
        at = {a[0]: i for i, a in enumerate(real)}
        number = {"C": 6, "N": 7, "H": 1, "CL": 17}
        symbols = ["CL" if a[0] == "CL" else a[0][0] for a in real]
        json.dump({"names": list(at), "elements": [number[s] for s in symbols], "symbols": symbols, "smiles": "x", "notes": [],
                   "bonds": sorted(sorted((at[a], at[b])) for a, b in bonds),
                   "copies": [[[1.0 * i, 0.5 * i * i, 0.0] for i in range(len(real))]]}, open("LIG_molecule.json", "w"))
        Path("LIG.str").write_text(text)
        cgenff.main({"resname": "LIG", "charge": charge, "stream": "LIG.str", "port": str(port), "port_name": port.name,
                     "engines": list(engines), **extra})
        itp, out = Path("LIG.itp").read_text(), {}
        for part in itp.split("\n[ ")[1:]:
            title, rows = part.split(" ]\n", 1)
            out.setdefault(title, []).extend(r.split(";")[0].split() for r in rows.splitlines() if r.split(";")[0].strip()
                                             and not r.startswith("#"))
        return out, json.loads(Path("LIG_result.json").read_text())
    return run


def test_cgenff_nitrile_has_no_torsion_along_the_line(convert):
    """CHARMM defines no dihedral across a linear angle, so its absence is no missing parameter."""
    top, result = convert(stream(ACN, ACN_BONDS), ACN, ACN_BONDS)
    assert "dihedrals" not in top and len(top["bonds"]) == 5 and len(top["angles"]) == 7
    assert len(top["pairs"]) == 3  # H to N, three bonds apart: CHARMM keeps these
    assert all(len(r) == 3 for r in top["bonds"])  # everything is in the port, so no numbers here
    assert result["highest_charge_penalty"] == 12.5 and "need a check: charge of C2: 12.5" in result["notes"][0]
    assert [r[0] for r in top["position_restraints"]] == ["1", "2", "3"]


def test_cgenff_parameters_of_the_stream_file_are_converted(convert):
    text = stream(ACN, ACN_BONDS, parameters="BONDS\nCG331 CG1N1 400.00 1.4700 ! LIG , from x, penalty= 60\n\n"
                                             "ANGLES\nHGA3 CG331 HGA3 35.50 108.40 5.40 1.80200 ! y, penalty= 4\n\n"
                                             "DIHEDRALS\nHGA3 CG331 CG1N1 NG1T1 0.5000 3 0.00 ! z, penalty= 70\n")
    top, result = convert(text, ACN, ACN_BONDS)
    bond = next(r for r in top["bonds"] if r[:2] == ["1", "2"])
    assert [float(v) for v in bond[3:]] == pytest.approx([0.147, 400 * 2 * 418.4])
    angle = next(r for r in top["angles"] if len(r) > 4)
    assert [float(v) for v in angle[4:]] == pytest.approx([108.4, 35.5 * 2 * 4.184, 0.1802, 5.4 * 2 * 418.4])
    assert len(top["dihedrals"]) == 3 and float(top["dihedrals"][0][6]) == pytest.approx(2.092)  # given, so it is used
    assert result["highest_penalty"] == 70 and any("refinement with quantum chemistry" in n for n in result["notes"])
    request = json.loads(Path("qm/request.json").read_text())
    assert [b["penalty"] for b in request["borrowed_parameters"]] == [70, 60, 4]
    assert request["borrowed_parameters"][0]["atoms"][0] in (["H1", "C1", "C2", "N3"], ["N3", "C2", "C1", "H1"])
    assert Path("qm/LIG.xyz").read_text().splitlines()[0] == "6"


def test_cgenff_halogen_lone_pair(convert, capsys):
    text = stream(MCL, MCL_BONDS, "LONEPAIR COLI LP1 CL C1 DIST 1.6400 SCAL 0.0\n")
    top, result = convert(text, MCL, MCL_BONDS, engines=("gromacs", "openmm"))
    site = top["virtual_sites2"][0]
    assert site[:4] == ["6", "2", "1", "1"] and float(site[4]) == pytest.approx(-0.164 / 0.1776)  # beyond Cl, away from C
    assert top["exclusions"] == [["6", "1", "2", "3", "4", "5"]]  # what the halogen itself excludes
    assert len(top["atoms"]) == 6 and result["lone_pairs"] == 1 and len(top["position_restraints"]) == 2
    carbon, chlorine, lone = (json.loads(Path("LIG_coordinates.json").read_text())["copies"][0][i] for i in (0, 1, 5))
    assert sum((a - b) * (c - b) for a, b, c in zip(carbon, chlorine, lone)) < 0
    with pytest.raises(SystemExit):
        convert(text, MCL, MCL_BONDS)
    assert "leave amber out of simulation.engines" in capsys.readouterr().out


@pytest.mark.parametrize("change, text", [
    (dict(charge=1), "add up to +0.000, but the spec says +1"),
    (dict(text=stream([(n, t.replace("CG1N1", "CG9X"), q, p) for n, t, q, p in ACN], ACN_BONDS)), "has no atom type CG9X"),
    (dict(text=stream([(n, t.replace("CG1N1", "CG2R61"), q, p) for n, t, q, p in ACN], ACN_BONDS)), "has parameters for:"),
    (dict(text=stream([(n, t.replace("CG1N1", "NG1T1"), q, p) for n, t, q, p in ACN], ACN_BONDS)), "do not fit for C2 (NG1T1)"),
    (dict(text=stream(ACN, ACN_BONDS, parameters="NONBONDED\nCG331 0.0 -0.1 2.0\n")), "changes nonbonded"),
    (dict(text=stream(ACN, ACN_BONDS, parameters="BONDS\nCG331 CG1N1 400 1.47\nCG1N1 CG331 300 1.47\n")), "two different parameters"),
    (dict(text="* no residue\n"), "has no residue"),
    (dict(qm_parameters="unused.prm"), "fit no atoms of the ligand"),
])
def test_cgenff_stops_when_something_does_not_fit(convert, capsys, tmp_path, change, text):
    (tmp_path / "unused.prm").write_text("BONDS\nCG331 CLGR1 200.0 1.7\nEND\n")
    change = {"text": stream(ACN, ACN_BONDS), **change}
    with pytest.raises(SystemExit):
        convert(change.pop("text"), ACN, ACN_BONDS, **change)
    assert text in capsys.readouterr().out


def test_cgenff_versions_are_compared(convert):
    _, result = convert(stream(ACN, ACN_BONDS, version="4.4"), ACN, ACN_BONDS)
    assert any("stream file is for CGenFF 4.4, charmm36-jul2022.ff has CGenFF 4.6" in n for n in result["notes"])


def test_quantum_chemistry_replaces_cgenff(convert, tmp_path):
    (tmp_path / "fit.prm").write_text("* fitted\n*\nBONDS\nCG1N1 CG331 410.0 1.4600\nEND\n")
    (tmp_path / "q.txt").write_text("# RESP\nN3 -0.50\nC1 -0.13\nC2 0.36\nH1 0.09\nH2 0.09\nH3 0.09\n")
    text = stream(ACN, ACN_BONDS, parameters="BONDS\nCG331 CG1N1 400.00 1.4700 ! LIG , from x, penalty= 60\n")
    top, result = convert(text, ACN, ACN_BONDS, qm_parameters="fit.prm", qm_charges="q.txt")
    assert float(next(r for r in top["bonds"] if r[:2] == ["1", "2"])[3]) == pytest.approx(0.146)
    assert [float(r[6]) for r in top["atoms"]][:3] == [-0.13, 0.36, -0.50]
    assert result["highest_penalty"] == 0 and result["highest_charge_penalty"] == 0


# --- quantum chemistry ------------------------------------------------------------------------

def test_charges_are_read_by_atom_name(tmp_path, capsys):
    mol2 = tmp_path / "q.mol2"
    mol2.write_text("@<TRIPOS>MOLECULE\nx\n@<TRIPOS>ATOM\n1 H1 0 0 0 H 1 X 0.4995\n2 F1 0 0 0 F 1 X -0.5005\n@<TRIPOS>BOND\n1 1 2 1\n")
    assert ligand_common.read_charges(mol2, ["F1", "H1"], 0, "X") == [pytest.approx(-0.4995), 0.4995]  # adds up exactly
    for text, message in (("F1 -0.5\n", "missing: H1"), ("F1 -0.5\nH1 0.4\n", "add up to -0.100"), ("F1\n", "one atom name and one"),
                          ("F1 -0.5\nF1 0.5\n", "twice"), ("F1 a\nH1 b\n", "not a number")):
        (tmp_path / "q.txt").write_text(text)
        with pytest.raises(SystemExit):
            ligand_common.read_charges(tmp_path / "q.txt", ["F1", "H1"], 0, "X")
        assert message in capsys.readouterr().out


def test_frcmod_is_read_by_columns(tmp_path):
    f = tmp_path / "x.frcmod"
    f.write_text("remark\nMASS\nxx 12.0\n\nBOND\nc -n3  300.0  1.4\n\nANGLE\n\nDIHE\nca-ca-cg-n1   1    0.1  180.0  2.0\n\n"
                 "IMPROPER\nca-ca-ca-ha         1.1   180.0  2.0\n\nNONBON\n  xx 1.0 0.1\n")
    assert [(k, t) for k, t, _ in gaff.read_frcmod(f)] == [
        ("bond", ("c", "n3")), ("dihedral", ("ca", "ca", "cg", "n1")), ("improper", ("ca", "ca", "ca", "ha"))]
    assert gaff.same("improper", ("ca", "ca", "ca", "ha"), ("ha", "ca", "ca", "ca"))
    assert gaff.same("improper", ("X", "o", "c", "o"), ("ca", "o", "c", "o"))
    assert not gaff.same("improper", ("ca", "ca", "ha", "ca"), ("ha", "ca", "ca", "ca"))
    assert gaff.same("dihedral", ("X", "ca", "cg", "X"), ("n1", "cg", "ca", "ca"))


def test_shared_atom_types_are_reported():
    a = {"resname": "A", "qm_terms": [["dihedral", "ca-ca-cg-n1"]], "terms": {"dihedral": ["ca-ca-cg-n1"]}, "notes": []}
    b = {"resname": "B", "qm_terms": [], "terms": {"dihedral": ["ca-ca-cg-n1"]}, "notes": []}
    ligands._shared_types([a, b])
    assert not a["notes"] and "fitted for A also apply here" in b["notes"][0]


# --- in the build -----------------------------------------------------------------------------

def test_build_checks_the_ligand_files_first(tmp_path):
    s = make(forcefield=CHARMM, ligands=[{**BNZ, "cgenff": "BNZ.str", "qm": {"charges": "q.txt"}}])
    s.source_path = tmp_path / "s.yaml"
    with pytest.raises(BuildError, match="do not exist.*BNZ.str.*q.txt"):
        build.build(s, log=lambda m: None)
    # --force empties the build folder, so a stream file that was saved there must stop it
    out = tmp_path / "t"
    out.mkdir()
    (out / "BNZ.str").write_text("x")
    s = make(forcefield=CHARMM, ligands=[{**BNZ, "cgenff": "t/BNZ.str"}])
    s.source_path = tmp_path / "s.yaml"
    with pytest.raises(BuildError, match="contains files that the build needs"):
        build.build(s, force=True, log=lambda m: None)
    assert (out / "BNZ.str").exists()


def test_without_a_stream_file_the_build_explains_what_to_do(tmp_path, monkeypatch):
    monkeypatch.setattr(ligands, "run_script", lambda *a, **k: None)
    monkeypatch.setattr(ligands.tools, "cgenff", lambda: None)
    monkeypatch.setattr(charmm, "find_forcefield", lambda spec: tmp_path / "charmm36-jul2022.ff")
    cx = prepare.Complex(ligands=[[atom("C1", "BNZ", "A", 1)], [atom("C1", "TOL", "A", 2)]])
    s = make(forcefield=CHARMM, ligands=[BNZ, {**BNZ, "resname": "TOL"}])
    with pytest.raises(ligands.LigandError) as exc:
        ligands.parameters(s, cx, tmp_path / "lig", None, None)
    assert "missing for BNZ, TOL" in str(exc.value) and "TOL.mol2" in str(exc.value) and "cgenff: BNZ.str" in str(exc.value)


def test_ligands_and_crystal_waters_go_behind_the_ions(tmp_path):
    work, folder = tmp_path / "w", tmp_path / "lig"
    (folder / "BNZ").mkdir(parents=True)
    work.mkdir()
    row = lambda n, res, name, i: f"{n:>5}{res:<5}{name:>5}{i:>5}{1.0:8.3f}{1.0:8.3f}{1.0:8.3f}"
    (work / "dry.gro").write_text("\n".join(["t", "3", row(1, "ALA", "CA", 1), row(2, "GLY", "CA", 2), row(3, "SOD", "SOD", 3),
                                             "   5 5 5"]) + "\n")
    (work / "topol.top").write_text('#include "charmm36.ff/forcefield.itp"\n#include "charmm36.ff/tip3p.itp"\n[ system ]\nx\n\n'
                                    "[ molecules ]\n; c\nProtein_chain_A 1\nIon_chain_Z 1\n")
    (folder / "BNZ" / "BNZ.itp").write_text("x\n")
    (folder / "BNZ" / "BNZ_coordinates.json").write_text(json.dumps({"names": ["C1", "H1"], "copies": [
        [[10.0, 0, 0], [11.0, 0, 0]], [[20.0, 0, 0], [21.0, 0, 0]]]}))
    cx = prepare.Complex([[atom("CA", "ALA", "A", 1), atom("CA", "GLY", "A", 2)]],
                         [[atom("C1", "BNZ", "A", 7)], [atom("C1", "BNZ", "A", 8)]], [atom("NA", "NA", "A", 9)],
                         [atom("O", "HOH", "A", 10, 30.0)])
    charmm._add_molecules(cx.ligands, cx.waters, work, folder, 3)
    rows = (work / "dry.gro").read_text().splitlines()
    assert rows[1] == "10" == rows[-2][15:20].strip()
    assert [l[:10].split()[0] for l in rows[2:-1]] == ["1ALA", "2GLY", "3SOD", "4BNZ", "4BNZ", "5BNZ", "5BNZ"] + ["6SOL"] * 3
    assert [l[20:28].strip() for l in (rows[5], rows[7], rows[9])] == ["1.000", "2.000", "3.000"]
    text = (work / "topol.top").read_text()
    assert text.index('"BNZ.itp"') < text.index("tip3p.itp")
    assert [l.split() for l in text.split("#mols\n")[1].splitlines()] == [
        ["Protein_chain_A", "1"], ["Ion_chain_Z", "1"], ["BNZ", "1"], ["BNZ", "1"], ["SOL", "1"]]
    # residues.csv has to count in the same order
    assert [r["resname"] for r in amber.numbered(cx, ions_first=True)[1]] == ["ALA", "GLY", "NA", "BNZ", "BNZ"]
    assert [r["resname"] for r in amber.numbered(cx)[1]] == ["ALA", "GLY", "BNZ", "BNZ", "NA"]


def test_the_fitted_frcmod_is_loaded_last(tmp_path):
    (tmp_path / "lig" / "BNZ").mkdir(parents=True)
    (tmp_path / "lig" / "BNZ" / "BNZ_qm_parameters.frcmod").write_text("x\n")
    work = tmp_path / "w"
    work.mkdir()
    cx = prepare.Complex([[atom("CA", "ALA", "A", 1)]], [[atom("C1", "BNZ", "A", 7)], [atom("C1", "BNZ", "A", 8)]])
    lines, units = amber.solute_lines(cx, [], [], work, tmp_path / "lig")
    assert lines[:2] == ["loadamberparams ../lig/BNZ/BNZ.frcmod", "loadamberparams ../lig/BNZ/BNZ_qm_parameters.frcmod"]
    assert sum("loadamberparams" in l for l in lines) == 2 and units == ["polymer", "L1", "L2"]


# --- CHARMM systems in general (faults that the first ligand builds uncovered) ----------------

def test_the_order_of_an_improper_counts():
    """ParmEd sorts the atom types of an improper, and gives glycine the parameter of another one."""
    text = ("[ dihedraltypes ]\nNH1 O CT2 C 2 0.0 167.36\nO X X C 2 0.0 1004.16\nX CT1 CT1 X 9 0.0 0.8 3\n[ moleculetype ]\nP 3\n"
            "[ atoms ]\n1 C 1 GLY C 1 0.5 12.0\n2 CT2 1 GLY CA 2 0.0 12.0\n3 NH1 2 ALA N 3 0.0 14.0\n4 O 1 GLY O 4 -0.5 16.0\n"
            "[ dihedrals ]\n1 2 3 4 2 ; improper\n3 4 2 1 2\n1 2 3 4 9\n1 2 3 4 2 0.0 5.0\n")
    rows = charmm_convert.explicit_impropers(text).split("[ dihedrals ]\n")[1].splitlines()
    assert rows == ["1 2 3 4 2 0.0 1004.16", "3 4 2 1 2 0.0 167.36", "1 2 3 4 9", "1 2 3 4 2 0.0 5.0"]


def test_chain_ends_are_chosen_by_name():
    menu = lambda *names: {n: str(i) for i, n in enumerate(names)}
    assert charmm._terminus("start", "MET", menu("MET1", "NH3+", "NH2", "5TER", "None")) == "1"
    assert charmm._terminus("start", "GLY", menu("NH3+", "GLY-NH3+", "None")) == "1"
    assert charmm._terminus("start", "PRO", menu("PRO-NH2+", "NH3+")) == "0"
    assert charmm._terminus("end", "LYS", menu("COOH", "COO-", "3TER")) == "1"
    assert charmm._terminus("start", "DA", menu("NH3+", "5TER")) == "1" and charmm._terminus("end", "U", menu("COO-", "3TER")) == "1"
    assert charmm._terminus("start", "ACE", menu("NH3+", "None")) == "1" and charmm._terminus("end", "LIG", {}) == "0"


def test_restraints_of_a_single_chain_can_be_scaled(tmp_path):
    """The topology of one chain includes posre.itp itself; the plain file must not replace the one with our constants."""
    work = tmp_path / "build"
    (work / "charmm36.ff").mkdir(parents=True)
    (work / "topol.top").write_text('[ moleculetype ]\nP 3\n[ atoms ]\n1 NH1 1 ALA N 1 0.0 14.0\n2 CT3 1 ALA CB 2 0.0 12.0\n[ bonds ]\n1 2 1\n'
                                    '#ifdef POSRES\n#include "posre.itp"\n#endif\n#include "BNZ.itp"\n[ system ]\nx\n')
    (work / "posre.itp").write_text("[ position_restraints ]\n1 1 1000 1000 1000\n2 1 1000 1000 1000\n")
    (work / "BNZ.itp").write_text("[ moleculetype ]\nBNZ 3\n")
    (work / "system.gro").write_text("x\n0\n1 1 1\n")
    (work / "index.ndx").write_text("[ SOLU ]\n1 2\n")
    engines.write_gromacs(make(forcefield=CHARMM), tmp_path / "gromacs", "charmm", work)
    rows = [l.split() for l in (tmp_path / "gromacs" / "posre.itp").read_text().splitlines()[1:]]
    assert [r[2] for r in rows] == ["POSRES_FC_BB", "POSRES_FC_SC"] and (tmp_path / "gromacs" / "BNZ.itp").exists()


def test_an_octahedral_box_survives_the_rounding_of_a_gro_file(tmp_path, monkeypatch):
    """OpenMM refuses box vectors that are not in reduced form, and rounding can put an octahedron just outside it."""
    fake = types.ModuleType("openmm")
    fake.Vec3 = lambda *v: v
    fake.app, fake.unit = types.ModuleType("openmm.app"), types.SimpleNamespace(nanometer=1)
    for name, module in (("openmm", fake), ("openmm.app", fake.app)):
        monkeypatch.setitem(sys.modules, name, module)
    monkeypatch.delitem(sys.modules, "openmm_system", raising=False)
    import openmm_system
    gro = tmp_path / "x.gro"
    gro.write_text("x\n1\n    1ALA     CA    1   1.000000   1.000000   1.000000\n"
                   "   8.06816   7.60673   6.58762   0.00000   0.00000   2.68939   0.00000  -2.68939   3.80337\n")
    a, b, c = openmm_system._read_gro(gro)[1]
    monkeypatch.delitem(sys.modules, "openmm_system", raising=False)
    assert 2 * abs(c[1]) <= b[1] and c[1] == pytest.approx(3.80337, abs=1e-5) and (a[0], b[0]) == (8.06816, 2.68939)
