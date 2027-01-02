"""All-atom builder: the decisions it takes. The real tools are used in CI, not here."""

import json
import math

import pytest
import yaml

from mdbuddy import cli
from mdbuddy.atomistic import amber, build, charmm, chemistry, engines, prepare, spec as aa_spec
from mdbuddy.atomistic.prepare import Complex
from mdbuddy.prepare import HEAVY_ATOMS
from mdbuddy.spec import SpecError
from mdbuddy.structure import Atom, read_pdb


def atom(name, resname, chain, resid, x=0.0, y=0.0, z=0.0, record="ATOM", element=None):
    return Atom(record, 0, name, "", resname, chain, resid, "", x, y, z, element=element or name[0])


def residue(resname, chain, resid, x0, record="ATOM", names=None):
    """A residue whose C lies 1.3 A from the N of the residue that starts 3.8 A further along x."""
    place = {"N": 0.0, "CA": 1.2, "C": 2.5, "O": 2.6}
    names = names or ("N", "CA", "C", "O") + HEAVY_ATOMS.get(resname, ())
    return [atom(n, resname, chain, resid, x0 + place.get(n, 1.2), 0.0 if n in ("N", "CA", "C") else 1.5 + 1.3 * i, 0.0, record)
            for i, n in enumerate(names)]


def make(**kw):
    d = {"mdbuddy_atomistic": 1, "name": "t", "structure": {"source": "file", "path": "in.pdb"}}
    for k, v in kw.items():
        if isinstance(v, dict) and isinstance(d.get(k), dict):
            d[k] = {**d[k], **v}
        else:
            d[k] = v
    return aa_spec.from_dict(d)


def problems(**kw):
    with pytest.raises(SpecError) as exc:
        make(**kw)
    return "\n".join(exc.value.problems)


def write(path, atoms, header=()):
    path.write_text("\n".join([*header, *(a.to_pdb_line(i) for i, a in enumerate(atoms, 1)), "END"]) + "\n")
    return path


# --- spec -------------------------------------------------------------------------------------

def test_defaults_pair_force_field_and_water():
    assert (make().ff["protein"], make().ff["water"]) == ("ff19SB", "opc")
    assert make(forcefield={"protein": "ff14SB"}).ff["water"] == "tip3p"
    membrane = make(system="membrane")
    assert (membrane.ff["protein"], membrane.ff["water"]) == ("ff14SB", "tip3p")  # what Lipid21 was made with
    assert membrane.leaflets == {"upper": {"POPC": 1}, "lower": {"POPC": 1}} and membrane.solvent["shape"] == "rectangular"
    assert make(forcefield={"protein": "charmm36m"}).family == "charmm"


def test_unusual_pairs_are_allowed_but_noted():
    assert make().notes() == []
    assert "developed with opc" in make(forcefield={"water": "tip3p"}).notes()[0]
    assert any("mass" in n for n in make(simulation={"timestep_fs": 4}).notes())


def test_template_is_valid():
    aa_spec.from_dict(yaml.safe_load(aa_spec.TEMPLATE.format(name="x", pdb_id="1aki")))


@pytest.mark.parametrize("change, text", [
    ({"forcefield": {"protein": "charmm36m", "water": "opc"}}, "cannot be used with charmm36m"),
    ({"forcefield": {"protein": "ff99"}}, "forcefield.protein: 'ff99' is not one of"),
    ({"forcefield": {"protein": "charmm36m", "ligand": "gaff2"}}, "CHARMM36m uses cgenff"),
    ({"forcefield": {"ligand": "cgenff"}}, "AMBER force fields use gaff2 or gaff"),
    ({"forcefield": {"protein": "charmm36m"}, "system": "membrane", "membrane": {"lipids": {"AHPC": 1}}},
     "CHARMM36 (with its GROMACS port) cannot build 'AHPC'"),
    ({"forcefield": {"protein": "charmm36m"}, "system": "membrane", "membrane": {"lipids": {"PLPC": 1}}},
     "It is in Lipid21, not in this port"),
    ({"structure": {"mutations": ["L99A"]}}, "CHAIN:OLD+NUMBER+NEW"),
    ({"structure": {"mutations": ["A:L99L"]}}, "changes nothing"),
    ({"structure": {"mutations": ["A:L99SEP"]}}, "phosphorylated SER"),
    ({"structure": {"protonation": {"A:35": "GLX"}}}, "unknown state"),
    ({"structure": {"gap": "cap"}}, "did you mean 'structure.gaps'"),
    ({"ligands": [{"resname": "BNZ", "charge": 0}]}, "smiles: needed"),
    ({"ligands": [{"resname": "BNZ", "smiles": "c1ccccc1"}]}, "charge: needed"),
    ({"membrane": {"lipids": {"POPC": 1}}}, "only used with `system: membrane`"),
    ({"system": "membrane", "membrane": {"lipids": {"POPX": 1}}}, "Close to it: POPA, POPC, POPE, POPG, POPS"),
    ({"system": "membrane", "membrane": {"upper": {"POPC": 1}}}, "or both upper and lower"),
    ({"solvent": {"concentration": 150}}, "mol/L, not mM"),
    ({"simulation": {"engines": ["namd"]}}, "gromacs, amber, openmm"),
    ({"simulation": {"timestep_fs": 5}}, "is not one of 1, 2, 4"),
])
def test_mistakes_are_explained(change, text):
    assert text in problems(**change)


def test_a_resolved_spec_can_be_read_again(tmp_path):
    """Every build writes spec.resolved.yaml with all defaults; analysing it reads that file back."""
    for kw in ({}, {"system": "membrane", "membrane": {"lipids": {"POPC": 3, "CHL1": 1}}}):
        path = tmp_path / "r.yaml"
        path.write_text(make(**kw).to_yaml())
        again = aa_spec.load(path)
        assert again.data == make(**kw).data
    assert "membrane.lipids: only used with" in problems(membrane={"lipids": {"POPC": 1}})
    assert "solvent.shape" in problems(system="membrane", solvent={"shape": "octahedron"})


def test_martini_spec_is_recognised():
    with pytest.raises(SpecError, match="mdbuddy build"):
        aa_spec.from_dict({"mdbuddy": 1, "coarse_grain": {}})


def test_lipid_names():
    assert aa_spec.lipid_charge("POPC") == 0 and aa_spec.lipid_charge("DOPS") == -1 and aa_spec.lipid_charge("CHL1") == 0
    assert aa_spec.lipid_charge("PPPC") is None and aa_spec.lipid_charge("POPX") is None
    assert aa_spec.lipid_charge("SDPC") == 0 and aa_spec.lipid_charge("AHPC") is None  # packable, but tleap cannot build it
    # the two force fields cover different lipids: SOPC only in Lipid21, the sphingomyelins only in CHARMM36
    assert aa_spec.lipid_charge("PLPC") == 0 and aa_spec.lipid_charge("PLPC", "charmm") is None
    assert aa_spec.lipid_charge("PSM") is None  # both steps can make it, but MDBuddy refuses it (see aa_lipids.json)
    assert aa_spec.lipid_charge("POPS", "charmm") == -1 and aa_spec.lipid_charge("CHL1", "charmm") == 0


def test_charmm_membrane_is_allowed():
    s = make(system="membrane", forcefield={"protein": "charmm36m"}, membrane={"lipids": {"POPC": 3, "CHL1": 1}})
    assert s.family == "charmm" and s.ff["water"] == "tip3p" and s.leaflets["lower"] == {"POPC": 3, "CHL1": 1}


# --- chemistry --------------------------------------------------------------------------------

def test_mutation_keeps_only_shared_atoms():
    atoms = residue("LEU", "A", 99, 0.0) + residue("GLY", "A", 100, 3.8)
    out = chemistry.mutate(atoms, [chemistry.parse_mutation("A:L99A"), chemistry.parse_mutation("A:G100F")])
    assert [a.name for a in out if a.resid == 99] == ["N", "CA", "C", "O", "CB"] and out[0].resname == "ALA"
    assert [a.name for a in out if a.resid == 100] == ["N", "CA", "C", "O"] and out[-1].resname == "PHE"
    sep = chemistry.mutate(residue("SER", "A", 5, 0.0), [chemistry.parse_mutation("A:S5SEP")])
    assert [a.name for a in sep] == ["N", "CA", "C", "O", "CB", "OG"] and sep[0].resname == "SEP"


def test_mutation_checks_the_original_residue():
    with pytest.raises(chemistry.ChemistryError, match="is LEU, not VAL"):
        chemistry.mutate(residue("LEU", "A", 99, 0.0), [chemistry.parse_mutation("A:V99A")])
    with pytest.raises(chemistry.ChemistryError, match="not in the selected chains"):
        chemistry.mutate(residue("LEU", "A", 99, 0.0), [chemistry.parse_mutation("B:L99A")])


def test_disulfides():
    sg = [atom("SG", "CYS", "A", 5, 0), atom("SG", "CYS", "A", 55, 2.05), atom("SG", "CYS", "A", 80, 30)]
    assert chemistry.disulfides(sg) == [(("A", 5, ""), ("A", 55, ""))]
    assert chemistry.disulfides(sg, "none") == []
    with pytest.raises(chemistry.ChemistryError, match="too far"):
        chemistry.disulfides(sg, [["A:5", "A:80"]])


PKA = """\
ASP  25 A   9.10    85 %    1.00  0  0.0  0
SUMMARY OF THIS PREDICTION
       Group      pKa  model-pKa   ligand atom-type
   ASP  25 A     9.10       3.80
   GLU  30 A     4.50       4.50
   LYS  40 A     6.20      10.50
   HIS  50 A     6.60       6.50
   CYS  60 A     8.50       9.00
"""


def states(ph=7.0, overrides=None, bonds=(), terminal=frozenset()):
    atoms = [a for i, (n, r) in enumerate((("ASP", 25), ("GLU", 30), ("LYS", 40), ("HIS", 50), ("CYS", 60)))
             for a in residue(n, "A", r, 20.0 * i)]
    out = chemistry.decide_states(atoms, chemistry.parse_propka(PKA), ph, overrides or {}, list(bonds), terminal)
    return {s["key"][1]: s for s in out}


def test_protonation_follows_pka_and_ph():
    s = states()
    assert [s[r]["state"] for r in (25, 30, 40, 50, 60)] == ["ASH", "GLU", "LYN", "HIE", "CYS"]
    assert s[25]["unusual"] and s[25]["buried_percent"] == 85 and not s[30]["unusual"]
    assert s[50]["uncertain"] and not s[50]["unusual"]  # pKa 6.6 at pH 7
    his = chemistry.apply_states(residue("HIS", "A", 50, 0), [s[50]])
    assert {a.resname for a in his} == {"HIE"}  # never left as HIS for the topology program to guess
    acid = states(ph=4.0)
    assert acid[50]["state"] == "HIP" and acid[40]["state"] == "LYS" and acid[30]["state"] == "GLH"


def test_overrides_win_and_are_checked():
    assert states(overrides={"A:30": "GLH"})[30]["state"] == "GLH"
    with pytest.raises(chemistry.ChemistryError, match="cannot be GLH"):
        states(overrides={"A:25": "GLH"})
    with pytest.raises(chemistry.ChemistryError, match="no titratable residue at A:99"):
        states(overrides={"A:99": "GLH"})


def test_states_that_the_force_field_lacks_are_reported():
    s = states(terminal=frozenset({("A", 25, "")}))[25]
    assert s["state"] == "ASP" and s["wanted"] == "ASH" and s["unusual"]
    assert states(bonds=[(("A", 60, ""), ("A", 61, ""))])[60]["state"] == "CYX"


def test_histidine_tautomer():
    ring = [atom("ND1", "HIS", "A", 1, 0, 0), atom("NE2", "HIS", "A", 1, 2.2, 0)]
    assert chemistry.tautomer(ring, [])[0] == "HIE"
    assert chemistry.tautomer(ring, [atom("O", "ALA", "A", 9, -2.8, 0)])[0] == "HID"
    assert chemistry.tautomer(ring, [atom("O", "ALA", "A", 9, 5.0, 0)])[0] == "HIE"
    zinc = atom("ZN", "ZN", "A", 200, 4.3, 0, element="Zn", record="HETATM")
    assert chemistry.tautomer(ring, [zinc]) == ("HID", "NE2 binds ZN")


# --- structure --------------------------------------------------------------------------------

def test_unknown_groups_stop_the_build(tmp_path):
    atoms = residue("ALA", "A", 1, 0) + [atom("C1", "BNZ", "A", 400, 9, record="HETATM"), atom("C1", "GOL", "A", 401, 12, record="HETATM")]
    path = write(tmp_path / "in.pdb", atoms)
    with pytest.raises(prepare.PrepareError, match=r"BNZ A:400 \(1 heavy atoms\)"):
        prepare.clean(make(), path)
    cx, report, _ = prepare.clean(make(structure={"remove": ["BNZ"]}), path)
    assert report["removed"] == {"BNZ": 1, "GOL": 1} and not cx.ligands
    cx, report, _ = prepare.clean(make(ligands=[{"resname": "bnz", "smiles": "C", "charge": 0}]), path)
    assert report["ligands"] == ["A:BNZ400"] and len(cx.ligands) == 1


def test_covalent_ligand_is_refused(tmp_path):
    path = write(tmp_path / "in.pdb", residue("ALA", "A", 1, 0) + [atom("C1", "RET", "A", 300, 0, -1.4, record="HETATM", element="C")])
    with pytest.raises(prepare.PrepareError, match="covalently bound"):
        prepare.clean(make(ligands=[{"resname": "RET", "smiles": "C", "charge": 0}]), path)


def test_crystal_water_and_ions(tmp_path):
    atoms = residue("ALA", "A", 1, 0) + [atom("O", "HOH", "A", 500, 3, 3, record="HETATM"), atom("O", "HOH", "A", 501, 40, record="HETATM"),
                                         atom("ZN", "ZN", "A", 300, 6, 3, record="HETATM", element="Zn")]
    path = write(tmp_path / "in.pdb", atoms)
    cx, report, _ = prepare.clean(make(), path)
    assert [w.resid for w in cx.waters] == [500] and report["ions"] == ["A:ZN300"]
    assert prepare.clean(make(structure={"keep_waters": False}), path)[0].waters == []


def gapped(tmp_path):
    atoms = residue("ALA", "A", 1, 0) + residue("ALA", "A", 2, 3.8) + residue("ALA", "A", 5, 15) + residue("ALA", "A", 6, 18.8)
    header = ["REMARK 465     GLY A     3", "REMARK 465     SER A     4"]
    return write(tmp_path / "in.pdb", atoms, header)


def test_missing_loop_needs_a_decision(tmp_path):
    cx, _, header = prepare.clean(make(), gapped(tmp_path))
    with pytest.raises(prepare.PrepareError, match=r"chain A: 2 residues between 2 and 5 \(GS\)"):
        prepare.repair(make(), cx, header, tmp_path / "w", None, None, None)
    out, report = prepare.repair(make(structure={"gaps": "charged"}), cx, header, tmp_path / "w", None, None, None)
    assert [len(s) for s in out.segments] == [10, 10] and report["segments"] == ["A:1-2", "A:5-6"]
    with pytest.raises(prepare.PrepareError, match="longer than structure.max_loop"):
        prepare.repair(make(structure={"gaps": "build", "max_loop": 1}), cx, header, tmp_path / "w", None, None, None)


def test_loop_sequence_from_seqres():
    header = ["SEQRES   1 A    8  ALA ALA GLY SER ALA ALA LYS LEU"]
    assert prepare.loop_sequence(["ALA", "ALA"], ["ALA", "ALA", "LYS"], 2, "A", header) == ["GLY", "SER"]
    assert prepare.loop_sequence(["ALA", "ALA"], ["ALA", "ALA", "LYS"], 3, "A", header) is None  # numbering does not fit
    assert prepare.loop_sequence(["ALA", "ALA"], ["ALA", "ALA", "LYS"], 2, "B", header) is None


class FakeFixer:
    """Stands in for the PDBFixer step: writes the residues that the configuration asks for."""

    def run(self, entry, cmd, cwd, log_name, env=None):
        self.cfg = cfg = json.loads((cwd / cmd[2]).read_text())
        chains, last = [], None
        for line in (cwd / cfg["input"]).read_text().splitlines():
            if line.startswith("ATOM"):
                if not chains:
                    chains.append([])
                k = line[17:27]
                if k != last:
                    chains[-1].append([k[:3].strip(), []])
                    last = k
                chains[-1][-1][1].append(line[12:16].strip())
            elif line == "TER":
                chains.append([])
                last = None
        lines = []
        for c, residues in enumerate(chains[:-1]):
            new = []
            for i in range(len(residues) + 1):
                for chain, index, names in cfg["insert"]:
                    if (chain, index) == (c, i):
                        new += [[n, ["N", "CA", "C", "O"]] for n in names]
                new += residues[i:i + 1]
            for n, (name, atoms) in enumerate(new, 1):
                full = dict.fromkeys(list(atoms) + ["N", "CA", "C", "O", *HEAVY_ATOMS.get(name, ())]) if name in HEAVY_ATOMS else atoms
                lines += [atom(a, name, chr(65 + c), n, 100 + n, c, i).to_pdb_line(1) for i, a in enumerate(full)]
            lines.append("TER")
        (cwd / cfg["output"]).write_text("\n".join(lines) + "\n")


def names(segment):
    return [f"{g[0].resname}{g[0].resid}" for g in chemistry.residues(segment).values()]


def test_caps_and_loops_get_the_right_numbers(tmp_path):
    cx, _, header = prepare.clean(make(), gapped(tmp_path))
    run = lambda **s: prepare.repair(make(structure=s), cx, header, tmp_path / "w", lambda: "python", FakeFixer(), {})[0].segments
    assert [names(s) for s in run(gaps="cap")] == [["ALA1", "ALA2", "NME3"], ["ACE4", "ALA5", "ALA6"]]
    assert [names(s) for s in run(gaps="build")] == [["ALA1", "ALA2", "GLY3", "SER4", "ALA5", "ALA6"]]
    assert [names(s) for s in run(gaps="build", termini="capped")] == [["ACE0", "ALA1", "ALA2", "GLY3", "SER4", "ALA5", "ALA6", "NME7"]]
    assert [names(s) for s in run(gaps="cap", termini="capped")] == [["ACE0", "ALA1", "ALA2", "NME3"], ["ACE4", "ALA5", "ALA6", "NME7"]]


def test_phosphate_survives_the_repair(tmp_path):
    sep = residue("SER", "A", 1, 0) + [atom("P", "SER", "A", 1, 5, 5), atom("O1P", "SER", "A", 1, 6, 5)]
    for a in sep:
        a.resname = "SEP"
    cx = Complex([sep + residue("ALA", "A", 2, 3.8, names=("N", "CA", "C", "O"))])  # the alanine lacks its CB
    fixer = FakeFixer()
    out, report = prepare.repair(make(), cx, [], tmp_path / "w", lambda: "python", fixer, {})
    assert report["rebuilt_residues"] == ["A:ALA2"]
    first = [a for a in out.segments[0] if a.resid == 1]
    assert {a.resname for a in first} == {"SEP"} and {"P", "O1P", "OG"} <= {a.name for a in first}


def test_coordinates_can_be_replaced():
    cx = Complex([residue("ALA", "A", 1, 0), residue("GLY", "B", 1, 9)], [[atom("C1", "BNZ", "A", 9)]], [atom("ZN", "ZN", "A", 8)],
                 [atom("O", "HOH", "A", 7)])
    moved = cx.with_coordinates([(i, 0, 0) for i in range(len(cx.atoms()))])
    assert [a.x for a in moved.atoms()] == list(range(len(cx.atoms())))
    assert [a.name for a in moved.atoms()] == [a.name for a in cx.atoms()]


def test_four_letter_residue_names_keep_the_columns(tmp_path):
    line = atom("CA", "GLUP", "A", 36).to_pdb_line(1)
    assert line[17:21] == "GLUP" and line[21] == "A" and line[22:26] == "  36"
    assert read_pdb(write(tmp_path / "x.pdb", [atom("CA", "GLUP", "A", 36)]))[0][0].resname == "GLUP"


# --- topology and run files -------------------------------------------------------------------

def test_residue_table():
    cx = Complex([residue("ALA", "A", 23, 0) + residue("GLY", "A", 24, 3.8), residue("ALA", "B", 23, 50)], [], [atom("ZN", "ZN", "A", 300)])
    segments, table = amber.numbered(cx)
    assert [(r["new"], r["chain"], r["resid"]) for r in table] == [(1, "A", 23), (2, "A", 24), (3, "B", 23), (4, "A", 300)]
    assert {a.resid for a in segments[1]} == {3}


def test_energies_must_agree():
    good = {"gromacs": {"bonds and angles": 100.0, "dihedrals": 1463.0, "correction maps": 588.1, "nonbonded": -295086.0},
            "amber": {"bonds and angles": 100.1, "dihedrals": 1463.0, "correction maps": 588.1, "nonbonded": -295120.0}}
    assert all(r["ok"] for r in build.compare_energies(good))
    good["gromacs"]["correction maps"] = 516.2  # what a plain ParmEd conversion of ff19SB gives
    assert [r["term"] for r in build.compare_energies(good) if not r["ok"]] == ["correction maps"]


def test_grid_sizes_suit_every_engine():
    for length in (30.0, 73.4, 87.1, 113.0):
        n = build._good_grid(length)
        assert n >= length / 0.8
        for f in (2, 3, 5):
            while n % f == 0:
                n //= f
        assert n == 1


def mdp(text):
    return {k.strip(): v.strip() for k, v in (l.split("=", 1) for l in text.splitlines() if "=" in l and not l.startswith(";"))}


def test_gromacs_settings_belong_to_the_force_field():
    s = make(simulation={"production_ns": 1, "timestep_fs": 4})
    production = engines.stages(s)[-1]
    a, c = mdp(engines.gromacs_mdp(s, production, "amber")), mdp(engines.gromacs_mdp(s, production, "charmm"))
    assert (a["rvdw"], a["DispCorr"]) == ("1.0", "EnerPres") and "vdw-modifier" not in a and "mass-repartition-factor" not in a
    assert (c["rvdw"], c["vdw-modifier"], c["rvdw-switch"], c["DispCorr"]) == ("1.2", "Force-switch", "1.0", "no")
    assert c["mass-repartition-factor"] == "3" and a["nsteps"] == "250000" and "define" not in a
    assert int(a["nstenergy"]) % 100 == 0


def test_membrane_protocol():
    s = make(system="membrane")
    ladder = engines.stages(s)
    assert [st.kind for st in ladder] == ["em", "nvt", "nvt", "npt", "npt", "npt", "npt", "production"]
    assert [st.backbone for st in ladder] == sorted((st.backbone for st in ladder), reverse=True) and not ladder[-1].restrained
    m = mdp(engines.gromacs_mdp(s, ladder[-1], "amber"))
    assert m["pcoupltype"] == "semiisotropic" and m["ref-p"] == "1 1" and m["tc-grps"] == "SOLU MEMB SOLV"
    text = engines.amber_input(s, ladder[-1], "amber", 1000, False, {})
    assert "ntp=3" in text and "csurften=3" in text and "ntr=1" not in text


def test_amber_restraints_have_their_own_strengths():
    s = make()
    text = engines.amber_input(s, engines.stages(s)[1], "amber", 100, True, {"backbone": [0, 1, 2, 9], "sidechain": [4], "lipid": []})
    assert f"backbone\n{400 / 418.4 / 2:.4f}\nATOM 1 3 10 10\nEND\n" in text
    assert "sidechain\n0.0478\nATOM 5 5\nEND\nEND\n" in text and "irest=0" in text and "lipid" not in text
    # a wrapped restart file would put molecules a box length away from the positions they are held at
    assert "iwrap=0" in text and "iwrap=1" in engines.amber_input(s, engines.stages(s)[-1], "amber", 100, False, {})
    assert "fswitch=10.0" in engines.amber_input(s, engines.stages(s)[-1], "charmm", 100, False, {})


def test_atom_cards_hold_seven_ranges():
    cards = engines._atom_cards(list(range(0, 40, 2)))
    assert [len(c.split()[1:]) // 2 for c in cards] == [7, 7, 6]


def test_water_gets_the_model_geometry(tmp_path):
    gro = tmp_path / "w.gro"
    row = lambda name, res, x, y, z, n: f"{1:>5}{res:<5}{name:>5}{n:>5}{x:8.3f}{y:8.3f}{z:8.3f}"
    gro.write_text("\n".join(["t", "7", row("CA", "ALA", 1, 1, 1, 1), row("OW", "HOH", 0, 0, 0, 2), row("HW1", "HOH", 0.1, 0.01, 0, 3),
                              row("HW2", "HOH", -0.03, 0.09, 0, 4), row("OW", "SOL", 1, 0, 0, 5), row("HW1", "SOL", 1.1, 0, 0, 6),
                              row("HW2", "SOL", 0.97, 0.094, 0, 7), "   3.0   3.0   3.0"]) + "\n")
    assert charmm.fix_water(gro) == 2
    xyz = [[float(l[20 + 11 * k:31 + 11 * k]) for k in range(3)] for l in gro.read_text().splitlines()[2:-1]]
    for i in (1, 4):
        assert math.dist(xyz[i], xyz[i + 1]) == pytest.approx(0.09572, abs=2e-6) == math.dist(xyz[i], xyz[i + 2])
        assert math.dist(xyz[i + 1], xyz[i + 2]) == pytest.approx(0.15139, abs=2e-5)


def charmm_port(path, ace_carbon="C"):
    path.mkdir()
    (path / "forcefield.itp").write_text("")
    (path / "merged.rtp").write_text(f"[ ACE ] ; cap\n [ atoms ]\n  CH3 CT3 -0.27 1\n  {ace_carbon} C 0.51 2\n [ bonds ]\n  C CH3\n\n"
                                     "[ NME ]\n [ atoms ]\n  N NH1 -0.47 1\n  CH3 CT3 -0.11 1\n [ bonds ]\n  N CH3\n\n[ ZN2 ]\n [ atoms ]\n  ZN ZN 2.0 0\n [ bonds ]\n")
    (path / "ions.itp").write_text("[ moleculetype ]\n; name nrexcl\nSOD 1\n\n[ moleculetype ]\n; name\nCLA 1\n")
    return path


def test_charmm_names_come_from_the_port(tmp_path):
    good = charmm_port(tmp_path / "charmm36-a.ff")
    assert charmm._cap_names(good)["NME", "C"] == "CH3" and charmm.residue_atoms(good, "ZN2") == ["ZN"]
    assert charmm._ion_molecule(good, "NA") == "SOD" and charmm._ion_molecule(good, "K") == "K"
    with pytest.raises(charmm.CharmmError, match="July 2020"):
        charmm._cap_names(charmm_port(tmp_path / "charmm36-b.ff", ace_carbon="CY"))


def test_charmm_lipid_topology_is_reordered_and_restrained(tmp_path, monkeypatch):
    """One moleculetype per kind of lipid, every copy reordered to it, and the phosphate held by a restraint."""
    work = tmp_path / "w"
    work.mkdir()
    names = ["C1", "P", "O3", "C2"]
    (work / "POPC_one.top").write_text("[ moleculetype ]\n; name nrexcl\nOther_chain_A 3\n\n[ atoms ]\n"
                                       + "".join(f"{i + 1:>6} CTL2 1 POPC {n:>5} {i + 1} 0.0 12.0\n" for i, n in enumerate(names))
                                       + "\n[ bonds ]\n     1     2 1\n\n#include \"x.itp\"\n")
    (work / "POPC_one.gro").write_text("x\n4\n" + "".join(f"    1POPC{n:>5}{i + 1:5d}   0.000   0.000   0.000\n"
                                                           for i, n in enumerate(names)) + "   1 1 1\n")
    lines = []
    for copy in range(2):  # the file has the atoms in another order than the topology
        for i, name in enumerate(["C2", "O3", "C1", "P"]):
            lines.append(atom(name, "POPC", "A", copy + 1, float(i), float(copy), 0.0).to_pdb_line(len(lines) + 1))
        lines.append("TER")
    (work / "lipids.pdb").write_text("\n".join(lines + ["END"]) + "\n")
    (work / "dry.gro").write_text("x\n1\n    1ALA     CA    1   1.000   1.000   1.000\n   5 5 5\n")
    monkeypatch.setattr(charmm, "_gmx", lambda *a, **k: "")
    molecules, counts = charmm._lipid_topologies(make(forcefield={"protein": "charmm36m"}), work, None, None)
    assert counts == [("POPC", 2)]
    itp = (work / "POPC.itp").read_text()
    assert itp.splitlines()[2].split()[0] == "POPC" and "POSRES_FC_LIPID" in itp
    restrained = [l.split()[0] for l in itp.split("[ position_restraints ]")[1].splitlines() if l.strip()[:1].isdigit()]
    assert restrained == ["2", "3"]  # the phosphate and the sterol oxygen, not the carbons
    assert [l[12:16].strip() for l in molecules[1][1]] == names and [l[12:16].strip() for l in molecules[2][1]] == names


def test_charmm_membrane_topology_puts_water_in_one_block(tmp_path):
    """gmx genion needs one continuous block of water, so the crystal waters join the packed ones."""
    work = tmp_path / "w"
    work.mkdir()
    (work / "topol.top").write_text('#include "charmm36.ff/forcefield.itp"\n#include "topol_Protein_chain_A.itp"\n'
                                    '#include "charmm36.ff/tip3p.itp"\n\n[ system ]\nx\n\n[ molecules ]\n'
                                    "; Compound        #mols\nProtein_chain_A 1\nSOL 23\n")
    charmm._write_top(work, [("POPC", 110)], 5541)
    text = (work / "topol.top").read_text()
    assert text.index('"POPC.itp"') < text.index("tip3p.itp")  # the lipid is defined before the water
    rows = [l.split() for l in text.split("[ molecules ]")[1].splitlines() if l.split() and not l.startswith(";")]
    assert rows == [["Protein_chain_A", "1"], ["POPC", "110"], ["SOL", "5541"]]
    charmm._write_top(work, [("POPC", 110)], 5541)  # again: the include is not added twice
    assert (work / "topol.top").read_text().count('"POPC.itp"') == 1


def test_charmm_force_field_must_be_given(tmp_path, monkeypatch):
    monkeypatch.delenv("MDBUDDY_CHARMM", raising=False)
    monkeypatch.delenv("GMXLIB", raising=False)
    monkeypatch.setattr(charmm.tools, "gmx", lambda: None)
    with pytest.raises(charmm.CharmmError, match="does not come with GROMACS"):
        charmm.find_forcefield(make(forcefield={"protein": "charmm36m"}))
    charmm_port(tmp_path / "charmm36-jul2022.ff")
    monkeypatch.setenv("MDBUDDY_CHARMM", str(tmp_path))
    assert charmm.find_forcefield(make(forcefield={"protein": "charmm36m"})).name == "charmm36-jul2022.ff"


def test_tleap_problems_are_found(tmp_path, monkeypatch):
    class Log:
        def run(self, entry, cmd, cwd, log_name, env=None):
            (cwd / log_name).write_text("Loading\nCreated a new atom named: XX within residue: .R<ALA 1>\n"
                                        "/x/teLeap: Fatal Error!\nAtom .R<ALA 1>.A<XX 11> does not have a type.\n")
    monkeypatch.setattr(amber.tools, "need", lambda n: n)
    with pytest.raises(amber.AmberError, match="Created a new atom named: XX"):
        amber.tleap(["saveamberparm x a.prmtop a.rst7"], "solvate", tmp_path, Log(), {})


# --- command line -----------------------------------------------------------------------------

def test_cli_init_and_validate(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    assert cli.main(["atomistic", "init", "lyz", "--pdb-id", "1aki"]) == 0
    assert cli.main(["atomistic", "validate", "lyz.yaml"]) == 0
    assert "spec is valid" in capsys.readouterr().out
    assert cli.main(["atomistic", "validate", "lyz.yaml", "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["resolved"]["forcefield"]["water"] == "opc"
    (tmp_path / "bad.yaml").write_text("mdbuddy_atomistic: 1\nsystem: vacuum\nstructure: {id: 1aki}\n")
    assert cli.main(["aa", "validate", "bad.yaml"]) == 1


def test_build_does_not_overwrite(tmp_path, capsys):
    (tmp_path / "t.yaml").write_text("mdbuddy_atomistic: 1\nname: t\nstructure: {source: file, path: in.pdb}\n")
    (tmp_path / "t").mkdir()
    (tmp_path / "t" / "precious.txt").write_text("x")
    assert cli.main(["atomistic", "build", str(tmp_path / "t.yaml")]) == 2 and "--force" in capsys.readouterr().err
    assert cli.main(["atomistic", "build", str(tmp_path / "t.yaml"), "--force"]) == 2  # not made by MDBuddy
    assert (tmp_path / "t" / "precious.txt").exists()
