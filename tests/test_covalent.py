"""Covalent ligands: finding the bond in the structure, and building the two as one residue.

antechamber and RDKit are not used here: this is about what MDBuddy reads from the structure and the spec, and
what it refuses.
"""

import pytest

from mdbuddy.atomistic import covalent, prepare
from mdbuddy.atomistic.covalent import CovalentError
from test_atomistic import atom, make, problems

LIG = {"resname": "LIG", "smiles": "[*]CC(=O)Nc1ccccc1", "charge": 0, "covalent": "A:25"}


def cysteine(resid=25, x=0.0, chain="A"):
    """A cysteine whose SG is at (x + 6, 0, 0), with a residue on each side so a capped model can be cut out."""
    names = (("N", 0.0), ("CA", 1.5), ("C", 2.5), ("O", 3.0), ("CB", 3.5), ("SG", 6.0), ("HG", 7.3))
    return [atom(n, "CYS", chain, resid, x + dx) for n, dx in names]


def chain(resid=25, x=0.0, ligand_distance=1.8, ligand_names=("C1", "C2")):
    """(polymer, ligand) - a short chain with a cysteine in the middle and a ligand on its SG."""
    before = [atom(n, "ALA", "A", resid - 1, x - 10 + i) for i, n in enumerate(("N", "CA", "C", "O", "CB"))]
    after = [atom(n, "GLY", "A", resid + 1, x + 20 + i) for i, n in enumerate(("N", "CA", "C", "O"))]
    ligand = [atom(n, "LIG", "A", 300, x + 6.0 + ligand_distance + 1.5 * i) for i, n in enumerate(ligand_names)]
    return before + cysteine(resid, x) + after, ligand


# --- what the spec says ---------------------------------------------------------------------

def test_the_residue_is_named_as_chain_and_number():
    assert covalent.parse_residue("A:25", "LIG") == ("A", 25, "")
    assert covalent.parse_residue("A:CYS25", "LIG") == ("A", 25, "CYS")
    assert covalent.parse_residue(" B:145 ", "LIG") == ("B", 145, "")
    for bad in ("25", "A:", "A:CYS"):
        with pytest.raises(CovalentError):
            covalent.parse_residue(bad, "LIG")


@pytest.mark.parametrize("ligand, forcefield, text", [
    ({"covalent": "25"}, {}, "should name the residue"),
    ({"covalent": True}, {}, "should name the residue"),
    ({"covalent": "A:25", "smiles": "CC(=O)N"}, {}, "with a single `[*]`"),
    ({"covalent": "A:25"}, {"protein": "charmm36m"}, "needs an AMBER protein force field"),
])
def test_covalent_mistakes_are_explained(ligand, forcefield, text):
    assert text in problems(ligands=[{**LIG, **ligand}], forcefield=forcefield)


def test_the_bound_form_has_to_be_drawn_with_one_attachment():
    spec = make(ligands=[LIG], forcefield={"protein": "ff14SB"})
    assert covalent.smiles_of(spec, "LIG") == LIG["smiles"]
    with pytest.raises(CovalentError) as e:
        covalent.smiles_of(make(ligands=[{**LIG, "smiles": "[*]CC[*]"}], forcefield={"protein": "ff14SB"}), "LIG")
    assert "one `[*]`" in str(e.value) and "after* the reaction" in str(e.value)


def test_the_units_of_a_spec_are_the_covalent_ligands():
    spec = make(ligands=[LIG, {"resname": "BNZ", "smiles": "c1ccccc1", "charge": 0}], forcefield={"protein": "ff14SB"})
    assert covalent.units(spec) == ["LIG"]
    assert covalent.declared(spec) == {"LIG": "A:25"}


# --- reading the structure ------------------------------------------------------------------

def test_the_bond_is_found_and_reported():
    polymer, ligand = chain()
    spec = make(ligands=[LIG], forcefield={"protein": "ff14SB"})
    link = covalent.links(spec, [ligand], polymer)[0]
    assert (link.resname, link.ligand_atom, link.residue_atom, link.residue_name) == ("LIG", "C1", "SG", "CYS")
    assert link.label == "LIG - A:CYS25.SG"


def test_a_sulphur_may_be_further_away_than_a_carbon():
    """A disulfide is longer than a C-S bond, and a crystal structure stretches it further still."""
    polymer, ligand = chain(ligand_distance=2.45, ligand_names=("S", "C"))
    spec = make(ligands=[LIG], forcefield={"protein": "ff14SB"})
    assert covalent.links(spec, [ligand], polymer)[0].ligand_atom == "S"
    carbon, _ = chain(ligand_distance=2.45)
    with pytest.raises(CovalentError) as e:
        covalent.links(spec, [chain(ligand_distance=2.45)[1]], carbon)
    assert "0 of its atoms are bonded" in str(e.value) and "2.45 A" in str(e.value)


@pytest.mark.parametrize("change, text", [
    ({"covalent": "A:99"}, "there is no residue A:99"),
    ({"covalent": "A:ALA25"}, "is a CYS, not a ALA"),
])
def test_a_residue_that_does_not_match_is_refused(change, text):
    polymer, ligand = chain()
    spec = make(ligands=[{**LIG, **change}], forcefield={"protein": "ff14SB"})
    with pytest.raises(CovalentError) as e:
        covalent.links(spec, [ligand], polymer)
    assert text in str(e.value)


def test_only_the_residues_that_were_built_here_are_offered():
    polymer = [atom(n, "LYS", "A", 25, 1.5 * i) for i, n in enumerate(("N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"))]
    spec = make(ligands=[LIG], forcefield={"protein": "ff14SB"})
    with pytest.raises(CovalentError) as e:
        covalent.links(spec, [[atom("C1", "LIG", "A", 300, 13.5)]], polymer)
    assert "MDBuddy builds a covalent ligand on CYS only" in str(e.value)


def test_a_ligand_that_is_not_bonded_to_the_named_residue_is_refused():
    polymer, ligand = chain(ligand_distance=4.0)
    spec = make(ligands=[LIG], forcefield={"protein": "ff14SB"})
    with pytest.raises(CovalentError) as e:
        covalent.links(spec, [ligand], polymer)
    assert "0 of its atoms are bonded to A:CYS25.SG" in str(e.value) and "4.00 A" in str(e.value)


def test_two_copies_need_a_chain_to_be_chosen():
    polymer, ligand = chain()
    other = [atom(a.name, a.resname, "B", 301, a.x + 100) for a in ligand]
    spec = make(ligands=[LIG], forcefield={"protein": "ff14SB"})
    with pytest.raises(CovalentError) as e:
        covalent.links(spec, [ligand, other], polymer)
    assert "holds 2 copies of it" in str(e.value) and "structure.chains" in str(e.value)


def test_a_covalent_ligand_needs_the_force_field_its_residue_was_made_for():
    covalent.check_force_field("ff14SB")
    with pytest.raises(CovalentError) as e:
        covalent.check_force_field("ff19SB")
    assert "CMAP" in str(e.value) and "ff14SB" in str(e.value)


# --- the capped model and the merged residue --------------------------------------------------

def test_the_capped_model_is_cut_out_of_the_structure():
    polymer, ligand = chain()
    spec = make(ligands=[LIG], forcefield={"protein": "ff14SB"})
    link = covalent.links(spec, [ligand], polymer)[0]
    atoms, rename = covalent.model_atoms(link, polymer, ligand)
    names = [a.name for a in atoms]
    assert names[:3] == ["CAPA", "CAPB", "OAPB"] and names[-2:] == ["NAPC", "CAPC"]
    assert "HG" not in names            # the hydrogen the ligand takes the place of
    assert {"N", "CA", "CB", "SG", "C1", "C2"} <= set(names) and rename == {}
    assert sum(1 for a in atoms if a.resname == "CAP") == 5


def test_a_ligand_atom_named_like_one_of_the_residue_is_renamed():
    polymer, ligand = chain(ligand_names=("CB", "O"))
    spec = make(ligands=[LIG], forcefield={"protein": "ff14SB"})
    link = covalent.links(spec, [ligand], polymer)[0]
    atoms, rename = covalent.model_atoms(link, polymer, ligand)
    assert rename == {"CB": "CBA", "O": "OA"}
    assert len({a.name for a in atoms}) == len(atoms)


def test_a_residue_at_the_end_of_a_chain_cannot_be_capped():
    polymer, ligand = chain()
    spec = make(ligands=[LIG], forcefield={"protein": "ff14SB"})
    link = covalent.links(spec, [ligand], polymer)[0]
    with pytest.raises(CovalentError) as e:
        covalent.model_atoms(link, [a for a in polymer if a.resid != 26], ligand)
    assert "at the end of a chain" in str(e.value)


def test_the_ligand_becomes_part_of_its_residue():
    polymer, ligand = chain()
    cx = prepare.Complex([polymer], [ligand])
    spec = make(ligands=[LIG], forcefield={"protein": "ff14SB"})
    merged, links = covalent.merge(spec, cx)
    assert [l.resname for l in links] == ["LIG"]
    assert merged.ligands == []          # not a molecule of its own any more
    names = [(a.resname, a.name) for a in merged.segments[0]]
    assert ("LIG", "SG") in names and ("LIG", "C1") in names and not any(r == "CYS" for r, _ in names)
    # the ligand's atoms sit in the chain, right after the residue's own
    order = [n for r, n in names if r == "LIG"]
    assert order[-2:] == ["C1", "C2"] and order[0] == "N"
    assert [a.resid for a in merged.segments[0] if a.resname == "LIG"] == [25] * 9
