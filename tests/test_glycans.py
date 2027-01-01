"""Glycans: reading the tree out of a structure, the GLYCAM names that follow, and what is refused.

The coordinates here are built from the table's own anomeric signs, so that a test says what the builder says:
no structure file and no AmberTools are needed.
"""

import math

import pytest

from mdbuddy.atomistic import glycans
from mdbuddy.atomistic.glycans import GlycanError
from mdbuddy.structure import Atom


def atom(name, resname, resid, x, y=0.0, z=0.0, chain="A"):
    return Atom("ATOM", 0, name, "", resname, chain, resid, "", x, y, z, element=name[0])


def glycan(*links):
    """Build a glycan from ``(resname, resid, parent index or None, the parent's atom)``.

    Only what the builder looks at has to be right: which atoms are within bonding distance, and which way round
    each anomeric centre is. Each sugar gets its own slab of space; the atom that joins it to its parent is put
    1.4 A from its anomeric carbon, on the side the table says that sugar's anomeric oxygen sits.
    """
    residues, where = [], {}
    for i, (resname, resid, parent, parent_atom) in enumerate(links):
        row = glycans.sugars()[resname]
        anomeric = row["anomeric_carbon"]
        ring, nxt = ("O5", "C2") if anomeric == "C1" else ("O6", "C3")
        sign = row["anomeric_sign"]
        x = 9.0 * i
        atoms = [atom(anomeric, resname, resid, x), atom(ring, resname, resid, x + 1.4),
                 atom(nxt, resname, resid, x, 1.5)]
        # det[ring - C, glycosidic - C, next - C] = -2.1 * z of the glycosidic oxygen, so it goes on that side
        joint = (x, 0.0, -1.4 * sign)
        for j, name in enumerate(("O2", "O3", "O4", "O6")):
            if name not in (ring, nxt):
                atoms.append(atom(name, resname, resid, x - 2.6, 3.2 * (j - 1.5), 3.2))
        residues.append(atoms)
        where[i] = (parent, parent_atom, joint)
    for i, (parent, parent_atom, joint) in where.items():
        if parent is None:
            continue
        if isinstance(parent, list):            # an amino acid: move its side-chain atom to meet the sugar
            from dataclasses import replace
            for k, a in enumerate(parent):
                if a.name == parent_atom:
                    parent[k] = replace(a, x=joint[0], y=joint[1], z=joint[2])
        else:
            from dataclasses import replace
            for k, a in enumerate(residues[parent]):
                if a.name == parent_atom:
                    residues[parent][k] = replace(a, x=joint[0], y=joint[1], z=joint[2])
    return residues


def free(resname, resid, sign=None):
    """One sugar on its own, with the hydroxyl on its anomeric carbon."""
    row = glycans.sugars()[resname]
    anomeric = row["anomeric_carbon"]
    hydroxyl = "O1" if anomeric == "C1" else "O2"
    want = row["anomeric_sign"] if sign is None else sign
    atoms = glycan((resname, resid, None, None))[0]
    return [a for a in atoms if a.name != hydroxyl] + [atom(hydroxyl, resname, resid, 0.0, 0.0, -1.4 * want)]


def sidechain(resname, resid, oxygen):
    names = {"ASN": ("N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"), "SER": ("N", "CA", "C", "O", "CB", "OG"),
             "THR": ("N", "CA", "C", "O", "CB", "OG1", "CG2"),
             "LYS": ("N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ")}[resname]
    return [atom(n, resname, resid, -30.0 - 2.5 * i) for i, n in enumerate(names)]


# --- the table ------------------------------------------------------------------------------

def test_the_table_was_proved_by_geometry_and_holds_the_sugars_of_an_n_glycan():
    table = glycans.sugars()
    assert {"NAG", "BMA", "MAN", "GAL", "FUC", "SIA", "A2G", "NGA"} <= set(table)
    for name, row in table.items():
        assert row["rmsd_A"] < 0.8, name          # it fits the structure the PDB gives for that sugar
        assert row["anomeric_sign"] in (1, -1)
        assert row["linkages"][""] == "0" + row["glycam"]
    # beta-D and alpha-D sugars are mirror images at the anomeric centre; an L sugar is the other way round again
    assert table["NAG"]["anomeric_sign"] == -table["NDG"]["anomeric_sign"]
    assert table["FUC"]["anomeric_sign"] == -table["FUL"]["anomeric_sign"]
    assert table["SIA"]["anomeric_carbon"] == "C2" and table["NAG"]["anomeric_carbon"] == "C1"
    assert "XYS" in " ".join(glycans.left_out())  # xylose cannot be told apart and says so


def test_the_linkage_letters_come_from_the_prep_file():
    man = glycans.sugars()["MAN"]["linkages"]
    assert man[""] == "0MA" and man["2"] == "2MA" and man["3,6"] == "VMA" and man["2,3,4,6"] == "PMA"
    assert glycans.sugars()["NAG"]["linkages"]["4"] == "4YB"


# --- reading a structure --------------------------------------------------------------------

def test_an_n_glycan_is_read_and_named_as_glycam_does():
    asn = sidechain("ASN", 65, "ND2")
    residues = glycan(("NAG", 1, asn, "ND2"), ("NAG", 2, 0, "O4"), ("BMA", 3, 1, "O4"), ("MAN", 4, 2, "O6"))
    units = glycans.tree(residues, asn)
    assert [u.glycam for u in units] == ["4YB", "4YB", "6MB", "0MA"]
    assert units[0].parent == ("A", 65, "") and units[0].parent_atom == "ND2"
    assert glycans.protein_renames(units, asn) == {("A", 65, ""): "NLN"}
    r = glycans.report(units, asn)
    assert r["sites"] == ["A:ASN65"] and r["sugars"] == 4 and not r["free"]
    assert r["glycans"]["A:ASN65"] == ["NAG1 as 4YB", "NAG2 as 4YB", "BMA3 as 6MB", "MAN4 as 0MA"]


def test_two_sugars_on_one_mannose_make_a_branched_name():
    residues = glycan(("BMA", 1, None, None), ("MAN", 2, 0, "O3"), ("MAN", 3, 0, "O6"))
    residues[0] = [a for a in residues[0] if a.name != "O1"] + [atom("O1", "BMA", 1, 0.0, 0.0,
                                                                    -1.4 * glycans.sugars()["BMA"]["anomeric_sign"])]
    units = glycans.tree(residues, [])
    assert units[0].glycam == "VMB" and units[0].substituted == {"3", "6"}
    assert [u.glycam for u in units[1:]] == ["0MA", "0MA"]
    assert units[0].capped  # nothing holds its reducing end, so GLYCAM closes it with a ROH


def test_an_o_glycan_sits_on_the_right_atom_of_serine_and_threonine():
    for residue, oxygen, unit in (("SER", "OG", "OLS"), ("THR", "OG1", "OLT")):
        side = sidechain(residue, 3, oxygen)
        units = glycans.tree(glycan(("A2G", 7, side, oxygen)), side)
        assert units[0].glycam == "0VA" and units[0].parent_atom == oxygen
        assert glycans.protein_renames(units, side) == {("A", 3, ""): unit}


def test_a_free_glycan_keeps_its_anomeric_hydroxyl():
    units = glycans.tree([free("NAG", 1)], [])
    assert units[0].capped and units[0].glycam == "0YB"
    assert glycans.CAP == "ROH"


# --- what is refused ------------------------------------------------------------------------

def test_a_sugar_the_table_does_not_hold_is_refused_with_the_list():
    rham = [atom("C1", "RAM", 1, 0.0), atom("O5", "RAM", 1, 1.4), atom("C2", "RAM", 1, 0.0, 1.5)]
    with pytest.raises(GlycanError) as e:
        glycans.tree([rham], [])
    assert "no GLYCAM residue for this sugar" in str(e.value) and "NAG" in str(e.value)
    assert "structure.remove" in str(e.value)


def test_a_structure_whose_anomeric_centre_is_the_other_way_round_is_refused():
    # named NAG (beta), measured alpha: that is NDG, and the message says so
    with pytest.raises(GlycanError) as e:
        glycans.tree([free("NAG", 1, sign=-glycans.sugars()["NAG"]["anomeric_sign"])], [])
    assert "anomeric centre measures the other way round" in str(e.value) and "NDG" in str(e.value)


def test_a_sugar_on_a_residue_that_is_not_a_site_is_refused():
    lys = sidechain("LYS", 4, "NZ")
    with pytest.raises(GlycanError) as e:
        glycans.tree(glycan(("NAG", 1, lys, "NZ")), lys)
    assert "a glycan can be built on" in str(e.value) and "ASN" in str(e.value)


def test_a_sugar_on_the_wrong_atom_of_asparagine_is_refused():
    asn = sidechain("ASN", 65, "ND2")
    with pytest.raises(GlycanError) as e:
        glycans.tree(glycan(("NAG", 1, asn, "OD1")), asn)
    assert "goes through ND2" in str(e.value)


def test_a_linkage_glycam_has_no_residue_for_is_refused():
    # fucose is a 6-deoxy sugar: GLYCAM holds it substituted at O2, O3 and O4, never at O6
    residues = glycan(("FUC", 1, None, None), ("MAN", 2, 0, "O6"))
    residues[0] += [atom("O1", "FUC", 1, 0.0, 0.0, -1.4 * glycans.sugars()["FUC"]["anomeric_sign"])]
    with pytest.raises(GlycanError) as e:
        glycans.tree(residues, [])
    assert "GLYCAM has no FUC substituted like that" in str(e.value) and "2,3,4" in str(e.value)


def test_a_sugar_attached_to_nothing_at_all_is_refused():
    lonely = glycan(("MAN", 1, None, None))  # no parent and no anomeric hydroxyl
    with pytest.raises(GlycanError) as e:
        glycans.tree(lonely, [])
    assert "attached to nothing and has no free anomeric oxygen" in str(e.value)


def test_glycans_need_the_force_field_their_amino_acids_were_made_for():
    glycans.check_force_field("ff14SB")
    with pytest.raises(GlycanError) as e:
        glycans.check_force_field("ff19SB")
    assert "CMAP" in str(e.value) and "ff14SB" in str(e.value)


def test_the_atom_names_of_the_pdb_become_the_ones_glycam_uses():
    nag = free("NAG", 1) + [atom("N2", "NAG", 1, 2.6, -3.2), atom("C7", "NAG", 1, 3.6, -4.6),
                            atom("C8", "NAG", 1, 4.6, -6.0), atom("O7", "NAG", 1, 3.0, -6.0)]
    unit = glycans.tree([nag], [])[0]
    names = {a.name for a in unit.renamed()}
    assert {"C2N", "CME", "O2N"} <= names and not {"C7", "C8", "O7"} & names
    assert all(a.resname == "0YB" for a in unit.renamed())
