"""What the ligand scripts share: the molecule, its bonded terms, and the exchange with quantum-chemical (QM) work.

Copied by MDBuddy next to the script that uses it. Only molecules() and write_mol2() need RDKit.
"""
import json
import os
import re
import sys
from itertools import combinations


def stop(text):
    print("LIGAND ERROR:", text)
    sys.exit(1)


# --- the molecule -----------------------------------------------------------------------------

def molecules(cfg):
    """(copies with hydrogens, all with the same atom order; atom names; notes) of one ligand.

    Bond orders, hydrogens and charge come from the SMILES, the coordinates of the heavy atoms from the structure."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
    RDLogger.DisableLog("rdApp.warning")
    name, charge = cfg["resname"], cfg["charge"]
    template = Chem.MolFromSmiles(cfg["smiles"])
    if template is None:
        stop(f"{name}: RDKit cannot read the SMILES {cfg['smiles']}")
    if len(Chem.GetMolFrags(template)) > 1:
        stop(f"{name}: the SMILES has several molecules")
    if Chem.GetFormalCharge(template) != charge:
        stop(f"{name}: the SMILES {cfg['smiles']} has charge {Chem.GetFormalCharge(template):+d}, but the spec says {charge:+d}")
    electrons = sum(a.GetAtomicNum() + a.GetTotalNumHs() for a in template.GetAtoms()) - charge
    if electrons % 2:
        stop(f"{name}: odd number of electrons; check hydrogens and charge in the SMILES")

    copies, notes, names = [], [], []
    for path in cfg["copies"]:
        raw = Chem.MolFromPDBFile(path, removeHs=False, sanitize=False)
        if raw.GetNumAtoms() != template.GetNumHeavyAtoms():
            stop(f"{path}: the structure has {raw.GetNumAtoms()} heavy atoms, the SMILES {template.GetNumHeavyAtoms()}. "
                 "Atoms may be missing in the structure, or this is another molecule")
        try:
            mol = AllChem.AssignBondOrdersFromTemplate(template, raw)
        except ValueError:
            stop(f"{path}: the atoms are not connected as in the SMILES {cfg['smiles']}")
        Chem.SanitizeMol(mol)
        Chem.AssignStereochemistryFrom3D(mol)
        # compare the handedness with the SMILES, as far as the SMILES gives it
        if not mol.HasSubstructMatch(template, useChirality=True):
            stop(f"{path}: the stereochemistry in the structure ({Chem.MolToSmiles(mol)}) differs from the SMILES "
                 f"({Chem.MolToSmiles(template)})")
        heavy = [a.GetPDBResidueInfo().GetName().strip() for a in mol.GetAtoms()]
        mol = Chem.AddHs(mol, addCoords=True)
        if copies:
            order = _same_order(copies[0], names, mol, heavy)
            if not order:
                stop(f"copy {len(copies) + 1} of {name} does not match the first one")
            mol = Chem.RenumberAtoms(mol, order)
        else:
            names, renamed = _names(mol, heavy)
            if renamed:
                notes.append("its atom names in the structure are missing, repeated or too long; it got new ones")
        copies.append(mol)
    centres = [c for c in Chem.FindMolChiralCenters(template, includeUnassigned=True) if c[1] == "?"]
    if centres:
        notes.append(f"{len(centres)} stereocentre(s) not given in the SMILES; taken from the structure: " + smiles(copies[0]))
    return copies, names, notes


def smiles(mol):
    from rdkit import Chem
    return Chem.MolToSmiles(Chem.RemoveHs(mol))


def _names(mol, heavy):
    """The names of the structure for the heavy atoms, H1, H2, ... for the hydrogens."""
    usable = len(set(heavy)) == len(heavy) and all(re.match(r"^[A-Za-z][A-Za-z0-9'*]{0,3}$", n) for n in heavy)
    counts, names = {}, []
    for i, a in enumerate(mol.GetAtoms()):
        symbol = a.GetSymbol().upper()
        if usable and i < len(heavy):
            names.append(heavy[i])
            continue
        while True:
            counts[symbol] = counts.get(symbol, 0) + 1
            new = f"{symbol}{counts[symbol]}"
            if not usable or new not in heavy:
                break
        names.append(new)
    return names, not usable


def _same_order(first, names, mol, heavy):
    """The atoms of ``mol`` in the order of the first copy: by atom name if the names allow it, else by connectivity."""
    n = len(heavy)
    if sorted(heavy) == sorted(names[:n]) and len(set(heavy)) == n:
        order = [heavy.index(x) for x in names[:n]]
        if all(mol.GetBondBetweenAtoms(order[b.GetBeginAtomIdx()], order[b.GetEndAtomIdx()])
               for b in first.GetBonds() if b.GetEndAtomIdx() < n and b.GetBeginAtomIdx() < n):
            hydrogens = {i: [h.GetIdx() for h in mol.GetAtomWithIdx(i).GetNeighbors() if h.GetIdx() >= n] for i in range(n)}
            for a in list(first.GetAtoms())[n:]:
                mine = hydrogens[order[a.GetNeighbors()[0].GetIdx()]]
                if not mine:
                    return None
                order.append(mine.pop(0))
            return order if len(order) == mol.GetNumAtoms() else None
    match = mol.GetSubstructMatch(first)
    return list(match) if len(match) == mol.GetNumAtoms() else None


def bonds_of(mol):
    return sorted(tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in mol.GetBonds())


def _sybyl(a):
    """SYBYL atom type, for programs that read mol2."""
    from rdkit.Chem import HybridizationType as Hyb
    symbol, sp2 = a.GetSymbol(), a.GetHybridization() == Hyb.SP2
    double = [b for b in a.GetBonds() if b.GetBondTypeAsDouble() == 2]
    if symbol in ("C", "N") and a.GetIsAromatic():
        return f"{symbol}.ar"
    if a.GetHybridization() == Hyb.SP and symbol in ("C", "N"):
        return f"{symbol}.1"
    if symbol == "C":
        return "C.2" if sp2 else "C.3"
    if symbol == "N":
        carbonyl = any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(c).GetSymbol() in ("O", "S")
                       for c in a.GetNeighbors() if c.GetSymbol() == "C" for b in c.GetBonds())
        if a.GetFormalCharge() == 1 and a.GetDegree() == 4:
            return "N.4"
        return "N.am" if carbonyl else "N.pl3" if sp2 and a.GetDegree() == 3 else "N.2" if double else "N.3"
    if symbol == "O":
        shared = [n for n in a.GetNeighbors() if n.GetSymbol() in ("C", "P") and a.GetDegree() == 1]
        if shared and any(o.GetFormalCharge() == -1 and o.GetDegree() == 1 for o in shared[0].GetNeighbors()
                          if o.GetSymbol() == "O"):
            return "O.co2"
        return "O.2" if double else "O.3"
    if symbol == "S":
        oxygens = sum(b.GetOtherAtom(a).GetSymbol() == "O" for b in double)
        return "S.o2" if oxygens > 1 else "S.o" if oxygens else "S.2" if sp2 else "S.3"
    return "P.3" if symbol == "P" else symbol


def write_mol2(path, resname, mol, names):
    """All atoms with coordinates, and bond orders as single, double or triple bonds, so that no reader has to guess."""
    from rdkit import Chem
    types = [_sybyl(a) for a in mol.GetAtoms()]
    plain = Chem.Mol(mol)
    Chem.Kekulize(plain, clearAromaticFlags=True)
    xyz = mol.GetConformer().GetPositions()
    with open(path, "w") as fh:
        fh.write(f"@<TRIPOS>MOLECULE\n{resname}\n{mol.GetNumAtoms()} {mol.GetNumBonds()} 1 0 0\nSMALL\nNO_CHARGES\n\n@<TRIPOS>ATOM\n")
        for i, (n, t, (x, y, z)) in enumerate(zip(names, types, xyz), 1):
            fh.write(f"{i:>7} {n:<8} {x:10.4f}{y:10.4f}{z:10.4f} {t:<8} 1 {resname:<6} {0:10.4f}\n")
        fh.write("@<TRIPOS>BOND\n")
        for i, b in enumerate(plain.GetBonds(), 1):
            fh.write(f"{i:>6} {b.GetBeginAtomIdx() + 1:>5} {b.GetEndAtomIdx() + 1:>5} {int(b.GetBondTypeAsDouble())}\n")
        fh.write(f"@<TRIPOS>SUBSTRUCTURE\n     1 {resname}      1\n")


# --- bonded terms -----------------------------------------------------------------------------

def terms(n, bonds):
    """Every angle and dihedral that the bonds make, and the pairs of atoms exactly three bonds apart."""
    near = [set() for _ in range(n)]
    for i, j in bonds:
        near[i].add(j)
        near[j].add(i)
    angles = [(i, j, k) for j in range(n) for i, k in combinations(sorted(near[j]), 2)]
    dihedrals = [(i, j, k, l) for j, k in bonds for i in sorted(near[j] - {k}) for l in sorted(near[k] - {j}) if i != l]
    closer = {frozenset(b) for b in bonds} | {frozenset((i, k)) for i, _, k in angles}
    pairs = sorted({(min(d[0], d[3]), max(d[0], d[3])) for d in dihedrals if frozenset((d[0], d[3])) not in closer})
    return {"bond": [tuple(b) for b in bonds], "angle": angles, "dihedral": dihedrals, "pair": pairs}


def fits(pattern, types):
    """Do atom types match those of a parameter, read in either direction? X stands for any type."""
    return any(all(p in ("X", t) for p, t in zip(pattern, way)) for way in (types, types[::-1]))


# --- results of quantum chemistry -------------------------------------------------------------

def read_charges(path, names, charge, resname):
    """Partial charges by atom name, from a mol2 file or from lines with a name and a charge."""
    text = open(path).read()
    if "@<TRIPOS>ATOM" in text:
        block = text.split("@<TRIPOS>ATOM")[1].split("@<TRIPOS>")[0]
        rows = [(f[1], f[8]) for f in map(str.split, block.splitlines()) if len(f) >= 9]
    else:
        rows = [tuple(f) for f in (l.split("#")[0].split() for l in text.splitlines()) if f]
        if any(len(r) != 2 for r in rows):
            stop(f"{resname}: {path} should be a mol2 file, or have one atom name and one charge on each line")
    try:
        found = {n: float(q) for n, q in rows}
    except ValueError:
        stop(f"{resname}: {path} has a charge that is not a number")
    if len(found) != len(rows):
        stop(f"{resname}: {path} lists an atom twice")
    if set(found) != set(names):
        show = lambda s: ", ".join(sorted(s)) or "none"
        stop(f"{resname}: the atoms in {path} are not those of the ligand (missing: {show(set(names) - set(found))}; unknown: "
             f"{show(set(found) - set(names))}). The names are in the qm folder of the build, in request.json")
    return whole([found[n] for n in names], charge, f"{resname}: the charges in {path}")


def whole(charges, charge, what):
    """The charges, with the rounding error (e.g. a sum of 0.999) put on the atom with the largest one."""
    off = charge - sum(charges)
    if abs(off) > 0.02:
        stop(f"{what} add up to {round(sum(charges), 3) + 0.0:+.3f}, but the ligand has charge {charge:+d}")
    big = max(range(len(charges)), key=lambda i: abs(charges[i]))
    return [round(q + off, 6) if i == big else q for i, q in enumerate(charges)]


def write_request(resname, charge, atoms, xyz, borrowed, sources):
    """The qm folder: what a quantum-chemical program needs, and which parameters are worth its time.

    ``atoms`` = dicts with name, element, type and charge; ``borrowed`` = dicts with kind, types, penalty and atoms."""
    os.makedirs("qm", exist_ok=True)
    real = [(a, p) for a, p in zip(atoms, xyz) if a["element"] != "LP"]  # a lone pair is no atom
    with open(f"qm/{resname}.xyz", "w") as fh:
        fh.write(f"{len(real)}\n{resname}: charge {charge}, multiplicity 1; from the structure, not optimised\n")
        for a, (x, y, z) in real:
            fh.write(f"{a['element']:<2} {x:12.5f}{y:12.5f}{z:12.5f}\n")
    json.dump({"resname": resname, "charge": charge, "multiplicity": 1, "geometry": f"{resname}.xyz", **sources, "atoms": atoms,
               "borrowed_parameters": sorted(borrowed, key=lambda b: -b["penalty"])}, open("qm/request.json", "w"), indent=1)
