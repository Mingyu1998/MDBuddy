"""One modified residue for a covalent ligand: AM1-BCC charges on a capped model, GAFF for the ligand part.

usage: python covalent.py covalent.json      (written by MDBuddy; antechamber and parmchk2 must be on PATH)

The capped model (ACE - the residue with its ligand - NME) comes out of the structure. Its charges are fitted
with the junction in place; the backbone then takes the charges of the protein force field, so the peptide bonds
either side are as everywhere else, and the rest is shifted to keep the residue's charge whole. The protein part
keeps the force field's own atom types, the ligand part gets GAFF ones; only what spans the junction needs new
parameters, and parmchk2 says how far it had to look for them.
"""
import json
import re
import subprocess
import sys

from ligand_common import bonds_of, fits, molecules, read_charges, smiles, stop, terms, write_request

POOR = 100      # parmchk2 penalty from which a borrowed parameter comes from a rather different molecule


def run(cmd, name):
    out = subprocess.run(cmd, capture_output=True, text=True)
    if out.returncode:
        stop(f"{name}: {cmd[0]} failed\n{out.stdout[-2000:]}{out.stderr[-2000:]}")
    return out.stdout


def library(path, residue):
    """(types, charges) by atom name, from an AMBER residue library (.lib)."""
    text = open(path).read()
    m = re.search(rf"(?ms)^!entry\.{residue}\.unit\.atoms table.*?\n(.*?)^!entry", text)
    if not m:
        stop(f"{path} has no residue {residue}")
    rows = [l.split() for l in m.group(1).splitlines() if l.strip().startswith('"')]
    types = {r[0].strip('"'): r[1].strip('"') for r in rows}
    charges = {r[0].strip('"'): float(r[-1]) for r in rows}
    return types, charges


def read_frcmod(path):
    """(kind, atom types, the line) for every parameter in an frcmod file."""
    kinds = {"BOND": "bond", "ANGLE": "angle", "DIHE": "dihedral", "IMPROPER": "improper"}
    out, kind = [], None
    for line in open(path):
        if line.strip() in kinds:
            kind = kinds[line.strip()]
        elif line.strip() in ("MASS", "NONBON"):
            kind = None
        elif kind and line.strip():
            width = {"bond": 2, "angle": 3, "dihedral": 4, "improper": 4}[kind]
            types = [line[i * 3:i * 3 + 2].strip() for i in range(width)]
            if all(types):
                out.append((kind, tuple(types), line.rstrip()))
    return out


def join(residue, ligand, unit):
    """One molecule out of the capped residue and the ligand, joined where each has its `[*]`."""
    from rdkit import Chem
    parts = []
    for text in (residue, ligand):
        mol = Chem.MolFromSmiles(text)
        if mol is None:
            stop(f"{unit}: RDKit cannot read the SMILES {text}")
        dummies = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
        if len(dummies) != 1 or len(mol.GetAtomWithIdx(dummies[0]).GetNeighbors()) != 1:
            stop(f"{unit}: the SMILES {text} has to mark one bond with a single `[*]`")
        parts.append((mol, dummies[0]))
    combined = Chem.RWMol(Chem.CombineMols(parts[0][0], parts[1][0]))
    offset = parts[0][0].GetNumAtoms()
    marks = [parts[0][1], parts[1][1] + offset]
    partners = [combined.GetAtomWithIdx(m).GetNeighbors()[0].GetIdx() for m in marks]
    combined.AddBond(partners[0], partners[1], Chem.BondType.SINGLE)
    for m in sorted(marks, reverse=True):
        combined.RemoveAtom(m)
    mol = combined.GetMol()
    Chem.SanitizeMol(mol)
    return Chem.MolToSmiles(mol)


def main(cfg):
    unit, charge = cfg["unit"], cfg["charge"]
    cfg = {**cfg, "smiles": join(cfg["residue_smiles"], cfg["ligand_smiles"], unit)}
    copies, names, notes = molecules({**cfg, "resname": unit, "copies": [cfg["model"]]})
    mol = copies[0]
    from rdkit import Chem
    Chem.MolToMolFile(mol, f"{unit}_model.sdf")
    run(["antechamber", "-i", f"{unit}_model.sdf", "-fi", "sdf", "-o", f"{unit}_model.mol2", "-fo", "mol2", "-nc",
         str(charge), "-at", cfg["forcefield"], "-rn", unit, "-pf", "y", "-dr", "no"]
        + ([] if cfg.get("qm_charges") else ["-c", "bcc"]), unit)
    rows = [r.split() for r in open(f"{unit}_model.mol2").read().split("@<TRIPOS>ATOM\n")[1]
            .split("@<TRIPOS>BOND")[0].strip().splitlines()]
    if len(rows) != len(names):
        stop(f"{unit}: antechamber wrote {len(rows)} atoms instead of {len(names)}")
    gaff_types = [r[5] for r in rows]
    fitted_charges = read_charges(cfg["qm_charges"], names, charge, unit) if cfg.get("qm_charges") else \
        [float(r[8]) for r in rows]
    if cfg.get("qm_charges"):
        notes.append("charges from quantum chemistry (ligands: qm: charges)")

    # which atom is what: the caps go, the protein part keeps the force field's types, the rest is the ligand
    near = {a.GetIdx(): [n.GetIdx() for n in a.GetNeighbors()] for a in mol.GetAtoms()}
    index = {n: i for i, n in enumerate(names)}
    caps = set(cfg["caps"])
    for name in caps:
        if name not in index:
            stop(f"{unit}: the capped model has no atom {name}")
    dropped = {index[n] for n in caps}
    dropped |= {h for n in caps for h in near[index[n]] if mol.GetAtomWithIdx(h).GetAtomicNum() == 1}
    protein_types, protein_charges = library(cfg["library"], cfg["library_residue"])
    hydrogens = cfg["hydrogen_names"]          # {heavy atom: the names its hydrogens have in the force field}
    backbone = set(cfg["backbone"])
    final_names, final_types, parts = list(names), list(gaff_types), {}
    for i, name in enumerate(names):
        if i in dropped:
            continue
        if name in protein_types:              # an atom of the amino acid
            parts[i] = "protein"
            final_types[i] = protein_types[name]
            for j, h in zip([x for x in near[i] if mol.GetAtomWithIdx(x).GetAtomicNum() == 1
                             and x not in dropped], hydrogens.get(name, [])):
                final_names[j], final_types[j], parts[j] = h, protein_types.get(h, final_types[j]), "protein"
        else:
            parts.setdefault(i, "ligand")
    for i in list(parts):
        if parts[i] == "protein" and final_names[i] not in protein_types:
            stop(f"{unit}: {final_names[i]} is not an atom of {cfg['library_residue']}")

    keep = [i for i in range(len(names)) if i not in dropped]
    # the backbone keeps the force field's charges; what is left over is spread over the other atoms
    free = [i for i in keep if final_names[i] not in backbone]
    fixed = sum(protein_charges[final_names[i]] for i in keep if final_names[i] in backbone)
    rest = sum(fitted_charges[i] for i in free)
    shift = (charge - fixed - rest) / max(len(free), 1)
    charges = {i: (protein_charges[final_names[i]] if final_names[i] in backbone else fitted_charges[i] + shift)
               for i in keep}
    if abs(shift) > 0.02:
        notes.append(f"the fitted charges had to move by {shift:+.3f} e each to keep the residue's charge whole, "
                     "which is more than usual; charges from quantum chemistry (ligands: qm: charges) would be better")

    # parameters: only what touches a GAFF type is new, because GAFF writes its types in small letters and the
    # protein force field in capitals
    write_mol2(f"{unit}_unit.mol2", unit, mol, keep, final_names, final_types, charges)
    run(["parmchk2", "-i", f"{unit}_unit.mol2", "-f", "mol2", "-o", f"{unit}_all.frcmod", "-s", cfg["forcefield"]], unit)
    automatic = read_frcmod(f"{unit}_all.frcmod")
    new = [(kind, t, line) for kind, t, line in automatic if any(x.islower() for x in "".join(t))]
    extra = read_frcmod(cfg["qm_parameters"]) if cfg.get("qm_parameters") else []
    replaced = lambda kind, t: any(k == kind and fits(f, t) for k, f, _ in extra)
    revise = [line for kind, t, line in new if "ATTN" in line and not replaced(kind, t)]
    if revise:
        stop(f"{unit}: {cfg['forcefield']} has no parameters for " + "; ".join(revise) + ". They need quantum "
             "chemistry: give the result as ligands: qm: parameters (an frcmod file)")
    borrowed = []
    for kind, t, line in new:
        m = re.search(r"penalty score=\s*([\d.]+)", line)
        if m and not replaced(kind, t) and float(m.group(1)) > 0:
            borrowed.append({"kind": kind, "types": "-".join(t), "penalty": float(m.group(1))})
    poor = sorted({(b["penalty"], b["types"]) for b in borrowed if b["penalty"] >= POOR}, reverse=True)
    if poor:
        notes.append(f"{len(poor)} parameters of the ligand part or the bond to the protein are borrowed from rather "
                     "different atoms (GAFF types " + ", ".join(f"{t}: {p:g}" for p, t in poor[:4])
                     + (", ..." if len(poor) > 4 else "") + "). Check these torsions or angles before you trust the "
                     "shape of that part")
    lines = [l for _, _, l in new] + [l for _, _, l in extra]
    with open(f"{unit}.frcmod", "w") as fh:
        fh.write(f"parameters for the residue {unit}, from parmchk2; only the ones that touch a GAFF type\n")
        for section, kind in (("MASS", None), ("BOND", "bond"), ("ANGLE", "angle"), ("DIHE", "dihedral"),
                              ("IMPROPER", "improper"), ("NONBON", None)):
            fh.write(f"{section}\n")
            for k, _, line in list(new) + list(extra):
                if k == kind:
                    fh.write(line + "\n")
            fh.write("\n")

    atoms = [{"name": final_names[i], "element": mol.GetAtomWithIdx(i).GetSymbol(), "type": final_types[i],
              "charge": round(charges[i], 6), "part": parts.get(i, "ligand")} for i in keep]
    write_request(unit, charge, atoms, [mol.GetConformer().GetPositions()[i] for i in keep], borrowed,
                  {"forcefield": cfg["forcefield"], "charges_from": "qm" if cfg.get("qm_charges") else "AM1-BCC",
                   "note": "a covalent ligand: this is the whole modified residue, without its caps"})
    json.dump({"resname": cfg["resname"], "unit": unit, "copies": 1, "atoms": len(keep), "charge": charge,
               "forcefield": f"{cfg['forcefield']} + {cfg['library_residue']} of the protein force field",
               "smiles": smiles(mol), "charge_shift_per_atom": round(shift, 6),
               "highest_penalty": max((b["penalty"] for b in borrowed), default=0.0),
               "protein_atoms": sum(1 for a in atoms if a["part"] == "protein"),
               "ligand_atoms": sum(1 for a in atoms if a["part"] == "ligand"),
               "terms": {}, "notes": notes}, open(f"{cfg['resname']}_result.json", "w"), indent=1)


def write_mol2(path, unit, mol, keep, names, types, charges):
    """The modified residue on its own: the atoms that are left, with their types and charges."""
    xyz = mol.GetConformer().GetPositions()
    renumber = {old: i + 1 for i, old in enumerate(keep)}
    bonds = [(renumber[a], renumber[b], mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble())
             for a, b in bonds_of(mol) if a in renumber and b in renumber]
    kind = {1.0: "1", 2.0: "2", 3.0: "3", 1.5: "ar"}
    with open(path, "w") as fh:
        fh.write(f"@<TRIPOS>MOLECULE\n{unit}\n{len(keep)} {len(bonds)} 1 0 0\nSMALL\nUSER_CHARGES\n\n@<TRIPOS>ATOM\n")
        for old in keep:
            x, y, z = xyz[old]
            fh.write(f"{renumber[old]:>7} {names[old]:<8}{x:10.4f}{y:10.4f}{z:10.4f} {types[old]:<8} 1 {unit:<6}"
                     f"{charges[old]:10.6f}\n")
        fh.write("@<TRIPOS>BOND\n")
        for i, (a, b, order) in enumerate(bonds, 1):
            fh.write(f"{i:>6}{a:>6}{b:>6} {kind.get(order, '1')}\n")
        fh.write(f"@<TRIPOS>SUBSTRUCTURE\n     1 {unit:<8}    1 TEMP              0 ****  ****    0 ROOT\n")


if __name__ == "__main__":
    main(json.load(open(sys.argv[1])))
