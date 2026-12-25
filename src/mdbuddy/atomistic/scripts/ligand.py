"""GAFF parameters and AM1-BCC charges for one ligand; one mol2 file per copy in the structure.

usage: python ligand.py ligand.json      (written by MDBuddy; antechamber and parmchk2 must be on PATH)

Bond orders, hydrogens and charge come from the SMILES, the coordinates of the heavy atoms from the structure.
"""
import json
import re
import subprocess
import sys

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.warning")
cfg = json.load(open(sys.argv[1]))
name, ff, charge = cfg["resname"], cfg["forcefield"], cfg["charge"]


def stop(text):
    print("LIGAND ERROR:", text)
    sys.exit(1)


def run(cmd):
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print("$", " ".join(cmd), "\n" + p.stdout)
    if p.returncode:
        stop(f"{cmd[0]} failed for {name}, see above and sqm.out")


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

copies, notes = [], []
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
    copies.append(Chem.AddHs(mol, addCoords=True))
centres = [c for c in Chem.FindMolChiralCenters(template, includeUnassigned=True) if c[1] == "?"]
if centres:
    notes.append(f"{len(centres)} stereocentre(s) not given in the SMILES; taken from the structure: "
                 + Chem.MolToSmiles(Chem.RemoveHs(copies[0])))

Chem.MolToMolFile(copies[0], f"{name}.sdf")
run(["antechamber", "-i", f"{name}.sdf", "-fi", "sdf", "-o", f"{name}.mol2", "-fo", "mol2", "-c", "bcc", "-nc", str(charge),
     "-at", ff, "-rn", name, "-pf", "y", "-dr", "no"])
run(["parmchk2", "-i", f"{name}.mol2", "-f", "mol2", "-o", f"{name}.frcmod", "-s", ff])
revise = [l.strip() for l in open(f"{name}.frcmod") if "ATTN" in l]
if revise:
    stop(f"{name}: {ff} has no parameters for " + "; ".join(revise))
# parameters that were missing in GAFF are taken from similar atoms; the score says how similar they are
borrowed = [(float(m.group(2)), m.group(1).strip()) for m in re.finditer(r"^(.{2,11}?)\s{2,}.*penalty score=\s*([\d.]+)",
                                                                           open(f"{name}.frcmod").read(), re.M)]
penalties = [p for p, _ in borrowed]
poor = sorted({(p, t) for p, t in borrowed if p >= 100}, reverse=True)
if poor:
    notes.append(f"{len(poor)} parameters are borrowed from rather different atoms (GAFF types "
                 + ", ".join(f"{t}: {p:g}" for p, t in poor[:4]) + (", ..." if len(poor) > 4 else "")
                 + "). Check these torsions or angles before you trust the ligand's shape")

text = open(f"{name}.mol2").read()
head, rest = text.split("@<TRIPOS>ATOM\n")
rows, tail = rest.split("@<TRIPOS>BOND")
rows = [r.split() for r in rows.strip().splitlines()]
# the charges are rounded and add up to e.g. 0.999: put the rest on the atom with the largest charge
off = charge - sum(float(r[8]) for r in rows)
big = max(range(len(rows)), key=lambda i: abs(float(rows[i][8])))
rows[big][8] = f"{float(rows[big][8]) + off:.6f}"

for n, mol in enumerate(copies, start=1):
    # atoms of this copy in the order of the first one
    match = mol.GetSubstructMatch(copies[0]) if n > 1 else tuple(range(len(rows)))
    if len(match) != len(rows):
        stop(f"copy {n} of {name} does not match the first one")
    xyz = mol.GetConformer().GetPositions()
    with open(f"{name}_{n}.mol2", "w") as fh:
        fh.write(head + "@<TRIPOS>ATOM\n")
        for r, i in zip(rows, match):
            x, y, z = xyz[i]
            fh.write(f"{r[0]:>7} {r[1]:<8} {x:10.4f}{y:10.4f}{z:10.4f} {r[5]:<8} 1 {name:<6} {float(r[8]):10.6f}\n")
        fh.write("@<TRIPOS>BOND" + tail)
json.dump({"resname": name, "copies": len(copies), "atoms": len(rows), "charge": charge, "forcefield": ff,
           "smiles": Chem.MolToSmiles(Chem.RemoveHs(copies[0])), "highest_penalty": max(penalties, default=0.0),
           "notes": notes}, open(f"{name}_result.json", "w"), indent=1)
