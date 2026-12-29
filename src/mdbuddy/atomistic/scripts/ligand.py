"""GAFF parameters and AM1-BCC charges for one ligand; one mol2 file per copy in the structure.

usage: python ligand.py ligand.json      (written by MDBuddy; antechamber and parmchk2 must be on PATH)

Charges and parameters from quantum chemistry (qm_charges, qm_parameters) replace the automatic ones.
"""
import json
import re
import subprocess
import sys
from collections import Counter

from ligand_common import bonds_of, fits, molecules, read_charges, smiles, stop, terms, whole, write_request

POOR = 100  # parmchk2 penalty from which a borrowed parameter comes from a rather different molecule
KINDS = {"BOND": ("bond", 2), "ANGL": ("angle", 3), "DIHE": ("dihedral", 4), "IMPR": ("improper", 4)}


def run(cmd, name):
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print("$", " ".join(cmd), "\n" + p.stdout)
    if p.returncode:
        stop(f"{cmd[0]} failed for {name}, see above and sqm.out")


def read_frcmod(path):
    """(kind, atom types, line) of the bonded parameters. The types stand in columns of two characters."""
    out, kind = [], None
    for line in open(path).read().splitlines()[1:]:
        word = line.strip()[:4].upper()
        if word in KINDS and "-" not in line[:6]:
            kind = KINDS[word]
        elif word in ("MASS", "NONB", "CMAP", "HBON") or not line.strip():
            kind = None if line.strip() else kind
        elif kind:
            n = kind[1]
            out.append((kind[0], tuple(line[3 * i:3 * i + 2].strip() for i in range(n)), line.strip()))
    return out


def same(kind, a, b):
    """Is it the same parameter? The third atom of an AMBER improper is the central one, the others have no order."""
    if kind == "improper":
        outer = Counter(t for t in a[:2] + a[3:] if t != "X")
        return a[2] == b[2] and not outer - Counter(b[:2] + b[3:])
    return fits(a, b)


def main(cfg):
    name, ff, charge = cfg["resname"], cfg["forcefield"], cfg["charge"]
    copies, names, notes = molecules(cfg)
    from rdkit import Chem
    Chem.MolToMolFile(copies[0], f"{name}.sdf")
    run(["antechamber", "-i", f"{name}.sdf", "-fi", "sdf", "-o", f"{name}.mol2", "-fo", "mol2", "-nc", str(charge), "-at", ff,
         "-rn", name, "-pf", "y", "-dr", "no"] + ([] if cfg.get("qm_charges") else ["-c", "bcc"]), name)
    run(["parmchk2", "-i", f"{name}.mol2", "-f", "mol2", "-o", f"{name}.frcmod", "-s", ff], name)

    text = open(f"{name}.mol2").read()
    head, rest = text.split("@<TRIPOS>ATOM\n")
    rows, tail = rest.split("@<TRIPOS>BOND")
    rows = [r.split() for r in rows.strip().splitlines()]
    if len(rows) != len(names):
        stop(f"{name}: antechamber wrote {len(rows)} atoms instead of {len(names)}")
    types = [r[5] for r in rows]
    if cfg.get("qm_charges"):
        charges = read_charges(cfg["qm_charges"], names, charge, name)
        notes.append("charges from quantum chemistry (ligands: qm: charges)")
    else:
        charges = whole([float(r[8]) for r in rows], charge, f"{name}: the AM1-BCC charges")

    members = {k: v for k, v in terms(len(names), bonds_of(copies[0])).items() if k != "pair"}
    near = {a.GetIdx(): [b.GetIdx() for b in a.GetNeighbors()] for a in copies[0].GetAtoms()}
    members["improper"] = [(n[0], n[1], i, n[2]) for i, n in near.items() if len(n) == 3]  # the third one is the centre
    present = {k: sorted({tuple(types[i] for i in t) for t in v}) for k, v in members.items()}
    automatic = read_frcmod(f"{name}.frcmod")
    fitted = read_frcmod(cfg["qm_parameters"]) if cfg.get("qm_parameters") else []
    if cfg.get("qm_parameters") and not fitted:
        stop(f"{name}: {cfg['qm_parameters']} has no bonded parameters. It should be an AMBER frcmod file")
    unused = [line for kind, t, line in fitted if not any(same(kind, t, p) for p in present[kind])]
    if unused:
        stop(f"{name}: these parameters in {cfg['qm_parameters']} fit no atoms of the ligand (its atom types are "
             f"{', '.join(sorted(set(types)))}):\n  " + "\n  ".join(unused))
    if fitted:
        notes.append(f"{len(fitted)} line(s) of parameters from quantum chemistry (ligands: qm: parameters)")
    replaced = lambda kind, t: any(k == kind and same(kind, f, t) for k, f, _ in fitted)

    revise = [line for kind, t, line in automatic if "ATTN" in line and not replaced(kind, t)]
    if revise:
        stop(f"{name}: {ff} has no parameters for " + "; ".join(revise) + ". They need quantum chemistry: give the result as "
             "ligands: qm: parameters (an frcmod file)")
    # parameters that were missing in GAFF are taken from similar atoms; the score says how similar they are
    borrowed = []
    for kind, t, line in automatic:
        m = re.search(r"penalty score=\s*([\d.]+)", line)
        if m and not replaced(kind, t) and ("-".join(t), kind) not in {(b["types"], b["kind"]) for b in borrowed}:
            where = [[names[i] for i in x] for x in members[kind] if same(kind, t, tuple(types[i] for i in x))]
            borrowed.append({"kind": kind, "types": "-".join(t), "penalty": float(m.group(1)), "atoms": where})
    poor = sorted({(b["penalty"], b["types"]) for b in borrowed if b["penalty"] >= POOR}, reverse=True)
    if poor:
        notes.append(f"{len(poor)} parameters are borrowed from rather different atoms (GAFF types "
                     + ", ".join(f"{t}: {p:g}" for p, t in poor[:4]) + (", ..." if len(poor) > 4 else "")
                     + "). Check these torsions or angles before you trust the ligand's shape")

    for n, mol in enumerate(copies, start=1):
        xyz = mol.GetConformer().GetPositions()
        with open(f"{name}_{n}.mol2", "w") as fh:
            fh.write(head + "@<TRIPOS>ATOM\n")
            for i, (label, t, q, (x, y, z)) in enumerate(zip(names, types, charges, xyz), 1):
                fh.write(f"{i:>7} {label:<8} {x:10.4f}{y:10.4f}{z:10.4f} {t:<8} 1 {name:<6} {q:10.6f}\n")
            fh.write("@<TRIPOS>BOND" + tail)
    write_request(name, charge, [{"name": n, "element": a.GetSymbol(), "type": t, "charge": q} for n, a, t, q in
                                 zip(names, copies[0].GetAtoms(), types, charges)], copies[0].GetConformer().GetPositions(), borrowed,
                  {"forcefield": ff, "charges_from": "qm" if cfg.get("qm_charges") else "AM1-BCC"})
    json.dump({"resname": name, "copies": len(copies), "atoms": len(rows), "charge": charge, "forcefield": ff,
               "smiles": smiles(copies[0]), "highest_penalty": max((b["penalty"] for b in borrowed), default=0.0),
               "notes": notes, "terms": {k: ["-".join(t) for t in v] for k, v in present.items()},
               "qm_terms": [[k, "-".join(t)] for k, t, _ in fitted]}, open(f"{name}_result.json", "w"), indent=1)


if __name__ == "__main__":
    main(json.load(open(sys.argv[1])))
