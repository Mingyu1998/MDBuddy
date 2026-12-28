"""A ligand as a mol2 file for the CGenFF program: all hydrogens, bond orders, and the atom names of the structure.

usage: python ligand_mol2.py ligand_mol2.json      (written by MDBuddy)
"""
import json
import sys

from ligand_common import bonds_of, molecules, smiles, write_mol2

cfg = json.load(open(sys.argv[1]))
name = cfg["resname"]
copies, names, notes = molecules(cfg)
write_mol2(f"{name}.mol2", name, copies[0], names)
json.dump({"names": names, "elements": [a.GetAtomicNum() for a in copies[0].GetAtoms()],
           "symbols": [a.GetSymbol() for a in copies[0].GetAtoms()], "bonds": bonds_of(copies[0]),
           "smiles": smiles(copies[0]), "notes": notes,
           "copies": [m.GetConformer().GetPositions().round(4).tolist() for m in copies]}, open(f"{name}_molecule.json", "w"))
