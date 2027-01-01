"""Finish the AMBER topology and translate it to GROMACS.

usage: python convert.py convert.json      (written by MDBuddy)

Restores the full-precision coordinates and the box, applies hydrogen mass repartitioning if asked for,
writes AMBER (prmtop, rst7) and GROMACS (top, gro) files, position restraints and index groups.
"""
import copy
import json
import math
import re
import sys
import warnings

import numpy as np
import parmed

warnings.simplefilter("ignore")
cfg = json.load(open(sys.argv[1]))
s = parmed.load_file(cfg["prmtop"], cfg["rst7"])
data = np.load(cfg["coordinates"])
if len(s.atoms) != len(data["xyz"]):
    sys.exit(f"CONVERT ERROR: {len(s.atoms)} atoms in the topology, {len(data['xyz'])} in the coordinates")
labels = [f"{a.residue.name}:{a.name}" for a in s.atoms]
if labels != list(data["labels"]):
    i = next(i for i, (x, y) in enumerate(zip(labels, data["labels"])) if x != y)
    sys.exit(f"CONVERT ERROR: the two tleap runs differ at atom {i + 1}: {labels[i]} and {data['labels'][i]}")
s.coordinates = data["xyz"]
s.box = list(data["box"])
if cfg["repartition_masses"]:
    parmed.tools.HMassRepartition(s, 3.024).execute()
s.save("system.prmtop", overwrite=True)
s.save("system.rst7", overwrite=True)

def cell_volume(box):
    """Volume of the cell in A^3 from three lengths and three angles (a truncated octahedron holds 77 % of its cube)."""
    a, b, c = (float(v) for v in box[:3])
    al, be, ga = (math.radians(float(v)) for v in box[3:])
    return a * b * c * math.sqrt(max(0.0, 1 - math.cos(al) ** 2 - math.cos(be) ** 2 - math.cos(ga) ** 2
                                     + 2 * math.cos(al) * math.cos(be) * math.cos(ga)))


def fix_pairs(structure, path):
    """Write the parameters of every 1-4 pair into the GROMACS topology.

    AMBER scales the 1-4 Lennard-Jones energy per dihedral (1/scnb). GROMACS has one factor for the whole
    file (fudgeLJ), so when a force field mixes factors, as Lipid21 does, ParmEd writes fudgeLJ = 1 and the
    pairs keep their full energy: a silent error of thousands of kJ/mol. Each pair therefore gets its own
    sigma and epsilon here, which GROMACS uses instead of the factor.
    """
    text = open(path).read()
    if re.search(r"^\[ defaults \]\n(?:;.*\n)*\s*\S+\s+\S+\s+\S+\s+1(?:\.0*)?\s", text, re.M) is None:
        return  # one factor fits the whole file; ParmEd wrote it into [ defaults ]
    parts = [part for part, _ in structure.split()]
    chunks = re.split(r"(?m)^(?=\[ moleculetype \])", text)
    if len(chunks) - 1 != len(parts):
        sys.exit(f"CONVERT ERROR: {len(chunks) - 1} molecules in the topology, {len(parts)} in the AMBER file")
    out = [chunks[0]]
    for part, chunk in zip(parts, chunks[1:]):
        atoms = re.search(r"^\[ atoms \]\n(.*?)(?=^\[|\Z)", chunk, re.M | re.S)
        written = sum(1 for l in atoms.group(1).splitlines() if len(l.split(";")[0].split()) >= 7) if atoms else 0
        if written != len(part.atoms):
            sys.exit(f"CONVERT ERROR: a molecule has {written} atoms in the topology and {len(part.atoms)} in the AMBER file")
        pairs = {}
        for d in part.dihedrals:
            if not d.ignore_end and d.type is not None:
                i, j = sorted((d.atom1.idx, d.atom4.idx))
                a, b = part.atoms[i], part.atoms[j]
                sigma = (a.sigma + b.sigma) / 20  # Angstrom radii -> nm diameter
                epsilon = math.sqrt(a.epsilon * b.epsilon) * 4.184 / (d.type.scnb or 1.0)
                pairs[i + 1, j + 1] = f"{sigma:17.9e}{epsilon:17.9e}"
        rows, section = [], ""
        for line in chunk.splitlines():
            if line.lstrip().startswith("["):
                section = line.strip()
            f = line.split(";")[0].split()
            if section == "[ pairs ]" and len(f) == 3 and f[2] == "1" and f[0].isdigit() and f[1].isdigit():
                key = tuple(sorted((int(f[0]), int(f[1]))))
                # a pair that no dihedral of the AMBER file carries has no 1-4 interaction there either
                line = f"{f[0]:>6} {f[1]:>6}     1" + pairs.pop(key, f"{0.3:17.9e}{0.0:17.9e}")
            rows.append(line)
        if pairs:
            sys.exit(f"CONVERT ERROR: {len(pairs)} 1-4 pairs of the AMBER file are missing from the topology")
        out.append("\n".join(rows) + "\n")
    open(path, "w").write("".join(out))


n_solute, n_lipid = cfg["solute_atoms"], cfg["lipid_atoms"]
BACKBONE = ("N", "CA", "C", "O", "P", "C4'", "O3'")
solute = [a for a in s.atoms[:n_solute] if a.atomic_number > 1]
polymer = set(cfg["polymer_residues"])
is_backbone = lambda a: a.name in BACKBONE and a.residue.name in polymer
json.dump({"backbone": [a.idx for a in solute if is_backbone(a)],
           "sidechain": [a.idx for a in solute if not is_backbone(a)],
           "lipid": [a.idx for a in s.atoms[n_solute:n_solute + n_lipid]
                     if a.name == "P31" or a.residue.name == "CHL" and a.name == "O1"]}, open("restraints.json", "w"))
if "gromacs" in cfg["engines"]:
    if s.cmaps:
        # ff19SB has a correction map per amino acid. GROMACS finds maps by atom type, and all amino acids
        # share the type XC, so without this only one map would be used, for every residue.
        types = {}
        for c in s.cmaps:
            name = types.setdefault(id(c.type), f"XC{len(types)}")
            t = copy.copy(c.atom3.atom_type)
            t.name = c.atom3.type = name
            c.atom3.atom_type = t
    s.save("converted.top", overwrite=True)
    fix_pairs(s, "converted.top")
    s.save("system.gro", overwrite=True, precision=6)

    # position restraints, scaled in the mdp files with -DPOSRES_FC_BB=... and so on
    text = open("converted.top").read()
    parts = re.split(r"(?m)^(?=\[ (?:moleculetype|system) \])", text)
    elements = {}  # atomic number by residue and atom name: hydrogens cannot be told by mass or name alone
    for a in s.atoms[:n_solute]:
        elements[a.residue.name, a.name] = a.atomic_number
    out = []
    for part in parts:
        if part.startswith("[ moleculetype ]"):
            atoms = part.split("[ atoms ]")[1].split("\n[")[0]
            lines = []
            for row in atoms.splitlines():
                f = row.split(";")[0].split()
                if len(f) < 8:
                    continue
                number, residue, name = f[0], f[3], f[4]
                if elements.get((residue, name), 0) > 1:
                    k = "POSRES_FC_BB" if name in BACKBONE and residue in polymer else "POSRES_FC_SC"
                    lines.append(f"{number:>6} 1 {k} {k} {k}")
                elif name == "P31" or residue == "CHL" and name == "O1":
                    lines.append(f"{number:>6} 1 0 0 POSRES_FC_LIPID")
            if lines:
                part = part.rstrip("\n") + "\n\n#ifdef POSRES\n[ position_restraints ]\n" + "\n".join(lines) + "\n#endif\n\n"
        out.append(part)
    open("topol.top", "w").write("".join(out))

    groups = {"SOLU": range(n_solute), "MEMB": range(n_solute, n_solute + n_lipid),
              "SOLV": range(n_solute + n_lipid, len(s.atoms)), "System": range(len(s.atoms))}
    backbone = [a.idx for a in solute if is_backbone(a)]
    with open("index.ndx", "w") as fh:
        for name, members in [*groups.items(), ("Backbone", backbone)]:
            if len(members):
                rows = [f"{i + 1}" for i in members]
                fh.write(f"[ {name} ]\n" + "\n".join(" ".join(rows[i:i + 15]) for i in range(0, len(rows), 15)) + "\n")
mass = sum(a.mass for a in s.atoms)
json.dump({"atoms": len(s.atoms), "charge": round(float(sum(a.charge for a in s.atoms)), 3),
           "box_A": [round(float(b), 3) for b in s.box], "correction_maps": len({id(c.type) for c in s.cmaps}),
           "density_g_cm3": round(mass * 1.66053907e-24 / (cell_volume(s.box) * 1e-24), 3)},
          open("convert_result.json", "w"), indent=1)
