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


def scalings(structure):
    """The (scee, scnb) pairs the 1-4 interactions of this system are scaled by, and how many use each."""
    counted = {}
    for d in structure.dihedrals:
        if d.type is not None and not d.ignore_end:
            k = (round(d.type.scee or 1.0, 6), round(d.type.scnb or 1.0, 6))
            counted[k] = counted.get(k, 0) + 1
    return counted


def unify_scee(structure, main):
    """Give every dihedral the same 1-4 charge scaling, and return a function that puts the old ones back.

    ParmEd refuses to write a GROMACS topology whose 1-4 charges are scaled differently from one dihedral to
    the next, which is what a glycoprotein is: GLYCAM scales by 1.0, the protein force field by 1.2. The
    difference is put back into the file afterwards, per pair, by fix_pairs.
    """
    types = {id(d.type): d.type for d in structure.dihedrals if d.type is not None}
    saved = [(t, t.scee) for t in types.values()]
    for t in types.values():
        t.scee = main
    return lambda: [setattr(t, "scee", v) for t, v in saved]


def fix_pairs(structure, path, main):
    """Write the parameters of every 1-4 pair into the GROMACS topology.

    AMBER scales the 1-4 Lennard-Jones energy per dihedral (1/scnb) and its charges by 1/scee. GROMACS has one
    factor of each for the whole file (fudgeLJ, fudgeQQ), so when a force field mixes them, as Lipid21 and
    GLYCAM do, the pairs would silently keep the wrong energy: thousands of kJ/mol. Each pair therefore gets
    its own parameters here, which GROMACS uses instead of the factors: sigma and epsilon (pair function 1),
    and where the charge scaling differs from the rest of the file, its own charges and factor as well
    (function 2, "extra LJ or Coulomb pair interaction").
    """
    text = open(path).read()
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
                scee = round(d.type.scee or 1.0, 6)
                if scee == main:
                    pairs[i + 1, j + 1] = ("1", f"{sigma:17.9e}{epsilon:17.9e}")
                else:  # its charges are scaled differently from the rest of the file, so they go in as well
                    pairs[i + 1, j + 1] = ("2", f"{1.0 / scee:14.9f}{a.charge:14.9f}{b.charge:14.9f}"
                                                f"{sigma:17.9e}{epsilon:17.9e}")
        rows, section = [], ""
        for line in chunk.splitlines():
            if line.lstrip().startswith("["):
                section = line.strip()
            f = line.split(";")[0].split()
            if section == "[ pairs ]" and len(f) == 3 and f[2] == "1" and f[0].isdigit() and f[1].isdigit():
                key = tuple(sorted((int(f[0]), int(f[1]))))
                # a pair that no dihedral of the AMBER file carries has no 1-4 interaction there either
                kind, values = pairs.pop(key, ("1", f"{0.3:17.9e}{0.0:17.9e}"))
                line = f"{f[0]:>6} {f[1]:>6}{kind:>6}" + values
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
    counted = scalings(s)
    main = max(counted.items(), key=lambda kv: kv[1])[0][0] if counted else 1.2
    restore = unify_scee(s, main) if len({scee for scee, _ in counted}) > 1 else None
    s.save("converted.top", overwrite=True)
    if restore:
        restore()
    if len(counted) > 1:
        fix_pairs(s, "converted.top", main)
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
def closest_contacts(structure, limit=1.2):
    """Pairs of heavy atoms that are not bonded and closer than the limit: always a mistake, never chemistry.

    A structure can hold a partly occupied ligand and a water in the same place, or two positions of a side
    chain, and keeping both puts two atoms on top of each other. Minimisation cannot undo that."""
    xyz = np.array(structure.coordinates)
    heavy = np.array([i for i, a in enumerate(structure.atoms) if a.atomic_number > 1])
    if not len(heavy):
        return []
    points = xyz[heavy]
    cells = {}
    for n, p in enumerate(np.floor(points / limit).astype(int)):
        cells.setdefault(tuple(p), []).append(n)
    bonded = {frozenset((b.atom1.idx, b.atom2.idx)) for b in structure.bonds}
    out = []
    for cell, members in cells.items():
        around = [m for dx in (-1, 0, 1) for dy in (-1, 0, 1) for dz in (-1, 0, 1)
                  for m in cells.get((cell[0] + dx, cell[1] + dy, cell[2] + dz), ())]
        for n in members:
            for m in around:
                i, j = heavy[n], heavy[m]
                if i < j and frozenset((i, j)) not in bonded and np.linalg.norm(points[n] - points[m]) < limit:
                    a, b = structure.atoms[i], structure.atoms[j]
                    out.append({"atoms": [f"{a.residue.name}{a.residue.number}.{a.name}",
                                          f"{b.residue.name}{b.residue.number}.{b.name}"],
                                "distance_A": round(float(np.linalg.norm(points[n] - points[m])), 2)})
    return sorted(out, key=lambda r: r["distance_A"])


mass = sum(a.mass for a in s.atoms)
json.dump({"atoms": len(s.atoms), "charge": round(float(sum(a.charge for a in s.atoms)), 6),
           "box_A": [round(float(b), 3) for b in s.box], "correction_maps": len({id(c.type) for c in s.cmaps}),
           "density_g_cm3": round(mass * 1.66053907e-24 / (cell_volume(s.box) * 1e-24), 3),
           "clashes": closest_contacts(s)[:8]},
          open("convert_result.json", "w"), indent=1)
