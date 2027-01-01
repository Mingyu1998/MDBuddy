"""Translate the GROMACS topology with CHARMM36m to AMBER, and write index groups.

usage: python charmm_convert.py charmm_convert.json      (written by MDBuddy)
"""
import json
import math
import sys
import warnings


def cell_volume(box):
    """Volume of the cell in A^3 from three lengths and three angles (a truncated octahedron holds 77 % of its cube)."""
    a, b, c = (float(v) for v in box[:3])
    al, be, ga = (math.radians(float(v)) for v in box[3:])
    return a * b * c * math.sqrt(max(0.0, 1 - math.cos(al) ** 2 - math.cos(be) ** 2 - math.cos(ga) ** 2
                                     + 2 * math.cos(al) * math.cos(be) * math.cos(ga)))


def explicit_impropers(text):
    """The topology with the numbers of every improper written into its line.

    ParmEd looks impropers up by their atom types in alphabetical order. The order has a meaning, though: CHARMM36 has
    C-CT2-NH1-O (by O-X-X-C) with 120 and NH1-O-CT2-C with 20 kcal/mol/rad^2, and ParmEd gives every glycine the
    second one. So they are looked up here as GROMACS does it: in the order given or its reverse, X only as a fallback."""
    known, types, section, out = {}, {}, "", []
    for line in text.splitlines():
        f = line.split(";")[0].split()
        if line.lstrip().startswith("["):
            section = line.strip().strip("[] ")
            types = {} if section == "moleculetype" else types
        elif section == "dihedraltypes" and len(f) >= 7 and f[4] == "2":
            known[tuple(f[:4])] = f[5:7]
        elif section == "atoms" and len(f) >= 7:
            types[f[0]] = f[1]
        elif section == "dihedrals" and len(f) == 5 and f[4] == "2":
            t = tuple(types[i] for i in f[:4])
            found = known.get(t) or known.get(t[::-1])
            if not found:
                fits = [k for k in known if "X" in k and any(all(a in ("X", b) for a, b in zip(k, way)) for way in (t, t[::-1]))]
                if not fits:
                    sys.exit(f"CONVERT ERROR: no parameters for the improper {' '.join(t)}")
                found = known[min(fits, key=lambda k: k.count("X"))]
            line = " ".join(f + found)
        out.append(line)
    return "\n".join(out) + "\n"


def main(cfg):
    import numpy as np
    import parmed
    warnings.simplefilter("ignore")
    with open("for_parmed.top", "w") as fh:
        fh.write(explicit_impropers(open("system.top").read()))
    s = parmed.load_file("for_parmed.top", xyz="system.gro")
    if "amber" in cfg["engines"]:
        c = parmed.amber.ChamberParm.from_structure(s)
        if cfg["repartition_masses"]:
            parmed.tools.HMassRepartition(c, 3.024).execute()
        length, angles = s.box[0], np.array(s.box[3:])
        if not np.allclose(angles, 90):
            # a truncated octahedron: GROMACS' cell vectors a, b, c have the angles 70.5, 109.5, 70.5. AMBER wants
            # 109.47 three times, which are the vectors a, c, -b of the same lattice, turned by -60 degrees about x
            if not np.allclose(angles, [70.5288, 109.4712, 70.5288], atol=0.01):
                sys.exit(f"CONVERT ERROR: AMBER cannot use a box with the angles {angles}")
            cos, sin = 0.5, -np.sqrt(3) / 2
            turned = s.coordinates @ np.array([[1, 0, 0], [0, cos, -sin], [0, sin, cos]]).T
            c.coordinates = turned
            c.box = [length] * 3 + [109.4712190] * 3
        c.save("system.prmtop", overwrite=True)
        c.save("system.rst7", overwrite=True)
    n, n_lipid = cfg["solute_atoms"], cfg.get("lipid_atoms", 0)
    BACKBONE = ("N", "CA", "C", "O", "P", "C4'", "O3'")
    solute = [a for a in s.atoms[:n] if a.atomic_number > 1]
    ligands = set(cfg.get("ligand_residues", ()))  # a ligand can have atoms called N, C or O too
    is_backbone = lambda a: a.name in BACKBONE and a.residue.name not in ligands
    json.dump({"backbone": [a.idx for a in solute if is_backbone(a)],
               "sidechain": [a.idx for a in solute if not is_backbone(a)],
               # the height of a lipid is held by its phosphate, or by the hydroxyl oxygen of a sterol
               "lipid": [a.idx for a in s.atoms[n:n + n_lipid] if a.name in ("P", "O3")]}, open("restraints.json", "w"))
    groups = {"SOLU": range(n), "MEMB": range(n, n + n_lipid), "SOLV": range(n + n_lipid, len(s.atoms)),
              "System": range(len(s.atoms)), "Backbone": [a.idx for a in solute if is_backbone(a)]}
    with open("index.ndx", "w") as fh:
        for name, members in groups.items():
            rows = [str(i + 1) for i in members]
            if rows:
                fh.write(f"[ {name} ]\n" + "\n".join(" ".join(rows[i:i + 15]) for i in range(0, len(rows), 15)) + "\n")
    mass = sum(a.mass for a in s.atoms)
    json.dump({"atoms": len(s.atoms), "charge": round(float(sum(a.charge for a in s.atoms)), 6),
               "box_A": [round(float(b), 3) for b in s.box], "correction_maps": len(s.cmap_types),
               "density_g_cm3": round(mass * 1.66053907e-24 / (cell_volume(s.box) * 1e-24), 3)},
              open("convert_result.json", "w"), indent=1)


if __name__ == "__main__":
    main(json.load(open(sys.argv[1])))
