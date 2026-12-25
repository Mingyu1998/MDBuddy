"""Translate the GROMACS topology with CHARMM36m to AMBER, and write index groups.

usage: python charmm_convert.py charmm_convert.json      (written by MDBuddy)
"""
import json
import sys
import warnings

import numpy as np
import parmed

warnings.simplefilter("ignore")
cfg = json.load(open(sys.argv[1]))
s = parmed.load_file("system.top", xyz="system.gro")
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
n = cfg["solute_atoms"]
BACKBONE = ("N", "CA", "C", "O", "P", "C4'", "O3'")
solute = [a for a in s.atoms[:n] if a.atomic_number > 1]
json.dump({"backbone": [a.idx for a in solute if a.name in BACKBONE],
           "sidechain": [a.idx for a in solute if a.name not in BACKBONE], "lipid": []}, open("restraints.json", "w"))
groups = {"SOLU": range(n), "SOLV": range(n, len(s.atoms)), "System": range(len(s.atoms)),
          "Backbone": [a.idx for a in solute if a.name in BACKBONE]}
with open("index.ndx", "w") as fh:
    for name, members in groups.items():
        rows = [str(i + 1) for i in members]
        if rows:
            fh.write(f"[ {name} ]\n" + "\n".join(" ".join(rows[i:i + 15]) for i in range(0, len(rows), 15)) + "\n")
json.dump({"atoms": len(s.atoms), "charge": round(float(sum(a.charge for a in s.atoms)), 3),
           "box_A": [round(float(b), 3) for b in s.box], "correction_maps": len(s.cmap_types)},
          open("convert_result.json", "w"), indent=1)
