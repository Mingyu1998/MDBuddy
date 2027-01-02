"""Replace water molecules by salt ions, chosen at random with a fixed seed.

usage: python place_ions.py ions.json      (written by MDBuddy)

tleap's own addIonsRand gives another result every time, so the ions are placed here. Reads the solvated
system, writes the ions and the remaining water as PDB files for the final tleap run, and all coordinates
in full precision (PDB files are rounded to 0.001 A).
"""
import json
import sys

import numpy as np
import parmed
from scipy.spatial import cKDTree

cfg = json.load(open(sys.argv[1]))
s = parmed.load_file(cfg["prmtop"], cfg["rst7"])
if cfg.get("coordinates"):  # the relaxed positions, in the same frame as this topology
    data = np.load(cfg["coordinates"])
    if len(data["xyz"]) != len(s.atoms):
        sys.exit(f"IONS ERROR: {len(s.atoms)} atoms in the topology, {len(data['xyz'])} in {cfg['coordinates']}")
    s.coordinates = data["xyz"]
xyz = s.coordinates.copy()
water = [r for r in s.residues if r.name == "WAT"]
rest = np.array([a.idx for r in s.residues if r.name != "WAT" for a in r.atoms])
expected = cfg.get("expected_solute_atoms")
if expected is not None and len(rest) != expected:
    sys.exit(f"IONS ERROR: the topology has {len(rest)} atoms for the solute and the lipids, but {expected} were given to "
             f"tleap ({expected - len(rest):+d}). tleap drops the atoms of a residue it does not know without saying so, "
             "so the system would be wrong. Look in solvate.log for the residue it complained about, and check that every "
             "lipid in the spec is one that `mdbuddy atomistic lipids` lists")


def ideal_water():
    """Give every water the exact shape of its model: the stored water boxes are rounded, and hydrogens that
    tleap added to crystal waters are only roughly placed."""
    length = {}
    for b in {b for a in water[0].atoms for b in a.bonds}:
        length[frozenset((b.atom1.name, b.atom2.name))] = b.type.req
    oh, hh = length[frozenset(("O", "H1"))], length[frozenset(("H1", "H2"))]
    names = [a.name for a in water[0].atoms]
    if any([a.name for a in r.atoms] != names for r in water):
        sys.exit("IONS ERROR: water molecules with different atoms")
    index = {n: np.array([r.atoms[i].idx for r in water]) for i, n in enumerate(names)}
    unit = lambda v: v / np.linalg.norm(v, axis=1, keepdims=True)
    o = xyz[index["O"]]
    u, v = unit(xyz[index["H1"]] - o), unit(xyz[index["H2"]] - o)
    axis, across = unit(u + v), unit(u - v)
    half = np.arcsin(hh / 2 / oh)
    xyz[index["H1"]] = o + oh * (np.cos(half) * axis + np.sin(half) * across)
    xyz[index["H2"]] = o + oh * (np.cos(half) * axis - np.sin(half) * across)
    if "EPW" in index:
        xyz[index["EPW"]] = o + length[frozenset(("O", "EPW"))] * axis


ideal_water()
charge = sum(a.charge for a in s.atoms)
q = int(round(charge))
if abs(charge - q) > 0.01:
    sys.exit(f"IONS ERROR: the solute has the fractional charge {charge:.3f}")

# neutralise and add salt with the SPLIT rule: n0 pairs for the bulk concentration, the solute charge is
# shared between fewer co-ions and more counter-ions (Machado & Pantano 2020)
n0 = cfg["concentration"] * len(water) / 55.5
cation = int(round(max(n0 - q / 2, 0)))
anion = cation + q
if anion < 0:
    cation, anion = -q, 0

heavy = rest[[s.atoms[i].atomic_number > 1 for i in rest]] if len(rest) else rest
oxygen = np.array([r.atoms[0].idx for r in water])
box = np.array(s.box[:3])
rect = np.allclose(s.box[3:], 90)


def nearest(points, others):
    """Shortest distance from each point to any of the others (periodic for rectangular boxes)."""
    if rect:
        return cKDTree(others % box, boxsize=box).query(points % box)[0]
    return cKDTree(others).query(points)[0]


rng = np.random.default_rng(cfg["seed"])
first_new = cfg["crystal_waters"]  # crystal waters come first and stay
candidates = np.arange(first_new, len(water))
need = cation + anion
for apart in (5.0, 4.0, 3.0):  # Angstrom from the solute and from other ions
    far = candidates[nearest(xyz[oxygen[candidates]], xyz[heavy]) > apart] if len(heavy) else candidates
    chosen = []
    for w in rng.permutation(far):
        if len(chosen) == need:
            break
        if not chosen or nearest(xyz[oxygen[[w]]], xyz[oxygen[chosen]])[0] > apart:
            chosen.append(int(w))
    if len(chosen) == need:
        break
else:
    sys.exit(f"IONS ERROR: no room for {need} ions among {len(water)} water molecules; use a larger box")

names = [cfg["cation"]] * cation + [cfg["anion"]] * anion
with open("salt.pdb", "w") as fh:
    for i, (w, n) in enumerate(zip(chosen, names), 1):
        x, y, z = xyz[oxygen[w]]
        fh.write(f"ATOM  {i:>5} {n:<4} {n:<3}  {i:>4}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00\nTER\n")
    fh.write("END\n")
gone = set(chosen)
left = [r for i, r in enumerate(water) if i not in gone]
with open("water.pdb", "w") as fh:
    n = 0
    for i, r in enumerate(left, 1):
        for a in r.atoms:
            n += 1
            x, y, z = xyz[a.idx]
            name = f" {a.name:<3}" if len(a.name) < 4 else a.name
            fh.write(f"ATOM  {n % 100000:>5} {name} WAT  {i % 10000:>4}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00\n")
        fh.write("TER\n")
    fh.write("END\n")
order = np.concatenate([rest, oxygen[chosen], [a.idx for r in left for a in r.atoms]]).astype(int)
labels = np.array([f"{s.atoms[i].residue.name}:{s.atoms[i].name}" for i in order])
labels[len(rest):len(rest) + need] = [f"{n}:{n}" for n in names]
np.savez("coordinates.npz", xyz=xyz[order], box=np.array(s.box), labels=labels)
json.dump({"solute_charge": q, "waters": len(left), cfg["cation"]: cation, cfg["anion"]: anion, "min_distance_A": apart,
           "solute_atoms": int(len(rest)), "salt": need}, open("ions_result.json", "w"), indent=1)
