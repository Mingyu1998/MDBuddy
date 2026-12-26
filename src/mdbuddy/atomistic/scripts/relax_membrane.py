"""Push the overlaps out of a freshly packed membrane system, before anything else is done with it.

usage: python relax_membrane.py relax_membrane.json      (written by MDBuddy)

Packing stops before the last overlaps are gone, and tleap places the solute's hydrogens in an idealised
position, so a methyl can sit 1 A from the next residue. Normal force fields have near-infinite forces there,
and a simulation started on such a system blows up in its first steps.

The lipids, the water and the solute's hydrogens are therefore minimised here, with the solute's heavy atoms
held in place. Water is kept rigid and electrostatics are computed with PME: a water hydrogen carries no
Lennard-Jones term of its own, so without both it would be pulled into a neighbouring oxygen. The result is
written as coordinates, in the frame of the topology it was given, and the closest contacts are checked.
"""
import json
import sys

import numpy as np
import openmm as mm
from openmm import app, unit
from scipy.spatial import cKDTree

WATER = ("WAT", "HOH", "SOL")  # tleap's name, the name OpenMM gives it, and the GROMACS one
CLOSEST = 1.2  # Angstrom: after a successful relaxation no two unbonded atoms are closer than this

def read_gro(name):
    """(positions, box vectors) from a .gro; OpenMM's own reader only knows files with three decimals."""
    lines = open(name).read().splitlines()
    n = int(lines[1])
    points = [i for i, c in enumerate(lines[2][20:]) if c == "."]
    width = points[1] - points[0]
    xyz = [[float(l[20 + k * width:20 + (k + 1) * width]) for k in range(3)] for l in lines[2:2 + n]]
    b = [float(v) for v in lines[2 + n].split()] + [0.0] * 6
    vectors = [mm.Vec3(b[0], b[3], b[4]), mm.Vec3(b[5], b[1], b[6]), mm.Vec3(b[7], b[8], b[2])]
    return [mm.Vec3(*p) for p in xyz] * unit.nanometer, vectors * unit.nanometer


cfg = json.load(open(sys.argv[1]))
if cfg.get("top"):  # a GROMACS topology, which is how the CHARMM force field is built
    positions, box = read_gro(cfg["gro"])
    top = app.GromacsTopFile(cfg["top"], periodicBoxVectors=box, includeDir=cfg.get("include_dir"))
else:
    crd = app.AmberInpcrdFile(cfg["rst7"])
    positions, box = crd.positions, crd.boxVectors
    top = app.AmberPrmtopFile(cfg["prmtop"], periodicBoxVectors=box)
system = top.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=0.9 * unit.nanometer, constraints=None,
                          rigidWater=True)
atoms = list(top.topology.atoms())
free_residues = set(cfg["free_residues"]) - set(WATER)
water, lipids, hydrogens, held = [], [], [], []
for r in top.topology.residues():
    name = r.name.strip()
    for a in r.atoms():
        if name in WATER:
            water.append(a.index)
        elif name in free_residues:
            lipids.append(a.index)
        elif a.element is not None and a.element.symbol == "H":
            hydrogens.append(a.index)
        else:
            held.append(a.index)
            system.setParticleMass(a.index, 0.0)  # mass 0 = does not move
if not lipids:
    sys.exit("RELAX ERROR: no lipid in the system; nothing to relax")

names = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
context = mm.Context(system, mm.VerletIntegrator(0.001),
                     mm.Platform.getPlatformByName("CPU" if "CPU" in names else "Reference"))
context.setPositions(positions)
energy = lambda: context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
bonded = {frozenset((b[0].index, b[1].index)) for b in top.topology.bonds()}
kept = set(held)
cell = np.array([v[i] for i, v in enumerate(box.value_in_unit(unit.angstrom))])


def contacts(xyz):
    """The pairs that are too close: not bonded, not inside one residue, and nearer than CLOSEST."""
    out = []
    for i, j in cKDTree(xyz % cell, boxsize=cell).query_pairs(CLOSEST):
        if frozenset((i, j)) in bonded or atoms[i].residue.index == atoms[j].residue.index:
            continue
        d = xyz[i] - xyz[j]
        d -= cell * np.round(d / cell)
        where = lambda a: f"{a.residue.name.strip()}{a.residue.id}:{a.name}" + ("" if a.index in kept else " (free)")
        out.append((float(np.linalg.norm(d)), f"{np.linalg.norm(d):.2f} A  {where(atoms[i])} - {where(atoms[j])}"))
    return out


# Minimise in rounds and stop as soon as nothing is too close: how many steps a system needs depends on its
# size and on what the packing left behind, and a round costs little.
before = energy()
for attempt in range(1, cfg.get("rounds", 5) + 1):
    mm.LocalEnergyMinimizer.minimize(context, 10.0, cfg["steps"])
    xyz = np.array(context.getState(getPositions=True).getPositions().value_in_unit(unit.angstrom))
    close = contacts(xyz)
    print(f"after {attempt * cfg['steps']} steps: energy {energy():.6g} kJ/mol, {len(close)} pairs closer "
          f"than {CLOSEST} A", flush=True)
    if not close:
        break
print(f"energy {before:.4g} -> {energy():.6g} kJ/mol")
print(f"relaxed {len(lipids)} atoms of lipids, {len(water)} of water and {len(hydrogens)} hydrogens of the solute; "
      f"{len(held)} heavy atoms were held in place")
np.savez(cfg["output"], xyz=xyz, box=np.array(box.value_in_unit(unit.angstrom)))
if cfg.get("gro_out"):  # the same file with the new coordinates, in the order it already had
    lines = open(cfg["gro"]).read().splitlines()
    n = int(lines[1])
    for i in range(n):
        lines[2 + i] = lines[2 + i][:20] + "".join(f"{v / 10:11.6f}" for v in xyz[i])
    open(cfg["gro_out"], "w").write("\n".join(lines) + "\n")
if close:
    for _, line in sorted(close)[:12]:
        print("  " + line)
    sys.exit(f"RELAX ERROR: {len(close)} pairs of atoms are still closer than {CLOSEST} A, the worst ones listed above. "
             "Try more packing loops (membrane.packing_loops), more lipid around the protein (membrane.padding_nm), "
             "or more minimisation steps")
print(f"no two unbonded atoms are closer than {CLOSEST} A")
