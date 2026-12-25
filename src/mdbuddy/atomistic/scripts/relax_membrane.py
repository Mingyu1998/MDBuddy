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

WATER = ("WAT", "HOH")  # ParmEd keeps tleap's name, OpenMM renames it
CLOSEST = 1.2  # Angstrom: after a successful relaxation no two unbonded atoms are closer than this

cfg = json.load(open(sys.argv[1]))
crd = app.AmberInpcrdFile(cfg["rst7"])
top = app.AmberPrmtopFile(cfg["prmtop"], periodicBoxVectors=crd.boxVectors)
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
context.setPositions(crd.positions)
energy = lambda: context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
before = energy()
mm.LocalEnergyMinimizer.minimize(context, 10.0, cfg["steps"])
print(f"energy {before:.4g} -> {energy():.6g} kJ/mol", flush=True)
print(f"relaxed {len(lipids)} atoms of lipids, {len(water)} of water and {len(hydrogens)} hydrogens of the solute; "
      f"{len(held)} heavy atoms were held in place")

xyz = np.array(context.getState(getPositions=True).getPositions().value_in_unit(unit.angstrom))
np.savez(cfg["output"], xyz=xyz, box=np.array(crd.boxVectors.value_in_unit(unit.angstrom)))
box = np.array([v[i] for i, v in enumerate(crd.boxVectors.value_in_unit(unit.angstrom))])
bonded = {frozenset((b[0].index, b[1].index)) for b in top.topology.bonds()}
kept = set(held)
close = []
for i, j in cKDTree(xyz % box, boxsize=box).query_pairs(CLOSEST):
    if frozenset((i, j)) in bonded or atoms[i].residue.index == atoms[j].residue.index:
        continue
    d = xyz[i] - xyz[j]
    d -= box * np.round(d / box)
    where = lambda a: f"{a.residue.name.strip()}{a.residue.id}:{a.name}" + ("" if a.index in kept else " (free)")
    close.append((float(np.linalg.norm(d)), f"{np.linalg.norm(d):.2f} A  {where(atoms[i])} - {where(atoms[j])}"))
if close:
    for _, line in sorted(close)[:12]:
        print("  " + line)
    sys.exit(f"RELAX ERROR: {len(close)} pairs of atoms are still closer than {CLOSEST} A, the worst ones listed above. "
             "Try more packing loops (membrane.packing_loops), more lipid around the protein (membrane.padding_nm), "
             "or more minimisation steps")
print(f"no two unbonded atoms are closer than {CLOSEST} A")
