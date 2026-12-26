"""Build missing atoms, mutated side chains, loops and caps with PDBFixer, then relax only the new atoms.

usage: python repair.py config.json      (in the folder with the input files; written by MDBuddy)

Reproducible on one machine: OpenMM places hydrogens with Python's random module (seeded here), and its
CPU platform gives identical results only with one thread and deterministic forces.
"""
import json
import math
import random
import sys

from openmm import NonbondedForce, Platform, VerletIntegrator, unit
from openmm.app import CutoffNonPeriodic, ForceField, Modeller, PDBFile
from openmm import Context, LocalEnergyMinimizer
from pdbfixer import PDBFixer

cfg = json.load(open(sys.argv[1]))
random.seed(cfg["seed"])
try:
    platform = Platform.getPlatformByName("CPU")
    platform.setPropertyDefaultValue("Threads", "1")
    platform.setPropertyDefaultValue("DeterministicForces", "true")
except Exception:
    platform = Platform.getPlatformByName("Reference")

fixer = PDBFixer(filename=cfg["input"], platform=platform)
given = [{a.name for a in r.atoms()} for r in fixer.topology.residues()]  # atoms that must not move
fixer.findMissingResidues()
fixer.missingResidues = {(chain, index): names for chain, index, names in cfg["insert"]}
new = set()  # numbers of the inserted residues in the finished model
number = 0
for chain in fixer.topology.chains():
    n = len(list(chain.residues()))
    for i in range(n + 1):
        for _ in fixer.missingResidues.get((chain.index, i), []):
            new.add(number)
            number += 1
        number += i < n
fixer.findNonstandardResidues()
fixer.nonstandardResidues = []
fixer.findMissingAtoms()
built = sum(len(v) for v in fixer.missingAtoms.values())
fixer.addMissingAtoms(seed=cfg["seed"])
fixer.addMissingHydrogens(7.0)  # needed by the force field, removed again below

system = ForceField("amber14-all.xml").createSystem(
    fixer.topology, nonbondedMethod=CutoffNonPeriodic, nonbondedCutoff=1.0 * unit.nanometer, constraints=None)
old = iter(given)
moving = 0
for r in fixer.topology.residues():
    fixed = set() if r.index in new else next(old)
    for a in r.atoms():
        if a.name in fixed and a.element.symbol != "H":
            system.setParticleMass(a.index, 0.0)  # mass 0 = does not move
        else:
            moving += 1

positions = list(fixer.positions.value_in_unit(unit.nanometer))
# ligands and ions take part as fixed, uncharged spheres, so that nothing is built into them
nonbonded = next(f for f in system.getForces() if isinstance(f, NonbondedForce))
for x, y, z in cfg["obstacles"]:
    system.addParticle(0.0)
    nonbonded.addParticle(0.0, 0.34, 0.36)
    positions.append((x / 10, y / 10, z / 10))
context = Context(system, VerletIntegrator(0.001), platform)
context.setPositions(positions)
before = context.getState(getEnergy=True).getPotentialEnergy()
LocalEnergyMinimizer.minimize(context, maxIterations=1000)
state = context.getState(getPositions=True, getEnergy=True)
print(f"built {built} atoms in existing residues and {len(new)} residues; relaxed {moving} new atoms and hydrogens; "
      f"energy {before} -> {state.getPotentialEnergy()}")


def vector(a, b):
    return [y - x for x, y in zip(positions[a], positions[b])]


def cross(u, v):
    return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


# the force field has no mirror-image residues and no barrier between cis and trans, so a wrongly built
# residue stays wrong for the whole simulation. L and trans are what proteins are made of.
positions = [[v.x, v.y, v.z] for v in state.getPositions().value_in_unit(unit.nanometer)]
residues = list(fixer.topology.residues())
wrong, previous = [], None
for r in residues:
    at = {a.name: a.index for a in r.atoms()}
    if {"N", "CA", "C"} <= at.keys():
        if "CB" in at and dot(cross(vector(at["CA"], at["N"]), vector(at["CA"], at["C"])), vector(at["CA"], at["CB"])) < 0:
            wrong.append(f"{r.name}{r.id} is a D-amino acid")
        if previous and sum(x * x for x in vector(previous["C"], at["N"])) < 0.04:
            b1, b2, b3 = vector(previous["CA"], previous["C"]), vector(previous["C"], at["N"]), vector(at["N"], at["CA"])
            n1, n2 = cross(b1, b2), cross(b2, b3)
            omega = math.degrees(math.acos(max(-1.0, min(1.0, dot(n1, n2) / math.sqrt(dot(n1, n1) * dot(n2, n2))))))
            if omega < 90 and r.name != "PRO":
                wrong.append(f"the bond {previous['name']}-{r.name}{r.id} is cis (omega {omega:.0f} degrees)")
        previous = {**at, "name": f"{r.name}{r.id}"}
    else:
        previous = None
if wrong:
    print("REPAIR ERROR: the rebuilt structure has wrong stereochemistry:\n  - " + "\n  - ".join(wrong)
          + "\nThis comes from the model builder, not from your structure. Build the loop with a structure prediction "
            "program and give that file, or close the chain with caps (structure.gaps: cap).")
    sys.exit(1)

n = fixer.topology.getNumAtoms()
modeller = Modeller(fixer.topology, state.getPositions()[:n])
modeller.delete([a for a in modeller.topology.atoms() if a.element.symbol == "H"])
with open(cfg["output"], "w") as fh:
    PDBFile.writeFile(modeller.topology, modeller.positions, fh)
