"""Push overlapping lipids and water apart; the protein, ligands and ions stay where they are.

usage: python relax_membrane.py relax_membrane.json      (written by MDBuddy)

Packing stops before the last overlaps are gone, and two atoms can be almost on top of each other. Normal
force fields have near-infinite forces there. So first a soft potential that lets atoms pass each other,
then the real one.
"""
import json
import sys

import numpy as np
import openmm as mm
from openmm import app, unit

cfg = json.load(open(sys.argv[1]))
crd = app.AmberInpcrdFile(cfg["rst7"])
top = app.AmberPrmtopFile(cfg["prmtop"], periodicBoxVectors=crd.boxVectors)
system = top.createSystem(nonbondedMethod=app.CutoffPeriodic, nonbondedCutoff=0.9 * unit.nanometer, constraints=None,
                          rigidWater=False)
n_solute = cfg["solute_atoms"]
for i in range(n_solute):
    system.setParticleMass(i, 0.0)  # mass 0 = does not move
normal = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
soft = mm.CustomNonbondedForce("4*eps*(1/s^2 - 1/s); s=0.5+(r/sig)^6; sig=0.5*(sig1+sig2); eps=sqrt(eps1*eps2)")
soft.addPerParticleParameter("sig")
soft.addPerParticleParameter("eps")
for i in range(normal.getNumParticles()):
    _, sigma, epsilon = normal.getParticleParameters(i)
    # polar hydrogens have no size of their own: give them a small one
    soft.addParticle([max(sigma.value_in_unit(unit.nanometer), 0.1), max(epsilon.value_in_unit(unit.kilojoule_per_mole), 0.05)])
for i in range(normal.getNumExceptions()):
    a, b, *_ = normal.getExceptionParameters(i)
    soft.addExclusion(a, b)
soft.setNonbondedMethod(soft.CutoffPeriodic)
soft.setCutoffDistance(0.9)
system.addForce(soft)
for f in system.getForces():
    f.setForceGroup(1 if f is normal else 0)
normal.setForceGroup(1)
soft.setForceGroup(2)

names = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
platform = mm.Platform.getPlatformByName("CPU" if "CPU" in names else "Reference")
positions = crd.positions
for groups, steps in (({0, 2}, cfg["soft_steps"]), ({0, 1}, cfg["steps"])):
    integrator = mm.VerletIntegrator(0.001)
    integrator.setIntegrationForceGroups(groups)
    context = mm.Context(system, integrator, platform)
    context.setPositions(positions)
    energy = lambda: context.getState(getEnergy=True, groups=groups).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    before = energy()
    mm.LocalEnergyMinimizer.minimize(context, 10.0, steps)
    print(f"{'soft' if 2 in groups else 'real'} potential: energy {before:.4g} -> {energy():.4g} kJ/mol", flush=True)
    positions = context.getState(getPositions=True).getPositions()
    final = energy()
    del context, integrator
if not np.isfinite(final) or final > 0:
    sys.exit(f"RELAX ERROR: overlaps are left in the membrane (energy {final:.3g} kJ/mol). Try more packing loops "
             "(membrane.packing_loops) or more lipid around the protein (membrane.padding_nm)")

xyz = np.array(positions.value_in_unit(unit.angstrom))
start = np.array(crd.positions.value_in_unit(unit.angstrom))


def frame_shift(source, residue):
    """tleap moves the system to the middle of the box, so the topology is in another frame than the files it was
    built from. The shift is the same for every atom; it is taken from the first atom of the file, by its name."""
    at = {a.name: a.index for a in residue.atoms()}
    for line in open(source):
        if line.startswith(("ATOM", "HETATM")):
            name = line[12:16].strip()
            if name not in at:
                sys.exit(f"RELAX ERROR: {source} starts with atom {name}, which {residue.name} does not have")
            return start[at[name]] - np.array([float(line[30 + 8 * k:38 + 8 * k]) for k in range(3)])
    sys.exit(f"RELAX ERROR: {source} has no atoms")

# tleap may put the atoms of a residue in another order than the file, so match them by name
residues = [r for r in top.topology.residues() if next(r.atoms()).index >= n_solute]
number, last, at = -1, None, {}
for source, target in cfg["files"]:  # the same files with the new coordinates
    out = []
    shift = frame_shift(source, residues[number + 1])
    for line in open(source):
        if line.startswith(("ATOM", "HETATM")):
            this = (source, line[17:20], line[22:27])
            if this != last:
                number, last = number + 1, this
                at = {a.name: a.index for a in residues[number].atoms()}
                water = {"WAT", "HOH"}  # OpenMM renames it
                if residues[number].name.strip() != line[17:20].strip() and not {residues[number].name, line[17:20]} <= water:
                    sys.exit(f"RELAX ERROR: residue {number + 1} is {line[17:20]} in {source}, {residues[number].name} in tleap")
            x, y, z = xyz[at[line[12:16].strip()]] - shift
            line = f"{line[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{line[54:]}"
        else:
            last = None
        out.append(line)
    open(target, "w").writelines(out)
if number + 1 != len(residues):
    sys.exit(f"RELAX ERROR: {number + 1} residues in the files, {len(residues)} in the topology")
