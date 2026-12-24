#!/usr/bin/env python3
"""Write src/mdbuddy/data/helix_sidechains.json: side-chain atoms of every residue on an ideal helix.

Each residue is placed in the middle of a poly-alanine helix with the backbone geometry of
mdbuddy.nanodisc, PDBFixer adds its side chain, OpenMM (Amber14) relaxes the side chain with the
backbone fixed. Up to MAX_POSES different poses within WINDOW of the best energy are kept, best first,
so that nanodisc.build_belts can avoid neighbours. Atoms are stored like nanodisc._HELIX: (radius A,
angle deg, shift along the axis A) relative to the CA. Needs pdbfixer.
"""
import json
import math
import random
import tempfile
from pathlib import Path

import numpy as np
from openmm import Platform, VerletIntegrator
from openmm.app import ForceField, NoCutoff, Simulation
from openmm.unit import angstrom, kilojoule_per_mole
from pdbfixer import PDBFixer

from mdbuddy import nanodisc
from mdbuddy.structure import Atom, write_pdb

LENGTH, MIDDLE = 15, 7
MAX_POSES, WINDOW, DIFFERENT = 9, 80.0, 1.0  # count, kJ/mol, A (largest shift of an atom)


def helix(residue: str) -> list[Atom]:
    atoms = []
    for i in range(LENGTH):
        name = residue if i == MIDDLE else "ALA"
        for atom, (r, angle, along) in nanodisc._HELIX.items():
            if atom == "CB" and name == "GLY":
                continue
            a = math.radians(i * nanodisc.TWIST + angle)
            atoms.append(Atom("ATOM", 0, atom, "", name, "A", i + 1, "", r * math.cos(a), r * math.sin(a),
                              i * nanodisc.RISE + along, element=atom[0]))
    return atoms


def turned(xyz, bonds, first: int, second: int, degrees: float):
    """Coordinates with everything beyond the bond first-second turned about it."""
    beyond, todo = {second}, [second]
    while todo:
        for a, b in bonds[todo.pop()]:
            if b not in beyond and b != first:
                beyond.add(b)
                todo.append(b)
    a, b = np.array(xyz[first]), np.array(xyz[second])
    k = (b - a) / np.linalg.norm(b - a)
    c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
    out = np.array(xyz)
    for n in beyond:
        v = out[n] - a
        out[n] = a + v * c + np.cross(k, v) * s + k * (k @ v) * (1 - c)
    return out


def poses_of(residue: str) -> list[tuple[float, dict]]:
    """(energy, side-chain atoms) after relaxing every combination of the first two rotamers."""
    random.seed(1)
    platform = Platform.getPlatformByName("Reference")
    with tempfile.TemporaryDirectory() as tmp:
        write_pdb(Path(tmp) / "h.pdb", helix(residue))
        fixer = PDBFixer(filename=str(Path(tmp) / "h.pdb"), platform=platform)
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms(seed=1)
    fixer.addMissingHydrogens(7.0)
    system = ForceField("amber14-all.xml").createSystem(fixer.topology, nonbondedMethod=NoCutoff, constraints=None)
    for atom in fixer.topology.atoms():
        if atom.name in nanodisc._HELIX:
            system.setParticleMass(atom.index, 0.0)
    sim = Simulation(fixer.topology, system, VerletIntegrator(0.001), platform)
    atoms = {a.name: a for a in fixer.topology.atoms() if a.residue.index == MIDDLE}
    bonds = {a.index: [] for a in fixer.topology.atoms()}
    for a, b in fixer.topology.bonds():
        bonds[a.index].append((a.index, b.index))
        bonds[b.index].append((b.index, a.index))
    side = {n: a.index for n, a in atoms.items() if a.element.symbol != "H" and n not in (*nanodisc._HELIX, "OXT")}
    start = np.array(fixer.positions.value_in_unit(angstrom))
    gamma = next((n for n in ("CG", "CG1") if n in side), None)
    turns = [(0, 0)] if residue == "PRO" else [(x, y) for x in (0, 120, 240) for y in ((0, 120, 240) if gamma else (0,))]
    out = []
    for chi1, chi2 in turns:
        xyz = turned(start, bonds, atoms["CA"].index, atoms["CB"].index, chi1)
        if gamma:
            xyz = turned(xyz, bonds, atoms["CB"].index, side[gamma], chi2)
        sim.context.setPositions(xyz * 0.1)
        sim.minimizeEnergy(maxIterations=2000)
        state = sim.context.getState(getPositions=True, getEnergy=True)
        end = state.getPositions().value_in_unit(angstrom)
        out.append((state.getPotentialEnergy().value_in_unit(kilojoule_per_mole), {n: tuple(end[k]) for n, k in side.items()}))
    return sorted(out, key=lambda t: t[0])


def main() -> None:
    table = {}
    for residue in sorted(nanodisc.ONE_TO_THREE.values()):
        if residue in ("ALA", "GLY"):
            continue
        found = poses_of(residue)
        poses = []
        for energy, side in found:
            if energy < found[0][0] + WINDOW and len(poses) < MAX_POSES and all(
                    max(math.dist(side[n], p[n]) for n in side) > DIFFERENT for p in poses):
                poses.append(side)
        turn = MIDDLE * nanodisc.TWIST
        table[residue] = [{n: [round(math.hypot(x, y), 3),
                               round((math.degrees(math.atan2(y, x)) - turn + 180) % 360 - 180, 1),
                               round(z - MIDDLE * nanodisc.RISE, 3)] for n, (x, y, z) in p.items()} for p in poses]
        print(residue, len(poses), "poses", list(poses[0]))
    out = Path(__file__).resolve().parents[1] / "src" / "mdbuddy" / "data" / "helix_sidechains.json"
    out.write_text("{\n" + ",\n".join(f'"{r}": {json.dumps(v)}' for r, v in table.items()) + "\n}\n")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
