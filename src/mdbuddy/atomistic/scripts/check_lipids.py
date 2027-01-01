"""Find lipids that pass through a ring (of a side chain, a sterol or a ligand) and take them out.

usage: python check_lipids.py check_lipids.json      (written by MDBuddy)

Packing programs only avoid overlaps, so a lipid tail can end up threaded through a ring. Minimisation
cannot undo that, and the simulation would keep it for ever.
"""
import json
import sys

import numpy as np
from scipy.spatial import cKDTree

cfg = json.load(open(sys.argv[1]))
# residues that carry the glycerol and the head group: with Lipid21 a lipid is split into several residues,
# with CHARMM36 it is one residue, so the names come from the caller
HEADS = tuple(cfg["heads"])


def read(path):
    """[(lines, names, xyz of the heavy atoms)] for each TER-delimited molecule."""
    out, lines = [], []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            lines.append(line)
        elif line.startswith(("TER", "END")) and lines:
            out.append(lines)
            lines = []
    result = []
    for lines in out:
        heavy = [l for l in lines if not l[12:16].strip().lstrip("0123456789").startswith("H")]
        xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in heavy])
        result.append((lines, [(l[17:21], l[22:27]) for l in heavy], xyz))
    return result


def bonds(xyz):
    return sorted(cKDTree(xyz).query_pairs(1.95)) if len(xyz) > 1 else []


def rings(xyz, pairs):
    """Rings of 5 and 6 atoms."""
    near = {}
    for a, b in pairs:
        near.setdefault(a, []).append(b)
        near.setdefault(b, []).append(a)
    found = set()

    def walk(path):
        for n in near.get(path[-1], ()):
            if n == path[0] and len(path) >= 5:
                found.add(frozenset(path))
            elif n > path[0] and n not in path and len(path) < 6:
                walk(path + [n])
    ordered = []
    for start in near:
        walk([start])
    for ring in found:  # atoms in order around the ring
        path = [min(ring)]
        while len(path) < len(ring):
            step = next((n for n in near[path[-1]] if n in ring and n not in path), None)
            if step is None:  # fused or bridged: not a simple cycle, so no plane to thread a bond through
                path = None
                break
            path.append(step)
        if path is not None:
            ordered.append(xyz[path])
    return ordered


def crosses(ring, p, q):
    """Does the segment p-q pass through the ring? (test with triangles around the ring centre)"""
    c = ring.mean(0)
    d = q - p
    for a, b in zip(ring, np.roll(ring, -1, axis=0)):
        e1, e2 = a - c, b - c
        h = np.cross(d, e2)
        det = e1 @ h
        if abs(det) < 1e-9:
            continue
        s = p - c
        u = (s @ h) / det
        k = np.cross(s, e1)
        v, t = (d @ k) / det, (e2 @ k) / det
        if u >= 0 and v >= 0 and u + v <= 1 and 0 <= t <= 1:
            return True
    return False


lipids, solute = read(cfg["lipids"]), read(cfg["solute"])
all_rings = []  # (molecule number or None, atoms)
for number, (_, _, xyz) in [(None, m) for m in solute] + list(enumerate(lipids)):
    all_rings += [(number, r) for r in rings(xyz, bonds(xyz))]
centres = cKDTree(np.array([r.mean(0) for _, r in all_rings])) if all_rings else None
bad = {}
for number, (lines, _, xyz) in enumerate(lipids):
    if centres is None:
        break
    pairs = bonds(xyz)
    middle = np.array([(xyz[a] + xyz[b]) / 2 for a, b in pairs])
    for (a, b), near in zip(pairs, centres.query_ball_point(middle, 2.5)):
        for i in near:
            owner, ring = all_rings[i]
            if owner != number and crosses(ring, xyz[a], xyz[b]):
                bad[number] = "sterol or lipid" if owner is not None else "solute"
# all lipids start with the same handedness at the glycerol; one that differs was turned inside out by the relaxation
signs = {}
for number, (lines, _, _) in enumerate(lipids):
    at = {l[12:16].strip(): np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]) for l in lines
          if l[17:21].strip() in HEADS}
    if all(k in at for k in ("C1", "C2", "C3", "O21")):
        signs[number] = float(np.sign(np.cross(at["C1"] - at["C2"], at["C3"] - at["C2"]) @ (at["O21"] - at["C2"])))
if signs:
    usual = np.sign(sum(signs.values()))
    bad.update({n: "nothing, but its glycerol is a mirror image" for n, s in signs.items() if s != usual})
kept = [m for n, m in enumerate(lipids) if n not in bad]


def write(path, molecules):
    with open(path, "w") as fh:
        for lines, _, _ in molecules:
            fh.writelines(lines)
            fh.write("TER\n")
        fh.write("END\n")


def all_atoms(lines):
    """(coordinates, is_hydrogen) of every atom, hydrogens included."""
    xyz = np.array([[float(l[30 + 8 * k:38 + 8 * k]) for k in range(3)] for l in lines])
    hydrogen = np.array([l[12:16].strip().lstrip("0123456789").startswith("H") for l in lines])
    return xyz, hydrogen


def drop_overlapping(molecules, fixed, limits):
    """Drop molecules the packing left on top of something else: an atom closer than the limit to the fixed
    part, or to a molecule that is kept. No minimisation pulls those apart, and a few lipids or waters fewer
    cost nothing. Two hydrogens may come closer than other pairs before it is hopeless. Contacts across the
    periodic boundary are not looked at here; the minimisation that follows resolves those."""
    parts = [fixed] + [all_atoms(m[0]) for m in molecules]
    points = np.concatenate([p for p, _ in parts])
    hydrogen = np.concatenate([h for _, h in parts])
    owner = np.concatenate([np.full(len(p), i - 1) for i, (p, _) in enumerate(parts)])
    clashes = {}
    for i, j in cKDTree(points).query_pairs(max(limits.values())):
        a, b = owner[i], owner[j]
        if a == b:
            continue
        limit = limits["hydrogens"] if hydrogen[i] and hydrogen[j] else limits["other"]
        if np.linalg.norm(points[i] - points[j]) < limit:
            clashes.setdefault(max(a, b), set()).add(min(a, b))
    dropped = set()
    for m in range(len(molecules)):
        near = clashes.get(m, set())
        if -1 in near or any(o not in dropped for o in near):
            dropped.add(m)
    return [m for i, m in enumerate(molecules) if i not in dropped], len(dropped)


lipids, solute = read(cfg["lipids"]), read(cfg["solute"])
all_rings = []  # (molecule number or None, atoms)
for number, (_, _, xyz) in [(None, m) for m in solute] + list(enumerate(lipids)):
    all_rings += [(number, r) for r in rings(xyz, bonds(xyz))]
centres = cKDTree(np.array([r.mean(0) for _, r in all_rings])) if all_rings else None
bad = {}
for number, (lines, _, xyz) in enumerate(lipids):
    if centres is None:
        break
    pairs = bonds(xyz)
    middle = np.array([(xyz[a] + xyz[b]) / 2 for a, b in pairs])
    for (a, b), near in zip(pairs, centres.query_ball_point(middle, 2.5)):
        for i in near:
            owner, ring = all_rings[i]
            if owner != number and crosses(ring, xyz[a], xyz[b]):
                bad[number] = "sterol or lipid" if owner is not None else "solute"
# all lipids start with the same handedness at the glycerol; one that differs was turned inside out by the relaxation
signs = {}
for number, (lines, _, _) in enumerate(lipids):
    at = {l[12:16].strip(): np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]) for l in lines
          if l[17:21].strip() in HEADS}
    if all(k in at for k in ("C1", "C2", "C3", "O21")):
        signs[number] = float(np.sign(np.cross(at["C1"] - at["C2"], at["C3"] - at["C2"]) @ (at["O21"] - at["C2"])))
if signs:
    usual = np.sign(sum(signs.values()))
    bad.update({n: "nothing, but its glycerol is a mirror image" for n, s in signs.items() if s != usual})
kept = [m for n, m in enumerate(lipids) if n not in bad]


def write(path, molecules):
    with open(path, "w") as fh:
        for lines, _, _ in molecules:
            fh.writelines(lines)
            fh.write("TER\n")
        fh.write("END\n")


def joined(molecules):
    if not molecules:
        return np.empty((0, 3)), np.empty(0, dtype=bool)
    parts = [all_atoms(m[0]) for m in molecules]
    return np.concatenate([p for p, _ in parts]), np.concatenate([h for _, h in parts])


# a minimisation pulls a normal close contact apart, but not a pair that sits on top of another, where the
# force is near-infinite; two hydrogens may come closer than other pairs before that point
limits = {"hydrogens": cfg.get("min_hydrogen_distance", 0.7), "other": cfg.get("min_distance", 0.9)}
kept, squeezed = drop_overlapping(kept, joined(solute), limits)
bad.update({-i - 1: "nothing, but the packing left it on top of another molecule" for i in range(squeezed)})
write(cfg["output"], kept)
water_dropped = 0
if cfg.get("water"):
    water = read(cfg["water"])
    water, water_dropped = drop_overlapping(water, joined(solute + kept), limits)
    write(cfg["water_output"], water)


def kinds(molecules):
    out = {"upper": {}, "lower": {}}
    middle = np.mean([m[2][:, 2].mean() for m in molecules]) if molecules else 0
    for lines, names, xyz in molecules:
        order = list(dict.fromkeys(n for n, _ in names))
        head = np.array([z for (n, _), z in zip(names, xyz[:, 2]) if n.strip() in HEADS])
        level = head.mean() if len(head) else next(float(l[46:54]) for l in lines if l[12:16].strip() == "O1")
        side = out["upper" if level > middle else "lower"]
        name = "+".join(n.strip() for n in order)
        side[name] = side.get(name, 0) + 1
    return out


json.dump({"lipids": len(kept), "removed": len(bad), "removed_through": sorted(set(bad.values())),
           "rings_checked": len(all_rings), "waters_removed": water_dropped, "composition": kinds(kept),
           "lipid_atoms": sum(len(m[0]) for m in kept)}, open("check_lipids_result.json", "w"), indent=1)
