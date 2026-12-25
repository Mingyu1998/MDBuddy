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
HEADS = ("PC", "PE", "PGR", "PH-", "PS")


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
        result.append((lines, [(l[17:20], l[22:27]) for l in heavy], xyz))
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
            path.append(next(n for n in near[path[-1]] if n in ring and n not in path))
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
          if l[17:20].strip() in HEADS}
    if all(k in at for k in ("C1", "C2", "C3", "O21")):
        signs[number] = float(np.sign(np.cross(at["C1"] - at["C2"], at["C3"] - at["C2"]) @ (at["O21"] - at["C2"])))
if signs:
    usual = np.sign(sum(signs.values()))
    bad.update({n: "nothing, but its glycerol is a mirror image" for n, s in signs.items() if s != usual})
kept = [m for n, m in enumerate(lipids) if n not in bad]
with open(cfg["output"], "w") as fh:
    for lines, _, _ in kept:
        fh.writelines(lines)
        fh.write("TER\n")
    fh.write("END\n")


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


json.dump({"lipids": len(kept), "removed": len(bad), "removed_through": sorted(bad.values()), "rings_checked": len(all_rings),
           "composition": kinds(kept), "lipid_atoms": sum(len(m[0]) for m in kept)}, open("check_lipids_result.json", "w"), indent=1)
