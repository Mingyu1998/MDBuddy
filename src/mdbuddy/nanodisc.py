"""Nanodiscs (``membrane.type: nanodisc``): a round bilayer patch held by two scaffold-protein belts.

The belts are built from their sequence (``build_belts``) or taken from a structure. They are coarse-
grained like any protein and handed to COBY as the border of the membrane, which then fills the inside
with lipids. ``check_disc`` counts where the lipids ended up, because a disc with its lipids outside the
belt is a valid topology and passes every other check.

Geometry of the built belts. All ten NMR models of MSP1D1dH5 discs (PDB 2N5E, Bibow et al. 2017) agree
on it, and tests/test_nanodisc.py keeps the numbers:
* each scaffold protein is one helix bent into a full circle, so its length sets the radius;
* the helix repeats every 11 residues in 3 turns, so one face looks inwards all the way round: the
  hydrophobic one;
* the belts are antiparallel, 1.2 nm apart along the normal, related by a two-fold axis in the
  membrane plane. Seen from +z the upper belt runs clockwise;
* the two-fold axis passes through the middle of helix 5 (or the place it was deleted from).
"""

from __future__ import annotations

import copy
import json
import math
from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
from pathlib import Path
from typing import Optional

from .structure import Atom, read_pdb, write_pdb

# Mature human apolipoprotein A-I (243 residues; SEQRES of PDB 3K2S)
APOA1 = ("DEPPQSPWDRVKDLATVYVDVLKDSGRDYVSQFEGSALGKQLNLKLLDNWDSVTSTFSKLREQLGPVTQEFWDNLEKETEGLRQEMSKDLEEVKAKVQPYLDDFQKKWQ"
         "EEMELYRQKVEPLRAELQEGARQKLHELQEKLSPLGEEMRDRARAHVDALRTHLAPYSDELRQRLAARLEALKENGGARLAEYHAKATEHLSTLSEKAKPALEDLRQGL"
         "LPVLESFKVSFLSALEEYTKKLNTQ")


def _apoa1(*ranges: tuple[int, int]) -> str:
    return "".join(APOA1[a - 1:b] for a, b in ranges)


@dataclass(frozen=True)
class Scaffold:
    sequence: str  # the part that wraps the lipids
    centre: float  # 0-based position on the two-fold axis: helix 5, or where it was cut out
    reference: str  # what experiments say, shown next to the number of lipids that was built


# Built from residue 66 on: the first 11 residues of the MSP1D1 family (55-65) and the purification tag
# do not wrap the lipids (a protein without them makes nearly the same disc, Hagn et al. 2013).
_HAGN = "Hagn et al. 2013, doi:10.1021/ja310901f"
SCAFFOLDS = {
    "MSP1D1dH4H5": Scaffold(_apoa1((66, 98), (143, 243)), 32.5,
                            f"20-30 DMPC per leaflet, 7 nm across ({_HAGN}; Bengtsen et al. 2020)"),
    "MSP1D1dH5": Scaffold(_apoa1((66, 120), (143, 243)), 54.5, f"50 DMPC per leaflet, 8-8.5 nm across ({_HAGN})"),
    "MSP1D1": Scaffold(_apoa1((66, 243)), 65.5, f"80 DMPC per leaflet, 9.5 nm across ({_HAGN})"),
    "MSP1E3D1": Scaffold(_apoa1((66, 164), (99, 243)), 98.5, "about 12-13 nm across (Denisov et al. 2004)"),
}

# Ideal alpha helix: (radius A, angle deg, shift along the axis A) of each atom relative to its CA
RISE, TWIST = 1.5, 1080.0 / 11  # A and degrees per residue; 11 residues are exactly 3 turns
_HELIX = {"N": (1.556, -26.5, -0.914), "CA": (2.291, 0.0, 0.0), "C": (1.694, 27.1, 1.056),
          "O": (1.982, 21.3, 2.238), "CB": (3.346, 16.4, -0.774)}
BELT_OFFSET = 5.9  # A: height of each belt above or below the midplane
END_GAP = 4.5  # A left open between the two ends of a belt
HELIX_RADIUS = 5.0  # A: the belt's own thickness, from its axis to the lipids

ONE_TO_THREE = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN", "E": "GLU", "G": "GLY",
                "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO", "S": "SER",
                "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL"}


class NanodiscError(RuntimeError):
    pass


# --- building the belts ---------------------------------------------------------------------

@lru_cache(maxsize=None)
def _side_chains() -> dict[str, list[dict[str, list[float]]]]:
    """Side-chain poses on an ideal helix, best first, stored like _HELIX (tools/build_helix_sidechains.py)."""
    with resources.files("mdbuddy").joinpath("data/helix_sidechains.json").open() as fh:
        return json.load(fh)


def ring_radius(n_residues: int) -> float:
    """Radius (A) of the helix axis of a belt with this many residues."""
    return (n_residues * RISE + END_GAP) / (2 * math.pi)


def _facing(sequence: str) -> float:
    """Helix rotation (deg) that turns the hydrophobic face towards the disc centre."""
    from .orient import WW_OCTANOL
    x = y = 0.0
    for i, aa in enumerate(sequence):
        w = -WW_OCTANOL[ONE_TO_THREE[aa]]  # positive for hydrophobic side chains
        angle = math.radians(i * TWIST + _HELIX["CB"][1])
        x, y = x + w * math.cos(angle), y + w * math.sin(angle)
    return 180.0 - math.degrees(math.atan2(y, x))  # 0 deg points outwards


def _choose_poses(backbone: list[dict], poses: list[list[dict]], sweeps: int = 4) -> list[dict]:
    """One pose per residue, so that side chains keep clear of each other in both belts.

    Overlapping atoms are more than untidy: martinize2 finds bonds by distance and would fuse the belts.
    """
    def nearest(pose: dict, others: list) -> float:
        # beyond 3.5 A there is nothing to gain, and the first (best-energy) pose is taken
        return min((3.5, *(math.dist(p, q) for p in pose.values() for q in others)))

    def other_belt(xyz):  # the two-fold axis along x
        return xyz[0], -xyz[1], -xyz[2]

    n = len(backbone)
    ca = [b["CA"] for b in backbone]
    along = [[k for k in range(n) if k != i and math.dist(ca[i], ca[k]) < 16] for i in range(n)]
    across = [[k for k in range(n) if math.dist(ca[i], other_belt(ca[k])) < 20] for i in range(n)]
    chosen = [p[0] for p in poses]
    for _ in range(sweeps):
        before = list(chosen)
        for i in range(n):
            if len(poses[i]) == 1:
                continue
            near = [p for k in along[i] for part in (backbone[k], chosen[k]) for p in part.values()]
            near += [other_belt(p) for k in across[i] if k != i for part in (backbone[k], chosen[k]) for p in part.values()]
            chosen[i] = max(poses[i], key=lambda pose: min(
                nearest(pose, near), nearest(pose, [other_belt(p) for p in pose.values()]) if i in across[i] else 3.5))
        if chosen == before:
            break
    return chosen


def build_belts(sequence: str, centre: Optional[float] = None) -> list[Atom]:
    """Heavy atoms of two antiparallel helical belts around the origin (normal = z).

    ``centre``: position in the sequence that lies on the two-fold axis (default: the middle).
    """
    unknown = sorted(set(sequence) - set(ONE_TO_THREE))
    if unknown:
        raise NanodiscError(f"scaffold sequence: unknown residue(s) {', '.join(unknown)}")
    centre = (len(sequence) - 1) / 2 if centre is None else centre
    radius, turn = ring_radius(len(sequence)), _facing(sequence)

    def place(i: int, table: dict) -> dict[str, tuple[float, float, float]]:
        out = {}
        for name, (r, angle, along) in table.items():
            a = math.radians(turn + i * TWIST + angle)
            theta = -((i - centre) * RISE + along) / radius  # clockwise seen from +z
            rho = radius + r * math.cos(a)
            out[name] = (rho * math.cos(theta), rho * math.sin(theta), BELT_OFFSET + r * math.sin(a))
        return out

    backbone = [place(i, {n: v for n, v in _HELIX.items() if n != "CB" or aa != "G"}) for i, aa in enumerate(sequence)]
    side = _choose_poses(backbone, [[place(i, t) for t in _side_chains().get(ONE_TO_THREE[aa], [{}])]
                                    for i, aa in enumerate(sequence)])
    upper = [Atom("ATOM", 0, name, "", ONE_TO_THREE[aa], "A", i + 1, "", *xyz, element=name[0])
             for i, aa in enumerate(sequence) for name, xyz in {**backbone[i], **side[i]}.items()]
    lower = []
    for a in upper:  # two-fold axis along x
        b = copy.copy(a)
        b.chain, b.y, b.z = "B", -a.y, -a.z
        lower.append(b)
    return upper + lower


# --- rings: belts from a structure, and where the ring is -------------------------------------

def fit_ring(points):
    """(centre, rotation to the frame with the ring normal along z, radius, share of the circle covered).

    ``points``: one per residue. Residues more than 8 A off the circle (floppy ends) are ignored.
    """
    import numpy as np
    x = np.asarray(points, dtype=float)
    centre, keep = x.mean(axis=0), np.ones(len(x), bool)
    for _ in range(20):
        axes = np.linalg.eigh((x[keep] - centre).T @ (x[keep] - centre))[1]
        R = np.array([axes[:, 2], np.cross(axes[:, 0], axes[:, 2]), axes[:, 0]])
        if R[2, 2] < 0:  # keep the side that already points up
            R = np.array([R[0], -R[1], -R[2]])
        y = (x - centre) @ R.T
        A = np.c_[2 * y[keep, :2], np.ones(keep.sum())]
        s = np.linalg.lstsq(A, (y[keep, :2] ** 2).sum(axis=1), rcond=None)[0]
        radius = math.sqrt(max(s[2] + s[0] ** 2 + s[1] ** 2, 0.0))
        centre = centre + np.array([s[0], s[1], y[keep, 2].mean()]) @ R
        y = (x - centre) @ R.T
        new = np.abs(np.hypot(y[:, 0], y[:, 1]) - radius) < 8.0
        if new.sum() < 10 or (new == keep).all():
            break
        keep = new
    bins = np.unique((np.degrees(np.arctan2(y[keep, 1], y[keep, 0])) // 10).astype(int))
    return centre, R, radius, len(bins) / 36.0


def read_belts(path: Path) -> list[Atom]:
    """Belts from a PDB file, moved so that the ring is centred on the origin with its normal along z."""
    import numpy as np
    atoms = [a for a in read_pdb(path)[0] if a.record == "ATOM" and not a.is_hydrogen]
    ca = [(a.x, a.y, a.z) for a in atoms if a.name == "CA"]
    if len(ca) < 40:
        raise NanodiscError(f"nanodisc.structure: {Path(path).name} has only {len(ca)} residues")
    centre, R, radius, covered = fit_ring(ca)
    if covered < 0.9 or radius < 15:
        raise NanodiscError(f"nanodisc.structure: {Path(path).name} is not a closed belt (it covers {covered:.0%} of a "
                            f"circle of radius {radius / 10:.1f} nm). Lipids would leak out.")
    xyz = (np.array([[a.x, a.y, a.z] for a in atoms]) - centre) @ R.T
    for a, (a.x, a.y, a.z) in zip(atoms, xyz.tolist()):
        a.chain = a.chain or "A"
    return atoms


# --- pipeline steps ----------------------------------------------------------------------------

def prepare_belts(spec, lock, entry, work: Path) -> dict:
    """clean stage: write ``work/belt.pdb`` (all heavy atoms) in the disc frame."""
    from . import prepare, tools
    work.mkdir(parents=True, exist_ok=True)
    n = spec.data["nanodisc"]
    ss = None
    if n["structure"]:
        src = spec.resolve_path(n["structure"])
        if not src.exists():
            raise NanodiscError(f"nanodisc.structure not found: {src}")
        atoms, name = read_belts(src), src.name
    else:
        if n["sequence"]:
            sequence, centre, name = "".join(n["sequence"].split()).upper(), None, "your sequence"
        else:
            s = SCAFFOLDS[n["belt"]]
            sequence, centre, name = s.sequence, s.centre, n["belt"]
        atoms, ss = build_belts(sequence, centre), "H"
    raw, out = work / "belt_unrepaired.pdb", work / "belt.pdb"
    write_pdb(raw, atoms)
    if prepare.find_incomplete(read_pdb(raw)[0]):
        if not tools.has_module("pdbfixer"):
            raise NanodiscError("the belt structure lacks heavy atoms, and PDBFixer, which rebuilds them, is not "
                                "installed: `pip install pdbfixer`, then rerun with --from clean")
        prepare.repair_with_pdbfixer(lock, entry, raw, out, spec.seed)
    else:
        write_pdb(out, atoms)
    chains = list(dict.fromkeys(a.chain for a in atoms))
    residues = len({(a.chain, a.resid, a.icode) for a in atoms})
    return {"name": name, "chains": chains, "residues": residues, "secondary_structure": ss}


def coarse_grain(spec, lock, entry, belts: dict, belt_pdb: Path, work: Path, toppar: Path) -> dict:
    """martinize stage: run martinize2 on the belts. Returns a cg_proteins-like entry and the ring."""
    from . import martinize
    from .spec import FORCEFIELDS
    belt_spec = copy.copy(spec)
    belt_spec.data = copy.deepcopy(spec.data)
    belt_spec.cg.update(model="elastic", elastic=dict(FORCEFIELDS[spec.cg["forcefield"]]["elastic"]), extra_args=[],
                        merge_chains="all" if spec.data["nanodisc"]["network"] == "joined" else "none",
                        molecule_name="BELT")
    if belts["secondary_structure"]:
        belt_spec.cg["dssp"] = "ss:" + belts["secondary_structure"] * belts["residues"]
    res = martinize.run(belt_spec, lock, entry, belt_pdb, belts["chains"], work, toppar)
    if spec.data["nanodisc"]["network"] == "separate" and sum(c for _, c in res["molecules"]) < len(belts["chains"]):
        raise NanodiscError("martinize2 fused the belts into one molecule, so atoms of different chains overlap in "
                            f"{belt_pdb}. Use a cleaner nanodisc.structure, or nanodisc.network: joined if that is meant.")
    pdb = work.parent / "belt.pdb"
    pdb.write_text(res["cg_pdb"].read_text())
    beads = read_pdb(pdb)[0]
    _, _, radius, _ = fit_ring([(a.x, a.y, a.z) for a in beads if a.name == "BB"])
    xyz = [(a.x / 10, a.y / 10, a.z / 10) for a in beads]
    cog = [sum(p[k] for p in xyz) / len(xyz) for k in range(3)]
    coby = {"structure": pdb, "molecules": res["molecules"], "xyz": xyz, "box": None, "placement": "center",
            # COBY centres the beads; this puts the centre of the ring there instead
            "cx": round(cog[0], 3), "cy": round(cog[1], 3), "cz": round(cog[2], 3), "rx": 0.0, "ry": 0.0, "rz": 0.0,
            "coby_args": "membrane_border:True"}
    size = max(max(p[k] for p in xyz) - min(p[k] for p in xyz) for k in range(3))
    return {"entry": coby, "itps": res["itps"], "outputs": [pdb, *res["outputs"]], "warnings": res["warnings"],
            "ring": {"name": belts["name"], "radius_nm": round(radius / 10, 3), "size_nm": round(size, 2)}}


def _in_membrane(atoms: list[Atom], membrane_center_z_A: float) -> list[Atom]:
    inside = [a for a in atoms if abs(a.z - membrane_center_z_A) < 15.0]
    if not inside:
        raise NanodiscError("no part of the protein lies in the membrane; check its orientation")
    return inside


def check_fit(ring: dict, atoms: list[Atom], membrane_center_z_A: float) -> Optional[str]:
    """Does the protein leave room for lipids? Raises if it cannot fit; returns a warning if it is tight."""
    tm = _in_membrane(atoms, membrane_center_z_A)
    x, y = (sum(getattr(a, k) for a in tm) / len(tm) for k in "xy")
    protein = max(math.hypot(a.x - x, a.y - y) for a in tm) / 10
    room = ring["radius_nm"] - HELIX_RADIUS / 10 - protein
    if room >= LIPID_SHELL_NM:
        return None
    fitting = [n for n, s in SCAFFOLDS.items()
               if ring_radius(len(s.sequence)) / 10 - HELIX_RADIUS / 10 - protein >= LIPID_SHELL_NM]
    advice = f"use nanodisc.belt: {fitting[0]}" if fitting else "it needs a longer belt (nanodisc.sequence)"
    if room < 0.2:
        raise NanodiscError(f"the protein is {2 * protein:.1f} nm wide in the membrane and does not fit into the "
                            f"{ring['name']} belt ({2 * (ring['radius_nm'] - HELIX_RADIUS / 10):.1f} nm inside): {advice}")
    return (f"only {room:.1f} nm between the protein and the belt, less than one shell of lipids: {advice} for a "
            "complete shell")


LIPID_SHELL_NM = 0.8


def centring(atoms: list[Atom], membrane_center_z_A: float) -> str:
    """COBY arguments that put the transmembrane part, not the whole protein, in the middle of the disc."""
    tm = _in_membrane(atoms, membrane_center_z_A)
    return " ".join(f"c{k}:{(sum(getattr(a, k) for a in atoms) / len(atoms) - sum(getattr(a, k) for a in tm) / len(tm)) / 10:.3f}"
                    for k in "xy")


def box_size(spec, ring: dict, atoms: Optional[list[Atom]] = None) -> list[float]:
    """A cube that the disc can turn round in without meeting its periodic copy."""
    from .structure import extents
    m = spec.membrane
    if m["box"] != "auto":
        return [float(v) for v in m["box"]]
    size = max([ring["size_nm"]] + [e / 10 for e in (extents(atoms) if atoms else ())])
    side = math.ceil(max(size + 2 * m["water_padding"], m["min_box_z"]) * 2) / 2
    return [side] * 3


def lipid_counts(comp: dict, total: int) -> dict[str, int]:
    """Split ``total`` lipids by their ratios into whole numbers (largest remainder)."""
    weight = sum(float(v) for v in comp.values())
    exact = {n: total * float(v) / weight for n, v in comp.items()}
    counts = {n: int(v) for n, v in exact.items()}
    for n in sorted(exact, key=lambda n: counts[n] - exact[n])[:total - sum(counts.values())]:
        counts[n] += 1
    return {n: c for n, c in counts.items() if c}


def membrane_options(ring: dict) -> str:
    # inside_protein needs the circle as well: without it COBY also finds slivers of "inside" between
    # the ends of the belt and stops
    return f"inside_protein:True patch:circle:cx:0:cy:0:radius:{ring['radius_nm'] - 0.3:.2f}"


def check_disc(gro: Path, molecules, info, lipid_names: list[str], ring: dict) -> dict:
    """gromacs stage: every lipid must be inside the belt, in two leaflets."""
    import numpy as np
    from .selfassembly import HEAD_NAMES, _molecule_slices
    from .structure import read_gro
    _, atoms, box = read_gro(gro)
    heads = []
    for name, s, _e in _molecule_slices(molecules, info):
        if name in lipid_names:
            names = info.moleculetypes[name].atom_names
            heads.append(s + next((i for i, n in enumerate(names) if n in HEAD_NAMES), 0))
    p = np.array([[atoms[i].x, atoms[i].y, atoms[i].z] for i in heads]) - np.array(box[:3]) / 2
    outside = int((np.hypot(p[:, 0], p[:, 1]) > ring["radius_nm"]).sum()) if len(p) else 0
    upper, lower = (int((p[:, 2] > 0).sum()), int((p[:, 2] < 0).sum())) if len(p) else (0, 0)
    if outside or not upper or not lower:
        raise NanodiscError(f"the disc was not built correctly: {outside} of {len(p)} lipids are outside the belt, "
                            f"{upper} in the upper and {lower} in the lower leaflet. See 03_membrane/coby.log")
    scaffold = SCAFFOLDS.get(ring["name"])
    return {"lipids_upper": upper, "lipids_lower": lower, "belt_radius_nm": ring["radius_nm"],
            "experiment": scaffold.reference if scaffold else None}
