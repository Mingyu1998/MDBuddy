"""`mdbuddy analyse <build>`: is the simulated system stable? (needs mdtraj to read the .xtc)

Reads the last trajectory of a build and reports the box, the area per lipid, the bilayer thickness and
the protein's tilt, depth and backbone RMSD relative to the start, with a warning for each sign that
something is wrong. It is a health check before spending more time on a run, not an analysis for a paper.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Optional

from . import spec as spec_mod
from . import topology
from .selfassembly import HEAD_NAMES, _kabsch, _molecule_slices, _unwrap_chain
from .structure import read_gro

MAX_FRAMES = 200
# Limits for the warnings
DRIFT = 0.02  # relative change of the area between the third and the last quarter of the run
TILT_DEG = 20.0
DEPTH_NM = 1.0
RMSD_NM = 0.6
SHRINK = 0.07  # loss of box area since the end of the first quarter: buckling or gel formation


class AnalysisError(RuntimeError):
    pass


def _latest(gmx: Path) -> Path:
    found = [p for p in sorted(gmx.glob("step*.xtc")) if "minimization" not in p.name and p.stat().st_size]
    if not found:
        raise AnalysisError(f"no trajectory (step*.xtc) in {gmx}: run the simulation first (run.sh), or pass --traj")
    return found[-1]


def _several_membranes(spec) -> bool:
    heights = set()
    for raw in spec.data["coby"]["membranes"]:
        cz = [t.split(":")[1] for t in raw.split() if t.lower().startswith("cz:") and t.count(":") == 1]
        heights.add(float(cz[-1]) if cz else 0.0)
    return len(heights) > 1


def _frames(traj: Path, atoms):
    """(times in ps, xyz of the chosen atoms, box lengths) of at most MAX_FRAMES evenly spaced frames."""
    import numpy as np
    try:
        import mdtraj
    except ImportError as exc:
        raise AnalysisError("reading a trajectory needs mdtraj: pip install mdtraj") from exc
    with mdtraj.open(str(traj)) as fh:
        n = len(fh)
    stride = max(1, math.ceil(n / MAX_FRAMES))
    t, x, box = [], [], []
    with mdtraj.open(str(traj)) as fh:
        for i in range(0, n, stride):
            fh.seek(i)
            xyz, time, _, vectors = fh.read(n_frames=1, atom_indices=atoms)
            x.append(xyz[0].astype(float))
            t.append(float(time[0]))
            box.append(np.diag(vectors[0]).astype(float))
    return np.array(t), x, np.array(box)


def _hull_area(points) -> float:
    if len(points) < 3:
        return 0.0
    try:
        from scipy.spatial import ConvexHull
        return float(ConvexHull(points).volume)  # in 2D the "volume" is the area
    except Exception:  # noqa: BLE001 - scipy is optional, and points on a line have no hull
        return 0.0


def _round(v, n=3):
    return None if v is None else round(float(v), n)


def analyse(build: Path, traj: Optional[Path] = None) -> dict:
    import numpy as np
    build = Path(build)
    gmx = build / "gromacs"
    if not (gmx / "topol.top").exists():
        raise AnalysisError(f"{build} is not a finished MDBuddy build (no gromacs/topol.top)")
    spec = spec_mod.load(build / "spec.resolved.yaml")
    state = json.loads((build / ".mdbuddy_state.json").read_text())
    traj = Path(traj) if traj else _latest(gmx)
    info = topology.parse(gmx / "topol.top")
    lipids = set(spec.lipid_names())
    protein = {m[0] for m in state.get("protein_molecules", []) + state.get("cg_molecules", [])}

    heads, bb, molecules = [], [], []  # molecules: the backbone slice of each protein molecule
    for name, s, e in _molecule_slices(info.molecules, info):
        names = info.moleculetypes[name].atom_names
        if name in lipids:
            heads.append(s + next((i for i, n in enumerate(names) if n in HEAD_NAMES), 0))
        elif name in protein:
            first = len(bb)
            bb += [s + i for i, n in enumerate(names) if n == "BB"]
            molecules.append(slice(first, len(bb)))
    n_atoms = sum(info.moleculetypes[n].natoms * c for n, c in info.molecules)
    _, start_atoms, start_box = read_gro(gmx / "step5_input.gro")
    if len(start_atoms) != n_atoms:
        raise AnalysisError("step5_input.gro and topol.top do not match; rebuild the system")
    chosen = np.array(bb + heads)
    t, x, box = _frames(traj, chosen)
    if len(t) < 2:
        raise AnalysisError(f"{traj.name} has fewer than two frames")

    warnings: list[str] = []
    result: dict = {"trajectory": traj.name, "time_ns": [_round(t[0] / 1000), _round(t[-1] / 1000)], "frames": len(t),
                    "box_nm": {"first": [_round(v) for v in box[0]], "last": [_round(v) for v in box[-1]]}}
    q = max(1, len(t) // 4)
    area = box[:, 0] * box[:, 1]
    third, last = area[-2 * q:-q].mean() if len(t) >= 4 else area[0], area[-q:].mean()
    drift = last / third - 1
    result["area_drift"] = _round(drift, 4)
    if abs(drift) > DRIFT:
        warnings.append(f"the membrane area still changes ({drift:+.1%} between the third and the last quarter of the "
                        "run): not equilibrated yet, continue the run")
    settled = area[q:2 * q].mean() if len(t) >= 4 else area[0]
    if last / settled - 1 < -SHRINK:
        warnings.append(f"the membrane area shrank by {1 - last / settled:.0%}: look for buckling (see pair_list in "
                        "mdp_parameters.md) or a gel phase (temperature too low for the lipids)")
    if _several_membranes(spec):
        result["note"] = "several membranes: only the box was analysed"
        return result | {"warnings": warnings}

    nb = len(bb)
    start = np.array([[a.x, a.y, a.z] for a in start_atoms])
    L0 = np.array(start_box[:3])

    def midplane(z, Lz):
        # centre of the head groups along a periodic axis, refined from the two leaflet means
        angle = 2 * math.pi * z / Lz
        c = math.atan2(np.sin(angle).mean(), np.cos(angle).mean()) / (2 * math.pi) * Lz
        for _ in range(3):
            d = z - c
            d -= Lz * np.round(d / Lz)
            if not ((d > 0).any() and (d < 0).any()):
                break
            c += (d[d > 0].mean() + d[d < 0].mean()) / 2
        return c, d

    reference = _unwrap_chain(start[bb], L0) if nb else None
    ref_depth = None
    if nb:
        c, _ = midplane(start[heads][:, 2], L0[2])
        ref_depth = reference[:, 2].mean() - c
        ref_depth -= L0[2] * round(ref_depth / L0[2])
    thick, apl, tilt, depth, rmsd, leaflets = [], [], [], [], [], []
    for xyz, L in zip(x, box):
        c, d = midplane(xyz[nb:, 2], L[2])
        up, lo = d[d > 0], d[d < 0]
        if not len(up) or not len(lo):
            raise AnalysisError("could not find two leaflets normal to z; is this a bilayer?")
        leaflets.append((len(up), len(lo)))
        thick.append(up.mean() - lo.mean())
        inside = 0.0
        if nb:
            # each bead goes to the periodic copy nearest to where the start structure puts it
            rel = reference - reference[0]
            moved = xyz[:nb] - xyz[0] - rel
            p = xyz[0] + rel + moved - L * np.round(moved / L)
            R, shift = _kabsch(reference, p)
            tilt.append(math.degrees(math.acos(max(-1.0, min(1.0, R[2, 2])))))
            rmsd.append(math.sqrt((((reference @ R.T + shift) - p) ** 2).sum(axis=1).mean()))
            z = p[:, 2].mean() - c
            depth.append(z - L[2] * round(z / L[2]) - ref_depth)
            dz = p[:, 2] - c
            dz -= L[2] * np.round(dz / L[2])
            in_membrane = np.abs(dz) < 1.5
            inside = sum(_hull_area(p[m][in_membrane[m]][:, :2]) for m in molecules)
        apl.append((L[0] * L[1] - inside) / (len(xyz[nb:]) / 2))

    result["lipids_per_leaflet"] = list(leaflets[-1])
    result["area_per_lipid_nm2"] = {"mean": _round(np.mean(apl[-2 * q:])), "last": _round(apl[-1])}
    if nb:
        result["area_per_lipid_nm2"]["note"] = "box area minus the protein's backbone outline; approximate"
    result["thickness_nm"] = {"mean": _round(np.mean(thick[-2 * q:])), "last": _round(thick[-1])}
    if nb:
        one = len({m[0] for m in state.get("protein_molecules", [])}) == 1 and not state.get("cg_molecules")
        result["protein"] = {"tilt_deg": _round(np.mean(tilt[-q:]), 1), "depth_change_nm": _round(np.mean(depth[-q:])),
                             "backbone_rmsd_nm": _round(np.mean(rmsd[-q:]))}
        p = result["protein"]
        if p["tilt_deg"] > TILT_DEG:
            warnings.append(f"the protein tilted by {p['tilt_deg']:g} degrees from its starting orientation")
        if abs(p["depth_change_nm"]) > DEPTH_NM:
            warnings.append(f"the protein moved {p['depth_change_nm']:+.2f} nm along the membrane normal: check its "
                            "placement")
        if p["backbone_rmsd_nm"] > RMSD_NM:
            warnings.append(f"backbone RMSD to the start is {p['backbone_rmsd_nm']:g} nm: " + (
                "check the elastic network or Go model" if one else
                "with several proteins this includes their motion relative to each other"))
    return result | {"warnings": warnings}


def report(r: dict) -> str:
    out = [f"{r['trajectory']}: {r['time_ns'][0]:g} to {r['time_ns'][1]:g} ns, {r['frames']} frames",
           f"  box            {' x '.join(f'{v:.2f}' for v in r['box_nm']['first'])} -> "
           f"{' x '.join(f'{v:.2f}' for v in r['box_nm']['last'])} nm, area drift {r['area_drift']:+.1%}"]
    if "thickness_nm" in r:
        apl = r["area_per_lipid_nm2"]
        out += [f"  area per lipid {apl['mean']:.3f} nm2" + (" (approximate: protein area subtracted)" if "note" in apl else ""),
                f"  thickness      {r['thickness_nm']['mean']:.2f} nm between head groups",
                f"  leaflets       {r['lipids_per_leaflet'][0]} upper, {r['lipids_per_leaflet'][1]} lower"]
    if "protein" in r:
        p = r["protein"]
        out += [f"  protein        tilt {p['tilt_deg']:g} deg, depth {p['depth_change_nm']:+.2f} nm, backbone RMSD "
                f"{p['backbone_rmsd_nm']:.2f} nm (relative to the start)"]
    if "note" in r:
        out.append(f"  note: {r['note']}")
    out += [f"  WARNING {w}" for w in r["warnings"]] or ["  no sign of a problem"]
    return "\n".join(out)
