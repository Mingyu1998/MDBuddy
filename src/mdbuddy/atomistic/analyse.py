"""`mdbuddy atomistic analyse <build>`: is the simulated all-atom system stable?

Reads a trajectory of any of the three engines (GROMACS .xtc, AMBER .nc, OpenMM .dcd) and reports the box, the
density, the protein's RMSD and fluctuations, where each ligand is, and for a membrane the area per lipid, the
thickness and the order of the lipid chains, with a warning for each sign that something is wrong.

It is a health check before spending computer time on a long run, not an analysis for a paper.
"""

from __future__ import annotations

import contextlib
import json
import math
import os
import sys
from pathlib import Path
from typing import Optional

from ..analyse import AnalysisError, _hull_area, _round
from ..selfassembly import _kabsch

MAX_FRAMES = 200
# the trajectory of each engine, and the factor that turns its lengths into nm
ENGINES = {"gromacs": ("*.xtc", 1.0), "amber": ("*.nc", 0.1), "openmm": ("*.dcd", 0.1)}
WATER = {"WAT", "HOH", "SOL", "TIP3", "T3P", "SPC"}
IONS = {"NA", "K", "CL", "MG", "CA", "ZN", "SOD", "POT", "CLA", "CAL", "ZN2", "NA+", "K+", "CL-", "BR", "RB", "CS", "LI", "IOD", "F"}
# Limits for the warnings
VOLUME_DRIFT = 0.02   # relative change of the volume between the third and the last quarter
RMSD_NM = 0.5         # backbone RMSD to the start
LIGAND_NM = 0.5       # how far a ligand may move in the pocket
CONTACT_NM = 0.45     # a ligand atom this close to the solute counts as a contact
AREA_DRIFT = 0.02
DENSITY = (0.95, 1.15)  # g/cm3 of a solution system at 1 bar
NEAR_NM = 1.5         # lipids this close to the protein count for the thickness near it


def trajectories(build: Path) -> list[Path]:
    """Every trajectory of the build, in the order the protocol runs them, minimisation left out."""
    out = []
    for engine, (pattern, _) in ENGINES.items():
        found = [p for p in sorted((build / engine).glob(pattern)) if "minimization" not in p.name and p.stat().st_size]
        out += sorted(found, key=lambda p: ("production" in p.name, p.name))
    return out


def _engine(traj: Path) -> tuple[str, float]:
    for engine, (pattern, factor) in ENGINES.items():
        if traj.name.endswith(pattern[1:]):
            return engine, factor
    raise AnalysisError(f"{traj.name}: not a trajectory of GROMACS (.xtc), AMBER (.nc) or OpenMM (.dcd)")


def cell_matrix(lengths, angles):
    """The three cell vectors as rows, in the order GROMACS and AMBER write them."""
    import numpy as np
    a, b, c = (float(v) for v in lengths)
    al, be, ga = np.radians([float(v) for v in angles])
    cx = c * np.cos(be)
    cy = c * (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)
    return np.array([[a, 0.0, 0.0], [b * np.cos(ga), b * np.sin(ga), 0.0],
                     [cx, cy, math.sqrt(max(0.0, c * c - cx * cx - cy * cy))]])


def to_nearest(points, anchor, cell, inverse=None):
    """The whole group moved by the one cell vector that brings it closest to ``anchor``; its shape is kept."""
    d = points.mean(axis=0) - anchor
    return points + (nearest(d, cell, inverse) - d)


def nearest(d, cell, inverse=None):
    """The shortest periodic image of the displacements ``d``. The box lengths alone would be wrong in a triclinic
    cell such as a truncated octahedron, where the images lie along the cell vectors."""
    import numpy as np
    inverse = np.linalg.inv(cell) if inverse is None else inverse
    return d - np.round(d @ inverse) @ cell


def _volume(lengths, angles) -> float:
    """Volume of a cell from its lengths and angles. A truncated octahedron holds 77 % of the cube around it."""
    import numpy as np
    a, b, c = lengths
    al, be, ga = np.radians(angles)
    return float(a * b * c * math.sqrt(max(0.0, 1 - np.cos(al) ** 2 - np.cos(be) ** 2 - np.cos(ga) ** 2
                                           + 2 * np.cos(al) * np.cos(be) * np.cos(ga))))


def _flush_c_output() -> None:
    """Flush what C code has written but not yet handed to the operating system.

    A C library writes through its own buffered stdout, and when that is a file (as `--json > file` makes it)
    the text can sit in the buffer until the program ends - long after the lines below have put file
    descriptor 1 back."""
    try:
        import ctypes

        ctypes.CDLL(None).fflush(None)
    except Exception:  # pragma: no cover - no libc to call, so nothing is buffered there either
        pass


@contextlib.contextmanager
def quiet():
    """Send what a C library prints to stderr, so that --json writes nothing but JSON.

    mdtraj's reader announces every DCD file it opens ("dcdplugin) detected ..."), straight to file
    descriptor 1, which a redirected `--json` would then not be able to read back."""
    try:
        sys.stdout.flush()
        _flush_c_output()
        saved = os.dup(1)
        os.dup2(2, 1)
    except (AttributeError, OSError):  # pragma: no cover - a stdout that cannot be duplicated
        yield
        return
    try:
        yield
    finally:
        try:
            sys.stdout.flush()
            _flush_c_output()
        finally:
            os.dup2(saved, 1)
            os.close(saved)


def iter_frames(traj: Path, atoms=None):
    """(time in ps or None, xyz in nm, the cell vectors in nm as rows, cell volume in nm3) of at most MAX_FRAMES
    evenly spaced frames."""
    import numpy as np
    try:
        import mdtraj
    except ImportError as exc:
        raise AnalysisError("reading a trajectory needs mdtraj: pip install mdtraj") from exc
    engine, factor = _engine(traj)
    with quiet(), mdtraj.open(str(traj)) as fh:
        n = len(fh)
    if not n:
        raise AnalysisError(f"{traj.name} holds no frame")
    stride = max(1, math.ceil(n / MAX_FRAMES))
    with contextlib.ExitStack() as stack:
        with quiet():       # only around the reading: the caller may write to stdout between two frames
            fh = stack.enter_context(mdtraj.open(str(traj)))
        for i in range(0, n, stride):
            with quiet():
                fh.seek(i)
                data = fh.read(n_frames=1)
            if engine == "gromacs":
                xyz, time, _, vectors = data
                cell, volume = np.array(vectors[0], float), abs(float(np.linalg.det(vectors[0])))
            else:
                if engine == "amber":
                    xyz, time, lengths, angles = data[:4]
                else:
                    xyz, lengths, angles = data[:3]
                    time = None
                cell, volume = cell_matrix(lengths[0], angles[0]), _volume(lengths[0], angles[0])
            point = xyz[0] if atoms is None else xyz[0][atoms]
            yield ((None if time is None else float(time[0])), point.astype(float) * factor,
                   cell * factor, volume * factor ** 3)


class System:
    """What the topology says about the atoms: which are protein, ligand, lipid, water or ions."""

    def __init__(self, build: Path, spec, restraints: dict):
        import numpy as np
        self.build, self.spec = build, spec
        structure = _topology(build)
        self.names = [a.name for a in structure.atoms]
        self.mass = np.array([a.mass for a in structure.atoms])
        self.element = np.array([a.atomic_number for a in structure.atoms])
        self.residue = np.array([a.residue.idx for a in structure.atoms])
        self.resname = [r.name.strip().upper() for r in structure.residues]
        self.backbone = np.array(restraints["backbone"], int)
        self.lipid_heads = np.array(restraints.get("lipid", []), int)
        self.ligand_names = [l["resname"].upper() for l in spec.ligands]
        lipids = self._lipid_residues(structure)
        solvent = WATER | IONS | lipids
        self.ligands = {}  # "NAME" or "NAME_2" -> the heavy atoms of that copy
        counts: dict[str, int] = {}
        for r in structure.residues:
            name = r.name.strip().upper()
            if name in self.ligand_names:
                counts[name] = counts.get(name, 0) + 1
                self.ligands[r.idx] = np.array([a.idx for a in r.atoms if a.atomic_number > 1], int)
        self.copies = counts
        ligand_residues = set(self.ligands)
        # the protein (or nucleic acid): the heavy atoms of the solute that are not a ligand
        self.protein = np.array([a.idx for a in structure.atoms if a.atomic_number > 1
                                 and self.resname[a.residue.idx] not in solvent
                                 and a.residue.idx not in ligand_residues], int)
        self.n_atoms = len(structure.atoms)
        self.hydrogens = self._chain_hydrogens(structure, lipids)

    def label(self, residue: int) -> str:
        """The name of a ligand copy: BNZ, or BNZ_1, BNZ_2 ... when the structure holds several."""
        name = self.resname[residue]
        if self.copies.get(name, 0) < 2:
            return name
        same = [i for i in self.ligands if self.resname[i] == name]
        return f"{name}_{same.index(residue) + 1}"

    def _lipid_residues(self, structure) -> set:
        """Residue names of the membrane: those of the lipids the spec asks for, and the parts Lipid21 splits them into."""
        if not self.spec.is_membrane:
            return set()
        from .amber import MEMBRANE_RESIDUES
        names = {n.upper() for side in self.spec.leaflets.values() for n in side}
        return names | {n.upper() for n in MEMBRANE_RESIDUES} | {"PC", "PE", "PGR", "PH-", "PS"}

    def _chain_hydrogens(self, structure, lipids: set) -> list:
        """(carbon, hydrogen) pairs of the CH2 groups of lipid chains, for the order parameter."""
        import numpy as np
        if not len(self.lipid_heads):
            return []
        pairs = []
        for a in structure.atoms:
            if a.atomic_number != 6 or self.resname[a.residue.idx] not in lipids:
                continue
            h = [b.idx for b in a.bond_partners if b.atomic_number == 1]
            carbons = [b for b in a.bond_partners if b.atomic_number == 6]
            if len(h) == 2 and len(carbons) == 2:  # a CH2 in the middle of a chain
                pairs += [(a.idx, i) for i in h]
        return np.array(pairs, int) if pairs else []


def _topology(build: Path):
    """The atoms of the system, from whichever topology the build has (the atom order is the same in all engines)."""
    try:
        import parmed
    except ImportError as exc:
        raise AnalysisError("reading the topology needs ParmEd: pip install parmed") from exc
    import warnings
    work, last = build / "05_topology", ""
    for path, kwargs in ((build / "amber" / "system.prmtop", {}), (work / "system.prmtop", {}),
                         (work / "system.top", {"xyz": str(work / "system.gro")}),
                         (build / "gromacs" / "topol.top", {"xyz": str(build / "gromacs" / "system.gro")})):
        if path.is_file():
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    return parmed.load_file(str(path), **kwargs)
                except Exception as exc:  # noqa: BLE001 - another topology may still work
                    last = f"{path.name}: {exc}"
    raise AnalysisError(f"no topology found in {build} (amber/system.prmtop or gromacs/topol.top)"
                        + (f"; {last}" if last else ""))


def _unwrap(xyz, reference, cell, inverse=None):
    """Each atom at the periodic copy nearest to where the reference structure puts it."""
    if not len(xyz):
        return xyz
    rel = reference - reference[0]
    moved = xyz - xyz[0] - rel
    return xyz[0] + rel + nearest(moved, cell, inverse)


def _midplane(z, Lz):
    """Centre of the head groups along the periodic z axis, and their signed distance from it."""
    import numpy as np
    angle = 2 * math.pi * z / Lz
    c = math.atan2(np.sin(angle).mean(), np.cos(angle).mean()) / (2 * math.pi) * Lz
    d = z - c
    for _ in range(3):
        d = z - c
        d -= Lz * np.round(d / Lz)
        if not ((d > 0).any() and (d < 0).any()):
            break
        c += (d[d > 0].mean() + d[d < 0].mean()) / 2
    return c, d


def analyse(build: Path, traj: Optional[Path] = None, series: bool = False) -> dict:
    """``series``: also return the value of every frame, for `mdbuddy atomistic compare`."""
    import numpy as np
    from . import spec as aa_spec
    build = Path(build)
    if not (build / "spec.resolved.yaml").is_file():
        raise AnalysisError(f"{build} is not a finished MDBuddy build (no spec.resolved.yaml)")
    lock = json.loads((build / "mdbuddy.lock.json").read_text()) if (build / "mdbuddy.lock.json").is_file() else {}
    if lock.get("kind") not in (None, "atomistic"):
        raise AnalysisError(f"{build} is a Martini build: use `mdbuddy analyse`")
    spec = aa_spec.load(build / "spec.resolved.yaml")
    if traj is None:
        found = trajectories(build)
        if not found:
            raise AnalysisError(f"no trajectory in {build}: run the simulation first (see README.md there), or pass --traj")
        traj = found[-1]
    traj = Path(traj)
    engine, _ = _engine(traj)
    restraints = json.loads((build / "05_topology" / "restraints.json").read_text())
    system = System(build, spec, restraints)

    frames = list(iter_frames(traj))
    if len(frames) < 2:
        raise AnalysisError(f"{traj.name} has fewer than two frames")
    times = [f[0] for f in frames]
    box = np.array([np.diag(f[2]) for f in frames])
    volume = np.array([f[3] for f in frames])
    if len(frames[0][1]) != system.n_atoms:
        raise AnalysisError(f"{traj.name} has {len(frames[0][1])} atoms, the topology {system.n_atoms}; "
                            "is this a trajectory of this build?")
    q = max(1, len(frames) // 4)
    drift = volume[-q:].mean() / (volume[-2 * q:-q].mean() if len(frames) >= 4 else volume[0]) - 1
    mass_g = system.mass.sum() / 6.02214076e23
    density = mass_g / (volume * 1e-21)  # nm3 -> cm3

    result: dict = {"engine": engine, "trajectory": traj.name, "frames": len(frames),
                    "atoms": system.n_atoms, "box_nm": {"first": [_round(v) for v in box[0]], "last": [_round(v) for v in box[-1]]},
                    "volume_nm3": {"mean": _round(volume[-2 * q:].mean(), 1), "last": _round(volume[-1], 1)},
                    "volume_drift": _round(drift, 4),
                    "density_g_cm3": {"mean": _round(density[-2 * q:].mean()), "last": _round(density[-1])}}
    if times[0] is not None:
        result["time_ns"] = [_round(times[0] / 1000), _round(times[-1] / 1000)]
    warnings: list[str] = []
    if abs(drift) > VOLUME_DRIFT:
        warnings.append(f"the volume still changes ({drift:+.1%} between the third and the last quarter of the run): "
                        "not equilibrated yet, continue the run")
    if not spec.is_membrane and not DENSITY[0] < density[-2 * q:].mean() < DENSITY[1]:
        warnings.append(f"the density is {density[-2 * q:].mean():.3f} g/cm3, outside {DENSITY[0]}-{DENSITY[1]}. A system "
                        "that tleap solvated starts near 0.8 and contracts during the NPT stages, so this is expected "
                        "before equilibration and a problem after it")

    start = _start_structure(build, system.n_atoms)
    every = _measure(system, frames, start, spec.is_membrane)
    result.update(_protein(every, q, warnings, system))
    result.update(_ligands(every, q, warnings, system))
    if spec.is_membrane:
        result.update(_membrane(every, q, warnings, system))
    if series:
        result["series"] = {k: v for k, v in every.items() if k != "rmsf_nm"}
        result["series"]["time_ns"] = [None if t is None else t / 1000 for t in times]
    return result | {"warnings": warnings}


def read_gro_xyz(path: Path):
    """The coordinates of a .gro file in nm. MDBuddy writes six decimals, which the fixed columns of a reader for
    three decimals would misread."""
    import numpy as np
    lines = Path(path).read_text().splitlines()
    n = int(lines[1])
    points = [i for i, c in enumerate(lines[2][20:]) if c == "."]
    width = points[1] - points[0]
    return np.array([[float(l[20 + k * width:20 + (k + 1) * width]) for k in range(3)] for l in lines[2:2 + n]])


def _start_structure(build: Path, n_atoms: int):
    """The coordinates the build started from, in nm."""
    import numpy as np
    gro = build / "gromacs" / "system.gro"
    if gro.is_file():
        xyz = read_gro_xyz(gro)
        if len(xyz) == n_atoms:
            return xyz
    rst = build / "amber" / "system.rst7"
    if rst.is_file():
        import parmed
        xyz = parmed.load_file(str(rst)).coordinates
        if len(xyz) == n_atoms:
            return np.array(xyz) / 10
    raise AnalysisError(f"no start structure with {n_atoms} atoms in {build} (gromacs/system.gro or amber/system.rst7)")


def _measure(system, frames, start, membrane: bool) -> dict:
    """Every frame: protein RMSD, ligand positions, membrane geometry. Also the fluctuation of each residue."""
    import numpy as np
    bb, heavy = system.backbone, system.protein
    reference = start[bb]
    labels = {r: system.label(r) for r in system.ligands}
    out: dict = {"backbone_rmsd_nm": [], "ligand_rmsd_nm": {n: [] for n in labels.values()},
                 "ligand_contact_nm": {n: [] for n in labels.values()}}
    if membrane:
        out.update({"thickness_nm": [], "thickness_near_nm": [], "area_per_lipid_nm2": [], "order_parameter": []})
    aligned = []
    anchor = start[heavy].mean(axis=0) if len(heavy) else None
    for _, xyz, cell, _v in frames:
        inverse = np.linalg.inv(cell)
        p = _unwrap(xyz[bb], reference, cell, inverse)
        if len(bb):
            R, shift = _kabsch(reference, p)
            out["backbone_rmsd_nm"].append(math.sqrt((((reference @ R.T + shift) - p) ** 2).sum(axis=1).mean()))
            Rp, shift_p = _kabsch(p, reference)  # the same structure in the frame of the start, for the fluctuations
            aligned.append(p @ Rp.T + shift_p)
        solute = _unwrap(xyz[heavy], start[heavy], cell, inverse)
        for residue, atoms in system.ligands.items():
            name = labels[residue]
            lig = _unwrap(xyz[atoms], start[atoms], cell, inverse)
            if anchor is not None:  # the copy of the ligand that sits next to the protein, as in the start structure
                lig = to_nearest(lig, solute.mean(axis=0), cell, inverse)
            if len(heavy):
                d = nearest(lig[:, None] - solute[None], cell, inverse)
                out["ligand_contact_nm"][name].append(float(np.sqrt((d ** 2).sum(axis=2)).min()))
            # how far the ligand moved once protein and ligand are put in the frame of the start structure
            begin = to_nearest(start[atoms], anchor, cell, inverse) if anchor is not None else start[atoms]
            together = np.vstack([p, lig])
            R2, shift2 = _kabsch(np.vstack([reference, begin]), together)
            moved = (begin @ R2.T + shift2) - lig
            out["ligand_rmsd_nm"][name].append(math.sqrt((moved ** 2).sum(axis=1).mean()))
        if membrane:
            _membrane_frame(system, xyz, cell, solute, out)
    if aligned:
        a = np.array(aligned)
        mean = a.mean(axis=0)
        for i, y in enumerate(a):  # align once more on the average structure
            R, shift = _kabsch(y, mean)
            a[i] = y @ R.T + shift
        out["rmsf_nm"] = np.sqrt(((a - a.mean(axis=0)) ** 2).sum(axis=2).mean(axis=0))
    else:
        out["rmsf_nm"] = np.zeros(0)
    for key in ("ligand_rmsd_nm", "ligand_contact_nm"):
        out[key] = {k: v for k, v in out[key].items() if v}
    return out


def _membrane_frame(system, xyz, cell, protein, out) -> None:
    """A membrane system always has a rectangular box, so the lengths on the diagonal describe it."""
    import numpy as np
    box = np.diag(cell)
    heads = xyz[system.lipid_heads]
    c, d = _midplane(heads[:, 2], box[2])
    up, lo = d[d > 0], d[d < 0]
    if not len(up) or not len(lo):
        raise AnalysisError("could not find two leaflets normal to z; is this a bilayer?")
    out["thickness_nm"].append(float(up.mean() - lo.mean()))
    inside, near = 0.0, None
    if len(protein):
        dz = protein[:, 2] - c
        dz -= box[2] * np.round(dz / box[2])
        in_membrane = protein[np.abs(dz) < NEAR_NM][:, :2]
        inside = _hull_area(in_membrane)
        if len(in_membrane):
            gap = heads[:, None, :2] - in_membrane[None]
            gap -= box[:2] * np.round(gap / box[:2])
            close = (gap ** 2).sum(axis=2).min(axis=1) < NEAR_NM ** 2
            a, b = d[close & (d > 0)], d[close & (d < 0)]
            near = float(a.mean() - b.mean()) if len(a) > 2 and len(b) > 2 else None
    out["thickness_near_nm"].append(near)
    out["area_per_lipid_nm2"].append(float((box[0] * box[1] - inside) / (len(heads) / 2)))
    if len(system.hydrogens):
        v = xyz[system.hydrogens[:, 1]] - xyz[system.hydrogens[:, 0]]
        v -= box * np.round(v / box)
        cos = v[:, 2] / np.linalg.norm(v, axis=1)
        out["order_parameter"].append(float(np.abs(0.5 * (3 * cos ** 2 - 1)).mean()))


def _protein(every: dict, q: int, warnings: list[str], system) -> dict:
    import numpy as np
    rmsd = every["backbone_rmsd_nm"]
    if not len(system.backbone):
        return {}
    out = {"protein": {"backbone_rmsd_nm": _round(np.mean(rmsd[-q:])), "rmsf_nm": {
        "mean": _round(float(np.mean(every["rmsf_nm"]))), "max": _round(float(np.max(every["rmsf_nm"])))}}}
    if out["protein"]["backbone_rmsd_nm"] > RMSD_NM:
        warnings.append(f"the backbone RMSD to the start is {out['protein']['backbone_rmsd_nm']:g} nm: the structure is "
                        "changing, which may be real or a sign of a wrong protonation state or force field")
    return out


def _ligands(every: dict, q: int, warnings: list[str], system) -> dict:
    import numpy as np
    out = {}
    for name, values in every["ligand_rmsd_nm"].items():
        moved = float(np.mean(values[-q:]))
        row = {"moved_nm": _round(moved)}
        contact = every["ligand_contact_nm"].get(name)
        if contact:
            row["closest_to_solute_nm"] = _round(float(np.mean(contact[-q:])))
            row["frames_in_contact"] = _round(float(np.mean([c < CONTACT_NM for c in contact])), 2)
        out[name] = row
        if moved > LIGAND_NM:
            warnings.append(f"{name} moved {moved:.2f} nm from where it started (protein and ligand aligned together): "
                            "it may be leaving its site")
        if contact and row["frames_in_contact"] < 0.5:
            warnings.append(f"{name} touches the solute in only {row['frames_in_contact']:.0%} of the frames: "
                            "it is mostly in the solvent")
    return {"ligands": out} if out else {}


def _membrane(every: dict, q: int, warnings: list[str], system) -> dict:
    import numpy as np
    apl, thick = every["area_per_lipid_nm2"], every["thickness_nm"]
    out = {"membrane": {"lipids": int(len(system.lipid_heads)),
                        "area_per_lipid_nm2": {"mean": _round(np.mean(apl[-2 * q:])), "last": _round(apl[-1])},
                        "thickness_nm": {"mean": _round(np.mean(thick[-2 * q:])), "last": _round(thick[-1])}}}
    near = [v for v in every["thickness_near_nm"][-2 * q:] if v is not None]
    if near:
        out["membrane"]["thickness_near_protein_nm"] = _round(np.mean(near))
    if every["order_parameter"]:
        out["membrane"]["chain_order"] = _round(np.mean(every["order_parameter"][-2 * q:]))
        out["membrane"]["chain_order_note"] = "mean |SCD| of the CH2 groups in the chains; about 0.2 in a fluid bilayer"
    if len(apl) >= 4:
        change = np.mean(apl[-q:]) / np.mean(apl[-2 * q:-q]) - 1
        if abs(change) > AREA_DRIFT:
            warnings.append(f"the area per lipid still changes ({change:+.1%} between the third and the last quarter): "
                            "not equilibrated yet")
    return out


def report(r: dict) -> str:
    out = [f"{r['trajectory']} ({r['engine']}): {r['frames']} frames, {r['atoms']} atoms"
           + (f", {r['time_ns'][0]:g} to {r['time_ns'][1]:g} ns" if "time_ns" in r else ""),
           f"  box            {' x '.join(f'{v:.2f}' for v in r['box_nm']['first'])} -> "
           f"{' x '.join(f'{v:.2f}' for v in r['box_nm']['last'])} nm, volume drift {r['volume_drift']:+.1%}",
           f"  density        {r['density_g_cm3']['mean']:.3f} g/cm3"]
    if "protein" in r:
        p = r["protein"]
        out.append(f"  protein        backbone RMSD {p['backbone_rmsd_nm']:.3f} nm, fluctuation {p['rmsf_nm']['mean']:.3f} nm "
                   f"(largest {p['rmsf_nm']['max']:.3f})")
    for name, lig in r.get("ligands", {}).items():
        line = f"  {name:<14} moved {lig['moved_nm']:.2f} nm"
        if "closest_to_solute_nm" in lig:
            line += f", closest contact {lig['closest_to_solute_nm']:.2f} nm, in contact in {lig['frames_in_contact']:.0%} of frames"
        out.append(line)
    if "membrane" in r:
        m = r["membrane"]
        out += [f"  area per lipid {m['area_per_lipid_nm2']['mean']:.3f} nm2 ({m['lipids']} lipids; the protein's area is "
                "subtracted)",
                f"  thickness      {m['thickness_nm']['mean']:.2f} nm between head groups"
                + (f", {m['thickness_near_protein_nm']:.2f} nm near the protein" if "thickness_near_protein_nm" in m else "")]
        if "chain_order" in m:
            out.append(f"  chain order    {m['chain_order']:.3f} (mean |SCD| of the chain CH2 groups)")
    out += [f"  WARNING {w}" for w in r["warnings"]] or ["  no sign of a problem"]
    return "\n".join(out)
