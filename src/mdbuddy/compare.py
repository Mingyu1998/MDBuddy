"""Compare the finished runs of a study (`mdbuddy compare report`).

Each run gives one number per quantity: its average after the first part of the trajectory. The runs
of a variant are the sample, not the frames, because the frames of one trajectory are not independent.
Differences to the reference variant come with a 95 % confidence interval (Welch); if it includes zero
the difference is reported as not resolved, which is not the same as no difference.
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Optional

from . import analyse, topology
from .selfassembly import _kabsch, _molecule_slices
from .structure import read_gro, read_pdb

CONTACT_NM = 0.6  # beads closer than this are in contact
DISCARD = 0.25  # part of each trajectory that is left out as equilibration
MIN_FRAMES = 10

METRICS = {  # key: (label, unit, digits)
    "density_g_cm3": ("Density", "g/cm3", 3),
    "thickness_near_nm": ("Bilayer thickness near the protein (1.5 nm)", "nm", 2),
    "thickness_nm": ("Bilayer thickness, all lipids", "nm", 2),
    "area_per_lipid_nm2": ("Area per lipid", "nm2", 3),
    "tilt_deg": ("Protein tilt from its starting orientation", "deg", 1),
    "backbone_rmsd_nm": ("Backbone RMSD to the start", "nm", 3),
    "rmsf_nm": ("Backbone fluctuation (mean RMSF)", "nm", 3),
    "lipids_in_contact": ("Lipids touching the protein", "", 1),
    "belt_radius_nm": ("Belt radius", "nm", 2),
    "order_parameter": ("Order of the lipid chains (mean |SCD| of their CH2 groups)", "", 3),
}
# the all-atom numbers that are not a series over the frames
AA_SINGLE = {"density_g_cm3": lambda r: r["density_g_cm3"]["mean"], "rmsf_nm": lambda r: r["protein"]["rmsf_nm"]["mean"]}
# two-sided 95 % quantiles of Student's t for 1 to 30 degrees of freedom
T95 = (12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262, 2.228, 2.201, 2.179, 2.160, 2.145, 2.131,
       2.120, 2.110, 2.101, 2.093, 2.086, 2.080, 2.074, 2.069, 2.064, 2.060, 2.056, 2.052, 2.048, 2.045, 2.042)


class CompareError(RuntimeError):
    pass


# --- statistics -----------------------------------------------------------------------------

def t95(df: float) -> float:
    """95 % quantile of Student's t; between whole degrees of freedom the larger (safer) value."""
    if df >= 31:
        return 1.96 + 2.5 / df  # within 0.002 of the exact value
    return T95[max(1, int(df)) - 1]


def summary(values: list[float]) -> dict:
    n, mean = len(values), sum(values) / len(values)
    sd = math.sqrt(sum((v - mean) ** 2 for v in values) / (n - 1)) if n > 1 else None
    return {"mean": mean, "se": sd / math.sqrt(n) if n > 1 else None, "n": n, "values": values}


def difference(reference: list[float], values: list[float]) -> dict:
    """values - reference, with Welch's 95 % interval; ``resolved`` is None without replicas."""
    a, b = summary(reference), summary(values)
    diff = b["mean"] - a["mean"]
    if a["n"] < 2 or b["n"] < 2:
        return {"difference": diff, "ci95": None, "resolved": None}
    va, vb = a["se"] ** 2, b["se"] ** 2
    if va + vb == 0:
        return {"difference": diff, "ci95": [diff, diff], "resolved": diff != 0}
    df = (va + vb) ** 2 / (va ** 2 / (a["n"] - 1) + vb ** 2 / (b["n"] - 1))
    half = t95(df) * math.sqrt(va + vb)
    return {"difference": diff, "ci95": [diff - half, diff + half], "resolved": abs(diff) > half}


# --- one run --------------------------------------------------------------------------------

def _close(points, others, L, cutoff: float):
    """For each point: is any of ``others`` within ``cutoff`` (periodic box L)?"""
    import numpy as np
    try:
        from scipy.spatial import cKDTree
    except ImportError:  # slow but exact
        out = np.zeros(len(points), bool)
        for i in range(0, len(points), 200):
            d = points[i:i + 200, None] - others[None]
            d -= L * np.round(d / L)
            out[i:i + 200] = ((d ** 2).sum(axis=2) < cutoff ** 2).any(axis=1)
        return out
    wrap = lambda x: np.minimum(x % L, np.nextafter(L, 0))  # rounding can give exactly L
    d, _ = cKDTree(wrap(others), boxsize=L).query(wrap(points), distance_upper_bound=cutoff)
    return np.isfinite(d)


def _residue_names(build: Path, count: int) -> list[tuple[str, int, str]]:
    """(chain, number, name) of the coarse-grained residues as in the input structure, if they match."""
    pdb = build / "02_cg" / "protein_clean.pdb"
    if pdb.exists():
        seen = dict.fromkeys((a.chain, a.resid, a.icode, a.resname) for a in read_pdb(pdb)[0] if a.record == "ATOM")
        if len(seen) == count:
            return [(c, r, n) for c, r, _, n in seen]
    return [("", i + 1, "") for i in range(count)]


def environment(build: Path, traj: Path, discard: float) -> dict:
    """Lipid contacts and fluctuations of the protein, averaged over the kept part of the trajectory."""
    import numpy as np
    state = json.loads((build / ".mdbuddy_state.json").read_text())
    info = topology.parse(build / "gromacs" / "topol.top")
    proteins = {m[0] for m in state.get("protein_molecules", []) if not m[0].endswith("_BOUND")}
    if not state.get("belts") and not proteins:
        proteins = {m[0] for m in state.get("cg_molecules", [])}
    if not proteins:
        return {}
    from .spec import load
    lipid_names = set(load(build / "spec.resolved.yaml").lipid_names())
    protein, residue_start, bb, lipids, lipid_start, species = [], [], [], [], [], []
    for name, s, e in _molecule_slices(info.molecules, info):
        names = info.moleculetypes[name].atom_names
        if name in proteins:
            for i, n in enumerate(names):
                if n == "BB":  # the first bead of every residue
                    residue_start.append(len(protein))
                    bb.append(len(protein))
                protein.append(s + i)
        elif name in lipid_names:
            lipid_start.append(len(lipids))
            lipids += range(s, e)
            species.append(name)
    if not bb or not lipids:
        return {}
    atoms = np.array(protein + lipids)
    np_, start = len(protein), read_gro(build / "gromacs" / "step5_input.gro")[1]
    ref = np.array([[start[protein[i]].x, start[protein[i]].y, start[protein[i]].z] for i in bb])
    ref = ref - ref.mean(axis=0)
    frames = list(analyse.iter_frames(traj, atoms))
    frames = frames[int(len(frames) * discard):]
    touched, occupancy, aligned = np.zeros(len(species)), np.zeros(len(bb)), []
    for _, xyz, L in frames:
        p, l = xyz[:np_], xyz[np_:]
        touched += np.logical_or.reduceat(_close(l, p, L, CONTACT_NM), lipid_start)
        occupancy += np.logical_or.reduceat(_close(p, l, L, CONTACT_NM), residue_start)
        y = p[bb]
        moved = y - y[0] - (ref - ref[0])  # whole again: next to where the start structure puts each bead
        y = y[0] + (ref - ref[0]) + moved - L * np.round(moved / L)
        R, shift = _kabsch(y, ref)
        aligned.append(y @ R.T + shift)
    a = np.array(aligned)
    mean = a.mean(axis=0)
    for i, y in enumerate(aligned):  # once more on the average structure
        R, shift = _kabsch(y, mean)
        a[i] = y @ R.T + shift
    rmsf = np.sqrt(((a - a.mean(axis=0)) ** 2).sum(axis=2).mean(axis=0))
    n, names = len(frames), np.array(species)
    total = touched.sum()
    enrichment = {}
    if len(set(species)) > 1 and total:
        for s in dict.fromkeys(species):
            enrichment[s] = float((touched[names == s].sum() / total) / (names == s).mean())
    return {"lipids_in_contact": float(total / n), "rmsf_nm": float(rmsf.mean()), "enrichment": enrichment,
            "residues": {"names": _residue_names(build, len(bb)), "rmsf_nm": rmsf.tolist(),
                         "lipid_contact": (occupancy / n).tolist()}}


def measure_atomistic(build: Path, discard: float = DISCARD) -> dict:
    """The same numbers for an all-atom run: from the production trajectory of the engine that wrote one."""
    from .atomistic import analyse as aa_analyse
    found = [p for p in aa_analyse.trajectories(build) if "production" in p.name]
    if not found:
        raise CompareError("no production trajectory yet")
    r = aa_analyse.analyse(build, found[-1], series=True)
    if r["frames"] < MIN_FRAMES:
        raise CompareError(f"only {r['frames']} production frames, at least {MIN_FRAMES} are needed")
    series, skip = r.pop("series", {}), int(r["frames"] * discard)
    metrics = {}
    for key, values in series.items():
        if key in METRICS and isinstance(values, list):
            kept = [float(v) for v in values[skip:] if v is not None]
            if kept:
                metrics[key] = sum(kept) / len(kept)
    for name, values in series.get("ligand_rmsd_nm", {}).items():
        metrics[f"ligand_moved_{name}"] = sum(values[skip:]) / len(values[skip:])
    for name, values in series.get("ligand_contact_nm", {}).items():
        metrics[f"ligand_contact_{name}"] = sum(values[skip:]) / len(values[skip:])
    for key, read in AA_SINGLE.items():
        try:
            metrics[key] = float(read(r))
        except (KeyError, TypeError):
            pass
    length = (r["time_ns"][1] - r["time_ns"][0]) if "time_ns" in r else 0.0
    return {"time_ns": length, "frames": r["frames"], "warnings": r["warnings"], "metrics": metrics, "residues": None,
            "engine": r["engine"]}


def measure(build: Path, discard: float = DISCARD) -> dict:
    """All numbers of one run."""
    lock = build / "mdbuddy.lock.json"
    if lock.is_file() and json.loads(lock.read_text()).get("kind") == "atomistic":
        return measure_atomistic(build, discard)
    traj = build / "gromacs" / "step7_production.xtc"
    if not traj.exists() or not traj.stat().st_size:
        raise CompareError("no production trajectory yet")
    r = analyse.analyse(build, traj, series=True)
    if r["frames"] < MIN_FRAMES:
        raise CompareError(f"only {r['frames']} production frames, at least {MIN_FRAMES} are needed")
    series, skip = r.pop("series", {}), int(r["frames"] * discard)
    metrics = {}
    for key, values in series.items():
        kept = [float(v) for v in list(values)[skip:] if v is not None]
        if key in METRICS and kept:
            metrics[key] = sum(kept) / len(kept)
    env = environment(build, traj, discard)
    metrics.update({k: env[k] for k in ("lipids_in_contact", "rmsf_nm") if k in env})
    metrics.update({f"enrichment_{k}": v for k, v in env.get("enrichment", {}).items()})
    return {"time_ns": r["time_ns"][1] - r["time_ns"][0], "frames": r["frames"], "warnings": r["warnings"],
            "metrics": metrics, "residues": env.get("residues")}


# --- the study ------------------------------------------------------------------------------

def _label(key: str) -> tuple[str, str, int]:
    if key.startswith("enrichment_"):
        return f"Enrichment of {key[len('enrichment_'):]} at the protein (1 = as in the whole membrane)", "", 2
    if key.startswith("ligand_moved_"):
        return f"{key[len('ligand_moved_'):]}: how far it moved from its starting place", "nm", 2
    if key.startswith("ligand_contact_"):
        return f"{key[len('ligand_contact_'):]}: closest distance to the solute", "nm", 2
    return METRICS[key]


def report(study, discard: float = DISCARD) -> dict:
    """Measure every run that has a production trajectory and compare the variants."""
    if not 0 <= discard < 0.9:
        raise CompareError("discard must be from 0 to 0.9 (the part of each trajectory to leave out)")
    runs, notes = [], []
    for run in study.runs:
        row = {"variant": run.variant, "replica": run.replica, "path": str(run.path)}
        try:
            row.update(measure(run.path, discard))
        except (CompareError, analyse.AnalysisError, OSError) as exc:
            notes.append(f"{run.label} is left out: {exc}")
            continue
        notes += [f"{run.label}: {w}" for w in row["warnings"]]
        runs.append(row)
    by_variant = {v: [r for r in runs if r["variant"] == v] for v in study.variants}
    if not by_variant[study.reference]:
        raise CompareError(f"the reference variant '{study.reference}' has no finished run to compare with\n  - "
                           + "\n  - ".join(notes))
    if sum(bool(rs) for rs in by_variant.values()) < 2:
        raise CompareError("fewer than two variants have a production trajectory\n  - " + "\n  - ".join(notes))
    times = [r["time_ns"] for r in runs]
    if max(times) > 1.05 * min(times):
        notes.append(f"the runs have different lengths ({min(times):g} to {max(times):g} ns); let them all finish before "
                     "drawing conclusions")
    few = [v for v, rs in by_variant.items() if 0 < len(rs) < 3]
    if few:
        notes.append(f"fewer than 3 replicas for {', '.join(few)}: "
                     + ("without replicas there is no way to tell a difference from chance"
                        if any(len(by_variant[v]) < 2 for v in few) else "the confidence intervals are very wide"))

    keys = [k for k in METRICS if any(k in r["metrics"] for r in runs)]
    for prefix in ("enrichment_", "ligand_moved_", "ligand_contact_"):
        keys += sorted({k for r in runs for k in r["metrics"] if k.startswith(prefix)})
    metrics, compared = [], 0
    for key in keys:
        label, unit, digits = _label(key)
        values = {v: [r["metrics"][key] for r in rs if key in r["metrics"]] for v, rs in by_variant.items()}
        m = {"key": key, "label": label, "unit": unit, "digits": digits,
             "variants": {v: summary(x) for v, x in values.items() if x}, "differences": {}}
        for v, x in values.items():
            if v != study.reference and x and values[study.reference]:
                m["differences"][v] = difference(values[study.reference], x)
                compared += m["differences"][v]["resolved"] is not None
        metrics.append(m)
    if study.kind == "atomistic" and study.replicas > 1:
        notes.append("all-atom replicas differ in the positions of the ions and in the starting velocities; the structure, "
                     "the parameters and the placement of water and lipids are the same in each")
    if compared >= 5:
        notes.append(f"{compared} differences were tested at the 95 % level, so about {max(1, round(compared * 0.05))} "
                     "can look resolved by chance alone")
    return {"study": study.name, "reference": study.reference, "discard": discard, "changes": study.changes,
            "runs": runs, "metrics": metrics, "notes": notes}


def _number(v: Optional[float], digits: int, sign: str = "") -> str:
    return "-" if v is None else f"{v:{sign}.{digits}f}"


def _with_error(s: dict, digits: int) -> str:
    """'3.71 ± 0.02'; more digits if the error would otherwise read 0.00."""
    if s["se"] is None:
        return _number(s["mean"], digits)
    while s["se"] and float(f"{s['se']:.{digits}f}") == 0 and digits < 6:
        digits += 1
    return f"{_number(s['mean'], digits)} ± {_number(s['se'], digits)}"


def markdown(r: dict) -> str:
    ref = r["reference"]
    out = [f"# {r['study']}", "", f"Reference: **{ref}**. Mean ± standard error over the replicas; the first "
           f"{r['discard']:.0%} of each production run is left out.", ""]
    for v, c in r["changes"].items():
        rs = [x for x in r["runs"] if x["variant"] == v]
        length = f"{len(rs)} x {min(x['time_ns'] for x in rs):g} ns" if rs else "no finished run"
        out.append(f"- {v}: {json.dumps(c) if c else 'the base spec'} ({length})")
    out += ["", f"| Quantity | Variant | Value | Difference to {ref} (95% interval) | |", "|---|---|---|---|---|"]
    for m in r["metrics"]:
        d, unit = m["digits"], f" {m['unit']}" if m["unit"] else ""
        for i, (v, s) in enumerate(m["variants"].items()):
            value = _with_error(s, d) + unit
            x = m["differences"].get(v)
            if x is None:
                cells = ("reference" if v == ref else "", "")
            else:
                ci = x["ci95"]
                cells = (_number(x["difference"], d, "+") + (f" ({_number(ci[0], d, '+')} to {_number(ci[1], d, '+')})" if ci
                                                              else ""),
                         {True: "**resolved**", False: "not resolved", None: "one replica"}[x["resolved"]])
            out.append(f"| {m['label'] if i == 0 else ''} | {v} | {value} | {cells[0]} | {cells[1]} |")
    out += ["", "\"Resolved\" means that the 95% interval excludes zero. \"Not resolved\" means that these runs cannot "
                "tell, not that there is no difference; more replicas narrow the interval."]
    if r["notes"]:
        out += ["", "Notes:", ""] + [f"- {n}" for n in r["notes"]]
    return "\n".join(out) + "\n"


def write(study, r: dict) -> list[Path]:
    """report.md, runs.csv and, if all variants have the same protein, residues.csv in the study folder."""
    paths = [study.path / "report.md", study.path / "runs.csv"]
    paths[0].write_text(markdown(r))
    keys = [m["key"] for m in r["metrics"]]
    with open(paths[1], "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["variant", "replica", "time_ns", "frames", *keys])
        for run in r["runs"]:
            w.writerow([run["variant"], run["replica"], run["time_ns"], run["frames"],
                        *(f"{run['metrics'][k]:.5g}" if k in run["metrics"] else "" for k in keys)])
    tables = [run["residues"] for run in r["runs"]]
    if all(tables) and len({json.dumps(t["names"]) for t in tables}) == 1:
        paths.append(study.path / "residues.csv")
        variants = list(dict.fromkeys(run["variant"] for run in r["runs"]))
        with open(paths[2], "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["chain", "residue", "name"] + [f"{q}_{v}_{s}" for q in ("rmsf_nm", "lipid_contact")
                                                       for v in variants for s in ("mean", "se")])
            for i, name in enumerate(tables[0]["names"]):
                row = list(name)
                for q in ("rmsf_nm", "lipid_contact"):
                    for v in variants:
                        s = summary([run["residues"][q][i] for run in r["runs"] if run["variant"] == v])
                        row += [f"{s['mean']:.4f}", "" if s["se"] is None else f"{s['se']:.4f}"]
                w.writerow(row)
    return paths
