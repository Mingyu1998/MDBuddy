"""Build an all-atom system: structure -> protonation -> parameters -> water and ions -> run files -> checks."""

from __future__ import annotations

import csv
import json
import shutil
from pathlib import Path
from types import SimpleNamespace
from typing import Callable, Optional

from .. import fetch
from ..pipeline import BuildError, grompp_messages, place_protein
from ..provenance import CommandError, Lock
from ..tools import ToolError
from ..workspace import LOCK, WorkspaceError, clear_previous_build
from . import amber, charmm, chemistry, covalent, engines, prepare, tools
from . import ligands as ligand_stage
from .charmm import CharmmError
from .references import for_spec

STAGES = ("fetch", "structure", "orient", "protonation", "ligands", "topology", "engines", "check")
# A replica is built again from the structure; only the ligand parameters are copied, because assigning them
# costs minutes and cannot differ between replicas.
SHARED_WITH_REPLICAS = ("04_ligands",)
# engines agree if they differ by less than this: an absolute part (kJ/mol) and a part of the energy
TOLERANCE = {"bonds and angles": (3.0, 3e-4), "dihedrals": (3.0, 3e-4), "correction maps": (1.0, 3e-4),
             "nonbonded": (20.0, 6e-4)}


def build(spec, force: bool = False, check: bool = True, log: Callable[[str], None] = print,
          reuse: Optional[Path] = None) -> dict:
    """``reuse``: an earlier build of the same system whose ligand parameters this one may take (a replica)."""
    out = spec.output_dir()
    ligand_files = ligand_stage.files(spec)
    missing = [str(p) for p in ligand_files if not p.is_file()]
    if missing:
        raise BuildError("ligands: these files do not exist: " + ", ".join(missing))
    if out.exists() and any(out.iterdir()):
        if not force:
            raise BuildError(f"{out} already exists; use --force to build it again, or change `name`")
        sources = [spec.source_path, *ligand_files]
        sources += [spec.resolve_path(spec.structure["path"])] if spec.structure["path"] else []
        if any(p and out in p.resolve().parents for p in sources):
            raise BuildError(f"{out} contains files that the build needs as input; choose another output_dir")
        clear_previous_build(out)
    out.mkdir(parents=True, exist_ok=True)
    if reuse and Path(reuse).resolve() != out:
        for name in SHARED_WITH_REPLICAS:
            source = Path(reuse) / name
            if source.is_dir() and not (out / name).exists():
                shutil.copytree(source, out / name)
    lock = Lock(out / LOCK)
    lock.data.update(kind="atomistic", spec=spec.data)
    lock.save()
    (out / "spec.resolved.yaml").write_text(spec.to_yaml())
    try:
        return _build(spec, out, lock, check, log)
    except (amber.AmberError, CharmmError, covalent.CovalentError, ligand_stage.LigandError, prepare.PrepareError,
            chemistry.ChemistryError, CommandError, ToolError,
            fetch.FetchError, WorkspaceError) as exc:
        raise BuildError(str(exc)) from exc


def _build(spec, out: Path, lock: Lock, check: bool, log: Callable[[str], None]) -> dict:
    report: dict = {"name": spec.name, "system": spec.data["system"], "forcefield": dict(spec.ff), "notes": spec.notes()}
    for note in report["notes"]:
        log(f"NOTE {note}")

    log("[fetch]")
    entry = lock.stage("fetch")
    source = fetch.fetch_structure(spec, out / "00_input")
    lock.data["inputs"].append(source)
    lock.finish(entry, [out / "00_input" / "input.pdb"], out)
    log(f"    {source.get('url') or source.get('path')}")

    log("[structure]")
    entry = lock.stage("structure")
    work = out / "01_structure"
    work.mkdir(exist_ok=True)
    cx, cleaned, header = prepare.clean(spec, out / "00_input" / "input.pdb")
    cx, repaired = prepare.repair(spec, cx, header, work, lambda: tools.python_with("pdbfixer"), lock, entry)
    prepare.write_complex(work / "structure.pdb", cx)
    report["structure"] = {**cleaned, **repaired}
    _say_structure(report["structure"], log)
    lock.finish(entry, [work / "structure.pdb"], out)

    if spec.is_membrane:
        log("[orient]")
        entry = lock.stage("orient")
        cx, report["orientation"] = _orient(spec, cx, out / "02_orient", log)
        lock.finish(entry, [], out)

    log("[protonation]")
    entry = lock.stage("protonation")
    cx, bonds, states = _protonate(spec, cx, out / "03_protonation", lock, entry)
    report["protonation"], report["disulfides"] = states, [[chemistry.label(a), chemistry.label(b)] for a, b in bonds]
    _say_protonation(states, bonds, spec.structure["ph"], log)
    lock.finish(entry, [], out)

    ligands = out / "04_ligands"
    if spec.ligands:
        log("[ligands]")
        entry = lock.stage("ligands")
        report["ligands"] = ligand_stage.parameters(spec, cx, ligands, lock, entry)
        for l in report["ligands"]:
            log(f"    {l['resname']}: {l['copies']} x {l['smiles']}, charge {l['charge']:+d}, {l['forcefield']}, "
                f"highest parameter penalty {l['highest_penalty']:g}"
                + (f", highest charge penalty {l['highest_charge_penalty']:g}" if "highest_charge_penalty" in l else ""))
            for n in l["notes"]:
                log(f"    NOTE {l['resname']}: {n}")
        lock.finish(entry, [], out)

    # a covalent ligand becomes part of its residue, so it is not a molecule of its own from here on
    cx, covalent_links = covalent.merge(spec, cx)
    for link in covalent_links:
        log(f"    {link.resname} is bonded to {link.residue_name}{link.residue[1]}: they are built as one residue")

    _, table = amber.numbered(cx, ions_first=spec.family == "charmm")
    with open(out / "residues.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, ["new", "chain", "resid", "icode", "resname"])
        w.writeheader()
        w.writerows(table)

    log("[topology]")
    entry = lock.stage("topology")
    work = out / "05_topology"
    work.mkdir(exist_ok=True)
    if spec.family == "charmm":
        built = charmm.build(spec, cx, bonds, table, work, ligands, lock, entry, log)
        lock.data["forcefield_files"].append(built["forcefield"])
    else:
        packed = {}
        if spec.is_membrane:
            log("    packing lipids and water around the protein (this takes some minutes)")
            packed = amber.pack_membrane(spec, cx, bonds, table, work, ligands, lock, entry)
            log(f"    {packed['lipids']} lipids packed; pushing the last overlaps apart")
            lipids = report["membrane"] = packed
            for side in ("upper", "lower"):
                log(f"    {side} leaflet: " + ", ".join(f"{n} {k}" for k, n in sorted(lipids["composition"][side].items())))
            if lipids["removed"]:
                log(f"    removed {lipids['removed']} lipids that passed through a ring or were mirror images")
        built = amber.solvate(spec, cx, bonds, table, work, ligands, packed, lock, entry)
    report["result"] = built
    cation, anion = [k for k in built["ions"] if k in ("Na+", "K+")][0], "Cl-"
    log(f"    {built['atoms']} atoms, box {' x '.join(f'{b / 10:.2f}' for b in built['box_A'][:3])} nm, solute charge "
        f"{built['ions']['solute_charge']:+d}, {built['ions'][cation]} {cation}, {built['ions'][anion]} {anion}, "
        f"{built['ions']['waters']} water molecules")
    if built.get("density_g_cm3"):
        log(f"    start density {built['density_g_cm3']:.3f} g/cm3"
            + (" (tleap leaves a gap at the faces of the box; the NPT stages contract it to about 1.0)"
               if built["density_g_cm3"] < 0.93 else ""))
    pairs = min(built["ions"][cation], built["ions"][anion])
    if spec.solvent["concentration"] and not pairs:
        log("    NOTE the ions that neutralise the solute already exceed the salt you asked for; a larger box gives a "
            "proper salt solution around it")
    # gmx grompp refuses a system whose charge is further from zero than about 1e-4, so it is caught here,
    # where the reason can be named, rather than in the check below
    if built.get("clashes"):
        raise BuildError("these atoms are on top of each other, which no minimisation can undo:\n  - "
                         + "\n  - ".join(f"{c['atoms'][0]} and {c['atoms'][1]}: {c['distance_A']} A"
                                          for c in built["clashes"])
                         + "\nUsually two positions of the same thing in the structure (a partly occupied ligand "
                           "and a water, or two side-chain conformations). Leave one out with `structure.remove`, "
                           "or with `structure.keep_waters: false` if a water is involved")
    if abs(built["charge"]) > 1e-4:
        raise BuildError(f"the finished system has the net charge {built['charge']:+.6f}. Whole charges cancel, so this "
                         "is the rounding of the force field's own charges: one of the molecules in it does not add up "
                         "to a whole number. GROMACS refuses such a system")
    lock.finish(entry, [work / f for f in ("system.prmtop", "system.gro") if (work / f).exists()], out)

    log("[engines]")
    entry = lock.stage("engines")
    for engine in spec.engines:
        engines.WRITERS[engine](spec, out / engine, spec.family, work)
        log(f"    {engine}/: " + ("python run_openmm.py" if engine == "openmm" else "./run.sh"))
    lock.finish(entry, [p for e in spec.engines for p in sorted((out / e).glob("system.*"))], out)

    log("[check]")
    entry = lock.stage("check")
    report["check"] = _check(spec, out, lock, entry, log) if check else {"skipped": True}
    lock.finish(entry, [], out)

    (out / "CITATIONS.md").write_text(f"# References for {spec.name}\n\n" + "\n".join(f"- {r}" for r in for_spec(spec, cx)) + "\n")
    (out / "report.json").write_text(json.dumps(report, indent=1, default=str) + "\n")
    (out / "README.md").write_text(_readme(spec, report))
    return {"output_dir": out, "lock": lock.path, "report": report}


def _say_structure(r: dict, log) -> None:
    log(f"    segments: {', '.join(r['segments'])}")
    for m in r["mutations"]:
        log(f"    mutated {m}")
    for g in r["gaps"]:
        log(f"    missing loop {prepare._describe(g)}: " + {"cap": "both ends capped (ACE/NME)", "build": "modelled, check it",
                                                           "charged": "left open with charged ends"}[r["gap_treatment"]])
    if r["rebuilt_residues"]:
        log(f"    rebuilt atoms in {len(r['rebuilt_residues'])} residues: {', '.join(r['rebuilt_residues'][:8])}"
            + (" ..." if len(r["rebuilt_residues"]) > 8 else ""))
    if r["converted"]:
        log("    converted: " + ", ".join(f"{n} {k}" for k, n in r["converted"].items()))
    if r["removed"]:
        log("    removed: " + ", ".join(f"{k} ({n} atoms)" for k, n in r["removed"].items()))
    if r["ligands"]:
        log(f"    ligands: {', '.join(r['ligands'])}")
    if r.get("glycans"):
        g = r["glycans"]
        log(f"    glycans: {g['sugars']} sugars with GLYCAM_06j"
            + (f" on {', '.join(g['sites'])}" if g["sites"] else "") + (f", {len(g['free'])} free" if g["free"] else ""))
        for site, chain in g["glycans"].items():
            log(f"      {site}: {' '.join(chain)}")
    if r["ions"]:
        log(f"    ions: {', '.join(r['ions'])}")
        if any(i.split(":")[1][:2] in ("ZN", "MG", "CA") for i in r["ions"]):
            log("    NOTE metal ions are held only by charge and LJ terms; check that their site stays intact")
    w = r["crystal_waters"]
    if w["kept"]:
        log(f"    kept {w['kept']} crystal waters next to the solute")
    if w.get("overlapping_dropped"):
        log(f"    dropped {w['overlapping_dropped']} crystal waters that overlap the solute or each other (a second "
            "position of an atom in the structure, not a water)")
    if r.get("covalent"):
        for c in r["covalent"]:
            log(f"    {c['ligand']} is covalently bound to {c['residue']} ({c['bond']})")


def _say_protonation(states: list[dict], bonds: list, ph: float, log) -> None:
    if bonds:
        log("    disulfides: " + ", ".join(f"{chemistry.label(a)}-{chemistry.label(b)}" for a, b in bonds))
    for s in states:
        if s["unusual"]:
            log(f"    {s['residue']} is {s['state']}: {s['why']}" + (", close to the pH" if s["uncertain"] else ""))
        elif s["uncertain"]:
            log(f"    {s['residue']} stays {s['state']}, but its pKa {s['pka']:.1f} is close to pH {ph:g}")
    if not any(s["unusual"] or s["uncertain"] for s in states):
        log(f"    all residues are in their usual state at pH {ph:g}")


def _orient(spec, cx, work: Path, log):
    """Put the solute into the membrane frame (centre at z = 0, normal along z) with the placement code of the Martini builder."""
    import numpy as np

    from ..structure import read_pdb, write_pdb
    m = spec.membrane
    work.mkdir(parents=True, exist_ok=True)
    flat = work / "polymer.pdb"
    write_pdb(flat, cx.polymer)
    shim = SimpleNamespace(name=spec.name, data={}, protein={"orientation": m["orientation"], "membrane_center_z": 0.0,
                                                             "topology": m["topology"], "pore_correction": "auto"})
    placed = place_protein(shim, flat, work, log)
    if m["orientation"] == "hydrophobic":
        # apply the movement of the polymer to everything (least squares; exact up to the rounding of PDB files)
        a = np.array([[p.x, p.y, p.z] for p in read_pdb(flat)[0]])
        b = np.array([[p.x, p.y, p.z] for p in read_pdb(work / "protein_oriented.pdb")[0]])
        ca, cb = a.mean(0), b.mean(0)
        u, _, vt = np.linalg.svd((a - ca).T @ (b - cb))
        d = np.sign(np.linalg.det(u @ vt))
        r = u @ np.diag([1, 1, d]) @ vt
        cx = cx.with_coordinates([(np.array([p.x, p.y, p.z]) - ca) @ r + cb for p in cx.atoms()])
    # packmol-memgen centres the box on the origin
    xs, ys = [p.x for p in cx.polymer], [p.y for p in cx.polymer]
    dx, dy = (max(xs) + min(xs)) / 2, (max(ys) + min(ys)) / 2
    cx = cx.with_coordinates([(p.x - dx, p.y - dy, p.z) for p in cx.atoms()])
    return cx, placed["record"]


def _protonate(spec, cx, work: Path, lock, entry):
    work.mkdir(parents=True, exist_ok=True)
    cx.waters = list(cx.waters)
    plain = prepare.Complex([[a for a in s if a.resname not in ("ACE", "NME")] for s in cx.segments], cx.ligands, cx.ions)
    prepare.write_complex(work / "propka_input.pdb", plain)
    sites = []
    if any(a.name == "CA" for a in cx.polymer):
        lock.run(entry, [tools.need("propka3"), "propka_input.pdb"], cwd=work, log_name="propka.log")
        sites = chemistry.parse_propka((work / "propka_input.pka").read_text())
    s = spec.structure
    bonds = chemistry.disulfides(cx.polymer, s["disulfides"])
    ends = frozenset(chemistry.key(a) for seg in cx.segments for a in (seg[0], seg[-1])) if spec.family == "amber" else frozenset()
    states = chemistry.decide_states(cx.polymer + cx.ions, sites, s["ph"], s["protonation"], bonds, ends)
    cx.segments = [chemistry.apply_states(seg, states) for seg in cx.segments]
    (work / "states.json").write_text(json.dumps(states, indent=1) + "\n")
    prepare.write_complex(work / "protonated.pdb", cx)
    return cx, bonds, states


def _good_grid(length_A: float) -> int:
    n = max(int(length_A / 0.8) + 1, 16)
    while True:
        k = n
        for f in (2, 3, 5):  # sander takes no other factors
            while k % f == 0:
                k //= f
        if k == 1 and n % 2 == 0:
            return n
        n += 1


def compare_energies(energies: dict[str, dict[str, float]]) -> list[dict]:
    """The largest difference between any two engines for each group of terms."""
    rows = []
    for term, (absolute, relative) in TOLERANCE.items():
        values = {e: v[term] for e, v in energies.items()}
        difference = max(values.values()) - min(values.values())
        limit = max(absolute, relative * max(abs(v) for v in values.values()))
        rows.append({"term": term, **values, "difference": round(difference, 2), "allowed": round(limit, 2),
                     "ok": difference <= limit})
    return rows


def _check(spec, out: Path, lock, entry, log) -> dict:
    result: dict = {}
    gmx = tools.gmx()
    if "gromacs" in spec.engines and gmx:
        folder, checks = out / "gromacs", []
        work = out / "06_check"
        work.mkdir(exist_ok=True)
        for mdp in sorted(folder.glob("step*.mdp")):
            cmd = [gmx, "grompp", "-f", f"../gromacs/{mdp.name}", "-c", "../gromacs/system.gro", "-r", "../gromacs/system.gro",
                   "-p", "../gromacs/topol.top", "-n", "../gromacs/index.ndx", "-o", "check.tpr", "-po", "check.mdout.mdp",
                   "-maxwarn", "0"]
            name = f"grompp_{mdp.stem}.log"
            try:
                lock.run(entry, cmd, cwd=work, log_name=name)
            except CommandError as exc:
                raise BuildError(f"gmx grompp rejects {mdp.name}:\n{grompp_messages((work / name).read_text()) or exc}\n"
                                 f"full log: {work / name}") from exc
            checks.append(mdp.stem)
            for f in ("check.tpr", "check.mdout.mdp"):
                (work / f).unlink(missing_ok=True)
        result["grompp"] = checks
        log(f"    gmx grompp accepts all {len(checks)} stages")
    # which engines can be asked for an energy here
    sander, able = tools.program("sander"), []
    if "gromacs" in spec.engines and gmx:
        able.append("gromacs")
    if "amber" in spec.engines and sander:
        able.append("amber")
    if "openmm" in spec.engines and tools.find_python("openmm"):
        able.append("openmm")
    if len(able) < 2:
        result["energies"] = None
        log("    energies not compared: that needs two of the chosen engines on this computer")
        return result
    work = out / "06_check"
    work.mkdir(exist_ok=True)
    nb = engines.nonbonded(spec.family)
    box = json.loads((out / "05_topology" / "convert_result.json").read_text())["box_A"]
    config = {"engines": able, "cutoff_nm": nb["cutoff_nm"], "gmx": gmx, "sander": sander,
              "grid": [_good_grid(b) for b in box[:3]],
              "openmm_dir": "../openmm",
              "files": {"gro": "../gromacs/system.gro", "top": "../gromacs/topol.top", "prmtop": "../amber/system.prmtop",
                        "rst7": "../amber/system.rst7"}}
    amber.run_script("energies.py", config, work, ("openmm",) if "openmm" in able else (), lock, entry)
    rows = compare_energies(json.loads((work / "energies_result.json").read_text()))
    result["energies"] = rows
    for f in ("e.tpr", "e.trr", "e.edr", "e.cpt", "e.gro", "e.nc", "e.rst7", "e.log", "e.info", "e.xvg", "e.mdout.mdp"):
        (work / f).unlink(missing_ok=True)
    bad = [r for r in rows if not r["ok"]]
    for r in rows:
        log(f"    {r['term']:<17}" + "  ".join(f"{e} {r[e]:.1f}" for e in able) + f"  (kJ/mol) {'ok' if r['ok'] else 'DIFFERENT'}")
    if bad:
        raise BuildError("the engines do not agree on the energy of this system: "
                         + ", ".join(f"{r['term']} differ by {r['difference']} kJ/mol (allowed {r['allowed']})" for r in bad)
                         + f". The files must not be used; see {work}")
    log(f"    {' and '.join(able)} give the same energy")
    return result


def _readme(spec, report: dict) -> str:
    r, ions = report["result"], report["result"]["ions"]
    unusual = [s for s in report["protonation"] if s["unusual"] or s["uncertain"]]
    lines = [f"# {spec.name}: all-atom system built by MDBuddy", "",
             "| Item | Value |", "|---|---|",
             f"| Protein force field | {spec.ff['protein']} |", f"| Water | {spec.ff['water']} |",
             f"| Atoms | {r['atoms']} |", f"| Box | {' x '.join(f'{b / 10:.2f}' for b in r['box_A'][:3])} nm |",
             f"| Ions | {', '.join(f'{ions[k]} {k}' for k in ions if k in ('Na+', 'K+', 'Cl-'))} |",
             f"| Temperature | {spec.sim['temperature']:g} K |", ""]
    if unusual:
        lines += ["## Residues to check", "", "| Residue | State | pKa | Why |", "|---|---|---|---|"]
        lines += [f"| {s['residue']} | {s['state']} | {'' if s['pka'] is None else format(s['pka'], '.1f')} | {s['why']}"
                  f"{' (close to the pH)' if s['uncertain'] else ''} |" for s in unusual]
        lines.append("")
    if report["check"].get("energies"):
        names = [e for e in ("gromacs", "amber", "openmm") if e in report["check"]["energies"][0]]
        lines += ["## Energy of the start structure in every engine (kJ/mol)", "",
                  "| Term | " + " | ".join(names) + " |", "|---|" + "---|" * len(names)]
        lines += [f"| {row['term']} | " + " | ".join(f"{row[e]:.1f}" for e in names) + " |" for row in report["check"]["energies"]]
        lines.append("")
    lines += ["## Run", "", "```bash"]
    run = {"gromacs": "gromacs/run.sh", "amber": "amber/run.sh", "openmm": "python openmm/run_openmm.py"}
    lines += [run[e] for e in spec.engines] + ["```", "",
              "Give the same command again to continue an interrupted run.", "",
              "`residues.csv` lists the original chain and number of every residue: the topology counts from 1.",
              "`CITATIONS.md` lists what to cite, `mdbuddy.lock.json` every command that was run.", ""]
    return "\n".join(lines)
