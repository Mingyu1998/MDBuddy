"""Parameters for the ligands: GAFF from antechamber (AMBER), or CGenFF from its stream file (CHARMM).

Both end in the same place for quantum chemistry (QM). Every ligand gets a folder ``qm`` with its geometry and a list
of the parameters that were borrowed from other molecules (``request.json``), and takes better ones back through
``ligands: qm:`` in the spec, as files. A step that runs the QM program itself would go between these two.
"""

from __future__ import annotations

import json
import shutil
from dataclasses import replace
from pathlib import Path

from ..provenance import CommandError, sha256
from . import tools
from . import covalent
from .amber import run_script, script
from .prepare import Complex

SERVER = "https://cgenff.silcsbio.com"


class LigandError(RuntimeError):
    pass


def files(spec) -> list[Path]:
    """The files that the spec names for its ligands."""
    given = [lig.get("cgenff") for lig in spec.ligands] + [f for lig in spec.ligands for f in (lig.get("qm") or {}).values()]
    return [spec.resolve_path(f) for f in given if f]


def _take(spec, given, folder: Path, name: str, lock):
    """Copy a file of the user into the build, and record it. Returns the name of the copy, None if there is no file."""
    if not given:
        return None
    source = spec.resolve_path(given)
    if not source.is_file():
        raise LigandError(f"{source} does not exist")
    new = name + source.suffix
    shutil.copyfile(source, folder / new)
    lock.data["inputs"].append({"source": "file", "path": str(source), "sha256": sha256(source)})
    return new


def parameters(spec, cx: Complex, work: Path, lock, entry) -> list[dict]:
    """Parametrise every ligand in its own folder under ``work``; returns what the report says about each."""
    jobs, ready = [], []
    links = {l.resname: l for l in covalent.links(spec, cx.ligands, cx.polymer)}
    for lig in spec.ligands:
        name, qm = lig["resname"], lig.get("qm") or {}
        folder = work / name
        folder.mkdir(parents=True, exist_ok=True)
        copies = []
        for i, atoms in enumerate((l for l in cx.ligands if l[0].resname.upper() == name), 1):
            copies.append(f"{name}_{i}.pdb")
            lines = [replace(a, record="HETATM").to_pdb_line(n) for n, a in enumerate(atoms, 1)]
            (folder / copies[-1]).write_text("\n".join(lines + ["END"]) + "\n")
        if name in links:
            _covalent_job(spec, links[name], cx, folder, lock, entry)
            continue
        if _already_there(folder, name, lig, len(copies)):
            ready.append(name)
            continue
        script("ligand_common.py", folder)
        jobs.append((folder, {"resname": name, "smiles": lig["smiles"], "charge": lig["charge"], "copies": copies,
                              "qm_charges": _take(spec, qm.get("charges"), folder, f"{name}_qm_charges", lock),
                              "qm_parameters": _take(spec, qm.get("parameters"), folder, f"{name}_qm_parameters", lock)},
                     lig))
    if spec.family == "charmm":
        _cgenff(spec, jobs, lock, entry)
    else:
        for folder, config, _lig in jobs:
            run_script("ligand.py", {**config, "forcefield": spec.ff["ligand"]}, folder, ("rdkit",), lock, entry)
    out = [json.loads((work / name / f"{name}_result.json").read_text()) for name in
           [l["resname"] for l in spec.ligands]]
    for row in out:
        if row["resname"] in ready:
            row["notes"] = [*row["notes"], "the parameters of the first replica were used again"]
    _shared_types(out)
    return out


def _covalent_job(spec, link, cx: Complex, folder: Path, lock, entry) -> None:
    """Build the modified residue of one covalent ligand: its capped model, parameters and charges."""
    ligand = next(l for l in cx.ligands if l[0].resname.upper() == link.resname)
    library = tools.amber_file("dat/leap/lib/amino12.lib")
    atoms, config = covalent.job(spec, link, cx.polymer, ligand, library)
    lines = [replace(a, record="ATOM", chain=" ", resid=1).to_pdb_line(i) for i, a in enumerate(atoms, 1)]
    (folder / config["model"]).write_text("\n".join(lines + ["END"]) + "\n")
    lig = next(l for l in spec.ligands if l["resname"].upper() == link.resname)
    qm = lig.get("qm") or {}
    script("ligand_common.py", folder)
    run_script("covalent.py", {**config, "forcefield": spec.ff["ligand"],
                               "qm_charges": _take(spec, qm.get("charges"), folder, f"{link.resname}_qm_charges", lock),
                               "qm_parameters": _take(spec, qm.get("parameters"), folder,
                                                      f"{link.resname}_qm_parameters", lock)},
               folder, ("rdkit",), lock, entry)


def _already_there(folder: Path, name: str, lig: dict, copies: int) -> bool:
    """Are finished parameters for exactly this ligand in the folder already? (a replica of an earlier build)"""
    result = folder / f"{name}_result.json"
    if not result.is_file():
        return False
    try:
        old = json.loads(result.read_text())
    except (OSError, ValueError):
        return False
    files = [folder / f"{name}.itp"] if "CGenFF" in str(old.get("forcefield")) else \
        [folder / f"{name}_{i}.mol2" for i in range(1, copies + 1)] + [folder / f"{name}.frcmod"]
    return old.get("charge") == lig["charge"] and old.get("copies") == copies and all(f.is_file() for f in files)


def _cgenff(spec, jobs: list, lock, entry) -> None:
    from .charmm import find_forcefield
    port = find_forcefield(spec)
    streams, waiting = [], []
    for folder, config, lig in jobs:
        name = config["resname"]
        run_script("ligand_mol2.py", config, folder, ("rdkit",), lock, entry)
        stream = _take(spec, lig.get("cgenff"), folder, name, lock)
        if not stream and tools.cgenff():
            stream = f"{name}.str"
            try:
                lock.run(entry, [tools.cgenff(), f"{name}.mol2"], cwd=folder, log_name=stream)
            except CommandError as exc:
                raise LigandError(f"the cgenff program failed for {name}: {exc}") from exc
        streams.append(stream)
        if not stream:
            waiting.append((name, folder / f"{name}.mol2"))
    if waiting:
        raise LigandError(
            "CHARMM36m takes ligand parameters from the CGenFF program, which is not part of MDBuddy. Its result is missing for "
            + ", ".join(n for n, _ in waiting) + ". The files it needs are ready:\n"
            + "".join(f"  {path}\n" for _, path in waiting)
            + f"1. Upload each one at {SERVER} (free academic accounts), or run `cgenff NAME.mol2 > NAME.str` where it is installed\n"
              "2. Save the stream file (.str) next to the spec, not in the build folder, and name it in the spec:\n"
              f"     ligands: [{{resname: {waiting[0][0]}, ..., cgenff: {waiting[0][0]}.str}}]\n"
              "3. Build again with --force")
    for (folder, config, _lig), stream in zip(jobs, streams):
        run_script("cgenff.py", {"resname": config["resname"], "charge": config["charge"], "stream": stream, "port": str(port),
                                 "port_name": port.name, "engines": spec.engines, "qm_charges": config["qm_charges"],
                                 "qm_parameters": config["qm_parameters"]}, folder, ("rdkit",), lock, entry)


def _shared_types(results: list[dict]) -> None:
    """AMBER finds parameters by atom type, so ones that were fitted for one ligand also change another with the same types."""
    for fitted in results:
        for other in results:
            both = [t for kind, t in fitted.get("qm_terms", []) if t in other.get("terms", {}).get(kind, ())]
            if other is not fitted and both:
                other["notes"].append(f"the parameters fitted for {fitted['resname']} also apply here, because the atom types are "
                                      f"the same: {', '.join(both[:4])}{', ...' if len(both) > 4 else ''}")
