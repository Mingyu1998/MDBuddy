"""The build folder: what may be deleted, what can be resumed, and the inputs a rebuild needs.

* ``guard_output_dir`` / ``clear_previous_build``: a build never writes over, or deletes, a folder
  that holds the spec or its input files, and ``--force`` only removes folders MDBuddy made.
* ``check_resume``: ``--from <stage>`` is refused when the earlier stages did not finish, or when
  the spec or an input file changed in a way that affects them. Otherwise the lock would describe
  a system that was not built.
* ``collect_inputs`` / ``write_resolved_spec``: every file the spec names is copied to ``inputs/``
  and spec.resolved.yaml points at the copies, so the build folder can be moved and rebuilt.
"""

from __future__ import annotations

import copy
import json
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Optional

import yaml

from . import cgprotein
from .provenance import sha256

LOCK = "mdbuddy.lock.json"
RESOLVED = "spec.resolved.yaml"
INPUTS = "inputs"
REBUILD_DIR = "rebuild"  # output_dir of spec.resolved.yaml, relative to the build folder

# Spec key -> first stage that uses it. The longest matching prefix wins; a key that is missing
# here counts as "fetch" (nothing can be reused), and a test checks that none is missing.
FIRST_STAGE = {
    "name": "membrane",
    "replica": "membrane",
    "seed": "clean",  # PDBFixer; only from the membrane stage on if nothing was rebuilt
    "protein.source": "fetch", "protein.id": "fetch", "protein.path": "fetch",
    "protein.chains": "clean", "protein.keep_hetatm": "clean", "protein.repair": "clean",
    "protein.convert_residues": "clean",
    "protein.orientation": "orient", "protein.membrane_center_z": "orient", "protein.manual": "orient",
    "protein.topology": "orient", "protein.pore_correction": "orient",
    "self_assembly.align": "orient",
    "self_assembly.lipid_count": "membrane", "self_assembly.water_per_lipid": "membrane",
    "self_assembly.run_ns": "gromacs", "self_assembly.restrain_protein": "gromacs",
    "coarse_grain.forcefield": "forcefield", "coarse_grain.model": "forcefield",  # Go patches the itp
    "coarse_grain": "martinize",
    "cg_proteins": "martinize",
    # lipid and solvent names decide which parameter files are installed
    "membrane.lipids": "forcefield", "membrane.upper": "forcefield", "membrane.lower": "forcefield",
    "membrane": "membrane",
    "membrane.type": "clean", "nanodisc": "clean",  # the belt is built and repaired there
    "nanodisc.network": "martinize", "nanodisc.lipids_per_leaflet": "membrane",
    "coby.membranes": "forcefield",
    "coby": "membrane",
    "solvent.salt_molarity": "membrane",
    "solvent": "forcefield",
    "forcefield_files": "forcefield",
    "simulation": "gromacs",
}
IGNORED = ("mdbuddy", "output_dir")  # do not change what is built


class WorkspaceError(RuntimeError):
    pass


# --- input files ----------------------------------------------------------------------------

@dataclass
class InputFile:
    key: str  # spec key that names the file
    source: Path  # where the user keeps it
    sha256: str
    copy: str  # path relative to the build folder

    def record(self) -> dict:
        return {"key": self.key, "source": str(self.source), "sha256": self.sha256, "copy": self.copy}


def _rewrite_paths(spec, visit: Callable[[str, str], str]) -> dict:
    """A copy of the spec data with every input path replaced by ``visit(key, path)``."""
    d = copy.deepcopy(spec.data)

    def tokens(key: str, text: str) -> str:  # COBY strings name files as file:<path>
        if "file:" not in text:
            return text
        return " ".join("file:" + visit(key, t[5:]) if t.startswith("file:") and len(t) > 5 else t
                        for t in text.split())

    def value(key: str, v):
        if isinstance(v, (list, tuple)):
            return [value(key, x) for x in v]
        if isinstance(v, str):
            if key.endswith(".import_library") and v.endswith(".py") and not v.startswith("file:"):
                return visit(key, v)
            return tokens(key, v)
        return v

    if d["protein"]["source"] == "file":
        d["protein"]["path"] = visit("protein.path", d["protein"]["path"])
    for i, e in enumerate(d["cg_proteins"]):
        key = f"cg_proteins[{i}]"
        if e.get("topology") and not e.get("itps"):
            # list the itps the .top includes, so the copied .top does not have to find them
            top = spec.resolve_path(e["topology"])
            if top.exists():
                e["itps"] = [str(p) for p in cgprotein._itps_from_top(top)[0]]
        for field in ("structure", "topology"):
            if e.get(field):
                e[field] = visit(f"{key}.{field}", e[field])
        if e.get("itps"):
            e["itps"] = [visit(f"{key}.itps", p) for p in e["itps"]]
        e["coby_args"] = tokens(f"{key}.coby_args", e["coby_args"])
    if d["membrane"]["type"] == "nanodisc" and d["nanodisc"]["structure"]:
        d["nanodisc"]["structure"] = visit("nanodisc.structure", d["nanodisc"]["structure"])
    ff = d["forcefield_files"]
    ff["extra_itps"] = [visit("forcefield_files.extra_itps", p) for p in ff["extra_itps"]]
    ff["replace"] = {name: visit("forcefield_files.replace", p) for name, p in (ff["replace"] or {}).items()}
    c = d["coby"]
    for field in ("membrane_args", "protein_args", "solvation_args"):
        c[field] = tokens(f"coby.{field}", c[field])
    c["membranes"] = [tokens("coby.membranes", m) for m in c["membranes"]]
    c["kwargs"] = {k: value(f"coby.kwargs.{k}", v) for k, v in c["kwargs"].items()}
    return d


def _input_paths(spec) -> list[Path]:
    paths = []

    def visit(_key, path):
        paths.append(spec.resolve_path(path))
        return path

    _rewrite_paths(spec, visit)
    if spec.ff_files["ff_dir"]:
        paths.append(spec.resolve_path(spec.ff_files["ff_dir"]))
    return paths


def collect_inputs(spec, previous: Optional[list[dict]] = None) -> tuple[dict, list[InputFile]]:
    """(portable spec data, input files). Reads and checksums the files but copies nothing.

    ``previous`` (resume): records of the build being resumed. A file that has since been moved
    away is still available there, so its old record is used.
    """
    files: list[InputFile] = []
    used: dict[str, str] = {}  # copy path -> sha256
    old = {(r["key"], r["source"]): r for r in previous or []}

    def visit(key: str, path: str) -> str:
        src = spec.resolve_path(path).absolute()
        if src.is_file():
            digest = sha256(src)
        elif (key, str(src)) in old:
            digest = old[(key, str(src))]["sha256"]
        else:
            return path  # the stage that needs it reports the missing file
        rel = f"{INPUTS}/{src.name}"
        if used.get(rel, digest) != digest:  # same name, different content
            rel = f"{INPUTS}/{digest[:12]}/{src.name}"
        used[rel] = digest
        files.append(InputFile(key, src, digest, rel))
        return rel

    data = _rewrite_paths(spec, visit)
    if data["forcefield_files"]["ff_dir"]:
        # only an offline source for checksummed files: they are downloaded if it is gone
        data["forcefield_files"]["ff_dir"] = str(spec.resolve_path(data["forcefield_files"]["ff_dir"]).absolute())
    data["output_dir"] = REBUILD_DIR
    return data, files


def write_resolved_spec(out: Path, data: dict, files: list[InputFile]) -> None:
    for f in files:
        dest = out / f.copy
        if f.source.is_file() and not (dest.exists() and sha256(dest) == f.sha256):
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(f.source, dest)
    (out / RESOLVED).write_text(
        "# Written by MDBuddy: every setting with defaults filled in; input files are in inputs/.\n"
        f"# `mdbuddy build` on this file rebuilds the system in {REBUILD_DIR}/ next to it.\n"
        + yaml.safe_dump(data, sort_keys=False))


# --- output folder --------------------------------------------------------------------------

def _holds(folder: Path, path: Path) -> bool:
    folder, path = folder.resolve(), path.resolve()
    return folder == path or folder in path.parents


def guard_output_dir(spec, out: Path) -> None:
    """Refuse an output folder that holds the spec or one of its input files."""
    for path in ([spec.source_path] if spec.source_path else []) + _input_paths(spec):
        if _holds(out, path):
            raise WorkspaceError(f"output directory {out} contains {path}, which the build needs as input. "
                                 "Set output_dir (or name) to a separate folder.")


def clear_previous_build(out: Path) -> None:
    """Delete an earlier build (--force). Only a folder that MDBuddy made is ever deleted."""
    for label, path in (("your home folder", Path.home()), ("the current folder", Path.cwd())):
        if _holds(out, path):
            raise WorkspaceError(f"refusing to delete {out}: it contains {label} ({path})")
    if not (out / LOCK).is_file():
        raise WorkspaceError(f"refusing to delete {out}: it has no {LOCK}, so MDBuddy did not make it. "
                             "Choose another output_dir, or remove the folder yourself.")
    shutil.rmtree(out)


# --- resume ---------------------------------------------------------------------------------

def _flatten(data: dict, prefix: str = "") -> dict:
    flat = {}
    for k, v in data.items():
        key = f"{prefix}{k}"
        if isinstance(v, dict) and v:
            flat.update(_flatten(v, key + "."))
        else:
            flat[key] = v
    return flat


def first_stage(key: str, repaired: bool = True) -> Optional[str]:
    """The first stage that uses a spec key; None if no stage maps it."""
    if key == "seed" and not repaired:
        return "membrane"
    key = key.split("[")[0]
    parts = key.split(".")
    for n in range(len(parts), 0, -1):
        stage = FIRST_STAGE.get(".".join(parts[:n]))
        if stage:
            return stage
    return None


def changed_settings(lock_data: dict, spec, files: list[InputFile], repaired: bool, stages: tuple) -> dict[str, str]:
    """What differs from the build that ``lock_data`` describes: {setting or file: first stage that uses it}."""
    changed: dict[str, str] = {}
    old, new = _flatten(lock_data.get("spec") or {}), _flatten(spec.data)
    # compare as JSON, which is how the lock stored the old values
    plain = lambda v: json.loads(json.dumps(v, default=str))
    for key in {**old, **new}:
        if key.split(".")[0] in IGNORED:
            continue
        if key not in old and lock_data.get("mdbuddy_version") != _version():
            continue  # a setting this older build did not have yet
        if key not in old or key not in new or old[key] != plain(new[key]):
            changed[key] = first_stage(key, repaired) or stages[0]
    # the same file is recognised by its path or, if the project was moved, by its copy
    before = {(r["key"], r[at]): r["sha256"] for at in ("copy", "source") for r in lock_data.get("input_files", [])}
    for f in files:
        known = before.get((f.key, str(f.source)), before.get((f.key, f.copy), f.sha256))
        if known != f.sha256:
            changed[f"{f.key} (contents of {f.source.name})"] = first_stage(f.key) or stages[0]
    return changed


def check_resume(out: Path, lock_data: Optional[dict], spec, files: list[InputFile], from_stage: str,
                 stages: tuple, repaired: bool) -> None:
    """Raise unless the finished stages before ``from_stage`` are what this spec would produce."""
    if lock_data is None:
        raise WorkspaceError(f"nothing to resume: {out} has no {LOCK}. Build without --from first.")
    start = stages.index(from_stage)
    done = {s["stage"] for s in lock_data["stages"] if s.get("finished")}
    unfinished = [s for s in stages[:start] if s not in done]
    if unfinished:
        raise WorkspaceError(f"cannot resume from {from_stage}: stage {unfinished[0]} has not finished. "
                             f"Use --from {unfinished[0]}.")

    changed = changed_settings(lock_data, spec, files, repaired, stages)
    stale = {k: s for k, s in changed.items() if stages.index(s) < start}
    if stale:
        earliest = min(stale.values(), key=stages.index)
        advice = (f"Use --from {earliest}." if earliest != stages[0] else "Build again from the start (--force).")
        raise WorkspaceError(f"cannot resume from {from_stage}: earlier stages were built with different settings.\n  - "
                             + "\n  - ".join(f"{k} (used by {s})" for k, s in sorted(stale.items()))
                             + f"\n{advice}")


def _version() -> str:
    from . import __version__
    return __version__
