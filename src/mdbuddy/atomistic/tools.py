"""Find AmberTools, PROPKA and a Python that has the packages a script needs.

AmberTools usually lives in its own conda environment, so these programs need not be on PATH:
MDBUDDY_AMBER (or AMBERHOME) can point to that environment.
"""

from __future__ import annotations

import functools
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Optional

from ..tools import ToolError, find_gmx, gmx_version

INSTALL = ("conda create -n mdbuddy-aa -c conda-forge ambertools openmm pdbfixer rdkit propka gromacs mdtraj\n"
           "    export MDBUDDY_AMBER=$(conda info --base)/envs/mdbuddy-aa")
# what each Python package is needed for
PACKAGES = {"pdbfixer": "building missing atoms, mutations, loops and caps", "parmed": "translating between the engines",
            "rdkit": "ligand chemistry", "openmm": "the OpenMM input and the energy check",
            "mdtraj": "reading trajectories in `atomistic analyse`"}


def amber_prefix() -> Optional[Path]:
    tleap = shutil.which("tleap")
    for c in (os.environ.get("MDBUDDY_AMBER"), os.environ.get("AMBERHOME"), tleap and Path(tleap).resolve().parent.parent,
              Path(sys.executable).parent.parent):
        if c and (Path(c) / "bin" / "tleap").is_file():
            return Path(c)
    return None


def amber_file(relative: str) -> Path:
    """A file that comes with AmberTools, such as a residue library."""
    prefix = amber_prefix()
    if not prefix:
        raise ToolError("AmberTools was not found; set MDBUDDY_AMBER to its environment")
    path = prefix / relative
    if not path.is_file():
        raise ToolError(f"this AmberTools has no {relative} (looked in {prefix})")
    return path


def environment() -> dict:
    """The environment for AmberTools programs."""
    prefix = amber_prefix()
    env = dict(os.environ)
    if prefix:
        env.update(AMBERHOME=str(prefix), PATH=f"{prefix / 'bin'}{os.pathsep}{env.get('PATH', '')}")
    return env


def program(name: str) -> Optional[str]:
    prefix = amber_prefix()
    for folder in (prefix and prefix / "bin", Path(sys.executable).parent):
        if folder and os.access(folder / name, os.X_OK) and (folder / name).is_file():
            return str(folder / name)
    return shutil.which(name)


def cgenff() -> Optional[str]:
    """The CGenFF program (SilcsBio), which few people have installed; the others use its web server."""
    silcsbio = os.environ.get("SILCSBIODIR")
    for path in (os.environ.get("MDBUDDY_CGENFF"), silcsbio and str(Path(silcsbio) / "programs" / "cgenff")):
        if path and os.access(path, os.X_OK) and Path(path).is_file():
            return path
    return shutil.which("cgenff")


def need(name: str) -> str:
    path = program(name)
    if not path:
        raise ToolError(f"{name} not found. Install it, for example with\n    {INSTALL}")
    return path


@functools.lru_cache(maxsize=None)
def _imports(python: str, modules: tuple) -> bool:
    try:
        return subprocess.run([python, "-c", "import " + ", ".join(modules)], stdout=subprocess.DEVNULL,
                              stderr=subprocess.DEVNULL, timeout=120).returncode == 0
    except (OSError, subprocess.SubprocessError):
        return False


def find_python(*modules: str) -> Optional[str]:
    prefix = amber_prefix()
    for python in (sys.executable, os.environ.get("MDBUDDY_PYTHON"), prefix and str(prefix / "bin" / "python")):
        if python and _imports(python, modules):
            return python
    return None


def python_with(*modules: str) -> str:
    python = find_python(*modules)
    if not python:
        raise ToolError(f"no Python with {' and '.join(modules)} found (needed for {PACKAGES.get(modules[0], 'this step')}). "
                        f"Install it, for example with\n    {INSTALL}\n"
                        "or set MDBUDDY_PYTHON to a Python that has it")
    return python


def doctor() -> list[dict]:
    """What is installed, for `mdbuddy atomistic doctor`."""
    rows = []
    for name, why in (("tleap", "builds AMBER topologies"), ("sander", "energy check in AMBER"),
                      ("antechamber", "ligand parameters"), ("packmol-memgen", "builds membranes"),
                      ("propka3", "predicts pKa values")):
        path = program(name)
        rows.append({"name": name, "ok": bool(path), "detail": path or "", "for": why,
                     "required": name in ("tleap", "propka3")})
    for name, why in PACKAGES.items():
        path = find_python(name)
        rows.append({"name": f"python: {name}", "ok": bool(path), "detail": path or "", "for": why,
                     "required": name in ("pdbfixer", "parmed")})
    gmx = find_gmx() or program("gmx")
    rows.append({"name": "gromacs", "ok": bool(gmx), "detail": f"{gmx} ({gmx_version(gmx)})" if gmx else "",
                 "for": "CHARMM36m systems, and the energy check in GROMACS", "required": False})
    rows.append({"name": "cgenff", "ok": bool(cgenff()), "detail": cgenff() or "",
                 "for": "ligands with CHARMM36m; without it, use the CGenFF web server", "required": False})
    return rows


def gmx() -> Optional[str]:
    return find_gmx() or program("gmx")
