"""Comparison studies: one protein, several conditions, several replicas (`mdbuddy compare`).

The base spec may be a Martini spec or an all-atom one; the study file is the same either way.
A study file names a base spec and variants that say only what differs:

    name: br_disc
    base: br.yaml
    replicas: 3
    variants:
      bilayer: {}
      nanodisc: {membrane: {type: nanodisc}}

Every variant is an ordinary build in ``<name>/<variant>/r1 ... rN``. Replicas share the protein model:
r2 and later start from the protein files of r1 and differ in ``replica``. In a Martini build that changes
the placement of lipids, water and ions and the initial velocities; in an all-atom build the structure, the
parameters and the placement of water and lipids are deterministic, so replicas differ in the ion positions
and the starting velocities alone. compare.py analyses the finished runs.
"""

from __future__ import annotations

import copy
import itertools
import json
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import yaml

from . import checks, workspace
from . import spec as spec_mod
from .atomistic import spec as aa_spec

KEYS = {"name": None, "base": None, "variants": None, "replicas": 3, "reference": None, "output_dir": None}
MAX_REPLICAS = 50
# What replicas have in common: everything before COBY
SHARED = ("00_input", "01_clean", "01_orient", "02_cg", workspace.INPUTS, "gromacs/toppar", workspace.LOCK,
          ".mdbuddy_state.json")
# An all-atom replica is built again from the structure; only the ligand parameters are copied, because
# assigning them costs minutes and they cannot differ between replicas.
AA_SHARED = ("04_ligands",)


class StudyError(RuntimeError):
    pass


@dataclass
class Run:
    variant: str
    replica: int  # 1, 2, ...
    spec: object
    path: Path
    kind: str = "martini"  # martini | atomistic

    @property
    def label(self) -> str:
        return f"{self.variant}/r{self.replica}"


@dataclass
class Study:
    kind: str
    name: str
    path: Path  # the folder that holds all builds
    runs: list[Run]  # all first replicas, then all second ones, ...
    variants: list[str]
    reference: str
    replicas: int
    changes: dict  # variant -> its overrides


# --- reading --------------------------------------------------------------------------------

def _expand(changes: dict, kind: str = "martini") -> dict:
    """Allow dotted keys: {membrane.type: nanodisc}."""
    out: dict = {}
    for key, value in changes.items():
        *parents, last = str(key).split(".")
        d = out
        for p in parents:
            d = d.setdefault(p, {})
            if not isinstance(d, dict):
                raise StudyError(f"'{key}' is given twice in different ways")
        if isinstance(value, dict) and _is_section(".".join([*parents, last]), kind):
            value = _expand(value, kind)
        d[last] = _merge(d[last], value, kind=kind) if isinstance(d.get(last), dict) and isinstance(value, dict) else value
    return out


def _is_section(path: str, kind: str = "martini") -> bool:
    """Is this a section with settings (merged key by key) or one value (replaced as a whole, like a
    lipid composition)?"""
    if kind == "martini" and path == "coarse_grain.elastic":  # no default to look at: it depends on the force field
        return True
    d = aa_spec.DEFAULTS if kind == "atomistic" else spec_mod.DEFAULTS
    whole = set(aa_spec.FREE_FORM) if kind == "atomistic" else spec_mod.NON_RECURSIVE
    for p in path.split(".") if path else ():
        if not isinstance(d, dict) or p not in d or p in whole:
            return False
        d = d[p]
    return isinstance(d, dict)


def _merge(base: dict, changes: dict, path: str = "", kind: str = "martini") -> dict:
    out = copy.deepcopy(base)
    for key, value in changes.items():
        here = f"{path}.{key}" if path else str(key)
        if isinstance(value, dict) and isinstance(out.get(key), dict) and _is_section(here, kind):
            out[key] = _merge(out[key], value, here, kind)
        else:
            out[key] = copy.deepcopy(value)
    return out


def load(path: str | Path) -> Study:
    """Read a study file and check every spec in it. All problems are reported together."""
    path = Path(path).resolve()
    try:
        data = yaml.safe_load(path.read_text()) or {}
    except OSError as exc:
        raise StudyError(f"cannot read the study file {path}: {exc.strerror}") from exc
    except yaml.YAMLError as exc:
        raise StudyError(f"{path.name} is not valid YAML: {exc}") from exc
    if not isinstance(data, dict):
        raise StudyError(f"{path.name} must be a YAML mapping with name, base and variants")
    problems = [checks.unknown_key("", k, KEYS) for k in data if k not in KEYS]
    data = {**KEYS, **data}

    name, variants, replicas = data["name"], data["variants"], data["replicas"]
    if not isinstance(name, str) or not spec_mod._NAME_RE.match(name):
        problems.append("name: a study needs a name of letters, digits, '_', '-', '.'")
    if not isinstance(replicas, int) or isinstance(replicas, bool) or not 1 <= replicas <= MAX_REPLICAS:
        problems.append(f"replicas: {replicas!r} should be a whole number from 1 to {MAX_REPLICAS}")
    if not isinstance(variants, dict) or len(variants) < 2:
        problems.append("variants: give at least two, e.g. {bilayer: {}, nanodisc: {membrane: {type: nanodisc}}}")
        variants = {}
    for v, changes in variants.items():
        if not isinstance(v, str) or not spec_mod._NAME_RE.match(v):
            problems.append(f"variants: {v!r} is used as a folder name; use letters, digits, '_', '-', '.'"
                            + ("" if isinstance(v, str) else " and put it in quotes"))
        if not (changes is None or isinstance(changes, dict)):
            problems.append(f"variants.{v}: {changes!r} should be the settings that differ from the base spec, or {{}}")
        elif {"replica", "output_dir", "name"} & set(changes or {}):
            problems.append(f"variants.{v}: name, replica and output_dir are set by the study")
    reference = data["reference"] if data["reference"] is not None else next(iter(variants), None)
    if variants and reference not in variants:
        problems.append(f"reference: {reference!r} is not one of the variants ({', '.join(map(str, variants))})")

    base, base_path = data["base"], path
    if isinstance(base, str):
        base_path = Path(base).expanduser()
        base_path = base_path if base_path.is_absolute() else path.parent / base_path
        try:
            base = yaml.safe_load(base_path.read_text()) or {}
        except OSError:
            problems.append(f"base: {base_path} not found")
        except yaml.YAMLError as exc:
            problems.append(f"base: {base_path.name} is not valid YAML: {exc}")
    if not isinstance(base, dict):
        if base is None or not isinstance(data["base"], str):
            problems.append("base: give the spec that all variants start from (a file name, or the spec itself)")
        base = {}
    if problems:
        raise StudyError(f"{path.name}:\n  - " + "\n  - ".join(problems))

    kind = "atomistic" if "mdbuddy_atomistic" in base else "martini"
    module = aa_spec if kind == "atomistic" else spec_mod
    out = Path(data["output_dir"] or name).expanduser()
    out = out if out.is_absolute() else path.parent / out
    runs = []
    for k, (v, changes) in itertools.product(range(1, replicas + 1), variants.items()):
        user = _merge(_expand(base, kind), _expand(changes or {}, kind), kind=kind)
        user.update(name=f"{name}_{v}_r{k}", replica=k - 1, output_dir=str(out / v / f"r{k}"))
        try:
            runs.append(Run(v, k, module.from_dict(user, source_path=base_path.resolve()), out / v / f"r{k}", kind))
        except spec_mod.SpecError as exc:
            if k == 1:  # the other replicas have the same problems
                problems += [f"variant {v}: {p}" for p in exc.problems]
    if problems:
        raise StudyError(f"{path.name}:\n  - " + "\n  - ".join(problems))
    study = Study(kind, name, out, runs, list(variants), reference, replicas, {v: c or {} for v, c in variants.items()})
    first = {r.variant: _comparable(r.spec, kind) for r in runs if r.replica == 1}
    for a, b in itertools.combinations(variants, 2):
        if first[a] == first[b]:
            raise StudyError(f"{path.name}: variants {a} and {b} are the same system. A setting has no effect if the "
                             "base spec overrides it, e.g. membrane.lipids when both upper and lower are set.")
    return study


def _comparable(spec, kind: str = "martini") -> dict:
    """The settings that shape the system, without those that have no effect in this spec."""
    d = {k: copy.deepcopy(v) for k, v in spec.data.items() if k not in ("name", "output_dir", "replica")}
    if kind == "atomistic":
        if d["membrane"]["upper"] and d["membrane"]["lower"]:
            del d["membrane"]["lipids"]
        if not spec.is_membrane:
            del d["membrane"]
        if spec.family != "charmm":
            del d["forcefield"]["charmm_dir"]
        return d
    if d["membrane"]["upper"] and d["membrane"]["lower"]:
        del d["membrane"]["lipids"]
    if not spec.is_nanodisc:
        del d["nanodisc"]
    if d["protein"]["orientation"] != "self_assembly":
        del d["self_assembly"]
    if d["protein"]["orientation"] != "manual":
        del d["protein"]["manual"]
    if d["coarse_grain"]["model"] != "elastic":
        del d["coarse_grain"]["elastic"]
    if d["coarse_grain"]["model"] != "go":
        del d["coarse_grain"]["go"]
    return d


# --- building -------------------------------------------------------------------------------

def _state(run: Run) -> str:
    """none | built | changed | partial (nothing there / as this study says / other settings / unfinished)."""
    lock_path = run.path / workspace.LOCK
    if not run.path.exists() or not any(run.path.iterdir()):
        return "none"
    if not lock_path.is_file():
        return "changed"  # not ours; the build refuses to replace it
    if run.kind == "atomistic":
        from .atomistic.build import STAGES as AA_STAGES
        lock = json.loads(lock_path.read_text())
        if lock.get("spec") != run.spec.data:
            return "changed"
        done = {s["stage"] for s in lock["stages"] if s.get("finished")}
        return "built" if {"engines", "check"} <= done or "engines" in done and AA_STAGES[-1] not in done else "partial"
    from .pipeline import STAGES
    lock = json.loads(lock_path.read_text())
    files = workspace.collect_inputs(run.spec, lock.get("input_files"))[1]
    if workspace.changed_settings(lock, run.spec, files, True, STAGES):
        return "changed"
    done = {s["stage"] for s in lock["stages"] if s.get("finished")}
    return "built" if "gromacs" in done and "check" in done else "partial"


def _has_results(run: Run) -> bool:
    if run.kind == "atomistic":
        from .atomistic.analyse import trajectories
        return bool(trajectories(run.path))
    return any(p.stat().st_size for p in (run.path / "gromacs").glob("step*.xtc"))


def build(study: Study, force: bool = False, grompp_check: bool = True, log: Callable[[str], None] = print) -> dict:
    """Build every run that is not there yet. Returns {label: 'built' | 'already built'}."""
    from .pipeline import BuildError
    from .pipeline import build as build_one
    from .atomistic import build as aa_build

    states = {r.label: _state(r) for r in study.runs}
    blocked = [r.label for r in study.runs if states[r.label] == "changed"
               or (states[r.label] == "partial" and _has_results(r))]
    if blocked and not force:
        raise StudyError(f"already built with other settings: {', '.join(blocked)}. Use --force to delete and rebuild "
                         "them, including their trajectories, or give the study another name.")
    done = {}
    firsts = {r.variant: r for r in study.runs if r.replica == 1}
    for i, run in enumerate(study.runs, 1):
        if states[run.label] == "built":
            done[run.label] = "already built"
            log(f"[{i}/{len(study.runs)}] {run.label}: already built")
            continue
        log(f"[{i}/{len(study.runs)}] {run.label}")
        lines: list[str] = []
        try:
            if run.kind == "atomistic":
                # every replica is built from the structure again; only the ligand parameters are copied over
                reuse = firsts[run.variant].path if run.replica > 1 else None
                aa_build.build(run.spec, force=True, check=grompp_check, log=lines.append, reuse=reuse)
            elif run.replica == 1:
                build_one(run.spec, grompp_check=grompp_check, force=True, log=lines.append)
            else:
                _copy_protein(firsts[run.variant], run)
                build_one(run.spec, from_stage="membrane", grompp_check=grompp_check, log=lines.append)
        except (BuildError, workspace.WorkspaceError, RuntimeError) as exc:
            raise StudyError(f"{run.label}: {exc}") from exc
        # replicas repeat the messages of the first one
        keep = ("WARNING", "NOTE", "converted", "removed", "beads, net charge", "nanodisc", "grompp", "atoms, box",
                "same energy", "DIFFERENT")
        for line in lines if run.replica == 1 else [l for l in lines if any(
                w in l for w in ("beads, net charge", "nanodisc: ", "atoms, box"))]:
            if any(w in line for w in keep):
                log(line)
        done[run.label] = "built"
    write_scripts(study)
    return done


def _copy_protein(first: Run, run: Run) -> None:
    """Start a replica from the protein files of the first one, so that the protein model is identical."""
    if run.path.exists() and any(run.path.iterdir()):
        workspace.clear_previous_build(run.path)
    for name in SHARED:
        src, dst = first.path / name, run.path / name
        if src.is_dir():
            shutil.copytree(src, dst)
        elif src.exists():
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)


# --- running --------------------------------------------------------------------------------

RUN_ALL = """#!/bin/bash
# Generated by MDBuddy for the study '{name}'. Runs every system one after the other, all first replicas
# before the second ones. Run it again to continue: finished stages are skipped, interrupted ones resume.
# Arguments and environment are those of the run script of each system ({runner}).
set -uo pipefail
cd "$(dirname "$0")"
runs=({runs})
failed=()
for r in "${{runs[@]}}"; do
    echo "=== $r"
    if [ -n "${{MAXH:-}}" ]; then
        left=$(awk -v h="$MAXH" -v s="$SECONDS" 'BEGIN {{ printf "%.4f", h - s / 3600 }}')
        if awk -v l="$left" 'BEGIN {{ exit !(l < 0.02) }}'; then echo "=== time limit reached"; exit 3; fi
        MAXH=$left {launcher}"$r/{runner}" "$@"
    else
        {launcher}"$r/{runner}" "$@"
    fi
    status=$?
    if [ "$status" -eq 3 ]; then echo "=== time limit reached in $r"; exit 3; fi
    if [ "$status" -ne 0 ]; then failed+=("$r"); fi
done
if [ "${{#failed[@]}}" -gt 0 ]; then echo "=== failed: ${{failed[*]}}" >&2; exit 1; fi
echo "=== all finished: mdbuddy compare report"
"""

SUBMIT_ALL = """#!/bin/bash
# Generated by MDBuddy for the study '{name}': a SLURM job array with one task per system.
# Edit the lines marked EDIT, then
#   sbatch submit_all.sh
# Each task submits itself again when its time is up, until its system has finished. RESUBMIT=0 stops that.
#SBATCH --job-name={name}
#SBATCH --array=0-{last}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --time=24:00:00
#SBATCH --output=slurm-%A_%a.out
##SBATCH --partition=EDIT
##SBATCH --account=EDIT
set -uo pipefail
cd "$SLURM_SUBMIT_DIR"
runs=({runs})

# module load gromacs             # EDIT: how your cluster provides GROMACS
export MAXH=23.5                  # EDIT with --time: half an hour less
export MDRUN_FLAGS="-ntmpi 1 -ntomp $SLURM_CPUS_PER_TASK"

{launcher}"${{runs[$SLURM_ARRAY_TASK_ID]}}/{runner}" "$@"
status=$?
if [ "$status" -eq 3 ] && [ "${{RESUBMIT:-1}}" = 1 ]; then
    unset FRESH  # continue what this job started, do not start it again
    exec sbatch --array="$SLURM_ARRAY_TASK_ID" submit_all.sh "$@"
fi
exit "$status"
"""


def runner(study: Study) -> tuple[str, str]:
    """(the script that runs one system, what starts it). OpenMM is driven by a Python program, not a shell script."""
    if study.kind != "atomistic":
        return "gromacs/run.sh", ""
    engine = next(e for e in ("gromacs", "amber", "openmm") if e in study.runs[0].spec.engines)
    return ("openmm/run_openmm.py", "python ") if engine == "openmm" else (f"{engine}/run.sh", "")


def write_scripts(study: Study) -> None:
    labels = " ".join(r.label for r in study.runs)
    script, launcher = runner(study)
    for name, text in (("run_all.sh", RUN_ALL), ("submit_all.sh", SUBMIT_ALL)):
        p = study.path / name
        p.write_text(text.format(name=study.name, runs=labels, last=len(study.runs) - 1, runner=script,
                                 launcher=launcher))
        p.chmod(0o755)


# what shows that a stage of an all-atom run has finished, and that it has started, for each engine
AA_FILES = {"gromacs": ("{stage}.gro", "{stage}.log"), "amber": ("{stage}.done", "{stage}.out"),
            "openmm": ("{stage}.xml", "{stage}.csv")}


def _aa_progress(run: Run) -> tuple[list[str], list[str], list[str]]:
    """(all stages, the finished ones, the started ones) of the engine whose run script the study calls."""
    from .atomistic import engines as aa_engines
    stages = [s.name for s in aa_engines.stages(run.spec)]
    engine = next(e for e in ("gromacs", "amber", "openmm") if e in run.spec.engines)
    folder, (done_file, log_file) = run.path / engine, AA_FILES[engine]
    # AMBER splits production into parts: step3_production_001.done and so on
    exists = lambda pattern, stage: any(folder.glob(pattern.format(stage=stage))) or \
        any(folder.glob(pattern.format(stage=stage + "_[0-9][0-9][0-9]")))
    finished = [s for s in stages if exists(done_file, s)]
    return stages, finished, [s for s in stages if exists(log_file, s) and s not in finished]


def status(study: Study) -> list[dict]:
    """How far each run is: not built | built | running/stopped in <stage> | finished."""
    from . import mdp
    out = []
    for run in study.runs:
        gmx, where = run.path / "gromacs", _state(run)
        row = {"run": run.label, "path": str(run.path), "state": {"none": "not built", "partial": "build not finished",
                                                                  "changed": "built with other settings"}.get(where, "built")}
        if where == "built":
            if run.kind == "atomistic":
                stages, finished, started = _aa_progress(run)
            else:
                stages = [s.name for s in mdp.stages(run.spec)]
                finished = [s for s in stages if (gmx / f"{s}.gro").exists()]
                started = [s for s in stages if (gmx / f"{s}.log").exists() and s not in finished]
            row["stages_done"], row["stages"] = len(finished), len(stages)
            if len(finished) == len(stages):
                row["state"] = "finished"
            elif started:
                row["state"] = f"in {started[-1]}"
            elif finished:
                row["state"] = f"stopped after {finished[-1]}"
        out.append(row)
    return out


