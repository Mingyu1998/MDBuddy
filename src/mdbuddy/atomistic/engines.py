"""Run files: the same protocol (minimise, equilibrate with falling restraints, produce) for every engine."""

from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass
from pathlib import Path

from ..assemble import RUN_SH, SLURM_SH
from .amber import script

BACKBONE = ("N", "CA", "C", "O", "P", "C4'", "O3'")
KCAL_A2 = 418.4  # 1 kcal/mol/A^2 in kJ/mol/nm^2


@dataclass(frozen=True)
class Stage:
    name: str
    kind: str                 # em | nvt | npt | production
    steps: int
    dt: float = 0.002         # ps
    backbone: float = 0.0     # restraints on the solute, kJ/mol/nm^2
    sidechain: float = 0.0
    lipid: float = 0.0        # on the height of the lipid phosphates

    @property
    def restrained(self) -> bool:
        return bool(self.backbone or self.sidechain or self.lipid)


def nonbonded(family: str) -> dict:
    """Cut-offs that belong to the force field: AMBER 1.0 nm with long-range LJ correction, CHARMM36 a force
    switch from 1.0 to 1.2 nm without it."""
    if family == "charmm":
        return {"cutoff_nm": 1.2, "switch_nm": 1.0, "dispersion_correction": False}
    return {"cutoff_nm": 1.0, "switch_nm": None, "dispersion_correction": True}


def stages(spec) -> list[Stage]:
    dt = spec.sim["timestep_fs"] / 1000
    n = int(round(spec.sim["production_ns"] * 1000 / dt))
    if not spec.is_membrane:
        ladder = [("nvt", 125, 0.001, 400, 40, 0), ("npt", 250, 0.002, 400, 40, 0), ("npt", 250, 0.002, 100, 0, 0)]
        em = Stage("step1_minimization", "em", 5000, 0, 400, 40)
    else:
        ladder = [("nvt", 125, 0.001, 4000, 2000, 1000), ("nvt", 125, 0.001, 2000, 1000, 400),
                  ("npt", 125, 0.001, 1000, 500, 400), ("npt", 500, 0.002, 500, 200, 200),
                  ("npt", 500, 0.002, 200, 50, 40), ("npt", 500, 0.002, 50, 0, 0)]
        em = Stage("step1_minimization", "em", 5000, 0, 4000, 2000, 1000)
    out = [em]
    for i, (kind, ps, step, bb, sc, lip) in enumerate(ladder, 1):
        out.append(Stage(f"step2.{i}_equilibration", kind, int(round(ps / step)), step, bb, sc, lip))
    return out + [Stage("step3_production", "production", max(n, 1), dt)]


def _every(ps: float, dt: float) -> int:
    return max(int(round(ps / dt)), 1)


def _hundreds(ps: float, dt: float) -> int:
    """GROMACS computes energies every 100 steps, so it can only write them at multiples of that."""
    return max(int(round(ps / dt / 100)), 1) * 100


# --- GROMACS ----------------------------------------------------------------------------------

def gromacs_mdp(spec, st: Stage, family: str) -> str:
    nb, sim = nonbonded(family), spec.sim
    rows: list[tuple] = []
    if st.restrained:
        flags = f"-DPOSRES -DPOSRES_FC_BB={st.backbone:.1f} -DPOSRES_FC_SC={st.sidechain:.1f}"
        if spec.is_membrane:  # grompp complains about macros that the topology does not use
            flags += f" -DPOSRES_FC_LIPID={st.lipid:.1f}"
        rows.append(("define", flags))
    if st.kind == "em":
        rows += [("integrator", "steep"), ("emtol", "500.0"), ("nsteps", st.steps), ("nstenergy", 100), ("nstlog", 100)]
    else:
        out = sim["output_ps"] if st.kind == "production" else 10.0
        rows += [("integrator", "md"), ("dt", f"{st.dt:g}"), ("nsteps", st.steps), ("nstxout-compressed", _every(out, st.dt)),
                 ("nstcalcenergy", 100), ("nstenergy", _hundreds(min(out, 10.0), st.dt)), ("nstlog", _hundreds(min(out, 10.0), st.dt))]
    rows += [("cutoff-scheme", "Verlet"), ("nstlist", 20), ("coulombtype", "PME"), ("rcoulomb", nb["cutoff_nm"]),
             ("vdwtype", "Cut-off"), ("rvdw", nb["cutoff_nm"])]
    if nb["switch_nm"]:
        rows += [("vdw-modifier", "Force-switch"), ("rvdw-switch", nb["switch_nm"])]
    rows += [("DispCorr", "EnerPres" if nb["dispersion_correction"] else "no"), ("constraints", "h-bonds"),
             ("constraint-algorithm", "LINCS")]
    if family == "charmm" and st.dt > 0.002:
        rows.append(("mass-repartition-factor", 3))
    if st.kind != "em":
        groups = ["SOLU", "MEMB", "SOLV"] if spec.is_membrane else ["SOLU", "SOLV"]
        rows += [("tcoupl", "v-rescale"), ("tc-grps", " ".join(groups)), ("tau-t", " ".join(["1.0"] * len(groups))),
                 ("ref-t", " ".join([f"{sim['temperature']:g}"] * len(groups)))]
        if st.kind != "nvt":
            p = f"{sim['pressure']:g}"
            both = (lambda v: f"{v} {v}") if spec.is_membrane else str
            rows += [("pcoupl", "C-rescale"), ("pcoupltype", "semiisotropic" if spec.is_membrane else "isotropic"),
                     ("tau-p", "5.0"), ("compressibility", both("4.5e-5")), ("ref-p", both(p)), ("refcoord-scaling", "com")]
        first = st.kind == "nvt" and st.name.startswith("step2.1_")
        rows += [("gen-vel", "yes"), ("gen-temp", f"{sim['temperature']:g}"), ("gen-seed", spec.run_seed)] if first else [
            ("gen-vel", "no"), ("continuation", "yes")]
        if spec.is_membrane:
            rows += [("nstcomm", 100), ("comm-mode", "linear"), ("comm-grps", "SOLU_MEMB SOLV")]
    return f"; {st.name}, generated by MDBuddy\n" + "".join(f"{k:<24} = {v}\n" for k, v in rows)


def write_gromacs(spec, folder: Path, family: str, build: Path) -> None:
    import shutil
    folder.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(build / "system.gro", folder / "system.gro")
    shutil.copyfile(build / "index.ndx", folder / "index.ndx")
    shutil.copyfile(build / "topol.top", folder / "topol.top")
    if family == "charmm":
        # every file the topology includes and that the build itself wrote: the protein chains, the lipids
        included = [build / name for name in re.findall(r'(?m)^#include "([^/"]+\.itp)"', (build / "topol.top").read_text())]
        topologies = [build / "topol.top", *(p for p in included if p.is_file())]
        for f in topologies:
            shutil.copyfile(f, folder / f.name)
        # afterwards, because the topology of a single chain includes its restraint file itself
        for f in topologies:
            for posre, text in _split_posre(f, build).items():
                (folder / posre).write_text(text)
        shutil.copytree(build / "charmm36.ff", folder / "charmm36.ff", dirs_exist_ok=True)
    if spec.is_membrane:  # solute and membrane move together
        groups = _read_index(folder / "index.ndx")
        both = groups["SOLU"] + groups["MEMB"]
        with open(folder / "index.ndx", "a") as fh:
            fh.write("[ SOLU_MEMB ]\n" + "\n".join(" ".join(both[i:i + 15]) for i in range(0, len(both), 15)) + "\n")
    names = [st.name for st in stages(spec)]
    for st in stages(spec):
        (folder / f"{st.name}.mdp").write_text(gromacs_mdp(spec, st, family))
    run = RUN_SH.format(name=spec.name, stages=" ".join(names), maxwarn=0)
    run = run.replace("step5_input", "system").replace("step6.3", "step2.2").replace("step6.0 step6.7", "step1 step2.2")
    run = run.replace("step6.7", names[-2].split("_")[0]).replace("step7", "step3")
    _executable(folder / "run.sh", run)
    _executable(folder / "submit_slurm.sh", SLURM_SH.format(name=spec.name))


def _read_index(path: Path) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for line in path.read_text().splitlines():
        if line.startswith("["):
            current = out.setdefault(line.strip("[] "), [])
        else:
            current += line.split()
    return out


def _split_posre(topology: Path, build: Path) -> dict[str, str]:
    """The restraint files that a pdb2gmx topology includes, with our constants for backbone and side chains."""
    text = topology.read_text()
    atoms = re.search(r"^\[ atoms \]\n(.*?)^\[", text, re.M | re.S)
    names = {f[0]: f[4] for f in (l.split(";")[0].split() for l in atoms.group(1).splitlines()) if len(f) > 6} if atoms else {}
    out = {}
    for posre in re.findall(r'^#include "(posre\S*\.itp)"', text, re.M):
        rows = []
        for line in (build / posre).read_text().splitlines():
            f = line.split()
            if len(f) == 5 and f[0].isdigit():
                k = "POSRES_FC_BB" if names.get(f[0]) in BACKBONE else "POSRES_FC_SC"
                line = f"{f[0]:>6}  1  {k} {k} {k}"
            rows.append(line)
        out[posre] = "\n".join(rows) + "\n"
    return out


def _executable(path: Path, text: str) -> None:
    path.write_text(text)
    path.chmod(0o755)


# --- AMBER ------------------------------------------------------------------------------------

AMBER_RUN = """#!/bin/bash
# Generated by MDBuddy for '{name}'. Minimisation, equilibration and production with AMBER.
# Usage: ./run.sh            run everything; the same command continues after an interruption
#        ./run.sh step2      only stages whose name starts with step2
# Environment: AMBER_ENGINE (default: pmemd.cuda if there is one, else pmemd, else sander),
#              MIN_ENGINE   (default: pmemd or sander; the CPU version copes better with overlaps),
#              AMBER_LAUNCH (e.g. "mpirun -np 8", with AMBER_ENGINE=pmemd.MPI)
set -euo pipefail
cd "$(dirname "$0")"
first() {{ local p; for p in "$@"; do if command -v "$p" > /dev/null; then echo "$p"; return; fi; done
          echo "run.sh: none of $* found; source amber.sh first" >&2; exit 1; }}
ENGINE=${{AMBER_ENGINE:-$(first pmemd.cuda pmemd sander)}}
MIN=${{MIN_ENGINE:-$(first pmemd sander)}}
LAUNCH=${{AMBER_LAUNCH:-}}
prev=system
for s in {stages}; do
    if [[ -n "${{1:-}}" && "$s" != "$1"* ]]; then prev=$s; continue; fi
    if [ -s "$s.done" ] && ! [ "$prev.rst7" -nt "$s.done" ]; then echo ">>> $s: already finished"; prev=$s; continue; fi
    echo ">>> $s"
    exe=$ENGINE; case $s in step1*) exe=$MIN;; esac
    case $exe in *MPI) run="$LAUNCH $exe";; *) run=$exe;; esac
    $run -O -i "$s.in" -p system.prmtop -c "$prev.rst7" -ref system.rst7 -o "$s.out" -r "$s.rst7" -x "$s.nc" -inf "$s.info"
    date > "$s.done"
    prev=$s
done
"""


def amber_input(spec, st: Stage, family: str, steps: int, first_velocities: bool, restraints: dict) -> str:
    nb, sim = nonbonded(family), spec.sim
    rows = [("cut", nb["cutoff_nm"] * 10)]
    if nb["switch_nm"]:
        rows.append(("fswitch", nb["switch_nm"] * 10))
    if st.kind == "em":
        rows = [("imin", 1), ("maxcyc", st.steps), ("ncyc", st.steps // 2), ("ntb", 1), ("ntpr", 100), ("ntc", 1), ("ntf", 1)] + rows
    else:
        out = sim["output_ps"] if st.kind == "production" else 10.0
        rows = [("imin", 0), ("irest", 0 if first_velocities else 1), ("ntx", 1 if first_velocities else 5),
                ("nstlim", steps), ("dt", f"{st.dt:g}"), ("ntc", 2), ("ntf", 2), ("ntpr", _every(min(out, 10.0), st.dt)),
                ("ntwx", _every(out, st.dt)), ("ntwr", _every(100.0, st.dt)), ("ioutfm", 1), ("ntxo", 2),
                # wrapping moves molecules by a box length in the restart file, away from their restraint positions
                ("iwrap", 0 if st.restrained else 1),
                ("ntt", 3), ("gamma_ln", 1.0), ("temp0", f"{sim['temperature']:g}"),
                ("ig", spec.run_seed if first_velocities else -1)] + rows
        if first_velocities:
            rows.append(("tempi", f"{sim['temperature']:g}"))
        if st.kind == "nvt":
            rows += [("ntb", 1), ("ntp", 0)]
        else:
            rows += [("ntb", 2), ("ntp", 3 if spec.is_membrane else 1), ("barostat", 2), ("pres0", f"{sim['pressure']:g}")]
            if spec.is_membrane:
                rows += [("csurften", 3), ("gamma_ten", 0.0), ("ninterface", 2)]
    if st.restrained:
        rows.append(("ntr", 1))
    body = ",\n ".join(f"{k}={v}" for k, v in rows)
    text = f"{st.name}, generated by MDBuddy\n&cntrl\n {body},\n/\n"
    if st.restrained:  # a list of atoms for each strength; AMBER's constant has no factor 1/2
        for name, k in (("backbone", st.backbone), ("sidechain", st.sidechain), ("lipid", st.lipid)):
            if k and restraints[name]:
                text += f"{name}\n{k / KCAL_A2 / 2:.4f}\n" + "".join(_atom_cards(restraints[name])) + "END\n"
        text += "END\n"
    return text


def _atom_cards(atoms: list[int]) -> list[str]:
    """AMBER group cards: ATOM first last first last ... (from 1, seven ranges per line)."""
    ranges: list[list[int]] = []
    for i in sorted(atoms):
        if ranges and ranges[-1][1] == i:
            ranges[-1][1] = i + 1
        else:
            ranges.append([i + 1, i + 1])
    return ["ATOM " + " ".join(f"{a} {b}" for a, b in ranges[n:n + 7]) + "\n" for n in range(0, len(ranges), 7)]


def write_amber(spec, folder: Path, family: str, build: Path) -> None:
    import shutil
    folder.mkdir(parents=True, exist_ok=True)
    for f in ("system.prmtop", "system.rst7"):
        shutil.copyfile(build / f, folder / f)
    restraints = json.loads((build / "restraints.json").read_text())
    names = []
    for st in stages(spec):
        if st.kind == "production":  # in parts, so that an interrupted run loses little
            chunk = max(_every(10000.0, st.dt), 1)  # 10 ns
            parts = min(max(math.ceil(st.steps / chunk), 1), 999)
            for i in range(1, parts + 1):
                steps = st.steps // parts + (st.steps % parts if i == parts else 0)
                name = f"{st.name}_{i:03d}" if parts > 1 else st.name
                (folder / f"{name}.in").write_text(amber_input(spec, st, family, steps, False, restraints))
                names.append(name)
            continue
        first = st.name.startswith("step2.1_")
        (folder / f"{st.name}.in").write_text(amber_input(spec, st, family, st.steps, first, restraints))
        names.append(st.name)
    _executable(folder / "run.sh", AMBER_RUN.format(name=spec.name, stages=" ".join(names)))


# --- OpenMM -----------------------------------------------------------------------------------

def write_openmm(spec, folder: Path, family: str, build: Path) -> None:
    import shutil
    folder.mkdir(parents=True, exist_ok=True)
    for f in ("system.prmtop", "system.rst7") if family == "amber" else ("system.top", "system.gro"):
        shutil.copyfile(build / f, folder / f)
    shutil.copyfile(build / "restraints.json", folder / "restraints.json")
    script("openmm_system.py", folder)
    script("run_openmm.py", folder)
    settings = {"name": spec.name, "family": family, **nonbonded(family), "temperature_K": spec.sim["temperature"],
                "pressure_bar": spec.sim["pressure"], "membrane": spec.is_membrane, "seed": spec.run_seed,
                "timestep_fs": spec.sim["timestep_fs"], "output_ps": spec.sim["output_ps"],
                "stages": [{"name": s.name, "kind": s.kind, "steps": s.steps, "dt_ps": s.dt, "backbone": s.backbone,
                            "sidechain": s.sidechain, "lipid": s.lipid} for s in stages(spec)]}
    (folder / "settings.json").write_text(json.dumps(settings, indent=1) + "\n")


WRITERS = {"gromacs": write_gromacs, "amber": write_amber, "openmm": write_openmm}
