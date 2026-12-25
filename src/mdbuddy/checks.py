"""Type and range checks for a spec, run before spec._validate (which checks the choices).

Every problem names the key, the value and what was expected. A wrong value is then replaced by its
default, so that the remaining checks can run and the user sees all problems at once. The ranges
are wide: they catch wrong units and typos, not unusual science.
"""

from __future__ import annotations

import copy
import difflib
import math
import re
from typing import Any

INF = float("inf")
# key: (lowest, highest, hint). None is accepted where the default is None.
NUMBERS: dict[str, tuple[float, float, str]] = {
    "seed": (0, 2**31 - 100001, ""),
    "replica": (0, 100000, ""),
    "protein.membrane_center_z": (-1000, 1000, "Angstrom"),
    "protein.manual.shift_z": (-1000, 1000, "Angstrom"),
    "coarse_grain.elastic.force": (1, 1e5, "kJ/mol/nm^2"),
    "coarse_grain.elastic.lower": (0, 3, "nm"),
    "coarse_grain.elastic.upper": (0.1, 3, "nm"),
    "coarse_grain.go.epsilon": (0.01, 100, "kJ/mol"),
    "coarse_grain.go.low": (0, 3, "nm"),
    "coarse_grain.go.up": (0.1, 3, "nm"),
    "coarse_grain.go.res_dist": (1, 100, "residues"),
    "coarse_grain.posres_force": (1, 1e6, "kJ/mol/nm^2"),
    "coarse_grain.maxwarn": (0, 1e6, ""),
    "membrane.apl": (0.1, 5, "nm^2 per lipid, not Angstrom^2"),
    "membrane.upper_apl": (0.1, 5, "nm^2 per lipid, not Angstrom^2"),
    "membrane.lower_apl": (0.1, 5, "nm^2 per lipid, not Angstrom^2"),
    "membrane.cz": (-1000, 1000, "nm"),
    "membrane.lipid_padding": (0.6, 100, "nm; below 0.6 the protein interacts with its periodic copy"),
    "membrane.water_padding": (0.6, 100, "nm; below 0.6 the protein interacts with its periodic copy"),
    "membrane.min_box_z": (3, 1000, "nm"),
    "nanodisc.lipids_per_leaflet": (5, 2000, "lipids in each leaflet"),
    "self_assembly.water_per_lipid": (5, 1000, "water beads per lipid"),
    "self_assembly.run_ns": (0.001, 1e6, "ns"),
    "solvent.salt_molarity": (0, 6, "mol/L, not mM"),
    "simulation.temperature": (200, 600, "K, not Celsius"),
    "simulation.pressure": (-1000, 10000, "bar"),
    "simulation.production_ns": (0.001, 1e7, "ns"),
    "simulation.timestep_fs": (1, 40, "fs; Martini standard: 20"),
    "simulation.output_ps": (0.001, 1e7, "ps"),
    "simulation.gromacs_maxwarn": (0, 1e6, ""),
}
INTEGERS = {"seed", "replica", "nanodisc.lipids_per_leaflet", "coarse_grain.go.res_dist", "coarse_grain.maxwarn", "simulation.gromacs_maxwarn"}
BOOLEANS = {"self_assembly.restrain_protein"}
STRINGS = {"name", "output_dir", "protein.path", "coarse_grain.dssp", "coarse_grain.molecule_name",
           "coby.membrane_args", "coby.protein_args", "coby.solvation_args", "solvent.water", "solvent.cation",
           "solvent.anion", "forcefield_files.ff_dir", "nanodisc.sequence", "nanodisc.structure"}
STRING_LISTS = {"protein.chains", "protein.keep_hetatm", "coby.membranes", "forcefield_files.optional",
                "forcefield_files.extra_itps"}
MIN_BOX_NM = 3.0  # twice the pair-list cut-off (1.35 nm), with a margin


def is_number(v: Any) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def unknown_key(path: str, key: Any, known) -> str:
    near = difflib.get_close_matches(str(key), [str(k) for k in known], n=1, cutoff=0.7)
    return f"unknown key '{path}{key}'" + (f" (did you mean '{path}{near[0]}'?)" if near else "")


def _get(data: dict, key: str) -> tuple[dict, str]:
    *parents, last = key.split(".")
    for p in parents:
        data = data[p]
    return data, last


def check_values(data: dict, defaults: dict, problems: list[str]) -> None:
    """Check types and ranges in place: a wrong value is reported and replaced by its default."""

    def each(keys):
        for key in keys:
            section, last = _get(data, key)
            default_section, _ = _get(defaults, key) if not key.startswith("coarse_grain.elastic") else (section, last)
            value, default = section.get(last), default_section.get(last)
            if value is None and default is None:
                continue
            yield key, value, lambda s=section, k=last, d=default: s.__setitem__(k, copy.deepcopy(d))

    for key, value, reset in each(NUMBERS):
        low, high, unit = NUMBERS[key]
        kind = "a whole number" if key in INTEGERS else "a number"
        ok = is_number(value) and low <= value <= high and (key not in INTEGERS or value == int(value))
        if not ok:
            problems.append(f"{key}: {value!r} should be {kind} from {low:g} to {high:g}" + (f" ({unit})" if unit else ""))
            reset()
    for key, value, reset in each(sorted(BOOLEANS)):
        if not isinstance(value, bool):
            problems.append(f"{key}: {value!r} should be true or false")
            reset()
    for key, value, reset in each(sorted(STRINGS)):
        if not isinstance(value, str):
            problems.append(f"{key}: {value!r} should be text; put it in quotes")
            reset()
    for key, value, reset in each(sorted(STRING_LISTS)):
        if not isinstance(value, list) or not all(isinstance(v, str) for v in value):
            problems.append(f"{key}: {value!r} should be a list of names, e.g. [A, B]; put numbers, and words such as "
                            "NO or Y, in quotes")
            reset()

    pdb_id = data["protein"]["id"]
    if pdb_id is not None and not (isinstance(pdb_id, str) and re.fullmatch(r"(?i)[0-9][a-z0-9]{3}|pdb_[a-z0-9]{8}",
                                                                          pdb_id)):
        problems.append(f"protein.id: {pdb_id!r} is not a PDB ID" + ("" if isinstance(pdb_id, str) else
                        " (YAML read it as a number; put it in quotes, e.g. id: '1e10')"))
        data["protein"]["id"] = "0xxx"  # already reported; keeps 'protein.id is required' quiet
    man = data["protein"]["manual"]
    for key in ("normal", "center_point", "rotate"):
        v = man[key]
        if isinstance(v, list) and not all(is_number(x) for x in v):
            problems.append(f"protein.manual.{key}: {v!r} should contain numbers only")
            man[key] = None
    box = data["membrane"]["box"]
    if isinstance(box, list) and len(box) == 3 and all(is_number(v) for v in box) and min(box) < MIN_BOX_NM:
        problems.append(f"membrane.box: {box} is too small; every side must be at least {MIN_BOX_NM:g} nm "
                        "(the interaction range must fit twice)")
    for key in ("elastic", "go"):
        c = data["coarse_grain"][key]
        low, high = ("lower", "upper") if key == "elastic" else ("low", "up")
        if isinstance(c, dict) and c[low] >= c[high]:
            problems.append(f"coarse_grain.{key}: {low} ({c[low]:g}) must be smaller than {high} ({c[high]:g})")
    for key in ("lipids", "upper", "lower", "lipid_apl"):
        comp = data["membrane"][key]
        for lipid, v in (comp.items() if isinstance(comp, dict) else ()):
            if not isinstance(lipid, str):
                problems.append(f"membrane.{key}: lipid name {lipid!r} should be text; put it in quotes")
            if key == "lipid_apl" and not (is_number(v) and 0.1 <= v <= 5):
                problems.append(f"membrane.lipid_apl.{lipid}: {v!r} should be a number from 0.1 to 5 (nm^2 per lipid, "
                                "not Angstrom^2)")
    for i, e in enumerate(data["cg_proteins"] if isinstance(data["cg_proteins"], list) else []):
        for key in ("cx", "cy", "cz", "rx", "ry", "rz") if isinstance(e, dict) else ():
            if not is_number(e.get(key, 0.0)):
                problems.append(f"cg_proteins[{i}].{key}: {e[key]!r} should be a number")
