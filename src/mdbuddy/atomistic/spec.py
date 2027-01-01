"""The spec of an all-atom system: defaults, validation, and which force field parts fit together."""

from __future__ import annotations

import functools
import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional

import yaml

from ..checks import is_number, unknown_key
from ..spec import SpecError
from . import chemistry

SPEC_VERSION = 1
SYSTEMS = ("solution", "membrane")
SOURCES = ("rcsb", "opm", "file")
ENGINES = ("gromacs", "amber", "openmm")
SHAPES = ("cubic", "rectangular", "octahedron")
GAPS = ("stop", "cap", "build", "charged")
GLYCANS = ("stop", "keep", "remove")
TERMINI = ("charged", "capped")
ORIENTATIONS = ("opm", "as_is", "hydrophobic")

# leaprc = file sourced in tleap; water = the model it was developed with (the default)
PROTEIN_FF: dict[str, dict] = {
    "ff19SB": {"family": "amber", "leaprc": "leaprc.protein.ff19SB", "phos": "leaprc.phosaa19SB", "water": "opc"},
    "ff14SB": {"family": "amber", "leaprc": "leaprc.protein.ff14SB", "phos": "leaprc.phosaa14SB", "water": "tip3p"},
    "ff15ipq": {"family": "amber", "leaprc": "leaprc.protein.ff15ipq", "phos": None, "water": "spceb"},
    "fb15": {"family": "amber", "leaprc": "leaprc.protein.fb15", "phos": "leaprc.phosfb18", "water": "tip3pfb"},
    "charmm36m": {"family": "charmm", "water": "tip3p"},
}
# leaprc, the box of pre-equilibrated water in tleap, number of particles per molecule
WATERS: dict[str, dict] = {
    "tip3p": {"leaprc": "leaprc.water.tip3p", "box": "TIP3PBOX", "sites": 3},
    "opc": {"leaprc": "leaprc.water.opc", "box": "OPCBOX", "sites": 4},
    "opc3": {"leaprc": "leaprc.water.opc3", "box": "OPC3BOX", "sites": 3},
    "spce": {"leaprc": "leaprc.water.spce", "box": "SPCBOX", "sites": 3},
    "spceb": {"leaprc": "leaprc.water.spceb", "box": "SPCBOX", "sites": 3},
    "tip4pew": {"leaprc": "leaprc.water.tip4pew", "box": "TIP4PEWBOX", "sites": 4},
    "tip3pfb": {"leaprc": "leaprc.water.fb3", "box": "FB3BOX", "sites": 3},
    "tip4pfb": {"leaprc": "leaprc.water.fb4", "box": "FB4BOX", "sites": 4},
}
CHARMM_WATERS = ("tip3p",)
DNA_FF = {"OL21": "leaprc.DNA.OL21", "OL15": "leaprc.DNA.OL15", "bsc1": "leaprc.DNA.bsc1"}
RNA_FF = {"OL3": "leaprc.RNA.OL3", "ROC": "leaprc.RNA.ROC", "Shaw": "leaprc.RNA.Shaw"}
SALTS = {"NaCl": ("Na+", "Cl-"), "KCl": ("K+", "Cl-")}
LIPIDS_FILE = Path(__file__).resolve().parents[1] / "data" / "aa_lipids.json"

DEFAULTS: dict[str, Any] = {
    "mdbuddy_atomistic": SPEC_VERSION,
    "name": "system",
    "output_dir": None,
    "seed": 2026,
    "replica": 0,  # added to the seed: another placement of the ions and other starting velocities, same structure
    "system": "solution",
    "structure": {
        "source": "rcsb",
        "id": None,
        "path": None,
        "chains": None,
        "mutations": [],
        "ph": 7.0,
        "protonation": {},
        "disulfides": "auto",
        "gaps": "stop",
        "glycans": "stop",
        "max_loop": 12,
        "termini": "charged",
        "convert_residues": {},
        "keep_waters": True,
        "remove": [],
    },
    "ligands": [],
    "membrane": {
        "lipids": None,
        "upper": None,
        "lower": None,
        "orientation": None,
        "topology": "positive_inside",
        "padding_nm": 1.5,
        "water_nm": 1.75,
        "packing_loops": 20,
    },
    "forcefield": {
        "protein": None,
        "water": None,
        "ligand": None,
        "dna": "OL21",
        "rna": "OL3",
        "charmm_dir": None,
    },
    "solvent": {
        "shape": "cubic",
        "padding_nm": 1.2,
        "salt": "NaCl",
        "concentration": 0.15,
    },
    "simulation": {
        "engines": ["gromacs", "amber", "openmm"],
        "temperature": 300.0,
        "pressure": 1.0,
        "production_ns": 100.0,
        "timestep_fs": 2,
        "output_ps": 100.0,
    },
}
FREE_FORM = ("protonation", "convert_residues", "lipids", "upper", "lower")
NUMBERS = {  # key: (lowest, highest, hint)
    "structure.ph": (0, 14, ""),
    "structure.max_loop": (1, 40, "residues"),
    "membrane.padding_nm": (1.0, 20, "nm of lipid around the protein"),
    "membrane.water_nm": (1.0, 20, "nm of water above and below"),
    "membrane.packing_loops": (11, 1000, "packing loops for the whole system"),
    "solvent.padding_nm": (0.8, 10, "nm between the solute and the box edge"),
    "solvent.concentration": (0, 5, "mol/L, not mM"),
    "simulation.temperature": (200, 600, "K, not Celsius"),
    "simulation.pressure": (-1000, 10000, "bar"),
    "simulation.production_ns": (0.0001, 1e6, "ns"),
    "simulation.output_ps": (0.01, 1e6, "ps"),
}
CHOICES = {
    "system": SYSTEMS, "structure.source": SOURCES, "structure.gaps": GAPS, "structure.termini": TERMINI,
    "structure.glycans": GLYCANS,
    "forcefield.protein": tuple(PROTEIN_FF), "forcefield.ligand": ("gaff2", "gaff", "cgenff"),
    "forcefield.dna": tuple(DNA_FF), "forcefield.rna": tuple(RNA_FF),
    "solvent.shape": SHAPES, "solvent.salt": tuple(SALTS), "simulation.timestep_fs": (1, 2, 4),
    "membrane.topology": ("positive_inside", "as_found", "flip"),
}
LIGAND_KEYS = ("resname", "smiles", "charge", "cgenff", "qm", "covalent")
QM_KEYS = ("charges", "parameters")  # results of quantum-chemical work, which replace the automatic values
_NAME_RE = re.compile(r"^[A-Za-z0-9_][A-Za-z0-9_.-]*$")


@dataclass
class AtomisticSpec:
    data: dict
    source_path: Optional[Path] = None

    @property
    def name(self) -> str:
        return self.data["name"]

    @property
    def seed(self) -> int:
        return int(self.data["seed"])

    @property
    def run_seed(self) -> int:
        """Seed of everything that should differ between replicas: the ion positions and the starting velocities.

        The structure, the parameters and the placement of water and lipids are the same in every replica."""
        return self.seed + int(self.data["replica"])

    @property
    def protein(self) -> dict:  # the name that fetch.fetch_structure uses
        return self.data["structure"]

    structure = protein

    @property
    def ligands(self) -> list[dict]:
        return self.data["ligands"]

    @property
    def membrane(self) -> dict:
        return self.data["membrane"]

    @property
    def is_membrane(self) -> bool:
        return self.data["system"] == "membrane"

    @property
    def ff(self) -> dict:
        return self.data["forcefield"]

    @property
    def family(self) -> str:
        return PROTEIN_FF[self.ff["protein"]]["family"]

    @property
    def solvent(self) -> dict:
        return self.data["solvent"]

    @property
    def sim(self) -> dict:
        return self.data["simulation"]

    @property
    def engines(self) -> list[str]:
        return self.sim["engines"]

    @property
    def leaflets(self) -> dict[str, dict[str, float]]:
        m = self.membrane
        both = m["lipids"] or {}
        return {"upper": dict(m["upper"] or both), "lower": dict(m["lower"] or both)}

    def output_dir(self) -> Path:
        base = self.source_path.parent if self.source_path else Path.cwd()
        return (base / (self.data["output_dir"] or self.name)).resolve()

    def resolve_path(self, p: str) -> Path:
        path = Path(p).expanduser()
        return path if path.is_absolute() else (self.source_path.parent if self.source_path else Path.cwd()) / path

    def to_yaml(self) -> str:
        return yaml.safe_dump(self.data, sort_keys=False, default_flow_style=None)

    def notes(self) -> list[str]:
        """Combinations that work but that the user should have chosen on purpose."""
        out = []
        ff, water = self.ff["protein"], self.ff["water"]
        best = PROTEIN_FF[ff]["water"]
        if water != best:
            out.append(f"{ff} was developed with {best}; you chose {water}")
        if self.is_membrane and self.family == "amber" and water != "tip3p":
            out.append(f"Lipid21 was developed with tip3p; you chose {water}")
        waiting = [lig["resname"] for lig in self.ligands if self.family == "charmm" and not lig.get("cgenff")]
        if waiting:
            out.append(f"{', '.join(waiting)}: no CGenFF stream file given (ligands: cgenff). Without the cgenff program on this "
                       "computer, the build writes the mol2 file for the CGenFF server and stops there")
        if self.sim["timestep_fs"] == 4:
            out.append("4 fs steps: hydrogen masses are raised to 3 u (hydrogen mass repartitioning)")
        return out


def _merge(defaults: dict, user: dict, path: str, problems: list[str]) -> dict:
    out = {}
    for key in user:
        if key not in defaults:
            problems.append(unknown_key(path, key, defaults))
    for key, default in defaults.items():
        value = user.get(key, default)
        if isinstance(default, dict) and key not in FREE_FORM:
            if value is None:
                value = {}
            if not isinstance(value, dict):
                problems.append(f"{path}{key}: {value!r} should be a section with settings ({', '.join(default)})")
                value = {}
            out[key] = _merge(default, value, f"{path}{key}.", problems)
        elif isinstance(default, (dict, list)):
            out[key] = type(default)() if value is None else value
        else:
            out[key] = value
    return out


def _value(data: dict, key: str):
    for part in key.split("."):
        data = data[part]
    return data


@functools.lru_cache(maxsize=None)
def lipids(family: str = "amber") -> dict:
    """{name: charge} of the lipids this family can build, from data/aa_lipids.json.

    A lipid is in there only if packmol-memgen can pack it and the force field can build it: see
    tools/build_aa_lipids.py, which writes the file from the installed tools."""
    try:
        data = json.loads(LIPIDS_FILE.read_text())
    except (OSError, ValueError) as exc:  # pragma: no cover - the file ships with the package
        raise SpecError([f"cannot read the lipid table {LIPIDS_FILE}: {exc}"]) from exc
    return data[family if family in data else "amber"]


def lipid_refused() -> dict:
    """{name: why} of the lipids that the tools can make but MDBuddy does not offer."""
    try:
        return json.loads(LIPIDS_FILE.read_text()).get("refused", {})
    except (OSError, ValueError):  # pragma: no cover
        return {}


def lipid_source() -> dict:
    """What the lipid table was made from: the versions of the tools."""
    try:
        return json.loads(LIPIDS_FILE.read_text()).get("sources", {})
    except (OSError, ValueError):  # pragma: no cover
        return {}


def lipid_charge(name: str, family: str = "amber") -> Optional[int]:
    """Charge of a lipid the force field covers, None for others."""
    return lipids(family).get(str(name).upper())


def _check_membrane(d: dict, given: dict, problems: list[str]) -> None:
    m = d["membrane"]
    family = PROTEIN_FF.get(d["forcefield"]["protein"], {}).get("family", "amber")
    if d["system"] == "solution":
        # a resolved spec carries the whole section, so only a value that differs from the default is a mistake
        set_here = {k: v for k, v in (given.get("membrane") or {}).items() if v != DEFAULTS["membrane"].get(k, ...)}
        if set_here:
            problems.append(f"membrane.{', membrane.'.join(set_here)}: only used with `system: membrane`")
        return
    if m["lipids"] is None and m["upper"] is None and m["lower"] is None:
        m["lipids"] = {"POPC": 1}
    if m["lipids"] is None and (m["upper"] is None or m["lower"] is None):
        problems.append("membrane: give lipids (both leaflets), or both upper and lower")
    for key in ("lipids", "upper", "lower"):
        comp = m[key]
        if comp is None:
            continue
        if not isinstance(comp, dict) or not comp or not all(is_number(v) and v > 0 for v in comp.values()):
            problems.append(f"membrane.{key}: {comp!r} should map lipid names to ratios, e.g. {{POPC: 3, POPG: 1}}")
            continue
        for name in comp:
            if lipid_charge(str(name), family) is None:
                problems.append(f"membrane.{key}: " + _no_such_lipid(str(name), family))
    if m["orientation"] is None:
        m["orientation"] = "opm" if d["structure"]["source"] == "opm" else "hydrophobic"
    if m["orientation"] not in ORIENTATIONS:
        problems.append(f"membrane.orientation: {m['orientation']!r} is not one of {', '.join(ORIENTATIONS)}")
    if (given.get("solvent") or {}).get("shape") not in (None, "rectangular"):
        problems.append("solvent.shape: a membrane system always has a rectangular box; leave it out")
    d["solvent"]["shape"] = "rectangular"


def _no_such_lipid(name: str, family: str) -> str:
    """Why this lipid cannot be built, and which ones are close to it."""
    here, other = lipids(family), lipids("charmm" if family == "amber" else "amber")
    field = "Lipid21 (with packmol-memgen and charmmlipid2amber)" if family == "amber" else "CHARMM36 (with its GROMACS port)"
    refused = lipid_refused().get(name.upper())
    if refused:
        return f"MDBuddy does not offer '{name}': {refused}."
    text = f"{field} cannot build '{name}'."
    if name.upper() in other:
        text += (" The other force field family has it: a composition does not carry over between them."
                 if family == "amber" else " It is in Lipid21, not in this port.")
    close = [n for n in here if n[2:] == name[2:].upper()] or [n for n in here if n[:2] == name[:2].upper()]
    if close:
        text += f" Close to it: {', '.join(sorted(close)[:8])}."
    return text + f" {len(here)} lipids are available; `mdbuddy atomistic lipids` lists them."


def _check_ligands(d: dict, problems: list[str]) -> None:
    if not isinstance(d["ligands"], list):
        problems.append("ligands: should be a list of ligands, each with resname, smiles and charge")
        d["ligands"] = []
    seen = set()
    charmm = PROTEIN_FF.get(d["forcefield"]["protein"], {}).get("family") == "charmm"
    for i, lig in enumerate(d["ligands"]):
        at = f"ligands[{i}]"
        if not isinstance(lig, dict):
            problems.append(f"{at}: should have resname, smiles and charge")
            continue
        for key in lig:
            if key not in LIGAND_KEYS:
                problems.append(unknown_key(f"{at}.", key, LIGAND_KEYS))
        name = lig.get("resname")
        if not isinstance(name, str) or not re.match(r"^[A-Za-z0-9]{1,3}$", name):
            problems.append(f"{at}.resname: {name!r} should be the 1-3 letter residue name used in the structure "
                            "(quote names that look like numbers)")
        elif name.upper() in seen:
            problems.append(f"{at}: {name} is listed twice")
        else:
            lig["resname"] = name.upper()
            seen.add(name.upper())
        if not isinstance(lig.get("smiles"), str) or not lig["smiles"].strip():
            problems.append(f"{at}.smiles: needed. A PDB file has no bond orders or hydrogens, so the chemistry cannot be "
                            "read from it. Write the SMILES in the protonation state you want to simulate")
        if not isinstance(lig.get("charge"), int) or isinstance(lig.get("charge"), bool):
            problems.append(f"{at}.charge: needed (a whole number). It is compared with the SMILES to catch mistakes")
        if lig.get("cgenff") is not None:
            if not isinstance(lig["cgenff"], str):
                problems.append(f"{at}.cgenff: {lig['cgenff']!r} should be the stream file (.str) from the CGenFF program")
            elif not charmm:
                problems.append(f"{at}.cgenff: CGenFF belongs with charmm36m. AMBER force fields use GAFF, which MDBuddy assigns "
                                "itself; leave it out")
        if lig.get("covalent") is not None:
            if not isinstance(lig["covalent"], str) or ":" not in lig["covalent"]:
                problems.append(f"{at}.covalent: {lig['covalent']!r} should name the residue the ligand is bonded to, "
                                "as CHAIN:NUMBER (for example A:25) or CHAIN:NAMENUMBER (A:CYS25)")
            elif charmm:
                problems.append(f"{at}.covalent: a covalent ligand is built as a modified residue with GAFF "
                                "parameters, which needs an AMBER protein force field (ff14SB). For charmm36m the "
                                "residue needs a patch, which pdb2gmx does not apply")
            elif "[*]" not in str(lig.get("smiles", "")):
                problems.append(f"{at}.smiles: a covalent ligand is drawn as it is after the reaction, with a single "
                                "`[*]` where it is bonded to the protein's side chain")
        qm = lig.get("qm")
        if qm is not None and not (isinstance(qm, dict) and qm and all(isinstance(v, str) for v in qm.values())):
            problems.append(f"{at}.qm: {qm!r} should name result files: {{charges: FILE, parameters: FILE}}, or one of the two")
        elif qm:
            problems += [unknown_key(f"{at}.qm.", key, QM_KEYS) for key in qm if key not in QM_KEYS]


def _check_structure(d: dict, problems: list[str]) -> None:
    s = d["structure"]
    if s["source"] == "file":
        if not isinstance(s["path"], str):
            problems.append("structure.path: needed for source: file")
    elif not isinstance(s["id"], str) or not re.match(r"^[0-9][A-Za-z0-9]{3}$", s["id"]):
        problems.append(f"structure.id: {s['id']!r} should be a PDB ID such as 1aki (quote it if YAML reads it as a number)")
    else:
        s["id"] = s["id"].lower()
    for key in ("chains", "remove"):
        if s[key] is not None and not (isinstance(s[key], list) and all(isinstance(v, str) for v in s[key])):
            problems.append(f"structure.{key}: {s[key]!r} should be a list of names, e.g. [A, B]")
            s[key] = None if key == "chains" else []
    if not isinstance(s["keep_waters"], bool):
        problems.append(f"structure.keep_waters: {s['keep_waters']!r} should be true or false")
    if not isinstance(s["mutations"], list):
        problems.append("structure.mutations: should be a list, e.g. [\"A:L99A\"]")
        s["mutations"] = []
    for text in s["mutations"]:
        try:
            chemistry.parse_mutation(text)
        except chemistry.ChemistryError as exc:
            problems.append(f"structure.mutations: {exc}")
    if not isinstance(s["protonation"], dict):
        problems.append("structure.protonation: should map residues to states, e.g. {\"A:35\": GLH}")
        s["protonation"] = {}
    for where, state in s["protonation"].items():
        try:
            chemistry.parse_residue(where)
            chemistry.check_state(state)
        except chemistry.ChemistryError as exc:
            problems.append(f"structure.protonation: {exc}")
    if s["disulfides"] not in ("auto", "none"):
        pairs = s["disulfides"]
        if not (isinstance(pairs, list) and all(isinstance(p, list) and len(p) == 2 for p in pairs)):
            problems.append("structure.disulfides: should be auto, none, or a list of pairs [[\"A:5\", \"A:55\"]]")
            s["disulfides"] = "auto"
        else:
            for where in (r for p in pairs for r in p):
                try:
                    chemistry.parse_residue(where)
                except chemistry.ChemistryError as exc:
                    problems.append(f"structure.disulfides: {exc}")


def from_dict(user: dict, source_path: Optional[Path] = None) -> AtomisticSpec:
    if not isinstance(user, dict):
        raise SpecError(["spec must be a YAML mapping"])
    if "mdbuddy_atomistic" not in user:
        hint = " This looks like a Martini spec: use `mdbuddy build`." if "coarse_grain" in user or "mdbuddy" in user else ""
        raise SpecError([f"an all-atom spec starts with `mdbuddy_atomistic: {SPEC_VERSION}`.{hint}"])
    problems: list[str] = []
    d = _merge(DEFAULTS, user, "", problems)
    if d["mdbuddy_atomistic"] != SPEC_VERSION:
        problems.append(f"unsupported spec version {d['mdbuddy_atomistic']} (expected {SPEC_VERSION})")
    if not isinstance(d["name"], str) or not _NAME_RE.match(d["name"]):
        problems.append(f"name: {d['name']!r} should be a plain name (letters, digits, _ . -)")
    for key, high in (("seed", 2**31 - 2), ("replica", 100000)):
        if not isinstance(d[key], int) or isinstance(d[key], bool) or not 0 <= d[key] <= high:
            problems.append(f"{key}: {d[key]!r} should be a whole number from 0 to {high}")
            d[key] = DEFAULTS[key]

    ff = d["forcefield"]
    if ff["protein"] is None:  # the pairs their developers recommend; Lipid21 was made with TIP3P
        ff["protein"] = "ff14SB" if d["system"] == "membrane" else "ff19SB"
    known = isinstance(ff["protein"], str) and ff["protein"] in PROTEIN_FF
    if known and ff["water"] is None:
        ff["water"] = PROTEIN_FF[ff["protein"]]["water"]
    if ff["ligand"] is None:
        ff["ligand"] = "cgenff" if known and PROTEIN_FF[ff["protein"]]["family"] == "charmm" else "gaff2"
    for key, allowed in CHOICES.items():
        if _value(d, key) not in allowed:
            problems.append(f"{key}: {_value(d, key)!r} is not one of {', '.join(map(str, allowed))}")
    for key, (low, high, hint) in NUMBERS.items():
        v = _value(d, key)
        if not is_number(v) or not low <= v <= high:
            problems.append(f"{key}: {v!r} should be a number from {low:g} to {high:g}" + (f" ({hint})" if hint else ""))
    if known:
        family = PROTEIN_FF[ff["protein"]]["family"]
        allowed = CHARMM_WATERS if family == "charmm" else tuple(WATERS)
        if ff["water"] not in allowed:
            problems.append(f"forcefield.water: {ff['water']!r} cannot be used with {ff['protein']}; "
                            f"choose from {', '.join(allowed)}")
        if (ff["ligand"] == "cgenff") != (family == "charmm"):
            problems.append(f"forcefield.ligand: {ff['ligand']} does not belong with {ff['protein']}; "
                            + ("CHARMM36m uses cgenff" if family == "charmm" else "AMBER force fields use gaff2 or gaff"))
    engines = d["simulation"]["engines"]
    if not (isinstance(engines, list) and engines and all(e in ENGINES for e in engines)):
        problems.append(f"simulation.engines: {engines!r} should be a list with any of {', '.join(ENGINES)}")
    _check_structure(d, problems)
    _check_ligands(d, problems)
    _check_membrane(d, user, problems)
    if problems:
        raise SpecError(problems)
    return AtomisticSpec(data=d, source_path=source_path)


def load(path: str | Path) -> AtomisticSpec:
    path = Path(path).resolve()
    with open(path) as fh:
        try:
            user = yaml.safe_load(fh) or {}
        except yaml.YAMLError as exc:
            raise SpecError([f"{path.name} is not valid YAML: {exc}"]) from exc
    return from_dict(user, source_path=path)


TEMPLATE = """\
# MDBuddy all-atom system. Build it with `mdbuddy atomistic build {name}.yaml`.
# Every option is documented in skills/mdbuddy-atomistic/references/spec_reference.md
mdbuddy_atomistic: 1
name: {name}
system: solution          # solution | membrane

structure:
  source: rcsb            # rcsb | opm (membrane proteins, already oriented) | file
  id: {pdb_id}
  # path: my_protein.pdb  # for source: file
  chains: null            # e.g. [A]; null keeps all chains
  mutations: []           # e.g. ["A:L99A"]
  ph: 7.0                 # decides protonation states (PROPKA); every unusual one is reported
  # protonation: {{"A:35": GLH}}   # overrides
  gaps: stop              # missing loops: stop | cap | build | charged
  glycans: stop           # sugars in the file: stop | keep (build them) | remove

# ligands:                # SMILES in the protonation state to simulate, and its charge
#   - {{resname: BNZ, smiles: "c1ccccc1", charge: 0}}   # charmm36m also needs cgenff: BNZ.str
#   - {{resname: LIG, smiles: "[*]CC(=O)N...", charge: 0, covalent: "A:25"}}   # bonded to a cysteine

forcefield:
  protein: ff19SB         # ff19SB | ff14SB | ff15ipq | fb15 | charmm36m
  water: opc              # tip3p | opc | opc3 | spce | spceb | tip4pew | tip3pfb | tip4pfb

solvent:
  shape: cubic            # cubic | rectangular | octahedron
  padding_nm: 1.2
  salt: NaCl              # NaCl | KCl
  concentration: 0.15     # mol/L

simulation:
  engines: [gromacs, amber, openmm]
  temperature: 300
  production_ns: 100
  timestep_fs: 2          # 4 uses hydrogen mass repartitioning
"""
