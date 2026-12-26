"""Topology with an AMBER force field: tleap for the parameters, ParmEd for GROMACS.

tleap runs twice. The first run adds water (or takes the packed membrane), the second one builds the final
system after some water molecules were replaced by ions.
"""

from __future__ import annotations

import json
import re
import shutil
from dataclasses import replace
from pathlib import Path

from ..provenance import CommandError
from . import tools
from .chemistry import PHOSPHO, key
from .prepare import NUCLEOTIDES, Complex
from .spec import DNA_FF, PROTEIN_FF, RNA_FF, SALTS, WATERS

SCRIPTS = Path(__file__).parent / "scripts"
HEAD_RESIDUES = {"PC", "PE", "PGR", "PH-", "PS"}  # Lipid21 splits a lipid into head and tail residues
MEMBRANE_RESIDUES = HEAD_RESIDUES | {"CHL", "AR", "DHA", "LAL", "MY", "OL", "PA", "ST"}


class AmberError(RuntimeError):
    pass


def script(name: str, work: Path) -> str:
    """Copy one of our scripts into the build, so that the step can be repeated by hand."""
    shutil.copyfile(SCRIPTS / name, work / name)
    return name


def run_error(log: Path) -> str:
    """The message a script of ours printed before it stopped."""
    found = re.findall(r"^[A-Z]+ ERROR: ((?:.*)(?:\n(?!\$|Traceback).*)*)", log.read_text(), re.M)
    return found[-1].strip() if found else ""


def run_script(name: str, config: dict, work: Path, modules: tuple, lock, entry) -> None:
    script(name, work)
    cfg = Path(name).stem + ".json"
    (work / cfg).write_text(json.dumps(config, indent=1) + "\n")
    log = Path(name).stem + ".log"
    try:
        lock.run(entry, [tools.python_with(*modules), name, cfg], cwd=work, log_name=log, env=tools.environment())
    except CommandError as exc:
        raise AmberError(run_error(work / log) or str(exc)) from exc


def tleap(lines: list[str], name: str, work: Path, lock, entry) -> str:
    """Run tleap and stop on anything that means a wrong or incomplete topology."""
    (work / f"{name}.in").write_text("\n".join(lines + ["quit"]) + "\n")
    for old in re.findall(r"^saveamberparm \S+ (\S+) (\S+)", "\n".join(lines), re.M):
        for f in old:
            (work / f).unlink(missing_ok=True)
    log = work / f"{name}.log"
    try:
        lock.run(entry, [tools.need("tleap"), "-f", f"{name}.in"], cwd=work, log_name=log.name, env=tools.environment())
    except CommandError:
        pass  # explained below
    (work / "leap.log").unlink(missing_ok=True)
    text = log.read_text()
    problems = re.findall(r"^(?:FATAL|/\S+: (?:Fatal )?Error).*(?:\n.+)?|^.*(?:does not have a type|Could not find (?:bond|angle|"
                          r"vdW)|No torsion terms for|Unknown residue|Created a new atom named).*", text, re.M)
    missing = [f for _, *fs in re.findall(r"^(saveamberparm) \S+ (\S+) (\S+)", "\n".join(lines), re.M) for f in fs
               if not (work / f).is_file()]
    if problems or missing:
        raise AmberError(f"tleap could not build the topology:\n  " + "\n  ".join(dict.fromkeys(p.strip() for p in problems[:12]))
                         + f"\nfull log: {log}")
    return text


def numbered(cx: Complex) -> tuple[list[list], list[dict]]:
    """The segments with residues numbered from 1, as tleap will do, and the table back to the original numbers."""
    segments, table, n = [], [], 0
    for seg in cx.segments:
        out, last = [], None
        for a in seg:
            k = (key(a), a.resname)
            if k != last:
                n += 1
                table.append({"new": n, "chain": a.chain, "resid": a.resid, "icode": a.icode, "resname": a.resname})
                last = k
            out.append(replace(a, resid=n, icode="", chain=" "))
        segments.append(out)
    for l in cx.ligands:
        n += 1
        table.append({"new": n, "chain": l[0].chain, "resid": l[0].resid, "icode": l[0].icode, "resname": l[0].resname})
    for a in cx.ions:
        n += 1
        table.append({"new": n, "chain": a.chain, "resid": a.resid, "icode": a.icode, "resname": a.resname})
    return segments, table


def _pdb(path: Path, groups: list[list]) -> None:
    lines = []
    for g in groups:
        lines += [a.to_pdb_line(len(lines) + 1 + i) for i, a in enumerate(g)] + ["TER"]
    path.write_text("\n".join(lines + ["END"]) + "\n")


def ligand_parameters(spec, cx: Complex, work: Path, lock, entry) -> list[dict]:
    out = []
    for lig in spec.ligands:
        name = lig["resname"]
        copies = [l for l in cx.ligands if l[0].resname.upper() == name]
        folder = work / name
        folder.mkdir(parents=True, exist_ok=True)
        files = []
        for i, atoms in enumerate(copies, 1):
            files.append(f"{name}_{i}.pdb")
            lines = [replace(a, record="HETATM").to_pdb_line(n) for n, a in enumerate(atoms, 1)]
            (folder / files[-1]).write_text("\n".join(lines + ["END"]) + "\n")
        run_script("ligand.py", {"resname": name, "smiles": lig["smiles"], "charge": lig["charge"],
                                 "forcefield": spec.ff["ligand"], "copies": files}, folder, ("rdkit",), lock, entry)
        out.append(json.loads((folder / f"{name}_result.json").read_text()))
    return out


def header(spec, cx: Complex) -> list[str]:
    ff, names = spec.ff, {a.resname for a in cx.polymer}
    info = PROTEIN_FF[ff["protein"]]
    lines = [f"source {info['leaprc']}"]
    if names & set(PHOSPHO):
        if not info["phos"]:
            raise AmberError(f"{ff['protein']} has no parameters for phosphorylated residues; use ff19SB or ff14SB")
        lines.append(f"source {info['phos']}")
    if names & {"DA", "DC", "DG", "DT"}:
        lines.append(f"source {DNA_FF[ff['dna']]}")
    if names & {"A", "C", "G", "U"}:
        lines.append(f"source {RNA_FF[ff['rna']]}")
    if spec.ligands:
        lines.append(f"source leaprc.{ff['ligand']}")
    if spec.is_membrane:
        lines.append("source leaprc.lipid21")
    lines.append(f"source {WATERS[ff['water']]['leaprc']}")
    return lines


def solute_lines(cx: Complex, bonds: list, table: list[dict], work: Path, ligands: Path) -> tuple[list[str], list[str]]:
    """tleap commands that load the solute, and the names of its units in order."""
    segments, _ = numbered(cx)
    _pdb(work / "polymer.pdb", segments)
    lines, units = ["polymer = loadpdb polymer.pdb"], ["polymer"]
    number = {(r["chain"], r["resid"], r["icode"]): r["new"] for r in reversed(table) if r["resname"] not in ("ACE", "NME")}
    for a, b in bonds:
        lines.append(f"bond polymer.{number[a]}.SG polymer.{number[b]}.SG")
    counts: dict[str, int] = {}
    for l in cx.ligands:
        name = l[0].resname.upper()
        counts[name] = counts.get(name, 0) + 1
        folder = f"../{ligands.name}/{name}"
        if counts[name] == 1:
            lines.insert(0, f"loadamberparams {folder}/{name}.frcmod")
        unit = f"L{len(units)}"
        lines.append(f"{unit} = loadmol2 {folder}/{name}_{counts[name]}.mol2")
        units.append(unit)
    if cx.ions:
        _pdb(work / "ions.pdb", [[replace(a, record="ATOM", chain=" ", resid=i)] for i, a in enumerate(cx.ions, 1)])
        lines.append("ions = loadpdb ions.pdb")
        units.append("ions")
    return lines, units


def pack(spec, work: Path, solute_pdb: str, lock, entry, charmm: bool = False) -> None:
    """Pack lipids and water around the solute with packmol-memgen; the solute stays where it is.

    ``solute_pdb`` already has its hydrogens, so that the packing knows the volume the solute takes.
    With ``charmm`` the lipids and water come out with CHARMM names, one residue per lipid.
    """
    m, leaflets = spec.membrane, spec.leaflets
    part = lambda comp, f: ":".join(f(n, v) for n, v in comp.items())
    # packmol-memgen wants the lower leaflet first, and whole numbers as ratios
    ratio = lambda n, v: str(int(round(v * 100)))
    both = [leaflets["lower"], leaflets["upper"]]
    cmd = [tools.need("packmol-memgen"), "--pdb", solute_pdb, "--preoriented", "--notprotonate", "--keepligs", "--nocounter",
           "--lipids", "//".join(part(c, lambda n, v: n) for c in both), "--ratio", "//".join(part(c, ratio) for c in both),
           "--dist", f"{m['padding_nm'] * 10:g}", "--dist_wat", f"{m['water_nm'] * 10:g}", "--ffwat", spec.ff["water"].replace(
               "tip3pfb", "fb3").replace("tip4pfb", "fb3"), "--nloop", "20", "--nloop_all", str(m["packing_loops"]),
           "--noprogress", "--overwrite", "-o", "packed.pdb", "--log", "packmol-memgen.log"]
    if charmm:
        cmd.append("--charmm")
    try:
        lock.run(entry, cmd, cwd=work, log_name="packmol-memgen.out", env=tools.environment())
    except CommandError as exc:
        raise AmberError(f"packmol-memgen failed: {exc}") from exc


def pack_membrane(spec, cx: Complex, bonds: list, table: list[dict], work: Path, ligands: Path, lock, entry) -> dict:
    lines, units = solute_lines(cx, bonds, table, work, ligands)
    tleap(header(spec, cx) + lines + [f"solute = combine {{ {' '.join(units)} }}", "savepdb solute solute_h.pdb",
                                      "saveamberparm solute solute.prmtop solute.rst7"], "solute", work, lock, entry)
    pack(spec, work, "solute_h.pdb", lock, entry)
    packed = split_packed(work, MEMBRANE_RESIDUES, "WAT")
    # lipids that the packing threaded through a ring, or turned into mirror images, are taken out before
    # anything is built from them
    run_script("check_lipids.py", {"lipids": "packed_lipids.pdb", "solute": "solute_h.pdb", "output": "lipids.pdb",
                                   "water": "packed_water.pdb", "water_output": "kept_water.pdb",
                                   "heads": sorted(HEAD_RESIDUES)}, work, ("scipy", "numpy"), lock, entry)
    (work / "kept_water.pdb").replace(work / "packed_water.pdb")
    return {**packed, **json.loads((work / "check_lipids_result.json").read_text())}


def split_packed(work: Path, lipid_residues: set, water: str) -> dict:
    """Separate lipids and water of the packed system, and find the box."""
    packed = work / "packed.pdb"
    if not packed.is_file():
        raise AmberError(f"packmol-memgen wrote no system; see {work / 'packmol-memgen.log'}")
    lipid_lines, water_lines, xyz = [], [], []
    current = None
    for line in packed.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            name = line[17:21].strip()  # 21 for a four-letter name such as CHARMM's POPC
            current = lipid_lines if name in lipid_residues else water_lines if name == water else None
            if current is not None:
                current.append(line)
                xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
        elif line.startswith("TER") and current:
            current.append("TER")
    if not lipid_lines:
        raise AmberError(f"no lipids in {packed}")
    (work / "packed_lipids.pdb").write_text("\n".join(lipid_lines + ["END"]) + "\n")
    (work / "packed_water.pdb").write_text("\n".join(water_lines + ["END"]) + "\n")
    m = re.search(r"x_len\s*=\s*([\d.]+)", (work / "packmol-memgen.log").read_text())
    side = float(m.group(1)) if m else max(p[0] for p in xyz) - min(p[0] for p in xyz)
    z = [p[2] for p in xyz]
    return {"box_A": [round(side + 1.0, 3), round(side + 1.0, 3), round(max(z) - min(z) + 1.0, 3)],
            "lipid_atoms": sum(l != "TER" for l in lipid_lines)}


def solvate(spec, cx: Complex, bonds: list, table: list[dict], work: Path, ligands: Path, packed: dict, lock, entry) -> dict:
    """First tleap run: solute, crystal water and new water (or the packed membrane)."""
    lines, units = solute_lines(cx, bonds, table, work, ligands)
    box = []
    if packed:
        lines.append("lipids = loadpdb lipids.pdb")
        units.append("lipids")
    if cx.waters:
        _pdb(work / "crystal_water.pdb", [[replace(a, record="ATOM", resname="WAT", chain=" ", resid=i % 10000)]
                                          for i, a in enumerate(cx.waters, 1)])
        lines.append("crystal = loadpdb crystal_water.pdb")
        units.append("crystal")
    if packed:
        lines.append("water = loadpdb packed_water.pdb")
        units.append("water")
    lines.append(f"system = combine {{ {' '.join(units)} }}")
    if packed:
        box.append("set system box { " + " ".join(f"{b}" for b in packed["box_A"]) + " }")
    else:
        pad, water = f"{spec.solvent['padding_nm'] * 10:g}", WATERS[spec.ff["water"]]["box"]
        shape = spec.solvent["shape"]
        box.append({"cubic": f"solvatebox system {water} {pad} iso", "rectangular": f"solvatebox system {water} {pad}",
                    "octahedron": f"solvateoct system {water} {pad}"}[shape])
    tleap(header(spec, cx) + lines + box + ["saveamberparm system solvated.prmtop solvated.rst7"], "solvate", work, lock, entry)
    relaxed = None
    if packed:
        # the lipids and water are pushed apart here, in the frame of this topology: tleap moves a system to the
        # middle of the box it is given, so coordinates written back into the packed files would be moved twice
        relaxed = "relaxed.npz"
        run_script("relax_membrane.py", {"prmtop": "solvated.prmtop", "rst7": "solvated.rst7", "output": relaxed,
                                         "free_residues": sorted(MEMBRANE_RESIDUES | {"WAT"}), "steps": 400, "rounds": 8},
                   work, ("openmm", "scipy"), lock, entry)
    cation, anion = SALTS[spec.solvent["salt"]]
    config = {"prmtop": "solvated.prmtop", "rst7": "solvated.rst7", "coordinates": relaxed, "seed": spec.seed,
              "cation": cation, "anion": anion, "concentration": spec.solvent["concentration"],
              "crystal_waters": len(cx.waters)}
    run_script("place_ions.py", config, work, ("parmed", "scipy"), lock, entry)
    ions = json.loads((work / "ions_result.json").read_text())

    # second run: the same solute, then ions and the water that is left
    lines, units = solute_lines(cx, bonds, table, work, ligands)
    if packed:
        lines.append("lipids = loadpdb lipids.pdb")
        units.append("lipids")
    if ions["salt"]:
        lines.append("salt = loadpdb salt.pdb")
        units.append("salt")
    lines += ["water = loadpdb water.pdb", f"system = combine {{ {' '.join(units + ['water'])} }}", "set system box { 100 100 100 }",
              "saveamberparm system final.prmtop final.rst7"]
    tleap(header(spec, cx) + lines, "final", work, lock, entry)
    n_lipid = packed["lipid_atoms"] if packed else 0
    names = sorted({a.resname for a in cx.polymer})
    # tleap renames the ends of nucleic acids
    names += [n + e for n in names if n in NUCLEOTIDES for e in ("5", "3", "N")]
    run_script("convert.py", {"prmtop": "final.prmtop", "rst7": "final.rst7", "coordinates": "coordinates.npz",
                              "engines": spec.engines, "repartition_masses": spec.sim["timestep_fs"] == 4,
                              "solute_atoms": ions["solute_atoms"] - n_lipid, "lipid_atoms": n_lipid,
                              "polymer_residues": names}, work, ("parmed",), lock, entry)
    return {"ions": ions, **json.loads((work / "convert_result.json").read_text())}
