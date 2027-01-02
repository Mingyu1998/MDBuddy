"""Topology with CHARMM36m: pdb2gmx builds it in GROMACS, ParmEd translates it for AMBER.

OpenMM reads the GROMACS topology directly.
"""

from __future__ import annotations

import json
import math
import os
import re
import shutil
from dataclasses import replace
from pathlib import Path

from ..provenance import CommandError, sha256
from ..tools import ToolError
from . import tools
from .amber import run_script
from .chemistry import CHARMM_NAMES
from .prepare import NUCLEOTIDES, Complex

FF_URL = "https://mackerell.umaryland.edu/charmm_ff.shtml#gromacs"
OH, HOH = 0.09572, math.radians(104.52)  # CHARMM TIP3P geometry, nm
# our name: the names that releases of the CHARMM port use for the same ion
IONS = {"NA": ("SOD", "NA"), "K": ("POT", "K"), "CL": ("CLA", "CL"), "MG": ("MG",), "CA": ("CAL", "CA"), "ZN": ("ZN2", "ZN")}
# atom names of nucleic acids in PDB files: those of the port
NUCLEIC_NAMES = {"OP1": "O1P", "OP2": "O2P", "C7": "C5M"}
SALT = {"Na+": "NA", "K+": "K", "Cl-": "CL"}


class CharmmError(RuntimeError):
    pass


def find_forcefield(spec) -> Path:
    """The charmm36*.ff folder: from the spec, MDBUDDY_CHARMM, or GROMACS' own search path."""
    given = spec.ff["charmm_dir"] or os.environ.get("MDBUDDY_CHARMM")
    if given:
        path = spec.resolve_path(given)
        found = [path] if (path / "forcefield.itp").is_file() else sorted(path.glob("charmm36*.ff"))
        if not found:
            raise CharmmError(f"forcefield.charmm_dir: no charmm36*.ff folder in {path}")
        return found[-1]
    gmx = tools.gmx()
    places = [Path(p) for p in os.environ.get("GMXLIB", "").split(os.pathsep) if p]
    if gmx:
        places.append(Path(gmx).resolve().parent.parent / "share" / "gromacs" / "top")
    found = [f for p in places for f in sorted(p.glob("charmm36*.ff"))]
    if not found:
        raise CharmmError(f"CHARMM36m does not come with GROMACS. Download the GROMACS port from {FF_URL}, unpack it and "
                          "set forcefield.charmm_dir (or MDBUDDY_CHARMM) to the charmm36-....ff folder")
    return found[-1]


def residue_atoms(ff_dir: Path, name: str) -> list[str]:
    """Atom names of a residue in the rtp files of the port, [] if it is not there."""
    for rtp in sorted(ff_dir.glob("*.rtp")):
        m = re.search(rf"^\[ {re.escape(name)} \].*?\[ atoms \]\n(.*?)(?=^\s*\[)", rtp.read_text(), re.M | re.S)
        if m:
            return [l.split()[0] for l in m.group(1).splitlines() if l.split() and not l.strip().startswith(";")]
    return []


def _cap_names(ff_dir: Path) -> dict[tuple, str]:
    """PDBFixer's atom names of the caps -> the port's. The residues next to a cap look for its atoms C and N."""
    ace, nme = residue_atoms(ff_dir, "ACE"), residue_atoms(ff_dir, "NME")
    if "C" not in ace or "N" not in nme:
        raise CharmmError(f"the ACE and NME caps in {ff_dir.name} do not work: their atoms have other names than the rest of the "
                          "force field expects (known for the July 2020 release). Use another release of the CHARMM36 port, "
                          "or charged ends (structure.termini: charged, structure.gaps: charged)")
    methyl = "CH3" if "CH3" in nme else "C"
    return {("NME", "C"): methyl, ("NME", "CH3"): methyl}


def _ion_molecule(ff_dir: Path, ion: str) -> str:
    text = (ff_dir / "ions.itp").read_text()
    found = re.findall(r"\[ moleculetype \]\n(?:\s*;.*\n)*\s*(\S+)", text)
    return next((n for n in IONS[ion] if n in found), IONS[ion][-1])


def _gmx(args: list, work: Path, name: str, lock, entry, stdin: str = "") -> str:
    gmx = tools.gmx()
    if not gmx:
        raise ToolError("CHARMM36m systems are built with GROMACS, which was not found")
    # through the shell only when gmx asks a question, so that the recorded command can be repeated
    cmd = [gmx, *map(str, args)]
    if stdin:
        import shlex
        cmd = ["bash", "-c", f"printf {shlex.quote(stdin.replace(chr(10), chr(92) + 'n'))} | {shlex.join(cmd)}"]
    try:
        lock.run(entry, cmd, cwd=work, log_name=f"{name}.log")
    except CommandError as exc:
        if "Encountered a second line of parameters for dihedral" in (work / f"{name}.log").read_text():
            raise CharmmError("this copy of the CHARMM36 force field has the same dihedral line twice, which GROMACS would count "
                              f"twice (see {work / (name + '.log')}). It is not an original release: download it again from {FF_URL}") from exc
        m = re.search(r"^Fatal error:\n(.*?)(?=\n\s*\n)", (work / f"{name}.log").read_text(), re.M | re.S)
        raise CharmmError(f"gmx {args[0]} failed: {m.group(1).strip() if m else exc}\nfull log: {work / (name + '.log')}") from exc
    return (work / f"{name}.log").read_text()


def _terminus(side: str, residue: str, options: dict[str, str]) -> str:
    """The number of the usual end group in a menu of pdb2gmx: none for a cap, charged for a protein, a hydroxyl for
    a nucleic acid.

    The first entry is not always right: the ports since 2021 offer a methionine the methyl group of a sugar first."""
    if residue in ("ACE", "NME"):
        wanted = ("None",)
    elif residue in NUCLEOTIDES or residue in ("ADE", "CYT", "GUA", "THY", "URA"):
        wanted = ("5TER",) if side == "start" else ("3TER",)
    else:
        wanted = (f"{residue}-NH3+", f"{residue}-NH2+", "NH3+") if side == "start" else ("COO-",)
    return next((options[w] for w in wanted if w in options), "0")


def _termini(cmd: list, work: Path, chains: int) -> str:
    """The answers to pdb2gmx's questions about chain ends.

    The menus depend on the residues and the release of the force field, so ask, read the menu, answer, repeat."""
    import subprocess
    answers = ["0"] * (2 * chains)  # always enough: pdb2gmx waits for ever when its input runs out
    for _ in range(chains + 1):  # an answer that does not fit stops pdb2gmx before it shows the next chain
        p = subprocess.run([tools.gmx(), *map(str, cmd)], cwd=work, input="".join(a + "\n" for a in answers), text=True,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=300)
        before = list(answers)
        menus = re.findall(r"Select (start|end) terminus type for (\S+?)-?\d+\n((?:\s*\d+: .*\n)+)", p.stdout)
        for i, (side, residue, menu) in enumerate(menus[:len(answers)]):
            answers[i] = _terminus(side, residue, {name.strip(): n for n, name in re.findall(r"(\d+): (.*)", menu)})
        if answers == before:
            break
    for f in work.glob("#*#"):
        f.unlink()
    return "".join(a + "\n" for a in answers)


def fix_water(gro: Path) -> int:
    """Give every water the TIP3P geometry. GROMACS' water box was made with SPC (O-H 0.1 nm, not 0.0957)."""
    lines = gro.read_text().splitlines()
    n, i = 0, 2
    end = 2 + int(lines[1])
    # a gro column is five characters wider than its number of decimals
    xyz = lambda l: [float(l[20:28]), float(l[28:36]), float(l[36:44])]
    while i < end:
        if lines[i][5:10].strip() in ("SOL", "HOH") and lines[i][10:15].strip() == "OW":
            o, h1, h2 = xyz(lines[i]), xyz(lines[i + 1]), xyz(lines[i + 2])
            u, v = ([(a - b) / math.dist(h, o) for a, b in zip(h, o)] for h in (h1, h2))
            mid, across = [a + b for a, b in zip(u, v)], [a - b for a, b in zip(u, v)]
            lm, la = math.dist(mid, (0, 0, 0)), math.dist(across, (0, 0, 0))
            for k, sign in ((1, 1), (2, -1)):
                p = [c + OH * (math.cos(HOH / 2) * m / lm + sign * math.sin(HOH / 2) * a / la) for c, m, a in zip(o, mid, across)]
                lines[i + k] = lines[i + k][:20] + "".join(f"{c:11.6f}" for c in p)
            lines[i] = lines[i][:20] + "".join(f"{c:11.6f}" for c in o)
            n, i = n + 1, i + 3
        else:
            lines[i] = lines[i][:20] + "".join(f"{c:11.6f}" for c in xyz(lines[i]))
            i += 1
    gro.write_text("\n".join(lines) + "\n")
    return n


def build(spec, cx: Complex, bonds: list, table: list[dict], work: Path, ligands: Path, lock, entry, log=print) -> dict:
    work.mkdir(parents=True, exist_ok=True)
    source = find_forcefield(spec)
    ff = "charmm36"
    if not (work / f"{ff}.ff").exists():
        shutil.copytree(source, work / f"{ff}.ff")
    lines = []
    number = 0
    capped = any(seg[0].resname == "ACE" or seg[-1].resname == "NME" for seg in cx.segments)
    rename = {("ILE", "CD1"): "CD", **(_cap_names(source) if capped else {})}
    for c, seg in enumerate(cx.segments):
        last = None
        for a in seg:
            k = (a.chain, a.resid, a.icode, a.resname)
            number += k != last
            last = k
            name = rename.get((a.resname, a.name), a.name)
            if a.resname in NUCLEOTIDES:
                name = NUCLEIC_NAMES.get(name, name)
            lines.append(replace(a, resname=CHARMM_NAMES.get(a.resname, a.resname).replace("CYS2", "CYS"), name=name,
                                 chain="ABCDEFGHIJKLMNOPQRSTUVWXYZ"[c % 26], resid=number, icode="").to_pdb_line(len(lines) + 1))
        lines.append("TER")
    for a in cx.ions:
        number += 1
        residue, atoms = next(((n, residue_atoms(source, n)) for n in IONS[a.resname] if residue_atoms(source, n)), (None, []))
        if not residue:
            raise CharmmError(f"{source.name} has no {a.resname} ion; list {a.resname} under structure.remove")
        lines.append(replace(a, resname=residue, name=atoms[0], chain="Z", resid=number).to_pdb_line(len(lines)))
    # pdb2gmx does not get the ligands, which it does not know, nor the crystal waters: which atom names a release
    # of the port expects for water differs between releases, and it then stops on an incomplete molecule.
    (work / "polymer.pdb").write_text("\n".join(lines + ["END"]) + "\n")
    cmd = ["pdb2gmx", "-f", "polymer.pdb", "-ff", ff, "-water", spec.ff["water"], "-ignh", "-o", "dry.gro", "-p", "topol.top",
           "-i", "posre.itp", "-ter"]
    text = _gmx(cmd, work, "pdb2gmx", lock, entry, stdin=_termini(cmd, work, len(cx.segments)))
    linked = len(re.findall(r"^Linking CYS-\d+ SG", text, re.M))
    if linked != len(bonds):
        raise CharmmError(f"pdb2gmx made {linked} disulfide bonds, but {len(bonds)} were expected; see {work / 'pdb2gmx.log'}")
    # a membrane build puts the crystal waters with the water of the packing
    waters = [] if spec.is_membrane else cx.waters
    if cx.ligands or waters:
        _add_molecules(cx.ligands, waters, work, ligands, number)
    (work / "ions.mdp").write_text("integrator = steep\nnsteps = 0\nrcoulomb = 1.2\nrvdw = 1.2\n")
    membrane = _membrane(spec, work, source, cx.waters, lock, entry, log) if spec.is_membrane else {}
    if not membrane:
        shape = {"cubic": "cubic", "rectangular": "triclinic", "octahedron": "octahedron"}[spec.solvent["shape"]]
        _gmx(["editconf", "-f", "dry.gro", "-o", "box.gro", "-bt", shape, "-d", spec.solvent["padding_nm"], "-c"], work,
             "editconf", lock, entry)
        _gmx(["solvate", "-cp", "box.gro", "-cs", "spc216.gro", "-p", "topol.top", "-o", "solvated.gro"], work, "solvate",
             lock, entry)
    assembled = "system.gro" if membrane else "solvated.gro"
    text = _gmx(["grompp", "-f", "ions.mdp", "-c", assembled, "-p", "topol.top", "-o", "ions.tpr", "-po", "ions.mdout.mdp",
                 "-maxwarn", 1], work, "ions_grompp", lock, entry)
    waters = sum(int(n) for n in re.findall(r"^SOL\s+(\d+)", (work / "topol.top").read_text(), re.M))
    m = re.search(r"non-zero total charge: (-?[\d.]+)", text)
    q = int(round(float(m.group(1)))) if m else 0
    n0 = spec.solvent["concentration"] * waters / 55.5  # the same rule as in place_ions.py
    cations = int(round(max(n0 - q / 2, 0)))
    anions = cations + q
    if anions < 0:
        cations, anions = -q, 0
    from .spec import SALTS
    pname, nname = (_ion_molecule(source, SALT[s]) for s in SALTS[spec.solvent["salt"]])
    if cations + anions:
        _gmx(["genion", "-s", "ions.tpr", "-o", "system.gro", "-p", "topol.top", "-pname", pname, "-nname", nname, "-np", cations,
              "-nn", anions, "-seed", spec.run_seed, "-rmin", 0.5], work, "genion", lock, entry, stdin="SOL\n")
    elif not membrane:
        shutil.copyfile(work / "solvated.gro", work / "system.gro")
    # Every water gets the exact geometry of its model. GROMACS keeps water rigid with SETTLE and counts no
    # internal energy for it, while the AMBER file this is translated into has real bonds and angles, so a
    # small deviation would show up there as hundreds of kJ/mol.
    fix_water(work / "system.gro")
    # one file without #include for OpenMM and ParmEd
    _gmx(["grompp", "-f", "ions.mdp", "-c", "system.gro", "-p", "topol.top", "-o", "check.tpr", "-po", "check.mdout.mdp",
          "-pp", "system.top"], work, "preprocess", lock, entry)
    config = {"engines": spec.engines, "solute_atoms": membrane.get("solute_atoms") or _solute_atoms(work / "system.gro"),
              "lipid_atoms": membrane.get("lipid_atoms", 0), "ligand_residues": sorted({l[0].resname.upper() for l in cx.ligands}),
              "repartition_masses": spec.sim["timestep_fs"] == 4}
    run_script("charmm_convert.py", config, work, ("parmed",), lock, entry)
    ions = {"solute_charge": q, "waters": waters - cations - anions, SALTS[spec.solvent["salt"]][0]: cations,
            SALTS[spec.solvent["salt"]][1]: anions, "salt": cations + anions}
    return {"ions": ions, "forcefield": {"folder": str(source), "sha256": sha256(source / "ffbonded.itp")},
            **{k: v for k, v in membrane.items() if k not in ("solute_atoms", "lipid_atoms")},
            **json.loads((work / "convert_result.json").read_text())}


def _add_molecules(ligands: list, waters: list, work: Path, folder: Path, residues: int) -> None:
    """Put the ligands and then the crystal waters behind the protein and the ions of the structure.

    GROMACS numbers molecules of one residue on from the highest number it finds, so ligands in front of the ions
    would get other numbers than those in residues.csv."""
    lines = (work / "dry.gro").read_text().splitlines()
    atoms, box = lines[2:2 + int(lines[1])], lines[-1]
    order, used = [], {}
    row = lambda n, residue, name, xyz: (f"{n % 100000:5d}{residue:<5}{name:>5}{(len(atoms) + 1) % 100000:5d}"
                                         + "".join(f"{c / 10:8.3f}" for c in xyz))
    for n, l in enumerate(ligands, residues + 1):
        name = l[0].resname.upper()
        data = json.loads((folder / name / f"{name}_coordinates.json").read_text())
        copy = used[name] = used.get(name, 0) + 1
        order.append(name)
        for a, p in zip(data["names"], data["copies"][copy - 1]):
            atoms.append(row(n, name, a, p))
    for n, oxygen in enumerate(waters, residues + len(ligands) + 1):
        for line in _water_lines(oxygen):
            atoms.append(row(n, "SOL", line[12:16].strip(), [float(line[30 + 8 * k:38 + 8 * k]) for k in range(3)]))
    (work / "dry.gro").write_text("\n".join([lines[0], str(len(atoms)), *atoms, box]) + "\n")

    for name in used:
        shutil.copyfile(folder / name / f"{name}.itp", work / f"{name}.itp")
    body, molecules = _include((work / "topol.top").read_text(), list(used)).split("[ molecules ]")
    listed = [l for l in molecules.splitlines() if l.strip() and not l.strip().startswith(";")]
    listed += [f"{name:<16} 1" for name in order] + ([f"{'SOL':<16} {len(waters)}"] if waters else [])
    (work / "topol.top").write_text(body + "[ molecules ]\n; Compound        #mols\n" + "\n".join(listed) + "\n")


def _include(text: str, names: list[str]) -> str:
    """Add the topologies of these molecules to the topology from pdb2gmx, before that of the water."""
    water = re.search(r'(?m)^#include ".*?(?:tip3p|spc)\S*\.itp"\n', text)
    if not water:
        raise CharmmError("the topology from pdb2gmx has no water include, so no other molecule can be added to it")
    return (text[:water.start()] + "".join(f'#include "{n}.itp"\n' for n in names if f'"{n}.itp"' not in text)
            + text[water.start():])


def _membrane(spec, work: Path, source: Path, crystal_waters: list, lock, entry, log) -> dict:
    """Pack a CHARMM36 bilayer around the protein and assemble the topology from the port's residues.

    pdb2gmx builds the topology of one copy of each lipid; every copy then uses that moleculetype, which is
    what makes a membrane of thousands of lipids a small topology. The water and the ions come from the port.
    """
    from . import amber
    _gmx(["editconf", "-f", "dry.gro", "-o", "solute_h.pdb"], work, "solute_pdb", lock, entry)
    log("    packing lipids and water around the protein (this takes some minutes)")
    amber.pack(spec, work, "solute_h.pdb", lock, entry, charmm=True)
    names = sorted({n for side in spec.leaflets.values() for n in side})
    packed = amber.split_packed(work, set(names), "TIP3")
    run_script("check_lipids.py", {"lipids": "packed_lipids.pdb", "solute": "solute_h.pdb", "output": "lipids.pdb",
                                   "water": "packed_water.pdb", "water_output": "kept_water.pdb", "heads": names},
               work, ("scipy", "numpy"), lock, entry)
    (work / "kept_water.pdb").replace(work / "packed_water.pdb")
    checked = json.loads((work / "check_lipids_result.json").read_text())
    log(f"    {checked['lipids']} lipids packed; pushing the last overlaps apart")

    molecules, counts = _lipid_topologies(spec, work, lock, entry)
    # gmx genion wants one continuous block of water, so the crystal waters join the packed ones at the end
    water = [("SOL", _water_lines(a)) for a in crystal_waters] + _molecules(work / "packed_water.pdb")
    _write_gro(work, molecules, water, packed["box_A"])
    _write_top(work, counts, len(water))
    # The overlaps the packing left are minimised away. GROMACS' steepest descent gives up at the forces a
    # fresh packing has (it reports an infinite force and stops after a few steps), so OpenMM does this part.
    _gmx(["grompp", "-f", "ions.mdp", "-c", "system.gro", "-p", "topol.top", "-o", "relax.tpr", "-po", "relax.mdout.mdp",
          "-pp", "system.top", "-maxwarn", 1], work, "relax_grompp", lock, entry)
    # The relaxation only has to fix the geometry, and CHARMM's NBFIX corrections make that thirty times
    # slower in OpenMM (they turn the whole Lennard-Jones term into a tabulated custom force). They are left
    # out of the topology the relaxation reads; the files the user gets keep them.
    flat = (work / "system.top").read_text()
    (work / "relax.top").write_text(re.sub(r"(?ms)^\[ nonbond_params \].*?(?=^\[ )", "", flat))
    run_script("relax_membrane.py", {"top": "relax.top", "gro": "system.gro", "gro_out": "system.gro",
                                     "include_dir": str(work), "output": "relaxed.npz", "free_residues": names + ["SOL"],
                                     "steps": 400, "rounds": 8}, work, ("openmm", "scipy"), lock, entry)
    for line in (work / "relax_membrane.log").read_text().splitlines():
        if line.startswith("energy") or "closer than" in line:
            log(f"    {line}")
    atoms = sum(len(m[1]) for m in molecules)
    return {**checked, "box_A": packed["box_A"], "solute_atoms": atoms - checked["lipid_atoms"],
            "lipid_atoms": checked["lipid_atoms"]}


def _water_lines(oxygen) -> list[str]:
    """One water as three PDB lines. Only the oxygen comes from the structure; the hydrogens are placed at the
    geometry of the model, pointing in a fixed direction, and the minimisation then turns the molecule."""
    half = math.radians(104.52 / 2)
    out = []
    for name, (dx, dy) in (("OW", (0.0, 0.0)), ("HW1", (math.cos(half), math.sin(half))),
                           ("HW2", (math.cos(half), -math.sin(half)))):
        out.append(replace(oxygen, record="ATOM", resname="SOL", name=name, chain=" ", icode="",
                           x=oxygen.x + OH * 10 * dx, y=oxygen.y + OH * 10 * dy).to_pdb_line(len(out) + 1))
    return out


def _molecules(path: Path) -> list[tuple[str, list[str]]]:
    """(residue name, atom lines) of every molecule in a PDB written by the packing."""
    out: list[tuple[str, list[str]]] = []
    last = None
    for line in path.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            key = (line[17:21], line[22:27])
            if key != last:
                out.append((line[17:21].strip(), []))
                last = key
            out[-1][1].append(line)
        elif line.startswith(("TER", "END")):
            last = None
    return out


def _lipid_topologies(spec, work: Path, lock, entry) -> tuple[list[tuple[str, list[str]]], list[tuple[str, int]]]:
    """A moleculetype for each kind of lipid, and the molecules in the order the coordinates will have."""
    lipids = _molecules(work / "lipids.pdb")
    order: dict[str, list] = {}
    for name, atom_lines in lipids:
        order.setdefault(name, []).append(atom_lines)
    for name, copies in order.items():
        shapes = {tuple(l[12:16] for l in c) for c in copies}
        if len(shapes) != 1:
            raise CharmmError(f"the packed {name} molecules do not all have the same atoms, so one topology cannot describe them")
        single = work / f"{name}_one.pdb"
        single.write_text("\n".join(copies[0]) + "\nTER\nEND\n")
        _gmx(["pdb2gmx", "-f", single.name, "-ff", "charmm36", "-water", spec.ff["water"], "-o", f"{name}_one.gro",
              "-p", f"{name}_one.top", "-i", f"{name}_posre.itp"], work, f"pdb2gmx_{name}", lock, entry)
        text = (work / f"{name}_one.top").read_text()
        block = re.search(r"(?ms)^\[ moleculetype \].*?(?=^#include|^\[ system \])", text)
        if not block:
            raise CharmmError(f"pdb2gmx wrote no moleculetype for {name}; see {work / ('pdb2gmx_' + name + '.log')}")
        itp = re.sub(r"(?m)^(\s*)\S+(\s+\d+\s*)$", rf"\g<1>{name}\g<2>", block.group(0), count=1)
        # the equilibration holds a lipid by the height of its phosphate, or of a sterol's hydroxyl oxygen
        held = [f[0] for f in (l.split(";")[0].split() for l in
                               re.search(r"(?ms)^\[ atoms \]\n(.*?)(?=^\[)", itp).group(1).splitlines())
                if len(f) > 6 and f[4] in ("P", "O3")]
        itp = itp.rstrip("\n") + "\n\n#ifdef POSRES\n[ position_restraints ]\n" + "".join(
            f"{i:>6} 1 0 0 POSRES_FC_LIPID\n" for i in held) + "#endif\n\n"
        (work / f"{name}.itp").write_text(itp)
        # pdb2gmx puts the atoms of a residue in the order of the force field, not of the file it read, and
        # GROMACS matches coordinates to the topology by position. So every copy is reordered to match.
        rows = (work / f"{name}_one.gro").read_text().splitlines()
        wanted = [l[10:15].strip() for l in rows[2:2 + int(rows[1])]]
        if len(set(wanted)) != len(wanted):
            raise CharmmError(f"{name} has two atoms with the same name, so the copies cannot be reordered")
        for c, atom_lines in enumerate(copies):
            by_name = {l[12:16].strip(): l for l in atom_lines}
            missing = [n for n in wanted if n not in by_name]
            if missing:
                raise CharmmError(f"copy {c + 1} of {name} has no atom {missing[0]}, which its topology needs")
            copies[c][:] = [by_name[n] for n in wanted]
    gro = (work / "dry.gro").read_text().splitlines()
    molecules = [("solute", gro[2:2 + int(gro[1])])] + lipids
    counts = [(name, len(copies)) for name, copies in order.items()]
    return molecules, counts


def _write_gro(work: Path, molecules: list, water: list, box_A: list) -> None:
    """The coordinates of the whole system, in the order the topology lists its molecules."""
    rows: list[str] = []
    residue = 0

    def row(resname: str, name: str, point) -> None:
        rows.append(f"{residue % 100000:5d}{resname:<5}{name:>5}{(len(rows) + 1) % 100000:5d}"
                    f"{point[0]:8.3f}{point[1]:8.3f}{point[2]:8.3f}")

    for name, lines in molecules:
        if name == "solute":  # already in gro format, from pdb2gmx
            for line in lines:
                residue = int(line[:5])
                point = [float(line[20 + 8 * k:28 + 8 * k]) for k in range(3)]
                row(line[5:10].strip(), line[10:15].strip(), point)
            continue
        residue += 1
        for line in lines:
            row(name, line[12:16].strip(), [float(line[30 + 8 * k:38 + 8 * k]) / 10 for k in range(3)])
    for _, lines in water:  # the port calls it SOL, with the atom names of its own tip3p.itp
        residue += 1
        for line, name in zip(lines, ("OW", "HW1", "HW2")):
            row("SOL", name, [float(line[30 + 8 * k:38 + 8 * k]) / 10 for k in range(3)])
    box = [b / 10 for b in box_A]
    (work / "system.gro").write_text(f"{work.parent.name}\n{len(rows)}\n" + "\n".join(rows)
                                     + f"\n{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}\n")


def _write_top(work: Path, counts: list, n_water: int) -> None:
    """The protein topology from pdb2gmx, with the lipids, the water and the ions of the port added."""
    body, molecules = _include((work / "topol.top").read_text(), [name for name, _ in counts]).split("[ molecules ]")
    # pdb2gmx's rows for the protein and any ions of the structure stay, in the order the coordinates have
    # them; its water joins the water of the packing in one block at the end
    rows = [l for l in molecules.splitlines() if l.strip() and not l.strip().startswith(";")]
    rows = [l for l in rows if l.split()[:1] != ["SOL"]]
    rows += [f"{name:<16} {n}" for name, n in counts] + [f"{'SOL':<16} {n_water}"]
    (work / "topol.top").write_text(body + "[ molecules ]\n; Compound        #mols\n" + "\n".join(rows) + "\n")


def _solute_atoms(gro: Path) -> int:
    lines = gro.read_text().splitlines()[2:-1]
    return next((i for i, l in enumerate(lines) if l[5:10].strip() in ("SOL", "HOH")), len(lines))
