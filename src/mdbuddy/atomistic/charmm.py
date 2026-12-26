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
from .prepare import Complex

FF_URL = "https://mackerell.umaryland.edu/charmm_ff.shtml#gromacs"
OH, HOH = 0.09572, math.radians(104.52)  # CHARMM TIP3P geometry, nm
# our name: the names that releases of the CHARMM port use for the same ion
IONS = {"NA": ("SOD", "NA"), "K": ("POT", "K"), "CL": ("CLA", "CL"), "MG": ("MG",), "CA": ("CAL", "CA"), "ZN": ("ZN2", "ZN")}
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


def _termini(cmd: list, work: Path, chains: int) -> str:
    """The answers to pdb2gmx's questions about chain ends: no patch for caps, the usual one (the first) otherwise.

    The menus depend on the residues and the release of the force field, so ask, read the menu, answer, repeat."""
    import subprocess
    answers = ["0"] * (2 * chains)  # always enough: pdb2gmx waits for ever when its input runs out
    for _ in range(chains + 1):  # an answer that does not fit stops pdb2gmx before it shows the next chain
        p = subprocess.run([tools.gmx(), *map(str, cmd)], cwd=work, input="".join(a + "\n" for a in answers), text=True,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=300)
        before = list(answers)
        menus = re.findall(r"Select (?:start|end) terminus type for (\S+?)-?\d+\n((?:\s*\d+: .*\n)+)", p.stdout)
        for i, (residue, menu) in enumerate(menus[:len(answers)]):
            options = {name.strip(): n for n, name in re.findall(r"(\d+): (.*)", menu)}
            answers[i] = options.get("None", "0") if residue in ("ACE", "NME") else "0"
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


def build(spec, cx: Complex, bonds: list, table: list[dict], work: Path, lock, entry, log=print) -> dict:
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
            lines.append(replace(a, resname=CHARMM_NAMES.get(a.resname, a.resname).replace("CYS2", "CYS"), name=name,
                                 chain="ABCDEFGHIJKLMNOPQRSTUVWXYZ"[c % 26], resid=number, icode="").to_pdb_line(len(lines) + 1))
        lines.append("TER")
    for a in cx.ions:
        number += 1
        residue, atoms = next(((n, residue_atoms(source, n)) for n in IONS[a.resname] if residue_atoms(source, n)), (None, []))
        if not residue:
            raise CharmmError(f"{source.name} has no {a.resname} ion; list {a.resname} under structure.remove")
        lines.append(replace(a, resname=residue, name=atoms[0], chain="Z", resid=number).to_pdb_line(len(lines)))
    if cx.waters:
        # the port's own name for a water and for its oxygen: pdb2gmx places the hydrogens from that entry,
        # and a release that calls the oxygen something else would otherwise leave the molecule incomplete
        water, atoms = next(((n, residue_atoms(source, n)) for n in ("HOH", "TIP3", "SOL") if residue_atoms(source, n)),
                            (None, []))
        if not water:
            raise CharmmError(f"{source.name} has no water residue (HOH, TIP3 or SOL), so the crystal waters of the "
                              "structure cannot be kept. Leave them out with structure.keep_waters: false")
        for a in cx.waters:
            number += 1
            lines.append(replace(a, resname=water, name=atoms[0], chain="Z", resid=number % 10000).to_pdb_line(len(lines)))
    (work / "polymer.pdb").write_text("\n".join(lines + ["END"]) + "\n")
    cmd = ["pdb2gmx", "-f", "polymer.pdb", "-ff", ff, "-water", spec.ff["water"], "-ignh", "-o", "dry.gro", "-p", "topol.top",
           "-i", "posre.itp"]
    text = _gmx(cmd + ["-ter"], work, "pdb2gmx", lock, entry, stdin=_termini(cmd + ["-ter"], work, len(cx.segments))) if capped else \
        _gmx(cmd, work, "pdb2gmx", lock, entry)
    linked = len(re.findall(r"^Linking CYS-\d+ SG", text, re.M))
    if linked != len(bonds):
        raise CharmmError(f"pdb2gmx made {linked} disulfide bonds, but {len(bonds)} were expected; see {work / 'pdb2gmx.log'}")
    (work / "ions.mdp").write_text("integrator = steep\nnsteps = 0\nrcoulomb = 1.2\nrvdw = 1.2\n")
    membrane = _membrane(spec, work, source, lock, entry, log) if spec.is_membrane else {}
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
              "-nn", anions, "-seed", spec.seed, "-rmin", 0.5], work, "genion", lock, entry, stdin="SOL\n")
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
              "lipid_atoms": membrane.get("lipid_atoms", 0), "repartition_masses": spec.sim["timestep_fs"] == 4}
    run_script("charmm_convert.py", config, work, ("parmed",), lock, entry)
    ions = {"solute_charge": q, "waters": waters - cations - anions, SALTS[spec.solvent["salt"]][0]: cations,
            SALTS[spec.solvent["salt"]][1]: anions, "salt": cations + anions}
    return {"ions": ions, "forcefield": {"folder": str(source), "sha256": sha256(source / "ffbonded.itp")},
            **{k: v for k, v in membrane.items() if k not in ("solute_atoms", "lipid_atoms")},
            **json.loads((work / "convert_result.json").read_text())}


def _membrane(spec, work: Path, source: Path, lock, entry, log) -> dict:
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
    # gmx genion wants one continuous block of water, so the crystal waters pdb2gmx put next to the protein
    # move to the end, where the packed water is. They stay in the system and keep their place next to it.
    crystal = sum(int(l.split()[1]) for l in (work / "topol.top").read_text().split("[ molecules ]")[1].splitlines()
                  if l.split()[:1] == ["SOL"])
    solute = molecules[0][1]
    if crystal:
        molecules[0] = ("solute", solute[:-3 * crystal])
    water = [("SOL", solute[-3 * crystal:][3 * i:3 * i + 3]) for i in range(crystal)] + _molecules(work / "packed_water.pdb")
    _write_gro(work, molecules, water, packed["box_A"], gro_water=crystal)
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
                                     "steps": 500}, work, ("openmm", "scipy"), lock, entry)
    for line in (work / "relax_membrane.log").read_text().splitlines():
        if line.startswith("energy") or "closer than" in line:
            log(f"    {line}")
    atoms = sum(len(m[1]) for m in molecules)
    return {**checked, "box_A": packed["box_A"], "solute_atoms": atoms - checked["lipid_atoms"],
            "lipid_atoms": checked["lipid_atoms"]}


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


def _write_gro(work: Path, molecules: list, water: list, box_A: list, gro_water: int = 0) -> None:
    """The coordinates of the whole system, in the order the topology lists its molecules.

    ``gro_water`` says how many of the water molecules come from pdb2gmx (in gro format, from the structure)
    rather than from the packing (in PDB format).
    """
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
    for n, (_, lines) in enumerate(water):  # the port calls it SOL, with the atom names of its own tip3p.itp
        residue += 1
        for line, name in zip(lines, ("OW", "HW1", "HW2")):
            point = ([float(line[20 + 8 * k:28 + 8 * k]) for k in range(3)] if n < gro_water
                     else [float(line[30 + 8 * k:38 + 8 * k]) / 10 for k in range(3)])
            row("SOL", name, point)
    box = [b / 10 for b in box_A]
    (work / "system.gro").write_text(f"{work.parent.name}\n{len(rows)}\n" + "\n".join(rows)
                                     + f"\n{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}\n")


def _write_top(work: Path, counts: list, n_water: int) -> None:
    """The protein topology from pdb2gmx, with the lipids, the water and the ions of the port added."""
    text = (work / "topol.top").read_text()
    water_include = re.search(r'(?m)^#include ".*?(?:tip3p|spc)\S*\.itp"\n', text)
    if not water_include:
        raise CharmmError(f"{work / 'topol.top'} has no water include, so the lipids cannot be added to it")
    includes = "".join(f'#include "{name}.itp"\n' for name, _ in counts if f'"{name}.itp"' not in text)
    text = text[:water_include.start()] + includes + text[water_include.start():]
    body, molecules = text.split("[ molecules ]")
    # pdb2gmx's rows for the protein and any ions of the structure stay, in the order the coordinates have
    # them; its water joins the water of the packing in one block at the end
    rows = [l for l in molecules.splitlines() if l.strip() and not l.strip().startswith(";")]
    rows = [l for l in rows if l.split()[:1] != ["SOL"]]
    rows += [f"{name:<16} {n}" for name, n in counts] + [f"{'SOL':<16} {n_water}"]
    (work / "topol.top").write_text(body + "[ molecules ]\n; Compound        #mols\n" + "\n".join(rows) + "\n")


def _solute_atoms(gro: Path) -> int:
    lines = gro.read_text().splitlines()[2:-1]
    return next((i for i, l in enumerate(lines) if l[5:10].strip() in ("SOL", "HOH")), len(lines))
