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


def build(spec, cx: Complex, bonds: list, table: list[dict], work: Path, lock, entry) -> dict:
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
    for a in cx.waters:
        number += 1
        lines.append(replace(a, resname="HOH", name="O", chain="Z", resid=number % 10000).to_pdb_line(len(lines)))
    (work / "polymer.pdb").write_text("\n".join(lines + ["END"]) + "\n")
    cmd = ["pdb2gmx", "-f", "polymer.pdb", "-ff", ff, "-water", spec.ff["water"], "-ignh", "-o", "dry.gro", "-p", "topol.top",
           "-i", "posre.itp"]
    text = _gmx(cmd + ["-ter"], work, "pdb2gmx", lock, entry, stdin=_termini(cmd + ["-ter"], work, len(cx.segments))) if capped else \
        _gmx(cmd, work, "pdb2gmx", lock, entry)
    linked = len(re.findall(r"^Linking CYS-\d+ SG", text, re.M))
    if linked != len(bonds):
        raise CharmmError(f"pdb2gmx made {linked} disulfide bonds, but {len(bonds)} were expected; see {work / 'pdb2gmx.log'}")
    shape = {"cubic": "cubic", "rectangular": "triclinic", "octahedron": "octahedron"}[spec.solvent["shape"]]
    _gmx(["editconf", "-f", "dry.gro", "-o", "box.gro", "-bt", shape, "-d", spec.solvent["padding_nm"], "-c"], work, "editconf",
         lock, entry)
    _gmx(["solvate", "-cp", "box.gro", "-cs", "spc216.gro", "-p", "topol.top", "-o", "solvated.gro"], work, "solvate", lock, entry)
    (work / "ions.mdp").write_text("integrator = steep\nnsteps = 0\nrcoulomb = 1.2\nrvdw = 1.2\n")
    text = _gmx(["grompp", "-f", "ions.mdp", "-c", "solvated.gro", "-p", "topol.top", "-o", "ions.tpr", "-po", "ions.mdout.mdp",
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
    else:
        shutil.copyfile(work / "solvated.gro", work / "system.gro")
    fix_water(work / "system.gro")
    # one file without #include for OpenMM and ParmEd
    _gmx(["grompp", "-f", "ions.mdp", "-c", "system.gro", "-p", "topol.top", "-o", "check.tpr", "-po", "check.mdout.mdp",
          "-pp", "system.top"], work, "preprocess", lock, entry)
    n_solute = _solute_atoms(work / "system.gro")
    config = {"engines": spec.engines, "solute_atoms": n_solute, "repartition_masses": spec.sim["timestep_fs"] == 4}
    run_script("charmm_convert.py", config, work, ("parmed",), lock, entry)
    ions = {"solute_charge": q, "waters": waters - cations - anions, SALTS[spec.solvent["salt"]][0]: cations,
            SALTS[spec.solvent["salt"]][1]: anions, "salt": cations + anions}
    return {"ions": ions, "forcefield": {"folder": str(source), "sha256": sha256(source / "ffbonded.itp")},
            **json.loads((work / "convert_result.json").read_text())}


def _solute_atoms(gro: Path) -> int:
    lines = gro.read_text().splitlines()[2:-1]
    return next((i for i, l in enumerate(lines) if l[5:10].strip() in ("SOL", "HOH")), len(lines))
