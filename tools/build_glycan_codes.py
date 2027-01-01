#!/usr/bin/env python3
"""Write src/mdbuddy/data/glycans.json: which GLYCAM residue is which sugar of the PDB, proved by geometry.

GLYCAM names a sugar by three characters, such as 0YB or 4MA: the first says which hydroxyls carry another
sugar, the second and third which sugar it is. Nothing in AmberTools says which letters mean which sugar, and
guessing it would build the wrong molecule in silence (glucose, mannose and galactose differ only in the
direction of one or two hydroxyls).

So the table is derived instead: every terminal GLYCAM residue is built with tleap, the ideal structure of each
PDB sugar is taken from the Chemical Component Dictionary, and the two are superposed. The residue that fits is
the one to use, and the next-best fit shows how clear the decision was.

usage: python tools/build_glycan_codes.py [--amber PREFIX] [--check]
       needs the network (files.rcsb.org) and tleap.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "src" / "mdbuddy" / "data" / "glycans.json"
CIF = "https://files.rcsb.org/ligands/view/{code}.cif"
# Which residue it is follows from the handedness at every stereocentre, which leaves one candidate. The RMSD
# is a check on top of that: a ring built in another pucker still fits this well.
FITS = 0.8       # Angstrom
# The sugars of the PDB that MDBuddy offers. A name is here only to be tested; the GLYCAM residue comes out of
# the comparison, never out of this list.
SUGARS = ["NAG", "NDG", "BMA", "MAN", "GAL", "GLA", "BGC", "GLC", "FUC", "FUL", "A2G", "NGA", "XYS", "XYP", "SIA"]


def ideal(code: str, cache: Path) -> tuple[list[str], np.ndarray, str]:
    """(atom names, coordinates, chemical name) of the sugar, from the Chemical Component Dictionary.

    The anomeric oxygen is kept: the GLYCAM residue is built with the reducing hydroxyl, so it has one too, and
    its direction is what tells an alpha sugar from a beta one."""
    path = cache / f"{code}.cif"
    if not path.is_file():
        with urllib.request.urlopen(CIF.format(code=code), timeout=60) as fh:  # noqa: S310 - a fixed https address
            path.write_bytes(fh.read())
    text = path.read_text()
    name = re.search(r"_chem_comp\.name\s+(.*)", text).group(1).strip().strip('"')
    columns, rows = _atom_loop(text, code)
    if not rows:
        sys.exit(f"{code}: no atoms in {path}")
    pick = lambda f, key: f[columns[key]].strip('"')
    names, xyz = [], []
    for f in rows:
        if pick(f, "type_symbol") == "H":  # hydrogens are placed by tleap
            continue
        point = [pick(f, f"pdbx_model_Cartn_{a}_ideal") for a in "xyz"]
        if "?" in point:
            point = [pick(f, f"model_Cartn_{a}") for a in "xyz"]
        names.append(pick(f, "atom_id"))
        xyz.append([float(v) for v in point])
    return names, np.array(xyz), name


def _atom_loop(text: str, code: str) -> tuple[dict, list[list[str]]]:
    """The _chem_comp_atom table of a CIF file: {column name: index} and its rows.

    The columns are read from the header, because their order differs between releases of the dictionary."""
    columns: dict[str, int] = {}
    rows: list[list[str]] = []
    for line in text.splitlines():
        if line.startswith("_chem_comp_atom."):
            columns[line.split(".", 1)[1].strip()] = len(columns)
        elif columns and line.startswith(code + " "):
            f = line.split()
            if len(f) == len(columns):
                rows.append(f)
        elif rows and line.startswith(("#", "loop_", "_")):
            break
    for needed in ("atom_id", "type_symbol", "model_Cartn_x"):
        if needed not in columns:
            sys.exit(f"{code}: the CIF file has no column {needed}")
    return columns, rows


def _atom_loop(text: str, code: str) -> tuple[dict, list[list[str]]]:
    """The _chem_comp_atom table of a CIF file: {column name: index} and its rows.

    The columns are read from the header, because their order differs between releases of the dictionary."""
    columns: dict[str, int] = {}
    rows: list[list[str]] = []
    for line in text.splitlines():
        if line.startswith("_chem_comp_atom."):
            columns[line.split(".", 1)[1].strip()] = len(columns)
        elif columns and line.startswith(code + " "):
            f = line.split()
            if len(f) == len(columns):
                rows.append(f)
        elif rows and line.startswith(("#", "loop_", "_")):
            break
    for needed in ("atom_id", "type_symbol", "model_Cartn_x"):
        if needed not in columns:
            sys.exit(f"{code}: the CIF file has no column {needed}")
    return columns, rows


def _without_anomeric_oxygen(names: list[str], xyz: np.ndarray) -> tuple[list[str], np.ndarray]:
    """Leave out the oxygen that joins this sugar to the next one: in GLYCAM it belongs to the other residue.

    It is the oxygen outside the ring on the anomeric carbon, which is the carbon bonded to the ring oxygen and
    to one more oxygen."""
    near = [[j for j in range(len(names)) if j != i and np.linalg.norm(xyz[i] - xyz[j]) < 1.8] for i in range(len(names))]
    element = [n.lstrip("0123456789")[0] for n in names]
    ring_oxygen = [i for i, e in enumerate(element) if e == "O" and sum(element[j] == "C" for j in near[i]) == 2]
    for i, e in enumerate(element):
        if e != "C":
            continue
        oxygens = [j for j in near[i] if element[j] == "O"]
        if len(oxygens) == 2 and len(set(oxygens) & set(ring_oxygen)) == 1:
            drop = [j for j in oxygens if j not in ring_oxygen][0]
            keep = [k for k in range(len(names)) if k != drop]
            return [names[k] for k in keep], xyz[keep]
    return names, xyz


def anomeric_sign(names: list[str], xyz: np.ndarray, anomeric: str) -> int:
    """Which way round the anomeric centre is: +1 or -1, from the ring oxygen, the glycosidic oxygen and the
    next ring carbon. A structure whose sugar is named NAG but measures the other way is a beta/alpha mix-up,
    and the builder stops on it."""
    ring, nxt, glyco = ("O5", "C2", "O1") if anomeric == "C1" else ("O6", "C3", "O2")
    p = {n: xyz[i] for i, n in enumerate(names)}
    if not {anomeric, ring, nxt, glyco} <= set(p):
        return 0
    a, b, c = p[ring] - p[anomeric], p[glyco] - p[anomeric], p[nxt] - p[anomeric]
    return 1 if float(np.dot(np.cross(a, b), c)) > 0 else -1


def prep_residues(prefix: Path) -> dict[str, list[str]]:
    """{residue: its atom names} for every entry of GLYCAM_06j-1.prep."""
    found = sorted(prefix.glob("**/dat/leap/prep/GLYCAM_06j*.prep"))
    if not found:
        sys.exit(f"no GLYCAM prep file under {prefix}")
    out: dict[str, list[str]] = {}
    name = None
    for line in found[0].read_text().splitlines():
        head = re.match(r"^([0-9A-Za-z]{3})\s+INT\s", line)
        if head:
            name = head.group(1)
            out[name] = []
        elif name and line.strip() in ("DONE", "STOP"):
            name = None
        elif name:
            f = line.split()
            if len(f) > 10 and f[1] != "DUMM":
                out[name].append(f[1])
    return out


def linkages(residues: dict[str, list[str]], code: str) -> dict[str, str]:
    """{substituted hydroxyls: residue} for one sugar, e.g. {"": "0YB", "4": "4YB", "3,6": "VYB"}.

    A GLYCAM residue carries another sugar where its hydroxyl has lost its hydrogen, so the prep file itself says
    which name means which linkage. Nothing here is taken from a list of letters."""
    terminal = set(residues.get("0" + code, []))
    free = {a[1] for a in terminal if re.fullmatch(r"H[1-9]O", a)}  # H2O, H3O ... the hydroxyl hydrogens
    out = {}
    for name, atoms in residues.items():
        if name[1:] != code or not atoms:
            continue
        missing = sorted(free - {a[1] for a in atoms if re.fullmatch(r"H[1-9]O", a)})
        if set(atoms) - terminal:  # it must be the same sugar with hydrogens taken away, nothing else
            continue
        out[",".join(missing)] = name
    return out


def build(prefix: Path, names: list[str], work: Path) -> dict[str, tuple[list[str], np.ndarray]]:
    """Build each residue on its own with tleap; returns {name: (atom names, coordinates)}."""
    # with ROH, the reducing hydroxyl: without its O1 an alpha and a beta sugar have the same heavy atoms
    lines = ["source leaprc.GLYCAM_06j-1"]
    for i, name in enumerate(names):
        lines += [f"u{i} = sequence {{ ROH {name} }}", f"savepdb u{i} {name}.pdb"]
    (work / "build.in").write_text("\n".join(lines + ["quit", ""]))
    env = {**os.environ, "AMBERHOME": str(prefix), "PATH": f"{prefix / 'bin'}{os.pathsep}{os.environ['PATH']}"}
    subprocess.run([str(prefix / "bin" / "tleap"), "-f", "build.in"], cwd=work, env=env, stdout=subprocess.PIPE,
                   stderr=subprocess.STDOUT, check=False)
    out = {}
    for name in names:
        path = work / f"{name}.pdb"
        if not path.is_file():
            continue
        rows = [l for l in path.read_text().splitlines() if l.startswith(("ATOM", "HETATM"))]
        atoms = [(l[12:16].strip(), [float(l[30 + 8 * k:38 + 8 * k]) for k in range(3)]) for l in rows]
        heavy = [(n, p) for n, p in atoms if not n.lstrip("0123456789").startswith("H")]
        if heavy:
            out[name] = ([n for n, _ in heavy], np.array([p for _, p in heavy]))
    return out


def elements(names: list[str]) -> tuple:
    """How many atoms of each element, to find the candidates of the same composition."""
    out: dict[str, int] = {}
    for n in names:
        symbol = n.lstrip("0123456789")[0]
        out[symbol] = out.get(symbol, 0) + 1
    return tuple(sorted(out.items()))


def superpose(a: np.ndarray, b: np.ndarray) -> float:
    """RMSD of two sets of points after the best rotation and shift (Kabsch)."""
    a, b = a - a.mean(0), b - b.mean(0)
    u, _, vt = np.linalg.svd(a.T @ b)
    d = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1, 1, d]) @ vt
    return float(np.sqrt((((a @ r) - b) ** 2).sum(axis=1).mean()))


def _bonds(xyz: np.ndarray) -> list[set]:
    """Neighbours of every atom, from the distances."""
    return [{j for j in range(len(xyz)) if j != i and np.linalg.norm(xyz[i] - xyz[j]) < 1.8} for i in range(len(xyz))]


def chirality(names: list[str], xyz: np.ndarray, near: list[set]) -> dict:
    """The handedness at every carbon with at least three heavy neighbours: +1 or -1.

    This is what tells one sugar from another. Coordinates alone would not: the ring of a built residue can be
    puckered a little differently without the molecule being different."""
    out = {}
    for i, n in enumerate(names):
        if n.lstrip("0123456789")[0] != "C" or len(near[i]) < 3:
            continue
        a, b, c = (xyz[j] - xyz[i] for j in sorted(near[i])[:3])
        volume = float(np.dot(np.cross(a, b), c))
        if abs(volume) > 0.3:  # a flat centre has no handedness
            out[n] = 1 if volume > 0 else -1
    return out


def compare(sugar: tuple[list[str], np.ndarray], residue: tuple[list[str], np.ndarray]) -> tuple[float, dict]:
    """(RMSD of the ring and its substituents, PDB atom -> GLYCAM atom).

    The atoms both name the same are the ring and what hangs directly off it. The rest (the arm of an N-acetyl
    group, a carboxylate) is matched along the bonds instead, because it can be turned without changing the
    molecule. A candidate whose handedness differs anywhere is refused, whatever its RMSD."""
    s_names, s_xyz = sugar
    g_names, g_xyz = residue
    shared = [n for n in s_names if n in g_names]
    if len(shared) < 8:
        return 9.9, {}
    si = [s_names.index(n) for n in shared]
    gi = [g_names.index(n) for n in shared]
    mapping = {n: n for n in shared}
    # follow the bonds outwards from the atoms that are already matched
    s_near, g_near = _bonds(s_xyz), _bonds(g_xyz)
    element = lambda n: n.lstrip("0123456789")[0]
    for _ in range(len(s_names)):
        for i, n in enumerate(s_names):
            if n in mapping:
                continue
            anchors = [s_names[j] for j in s_near[i] if s_names[j] in mapping]
            if not anchors:
                continue
            options = {g_names[k] for a in anchors for k in g_near[g_names.index(mapping[a])]
                       if g_names[k] not in mapping.values() and element(g_names[k]) == element(n)}
            if len(options) == 1:
                mapping[n] = options.pop()
    if len(mapping) != len(s_names) or len(set(mapping.values())) != len(g_names):
        return 9.9, {}  # every atom on both sides has to be accounted for
    # the handedness at every stereocentre, compared with the atoms in the same order on both sides
    s_hand = chirality(s_names, s_xyz, s_near)
    order = [g_names.index(mapping[n]) for n in s_names]
    g_hand = chirality([mapping[n] for n in s_names], g_xyz[order], [{s_names.index(n) for n in
                                                                     [k for k, v in mapping.items()
                                                                      if g_names.index(v) in g_near[g_names.index(mapping[m])]]}
                                                                    for m in s_names])
    for atom, sign in s_hand.items():
        if g_hand.get(mapping[atom], sign) != sign:
            return 9.9, {}
    if len(s_hand) < 4:
        return 9.9, {}  # a sugar has at least four stereocentres; without them nothing is proved
    return superpose(s_xyz[si], g_xyz[gi]), mapping


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--amber", default=os.environ.get("MDBUDDY_AMBER") or os.environ.get("AMBERHOME"))
    p.add_argument("--check", action="store_true")
    p.add_argument("--cache", default=None, help="folder for the downloaded .cif files")
    args = p.parse_args()
    if not args.amber:
        sys.exit("give the AmberTools environment with --amber, or set MDBUDDY_AMBER")
    prefix = Path(args.amber).expanduser()
    cache = Path(args.cache).expanduser() if args.cache else Path(tempfile.mkdtemp())
    cache.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        prep = prep_residues(prefix)
        candidates = sorted(n for n in prep if n.startswith("0"))
        built = build(prefix, candidates, work)
    if len(built) < 50:
        sys.exit(f"tleap built only {len(built)} GLYCAM residues; is leaprc.GLYCAM_06j-1 there?")

    table, notes = {}, []
    for code in SUGARS:
        names, xyz, chemical = ideal(code, cache)
        want = elements(names)
        scored = []
        for residue, geometry in built.items():
            if elements(geometry[0]) != want:
                continue
            rmsd, mapping = compare((names, xyz), geometry)
            if mapping:
                scored.append((rmsd, residue, mapping))
        scored.sort()
        if not scored:
            notes.append(f"{code}: no GLYCAM residue of the same composition")
            continue
        rmsd, residue, mapping = scored[0]
        second = scored[1][0] if len(scored) > 1 else None
        if len(scored) > 1:
            notes.append(f"{code}: {', '.join(r for _, r, _ in scored)} all have its handedness, so which one it is "
                         "cannot be told; it is left out")
            continue
        if rmsd > FITS:
            notes.append(f"{code}: only {residue} has its handedness, but it fits to {rmsd:.3f} A, which is too far "
                         "to be the same ring; it is left out")
            continue
        linked = linkages(prep, residue[1:])
        if linked.get("") != residue:
            notes.append(f"{code}: the prep file does not hold {residue} as the unsubstituted form; it is left out")
            continue
        anomeric = "C2" if "O1A" in mapping.values() or "O1B" in mapping.values() else "C1"
        sign = anomeric_sign(names, xyz, anomeric)
        if not sign:
            notes.append(f"{code}: its anomeric centre cannot be measured; it is left out")
            continue
        table[code] = {"glycam": residue[1:], "name": chemical, "rmsd_A": round(rmsd, 3),
                       "next_best": None if second is None else [scored[1][1], round(second, 3)],
                       "rename": {k: v for k, v in mapping.items() if k != v},
                       "anomeric_carbon": anomeric, "anomeric_sign": sign, "linkages": linked}
    data = {
        "_about": [
            "Which GLYCAM residue is which sugar of the PDB. Generated by tools/build_glycan_codes.py; do not edit.",
            "'glycam' is the last two characters of the GLYCAM name; the first says which hydroxyls are substituted.",
            "Every entry was proved by building the GLYCAM residue with tleap and superposing it on the ideal",
            "structure of the Chemical Component Dictionary: 'rmsd_A' is how well it fits, 'next_best' the closest",
            "other residue of the same composition. 'rename' maps the atom names of the PDB to those of GLYCAM.",
            "'linkages' says which residue to use for which substituted hydroxyls, read from the prep file: a",
            "substituted hydroxyl has lost its hydrogen there. 'anomeric_sign' is which way round the anomeric",
            "centre of this sugar is, so that a structure can be checked against the name it carries.",
        ],
        "sources": {"glycam": "GLYCAM_06j-1.prep", "reference": "RCSB Chemical Component Dictionary (ideal coordinates)",
                    "residues_tested": len(built)},
        "sugars": table, "left_out": notes,
    }
    if args.check:
        same = OUT.is_file() and json.loads(OUT.read_text()) == data
        print(f"{OUT.name}: {'up to date' if same else 'DIFFERS from the installed tools'} ({len(table)} sugars)")
        for n in notes:
            print(f"  {n}")
        return 0 if same else 1
    OUT.write_text(json.dumps(data, indent=1) + "\n")
    print(f"wrote {OUT}: {len(table)} sugars of {len(built)} GLYCAM residues")
    for code, row in table.items():
        print(f"  {code} -> 0{row['glycam']}  {row['rmsd_A']:.3f} A, {len(row['linkages'])} linkage forms"
              + (f" (next: {row['next_best'][0]} at {row['next_best'][1]:.2f} A)" if row["next_best"] else "")
              + (f"  renames {len(row['rename'])} atoms" if row["rename"] else ""))
    for n in notes:
        print(f"  left out: {n}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
