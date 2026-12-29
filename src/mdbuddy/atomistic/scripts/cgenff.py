"""CGenFF parameters for one ligand: from the stream file of the CGenFF program to a GROMACS molecule.

usage: python cgenff.py cgenff.json      (written by MDBuddy, after ligand_mol2.py)

The stream file has the atom types, the charges and the bonded parameters that CGenFF itself lacks; everything
else is in the CHARMM36 port. Parameters from the stream file, or from quantum chemistry (qm_charges,
qm_parameters), are written into the ligand's own lines, so they cannot change any other molecule.
"""
import json
import math
import re
import sys
from pathlib import Path

from ligand_common import fits, read_charges, stop, terms, whole, write_request

KCAL = 4.184
CHECK, REFINE = 10, 50  # penalties from which CGenFF advises some validation, and extensive optimisation
LINEAR = 175  # degrees: an equilibrium angle above this is a straight line
SECTIONS = {"BOND": ("bond", 2), "ANGL": ("angle", 3), "THET": ("angle", 3), "DIHE": ("dihedral", 4), "PHI": ("dihedral", 4),
            "IMPR": ("improper", 4), "IMPH": ("improper", 4)}
IGNORED = ("GROU", "DONO", "ACCE", "IC", "AUTO", "ANGL", "DIHE", "THET", "PATC", "DEFA", "DECL", "MASS")


def statements(path):
    """(words, comment, line) of every statement; a line that ends with - goes on in the next one."""
    held = ""
    for line in Path(path).read_text().splitlines():
        code, _, comment = line.partition("!")
        code = held + code
        if code.rstrip().endswith(" -"):
            held = code.rstrip()[:-1]
            continue
        held = ""
        if code.strip() and not code.lstrip().startswith("*"):
            yield code.split(), comment, line.strip()


def penalty(comment, what="penalty"):
    m = re.search(rf"{what}\s*=\s*([\d.]+)", comment)
    return float(m.group(1)) if m else 0.0


def read_stream(path, resname=None):
    """(residue, bonded parameters) of a CHARMM stream or parameter file, in CHARMM's units (kcal/mol, Angstrom)."""
    residues, current = [], None
    found = {"bond": {}, "angle": {}, "dihedral": {}, "improper": {}}
    text = Path(path).read_text()
    # a stream file says what follows (read rtf, read param); a parameter file starts with the parameters at once
    mode = None if re.search(r"(?im)^\s*read\s+(rtf|para)", text) else "para"
    section = None
    for words, comment, line in statements(path):
        word = words[0].upper()
        if word == "READ":
            mode, section, current = words[1].lower()[:4], None, None
        elif word in ("END", "RETURN", "STOP"):
            mode, section, current = (mode if word == "END" and mode == "para" else None), None, None
        elif mode and mode.startswith("rtf"):
            key = word[:4]
            if key == "RESI":
                current = {"name": words[1], "charge": float(words[2]), "atoms": [], "bonds": [], "impropers": [],
                           "lone_pairs": [], "charge_penalty": penalty(comment, "charge penalty")}
                residues.append(current)
            elif key == "PRES":
                stop(f"{path} has a patch ({words[1]}), as for a covalently bound ligand, which MDBuddy cannot build yet")
            elif current is None or key in IGNORED:
                continue
            elif key == "ATOM":
                number = re.match(r"\s*([\d.]+)", comment)
                current["atoms"].append((words[1].upper(), words[2].upper(), float(words[3]),
                                         float(number.group(1)) if number else 0.0))
            elif key in ("BOND", "DOUB", "TRIP", "AROM"):
                w = [x.upper() for x in words[1:]]
                current["bonds"] += list(zip(w[::2], w[1::2]))
            elif key == "IMPR":
                w = [x.upper() for x in words[1:]]
                current["impropers"] += [tuple(w[i:i + 4]) for i in range(0, len(w), 4)]
            elif key == "LONE":
                w = [x.upper() for x in words]
                if not w[1].startswith("COLI") or "DIST" not in w or float(dict(zip(w, w[1:])).get("SCAL", 0)) != 0:
                    stop(f"{path}: this kind of lone pair is not supported: {line}")
                current["lone_pairs"].append((w[2], w[3], w[4], float(w[w.index("DIST") + 1])))
            else:
                stop(f"{path}: MDBuddy does not know what to do with this line: {line}")
        elif mode == "para":
            if word[:4] in SECTIONS and len(words) < 3:
                section = SECTIONS[word[:4]]
            elif word in ("ATOMS", "MASS"):
                section = None if word == "ATOMS" else section
            elif word[:4] in ("NONB", "NBON", "NBFI", "CMAP", "HBON"):
                section = word
            elif isinstance(section, tuple):
                kind, n = section
                types = tuple(t.upper() for t in words[:n])
                try:
                    values = [float(v) for v in words[n:]]
                    # the equilibrium value or phase first; an angle can also have a Urey-Bradley term
                    row = (values[1], values[0]) if kind == "bond" else (values[2], values[0]) if kind == "improper" else (
                        (values[2], values[0], int(values[1])) if kind == "dihedral" else
                        (values[1], values[0], *(values[2:4] if len(values) > 3 else (0.0, 0.0))))
                except (ValueError, IndexError):
                    stop(f"{path}: cannot read this {kind} parameter: {line}")
                old = found[kind].setdefault(min(types, types[::-1]), {"rows": [], "penalty": 0.0})
                clash = [r for r in old["rows"] if r != row and (kind != "dihedral" or r[2] == row[2])]
                if clash:
                    stop(f"{path} has two different parameters for the {kind} {' '.join(types)}")
                if row not in old["rows"]:
                    old["rows"].append(row)
                old["penalty"] = max(old["penalty"], penalty(comment))
            elif section and not (section[:4] in ("NONB", "NBON") and word in ("CUTNB", "CTOFNB")):
                stop(f"{path} changes nonbonded or map parameters ({line}), which MDBuddy takes from the CHARMM36 port only")
    chosen = [r for r in residues if r["name"].upper() == (resname or "").upper()] or residues
    if resname and len(chosen) != 1:
        stop(f"{path} has {'no residue' if not chosen else 'several residues, but none is called ' + resname}. "
             "It should be the stream file (.str) that the CGenFF program wrote for this ligand")
    return (chosen[0] if resname else None), found


def read_port(folder):
    """Atom types and bonded parameters of the GROMACS port, in GROMACS units: {kind: {types: rows}}."""
    port = {"atoms": {}, "bond": {}, "angle": {}, "dihedral": {}, "improper": {}}
    width = {"bondtypes": 2, "angletypes": 3, "dihedraltypes": 4}
    todo, seen = [Path(folder) / "forcefield.itp"], set()
    while todo:
        path = todo.pop(0)
        if path in seen or not path.is_file():
            continue
        seen.add(path)
        section = None
        for line in path.read_text().splitlines():
            line = line.split(";")[0].strip()
            if line.startswith("#include"):
                todo.append(path.parent / line.split('"')[1])
            elif line.startswith("["):
                section = line.strip("[] \t")
            elif line and not line.startswith("#"):
                f = line.split()
                if section == "atomtypes" and len(f) >= 7:
                    port["atoms"][f[0].upper()] = {"number": int(f[1]), "mass": float(f[2])}
                elif section in width:
                    n = width[section]
                    kind = {2: "bond", 3: "angle"}.get(n) or ("improper" if f[4] == "2" else "dihedral")
                    types = tuple(t.upper() for t in f[:n])
                    port[kind].setdefault(min(types, types[::-1]), []).append(tuple(float(v) for v in f[n + 1:]))
    if not port["atoms"]:
        stop(f"no atom types found in {folder}")
    return port


def to_gromacs(kind, row):
    """GROMACS writes harmonic terms with 1/2 k, CHARMM without the half."""
    if kind == "bond":
        return row[0] / 10, row[1] * 2 * KCAL * 100
    if kind == "angle":
        return row[0], row[1] * 2 * KCAL, row[3] / 10, row[2] * 2 * KCAL * 100
    if kind == "dihedral":
        return row[0], row[1] * KCAL, row[2]
    return row[0], row[1] * 2 * KCAL


def written(values):
    return "".join(f"{v:>4d}" if isinstance(v, int) else f" {v:>14.8f}" for v in values)


def lookup(table, types, wildcards):
    """The entry for these types, in either direction; GROMACS uses one with X only when there is no exact one."""
    exact = table.get(min(types, types[::-1]))
    return exact if exact is not None else next((v for k, v in wildcards if fits(k, types)), None)


def agree(rows, others):
    """Do two sets of parameters say the same, up to the rounding of the files?"""
    close = lambda a, b: len(a) == len(b) and all(math.isclose(x, y, rel_tol=2e-3, abs_tol=2e-3) for x, y in zip(a, b))
    return len(rows) == len(others) and all(close(a, b) for a, b in zip(sorted(rows), sorted(others)))


def assign(residue, molecule, name, port):
    """The index in our molecule for every atom of the stream file (lone pairs left out)."""
    lone = {l[0] for l in residue["lone_pairs"]}
    atoms = [a[0] for a in residue["atoms"] if a[0] not in lone]
    ours = [n.upper() for n in molecule["names"]]
    bonds = {frozenset(b) for b in residue["bonds"] if not lone & set(b)}
    if sorted(atoms) == sorted(ours) and bonds == {frozenset((ours[i], ours[j])) for i, j in molecule["bonds"]}:
        return {a: ours.index(a) for a in atoms}
    # other names, for example because the mol2 file was made with another program: compare the connectivity
    from rdkit import Chem

    def graph(numbers, pairs):
        m = Chem.RWMol()
        for z in numbers:
            a = Chem.Atom(z)
            a.SetNoImplicit(True)
            m.AddAtom(a)
        for i, j in pairs:
            m.AddBond(i, j, Chem.BondType.SINGLE)
        return m.GetMol()
    types = {a[0]: a[1] for a in residue["atoms"]}
    if len(atoms) == len(ours) and len(bonds) == len(molecule["bonds"]) and all(b <= set(atoms) for b in bonds):
        theirs = graph([port["atoms"][types[a]]["number"] for a in atoms], [tuple(atoms.index(x) for x in b) for b in bonds])
        match = theirs.GetSubstructMatch(graph(molecule["elements"], molecule["bonds"]))
        if match:
            return {atoms[j]: i for i, j in enumerate(match)}
    stop(f"{name}: the stream file describes another molecule than the SMILES ({len(atoms)} atoms and {len(bonds)} bonds, "
         f"expected {len(ours)} and {len(molecule['bonds'])}). It may be another protonation state or have no hydrogens; "
         f"send {name}.mol2 from this folder to the CGenFF program")


def main(cfg):
    name, charge = cfg["resname"], cfg["charge"]
    port = read_port(cfg["port"])
    molecule = json.load(open(f"{name}_molecule.json"))
    notes = list(molecule["notes"])
    residue, stream = read_stream(cfg["stream"], name)
    fitted = read_stream(cfg["qm_parameters"])[1] if cfg.get("qm_parameters") else {k: {} for k in stream}
    if cfg.get("qm_parameters") and not any(fitted.values()):
        stop(f"{name}: {cfg['qm_parameters']} has no bonded parameters. It should be a CHARMM parameter file (.prm or .str)")

    unknown = sorted({a[1] for a in residue["atoms"]} - set(port["atoms"]))
    if unknown:
        stop(f"{name}: {cfg['port_name']} has no atom type {', '.join(unknown)}. The stream file was made for a newer version of "
             "CGenFF; use a newer release of the CHARMM36 port")
    m = re.search(r"(?i)use with CGenFF version\s+([\d.]*\d)", Path(cfg["stream"]).read_text())
    version = m.group(1) if m else ""
    doc = Path(cfg["port"]) / "forcefield.doc"
    m = re.search(r"CGenFF\s+(?:version\s+|v)?(\d+\.\d+)", doc.read_text(errors="replace")) if doc.is_file() else None
    if version and m and m.group(1) != version:
        notes.append(f"the stream file is for CGenFF {version}, {cfg['port_name']} has CGenFF {m.group(1)}. Use a matching pair, "
                     "if there is one")

    # our atoms in our order, then the lone pairs
    where = assign(residue, molecule, name, port)
    n = len(where)
    names, symbols = list(molecule["names"]), list(molecule["symbols"])
    types, charges, uncertain = [""] * n, [0.0] * n, [0.0] * n
    wrong = []
    lone = {l[0]: l for l in residue["lone_pairs"]}
    for label, kind, q, p in residue["atoms"]:
        if label in lone:
            where[label] = len(types)
            names.append(label)
            symbols.append("LP")
            types.append(kind)
            charges.append(q)
            uncertain.append(p)
            continue
        i = where[label]
        types[i], charges[i], uncertain[i] = kind, q, p
        if port["atoms"][kind]["number"] != molecule["elements"][i]:
            wrong.append(f"{names[i]} ({kind})")
    if wrong:
        stop(f"{name}: atom type and element do not fit for {', '.join(wrong)}")
    if lone and "amber" in cfg["engines"]:
        stop(f"{name}: CGenFF gives its halogens a lone pair ({', '.join(lone)}), a massless charge that cannot be translated into "
             "the AMBER files. GROMACS and OpenMM have it: leave amber out of simulation.engines")
    if abs(sum(charges) - charge) > 0.02:
        stop(f"{name}: the charges in the stream file add up to {round(sum(charges), 3) + 0.0:+.3f}, but the spec says {charge:+d}. "
             "It was made for another protonation state")
    if cfg.get("qm_charges"):
        charges, uncertain = read_charges(cfg["qm_charges"], names, charge, name), [0.0] * len(types)
        notes.append("charges from quantum chemistry (ligands: qm: charges)")
    charges = whole(charges, charge, f"{name}: the charges")

    bonds = [tuple(b) for b in molecule["bonds"]]
    present = terms(n, bonds)
    present["improper"] = [tuple(where[a] for a in imp) for imp in residue["impropers"]]
    lines, missing, borrowed, used, linear, differ = {}, [], [], set(), set(), 0
    for kind in ("bond", "angle", "dihedral", "improper"):
        lines[kind] = []
        func = {"bond": 1, "angle": 5, "dihedral": 9, "improper": 2}[kind]
        wild = {id(t): [(k, v) for k, v in t.items() if "X" in k] for t in (fitted[kind], stream[kind], port[kind])}
        for atoms in present[kind]:
            t = tuple(types[i] for i in atoms)
            start = "".join(f"{i + 1:>6}" for i in atoms) + f"{func:>6}"
            qm, given = (lookup(table, t, wild[id(table)]) for table in (fitted[kind], stream[kind]))
            known = lookup(port[kind], t, wild[id(port[kind])])
            entry = qm or given
            label = " ".join(names[i] for i in atoms)
            if kind == "angle" and (entry or known):
                degrees = entry["rows"][0][0] if entry else known[0][0]
                linear |= {atoms, atoms[::-1]} if degrees > LINEAR else set()
            if entry is None and known is None:
                if kind == "dihedral" and {atoms[:3], atoms[1:]} & linear:
                    continue  # no torsion is defined along a nitrile or an alkyne, and CGenFF gives none
                missing.append(f"{kind} {' '.join(t)} ({label})")
            elif entry is None:
                lines[kind].append(f"{start}   ; {label}")
            else:
                rows = [to_gromacs(kind, r) for r in entry["rows"]]
                lines[kind] += [f"{start}{written(r)}   ; {label}, {'quantum chemistry' if qm else 'stream file'}" for r in rows]
                key = "-".join(min(t, t[::-1]))
                if qm:
                    used.add((kind, id(qm)))
                    continue
                if entry["penalty"]:
                    old = next((b for b in borrowed if (b["kind"], b["types"]) == (kind, key)), None)
                    if old:
                        old["atoms"].append([names[i] for i in atoms])
                    else:
                        borrowed.append({"kind": kind, "types": key, "penalty": entry["penalty"],
                                         "atoms": [[names[i] for i in atoms]]})
                exact = port[kind].get(min(t, t[::-1]))
                differ += bool(exact) and not agree(rows, exact)
    if missing:
        stop(f"{name}: neither the stream file nor {cfg['port_name']} has parameters for:\n  " + "\n  ".join(missing[:12])
             + "\nThe stream file and the port are probably for different versions of CGenFF")
    unused = [f"{kind} {' '.join(k)}" for kind, table in fitted.items() for k, v in table.items() if (kind, id(v)) not in used]
    if unused:
        stop(f"{name}: these parameters in {cfg['qm_parameters']} fit no atoms of the ligand:\n  " + "\n  ".join(unused))
    if used:
        notes.append(f"{len(used)} parameter(s) from quantum chemistry (ligands: qm: parameters)")
    if differ:
        notes.append(f"{differ} terms have other parameters in the stream file than in {cfg['port_name']}; the stream file was used")
    worst = max((b["penalty"] for b in borrowed), default=0.0)
    borrowed.sort(key=lambda b: -b["penalty"])
    for limit, top, advice in ((REFINE, 1e9, "a poor analogy and need refinement with quantum chemistry"),
                               (CHECK, REFINE, "an uncertain analogy and need a check")):
        rows = [f"{b['types']}: {b['penalty']:g}" for b in borrowed if limit <= b["penalty"] < top]
        rows += [f"charge of {a}: {p:g}" for a, p in zip(names, uncertain) if limit <= p < top]
        if rows:
            notes.append(f"{len(rows)} parameters or charges are from {advice}: {', '.join(rows[:4])}"
                         + (", ..." if len(rows) > 4 else ""))

    # A lone pair stands on the line from the carbon through the halogen, DIST beyond the halogen. It is written as a
    # weighted average of the two (function 1), the only form that both GROMACS and OpenMM read; it is exact at
    # the equilibrium bond length. It takes part in no bond, so its exclusions are listed: those of its halogen.
    near = [set() for _ in types]
    for i, j in bonds:
        near[i].add(j)
        near[j].add(i)
    sites, exclusions = [], []
    host = {where[l[1]]: where[l[0]] for l in residue["lone_pairs"]}
    for label, on, nxt, distance in residue["lone_pairs"]:
        lp, i, j = where[label], where[on], where[nxt]
        key = (types[i], types[j])
        own = lookup(fitted["bond"], key, []) or lookup(stream["bond"], key, [])
        length = to_gromacs("bond", own["rows"][0])[0] if own else port["bond"][min(key, key[::-1])][0][0]
        weight = -distance / 10 / length
        sites.append((lp, i, j, weight))
        close = {i} | near[i] | {k for a in near[i] for k in near[a]}
        close |= {host[k] for k in close if k in host and host[k] != lp}
        exclusions.append([lp, *sorted(close)])

    itp = [f"; {name}: {molecule['smiles']}",
           f"; written by MDBuddy from {cfg['stream']}" + (f" (CGenFF {version})" if version else ""),
           "; lines without numbers use the parameters of the CHARMM36 port", "", "[ moleculetype ]", f"{name:<8} 3", "", "[ atoms ]",
           ";   nr       type  resnr  residue   atom   cgnr     charge       mass"]
    itp += [f"{i + 1:>6} {t:>10} {1:>6} {name:>8} {a:>6} {i + 1:>6} {q:>10.6f} {port['atoms'][t]['mass']:>10.4f}"
            for i, (t, a, q) in enumerate(zip(types, names, charges))]
    itp += ["", "[ bonds ]", *lines["bond"], "", "[ pairs ]", *(f"{i + 1:>6}{j + 1:>6}     1" for i, j in present["pair"])]
    for title, kind in (("angles", "angle"), ("dihedrals", "dihedral"), ("dihedrals", "improper")):
        if lines[kind]:
            itp += ["", f"[ {title} ]", *lines[kind]]
    if sites:
        itp += ["", "[ virtual_sites2 ]", *(f"{l + 1:>6}{i + 1:>6}{j + 1:>6}     1 {w:>12.8f}" for l, i, j, w in sites),
                "", "[ exclusions ]", *("".join(f"{i + 1:>6}" for i in e) for e in exclusions)]
    heavy = [i for i, s in enumerate(symbols) if s not in ("H", "LP")]
    itp += ["", "#ifdef POSRES", "[ position_restraints ]",
            *(f"{i + 1:>6} 1 POSRES_FC_SC POSRES_FC_SC POSRES_FC_SC" for i in heavy), "#endif", ""]
    Path(f"{name}.itp").write_text("\n".join(itp))

    copies = []
    for xyz in molecule["copies"]:
        xyz = xyz + [None] * len(sites)
        for l, i, j, w in sites:
            xyz[l] = [(1 - w) * a + w * b for a, b in zip(xyz[i], xyz[j])]
        copies.append(xyz)
    Path(f"{name}_coordinates.json").write_text(json.dumps({"names": names, "copies": copies}))
    write_request(name, charge, [{"name": a, "element": s, "type": t, "charge": q, "charge_penalty": p} for a, s, t, q, p in
                                 zip(names, symbols, types, charges, uncertain)], copies[0], borrowed,
                  {"forcefield": f"CGenFF {version}".strip(), "charges_from": "qm" if cfg.get("qm_charges") else "CGenFF"})
    Path(f"{name}_result.json").write_text(json.dumps({
        "resname": name, "copies": len(copies), "atoms": len(types), "charge": charge, "forcefield": f"CGenFF {version}".strip(),
        "smiles": molecule["smiles"], "highest_penalty": worst, "highest_charge_penalty": max(uncertain), "lone_pairs": len(sites),
        "notes": notes}, indent=1))
    print(f"{name}: {len(types)} atoms, {sum(map(len, lines.values()))} bonded terms, highest penalty {worst:g} (parameters), "
          f"{max(uncertain):g} (charges)")


if __name__ == "__main__":
    main(json.load(open(sys.argv[1])))
