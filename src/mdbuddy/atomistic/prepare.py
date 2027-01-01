"""Clean an experimental structure for an all-atom simulation.

Nothing chemical is dropped quietly: every hetero group must be a known crystallisation additive, listed as
a ligand, or listed under structure.remove; and a missing loop stops the build until the user says what to do.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Callable, Optional

from .. import prepare as cg_prepare
from ..provenance import CommandError
from ..prepare import HEAVY_ATOMS, PARENT, convert, _pick_altlocs
from ..structure import DUMMY_RESNAMES, WATER_RESNAMES, Atom, read_pdb
from . import chemistry, covalent, glycans
from .chemistry import PHOSPHO, Key, key, label, residues

NUCLEOTIDES = {"DA", "DC", "DG", "DT", "A", "C", "G", "U"}
IONS = {"NA": 1, "K": 1, "CL": -1, "MG": 2, "CA": 2, "ZN": 2}
# buffers, precipitants and cryoprotectants: removed without asking, but reported
ADDITIVES = {"GOL", "EDO", "PEG", "PGE", "PG4", "1PE", "P6G", "PE4", "PE8", "15P", "2PE", "PGO", "SO4", "ACT", "ACY", "FMT",
             "DMS", "MPD", "MRD", "IPA", "EOH", "MOH", "BME", "DTT", "TRS", "MES", "EPE", "BTB", "IOD", "BR", "NO3", "SCN",
             "AZI", "IMD", "UNX", "NH4", "TLA", "MLI", "DIO", "BU3", "CXS", "NHE", "XE", "KR", "CS", "RB"}
WATER_SHELL = 4.0   # Angstrom: crystal waters further from the solute are replaced by the new solvent
WATER_CLASH = 2.2   # and one this close to the solute is an alternative position of it, not a water
WATER_APART = 1.8   # as is one this close to another crystal water
PEPTIDE = 2.0       # Angstrom: longer C-N distances are breaks in the chain
PHOSPHODIESTER = 2.5
CLASH = 2.0
COVALENT = 1.9


class PrepareError(RuntimeError):
    pass


@dataclass
class Complex:
    """The solute. Each segment is an unbroken protein or nucleic acid chain."""
    segments: list[list[Atom]] = field(default_factory=list)
    ligands: list[list[Atom]] = field(default_factory=list)
    ions: list[Atom] = field(default_factory=list)
    waters: list[Atom] = field(default_factory=list)
    glycans: list[list[Atom]] = field(default_factory=list)   # one list per sugar, bonded to the polymer

    def atoms(self) -> list[Atom]:
        return ([a for s in self.segments for a in s] + [a for g in self.glycans for a in g]
                + [a for l in self.ligands for a in l] + self.ions + self.waters)

    @property
    def polymer(self) -> list[Atom]:
        return [a for s in self.segments for a in s]

    def with_coordinates(self, xyz) -> "Complex":
        it = iter(xyz)
        move = lambda atoms: [replace(a, x=float(p[0]), y=float(p[1]), z=float(p[2])) for a, p in zip(atoms, it)]
        # zip() takes from ``atoms`` first, so no coordinate is lost between the groups
        return Complex([move(s) for s in self.segments], [move(l) for l in self.ligands], move(self.ions),
                       move(self.waters), [move(g) for g in self.glycans])


def _distance2(a: Atom, b: Atom) -> float:
    return (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2


class _Near:
    """Is any of these atoms within ``cutoff`` of a point? (a grid, so that large systems stay fast)"""

    def __init__(self, atoms: list[Atom], cutoff: float):
        self.cutoff, self.cells = cutoff, {}
        for a in atoms:
            self.cells.setdefault(self._cell(a), []).append(a)

    def _cell(self, a: Atom) -> tuple:
        return int(a.x // self.cutoff), int(a.y // self.cutoff), int(a.z // self.cutoff)

    def __call__(self, a: Atom) -> bool:
        i, j, k = self._cell(a)
        return any(_distance2(a, b) < self.cutoff ** 2
                   for di in (-1, 0, 1) for dj in (-1, 0, 1) for dk in (-1, 0, 1)
                   for b in self.cells.get((i + di, j + dj, k + dk), ()))


def missing_residues(header: list[str]) -> list[tuple[str, int, str]]:
    """(chain, number, name) of the residues that REMARK 465 lists as not seen in the experiment."""
    out = []
    for line in header:
        m = re.match(r"REMARK 465\s+(?:\d+\s+)?([A-Z]{1,3})\s+([A-Za-z0-9])\s+(-?\d+)[A-Z]?\s*$", line)
        if m:
            out.append((m.group(2), int(m.group(3)), m.group(1)))
    return out


def loop_sequence(before: list[str], after: list[str], length: int, chain: str, header: list[str]) -> Optional[list[str]]:
    """The missing residue names from SEQRES (the full sequence), found by the residues on both sides of the gap."""
    full = [n for line in header if line.startswith("SEQRES") and line[11] == chain for n in line[19:].split()]
    a, b = before[-8:], after[:8]
    hits = [i + len(a) for i in range(len(full) - len(a) - length - len(b) + 1)
            if full[i:i + len(a)] == a and full[i + len(a) + length:i + len(a) + length + len(b)] == b]
    return full[hits[0]:hits[0] + length] if len(hits) == 1 else None


def clean(spec, in_pdb: Path) -> tuple[Complex, dict, list[str]]:
    """Sort the atoms of the input into polymer, ligands, ions and water."""
    atoms, header = read_pdb(in_pdb)
    header += [l for l in in_pdb.read_text().splitlines() if l.startswith("SEQRES")]
    s = spec.structure
    if not atoms:
        raise PrepareError(f"{in_pdb.name} has no atoms")
    chains = set(s["chains"]) if s["chains"] else None
    present = list(dict.fromkeys(a.chain for a in atoms if a.record == "ATOM"))
    if chains and chains - set(present):
        raise PrepareError(f"structure.chains: {', '.join(sorted(chains - set(present)))} not found (the file has "
                           f"{', '.join(present)})")
    conversions = {**cg_prepare.CONVERT_ALWAYS, **{k.upper(): v.upper() for k, v in s["convert_residues"].items()}}
    wanted = {l["resname"] for l in spec.ligands}
    remove = {r.upper() for r in s["remove"]}
    phospho = PHOSPHO if spec.family == "amber" else {}
    dropped: dict[str, int] = {}
    unknown: dict[tuple, list[Atom]] = {}
    sugars: list[Atom] = []
    converted: dict[str, set] = {}
    polymer, ligand_atoms, ions, waters = [], [], [], []
    keep_glycans = s["glycans"] == "keep"
    for a in _pick_altlocs([a for a in atoms if chains is None or a.chain in chains]):
        name = a.resname.upper()
        a = replace(a, chain=a.chain or "A")
        if name in DUMMY_RESNAMES:
            continue
        if name in WATER_RESNAMES:
            if a.element == "O" or a.name.startswith("O"):
                waters.append(replace(a, resname="HOH", name="O", element="O"))
        elif a.is_hydrogen:
            dropped["hydrogens (rebuilt later)"] = dropped.get("hydrogens (rebuilt later)", 0) + 1
        elif name in wanted:
            ligand_atoms.append(a)
        elif name in remove:
            dropped[name] = dropped.get(name, 0) + 1
        elif name in conversions:
            converted.setdefault(f"{name} -> {conversions[name]}", set()).add(key(a))
            new = convert(a, conversions[name])
            if new:
                polymer.append(new)
        elif glycans.is_sugar(name) and s["glycans"] != "stop":
            if keep_glycans:
                sugars.append(replace(a, record="ATOM", resname=name))
            else:
                dropped[name] = dropped.get(name, 0) + 1
        elif name in HEAVY_ATOMS or name in NUCLEOTIDES or name in phospho:
            polymer.append(replace(a, record="ATOM"))
        elif name in IONS:
            ions.append(replace(a, resname=name, name=name, element=name.capitalize()))
        elif name in ADDITIVES:
            dropped[name] = dropped.get(name, 0) + 1
        else:
            unknown.setdefault((name, a.chain, a.resid), []).append(a)
    if unknown:
        lines = []
        for (name, chain, resid), group in unknown.items():
            hint = f"; a modified {PARENT[name]}: structure.convert_residues: {{{name}: {PARENT[name]}}}" if name in PARENT else ""
            if glycans.is_sugar(name):
                how = "remove leaves it out; glycans need an AMBER force field" if spec.family != "amber" else \
                    "structure.glycans: keep builds it, remove leaves it out"
                hint = f"; a sugar ({glycans.sugars()[name]['name']}): {how}"
            lines.append(f"{name} {chain}:{resid} ({len(group)} heavy atoms){hint}")
        raise PrepareError("the structure has groups that the spec does not mention:\n  - " + "\n  - ".join(lines)
                           + "\nList each under `ligands` (with its SMILES) to simulate it, or under `structure.remove` "
                             "to leave it out.")
    missing = sorted(wanted - {a.resname.upper() for a in ligand_atoms})
    if missing:
        raise PrepareError(f"ligands: {', '.join(missing)} not found in the selected chains")
    if not polymer:
        raise PrepareError("no protein or nucleic acid left after cleaning; check structure.chains")
    glycan_residues = list(residues(sugars).values())
    if glycan_residues and spec.family != "amber":
        raise PrepareError("structure.glycans: keep: MDBuddy builds glycans with GLYCAM_06j, which is an AMBER force "
                           "field. pdb2gmx cannot make a glycosidic bond, because the CHARMM36 carbohydrates need "
                           "patches it does not apply. Use an AMBER protein force field (ff14SB), or "
                           "`structure.glycans: remove`")
    ligands = list(residues(ligand_atoms).values())
    near = _Near(polymer, COVALENT)
    declared = covalent.declared(spec)
    for l in ligands:
        if any(near(a) for a in l) and l[0].resname.upper() not in declared:
            raise PrepareError(f"ligand {label(key(l[0]), l[0].resname)} is covalently bound to the protein. To build it, say "
                               "which residue it is bonded to and draw the bound form:\n"
                               f"  ligands: [{{resname: {l[0].resname.upper()}, smiles: \"[*]...\", charge: 0, "
                               "covalent: \"A:25\"}}]\n"
                               "The `[*]` marks the bond to the side chain. `structure.remove` leaves it out instead")
    covalent_links = covalent.links(spec, ligands, polymer)
    if covalent_links:
        report_covalent = [{"ligand": l.resname, "residue": label(l.residue, l.residue_name),
                            "bond": f"{l.ligand_atom} - {l.residue_atom}"} for l in covalent_links]
    else:
        report_covalent = []
    solute = polymer + ligand_atoms + ions
    overlapping = 0
    if s["keep_waters"]:
        near = _Near(solute, WATER_SHELL)
        clash = _Near(solute, WATER_CLASH)
        # a crystal water on top of the solute is a second position of an atom of it, not a water: a structure
        # models a partly occupied ligand and a water in the same place, and keeping both ruins the first step
        kept = []
        for w in waters:
            if not near(w) or clash(w):
                overlapping += bool(near(w) and clash(w))
                continue
            if any(_distance2(w, other) < WATER_APART ** 2 for other in kept):
                overlapping += 1
                continue
            kept.append(w)
    else:
        kept = []
    report = {"chains": sorted({a.chain for a in polymer}), "converted": {k: len(v) for k, v in converted.items()},
              "removed": dropped, "ligands": [label(key(l[0]), l[0].resname) for l in ligands],
              "ions": [label(key(a), a.resname) for a in ions],
              "crystal_waters": {"kept": len(kept), "replaced_by_new_solvent": len(waters) - len(kept) - overlapping,
                                 "overlapping_dropped": overlapping},
              "covalent": report_covalent}
    if glycan_residues:
        glycans.check_force_field(spec.ff["protein"])
        units = glycans.tree(glycan_residues, polymer)
        report["glycans"] = glycans.report(units, polymer)
    return Complex([polymer], ligands, ions, kept, glycan_residues), report, header


def _linked(a: list[Atom], b: list[Atom]) -> bool:
    ends, starts = {x.name: x for x in a}, {x.name: x for x in b}
    if "C" in ends and "N" in starts:
        return _distance2(ends["C"], starts["N"]) < PEPTIDE ** 2
    if "O3'" in ends and "P" in starts:
        return _distance2(ends["O3'"], starts["P"]) < PHOSPHODIESTER ** 2
    return False


def split_chains(polymer: list[Atom], header: list[str]) -> tuple[list[list[list[Atom]]], list[dict]]:
    """Unbroken stretches of residues, and the breaks between two stretches of the same protein chain."""
    stretches: list[list[list[Atom]]] = []
    gaps = []
    in_chain: dict[str, list[list[Atom]]] = {}
    for group in residues(polymer).values():
        in_chain.setdefault(group[0].chain, []).append(group)
    unseen = missing_residues(header)
    previous = None
    for group in residues(polymer).values():
        if previous is not None and previous[0].chain == group[0].chain and _linked(previous, group):
            stretches[-1].append(group)
        else:
            if previous is not None and previous[0].chain == group[0].chain and previous[0].resname in HEAVY_ATOMS \
                    and group[0].resname in HEAVY_ATOMS:
                first, last, chain = previous[0].resid, group[0].resid, group[0].chain
                n = last - first - 1
                names = [r for c, i, r in unseen if c == chain and first < i < last]
                if len(names) != n:
                    side = lambda test: [g[0].resname for g in in_chain[chain] if test(g[0].resid)]
                    names = loop_sequence(side(lambda i: i <= first), side(lambda i: i >= last), n, chain, header) if n > 0 else None
                gaps.append({"chain": chain, "after": first, "before": last, "missing": max(n, 0), "sequence": names or None,
                             "stretch": len(stretches)})
            stretches.append([group])
        previous = group
    return stretches, gaps


def _describe(gap: dict) -> str:
    seq = "".join(chemistry_one(n) for n in gap["sequence"]) if gap["sequence"] else "sequence not in the file"
    return f"chain {gap['chain']}: {gap['missing']} residues between {gap['after']} and {gap['before']} ({seq})"


def chemistry_one(name: str) -> str:
    return next((k for k, v in chemistry.ONE.items() if v == name), "X")


def _strip_5prime_phosphate(stretch: list[list[Atom]]) -> int:
    """The force fields end a strand with a 5' OH, but many structures have the phosphate."""
    if stretch[0][0].resname not in NUCLEOTIDES:
        return 0
    before = len(stretch[0])
    stretch[0] = [a for a in stretch[0] if a.name not in ("P", "OP1", "OP2", "OP3", "O1P", "O2P", "O3P")]
    return before - len(stretch[0])


def repair(spec, cx: Complex, header: list[str], work: Path, python: Callable[[], str], lock, entry) -> tuple[Complex, dict]:
    """Mutate, then fill in what is missing: atoms, loops (if asked for) and caps."""
    s = spec.structure
    mutations = [chemistry.parse_mutation(m) for m in s["mutations"]]
    try:
        polymer = chemistry.mutate(cx.polymer, mutations)
    except chemistry.ChemistryError as exc:
        raise PrepareError(str(exc)) from exc
    stretches, gaps = split_chains(polymer, header)
    mode = s["gaps"]
    if gaps and mode == "stop":
        raise PrepareError("the structure has missing loops:\n  - " + "\n  - ".join(map(_describe, gaps))
                           + "\nChoose with structure.gaps: `cap` (close both ends with neutral caps), `build` (model the "
                             "loop; only short ones are reliable) or `charged` (leave charged ends)")
    if mode == "build":
        for g in gaps:
            if not g["sequence"]:
                raise PrepareError(f"structure.gaps: build: the file does not say what is missing in {_describe(g)}. "
                                   "Use a complete PDB file (with REMARK 465 or SEQRES), or `cap`")
            if g["missing"] > s["max_loop"]:
                raise PrepareError(f"structure.gaps: build: {_describe(g)} is longer than structure.max_loop "
                                   f"({s['max_loop']}). A loop this long would be a guess; use `cap`, or model it with a "
                                   "structure prediction program")

    # chains for PDBFixer: one per segment, with what to insert before each residue
    chains: list[list[list[Atom]]] = []
    insert: list[list] = []
    names: list[list[tuple[Key, str]]] = []  # what every residue of the result is called
    built_gaps = {g["stretch"]: g for g in gaps} if mode == "build" else {}
    broken = {g["stretch"] for g in gaps}
    phosphates = sum(_strip_5prime_phosphate(st) for st in stretches)
    for i, st in enumerate(stretches):
        ids = [(key(g[0]), g[0].resname) for g in st]
        if i in built_gaps:
            g = built_gaps[i]
            insert.append([len(chains) - 1, len(chains[-1]), g["sequence"]])
            names[-1] += [((g["chain"], g["after"] + 1 + n, ""), r) for n, r in enumerate(g["sequence"])] + ids
            chains[-1] += st
            continue
        chains.append(list(st))
        names.append(ids)
    if s["termini"] == "capped" or mode == "cap":
        starts = [i for i in range(len(stretches)) if i not in built_gaps]
        for c, i in enumerate(starts):
            if chains[c][0][0].resname not in HEAVY_ATOMS and chains[c][0][0].resname not in PHOSPHO:
                continue
            after = starts[c + 1] if c + 1 < len(starts) else len(stretches)
            n_cap = i in broken or s["termini"] == "capped"
            c_cap = after in broken or s["termini"] == "capped"
            if c_cap:
                last = names[c][-1][0]
                insert.append([c, len(chains[c]), ["NME"]])
                names[c].append(((last[0], last[1] + 1, ""), "NME"))
                chains[c][-1] = [a for a in chains[c][-1] if a.name != "OXT"]
            if n_cap:
                first = names[c][0][0]
                insert.append([c, 0, ["ACE"]])
                names[c].insert(0, ((first[0], first[1] - 1, ""), "ACE"))
    # PDBFixer knows no phosphorylated residues: it repairs the parent, the phosphate is put back afterwards
    plain = lambda r: PHOSPHO.get(r, r)
    flat = [[a for g in ch for a in g] for ch in chains]
    incomplete = cg_prepare.find_incomplete([replace(a, resname=plain(a.resname)) for ch in flat for a in ch])
    report = {"mutations": [str(m) for m in mutations], "gaps": gaps, "gap_treatment": mode if gaps else None,
              "termini": s["termini"], "five_prime_phosphate_atoms_removed": phosphates,
              "rebuilt_residues": [f"{r['chain']}:{r['resname']}{r['resid']}" for r in incomplete],
              "segments": [f"{n[0][0][0]}:{n[0][0][1]}-{n[-1][0][1]}" for n in names]}
    if not incomplete and not insert:
        return Complex(flat, cx.ligands, cx.ions, cx.waters, cx.glycans), report

    work.mkdir(parents=True, exist_ok=True)
    letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"
    extra, lines = {}, []
    for c, ch in enumerate(flat):
        for a in ch:
            name = plain(a.resname)
            if name != a.resname and a.name not in chemistry._BACKBONE + HEAVY_ATOMS[name] + ("OXT",):
                extra.setdefault((c, key(a)), []).append(a)
                continue
            lines.append(replace(a, resname=name, chain=letters[c % len(letters)]).to_pdb_line(len(lines) + 1))
        lines.append("TER")
    (work / "repair_input.pdb").write_text("\n".join(lines + ["END"]) + "\n")
    cfg = {"seed": spec.seed, "input": "repair_input.pdb", "output": "repaired.pdb", "insert": insert,
           "obstacles": [[a.x, a.y, a.z] for l in cx.ligands for a in l] + [[a.x, a.y, a.z] for a in cx.ions]
           + [[a.x, a.y, a.z] for g in cx.glycans for a in g]}
    (work / "repair.json").write_text(json.dumps(cfg, indent=1) + "\n")
    (work / "repair.py").write_text((Path(__file__).parent / "scripts" / "repair.py").read_text())
    from .amber import run_error
    try:
        lock.run(entry, [python(), "repair.py", "repair.json"], cwd=work, log_name="repair.log")
    except CommandError as exc:
        raise PrepareError(run_error(work / "repair.log") or str(exc)) from exc

    done, order = read_pdb(work / "repaired.pdb")[0], []
    for a in done:  # residues in file order; numbers may repeat, so compare with the previous atom
        k = (a.chain, a.resid, a.icode, a.resname)
        if not order or order[-1][0] != k:
            order.append((k, []))
        order[-1][1].append(a)
    flat_names = [(c, n) for c, ns in enumerate(names) for n in ns]
    if len(order) != len(flat_names) or any(k[3] != plain(n[1]) for (k, _), (_, n) in zip(order, flat_names)):
        raise PrepareError(f"the repaired structure does not have the expected residues; see {work / 'repair.log'}")
    segments: list[list[Atom]] = [[] for _ in names]
    for (_, group), (c, (k, resname)) in zip(order, flat_names):
        new = [replace(a, record="ATOM", chain=k[0], resid=k[1], icode=k[2], resname=resname) for a in group]
        segments[c] += new + extra.get((c, k), [])
    result = Complex(segments, cx.ligands, cx.ions, cx.waters, cx.glycans)
    before = {(key(a), a.name) for a in cx.polymer}
    near = _Near([a for l in cx.ligands for a in l], CLASH)
    clashes = sorted({label(key(a), a.resname) for a in result.polymer if (key(a), a.name) not in before and near(a)})
    if clashes:
        raise PrepareError(f"the rebuilt residues {', '.join(clashes)} overlap with a ligand. A smaller residue may fit, "
                           "or remove the ligand and dock it again")
    # a crystal water can sit where a new side chain is now
    near = _Near([a for a in result.polymer if (key(a), a.name) not in before], 2.4)
    result.waters = [w for w in cx.waters if not near(w)]
    report["waters_displaced"] = len(cx.waters) - len(result.waters)
    return result, report


def write_complex(path: Path, cx: Complex, hetero: bool = True) -> None:
    """One PDB file with TER after every segment, for PROPKA and for looking at."""
    lines = []
    for s in cx.segments:
        lines += [a.to_pdb_line(len(lines) + 1 + i) for i, a in enumerate(s)] + ["TER"]
    if hetero:
        for a in [a for g in cx.glycans for a in g] + [a for l in cx.ligands for a in l] + cx.ions + cx.waters:
            lines.append(replace(a, record="HETATM").to_pdb_line(len(lines) + 1))
    path.write_text("\n".join(lines + ["END"]) + "\n")
