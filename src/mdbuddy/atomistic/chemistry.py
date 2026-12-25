"""Decisions about the chemistry of the protein: mutations, protonation states, histidine tautomers, disulfides.

States have the AMBER names (ASH, GLH, HID, HIE, HIP, LYN, CYM, CYX); ``CHARMM_NAMES`` translates them.
"""

from __future__ import annotations

import re
from collections import OrderedDict
from dataclasses import dataclass, replace
from typing import Iterable, Optional

from ..prepare import _BACKBONE, HEAVY_ATOMS
from ..structure import Atom

ONE = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS",
       "I": "ILE", "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
       "Y": "TYR", "V": "VAL"}
PHOSPHO = {"SEP": "SER", "TPO": "THR", "PTR": "TYR"}
STATES = {"ASP": ("ASP", "ASH"), "GLU": ("GLU", "GLH"), "HIS": ("HID", "HIE", "HIP"), "LYS": ("LYS", "LYN"),
          "CYS": ("CYS", "CYM", "CYX")}
STATE_NAMES = [state for states in STATES.values() for state in states]
PARENT = {**{state: res for res, states in STATES.items() for state in states}, "HIS": "HIS"}
CHARGE = {"ASP": -1, "ASH": 0, "GLU": -1, "GLH": 0, "HID": 0, "HIE": 0, "HIP": 1, "LYS": 1, "LYN": 0, "CYS": 0,
          "CYM": -1, "CYX": 0}
CHARMM_NAMES = {"ASH": "ASPP", "GLH": "GLUP", "HID": "HSD", "HIE": "HSE", "HIP": "HSP", "LYN": "LSN", "CYX": "CYS2",
                "CYM": "CYM"}
METALS = {"ZN", "FE", "FE2", "CU", "CU1", "NI", "CO", "MN", "MG", "CA", "CD"}
SS_BOND = 2.5  # Angstrom between two SG atoms
# pH units: closer than this to the pKa, the other state is likely enough to be worth a look. An ordinary
# histidine has a pKa of 6 to 6.5, so with the wider limit every one of them would be reported at pH 7.
UNCERTAIN, UNCERTAIN_HIS = 1.0, 0.5


class ChemistryError(ValueError):
    pass


Key = tuple  # (chain, resid, insertion code)


def key(a: Atom) -> Key:
    return a.chain, a.resid, a.icode


def label(k: Key, resname: str = "") -> str:
    return f"{k[0]}:{resname}{k[1]}{k[2]}"


def residues(atoms: Iterable[Atom]) -> "OrderedDict[Key, list[Atom]]":
    out: "OrderedDict[Key, list[Atom]]" = OrderedDict()
    for a in atoms:
        out.setdefault(key(a), []).append(a)
    return out


def parse_residue(text) -> Key:
    m = re.match(r"^([A-Za-z0-9]):(-?\d+)([A-Za-z]?)$", str(text).strip())
    if not m:
        raise ChemistryError(f"{text!r} should be CHAIN:NUMBER, e.g. A:35")
    return m.group(1), int(m.group(2)), m.group(3)


@dataclass(frozen=True)
class Mutation:
    key: Key
    old: str
    new: str

    def __str__(self) -> str:
        return f"{self.key[0]}:{self.old}{self.key[1]}{self.key[2]} -> {self.new}"


def parse_mutation(text) -> Mutation:
    m = re.match(r"^([A-Za-z0-9]):([A-Z])(-?\d+)([A-Z]|SEP|TPO|PTR)$", str(text).strip())
    if not m or m.group(2) not in ONE or (len(m.group(4)) == 1 and m.group(4) not in ONE):
        raise ChemistryError(f"{text!r} should be CHAIN:OLD+NUMBER+NEW, e.g. A:L99A (or A:S45SEP for a phosphoserine)")
    old, new = ONE[m.group(2)], ONE.get(m.group(4), m.group(4))
    if old == new:
        raise ChemistryError(f"{text!r} changes nothing")
    if new in PHOSPHO and PHOSPHO[new] != old:
        raise ChemistryError(f"{text!r}: {new} is a phosphorylated {PHOSPHO[new]}, not {old}")
    return Mutation((m.group(1), int(m.group(3)), ""), old, new)


def check_state(state) -> str:
    if state not in STATE_NAMES:
        raise ChemistryError(f"unknown state {state!r}; use one of {', '.join(STATE_NAMES)}")
    return PARENT[state]


def mutate(atoms: list[Atom], mutations: Iterable[Mutation]) -> list[Atom]:
    """Rename the residues and keep the atoms both side chains share; the repair step builds the rest."""
    todo = {m.key: m for m in mutations}
    found = residues(atoms)
    for m in todo.values():
        if m.key not in found:
            raise ChemistryError(f"mutation {m}: residue {label(m.key)} is not in the selected chains")
        name = found[m.key][0].resname
        if name != m.old:
            raise ChemistryError(f"mutation {m}: residue {label(m.key)} is {name}, not {m.old}. "
                                 "Is the numbering the one used in the PDB file?")
    out = []
    for a in atoms:
        m = todo.get(key(a))
        if m is None:
            out.append(a)
            continue
        parent = PHOSPHO.get(m.new, m.new)
        # beyond CB the same name can sit in another place (e.g. CG1 of ILE and VAL), so stop there
        keep = set(_BACKBONE) | {"OXT"} | (set() if "GLY" in (m.old, parent) else {"CB"})
        if parent == m.old and m.new in PHOSPHO:
            keep |= set(HEAVY_ATOMS[parent])
        if a.name in keep:
            out.append(replace(a, resname=m.new))
    return out


def _distance(a: Atom, b: Atom) -> float:
    return ((a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2) ** 0.5


def disulfides(atoms: list[Atom], setting="auto") -> list[tuple[Key, Key]]:
    sg = {key(a): a for a in atoms if a.name == "SG" and a.resname in STATES["CYS"]}
    if setting == "none":
        return []
    if setting != "auto":
        pairs = [(parse_residue(a), parse_residue(b)) for a, b in setting]
        for k in (k for p in pairs for k in p):
            if k not in sg:
                raise ChemistryError(f"structure.disulfides: {label(k)} is not a cysteine in the structure")
        for a, b in pairs:
            if _distance(sg[a], sg[b]) > 3.0:
                raise ChemistryError(f"structure.disulfides: the sulfurs of {label(a)} and {label(b)} are "
                                     f"{_distance(sg[a], sg[b]):.1f} A apart, too far for a bond")
        return pairs
    out, used = [], set()
    for i, (k, a) in enumerate(sg.items()):
        near = [(m, _distance(a, b)) for m, b in list(sg.items())[i + 1:] if m not in used]
        near = sorted((d, m) for m, d in near if d < SS_BOND)
        if near and k not in used:
            out.append((k, near[0][1]))
            used |= {k, near[0][1]}
    return out


def parse_propka(text: str) -> list[dict]:
    """The sites of a PROPKA 3 ``.pka`` file: residue, pKa and how buried it is."""
    if "SUMMARY OF THIS PREDICTION" not in text:
        raise ChemistryError("the PROPKA output has no summary; see propka.log")
    buried = {}
    for m in re.finditer(r"^(ASP|GLU|HIS|LYS|CYS|TYR|ARG)\s+(-?\d+)\s+(\S)\s+-?[\d.]+\*?\s+(\d+) %", text, re.M):
        buried[m.group(3), int(m.group(2)), m.group(1)] = int(m.group(4))
    sites = []
    for line in text.split("SUMMARY OF THIS PREDICTION")[1].splitlines():
        m = re.match(r"\s+(ASP|GLU|HIS|LYS|CYS|TYR|ARG)\s+(-?\d+)\s+(\S)\s+(-?[\d.]+)", line)
        if m:
            name, resid, chain, pka = m.group(1), int(m.group(2)), m.group(3), float(m.group(4))
            sites.append({"resname": name, "chain": chain, "resid": resid, "pka": pka,
                          "buried_percent": buried.get((chain, resid, name))})
    return sites


def tautomer(his: list[Atom], others: list[Atom]) -> tuple[str, str]:
    """(HID or HIE, why) from what surrounds the two ring nitrogens. HIE, the more common one in water, is the default."""
    rings = {a.name: a for a in his}
    if "ND1" not in rings or "NE2" not in rings:
        return "HIE", "default"
    acceptor = {"ND1": 9.9, "NE2": 9.9}  # nearest atom that takes a hydrogen bond, Angstrom
    donor = dict(acceptor)               # nearest atom that gives one
    for a in others:
        for n in acceptor:
            d = _distance(a, rings[n])
            if d > 3.5:
                continue
            if a.resname in METALS and d < 2.8:
                other = "HIE" if n == "ND1" else "HID"
                return other, f"{n} binds {a.resname}"
            if a.element == "O" and a.name not in ("OG", "OG1", "OH") and a.record == "ATOM":
                acceptor[n] = min(acceptor[n], d)
            elif a.element == "N" and a.name not in ("ND1", "NE2") and a.record == "ATOM":
                donor[n] = min(donor[n], d)
    # the nitrogen that carries the hydrogen should sit next to an acceptor, the other next to a donor
    hid = (acceptor["ND1"] < 9) + (donor["NE2"] < 9)
    hie = (acceptor["NE2"] < 9) + (donor["ND1"] < 9)
    if hid > hie:
        n, d = ("ND1", acceptor["ND1"]) if acceptor["ND1"] < 9 else ("NE2", donor["NE2"])
        return "HID", f"hydrogen bond at {n} ({d:.1f} A)"
    if hie > hid:
        n, d = ("NE2", acceptor["NE2"]) if acceptor["NE2"] < 9 else ("ND1", donor["ND1"])
        return "HIE", f"hydrogen bond at {n} ({d:.1f} A)"
    return "HIE", "default" if not hid else "both nitrogens could carry the hydrogen"


def decide_states(atoms: list[Atom], sites: list[dict], ph: float, overrides: dict, bonds: list[tuple[Key, Key]],
                  terminal: frozenset = frozenset()) -> list[dict]:
    """One record per titratable residue: its state, its pKa and why. ``terminal`` residues keep the standard
    state of ASP, GLU, LYS and CYS, because the AMBER force fields have no neutral versions of them."""
    res = residues(a for a in atoms)
    pka = {(s["chain"], s["resid"], s["resname"]): s for s in sites}
    wanted = {parse_residue(k): v for k, v in overrides.items()}
    bonded = {k for pair in bonds for k in pair}
    out = []
    for k, group in res.items():
        parent = PARENT.get(group[0].resname)
        if parent is None or group[0].record != "ATOM":
            continue
        site = pka.get((k[0], k[1], parent), {})
        p = site.get("pka")
        rec = {"residue": label(k, parent), "key": list(k), "pka": p, "buried_percent": site.get("buried_percent")}
        others = [a for a in atoms if key(a) != k] if parent == "HIS" else []
        if k in bonded:
            state, why = "CYX", "disulfide bond"
        elif k in wanted:
            state, why = wanted.pop(k), "set in the spec"
            if PARENT[state] != parent:
                raise ChemistryError(f"structure.protonation: {label(k)} is {parent}, which cannot be {state}")
            if state == "CYX":
                raise ChemistryError(f"structure.protonation: {label(k)}: use structure.disulfides for bonded cysteines")
        elif parent == "HIS":
            state, why = tautomer(group, others)
            if p is not None and p > ph and "binds" not in why:
                state, why = "HIP", f"pKa {p:.1f} is above pH {ph:g}"
        elif p is None:
            state, why = STATES[parent][0], "standard state"
        elif parent in ("ASP", "GLU") and p > ph:
            state, why = STATES[parent][1], f"pKa {p:.1f} is above pH {ph:g}"
        elif parent in ("LYS", "CYS") and p < ph:
            state, why = STATES[parent][1], f"pKa {p:.1f} is below pH {ph:g}"
        else:
            state, why = STATES[parent][0], "standard state"
        if k in terminal and state in ("ASH", "GLH", "LYN", "CYM"):
            rec["wanted"] = state
            state, why = STATES[parent][0], f"{state} is not available at a chain end"
        usual = STATES[parent][0] if parent != "HIS" else None
        rec.update({"state": state, "why": why,
                    "unusual": state != usual and state not in ("HID", "HIE", "CYX") or "wanted" in rec,
                    "uncertain": p is not None and parent != "CYS" and "set in" not in why
                    and abs(p - ph) < (UNCERTAIN_HIS if parent == "HIS" else UNCERTAIN)})
        out.append(rec)
    if wanted:
        raise ChemistryError("structure.protonation: no titratable residue at " + ", ".join(label(k) for k in wanted))
    for s in sites:  # the force fields have no charged tyrosine or neutral arginine: say so
        if s["resname"] == "TYR" and s["pka"] < ph or s["resname"] == "ARG" and s["pka"] < ph:
            out.append({"residue": f"{s['chain']}:{s['resname']}{s['resid']}", "key": [s["chain"], s["resid"], ""],
                        "pka": s["pka"], "buried_percent": s["buried_percent"], "state": s["resname"],
                        "why": f"pKa {s['pka']:.1f} is below pH {ph:g}, but the force field has only the standard state",
                        "unusual": True, "uncertain": True})
    return out


def apply_states(atoms: list[Atom], states: list[dict]) -> list[Atom]:
    names = {tuple(s["key"]): s["state"] for s in states if s["state"] in STATE_NAMES}
    return [replace(a, resname=names[key(a)]) if a.record == "ATOM" and key(a) in names else a for a in atoms]
