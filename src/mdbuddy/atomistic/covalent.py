"""Covalent ligands: a ligand bonded to a side chain, built as one modified residue.

A covalent inhibitor is not a ligand sitting in a pocket; after the reaction it is part of the protein. Neither
half can be parametrised on its own: the cysteine has lost its hydrogen, and the ligand's warhead has become
something else (a nitrile a thioimidate, a chloroacetamide a thioether). So MDBuddy builds the two together as
one residue of the chain:

* a capped model (ACE - the modified residue - NME) is cut out of the structure, with the geometry it has there;
* its charges come from AM1-BCC on that whole model, so the atoms at the junction are fitted in place;
* the backbone keeps the charges of the protein force field, so that the peptide bonds either side are the same
  as everywhere else in the protein, and what is left over is spread over the side chain and the ligand;
* the protein part keeps the force field's atom types and the ligand part gets GAFF ones, which cannot collide:
  GLYCAM and AMBER write them in capitals, GAFF in small letters. The few parameters that span the junction come
  from parmchk2, with its penalty scores, like any other ligand parameter.

What the user has to say is the one thing the structure does not: which molecule the bound form is. The SMILES
holds a `[*]` where the protein's atom sits, and `covalent:` names the residue it is bonded to.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from ..structure import Atom
from .chemistry import Key, key, label

# How long the bond to the side chain may be, in Angstrom. Two sulfurs are further apart than a carbon and an
# oxygen are, and a crystal structure stretches such a bond further still, so the limit follows the elements.
COVALENT = 1.95
SULPHUR = 2.6     # as chemistry.SS_BOND, which finds the disulfides of the protein
# The residues a ligand may be bonded to: the atom it reacts with, and the capped model of the residue with a
# `[*]` where the ligand goes. A residue is here only once a system with it has been built and the engines
# agreed on its energy.
SITES = {
    "CYS": {"atom": "SG", "smiles": "CC(=O)N[C@@H](CS[*])C(=O)NC", "library": "CYX",
            # the hydrogens the force field's own residue has on each atom, in the order the structure gives them
            "hydrogens": {"N": ["H"], "CA": ["HA"], "CB": ["HB2", "HB3"]}},
}
BACKBONE = ("N", "H", "CA", "HA", "C", "O")   # these keep the charges of the protein force field
# the caps of the model, named so that they cannot be confused with an atom of the residue or the ligand
CAP_NAMES = {"before": (("CA", "CAPA"), ("C", "CAPB"), ("O", "OAPB")), "after": (("N", "NAPC"), ("CA", "CAPC"))}
PROTEIN_FF = ("ff14SB",)      # as for glycans: a custom residue has no CMAP, see check_force_field()


class CovalentError(RuntimeError):
    pass


@dataclass
class Link:
    """One covalent ligand and the residue it is part of."""
    resname: str            # of the ligand
    ligand_atom: str        # its atom that is bonded to the protein
    residue: Key            # the amino acid
    residue_name: str
    residue_atom: str       # the side-chain atom the ligand is bonded to

    @property
    def label(self) -> str:
        return f"{self.resname} - {label(self.residue, self.residue_name)}.{self.residue_atom}"


def declared(spec) -> dict:
    """{ligand resname: the residue named in the spec}, for the ligands the spec calls covalent."""
    return {lig["resname"].upper(): lig["covalent"] for lig in spec.ligands if lig.get("covalent")}


def parse_residue(text: str, resname: str) -> tuple:
    """`A:25` or `A:CYS25` -> (chain, number). The residue name, if given, is checked against the structure."""
    body = str(text).strip()
    chain, _, rest = body.partition(":")
    if not rest or not chain:
        raise CovalentError(f"ligands: {resname}: covalent: {text!r} should name the residue as CHAIN:NUMBER, "
                            "for example A:25")
    name = "".join(c for c in rest if c.isalpha()).upper()
    number = "".join(c for c in rest if not c.isalpha())
    if not number.lstrip("-").isdigit():
        raise CovalentError(f"ligands: {resname}: covalent: {text!r} has no residue number")
    return chain.strip(), int(number), name


def units(spec) -> list[str]:
    """The residue names that a covalent ligand turns into, for tleap."""
    return sorted(declared(spec))


def links(spec, ligands: list[list[Atom]], polymer: list[Atom]) -> list[Link]:
    """Find the bond of every ligand the spec calls covalent, and check it is one MDBuddy can build."""
    wanted = declared(spec)
    if not wanted:
        return []
    if spec.family != "amber":
        raise CovalentError("a covalent ligand is built as a modified residue with GAFF parameters, which needs an "
                            "AMBER protein force field (ff14SB). For CHARMM36m the modified residue needs a patch, "
                            "which pdb2gmx does not apply; CHARMM-GUI's PDB Manipulator can")
    check_force_field(spec.ff["protein"])
    by_residue: dict[Key, list[Atom]] = {}
    for a in polymer:
        by_residue.setdefault(key(a), []).append(a)
    names = {k: atoms[0].resname.upper() for k, atoms in by_residue.items()}

    out = []
    copies: dict[str, int] = {}
    for group in ligands:
        copies[group[0].resname.upper()] = copies.get(group[0].resname.upper(), 0) + 1
    for resname, n in sorted(copies.items()):
        if resname in wanted and n > 1:
            raise CovalentError(f"ligands: {resname}: the structure holds {n} copies of it, and MDBuddy builds one "
                                "covalent bond. Keep the chain you want with structure.chains")
    for group in ligands:
        resname = group[0].resname.upper()
        if resname not in wanted:
            continue
        chain, number, given = parse_residue(wanted[resname], resname)
        found = [k for k in by_residue if k[0] == chain and k[1] == number]
        if not found:
            raise CovalentError(f"ligands: {resname}: covalent: there is no residue {chain}:{number} in the structure")
        site = found[0]
        if given and names[site] != given:
            raise CovalentError(f"ligands: {resname}: covalent: {chain}:{number} is a {names[site]}, not a {given}")
        if names[site] not in SITES:
            raise CovalentError(f"ligands: {resname}: covalent: MDBuddy builds a covalent ligand on "
                                + ", ".join(sorted(SITES)) + f" only, and {label(site, names[site])} is a "
                                f"{names[site]}. Every other residue needs parameters MDBuddy has not checked")
        atom = SITES[names[site]]["atom"]
        target = next((a for a in by_residue[site] if a.name == atom), None)
        if target is None:
            raise CovalentError(f"ligands: {resname}: {label(site, names[site])} has no {atom} in the structure")
        close = [a for a in group if _distance(a, target) < _limit(a, target)]
        if len(close) != 1:
            other = [f"{a.name} at {_distance(a, target):.2f} A" for a in sorted(group, key=lambda a: _distance(a, target))[:3]]
            raise CovalentError(f"ligands: {resname}: {len(close)} of its atoms are bonded to "
                                f"{label(site, names[site])}.{atom}; exactly one has to be. The closest are "
                                + ", ".join(other))
        elsewhere = [f"{label(key(a), a.resname)}.{a.name}" for a in polymer
                     if key(a) != site and any(_distance(a, b) < _limit(a, b) for b in group)
                     and a.name not in ("N", "C", "O", "CA")]
        if elsewhere:
            raise CovalentError(f"ligands: {resname}: it is also bonded to {', '.join(sorted(set(elsewhere))[:4])}. "
                                "MDBuddy builds one bond to the protein, not a cross-link")
        out.append(Link(resname, close[0].name, site, names[site], atom))
    missing = sorted(set(wanted) - {l.resname for l in out})
    if missing:
        raise CovalentError(f"ligands: {', '.join(missing)}: covalent is set, but no such ligand is in the structure")
    return out


def _distance(a: Atom, b: Atom) -> float:
    return ((a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2) ** 0.5


def _limit(a: Atom, b: Atom) -> float:
    """How far apart these two atoms may be and still be bonded."""
    elements = {(a.element or a.name[:1]).upper(), (b.element or b.name[:1]).upper()}
    return SULPHUR if elements == {"S"} else COVALENT


def smiles_of(spec, resname: str) -> str:
    """The SMILES of the bound form, which has to mark the bond to the protein with a single `[*]`."""
    text = next(lig["smiles"] for lig in spec.ligands if lig["resname"].upper() == resname)
    marks = text.count("[*]") + text.count("(*)") + sum(1 for i, c in enumerate(text)
                                                        if c == "*" and text[max(0, i - 1):i] not in ("[", "("))
    if text.count("[*]") != 1 or marks != 1:
        raise CovalentError(f"ligands: {resname}: the SMILES of a covalent ligand marks the bond to the protein with "
                            "one `[*]`, which stands for the side-chain atom it is bonded to. Write the molecule as "
                            "it is *after* the reaction: a nitrile that has become a thioimidate, a chloroacetamide "
                            "that has lost its chlorine")
    return text


def model_atoms(link: Link, polymer: list[Atom], ligand: list[Atom]) -> tuple[list[Atom], dict]:
    """The atoms of the capped model: ACE, the residue with its ligand, NME - cut out of the structure.

    The caps are made from the backbone of the residues either side, so the model has the geometry of the
    structure. Returns the atoms and {ligand atom: its name in the model}, which differs where a ligand atom is
    called the same as one of the residue's.
    """
    from dataclasses import replace
    by_residue: dict[Key, list[Atom]] = {}
    for a in polymer:
        by_residue.setdefault(key(a), []).append(a)
    order = list(by_residue)
    here = order.index(link.residue)
    residue = [a for a in by_residue[link.residue] if a.name != _hydrogen_of(link.residue_atom)]
    taken = {a.name for a in residue}
    rename, ligand_atoms = {}, []
    for a in ligand:
        name = a.name
        if name in taken or name in ("CH3", "HH31", "HH32", "HH33"):
            name = _free_name(name, taken)
            rename[a.name] = name
        taken.add(name)
        ligand_atoms.append(replace(a, name=name, resname=link.resname, record="ATOM"))

    atoms, caps = [], []
    if here > 0:  # the cap before: the previous residue's CA becomes a methyl, its C and O stay
        before = {a.name: a for a in by_residue[order[here - 1]]}
        if {"CA", "C", "O"} <= set(before):
            atoms += [replace(before[old], name=new, resname="CAP") for old, new in CAP_NAMES["before"]]
            caps += [new for _, new in CAP_NAMES["before"]]
    atoms += residue + ligand_atoms
    if here + 1 < len(order):  # the cap after: the next residue's N and CA
        after = {a.name: a for a in by_residue[order[here + 1]]}
        if {"N", "CA"} <= set(after):
            atoms += [replace(after[old], name=new, resname="CAP") for old, new in CAP_NAMES["after"]]
            caps += [new for _, new in CAP_NAMES["after"]]
    if len(caps) != 5:
        raise CovalentError(f"ligands: {link.resname}: {label(link.residue, link.residue_name)} is at the end of a "
                            "chain, or the residue next to it has no backbone. MDBuddy needs a residue on both "
                            "sides to cut a capped model out of the structure")
    return atoms, rename


def _hydrogen_of(atom: str) -> str:
    """The hydrogen the side-chain atom loses when the ligand takes its place (HG on a cysteine's SG)."""
    return "H" + atom[1:]


def _free_name(name: str, taken: set) -> str:
    for suffix in "ABCDEFGHIJKLMNOPQRSTUVWXYZ":
        new = (name[:3] + suffix) if len(name) >= 4 else name + suffix
        if new not in taken:
            return new
    raise CovalentError(f"no free atom name for {name}")


def check_force_field(protein_ff: str) -> None:
    if protein_ff not in PROTEIN_FF:
        raise CovalentError(
            f"forcefield.protein: {protein_ff} cannot be used with a covalent ligand: the modified residue is built "
            f"as a residue of its own, and only {' or '.join(PROTEIN_FF)} treats every residue of the protein the "
            "same way then. With ff19SB this one residue would be the only one without a CMAP correction. Use "
            "forcefield: {protein: ff14SB}")


def job(spec, link: Link, polymer: list[Atom], ligand: list[Atom], library: Path) -> tuple[list[Atom], dict]:
    """The atoms of the capped model and the configuration for scripts/covalent.py."""
    site = SITES[link.residue_name]
    atoms, rename = model_atoms(link, polymer, ligand)
    ligand_smiles = smiles_of(spec, link.resname)
    lig = next(l for l in spec.ligands if l["resname"].upper() == link.resname)
    config = {"resname": link.resname, "unit": link.resname, "charge": lig["charge"],
              "model": f"{link.resname}_model.pdb", "residue_smiles": site["smiles"], "ligand_smiles": ligand_smiles,
              "library": str(library), "library_residue": site["library"], "hydrogen_names": site["hydrogens"],
              "backbone": list(BACKBONE), "caps": [a.name for a in atoms if a.resname == "CAP"],
              "renamed_atoms": rename, "bond": [link.residue_atom, link.ligand_atom]}
    return atoms, config


def merge(spec, cx):
    """The complex with every covalent ligand merged into its residue, which then carries the ligand's name.

    tleap builds that residue from one unit, so the atoms at the junction keep the charges that were fitted for
    them. Returns the new complex and the links that were found."""
    from dataclasses import replace
    found = links(spec, cx.ligands, cx.polymer)
    if not found:
        return cx, []
    extra = {}
    for link in found:
        ligand = next(g for g in cx.ligands if g[0].resname.upper() == link.resname)
        _, rename = model_atoms(link, cx.polymer, ligand)
        extra[link.residue] = (link.resname, [replace(b, record="ATOM", resname=link.resname,
                                                      name=rename.get(b.name, b.name)) for b in ligand])
    segments = []
    for segment in cx.segments:
        out = []
        for i, a in enumerate(segment):
            here = key(a)
            out.append(replace(a, resname=extra[here][0]) if here in extra else a)
            if here in extra and (i + 1 == len(segment) or key(segment[i + 1]) != here):
                out += [replace(b, chain=a.chain, resid=a.resid, icode=a.icode) for b in extra[here][1]]
        segments.append(out)
    rest = [g for g in cx.ligands if g[0].resname.upper() not in {l.resname for l in found}]
    return type(cx)(segments, rest, cx.ions, cx.waters, cx.glycans), found


def report(links: list[Link], results: list[dict]) -> list[dict]:
    """What the build report says about the covalent ligands."""
    by_name = {r.get("resname"): r for r in results}
    out = []
    for link in links:
        row = by_name.get(link.resname, {})
        out.append({"ligand": link.resname, "bond": f"{link.ligand_atom} - {link.residue_atom}",
                    "residue": label(link.residue, link.residue_name), "unit": row.get("unit"),
                    "charge_shift_per_atom": row.get("charge_shift_per_atom"),
                    "highest_penalty": row.get("highest_penalty")})
    return out
