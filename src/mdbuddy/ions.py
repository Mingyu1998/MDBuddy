"""Ions kept from the structure (``protein.keep_hetatm: [K]``).

martinize2 has no ions: it deletes them with a warning and then writes nothing. So MDBuddy takes
them out before PDBFixer and martinize2 and puts one Martini bead back at each crystal position.
They get their own moleculetypes (K_BOUND, ...) with a POSRES block, so they are held during
equilibration like the protein, and are free in production.
"""

from __future__ import annotations

from .structure import Atom

# Bead type and charge, as in the ion files MDBuddy pins (martini_v3.0.0_ions_v1.itp and
# martini_v2.0_ions.itp). Neither has potassium: it uses the sodium bead (the Martini 2 file says
# "same particle type would represent HYDRATED POTASSIUM").
MODELS = {
    "martini3": {"NA": ("TQ5", 1), "K": ("TQ5", 1), "CA": ("SD", 2), "CL": ("TQ5", -1), "BR": ("SQ4", -1),
                 "IOD": ("SQ2", -1)},
    "martini2": {"NA": ("Qd", 1), "K": ("Qd", 1), "CA": ("Qd", 2), "CL": ("Qa", -1)},
}
# Monatomic ions of the PDB without a Martini bead in those files
UNSUPPORTED = {"MG", "ZN", "MN", "MN3", "FE", "FE2", "CU", "CU1", "CUA", "NI", "3NI", "CO", "3CO", "CD", "HG", "LI",
               "RB", "CS", "SR", "BA", "TL", "AG", "AU", "PT", "PB", "GD", "GD3", "TB", "YB", "SM", "LA", "F"}
ITP = "bound_ions.itp"


def models(forcefield: str) -> dict[str, tuple[str, int]]:
    from .forcefields import FAMILY
    return MODELS[FAMILY[forcefield]]


def split(atoms: list[Atom], forcefield: str) -> tuple[list[Atom], list[Atom]]:
    """(everything else, ions), the ions sorted by name so that each moleculetype is one block."""
    known = models(forcefield)
    ions = [a for a in atoms if a.record == "HETATM" and a.resname.upper() in known]
    rest = [a for a in atoms if not (a.record == "HETATM" and a.resname.upper() in known)]
    return rest, sorted(ions, key=lambda a: a.resname.upper())


def molecules(ions: list[Atom]) -> list[tuple[str, int]]:
    counts: dict[str, int] = {}
    for a in ions:
        name = f"{a.resname.upper()}_BOUND"
        counts[name] = counts.get(name, 0) + 1
    return list(counts.items())


def itp(ions: list[Atom], forcefield: str) -> str:
    known = models(forcefield)
    out = ["; Ions kept from the input structure (protein.keep_hetatm). Written by MDBuddy.",
           "#ifndef POSRES_FC", "#define POSRES_FC 1000", "#endif", ""]
    for name in dict.fromkeys(a.resname.upper() for a in ions):
        bead, charge = known[name]
        out += ["[ moleculetype ]", "; name nrexcl", f"{name}_BOUND 1", "",
                "[ atoms ]", "; id type resnr residue atom cgnr charge", f"1 {bead} 1 {name} {name} 1 {charge:.1f}", "",
                "#ifdef POSRES", "[ position_restraints ]", "1 1 POSRES_FC POSRES_FC POSRES_FC", "#endif", ""]
    return "\n".join(out)
