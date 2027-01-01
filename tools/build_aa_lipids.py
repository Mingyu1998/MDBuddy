#!/usr/bin/env python3
"""Write src/mdbuddy/data/aa_lipids.json: the lipids an all-atom build can really make.

A lipid has to pass two steps, and both decide:

* packmol-memgen must be able to pack it (`--available_lipids`, which also gives its charge). Its list of
  experimental lipids (`--available_lipids_all`) is left out: those have no published parameters.
* the force field must be able to build it:
  - AMBER: `charmmlipid2amber.csv` of AmberTools turns the packed lipid into Lipid21 residues. A name that is
    not in that table loses atoms or stops tleap, even though packmol-memgen offers it.
  - CHARMM36: the residue must be in the .rtp files of the GROMACS port, because pdb2gmx builds its topology.
    Releases differ a little; the one used here is written into the file.

usage: python tools/build_aa_lipids.py [--amber PREFIX] [--charmm CHARMM36.ff] [--check]
       --amber   the conda environment with packmol-memgen and AmberTools (default: MDBUDDY_AMBER)
       --charmm  the charmm36-....ff folder of the GROMACS port (default: a folder in MDBUDDY_CHARMM)
       --check   do not write; only say whether the file still matches the tools
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "src" / "mdbuddy" / "data" / "aa_lipids.json"
IONS = {"CAL", "CLA", "MG", "POT", "SOD", "TIP3", "TIP3P", "WAT", "NA", "K", "CL"}
# Lipids that pass both steps but that MDBuddy still refuses, with the reason. Tested by hand; remove one from
# here and build a bilayer of it when a newer AmberTools or port arrives.
REFUSED = {
    "PSM": "the packing leaves a third of them overlapping, and the Lipid21 residues of a sphingomyelin cancel only "
           "to 1.6e-4, which GROMACS refuses (tested with AmberTools 25)",
    "SSM": "same as PSM",
}


def packable(prefix: Path) -> dict[str, int]:
    """{name: charge} of every lipid packmol-memgen can pack, its experimental ones left out."""
    # it prints the list and exits with status 1, so the status says nothing; it also drops a log file
    # wherever it runs, so it runs in a directory of its own
    with tempfile.TemporaryDirectory() as tmp:
        text = subprocess.run([str(prefix / "bin" / "packmol-memgen"), "--available_lipids"], stdout=subprocess.PIPE,
                              stderr=subprocess.DEVNULL, text=True, cwd=tmp).stdout
    out = {}
    for line in text.splitlines():
        f = line.split()
        if len(f) >= 2 and re.fullmatch(r"[0-9A-Za-z]{3,6}", f[0]) and re.fullmatch(r"[+-]?\d+", f[1]) \
                and "SIRAH" not in line:  # those are coarse-grained
            out[f[0]] = int(f[1])
    if len(out) < 100:
        sys.exit(f"packmol-memgen listed only {len(out)} lipids; has its output changed?")
    return out


def charmm_format(prefix: Path) -> set[str]:
    """The lipids packmol-memgen can write in CHARMM naming: memgen.parm marks each one Y or N.

    Without this the packing stops with "Lipid X not available in CHARMM format"."""
    found = sorted(prefix.glob("**/data/memgen.parm")) or sorted(prefix.glob("**/memgen.parm"))
    if not found:
        sys.exit(f"no memgen.parm under {prefix}: is packmol-memgen installed there?")
    out = set()
    for line in found[0].read_text().splitlines():
        f = line.split()
        if line.startswith("#") or len(f) < 12:
            continue
        flag = next((x for x in f[7:13] if x in ("Y", "N")), None)
        if flag == "Y":
            out.add(f[0])
    if len(out) < 20:
        sys.exit("memgen.parm: could not read the CHARMM column")
    return out


def convertible(prefix: Path) -> tuple[set[str], str]:
    """The names charmmlipid2amber.csv can turn into Lipid21 residues, and the version it states."""
    found = sorted(prefix.glob("**/charmmlipid2amber.csv"))
    if not found:
        sys.exit(f"no charmmlipid2amber.csv under {prefix}: is this an AmberTools environment?")
    lines = found[0].read_text().splitlines()
    version = lines[0].strip()
    names = {l.split(",")[0].strip() for l in lines[2:] if l.strip()}
    return {n for n in names if n not in IONS}, version


def in_port(folder: Path) -> set[str]:
    """The residues the .rtp files of the CHARMM36 port define."""
    out: set[str] = set()
    for rtp in sorted(folder.glob("*.rtp")):
        out |= set(re.findall(r"(?m)^\[ (\S+) \]", rtp.read_text()))
    if not out:
        sys.exit(f"no .rtp files with residues in {folder}")
    return out


def charmm_folder(given: str | None) -> Path:
    for candidate in (given, os.environ.get("MDBUDDY_CHARMM")):
        if not candidate:
            continue
        path = Path(candidate).expanduser()
        if (path / "lipid.rtp").is_file() or (path / "merged.rtp").is_file():
            return path
        found = sorted(path.glob("charmm36*.ff"))
        if found:
            return found[-1]
    sys.exit("give the CHARMM36 port with --charmm (the charmm36-....ff folder), or set MDBUDDY_CHARMM")


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--amber", default=os.environ.get("MDBUDDY_AMBER") or os.environ.get("AMBERHOME"))
    p.add_argument("--charmm")
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    if not args.amber:
        sys.exit("give the AmberTools environment with --amber, or set MDBUDDY_AMBER")
    prefix, port = Path(args.amber).expanduser(), charmm_folder(args.charmm)

    packs = packable(prefix)
    amber_names, csv_version = convertible(prefix)
    charmm_names = charmm_format(prefix)
    residues = in_port(port)
    amber = {n: q for n, q in sorted(packs.items()) if n in amber_names and n not in REFUSED}
    charmm = {n: q for n, q in sorted(packs.items()) if n in residues and n in charmm_names and n not in REFUSED}
    if not amber or not charmm:
        sys.exit(f"nothing to write: {len(amber)} AMBER and {len(charmm)} CHARMM lipids")
    data = {
        "_about": [
            "Lipids an all-atom MDBuddy build can make. Generated by tools/build_aa_lipids.py; do not edit by hand.",
            "A name is here only if packmol-memgen can pack it and the force field can build it:",
            "  amber  - charmmlipid2amber.csv turns it into Lipid21 residues for tleap",
            "  charmm - packmol-memgen can write it in CHARMM naming (memgen.parm) and the residue is in the",
            "           .rtp files of the GROMACS port",
            "The value is the charge of the lipid. 'refused' lists the ones left out although both steps can do them.",
        ],
        "sources": {"packmol_memgen_lipids": len(packs), "charmmlipid2amber": csv_version, "charmm_port": port.name},
        "refused": REFUSED,
        "amber": amber, "charmm": charmm,
    }
    text = json.dumps(data, indent=1) + "\n"
    if args.check:
        same = OUT.is_file() and json.loads(OUT.read_text()) == data
        print(f"{OUT.name}: {'up to date' if same else 'DIFFERS from the installed tools'} "
              f"({len(amber)} AMBER, {len(charmm)} CHARMM lipids, port {port.name})")
        return 0 if same else 1
    OUT.write_text(text)
    print(f"wrote {OUT}: {len(amber)} AMBER and {len(charmm)} CHARMM lipids (port {port.name}, {csv_version})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
