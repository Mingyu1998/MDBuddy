# Ligands

The protein force field decides which parameters a ligand gets. The two families must not be mixed.

| | AMBER (ff19SB, ff14SB, ...) | CHARMM36m |
|---|---|---|
| Ligand force field | GAFF2 (or `ligand: gaff`) | CGenFF |
| Atom types and parameters | antechamber and parmchk2, part of the build | the CGenFF program, a separate step, see below |
| Charges | AM1-BCC | CGenFF |
| Engines | GROMACS, AMBER, OpenMM | the same; without AMBER for Cl, Br or I on an aromatic ring (lone pairs) |

In both, the SMILES and the charge in the spec are compared with the structure (connections, stereochemistry,
number of electrons), hydrogens are added, and the atoms keep the names of the PDB file. Hydrogens are H1, H2, ...

## CHARMM36m: the CGenFF stream file

MDBuddy does not assign CGenFF parameters itself: only the CGenFF program does that. If the program is installed
(`cgenff` on PATH, `MDBUDDY_CGENFF`, or `SILCSBIODIR`), the build runs it. Otherwise:

1. Write the spec without the file and build. The build stops at the ligands and names the mol2 files it has
   written, with all hydrogens and bond orders.
2. The user uploads each mol2 file to the CGenFF server (<https://cgenff.silcsbio.com>, free accounts for academic e-mail addresses) and
   saves the stream file (`.str`) next to the spec. Do not upload for the user: the molecule may be confidential.
3. Name the file in the spec and build again with `--force`:

```yaml
ligands: [{resname: BNZ, smiles: "c1ccccc1", charge: 0, cgenff: BNZ.str}]
forcefield: {protein: charmm36m, charmm_dir: ~/forcefields/charmm36-jul2022.ff}
```

A stream file that was made from another mol2 file works too: atoms are matched by name, or else by their connections.
MDBuddy then checks charge, elements and atom types, and stops if a parameter is in neither the stream file nor the
CHARMM36 port. It says so if the two are for different versions of CGenFF: the stream file names its version in the first lines,
and the newer ports exist for more than one (`..._cgenff-4.6.ff`, `..._cgenff-5.0.ff`). Take the port that matches.

**Lone pairs.** From version 4, CGenFF puts a massless charge next to aromatic Cl, Br and I. GROMACS and OpenMM have it; the
translation to AMBER cannot carry it, so the build asks you to leave `amber` out of `simulation.engines`.

## Covalent ligands

A covalent inhibitor is not a ligand in a pocket any more: after the reaction it is part of the protein. MDBuddy
builds it and its residue as **one residue of the chain**.

```yaml
ligands:
  - resname: LIG
    smiles: "[*]CC(=O)Nc1ccccc1"   # the bound form, with [*] where it joins the side chain
    charge: 0                      # of the ligand part, as drawn
    covalent: "A:CYS25"            # or A:25; MDBuddy checks the residue and the bond in the structure
forcefield: {protein: ff14SB}      # a covalent ligand needs ff14SB
```

Two things only the user knows:

- **The bound form.** The warhead has reacted: a nitrile has become a thioimidate, a chloroacetamide has lost its
  chlorine, an epoxide has opened. The structure does not say which; a PDB file often still holds the free
  ligand's component, sometimes with the leaving group still in its formula. Draw the molecule as it is
  *after* the reaction, and put `[*]` where the protein's atom sits. Show the user what you wrote and why.
- **The residue.** `covalent:` names it. MDBuddy finds the bond in the structure and stops if it is not there,
  if more than one atom is bonded, or if the ligand is bonded to a second residue as well.

What the build does with it:

| Step | |
|---|---|
| Capped model | ACE - the residue with its ligand - NME, cut out of the structure with the geometry it has there |
| Charges | AM1-BCC on that whole model, so the atoms at the junction are fitted in place |
| Backbone | keeps the charges of the protein force field, so the peptide bonds either side are as everywhere else; what is left over is spread over the side chain and the ligand, and the build says how much that was |
| Atom types | the protein part keeps the force field's own (capitals), the ligand part gets GAFF's (small letters); they cannot collide |
| New parameters | only what spans the junction, from parmchk2, with its penalty scores |
| In the files | one residue, named after the ligand, in the chain; `residues.csv` shows it |

Limits, to say plainly: **cysteine only** (the residue whose parameters were checked here), one bond, one copy
(keep the chain you want with `structure.chains`), and an AMBER force field. CHARMM36m would need a patch, which
`pdb2gmx` does not apply.

If the charges matter for what is being measured, `ligands: qm: charges` replaces the AM1-BCC set with a fitted
one; the build writes `qm/request.json` for the whole modified residue.

## Penalties: tell the user about them

Parameters that the force field lacks are borrowed from similar molecules, with a score for how similar.

| | fine | check it | do not trust it |
|---|---|---|---|
| CGenFF (parameters and charges) | below 10 | 10 to 50 | above 50 |
| GAFF (parmchk2) | below 100 | above 100 | "no parameters", the build stops |

The scales are not comparable with each other. A borrowed torsion matters when the ligand can turn around that bond.

## Better parameters from quantum chemistry (QM)

MDBuddy runs no QM program. It has a fixed place for the work, before and after:

**Out:** every build writes `04_ligands/NAME/qm/`:

- `NAME.xyz`: the geometry from the structure, with hydrogens. It is not optimised.
- `request.json`: charge and multiplicity, the atoms with names, types and charges, and `borrowed_parameters`, sorted by penalty,
  with the atoms of each. These are the torsions, angles and bonds that are worth fitting.

**In:** `qm` in the spec, with one or both files. They replace the automatic values:

```yaml
ligands:
  - resname: LIG
    smiles: "..."
    charge: 0
    qm: {charges: LIG_resp.txt, parameters: LIG_fit.frcmod}
```

| File | Format |
|---|---|
| `charges` | a mol2 file, or lines with an atom name and a charge (`#` starts a comment). All atoms, names as in `request.json` |
| `parameters`, AMBER | an frcmod file with the atom types of `request.json` |
| `parameters`, CHARMM36m | a CHARMM parameter file (`.prm` or `.str`): BONDS, ANGLES, DIHEDRALS, IMPROPERS in kcal/mol and Angstrom |

The build stops if the charges do not add up, or if a parameter fits no atoms of the ligand: a typing error would otherwise
go unnoticed. With `qm: charges`, AM1-BCC is not run, which also helps for molecules on which it fails.

Points to raise with the user:

- **Charges must follow the force field.** AMBER: RESP at HF/6-31G*, on an optimised geometry. CGenFF charges are fitted to
  the interaction with water molecules (HF/6-31G*, scaled), so RESP charges do not belong there.
- Fit torsions after the charges, because they depend on them.
- In AMBER, parameters are found by atom type: a fitted torsion also changes other ligands with the same types. The build says so.
  In CHARMM systems they are written into the lines of that one ligand.
