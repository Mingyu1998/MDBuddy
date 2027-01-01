# Force fields and water models

## Which protein force field

| Name | Water it was made with | Use it for |
|---|---|---|
| `ff19SB` | `opc` | Default in solution. Backbone terms fitted per amino acid |
| `ff14SB` | `tip3p` | Default with a membrane. Most widely used AMBER force field, easy to compare with earlier work |
| `ff15ipq` | `spceb` | Charges derived in water |
| `fb15` | `tip3pfb` | Fitted together with its water model |
| `charmm36m` | CHARMM `tip3p` | Folded and disordered proteins; the usual choice of CHARMM-GUI users |

Keep the pairs unless there is a reason. A build with another water model works, but prints a note.
Do not mix families: AMBER lipids and ligands belong with AMBER proteins.

Other molecules (AMBER family): lipids Lipid21, ligands GAFF2 with AM1-BCC charges, DNA OL21
(`OL15`, `bsc1`), RNA OL3 (`ROC`, `Shaw`), phosphorylated residues phosaa19SB / phosaa14SB.
CHARMM family: CHARMM36 lipids and nucleic acids, ligands CGenFF. Ligands of both: `ligands.md`.

## Water models

`tip3p`, `opc3`, `spce`, `spceb`, `tip3pfb` have 3 sites; `opc`, `tip4pew`, `tip4pfb` have 4 and cost
about 30 % more. TIP3P water moves about twice as fast as real water, so diffusion and kinetics are too fast.

## Settings that belong to the force field

| | AMBER | CHARMM36m |
|---|---|---|
| Cut-off | 1.0 nm | 1.2 nm |
| LJ treatment | plain cut-off with long-range correction | force switch from 1.0 nm, no correction |
| Constraints | bonds to hydrogen | bonds to hydrogen |

MDBuddy writes these for every engine. OpenMM has no force switch of its own; `openmm_system.py` adds it.

## Lipids

Both families build bilayers, each with its own set, so a composition does not carry over between them.

```bash
mdbuddy atomistic lipids            # the 48 lipids of Lipid21, by charge
mdbuddy atomistic lipids charmm     # the 75 of CHARMM36, and which are only there
```

A name is in the list only if **both** steps of the build can do it: packmol-memgen has to pack it, and the force
field has to build it afterwards (AMBER through `charmmlipid2amber.csv`, CHARMM36 through the .rtp files of the
port). packmol-memgen offers about 250 lipids, but most of them fail at the second step, so they are refused
when the spec is validated rather than hours later.

| | AMBER (Lipid21) | CHARMM36 |
|---|---|---|
| Tail pairs | DA DL DM DO DP DS PL PO SD | the same without PL (packmol-memgen has no CHARMM form of it) |
| Head groups | PA PC PE PG PS | the same |
| Others | CHL1 (cholesterol) | CHL1 |
| | 46 lipids | 41 lipids |

**Glycans** use GLYCAM_06j, with an AMBER protein force field (ff14SB). `glycans.md` says which sugars, which
sites, and why ff19SB and CHARMM36m are refused.

Sphingomyelin (PSM, SSM) is refused although both steps can make it: the packing leaves a third of the lipids
overlapping, and the Lipid21 residues of a sphingomyelin cancel only to 1.6e-4, which GROMACS refuses. The reason
is in the table and in `mdbuddy atomistic lipids`.

The table is `src/mdbuddy/data/aa_lipids.json`, written by `tools/build_aa_lipids.py` from the installed tools;
the CHARMM column is what the July 2022 port has. A newer port may have more: if `validate` refuses a lipid your
port does have, run that script again.

A CHARMM36 system runs more slowly in OpenMM on a processor than an AMBER one of the same size, because
the force field's NBFIX corrections turn the whole Lennard-Jones term into a tabulated custom force. On a
graphics card the difference is small. GROMACS and AMBER are not affected.

## How a CHARMM membrane is built

GROMACS' pdb2gmx writes the topology of one copy of each lipid from the force field's residues, and every
copy then uses that moleculetype. A bilayer of thousands of lipids is therefore a small topology. The
packing, the removal of lipids that ended up threaded through a ring, the relaxation and the salt work the
same way as for AMBER.

## CHARMM36m files

GROMACS does not include CHARMM36. Download the GROMACS port from
<https://mackerell.umaryland.edu/charmm_ff.shtml#gromacs>, unpack it, and give the folder:

```yaml
forcefield: {protein: charmm36m, charmm_dir: ~/forcefields/charmm36-jul2022.ff}
```

or set `MDBUDDY_CHARMM`. In the July 2020 release, the ACE and NME caps do not work; MDBuddy says so.

## How the files for several engines are made

- **AMBER force fields**: tleap writes the AMBER files, which OpenMM reads directly. ParmEd translates them
  for GROMACS. ff19SB needs care there: it has a correction map for each amino acid, but GROMACS looks
  maps up by atom type, and a plain translation uses one map for all residues, without any warning. MDBuddy gives
  each map its own atom type.
- **CHARMM36m**: pdb2gmx writes the GROMACS files, which OpenMM reads directly. ParmEd translates them for AMBER.
- A force field that scales the 1-4 Lennard-Jones energy differently for different torsions, as Lipid21 does, has no
  equivalent in a GROMACS topology, which carries one factor for the whole file. MDBuddy writes the parameters of every
  1-4 pair into the topology instead; without that, GROMACS counts those pairs at full strength.
- ParmEd finds impropers by their atom types in alphabetical order, although the order has a meaning. With some releases of the
  port it gives the peptide group of every glycine a constant of 20 instead of 120 kcal/mol/rad^2. MDBuddy looks the impropers up
  itself, as GROMACS does, before ParmEd translates the file.
- Every build then compares the energy of the start structure between the engines, term by term. Bonds and angles,
  dihedrals and correction maps must agree to 0.03 %, nonbonded terms to 0.06 % (the engines use slightly
  different constants for the Coulomb energy, and GROMACS adds it up in single precision). The LJ energy is cut off plainly in
  this comparison: the force switch of GROMACS is another function than the one of CHARMM, which AMBER and OpenMM use.
