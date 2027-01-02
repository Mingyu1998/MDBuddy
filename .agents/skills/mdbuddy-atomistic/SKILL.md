---
name: mdbuddy-atomistic
description: Build all-atom molecular dynamics systems for GROMACS, AMBER and OpenMM from a PDB structure, a scriptable alternative to CHARMM-GUI's Solution Builder, Membrane Builder, Ligand Reader, Glycan Reader and PDB Manipulator. Use when the user wants to set up, solvate or prepare an atomistic (all-atom) simulation of a protein, protein-ligand complex, glycoprotein, nucleic acid or membrane protein; make point mutations or phosphorylated residues; keep the N- or O-linked glycans of a structure (GLYCAM); choose protonation states at a pH; choose a force field (ff19SB, ff14SB, CHARMM36m, Lipid21, GAFF2, CGenFF, OL21) or a water model (TIP3P, OPC, SPC/E, TIP4P-Ew); get the same system for several simulation packages; or check that GROMACS, AMBER and OpenMM files give the same energy. For coarse-grained Martini systems use the mdbuddy skill instead.
---

# MDBuddy atomistic: all-atom systems for GROMACS, AMBER and OpenMM

You set up all-atom simulations with the `mdbuddy atomistic` commands. The tool does the
work; your part is to settle the chemistry with the user, write the spec, build, and
explain what was decided. **Never hand-edit generated files**: change the spec and build again.

**Why the chemistry matters.** A wrong protonation state, bond order or missing loop gives no
error message. It gives a simulation of another molecule. So the tool stops when it would have
to guess, and reports every unusual decision. Pass those on to the user; do not decide silently.

## Step 1: Check the environment

```bash
mdbuddy atomistic doctor          # add --json to parse it
```

AmberTools often lives in its own conda environment. If something is missing, show the user the
install command that doctor prints, and ask before you install anything. `MDBUDDY_AMBER` points to
the environment that has `tleap`; `MDBUDDY_PYTHON` to a Python with PDBFixer, if that is another one.

## Step 2: Agree the decisions

Propose the defaults in one table and ask for changes, instead of one question at a time.

| Decision | Default | Notes for you |
|---|---|---|
| Structure | PDB ID from RCSB | `opm` for membrane proteins (already oriented), or a file |
| Chains | all | Crystal structures often hold several copies: ask which are needed |
| Mutations | none | `["A:L99A"]`, with the numbering of the PDB file; `A:S45SEP` for a phosphoserine |
| pH | 7.0 | PROPKA predicts the states, see Step 4 |
| Missing loops | `stop` | The build lists them; then choose, see below |
| Force field and water | ff19SB + OPC; ff14SB + TIP3P with a membrane | `references/forcefields.md` explains the choices. CHARMM36m also builds membranes, with its own lipid set. Follow the user's earlier work or the field's habit if there is one |
| Ligands | must be declared | SMILES in the right protonation state and its charge, see below |
| Covalent ligand | must be declared | `covalent: "A:CYS25"` and the bound form as SMILES with `[*]`; cysteine and ff14SB only. `references/ligands.md` |
| Glycans | `stop` | Sugars in the file (NAG at an N-X-S/T sequon, a tree, a sugar in a binding site): `keep` builds them with GLYCAM_06j and needs ff14SB, `remove` leaves them out. `references/glycans.md` |
| Box | cubic, 1.2 nm | `octahedron` needs about 30 % less water for a round protein |
| Salt | 0.15 M NaCl + neutralising ions | |
| Engines | all three | List only what the user needs |
| Time step | 2 fs | 4 fs uses hydrogen mass repartitioning |

### Ligands
A PDB file has no hydrogens or bond orders. Read from the file alone, a benzene ring looks like
cyclohexane. So every ligand needs a SMILES and a charge.

- Give the SMILES **in the protonation state to simulate**. Many database SMILES are neutral, while
  amidines, amines and carboxylic acids are usually charged at pH 7.
- Show the user the SMILES and the charge and ask them to confirm it.
- With an AMBER force field the build makes GAFF2 parameters itself. **With CHARMM36m the user must get a stream file from
  the CGenFF server** (`cgenff: NAME.str`); the build writes the mol2 file for it. Say this before they choose CHARMM36m.
- Charges or torsions from quantum chemistry go under `qm:`. All of this is in `references/ligands.md`.
- Groups the user does not want go under `structure.remove`. Usual crystallisation additives
  (glycerol, sulfate, PEG, ...) are removed without asking, and reported.
- A ligand bonded to the protein needs `covalent:` and the **bound** form as SMILES (`[*]` marks the bond). The
  reaction has changed the molecule, and the file does not say how; `references/ligands.md` has the details.

### Glycans
A sugar is read out of the structure: which anomeric carbon is bonded to which hydroxyl gives the tree, and the
GLYCAM name follows from it. You do not name residues yourself.

- `structure.glycans: keep` builds N-glycans on ASN and O-glycans on SER/THR, trees of any shape, and a free
  sugar in a binding site. It needs an AMBER protein force field, **ff14SB**.
- CHARMM36m cannot: `pdb2gmx` does not apply the patches a glycosidic bond needs. Say so before they choose it.
- A sugar whose anomeric centre does not match the name it carries, an unusual linkage, a sugar on another
  residue: the build stops and says which. Pass that on; it means the file is not what its names say.
- `references/glycans.md` lists the sugars it can build and what each message means.

### Missing loops
| `structure.gaps` | Meaning | When |
|---|---|---|
| `cap` | neutral ACE/NME caps on both sides | the usual choice when the loop is far from what is studied |
| `build` | model the loop | short loops only (up to `max_loop` residues). Say that it is a guess. The geometry is checked and often refused for loops over about 5 residues; then model it elsewhere |
| `charged` | charged ends | rarely right: puts two charges where there are none |

## Step 3: Write the spec and build

```bash
mdbuddy atomistic init t4l --pdb-id 181l    # commented template
mdbuddy atomistic validate t4l.yaml
mdbuddy atomistic build t4l.yaml
```

```yaml
mdbuddy_atomistic: 1
name: t4l
structure: {source: rcsb, id: 181l, remove: [HED]}
ligands: [{resname: BNZ, smiles: "c1ccccc1", charge: 0}]
forcefield: {protein: ff19SB, water: opc}
solvent: {shape: octahedron, padding_nm: 1.2, salt: NaCl, concentration: 0.15}
simulation: {engines: [gromacs, amber, openmm], temperature: 300, production_ns: 100}
```

All keys: `references/spec_reference.md`. A soluble protein takes about a minute, a drug-sized
ligand adds a few minutes for its charges, and a membrane system takes 5 to 15 minutes, because the lipids are packed and
relaxed.

## Step 4: Explain the result

Read the build output (or `report.json`) and tell the user:

1. **Protonation.** Every residue listed as unusual or "close to the pH", with its pKa and what you
   think of it. PROPKA is an estimate with an error of about 1 pH unit. If the literature says
   otherwise, set `structure.protonation: {"A:71": GLH}` and build again.
2. **What was changed**: rebuilt side chains, mutations, caps, modelled loops, removed groups.
3. **Ligand parameters.** A note about parameters "borrowed from rather different atoms" (GAFF2) or from "a poor analogy"
   (CGenFF) means that the program had to guess. Fine for a rigid pocket binder, not for a study of the ligand's
   conformations: say so. `04_ligands/NAME/qm/request.json` lists what to refine (`references/ligands.md`).
4. **Metal ions.** They are held only by charge and LJ terms. Say so if the site matters.
5. **The energy check.** The start structure is evaluated in every engine that is installed. If they
   disagree, the build stops, and the files must not be used. Quote the check when it passes.
6. How to run it: the commands are in the `README.md` of the build. All three runners continue after
   an interruption when the same command is given again.

## Step 5: after the run, check that the system is healthy

```bash
mdbuddy atomistic analyse BUILD          # the last trajectory of any engine; --traj picks one
```

It reads a GROMACS `.xtc`, an AMBER `.nc` or an OpenMM `.dcd` and reports the box, the density, the backbone
RMSD and fluctuations, how far each ligand moved and whether it still touches the protein, and for a membrane
the area per lipid, the thickness and the order of the lipid chains. Every warning goes to the user.

A build starts at about 0.8 g/cm3 when tleap solvated it (it leaves a gap at the faces of the box) and near
1.0 when GROMACS did. The NPT stages contract it; after equilibration the density should be about 1.0.
Exit status 3 means there was a warning, 0 none.

## Step 6: one system in several conditions

```bash
mdbuddy compare check study.yaml     # what will be built
mdbuddy compare build study.yaml     # <name>/<variant>/r1 ... rN
<name>/run_all.sh                    # then: mdbuddy compare report study.yaml
```

```yaml
name: water_models
base: t4l.yaml           # an all-atom spec: the study knows it by `mdbuddy_atomistic: 1`
replicas: 3
variants:
  opc: {}                # the first variant is the reference
  tip3p: {forcefield: {water: tip3p}}
```

The report gives mean ± standard error over the replicas and a 95 % interval for each difference; "not resolved"
means these runs cannot tell, not that there is no difference. All-atom replicas differ in the positions of the
ions and in the starting velocities only, because everything else in the build is deterministic: say that when
it matters. Details, and the list of quantities: `../mdbuddy/references/compare.md`.

`residues.csv` translates between the original residue numbers and those in the topology, which
count from 1. Use the original numbers when you talk to the user.

## Limits: say these plainly

- CHARMM36m: the user downloads its GROMACS files (`references/forcefields.md`), and gets the parameters of each ligand
  from the CGenFF program (`references/ligands.md`). MDBuddy can do neither.
- MDBuddy runs no quantum chemistry. It says which ligand parameters need it and takes the results.
- `analyse` is a health check of one run, not an analysis for a paper.
- No covalently bound ligands, haem or metal-organic centres. The build stops at them.
- Glycans: with an AMBER force field only, and one of the sugars in `references/glycans.md`.
- Covalent ligands: on a cysteine, with ff14SB. The user says what the bound form is; MDBuddy never guesses it.
- Membranes: flat bilayers of Lipid21 lipids.
- No free energy, enhanced sampling or QM/MM input. CHARMM-GUI has those.
- Loops from `gaps: build` are rough models, not predictions.

If something fails, `references/troubleshooting.md` lists the usual messages.
