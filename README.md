# MDBuddy

**Agent skills and a command-line tool for building molecular dynamics systems. A
reproducible alternative to CHARMM-GUI.**

- **Martini coarse-grained membrane proteins** for GROMACS (`mdbuddy build`), described first.
- **All-atom systems** for GROMACS, AMBER and OpenMM (`mdbuddy atomistic build`), described under
  [All-atom systems](#all-atom-systems).

Give it a PDB ID and a description of the membrane. It returns a GROMACS folder
ready to run: coordinates, topology, force-field files, index groups, a
minimisation → equilibration → production `.mdp` ladder and a `run.sh`. Every
download, parameter file and command is recorded with checksums, so the same spec
rebuilds the same system.

```
PDB / OPM / file ──► clean (+ rebuild missing atoms) ──► orient ──► martinize2 ──► COBY ──► GROMACS inputs ──► grompp check
                                                          │
                     OPM frame · hydrophobic guess · manual (viewer) · lipid self-assembly
```

Scope: **membrane proteins from existing structures, including engineered or predicted ones without
OPM data. Martini 3 (2025 lipidome) and Martini 2.2, GROMACS.** Flat bilayers and nanodiscs.

## Works with any AI agent

MDBuddy is a skill (open [Agent Skills](https://agentskills.io) `SKILL.md` format), an MCP server and a
CLI, so it works in Claude Code, OpenAI Codex, Gemini CLI, Cursor, VS Code/Copilot and other agents:

```bash
pip install -e ".[build]"                 # from a clone of this repository
mdbuddy skill install --agent all         # Claude Code, Codex, Gemini CLI skill folders
mdbuddy mcp-config codex                  # MCP snippet for codex | claude | gemini | cursor | vscode | claude-desktop
```

Claude Code users can also install the plugin: `/plugin marketplace add Mingyu1998/MDBuddy`, then
`/plugin install mdbuddy@mdbuddy`. Agents that read `AGENTS.md` find their instructions there. Details
for each agent are in [`docs/agents.md`](docs/agents.md). Then ask, for example:

> Build KcsA (1BL8) in a POPC:CHOL 7:3 bilayer with Martini 3 and 150 mM NaCl for GROMACS.

> My designed channel (design.pdb) has no OPM entry. Place it in a POPE:POPG 3:1 membrane.

The skill has the agent check your environment, agree the decisions that matter with you (sensible
defaults), write the spec, run the build stage by stage, explain warnings such as missing loops or
uncertain orientations, and report what was built.

## Or as a plain command-line tool

```bash
pip install -e ".[build]"         # mdbuddy + martinize2, COBY, mdtraj, PDBFixer
mdbuddy doctor                    # what is installed / missing, with install commands
mdbuddy init kcsa --pdb-id 1bl8   # commented spec template
mdbuddy validate kcsa.yaml        # every setting, defaults filled in
mdbuddy build kcsa.yaml           # -> kcsa/gromacs/
cd kcsa/gromacs && ./run.sh         # or ./run.sh step6.0 step6.7 for part of the ladder
mdbuddy analyse kcsa              # afterwards: is it stable?
```

## Proteins without OPM data

| `protein.orientation` | How |
|---|---|
| `hydrophobic` | implicit-membrane scan of exposed hydrophobicity plus the positive-inside rule. Checked on 14 OPM structures: 13 placed, normal within 6° for 11 |
| `manual` | `mdbuddy orient view protein.pdb` opens an interactive viewer (sliders against the hydrophobic slab) that prints the spec lines; or align residues/rotate/shift in the spec |
| `self_assembly` | protein + randomly placed lipids + water, the bilayer forms in a ~1 µs run. Then `mdbuddy selfassembly check` gives the orientation for a clean (also asymmetric) COBY rebuild. MDBuddy refuses lipids that cannot self-assemble (LPS, lipid A, gangliosides, asymmetric leaflets) |

```bash
mdbuddy orient guess design.pdb --html view.html
```

Method, benchmark and limitations: [`skills/mdbuddy/references/orientation.md`](skills/mdbuddy/references/orientation.md).

## Nanodiscs

```yaml
membrane: {type: nanodisc, lipids: {POPC: 3, POPG: 1}}
nanodisc: {belt: MSP1D1}     # MSP1D1dH4H5 | MSP1D1dH5 | MSP1D1 | MSP1E3D1 | your own sequence or structure
```

MDBuddy builds the two scaffold-protein belts from their sequence, places your protein in the middle, fills the
disc with lipids and checks that all of them ended up inside. Sizes and lipid numbers follow experiment: an empty
MSP1D1 disc gets 78 POPC per leaflet (80 DMPC measured). Details, belt geometry and limits:
[`skills/mdbuddy/references/nanodisc.md`](skills/mdbuddy/references/nanodisc.md).

## Comparing conditions

```yaml
name: br_disc
replicas: 3
base: br.yaml                 # an ordinary spec
variants:                     # only what differs
  bilayer: {}
  nanodisc: {membrane.type: nanodisc}
```

```bash
mdbuddy compare build study.yaml      # 2 x 3 systems; replicas share the protein model exactly
br_disc/run_all.sh                    # or sbatch br_disc/submit_all.sh (SLURM array, restartable)
mdbuddy compare report study.yaml
```

The report compares bilayer thickness near the protein, tilt, RMSD, fluctuations and lipid contacts, with 95 %
confidence intervals over the replicas, and says when the runs cannot resolve a difference. Details:
[`skills/mdbuddy/references/compare.md`](skills/mdbuddy/references/compare.md).

## All-atom systems

Proteins, protein-ligand complexes, DNA/RNA and membrane proteins, for three engines from one spec:

```yaml
mdbuddy_atomistic: 1
name: t4l
structure: {source: rcsb, id: 181l, remove: [HED], mutations: ["A:S44F"], ph: 7.0}
ligands: [{resname: BNZ, smiles: "c1ccccc1", charge: 0}]
forcefield: {protein: ff19SB, water: opc}
solvent: {shape: octahedron, padding_nm: 1.2, salt: NaCl, concentration: 0.15}
simulation: {engines: [gromacs, amber, openmm], temperature: 300, production_ns: 100}
```

```bash
mdbuddy atomistic doctor            # needs AmberTools, PROPKA, PDBFixer, ParmEd, RDKit, OpenMM (all on conda-forge)
mdbuddy atomistic build t4l.yaml
```

| | Choices |
|---|---|
| Protein | ff19SB, ff14SB, ff15ipq, fb15, CHARMM36m (its GROMACS files are a separate download) |
| Water | TIP3P, OPC, OPC3, SPC/E, SPC/Eb, TIP4P-Ew, TIP3P-FB, TIP4P-FB |
| Glycans | N- and O-linked sugars of the structure, with GLYCAM_06j: the tree and its GLYCAM names are read from the file |
| Covalent ligands | a ligand bonded to a cysteine, built with its residue as one unit: charges fitted on a capped model cut out of the structure |
| Ligands, lipids, nucleic acids | GAFF2 with AM1-BCC or CGenFF (from its stream file), 46 Lipid21 or 41 CHARMM36 lipids or CHARMM36 lipids, OL21/OL15/bsc1, OL3/ROC/Shaw |
| Structure | point mutations, phosphorylated residues, protonation at a pH (PROPKA), disulfides, caps, short loops |
| Box | cubic, rectangular, truncated octahedron; 2 or 4 fs steps |

- **It does not guess chemistry.** Unknown hetero groups, missing loops, and ligands without a SMILES and a charge stop
  the build with the choices you have. Unusual protonation states are listed with their pKa and the reason.
- **The engines are compared.** Each build evaluates the start structure in GROMACS, AMBER and OpenMM and stops if they
  disagree. This matters: a plain ParmEd translation of ff19SB to GROMACS uses one of its backbone correction maps (one per kind of
  amino acid) for all residues, without a warning. MDBuddy keeps them all.
- **Comparison studies** work for all-atom systems too: `mdbuddy compare build study.yaml` builds every variant and
  replica, and the report compares density, RMSD, fluctuations, ligand position and membrane properties with 95 %
  confidence intervals.
- **After the run**: `mdbuddy atomistic analyse BUILD` reads the trajectory of any of the three engines and reports the
  box, density, backbone RMSD and fluctuations, where each ligand is, and for a membrane the area per lipid, the thickness
  and the chain order, with a warning for every sign of a problem.
- **Ligands can be refined.** Each one gets a folder with its geometry and the list of parameters that were borrowed from other
  molecules, and charges or torsions from quantum chemistry go back in through the spec
  ([`ligands.md`](skills/mdbuddy-atomistic/references/ligands.md)). MDBuddy does not run the quantum chemistry itself.
- Not covered: covalent ligands, glycans, free energy and QM/MM input.

The skill for it is [`skills/mdbuddy-atomistic`](skills/mdbuddy-atomistic/SKILL.md).

## Ions, ligands and modified residues (Martini)

Selenomethionine is built as methionine. Everything else that is not protein is removed and listed in the
build log, so a missing cofactor is never a surprise. Bound ions can be kept (`protein.keep_hetatm: [K]`),
and other modified residues can be built as a standard one (`protein.convert_residues: {SEP: SER}`).
Ligands need your own Martini model.

## Pre-coarse-grained proteins, large patches, custom lipids

For protein islands or clusters that are already Martini models (e.g. taken from an earlier
simulation), and for membranes built to a precise design:

| Spec | What it does |
|---|---|
| `protein.source: none` | no atomistic protein; martinize2 is not needed. Alone it builds a membrane-only patch |
| `cg_proteins: [{structure, topology, placement: keep}]` | inserts CG structures as arranged (COBY `center_protein:False`), checking bead count and names against the topology |
| `membrane.box: from_structure` | uses the box of the first CG structure, so kept coordinates stay exact |
| `membrane.lipid_apl: {LIPID: nm²}` | per-lipid area per lipid, to tune lipid density |
| `coby.membranes: [...]` | raw COBY membrane strings: several membranes (inner + outer, with `cz`), domains via hole + patch |
| `coby.kwargs` | other COBY keywords (`import_library`, `molecule_import`, `flooding`, ...). Referenced files are copied into the build and checksummed |
| custom lipids (e.g. LPS) | accepted when your itp (`forcefield_files.extra_itps`) defines them and `coby.kwargs` gives COBY their structure. A lipid file that also defines a lipid MDBuddy pins (POPE, POPG) wins over the pinned copy |
| `forcefield_files.replace: {file: path}` | a deliberately different version of a *pinned* file, in the same include position: a modified-LJ force field, extra bead types. `extra_itps` cannot do this (two `[ defaults ]` sections). The lock records it as unpinned |
| `simulation.timestep_fs` | below Martini's 20 fs when a supplied topology has bonds too stiff to integrate at it. The build computes the safe maximum and says so; each stage keeps its duration |

Examples: [`examples/protein_islands_m3.yaml`](examples/protein_islands_m3.yaml),
[`examples/membrane_patch_m3.yaml`](examples/membrane_patch_m3.yaml),
[`examples/cell_envelope_m22.yaml`](examples/cell_envelope_m22.yaml),
[`examples/outer_membrane_fast_lps_m22.yaml`](examples/outer_membrane_fast_lps_m22.yaml).

## Requirements

`mdbuddy doctor` checks all of these and prints the install command for anything missing:

| | Needed for | Install |
|---|---|---|
| Python ≥ 3.9, PyYAML | everything | |
| vermouth (martinize2) | coarse-graining | `pip install vermouth` |
| COBY 1.0.15 (this version only: 1.0.16 renamed its lipid libraries) | membrane, insertion, solvation | `pip install "COBY==1.0.15"` |
| DSSP 2.2.1/3.0.0 **or** mdtraj | secondary structure | `pip install mdtraj` or `conda install -c salilab dssp` |
| PDBFixer (OpenMM) | rebuilding missing side-chain atoms (most crystal structures) | `pip install pdbfixer` |
| matplotlib | imported by COBY 1.0.15 but not installed with it | `pip install matplotlib` |
| numpy (scipy optional) | orientation and self-assembly analysis | installed with COBY/vermouth |
| GROMACS ≥ 2021 | final `grompp` check and running | `conda install -c conda-forge gromacs` / `module load gromacs` |

MDBuddy never installs anything itself.

## A spec

```yaml
mdbuddy: 1
name: kcsa_popc_m3
protein:
  source: opm            # pre-oriented in the membrane
  id: 1bl8
coarse_grain:
  forcefield: martini3   # martini3 | martini22 | elnedyn22
  model: elastic         # elastic | go | none
membrane:
  upper: {POPC: 7, CHOL: 3}
  lower: {POPE: 5, POPS: 2, CHOL: 3}
solvent:
  salt_molarity: 0.15
simulation:
  temperature: 310
  production_ns: 1000
```

All options: [`skills/mdbuddy/references/spec_reference.md`](skills/mdbuddy/references/spec_reference.md).

Lipid names differ between Martini 2, the 2021 Martini 3 release and the 2025 Martini 3 lipidome. For example,
`DLPC`, `PIPC` and `POP2` are different molecules, and cardiolipin is `CDL2` vs `TOCL`. MDBuddy checks every
lipid against a table generated from the official lipidome naming spreadsheet and converts between them:

```bash
mdbuddy lipids show DLPC CDL2 POP2
mdbuddy lipids convert CDL2 POP2 PIPC --from m2 --to m3
```

Every changed or clashing name (generated from the official table):
[`docs/lipid_name_changes.md`](docs/lipid_name_changes.md). How MDBuddy handles them:
[`skills/mdbuddy/references/lipids.md`](skills/mdbuddy/references/lipids.md).
Background on the choices: [`skills/mdbuddy/references/decisions.md`](skills/mdbuddy/references/decisions.md).
Every mdp parameter, line by line: [`skills/mdbuddy/references/mdp_parameters.md`](skills/mdbuddy/references/mdp_parameters.md).
More examples: [`examples/`](examples).

## What you get

```
kcsa_popc_m3/
  spec.resolved.yaml    mdbuddy.lock.json    CITATIONS.md    inputs/
  00_input/  01_clean/  02_cg/  03_membrane/
  gromacs/
    step5_input.gro  topol.top  toppar/  index.ndx
    step6.0_minimization.mdp (-DFLEXIBLE)  step6.1_minimization.mdp
    step6.2 … step6.7_equilibration.mdp  step7_production.mdp
    run.sh  submit_slurm.sh  README.md
```

File names follow CHARMM-GUI conventions, so existing analysis scripts keep working.

`run.sh` can be stopped at any time: run it again and it skips finished stages and continues the
interrupted one from its checkpoint. `submit_slurm.sh` is a SLURM template that resubmits itself until
everything has run.

`mdbuddy analyse <build>` reads the trajectory and reports the box, area per lipid, bilayer thickness and
the protein's tilt, depth and RMSD, with a warning when the membrane is still drifting, shrinking or the
protein has moved.

## Reproducibility

- Force-field files are downloaded from **pinned commits** (marrink-lab/martini-forcefields,
  MikkelDA/COBY) and **verified by SHA-256** before use. A mismatch stops the build.
- `mdbuddy.lock.json` records tool versions, the input structure checksum, every
  parameter file with its source and checksum, every command line, and output checksums.
- Random seeds (rebuilt atoms, COBY placement, initial velocities) come from the spec. Rebuilding on
  the same machine with the same tool versions gives identical coordinates and topology. Another CPU
  or OpenMM version can shift side-chain atoms that PDBFixer had to rebuild.
- `spec.resolved.yaml` and `inputs/` (copies of every file the spec names) make the build folder
  self-contained: move it anywhere and `mdbuddy build spec.resolved.yaml` rebuilds it in `rebuild/`.
- `--from <stage>` is refused if a setting or input file used by an earlier stage has changed, so the
  lock file always describes the system in the folder.
- `--force` only deletes folders that MDBuddy made, and only after the new spec has passed its checks.
- `03_membrane/coby_build.py` and `02_cg/martinize2_cmd.sh` let you re-run any step by hand.

## Development

```bash
pip install -e ".[dev]"
pytest
```

The tests use small stand-ins for martinize2, COBY and the force-field downloads, so
they run anywhere without the real tools. CI also builds four Martini examples with the real tools and runs
minimisation and the first NPT stage in GROMACS, and builds four all-atom examples in which GROMACS, AMBER and OpenMM
must agree on the energy.

## Status

v0.9.0.

**All-atom builder**: every system below was built and checked, and the start structure gave the same energy
in GROMACS 2026.3, AMBER 26 (sander) and OpenMM 8.6, term by term. Membranes are built with Lipid21 or with
CHARMM36 lipids, ligands with GAFF2 or with CGenFF.

| System | Built from | Run |
|---|---|---|
| T4 lysozyme + benzene | PDB 181L, ff19SB/OPC, GAFF2 ligand from SMILES | the whole ladder in GROMACS, AMBER and OpenMM |
| Lysozyme, phosphoserine | 1AKI, S24SEP and G49F, capped ends, 4 fs steps | the whole ladder in GROMACS, AMBER and OpenMM |
| Lysozyme, CHARMM36m | 1AKI at pH 4 (Glu35 and Asp52 protonated), two mutations, octahedral box | the whole ladder in GROMACS; AMBER through equilibration |
| B-DNA dodecamer | 1BNA, OL21/OPC3 | built and checked |
| Estrogen receptor + 4-hydroxytamoxifen | 3ERT, ligand charge +1 from SMILES, 12 rebuilt side chains | built and checked |
| EGFR kinase | 1M17, T766M, loops capped | built and checked |
| KcsA in POPC/CHL1 + POPE/POPG | OPM 1BL8, hydrophobic placement, Lipid21, 165 lipids, 49034 atoms | the whole ladder in GROMACS, AMBER and OpenMM; the box held at 7.50 x 7.50 x 8.95 nm |
| Bacteriorhodopsin in POPC | 1C3W, **CHARMM36m and CHARMM36 lipids**, caps on a missing loop, 110 lipids, 34841 atoms | the whole ladder in GROMACS and AMBER, no LINCS warnings; the box held at 6.81 x 6.81 x 8.37 nm |
| The same as the OPM trimer | 192 lipids, 79765 atoms | built and checked |
| T4 lysozyme + benzene, CHARMM36m | PDB 181L, **CGenFF ligand**, crystal waters and ions, octahedral box; ports of July 2022 and February 2026 | built and checked |
| T4 lysozyme L99A + p-xylene | GAFF2 with ff19SB, and CGenFF with CHARMM36m (July 2017 port) | built and checked; CGenFF through equilibration (shortened) in GROMACS |
| B-DNA dodecamer, CHARMM36m | 4C64 | built and checked |
| Peptide + 3-cyanopyridine, acetamide, benzamidinium | GAFF2 and CGenFF, in water and in POPC; some charges and torsions from `qm` files | built and checked; short runs with CGenFF in GROMACS and AMBER |
| Peptide + chlorobenzene | CGenFF with a lone pair on the chlorine; GROMACS and OpenMM only | built and checked; short run in GROMACS |

The CGenFF ligands above use stream files written from model residues of the CHARMM36 port. A stream file from the CGenFF
program itself has not been tested yet.

The Martini builder is tested end-to-end with the real tools (martinize2 0.15.0, COBY 1.0.15, PDBFixer/OpenMM 8)
and, for everything below, with **GROMACS 2021.4**: `gmx grompp -maxwarn 0` plus minimisation and
at least the first NPT stage, run and checked.

| System | Built from | Run |
|---|---|---|
| KcsA, Martini 3 / POPC | OPM 1BL8, 20 incomplete residues rebuilt | the whole ladder: EM → equilibration 6.2–6.7 → production |
| KcsA, GoMartini 3 | asymmetric PC/PE/PS/CHOL | EM + NPT; 388 virtual sites and 807 Go contacts verified active |
| KcsA, Martini 2.2 and ElNeDyn 2.2 | POPE/POPG | EM + NPT |
| Bacteriorhodopsin | randomly rotated, placed with `hydrophobic` | normal recovered within 0.7° |
| OMP island, Martini 2.2 | 119 pre-coarse-grained proteins (96 OmpF, FepA, BtuB, FhuA/E, LptD/E, 2× BAM) from an earlier simulation, kept in place in a new POPE/POPG membrane — 1.47 M beads | EM + NPT; **0.000000 nm** displacement of the islands, POSRES holding them |
| Membrane patch with a lipid domain | 50 nm POPC/POPE/CHOL with a DPPC/CHOL circle (hole + patch) | EM + 425 ps NPT; the domain boundary roughens to ~0.9 nm in 175 ps and then holds |
| Asymmetric outer membrane | Re-LPS outer leaflet + POPE/POPG inner, custom lipid imported into COBY | EM + NPT |
| …the same with an accelerated Re-LPS | a modified-LJ core force field via `forcefield_files.replace` | EM + NPT |

For the all-atom builder the energy comparison is the test that matters: it has caught every mistake so far, including
a correction map lost in translation, water fused by a plain cut-off, lipids displaced by half a box, and Lipid21's 1-4
scaling dropped by GROMACS. A build stops when the engines disagree.

v0.4.0 was also checked with GROMACS 2022.4 and 2026.3 (KcsA in every force field, KcsA with K⁺, BetP with
45 selenomethionines, the 50 nm patch): `grompp` without warnings, and KcsA/POPC through equilibration.

Please open an issue with the `mdbuddy.lock.json` of any build that fails.

**Not yet run end to end:** the lipid self-assembly path (`step7_self_assembly`). It is built,
checked by grompp and equilibrated, but `mdbuddy selfassembly check` has so far only been
exercised on a synthetic assembled frame, not on a real ~µs run.

## Citing

Each build writes a `CITATIONS.md` (Martini, martinize2, COBY, OPM, GROMACS). Please
cite the underlying tools. MDBuddy only puts them together.

## License

Apache-2.0
