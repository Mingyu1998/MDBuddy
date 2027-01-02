# Spec reference (all-atom systems)

Every key with its default. `mdbuddy atomistic validate spec.yaml` prints the complete spec.

```yaml
mdbuddy_atomistic: 1        # required: marks an all-atom spec
name: system                # also the output folder
output_dir: null            # another folder, relative to the spec
seed: 2026                  # same seed, same system: ion positions, rebuilt atoms, velocities
replica: 0                  # added to the seed: another replica of the same system (set by `mdbuddy compare`)
system: solution            # solution | membrane

structure:
  source: rcsb              # rcsb | opm (oriented membrane proteins) | file
  id: null                  # PDB ID, for rcsb and opm
  path: null                # PDB file, for file
  chains: null              # e.g. [A, B]; null = all
  mutations: []             # ["A:L99A"]; new residue also SEP, TPO, PTR (AMBER force fields)
  ph: 7.0
  protonation: {}           # {"A:35": GLH}: ASP ASH, GLU GLH, HIS HID HIE HIP, LYS LYN, CYS CYM
  disulfides: auto          # auto (S-S below 2.5 A) | none | [["A:5", "A:55"]]
  glycans: stop           # sugars in the file: stop | keep (GLYCAM_06j, needs ff14SB) | remove
  gaps: stop                # missing loops: stop | cap | build | charged
  max_loop: 12              # longest loop that gaps: build will model
  termini: charged          # charged | capped (ACE/NME)
  convert_residues: {}      # modified residues to standard ones, e.g. {CSO: CYS}; MSE -> MET is automatic
  keep_waters: true         # crystal waters within 4 A of the solute
  remove: []                # hetero groups to leave out, e.g. [HED]

ligands: []                 # - {resname: BNZ, smiles: "c1ccccc1", charge: 0}, see ligands.md. Optional keys of each:
                            #   cgenff: BNZ.str                     CGenFF stream file (charmm36m only)
                            #   qm: {charges: FILE, parameters: FILE}   results of quantum chemistry, one or both
                            #   covalent: "A:CYS25"                 bonded to that residue; the SMILES is then the
                            #                                       bound form, with [*] where it joins (ff14SB)

membrane:                   # only with system: membrane
  lipids: {POPC: 1}         # both leaflets; or upper: and lower: separately
  upper: null
  lower: null
  orientation: null         # opm (for source: opm) | hydrophobic (otherwise) | as_is (centre z = 0, normal z)
  topology: positive_inside # with hydrophobic: positive_inside | as_found | flip
  padding_nm: 1.5           # lipid around the protein
  water_nm: 1.75            # water above and below
  packing_loops: 20         # more loops pack better but take longer

forcefield:
  protein: ff19SB           # ff14SB with a membrane; ff15ipq, fb15, charmm36m
  water: opc                # default: the model the protein force field was made with
  ligand: gaff2             # gaff2 | gaff; cgenff with charmm36m (set automatically)
  dna: OL21                 # OL21 | OL15 | bsc1
  rna: OL3                  # OL3 | ROC | Shaw
  charmm_dir: null          # folder with charmm36-....ff, for charmm36m

solvent:
  shape: cubic              # cubic | rectangular | octahedron (membranes: always rectangular)
  padding_nm: 1.2           # solute to box edge
  salt: NaCl                # NaCl | KCl
  concentration: 0.15       # mol/L, on top of neutralising ions

simulation:
  engines: [gromacs, amber, openmm]
  temperature: 300.0        # K
  pressure: 1.0             # bar
  production_ns: 100.0
  timestep_fs: 2            # 1 | 2 | 4 (4: hydrogen mass repartitioning)
  output_ps: 100.0
```

**Lipids**: `mdbuddy atomistic lipids [amber|charmm]` lists what each family can build (46 and 41); `forcefields.md`
explains why they differ. A name is two tail letters and a head group: tails D + letter for two equal chains
(DL lauroyl, DM myristoyl, DO oleoyl, DP palmitoyl, DS stearoyl, DA arachidonoyl) or a mixed pair (PO, PL, SD,
and SA SL SO in CHARMM36), heads PC, PE, PG, PS, PA. Examples: POPC, DOPE, SDPC. Also CHL1 (cholesterol) and the
cholesterol CHL1. Sphingomyelin is refused, with the reason.

**Salt** is added with the SPLIT rule: the solute charge is balanced half by extra counter-ions and half by missing
co-ions, so that the concentration far from the solute is the one asked for.

## Output

| Path | Content |
|---|---|
| `README.md` | summary, residues to check, energies, how to run |
| `gromacs/`, `amber/`, `openmm/` | input and run scripts for each engine |
| `report.json` | every decision, for programs |
| `04_ligands/NAME/qm/` | geometry and list of borrowed parameters, for quantum chemistry (`ligands.md`) |
| `residues.csv` | original residue numbers <-> numbers in the topology |
| `CITATIONS.md` | what to cite for this build |
| `mdbuddy.lock.json` | every command, version and checksum |
| `01_structure` ... `06_check` | input, script and log of every step |

Protocol: minimisation, then restrained equilibration (`step2.x`) and production (`step3`). In solution: 125 ps NVT
and 2 x 250 ps NPT with falling restraints. With a membrane: 6 steps, 1.9 ns in total.
