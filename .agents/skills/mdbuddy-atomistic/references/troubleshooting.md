# Troubleshooting all-atom builds

| Message | What to do |
|---|---|
| "the structure has groups that the spec does not mention" | Decide for each one: `ligands` (with SMILES) or `structure.remove`. Look up what it is first; a cofactor may be essential |
| "the structure has missing loops" | Set `structure.gaps`, see SKILL.md |
| "is covalently bound to the protein" | Say which residue with `covalent:` and draw the bound form with `[*]`, see `ligands.md`, or leave it out with `structure.remove` |
| "these atoms are on top of each other" | Two positions of the same thing in the file (a partly occupied ligand and a water, or two side-chain conformations). Drop one with `structure.remove`, or set `structure.keep_waters: false` |
| "MDBuddy builds a covalent ligand on CYS only" | Other residues need parameters that have not been checked here. CHARMM-GUI's PDB Manipulator covers more |
| "the glycans of this structure cannot be read" | The sugars do not say what they are with certainty: the name and the anomeric centre disagree, a sugar hangs off something that is not a glycosylation site, or the linkage is one GLYCAM has no residue for. The message names each; `glycans.md` has the table. `structure.glycans: remove` leaves them out |
| "cannot be used with glycans" / "pdb2gmx cannot make a glycosidic bond" | Glycans need an AMBER force field, `protein: ff14SB`. See `glycans.md` |
| "mutation ...: residue is X, not Y" | The numbering differs from the PDB file's (often UniProt numbering). Check with the user |
| "the SMILES has charge ..., but the spec says ..." | One of them is wrong. Ask which protonation state is meant |
| "the structure has N heavy atoms, the SMILES M" | Atoms are missing in the structure, or it is another molecule |
| "the stereochemistry in the structure differs from the SMILES" | Take the isomeric SMILES of this very ligand |
| "the rebuilt structure has wrong stereochemistry" | PDBFixer's loop builder made D-amino acids or cis bonds. Model the loop elsewhere (AlphaFold, Modeller, SWISS-MODEL) and give that structure as the input, or use `gaps: cap` |
| "gaff2 has no parameters for ..." | Unusual chemistry; it needs quantum-chemical fitting. Do not guess parameters. Give the result under `qm: parameters`, see `ligands.md` |
| "CHARMM36m takes ligand parameters from the CGenFF program" | Not an error in the spec: the mol2 files are ready for the CGenFF server, see `ligands.md` |
| "the stream file describes another molecule than the SMILES" | It was made for another protonation state, tautomer or molecule. Upload the mol2 file that the build wrote |
| "neither the stream file nor ... has parameters for" | The stream file and the CHARMM36 port are for different versions of CGenFF. Use the newest of both |
| "CGenFF gives its halogens a lone pair" | Leave `amber` out of `simulation.engines` |
| "these parameters in ... fit no atoms of the ligand" | The atom types in the file from quantum chemistry differ from those in `qm/request.json` |
| "tleap could not build the topology" | The lines from tleap name the residue. Common: atoms with unusual names |
| "pairs of atoms are still closer than 1.2 A" | The listed contacts could not be relaxed away. If both atoms are held, the structure itself has the clash; otherwise try more `membrane.packing_loops` |
| "overlaps are left in the membrane" | More `membrane.packing_loops` or `membrane.padding_nm` |
| "the engines do not agree on the energy" | Do not use the files. Report the system as a bug |
| "the packed ... molecules do not all have the same atoms" | The packing wrote copies of a lipid that differ, which one topology cannot describe. Report it with the build's `mdbuddy.lock.json` |
| "this copy of the CHARMM36 force field has the same dihedral line twice" | It was edited. Download the original |
| "no room for N ions" | Larger `solvent.padding_nm` |

## After the run (`mdbuddy atomistic analyse`)

| Warning | What it means |
|---|---|
| "the volume still changes" | Not equilibrated. Continue the run, or leave out more of its start with `--discard` when comparing |
| "the density is ... outside 0.95-1.15" | Before equilibration this is normal for a system tleap solvated (it starts near 0.8). Afterwards, check the pressure coupling |
| "X moved ... from where it started" | The ligand is leaving its site. Real, or the parameters are poor (see the penalties in `report.json`) |
| "X touches the solute in only ... of the frames" | The ligand is mostly in the solvent. For a weak binder this may be the answer, not an error |
| "the backbone RMSD to the start is ..." | The structure is changing. Check the protonation states and whether the force field suits the protein |
| "the area per lipid still changes" | The membrane is not equilibrated yet |
| "could not find two leaflets normal to z" | The membrane broke, or the trajectory is not of this build |
| "reading a trajectory needs mdtraj" | `pip install mdtraj`; `atomistic doctor` lists it |

**A run crashes in the first steps.** Look at the minimisation first: the energy must be negative and the largest force small.
In AMBER, minimise with the CPU programs (`run.sh` does), since `pmemd.cuda` handles overlaps badly.

**tleap or packmol-memgen not found.** `MDBUDDY_AMBER` must be the environment folder that contains `bin/tleap`.
