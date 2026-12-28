# Troubleshooting all-atom builds

| Message | What to do |
|---|---|
| "the structure has groups that the spec does not mention" | Decide for each one: `ligands` (with SMILES) or `structure.remove`. Look up what it is first; a cofactor may be essential |
| "the structure has missing loops" | Set `structure.gaps`, see SKILL.md |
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

**A run crashes in the first steps.** Look at the minimisation first: the energy must be negative and the largest force small.
In AMBER, minimise with the CPU programs (`run.sh` does), since `pmemd.cuda` handles overlaps badly.

**tleap or packmol-memgen not found.** `MDBUDDY_AMBER` must be the environment folder that contains `bin/tleap`.
