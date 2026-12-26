# Nanodiscs (`membrane.type: nanodisc`)

A nanodisc is a round piece of bilayer held together by two copies of a membrane scaffold protein (MSP).
MDBuddy builds the two belts, coarse-grains them, and has COBY fill the inside with lipids, with or without
a membrane protein.

```yaml
protein: {source: opm, id: 1c3w, chains: [A]}   # or {source: none} for an empty disc
membrane:
  type: nanodisc
  lipids: {POPC: 3, POPG: 1}
nanodisc:
  belt: MSP1D1
```

## Choosing the belt

| `belt` | Size built | Lipids per leaflet, empty (POPC at 0.6 nm²) | Experiment |
|---|---|---|---|
| `MSP1D1dH4H5` | 7.5 nm | 41 | 7 nm, 20-32 DMPC |
| `MSP1D1dH5` | 8.6 nm | 58 | 8-8.5 nm, 50 DMPC |
| `MSP1D1` (default) | 9.6 nm | 78 | 9.5 nm, 80 DMPC |
| `MSP1E3D1` | 12.8 nm | 154 | about 12-13 nm |

Experimental values: Hagn et al. 2013 (doi:10.1021/ja310901f, Table 1), Bengtsen et al. 2020
(doi:10.7554/eLife.56518: 100 ± 14 and 65 ± 13 DMPC per disc for the two shortest) and Denisov et al. 2004
(doi:10.1021/ja0393574).

- **The shortened belts are filled more than in experiments.** Set `lipids_per_leaflet` (e.g. 50 for
  `MSP1D1dH5`, 25-32 for `MSP1D1dH4H5`) when the experimental ratio matters. It applies to both leaflets and is
  split by the lipid ratios. With a protein in the disc, use the ratio measured with that protein.
- MDBuddy measures the protein's width in the membrane. It stops if the protein does not fit, and warns if
  less than one shell of lipids (0.8 nm) is left, naming the smallest belt that is large enough.
- **Another scaffold protein**: `nanodisc.sequence` takes the one-letter sequence of the part that wraps the
  lipids, without tag and linker. Its length sets the size. It is built as one continuous helix, with the
  two copies crossing at the middle of the sequence, which is a guess. MSP2N2 is not suited: one copy goes
  round almost twice.
- **Your own belt**: `nanodisc.structure` takes a PDB file with a closed belt of any number of chains (an NMR
  model such as 2N5E, saposins, peptides, the output of another builder). It is centred and turned for you.

## How the belts are built

One helix bent into a circle, 0.15 nm per residue. The helix repeats every 11 residues in 3 turns, so one face
points inwards all the way round; MDBuddy turns the hydrophobic face to the lipids. The belts are antiparallel,
1.2 nm apart, and cross at helix 5 (or where it was deleted). These rules come from the ten NMR models of
PDB 2N5E (Bibow et al. 2017, doi:10.1038/nsmb.3345), and a test compares them. For MSP1E3D1 there is no such
structure: the crossing point keeps the same helix pairs (5 with 5, 4 with 6) and is an assumption.

The first 11 residues of the MSP1D1 family are left out, because they do not wrap the lipids.

Each belt has an elastic network of its own (`network: separate`), so the belts can slide and the disc can
change shape. `network: joined` also ties the belts together. It fixes their alignment, so do not use it to
study the belts.

## What differs from a bilayer build

- **Pressure coupling is isotropic** in every stage, because the disc tumbles.
- **The box is a cube** with `membrane.water_padding` around the largest dimension, so the disc can turn round
  without meeting its periodic copy. Keep that in mind if you set `membrane.box` yourself.
- Centre-of-mass motion is removed for the whole system (`comm_groups: [System]`).
- The transmembrane part of the protein, not its centre of mass, is put in the middle of the disc.
- After COBY, MDBuddy checks that every lipid is inside the belt. A disc with its lipids outside is a valid
  topology and passes grompp, so this check matters.

## After the run

`mdbuddy analyse` works in the frame of the disc: belt radius, thickness, lipids that escaped or changed leaflet,
and the protein's tilt relative to the disc. "Left the disc" usually means too many lipids.

Lipids in a disc are not a small bilayer: the ones next to the belt are thinner and less ordered than those in the
centre (Bengtsen et al. 2020; Stepien et al. 2020, doi:10.1016/j.bbamem.2020.183420). To see what the disc does to
a protein, compare it with a bilayer: `compare.md`, example `examples/compare_disc_vs_bilayer_m3.yaml`.

Not available yet: polymer discs (SMALP), circularised belts, `cg_proteins` or self-assembly in a disc.
