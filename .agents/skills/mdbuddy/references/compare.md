# Comparison studies (`mdbuddy compare`)

The same command works for a Martini base spec and for an all-atom one (`mdbuddy_atomistic: 1`); what differs
is listed under "All-atom studies" at the end.

One protein in several conditions, with replicas: nanodisc or bilayer, different lipids, temperatures, force
fields or protein models. A study file holds one base spec and says for every variant only what differs.

```yaml
name: br_disc
replicas: 3
base: br.yaml                 # an ordinary spec file, or the spec itself
variants:                     # the first one is the reference (or set reference: <name>)
  bilayer: {}
  nanodisc: {membrane.type: nanodisc, nanodisc.belt: MSP1D1}
  cholesterol: {membrane: {lipids: {POPC: 7, CHOL: 3}}}
```

```bash
mdbuddy compare check study.yaml     # what will be built; all problems in all specs at once
mdbuddy compare build study.yaml     # <name>/<variant>/r1 ... rN, each an ordinary build
<name>/run_all.sh                    # one after the other; or edit <name>/submit_all.sh and sbatch it
mdbuddy compare status study.yaml
mdbuddy compare report study.yaml    # table, report.md, runs.csv, residues.csv in <name>/
```

## Rules

- Settings can be nested or dotted (`membrane.type: nanodisc`). Sections are merged key by key. A lipid
  composition is replaced as a whole.
- **Change one thing per variant.** If two things differ, the report cannot say which one mattered.
  A disc also changes the box, the pressure coupling and the number of lipids; that is part of the condition.
- **Replicas** share the protein model exactly. They differ in the placement of lipids, water and ions and in the
  starting velocities (`replica: 0, 1, 2 ...` is added to the seed for those two). 3 is the minimum for a
  statement, 5 or more is better.
- Building again only builds what is missing, so replicas can be added later by raising `replicas`. Systems whose
  settings changed are refused unless you pass `--force`, which deletes them with their trajectories.
- `run_all.sh` runs the first replica of every variant before the second ones, so there is something to compare
  early. Both scripts continue where they stopped.

## The report

Each run gives one number per quantity: its average after the first quarter of the production run (`--discard`).

| Quantity | How |
|---|---|
| Thickness near the protein | head group to head group, lipids within 1.5 nm of the backbone in the membrane plane. The fair one between a disc and a bilayer |
| Thickness, all lipids | same, all lipids. In a disc it includes the thin rim |
| Area per lipid | bilayers only; approximate with a protein |
| Tilt | angle between the protein's present and starting orientation, relative to the membrane or disc |
| Backbone RMSD, RMSF | to the start; around the average structure |
| Lipids touching the protein | lipids with a bead within 0.6 nm |
| Enrichment | share of a lipid among those touching the protein, divided by its share in the membrane. In a small disc most lipids touch the protein, so the values are pushed towards 1: do not compare them with a bilayer |

`residues.csv` has fluctuation and lipid contact (share of time) for every residue, with the numbering of the
input structure.

**How to read it.** Values are mean ± standard error over the replicas. Differences to the reference have a 95 %
confidence interval (Welch's t). The replicas are the sample: frames of one trajectory are not independent, so
averaging over them would make chance look significant.
- **resolved**: the interval excludes zero.
- **not resolved**: these runs cannot tell. It does not mean "no difference". Say so when you report it, and
  suggest more replicas or longer runs.
- With many quantities, some look resolved by chance. The report says how many to expect.
- A resolved difference is a property of the model. With an elastic network, the protein cannot change its fold,
  so a small RMSD or RMSF difference says little; use `model: go` for questions about conformation.
- Notes under the table list runs that are missing, shorter than others, or failed the checks of
  `mdbuddy analyse`. Deal with those first.

## All-atom studies

The study file is the same. The variants change keys of the all-atom spec (`forcefield.water: tip3p`,
`solvent.salt: KCl`, `system: membrane`, a mutation, a pH), and the runs are ordinary all-atom builds.

- **What replicas share.** In an all-atom build the structure, the parameters and the placement of water and
  lipids are deterministic, so replicas differ only in the positions of the ions and in the starting velocities.
  The report says so. For a membrane that means the lipids start from the same arrangement in every replica:
  they diverge during the run, but more slowly than in Martini, so give them time before comparing.
- **The ligand parameters of the first replica are used again** (assigning them costs minutes and cannot differ).
- The run scripts call the first engine the build has: `gromacs/run.sh`, `amber/run.sh`, or
  `python openmm/run_openmm.py`. Running other engines by hand is fine; the report reads the engine that wrote
  a production trajectory.
- Quantities: density, backbone RMSD and fluctuation, how far each ligand moved and its closest contact with the
  solute, and for a membrane the area per lipid, the thickness and the order of the chains. There is no
  per-residue table yet.
