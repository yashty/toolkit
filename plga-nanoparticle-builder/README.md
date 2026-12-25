# PLGA nanoparticle builder

A single-page, dependency-free browser tool covering the **Avogadro + PACKMOL + CHARMM-GUI + VMD**
stage of a PLGA–Lopinavir nanoparticle molecular dynamics workflow.

Open `index.html` in any browser. Nothing is installed, nothing is uploaded, no network calls are made.

## Modes

### 1. Particle

Builds a drug-loaded PLGA nanoparticle.

- **Chain builder** — PLGA is constructed atom by atom from internal coordinates (NeRF placement)
  with real ester geometry (C–O 1.35 Å, O–CA 1.44 Å, CA–C 1.52 Å, near-planar ester at ω ≈ 180°)
  and a self-avoiding torsion search, so chains come out as amorphous coils. Lactide and glycolide
  units are drawn stochastically from the chosen ratio; each gets its methyl branch and carbonyl oxygen.
- **Drug** — Lopinavir as a 9-bead coarse-grained molecule, fragment masses apportioned to the
  true molecular weight of 628.80 g/mol.
- **Packing** — PACKMOL-style rejection sampling into a sphere, with core / random / shell seeding.
- **Relaxation** — overdamped minimiser: harmonic bonds, soft-sphere repulsion, hydrophobicity-weighted
  cohesion, spherical confinement, evaluated on a linked-cell neighbour list.
- **Reported** — radius of gyration, equivalent diameter, packing density, drug loading (% w/w from
  true unit masses 72.06 / 58.04 / 628.80), encapsulation fraction, drug–polymer contacts.
- **Exports** — PDB, XYZ, PACKMOL `.inp`, GROMACS `em.mdp` with a box edge sized from the particle.

### 2. + Bilayer

Adds an HIV-like lipid membrane and lets the particle adsorb onto it.

- **Lipid library** — MARTINI-style 4:1 mapping. 12-bead phospholipids (POPC, POPE, POPS, PSM) and
  5-bead cholesterol, bead masses apportioned to each species' real MW.
- **Composition** — defaults to 45 mol% cholesterol, remainder split PE 34 / SM 31 / PS 19 / PC 16,
  approximating HIV-1 envelope lipidomics (the virus buds through raft domains, so the envelope is
  cholesterol- and sphingomyelin-rich). Adjustable.
- **Assembly** — jittered grid sized from a composition-weighted area per lipid, random spin per
  lipid so tails interdigitate, mirrored leaflets.
- **Restraints** — headgroup-plane tethers, lateral patch edges, and 1–3 bonds acting as angle
  potentials (real forces; not drawn in the viewer).
- **Partitioning** — every bead carries a lipophilicity flag and cohesion is strengthened 2.6×
  between hydrophobic pairs, so acyl tails, PLGA methyls and Lopinavir's aromatic/alkyl beads
  attract each other while phosphates, hydroxyls and amides do not.
- **Reported** — P–P thickness, area per lipid, lipids per leaflet, particle–bilayer gap,
  fraction of drug beads in the acyl core.
- **Export** — CHARMM-GUI Membrane Builder recipe: per-leaflet counts, mol%, patch dimensions, steps.

### 3. Protease

Docks Lopinavir into HIV-1 protease.

- **Receptor** — load a PDB from disk. Full column parser handling altLocs, element inference and
  hydrogen stripping. The structure is read locally and never leaves the browser.
- **Site detection** — locates the catalytic Asp25 carboxylates on each chain and centres the search
  box on them; falls back to the crystal-ligand centroid, then the whole-protein centroid, and always
  reports which was used. Sanity-checks the fold (two chains, ~99 residues, Asp25 present).
- **Search** — rigid-body Monte Carlo with simulated annealing (360 steps, cooling schedule,
  Metropolis acceptance) followed by 140 steps of greedy refinement, repeated over N independent runs.
- **Scoring** — Vina-style terms over a linked-cell neighbour list: two gaussians, a repulsion term,
  a hydrophobic term and a hydrogen-bond term. Carbons bonded to N or O are excluded from the
  hydrophobic set, as in Vina's definition.
- **Poses** — clustered at 2 Å RMSD, ranked, clickable. Lists all residues within 4.5 Å and flags
  the known Lopinavir contacts.
- **Crystal-pose validation** — if the file contains the bound inhibitor, it is extracted and the
  docked pose scored against it. Alternate conformations are handled: inhibitors frequently sit in
  two flipped half-occupancy orientations in the pseudo-symmetric dimer, and the better match is
  reported rather than penalising a correct pose for matching the other conformer.
- **Exports** — docked complex PDB, AutoDock Vina config with the detected box centre and
  preparation commands, and a text docking report.

Recommended test structure: [**1MUI**](https://www.rcsb.org/structure/1MUI), HIV-1 protease with
Lopinavir bound (ligand `AB1`). Download it from RCSB and load it — because the crystal pose is in
the file, the docking gets scored against it.

## Verification

Measured values from actual runs, not targets:

| Mode | Result |
|---|---|
| Particle | 11.8 % w/w loading, Rg 18.6 Å (4.8 nm equivalent diameter), density 0.76 g/cm³ |
| Bilayer | P–P thickness 37.6 Å, area per lipid 47.9 Å² at 45 mol% cholesterol, 169 lipids/leaflet |
| Protease, real 1MUI | 2.2 Å centroid displacement from crystal conformer B, 89 % bead overlap |

On 1MUI the top pose contacts Asp25, Gly27, Gly48 and Ile50 — the catalytic dyad and the flap tips.

## Limitations

These are real and they matter if you intend to publish anything downstream.

- **Lopinavir and all lipids are coarse-grained**, not all-atom. For production work use the PACKMOL
  export with your own `lopinavir.pdb`, and let CHARMM-GUI build the all-atom bilayer.
- **The docking ligand is rigid.** It cannot sample Lopinavir's rotatable bonds, so the score is a
  shape-and-contact measure in arbitrary units, *not* a binding affinity. On 1MUI it misses the
  Asp29/Asp30 hydrogen bonds that Lopinavir's cyclic urea makes in the crystal structure, because a
  9-bead model cannot place that group precisely enough. Use AutoDock Vina with a flexible all-atom
  ligand for numbers you intend to report — the Vina config export exists for exactly this handoff.
- **The particle relaxation is not thermostatted MD.** It is an overdamped minimiser, so the
  "drug in acyl core" figure reports where things are, not how fast they get there. It is not a
  kinetics or release-rate prediction.
- **Packing density starts low** (~0.5–0.7 g/cm³ against PLGA's real ~1.3) until the system is
  annealed. Press *Anneal 500* once or twice, or reduce the confinement radius.
- The bilayer is a finite restrained patch, not a periodic membrane.

## References

- Stoll V. *et al.* "X-ray crystallographic structure of ABT-378 (lopinavir) bound to HIV-1 protease."
  *Bioorg Med Chem* 2002;10:2803–2806. [PMID 12057670](https://pubmed.ncbi.nlm.nih.gov/12057670/)
- RCSB PDB entry [1MUI](https://www.rcsb.org/structure/1MUI)
