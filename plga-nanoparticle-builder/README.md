# PLGA nanoparticle builder

A single-page, dependency-free browser tool covering the **Avogadro + PACKMOL + CHARMM-GUI + VMD**
stage of a PLGA–Lopinavir nanoparticle molecular dynamics workflow.

Open `index.html` in any browser. Nothing is installed, nothing is uploaded, no network calls are made.

Setups can be saved by name in the browser and copied out as text to share or restore. A loaded
receptor is not stored in a configuration — reload the PDB after restoring one.

## Modes

### 1. Particle

Builds a drug-loaded PLGA **core fragment**.

> **Scale.** This is a simulatable piece of a nanoparticle core, not a whole particle. Real
> lopinavir–PLGA nanoparticles are roughly 140–260 nm, built from 5–139 kDa polymer; an all-atom
> model of one would run to about 10^9 atoms, which is why model fragments are standard practice
> for atomistic MD. Mass ratios such as drug loading (% w/w) carry over to the real particle;
> absolute size and chain count do not. The panel reports "fragment diameter" for this reason.
>
> "Drug within core" is likewise a geometric measure of this model — the fraction of drug atoms
> inside the polymer surface. It is **not** experimental encapsulation efficiency, which describes
> how much drug ends up in particles during synthesis.

- **Chain builder** — PLGA is constructed atom by atom from internal coordinates (NeRF placement)
  with real ester geometry (C–O 1.35 Å, O–CA 1.44 Å, CA–C 1.52 Å, near-planar ester at ω ≈ 180°)
  and a self-avoiding torsion search, so chains come out as amorphous coils. Lactide and glycolide
  units are drawn stochastically from the chosen ratio; each gets its methyl branch and carbonyl oxygen.
- **Drug** — Lopinavir as its **all-atom heavy-atom structure**: 46 atoms, C37N4O5, 49 bonds,
  4 rings, taken from the crystallographic conformer of ligand `AB1` in RCSB entry
  [1MUI](https://www.rcsb.org/structure/1MUI) (altLoc A, recentred). Hydrogens are absent and
  their mass is distributed over the heavy atoms so the total is the true 628.80 g/mol.
  Per-atom hydrophobicity is derived from connectivity (a carbon bonded to N or O is not
  hydrophobic), so partitioning is driven by the real substitution pattern.
- **Any other molecule** can be loaded from SDF/MOL (V2000), MOL2 or PDB. Hydrogens are stripped
  with their mass folded onto the heavy atom they are bonded to, the largest connected fragment is
  kept, and connectivity, radii, hydrophobicity, rotatable bonds and the intramolecular pair list
  are all re-derived. SDF and MOL2 carry explicit bond orders, which are used; PDB bonds are
  derived from covalent radii. The loaded molecule drives packing, membrane partitioning and
  docking alike.
- **Packing** — PACKMOL-style rejection sampling into a sphere, with core / random / shell seeding.
- **Relaxation** — overdamped minimiser: harmonic bonds, soft-sphere repulsion, hydrophobicity-weighted
  cohesion, spherical confinement, evaluated on a linked-cell neighbour list.
- **Reported** — radius of gyration, equivalent diameter, packing density, drug loading (% w/w from
  true unit masses 72.06 / 58.04 / 628.80), encapsulation fraction, drug–polymer contacts.
- **Exports** — PDB, XYZ, PACKMOL `.inp`, GROMACS `em.mdp` with a box edge sized from the particle,
  a MOL2 of the current molecule, and a **GROMACS topology skeleton** (below).

#### Topology skeleton

Enumerating the bonded terms from connectivity is purely mechanical, and this does it exactly:
the atom list plus every bond, 1–4 pair, angle, proper dihedral and improper candidate, for both
the drug and the first PLGA chain of the current system.

What it deliberately does **not** contain is atom types, partial charges and force constants.
Those need CGenFF or Antechamber, and the file leaves them as `XX` and `0.000` placeholders rather
than guessing values that would look valid and run. The header carries the commands for both the
CGenFF and Antechamber routes.

Tick **Add hydrogens** and the topology, PDB, XYZ and MOL2 exports all include them (see below).
Each PLGA chain carries its own random lactide/glycolide sequence, so a chain other than the one
exported needs its own topology.

#### Hydrogens

Hydrogen counts are decided from connectivity and local geometry: the number of heavy neighbours,
planarity at three-coordinate atoms, ring membership and ring planarity for two-coordinate
carbons, and the C–O bond length to tell a carbonyl from a hydroxyl. Positions are placed from
local geometry at ideal bond lengths (C–H 1.09 Å, N–H 1.01 Å, O–H 0.96 Å), with methyls staggered
against the far neighbour.

Two correctness points worth knowing, because both came out of testing rather than inspection:

- **Perception runs on clean geometry, never on relaxed coordinates.** For a loaded molecule the
  counts are perceived once from the file's own geometry; for PLGA they are recorded by the chain
  builder from construction. This matters: relaxed polymer bonds deviate from the length they were
  built with by up to ~1 Å, which is enough to make perception fail outright — compressed methyls
  read as `=CH2` and stretched carbonyls read as hydroxyls. The exports state the measured
  deviation so you know to minimise before using the coordinates.
- **Residue names avoid collisions.** PLGA units are `LAC` and `GCL`, and the terminal `OXT`
  belongs to the final unit. The glycolide unit is deliberately not `GLY`, which is glycine's
  three-letter code — testing the GROMACS scripts against a protein showed an index selection for
  the polymer silently picking up 182 glycine atoms. `TER` is avoided likewise, being a PDB record
  keyword.
- **The PLGA chain is capped at both ends**, as `HO-CH2-C(=O)-[O-CHR-C(=O)]-...-OH`. The seed is a
  complete glycolic unit rather than a stub and the acid terminus carries its hydroxyl oxygen, so
  the termini protonate correctly and the heavy-atom count matches the reported chain mass.

Verified against known answers: lopinavir returns exactly **48** hydrogens (C37**H48**N4O5), and a
PLGA chain returns exactly 4·(lactic) + 2·(glycolic) + 2, e.g. 88 for a 13/17 chain. Every placed
hydrogen sits at its ideal bond length, and on lopinavir the closest H···H contact is 1.78 Å and
the closest H···heavy 1.95 Å, so nothing is placed on top of anything else.

The enumeration is verified against an independent implementation. For lopinavir: 46 atoms,
49 bonds, 66 angles, 82 proper dihedrals, 14 improper candidates, 70 1–4 pairs — all matching.
A PLGA chain at DP 30 comes out as 137 atoms and 136 bonds, i.e. acyclic, as PLGA must be.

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
- **Search** — Monte Carlo with simulated annealing over position, orientation and **15 rotatable
  bonds**, followed by greedy coordinate descent over every degree of freedom with shrinking steps,
  repeated over N independent runs. Rotatable bonds are found as acyclic bridges in the bond graph
  with both ends non-terminal, excluding the two amide C–N bonds; ring bonds fall out automatically
  as non-bridges, so no ring perception is needed. Every torsion is randomised at the start of each
  run, so the search does not inherit the crystallographic conformation. Bond lengths, angles and
  ring geometry are held fixed.
- **Scoring** — Vina-style terms over a linked-cell neighbour list: two gaussians, a repulsion term,
  a hydrophobic term and a hydrogen-bond term, using Vina's X-S radii for both ligand and receptor.
  Carbons bonded to N or O are excluded from the hydrophobic set, as in Vina's definition.
  An intramolecular term over atom pairs more than three bonds apart stops the flexible ligand
  folding through itself. That term is **repulsion only** — adding the attractive terms there
  curls the ligand up and measurably worsens the poses, so they are deliberately left out.
- **Poses** — clustered at 2 Å RMSD, ranked, clickable. Lists all residues within 4.5 Å and flags
  the known Lopinavir contacts.
- **Crystal-pose validation** — if the file contains the bound inhibitor it is extracted and the
  docked pose scored against it by **heavy-atom RMSD**, matched by atom name. RMSD is shown for
  every pose in the ranking, so a mis-ranked near-native pose is visible. Alternate conformations
  are handled: inhibitors frequently sit in two flipped half-occupancy orientations in the
  pseudo-symmetric dimer, and the better match is reported rather than penalising a correct pose
  for matching the other conformer. RMSD is **not symmetry-corrected**, so equivalent phenyl flips
  count as error.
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
| Protease, real 1MUI | top-ranked pose 2.65 Å heavy-atom RMSD from crystal conformer B, 46/46 atoms matched |
| Protease, real 1HVR | top-ranked pose 12 Å from the crystal position — **fails on this system** |
| Hydrogen addition | lopinavir exactly 48 H (C37H48N4O5); PLGA chain exactly 4L + 2G + 2; all bond lengths ideal, no clashes |
| Topology enumeration | lopinavir 46/49/66/82/14/70 (atoms/bonds/angles/dihedrals/impropers/pairs), matching an independent implementation; PLGA DP30 chain 137 atoms / 136 bonds, acyclic |
| Molecule loading | lopinavir round-trips through SDF and MOL2 at 46 atoms / 15 rotatable bonds; XK263 from 1HVR loads at 46 atoms / 8 rotatable bonds, correctly fewer for a rigid cyclic urea |

On 1MUI every run finds the right pocket and contacts all six reference residues — Asp25, Asp29,
Asp30, Gly27, Gly48 and Ile50. The all-atom ligand reaches the Asp29/Asp30 hydrogen bonds that the
earlier coarse-grained model could not.

**The scoring function is the limiting factor, and this is measured, not assumed.** Scoring the
deposited crystal pose directly gives −17.67, and an under-sampled search returns −10.13 at 2.65 Å
RMSD — but raising the run count to 40 finds **lower** scores at **worse** RMSD (−13.3 at 6.1 Å,
−13.7 at 2.2 Å, −14.6 at 5.4 Å across three seeds). More search finds deeper minima that are not
the native pose. That is the signature of a scoring-function limitation rather than a search one,
and it is why the ranking should be treated as a shortlist to inspect rather than a prediction.
The per-pose RMSD column exists so this is visible instead of hidden.

A second system makes the limitation plainer. Docking XK263 into 1HVR — a different
protease–inhibitor pair, with the site correctly located on the Asp25 dyad — puts the top pose
about 12 Å from the crystal position, and every pose in the ranking between 10 and 19 Å. The
centroid is displaced, so this is not an artefact of name-matched RMSD on a C2-symmetric ligand.
**The 1MUI result does not generalise.** Treat the ranking as a shortlist to inspect, never as a
prediction.

## Limitations

These are real and they matter if you intend to publish anything downstream.

- **The lipids are coarse-grained**, not all-atom. Let CHARMM-GUI build the all-atom bilayer.
- **The docking score is not a binding affinity.** It is a shape-and-contact measure in arbitrary
  units from a hand-rolled function with no electrostatics, desolvation or hydrogen-bond
  directionality. Its global minimum is not the native pose (see above). Use AutoDock Vina for
  numbers you intend to report — the Vina config export exists for exactly this handoff.
- **Ligand bond lengths, angles and rings are fixed** at the 1MUI conformer; only torsions are
  sampled. There is no conformer generation and no ring puckering.
- **No force-field parameters.** Hydrogens can be added, but atom types, charges and force
  constants still require CGenFF or Antechamber. Energy-minimise after adding hydrogens: their
  positions are idealised, and the heavy-atom coordinates they are built on are relaxed rather
  than quantum-chemical.
- **The particle relaxation is not thermostatted MD.** It is an overdamped minimiser, so the
  "drug in acyl core" figure reports where things are, not how fast they get there. It is not a
  kinetics or release-rate prediction.
- **Packing density starts low** (~0.5–0.7 g/cm³ against PLGA's real ~1.3) until the system is
  annealed. Press *Anneal 500* once or twice, or reduce the confinement radius.
- The bilayer is a finite restrained patch, not a periodic membrane.

## Validation

`validation/` tests the builder's drug–polymer interaction energy against a
published Flory–Huggins miscibility ordering (Dalvi et al. 2021, PMC8484083,
coumarin-6 against PGA / PLGA 25:75 / 50:50 / 75:25 / PLA).

**It does not reproduce the ordering, and the reason matters more than the
result: the measurement cannot resolve composition differences at all.** The
seed-to-seed spread is larger than the gaps between compositions — separating
neighbouring compositions would need 10³–10⁴ replicas each.

An earlier 4-seed run of the same harness looked like near-perfect agreement
with the published ordering. It was noise. See
[validation/README.md](validation/README.md), which records that trap, because
it is the kind of false positive this sort of tool invites.

The practical consequence: use the builder to construct systems, not to rank
formulations.

## Running the simulations

`gromacs/` holds a validated pipeline for the systems this tool exports: mdp files for
minimisation, NVT, NPT and production (isotropic and semi-isotropic), a driver script, an analysis
script and a topology template. See [gromacs/README.md](gromacs/README.md), which also records
what was tested and what could not be.

## References

- Stoll V. *et al.* "X-ray crystallographic structure of ABT-378 (lopinavir) bound to HIV-1 protease."
  *Bioorg Med Chem* 2002;10:2803–2806. [PMID 12057670](https://pubmed.ncbi.nlm.nih.gov/12057670/)
- RCSB PDB entry [1MUI](https://www.rcsb.org/structure/1MUI)
