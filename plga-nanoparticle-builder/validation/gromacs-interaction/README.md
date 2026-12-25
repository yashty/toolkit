# GROMACS interaction energies: PLGA 50:50 vs PLA

The browser model could not resolve PLGA compositions. This asks whether a
**real force field** does better on the same question.

## Question

The benchmark ([Dalvi et al. 2021, PMC8484083](https://pmc.ncbi.nlm.nih.gov/articles/PMC8484083/))
found PLGA 50:50 the *most* compatible with a hydrophobic molecule and PLA the
*least* — the largest gap in their series. Does a GAFF2 drug–polymer interaction
energy reproduce that direction?

## What was done

Every step was run here, not described:

1. **Structures** exported from the builder: one DP-25 chain at 50:50 and one at
   100:0, plus lopinavir, all with hydrogens. The PDB export carries `CONECT`
   records — added for this work, because distance-based bond perception
   fragmented the relaxed PLA chain into ~29 pieces.
2. **Geometry** cleaned with Open Babel MMFF94. Done in two steps
   (convert, then minimise): the one-step form silently added two hydrogens to
   PLA, protonating a carbonyl.
3. **Parameters** from AmberTools 26: `antechamber` with GAFF2 and AM1-BCC
   charges, then `parmchk2`. Charges were computed single-point on the
   MMFF94 geometry (`maxcyc=0`) — a full AM1 optimisation of a 200-atom chain
   runs for hours and the geometry was already reasonable.
4. **GROMACS topologies** via acpype, with `[atomtypes]` merged across molecules.
5. **Simulation**: 1 chain + 1 drug, vacuum, stochastic dynamics at 310 K,
   500 ps per replica, interaction energy from `energygrps` averaged over the
   last 400 ps. Vacuum pairwise interaction is the closest analogue to the
   paper's Blends/χ calculation, which docks base against screen without solvent.

Chemistry was verified at every stage rather than assumed. GAFF2 typing gives
lopinavir 18 aromatic carbons, 13 aromatic H, 3 N–H, 1 O–H and 3 carbonyls —
independently matching the builder's own hydrogen perception. Both polymers type
as exactly 25 carbonyl C, 25 carbonyl O, 24 ester O and 2 hydroxyls, i.e. a
DP-25 chain with two real termini. Formulas: PLGA 50:50 = C₆₂H₇₆O₅₁,
PLA = C₇₄H₁₀₀O₅₁, both with 25 degrees of unsaturation for 25 C=O.

## Pilot result, n = 10

| | Coul-SR | LJ-SR | total | sd |
|---|---|---|---|---|
| PLGA 50:50 | −78.22 | −109.93 | **−188.15 ± 10.99** | 34.76 |
| PLA (100:0) | −72.75 | −122.20 | **−194.95 ± 9.79** | 30.95 |

kJ/mol, mean ± standard error.

Difference **+6.79 kJ/mol**, Welch **t = 0.46** — within noise. The nominal
direction is opposite to the published one (PLA slightly stronger), but it is
not a real difference at this sample size.

**The real force field does not reproduce the ordering either — and once again
the obstacle is resolution, not direction.**

## Two things the decomposition shows

**The terms pull opposite ways and nearly cancel.** PLGA 50:50 wins on
electrostatics (−78.2 vs −72.8; more ester density per unit) while PLA wins on
dispersion (−122.2 vs −109.9; more methyls, more atoms). The total is the small
residue of two larger competing terms, which is exactly why it is hard to
resolve.

**At fixed DP the two chains are different sizes.** PLA is C₇₄ against C₆₂ —
125 heavy atoms against 113. More atoms means more dispersion contacts, so
comparing *total* interaction energy at matched degree of polymerisation is
confounded. Normalising per heavy atom:

| | per heavy atom | sd/atom |
|---|---|---|
| PLGA 50:50 | **−1.6650** | 0.3076 |
| PLA | −1.5596 | 0.2476 |

which flips the direction to *agree* with the published ordering. **That
normalisation was chosen after seeing the result, so it is a hypothesis, not a
finding** — and it is still within noise (t ≈ 0.84). It is recorded here because
hiding it would be worse, not because it rescues anything.

A cleaner design would match polymer *molar mass* rather than DP, which removes
the confound by construction instead of by division.

## What it would take

From the pilot's own variance, separating the compositions per heavy atom at two
standard errors needs **n ≈ 57 replicas per composition** — unlike the browser
model's 10³–10⁴, this is reachable. A confirmatory run at n = 40 each is in
`res40_*.txt` where present.

That is the real difference between the two attempts. The browser model's
measurement was hopeless by orders of magnitude; the force-field measurement is
merely underpowered at n = 10, and a few hours of compute would settle it.

## Reproducing

```bash
./parameterise.sh <name>          # antechamber + parmchk2, GAFF2 + AM1-BCC
python3 setup.py <poly> out.gro   # place drug beside chain
./run_ie.sh <poly> <replicas>     # EM, then N × 500 ps, print Coul-SR and LJ-SR
```

Needs GROMACS, AmberTools and acpype. Here: GROMACS 2023.3, AmberTools 26.0 via
conda-forge, acpype 2026.11.25, Open Babel 3.1.1.

## Honest limits

- **Vacuum, not solvent.** Chosen to mirror the benchmark's method. A solvated
  calculation would be the more physical measurement and a much larger job.
- **One chain, one drug, one sequence per composition.** The 50:50 chain has one
  particular random lactide/glycolide arrangement; the paper itself notes that
  χ depends on where the lactide residues sit.
- **Lopinavir, not coumarin-6.** PubChem was unreachable throughout
  (`PUGREST.ServerBusy`), so the benchmark molecule could not be fetched. The
  published ordering is for coumarin-6.
- **Interaction energy is not χ.** χ is built from mixing energies of pure
  components and is intensive; this is a pairwise interaction energy. Agreement
  in direction would be suggestive, not equivalent.
