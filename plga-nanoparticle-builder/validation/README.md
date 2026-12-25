# Validation against published data

Does the builder's drug–polymer interaction energy reproduce a miscibility
ordering that somebody already established experimentally and computationally?

**Short answer: no, and not because it gets the ordering wrong — because the
measurement cannot resolve composition differences at all. The seed-to-seed
noise is larger than the differences between polymer compositions.**

## The benchmark

Dalvi *et al.*, *J Mater Sci: Mater Med* (2021) **32**:112 —
"Influence of lactide vs glycolide composition of poly(lactic-co-glycolic acid)
polymers on encapsulation of hydrophobic molecules: molecular dynamics and
formulation studies".
[PMC8484083](https://pmc.ncbi.nlm.nih.gov/articles/PMC8484083/)

They computed the Flory–Huggins interaction parameter χ for **coumarin-6**
against PGA, PLGA 25:75, PLGA 50:50, PLGA 75:25 and PLA at 25-, 50- and
100-mer, using the Materials Studio Blends module over 10⁶ pair configurations
at 298 K, alongside microreactor-produced nanoparticles characterised by DLS and
TEM. Lower χ means better miscibility. Their ordering, best to worst:

```
PLGA 50:50  ≥  PLGA 25:75  >  PGA  >  PLGA 75:25  ≈  PLA
```

with χ rising with chain length, i.e. shorter chains more compatible.

This is a good benchmark because the claims are sharp and falsifiable: 50:50 is a
**non-monotonic optimum**, glycolide-rich beats lactide-rich, and pure PLA is
worst.

## What this harness does

```bash
node run_validation.js                      # defaults: 8 seeds, 1500 steps
node run_validation.js --seeds 32 --steps 1500
node run_validation.js --mol coumarin6.sdf  # use the benchmark molecule
```

It mirrors the paper's setup as closely as the builder allows — one polymer
chain, one drug molecule, matched degrees of polymerisation — sweeps the five
compositions at 25- and 50-mer over N random seeds, and ranks them by
non-bonded drug–polymer interaction energy per drug heavy atom (more negative =
stronger interaction). It then reports whether the ranking matches the published
one, whether the top two are statistically separated, and how many replicas
would be needed to resolve the gaps.

## Result

Run with 32 seeds, 1500 relaxation steps, lopinavir:

| 25-mer | energy/drug atom | std err | sd | rank |
|---|---|---|---|---|
| PGA (0:100) | −0.3177 | ±0.1181 | 0.668 | 5 |
| PLGA 25:75 | −0.4141 | ±0.0769 | 0.435 | 3 |
| **PLGA 50:50** | **−0.4621** | ±0.0811 | 0.459 | **1** |
| PLGA 75:25 | −0.4159 | ±0.0701 | 0.397 | 2 |
| PLA (100:0) | −0.3313 | ±0.0709 | 0.401 | 4 |

| 50-mer | energy/drug atom | std err | sd | rank |
|---|---|---|---|---|
| **PGA (0:100)** | **−0.7003** | ±0.1077 | 0.609 | **1** |
| PLGA 25:75 | −0.2947 | ±0.2055 | 1.163 | 5 |
| PLGA 50:50 | −0.6720 | ±0.1173 | 0.664 | 2 |
| PLGA 75:25 | −0.4240 | ±0.1381 | 0.781 | 3 |
| PLA (100:0) | −0.3776 | ±0.1671 | 0.945 | 4 |

Best versus runner-up: **t = 0.43** (25-mer) and **t = 0.18** (50-mer). Both are
well within noise. The two chain lengths do not even agree with each other on
which composition wins.

**Verdict: the ordering is not reproduced.**

## The part worth reading

An earlier run of this same harness with **4 seeds** produced, for 50-mer:

```
50 > 25 > 0 > 100 > 75      (this tool, 4 seeds)
50 > 25 > 0 > 75  ≈ 100     (published)
```

The top three were exactly right and the bottom two were the published tied
pair. It looked like near-perfect agreement. Taking that to 32 seeds destroyed
it completely.

**That agreement was a random fluctuation.** Reporting the 4-seed run would have
been a false validation success, and nothing about the output would have
signalled it. This is why the harness now reports standard errors, a separation
test on the top two, and the replica count that would actually be needed.

## What it would take

From the run's own variance, at two standard errors:

| | pooled sd | best vs worst | adjacent ranks |
|---|---|---|---|
| 25-mer | 0.483 | Δ=0.145 → **n ≈ 90** | Δ=0.046 → **n ≈ 874** |
| 50-mer | 0.856 | Δ=0.406 → **n ≈ 36** | Δ=0.028 → **n ≈ 7341** |

So separating the best composition from the worst would take on the order of
10² replicas, and separating neighbouring compositions — which is what ranking
a formulation actually requires — would take 10³–10⁴.

Those numbers are the real finding. A measurement needing 10³–10⁴ replicas to
separate neighbouring compositions is not fit for ranking formulations, however
many replicas you are willing to run, because the quantity being measured is not
the right one:

- The interaction energy here is **extensive** in polymer size. Flory–Huggins χ
  is intensive and built from the mixing energies of pure components. The
  harness therefore refuses to compare chain lengths and says why, rather than
  reporting a spurious disagreement.
- The energy model has **no electrostatics** and a binary hydrophobicity flag.
  The published 50:50 optimum is attributed to spatial arrangement and the
  balance of polymer–polymer against polymer–drug binding — there is no term in
  this model that could produce a non-monotonic optimum for the right reason.
- One chain and one molecule is a very small system; the random coil
  conformation and the random lactide/glycolide sequence dominate the signal.

## Caveat on the molecule

The published ordering is for **coumarin-6**. The run above used lopinavir,
because PubChem was returning `PUGREST.ServerBusy` throughout this session and
the benchmark molecule could not be downloaded. Pass `--mol coumarin6.sdf` to
run it properly:

```bash
curl -o coumarin6.sdf \
  "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/coumarin%206/SDF?record_type=3d"
node run_validation.js --mol coumarin6.sdf --seeds 32
```

This does not rescue the result. The failure is that the measurement cannot
resolve composition at all, which is a property of the model and the protocol,
not of which hydrophobic molecule is used. But the comparison is not strictly
like-for-like until it is run on coumarin-6, and that should be done before
quoting these numbers anywhere.

## Follow-up: does a real force field do better?

[`gromacs-interaction/`](gromacs-interaction/) repeats the question with GAFF2
parameters (AmberTools, AM1-BCC charges) and GROMACS, comparing PLGA 50:50
against PLA — the largest gap in the published series.

It does not reproduce the ordering either, but it fails far less badly. The
difference is **+6.8 kJ/mol at t = 0.46** (n = 10): underpowered rather than
hopeless. Separating the compositions needs **n ≈ 57 replicas**, against the
10³–10⁴ the browser model would need. The force-field measurement is a real
measurement that happens to be noisy; the browser one is not measuring the right
thing at all.

## What this means for the tool

Use it to build systems, not to rank formulations. The interaction energy
readout is fine for watching a single system relax; it is not a compatibility
metric. If you want polymer–drug compatibility, compute χ or an interaction
free energy from a real force field in GROMACS — `../gromacs/` sets that up —
and validate *that* against this same benchmark before trusting it.
