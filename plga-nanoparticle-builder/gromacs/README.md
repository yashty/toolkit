# GROMACS run scripts

Takes a structure exported from the builder through solvation, neutralisation,
minimisation, NVT, NPT and production MD, then analyses the trajectory.

```
mdp/                parameter files, CHARMM36 settings
  em.mdp            steepest-descent minimisation
  ions.mdp          throwaway .tpr for gmx genion
  nvt.mdp           100 ps restrained NVT at 310 K
  npt.mdp           500 ps restrained NPT at 1 bar, isotropic
  md.mdp            100 ns production, isotropic
  npt_membrane.mdp  as npt.mdp, semi-isotropic coupling
  md_membrane.mdp   as md.mdp, semi-isotropic coupling
run_md.sh           the pipeline
analyse.sh          trajectory analysis
topol_template.top  topology skeleton to fill in with real parameters
```

## Use

```bash
# smoke test first — 2000 steps per stage, a few minutes
TEST=1 ./run_md.sh nanoparticle.pdb topol.top

# the real thing
./run_md.sh nanoparticle.pdb topol.top

# nanoparticle sitting on a bilayer: semi-isotropic pressure coupling
./run_md.sh --membrane system.pdb topol.top

# then
./analyse.sh
```

Every stage is skipped when its output already exists, so a re-run resumes
rather than starting over. Useful variables: `GMX` (default `gmx`), `NT`
(e.g. `NT="-ntmpi 1 -ntomp 8"`), `BOXD` (nm of padding, default 1.5), `CONC`
(salt molarity, default 0.15), `PNAME`/`NNAME` (ion names — use `SOD`/`CLA`
with a CHARMM36 ion set), `DRUGRES` (drug residue name, default `LPV`).

## You must supply the force field

**The builder produces coordinates and connectivity. It does not produce force
field parameters, and these scripts cannot invent them.** `run_md.sh` refuses to
start without a `topol.top` that includes a force field, and says so.

To get there:

1. Export the drug from the builder as **MOL2 with hydrogens**.
2. CGenFF: upload to [cgenff.com](https://cgenff.com) (or run `cgenff` locally)
   to get `drug.str`, then
   `python cgenff_charmm2gmx.py DRUG drug.mol2 drug.str charmm36.ff`.
   Check every penalty it reports — anything above about 50 needs attention
   before you simulate with it.
   Antechamber: `antechamber -i drug.mol2 -fi mol2 -o drug.prep -fo prepi -c bcc
   -nc <net charge>`, then `parmchk2` and `acpype`.
3. Do the same for a PLGA chain. Each chain carries its own random
   lactide/glycolide sequence, so either parameterise each one or build the
   system from a single repeated sequence.
4. Assemble `topol.top` from `topol_template.top`.
5. Use the builder's **Topology** export as a cross-check: if the bond, angle or
   dihedral counts differ from what your parameteriser emitted, something went
   wrong in conversion.

The mdp files use CHARMM36 conventions (`vdw-modifier = force-switch`,
`rvdw-switch = 1.0`, `rvdw = rcoulomb = 1.2`, `DispCorr = no`). For an
Amber/GAFF topology, switch to the alternative block noted at the bottom of
`em.mdp`.

## Index groups

`run_md.sh` builds `index.ndx` by explicit group arithmetic rather than by
guessing group numbers:

```
keep 0                  # System only
r SOL TIP3 HOH ... → Solvent      (group 1)
!1                  → Solute       (group 2)
```

Those two are mandatory and their numbering is deterministic. `Drug` and
`Polymer` are optional and are added one at a time, each kept only if it
actually appears — `gmx make_ndx` creates **no group at all** when a residue
name matches nothing, which would silently misalign every subsequent
`name N` command.

`Solute`/`Solvent` are what the thermostat couples to; `Drug`/`Polymer` are used
by the analyses.

### Residue names

PLGA units are `LAC` (lactide) and `GCL` (glycolide), and the terminal `OXT`
belongs to the final unit. The glycolide unit is deliberately **not** called
`GLY`: that is glycine's three-letter code, and a glycolide residue sharing it
merges silently with protein residues in any combined system — which is exactly
what happened when these scripts were first tested against a protein, where
`r LAC GLY TER` picked up 182 glycine atoms. `TER` is avoided for the same kind
of reason: it is a PDB record keyword.

## What has been tested, and what has not

Validated here on GROMACS 2023.3 against a real solvated system (HIV-1 protease
from 1MUI, CHARMM27/TIP3P, ~64,500 atoms):

- All seven mdp files pass `gmx grompp` with **zero warnings**.
- `editconf` → `solvate` → `grompp` → `genion` → `grompp` → `mdrun` runs through.
- Minimisation converges sensibly (potential −1.00 × 10⁶ kJ/mol).
- Restrained NVT runs, the thermostat engages and the temperature climbs to the
  310 K setpoint. `-DPOSRES` resolves correctly.
- The index-group arithmetic produces groups whose sizes sum to the system.

**Not tested, because it cannot be here:** the PLGA and drug path end to end.
That needs force-field parameters from CGenFF or Antechamber, which are not
available in this environment. The command sequence and the mdp files are
exercised above and are identical for that path, but the first real run of your
own parameterised system is the first time that specific topology is exercised.
Run `TEST=1` first.

## Before you trust a production run

```bash
gmx energy -f nvt.edr     # Temperature should settle at 310 K
gmx energy -f npt.edr     # Density should plateau, not drift
```

A 100 ns run at the default output settings writes roughly 3 GB of trajectory.
Lower `nsteps` in `md.mdp` while you are still checking the setup — 5 ns is
enough to see whether the particle holds together and the drug stays in it.

Also minimise before you believe the coordinates: the builder's structures come
from a coarse relaxation, not a quantum-chemical optimisation, and its exports
report how far the bond lengths have drifted from ideal.

## Analyses

`analyse.sh` unwraps the trajectory first — without `-pbc nojump` the particle
appears to fly apart across the periodic boundary and every distance is wrong —
then writes:

| File | What it is |
|---|---|
| `gyrate.xvg` | radius of gyration: does the particle hold together? |
| `rmsd.xvg` | drift from the start of production |
| `sasa.xvg` | solvent-accessible surface area |
| `mindist.xvg`, `contacts.xvg` | drug to polymer, minimum distance and contacts within 0.6 nm |
| `rdf_drug_polymer.xvg` | where the drug sits relative to the polymer |
| `hbonds.xvg` | drug–polymer hydrogen bonds over time |
| `thermo.xvg` | temperature, pressure, density, potential |
| `density_z.xvg` | mass density along the membrane normal (bilayer runs) |

For drug–polymer interaction energies, add `energygrps = Drug Polymer` to the
mdp and re-run with `gmx mdrun -rerun`, then read `Coul-SR:Drug-Polymer` and
`LJ-SR:Drug-Polymer` out of the energy file. That is the number most PLGA
encapsulation papers report.
