#!/usr/bin/env bash
# Analyses for a PLGA nanoparticle trajectory. Run it in the directory that
# run_md.sh produced. Each analysis writes an .xvg you can plot.
set -euo pipefail
GMX=${GMX:-gmx}
TPR=${TPR:-md.tpr}
XTC=${XTC:-md.xtc}
NDX=${NDX:-index.ndx}

[ -f "$TPR" ] || { echo "no $TPR — run run_md.sh first" >&2; exit 1; }
[ -f "$XTC" ] || { echo "no $XTC — the production run has not finished" >&2; exit 1; }
say(){ printf '\n\033[1m==> %s\033[0m\n' "$*"; }
has(){ grep -q "^\[ $1 \]" "$NDX"; }

# Unwrap first: without this the particle appears to explode across the box
# boundary and every distance measurement is wrong.
if [ ! -f md_nojump.xtc ]; then
  say "Unwrap trajectory"
  # keep the whole system here: writing only the solute would leave the index
  # groups indexing atoms the trajectory no longer contains
  echo System | $GMX trjconv -s "$TPR" -f "$XTC" -n "$NDX" -o md_nojump.xtc -pbc nojump
  printf 'Solute\nSystem\n' | $GMX trjconv -s "$TPR" -f md_nojump.xtc -n "$NDX" \
      -o md_centred.xtc -center -pbc mol -ur compact
fi
TRAJ=md_centred.xtc

say "Radius of gyration of the particle"
echo Solute | $GMX gyrate -s "$TPR" -f "$TRAJ" -n "$NDX" -o gyrate.xvg

say "RMSD of the particle from the start of production"
printf 'Solute\nSolute\n' | $GMX rms -s "$TPR" -f "$TRAJ" -n "$NDX" -o rmsd.xvg -tu ns

say "Solvent-accessible surface area"
echo Solute | $GMX sasa -s "$TPR" -f "$TRAJ" -n "$NDX" -o sasa.xvg

if has Drug && has Polymer; then
  say "Drug–polymer minimum distance and contact count (0.6 nm)"
  printf 'Drug\nPolymer\n' | $GMX mindist -s "$TPR" -f "$TRAJ" -n "$NDX" \
      -od mindist.xvg -on contacts.xvg -d 0.6

  say "Radial distribution of drug around polymer"
  printf 'Polymer\nDrug\n' | $GMX rdf -s "$TPR" -f "$TRAJ" -n "$NDX" -o rdf_drug_polymer.xvg

  say "Drug–polymer hydrogen bonds"
  printf 'Drug\nPolymer\n' | $GMX hbond -s "$TPR" -f "$TRAJ" -n "$NDX" -num hbonds.xvg || \
    echo "  (gmx hbond is gmx hbond-legacy in some 2024+ builds)"

  say "Short-range interaction energy, drug to polymer"
  echo "  Needs energygrps = Drug Polymer in the .mdp and a re-run:"
  echo "    gmx mdrun -rerun md.xtc -s rerun.tpr -deffnm rerun"
  echo "    gmx energy -f rerun.edr   # pick Coul-SR:Drug-Polymer and LJ-SR:Drug-Polymer"
fi

say "Thermodynamics"
printf 'Temperature\nPressure\nDensity\nPotential\n' | $GMX energy -f md.edr -o thermo.xvg

if [ -f md_membrane.marker ] || grep -qi semiisotropic md.tpr 2>/dev/null; then
  say "Bilayer: mass density along z"
  printf 'System\n' | $GMX density -s "$TPR" -f "$TRAJ" -n "$NDX" -o density_z.xvg -d Z
  echo "  Area per lipid = (Box-X * Box-Y) / lipids per leaflet"
  echo "    gmx energy -f md.edr    # select Box-X and Box-Y"
fi

say "Written"
ls -1 *.xvg 2>/dev/null | sed 's/^/  /'
cat <<'EOF'

  Plot with xmgrace, or in Python:
    import numpy as np, matplotlib.pyplot as plt
    d = np.loadtxt("gyrate.xvg", comments=("#","@"))
    plt.plot(d[:,0], d[:,1]); plt.xlabel("time (ps)"); plt.ylabel("Rg (nm)")
EOF
