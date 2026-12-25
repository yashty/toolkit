#!/usr/bin/env bash
# Drive a PLGA nanoparticle (or nanoparticle + bilayer) system through
# solvation, neutralisation, minimisation, NVT, NPT and production MD.
#
#   ./run_md.sh nanoparticle.pdb topol.top
#   ./run_md.sh --membrane system.pdb topol.top
#   TEST=1 ./run_md.sh nanoparticle.pdb topol.top     # 2000-step smoke test
#
# Every stage is skipped if its output already exists, so re-running resumes.

set -euo pipefail

MEMBRANE=0
if [ "${1:-}" = "--membrane" ] || [ "${1:-}" = "-m" ]; then MEMBRANE=1; shift; fi

STRUCT=${1:-nanoparticle.pdb}
TOPOL=${2:-topol.top}
HERE=$(cd "$(dirname "$0")" && pwd)
MDP=$HERE/mdp

GMX=${GMX:-gmx}
BOXD=${BOXD:-1.5}          # nm of water between the solute and the box edge
CONC=${CONC:-0.15}         # mol/L salt, physiological
PNAME=${PNAME:-NA}         # SOD for a CHARMM36 ion set
NNAME=${NNAME:-CL}         # CLA for a CHARMM36 ion set
DRUGRES=${DRUGRES:-LPV}    # residue name of the drug in the exported PDB
NT=${NT:-}                 # e.g. NT="-ntmpi 1 -ntomp 8"
TEST=${TEST:-0}

if [ "$TEST" = "1" ]; then SHORT="-nsteps 2000"; else SHORT=""; fi
if [ "$MEMBRANE" = "1" ]; then NPT_MDP=$MDP/npt_membrane.mdp; MD_MDP=$MDP/md_membrane.mdp
else                           NPT_MDP=$MDP/npt.mdp;          MD_MDP=$MDP/md.mdp; fi

say(){ printf '\n\033[1m==> %s\033[0m\n' "$*"; }
die(){ printf '\nERROR: %s\n' "$*" >&2; exit 1; }

# ---------------------------------------------------------------- preflight
command -v "$GMX" >/dev/null || die "$GMX not found. Load your GROMACS module, or set GMX=gmx_mpi."
[ -f "$STRUCT" ] || die "structure '$STRUCT' not found. Export one from the builder."
[ -f "$TOPOL" ]  || die "topology '$TOPOL' not found.

The builder does NOT produce force-field parameters, so you must supply them:
  1. Export the drug as MOL2 with hydrogens, and each PLGA chain as PDB.
  2. Parameterise with CGenFF (cgenff.com, then cgenff_charmm2gmx.py) or with
     Antechamber (antechamber -c bcc, then parmchk2 and acpype).
  3. Assemble topol.top from topol_template.top in this directory.
Without real parameters nothing below is meaningful."
grep -qi '^#include' "$TOPOL" || die "'$TOPOL' includes no force field. See topol_template.top."

say "Inputs"
printf '  structure : %s\n  topology  : %s\n  mode      : %s\n  salt      : %s M %s/%s\n' \
  "$STRUCT" "$TOPOL" "$([ "$MEMBRANE" = 1 ] && echo 'bilayer (semi-isotropic)' || echo 'isotropic')" \
  "$CONC" "$PNAME" "$NNAME"
[ "$TEST" = "1" ] && echo "  MODE      : TEST — 2000 steps per stage, results are not production data"

# ------------------------------------------------------------- box + water
if [ ! -f box.gro ]; then
  say "Box ($BOXD nm padding)"
  if [ "$MEMBRANE" = "1" ]; then
    # a bilayer must keep its own x/y: only pad along z
    $GMX editconf -f "$STRUCT" -o box.gro -c -d "$BOXD" -bt triclinic
    echo "NOTE: for a pre-built bilayer, set the box from CHARMM-GUI instead of -d."
  else
    $GMX editconf -f "$STRUCT" -o box.gro -c -d "$BOXD" -bt cubic
  fi
fi

if [ ! -f solv.gro ]; then
  say "Solvate"
  $GMX solvate -cp box.gro -cs spc216.gro -o solv.gro -p "$TOPOL"
fi

if [ ! -f solv_ions.gro ]; then
  say "Neutralise and add $CONC M salt"
  $GMX grompp -f "$MDP/ions.mdp" -c solv.gro -p "$TOPOL" -o ions.tpr -maxwarn 2
  echo SOL | $GMX genion -s ions.tpr -o solv_ions.gro -p "$TOPOL" \
      -pname "$PNAME" -nname "$NNAME" -neutral -conc "$CONC"
fi

# ----------------------------------------------------------- minimisation
if [ ! -f em.gro ]; then
  say "Energy minimisation"
  $GMX grompp -f "$MDP/em.mdp" -c solv_ions.gro -p "$TOPOL" -o em.tpr -maxwarn 2
  $GMX mdrun -v -deffnm em $NT
  printf 'Potential\n' | $GMX energy -f em.edr -o em_potential.xvg >/dev/null 2>&1 || true
fi

# ------------------------------------------------------------------ groups
# Built by explicit group arithmetic so the numbering cannot drift with the
# composition: keep System, select the solvent by residue name, invert it.
if [ ! -f index.ndx ]; then
  say "Index groups"
  # Solute and Solvent are mandatory and their numbering is deterministic:
  # keep System as 0, select solvent as 1, invert it to get 2.
  $GMX make_ndx -f em.gro -o index.ndx >/dev/null 2>&1 <<EOF
keep 0
r SOL TIP3 HOH WAT NA CL SOD CLA POT MG ZN
name 1 Solvent
!1
name 2 Solute
q
EOF
  grep -q '^\[ Solute \]' index.ndx || die "could not build the Solute group from $STRUCT"

  # Drug and Polymer are optional. make_ndx creates no group at all when a
  # residue name matches nothing, which would silently misalign every later
  # 'name N', so each is added separately and kept only if it appears.
  add_group(){
    local label=$1; shift
    local n; n=$(grep -c '^\[' index.ndx)
    $GMX make_ndx -f em.gro -n index.ndx -o .tmp.ndx >/dev/null 2>&1 <<EOF || true
r $*
name $n $label
q
EOF
    if [ -f .tmp.ndx ] && grep -q "^\[ $label \]" .tmp.ndx; then
      mv .tmp.ndx index.ndx
    else
      rm -f .tmp.ndx
      echo "  (no $label group: no residues named $*)"
    fi
  }
  add_group Drug    "$DRUGRES"
  add_group Polymer LAC GCL
  grep '^\[' index.ndx | tr -d '[]' | awk '{printf "  %s\n",$1}'
fi

# ------------------------------------------------------------ equilibration
if [ ! -f nvt.gro ]; then
  say "NVT equilibration (restrained, 310 K)"
  $GMX grompp -f "$MDP/nvt.mdp" -c em.gro -r em.gro -p "$TOPOL" -n index.ndx -o nvt.tpr -maxwarn 2
  $GMX mdrun -v -deffnm nvt $SHORT $NT
fi

if [ ! -f npt.gro ]; then
  say "NPT equilibration (restrained, 1 bar)"
  $GMX grompp -f "$NPT_MDP" -c nvt.gro -r nvt.gro -t nvt.cpt -p "$TOPOL" -n index.ndx -o npt.tpr -maxwarn 2
  $GMX mdrun -v -deffnm npt $SHORT $NT
fi

# -------------------------------------------------------------- production
if [ ! -f md.gro ]; then
  say "Production MD"
  $GMX grompp -f "$MD_MDP" -c npt.gro -t npt.cpt -p "$TOPOL" -n index.ndx -o md.tpr -maxwarn 2
  $GMX mdrun -v -deffnm md $SHORT $NT
fi

say "Done"
cat <<'EOF'
  Check the equilibration before you trust the production run:
    gmx energy -f nvt.edr          # Temperature should settle at 310 K
    gmx energy -f npt.edr          # Density should plateau
  Then analyse:
    ./analyse.sh
EOF
