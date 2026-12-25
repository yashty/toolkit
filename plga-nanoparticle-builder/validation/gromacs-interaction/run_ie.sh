#!/bin/bash
set -e
p=$1; reps=${2:-8}
G="gmx"
dres=$(sed -n '3p' ../drug.acpype/drug_GMX.gro | cut -c6-10 | tr -d ' ')
pres=$( [ "$p" = "pla" ] && echo PLA || echo PLG )
$G make_ndx -f sys_$p.gro -o idx_$p.ndx >/dev/null 2>&1 <<EOF
keep 0
r $dres
name 1 Drug
!1
name 2 Polymer
q
EOF
grep '^\[' idx_$p.ndx | tr -d '[]' | tr '\n' ' '; echo
$G grompp -f em.mdp -c sys_$p.gro -p topol_$p.top -n idx_$p.ndx -o em_$p.tpr -maxwarn 3 >/dev/null 2>&1
$G mdrun -s em_$p.tpr -deffnm em_$p -ntmpi 1 -ntomp 2 >/dev/null 2>&1
for r in $(seq 1 $reps); do
  sed "s/^gen-vel.*/gen-vel = yes\ngen-seed = $((r*7919))/" ie.mdp > ie_${p}_${r}.mdp
  $G grompp -f ie_${p}_${r}.mdp -c em_$p.gro -p topol_$p.top -n idx_$p.ndx -o r${r}_$p.tpr -maxwarn 3 >/dev/null 2>&1
  $G mdrun -s r${r}_$p.tpr -deffnm r${r}_$p -ntmpi 1 -ntomp 2 >/dev/null 2>&1
  printf 'Coul-SR:Polymer-Drug\nLJ-SR:Polymer-Drug\n' | $G energy -f r${r}_$p.edr -b 100 -o e_r${r}_$p.xvg 2>/dev/null \
    | grep -E 'Coul-SR:Polymer-Drug|LJ-SR:Polymer-Drug' | awk -v r=$r '{printf "  rep %s  %-24s %10.3f\n", r, $1, $2}'
done
