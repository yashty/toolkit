#!/bin/bash
export AMBERHOME=/tmp/claude-0/s/549242327298/scratchpad/amber
export PATH=$AMBERHOME/bin:$PATH
n=$1
mkdir -p w_$n && cd w_$n
# single-point AM1 on the MMFF94-minimised geometry: a full AM1 optimisation of
# a 200-atom chain is hours, and the geometry is already reasonable
antechamber -i ../${n}_m.mol2 -fi mol2 -o ${n}_gaff.mol2 -fo mol2 -c bcc -nc 0 \
            -at gaff2 -pf y -ek "maxcyc=0, qm_theory='AM1', scfconv=1.d-8" \
  || { echo "FAILED $n"; exit 1; }
parmchk2 -i ${n}_gaff.mol2 -f mol2 -o ${n}.frcmod -s gaff2
echo "DONE $n"
