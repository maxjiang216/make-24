#!/bin/bash
# generate Lean theorems for all gaps.py division-free proofs and check them; split into 4 files checked side by side
export PATH=$HOME/.elan/bin:$PATH
set -e
grep '^proved' nd_gaps.txt > runs/nd_gaps_proved.txt
split -n l/4 -d runs/nd_gaps_proved.txt runs/ndg_part
for i in 0 1 2 3; do .venv/bin/python leanexp.py runs/ndg_part0$i lean24/Lean24/NoDiv/Gaps$i.lean & done; wait
cd lean24
chk(){ lake env lean Lean24/NoDiv/Gaps$1.lean > ../runs/lean_gaps$1.out 2>&1; echo "part $1 rc $? errors $(grep -c 'error' ../runs/lean_gaps$1.out)"; }
chk 0 & chk 1 & wait; chk 2 & chk 3 & wait      # two at a time (memory)
# axioms of every theorem: must be exactly propext, Classical.choice, Quot.sound (no sorryAx)
(echo 'import Lean24.NoDiv.Gaps0'; echo 'import Lean24.NoDiv.Gaps1'; echo 'import Lean24.NoDiv.Gaps2'; echo 'import Lean24.NoDiv.Gaps3'
 grep -ho '^theorem [a-z_0-9]*' Lean24/NoDiv/Gaps?.lean | sed 's/^theorem/#print axioms/') > Lean24/NoDiv/Audit.lean
lake build Lean24 2>&1 | grep -E 'error|Build completed' | tail -3
lake env lean Lean24/NoDiv/Audit.lean > ../runs/lean_audit.out 2>&1
echo "theorems $(grep -c 'depends on axioms' ../runs/lean_audit.out), standard axioms only $(grep -c 'depends on axioms: \[propext, Classical.choice, Quot.sound\]$' ../runs/lean_audit.out), sorry $(grep -c sorry ../runs/lean_audit.out)"
