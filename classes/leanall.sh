#!/bin/bash
# generate Lean theorems for all gaps.py division-free proofs and check them; split into 4 files checked side by side
export PATH=$HOME/.elan/bin:$PATH
set -e
grep '^proved' nd_gaps.txt > runs/nd_gaps_proved.txt
split -n l/4 -d runs/nd_gaps_proved.txt runs/ndg_part
for i in 0 1 2 3; do .venv/bin/python leanexp.py runs/ndg_part0$i lean24/Lean24/NoDiv/Gaps$i.lean & done; wait
cd lean24
for i in 0 1 2 3; do (lake env lean Lean24/NoDiv/Gaps$i.lean > ../runs/lean_gaps$i.out 2>&1; echo "part $i rc $? errors $(grep -c 'error' ../runs/lean_gaps$i.out)") & done; wait
