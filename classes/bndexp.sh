#!/bin/bash
# Bounds experiment: gaps4 on the open slots of the 16 open pairs with the other numbers >= B,
# to see which slots a bigger brute force (bounded2 B-1) would close. gaps3 (validated moves only).
P=.venv/bin/python; S=/tmp/claude-1000/s/630138005890/scratchpad
for B in 10000 100000; do
  MB=1200 $P gaps3.py $S/slots16.txt div_bnd_$B.txt 4 60 any $B
  echo B=$B; cut -d'|' -f1 div_bnd_$B.txt | sort | uniq -c
done
