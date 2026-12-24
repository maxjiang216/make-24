#!/bin/bash
# Independent re-proof of nd_curve.txt (368 division-free sets: no solution with a >= 1, b,c,d >= 601) by gaps3.py.
# Control: ctl/gaps_alone.out (492 sets that do occur alone, so they have solutions) must never be proved.
P=.venv/bin/python
IMP=1 $P gaps3.py ctl/gaps_alone.out ctl/imp_alone.out 1 10
echo "control: proved $(grep -c '^proved' ctl/imp_alone.out) (must be 0) of $(wc -l < ctl/imp_alone.out)"
IMP=1 $P gaps3.py nd_curve.txt nd_reproved.txt 2 60
cut -d'|' -f1 nd_reproved.txt | sort | uniq -c
