#!/bin/bash
# Re-prove every minimal impossible division-free set (ndmin.py) with gaps3.py. Control: nd_reprove.sh.
IMP=1 .venv/bin/python gaps3.py nd_min_impossible.txt nd_min_proved.txt 3 60
cut -d'|' -f1 nd_min_proved.txt | sort | uniq -c
