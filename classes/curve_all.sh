#!/bin/sh
# exact curve solver on all undecided sets (status 0 in nd_left.txt); results in nd_curve.txt
.venv/bin/python curve.py nd_und.txt nd_curve.txt 12 120
cut -d'|' -f1 nd_curve.txt | sort | uniq -c
