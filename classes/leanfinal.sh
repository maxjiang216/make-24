#!/bin/bash
# final Lean chain: all checks, then the re-export of failed / timed out division-free sets
P=.venv/bin/python
$P lc.py Gen Gen2 Gen3 GenND
SETS=runs/fix_nd.txt systemd-run --user --scope -q -p MemoryMax=4G -p CPUQuota=400% --setenv=SETS=runs/fix_nd.txt --setenv=OMP_NUM_THREADS=1 nice -n 19 $P leanlp_all.py lean24/Lean24/Div/GenND2 20 4 300
$P lc.py GenND2
