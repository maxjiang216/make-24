#!/bin/sh
# 8 proved pairs (regression) + 3 hard pairs + controls, 8 workers total, worker memory capped (WORKER_MB).
# Launch: systemd-run --user --scope -p MemoryMax=4G -p CPUQuota=800% nice -n 19 ./split_ctl.sh
P=.venv/bin/python; export WORKER_MB=400
timeout 2400 $P split.py ctl/all11.txt nd_split.txt 3 &
timeout 2400 $P split.py ctl/false11.txt ctl/false11.out 3 &
timeout 2400 $P split.py ctl/solvctl.txt ctl/solvctl.out 2 &
wait
echo "ALL 11:"; cut -d'|' -f1 nd_split.txt | cut -c1-40 | sort | uniq -c
echo "FALSE RULES (must not be proved):"; cut -d'|' -f1 ctl/false11.out | cut -c1-40 | sort | uniq -c
echo "SOLVABLE (must not be proved impossible):"; cut -d'|' -f1 ctl/solvctl.out | cut -c1-40 | sort | uniq -c
