#!/bin/bash
# after bndexp: bounded3 from 10^4 to 10^5 on the 4 pairs whose slots gaps3 proves at bound 10^5 (div_bnd_100000.txt)
while pgrep -f bndexp.sh >/dev/null; do sleep 60; done
./bounded3 100000 div_b3_pairs.txt 6 10000 | tee div_b3_100000.txt
