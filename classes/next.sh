#!/bin/sh
# after ndlevels2: last 14 pair rules with a long limit, then redo undecided sets with the reordered prover
runs wait ndlevels2 >/dev/null
cp big_601.txt nd_prior5.txt
./imply 601 14 5000 150 20 < nd_last14.txt > nd_last14.out
./big_new 601 16 200 420 ndwit_all.txt 12 nd_prior5.txt
