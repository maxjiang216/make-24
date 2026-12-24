#!/bin/bash
# One pass of gaps2.py (LP certificates + top-form splits) (any-division mode) over the open division pairs, controls first.
# usage: divrun.sh CONTROL_SECONDS SECONDS TAG
#  1. controls: ctl/div601.txt (known solution with three numbers >= 601: its slot must never be proved),
#     ctl/div1.txt (known solution anywhere: never proved). Any FALSE PROOF line voids the pass.
#  2. shared region (slot x, all four numbers >= 601) of div_hard_next.txt (pairs with all four slots open)
#  3. the four slots of the pairs settled in 2, and the open slots of div_slots_next.txt
#  4. divstatus.py: div_status.txt, new div_hard_next.txt / div_slots_next.txt
P=.venv/bin/python; T=$3
($P gaps2.py ctl/div601.txt ctl/div601.out 4 $1 any 601; $P ctl_div.py check ctl/div601.txt ctl/div601.out 601) &
($P gaps2.py ctl/div1.txt ctl/div1.out 4 $1 any 1; $P ctl_div.py check ctl/div1.txt ctl/div1.out 1) & wait
$P gaps2.py div_hard_next.txt div_gaps${T}x.txt 8 $2 any 601; echo shared region; cut -d'|' -f1 div_gaps${T}x.txt | sort | uniq -c
(awk -F'|' '$1~/proved/{split($2,a," ");for(i=1;i<5;i++)print a[1],a[2],substr("abcd",i,1)}' div_gaps${T}x.txt; cat div_slots_next.txt) > runs/slots_$T.txt
$P gaps2.py runs/slots_$T.txt div_gaps$T.txt 8 $2 any 601; echo single slots; cut -d'|' -f1 div_gaps$T.txt | sort | uniq -c
echo died: $(cat div_gaps${T}x.txt div_gaps$T.txt | grep -c 'depth -1')
python3 divstatus.py
