#!/bin/bash
# gaps4 on the open division pairs: whole pairs with all bounds 1 (a proof settles the pair outright),
# then the open slots with the others >= 601 (with bounded2: four proved slots settle the pair).
P=.venv/bin/python
$P gaps4.py div_open_pairs.txt div_gaps4_b1.txt 8 300 any 1; echo whole pairs; cut -d'|' -f1 div_gaps4_b1.txt | sort | uniq -c
$P gaps4.py div_open_slots.txt div_gaps4_s.txt 8 300 any 601; echo slots; cut -d'|' -f1 div_gaps4_s.txt | sort | uniq -c
