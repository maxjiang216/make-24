#!/bin/bash
# Controls for gaps4.py (pairs with a known solution: a proof of any of them is a FALSE PROOF and voids gaps4)
P=.venv/bin/python
($P gaps4.py ctl/div601.txt ctl/div601_g4.out 4 5 any 601; $P ctl_div.py check ctl/div601.txt ctl/div601_g4.out 601) &
($P gaps4.py ctl/div1.txt ctl/div1_g4.out 4 5 any 1; $P ctl_div.py check ctl/div1.txt ctl/div1_g4.out 1) & wait
