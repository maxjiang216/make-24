#!/bin/bash
# termsplit starts on the open pairs: gcd rewrite and integral ratios (300 s each), then gcd + floor cases (120 s each)
P=.venv/bin/python
TS_ONLY=gcd\  $P termsplit.py 300 8 div_ts_gcd.txt
TS_ONLY=intratio $P termsplit.py 300 8 div_ts_int.txt
TS_ONLY=gcd+ $P termsplit.py 120 8 div_ts_gcdfloor.txt
