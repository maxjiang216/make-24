# Exact check of every witness of a solvable division pair: positive integers a, b, c, d on which both formulas of the
# pair equal 24, computed with Fractions (no sympy, no floats). Reads the witness lines of div_status.txt and
# div_gaps_hand.txt ("witness | i j | a b c d ..." or "witness | i j | slot x | method | a b c d").
# usage: python check_witnesses.py   (exit status 1 if any witness fails)
import sys
from fractions import Fraction as Fr
from survey48 import nm

def value(k, vals):
    a, b, c, d = map(Fr, vals)
    try: return eval(nm[k], {}, {'a': a, 'b': b, 'c': c, 'd': d})
    except ZeroDivisionError: return None

bad, seen = [], set()
for f in ('div_status.txt', 'div_gaps_hand.txt'):
    for line in open(f):
        if not line.startswith('witness'): continue
        p = [x.strip() for x in line.split('|')]
        i, j = map(int, p[1].split())
        vals = tuple(map(int, p[-1].split()[:4]))
        seen.add((i, j))
        if min(vals) < 1 or value(i, vals) != 24 or value(j, vals) != 24: bad.append((f, i, j, vals))
for b in bad: print('FAILED', *b)
print('witnesses checked for %d pairs, %d failed' % (len(seen), len(bad)))
sys.exit(1 if bad or not seen else 0)
