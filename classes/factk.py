# Scan: for each open pair, its two equations and every F after one elimination, does F + K factor over Z for a
# constant K (powers of 24 and small multiples)? Then (factor1)(factor2) = -K: finitely many divisor cases.
import sympy as sp
from survey48 import eqs, elim, V
Ks = sorted({s*m*24**k for k in range(0, 5) for m in (1, 2, 3, 23, 25) for s in (1, -1)}, key=abs)
def scan(E):
    out = []
    for K in Ks:
        c, fl = sp.factor_list(sp.expand(E + K))
        nonconst = [f for f, e in fl if f.free_symbols]
        if len(nonconst) >= 2 or (len(fl) == 1 and fl[0][1] >= 2):
            out.append((K, c, fl))
    return out
for l in open('div_status.txt'):
    if not l.startswith('open'): continue
    i, j = map(int, l.split('|')[1].split()); e1, e2 = eqs(i, j); hits = []
    for name, E in (('eq%d' % i, e1), ('eq%d' % j, e2)):
        for K, c, fl in scan(E): hits.append('%s: %s + %d = %s' % (name, E, K, sp.factor(E + K)))
    for v, s, Fx in elim(e1, e2):
        for K, c, fl in scan(Fx): hits.append('elim %s: F + %d = %s' % (v, K, sp.factor(Fx + K)))
    print('%d/%d: %s' % (i, j, '; '.join(hits[:3]) if hits else '-'), flush=True)
