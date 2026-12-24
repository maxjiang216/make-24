# Split an open division pair by the relative order of a, b, c, d (all 75 weak orders: 24 strict, 51 with ties).
# In each order the variables are written as partial sums of positive steps: smallest = 1 + t1, next block adds
# 1 + t2, ... (t_i >= 0), so every difference has a known sign. An order is dead at once if one of the equations
# (or F after eliminating a variable linear in one equation, with the denominator's sign known) has all coefficients
# of one sign and is not identically 0. Reports the surviving orders per pair.
# usage: python orders.py [pairs...]
import sys, itertools
import sympy as sp
from survey48 import V, eqs, elim

def weak_orders(items):
    "ordered set partitions"
    items = list(items)
    if not items: yield []; return
    for r in range(1, len(items) + 1):
        for first in itertools.combinations(items, r):
            rest = [x for x in items if x not in first]
            for tail in weak_orders(rest): yield [list(first)] + tail

def subst(order):
    t = sp.symbols('t1:%d' % (len(order) + 1)); s = {}; acc = 0
    for blk, ti in zip(order, t):
        acc = acc + 1 + ti
        for v in blk: s[v] = acc
    return s, t

def definite(P, t):
    if P == 0: return False
    cs = sp.Poly(sp.expand(P), *t).coeffs()
    return all(c > 0 for c in cs) or all(c < 0 for c in cs)

def dead(i, j, order):
    s, t = subst(order); e1, e2 = eqs(i, j)
    E = [sp.expand(e.subs(s)) for e in (e1, e2)]
    if any(definite(e, t) for e in E): return 'eq'
    if any(e == 0 for e in E): return None
    for v, sol, Fx in elim(e1, e2):
        # Fx = numerator after v = sol; its denominator is a power of the coefficient of v: sign known if that is
        # definite in this order; Fx = 0 is required either way
        if definite(Fx.subs(s), t): return 'elim %s' % v
    return None

def fmt(order): return '<'.join(''.join(str(v) for v in blk) for blk in order)

if __name__ == '__main__':
    pairs = [tuple(map(int, a.split('/'))) for a in sys.argv[1:]] or \
            [tuple(map(int, l.split('|')[1].split())) for l in open('div_status.txt') if l.startswith('open')]
    orders = list(weak_orders(V))
    for i, j in pairs:
        alive = [fmt(o) for o in orders if not dead(i, j, o)]
        strict = [x for x in alive if len(x) == 7]
        print('%d/%d: %d of %d orders survive (%d strict): %s' % (i, j, len(alive), len(orders), len(strict), ' '.join(alive)),
              flush=True)
