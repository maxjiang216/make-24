# Eliminate two variables at once: for each open pair and each pair {p, q} of variables, the elimination ideal of
# (E1, E2, 1 - z*A) in the other two (A = product of the variables and of the denominators: positive integers, nonzero
# denominators) by a lex Groebner basis. A polynomial in two variables only = one binary Diophantine equation.
import sys, itertools
import sympy as sp
from survey48 import nm, V, eqs, loc
z = sp.Symbol('z')
def dens(k):
    e = sp.sympify(nm[k], locals=loc); out = set()
    for s in sp.preorder_traversal(e):
        if isinstance(s, sp.Pow) and s.exp == -1: out.add(s.base)
    return out
def scan(i, j):
    e1, e2 = eqs(i, j); A = sp.Mul(*V)*sp.Mul(*(dens(i) | dens(j)))
    res = []
    for keep in itertools.combinations(V, 2):
        drop = [v for v in V if v not in keep]
        G = sp.groebner([e1, e2, 1 - z*A], z, *drop, *keep, order='lex')
        two = [g for g in G.exprs if g.free_symbols <= set(keep) and g.free_symbols]
        if two: res.append((keep, [sp.factor(g) for g in two]))
    return res
if __name__ == '__main__':
    pairs = [tuple(map(int, a.split('/'))) for a in sys.argv[1:]] or \
            [tuple(map(int, l.split('|')[1].split())) for l in open('div_status.txt') if l.startswith('open')]
    for i, j in pairs:
        try: r = scan(i, j)
        except Exception as ex: r = 'error %s' % ex
        print('%d/%d:' % (i, j), r if r else '-', flush=True)
