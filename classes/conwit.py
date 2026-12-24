# Witness search through conics: eliminate v (linear in one equation, possibly after p = (q + x)/k), fix t; if the rest
# is a conic in (u, w), take its integer points (pell.py: exact; all points for ellipses and degenerate conics, the
# smallest ones for hyperbolas) and check every candidate exactly against both formulas.
# usage: python conwit.py T0 T WORKERS OUT [pairs...]   (t in [T0, T), and x in (-T, -T0] too: incremental reruns)
import os
for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(_v, '1')
import sys, itertools, multiprocessing as mp
import sympy as sp
from survey48 import nm, V, eqs
from divsearch import check
from pell import conic_points

X = sp.Symbol('x')

def plans(i, j):
    e1, e2 = eqs(i, j)
    subs = [(None, None, 1)] + [(p, q, k) for p in V for q in V if p != q for k in (1, 24)]
    for p, q, k in subs:
        E = [e1, e2] if p is None else [sp.numer(sp.together(e.subs(p, (q + X)/k))) for e in (e1, e2)]
        vars_ = list(V) if p is None else [y for y in V if y != p] + [X]
        for E1, E2 in ((E[0], E[1]), (E[1], E[0])):
            for v in vars_:
                if sp.degree(E1, v) != 1: continue
                A, B = sp.Poly(E1, v).all_coeffs(); s = -B/A
                Fx = sp.numer(sp.together(E2.subs(v, s)))
                if Fx == 0: continue
                for t in vars_:
                    if t == v: continue
                    uw = [y for y in vars_ if y not in (v, t)]
                    P = sp.Poly(Fx, *uw)
                    if 1 <= P.total_degree() <= 2: yield p, q, k, v, s, Fx, t, uw

from fractions import Fraction as Fr
_fc = {}
def fcheck(i, j, vals):
    "exact check of both formulas with Fractions (compiled once per formula)"
    for k in (i, j):
        if k not in _fc: _fc[k] = eval('lambda a,b,c,d: ' + nm[k])
        try:
            if _fc[k](*map(Fr, vals)) != 24: return False
        except ZeroDivisionError: return False
    return True

def work(args):
    import resource
    lim = int(os.environ.get('WORKER_MB', '1200'))*2**20
    resource.setrlimit(resource.RLIMIT_AS, (lim, lim))
    i, j, T0, T = args
    wits = set(); nplans = 0
    for p, q, k, v, s, Fx, t, uw in plans(i, j):
        nplans += 1
        u, w = uw
        coeffs = [sp.lambdify(t, sp.Poly(Fx, u, w).coeff_monomial(m)) for m in (u**2, u*w, w**2, u, w, 1)]
        sn, sd = [sp.lambdify((u, w, t), z) for z in sp.fraction(sp.together(s))]
        for tv in itertools.chain(range(T0, T), range(-T0, -T, -1) if t == X else []):
            cs = [int(c(tv)) for c in coeffs]
            if all(c == 0 for c in cs): continue
            try: pts = conic_points(*cs, K=8)
            except Exception: continue
            for pt in pts:
                if pt == 'line': continue
                uv, wv = pt
                A = {u: uv, w: wv, t: tv}
                n_, d_ = int(sn(uv, wv, tv)), int(sd(uv, wv, tv))
                if d_ == 0 or n_ % d_: continue
                A[v] = n_//d_
                if p is not None:
                    pv = sp.Rational(A[q] + A[X], k)
                    if pv.q != 1: continue
                    A[p] = int(pv)
                vals = [A[y] for y in V]
                if min(vals) >= 1 and fcheck(i, j, vals): wits.add(tuple(vals))
    import pell
    return i, j, nplans, sorted(wits, key=max), pell.SKIPPED[0]

if __name__ == '__main__':
    T0, T, W, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    pairs = [tuple(map(int, a.split('/'))) for a in sys.argv[5:]] or \
            [tuple(map(int, l.split('|')[1].split())) for l in open('div_status.txt') if l.startswith('open')]
    with mp.Pool(W, maxtasksperchild=1) as pool, open(out, 'a') as o:
        for i, j, n, ws, sk in pool.imap_unordered(work, [(i, j, T0, T) for i, j in pairs]):
            line = '%s | %d %d | %s | T=%s conic plans %d, witnesses %d, skipped (roots) %d' % (
                'witness' if ws else 'none', i, j, ' '.join(map(str, ws[0])) if ws else '-', '%d-%d' % (T0, T), n, len(ws), sk)
            print(line, flush=True); o.write(line + '\n'); o.flush()
