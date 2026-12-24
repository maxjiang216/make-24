# Witness search on one-parameter relations between two variables: p = m*q + k and p = m*q^2 + k (m in MS, |k| <= KMAX).
# Each relation removes one degree of freedom: the pair becomes two equations in three unknowns. Eliminate a variable v
# that is linear in one equation, with k kept as a symbol (once per relation shape); the rest F(u, w; k) = 0. For each k,
# if F is a conic in (u, w), take its integer points exactly (pell.py; all points of ellipses, degenerate conics and
# hyperbolas up to K unit steps, a sample of parabolas). Every candidate is checked exactly against both formulas.
# usage: python eqwit2.py KMAX WORKERS OUT [pairs...]   (no pairs: the open pairs of div_status.txt)
import os
for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(_v, '1')
import sys, multiprocessing as mp
from fractions import Fraction as Fr
import sympy as sp
from survey48 import V, eqs
from conwit import fcheck
from pell import conic_points

KS = sp.Symbol('k')
MS = [sp.Integer(1), sp.Integer(2), sp.Integer(24), sp.Integer(576), sp.Rational(1, 24)]

def poly_eval(cs, x):
    "Horner over exact rationals; cs = coefficients, highest first"
    r = Fr(0)
    for c in cs: r = r*x + c
    return r

def compile_poly(expr, x):
    "an integer-or-rational polynomial in x -> list of Fractions (highest first)"
    return [Fr(int(sp.numer(c)), int(sp.denom(c))) for c in sp.Poly(expr, x).all_coeffs()]

def shapes():
    "p = m q + k, p = m q^2 + k, p = m q r + k (q < r)"
    for p in V:
        others = [y for y in V if y != p]
        for q in others:
            for m in MS:
                yield p, '%s=%s*%s+k' % (p, m, q), m*q + KS
                yield p, '%s=%s*%s^2+k' % (p, m, q), m*q**2 + KS
        for x in range(3):
            for y in range(x + 1, 3):
                for m in MS:
                    yield p, '%s=%s*%s*%s+k' % (p, m, others[x], others[y]), m*others[x]*others[y] + KS

def work(args):
    import resource
    lim = int(os.environ.get('WORKER_MB', '1200'))*2**20
    resource.setrlimit(resource.RLIMIT_AS, (lim, lim))
    i, j, KMAX = args
    e1, e2 = eqs(i, j); wits = set(); nshape = nconic = 0
    for p, name, rel in shapes():
        E = [sp.numer(sp.together(e.subs(p, rel))) for e in (e1, e2)]
        if any(x == 0 for x in E): continue
        rest = [y for y in V if y != p]
        plan = None
        for E1, E2 in ((E[0], E[1]), (E[1], E[0])):
            for v in rest:
                if plan or sp.degree(E1, v) != 1: continue
                A, B = sp.Poly(E1, v).all_coeffs(); s = sp.together(-B/A)
                F = sp.numer(sp.together(E2.subs(v, s)))
                if F == 0: continue
                u, w = [y for y in rest if y != v]
                P = sp.Poly(F, u, w)
                if P.total_degree() > 2 or P.total_degree() < 1: continue
                cs = [compile_poly(P.coeff_monomial(mo), KS) for mo in (u**2, u*w, w**2, u, w, 1)]
                plan = (v, u, w, cs, s)
        if not plan: continue
        nshape += 1
        v, u, w, cs, s = plan
        for kv in range(-KMAX, KMAX + 1):
            co = [poly_eval(c, kv) for c in cs]
            den = 1
            for x in co: den = den*x.denominator//__import__('math').gcd(den, x.denominator)
            co = [int(x*den) for x in co]
            if all(x == 0 for x in co): continue
            try: pts = conic_points(*co, K=60)
            except (ZeroDivisionError, AssertionError): continue
            nconic += 1
            for pt in pts:          # exact evaluation (sympy Rationals): only a few candidates per conic
                if pt == 'line': continue
                A_ = {u: sp.Integer(pt[0]), w: sp.Integer(pt[1]), KS: sp.Integer(kv)}
                try: vv = s.subs(A_)
                except ZeroDivisionError: continue
                if not vv.is_integer: continue
                A_[v] = vv; pv = rel.subs(A_)
                if not pv.is_integer: continue
                A_[p] = pv; vals = tuple(int(A_[y]) for y in V)
                if min(vals) >= 1 and fcheck(i, j, vals): wits.add(vals)
    return i, j, nshape, nconic, sorted(wits, key=max)

if __name__ == '__main__':
    KMAX, W, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    pairs = [tuple(map(int, a.split('/'))) for a in sys.argv[4:]] or \
            [tuple(map(int, l.split('|')[1].split())) for l in open('div_status.txt') if l.startswith('open')]
    with mp.Pool(W, maxtasksperchild=1) as pool, open(out, 'a') as o:
        for i, j, ns, nc, ws in pool.imap_unordered(work, [(i, j, KMAX) for i, j in pairs]):
            line = '%s | %d %d | %s | eqwit2 |k|<=%d: %d shapes, %d conics solved, witnesses %d' % (
                'witness' if ws else 'none', i, j, ' '.join(map(str, ws[0])) if ws else '-', KMAX, ns, nc, len(ws))
            print(line, flush=True); o.write(line + '\n'); o.flush()
