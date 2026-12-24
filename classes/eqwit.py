# Witness search on the diagonals: impose p = q (or p = k q, k in KS) for two of a, b, c, d. Then a pair is two equations
# in three unknowns. Eliminate a variable v that is linear in one equation; the rest is one equation F(u, w) = 0. If F is
# a conic, take its integer points exactly (pell.py: all points of ellipses and degenerate conics, the smallest |k| <= K
# unit steps of hyperbolas, so witnesses of any size); otherwise scan u, w <= B. Every candidate is checked exactly.
# usage: python eqwit.py WORKERS OUT [pairs...]   (no pairs: the open pairs of div_status.txt)
import os
for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(_v, '1')
import sys, multiprocessing as mp
import sympy as sp
from survey48 import V, eqs
from conwit import fcheck
from pell import conic_points

KS = [sp.Integer(1), sp.Integer(2), sp.Integer(24), sp.Rational(1, 2), sp.Rational(1, 24)]
B = int(os.environ.get('EQ_B', '300'))

def work(args):
    import resource
    lim = int(os.environ.get('WORKER_MB', '1200'))*2**20
    resource.setrlimit(resource.RLIMIT_AS, (lim, lim))
    i, j = args
    e1, e2 = eqs(i, j); wits = set(); log = []
    for p in V:
        for q in V:
            if p == q: continue
            for k in KS:
                if k == 1 and str(p) > str(q): continue          # p = q once
                E = [sp.numer(sp.together(e.subs(p, k*q))) for e in (e1, e2)]
                if any(x == 0 for x in E): log.append('%s=%s*%s: identity' % (p, k, q)); continue
                rest = [y for y in V if y != p]
                done = False
                for E1, E2 in ((E[0], E[1]), (E[1], E[0])):
                    for v in rest:
                        if done or sp.degree(E1, v) != 1: continue
                        A, Bv = sp.Poly(E1, v).all_coeffs(); s = -Bv/A
                        F = sp.numer(sp.together(E2.subs(v, s)))
                        if F == 0: continue
                        u, w = [y for y in rest if y != v]
                        P = sp.Poly(F, u, w); sn, sd = sp.fraction(sp.together(s))
                        def cand(uv, wv):
                            n_, d_ = sn.subs({u: uv, w: wv}), sd.subs({u: uv, w: wv})
                            if d_ == 0 or n_ % d_: return
                            A_ = {u: uv, w: wv, v: n_//d_}; pv = k*A_[q]
                            if not pv.is_integer: return
                            A_[p] = pv; vals = tuple(int(A_[y]) for y in V)
                            if min(vals) >= 1 and fcheck(i, j, vals): wits.add(vals)
                        if P.total_degree() <= 2:
                            cs = [int(P.coeff_monomial(m)) for m in (u**2, u*w, w**2, u, w, 1)]
                            pts = conic_points(*cs, K=60)
                            if 'line' in pts:   # F has a linear factor: scan the line
                                for uv in range(1, B + 1):
                                    for wv in range(1, B + 1):
                                        if P.eval({u: uv, w: wv}) == 0: cand(uv, wv)
                            for pt in pts:
                                if pt != 'line': cand(*pt)
                            log.append('%s=%s*%s: conic in %s,%s' % (p, k, q, u, w))
                        else:
                            fl = sp.lambdify((u, w), F, 'math')
                            for uv in range(1, B + 1):
                                for wv in range(1, B + 1):
                                    if fl(uv, wv) == 0: cand(uv, wv)
                            log.append('%s=%s*%s: degree %d, scanned <= %d' % (p, k, q, P.total_degree(), B))
                        done = True
                if not done: log.append('%s=%s*%s: no linear variable' % (p, k, q))
    return i, j, sorted(wits, key=max), log

if __name__ == '__main__':
    W, out = int(sys.argv[1]), sys.argv[2]
    pairs = [tuple(map(int, a.split('/'))) for a in sys.argv[3:]] or \
            [tuple(map(int, l.split('|')[1].split())) for l in open('div_status.txt') if l.startswith('open')]
    with mp.Pool(W, maxtasksperchild=1) as pool, open(out, 'a') as o:
        for i, j, ws, log in pool.imap_unordered(work, pairs):
            conic = sum(': conic' in x for x in log)
            line = '%s | %d %d | %s | eqwit: %d diagonals, %d conics, witnesses %d' % (
                'witness' if ws else 'none', i, j, ' '.join(map(str, ws[0])) if ws else '-', len(log), conic, len(ws))
            print(line, flush=True); o.write(line + '\n'); o.flush()
