# divsearch.py with a change of variables: p = (q + x)/k (k = 1, 24), x a new integer of any sign.
# For each pair and substitution, the plan with the lowest-degree resultant: S | Res(t), complete for each t.
# usage: python divsearch2.py T OUT [pairs...]     OUT: one line per pair, witnesses first
import sys, itertools
import sympy as sp
from fractions import Fraction as F
from survey48 import nm, V, eqs
from divsearch import divisors, check

X = sp.Symbol('x')

def plans2(i, j):
    e1, e2 = eqs(i, j)
    subs = [(None, None, 1)] + [(p, q, k) for p in V for q in V if p != q for k in (1, 24)]
    for p, q, k in subs:
        if p is None: E = [e1, e2]; vars_ = list(V)
        else:
            E = [sp.numer(sp.together(e.subs(p, (q + X)/k))) for e in (e1, e2)]
            vars_ = [v for v in V if v != p] + [X]
        best = None
        for E1, E2 in ((E[0], E[1]), (E[1], E[0])):
            for v in vars_:
                if sp.degree(E1, v) != 1: continue
                A, B = sp.Poly(E1, v).all_coeffs(); s = -B/A
                Fx = sp.numer(sp.together(E2.subs(v, s)))
                if Fx == 0: continue
                for w in vars_:
                    if w == v or sp.degree(Fx, w) != 1: continue
                    S, T = sp.Poly(Fx, w).all_coeffs()
                    for u in vars_:
                        if u in (v, w) or sp.degree(S, u) != 1: continue
                        rest = [y for y in vars_ if y not in (v, w, u)]
                        if len(rest) != 1: continue
                        t = rest[0]; R = sp.expand(sp.prem(T, S, u))
                        if R == 0 or R.free_symbols - {t}: continue
                        deg = (t != X, sp.Poly(R, t).degree())
                        if best is None or deg < best[0]: best = (deg, (p, q, k, v, s, w, S, T, u, t, R))
        if best: yield best[1]

def search(i, j, pl, Tmax):
    p, q, k, v, s, w, S, T, u, t, R = pl
    PR = sp.Poly(R, t); s1, s0 = sp.Poly(S, u).all_coeffs()
    s1f, s0f = sp.lambdify(t, s1), sp.lambdify(t, s0); Tf = sp.lambdify((u, t), T); sf = sp.lambdify((w, u, t), s)
    rng = range(1, Tmax) if t != X else itertools.chain(range(1, Tmax), range(-1, -Tmax, -1))
    wits = set()
    for tv in rng:
        Rv = int(PR.eval(tv)); a1, a0 = int(s1f(tv)), int(s0f(tv))
        if Rv == 0 or a1 == 0: continue
        for D in divisors(Rv):
            for qq in (D, -D):
                if (qq - a0) % a1: continue
                uv = (qq - a0)//a1
                if uv < 1 and u != X: continue
                Tv = int(Tf(uv, tv))
                if Tv % qq: continue
                wv = -Tv//qq
                if wv < 1 and w != X: continue
                sv = sp.Rational(s.subs({w: wv, u: uv, t: tv}))
                if sv.q != 1: continue
                A = {w: wv, u: uv, t: tv, v: int(sv)}
                if p is not None:
                    pv = sp.Rational(A[q] + A[X], k)
                    if pv.q != 1: continue
                    A[p] = int(pv)
                vals = [A[y] for y in V]
                if check(i, j, vals): wits.add(tuple(vals))
    return wits

if __name__ == '__main__':
    Tmax = int(sys.argv[1]); out = open(sys.argv[2], 'a')
    if len(sys.argv) > 3: pairs = [tuple(map(int, a.split('/'))) for a in sys.argv[3:]]
    else:
        pairs = [tuple(map(int, l.split('|')[1].split())) for l in open('div_status.txt') if l.startswith('open')]
    for i, j in pairs:
        allw = set(); notes = []
        for pl in plans2(i, j):
            w = search(i, j, pl, Tmax); allw |= w
            notes.append('%s=(%s+x)/%s deg%d:%d' % (pl[0], pl[1], pl[2], sp.Poly(pl[10], pl[9]).degree(), len(w)))
        ws = sorted(allw, key=max)
        line = '%s | %d %d | %s | T=%d plans %d | %s' % ('witness' if ws else 'none', i, j,
               ' '.join(map(str, ws[0])) if ws else '-', Tmax, len(notes), ' '.join(notes))
        print(line, flush=True); out.write(line + '\n'); out.flush()
