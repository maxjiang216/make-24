# Witness search for open division pairs that is complete for each value of one parameter.
# Eliminate v (linear in one equation): F(w,u,t) = S w + T with S linear in u. If S | T then S | Res(t) := prem(T, S, u)
# (pseudo-remainder: lc^k T = A S + Res). So for each t, u comes from a divisor of Res(t): every solution with that t
# and S != 0 is found, however large. S = 0 is reported separately (then T = 0 too: a curve to check by hand).
# usage: python divsearch.py T [pairs...]   (default: open pairs of div_status.txt)   OUT lines:
#   pair | v=..., w, u, t | witnesses (a b c d) | t-range searched | notes
import sys, itertools
import sympy as sp
import flint
from fractions import Fraction as F
from survey48 import nm, V, loc, eqs, elim

def divisors(n):
    n = abs(int(n)); fs = flint.fmpz(n).factor(); ds = [1]
    for p, e in fs:
        p = int(p); ds = [d*p**k for d in ds for k in range(e+1)]
    return ds

def check(i, j, vals):
    A = dict(zip('abcd', vals))
    if min(vals) < 1: return False
    try:
        return all(sp.Rational(sp.sympify(nm[k], locals={s: sp.Integer(A[s]) for s in 'abcd'})) == 24 for k in (i, j))
    except (ZeroDivisionError, TypeError):
        return False

def plans(i, j):
    e1, e2 = eqs(i, j)
    for v, s, Fx in elim(e1, e2):
        for w in V:
            if w == v or sp.degree(Fx, w) != 1: continue
            S, T = sp.Poly(Fx, w).all_coeffs()
            for u in V:
                if u in (v, w) or sp.degree(S, u) != 1: continue
                t = [x for x in V if x not in (v, w, u)][0]
                R = sp.prem(T, S, u)
                if R == 0: continue
                yield v, s, w, S, T, u, t, sp.expand(R)

def run(i, j, Tmax):
    best = None
    for pl in plans(i, j):
        deg = sp.degree(pl[7], pl[6])
        if best is None or deg < best[0]: best = (deg, pl)
    if best is None: return None
    v, s, w, S, T, u, t, R = best[1]
    fR = sp.lambdify(t, R, 'math') if False else None
    PR = sp.Poly(R, t); Ps = sp.Poly(S, u)
    s1, s0 = Ps.all_coeffs() if Ps.degree() == 1 else (None, None)
    s1f = sp.lambdify(t, s1); s0f = sp.lambdify(t, s0)
    Tf = sp.lambdify((u, t), T); Sf = sp.lambdify((u, t), S)
    sf = sp.lambdify((w, u, t), s)
    wits = []; zeroR = []
    for tv in range(1, Tmax):
        Rv = int(PR.eval(tv))
        if Rv == 0: zeroR.append(tv); continue
        a1, a0 = int(s1f(tv)), int(s0f(tv))
        if a1 == 0: continue
        for q in divisors(Rv):
            for qq in (q, -q):
                if (qq - a0) % a1: continue
                uv = (qq - a0)//a1
                if uv < 1: continue
                Tv = int(Tf(uv, tv))
                if Tv % qq: continue
                wv = -Tv//qq
                if wv < 1: continue
                sv = F(sp.Rational(s.subs({w: wv, u: uv, t: tv})))
                if sv.denominator != 1 or sv < 1: continue
                A = {w: wv, u: uv, t: tv, v: int(sv)}
                vals = [A[x] for x in V]
                if check(i, j, vals): wits.append(tuple(vals))
    return dict(v=v, s=s, w=w, S=S, u=u, t=t, R=sp.factor(R), wits=sorted(set(wits), key=max), zeroR=zeroR)

if __name__ == '__main__':
    Tmax = int(sys.argv[1])
    if len(sys.argv) > 2: pairs = [tuple(map(int, p.split('/'))) for p in sys.argv[2:]]
    else:
        pairs = [tuple(map(int, p[1].split())) for p in (l.split('|') for l in open('div_status.txt')) if p[0].strip() == 'open']
    for i, j in pairs:
        r = run(i, j, Tmax)
        if r is None: print('%d %d | no plan' % (i, j), flush=True); continue
        print('%d %d | %s=%s; %s linear, S=%s in %s; t=%s, S | Res=%s | witnesses %d %s | t<%d | Res(t)=0 at %s' % (
            i, j, r['v'], r['s'], r['w'], r['S'], r['u'], r['t'], r['R'], len(r['wits']), r['wits'][:3], Tmax, r['zeroR'][:5]),
            flush=True)
