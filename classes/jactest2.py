# Jacobi test after substitutions p = (q + x)/k: for every plan S w + T = 0 with S = s1(t) u + s0(t) and S | Res(t),
# S = s0 (mod n), n = |s1(t)|. If (s0|n) is never among the symbols (D|n) of the divisors D of Res(t) (both signs),
# for all tested t, this plan is a candidate for a proof by reciprocity (as for 51/769).
# usage: python jactest2.py T WORKERS [pairs...]
import sys, itertools, multiprocessing as mp
import sympy as sp
from sympy import jacobi_symbol as J
from survey48 import V, eqs
from divsearch import divisors
X = sp.Symbol('x')
def allplans(i, j):
    e1, e2 = eqs(i, j)
    for p, q, k in [(None, None, 1)] + [(p, q, k) for p in V for q in V if p != q for k in (1, 24)]:
        E = [e1, e2] if p is None else [sp.numer(sp.together(e.subs(p, (q + X)/k))) for e in (e1, e2)]
        vs = list(V) if p is None else [y for y in V if y != p] + [X]
        for E1, E2 in ((E[0], E[1]), (E[1], E[0])):
            for v in vs:
                if sp.degree(E1, v) != 1: continue
                A, B = sp.Poly(E1, v).all_coeffs()
                Fx = sp.numer(sp.together(E2.subs(v, -B/A)))
                if Fx == 0: continue
                for w in vs:
                    if w == v or sp.degree(Fx, w) != 1: continue
                    S, T = sp.Poly(Fx, w).all_coeffs()
                    for u in vs:
                        if u in (v, w) or sp.degree(S, u) != 1: continue
                        rest = [y for y in vs if y not in (v, w, u)]
                        if len(rest) != 1: continue
                        t = rest[0]; R = sp.expand(sp.prem(T, S, u))
                        if R == 0 or R.free_symbols - {t}: continue
                        yield (p, q, k), v, w, S, u, t, R, T
def jtest(S, u, t, R, rng, sg):
    """True if (s0|n) avoids the symbols of all divisors D of Res(t), taken with sign sg (S = sg*D), for every t in rng
    (at least 30 usable values)"""
    s1, s0 = sp.Poly(S, u).all_coeffs(); PR = sp.Poly(R, t)
    f1, f0 = sp.lambdify(t, s1), sp.lambdify(t, s0); tried = 0
    for tv in rng:
        n = abs(int(f1(tv))); a0 = int(f0(tv)); Rv = int(PR.eval(tv))
        if n < 3 or n % 2 == 0 or Rv == 0 or len(str(abs(Rv))) > 40: continue
        tried += 1; js = J(a0 % n, n)
        if js == 0 or js in {J(sg*D % n, n) for D in divisors(Rv)}: return False
    return tried >= 30
def smooth23(c):
    c = abs(int(c))
    for p in (2, 3):
        while c % p == 0: c //= p
    return c == 1
def lemma(S, u, t, R, sg):
    """Lemma L: t >= 1, n = A t^e - 1 with 24 | A, so (-1|n) = -1 and (p|n) = 1 for p | 6t. The plan is proved if
    s1 = +-(A t^e - 1), Res = K t^k, s0 = c t^j (K, c only 2s and 3s) and sign(S) = sg (forced) != sign(c)."""
    if t == X: return False
    s1, s0 = sp.Poly(S, u).all_coeffs()
    for e1 in (s1, -s1):
        P = sp.Poly(e1 + 1, t)
        if len(P.terms()) == 1 and P.degree() >= 1 and P.LC() % 24 == 0 and P.LC() > 0: break
    else: return False
    PR = sp.Poly(R, t); P0 = sp.Poly(s0, t)
    if len(PR.terms()) != 1 or not smooth23(PR.LC()): return False
    if len(P0.terms()) != 1 or not smooth23(P0.LC()): return False
    return (1 if P0.LC() > 0 else -1) != sg

def work(a):
    "candidates per sign of t: '+' (t > 0, needs positivity of t when t = x), '-' (t < 0), '+-' (both)"
    i, j, Tm = a; found = []
    for sub, v, w, S, u, t, R, T in allplans(i, j):
        def forced(sg, tsign):
            # is sign(S) = sg forced by w = -T/S > 0? all coefficients of T of sign -sg (u > 0, t of sign tsign)
            if w == X or u == X: return False
            Tt = sp.expand(T.subs(t, -t)) if tsign < 0 else T
            cs = sp.Poly(Tt, *[y for y in Tt.free_symbols]).coeffs() if Tt.free_symbols else [Tt]
            return all(c*(-sg) > 0 for c in cs)
        for sg in (1, -1):
            pos = jtest(S, u, t, R, range(1, Tm), sg)
            neg = jtest(S, u, t, R, range(-1, -Tm, -1), sg) if t == X else None
            pos = pos and forced(sg, 1); neg = neg and forced(sg, -1)
            sign = ('+' if pos else '') + ('-' if neg else '')
            if t != X and pos: sign = 'all'
            if sign and sub[0] is None and lemma(S, u, t, R, sg): sign = 'PROVED by lemma L, ' + sign
            if sign: found.append('[t %s, S %s] sub %s=(%s+x)/%s: v=%s w=%s S=%s, u=%s, t=%s, Res=%s' % (
                (sign, '>0' if sg > 0 else '<0') + sub + (v, w, S, u, t, sp.factor(R))))
    return i, j, found
if __name__ == '__main__':
    Tm, W = int(sys.argv[1]), int(sys.argv[2])
    pairs = [tuple(map(int, a.split('/'))) for a in sys.argv[3:]] or \
            [tuple(map(int, l.split('|')[1].split())) for l in open('div_status.txt') if l.startswith('open')]
    with mp.Pool(W, maxtasksperchild=1) as pool:
        for i, j, f in pool.imap_unordered(work, [(i, j, Tm) for i, j in pairs]):
            pr = [x for x in f if 'PROVED' in x]
            print('%d/%d: %d candidate plans, %d proved by lemma L%s' % (i, j, len(f), len(pr), (' | ' + (pr or f)[0]) if f else ''), flush=True)
