# Independent check of proofs by Lemma L (division pairs impossible in all positive integers).
# Lemma L: t >= 1, n = A t^e - 1 with 24 | A, A > 0. Then (-1|n) = -1 and (p|n) = 1 for every prime p | 6t
#   (n = -1 mod 8: (2|n) = 1; n = -1 mod 3 and n = 3 mod 4: (3|n) = -(n|3) = 1; odd q | t: n = -1 mod q, so
#   (q|n) = (n|q)(-1)^((q-1)/2) = (-1|q)(-1)^((q-1)/2) = 1). Hence for D | 6^k t^m: (D|n) = 1, (-D|n) = -1.
# Proof scheme for one pair: E1 is linear in v with coefficient Av (a monomial, so Av != 0) -> v = -Bv/Av.
#   F = numerator of E2(v) = S w + T, S = s1(t) u + s0(t). w = -T/S is a positive integer, so S | T, S | Res(t) =
#   prem(T, S, u) (lc^k T = Q S + Res). All coefficients of T have one sign (variables positive) -> sign(S) forced,
#   S != 0. s1 = +-(A t^e - 1), Res = K t^k, s0 = c t^j with K, c products of 2 and 3: S = s0 (mod n), gcd(S, n) = 1, so
#   sign(S) = (S|n) = (s0|n) = sign(c). The proof needs sign(S) != sign(c).
# usage: python lemmaL_check.py   (pairs and plans below, as found by jactest2.py)
import sympy as sp
from survey48 import eqs, V
a, b, c, d = V
PLANS = {  # pair: (v, w, u, t) in original variables
    (39, 730): (d, b, a, c), (182, 1113): (c, b, a, d), (183, 530): (d, c, a, b),
    (167, 535): (c, d, a, b), (167, 554): (c, d, b, a)}
def smooth23(n):
    n = abs(int(n))
    for p in (2, 3):
        while n % p == 0: n //= p
    return n == 1
def check(i, j, v, w, u, t):
    e1, e2 = eqs(i, j)
    for E1, E2 in ((e1, e2), (e2, e1)):
        if sp.degree(E1, v) != 1: continue
        Av, Bv = sp.Poly(E1, v).all_coeffs()
        if len(sp.Poly(Av, *V).terms()) != 1: continue              # coefficient of v must be a monomial
        F = sp.numer(sp.together(E2.subs(v, -Bv/Av)))
        if sp.degree(F, w) != 1: continue
        S, T = sp.Poly(F, w).all_coeffs()
        if sp.degree(S, u) != 1: continue
        R = sp.expand(sp.prem(T, S, u))
        if R.free_symbols - {t}: continue
        s1, s0 = sp.Poly(S, u).all_coeffs()
        cs = sp.Poly(T, *V).coeffs(); sgT = 1 if all(x > 0 for x in cs) else -1 if all(x < 0 for x in cs) else 0
        if sgT == 0: continue
        sgS = -sgT
        ok1 = any(len(sp.Poly(e + 1, t).terms()) == 1 and sp.Poly(e + 1, t).degree() >= 1 and sp.Poly(e + 1, t).LC() > 0
                  and sp.Poly(e + 1, t).LC() % 24 == 0 for e in (s1, -s1))
        PR, P0 = sp.Poly(R, t), sp.Poly(s0, t)
        ok2 = len(PR.terms()) == 1 and smooth23(PR.LC())
        ok3 = len(P0.terms()) == 1 and smooth23(P0.LC())
        sgc = 1 if P0.LC() > 0 else -1
        if ok1 and ok2 and ok3 and sgS != sgc:
            return ('%d/%d: %s = %s (coefficient %s); %s*%s + (%s) = 0, S = %s (sign %+d forced by T), S | %s, '
                    'n = |%s|, s0 = %s: sign(S) != sign(s0)' % (i, j, v, sp.factor(-Bv/Av), Av, w, S, sp.factor(T), S,
                                                               sgS, sp.factor(R), s1, s0))
    return None
if __name__ == '__main__':
    out = []
    for (i, j), pl in PLANS.items():
        r = check(i, j, *pl); assert r, (i, j); print(r); out.append((i, j))
    print('proved by Lemma L:', out)
