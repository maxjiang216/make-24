# 25/770: (d - c) b - a = 24 and d/a + b/c = 24, in positive integers.  (User: k = d - c, a = k b - 24.)
# Write T = 24 (identities hold for any T). (1) gives k := d - c >= 1 (b(d - c) = a + T > 0) and a = k b - T.
# (2) c d + a b = T a c becomes E(b, c) = c^2 + c k + k b^2 - T b - T k b c + T^2 c = 0.
# Put b = T c + j:  E = c^2 + c k (1 + T j) + k j^2 - T j.  j = 0: c^2 + ck > 0.  j >= 1: c k (1 + T j) >= 1 + T j > T j,
#   so E > 0.  Hence m := T c - b >= 1 and
#   H(c, m, k) = c^2 - k (T m - 1) c + k m^2 + T m = 0,  and conversely any positive (c, m, k) with H = 0 is a solution
#   (b = T c - m, a = k b - T, d = c + k; positivity below). Let S = positive integer triples with H = 0.
# Two involutions of S:
#   s1 (m, k fixed): c'' = k(T m - 1) - c, c c'' = m(k m + T) > 0.
#   s2 (b, k fixed): c' = T k b - k - T^2 - c, c c' = b(k b - T), m' = T c' - b.  Well defined on S: c'' < k(Tm - 1) gives
#     c > m(km + T)/(k(Tm - 1)) > m/T, so b >= 1; k b m = c^2 + T m + k c > T m, so k b > T and c' > 0; m' >= 1 by the j-step.
# Take (c, m, k) in S with c minimal: c^2 <= c c'' = m(km + T) and c^2 <= c c' = b(kb - T).
#   Let s = min(b, m) (b + m = T c, so s <= T c/2):  c^2 <= s(k s + T) <= s^2 (k + T).
#   k b m = c^2 + T m + k c < c^2 + T^2 c + k c  (m < T c),  and  b m >= s (T c - s) >= s T c/2,  so
#   k T s/2 < c + T^2 + k <= s sqrt(k + T) + T^2 + k:  s (k T/2 - sqrt(k + T)) < T^2 + k.
#   s >= 1 then needs k (T/2 - 1) < T^2 + sqrt(k + T); for T = 24: 11 k - 576 < sqrt(k + 24), false for k >= 54.
#   For k <= 53: s < (576 + k)/(12 k - sqrt(k + 24)) and c <= s sqrt(k + 24): finite, and H has no point there.
# Positive control: the same bound for T = 5..40 vs a brute search on (a, b, c, d): the minimal region has a point
#   exactly when solutions exist (T = 5, 7 only), and its smallest c is the smallest c of a brute solution.
import sympy as sp
from math import isqrt, sqrt
from survey48 import eqs
a, b, c, d, k, m, j, t, T = sp.symbols('a b c d k m j t T')
e1, e2 = eqs(25, 770)
assert sp.expand(e1 - (-a + b*(d - c) - 24)) == 0 and sp.expand(e2 - (a*b - 24*a*c + c*d)) == 0
f1, f2 = -a + b*(d - c) - T, a*b - T*a*c + c*d                    # general T
E = c**2 + c*k + k*b**2 - T*b - T*k*b*c + T**2*c
H = c**2 - k*(T*m - 1)*c + k*m**2 + T*m
sub = {a: k*b - T, d: c + k}
assert sp.expand(f1.subs(sub)) == 0 and sp.expand(f2.subs(sub) - E) == 0
assert sp.expand(E.subs(b, T*c + j) - (c**2 + c*k*(1 + T*j) + k*j**2 - T*j)) == 0
assert sp.expand(E.subs(b, T*c - m) - H) == 0
assert sp.expand(H.subs(c, k*(T*m - 1) - c) - H) == 0                                   # s1
assert sp.expand(sp.Poly(H, c).all_coeffs()[-1] - m*(k*m + T)) == 0                     # c c'' = m(km + T)
assert sp.expand(E.subs(c, T*k*b - k - T**2 - c) - E) == 0                              # s2
assert sp.expand(sp.Poly(E, c).all_coeffs()[-1] - b*(k*b - T)) == 0                     # c c' = b(kb - T)
assert sp.expand(k*(T*c - m)*m - (c**2 + T*m + k*c) + H) == 0                           # k b m = c^2 + T m + k c on H = 0
assert all(co > 0 for co in sp.Poly(sp.expand((11*(54 + t) - 576)**2 - (54 + t + 24)), t).all_coeffs())


def region(TT):
    "(k, cmax) covering every c-minimal point of S, from the bound above (valid for T >= 5: k T/2 > sqrt(k + T))"
    out, kk = [], 1
    while kk*(TT/2 - 1) < TT*TT + sqrt(kk + TT) + 1e-9:     # LHS - sqrt increasing in k, so the loop ends at the bound
        assert kk*TT/2 > sqrt(kk + TT)
        smax = (TT*TT + kk)/(kk*TT/2 - sqrt(kk + TT))
        out.append((kk, int(smax*sqrt(kk + TT)) + 1))
        kk += 1
    return out


def points(TT, reg):
    "all (c, m, k) in S with c <= cmax(k): H as a quadratic in m, k m^2 - T(kc - 1) m + c(c + k) = 0"
    pts = []
    for kk, cmax in reg:
        for cc in range(1, cmax + 1):
            B, C = TT*(kk*cc - 1), cc*(cc + kk)
            disc = B*B - 4*kk*C
            if disc < 0: continue
            r = isqrt(disc)
            if r*r != disc: continue
            for num in (B - r, B + r):
                if num > 0 and num % (2*kk) == 0:
                    mm = num//(2*kk)
                    assert cc*cc - kk*(TT*mm - 1)*cc + kk*mm*mm + TT*mm == 0
                    pts.append((cc, mm, kk))
    return pts


def brute(TT, N):
    "solutions of the original system with b, c <= N (k from E, which is linear in k)"
    sols = []
    for bb in range(1, N + 1):
        for cc in range(1, N + 1):
            Dn = TT*bb*cc - bb*bb - cc
            Nn = cc*cc + TT*TT*cc - TT*bb
            if Dn != 0 and Nn % Dn == 0 and Nn//Dn >= 1 and (Nn//Dn)*bb > TT:
                kk = Nn//Dn; aa, dd = kk*bb - TT, cc + kk
                assert (dd - cc)*bb - aa == TT and dd*cc + aa*bb == TT*aa*cc
                sols.append((aa, bb, cc, dd))
    return sols


reg = region(24)
assert max(kk for kk, _ in reg) == 53
assert points(24, reg) == []
assert brute(24, 400) == []                                                           # brute agreement
for TT in range(5, 41):                                                               # positive control
    p, q = points(TT, region(TT)), brute(TT, 150)
    assert bool(p) == bool(q) == (TT in (5, 7)), (TT, p[:3], q[:3])
    if p: assert min(x[0] for x in p) == min(x[2] for x in q)
print('25/770: no solution')
