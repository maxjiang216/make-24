# Pair 530/815: d/c + b/a = 24 and d - (c/b)*a = 24 have no common solution in positive integers.
# 530: a(d - 24c) = -bc, so d != 24c (else bc = 0) and a = bc/(24c - d). Into 815 (b d - a c - 24 b = 0):
# b * f(c, d) = 0 with f = c^2 - 24cd + d^2 + 576c - 24d, so f(c, d) = 0 with c, d >= 1. Vieta jumping on a positive
# solution with c + d minimal: d' = 24c + 24 - d has d d' = c^2 + 576c > 0, so d <= d' and d < c + 288; if d > 24,
# c' = 24d - 576 - c has c c' = d^2 - 24d > 0, so c <= c' and c < d. Hence d <= 24, or c < d < c + 288; both finite.
import sympy as sp
from math import isqrt
a, b, c, d = sp.symbols('a b c d')
e530 = sp.numer(sp.together(d/c + b/a - 24)); e815 = sp.numer(sp.together(d - (c/b)*a - 24))
f = c**2 - 24*c*d + d**2 + 576*c - 24*d
g = sp.numer(sp.together(e815.subs(a, b*c/(24*c - d))))
assert sp.cancel(e530.subs(a, b*c/(24*c - d))) == 0
assert sp.cancel(g / (b*f)).is_number, sp.factor(g)
assert sp.expand(f.subs(d, 24*c + 24 - d) - f) == 0 and sp.expand(f.subs(c, 24*d - 576 - c) - f) == 0  # Vieta
hits = []
for dv in range(1, 25):                       # case d <= 24: c a root of c^2 + (576 - 24d) c + d^2 - 24d
    B, C = 576 - 24*dv, dv*dv - 24*dv; D = B*B - 4*C; r = isqrt(D)
    if r*r == D:
        for cv in ((-B + r)//2, (-B - r)//2):
            if cv >= 1 and f.subs({c: cv, d: dv}) == 0: hits.append((cv, dv))
for k in range(1, 288):                       # case d = c + k: 22c^2 + (22k - 552)c = k^2 - 24k
    for cv in range(1, 400):
        if 22*cv*cv + (22*k - 552)*cv == k*k - 24*k: hits.append((cv, cv + k))
assert all(22*cv*cv + (22*k - 552)*cv > k*k - 24*k for k in range(1, 288) for cv in range(400, 401))
print('positive solutions of f in the two finite cases:', hits)
assert not hits
print('530/815: no solution')
