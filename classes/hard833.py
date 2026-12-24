# 530/833: d/c + b/a = 24 and d - (c + a)/b = 24, in positive integers.  (User's idea: d/c < 24, k = 24c - d.)
# (1) a d + b c = 24 a c   (2) b d - c - a = 24 b.
# j := d - 24 = (c + a)/b >= 1 and k := 24c - d = b c/a >= 1 are integers, j + k = 24(c - 1), and
#   j k = c (c + a)/a, so a = c^2/D with D := j k - c >= 1.  With k = 24(c - 1) - j this is
#   E(c, j) = c^2 + a c + a j^2 + 24 a j - 24 a c j = 0     (relaxed: b integer dropped; no relaxed solution => none)
# Vieta (a fixed): c' = a(24j - 1) - c, c c' = a j (j + 24) > 0;  j' = 24(c - 1) - j = k, j k = c(c + a)/a > 0.
# Minimal c + j: c <= c' gives D <= j(j + 24), i.e. j(24c - 48 - 2j) <= c, and j <= k gives j <= 12(c - 1).
#   g(j) = j(24c - 48 - 2j) is concave with g(1) = g(12c - 25) = 24c - 50 > c for c >= 3, so j >= 12c - 24,
#   then k >= j >= 12c - 24 >= c + 1 and D = jk - c >= (c + 1)^2 - c > c^2, so a = c^2/D < 1.
#   c = 1: j + k = 0.  c = 2: j + k = 24 gives jk >= 23, D >= 21 > 4 = c^2.
import sympy as sp
from survey48 import eqs
a, b, c, d, j = sp.symbols('a b c d j')
e1, e2 = eqs(530, 833)
assert sp.expand(e1 - (a*d + b*c - 24*a*c)) == 0 and sp.expand(e2 - (b*d - c - a - 24*b)) == 0
k = 24*(c - 1) - j
E = c**2 + a*c + a*j**2 + 24*a*j - 24*a*c*j
# substitution: d = 24 + j, b = (c + a)/j; then j*(1) = E, and k = bc/a
assert sp.expand(e2.subs({d: 24 + j, b: (c + a)/j})) == 0
assert sp.expand(sp.cancel(e1.subs({d: 24 + j, b: (c + a)/j})*j) - E) == 0
assert sp.expand(E - (-a*(j*k - c) + c**2)) == 0                      # a = c^2/D
assert sp.expand(E.subs(c, a*(24*j - 1) - c) - E) == 0 and sp.expand(E.subs(j, k) - E) == 0
assert sp.expand(sp.Poly(E, c).all_coeffs()[-1] - a*j*(j + 24)) == 0  # c c' = a j (j + 24)
assert sp.expand(sp.Poly(E, j).all_coeffs()[-1] - (c**2 + a*c)) == 0  # a j k = c(c + a)
cc = sp.Symbol('cc'); g = lambda t: t*(24*cc - 48 - 2*t)
assert sp.expand(g(1) - (24*cc - 50)) == 0 and sp.expand(g(12*cc - 25) - (24*cc - 50)) == 0
for C in range(1, 3):                                                   # c = 1, 2 by hand, checked
    assert all(jj*(24*(C - 1) - jj) - C > C*C for jj in range(1, 24*(C - 1)))
# brute agreement: no relaxed solution with c, j small
assert not any((cc_*cc_) % (jj*(24*(cc_ - 1) - jj) - cc_) == 0
               for cc_ in range(1, 400) for jj in range(1, 24*(cc_ - 1)) if jj*(24*(cc_ - 1) - jj) - cc_ > 0)
print('530/833: no solution')
