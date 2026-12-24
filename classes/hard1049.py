# 530/1049: d/c + b/a = 24 and c/(b - a/d) = 24, in positive integers.  (User's idea: a = k d, c = 24(b - k).)
# (1) a d + b c = 24 a c   (2) c d = 24 (b d - a).
# m := 24 a/d = 24 b - c is a positive integer (by (2), d(24b - c) = 24a > 0). With a = m d/24, b = (c + m)/24, 24*(1) is
#   E(c, d) = c^2 + m c + m d^2 - 24 m c d = 0     (relaxed: 24 | m d and 24 | c + m dropped; no relaxed solution => none)
# Vieta (m fixed): c' = m(24d - 1) - c, c c' = m d^2 > 0;  d' = 24c - d, d d' = c(c + m)/m > 0: both positive integers.
# Minimal c + d: c^2 <= m d^2 and m d^2 <= c(c + m). Then 24 m c d = c^2 + m c + m d^2 <= 2c(c + m): 12 m d <= c + m,
#   and c <= sqrt(m) d: 12 m d <= sqrt(m) d + m, so d (12 m - sqrt m) <= m, d <= 1/(12 - 1/sqrt m) <= 1/11 < 1.
import sympy as sp
from survey48 import eqs
a, b, c, d, m = sp.symbols('a b c d m')
e1, e2 = eqs(530, 1049)
assert sp.expand(e1 - (a*d + b*c - 24*a*c)) == 0 and sp.expand(e2 - (c*d - 24*b*d + 24*a)) == 0
sub = {a: m*d/24, b: (c + m)/24}
E = c**2 + m*c + m*d**2 - 24*m*c*d
assert sp.expand(e2.subs(sub)) == 0
assert sp.expand(24*e1.subs(sub) - E) == 0
assert sp.expand(E.subs(c, m*(24*d - 1) - c) - E) == 0 and sp.expand(E.subs(d, 24*c - d) - E) == 0
assert sp.expand(sp.Poly(E, c).all_coeffs()[-1] - m*d**2) == 0             # c c' = m d^2
assert sp.expand(sp.Poly(E, d).all_coeffs()[-1] - (c**2 + m*c)) == 0       # m d d' = c(c + m)
# brute agreement: no relaxed solution with m, d small (c from the quadratic)
for M in range(1, 200):
    for D in range(1, 200):
        s, p = M*(24*D - 1), M*D*D; disc = s*s - 4*p; r = sp.integer_nthroot(disc, 2)
        assert not (r[1] and (s - r[0]) % 2 == 0 and (s - r[0]) > 0), (M, D)
print('530/1049: no solution')
