# 35/690 has no solution in positive integers: (c d + b)/a = 24 and (b - a/d) c = 24.
#   (1) b = 24a - c d        (2) b c d - a c - 24 d = 0.
# (1) in (2): a c (24 d - 1) = d (c^2 d + 24). gcd(24d - 1, d) = 1, so n = 24 d - 1 divides c^2 d + 24, hence also
# 24(c^2 d + 24) = c^2 (24 d) + 576 = c^2 + 576 (mod n). n = 3 (mod 4) and n > 0, so n has a prime factor p = 3 (mod 4),
# and p != 3 (n = 2 mod 3). Then (c / 24)^2 = -1 (mod p): impossible for p = 3 (mod 4).
# Checks: the elimination (sympy), the residues of n, and brute force of the divisibility on c, d < 2000.
import sympy as sp
from survey48 import eqs
a, b, c, d = sp.symbols('a b c d')
e1, e2 = eqs(35, 690)
assert sp.expand(e1 - (-24*a + b + c*d)) == 0 and sp.expand(e2 - (-a*c + b*c*d - 24*d)) == 0
lhs = sp.expand(e2.subs(b, 24*a - c*d))
assert sp.expand(lhs - (a*c*(24*d - 1) - d*(c**2*d + 24))) == 0
assert sp.expand(24*(c**2*d + 24) - (c**2*(24*d - 1) + c**2 + 576)) == 0      # = c^2 + 576 mod 24d - 1
assert all((24*dd - 1) % 4 == 3 and (24*dd - 1) % 3 == 2 for dd in range(1, 100))
hits = [(cc, dd) for dd in range(1, 2000) for cc in range(1, 2000) if (cc*cc*dd + 24) % (24*dd - 1) == 0]
assert not hits, hits[:3]
print('35/690: no solution')
