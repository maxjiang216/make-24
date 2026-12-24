# 182/865 has no solution in positive integers: (d - c/b) a = 24 and d/(c - b a) = 24.
#   (1) a b d - a c - 24 b = 0      (2) 24 a b - 24 c + d = 0.
# (1) gives c = (a b d - 24 b)/a; then (2) gives d = 24 b (a^2 + 24)/(a (24 b - 1)) (checked with sympy below).
# So n = 24 b - 1 divides 24 b (a^2 + 24); gcd(n, 24 b) = 1, so n | a^2 + 24. n = 23 (mod 24), n > 0: (-1|n) = -1,
# (2|n) = 1 (n = 7 mod 8), (3|n) = -(n|3) = -(2|3) = 1, so (-6|n) = -1 and some prime p | n has (-6|p) = -1, i.e.
# (-24|p) = -1 (p odd, p != 3): a^2 = -24 (mod p) is impossible.
import sympy as sp
from sympy.functions.combinatorial.numbers import jacobi_symbol
from survey48 import eqs
a, b, c, d = sp.symbols('a b c d')
e1, e2 = eqs(182, 865)
assert sp.expand(e1 - (a*b*d - a*c - 24*b)) == 0 and sp.expand(e2 - (24*a*b - 24*c + d)) == 0
cs = sp.solve(e1, c)[0]                                       # c = (a b d - 24 b)/a
dsol = sp.solve(sp.numer(sp.together(e2.subs(c, cs))), d)[0]
assert sp.simplify(dsol - 24*b*(a**2 + 24)/(a*(24*b - 1))) == 0
assert all(jacobi_symbol(-6 % n, n) == -1 for n in (24*bb - 1 for bb in range(1, 5000)))
hits = [(aa, bb) for bb in range(1, 2000) for aa in range(1, 2000) if (aa*aa + 24) % (24*bb - 1) == 0]
assert not hits, hits[:3]
print('182/865: no solution')
