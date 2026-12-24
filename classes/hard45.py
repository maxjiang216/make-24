# Pair 45/730: dc/b - a = 24 and d/b + c/a = 24 have no common solution in positive integers.
# (user's idea) Multiply 730 by c: dc/b + c^2/a = 24c, and dc/b = a + 24 by 45, so f(a,c) = a^2 - 24ac + c^2 + 24a = 0.
# Vieta jumping on a positive solution with a + c minimal: a' = 24c - 24 - a = c^2/a > 0, so a <= a', a <= c;
# c' = 24a - c = (a^2 + 24a)/c > 0, so c <= c', c^2 <= a^2 + 24a < (a + 12)^2, c < a + 12. With c = a + k, 0 <= k <= 11:
# a(22a + 22k - 24) = k^2: no solution (checked below; for a >= 2 the left side exceeds k^2).
import sympy as sp
from survey48 import eqs, V
a, b, c, d = V
e45, e730 = eqs(45, 730)
f = a**2 - 24*a*c + c**2 + 24*a
G = sp.groebner([e45, e730, 1 - sp.Symbol('z')*a*b*c*d], sp.Symbol('z'), b, d, a, c, order='lex')
assert any(sp.expand(g - f) == 0 or sp.expand(g + f) == 0 for g in G.exprs), 'f not in the elimination ideal'
assert sp.expand(f.subs(a, 24*c - 24 - a) - f) == 0 and sp.expand(f.subs(c, 24*a - c) - f) == 0      # Vieta moves
k = sp.Symbol('k')
assert sp.expand(f.subs(c, a + k) + (a*(22*a + 22*k - 24) - k**2)) == 0
hits = [(av, av + kv) for kv in range(0, 12) for av in range(1, 13) if av*(22*av + 22*kv - 24) == kv*kv]
assert all(av*(22*av + 22*kv - 24) > kv*kv for kv in range(0, 12) for av in range(13, 14))
print('minimal solutions in the box:', hits); assert not hits
print('45/730: no solution')
