# 27/770: (d - c) b / a = 24 and d/a + b/c = 24, in positive integers.
# (1): k := d - c >= 1 and k b = 24 a.  (2): c d + a b = 24 a c; with d = c + k, 24a = k b:
#   E(b, c) = k b^2 - 24 k b c + 24 c^2 + 24 k c = 0     (relaxed: 24 | kb dropped; no relaxed solution => none)
# Vieta (k fixed): b' = 24c - b, b b' = 24 c (c + k)/k > 0;  c' = k(b - 1) - c, c c' = k b^2/24 > 0: both positive integers.
# Minimal b + c: b^2 <= 24c(c + k)/k and 24 c^2 <= k b^2. Then 24kbc = kb^2 + 24c^2 + 24kc <= 48 c (c + k): kb <= 2(c + k),
# and c <= b sqrt(k/24): b <= 2b/sqrt(24k) + 2, so b <= 2/(1 - 2/sqrt 24) < 3.4: b <= 3.
#   b = 1: k + 24 c^2 = 0.   b = 2: k = 6c^2/(6c - 1); 6c^2 = c (mod 6c - 1), so 6c - 1 | c: impossible.
#   b = 3: k = 8c^2/(16c - 3); 16c - 3 is odd, so 16c - 3 | c^2, hence | 256 c^2 = 9 (mod 16c - 3): 16c - 3 <= 9, no c >= 1.
import sympy as sp
from survey48 import eqs
a, b, c, d, k = sp.symbols('a b c d k')
e1, e2 = eqs(27, 770)
assert sp.expand(e1 - (-24*a - b*c + b*d)) == 0 and sp.expand(e2 - (a*b - 24*a*c + c*d)) == 0
E = k*b**2 - 24*k*b*c + 24*c**2 + 24*k*c
assert sp.expand(e1.subs(d, c + k).subs(a, k*b/24)) == 0
assert sp.expand(24*e2.subs(d, c + k).subs(a, k*b/24) - E) == 0
assert sp.expand(E.subs(b, 24*c - b) - E) == 0 and sp.expand(E.subs(c, k*(b - 1) - c) - E) == 0
assert 2/(1 - 2/24**0.5) < 4
assert sp.expand(E.subs(b, 1) - (k + 24*c**2)) == 0
assert sp.simplify(sp.solve(E.subs(b, 2), k)[0] - 6*c**2/(6*c - 1)) == 0
assert sp.simplify(sp.solve(E.subs(b, 3), k)[0] - 8*c**2/(16*c - 3)) == 0
assert all((6*cc*cc) % (6*cc - 1) and (8*cc*cc) % (16*cc - 3) for cc in range(1, 10**5))   # brute agreement
print('27/770: no solution')
