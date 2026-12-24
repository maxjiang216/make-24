# 181/530: (d - c/b) - a = 24 and d/c + b/a = 24, in positive integers.
# (1): k := c/b = d - a - 24 is a positive integer: c = k b, d = a + k + 24.  (2): a d + b c = 24 a c, i.e.
#   Q(a, b) = a^2 - 24k ab + k b^2 + (k + 24) a = 0.
# Vieta jumping (k fixed): a' = 24kb - k - 24 - a is an integer with a a' = k b^2 > 0; b' = 24a - b is an integer with
# b b' = a(a + k + 24)/k > 0. Both give solutions with the same k. Take one with a + b minimal: a <= a', so a^2 <= k b^2;
# b <= b', so k b^2 <= a^2 + (k + 24) a. Then 24 k a b = a^2 + k b^2 + (k + 24) a <= 2a^2 + 2(k + 24) a, so
# 12 k b <= a + k + 24 <= sqrt(k) b + k + 24, i.e. b (12k - sqrt k) <= k + 24: b < 1 for k >= 3; for k = 1, 2: b <= 2,
# a <= sqrt(k) b <= 2. None of those points is on the conic.
import sympy as sp
from math import isqrt
from survey48 import eqs
a, b, c, d, k = sp.symbols('a b c d k')
e1, e2 = eqs(181, 530)
assert sp.expand(e1 - (-a*b + b*d - 24*b - c)) == 0 and sp.expand(e2 - (-24*a*c + a*d + b*c)) == 0
Q = a**2 - 24*k*a*b + k*b**2 + (k + 24)*a
assert sp.expand(e2.subs({c: k*b, d: a + k + 24}) - Q) == 0
assert sp.expand(e1.subs({c: k*b, d: a + k + 24})) == 0
# Vieta: Q(a', b) and Q(a, b') vanish when Q(a, b) does
assert sp.expand(Q.subs(a, 24*k*b - k - 24 - a) - Q) == 0
assert sp.expand(Q.subs(b, 24*a - b) - Q) == 0
# k = 1, 2: the bound b (12k - sqrt k) <= k + 24 and a <= sqrt(k) b leave a, b <= 2
for kk in (1, 2):
    for bb in range(1, 3):
        for aa in range(1, 3):
            assert Q.subs({k: kk, a: aa, b: bb}) != 0
# k >= 3: 12k - sqrt k > k + 24 iff 11k - 24 > sqrt k iff (11k - 24)^2 > k (11k - 24 > 0); true at k = 3, increasing after
assert all((11*kk - 24)**2 > kk for kk in range(3, 10**4))
print('181/530: no solution')
