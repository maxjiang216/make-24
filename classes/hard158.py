# 158/534 has no solution in positive integers: a d/(b+c) = 24 and d/c + a/b = 24.
#   (1) a d = 24(b + c)       (2) b d + a c = 24 b c.
# Let g = gcd(b, c), b = g B, c = g C, gcd(B, C) = 1. (2): B d + a C = 24 g B C, so B | a C, B | a; C | d.
# a = B al, d = C de: al + de = 24 g.  (1): B C al de = 24 g (B + C) = (al + de)(B + C).
# So (al + de)(B + C) = al de B C, i.e. (1/al + 1/de)(1/B + 1/C) = 1, with 24 | al + de and gcd(B, C) = 1.
# Bound (by the symmetries al <-> de, B <-> C, take al <= de, B <= C): 1/al + 1/de <= 2/al, 1/B + 1/C <= 2/B, so
# al B <= 4; al B = 1 is impossible ((1 + de)(1 + C) > de C). Given al, B, de: C = B (al + de)/(al B de - al - de), and
# C >= B is 2(al + de) >= al B de, i.e. de (al B - 2) <= 2 al. al B >= 3: de <= 2 al <= 8. al B = 2: (al, B) = (1, 2)
# gives C = 2 + 4/(de - 1), de <= 5; (2, 1) gives C = 1 + 4/(de - 2), de <= 6. The loop (de <= 1000) covers all of it.
# The enumeration lists every solution of the unit-fraction equation and shows none has 24 | al + de.
from fractions import Fraction as F
sols = []
for al in range(1, 5):
    for B in range(1, 5):
        if al*B > 4: continue
        for de in range(al, 1001):
            den = al*B*de - al - de
            if den <= 0: continue
            if (B*(al + de)) % den: continue
            C = B*(al + de)//den
            if C < B: continue
            assert (F(1, al) + F(1, de))*(F(1, B) + F(1, C)) == 1
            sols.append((al, de, B, C))
print('unit-fraction solutions (al <= de, B <= C):', sols)
bad = [s for s in sols if (s[0] + s[1]) % 24 == 0]
assert not bad, bad
print('158/534: no solution (none has 24 | al + de)')
