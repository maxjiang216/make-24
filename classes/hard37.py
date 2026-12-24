# 37/730: d c - b - a = 24 and d/b + c/a = 24, in positive integers.
#   (1) a + b = c d - 24      (2) a d + b c = 24 a b.
# g = gcd(a, b), a = gA, b = gB, gcd(A, B) = 1. (2): A d + B c = 24 g A B, so A | c, B | d: c = A ga, d = B de, ga + de = 24 g.
# (1): g (A + B) = A B ga de - 24; with 24 g = ga + de:  24 A B ga de - (ga + de)(A + B) = 576.
# ga + de <= 2 ga de and A + B <= 2 A B, so the left side is >= 20 A B ga de: A B ga de <= 28. Enumerated below
# (every solution of the equation, with 24 | ga + de, would give a = gA, b = gB, c = A ga, d = B de).
import sympy as sp
from survey48 import eqs
a, b, c, d, g, A, B, ga, de = sp.symbols('a b c d g A B ga de')
e1, e2 = eqs(37, 730)
assert sp.expand(e1 - (-a - b + c*d - 24)) == 0 and sp.expand(e2 - (-24*a*b + a*d + b*c)) == 0
m = {a: g*A, b: g*B, c: A*ga, d: B*de}
assert sp.expand(e2.subs(m) - g*A*B*(ga + de - 24*g)) == 0                 # (2) <=> ga + de = 24 g
assert sp.expand(24*e1.subs(m).subs(g, (ga + de)/24) - (24*A*B*ga*de - (ga + de)*(A + B) - 576)) == 0
sols = [(A_, B_, x, y) for A_ in range(1, 29) for B_ in range(1, 29) for x in range(1, 29) for y in range(1, 29)
        if A_*B_*x*y <= 28 and 24*A_*B_*x*y - (x + y)*(A_ + B_) == 576]
print('solutions with A B ga de <= 28:', sols)
assert not [s for s in sols if (s[2] + s[3]) % 24 == 0]
print('37/730: no solution')
