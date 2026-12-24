# Pair 165/747: d/(c-b) - a = 24 and b/d - a/c = 24 are both solvable: a one-parameter family, x >= 2,
#   a = 24(x - 1)(576x + 1), b = 576x(576x^2 - 574x - 1), c = x(576x - 575)(576x + 1), d = 24x^2(576x - 575).
#   Smallest (x = 2): (a, b, c, d) = (27672, 1330560, 1330562, 55392).
# Derivation (integral ratio + gcd, as in hard164_746.py): t := d/(c - b) = 24 + a, c = b + m, d = t m, g = gcd(b, m),
#   b = gB, m = gM, M | g, g = M h:  h(B + M)(B - 24tM) = t(t - 24).  With u = B - 24tM this is quadratic in t with
#   roots t and -e, e = h u(M + u)/t, t = e + 24 + 24hMu; then h u w = e(e + 24) with w = u - (24e - 1)M.  Writing
#   p = 24e - 1, 576 e(e + 24) = (p + 1)(p + 577) gives 576 h w (w - jM) = (j - 1)(j - 577) for j = p + 578 - 576hwM;
#   j = 1 (w = M) gives e = 24(hM^2 - 1), u = 576M(hM^2 - 1), and the family above with x = h M^2.
#   (No solution has t < 2500 and c - b < 2500: brute force misses it, a = 27672 already for x = 2.)
from fractions import Fraction as F
import sympy as sp
from survey48 import eqs, nm
a, b, c, d, x = sp.symbols('a b c d x')
fam = {a: 24*(x - 1)*(576*x + 1), b: 576*x*(576*x**2 - 574*x - 1), c: x*(576*x - 575)*(576*x + 1),
       d: 24*x**2*(576*x - 575)}
assert all(sp.expand(e.subs(fam)) == 0 for e in eqs(165, 747))
assert nm[165] == '((d/(c-b))-a)' and nm[747] == '((b/d)-(a/c))'
for x_ in range(2, 50):
    A, B, C, D = (int(fam[v].subs(x, x_)) for v in (a, b, c, d))
    assert min(A, B, C, D) > 0
    assert F(D, C - B) - A == 24 and F(B, D) - F(A, C) == 24
print('165/747: solvable, e.g. (a, b, c, d) = (27672, 1330560, 1330562, 55392)')
