# Checks the hand proof that pair 51/781 has no solution in positive integers (README, "Pair 51/781 by hand").
#   51:  ((d/c)+b)/a = 24        781:  a/d + c/b = 24
# 1. algebra of the reduction (sympy); 2. the Jacobi symbol facts on many cases; 3. brute force on small numbers.
import random, sys
import sympy as sp
from math import gcd, isqrt
from fractions import Fraction as F

a, b, c, d, x, y = sp.symbols('a b c d x y')
# 1. d = c x (x = 24a-b), c = 24b - y, a = (b+x)/24:  781 becomes  b^2 + (x - 576xy) b + 24 x y^2 = 0
f51 = sp.numer(sp.together((d/c + b)/a - 24)); f781 = sp.numer(sp.together(a/d + c/b - 24))
assert sp.expand(f51.subs(d, c*(24*a - b))) == 0
sub = {d: c*x, a: (b + x)/24}
q = sp.expand(f781.subs(sub).subs(c, 24*b - y) * 24)
quad = b**2 + (x - 576*x*y)*b + 24*x*y**2
assert sp.expand(q - quad) == 0, q
D = sp.expand((x - 576*x*y)**2 - 4*24*x*y**2)
p = 576*y - 1; M = 96*y**2
assert sp.expand(D - x*(p**2*x - M)) == 0
# x = g u^2, p^2 x - M = g v^2  =>  -3456 g v^2 = 1 mod p   (576 y = 1 mod p, 3456 = 576^2/96 = 6*24^2)
assert sp.expand(576**2*M - 96*(576*y)**2) == 0 and 576**2 == 96*3456 and 3456 == 6*24**2
print('algebra ok')

# 2. (-6g | p) = -1 for every g | 96 y^2, so -3456 g is never a square mod p: checked on many y and all g
random.seed(1); ys = list(range(1, 400)) + random.sample(range(400, 10**6), 200)
for Y in ys:
    P = 576*Y - 1
    assert sp.jacobi_symbol(-6, P) == -1
    for g in sp.divisors(96*Y*Y):
        assert sp.jacobi_symbol(-6*g, P) == -1, (Y, g)
print('jacobi ok on', len(ys), 'values of y')

# 3. brute force: D never a square for x, y < N; no solution with b, x < N (quadratic in c: x c^2 - 24bx c + ab = 0)
N = int(sys.argv[1]) if len(sys.argv) > 1 else 800
for X in range(1, N):
    for Y in range(1, N):
        Dv = X*X*(576*Y - 1)**2 - 96*X*Y*Y
        assert isqrt(Dv)**2 != Dv, (X, Y)
for B in range(1, N):
    for X in range(1, N):
        if (B + X) % 24: continue
        A = (B + X)//24; disc = (24*B*X)**2 - 4*X*A*B; r = isqrt(disc)
        if r*r != disc: continue
        for C2 in (24*B*X + r, 24*B*X - r):
            if C2 > 0 and C2 % (2*X) == 0:
                C = C2//(2*X); Dd = C*X
                assert not (F(Dd, C) + B == 24*A and F(A, Dd) + F(C, B) == 24), (A, B, C, Dd)
print('brute force ok below', N)

# ---- pair 51/769: (d/c+b)/a = 24, d/a - c/b = 24.  d = cx, a = (b+x)/24 give c q = 24b(b+x), q = (24x-1)b - x.
f769 = sp.numer(sp.together(d/a - c/b - 24))
e = sp.expand(f769.subs(sub) * 24)
qq = (24*x - 1)*b - x
assert sp.expand(e - (c*qq - 24*b*(b + x))) == 0, e
# (24x-1)^2 * 24b(b+x) = 576x^3 mod q
assert sp.rem(sp.expand((24*x - 1)**2*24*b*(b + x) - 576*x**3), qq, b) == 0
# so q | 576x^3, q = -x mod n (n = 24x-1): (q|n) = -1 but every divisor of 576x^3 has (.|n) = +1
for X in list(range(1, 400)) + random.sample(range(400, 10**6), 200):
    n = 24*X - 1
    assert sp.jacobi_symbol(-X, n) == -1
    for g in sp.divisors(576*X**3):
        assert sp.jacobi_symbol(g, n) == 1, (X, g)
print('769: algebra and jacobi ok')
# brute force: all solutions with x < N found by divisors (complete for these x): none
for X in range(1, N):
    for q_ in sp.divisors(576*X**3):
        if (q_ + X) % (24*X - 1): continue
        B = (q_ + X)//(24*X - 1)
        if B < 1 or (B + X) % 24 or (24*B*(B + X)) % q_: continue
        C = 24*B*(B + X)//q_; A = (B + X)//24
        assert not (F(C*X, C) + B == 24*A and F(C*X, A) - F(C, B) == 24), (A, B, C)
print('769: brute force ok below', N)
