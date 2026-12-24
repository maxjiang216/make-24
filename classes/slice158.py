# 158/534: a d = 24(b + c), c(24b - a) = b d.  Then c = 24 b^2 / D with D = 24ab - a^2 - 24b > 0 and D | a^4
# (24b(a-1) = a^2 mod D, so D | 24b^2 => D | (24b(a-1))^2/24... => D | a^4). For each a: every divisor D of a^4 with
# D = -a^2 mod 24(a-1) gives b = (D + a^2)/(24(a-1)); check c, d integers and both formulas exactly. Complete per a.
# usage: python slice158.py A0 A1
import sys
from fractions import Fraction as F
import flint
from survey48 import nm
def divisors(n):
    ds = [1]
    for p, e in flint.fmpz(n).factor():
        p = int(p); ds = [x*p**k for x in ds for k in range(e + 1)]
    return ds
A0, A1 = int(sys.argv[1]), int(sys.argv[2]); sols = []
for a in range(max(A0, 2), A1):
    m = 24*(a - 1)
    for D in divisors(a**4):
        if (D + a*a) % m: continue
        b = (D + a*a)//m
        if (24*b*b) % D: continue
        c = 24*b*b//D
        if (24*(b + c)) % a: continue
        d = 24*(b + c)//a
        v = dict(a=F(a), b=F(b), c=F(c), d=F(d))
        if eval(nm[158], {}, v) == 24 and eval(nm[534], {}, v) == 24: sols.append((a, b, c, d)); print('witness', a, b, c, d, flush=True)
print('158/534 a in [%d, %d): %d solutions' % (A0, A1, len(sols)))
