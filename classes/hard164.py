# Pair 164/784: d/(c-b) + a = 24 and a/d + b/c = 24 have no common solution in positive integers.
# 164 forces d/(c-b) = 24 - a (an integer), 784 is ac + bd = 24cd.
# Case c > b: k = 24 - a >= 1, c = b + m, d = k m: b(a - 23km) = m(24km - a); right side > 0, left side <= 0.
# Case c < b: k = a - 24 >= 1, b = c + m, d = k m: c q = k m^2 with q = k(23m - 1) - 24 > 0. Then q | 24 m^2
#   (q | k m^2, so q | (23m-1) k m^2 = (q + 24) m^2). Write q r = 24 m^2, n = 23m - 1, g = gcd(n, 24). Mod n,
#   529 m^2 = 1 and q = -24, so 24(529 r + 1) = 0 mod n, i.e. 529 r + 1 = j n/g (j >= 1). Then
#   (k n - 24)(j n - g) = 24 g (n+1)^2, i.e. n = (k g + 24 j + 48 g)/(k j - 24 g) with k j > 24 g.
#   If k j >= 48 g, n <= 2(kg + 24j + 48g)/(kj) <= 2g + 48 + 4 (k, j >= 1). Otherwise k, j < 48 g: finitely many.
#   So n <= NMAX (computed below) and m <= (NMAX + 1)/23; for those m the divisor search below is complete.
import sympy as sp
from fractions import Fraction as F
from survey48 import nm, V
a, b, c, d = V
k, m, q = sp.symbols('k m q')
e164 = sp.numer(sp.together(sp.sympify(nm[164], locals=dict(a=a, b=b, c=c, d=d)) - 24))
e784 = sp.numer(sp.together(sp.sympify(nm[784], locals=dict(a=a, b=b, c=c, d=d)) - 24))
# case c > b
s1 = {a: 24 - k, c: b + m, d: k*m}
assert sp.expand(e164.subs(s1)) == 0 or sp.cancel(e164.subs(s1)) == 0
assert sp.expand(e784.subs(s1) - (b*(a - 23*k*m) - m*(24*k*m - a)).subs(a, 24 - k)) == 0 or \
       sp.expand(e784.subs(s1) + (b*(a - 23*k*m) - m*(24*k*m - a)).subs(a, 24 - k)) == 0, sp.expand(e784.subs(s1))
# case c < b
s2 = {a: 24 + k, b: c + m, d: k*m}
assert sp.cancel(e164.subs(s2)) == 0
r2 = sp.expand(e784.subs(s2)); target = c*(k*(23*m - 1) - 24) - k*m**2
assert sp.expand(r2 - target) == 0 or sp.expand(r2 + target) == 0, r2
# n bound
NMAX = 0
for g in (1, 2, 3, 4, 6, 8, 12, 24):
    NMAX = max(NMAX, 2*g + 52)
    for kk in range(1, 48*g):
        for jj in range(1, 48*g):
            if 24*g < kk*jj < 48*g:
                num, den = kk*g + 24*jj + 48*g, kk*jj - 24*g
                if num % den == 0: NMAX = max(NMAX, num//den)
MMAX = (NMAX + 1)//23 + 1
print('n <=', NMAX, ' so m <=', MMAX)
fs = [eval('lambda a,b,c,d: ' + nm[x]) for x in (164, 784)]; sols = []
for mm in range(1, MMAX + 1):
    n = 23*mm - 1
    for qq in sp.divisors(24*mm*mm):
        if (qq + 24) % n: continue
        kk = (qq + 24)//n
        if kk < 1 or (kk*mm*mm) % qq: continue
        cc = kk*mm*mm//qq; w = (kk + 24, cc + mm, cc, kk*mm)
        if all(f(*map(F, w)) == 24 for f in fs): sols.append(w)
print('solutions with c < b:', sols); assert not sols
print('164/784: no solution')
