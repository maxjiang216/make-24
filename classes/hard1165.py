# Pair 164/1165: d/(c-b) + a = 24 and a/(c - b/d) = 24 have no common solution in positive integers.
# 164 forces d/(c-b) = 24 - a; 1165 is ad + 24b - 24cd = 0.
# Case c > b: k = 24 - a >= 1, c = b + m, d = km: 24b(1 - km) = km(24m - 24 + k); left <= 0 < right.
# Case c < b: k = a - 24 >= 1, b = c + m, d = km: 24c(km - 1) = mP, P = k^2 + 24k + 24 (km = 1 impossible: P > 0).
#   gcd(m, km - 1) = 1, so D = km - 1 divides 24P. Write D r = 24P. Mod k: D = -1, 24P = 576, so r = jk - 576, j >= 1.
#   Then (km - 1)(jk - 576) = 24P gives k = (576(m+1) + j)/(jm - 24) with jm > 24. If jm >= 48, k <= 1152/j +
#   1152/(jm) + 2/m <= 1178; else j, m < 48: finitely many. So k <= KMAX (below); for those k the search is complete.
import sympy as sp
from fractions import Fraction as F
from survey48 import nm, V
a, b, c, d = V
k, m, j = sp.symbols('k m j')
L = dict(a=a, b=b, c=c, d=d)
e164 = sp.numer(sp.together(sp.sympify(nm[164], locals=L) - 24))
e1165 = sp.numer(sp.together(sp.sympify(nm[1165], locals=L) - 24))
s1 = {a: 24 - k, c: b + m, d: k*m}
assert sp.cancel(e164.subs(s1)) == 0
t1 = sp.expand(e1165.subs(s1)); u1 = 24*b*(1 - k*m) - k*m*(24*m - 24 + k)
assert sp.expand(t1 - u1) == 0 or sp.expand(t1 + u1) == 0, t1
s2 = {a: 24 + k, b: c + m, d: k*m}
assert sp.cancel(e164.subs(s2)) == 0
P = k**2 + 24*k + 24
t2 = sp.expand(e1165.subs(s2)); u2 = 24*c*(k*m - 1) - m*P
assert sp.expand(t2 - u2) == 0 or sp.expand(t2 + u2) == 0, t2
assert sp.expand((k*m - 1)*(j*k - 576) - 24*P - k*(k*(j*m - 24) - (576*(m + 1) + j))) == 0
KMAX = 1178
for jj in range(1, 48):
    for mm in range(1, 48):
        if 24 < jj*mm < 48:
            num, den = 576*(mm + 1) + jj, jj*mm - 24
            if num % den == 0: KMAX = max(KMAX, num//den)
print('k <=', KMAX)
f = [eval('lambda a,b,c,d: ' + nm[x]) for x in (164, 1165)]; sols = []
for kk in range(1, KMAX + 1):
    PP = kk*kk + 24*kk + 24
    for D in sp.divisors(24*PP):
        if (D + 1) % kk: continue
        mm = (D + 1)//kk
        if (mm*PP) % (24*D): continue
        cc = mm*PP//(24*D); w = (kk + 24, cc + mm, cc, kk*mm)
        if cc >= 1 and all(g(*map(F, w)) == 24 for g in f): sols.append(w)
print('solutions with c < b:', sols); assert not sols
print('164/1165: no solution')
