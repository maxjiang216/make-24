# Pair 166/404 completely: (d/(c-b))*a = 24 and (d - c/a)*b = 24 in positive integers.
# c = ad/24 + b from 166; then 404 gives a*S = T with S = 23bd - 576 and S | 7962624 (pseudo-remainder, checked below):
# so 23bd = 576 + q for a divisor q of 7962624 (either sign) and (b, d) is one of finitely many factorisations.
import sympy as sp
from fractions import Fraction as F
from survey48 import eqs, V
a, b, c, d = V
e1, e2 = eqs(166, 404)
s = sp.solve(e1, c)[0]; assert sp.simplify(s - (a*d/24 + b)) == 0
Fx = sp.numer(sp.together(e2.subs(c, s)))
S, T = sp.Poly(Fx, a).all_coeffs()
R = sp.prem(T, S, b); print('S =', S, ' T =', T, ' Res =', R)
assert sp.Poly(R, d).degree() == 0
K = abs(int(R)); sols = []; cases = 0
for q in sp.divisors(K):
    for qq in (q, -q):
        if (576 + qq) % 23 or 576 + qq <= 0: continue
        n = (576 + qq)//23
        for bv in sp.divisors(n):
            dv = n//bv; cases += 1
            Sv = int(S.subs({b: bv, d: dv})); Tv = int(T.subs({b: bv, d: dv}))
            if Sv == 0 or Tv % Sv: continue
            av = -Tv//Sv
            if av < 1: continue
            cv = F(av*dv, 24) + bv
            if cv.denominator != 1: continue
            A_, B_, C_, D_ = av, bv, int(cv), dv
            if C_ != B_ and A_ and F(D_, C_ - B_)*A_ == 24 and (D_ - F(C_, A_))*B_ == 24: sols.append((A_, B_, C_, D_))
# S = 0 is impossible: 23bd = 576 has no solution (576 = 2^6 3^2, 23 does not divide it)
assert 576 % 23
assert not sols, sols
print('cases', cases, 'solutions', sols)
