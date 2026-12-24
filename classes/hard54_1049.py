# 54/1049: (1) a(d - bc) = 24c, (2) d(24b - c) = 24a, positive integers.  (User's observation d > bc.)
# By (2), m := 24a/d = 24b - c is a positive integer; by (1), u := d - bc is a positive integer with a u = 24c.
# With a = m d/24:  m d u = 576 c.  Since d > bc:  576 c = m d u > m b c u, so  m b u < 576.
# Then c = 24b - m and d = u + bc are determined: finitely many (m, b, u), none a solution.
# Control: the same argument with 24 -> T (m b u < T^2) contains every brute-force solution, T = 2..40.
import sympy as sp
from survey48 import eqs
a, b, c, d, m, u, T = sp.symbols('a b c d m u T')
e1, e2 = eqs(54, 1049)
assert sp.expand(e1 - (a*(d - b*c) - 24*c)) == 0 and sp.expand(e2 - (24*a - 24*b*d + c*d)) == 0
# general T: (1) a(d - bc) = Tc, (2) d(Tb - c) = Ta;  a = m d/T, u = d - bc  =>  m d u = T^2 c
E1 = lambda T_: a*(d - b*c) - T_*c
sub = {a: m*d/T, c: T*b - m}
assert sp.expand((T*E1(T)).subs(sub).subs(d, u + b*(T*b - m)) - (m*(u + b*(T*b - m))*u - T**2*(T*b - m))) == 0

def enum(T_):
    out = set()
    for M in range(1, T_*T_):
        for B in range(1, T_*T_ // M + 1):
            for U in range(1, T_*T_ // (M*B) + 1):
                if M*B*U >= T_*T_: continue
                C = T_*B - M
                if C < 1: continue
                D = U + B*C
                if M*D*U == T_*T_*C and (M*D) % T_ == 0:
                    A = M*D // T_
                    if A*(D - B*C) == T_*C and D*(T_*B - C) == T_*A: out.add((A, B, C, D))
    return out

assert enum(24) == set()
found = 0
for T_ in range(2, 41):
    E = enum(T_); found += len(E)
    brute = {(A, B, C, D) for B in range(1, 60) for C in range(1, T_*B) for D in range(B*C + 1, B*C + 60)
             if (T_*C) % (D - B*C) == 0 for A in [T_*C // (D - B*C)] if D*(T_*B - C) == T_*A}
    assert brute <= E, (T_, brute - E)
assert found > 0
print(f'54/1049: no solution (control: {found} solutions for T = 2..40, all brute ones included)')
