# 182/1115: (1) a(bd - c) = 24b, (2) d(24c - b) = 24a, positive integers.  (Same start as hard54_1049.py.)
# By (2), m := 24a/d = 24c - b is a positive integer; u := bd - c > 0 by (1), with a u = 24b. Write T = 24.
# a = m d/T gives m d u = T^2 b; with u = bd - c, c = (b + m)/T:   b (T m d^2 - m d - T^3) = m^2 d,
# so K := m d (T d - 1) - T^3 > 0 and b = m^2 d / K.  K | m^2 d, and m^2 d (T d - 1) = m (K + T^3) = T^3 m (mod K),
# so K | T^3 m.  q := T^3 m / K >= 1;  with L := d (T d - 1):  q (m L - T^3) = T^3 m, i.e.
#   (q L - T^3)(m L - T^3) = T^6,  and m L - T^3 = K > 0 is a positive divisor of T^6.
# So d is bounded (L <= T^6 + T^3) and for each d, m comes from a divisor of T^6: finite, no solution.
# Control: same enumeration with 24 -> T contains every brute-force solution, T = 2..30.
import sympy as sp
from survey48 import eqs
a, b, c, d, m, T = sp.symbols('a b c d m T')
e1, e2 = eqs(182, 1115)
assert sp.expand(e1 - (a*(b*d - c) - 24*b)) == 0 and sp.expand(e2 - (24*a + b*d - 24*c*d)) == 0
E1 = a*(b*d - c) - T*b
sub = {a: m*d/T, c: (b + m)/T}
assert sp.expand(T**2 * E1.subs(sub) - (b*(T*m*d**2 - m*d - T**3) - m**2*d)) == 0
K = m*d*(T*d - 1) - T**3
assert sp.expand(m**2*d*(T*d - 1) - m*(K + T**3)) == 0
q, L = sp.symbols('q L')
assert sp.expand((q*L - T**3)*(m*L - T**3) - T**6 - L*(q*(m*L - T**3) - T**3*m)) == 0

def enum(T_):
    out = set(); T3, T6 = T_**3, T_**6
    divs = sp.divisors(T6)
    d_ = 1
    while d_*(T_*d_ - 1) <= T6 + T3:
        L_ = d_*(T_*d_ - 1)
        for k in divs:
            if (k + T3) % L_: continue
            m_ = (k + T3) // L_
            if (m_*m_*d_) % k or (m_*d_) % T_: continue
            b_ = m_*m_*d_ // k
            if (b_ + m_) % T_: continue
            c_, a_ = (b_ + m_) // T_, m_*d_ // T_
            if a_*(b_*d_ - c_) == T_*b_ and d_*(T_*c_ - b_) == T_*a_: out.add((a_, b_, c_, d_))
        d_ += 1
    return out

assert enum(24) == set()
found = 0
for T_ in range(2, 31):
    E = enum(T_); found += len(E)
    brute = {(A, B, C, D) for B in range(1, 80) for D in range(1, 80) for C in range(1, B*D)
             if (T_*B) % (B*D - C) == 0 for A in [T_*B // (B*D - C)] if D*(T_*C - B) == T_*A}
    assert brute <= E, (T_, brute - E)
assert found > 0
print(f'182/1115: no solution (control: {found} solutions for T = 2..30, all brute ones included)')
