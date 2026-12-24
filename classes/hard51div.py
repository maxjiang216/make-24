# 51/901: (d/c + b)/a = 24 and d/(a - c/b) = 24.   51/811: (d/c + b)/a = 24 and d/(c/b + a) = 24.  (User's idea.)
# (1) d = c(24a - b), so k := d/c = 24a - b is a positive integer.  (2) b d = 24(a b + s c), s = -1 (901), +1 (811).
# With d = k c, g = gcd(b, c), b = gB, c = gC:  k g B C = 24(aB + sC).  gcd(aB + sC, B) = gcd(C, B) = 1, so B | 24.
# Put k = 24a - gB:  a = C(g^2 B^2 + 24s) / (24 B (gC - 1)),  k = (gB^2 + 24sC) / (B (gC - 1))   (gC = 1 impossible:
#   then 24aB(gC - 1) = 0 = C(g^2B^2 + 24s) forces B^2 = 24 or B^2 = -24).
# 901 (s = -1): k >= 1 gives g B (B - C) >= 24C - B > 0, so C < B <= 24; k decreasing in g, so k <= 2B; for fixed
#   (B, C, k): g (B^2 - kBC) = 24C - kB determines g (B = kC would give k^2 = 24).
# 811 (s = +1): k <= 2(gB^2 + 24C)/(gBC) <= 2B + 48; for fixed (B, k, g): C (gBk - 24) = kB + gB^2 determines C
#   (gBk = 24 impossible); g(kBC - B^2) = 24C + kB > 0 gives kC >= B + 1, and with C = (kB + gB^2)/(gBk - 24) this
#   gives g <= (k^2 B + 24B + 24)/(Bk).
# Finitely many cases; none gives a positive integer a.  (Degenerate cases need 24 to be a square.  Control, scratch:
#   the same enumeration with 24 -> T contains every brute-force solution for all non-square T <= 60.)
from fractions import Fraction as Fr
from math import gcd
import sympy as sp
from survey48 import eqs
a, b, c, d, g, B, C, k = sp.symbols('a b c d g B C k')
for s, pair in [(-1, (51, 901)), (1, (51, 811))]:
    e1, e2 = eqs(*pair)
    assert sp.expand(e1 - (-24*a*c + b*c + d)) == 0 and sp.expand(e2 - (-24*a*b + b*d - s*24*c)) == 0
    # with d = k c, k = 24a - b: e1 vanishes, e2 = c*(k g B C - 24(aB + sC)) / ... check the reduced identities
    sub = {b: g*B, c: g*C, d: (24*a - g*B)*g*C}
    assert sp.expand(e1.subs(sub)) == 0
    red = (24*a - g*B)*g*B*C - 24*(a*B + s*C)
    assert sp.expand(e2.subs(sub) - g*red) == 0
    A = C*(g**2*B**2 + 24*s) / (24*B*(g*C - 1))
    assert sp.simplify(red.subs(a, A)) == 0
    assert sp.simplify(24*A - g*B - (g*B**2 + 24*s*C)/(B*(g*C - 1))) == 0
divs = [x for x in range(1, 25) if 24 % x == 0]
def check(s, B_, C_, k_, g_):
    if gcd(B_, C_) != 1 or g_ < 1 or C_ < 1 or g_*C_ < 2: return None
    A_ = Fr(C_*(g_*g_*B_*B_ + 24*s), 24*B_*(g_*C_ - 1))
    if A_.denominator != 1 or A_ <= 0 or 24*A_ - g_*B_ != k_: return None
    return (int(A_), g_*B_, g_*C_, k_*g_*C_)
found = []
for B_ in divs:                                      # 901
    for C_ in range(1, B_):
        for k_ in range(1, 2*B_ + 1):
            num, den = 24*C_ - k_*B_, B_*(B_ - k_*C_)
            if den and num % den == 0 and check(-1, B_, C_, k_, num // den): found.append((901, check(-1, B_, C_, k_, num // den)))
for B_ in divs:                                      # 811
    for k_ in range(1, 2*B_ + 49):
        for g_ in range(1, (k_*k_*B_ + 24*B_ + 24) // (B_*k_) + 1):
            num, den = k_*B_ + g_*B_*B_, g_*B_*k_ - 24
            if den > 0 and num % den == 0 and check(1, B_, num // den, k_, g_): found.append((811, check(1, B_, num // den, k_, g_)))
assert found == [], found
# brute agreement on small values (k = 24a - b forced)
for s in (-1, 1):
    assert not [(A_, b_, c_) for A_ in range(1, 40) for b_ in range(1, 24*A_) for c_ in range(1, 300)
                if (24*A_ - b_)*c_*b_ == 24*(A_*b_ + s*c_)]
print('51/901, 51/811: no solution')
