# Pair 164/746: d/(c-b) + a = 24 and b/d + a/c = 24 have no common solution in positive integers.
# 164: d = (24 - a)(c - b), so t := d/(c - b) = |24 - a| is a positive integer (a = 24 or c = b gives d = 0).
# 746: b c = d (24 c - a).
# Case a < 24 (c > b): a = 24 - t (1 <= t <= 23), c = b + m, d = t m:  b(b + m) = t m (24(b + m) - a).
#   g = gcd(b, m), b = gB, m = gM: g B(B + M) = t M (24 g (B + M) - a); gcd(B(B + M), M) = 1, so M | g, g = M h:
#   h (B + M)(24 t M - B) = t (24 - t).  So B + M | t(24 - t) <= 144: finitely many (t, B + M, h), and then
#   (24t + 1) M = t(24 - t)/(h(B + M)) + (B + M) fixes M.  None works.
# Case a > 24 (c < b): a = 24 + t, b = c + m, d = t m:  c(c + m) = t m (24 c - a).  Same gcd step (g = gcd(c, m) = M h):
#   F := h C (24 t M - C - M) - t(t + 24) = 0.  Drop gcd conditions: h, M >= 1 fixed, positive (C, t), Vieta descent.
#   C' = (24t - 1)M - C = t(t + 24)/(h C) > 0 and t' = 24(h C M - 1) - t = h C(C + M)/t > 0 are again solutions,
#   so a solution with C + t minimal has C <= C' and t <= t': h C^2 <= t(t + 24), t^2 <= h C(C + M).
#   Then 24 h C M t = t^2 + 24 t + h C(C + M) <= 2 h C(C + M) + 24 t, i.e. 12 t (h C M - 1) <= h C(C + M).
#   h C M = 1 makes F = -t^2 - 2 < 0, so h C M >= 2, h C M - 1 >= h C M / 2:  6 t M <= C + M, C >= (6t - 1) M.
#   With h C^2 <= t^2 + 24 t: (6t - 1)^2 <= t^2 + 24 t, 35 t^2 - 36 t + 1 <= 0, t = 1; then C = 5, M = h = 1, F = 65.
# Controls (below): (1) 24 -> T, 5 <= T <= 40: every brute-force solution with a > T (20, for T = 5, 7) descends by the
#   jumps above into the reduced set enumerated with the general-T bounds (T t M <= 4(C + M), h C^2 <= t(t + T));
#   weakening 4 to 3 there makes it fail.  (2) a < T has no brute-force solution for T <= 40, so the a < T enumeration is tested
#   with 24 -> T in 164 and 24 -> U in 746 (T <= 20, U <= T + 2): it contains all 786 brute-force solutions.
import sympy as sp
from math import gcd, isqrt
from survey48 import eqs
a, b, c, d, t, m, h, B, C, M, T, U = sp.symbols('a b c d t m h B C M T U')
e1, e2 = eqs(164, 746)
assert sp.expand(e1 - (a*(c - b) + 24*b - 24*c + d)) == 0 and sp.expand(e2 - (a*d + b*c - 24*c*d)) == 0
def E(T_, U_=None):  # the pair with 24 -> T_ in 164 and 24 -> U_ (default T_) in 746
    U_ = T_ if U_ is None else U_
    return a*(c - b) + T_*b - T_*c + d, a*d + b*c - U_*c*d
f1, f2 = E(T, U)
lo = {a: T - t, c: b + m, d: t*m}
assert sp.expand(f1.subs(lo)) == 0
Glo = h*(B + M)*(U*t*M - B) - t*(T - t)
assert sp.expand(f2.subs(lo).subs({b: M*h*B, m: M*h*M}) + M**2*h*Glo) == 0
f1, f2 = E(T)
hi = {a: T + t, b: c + m, d: t*m}
assert sp.expand(f1.subs(hi)) == 0
F = h*C*(T*t*M - C - M) - t*(t + T)
assert sp.expand(f2.subs(hi).subs({c: M*h*C, m: M*h*M}) + M**2*h*F) == 0
Cp, tp = (T*t - 1)*M - C, T*(h*C*M - 1) - t
assert sp.expand(F.subs(C, Cp) - F) == 0 and sp.expand(F.subs(t, tp) - F) == 0
assert sp.expand(h*C*Cp - t*(t + T) - F) == 0 and sp.expand(t*tp - h*C*(C + M) - F) == 0
assert sp.expand(T*h*C*M*t - (t**2 + T*t + h*C*(C + M)) - F) == 0
assert sp.expand(F.subs({h: 1, C: 1, M: 1}) - (-t**2 - 2)) == 0
assert all(35*t_*t_ - 36*t_ + 1 > 0 for t_ in range(2, 100)) and F.subs({T: 24, t: 1, C: 5, M: 1, h: 1}) == 65

def divisors(n): return [x for x in range(1, n + 1) if n % x == 0]
def case_lo(T_, U_):  # all (a, b, c, d) with a < T_
    out = set()
    for t_ in range(1, T_):
        N = t_*(T_ - t_)
        for s in divisors(N):                       # s = B + M
            for h_ in divisors(N // s):
                q = N // (s*h_)                     # 24 t M - B
                if (q + s) % (U_*t_ + 1): continue
                M_ = (q + s) // (U_*t_ + 1); B_ = s - M_
                if M_ < 1 or B_ < 1 or gcd(B_, M_) != 1: continue
                g = M_*h_; b_ = g*B_; m_ = g*M_
                out.add((T_ - t_, b_, b_ + m_, t_*m_))
    return out
def reduced_hi(T_):  # reduced solutions (h, C, M, t) of F = 0, using only the general-T bounds
    out = set(); t_ = 1
    while (T_*t_ - 4)**2 <= 16*t_*(t_ + T_) or T_*t_ <= 4:
        for C_ in range(1, isqrt(t_*(t_ + T_)) + 1):
            for h_ in range(1, t_*(t_ + T_)//(C_*C_) + 1):
                for M_ in range(1, 4*C_ + 1):
                    if T_*t_*M_ > 4*(C_ + M_): break
                    if h_*C_*(T_*t_*M_ - C_ - M_) == t_*(t_ + T_): out.add((h_, C_, M_, t_))
        t_ += 1
    return out
def descend(T_, h_, C_, M_, t_):
    while True:
        assert h_*C_*(T_*t_*M_ - C_ - M_) == t_*(t_ + T_)
        C2, t2 = (T_*t_ - 1)*M_ - C_, T_*(h_*C_*M_ - 1) - t_
        assert C2 > 0 and t2 > 0
        if C2 < C_: C_ = C2
        elif t2 < t_: t_ = t2
        else: return (h_, C_, M_, t_)
def brute(T_, R, U_=None):  # t, m bounded; quadratic in b (a < T_) or c (a > T_, only for U_ = T_)
    hi_ = U_ is None; U_ = T_ if U_ is None else U_
    sols = set()
    for t_ in range(1, R):
        for m_ in range(1, R):
            P = (U_*t_ - 1)*m_
            if t_ < T_:   # b(b + m) = t m (U(b + m) - (T - t))
                D = P*P + 4*t_*m_*(U_*m_ - T_ + t_); s = isqrt(D) if D >= 0 else -1
                if s*s == D and (P + s) % 2 == 0 and P + s > 0:
                    b_ = (P + s)//2; sols.add((T_ - t_, b_, b_ + m_, t_*m_))
            D = P*P - 4*t_*m_*(t_ + T_)               # c(c+m) = t m (T c - T - t)
            if hi_ and D >= 0:
                s = isqrt(D)
                if s*s == D and (P + s) % 2 == 0:
                    for c_ in {(P + s)//2, (P - s)//2}:
                        if c_ > 0: sols.add((T_ + t_, c_ + m_, c_, t_*m_))
    for s_ in sols:
        f = E(T_, U_); v = dict(zip((a, b, c, d), s_))
        assert all(x.subs(v) == 0 for x in f) and min(s_) > 0
    return sols

# the actual pair
assert case_lo(24, 24) == set() and reduced_hi(24) == set()
assert brute(24, 300) == set()
# positive control
nsol = ncase = 0
for T_ in range(5, 41):
    S = brute(T_, 120); L = case_lo(T_, T_); R = reduced_hi(T_)
    for s_ in S:
        a_, b_, c_, d_ = s_
        if a_ < T_: assert s_ in L, (T_, s_)
        else:
            t_, m_ = a_ - T_, b_ - c_; g = gcd(c_, m_); M_ = m_ // g; h_ = g // M_
            assert g % M_ == 0 and descend(T_, h_, c_ // g, M_, t_) in R, (T_, s_)
        nsol += 1
    for s_ in L: assert all(x.subs(dict(zip((a, b, c, d), s_))) == 0 for x in E(T_))
    ncase += len(L) + len(R)
nlo = 0
for T_ in range(2, 21):
    for U_ in range(1, T_ + 3):
        S = brute(T_, 100, U_); L = case_lo(T_, U_)
        assert S <= L, (T_, U_, S - L)
        for s_ in L: assert all(x.subs(dict(zip((a, b, c, d), s_))) == 0 for x in E(T_, U_))
        nlo += len(S)
assert nsol >= 20 and nlo > 500, (nsol, nlo)
print(f'164/746: no solution (controls: {nsol} brute solutions with a > T, T in 5..40, descend into the reduced set; '
      f'{nlo} with a < T for (T, U) (746 with 24 -> U), T <= 20, all in the a < T enumeration)')
