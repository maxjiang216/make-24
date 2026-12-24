# 183/730: (d - c/b)/a = 24 and d/b + c/a = 24, i.e.  -24ab + bd - c = 0  and  -24ab + ad + bc = 0.
# (1) c = b(d - 24a), so k := c/b = d - 24a is a positive integer (c, b > 0), d = k + 24a, c = kb.
# (2) then becomes  Q_k(a, b) := 24a^2 - 24ab + k b^2 + k a = 0  =  24(a - b/2)^2 + (k - 6) b^2 + k a,  so k <= 5.
# For k = 1..5 complete the square (Disc = 576 - 96k in {480, 384, 288, 192, 96}, never a square):
#   X = 48a - 24b + k,  Y = Disc*b - 24k,  N = 96k^3:   96 Disc Q_k = Disc X^2 - Y^2 + N,  so  Y^2 - Disc X^2 = N.
# Positive solution => b >= 2 (b = 1 gives 24a(a - 1) + k(a + 1) > 0) => Y >= 2 Disc - 24k = 1152 - 216k > 0.
# eps = t + u sqrt(Disc), t^2 - Disc u^2 = 1, t, u > 0. Sign of s = Y + X sqrt(Disc) is sign(Y) (|Y| > |X| sqrt Disc
# as N > 0) and multiplication by eps keeps it. Nagell (Intro. Number Theory, Thm 108; the proof works for any
# eps > 1 of norm 1): every solution with s > 0 is r eps^n, n in Z, with r = Y0 + X0 sqrt(Disc), Y0 > 0,
# |X0| <= u sqrt(N / (2(t + 1)))  (pick n with s' = s eps^n in [sqrt(N/eps), sqrt(N eps)); then N/s' is in the same
# range, Y0 = (s' + N/s')/2 > 0 and |X0| = |s' - N/s'|/(2 sqrt Disc) <= sqrt(N(t-1)/(2 Disc))).  Integrality of (a, b) is: Y = -24k mod Disc and X + 24b - k = 0 mod 48, which
# depends only on (Y, X) mod L = 48 Disc, and (Y, X) mod L is purely periodic in n (eps invertible mod L).
# Checked: for every k and every rep r with Y0 > 0, no n mod period gives integral (a, b).  So no integer point of
# Q_k has Y > 0, hence no positive solution: 183/730 is impossible.
# Cross-checks: eps agrees with PARI quadunit(4 Disc) (fundamental norm-1 unit of Z[sqrt Disc]); the reps from PARI
# qfbsolve(Qfb(1,0,-Disc), N, 3) (classes for the order Z[sqrt Disc]) give the same verdict; brute force: every
# integer point of Q_k with |b| <= 20000 has Y < 0 (and there are some, e.g. (0, 0)).
# Control (same code, 24 -> T): for 6 <= T <= 60, 1 <= k < T/4, Disc = T^2 - 4Tk non-square, the orbit test finds an
#   integer point with Y > 0 exactly when one exists: 'yes' cases produce an explicit verified point by walking the
#   orbit; 'no' cases have none with |b| <= 3000.
import subprocess
from math import isqrt
import sympy as sp
from survey48 import eqs

a, b, c, d, kk, T_ = sp.symbols('a b c d k T')
e1, e2 = eqs(183, 730)
assert sp.expand(e1 - (-24*a*b + b*d - c)) == 0 and sp.expand(e2 - (-24*a*b + a*d + b*c)) == 0
sub = {c: kk*b, d: kk + 24*a}
assert sp.expand(e1.subs(sub)) == 0
Qs = T_*a**2 - T_*a*b + kk*b**2 + kk*a                       # Q_k with 24 -> T
assert sp.expand(e2.subs(sub) - Qs.subs(T_, 24)) == 0
assert sp.expand(Qs.subs(T_, 24) - (24*(a - b/2)**2 + (kk - 6)*b**2 + kk*a)) == 0
Ds = T_**2 - 4*T_*kk
assert sp.expand(4*T_*Ds*Qs - (Ds*(2*T_*a - T_*b + kk)**2 - (Ds*b - T_*kk)**2 + 4*T_*kk**3)) == 0
# for b = 1: 24a^2 - 24a + k + ka = 24a(a-1) + k(a+1)
assert sp.expand(Qs.subs({T_: 24, b: 1}) - (24*a*(a - 1) + kk*(a + 1))) == 0


def pell1(D):
    a0 = isqrt(D); m, q, a_ = 0, 1, a0; h0, h1, k0, k1 = 1, a0, 0, 1
    while h1*h1 - D*k1*k1 != 1:
        m = q*a_ - m; q = (D - m*m)//q; a_ = (a0 + m)//q
        h0, h1, k0, k1 = h1, a_*h1 + h0, k1, a_*k1 + k0
    return h1, k1


def nagell_reps(D, N, t, u):
    "solutions (Y0 > 0, X0) of Y^2 - D X^2 = N (N > 0) with |X0| <= u sqrt(N/(2(t+1)))"
    out = []
    for X in range(isqrt(u*u*N // (2*(t + 1))) + 2):
        v = N + D*X*X
        if isqrt(v)**2 == v:
            out += [(isqrt(v), X), (isqrt(v), -X)]
    return sorted(set(out))


def orbit_hits(T, k, D, t, u, reps):
    "reps r (Y0 > 0) and residues n mod period where r eps^n gives integral (a, b)"
    L = 2*T*D
    hits = []
    for (Y0, X0) in reps:
        Y, X, n = Y0 % L, X0 % L, 0
        while True:
            if (Y + T*k) % D == 0 and (X + T*((Y + T*k)//D) - k) % (2*T) == 0:
                hits.append((Y0, X0, n))
            Y, X, n = (t*Y + D*u*X) % L, (u*Y + t*X) % L, n + 1
            if (Y, X) == (Y0 % L, X0 % L):
                break
    return hits


def ab(T, k, D, Y, X):
    bb, r1 = divmod(Y + T*k, D)
    aa, r2 = divmod(X + T*bb - k, 2*T)
    return (aa, bb) if r1 == r2 == 0 else None


def walk(T, k, D, t, u, Y0, X0, n):
    Y, X = Y0, X0
    for _ in range(n):
        Y, X = t*Y + D*u*X, u*Y + t*X
    return Y, X


gp_out = {}
pari = "".join(f"D={576 - 96*k}; e=quadunit(4*D); print(real(e),\" \",imag(e)); v=qfbsolve(Qfb(1,0,-D),{96*k**3},3);"
               f"print(#v); for(i=1,#v,print(v[i][1],\" \",v[i][2]));" for k in range(1, 6))
res = subprocess.run(['gp', '-q', '-f'], input=pari, capture_output=True, text=True, check=True).stdout.split()
pos = 0
for k in range(1, 6):
    D, N = 576 - 96*k, 96*k**3
    assert isqrt(D)**2 != D
    t, u = pell1(D)
    assert t*t - D*u*u == 1 and (int(res[pos]), int(res[pos + 1])) == (t, u), (k, res[pos:pos+2])
    cnt = int(res[pos + 2]); pv = [(int(res[pos + 3 + 2*i]), int(res[pos + 4 + 2*i])) for i in range(cnt)]
    pos += 3 + 2*cnt
    assert all(Y*Y - D*X*X == N for Y, X in pv)
    pv = sorted({(Y, X) if Y > 0 else (-Y, -X) for Y, X in pv})   # +-r: keep the one with s > 0
    reps = nagell_reps(D, N, t, u)
    assert reps and all(Y*Y - D*X*X == N for Y, X in reps)
    assert orbit_hits(24, k, D, t, u, reps) == [] and orbit_hits(24, k, D, t, u, pv) == [], k
    # brute: every integer point with |b| <= 20000 has Y < 0
    pts = []
    for bb in range(-20000, 20001):
        disc = (24*bb - k)**2 - 96*k*bb*bb
        if disc >= 0 and isqrt(disc)**2 == disc:
            for num in {24*bb - k + isqrt(disc), 24*bb - k - isqrt(disc)}:
                if num % 48 == 0:
                    pts.append((num // 48, bb))
    assert (0, 0) in pts and all(D*bb - 24*k < 0 for _, bb in pts), (k, pts)
    assert all(24*x*x - 24*x*y + k*y*y + k*x == 0 for x, y in pts)

# control: 24 -> T
yes = no = 0
for T in range(6, 61):
    for k in range(1, (T + 3)//4):
        D, N = T*T - 4*T*k, 4*T*k**3
        if D <= 0 or isqrt(D)**2 == D:
            continue
        t, u = pell1(D)
        if t > 10**12:
            continue
        hits = orbit_hits(T, k, D, t, u, nagell_reps(D, N, t, u))
        if hits:
            Y0, X0, n = hits[0]
            Y, X = walk(T, k, D, t, u, Y0, X0, n)
            p = ab(T, k, D, Y, X)
            assert p and Y > 0 and T*p[0]**2 - T*p[0]*p[1] + k*p[1]**2 + k*p[0] == 0, (T, k)
            yes += 1
        else:
            for bb in range(-3000, 3001):
                if D*bb - T*k <= 0:
                    continue
                disc = (T*bb - k)**2 - 4*T*k*bb*bb
                if disc >= 0 and isqrt(disc)**2 == disc:
                    assert all(num % (2*T) for num in (T*bb - k + isqrt(disc), T*bb - k - isqrt(disc))), (T, k, bb)
            no += 1
assert yes > 0 and no > 0
print(f'183/730: no solution (Pell orbits for k = 1..5 never integral on the positive branch; control {yes} yes / {no} no)')
