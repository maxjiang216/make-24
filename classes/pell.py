# Integer points of conics, exactly.  pell_fund(D, N): fundamental solutions of X^2 - D Y^2 = N (LMM algorithm, Matthews);
# unit(D): fundamental solution of X^2 - D Y^2 = 1;  conic_points(A,B,C,D,E,F, K): integer (u,w) with
# A u^2 + B uw + C w^2 + D u + E w + F = 0, from fundamental solutions times unit powers |k| <= K (all of them when the
# conic is an ellipse or degenerate; for a hyperbola the solutions with |k| <= K, i.e. the smallest ones).
from math import isqrt
from sympy.ntheory import sqrt_mod
from sympy import divisors as sdiv
import flint

def sqfree_divs(N):
    "f > 0 with f^2 | N"
    fs = flint.fmpz(abs(N)).factor(); out = [1]
    for p, e in fs:
        p = int(p); out = [f*p**k for f in out for k in range(e//2 + 1)]
    return out

def unit_py(D):
    """smallest x > 1, y > 0 with x^2 - D y^2 = 1. Scan the continued fraction of sqrt D with small integers until
    Q = 1 (end of a period), then rebuild that convergent once; if its norm is -1, square it."""
    a0 = isqrt(D); P, Q, a = 0, 1, a0; seq = [a0]
    while True:
        P = a*Q - P; Q = (D - P*P)//Q; a = (a0 + P)//Q
        if Q == 1: break
        seq.append(a)
    h0, h1, k0, k1 = 1, seq[0], 0, 1
    for a in seq[1:]: h0, h1, k0, k1 = h1, a*h1 + h0, k1, a*k1 + k0
    n = h1*h1 - D*k1*k1
    if n == 1: return h1, k1
    assert n == -1, n
    return h1*h1 + D*k1*k1, 2*h1*k1

def pell_fund_py(D, N, maxsteps=10**7):
    """fundamental solutions (X, Y), Y >= 0, of X^2 - D Y^2 = N; D > 0 not a square, N != 0 (LMM).
    Pass 1 runs the continued fraction of (z + sqrt D)/|m| with small integers and notes the steps with |Q| = 1
    (only there can the convergent have norm +-|m|); pass 2 rebuilds the convergents once, up to the last such step,
    and checks the norm exactly at those steps and their neighbours."""
    sols = set(); sD = isqrt(D)
    for f in sqfree_divs(N):
        m = N//(f*f); am = abs(m)
        if am == 1: zs = [0]
        else: zs = sorted({z if z <= am//2 else z - am for z in (sqrt_mod(D % am, am, all_roots=True) or [])})
        for z in zs:
            P, Q = z, am; seen = set(); hits = []; aseq = []; i = 0
            while i < maxsteps:
                a = (P + sD)//Q if Q > 0 else -((P + sD)//(-Q)) - 1   # floor((P + sqrt D)/Q), D not a square
                aseq.append(a)
                if abs(Q) == 1: hits.append(i)
                if (P, Q) in seen: break
                seen.add((P, Q))
                P2 = a*Q - P; Q = (D - P2*P2)//Q; P = P2; i += 1
            if not hits: continue
            want = set()
            for h in hits: want |= {h - 1, h, h + 1}
            last = max(want)
            Gm2, Gm1, Bm2, Bm1 = -z, am, 1, 0
            for i in range(min(last + 1, len(aseq))):
                if i in want and Gm1*Gm1 - D*Bm1*Bm1 == m: sols.add((f*abs(Gm1), f*abs(Bm1)))
                a = aseq[i]; Gm2, Gm1, Bm2, Bm1 = Gm1, a*Gm1 + Gm2, Bm1, a*Bm1 + Bm2
    # brute check of small Y as a safety net
    for Y in range(0, 300):
        X2 = N + D*Y*Y
        if X2 >= 0 and isqrt(X2)**2 == X2: sols.add((isqrt(X2), Y))
    return sorted(sols)

# C++ core (pellc.cpp): one persistent process per Python process; falls back to the Python versions above.
import subprocess, os
_pc = None
def _pellc():
    global _pc
    if _pc is None or _pc.poll() is not None:
        exe = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'pellc')
        _pc = subprocess.Popen([exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
    return _pc
_ucache = {}
def unit(D):
    if D in _ucache: return _ucache[D]
    p = _pellc(); p.stdin.write('U %d\n' % D); p.stdin.flush(); r = p.stdout.readline().split()
    if r[0] in ('big', 'error'): u = unit_py(D)
    else: u = (int(r[0]), int(r[1]))
    assert u[0]*u[0] - D*u[1]*u[1] == 1
    if len(_ucache) < 3000 and u[1].bit_length() < 20000: _ucache[D] = u
    return u
# perfect-square filter: exact, rejects ~99% of non-squares without isqrt
_SQ = {m: frozenset(x*x % m for x in range(m)) for m in (64, 63, 65, 11)}
def is_square(n):
    if n < 0: return False
    for m, r in _SQ.items():
        if n % m not in r: return False
    return isqrt(n)**2 == n

from functools import lru_cache
_rcache = {}
def _roots_pp(p, e, Dm):
    "all z mod p^e with z^2 = Dm; cached per prime power only when there are few roots"
    k = (p, e, Dm)
    if k in _rcache: return _rcache[k]
    r = tuple(sqrt_mod(Dm, p**e, all_roots=True) or ())
    if len(r) <= 64 and len(_rcache) < 200000: _rcache[k] = r
    return r

MAXROOTS = 200000
SKIPPED = [0]          # equations skipped because of too many roots (witness search: completeness for that t lost)
def sqrt_roots(D, am):
    "all z mod am with z^2 = D mod am, by CRT from the prime powers of am; None if more than MAXROOTS"
    parts = []; total = 1
    for p, e in flint.fmpz(am).factor():
        p = int(p); q = p**e; r = _roots_pp(p, e, D % q)
        if not r: return []
        parts.append((q, r)); total *= len(r)
        if total > MAXROOTS: return None
    rs, mod = [0], 1
    for q, r in parts:
        inv = pow(mod, -1, q)
        rs = [x + mod*((y - x)*inv % q) for x in rs for y in r]; mod *= q
    return rs

CHUNK = 400
NPARA = int(os.environ.get("NPARA", "3000"))   # parabola: steps per residue class (a sample, not complete)
@lru_cache(maxsize=5000)
def _pell_fund_cached(D, N):
    sols = set(); p = _pellc(); reqs = []
    for f in sqfree_divs(N):
        m = N//(f*f); am = abs(m)
        if am == 1: zs = [0]
        else:
            r = sqrt_roots(D, am)
            if r is None: SKIPPED[0] += 1; continue
            zs = sorted({z if z <= am//2 else z - am for z in r})
        reqs += [(f, m, z) for z in zs]
    for c in range(0, len(reqs), CHUNK):
        part = reqs[c:c + CHUNK]
        p.stdin.write(''.join('F %d %d %d\n' % (D, m, z) for f, m, z in part)); p.stdin.flush()
        big = False
        for f, m, z in part:
            while True:
                r = p.stdout.readline().split()
                if r[0] == 'end': break
                if r[0] == 'big': big = True; break
                X, Y = int(r[0]), int(r[1])
                assert X*X - D*Y*Y == m
                sols.add((f*X, f*Y))
        if big: return tuple(pell_fund_py(D, N))
    for Y in range(0, 300):
        X2 = N + D*Y*Y
        if is_square(X2): sols.add((isqrt(X2), Y))
    return tuple(sorted(sols))

def pell_fund(D, N): return list(_pell_fund_cached(D, N))

def conic_points(A, B, C, D, E, F, K=40, limit=None):
    "integer (u, w) on the conic. 4A*Q: X = 2Au + Bw + D, Y = Dl w + (BD - 2AE): Y^2 - Dl X^2 = Kc"
    pts = set()
    if A == 0 and C == 0:
        if B == 0: return pts
        # (B u + E)(B w + D) = DE - BF
        R = D*E - B*F
        if R == 0: return {'line'}
        for q in sdiv(abs(R)):
            for s in (q, -q):
                if (s - E) % B == 0 and (R//s - D) % B == 0: pts.add(((s - E)//B, (R//s - D)//B))
        return pts
    swap = False
    if A == 0: A, C, D, E, swap = C, A, E, D, True
    Dl = B*B - 4*A*C
    Kc = (B*D - 2*A*E)**2 - Dl*(D*D - 4*A*F)
    def back(X, Y):
        if Dl == 0 or (Y - (B*D - 2*A*E)) % Dl: return None
        w = (Y - (B*D - 2*A*E))//Dl
        if (X - B*w - D) % (2*A): return None
        u = (X - B*w - D)//(2*A)
        return (w, u) if swap else (u, w)
    if Dl < 0:      # ellipse: Y^2 + |Dl| X^2 = Kc, finitely many
        if Kc < 0: return pts
        for X in range(-isqrt(Kc//(-Dl)) - 1, isqrt(Kc//(-Dl)) + 2):
            Y2 = Kc + Dl*X*X
            if Y2 >= 0 and isqrt(Y2)**2 == Y2:
                for Y in {isqrt(Y2), -isqrt(Y2)}:
                    r = back(X, Y)
                    if r: pts.add(r)
        return pts
    if Dl == 0:     # parabola: with X = 2Au + Bw + D, 4A*Q = X^2 - L w - c, L = 2BD - 4AE, c = D^2 - 4AF
        L, c0 = 2*B*D - 4*A*E, D*D - 4*A*F
        if L == 0:  # X^2 = c0: X constant, w free: lines (or nothing)
            return {'line'} if c0 >= 0 and isqrt(c0)**2 == c0 else pts
        # w = (X^2 - c0)/L: X runs over the roots of X^2 = c0 mod |L|; take |n| <= NPARA steps of each class
        rs = [0] if abs(L) == 1 else sqrt_roots(c0 % abs(L), abs(L))
        if rs is None: SKIPPED[0] += 1; return pts
        for r in rs:
            for n in range(-NPARA, NPARA + 1):
                X = r + abs(L)*n; w = (X*X - c0)//L
                if (X - B*w - D) % (2*A) == 0:
                    u = (X - B*w - D)//(2*A); pts.add((w, u) if swap else (u, w))
        return pts
    s = isqrt(Dl)
    if s*s == Dl:   # (Y - sX)(Y + sX) = Kc
        if Kc == 0: return {'line'}
        for q in sdiv(abs(Kc)):
            for g in (q, -q):
                h = Kc//g
                if (g + h) % 2 or (h - g) % (2*s if s else 1): continue
                Y = (g + h)//2; X = (h - g)//(2*s)
                r = back(X, Y)
                if r: pts.add(r)
        return pts
    # hyperbola: Y^2 - Dl X^2 = Kc
    if Kc == 0: return pts
    ux, uy = unit(Dl)
    if uy.bit_length() > 20000: K = min(K, 2)      # huge unit: fundamental solutions and one step only
    for Y0, X0 in pell_fund(Dl, Kc):
        for sy in (1, -1):
            for sx in (1, -1):
                for direction in (1, -1):
                    Y, X = sy*Y0, sx*X0
                    for k in range(K):
                        r = back(X, Y)
                        if r: pts.add(r)
                        if direction == 1: Y, X = Y*ux + Dl*X*uy, Y*uy + X*ux
                        else: Y, X = Y*ux - Dl*X*uy, -Y*uy + X*ux
    return pts
