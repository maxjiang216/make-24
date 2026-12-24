# conicdec: exact decider for positive integer points on a binary quadratic
#   Q(x, y) = A x^2 + B xy + C y^2 + D x + E y + F = 0      (integer coefficients)
# with x, y >= 1 and an extra congruence condition ok(x mod m, y mod m).  Not a bounded search.
#
#   decide(A, B, C, D, E, F, m=1, ok=None)  -> ('witness', (x, y)) or ('none', info); raises Refuse
#   points(A, B, C, D, E, F, bound, m=1, ok=None) -> sorted list of ALL accepted (x, y) with x, y <= bound (exact,
#                                                     via the same machinery; used for validation)
#
# Method (A != 0; if A = 0 and C != 0 swap x, y).  Disc = B^2 - 4AC, c1 = BD - 2AE,
#   X = 2Ax + By + D,  Y = Disc*y + c1,  N = c1^2 + Disc(4AF - D^2):   4A Disc Q = Disc X^2 - Y^2 + N,
# so (Disc != 0) Q = 0  <=>  Y^2 - Disc X^2 = N.  Conversely (X, Y) gives (x, y) = ((X - By - D)/2A, (Y - c1)/Disc)
# which must be integral; integrality and ok() depend only on (Y, X) mod L = |Disc| * 2|A| * m.
#  * Disc < 0 (ellipse): finitely many (X, Y), enumerated.
#  * Disc > 0 square, N != 0: (Y - dX)(Y + dX) = N, finitely many divisor pairs.  N = 0 (line pair): Refuse.
#  * Disc = 0 (parabola): 4AQ = X^2 - 2 c1 y + 4AF - D^2, so y = (X^2 + 4AF - D^2)/(2 c1), X free; x, y are
#    quadratics in X, congruences periodic in X mod 2|c1| 2|A| m, positivity decided by roots + leading terms.
#    c1 = 0 (parallel lines): Refuse.
#  * Disc > 0 non-square (hyperbola): eps = t + u sqrt(Disc) the fundamental solution of t^2 - Disc u^2 = 1
#    (continued fraction).  Nagell (Intro. to Number Theory, Thm 108/108a): every class of solutions of
#    Y^2 - Disc X^2 = N under multiplication by eps contains one with |X| <= u sqrt(N / (2(t+1))) (N > 0) or
#    |X| <= u sqrt(|N| / (2(t-1))) (N < 0).  All (Y, X) with |X| below the bound (all signs) therefore give
#    representatives r with every solution = r eps^n.  (If the bound is too large to enumerate, PARI
#    qfbsolve(Qfb(1,0,-Disc), N, 3) is used: it returns reps up to SO(Q) = {+-eps^n} for the order Z[sqrt Disc].)
#    Along an orbit s_n = Y_n + X_n sqrt(Disc) = s_0 eps^n and x, y = c_s s + c_0 + c_{-1}/s with coefficients in
#    Q(sqrt Disc) (exact signs).  Outside [rmin, rmax] (the root magnitudes of s*x(s), s*y(s)) the signs of x and y
#    are constant and equal to the tail signs; inside, finitely many n, checked exactly.  A positive tail plus a
#    residue class n mod P (P = period of eps on (Y, X) mod L) that passes integrality/ok gives a witness, found
#    exactly by walking the tail.  Hence the verdict is a decision.
import subprocess
from fractions import Fraction as Fr
from math import isqrt, log
import flint
import mpmath

mpmath.mp.dps = 60


class Refuse(Exception):
    pass


def is_sq(n):
    return n >= 0 and isqrt(n) ** 2 == n


def sgn(v):
    return (v > 0) - (v < 0)


def divisors(n):
    n = abs(n)
    ds = [1]
    for p, e in flint.fmpz(n).factor():
        p = int(p)
        ds = [d * p ** k for d in ds for k in range(e + 1)]
    return ds


def pell1(D):
    "minimal t, u > 0 with t^2 - D u^2 = 1 (D > 0 not a square)"
    a0 = isqrt(D)
    m, d, a = 0, 1, a0
    h0, h1, k0, k1 = 1, a0, 0, 1
    while h1 * h1 - D * k1 * k1 != 1:
        m = d * a - m
        d = (D - m * m) // d
        a = (a0 + m) // d
        h0, h1 = h1, a * h1 + h0
        k0, k1 = k1, a * k1 + k0
    return h1, k1


def qsign(p, q, D):
    "exact sign of p + q sqrt(D), p, q rational, D > 0 non-square"
    sp_, sq_ = sgn(p), sgn(q)
    if sp_ == 0 or sq_ == 0 or sp_ == sq_:
        return sp_ or sq_
    return sp_ if p * p > q * q * D else sq_


def reps_nagell(D, N, t, u, limit):
    if N > 0:
        bound = isqrt(u * u * N // (2 * (t + 1))) + 1
    else:
        bound = isqrt(u * u * (-N) // (2 * (t - 1))) + 1
    if bound > limit:
        return None
    out = set()
    for X in range(bound + 1):
        v = N + D * X * X
        if v >= 0 and is_sq(v):
            Y = isqrt(v)
            for sy in (1, -1):
                for sx in (1, -1):
                    out.add((sy * Y, sx * X))
    return sorted(out)


def reps_pari(D, N):
    gp = f"v = qfbsolve(Qfb(1,0,{-D}), {N}, 3); for(i=1,#v, print(v[i][1], \" \", v[i][2]));"
    res = subprocess.run(['gp', '-q', '-f'], input=gp, capture_output=True, text=True, check=True).stdout.split()
    out = set()
    for i in range(0, len(res), 2):
        Y, X = int(res[i]), int(res[i + 1])
        assert Y * Y - D * X * X == N
        out.add((Y, X))
        out.add((-Y, -X))
    return sorted(out)


class _Ctx:
    "common state after the swap; points are reported in the caller's (x, y) order"

    def __init__(s, A, B, C, D, E, F, m, ok):
        s.swap = False
        if A == 0 and C != 0:
            A, C, D, E, s.swap = C, A, E, D, True
        s.A, s.B, s.C, s.D, s.E, s.F = A, B, C, D, E, F
        s.m = m
        s.ok0 = ok or (lambda xr, yr: True)

    def out(s, x, y):
        return (y, x) if s.swap else (x, y)

    def ok(s, xr, yr):
        return s.ok0(yr, xr) if s.swap else s.ok0(xr, yr)

    def Q(s, x, y):
        return s.A * x * x + s.B * x * y + s.C * y * y + s.D * x + s.E * y + s.F

    def accept(s, x, y):
        "x, y Fractions"
        if x.denominator != 1 or y.denominator != 1:
            return False
        x, y = int(x), int(y)
        return x > 0 and y > 0 and s.ok(x % s.m, y % s.m)


def _xy(c, Y, X):
    y = Fr(Y - c.c1, c.Disc)
    x = Fr(X - c.B * y - c.D, 2 * c.A)
    return x, y


def _poly_pos_ranges(polys):
    "polys: list of Fraction coeff lists [c0, c1, c2] in X. Return (lo, hi, sign_at_-inf, sign_at_+inf) per poly"
    res = []
    for p in polys:
        while len(p) > 1 and p[-1] == 0:
            p = p[:-1]
        roots = []
        if len(p) == 3:
            disc = p[1] ** 2 - 4 * p[2] * p[0]
            if disc >= 0:
                r = mpmath.sqrt(mpmath.mpf(disc.numerator) / disc.denominator)
                for sg in (1, -1):
                    roots.append((-mpmath.mpf(p[1].numerator) / p[1].denominator + sg * r) /
                                 (2 * mpmath.mpf(p[2].numerator) / p[2].denominator))
        elif len(p) == 2:
            roots.append(-mpmath.mpf(p[0].numerator) / p[0].denominator / (mpmath.mpf(p[1].numerator) / p[1].denominator))
        deg = len(p) - 1
        lead = sgn(p[-1])
        res.append((roots, lead * (-1) ** deg, lead))
    return res


def _decide_parabola(c, bound=None):
    A, B, D, c1 = c.A, c.B, c.D, c.c1
    if c1 == 0:
        raise Refuse('parabola degenerates to parallel lines (BD - 2AE = 0)')
    K = 4 * A * c.F - D * D
    # y = (X^2 + K) / (2 c1),  x = (X - B y - D) / (2A)
    ypol = [Fr(K, 2 * c1), Fr(0), Fr(1, 2 * c1)]
    xpol = [(Fr(-D) - B * ypol[0]) / (2 * A), Fr(1, 2 * A), -B * ypol[2] / (2 * A)]
    L = 2 * abs(c1) * 2 * abs(A) * c.m
    found = []

    def test(X):
        y = Fr(X * X + K, 2 * c1)
        x = Fr(X - B * y - D, 2 * A)
        if c.accept(x, y):
            assert c.Q(x, y) == 0
            return (int(x), int(y))
        return None

    if bound is not None:
        Xm = 2 * abs(A) * bound + abs(B) * bound + abs(D) + 1
        return [p for X in range(-Xm, Xm + 1) for p in [test(X)] if p and max(p) <= bound]
    info = _poly_pos_ranges([xpol, ypol])
    allroots = [r for (rs, _, _) in info for r in rs]
    lo = int(mpmath.floor(min(allroots))) - 2 if allroots else 0
    hi = int(mpmath.ceil(max(allroots))) + 2 if allroots else 0
    for X in range(lo, hi + 1):
        p = test(X)
        if p:
            return ('witness', c.out(*p))
    for direction, idx in ((1, 2), (-1, 1)):
        if all(inf[idx] > 0 for inf in info):
            start = hi + 1 if direction == 1 else lo - 1
            for j in range(L):
                p = test(start + direction * j)
                if p:
                    return ('witness', c.out(*p))
    return ('none', 'parabola')


def _orbit_order(Disc, t, u, L, limit=10 ** 7):
    "order of the matrix of eps on (Y, X) mod L"
    if L == 1:
        return 1
    a, b, cc, d = t % L, (Disc * u) % L, u % L, t % L   # Y' = tY + Disc u X, X' = uY + tX
    pa, pb, pc, pd = a, b, cc, d
    n = 1
    while (pa, pb, pc, pd) != (1 % L, 0, 0, 1 % L):
        pa, pb, pc, pd = (pa * a + pb * cc) % L, (pa * b + pb * d) % L, (pc * a + pd * cc) % L, (pc * b + pd * d) % L
        n += 1
        if n > limit:
            raise Refuse(f'unit period mod {L} exceeds {limit}')
    return n


def _cong_ok_mod(c, Yr, Xr):
    "integrality + ok from (Y, X) mod L"
    Disc, A, m = c.Disc, c.A, c.m
    M2 = 2 * abs(A) * m
    if (Yr - c.c1) % abs(Disc):
        return False
    y = ((Yr - c.c1) // Disc) % M2
    num = (Xr - c.B * y - c.D) % M2
    if num % (2 * abs(A)):
        return False
    x = (num // (2 * A)) % m
    return c.ok(x, y % m)


def _decide_hyperbola(c, method='auto', bound=None, nagell_limit=2 * 10 ** 6):
    Disc, N = c.Disc, c.N
    t, u = pell1(Disc)
    if N == 0:
        reps = [(0, 0)]
    else:
        reps = None
        if method in ('auto', 'nagell'):
            reps = reps_nagell(Disc, N, t, u, nagell_limit if method == 'auto' else 10 ** 12)
        if reps is None:
            reps = reps_pari(Disc, N)
    c.reps = reps
    L = abs(Disc) * 2 * abs(c.A) * c.m
    P = _orbit_order(Disc, t, u, L) if bound is None else None
    sq = mpmath.sqrt(Disc)
    leps = mpmath.log(t + u * sq)
    A, B, D, c1 = c.A, c.B, c.D, c.c1
    # coefficients (p, q) meaning p + q sqrt(Disc), for x and y in the basis s, 1, 1/s
    ycf = [(Fr(1, 2 * Disc), Fr(0)), (Fr(-c1, Disc), Fr(0)), (Fr(N, 2 * Disc), Fr(0))]
    xcf = [((Fr(0) - B * ycf[0][0]) / (2 * A), Fr(1, 2 * Disc) / (2 * A)),
           ((Fr(-D) - B * ycf[1][0]) / (2 * A), Fr(0)),
           ((Fr(0) - B * ycf[2][0]) / (2 * A), Fr(-N, 2 * Disc) / (2 * A))]
    val = lambda pq: mpmath.mpf(pq[0].numerator) / pq[0].denominator + mpmath.mpf(pq[1].numerator) / pq[1].denominator * sq
    sig = lambda pq: qsign(pq[0], pq[1], Disc)

    def tails_and_roots(cf, sigma):
        # q(s) = c_s s^2 + c_0 s + c_{-1}; value(s) = q(s)/s
        q = [cf[2], cf[1], cf[0]]  # ascending powers of s
        sg = [sig(v) for v in q]
        nz = [i for i in range(3) if sg[i]]
        if not nz:
            return [], 0, 0
        hi_i, lo_i = nz[-1], nz[0]
        tail_inf = sg[hi_i] * sigma ** (hi_i + 1)
        tail_0 = sg[lo_i] * sigma ** (lo_i + 1)
        vals = [val(v) if sg[i] else mpmath.mpf(0) for i, v in enumerate(q)]
        roots = []
        if hi_i == 2:
            dsc = vals[1] ** 2 - 4 * vals[2] * vals[0]
            if dsc >= 0:
                roots += [(-vals[1] + e * mpmath.sqrt(dsc)) / (2 * vals[2]) for e in (1, -1)]
        elif hi_i == 1:
            roots.append(-vals[0] / vals[1])
        roots = [abs(r) for r in roots if r != 0]
        return roots, tail_inf, tail_0

    def point(Y, X):
        x, y = _xy(c, Y, X)
        if c.accept(x, y):
            assert c.Q(x, y) == 0
            return (int(x), int(y))
        return None

    def walk(Y0, X0, n):
        "exact r * eps^n"
        Y, X = Y0, X0
        if n >= 0:
            for _ in range(n):
                Y, X = t * Y + Disc * u * X, u * Y + t * X
        else:
            for _ in range(-n):
                Y, X = t * Y - Disc * u * X, -u * Y + t * X
        return Y, X

    found = set()
    for (Y0, X0) in reps:
        if N == 0:
            p = point(0, 0)
            if p and (bound is None or max(p) <= bound):
                if bound is None:
                    return ('witness', c.out(*p))
                found.add(c.out(*p))
            continue
        s0 = Y0 + X0 * sq
        sigma = 1 if s0 > 0 else -1
        ls0 = mpmath.log(abs(s0))
        if bound is not None:
            Kx = 2 * abs(A) * bound + abs(B) * bound + abs(D)
            Ky = abs(Disc) * bound + abs(c1)
            smax = Ky + Kx * sq + 1
            smin = abs(N) / smax
            nlo = int(mpmath.floor((mpmath.log(smin) - ls0) / leps)) - 1
            nhi = int(mpmath.ceil((mpmath.log(smax) - ls0) / leps)) + 1
            Y, X = walk(Y0, X0, nlo)
            for n in range(nlo, nhi + 1):
                p = point(Y, X)
                if p and max(p) <= bound:
                    found.add(c.out(*p))
                Y, X = t * Y + Disc * u * X, u * Y + t * X
            continue
        # congruence pattern along the orbit
        Yr, Xr = Y0 % L, X0 % L
        good = []
        for j in range(P):
            if _cong_ok_mod(c, Yr, Xr):
                good.append(j)
            Yr, Xr = (t * Yr + Disc * u * Xr) % L, (u * Yr + t * Xr) % L
        assert (Yr, Xr) == (Y0 % L, X0 % L)
        if not good:
            continue
        rx, txi, tx0 = tails_and_roots(xcf, sigma)
        ry, tyi, ty0 = tails_and_roots(ycf, sigma)
        roots = rx + ry
        rmax = max(roots + [abs(s0)]) * mpmath.mpf('1.001') + 1
        rmin = min(roots + [abs(s0)]) / mpmath.mpf('1.001')
        nlo = int(mpmath.floor((mpmath.log(rmin) - ls0) / leps)) - 2
        nhi = int(mpmath.ceil((mpmath.log(rmax) - ls0) / leps)) + 2
        Y, X = walk(Y0, X0, nlo)
        for n in range(nlo, nhi + 1):
            if n % P in good:
                p = point(Y, X)
                if p:
                    return ('witness', c.out(*p))
            Y, X = t * Y + Disc * u * X, u * Y + t * X
        for direction, tx, ty in ((1, txi, tyi), (-1, tx0, ty0)):
            if tx > 0 and ty > 0:
                n = nhi + 1 if direction == 1 else nlo - 1
                while n % P not in good:
                    n += direction
                p = point(*walk(Y0, X0, n))
                assert p, 'positive tail with good residue must give a point'
                return ('witness', c.out(*p))
    if bound is not None:
        return sorted(found)
    return ('none', f'hyperbola Disc={Disc} N={N} eps=({t},{u}) reps={len(reps)} period={P}')


def _setup(A, B, C, D, E, F, m, ok):
    c = _Ctx(A, B, C, D, E, F, m, ok)
    if c.A == 0:  # then C == 0 too
        if c.B == 0:
            raise Refuse('not a conic (no quadratic part)')
        c.kind = 'xy'
        return c
    c.Disc = c.B * c.B - 4 * c.A * c.C
    c.c1 = c.B * c.D - 2 * c.A * c.E
    c.N = c.c1 * c.c1 + c.Disc * (4 * c.A * c.F - c.D * c.D)
    if c.Disc < 0:
        c.kind = 'ellipse'
    elif c.Disc == 0:
        c.kind = 'parabola'
    elif is_sq(c.Disc):
        c.kind = 'split'
    else:
        c.kind = 'hyperbola'
    return c


def _finite_points(c):
    "all accepted points for the finite kinds"
    pts = set()
    if c.kind == 'xy':
        # (Bx + E)(By + D) = DE - BF
        R = c.D * c.E - c.B * c.F
        if R == 0:
            raise Refuse('B xy + Dx + Ey + F factors into lines')
        for d in divisors(R):
            for d1 in (d, -d):
                d2 = R // d1
                x, y = Fr(d1 - c.E, c.B), Fr(d2 - c.D, c.B)
                if c.accept(x, y):
                    assert c.Q(x, y) == 0
                    pts.add(c.out(int(x), int(y)))
        return pts
    if c.kind == 'ellipse':
        Dn = -c.Disc
        if c.N < 0:
            return pts
        Xm = isqrt(c.N // Dn)
        if Xm > 10 ** 7:
            raise Refuse('ellipse too large to enumerate')
        for X in range(-Xm, Xm + 1):
            v = c.N - Dn * X * X
            if v >= 0 and is_sq(v):
                for Y in {isqrt(v), -isqrt(v)}:
                    x, y = _xy(c, Y, X)
                    if c.accept(x, y):
                        assert c.Q(x, y) == 0
                        pts.add(c.out(int(x), int(y)))
        return pts
    if c.kind == 'split':
        dl = isqrt(c.Disc)
        if c.N == 0:
            raise Refuse('square discriminant with N = 0: pair of lines')
        for d in divisors(c.N):
            for d1 in (d, -d):   # d1 = Y - dl X, d2 = Y + dl X
                d2 = c.N // d1
                if (d1 + d2) % 2 or (d2 - d1) % (2 * dl):
                    continue
                Y, X = (d1 + d2) // 2, (d2 - d1) // (2 * dl)
                x, y = _xy(c, Y, X)
                if c.accept(x, y):
                    assert c.Q(x, y) == 0
                    pts.add(c.out(int(x), int(y)))
        return pts
    raise AssertionError


def decide(A, B, C, D, E, F, m=1, ok=None, method='auto'):
    c = _setup(A, B, C, D, E, F, m, ok)
    if c.kind in ('xy', 'ellipse', 'split'):
        pts = sorted(_finite_points(c))
        return ('witness', pts[0]) if pts else ('none', c.kind)
    if c.kind == 'parabola':
        return _decide_parabola(c)
    return _decide_hyperbola(c, method)


def points(A, B, C, D, E, F, bound, m=1, ok=None, method='auto'):
    c = _setup(A, B, C, D, E, F, m, ok)
    if c.kind in ('xy', 'ellipse', 'split'):
        return sorted(p for p in _finite_points(c) if max(p) <= bound)
    if c.kind == 'parabola':
        return sorted(c.out(*p) for p in _decide_parabola(c, bound=bound))
    return _decide_hyperbola(c, method, bound=bound)


if __name__ == '__main__':
    import sys
    args = list(map(int, sys.argv[1:7]))
    m = int(sys.argv[7]) if len(sys.argv) > 7 else 1
    print(decide(*args, m=m))
