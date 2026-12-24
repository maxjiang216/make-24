# Conic test for open division pairs. Eliminate v (linear in one equation); fix one of the three remaining variables, t;
# if what is left is a conic Q(u,w) = 0, then for each t:
#   - degenerate (u w only, or discriminant a square): it factors, integer points come from divisors: solved exactly
#   - otherwise, Y^2 - Delta X^2 = K (completing squares): rational points exist iff the Hilbert symbols (Delta,K)_p are
#     all 1 (Hasse-Minkowski). If some symbol is -1 there is no rational, hence no integer, solution for this t.
# Reports per plan: how many t in [1,T) are obstructed / degenerate / rationally solvable; first unobstructed t.
# usage: python conics.py T [pairs...]
import sys
import sympy as sp
import flint
from survey48 import nm, V, eqs, elim

def fac(n):
    return {int(p): e for p, e in flint.fmpz(abs(n)).factor()} if n not in (0, 1, -1) else {}

def is_sq(n): return n >= 0 and flint.fmpz(n).isqrt()**2 == n

def hilbert(a, b, p):
    "Hilbert symbol (a,b)_p for nonzero integers, p prime or -1 (= infinity)"
    if p == -1: return -1 if a < 0 and b < 0 else 1
    def split(x):
        e = 0
        while x % p == 0: x //= p; e += 1
        return e, x
    al, u = split(a); be, v = split(b)
    if p != 2:
        leg = lambda z: 1 if pow(z % p, (p-1)//2, p) == 1 else -1
        s = (-1)**(al*be*((p-1)//2)) * leg(u)**be * leg(v)**al
        return s
    eps = lambda z: ((z - 1)//2) % 2
    om = lambda z: ((z*z - 1)//8) % 2
    return (-1)**((eps(u)*eps(v) + al*om(v) + be*om(u)) % 2)

def obstructed(D, K):
    "does Y^2 - D X^2 = K have no rational solution? (D, K nonzero, D not a square)"
    ps = set(fac(D)) | set(fac(K)) | {2}
    for p in list(ps) + [-1]:
        if hilbert(D, K, p) == -1: return True
    return False

def conic_plans(i, j):
    e1, e2 = eqs(i, j)
    for v, s, Fx in elim(e1, e2):
        for t in V:
            if t == v or Fx.has(t) is False: continue
            uw = [y for y in V if y not in (v, t)]
            P = sp.Poly(Fx, *uw)
            if P.total_degree() <= 2 and P.total_degree() >= 1: yield v, s, Fx, t, uw

def classify(Fx, t, uw, tv):
    u, w = uw
    Q = sp.Poly(Fx.subs(t, tv), u, w)
    g = lambda m: int(Q.coeff_monomial(m))
    A, B, C, D, E, F0 = g(u**2), g(u*w), g(w**2), g(u), g(w), g(1)
    if A == 0 and C == 0: return 'degenerate'
    if A == 0: A, C, D, E = C, A, E, D           # swap so that A != 0
    Dl = B*B - 4*A*C
    if Dl == 0 or is_sq(Dl): return 'degenerate'
    K = (B*D - 2*A*E)**2 - Dl*(D*D - 4*A*F0)
    if K == 0: return 'degenerate'
    return 'obstructed' if obstructed(Dl, K) else 'rational'

if __name__ == '__main__':
    T = int(sys.argv[1])
    pairs = [tuple(map(int, a.split('/'))) for a in sys.argv[2:]] or \
            [tuple(map(int, l.split('|')[1].split())) for l in open('div_status.txt') if l.startswith('open')]
    for i, j in pairs:
        res = []
        for v, s, Fx, t, uw in conic_plans(i, j):
            cnt = {'degenerate': 0, 'obstructed': 0, 'rational': 0}; first = None
            for tv in range(1, T):
                k = classify(Fx, t, uw, tv); cnt[k] += 1
                if k == 'rational' and first is None: first = tv
            res.append((cnt['obstructed'], v, t, cnt, first))
        if not res: print('%d/%d: no conic plan' % (i, j), flush=True); continue
        res.sort(key=lambda r: -r[0])
        print('%d/%d:' % (i, j), '; '.join('%s elim, t=%s: %s first rational t=%s' % (r[1], r[2], r[3], r[4]) for r in res[:3]),
              flush=True)
