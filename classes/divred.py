# Divisibility reduction of a division pair (generalizes the hand proofs of 35/690 and 158/534).
# Plan: eliminate v1 (linear in one equation) and then v2 (linear in what is left): v2 = N(x, y)/M(x, y), so M | N
# at every positive integer solution (M*v2 = N; a factor f of M with f = 0 is a separate case, reported).
# For a factor f of M linear in x, f = al(y) x - be(y): al^k N = Nt(y) mod f, Nt = sum_i N_i(y) al^(k-i) be^i (k = deg_x N),
# because (al x)^i - be^i is a multiple of f. So f | Nt(y).
#  JACOBI: al, be constants, Nt = A y^2 + B y + C, Dl = B^2 - 4AC not a square. 4A Nt = (2Ay + B)^2 - Dl, so every odd prime
#    p | n = |f| has (Dl|p) != -1, hence the Jacobi symbol (Dl|n) != -1. If (Dl|n) = -1 for every value n of |f| at
#    x >= 1 (periodic in n with period 4|Dl|: a finite check, plus the finitely many x where f <= 0), the pair is impossible.
#  SLICE: Nt(y) != 0 for y >= 1 gives |f| <= |Nt(y)|: finitely many x per y (divisors), an exact complete solve per y.
# usage: python divred.py [pairs...]    (no pairs: the open pairs of div_status.txt)
#        python divred.py --slices Y [pairs...]   also run the slice solves for y < Y (witness search)
import os
for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(_v, '1')
import sys, itertools
from math import gcd
import sympy as sp
from sympy.functions.combinatorial.numbers import jacobi_symbol
from survey48 import V, eqs
from conwit import fcheck

def plans(i, j):
    "(v1, s1, v2, N, M, x, y): v1 = s1(v2, x, y), v2 = N/M"
    e1, e2 = eqs(i, j); seen = set()
    for E1, E2 in ((e1, e2), (e2, e1)):
        for v1 in V:
            if sp.degree(E1, v1) != 1: continue
            A, B = sp.Poly(E1, v1).all_coeffs(); s1 = sp.cancel(-B/A)
            F = sp.numer(sp.together(E2.subs(v1, s1)))
            if F == 0: continue
            for v2 in V:
                if v2 == v1 or sp.degree(F, v2) != 1: continue
                A2, B2 = sp.Poly(F, v2).all_coeffs(); s2 = sp.cancel(-B2/A2)
                N, M = sp.fraction(s2)
                if M.is_number: continue
                x, y = [z for z in V if z not in (v1, v2)]
                key = (v1, v2, sp.srepr(N), sp.srepr(M))
                if key in seen: continue
                seen.add(key); yield v1, s1, v2, sp.expand(N), sp.expand(M), x, y

def reduce_mod(N, f, x):
    "f = al x - be (al, be free of x): Nt with al^k N = Nt mod f"
    al, be = sp.Poly(f, x).all_coeffs(); be = -be
    P = sp.Poly(N, x); k = P.degree()
    Nt = sum(P.coeff_monomial(x**i)*al**(k - i)*be**i for i in range(k + 1))
    return sp.expand(al), sp.expand(be), sp.expand(Nt)

def jacobi_all(al, be, Dl, xmax_neg=10**6):
    """True if (Dl|n) = -1 for n = |al x - be| at every integer x >= 1 (n = 0: returns None, a case to treat apart).
    Values with al x - be > 0 are periodic mod 4|Dl| in n; enumerate x over one period of n."""
    al, be = int(al), int(be)
    if al < 0: al, be = -al, -be
    if al == 0: return None
    # x with al x - be <= 0: finitely many
    x0 = 1; bad = []
    while al*x0 - be <= 0:
        n = be - al*x0
        if n == 0 or n % 2 == 0 or jacobi_symbol(Dl % n, n) != -1: return False
        x0 += 1
        if x0 > xmax_neg: return False
    P = 4*abs(Dl)
    # n = al x - be for x >= x0; n mod P cycles with period P/gcd(al, P) in x
    per = P//gcd(al, P)
    for x in range(x0, x0 + per):
        n = al*x - be
        if n % 2 == 0: return False
        r = n % P
        if jacobi_symbol(Dl % n, n) != -1: return False
    return True

def analyze(i, j, Y=0):
    out = []; wits = set()
    for v1, s1, v2, N, M, x0, y0 in plans(i, j):
        for f, _ in sp.factor_list(M)[1]:
            if f.is_number: continue
            for x, y in ((x0, y0), (y0, x0)):
                if sp.degree(f, x) != 1 or sp.degree(f, y) > 1 and False: continue
                if not f.free_symbols <= {x, y}: continue
                al, be, Nt = reduce_mod(N, f, x)
                if Nt == 0: continue
                tag = '%s=N/M, f=%s | %s' % (v2, f, sp.factor(Nt))
                if al.is_number and be.is_number and Nt.free_symbols <= {y} and sp.degree(Nt, y) == 2:
                    A, B, C = sp.Poly(Nt, y).all_coeffs(); Dl = int(B*B - 4*A*C)
                    if Dl != 0 and sp.sqrt(abs(Dl))**2 != abs(Dl) or Dl < 0:
                        r = jacobi_all(al, be, Dl)
                        if r: out.append(('JACOBI', tag + ', Dl=%d: (Dl|n) = -1 for all n = |%s|, x >= 1' % (Dl, f)))
                if Nt.free_symbols <= {y} and not Nt.is_number:
                    out.append(('SLICE', tag + '  (finitely many %s per %s)' % (x, y)))
                    if Y: wits |= slice_solve(i, j, v1, s1, v2, N, M, f, x, y, al, be, Nt, Y)
                elif Nt.is_number:
                    out.append(('CONST', tag + '  (f divides a constant: finitely many curves)'))
    return out, wits

def divisors_signed(n):
    n = abs(int(n))
    if n == 0: return []
    ds = sp.divisors(n); return ds + [-d for d in ds]

def slice_solve(i, j, v1, s1, v2, N, M, f, x, y, al, be, Nt, Y):
    "for y = 1..Y-1: f = al x - be divides Nt(y): enumerate divisors, recover x, v2, v1, check exactly"
    wits = set()
    fal, fbe, fNt = (sp.lambdify(y, e, 'sympy') for e in (al, be, Nt))
    for yv in range(1, Y):
        a_, b_, n_ = sp.Integer(fal(yv)), sp.Integer(fbe(yv)), fNt(yv)
        if a_ == 0 or n_ == 0: continue
        for dv in divisors_signed(n_):
            if (dv + b_) % a_: continue
            xv = (dv + b_)//a_
            if xv < 1: continue
            Mv = M.subs({x: xv, y: yv})
            if Mv == 0: continue
            v2v = N.subs({x: xv, y: yv})/Mv
            if not v2v.is_integer or v2v < 1: continue
            v1v = s1.subs({v2: v2v, x: xv, y: yv})
            if not v1v.is_integer or v1v < 1: continue
            A_ = {x: xv, y: yv, v2: v2v, v1: v1v}; vals = tuple(int(A_[z]) for z in V)
            if fcheck(i, j, vals): wits.add(vals)
    return wits

if __name__ == '__main__':
    args = sys.argv[1:]; Y = 0
    if args[:1] == ['--slices']: Y = int(args[1]); args = args[2:]
    pairs = [tuple(map(int, a.split('/'))) for a in args] or \
            [tuple(map(int, l.split('|')[1].split())) for l in open('div_status.txt') if l.startswith('open')]
    for i, j in pairs:
        out, wits = analyze(i, j, Y)
        kinds = sorted({k for k, _ in out})
        print('%d/%d: %s%s' % (i, j, ', '.join('%s %d' % (k, sum(1 for kk, _ in out if kk == k)) for k in kinds) or 'nothing',
                               '  WITNESS %s' % (min(wits, key=max),) if wits else ''), flush=True)
        for k, t in out:
            if k == 'JACOBI': print('   ', k, t, flush=True)
        if os.environ.get('VERBOSE'):
            for k, t in out:
                if k != 'JACOBI': print('   ', k, t)
