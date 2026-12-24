# Brute-force gcd splits with coprimality. For each pair (u, w) of the four variables: u = g U, w = g W, gcd(U, W) = 1.
# Then repeatedly: for an equation E and X in {U, W} (Y the other): E mod X (set X = 0) = R; strip the factors of R that
# are powers of Y (coprime to X) and constants c with gcd(c, ...) unknown are kept; if R = +-v (v a variable, v != X),
# then X | v: substitute v = X v' (fresh v' >= 1). Stops when nothing changes (depth <= 4).
# Checks on the result: (1) residues mod M with the coprimality of (U, W) (no prime p | M divides both), all variables
# >= 1 are not used (residues only): no solution mod M => the pair is impossible (sound: every step is exact).
# usage: python gcdbrute.py [pairs...]   (no pairs: div_open_pairs.txt)    prints the derived systems and mod results
#        python gcdbrute.py --gaps SECONDS WORKERS OUT [pairs...]   stage 2: gaps4 on every derived system
import os, sys, itertools
for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(_v, '1')
import numpy as np
import sympy as sp
from survey48 import eqs
A4 = sp.symbols('a b c d'); g, U, W = sp.symbols('g U W')
MODS = [2, 3, 4, 5, 7, 8, 9, 11, 13, 16]

def strip(e, xs):
    "divide e by the largest monomial in the nonzero variables xs (g, U, W, fresh) that divides it, and by its content"
    if e == 0: return e
    P = sp.Poly(e, *sorted(e.free_symbols, key=str)); gens = P.gens
    mins = [min(m[k] for m in P.monoms()) for k in range(len(gens))]
    mono = sp.Mul(*[x**k for x, k in zip(gens, mins) if x in xs])
    e = sp.expand(sp.cancel(e/mono)); c = sp.Poly(e, *gens).content() if e.free_symbols else 1
    return sp.expand(e/c) if c else e
def derive(i, j, u, w):
    E = [sp.expand(e.subs({u: g*U, w: g*W}, simultaneous=True)) for e in eqs(i, j)]
    PS = list(sp.symbols('p0:9')); NZ = {g, U, W, *PS}
    E = [strip(e, NZ) for e in E]
    subs = []; fresh = iter(PS)
    for _ in range(4):
        changed = False
        for X, Y in ((U, W), (W, U)):
            for e in E:
                R = sp.expand(e.subs(X, 0))
                if R == 0: continue
                c, fs = sp.factor_list(R)
                rest = [(f, k) for f, k in fs if f != Y and f != g*0 + Y]
                if abs(c) == 1 and len(rest) == 1 and rest[0][1] == 1 and rest[0][0].is_Symbol and rest[0][0] not in (X, g):
                    v = rest[0][0]; v2 = next(fresh)
                    E = [sp.expand(x.subs(v, X*v2)) for x in E]; subs.append('%s | %s' % (X, v)); changed = True
                    E = [strip(x, NZ) for x in E]
                    break
            if changed: break
        if not changed: break
    E = [x for x in E if x != 0]
    return E, subs

def modcheck(E):
    "smallest M with no solution mod M (U, W not both divisible by a prime p | M), or None"
    vs = sorted(set().union(*[x.free_symbols for x in E]), key=str)
    if len(vs) > 7: return None
    fs = [sp.lambdify(vs, x, 'numpy') for x in E]
    iu, iw = (vs.index(U) if U in vs else None), (vs.index(W) if W in vs else None)
    for M in MODS:
        if M**len(vs) > 3*10**6: continue
        grids = np.meshgrid(*[np.arange(M, dtype=np.int64)]*len(vs), indexing='ij', sparse=False)
        grids = [x.ravel() for x in grids]
        ok = np.ones(grids[0].shape, dtype=bool)
        for f in fs: ok &= (np.asarray(f(*grids)) % M == 0)
        if iu is not None and iw is not None:
            for p in sp.primefactors(M): ok &= ~((grids[iu] % p == 0) & (grids[iw] % p == 0))
        if not ok.any(): return M
    return None

def main():
    if sys.argv[1:2] == ['--gaps']:
        T, Wk, out = float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
        pairs = [tuple(map(int, a.split('/'))) for a in sys.argv[5:]] or [tuple(map(int, l.split())) for l in open('div_open_pairs.txt')]
        return stage2(T, Wk, out, pairs)
    pairs = [tuple(map(int, a.split('/'))) for a in sys.argv[1:]] or [tuple(map(int, l.split())) for l in open('div_open_pairs.txt')]
    for i, j in pairs:
        for u, w in itertools.combinations(A4, 2):
            E, subs = derive(i, j, u, w)
            M = modcheck(E)
            print('%d/%d gcd(%s,%s): %s | %s%s' % (i, j, u, w, ', '.join(subs) or '-', ' ; '.join(map(str, E))[:150],
                  '  ** NO SOLUTION mod %d **' % M if M else ''), flush=True)

# ---- stage 2: gaps4 on each derived system (all variables >= 1; coprimality and denominators dropped: weaker, sound)
def to_state(E):
    import gaps4 as g4
    syms = list(A4) + [g, U, W] + list(sp.symbols('p0:9'))
    env = {str(s): g4.G[k] for k, s in enumerate(syms)}
    fl = [eval(str(sp.expand(e)).replace('^', '**'), {}, env) for e in E]
    nv = 4 + 3 + 9
    return (fl, list(g4.G[:4]), {v: 1 for v in range(nv)}, [], nv, [])

def gaps_job(args):
    import resource, time
    mb = int(os.environ.get('MB', 1500)) << 20; resource.setrlimit(resource.RLIMIT_AS, (mb, mb))
    import gaps4 as g4
    g4.ANY = True
    (i, j), (u, w), T = args
    E, subs = derive(i, j, sp.Symbol(u), sp.Symbol(w))
    st = to_state(E); g4.solve.end = time.time() + T; r = 'open'; log = []
    try:
        for B in range(1, 12):
            log = []; r = g4.solve(st, {i, j}, B, {}, log)
            if r != 'open': break
    except (g4.Out, OverflowError, MemoryError, RecursionError): r = 'open'
    r = r if isinstance(r, str) else r[0]
    return (i, j), (u, w), subs, r, ' ; '.join(log)[:600] if r == 'proved' else ''

def stage2(T, Wk, out, pairs):
    import multiprocessing as mp
    jobs = [(p, (str(u), str(w)), T) for p in pairs for u, w in itertools.combinations(A4, 2)]
    with mp.Pool(Wk, maxtasksperchild=1) as pool, open(out, 'a') as o:
        for p, uw, subs, r, log in pool.imap_unordered(gaps_job, jobs):
            line = '%s | %d %d | gcd(%s,%s) %s | %s' % (r, p[0], p[1], uw[0], uw[1], ', '.join(subs) or '-', log)
            print(line, flush=True); o.write(line + '\n'); o.flush()

if __name__ == '__main__': main()
