# Monte Carlo for "never alone" (evidence, not proof). For each solvable set S (status 2 lines), collect many
# witnesses exactly: fix one number t over a range, solve the rest exactly from the lex Groebner basis
# (fastsys.Basis, exact integer roots; a variable left free is sampled over 12 values), evaluate all 266
# division-free formulas at each witness, and report
#  - witnesses whose whole division-free set is exactly S (=> a NEW class, to be verified)
#  - extras common to all witnesses (guessed rule S => h), else a greedy hitting set (guessed S => h1 v h2 ..)
# usage: python mcwit.py IN OUT TMAX workers [CAP]
import sys
from multiprocessing import Pool
from sympy import symbols, groebner, sympify
from fastsys import Basis, common_int_roots
a, b, c, d = symbols('a b c d'); GEN = (a, b, c, d); LO = [1, 601, 601, 601]
nm = [l.split()[0] for l in open('f.txt').read().split('\n')[1:1171]]
ND = [k for k, f in enumerate(nm) if '/' not in f]; CODE = {k: compile(nm[k], 'f', 'eval') for k in ND}
TMAX = int(sys.argv[3]); CAP = int(sys.argv[5]) if len(sys.argv) > 5 else 3000
def solve_rest(Bs, fixed, order, Sx, out):
    if len(out) >= CAP: return
    if not order:
        v = {VN[i]: fixed[i] for i in range(4)}
        if all(eval(CODE[k], {}, v) == 24 for k in Sx): out.append(v)
        return
    z = order[-1]
    cand = common_int_roots(Bs.univariate(fixed, z))
    if cand is None: cand = range(LO[z], LO[z] + 12)          # free: sample
    for t in cand:
        if t >= LO[z]:
            f2 = dict(fixed); f2[z] = t; solve_rest(Bs, f2, order[:-1], Sx, out)
VN = 'abcd'
def run(Sx):
    eqs = [sympify(nm[k]) - 24 for k in Sx]; W = []
    for X in range(4):
        oth = [i for i in range(4) if i != X]
        Bs = Basis(groebner(eqs, *[GEN[i] for i in oth], GEN[X], order='lex'), GEN)
        for t in range(LO[X], max(TMAX, LO[X] + TMAX // 2) + 1):
            if len(W) >= CAP: break
            solve_rest(Bs, {X: t}, oth, Sx, W)
    seen = set(); rows = []
    for v in W:
        key = tuple(v[k] for k in VN)
        if key in seen: continue
        seen.add(key); rows.append((key, frozenset(k for k in ND if eval(CODE[k], {}, v) == 24)))
    s = set(Sx); alone = [k for k, r in rows if r == s]
    ex = [r - s for k, r in rows]
    common = set.intersection(*map(set, ex)) if ex else set()
    hit = []
    if ex and not common:
        rem = list(ex)
        while rem:
            cnt = {}
            for e in rem:
                for h in e: cnt[h] = cnt.get(h, 0) + 1
            h = max(cnt, key=cnt.get); hit.append(h); rem = [e for e in rem if h not in e]
    return (Sx, len(rows), alone[:3], sorted(common), hit)
if __name__ == '__main__':
    L = [[int(x) for x in l.split('@')[0].split()[1:]] for l in open(sys.argv[1]) if l.startswith('2')]
    with Pool(int(sys.argv[4])) as P, open(sys.argv[2], 'w') as o:
        for Sx, n, al, cm, hit in P.imap_unordered(run, L):
            o.write('%s | witnesses %d | alone %s | common %s | cover %s\n' % (' '.join(map(str, Sx)), n, al, cm, hit)); o.flush()
