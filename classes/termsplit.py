# Formula-level moves in front of gaps4 (any-division mode, all bounds 1: a proof settles the whole pair).
#  GCD  : a formula p/q + r/s or p/q - r/s (p, q, r, s the four variables) = 24. g = gcd(q, s), q = gQ, s = gS:
#         p S +- r Q = 24 g Q S, gcd(Q, S) = 1, so Q | p, S | r: p = Q al, r = S be, and al +- be = 24 g.
#         Start state: the other formula in (g, Q, S, al, be) plus al +- be - 24 g = 0 (coprimality is not kept: sound).
#  BOUND: a formula T1 + T2 (both positive: no '-' inside) = 24: 0 < T1 < 24, so k = floor(T1) in 0..23 and
#         k*Q1 <= P1 <= (k+1)*Q1 - 1 for T1 = P1/Q1 (Q1 > 0). 24 start states with these side conditions.
# usage: python termsplit.py SECONDS WORKERS OUT [pairs...]     (no pairs: div_open_pairs.txt)
import os, sys, ast, time, multiprocessing as mp
for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(_v, '1')
import gaps4 as g4
g4.ANY = True
G = g4.G; nm = g4.nm
VAR = {'a': 0, 'b': 1, 'c': 2, 'd': 3}

def tree(k): return ast.parse(nm[k], mode='eval').body
def ev(t, env):
    if isinstance(t, ast.Name): return env[t.id]
    a, b = ev(t.left, env), ev(t.right, env)
    return {ast.Add: lambda: a + b, ast.Sub: lambda: a - b, ast.Mult: lambda: a*b}[type(t.op)]() if not isinstance(t.op, ast.Div) else None
def frac(t, env):
    "numerator, denominator polynomials of the subtree (denominators kept, not cancelled)"
    if isinstance(t, ast.Name): return env[t.id], g4.ONE
    (p1, q1), (p2, q2) = frac(t.left, env), frac(t.right, env)
    op = type(t.op)
    if op is ast.Add: return p1*q2 + p2*q1, q1*q2
    if op is ast.Sub: return p1*q2 - p2*q1, q1*q2
    if op is ast.Mult: return p1*p2, q1*q2
    return p1*q2, q1*p2
def positive(t): return isinstance(t, ast.Name) or (not isinstance(t.op, ast.Sub) and positive(t.left) and positive(t.right))
def ratio(t):
    return isinstance(t, ast.BinOp) and isinstance(t.op, ast.Div) and isinstance(t.left, ast.Name) and isinstance(t.right, ast.Name)


import sympy as sp
SY = sp.symbols('a b c d'); RS = sp.Symbol('r_')
LS = [1, 2, 3, 4, 6, 8, 12, 24, 48, 72, 144, 288, 576]
def to_flint(expr, env):
    return eval(str(sp.expand(expr)).replace('^', '**'), {}, env)
def intratios(f):
    """ratio subterms u/w (u, w variables) of formula f whose value R, solved from f = 24, has L*R in Z[a,b,c,d] for some
    L | 576: then m = L*u/w is a positive integer. Returns [(u, w, L, P)] with L*u/w = P."""
    t = tree(f); out = []
    for node in ast.walk(t):
        if not ratio(node): continue
        u, w = node.left.id, node.right.id
        src = nm[f].replace('(%s/%s)' % (u, w), 'r_')
        if 'r_' not in src or src.count('r_') != 1: continue
        ex = sp.sympify(src, locals=dict(zip('abcd', SY), r_=RS))
        sol = sp.solve(sp.Eq(ex, 24), RS)
        if len(sol) != 1: continue
        R = sp.together(sol[0])
        for L in LS:
            P = sp.expand(L*R)
            if P.is_polynomial(*SY) and all(cf.is_integer for cf in sp.Poly(P, *SY).coeffs()):
                out.append((u, w, L, P)); break
    return out
def starts(i, j):
    "(name, state) start states"
    env = {v: G[n] for v, n in VAR.items()}; out = []
    for f, h in ((i, j), (j, i)):
        t = tree(f)
        if not isinstance(t, ast.BinOp) or not isinstance(t.op, (ast.Add, ast.Sub)): continue
        L, Rr = t.left, t.right
        if ratio(L) and ratio(Rr) and len({L.left.id, L.right.id, Rr.left.id, Rr.right.id}) == 4:
            sg = 1 if isinstance(t.op, ast.Add) else -1
            gg, Q, S, al, be = G[4], G[5], G[6], G[7], G[8]
            sub = [None]*4
            sub[VAR[L.left.id]] = Q*al; sub[VAR[L.right.id]] = gg*Q; sub[VAR[Rr.left.id]] = S*be; sub[VAR[Rr.right.id]] = gg*S
            m = dict(enumerate(sub))
            eq = g4.put(g4.F[h], m); lin = al + sg*be - 24*gg
            LO = {v: 1 for v in range(4, 9)}; LO.update({v: 1 for v in range(4)})
            nz = [g4.put(g4.DEN[h], m)]
            out.append(('gcd %s' % nm[f], ([eq, lin], sub, LO, [], 9, nz)))
            # gcd + floor: k = floor(p/q) = floor(al/g) in 0..23 (sum only: then 0 < al/g < 24)
            if sg == 1:
                for k in range(24):
                    out.append(('gcd+floor(al/g)=%d %s' % (k, nm[f]), ([eq, lin], sub, LO, [al - k*gg, (k + 1)*gg - al - 1], 9, nz)))
        if isinstance(t.op, ast.Add) and positive(L) and positive(Rr):
            for T in (L, Rr):
                P1, Q1 = frac(T, env)
                for k in range(24):
                    co = [P1 - k*Q1, (k + 1)*Q1 - P1 - 1]
                    st = ([g4.F[i], g4.F[j]], list(G[:4]), {v: 1 for v in range(4)}, co, 4, [g4.DEN[i], g4.DEN[j]])
                    out.append(('floor(%s)=%d in %s' % (ast.unparse(T), k, nm[f]), st))
                break      # one term per formula is enough (the other is then bounded too)
    # INTRATIO: every forced-integer ratio m = L u/w becomes a variable (t-variables from index 4), all at once
    nv = 4; eqs = [g4.F[i], g4.F[j]]; names = []
    for f in (i, j):
        for u, w, L, P in intratios(f):
            m = G[nv]; nv += 1
            eqs += [L*G[VAR[u]] - m*G[VAR[w]], m - to_flint(P, env)]
            names.append('%d*%s/%s=m%d' % (L, u, w, nv - 5))
    if names:
        out.append(('intratio ' + ', '.join(names), (eqs, list(G[:4]), {v: 1 for v in range(nv)}, [], nv, [g4.DEN[i], g4.DEN[j]])))
    return out

def run_state(args):
    import resource
    mb = int(os.environ.get('MB', 1500)) << 20; resource.setrlimit(resource.RLIMIT_AS, (mb, mb))
    (i, j), idx, T = args
    name, st = starts(i, j)[idx]
    g4.solve.end = time.time() + T; r = 'open'; log = []
    try:
        for B in range(1, 12):
            log = []; r = g4.solve(st, {i, j}, B, {}, log)
            if r != 'open': break
    except (g4.Out, OverflowError, MemoryError, RecursionError): r = 'open'
    return (i, j), name, r if isinstance(r, str) else r[0], ' ; '.join(log) if r == 'proved' else (r[1] if not isinstance(r, str) else '')

if __name__ == '__main__':
    T, W, out = float(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    pairs = [tuple(map(int, a.split('/'))) for a in sys.argv[4:]] or [tuple(map(int, l.split())) for l in open('div_open_pairs.txt')]
    jobs = []; groups = {}
    for p in pairs:
        for idx, (name, st) in enumerate(starts(*p)):
            if os.environ.get('TS_ONLY') and not name.startswith(os.environ['TS_ONLY']): continue
            if name.startswith('gcd+'): key = 'gcd+floor ' + name.split(' ', 1)[1]
            elif name.startswith('gcd') or name.startswith('intratio'): key = name
            else: key = name.split(' in ')[1] + ' ' + name.split('=')[0]
            groups.setdefault((p, key), []).append(name)
            jobs.append((p, idx, T))
    res = {}
    with mp.Pool(W, maxtasksperchild=1) as pool:
        for p, name, r, log in pool.imap_unordered(run_state, jobs):
            res[(p, name)] = (r, log)
    with open(out, 'a') as o:
        for (p, key), names in sorted(groups.items()):
            rs = [res[(p, n)][0] for n in names]
            ok = 'proved' if all(r == 'proved' for r in rs) else 'witness' if 'witness' in rs else 'open'
            line = '%s | %d %d | %s | %d/%d cases proved' % (ok, p[0], p[1], key, rs.count('proved'), len(rs))
            if ok == 'witness': line += ' | ' + next(res[(p, n)][1] for n in names if res[(p, n)][0] == 'witness')
            print(line, flush=True); o.write(line + '\n')
            for n in names:
                o.write('    %s | %s | %s\n' % (res[(p, n)][0], n, res[(p, n)][1][:400]))
