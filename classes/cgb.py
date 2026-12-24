# Python front end for gb (C++ Buchberger). groebner(exprs, gens, order) -> list of sympy expressions
# (reduced basis over Q, primitive integer polynomials with positive leading coefficient, descending).
import subprocess, os
from sympy import Poly, Rational, lcm, sympify, Mul, Add
_p = None
class GBFail(Exception): pass
def _proc():
    global _p
    if _p is None or _p.poll() is not None:
        _p = subprocess.Popen([os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gb')],
                              stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
    return _p
_tok = [0]
def _kill():
    global _p
    try: _p.kill()
    except Exception: pass
    _p = None
def groebner(exprs, gens, order='lex'):
    """any exception (timeout signal, memory, desync) kills the engine, so a later call never reads a stale answer;
    every answer carries the request token and is rejected if it does not match"""
    gens = list(gens); n = len(gens); lines = []; cnt = 0
    for e in exprs:
        e = sympify(e)
        if e == 0: continue
        P = Poly(e, *gens); den = 1
        for q in P.coeffs(): den = lcm(den, Rational(q).q)
        terms = P.terms(); lines.append(str(len(terms))); cnt += 1
        for m, q in terms: lines.append(str(int(Rational(q) * den)) + ' ' + ' '.join(map(str, m)))
    if cnt == 0: return []
    _tok[0] += 1; tok = '%d_%d' % (os.getpid(), _tok[0])
    try:
        p = _proc(); p.stdin.write('%d %s %d %s\n' % (n, order, cnt, tok) + '\n'.join(lines) + '\n'); p.stdin.flush()
        first = p.stdout.readline().strip()
        if first == '': raise GBFail()
        out = []; failed = first == 'fail'
        if not failed:
            for _ in range(int(first)):
                t = int(p.stdout.readline()); terms = []
                for _ in range(t):
                    f = p.stdout.readline().split(); cc = int(f[0])
                    terms.append(cc * Mul(*[g**int(x) for g, x in zip(gens, f[1:])]))
                out.append(Add(*terms))
        if p.stdout.readline().strip() != 'end ' + tok: raise RuntimeError('gb desync')
    except BaseException:
        _kill(); raise
    if failed: raise GBFail()
    return out
