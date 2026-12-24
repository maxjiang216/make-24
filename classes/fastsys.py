# Fast exact evaluation of a lex Groebner basis at integer points (python-flint for integer roots).
# Each basis polynomial is stored once as integer terms {exponents: coefficient}; substituting values is plain
# integer arithmetic. Integer roots are exact (FLINT factorisation), so no solution is missed.
import flint
from sympy import Poly, Rational, lcm
VARS = 'abcd'
class Basis:
    def __init__(self, G, gens):
        # gens: sympy symbols in order a,b,c,d (any order of the basis itself is fine)
        self.polys = []
        for g in G.exprs:
            P = Poly(g, *gens)
            den = 1
            for q in P.coeffs(): den = lcm(den, Rational(q).q)
            terms = [(m, int(Rational(q) * den)) for m, q in P.terms()]
            sup = frozenset(i for m, _ in terms for i, e in enumerate(m) if e)
            self.polys.append((sup, terms))
    def univariate(self, fixed, z):
        """integer coefficient lists (low degree first) of every basis polynomial that, after substituting the
        fixed values (dict index->int), involves only variable index z (or nothing)"""
        out = []
        for sup, terms in self.polys:
            free = sup - set(fixed)
            if free and free != {z}: continue
            co = {}
            for m, q in terms:
                v = q
                for i, e in enumerate(m):
                    if e and i != z: v *= fixed[i] ** e
                co[m[z]] = co.get(m[z], 0) + v
            n = max(co) if co else 0
            cl = [co.get(k, 0) for k in range(n + 1)]
            while len(cl) > 1 and cl[-1] == 0: cl.pop()
            out.append(cl)
        return out
def int_roots(cl):
    """exact integer roots of sum cl[k] x^k; None if identically zero"""
    if all(x == 0 for x in cl): return None
    if len(cl) == 1: return []
    if len(cl) == 2: return [-cl[0] // cl[1]] if cl[0] % cl[1] == 0 else []
    return [int(r) for r, _ in flint.fmpz_poly(cl).roots()]
def common_int_roots(polys):
    """integer z satisfying every polynomial in polys; None if all are identically zero (z free)"""
    nz = [p for p in polys if any(p)]
    if not nz: return None
    nz.sort(key=len)
    cand = int_roots(nz[0])
    for p in nz[1:]:
        cand = [r for r in cand if sum(q * r ** k for k, q in enumerate(p)) == 0]
    return cand
