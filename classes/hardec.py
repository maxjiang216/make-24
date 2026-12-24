# 530/781, 530/782, 531/782: both equations homogeneous quadrics in (a, b, c, d), so a solution is a rational point.
# Eliminating b (resultant) leaves a plane cubic C in (a : c : d):
#   530/781, 531/782:  a(24c - d)(a - 24d) + c^2 d = 0        530/782:  a(24c - d)(a - 24d) - c^2 d = 0
# A positive solution gives a point of C with a, c, d > 0. C is smooth (Groebner basis of F and its gradient is [1] in
# every chart), so genus 1; it has the rational point (0:1:0), so C is isomorphic over Q to its Jacobian E (ellfromeqn).
# PARI: rank E = 0 (2-descent upper bound 0 on a curve 2-isogenous-class member; L(E,1) != 0 agrees), #E(Q)_tors = 4.
# So #C(Q) = 4, and the 4 points (0:1:0), (0:0:1), (1:0:0), (24:0:1) each have a zero coordinate: no positive solution.
# Sanity: #C(F_p) = p + 1 - a_p(E) for good p < 200 (checks the ellfromeqn model is the right curve).
import subprocess
import sympy as sp
from survey48 import eqs
a, b, c, d = sp.symbols('a b c d')
F = {1: a*(24*c - d)*(a - 24*d) + c**2*d, -1: a*(24*c - d)*(a - 24*d) - c**2*d}
PTS = [(0, 1, 0), (0, 0, 1), (1, 0, 0), (24, 0, 1)]
for pair, sg in [((530, 781), 1), ((530, 782), -1), ((531, 782), 1)]:
    e1, e2 = eqs(*pair)
    r = sp.factor_list(sp.resultant(e1, e2, b))[1]
    cub = [f for f, _ in r if sp.Poly(f, a, c, d).total_degree() == 3]
    assert len(cub) == 1 and sp.expand(cub[0] - F[sg]) * sp.expand(cub[0] + F[sg]) == 0, (pair, r)
    others = [f for f, _ in r if f is not cub[0]]
    assert all(sp.Poly(f, a, c, d).total_degree() <= 1 and len(f.free_symbols) == 1 for f in others), others  # c, a, ...
for sg, f in F.items():
    I = [f] + [sp.diff(f, v) for v in (a, c, d)]
    for v in (a, c, d):
        assert list(sp.groebner([g.subs(v, 1) for g in I], *[w for w in (a, c, d) if w != v]).exprs) == [1]
    assert len(set(PTS)) == 4 and all(f.subs({a: p[0], c: p[1], d: p[2]}) == 0 for p in PTS)
    gp = f"""
F = {sp.sstr(f).replace('**', '^')};
E = ellinit(ellfromeqn(subst(subst(subst(F,a,x),d,y),c,1)));
L = ellisomat(E)[1];
print(vecmin(vector(#L, i, ellrank(ellinit(L[i][1]))[2])), " ", elltors(E)[1], " ", lfun(E,1) > 1/10);
bad = 0; N = ellglobalred(E)[1];
forprime(p=5, 200, if(N % p == 0, next); n = 0;
  for(A=0,p-1, for(D=0,p-1, if(Mod(subst(subst(subst(F,a,A),c,1),d,D),p)==0, n++)));
  for(A=0,p-1, if(Mod(subst(subst(subst(F,a,A),c,0),d,1),p)==0, n++));
  if(Mod(subst(subst(subst(F,a,1),c,0),d,0),p)==0, n++);
  if(n != p + 1 - ellap(E,p), bad++));
print(bad);
"""
    out = subprocess.run(['gp', '-q', '-f'], input=gp, capture_output=True, text=True, check=True).stdout.split()
    assert out == ['0', '4', '1', '0'], (sg, out)   # rank <= 0, torsion 4, L(E,1) != 0, all F_p counts match
print('530/781, 530/782, 531/782: no solution (rank 0, 4 rational points, none positive)')
