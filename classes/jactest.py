# Jacobi test for "S | K t^k, S = s1(t) u + s0(t)": S = s0 mod n, n = |s1(t)|. If for every t, (s0|n) differs from (D|n)
# for every divisor D of Res(t) (both signs, gcd(D,n)=1), then no solution: candidate for a hand proof.
import sys; sys.path.insert(0,'.')
import sympy as sp
from sympy import jacobi_symbol as J
from divsearch import plans, divisors
def test(i,j,T=300):
    out=[]
    for v,s,w,S,T_,u,t,R in plans(i,j):
        PR=sp.Poly(R,t)
        if len(PR.terms())!=1: continue
        s1,s0=sp.Poly(S,u).all_coeffs(); ok=0; bad=None; tried=0
        for tv in range(1,T):
            n=abs(int(s1.subs(t,tv))); a0=int(s0.subs(t,tv))
            if n<3 or n%2==0: continue
            tried+=1
            js=J(a0%n,n)
            if js==0: bad=('s0 shares factor',tv); break
            Ds={J(sg*D%n,n) for D in divisors(int(PR.eval(tv))) for sg in (1,-1)}
            if js in Ds: bad=(tv,); break
            ok+=1
        out.append((ok,tried,bad,f'{v}|{w}, S={S} (u={u}), n=|{s1}|, s0={s0}, Res={sp.factor(R)}'))
    return out
if __name__=='__main__':
    for l in open('div_status.txt'):
        p=[x.strip() for x in l.split('|')]
        if p[0]!='open': continue
        i,j=map(int,p[1].split()); r=test(i,j)
        good=[x for x in r if x[2] is None and x[1]>20]
        if r: print(f'{i}/{j}: plans {len(r)}, obstruction on all tested t: {len(good)}', good[0][3] if good else '', flush=True)
