# Witness search (not a proof): for each set and each projection pair (X,Y), fix X=t over a range and find every
# integer Y with F(t,Y)=0 (numeric roots of the univariate polynomial, then exact integer check), lift exactly
# to all four numbers and verify. Finds solutions however large the other numbers are.
# usage: python slice.py IN OUT TMAX workers
import sys,numpy as np
from multiprocessing import Pool
from sympy import symbols,groebner,Poly,sympify,expand
a,b,c,d=symbols('a b c d'); B=601; LO={a:1,b:B,c:B,d:B}
nm=[l.split()[0] for l in open('f.txt').read().split('\n')[1:1171]]
TMAX=int(sys.argv[3])
def run(Sx):
    eqs=[sympify(nm[k])-24 for k in Sx]; found=[]; tried=0
    for X,Y in ((c,d),(b,c),(b,d),(a,b),(a,c),(a,d)):
        OTH=[z for z in (a,b,c,d) if z not in (X,Y)]
        G=groebner(eqs,*OTH,X,Y,order='lex'); E=[g for g in G.exprs if not g.has(OTH[0]) and not g.has(OTH[1])]
        if not E: continue
        F=Poly(min(E,key=lambda g:Poly(g,X,Y).total_degree()),X,Y)
        cy=[Poly(F.as_expr().coeff(Y,k),X) for k in range(F.degree(Y)+1)]   # coefficients of Y^k as polys in X
        cyi=[[int(q) for q in p.all_coeffs()] if not p.is_zero else [0] for p in cy]
        ev=lambda co,t: sum(q*t**(len(co)-1-i) for i,q in enumerate(co))
        for t in range(LO[X],TMAX+1):
            tried+=1; coef=[ev(cyi[k],t) for k in range(len(cyi))][::-1]
            while len(coef)>1 and coef[0]==0: coef=coef[1:]
            if len(coef)<=1: continue
            for r in np.roots([float(q) for q in coef]):
                if abs(r.imag)>1e-6*max(1,abs(r.real)): continue
                for y in {int(round(r.real))-1,int(round(r.real)),int(round(r.real))+1}:
                    if y<LO[Y]: continue
                    if sum(ev(cyi[k],t)*y**k for k in range(len(cyi)))!=0: continue
                    H=[expand(g.subs({X:t,Y:y})) for g in G.exprs]; H=[h for h in H if h!=0]
                    H2=[h for h in H if not h.has(OTH[0])]
                    if not H2: found.append(('free',str(X),t,str(Y),y)); continue
                    for r2 in Poly(H2[0],OTH[1]).ground_roots() if True else []:
                        if not r2.is_integer or r2<LO[OTH[1]]: continue
                        H1=[expand(h.subs(OTH[1],r2)) for h in H]; H1=[h for h in H1 if h!=0]
                        for r1 in (Poly(H1[0],OTH[0]).ground_roots() if H1 else {}):
                            v={str(X):t,str(Y):y,str(OTH[1]):int(r2),str(OTH[0]):int(r1)}
                            if r1.is_integer and r1>=LO[OTH[0]] and all(eval(nm[k],{},v)==24 for k in Sx): found.append(v)
            if found: return (Sx,found[:2],tried)
    return (Sx,found,tried)
if __name__=='__main__':
    U=[[int(x) for x in l.split('|')[1].split()] for l in open(sys.argv[1]) if l.startswith('undecided')]
    with Pool(int(sys.argv[4])) as P, open(sys.argv[2],'w') as o:
        n=0
        for Sx,f,tr in P.imap_unordered(run,U):
            o.write('%s | %s | %d values\n'%(' '.join(map(str,Sx)),f,tr)); n+=bool(f)
        print('sets',len(U),'with a solution found:',n)
