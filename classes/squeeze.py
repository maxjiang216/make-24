# Exact proofs by discriminant squeeze / divisibility. usage: python squeeze.py IN OUT workers WMAX
# IN: lines "status | formula indices | ..." (curve.py output) or plain index lines. Region a>=1, b,c,d>=601.
# For a projection pair, every irreducible factor f(v,w) of the eliminated curve must be settled:
#  deg_v f = 2: v integer => Delta(w)=B^2-4AC is a square. N^2*Delta = Q^2+R, deg R < deg Q (exact polynomial
#     square root). For w >= W0 (certified: R(W0+u), Q(W0+u), 2Q-1-|R| have coefficients of one strict sign)
#     Delta lies strictly between consecutive squares. Delta with negative leading coefficient: Delta<0 for w>=W0.
#  deg_v f = 1: v=-C/A. A | lc^e*C = qA + r  =>  A | r; for w >= W0, 0 < |r| < |A| (certified the same way).
#  deg_v f = 0: finitely many w.
#  every w in [lo, W0), and every root of A, is then solved exactly (isqrt), points lifted to all four numbers.
import sys,math
from multiprocessing import Pool
from sympy import symbols,groebner,Poly,sympify,factor_list,expand,ZZ,QQ,Rational,lcm,prem
a,b,c,d,u=symbols('a b c d u'); B=601; LO={a:1,b:B,c:B,d:B}
nm=[l.split()[0] for l in open('f.txt').read().split('\n')[1:1171]]
WMAX=int(sys.argv[4]) if len(sys.argv)>4 else 2000000
def zpoly(e,*g):
    P=Poly(e,*g,domain=QQ); den=1
    for q in P.coeffs(): den=lcm(den,Rational(q).q)
    return Poly(P*den,*g,domain=ZZ)
def pos_from(p,w,W0):           # all coefficients of p(W0+u) > 0 (or p is positive constant)
    q=Poly(p.as_expr().subs(w,W0+u),u,domain=ZZ) if p.as_expr().has(w) else Poly(p.as_expr(),u,domain=ZZ)
    return all(x>0 for x in q.all_coeffs())
def sign_from(p,w,W0):
    if pos_from(p,w,W0): return 1
    if pos_from(-p,w,W0): return -1
    return 0
def find_W0(conds,w,lo):
    W0=max(lo,1)
    while W0<=WMAX:
        if all(f(W0) for f in conds): return W0
        W0*=2
    return None
def isqrt_exact(n):
    if n<0: return None
    r=math.isqrt(n); return r if r*r==n else None
def settle_factor(f,v,w):
    """returns ('ok', W0, pointfinder) or ('no', reason)"""
    dv=f.degree(v); lo=LO[w]
    co=[zpoly(f.as_expr().coeff(v,k),w) if f.as_expr().coeff(v,k)!=0 else Poly(0,w,domain=ZZ) for k in range(dv+1)]
    if dv==0:
        return ('ok',None,'const')
    if dv==1:
        A,C=co[1],co[0]
        if A.degree()<=0: return ('no','graph v=poly(w)')
        r=Poly(prem(C.as_expr(),A.as_expr(),w),w,domain=ZZ)
        if r.is_zero: return ('no','A divides C')
        def ok(W0):
            sA=sign_from(A,w,W0); sr=sign_from(r,w,W0)
            return sA!=0 and sr!=0 and pos_from(Poly(sA*A.as_expr()-sr*r.as_expr(),w,domain=ZZ),w,W0)
        W0=find_W0([ok],w,lo); return ('ok',W0,'lin') if W0 else ('no','no divisibility bound')
    if dv==2:
        A,Bq,C=co[2],co[1],co[0]
        D=Poly(Bq.as_expr()**2-4*A.as_expr()*C.as_expr(),w,domain=ZZ)
        if D.is_zero: return ('no','zero discriminant')
        lc=D.LC(); n=D.degree()
        if lc<0:
            W0=find_W0([lambda W0:pos_from(-D,w,W0)],w,lo); return ('ok',W0,'neg') if W0 else ('no','neg disc no bound')
        if n%2: return ('no','odd degree discriminant')
        s=math.isqrt(int(lc))
        if s*s!=lc: return ('no','leading coefficient %s not a square'%lc)
        m=n//2; Dc=[Rational(D.as_expr().coeff(w,k)) for k in range(n+1)]
        p=[Rational(0)]*(m+1); p[m]=Rational(s)
        for j in range(1,m+1):
            k=2*m-j; acc=sum(p[i]*p[k-i] for i in range(max(0,k-m),m+1) if 0<=k-i<=m and i!=m and k-i!=m)
            p[m-j]=(Dc[k]-acc)/(2*s)
        N=1
        for x in p: N=lcm(N,x.q)
        Q=Poly(sum(int(x*N)*w**i for i,x in enumerate(p)),w,domain=ZZ)
        R=Poly(expand(N**2*D.as_expr()-Q.as_expr()**2),w,domain=ZZ)
        if R.is_zero: return ('no','discriminant is a perfect square: genuine family')
        def ok(W0):
            sR=sign_from(R,w,W0)
            if sR==0 or not pos_from(Q,w,W0): return False
            g=2*Q.as_expr()-1-sR*R.as_expr() if sR>0 else 2*Q.as_expr()-1+R.as_expr()
            if sR>0: g=2*Q.as_expr()+1-R.as_expr()
            return pos_from(Poly(g,w,domain=ZZ),w,W0)
        W0=find_W0([ok],w,lo); return ('ok',W0,'sq') if W0 else ('no','no squeeze bound')
    return ('no','degree %d in v'%dv)
def roots_at(f,v,w,t):
    # integer v with f(v,t)=0 (exact); None if f(.,t) is identically 0
    cs=[int(Poly(f.as_expr().coeff(v,k),w).eval(t)) if f.as_expr().coeff(v,k)!=0 else 0 for k in range(f.degree(v)+1)]
    while cs and cs[-1]==0: cs.pop()
    if not cs: return None
    if len(cs)==1: return []
    if len(cs)==2: return [-cs[0]//cs[1]] if cs[0]%cs[1]==0 else []
    if len(cs)==3:
        C,Bq,A=cs; r=isqrt_exact(Bq*Bq-4*A*C)
        return [] if r is None else [x//(2*A) for x in (-Bq+r,-Bq-r) if x%(2*A)==0]
    return [int(x) for x in Poly(sum(q*v**i for i,q in enumerate(cs)),v).ground_roots() if x.is_integer]
def lift(G,Sx,X,Y,x,y):
    OTH=[z for z in (a,b,c,d) if z not in (X,Y)]; out=[]
    H=[expand(g.subs({X:x,Y:y})) for g in G.exprs]; H=[h for h in H if h!=0]
    H2=[h for h in H if not h.has(OTH[0])]
    if not H2: return None
    for r2 in Poly(H2[0],OTH[1]).ground_roots():
        if not r2.is_integer or r2<LO[OTH[1]]: continue
        H1=[expand(h.subs(OTH[1],r2)) for h in H]; H1=[h for h in H1 if h!=0]
        if not H1: return None
        for r1 in Poly(H1[0],OTH[0]).ground_roots():
            vv={str(X):x,str(Y):y,str(OTH[1]):int(r2),str(OTH[0]):int(r1)}
            if r1.is_integer and r1>=LO[OTH[0]] and all(eval(nm[k],{},vv)==24 for k in Sx): out.append(vv)
    return out
def run(Sx,eqs=None):
    eqs=eqs if eqs is not None else [sympify(nm[k])-24 for k in Sx]; why=[]
    for X,Y in ((c,d),(b,c),(b,d),(a,b),(a,c),(a,d)):
        OTH=[z for z in (a,b,c,d) if z not in (X,Y)]
        G=groebner(eqs,*OTH,X,Y,order='lex')
        if list(G.exprs)==[1]: return (Sx,'impossible','no complex solution',[])
        E=[g for g in G.exprs if not g.has(OTH[0]) and not g.has(OTH[1])]
        if not E: continue
        F=min(E,key=lambda g:Poly(g,X,Y).total_degree())
        plan=[]; good=True
        for fac,_ in factor_list(F)[1]:
            f=zpoly(fac,X,Y)
            if f.total_degree()==0: continue
            best=None
            for v,w in ((X,Y),(Y,X)):
                r=settle_factor(f,v,w)
                if r[0]=='ok': best=(v,w,r[1],r[2]); break
                why.append('%s%s/%s: %s'%(X,Y,v,r[1]))
            if not best: good=False; break
            plan.append((f,)+best)
        if not good: continue
        pts=set(); fam=False
        for f,v,w,W0,kind in plan:
            ws=set(range(LO[w],W0)) if W0 else set()
            if kind=='const': ws|={int(x) for x in Poly(f.as_expr(),w).ground_roots() if x.is_integer and x>=LO[w]}
            # roots of the leading coefficient in v (degree drops there): solved exactly as well
            lcv=f.as_expr().coeff(v,f.degree(v))
            if lcv.has(w): ws|={int(x) for x in Poly(lcv,w).ground_roots() if x.is_integer and x>=LO[w]}
            for t in sorted(ws):
                rr=roots_at(f,v,w,t)
                if rr is None: fam=True; break
                for y in rr:
                    if y>=LO[v]: pts.add(((v,y),(w,t)))
            if fam: break
        if fam: why.append('%s%s: line component'%(X,Y)); continue
        sols=[]
        for (v,y),(w,t) in pts:
            xs={v:y,w:t}; L=lift(G,Sx,X,Y,xs[X],xs[Y])
            if L is None: fam=True; break
            sols+=L
        if fam: why.append('%s%s: lift not finite'%(X,Y)); continue
        info='via (%s,%s): '%(X,Y)+', '.join('%s in %s, W0=%s'%(kind,v,W0) for f,v,w,W0,kind in plan)
        return (Sx,'solvable' if sols else 'impossible',info,sols)
    return (Sx,'undecided','; '.join(why[:6]),[])
if __name__=='__main__':
    L=[]
    for l in open(sys.argv[1]):
        if '|' in l:
            if not l.startswith('undecided'): continue
            L.append([int(x) for x in l.split('|')[1].split()])
        elif l.strip(): L.append([int(x) for x in l.split()])
    with Pool(int(sys.argv[3])) as P, open(sys.argv[2],'w') as o:
        for Sx,st,info,sol in P.imap_unordered(run,L):
            o.write('%s | %s | %s | %s\n'%(st,' '.join(map(str,Sx)),info,sol)); o.flush()
