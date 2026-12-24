# Exact solver for division-free systems in the region a>=1, b,c,d>=B (B=601), all over the rationals.
# usage: venv/python curve.py IN OUT [workers] ; IN lines: formula indices (status column optional, "@..." ignored)
# 1. lex Groebner basis (a>b>c>d): every solution has (c,d) on F(c,d)=0 (F in the elimination ideal).
# 2. Rays: linear factors p*c-q*d (p,q>0) of F's top-degree form, l_j=p_j*c-q_j*d (integer valued).
#    Every point of {c,d>=B} lies in a strip |l_j|<=V, or in a wedge between consecutive rays (or the
#    axes). Each wedge = {u>=0, w>=0} for two integer-valued linear forms; points with u<S0 or w<S0 lie
#    on listed lines; on u,w>=S0 F is proven nonzero: all coefficients of (1+u+w)^k*F one strict sign.
# 3. On each line F is univariate: exact rational roots. 4. Lift (c,d) to (a,b) exactly, verify.
# Result: impossible (no point, no curve component), solvable (points), family (a line on the curve
# whose lift is not finite), or undecided (certificate not found within the tried V,S0,k).
import sys,signal,itertools
from multiprocessing import Pool
from sympy import symbols,groebner,Poly,sympify,factor_list,expand,Rational,lcm,QQ,together,fraction
a,b,c,d,u,w=symbols('a b c d u w'); B=601
nm=[l.split()[0] for l in open('f.txt').read().split('\n')[1:1171]]
POL=[(i,f) for i,f in enumerate(nm) if '/' not in f]
class TO(Exception): pass
def alarm(*_): raise TO
def iroots(expr,x):
    P=Poly(expand(expr),x,domain=QQ)
    if P.is_zero: return None
    if P.degree()<=0: return []
    return [r for r in P.ground_roots() if r.is_integer]
def signed(expr,K=8):
    num,den=fraction(together(expand(expr)))
    P=Poly(expand(num),u,w,domain=QQ); M=Poly(1+u+w,u,w,domain=QQ)
    sd=Poly(expand(den),u,w,domain=QQ)
    if not sd.is_ground: return False
    for k in range(K+1):
        cs=P.coeffs(); const=P.coeff_monomial(1)
        if const!=0 and (all(x>=0 for x in cs) or all(x<=0 for x in cs)): return True
        P=P*M
    return False
def axis_shift(lc,x,S0,BB=B):
    # lines x=B+i for i<shift cover every real root of lc (exact isolating intervals) plus S0 more
    P=Poly(lc,x,domain=QQ)
    if P.degree()<=0: return S0
    top=max([iv[1] for iv,_ in P.intervals()],default=None)
    if top is None or top<BB: return S0
    import math; return int(math.floor(top))-BB+1+S0
LO={a:1,b:B,c:B,d:B}
def solve_pair(S,eqs,X,Y):
    BX,BY=LO[X],LO[Y]; OTH=[z for z in (a,b,c,d) if z not in (X,Y)]
    G=groebner(eqs,*OTH,X,Y,order='lex')
    if list(G.exprs)==[1]: return ('impossible','no complex solution',[])
    E=[g for g in G.exprs if not g.has(OTH[0]) and not g.has(OTH[1])]
    if not E: return ('undecided','no curve in this pair',[])
    F=min(E,key=lambda g:Poly(g,X,Y).total_degree())
    P=Poly(F,X,Y); n=P.total_degree(); top=sum(co*X**i*Y**j for (i,j),co in P.terms() if i+j==n)
    rays=set()
    for g,_ in factor_list(top)[1]:
        Q=Poly(g,X,Y)
        if Q.total_degree()!=1: continue
        al,be=Q.coeff_monomial(X),Q.coeff_monomial(Y)
        if al!=0 and be!=0 and al*be<0:
            p,q=(al,-be) if al>0 else (-al,be); gg=Rational(p,q); rays.add((gg.p,gg.q))
    rays=sorted(rays,key=lambda r:Rational(r[0],r[1]))     # slope d/c = p/q increasing
    for V,S0 in ((8,8),(32,32),(128,64),(512,128)):
        lines=set(); ok=True
        for p,q in rays:
            for v in range(-V,V+1): lines.add(('l',p,q,v))
        # wedges: list of (expression of c,d in u,w ; line generators for u<S0 and w<S0)
        W=[]
        lcc=Poly(F,X).LC(); lcd=Poly(F,Y).LC()          # c->oo with d fixed / d->oo with c fixed
        Sd=axis_shift(lcc,Y,S0,BY) if lcc.has(Y) else S0; Sc=axis_shift(lcd,X,S0,BX) if lcd.has(X) else S0
        if not rays:
            W.append(((BX+u,BY+w),(Sc,Sd),[('c',BX+i) for i in range(Sc)]+[('d',BY+i) for i in range(Sd)]))
        else:
            p,q=rays[0]; W.append((((q*(BY+u)+V+1+w)/Rational(p),BY+u),(Sd,S0),[('d',BY+i) for i in range(Sd)]+[('l',p,q,V+1+i) for i in range(S0)]))
            for (p1,q1),(p2,q2) in zip(rays,rays[1:]):
                # p1 c - q1 d = -(V+1)-u ; p2 c - q2 d = V+1+w
                l1=-(V+1)-u; l2=V+1+w; det=Rational(-p1*q2+p2*q1)
                cc=(-q2*l1+q1*l2)/det; dd=(p1*l2-p2*l1)/det
                W.append(((cc,dd),(S0,S0),[('l',p1,q1,-(V+1)-i) for i in range(S0)]+[('l',p2,q2,V+1+i) for i in range(S0)]))
            p,q=rays[-1]; W.append(((BX+u,(p*(BX+u)+V+1+w)/Rational(q)),(Sc,S0),[('c',BX+i) for i in range(Sc)]+[('l',p,q,-(V+1)-i) for i in range(S0)]))
        if max(Sc,Sd)>20000: ok=False; continue
        for (cc,dd),(Su,Sw),ls in W:
            if not signed(F.subs({X:cc,Y:dd},simultaneous=True).subs({u:u+Su,w:w+Sw},simultaneous=True),12): ok=False;break
            lines.update(ls)
        if ok: break
    if not ok: return ('undecided','no sign certificate (rays %s, axis shifts c %d d %d)'%(rays,Sc,Sd),[])
    pts=set(); fam=[]
    for L in lines:
        if L[0]=='c':
            r=iroots(F.subs(X,L[1]),Y)
            if r is None: fam.append(L); continue
            pts.update((L[1],int(x)) for x in r)
        elif L[0]=='d':
            r=iroots(F.subs(Y,L[1]),X)
            if r is None: fam.append(L); continue
            pts.update((int(x),L[1]) for x in r)
        else:
            _,p,q,v=L; r=iroots(F.subs(Y,(p*X-v)/Rational(q)),X)
            if r is None: fam.append(L); continue
            for x in r:
                if (p*int(x)-v)%q==0: pts.add((int(x),(p*int(x)-v)//q))
    pts={(x,y) for x,y in pts if x>=BX and y>=BY}
    sols=[]
    z1,z2=OTH
    for x,y in sorted(pts):
        H=[expand(g.subs({X:x,Y:y})) for g in G.exprs]; H=[h for h in H if h!=0]
        H2=[h for h in H if not h.has(z1)]
        if not H2: fam.append(('free',str(z2),'at',x,y)); continue
        for t2 in iroots(H2[0],z2) or []:
            if t2<LO[z2]: continue
            H1=[expand(h.subs(z2,t2)) for h in H]; H1=[h for h in H1 if h!=0]
            cand=iroots(H1[0],z1) if H1 else None
            if cand is None: fam.append(('free',str(z1),'at',x,y)); continue
            for t1 in cand:
                vv={X:x,Y:y,z2:t2,z1:t1}; v={str(k):int(q) for k,q in vv.items()}
                if t1>=LO[z1] and all(eval(nm[k],{},v)==24 for k in S): sols.append(v)
    if fam: return ('family',fam,sols[:3])
    if sols: return ('solvable','%d points'%len(sols),sols[:3])
    return ('impossible','V=%d S0=%d, %d lines'%(V,S0,len(lines)),[])

def solve_sys(S,eqs,depth=0,added=()):
    """impossible / solvable / family / undecided for the system eqs (formulas S plus added lines)"""
    tried=[]
    for X,Y in ((c,d),(b,c),(b,d),(a,b),(a,c),(a,d)):
        r=solve_pair(S,eqs,X,Y); tried.append('%s%s:%s'%(X,Y,r[0]))
        if r[0]=='undecided': continue
        if r[0]=='family' and all((X,Y,L) in added for L in r[1] if L[0]!='free') and not any(L[0]=='free' for L in r[1]):
            tried[-1]+='(same line)'; continue
        if r[0]!='family': return (r[0],'via (%s,%s) %s'%(X,Y,r[1]),r[2])
        # a whole line lies on the curve: add it to the system and solve again
        sols=list(r[2]); sub=[]
        for L in r[1]:
            if L[0]=='free' or depth>=2: return ('family','via (%s,%s) %s'%(X,Y,L),sols)
            e=(X-L[1]) if L[0]=='c' else (Y-L[1]) if L[0]=='d' else (L[1]*X-L[2]*Y-L[3])
            q=solve_sys(S,eqs+[e],depth+1,tuple(added)+((X,Y,L),)); sub.append((L,q[0]))
            if q[0]=='solvable': sols+=q[2]
            elif q[0]!='impossible': return (q[0],'on %s: %s'%(L,q[1]),sols)
        return ('solvable' if sols else 'impossible','via (%s,%s), lines on curve settled: %s'%(X,Y,sub),sols[:3])
    return ('undecided',' '.join(tried),[])
def solve(line):
    t=line.split('@')[0].split()
    S=[int(x) for x in (t[1:] if t and t[0] in '0123' and len(t)>=3 else t)]
    eqs=[sympify(nm[k])-24 for k in S]
    signal.signal(signal.SIGALRM,alarm); signal.alarm(int(sys.argv[4]) if len(sys.argv)>4 else 60)
    try:
        r=solve_sys(S,eqs); return (S,)+r
    except TO: return (S,'undecided','timeout',[])
    finally: signal.alarm(0)
if __name__=='__main__':
    L=[l for l in open(sys.argv[1]) if l.strip()]
    with Pool(int(sys.argv[3]) if len(sys.argv)>3 else 12) as P, open(sys.argv[2],'w') as o:
        for S,st,info,sol in P.imap_unordered(solve,L):
            o.write('%s | %s | %s | %s\n'%(st,' '.join(map(str,S)),info,sol)); o.flush()
