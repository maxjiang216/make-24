# Gap solver: decides whether a set S of division-free formulas can be hit with no other formula, a>=1, b,c,d>=601.
# No guessed rule. The integer solutions are split into cases until each case is
#   dead    : an equation or bound is impossible by sign (all coefficients one sign after shifting to the lower bounds)
#   covered : another formula equals 24 on the whole case (identically, or modulo a remaining equation)
#   family  : no equation left and no other formula holds identically -> S is not refuted
# Every split is exhaustive over the integers:
#   gap u,v : u=v | u=v+t | v=u+t (t>=1)        bump v : v=L | v>=L+1        factor : product = 0
#   divis   : u*X+F=0, lc^e*F = q*u+r  =>  u*m = -r with m = lc^e*X+q integer (m>=1 | m=0 | m<=-1)
#   modvar  : eq = x*G +- v + h  =>  v = -+h + x*k (k>=1 | 0 | <=-1)      divisor : eq = x*G + N  =>  x | N
# usage: python gaps.py IN OUT workers [SECONDS]    IN lines: formula ids (or "status | ids | ..."); OUT: result | ids | cases | trace
import sys,re,time,itertools
from flint import fmpz_mpoly_ctx,Ordering
NV=18; R=fmpz_mpoly_ctx.get(['a','b','c','d']+['t%d'%i for i in range(NV-4)],Ordering.lex); G=R.gens(); ONE=R.constant(1); ZERO=R.constant(0)
L_=open('f.txt').read().split('\n'); n=int(L_[0]); nm=[l.split()[0] for l in L_[1:n+1]]
P=[k for k in range(n) if '/' not in nm[k]]
F={k:eval(nm[k],{},dict(zip('abcd',G[:4])))-24 for k in P}
class Out(Exception): pass
def put(p,m):
    "substitute {index: poly}"
    if not any(p.degrees()[i]>0 for i in m): return p
    return p.compose(*[m.get(i,G[i]) for i in range(NV)],ctx=R)
def vars_(p): return [i for i,e in enumerate(p.degrees()) if e>0]
def sign(p,LO):
    "+1/-1 if p>0/p<0 for all values >= the lower bounds, 2/-2 if only >=0/<=0, else 0"
    q=put(p,{i:G[i]+LO[i] for i in vars_(p)}).to_dict(); c0=int(q.get((0,)*NV,0))
    if all(c>0 for c in q.values()): return 1 if c0 else 2
    if all(c<0 for c in q.values()): return -1 if c0 else -2
    return 0
# state: eqs (each =0), sub (a,b,c,d as polynomials), LO (lower bounds), cons (each >=0), nv (next fresh variable)
def subst(st,m,LO2=None,cons=(),nv=None):
    eqs,sub,LO,co,n0=st
    return ([put(e,m) for e in eqs],[put(s,m) for s in sub],dict(LO2 or LO),[put(c,m) for c in co]+list(cons),nv or n0)
def simplify(st):
    "list of equivalent states ([] = dead)"
    eqs,sub,LO,co,nv=st
    while True:
        new=[]
        for e in eqs:
            if e==0: continue
            if e.is_constant() or abs(sign(e,LO))==1: return []
            fs=[f for f,_ in e.factor()[1] if abs(sign(f,LO))!=1]
            if not fs: return []
            if len(fs)>1:
                rest=[x for x in eqs if x is not e]; out=[]
                for f in fs: out+=simplify(([f]+rest,sub,LO,co,nv))
                return out
            f=fs[0]
            if f not in new and -f not in new: new.append(f)
        eqs=new; keep=[]
        for c in co:
            s=sign(c,LO) if not c.is_constant() else (2 if int(c.leading_coefficient() if c!=0 else 0)>=0 else -1)
            if s==-1: return []
            if s<=0: keep.append(c)
        co=keep; best=None
        for e in eqs:
            dg=e.degrees()
            for v in vars_(e):
                if dg[v]!=1: continue
                rest=put(e,{v:ZERO}); cf=e-rest; q=cf-G[v]; s=1 if q==0 else -1 if cf+G[v]==0 else 0
                if s and (best is None or len(rest.to_dict())<best[0]): best=(len(rest.to_dict()),v,rest*(-s))
        if best is None: return [(eqs,sub,LO,co,nv)]
        _,v,ex=best; eqs,sub,LO,co,nv=subst((eqs,sub,LO,co,nv),{v:ex},cons=[ex-LO[v]])
def covered(st,S):
    eqs,sub=st[0],st[1]; m=dict(enumerate(sub))
    for k in P:
        if k in S: continue
        h=put(F[k],m)
        if h==0: return k
        for e in eqs:
            if divmod(h,e)[1]==0: return k
    return None
def tri(st,mk,extra=()):
    "cases for a fresh integer k: mk(k) gives the substitution (or list of new equations)"
    nv=st[4]; res=[]
    if nv>=NV: return None
    for ex,new in ((G[nv],1),(ZERO,0),(-G[nv],1)):
        LO=dict(st[2]); 
        if new: LO[nv]=1
        res.append((ex,LO,nv+new))
    return [mk(ex,LO,n2) for ex,LO,n2 in res]
def moves(st):
    eqs,sub,LO,co,nv=st; out=[]; live=sorted({v for e in eqs for v in vars_(e)}); N=lambda v:R.gens() and ('abcd'[v] if v<4 else 't%d'%(v-4))
    for e in eqs:
        for x in vars_(e):
            h=put(e,{x:ZERO})
            if h.is_constant() and h!=0:
                M=abs(int(h.leading_coefficient())); ds=[t for t in range(max(1,LO[x]),min(M,100000)+1) if M%t==0]
                if M<=100000 and LO[x]>=1: out.append((0,'%s | %d'%(N(x),M),[subst(st,{x:R.constant(t)}) for t in ds]))
            elif h!=0 and LO[x]>=1:
                for v in vars_(h):
                    r=put(h,{v:ZERO}); s=1 if h-r==G[v] else -1 if h-r==-G[v] else 0
                    if not s or v==x: continue
                    def mk(k,LO2,n2,v=v,r=r,s=s,x=x):
                        ex=r*(-s)+G[x]*k; return subst(st,{v:ex},LO2,[ex-LO[v]],n2)
                    t=tri(st,mk)
                    if t: out.append((3,'%s = %s mod %s'%(N(v),r*(-s),N(x)),t))
    for v in live:
        if LO[v]<=40:
            L2=dict(LO); L2[v]+=1; out.append((1 if v>=4 else 2.5,'%s=%d or more'%(N(v),LO[v]),[subst(st,{v:R.constant(LO[v])}),subst(st,{},L2)]))
    if nv<NV:
        for u,v in itertools.combinations(live,2):
            if LO[u]<=40 and LO[v]<=40 and max(u,v)>=4: continue
            big=max(LO[u],LO[v]); t=G[nv]; L2=dict(LO); L2[nv]=1; Le=dict(LO); Le[v]=big
            out.append((2,'gap %s,%s'%(N(u),N(v)),[subst(st,{u:G[v]},Le),subst(st,{u:G[v]+t},L2,[G[v]+t-LO[u]],nv+1),subst(st,{v:G[u]+t},L2,[G[u]+t-LO[v]],nv+1)]))
    for e in eqs:
        dg=e.degrees()
        for X in vars_(e):
            if dg[X]!=1: continue
            f0=put(e,{X:ZERO}); u=put(e-f0,{X:ONE})
            for w in vars_(u):
                if u.degrees()[w]!=1 or f0.degrees()[w]<1: continue
                u0=put(u,{w:ZERO}); lc=put(u-u0,{w:ONE}); r=f0
                while r.degrees()[w]>0:                      # r <- lc*r - (leading coeff)*w^(k-1)*u   (keeps r = lc^j*f0 mod u)
                    k=r.degrees()[w]; top=R.from_dict({tuple(0 if i==w else x for i,x in enumerate(m)):c for m,c in r.to_dict().items() if m[w]==k})
                    r=lc*r-top*G[w]**(k-1)*u
                if r==0: continue
                t=tri(st,lambda m,LO2,n2:([u*m+r]+eqs,sub,LO2,co,n2))
                if t: out.append((3.5,'(%s) | %s'%(u,r),t))
    out.sort(key=lambda m:m[0]); return out
def solve(st,S,budget,seen,log):
    "returns 'proved', 'open' or ('family',...)"
    if time.time()>solve.end: raise Out()
    fin='proved'; todo=[]
    for s in simplify(st):
        k=covered(s,S)
        if k is not None: log.append('covered by %d %s: (%s)'%(k,nm[k],', '.join(map(str,s[1])))); continue
        if not s[0]: return ('family','(%s) with %s'%(', '.join(map(str,s[1])),[str(c)+'>=0' for c in s[3]]))
        todo.append(s)
    for s in todo:
        if budget<=0: return 'open'
        key=(tuple(sorted(map(str,s[0]))),tuple(map(str,s[1])),tuple(sorted(s[2].items())))
        if seen.get(key,-1)>=budget: return 'open'
        res='open'
        for _,name,cases in moves(s):
            mark=len(log); log.append(name+' {'); r='proved'
            for c in cases:
                r=solve(c,S,budget-1,seen,log)
                if r!='proved': break
            if r=='proved': log.append('}'); res=r; break
            del log[mark:]
            if r!='open': return r
        if res!='proved': seen[key]=budget; return res
    return fin
def run(job):
    S,T=job; t0=time.time(); solve.end=t0+T; st=([F[k] for k in S],list(G[:4]),{0:1,1:601,2:601,3:601},[],4); r='open'; log=[]; B=0
    try:
        for B in range(1,12):
            log=[]; r=solve(st,set(S),B,{},log)
            if r!='open': break
    except Out: r='open'
    return S,r,B,time.time()-t0,log
if __name__=='__main__':
    from multiprocessing import Pool
    import resource; mb=600<<20
    J=[]
    for l in open(sys.argv[1]):
        p=l.split('|'); ids=[int(x) for x in (p[1] if len(p)>1 and not re.match(r'\s*\d',p[0]) else p[0]).split()]
        if ids: J.append((ids,float(sys.argv[4]) if len(sys.argv)>4 else 30))
    with Pool(int(sys.argv[3]),initializer=lambda:resource.setrlimit(resource.RLIMIT_AS,(mb,mb))) as W, open(sys.argv[2],'w') as o:
        for S,r,B,t,log in W.imap_unordered(run,J):
            o.write('%s | %s | depth %d %.2fs | %s\n'%(r if isinstance(r,str) else r[0],' '.join(map(str,S)),B,t,' ; '.join(log) if r=='proved' else r[1] if isinstance(r,tuple) else '')); o.flush()
