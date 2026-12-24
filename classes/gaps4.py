# gaps4 = gaps3 + two moves: JACOBI (variable-modulus Jacobi symbol, the argument of hard35.py/hard182.py) and
# RATIO split (u < K w certified by the LP: u = k w + r, 0 <= k < K, 0 <= r < w), VIETA descent (below). Otherwise as gaps3.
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
# Any-division mode: python gaps.py IN OUT workers SECONDS any [B]    IN lines: "f g ..." (c_open4.txt format).
#   Question: is there any solution at all? No coverage rule. Formula k is num-24*den=0 with den!=0 (den of the tree; an inner
#   zero denominator makes num=0 or den=0, so this is exact). Denominators travel with the state (nz): a case where one is
#   zero is dead, and a factor dividing one is dropped.
#   B=1: one run, all bounds 1. B>1 (default 601): four runs (slot = the number with bound 1, the others >=B). Together with
#   "bounded2 B-1 found nothing" (no solution with two numbers <B) four proved slots mean the pair is impossible.
#   Slot x: all four >=B, the part shared by the four slots; if it stays open, none of the four can be proved.
#   OUT: result | ids | slot | depth, time | trace or witness
import os,sys,re,time,itertools,random
for _v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[_v]='1'     # threads reserve GBs of address space
from flint import fmpz_mpoly_ctx,Ordering,fmpz_poly,fmpq_poly,fmpz,fmpq
NV=18; R=fmpz_mpoly_ctx.get(['a','b','c','d']+['t%d'%i for i in range(NV-4)],Ordering.lex); G=R.gens(); ONE=R.constant(1); ZERO=R.constant(0)
L_=open('f.txt').read().split('\n'); n=int(L_[0]); nm=[l.split()[0] for l in L_[1:n+1]]
P=[k for k in range(n) if '/' not in nm[k]]
CO=[list(map(int,l.split()[1:])) for l in L_[1:n+1]]
def poly(v): return R.from_dict({tuple([m>>i&1 for i in range(4)]+[0]*(NV-4)):c for m,c in enumerate(v) if c})
F={k:poly(CO[k][:16])-24*poly(CO[k][16:]) for k in range(n)}; DEN={k:poly(CO[k][16:]) for k in range(n)}
for k in P: assert F[k] in (eval(nm[k],{},dict(zip('abcd',G[:4])))-24,24-eval(nm[k],{},dict(zip('abcd',G[:4]))))
class Out(Exception): pass
from lpdead import certificate
LP=1; LPC={}
def lpdead(st):
    "True: a verified certificate shows the case (equations, side conditions, lower bounds) has no solution"
    eqs,sub,LO,co=st[0],st[1],st[2],st[3]; cons=list(co)
    for i,s_ in enumerate(sub):                         # a,b,c,d >= their bound, where substituted
        if s_!=G[i]: cons.append(s_-LO[i] if i in LO else s_-1)
    ps=eqs+cons; vs=sorted({v for p in ps for v in vars_(p)})
    if not vs or len(vs)>7 or any(p.total_degree()>5 or len(p)>60 for p in ps): return False
    cons=list({str(c):c for c in cons if not c.is_constant()}.values())
    key=(tuple(sorted(map(str,eqs))),tuple(sorted(map(str,cons))),tuple(LO[v] for v in vs))
    r=LPC.get(key)
    if r is None:
        sh={v:G[v]+LO[v] for v in vs}
        d=lambda p:{tuple(int(m[v]) for v in vs):int(c) for m,c in put(p,sh).to_dict().items()}
        big=max(LO[v] for v in vs)
        try: r=certificate([d(e) for e in eqs if e!=0],[d(c) for c in cons],[int(max(LO[v],big if v>=4 else 1)) for v in vs]) is not None
        except (OverflowError,MemoryError,ValueError,ZeroDivisionError): r=False
        if len(LPC)>50000: LPC.clear()
        LPC[key]=r
    return r
def put(p,m):
    "substitute {index: poly}"
    if not any(p.degrees()[i]>0 for i in m): return p
    return p.compose(*[m.get(i,G[i]) for i in range(NV)],ctx=R)
def vars_(p): return [i for i,e in enumerate(p.degrees()) if e>0]
SC={}; FC={}
def sign(p,LO):
    if len(p)>60: return sign0(p,LO)
    k=(tuple(p.to_dict().items()),tuple(LO[i] for i in vars_(p))); v=SC.get(k)
    if v is None:
        if len(SC)>20000: SC.clear()
        v=SC[k]=sign0(p,LO)
    return v
def factors(p):
    if len(p)>60: return [f for f,_ in p.factor()[1]]
    k=tuple(p.to_dict().items()); v=FC.get(k)
    if v is None:
        if len(FC)>20000: FC.clear()
        v=FC[k]=[f for f,_ in p.factor()[1]]
    return v
def sign0(p,LO):
    "+1/-1 if p>0/p<0 for all values >= the lower bounds, 2/-2 if only >=0/<=0, else 0"
    q=put(p,{i:G[i]+LO[i] for i in vars_(p)}).to_dict(); c0=int(q.get((0,)*NV,0))
    if all(c>0 for c in q.values()): return 1 if c0 else 2
    if all(c<0 for c in q.values()): return -1 if c0 else -2
    return 0
# state: eqs (each =0), sub (a,b,c,d as polynomials), LO (lower bounds), cons (each >=0), nv (next fresh variable), nz (each !=0)
def subst(st,m,LO2=None,cons=(),nv=None):
    eqs,sub,LO,co,n0,nz=st
    return ([put(e,m) for e in eqs],[put(s,m) for s in sub],dict(LO2 or LO),[put(c,m) for c in co]+list(cons),nv or n0,[put(z,m) for z in nz])
def simplify(st):
    "list of equivalent states ([] = dead)"
    eqs,sub,LO,co,nv,nz=st
    while True:
        new=[]; zs=[]
        for z in nz:
            if z==0: return []
            if z.is_constant(): continue
            for f in factors(z):
                if abs(sign(f,LO))!=1 and f not in zs and -f not in zs: zs.append(f)
        nz=zs
        for e in eqs:
            if e==0: continue
            if e.is_constant() or abs(sign(e,LO))==1: return []
            fs=[f for f in factors(e) if abs(sign(f,LO))!=1 and f not in nz and -f not in nz and not noroot(f,LO)]
            if not fs: return []
            if len(fs)>1:
                rest=[x for x in eqs if x is not e]; out=[]
                for f in fs: out+=simplify(([f]+rest,sub,LO,co,nv,nz))
                return out
            f=fs[0]
            if f not in new and -f not in new: new.append(f)
        eqs=new; keep=[]
        if any(divmod(z,e)[1]==0 for z in nz for e in eqs): return []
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
        if best is None: return [(eqs,sub,LO,co,nv,nz)]
        _,v,ex=best; eqs,sub,LO,co,nv,nz=subst((eqs,sub,LO,co,nv,nz),{v:ex},cons=[ex-LO[v]])
IMP=int(os.environ.get('IMP',0))     # prove 'no solution at all' for a division-free set (no coverage rule)
def covered(st,S):
    if ANY or IMP: return None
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
LINP=1.8    # priority of the linear-form sign split
GCDP=1.5     # priority of the gcd move (tested 1.5, 2.2, 2.9: 21, 17, 17 of 100 hard cases)
def gcdsplit(st,e,x,y):
    "x*A+y*B=0 with x=g*p, y=g*q, gcd(p,q)=1:  p | B and q | A, so B=p*k, A=-q*k (k any integer). Coprimality itself is not kept."
    nv=st[4]
    if nv+3>=NV: return None
    d=e.to_dict(); A=R.from_dict({tuple(m[i]-(i==x) for i in range(NV)):c for m,c in d.items() if m[x]})
    B=R.from_dict({tuple(m[i]-(i==y) for i in range(NV)):c for m,c in d.items() if not m[x]})
    g,p,q=G[nv],G[nv+1],G[nv+2]; m={x:g*p,y:g*q}; LO=dict(st[2]); LO.update({nv:1,nv+1:1,nv+2:1})
    s=subst(([f for f in st[0] if f is not e],)+st[1:],m,LO,[g*p-st[2][x],g*q-st[2][y]],nv+3); A=put(A,m); B=put(B,m)
    return tri(s,lambda k,L2,n2:([B-p*k,A+q*k]+s[0],s[1],L2,s[3],n2,s[5]))
def noroot(f,LO):
    "f irreducible in one variable: no integer root >= the bound"
    v=vars_(f)
    if len(v)!=1: return False
    v=v[0]; d=f.degrees()[v]
    if d>=2: return True
    c1=int(put(f-put(f,{v:ZERO}),{v:ONE}).leading_coefficient()); c0=int(put(f,{v:ZERO}).leading_coefficient()) if put(f,{v:ZERO})!=0 else 0
    return c0%c1!=0 or -c0//c1<LO[v]
def upoly(p,w):
    "polynomial in the single variable w -> fmpz_poly"
    cs=[0]*(p.degrees()[w]+1)
    for m,c in p.to_dict().items(): cs[m[w]]+=int(c)
    return fmpz_poly(cs)
def shifted_pos(p,W):
    "all coefficients of p(W+u) > 0"
    q=p(fmpz_poly([W,1])); return q!=0 and all(int(c)>0 for c in q.coeffs())
QMAX=4000
def squeeze_bound(e,v,w,lo):
    "integer v,w with e(v,w)=0 (degree 2 in v): returns W0 with no solution for w>=W0, or None"
    d=e.to_dict(); A=fmpz_poly([0]); B=fmpz_poly([0]); C=fmpz_poly([0])
    for m,c in d.items():
        t=fmpz_poly([0]*m[w]+[int(c)]); 
        if m[v]==2: A+=t
        elif m[v]==1: B+=t
        else: C+=t
    D=B*B-4*A*C
    if D.degree()<1: return None
    lc=int(D.coeffs()[-1])
    if lc<0:
        for W in (lo,)+tuple(lo<<k for k in range(1,22)):
            if shifted_pos(-D,W): return W
        return None
    if D.degree()%2: return None
    # N^2*D = Q^2 + R with deg R < deg Q: top half of the square root of D, by undetermined coefficients
    import math
    from fractions import Fraction as Fr
    k=D.degree()//2; Dc=[int(c) for c in D.coeffs()]; N0=1
    t=math.isqrt(lc)
    if t*t!=lc: return None        # not a square leading coefficient: Pell-type, D can be a square infinitely often
    Q=[Fr(0)]*(k+1); Q[k]=Fr(t)
    for j in range(k-1,-1,-1):
        s_=sum(Q[i]*Q[k+j-i] for i in range(j+1,k+1) if j<k+j-i<=k)
        Q[j]=(Dc[k+j]-s_)/(2*Q[k])
    den=1
    for c in Q: den=den*c.denominator//math.gcd(den,c.denominator)
    D=fmpz_poly(Dc); N0=N0*den*den; den2=den
    Qz=fmpz_poly([int(c*den) for c in Q]); M=fmpz_poly([den*den])*D; Rz=M-Qz*Qz
    if Rz==0 or Rz.degree()>=Qz.degree(): return None
    if int(Qz.coeffs()[-1])<0: Qz=-Qz
    for W in (lo,)+tuple(lo<<k for k in range(1,22)):
        if not shifted_pos(Qz,W): continue
        if shifted_pos(Rz,W) and shifted_pos(2*Qz+1-Rz,W): return W
        if shifted_pos(-Rz,W) and shifted_pos(2*Qz-1+Rz,W): return W
    return None
TOPF=1.7; TC={}
def topfactors(e):
    "factors of the weighted top forms of e (weights 0,1,2): the parts that can cancel when the variables are large"
    vs=vars_(e)
    if len(vs)>5 or len(e)<3 or len(e)>60: return []
    key=tuple(e.to_dict().items()); r=TC.get(key)
    if r is None:
        d=[(tuple(int(m[v]) for v in vs),m,c) for m,c in e.to_dict().items()]; tops={}; r=[]
        for w in itertools.product((0,1,2),repeat=len(vs)):
            if not any(w): continue
            vals=[sum(a*b for a,b in zip(w,x)) for x,_,_ in d]; hi=max(vals); sel=tuple(i for i,v in enumerate(vals) if v==hi)
            if len(sel)>1: tops[sel]=1
        for sel in tops:
            for f in factors(R.from_dict({d[i][1]:d[i][2] for i in sel})):
                if len(f)>=2 and f not in r and -f not in r: r.append(f)
        r.sort(key=lambda f:(f.total_degree(),len(f),str(f)))
        if len(TC)>20000: TC.clear()
        TC[key]=r
    return r
MODS=(2,3,4,5,7,8,9,11,13,16,24,25,27,32)
MC={}
def modfree(eqs):
    "a modulus for which the equations have no common solution in residues (so none in integers), or None"
    key=tuple(sorted(str(e) for e in eqs))
    if key in MC: return MC[key]
    vs=sorted({v for e in eqs for v in vars_(e)}); r=None
    T=[[([int(m[v]) for v in vs],int(c)) for m,c in e.to_dict().items()] for e in eqs]
    for M in MODS:
        if M**len(vs)>40000: continue
        for x in itertools.product(range(M),repeat=len(vs)):
            for t in T:
                z=0
                for es,c in t:
                    for xi,ei in zip(x,es):
                        if ei: c*=xi**ei
                    z+=c
                if z%M: break
            else: break
        else: r=M; break
    if len(MC)>50000: MC.clear()
    MC[key]=r
    return r
def formdead(e,LO):
    "e irreducible, homogeneous of degree >=2 in two variables (one of them >=1): e=0 would give a rational root"
    vs=vars_(e)
    if len(vs)!=2 or max(LO[v] for v in vs)<1: return False
    ms=[m for m in e.to_dict()]
    d={sum(m) for m in ms}
    if len(d)!=1 or d.pop()<2: return False
    f=e.factor()[1]
    return len(f)==1 and f[0][1]==1

VIETA = int(os.environ.get('VIETA', 1))
def _vjump(e, x):
    "e = A x^2 + B x + C with -B/A in Z[vars] and C/A > 0 on the case: returns q = x + x' (a polynomial), else None"
    if e.degrees()[x] != 2: return None
    d = e.to_dict(); parts = {0: {}, 1: {}, 2: {}}
    for m, c in d.items(): parts[m[x]][tuple(0 if i == x else t for i, t in enumerate(m))] = c
    A, B, C = (R.from_dict(parts[k]) if parts[k] else ZERO for k in (2, 1, 0))
    return A, B, C
def vieta_moves(st):
    """Vieta descent on one equation E, quadratic in x (and maybe y), jump integral and positive. The new case keeps E,
    what does not involve x, y, and x, y >= 1, plus x <= x' (q - 2x >= 0; q = x + x' = -B/A) and the same for y.
    Sound: the kept system is a relaxation, its solutions with the other variables fixed are closed under the jumps,
    and one with x + y minimal satisfies x <= x', y <= y'."""
    eqs, sub, LO, co, nv, nz = st; out = []
    for e in eqs:
        vs = vars_(e)
        others = [f for f in eqs if f is not e]
        for x, y in itertools.permutations(vs, 2):
            if x > y and e.degrees()[y] == 2: continue      # each unordered pair once when both are quadratic
            qs = []
            for z in ((x, y) if e.degrees()[y] == 2 else (x,)):
                r = _vjump(e, z)
                if r is None: qs = None; break
                A, B, C = r
                if A == 0: qs = None; break
                qd, rm = divmod(-B, A)
                if rm != 0: qs = None; break
                sA, sC = sign(A, {**LO, x: 1, y: 1}), sign(C, {**LO, x: 1, y: 1})
                if not (sA in (1, -1) and sA == sC): qs = None; break
                qs.append((z, qd))
            if not qs: continue
            zs = {z for z, _ in qs} | {x, y}
            keep = lambda p: not any(p.degrees()[z] for z in zs)
            new_co = [c for c in co if keep(c)] + [q - 2*G[z] for z, q in qs]
            if any(str(c) == str(q - 2*G[z]) for c in co for z, q in qs): continue   # already applied on this branch
            L2 = dict(LO); 
            for z in zs: L2[z] = 1
            st2 = ([e] + [f for f in others if keep(f)], sub, L2, new_co, nv, [z_ for z_ in nz if keep(z_)])
            out.append((1.2, 'vieta %s' % ','.join(N_(z) for z, _ in qs), [st2]))
    return out
def N_(v): return 'abcd'[v] if v < 4 else 't%d' % (v - 4)
def upper(st,v,N):
    "certified: v <= N in this case"
    return lpdead((st[0],st[1],st[2],list(st[3])+[G[v]-(N+1)])+st[4:])
def moves(st):
    eqs,sub,LO,co,nv,nz=st; out=[]; live=sorted({v for e in (eqs or co) for v in vars_(e)}); N=lambda v:R.gens() and ('abcd'[v] if v<4 else 't%d'%(v-4))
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
    if QMAX:   # discriminant squeeze on an equation in two variables, quadratic in one of them
        for e in eqs:
            vs=vars_(e)
            if len(vs)!=2: continue
            for v,w in (vs,vs[::-1]):
                if e.degrees()[v]!=2 or LO[w]<1: continue
                try: W0=squeeze_bound(e,v,w,LO[w])
                except Exception: W0=None
                if W0 is not None and W0-LO[w]<=QMAX:
                    out.append((0.5,'squeeze %s<%d'%(N(w),W0),[subst(st,{w:R.constant(t)}) for t in range(LO[w],W0)])); break
    if LINP:   # sign split on a linear form Q that is the coefficient of some variable: Q=0 | Q=k | Q=-k (k>=1)
        seen_q=[]
        for e in eqs+co:
            for v in vars_(e):
                if e.degrees()[v]!=1: continue
                Q=put(e-put(e,{v:ZERO}),{v:ONE})
                if Q.total_degree()!=1 or len(Q)<2 or Q in seen_q or -Q in seen_q: continue
                for u in vars_(Q):
                    rest=put(Q,{u:ZERO}); sg=1 if Q-rest==G[u] else -1 if Q-rest==-G[u] else 0
                    if not sg or LO[u]<1: continue
                    seen_q.append(Q)
                    def mk(k,LO2,n2,u=u,rest=rest,sg=sg):
                        ex=(k-rest)*sg; return subst(st,{u:ex},LO2,[ex-LO[u]],n2)
                    t=tri(st,mk)
                    if t: out.append((LINP,'sign of %s'%Q,t))
                    break
    if TOPF:   # sign split on a factor Q of a top form: Q=0 | Q=k | Q=-k (k>=1), solved for a variable with coefficient +-1
        done_q=[]
        for e in eqs:
            for Q in topfactors(e):
                if Q in done_q or -Q in done_q or abs(sign(Q,LO)) in (1,2): continue
                done_q.append(Q)
                for u in vars_(Q):
                    rest=put(Q,{u:ZERO}); sg=1 if Q-rest==G[u] else -1 if Q-rest==-G[u] else 0
                    if not sg or LO[u]<1: continue
                    def mk(k,LO2,n2,u=u,rest=rest,sg=sg):
                        ex=(k-rest)*sg; return subst(st,{u:ex},LO2,[ex-LO[u]],n2)
                    t=tri(st,mk)
                    if t: out.append((TOPF,'sign of %s'%Q,t))
                    break
    # elimination: e1 = A*v+B, e2 = C*v+D  give  A*D-B*C = 0
    for e1,e2 in itertools.combinations(eqs,2):
        for v in vars_(e1):
            if e1.degrees()[v]!=1 or e2.degrees()[v]!=1: continue
            B=put(e1,{v:ZERO}); A=put(e1-B,{v:ONE}); D=put(e2,{v:ZERO}); C=put(e2-D,{v:ONE}); h=A*D-B*C
            if h!=0 and len(h)<=40 and not any(divmod(h,e)[1]==0 for e in eqs):
                out.append((0.3,'elim %s'%N(v),[(eqs+[h],sub,LO,co,nv,nz)]))
    for v in live:    # a variable the LP certificate bounds: try each value
        if LO[v]>1: continue
        for top in (30,200):
            if upper(st,v,top):
                out.append((0.6,'%s<=%d'%(N(v),top),[subst(st,{v:R.constant(t)}) for t in range(LO[v],top+1)])); break
    if GCDP: 
        for e in eqs:
            ms=list(e.to_dict()); vs=[v for v in vars_(e) if LO[v]>=1]
            for x,y in itertools.combinations(vs,2):
                if all(m[x] or m[y] for m in ms) and not all(m[x] for m in ms) and not all(m[y] for m in ms):
                    t=gcdsplit(st,e,x,y)
                    if t: out.append((GCDP,'gcd %s,%s'%(N(x),N(y)),t))
    if RATIO and nv<NV:   # ratio split: the LP certifies u <= K w - 1; then u = k w + r, k = 0..K-1, 0 <= r <= w - 1
        together={(u,w) for e in eqs for u in vars_(e) for w in vars_(e) if u!=w and u<4 and w<4}
        if sum(1 for c in co if len(c)==3 and c.total_degree()==1)>=1: together=set()   # one ratio split per branch
        for u,w in sorted(together):
            if LO[u]<1 or LO[w]<1: continue
            K=RATIO
            if not lpdead((eqs,sub,LO,list(co)+[G[u]-K*G[w]],nv,nz)): continue
            r=G[nv]; L2=dict(LO); L2[nv]=0; cases=[]
            for k in range(K):
                ex=G[w]*k+r; cases.append(subst(st,{u:ex},L2,[ex-LO[u],G[w]-1-r],nv+1))
            out.append((2.2,'%s < %d %s'%(N(u),K,N(w)),cases))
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
                t=tri(st,lambda m,LO2,n2:([u*m+r]+eqs,sub,LO2,co,n2,nz))
                if t: out.append((3.5,'(%s) | %s'%(u,r),t))
    if VIETA: out += vieta_moves(st)
    out.sort(key=lambda m:m[0]); return out
ANY=False
def hits(k,x):
    N=D=0
    for m in range(16):
        p=1
        for i in range(4):
            if m>>i&1: p*=x[i]
        N+=CO[k][m]*p; D+=CO[k][m+16]*p
    return D!=0 and N==24*D
def point(st,S):
    "no equation left: look for a point meeting the side conditions, checked exactly on the original formulas"
    sub,LO=st[1],st[2]; vs=sorted({v for p in sub+st[3] for v in vars_(p)}); rng=random.Random(1)
    for t in range(400):
        val={v:LO[v]+(t if t<4 else rng.randrange(1<<rng.randrange(1,24))) for v in vs}
        x=[int(put(p,{v:R.constant(c) for v,c in val.items()}).leading_coefficient()) if p!=0 else 0 for p in sub]
        if min(x)>=1 and all(hits(k,x) for k in S): return x
    return None

from sympy.functions.combinatorial.numbers import jacobi_symbol
from math import gcd as _gcd
def jac_all(al, be, Dl, xlo):
    """True if the Jacobi symbol (Dl|n) = -1 for n = |al x + be| at every integer x >= xlo. (Dl|n) on odd n > 0 has
    period 4|Dl|; the x with al x + be <= 0 are finitely many and checked one by one (any n = 0 or even: False)."""
    if al < 0: al, be = -al, -be
    if al == 0 or Dl == 0: return False
    x = xlo
    while al*x + be <= 0:
        n = -(al*x + be)
        if n == 0 or n % 2 == 0 or jacobi_symbol(Dl % n, n) != -1: return False
        x += 1
        if x - xlo > 10**5: return False
    P = 4*abs(Dl); per = P//_gcd(al, P)
    if per > 2*10**5: return False
    for y in range(x, x + per):
        n = al*y + be
        if n % 2 == 0 or jacobi_symbol(Dl % n, n) != -1: return False
    return True
JC = {}
def jacdead(eqs, LO):
    key = (tuple(sorted(str(e) for e in eqs)), tuple(sorted((v, LO[v]) for e in eqs for v in vars_(e))))
    if key in JC: return JC[key]
    if len(JC) > 50000: JC.clear()
    r = JC[key] = _jacdead(eqs, LO)
    return r
def _jacdead(eqs, LO):
    """e = u m + r with u = al x + be (constants al, be; x != m): u | r, so u | rt where al^k r = rt (mod u) and
    rt = sum_i r_i al^(k-i) (-be)^i is free of x. If rt is a quadratic in one variable y with discriminant Dl and
    (Dl|n) = -1 for every value n = |u| (x >= LO[x]): every odd prime p | n has (Dl|p) != -1 since 4A rt = (2Ay+B)^2 - Dl,
    while (Dl|n) = -1 gives a prime p | n with (Dl|p) = -1. Dead."""
    for e in eqs:
        dg = e.degrees()
        for m in vars_(e):
            if dg[m] != 1: continue
            r = put(e, {m: ZERO}); u0 = put(e - r, {m: ONE})
            if r.degrees()[m]: continue
            for u in factors(u0):         # any factor u of the coefficient: u | u0 | r
                J = _jac1(u, r, m, LO)
                if J: return J
    return None
def _jac1(u, r, m, LO):
            if u.total_degree() != 1 or len(vars_(u)) != 1: return None
            x = vars_(u)[0]; be = int(put(u, {x: ZERO}).leading_coefficient()) if put(u, {x: ZERO}) != 0 else 0
            al = int(put(u - put(u, {x: ZERO}), {x: ONE}).leading_coefficient())
            k = r.degrees()[x]; rt = ZERO
            for i in range(k + 1):
                ri = R.from_dict({tuple(0 if j == x else t for j, t in enumerate(mo)): c for mo, c in r.to_dict().items() if mo[x] == i})
                rt += ri*(al**(k - i))*((-be)**i)
            vs = vars_(rt)
            if len(vs) != 1 or rt.degrees()[vs[0]] != 2: return None
            y = vs[0]; d = {mo[y]: int(c) for mo, c in rt.to_dict().items()}
            A, B, C = d.get(2, 0), d.get(1, 0), d.get(0, 0); Dl = B*B - 4*A*C
            if _isq(Dl): return None
            if jac_all(al, be, Dl, LO[x]): return '%s | %s, Dl=%d' % (u, rt, Dl)
            return None
def _isq(n):
    from math import isqrt
    return n >= 0 and isqrt(n)**2 == n
RATIO = int(os.environ.get('RATIO', 24))   # 0 disables the ratio split
def solve(st,S,budget,seen,log):
    "returns 'proved', 'open' or ('family',...)"
    if time.time()>solve.end: raise Out()
    fin='proved'; todo=[]
    for s in simplify(st):
        k=covered(s,S)
        if k is not None: log.append('covered by %d %s: (%s)'%(k,nm[k],', '.join(map(str,s[1])))); continue
        if ANY and not s[0]:
            w=point(s,S)
            if w: return ('witness',' '.join(map(str,w)))
        if (ANY or IMP) and LP and lpdead(s): log.append('lp'); continue
        if (ANY or IMP) and s[0]:
            if any(formdead(e,s[2]) for e in s[0]): log.append('form'); continue
            M=modfree(s[0])
            if M: log.append('mod %d'%M); continue
            J=jacdead(s[0],s[2])
            if J: log.append('jacobi %s'%J); continue
        if not ANY and not s[0]: return ('family','(%s) with %s'%(', '.join(map(str,s[1])),[str(c)+'>=0' for c in s[3]]))
        todo.append(s)
    for s in todo:
        if budget<=0: return 'open'
        key=(tuple(sorted(map(str,s[0]))),tuple(map(str,s[1])),tuple(sorted(s[2].items())))
        if seen.get(key,-1)>=budget: return 'open'
        res='open'
        for _,name,cases in moves(s):
            mark=len(log); log.append(name+' {'); r='proved'
            for c in cases:
                try: r=solve(c,S,budget-1,seen,log)
                except (OverflowError,MemoryError): r='open'      # FLINT cannot factor it: undecided, never proved
                if r!='proved': break
            if r=='proved': log.append('}'); res=r; break
            del log[mark:]
            if r!='open': return r
        if res!='proved': seen[key]=budget; return res
    return fin
def run(job):
    S,T,lo=job; t0=time.time(); solve.end=t0+T; st=([F[k] for k in S],list(G[:4]),dict(enumerate(lo)),[],4,[DEN[k] for k in S]); r='open'; log=[]; B=0
    try:
        for B in range(1,12):
            log=[]; r=solve(st,set(S),B,{},log)
            if r!='open': break
    except (Out,OverflowError,MemoryError): r='open'
    return S,r,B,time.time()-t0,log,lo
if __name__=='__main__':
    import os,multiprocessing,multiprocessing.connection
    import resource; mb=int(os.environ.get('MB',900 if len(sys.argv)>5 else 600))<<20; J=[]; ANY=len(sys.argv)>5 and sys.argv[5]=='any'; B0=int(sys.argv[6]) if len(sys.argv)>6 else 601
    for l in open(sys.argv[1]):
        if ANY:
            w=l.split(); only='abcdx'.find(w[2]) if len(w)>2 and B0>1 else -1      # third column a-d: only that slot
            for s in ([only] if only>=0 else range(4 if B0>1 else 1)): J.append(([int(x) for x in l.split()[:2]],float(sys.argv[4]),tuple(1 if i==s else B0 for i in range(4))))
            continue
        p=l.split('|'); ids=[int(x) for x in (p[1] if len(p)>1 and not re.match(r'\s*\d',p[0]) else p[0]).split()]
        if ids: J.append((ids,float(sys.argv[4]) if len(sys.argv)>4 else 30,(1,601,601,601)))
    def child(job,c):
        resource.setrlimit(resource.RLIMIT_AS,(mb,mb)); os.dup2(os.open(os.devnull,os.O_WRONLY),2); c.send(run(job)); c.close()
    # one process per job: FLINT aborts the process when memory runs out, which then only leaves this job open
    J=J[::-1]; W={}; fork=multiprocessing.get_context('fork')
    with open(sys.argv[2],'w') as o:
        while J or W:
            while J and len(W)<int(sys.argv[3]):
                a,b=fork.Pipe(False); q=fork.Process(target=child,args=(J[-1],b)); q.start(); b.close(); W[a]=(q,J.pop())
            for a in multiprocessing.connection.wait(list(W)):
                q,(S,T,lo)=W.pop(a)
                try: S,r,B,t,log,lo=a.recv()
                except EOFError: r,B,t,log='open',-1,0,[]       # died: undecided
                a.close(); q.join()
                o.write('%s | %s |%s depth %d %.2fs | %s\n'%(r if isinstance(r,str) else r[0],' '.join(map(str,S)),' slot %s |'%('abcd'[lo.index(1)] if 1 in lo else 'x') if ANY else '',B,t,' ; '.join(log) if r=='proved' else r[1] if isinstance(r,tuple) else '')); o.flush()
