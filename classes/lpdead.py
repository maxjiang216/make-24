# Exact "this case has no solution" test for gaps2.py:  eqs = 0, cons >= 0, every variable t >= LO[t].
# Certificate (all in u = t-LO >= 0, m a monomial in u):
#     sum mu*m*e  +  sum lam*m*c  <=  -1  coefficientwise,   mu any sign, lam >= 0, c a constraint or a product of two.
# At a solution the left side is >= 0 and coefficientwise <= -1 means it is <= -1: contradiction.
# The LP (floating point) only proposes the support; the multipliers are recomputed and checked in exact rationals.
import itertools
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
MAXCOL=4000
def monos(k,d):
    "exponent tuples in k variables of total degree <= d"
    if k==0: yield (); return
    for e in range(d+1):
        for r in monos(k-1,d-e): yield (e,)+r
def mul(p,q):
    r={}
    for m,c in p.items():
        for n,d in q.items():
            s=tuple(x+y for x,y in zip(m,n)); r[s]=r.get(s,0)+c*d
    return r
def solve_exact(rows,n):
    "rows: list of (dict col->Fraction, rhs). returns a solution (free columns 0) or None"
    piv={}
    for r,b in rows:
        r=dict(r)
        for j in [j for j in r if j in piv]:
            f=r.pop(j,0)
            if not f: continue
            pr,pb=piv[j]; b-=f*pb
            for l,v in pr.items():
                r[l]=r.get(l,0)-f*v
                if not r[l]: del r[l]
        if not r:
            if b: return None
            continue
        j=min(r,key=lambda l:(abs(r[l].numerator)+r[l].denominator,l)); f=r.pop(j); r={l:v/f for l,v in r.items()}; b=b/f
        for i,(pr,pb) in list(piv.items()):
            g=pr.pop(j,0)
            if g:
                for l,v in r.items():
                    pr[l]=pr.get(l,0)-g*v
                    if not pr[l]: del pr[l]
                piv[i]=(pr,pb-g*b)
        piv[j]=(r,b)
    x=[Fraction(0)]*n
    for j,(r,b) in piv.items(): x[j]=b
    return x
def certificate(eqs,cons,scale,extra=1):
    """eqs, cons: dicts {exponent tuple: int} in the shifted variables; scale: typical size of each variable.
    returns [(kind,index,monomial,multiplier)] or None"""
    k=len(scale); polys=eqs+cons
    if not polys or k==0: return None
    deg=lambda p:max(map(sum,p))
    D=max(2,max(map(deg,polys)))+extra
    gens=[('e',i,p) for i,p in enumerate(eqs)]+[('c',i,p) for i,p in enumerate(cons)]
    if len(cons)<=10:
        for i,j in itertools.combinations_with_replacement(range(len(cons)),2):
            if deg(cons[i])+deg(cons[j])<=D: gens.append(('cc',(i,j),mul(cons[i],cons[j])))
    cols=[]
    for kind,i,p in gens:
        for m in monos(k,D-deg(p)):
            q={tuple(x+y for x,y in zip(m,n)):c for n,c in p.items()}
            cols.append((kind,i,m,q))
            if len(cols)>MAXCOL: return None
    rows={(0,)*k:0}
    for col in cols:
        for a in col[3]:
            if a not in rows: rows[a]=len(rows)
    S=[max(1,s) for s in scale]
    def sz(a):
        r=1.0
        for s,e in zip(S,a): r*=float(s)**e
        return r
    rs={a:sz(a) for a in rows}
    data=[]; ri=[]; ci=[]; norm=[]; obj=[]; bounds=[]; back=[]
    for j,(kind,i,m,q) in enumerate(cols):
        sm=sz(m); v=[(rows[a],c*rs[a]/sm) for a,c in q.items() if c]; nr=max(abs(x) for _,x in v) or 1.0
        for sgn in ((1,-1) if kind=='e' else (1,)):
            n=len(obj)
            for r,x in v: ri.append(r); ci.append(n); data.append(sgn*x/nr)
            obj.append(1.0); back.append((j,sgn))
        norm.append(nr)
    ri=np.array(ri); ci=np.array(ci); data=np.array(data,dtype=float); nr_,nc_=len(rows),len(obj)
    R_=np.ones(nr_); C_=np.ones(nc_)
    for _ in range(8):     # geometric-mean equilibration (positive diagonal scaling keeps feasibility and supports)
        for idx,n_,F_ in ((ri,nr_,R_),(ci,nc_,C_)):
            v=np.abs(data*R_[ri]*C_[ci]); hi=np.zeros(n_); lo_=np.full(n_,np.inf)
            np.maximum.at(hi,idx,v); np.minimum.at(lo_,idx,v)
            m_=hi>0; F_[m_]/=np.sqrt(hi[m_]*lo_[m_])
    A=csc_matrix((data*R_[ri]*C_[ci],(ri,ci)),shape=(nr_,nc_)); b=np.zeros(nr_); r0=rows[(0,)*k]; b[r0]=-1.0
    R_/=R_[r0]; A=csc_matrix((data*R_[ri]*C_[ci],(ri,ci)),shape=(nr_,nc_))
    try: r=linprog(obj,A_ub=A,b_ub=b,bounds=(0,None),method='highs',options={'time_limit':0.5,'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
    except ValueError: return None
    if r.status!=0: return None
    sup=sorted({back[n][0] for n in range(len(obj)) if r.x[n]>1e-9})
    if len(sup)>400: return None
    act=np.abs(b-A@r.x); tight=np.flatnonzero(act<1e-9)
    names=list(rows)
    sysrows=[]
    for t in tight:
        a=names[t]; row={l:Fraction(cols[j][3][a]) for l,j in enumerate(sup) if a in cols[j][3]}
        sysrows.append((row,Fraction(-1) if t==rows[(0,)*k] else Fraction(0)))
    x=solve_exact(sysrows,len(sup))
    if x is None: return None
    # exact check
    tot={}
    for l,j in enumerate(sup):
        kind,i,m,q=cols[j]
        if kind!='e' and x[l]<0: return None
        for a,c in q.items(): tot[a]=tot.get(a,0)+x[l]*c
    if tot.get((0,)*k,0)>-1 or any(v>0 for a,v in tot.items() if any(a)): return None
    return [(cols[j][0],cols[j][1],cols[j][2],x[l]) for l,j in enumerate(sup) if x[l]]
