# Export gaps.py proofs (division-free "never alone" rules: a>=1, b,c,d>=601, the formulas of S all 24 => another formula is 24)
# as Lean 4 theorems that replay the solver step by step, so Lean checks every step:
#   simplify substitution v = ex     -> linear_combination, subst
#   factor dropping / factor split   -> mul_eq_zero, pow_eq_zero_iff; sign-definite factors refuted by a sign proof
#   gap, bound, mod case splits      -> rcases on lt_trichotomy / omega, fresh variables t0, t1, ... named as in the solver
#   covered by formula k             -> linear_combination q * h (q from exact polynomial division)
#   sign proof (p > 0 or p < 0 for all variables >= their bounds): shift each variable to L + (y : ℕ), ring_nf, positivity
# usage: python leanexp.py IN OUT.lean        IN: nd_gaps.txt-style lines "proved | ids | ..."
import sys,time,re
import gaps
from gaps import vars_,put,sign,G,R,ZERO,F,nm
gaps.LINP=gaps.GCDP=gaps.QMAX=0     # the division-free proofs need only the original moves
NAMES=['a','b','c','d']+['t%d'%i for i in range(gaps.NV-4)]
class Unsupported(Exception): pass
def P(p): return '(%s)'%p
def indent(L,k=2): return [' '*k+l for l in L]
def bullet(L): return ['· '+L[0]]+indent(L[1:])
def sgn_goal(p,LO,want):
    "lines proving the goal 0 < p (want=1) or p < 0 (want=-1)"
    out=['obtain ⟨y_{0}, rfl⟩ : ∃ y_{0} : ℕ, {0} = {1} + (y_{0} : ℤ) := ⟨({0} - {1}).toNat, by omega⟩'.format(NAMES[v],LO[v]) for v in vars_(p)]
    return out+(['ring_nf','positivity'] if want==1 else ['rw [← neg_pos]','ring_nf','positivity'])
def refute_eq(e,LO,hn):
    "e is sign-definite or a nonzero constant, hn : e = 0"
    if e.is_constant(): return ['exfalso','norm_num at %s'%hn]
    s=sign(e,LO); assert abs(s)==1
    return ['exfalso','have hs : %s %s := by'%(('0 < '+P(e)) if s==1 else (P(e)+' < 0'),'')]+indent(sgn_goal(e,LO,s))+['linarith']
class Ctx:
    def __init__(s,S): s.S=S; s.n=0; s.used=[]
    def fresh(s,p='h'): s.n+=1; return '%s%d'%(p,s.n)
def solved(st,S,B):
    gaps.solve.end=time.time()+20
    try: return gaps.solve(st,set(S),B,{},[])=='proved'
    except gaps.Out: return False
def prove(sub,LO,nv,hyps,co,ctx,B):
    """hyps: [(lean name, poly)] equations = 0; co: polys >= 0 (implied by the Lean context); returns tactic lines"""
    while True:
        new=[]
        for i,(hn,e) in enumerate(hyps):
            if e==0: continue
            if e.is_constant() or abs(sign(e,LO))==1: return refute_eq(e,LO,hn)
            c0,fs=e.factor(); c0=int(c0); fs=list(fs)
            if len(fs)==1 and fs[0][1]==1 and abs(c0)==1:
                if abs(sign(fs[0][0],LO))==1: return refute_eq(e,LO,hn)
                if not any(f==e or f==-e for _,f in new): new.append((hn,e))
                continue
            # e = c0 * f1^m1 * ... * fn^mn: branch over the factors (right-nested product)
            hp=ctx.fresh(); prod=' * '.join('%s^%d'%(P(f),m) for f,m in fs)
            L=['have %s : (%d:ℤ) * (%s) = 0 := by linear_combination %s'%(hp,c0,prod if len(fs)==1 else ' * '.join('(%s^%d)'%(P(f),m) for f,m in fs[:1])+' * ('+' * '.join('%s^%d'%(P(f),m) for f,m in fs[1:])+')' if len(fs)==2 else prod,hn)]
            # simpler and robust: rewrite via an explicit right-nested product
            def nest(j): return '%s^%d'%(P(fs[j][0]),fs[j][1]) if j==len(fs)-1 else '%s^%d * (%s)'%(P(fs[j][0]),fs[j][1],nest(j+1))
            L=['have %s : (%d:ℤ) * (%s) = 0 := by linear_combination %s'%(hp,c0,nest(0),hn),
               'replace %s := (mul_eq_zero.1 %s).resolve_left (by norm_num)'%(hp,hp)]
            others=[x for j,x in enumerate(hyps) if j!=i]
            for j,(f,m) in enumerate(fs):
                last=j==len(fs)-1; hz=ctx.fresh('z')
                if not last: L.append('rcases mul_eq_zero.1 %s with %s | %s'%(hp,hz,hp))
                else: L.append('have %s := %s'%(hz,hp))
                body=['replace %s : %s = 0 := pow_eq_zero_iff (by norm_num) |>.1 %s'%(hz,P(f),hz)]
                if abs(sign(f,LO))==1: body+=refute_eq(f,LO,hz)
                else: body+=prove(sub,LO,nv,[(hz,f)]+others,co,ctx,B)
                L+=bullet(body) if not last else body
            return L
        hyps=new; keep=[]
        for c in co:
            s=sign(c,LO) if not c.is_constant() else (2 if int(c.leading_coefficient() if c!=0 else 0)>=0 else -1)
            if s==-1:
                if c.is_constant(): return ['exfalso','linarith']
                return ['exfalso','have hs : %s < 0 := by'%P(c)]+indent(sgn_goal(c,LO,-1))+['nlinarith']
            if s<=0: keep.append(c)
        co=keep; best=None
        for hn,e in hyps:
            dg=e.degrees()
            for v in vars_(e):
                if dg[v]!=1: continue
                rest=put(e,{v:ZERO}); cf=e-rest; s=1 if cf==G[v] else -1 if cf==-G[v] else 0
                if s and (best is None or len(rest.to_dict())<best[0]): best=(len(rest.to_dict()),v,rest*(-s),hn,s)
        if best is None: break
        _,v,ex,hn,s=best; hv=ctx.fresh('hv'); m={v:ex}
        pre=['have %s : %s = %s := by linear_combination %d * %s'%(hv,NAMES[v],P(ex),s,hn),'subst %s'%NAMES[v]]
        return pre+prove([put(x,m) for x in sub],LO,nv,[(h,put(e,m)) for h,e in hyps],[put(c,m) for c in co]+[ex-LO[v]],ctx,B)
    eqs=[e for _,e in hyps]; st=(eqs,sub,LO,co,nv,[]); msub=dict(enumerate(sub))
    for k in gaps.P:
        if k in ctx.S: continue
        h=put(F[k],msub)
        if h==0: return ['@@COVER %d|0|-@@'%k]+[ctx.used.append(k) or ''][:0]
        for hn,e in hyps:
            q,r=divmod(h,e)
            if r==0: ctx.used.append(k); return ['@@COVER %d|%s|%s@@'%(k,q,hn)]
    if not eqs: raise Unsupported('family')
    for _,name,cases in gaps.moves(st):
        if not all(solved(c,ctx.S,B-1) for c in cases): continue
        def go(ci,m,newco,lo2=None,nv2=None):
            c=cases[ci]; return prove(c[1],c[2],c[4],[(h,put(e,m)) for h,e in hyps],[put(x,m) for x in co]+newco,ctx,B-1)
        if name.startswith('gap '):
            u,v=[NAMES.index(x) for x in name[4:].split(',')]; t=NAMES[nv]; U,V=NAMES[u],NAMES[v]
            mk='obtain ⟨{0}, h{0}, rfl⟩ : ∃ {0}, 1 ≤ {0} ∧ {1} = {2} + {0} := ⟨{1} - {2}, by omega, by ring⟩'
            b3=[mk.format(t,V,U)]+go(2,{v:G[u]+G[nv]},[G[u]+G[nv]-LO[v]])
            b1=['subst %s'%U]+go(0,{u:G[v]},[])
            b2=[mk.format(t,U,V)]+go(1,{u:G[v]+G[nv]},[G[v]+G[nv]-LO[u]])
            return ['rcases lt_trichotomy %s %s with hg | hg | hg'%(U,V)]+bullet(b3)+bullet(b1)+bullet(b2)
        if name.endswith(' or more'):
            v=NAMES.index(name.split('=')[0]); L0=LO[v]
            b1=['subst hb']+go(0,{v:R.constant(L0)},[]); b2=['skip']+go(1,{},[])
            return ['rcases (show %s = %d ∨ %d ≤ %s by omega) with hb | hb'%(NAMES[v],L0,L0+1,NAMES[v])]+bullet(b1)+bullet(b2)
        if ' mod ' in name:
            vn,rest=name.split(' = ',1); rs,xn=rest.rsplit(' mod ',1); v=NAMES.index(vn); x=NAMES.index(xn); found=None
            for hn,e in hyps:
                if x not in vars_(e): continue
                h=put(e,{x:ZERO}); r0=put(h,{v:ZERO}); s=1 if h-r0==G[v] else -1 if h-r0==-G[v] else 0
                if s and str(r0*(-s))==rs: found=(hn,e,h,r0,s); break
            if not found: raise Unsupported('mod source')
            hn,e,h,r0,s=found; Gq,Gr=divmod(e-h,G[x]); assert Gr==0; K=-s*Gq; rp=-s*r0; t=NAMES[nv]
            L=['obtain ⟨k, hk⟩ : ∃ k : ℤ, %s = %s + %s * k := ⟨%s, by linear_combination %d * %s⟩'%(vn,P(rp),xn,P(K),s,hn),
               'rcases lt_trichotomy k 0 with hk0 | hk0 | hk0']
            def br(sg,ci):
                if sg: b=['obtain ⟨{0}, h{0}, hkt⟩ : ∃ {0}, 1 ≤ {0} ∧ k = {1} := ⟨{2}, by omega, by ring⟩'.format(t,('-'+t) if sg<0 else t,'-k' if sg<0 else 'k'),'subst k']
                else: b=['subst hk0']
                ex=rp+G[x]*(G[nv]*sg if sg else ZERO)
                return b+['subst %s'%vn]+go(ci,{v:ex},[ex-LO[v]])
            return L+bullet(br(-1,2))+bullet(br(0,1))+bullet(br(1,0))
        if name.startswith('(') and ') | ' in name:
            found=None
            for hn,e in hyps:
                dg=e.degrees()
                for X in vars_(e):
                    if dg[X]!=1: continue
                    f0=put(e,{X:ZERO}); u=put(e-f0,{X:gaps.ONE})
                    for w in vars_(u):
                        if u.degrees()[w]!=1 or f0.degrees()[w]<1: continue
                        u0=put(u,{w:ZERO}); lc=put(u-u0,{w:gaps.ONE}); r=f0; q=ZERO; j=0
                        while r.degrees()[w]>0:     # invariant lc^j*f0 = q*u + r
                            k=r.degrees()[w]; top=R.from_dict({tuple(0 if i==w else x for i,x in enumerate(mm)):c for mm,c in r.to_dict().items() if mm[w]==k})
                            r=lc*r-top*G[w]**(k-1)*u; q=lc*q+top*G[w]**(k-1); j+=1
                        if r!=0 and '(%s) | %s'%(u,r)==name and found is None: found=(hn,e,X,u,lc,q,r,j)
            if not found: raise Unsupported('divis source')
            hn,e,X,u,lc,q,r,j=found; t=NAMES[nv]; assert lc**j*e==u*(lc**j*G[X]+q)+r
            L=['obtain ⟨k, hk⟩ : ∃ k : ℤ, %s * k + %s = 0 := ⟨%s * %s + %s, by linear_combination %s * %s⟩'%(P(u),P(r),P(lc**j),NAMES[X],P(q),P(lc**j),hn),
               'rcases lt_trichotomy k 0 with hk0 | hk0 | hk0']
            def bd(sg,ci):
                if sg: b=['obtain ⟨{0}, h{0}, hkt⟩ : ∃ {0}, 1 ≤ {0} ∧ k = {1} := ⟨{2}, by omega, by ring⟩'.format(t,('-'+t) if sg<0 else t,'-k' if sg<0 else 'k'),'subst k']
                else: b=['subst hk0']
                mm=G[nv]*sg if sg else ZERO; c=cases[ci]
                return b+prove(c[1],c[2],c[4],[('hk',u*mm+r)]+hyps,list(co),ctx,B-1)
            return L+bullet(bd(-1,2))+bullet(bd(0,1))+bullet(bd(1,0))
        raise Unsupported('move '+name)
    raise Unsupported('no move')
def expand(lines,cov):
    out=[]
    for l in lines:
        mt=re.match(r'^(\s*)(· )?@@COVER (\d+)\|(.*)\|(.*)@@$',l)
        if not mt: out.append(l); continue
        ind,bul,k,q,hn=mt.groups(); k=int(k); i=cov.index(k); L=['right']*i+(['left'] if i<len(cov)-1 else [])
        sg=1 if F[k]==eval(nm[k],{},dict(zip('abcd',G[:4])))-24 else -1
        L.append('linear_combination %s'%('%d * (%s) * %s'%(sg,q,hn) if hn!='-' else '(0:ℤ)'))
        out+=[ind+(bul or '')+L[0]]+[ind+('  ' if bul else '')+x for x in L[1:]]
    return out
def theorem(S,name):
    B=next(B for B in range(1,12) if solved(([F[k] for k in S],list(G[:4]),{0:1,1:601,2:601,3:601},[],4,[]),S,B))
    ctx=Ctx(S); hyps=[('e%d'%k,F[k]) for k in S]
    body=prove(list(G[:4]),{0:1,1:601,2:601,3:601},4,hyps,[],ctx,B)
    cov=sorted(set(ctx.used)); body=expand(body,cov)
    head=['theorem %s (a b c d : ℤ) (ha : 1 ≤ a) (hb : 601 ≤ b) (hc : 601 ≤ c) (hd : 601 ≤ d)'%name]
    head+=['    (f%d : %s = 24)'%(k,nm[k]) for k in S]
    head+=['    : '+' ∨ '.join('%s = 24'%nm[k] for k in cov)+' := by']
    pre=['have e%d : %s = 0 := by linear_combination %d * f%d'%(k,P(F[k]),1 if F[k]==eval(nm[k],{},dict(zip('abcd',G[:4])))-24 else -1,k) for k in S]
    return head+indent(pre+body),cov
if __name__=='__main__':
    out=['import Mathlib','','/-! Division-free 24 puzzles, region a ≥ 1, b c d ≥ 601: generated by leanexp.py from gaps.py proofs. -/','']
    ok=bad=0
    for l in open(sys.argv[1]):
        p=l.split('|')
        if p[0].strip()!='proved': continue
        S=[int(x) for x in p[1].split()]
        try: L,cov=theorem(S,'never_alone_'+'_'.join(map(str,S))); out+=L+['']; ok+=1
        except (Unsupported,AssertionError) as e: bad+=1; print('skip',S,e)
    open(sys.argv[2],'w').write('\n'.join(out)+'\n'); print('theorems',ok,'skipped',bad)
