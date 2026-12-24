# Export gaps2.py division proofs as Lean 4 theorems that replay them, so Lean checks every step.
# Statement: integers a b c d with the slot's bounds (three or four of them >= 601), every divisor in the two formulas
# nonzero, both formulas = 24 (in Q)  =>  False.
# Moves exported: simplification (substitute, factor), sign split Q = 0 | k | -k, gap, bound, mod, divisibility, and the
# LP certificate leaf. gcd / squeeze / "x | M" are switched off (a pair needing them is skipped).
# usage: python leanlp.py IN OUT.lean [N]     IN: gaps2.py result lines "proved | f g | slot s | ..."
import sys,re,time,math,itertools
from math import lcm
import gaps3 as gaps
from gaps3 import vars_,put,sign,G,R,ZERO,ONE,F,nm
from lpdead import certificate
gaps.ANY=True; gaps.GCDP=0; gaps.QMAX=0; gaps.LPC.clear()
_moves=gaps.moves
def _ok(m):
    d=re.match(r'^\w+ \| (\d+)$',m[1])
    return not d or int(d.group(1))<=600
gaps.moves=lambda st:[m for m in _moves(st) if _ok(m)]
NAMES=['a','b','c','d']+['t%d'%i for i in range(gaps.NV-4)]
class Unsupported(Exception): pass
def P(p): return '(%s)'%p
def indent(L,k=2): return [' '*k+l for l in L]
def bullet(L): return ['· '+L[0]]+indent(L[1:])
def text(terms,names):
    "polynomial given as {exponent tuple: int} -> Lean term"
    out=[]
    for e,c in sorted(terms.items(),key=lambda t:(sum(t[0]),t[0])):
        f=['%s^%d'%(n,k) if k>1 else n for n,k in zip(names,e) if k]
        out.append(' * '.join(['(%d:ℤ)'%c]+f))
    return ' + '.join(out) if out else '(0:ℤ)'
def shift(p,LO,vs):
    q=put(p,{v:G[v]+LO[v] for v in vs})
    return {tuple(int(m[v]) for v in vs):int(c) for m,c in q.to_dict().items()}
def shift_vars(vs,LO):
    return ['obtain ⟨y_{0}, rfl⟩ : ∃ y_{0} : ℕ, {0} = {1} + (y_{0} : ℤ) := ⟨({0} - {1}).toNat, by omega⟩'.format(NAMES[v],LO[v]) for v in vs]
def sgn_goal(p,LO,want):
    return shift_vars(vars_(p),LO)+(['ring_nf','positivity'] if want==1 else ['rw [← neg_pos]','ring_nf','positivity'])
def refute_eq(e,LO,hn):
    if e.is_constant(): return ['exfalso','have hk : (%d:ℤ) = 0 := by linear_combination %s'%(int(e.leading_coefficient()),hn),'norm_num at hk']
    s=sign(e,LO)
    if abs(s)!=1: raise Unsupported('factor without integer roots')
    return ['exfalso','have hs : %s := by'%(('0 < '+P(e)) if s==1 else (P(e)+' < 0'))]+indent(sgn_goal(e,LO,s))+['linarith']
def lp_leaf(sub,LO,hyps,co):
    "Lean lines refuting the case by an LP certificate, or None"
    eqs=[(h,e) for h,e in hyps if e!=0]; cons=list(co)
    for i,s_ in enumerate(sub):
        if s_!=G[i]: cons.append(s_-LO[i])
    ps=[e for _,e in eqs]+cons; vs=sorted({v for p in ps for v in vars_(p)})
    if not vs or len(vs)>7 or any(p.total_degree()>5 or len(p)>60 for p in ps): return None
    cons=list({str(c):c for c in cons if not c.is_constant()}.values())
    E=[shift(e,LO,vs) for _,e in eqs]; C=[shift(c,LO,vs) for c in cons]; big=max(LO[v] for v in vs)
    cert=certificate(E,C,[int(max(LO[v],big if v>=4 else 1)) for v in vs])
    if cert is None: return None
    L=1
    for x in cert: L=lcm(L,x[3].denominator)
    Y=['(y_%s:ℤ)'%NAMES[v] for v in vs]; mono=lambda m:text({m:1},Y)
    out=shift_vars(vs,LO); used=sorted({j for kind,i,m,x in cert if kind!='e' for j in ((i,) if kind=='c' else i)})
    for j in used: out+=['have hc%d : (0:ℤ) ≤ %s := by first | linarith | nlinarith'%(j,text(C[j],Y))]
    tot={}; terms=[]; comb=[]; n=0
    for kind,i,m,x in cert:
        c=int(x*L)
        if kind=='e': q=E[i]; comb.append('(%d * %s) * %s'%(-c,mono(m),eqs[i][0]))
        else:
            q=C[i] if kind=='c' else gaps_mul(C[i[0]],C[i[1]])
            body='(%s)'%text(C[i],Y) if kind=='c' else '((%s) * (%s))'%(text(C[i[0]],Y),text(C[i[1]],Y))
            proof='hc%d'%i if kind=='c' else '(mul_nonneg hc%d hc%d)'%i
            out.append('have p%d : (0:ℤ) ≤ %d * ((%s) * %s) := mul_nonneg (by norm_num) (mul_nonneg (by positivity) %s)'%(n,c,mono(m),body,proof))
            terms.append(('p%d'%n,'%d * ((%s) * %s)'%(c,mono(m),body))); n+=1
        for a,v in q.items():
            s=tuple(u+w for u,w in zip(m,a)); tot[s]=tot.get(s,0)+c*v
    Pp={a:-v for a,v in tot.items() if v}
    assert all(v>0 for v in Pp.values()) and Pp.get((0,)*len(vs),0)>0
    out.append('have hP : (0:ℤ) < %s := by positivity'%text(Pp,Y))
    out.append('have key : %s + (%s) = 0 := by'%(' + '.join(t for _,t in terms) or '(0:ℤ)',text(Pp,Y)))
    out.append('  linear_combination %s'%(' + '.join(comb) or '(0:ℤ)'))
    out.append('linarith')
    return out
def gaps_mul(p,q):
    r={}
    for m,c in p.items():
        for k,d in q.items():
            s=tuple(x+y for x,y in zip(m,k)); r[s]=r.get(s,0)+c*d
    return r
def solved(st,B):
    gaps.solve.end=time.time()+60
    try: return gaps.solve(st,set(),B,{},[])=='proved'
    except (gaps.Out,OverflowError,MemoryError): return False
def prove(sub,LO,nv,hyps,co,nzs,B,fresh):
    "hyps: [(name, poly)] = 0;  co: polys >= 0;  nzs: [(name, poly)] != 0"
    def new(p='h'): fresh[0]+=1; return '%s%d'%(p,fresh[0])
    while True:
        for zn,z in nzs:
            if z==0: return ['exact absurd (by ring) %s'%zn]
            for hn,e in hyps:
                if e==0 or e.is_constant(): continue
                q,r=divmod(z,e)
                if r==0: return ['exact absurd (by linear_combination (%s) * %s) %s'%(q,hn,zn)]
        keepn=[]
        for i,(hn,e) in enumerate(hyps):
            if e==0: continue
            if e.is_constant() or abs(sign(e,LO))==1: return refute_eq(e,LO,hn)
            c0,fs=e.factor(); c0=int(c0); fs=list(fs)
            if len(fs)==1 and fs[0][1]==1 and abs(c0)==1:
                if not any(f==e or f==-e for _,f in keepn): keepn.append((hn,e))
                continue
            def nest(j): return '%s^%d'%(P(fs[j][0]),fs[j][1]) if j==len(fs)-1 else '%s^%d * (%s)'%(P(fs[j][0]),fs[j][1],nest(j+1))
            hp=new()
            L=['have %s : (%d:ℤ) * (%s) = 0 := by linear_combination %s'%(hp,c0,nest(0),hn),
               'replace %s := (mul_eq_zero.1 %s).resolve_left (by norm_num)'%(hp,hp)]
            others=[x for j,x in enumerate(hyps) if j!=i]
            for j,(f,m) in enumerate(fs):
                last=j==len(fs)-1; hz=new('z')
                if not last: L.append('rcases mul_eq_zero.1 %s with %s | %s'%(hp,hz,hp))
                else: L.append('have %s := %s'%(hz,hp))
                body=['replace %s : %s = 0 := pow_eq_zero_iff (by norm_num) |>.1 %s'%(hz,P(f),hz)]
                if abs(sign(f,LO))==1: body+=refute_eq(f,LO,hz)
                else: body+=prove(sub,LO,nv,[(hz,f)]+others,co,nzs,B,fresh)
                L+=bullet(body) if not last else body
            return L
        hyps=keepn; keep=[]
        for c in co:
            s=sign(c,LO) if not c.is_constant() else (2 if int(c.leading_coefficient() if c!=0 else 0)>=0 else -1)
            if s==-1:
                if c.is_constant(): return ['exfalso','nlinarith']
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
        _,v,ex,hn,s=best; hv=new('hv'); m={v:ex}
        pre=['have %s : %s = %s := by linear_combination %d * %s'%(hv,NAMES[v],P(ex),s,hn),'subst %s'%NAMES[v]]
        return pre+prove([put(x,m) for x in sub],LO,nv,[(h,put(e,m)) for h,e in hyps if h!=hn],[put(c,m) for c in co]+[ex-LO[v]],
                         [(z,put(p,m)) for z,p in nzs],B,fresh)
    leaf=lp_leaf(sub,LO,hyps,co)
    if leaf: return leaf
    if not hyps: raise Unsupported('no equation left')
    for hn,e in hyps:
        if gaps.formdead(e,LO): return form_leaf(hn,e,LO)
    M=gaps.modfree([e for _,e in hyps])
    if M: return mod_leaf(M,hyps)
    st=([e for _,e in hyps],sub,LO,co,nv,[p for _,p in nzs])
    for _,name,cases in gaps.moves(st):
        if B<1 or not all(solved(c,B-1) for c in cases): continue
        def go(ci,m,newco):
            c=cases[ci]
            return prove(c[1],c[2],c[4],[(h,put(e,m)) for h,e in hyps],[put(x,m) for x in co]+newco,[(z,put(p,m)) for z,p in nzs],B-1,fresh)
        if name.startswith('elim '):
            h=cases[0][0][-1]; v=NAMES.index(name[5:]); found=None
            for (h1,e1),(h2,e2) in itertools.combinations(hyps,2):
                if e1.degrees()[v]!=1 or e2.degrees()[v]!=1: continue
                B_=put(e1,{v:ZERO}); A=put(e1-B_,{v:ONE}); D=put(e2,{v:ZERO}); C=put(e2-D,{v:ONE})
                if A*D-B_*C==h: found=(h1,h2,A,C); break
            if not found: raise Unsupported('elim source')
            h1,h2,A,C=found; hn=new('el'); c=cases[0]
            return ['have %s : %s = 0 := by linear_combination %s * %s - %s * %s'%(hn,P(h),P(A),h2,P(C),h1)]+prove(c[1],c[2],c[4],hyps+[(hn,h)],co,nzs,B-1,fresh)
        um=re.match(r'^(\w+)<=(\d+)$',name)
        if um:
            v=NAMES.index(um.group(1)); top=int(um.group(2)); V=NAMES[v]
            leaf=lp_leaf(sub,LO,hyps,co+[G[v]-(top+1)])
            if not leaf: raise Unsupported('bound certificate')
            out=['have hup : %s ≤ %d := by'%(V,top),'  by_contra hcon','  have hge : %d ≤ %s := by omega'%(top+1,V)]+indent(leaf)
            out+=['have hlo : %d ≤ %s := by omega'%(LO[v],V),'interval_cases %s'%V]
            for ci in range(len(cases)): out+=bullet(go(ci,{v:R.constant(LO[v]+ci)},[]))
            return out
        dm=re.match(r'^(\w+) \| (\d+)$',name)
        if dm:
            x=NAMES.index(dm.group(1)); M=int(dm.group(2)); X=NAMES[x]; found=None
            for hn,e in hyps:
                h=put(e,{x:ZERO})
                if h.is_constant() and h!=0 and abs(int(h.leading_coefficient()))==M: found=(hn,e,h); break
            if not found: raise Unsupported('divisor source')
            hn,e,h=found; k=int(h.leading_coefficient()); q,r=divmod(e-h,G[x]); assert r==0
            out=['have hdv : (%s:ℤ) ∣ %d := ⟨%d * %s, by linear_combination %d * %s⟩'%(X,M,-1 if k>0 else 1,P(q),1 if k>0 else -1,hn),
                 'have hup : %s ≤ %d := Int.le_of_dvd (by norm_num) hdv'%(X,M),'have hlo : %d ≤ %s := by omega'%(LO[x],X),'interval_cases %s'%X]
            ds=[t for t in range(max(1,LO[x]),M+1) if M%t==0]
            for t in range(LO[x],M+1):
                if t in ds: out+=bullet(go(ds.index(t),{x:R.constant(t)},[]))
                else: out+=['· exact absurd hdv (by decide)']
            return out
        if name.startswith('sign of '):
            want=name[8:]; Q=None
            for e in st[0]+co:
                cand=list(gaps.topfactors(e)) if e in st[0] else []
                for v in vars_(e):
                    if e.degrees()[v]==1: cand.append(put(e-put(e,{v:ZERO}),{v:ONE}))
                for q in cand:
                    if str(q)==want: Q=q; break
                if Q is not None: break
            if Q is None: raise Unsupported('sign source')
            for u in vars_(Q):
                rest=put(Q,{u:ZERO}); sg=1 if Q-rest==G[u] else -1 if Q-rest==-G[u] else 0
                if sg and LO[u]>=1: break
            else: raise Unsupported('sign var')
            t=NAMES[nv]; hk=new('hk')
            def br(k,ci):
                if k==0: pre=['have hq : %s = 0 := %s'%(P(Q),hk)]; val=ZERO
                else:
                    pre=['obtain ⟨%s, h%s, hq⟩ : ∃ %s : ℤ, 1 ≤ %s ∧ %s = %s%s := ⟨%s%s, by linarith [Int.add_one_le_of_lt %s], by ring⟩'
                         %(t,t,t,t,P(Q),'' if k>0 else '-',t,'' if k>0 else '-',P(Q),hk)]; val=G[nv]*k
                ex=(val-rest)*sg
                return pre+['have hu : %s = %s := by linear_combination %d * hq'%(NAMES[u],P(ex),sg),'subst %s'%NAMES[u]]+go(ci,{u:ex},[ex-LO[u]])
            return ['rcases lt_trichotomy %s (0:ℤ) with %s | %s | %s'%(P(Q),hk,hk,hk)]+bullet(br(-1,2))+bullet(br(0,1))+bullet(br(1,0))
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
                    f0=put(e,{X:ZERO}); u=put(e-f0,{X:ONE})
                    for w in vars_(u):
                        if u.degrees()[w]!=1 or f0.degrees()[w]<1: continue
                        u0=put(u,{w:ZERO}); lc=put(u-u0,{w:ONE}); r=f0; q=ZERO; j=0
                        while r.degrees()[w]>0:
                            k=r.degrees()[w]; top=R.from_dict({tuple(0 if i==w else x for i,x in enumerate(mm)):c for mm,c in r.to_dict().items() if mm[w]==k})
                            r=lc*r-top*G[w]**(k-1)*u; q=lc*q+top*G[w]**(k-1); j+=1
                        if r!=0 and '(%s) | %s'%(u,r)==name and found is None: found=(hn,e,X,u,lc,q,r,j)
            if not found: raise Unsupported('divis source')
            hn,e,X,u,lc,q,r,j=found; t=NAMES[nv]; assert lc**j*e==u*(lc**j*G[X]+q)+r
            dv=new('dv'); L=['obtain ⟨k, %s⟩ : ∃ k : ℤ, %s * k + %s = 0 := ⟨%s * %s + %s, by linear_combination %s * %s⟩'%(dv,P(u),P(r),P(lc**j),NAMES[X],P(q),P(lc**j),hn),
               'rcases lt_trichotomy k 0 with hk0 | hk0 | hk0']
            def bd(sg,ci):
                if sg: b=['obtain ⟨{0}, h{0}, hkt⟩ : ∃ {0}, 1 ≤ {0} ∧ k = {1} := ⟨{2}, by omega, by ring⟩'.format(t,('-'+t) if sg<0 else t,'-k' if sg<0 else 'k'),'subst k']
                else: b=['subst hk0']
                mm=G[nv]*sg if sg else ZERO; c=cases[ci]
                return b+prove(c[1],c[2],c[4],[(dv,u*mm+r)]+hyps,list(co),nzs,B-1,fresh)
            return L+bullet(bd(-1,2))+bullet(bd(0,1))+bullet(bd(1,0))
        raise Unsupported('move '+name)
    raise Unsupported('no exportable move')
def form_leaf(hn,e,LO):
    "alpha*x^2+beta*x*y+gamma*y^2 = 0 with non-square discriminant"
    if e.total_degree()!=2: raise Unsupported('form degree')
    x,y=vars_(e)
    if LO[y]<1: x,y=y,x
    d={(int(m[x]),int(m[y])):int(c) for m,c in e.to_dict().items()}
    al,be,ga=d.get((2,0),0),d.get((1,1),0),d.get((0,2),0); D=be*be-4*al*ga; assert al!=0
    ns='Div24.neg_not_square (by norm_num)' if D<0 else 'Div24.not_square (k := %d) (by norm_num) (by norm_num) (by norm_num)'%math.isqrt(D)
    return ['exact Div24.no_sq (u := 2 * (%d) * %s + (%d) * %s) (v := %s) (D := %d)'%(al,NAMES[x],be,NAMES[y],NAMES[y],D),
            '  (by linear_combination (4 * (%d)) * %s) (by omega) (%s)'%(al,hn,ns)]
def mod_leaf(M,hyps):
    vs=sorted({v for _,e in hyps for v in vars_(e)})
    if M**len(vs)>2000: raise Unsupported('residue check too large')
    out=[]; names=[]
    for i,(hn,e) in enumerate(hyps):
        out+=['have md%d := congrArg (fun z : ℤ => (z : ZMod %d)) %s'%(i,M,hn),'push_cast at md%d'%i]; names.append('md%d'%i)
    for v in vs: out.append('generalize ((%s : ℤ) : ZMod %d) = x_%s at *'%(NAMES[v],M,NAMES[v]))
    out.append('revert %s %s'%(' '.join(names),' '.join('x_'+NAMES[v] for v in vs)))
    out.append('decide')
    return out
# ---- the statement: formulas over Q, turned into integer equations inside Lean ----
def parse(s):
    pos=[0]
    def node():
        if s[pos[0]]=='(':
            pos[0]+=1; l=node(); op=s[pos[0]]; pos[0]+=1; r=node(); assert s[pos[0]]==')'; pos[0]+=1; return (op,l,r)
        v=s[pos[0]]; pos[0]+=1; return v
    t=node(); assert pos[0]==len(s); return t
def show(t): return '(%s : ℚ)'%t if isinstance(t,str) else '(%s %s %s)'%(show(t[1]),t[0],show(t[2]))
def statement(pair):
    "-> hypotheses, lines deriving eK : F = 0 (through the lemmas of Lean24/Div/Base.lean), equations, nonzero facts"
    hyps=[]; lines=[]; eqs=[]; nzs=[]; cnt=[0]
    for k in pair:
        def walk(t):
            "-> (N, D, proof of value = N/D, proof of D != 0, Lean text of D)"
            if isinstance(t,str): return G['abcd'.index(t)],ONE,'(Div24.leaf %s)'%t,'(one_ne_zero : (1:ℤ) ≠ 0)','1'
            op,l,r=t; (a,b,vl,dl,tl),(c,d,vr,dr,tr)=walk(l),walk(r); cnt[0]+=1; i=cnt[0]; h='v%d'%i; hD='d%d'%i
            if op in '+-':
                N=a*d+b*c if op=='+' else a*d-b*c; D=b*d
                lines.append('have %s := Div24.%s %s %s %s %s'%(h,'add' if op=='+' else 'sub',vl,vr,dl,dr))
                lines.append('have %s := mul_ne_zero %s %s'%(hD,dl,dr))
            elif op=='*':
                N=a*c; D=b*d; lines.append('have %s := Div24.mul %s %s'%(h,vl,vr)); lines.append('have %s := mul_ne_zero %s %s'%(hD,dl,dr))
            else:
                N=a*d; D=b*c; z='z%d_%d'%(k,i); hyps.append('(%s : %s ≠ 0)'%(z,show(r)))
                lines.append('have n%d := Div24.num_ne %s %s'%(i,vr,z))
                lines.append('have %s := Div24.div %s %s'%(h,vl,vr)); lines.append('have %s := mul_ne_zero %s n%d'%(hD,dl,i))
                zi='nz%d'%i; lines.append('have %s : (%s : ℤ) ≠ 0 := fun h0 => n%d (by linear_combination h0)'%(zi,c,i)); nzs.append((zi,c))
            return N,D,h,hD,None
        t=parse(nm[k]); N,D,h,hD,_=walk(t)
        hyps.append('(f%d : %s = 24)'%(k,show(t)))
        lines.append('have i%d := Div24.eq24 %s f%d %s'%(k,h,k,hD))
        q,rem=divmod(F[k],N-24*D); assert rem==0 and q.is_constant(), (k,str(F[k]),str(N-24*D))
        lines.append('have e%d : %s = 0 := by linear_combination %d * i%d'%(k,P(F[k]),int(q.leading_coefficient()),k))
        eqs.append(('e%d'%k,F[k]))
        lines.append('have m%d : (%s : ℤ) ≠ 0 := fun h0 => %s (by linear_combination h0)'%(k,D,hD)); nzs.append(('m%d'%k,D))
    return hyps,lines,eqs,nzs
def theorem(pair,slot,name=None):
    lo=tuple(1 if 'abcd'[i]==slot else 601 for i in range(4)); LO=dict(enumerate(lo))
    hyps,lines,eqs,nzs=statement(pair)
    st=([e for _,e in eqs],list(G[:4]),dict(LO),[],4,[p for _,p in nzs])
    B=next((B for B in range(1,7) if solved(st,B)),None)
    if B is None: raise Unsupported('not proved with the exportable moves')
    body=prove(list(G[:4]),LO,4,eqs,[],nzs,B,[0])
    head=['theorem %s (a b c d : ℤ) %s'%(name or 'pair_%d_%d_%s'%(pair[0],pair[1],slot),' '.join('(h%s : %d ≤ %s)'%('abcd'[i],lo[i],'abcd'[i]) for i in range(4)))]
    head+=['    '+h for h in hyps]; head+=['    : False := by']
    return head+indent(lines+body)
if __name__=='__main__':
    out=['import Lean24.Div.Base2','','set_option linter.all false','set_option maxHeartbeats 2000000','','/-! Two-formula 24 puzzles with no solution in the region: generated by leanlp.py from gaps2.py proofs. -/','']
    ok=bad=0; why={}
    limit=int(sys.argv[3]) if len(sys.argv)>3 else 10**9
    for l in open(sys.argv[1]):
        p=[x.strip() for x in l.split('|')]
        if p[0]!='proved' or ok>=limit: continue
        pair=[int(x) for x in p[1].split()]; slot=p[2].split()[-1]
        try: out+=theorem(pair,slot)+['']; ok+=1
        except (Unsupported,AssertionError) as e: bad+=1; why[str(e)[:60]]=why.get(str(e)[:60],0)+1
    open(sys.argv[2],'w').write('\n'.join(out)+'\n'); print('theorems',ok,'skipped',bad,why)
