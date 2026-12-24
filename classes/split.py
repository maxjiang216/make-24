# Recursive exact case splitter for rules S => h1 v .. v hk (and for plain impossibility when no h is given)
# in the region a>=1, b,c,d>=601. A case = (equations, substitution back to the original a,b,c,d, lower bounds).
# Rules, applied to the generators of J = <eqs> : (prod(hi-24))^inf (the points where the rule could fail):
#  1. factor split   f1*f2*.. = 0            -> one case per factor = 0
#  2. divisor split  f1*f2 = N (N != 0 const) -> f1 = t for every divisor t of N (both signs)
#  3. coprime subst  X*u = Y*v, u,v in one variable w (or constants), R = resultant(u,v) != 0:
#                    gcd(u,v) | R, so for each g | R:  X = k*v/g, Y = k*u/g, k integer; sign of k fixed by the
#                    sign of v on w >= lo (X >= 1); k takes X's slot with lower bound 1.
# Leaves go to squeeze.py then curve.py (lifted points are not checked against formulas there: Sx = []). Every
# point they return is mapped back and checked: S true and every h false = genuine counterexample.
# usage: python split.py IN OUT workers   (IN: nd_satur.txt-style lines "undecided | S | h1 v h2 | ...")
import sys,re,signal,itertools
from multiprocessing import Pool
from sympy import symbols,groebner,sympify,Mul,factor_list,Poly,expand,resultant,divisors,Rational,together,fraction
import squeeze, curve, cgb
class _GB:
    def __init__(s,ex): s.exprs=ex
def fast_groebner(eqs,*gens,order='lex'):
    return _GB(cgb.groebner(eqs,gens,order))
squeeze.groebner=fast_groebner; curve.groebner=fast_groebner     # C++ Buchberger (oracle-tested vs sympy)
a,b,c,d,y=symbols('a b c d y'); V4=(a,b,c,d)
nm=[l.split()[0] for l in open('f.txt').read().split('\n')[1:1171]]
MAXD=4; MAXMOVES=4; CURVE_T=8
def sat(eqs,prod):
    """J = <eqs> : prod^inf, computed as successive saturations by the distinct irreducible factors of prod
    (I:(f^k)^inf = I:f^inf and I:(fg)^inf = (I:f^inf):g^inf)"""
    J=[e for e in eqs if expand(e)!=0]
    if prod==1: return cgb.groebner(J,(a,b,c,d),'grevlex')
    num=fraction(together(expand(prod)))[0]
    fs=sorted({f for f,_ in factor_list(num)[1] if f.free_symbols},key=lambda f:Poly(f,a,b,c,d).total_degree())
    if not fs: return cgb.groebner(J,(a,b,c,d),'grevlex')
    for f in fs:
        G=cgb.groebner(J+[1-y*f],(y,a,b,c,d),'lex'); J=[g for g in G if not g.has(y)]
        if J==[1]: return [sympify(1)]
    return J
class LeafTO(Exception): pass
def _lto(*_): raise LeafTO
LEAF_T=6; _memo={}
def simplify(eqs):
    """substituted equations -> squarefree primitive factors kept as products (no Groebner basis)"""
    out=[]
    for e in eqs:
        e=expand(e)
        if e==0: continue
        fl=factor_list(e)[1]
        if not fl: return [sympify(1)]          # nonzero constant: contradiction
        out.append(expand(Mul(*[f for f,_ in fl])))
    return sorted(set(out),key=str)
def leaf(J,LO):
    if J==[1] or any(p.is_number and p!=0 for p in J): return ('impossible',[],'constant')
    if any(sign_on(p,LO)!=0 for p in J): return ('impossible',[],'positivity')
    key=(tuple(map(str,J)),tuple(sorted((str(k),v) for k,v in LO.items())))
    if key in _memo: return _memo[key]
    signal.signal(signal.SIGALRM,_lto); signal.alarm(LEAF_T)
    try: res=_leaf(J,LO)
    except (LeafTO,curve.TO,cgb.GBFail,MemoryError,RecursionError,ValueError): res=('undecided',[],'leaf limit')
    finally: signal.alarm(0)
    if len(_memo)>4000: _memo.clear()
    _memo[key]=res; return res
def _leaf(J,LO):
    squeeze.LO.clear(); squeeze.LO.update(LO); curve.LO.clear(); curve.LO.update(LO)
    r=squeeze.run([],J)
    if r[1]=='impossible': return ('impossible',[],'squeeze')
    if r[1]=='solvable': return ('points',r[3],'squeeze')
    q=curve.solve_sys([],J)
    if q[0]=='impossible': return ('impossible',[],'curve')
    return ('undecided',[],'leaf: squeeze %s, curve %s'%(r[1],q[0]))
def sign_on(p,LO):
    # sign of polynomial p on its region (all variables >= their bounds), via shifted coefficients; 0 = unknown
    fs=sorted(p.free_symbols,key=str)
    if not fs: return 1 if p>0 else -1 if p<0 else 0
    us=symbols('u0:%d'%len(fs)); q=Poly(expand(p.subs({v:LO[v]+u for v,u in zip(fs,us)},simultaneous=True)),*us)
    cs=q.coeffs()
    if all(x>0 for x in cs) and q.coeff_monomial(1)>0: return 1
    if all(x<0 for x in cs) and q.coeff_monomial(1)<0: return -1
    return 0
def moves(J,LO):
    out=[]
    for p in sorted(J,key=lambda g:(len(g.free_symbols),Poly(g,*V4).total_degree())):
        P=Poly(p,*V4); N=P.coeff_monomial(1)
        fl=[f for f,e in factor_list(p)[1] for _ in range(e)]
        if len([f for f in fl if f.free_symbols])>=2:                       # rule 1
            out.append((0,'factor %s'%p,[[f] for f in set(fl) if f.free_symbols])); continue
        if N!=0:
            q=expand(p-N); fq=[f for f,e in factor_list(q)[1] for _ in range(e) if f.free_symbols]
            if len(fq)>=2:                                                    # rule 2: q = -N
                f1=min(fq,key=lambda f:(len(f.free_symbols),Poly(f,*V4).total_degree()))
                ts=[s*t for t in divisors(abs(int(N))) for s in (1,-1)]
                out.append((1,'divisor %s | %s'%(f1,N),[[f1-t] for t in ts]))
    for p in sorted(J,key=lambda g:Poly(g,*V4).total_degree()):              # rule 3': X*u + F = 0, (w-r) | u
        P=Poly(p,*V4)
        for X in V4:
            if P.degree(X)!=1: continue
            u=expand(p.coeff(X,1)); F=expand(p-u*X)
            if u.has(X) or F.has(X) or not u.free_symbols: continue
            for f,_ in factor_list(u)[1]:
                fs=f.free_symbols
                if len(fs)!=1: continue
                w=next(iter(fs)); fp=Poly(f,w)
                if fp.degree()!=1 or abs(fp.LC())!=1: continue
                r=-fp.TC()*fp.LC()                                            # f = +-(w - r)
                Fr=expand(F.subs(w,r))
                ys=Fr.free_symbols
                if len(ys)!=1: continue
                Y=next(iter(ys))
                if Y in (X,w) or Poly(Fr,Y).degree()!=1: continue
                c1=Poly(Fr,Y).LC(); c0=Poly(Fr,Y).TC()
                cases=[('sub2',Y,s*Y*(w-r)/Rational(c1)-c0/Rational(c1)) for s in (1,-1)]+[[c1*Y+c0]]
                out.append((3 if r!=0 else 4,"lin-div (%s) | %s  =>  %s = (k*(%s)-(%s))/%s"%(w-r,F,Y,w-r,c0,c1),cases))
    for p in J:                                                               # rule 4: pseudo-remainder
        P=Poly(p,*V4)
        for X in V4:
            if P.degree(X)!=1: continue
            u=expand(p.coeff(X,1)); F=expand(p-u*X)
            if u.has(X) or F.has(X): continue
            for w in u.free_symbols:
                if Poly(u,w).degree()!=1 or Poly(F,w).degree()<1: continue
                lc=Poly(u,w).LC(); e=max(Poly(F,w).degree(),0)
                q,r=div_w(F,u,w)
                if r.has(w): continue
                L=expand(lc**e)
                # u*(L*X + q) = -r  ->  t := L*X + q integer, X = (t - q)/L, t*u = -r
                cases=[('sub4',X,s,q,L,r,u) for s in (1,-1)]+[[r]]+([[lc]] if lc.free_symbols else [])
                out.append((2.5,'pseudo-rem: (%s) | %s, X=%s'%(u,r,X),cases))
    for p in J:                                                               # rule 3
        P=Poly(p,*V4)
        for X,Y in itertools.permutations(V4,2):
            if P.degree(X)!=1 or P.degree(Y)!=1: continue
            u=expand(p.coeff(X,1)); v=expand(-p.coeff(Y,1))
            if expand(p-u*X+v*Y)!=0 or u.has(X) or u.has(Y) or v.has(X) or v.has(Y): continue
            ws=(u.free_symbols|v.free_symbols)
            if len(ws)>1: continue
            if ws:
                w=ws.pop(); R=resultant(u,v,w) if u.has(w) and v.has(w) else (u if not u.has(w) else v)
            else: R=u
            if R==0: continue
            sv=sign_on(v,LO)
            if sv==0: continue
            cases=[]
            for g in divisors(abs(int(R))):
                cases.append(('sub',X,Y,sv*v/Rational(g),sv*u/Rational(g)))
            out.append((2,'coprime %s*(%s) = %s*(%s), R=%s'%(X,u,Y,v,R),cases))
    out.sort(key=lambda m:m[0]); return [m[1:] for m in out][:MAXMOVES]
def div_w(F,u,w):
    from sympy import prem,pquo
    return expand(pquo(F,u,w)),expand(prem(F,u,w))
def settle(eqs,sub,LO,prod,depth,log):
    try: J=sat(eqs,prod)
    except (cgb.GBFail,MemoryError): return 'undecided'
    if J==[1]: return 'proved'
    lf=leaf(J,LO)
    if lf[0]=='impossible': return 'proved'
    if lf[0]=='points': return ('points',[(pt,sub) for pt in lf[1]])
    if depth>=MAXD: return 'undecided'
    for name,cases in moves(J,LO):
        r=try_move(name,cases,J,sub,LO,prod,depth,log)   # children: J substituted, re-saturated by prod
        if r!='undecided': return r
    return 'undecided'
def try_move(name,cases,eqs,sub,LO,prod,depth,log):
    mark=len(log); log.append(name); pts=[]
    for cs in cases:
        if cs[0]=='sub4':
            _,X,sg,q,L,r,u=cs            # t = sg*X (X's slot), X_old = (t - q)/L, plus t*u + r = 0
            ex=(sg*X-q)/L; m={X:ex}
            e2=[fraction(together(expand(e.subs(m,simultaneous=True))))[0] for e in eqs]+[expand(sg*X*u+r)]
            e2=[expand(e) for e in e2 if expand(e)!=0]
            L2=dict(LO); L2[X]=1
            r=settle(e2,{k:expand(v.subs(m,simultaneous=True)) for k,v in sub.items()},L2,
                     expand(prod.subs(m,simultaneous=True)) if prod!=1 else 1,depth+1,log)
        elif cs[0]=='sub2':
            _,Y,ex=cs            # Y := ex(k), k in Y's slot with k >= 1
            m={Y:ex}
            e2=[fraction(together(expand(e.subs(m,simultaneous=True))))[0] for e in eqs]
            e2=[expand(e) for e in e2 if expand(e)!=0]
            L2=dict(LO); L2[Y]=1
            r=settle(e2,{k:expand(v.subs(m,simultaneous=True)) for k,v in sub.items()},L2,
                     expand(prod.subs(m,simultaneous=True)) if prod!=1 else 1,depth+1,log)
        elif cs[0]=='sub':
            _,X,Y,kv,ku=cs          # X = k*kv, Y = k*ku ; k uses X's symbol, lower bound 1
            m={X:X*kv,Y:X*ku}
            e2=[expand(together(e.subs(m,simultaneous=True))) for e in eqs]
            e2=[fraction(together(e))[0] for e in e2 if e!=0]
            s2={k:expand(v.subs(m,simultaneous=True)) for k,v in sub.items()}
            L2=dict(LO); L2[X]=1
            # keep Y's slot: Y is determined, add its defining equation so its bound still applies
            e2=e2+[Y-X*ku] if False else e2
            s2[Y]=s2.get(Y,Y)
            r=settle(e2,{k:(expand(v.subs(m,simultaneous=True))) for k,v in sub.items()},L2,
                     expand(prod.subs(m,simultaneous=True)) if prod!=1 else 1,depth+1,log)
        else:
            r=settle(eqs+cs,sub,LO,prod,depth+1,log)
        if r=='undecided': del log[mark:]; return 'undecided'
        if isinstance(r,tuple): pts+=r[1]
    return ('points',pts) if pts else 'proved'
def run(job):
    Sx,hs=job; eqs=[sympify(nm[k])-24 for k in Sx]
    prod=Mul(*[sympify(nm[h])-24 for h in hs]) if hs else 1
    LO={a:1,b:601,c:601,d:601}; log=[]
    r=settle(eqs,{v:v for v in V4},LO,prod,0,log)
    if r in ('proved','undecided'): return (Sx,hs,r,log)
    bad=[]
    for pt,sub in r[1]:
        vv={str(k):v.subs({sympify(s):q for s,q in pt.items()}) for k,v in sub.items()}
        if not all(x.is_integer for x in vv.values()): continue
        vals={k:int(x) for k,x in vv.items()}
        if all(eval(nm[k],{},vals)==24 for k in Sx) and all(eval(nm[h],{},vals)!=24 for h in hs) \
           and vals['a']>=1 and min(vals['b'],vals['c'],vals['d'])>=601: bad.append(vals)
    return (Sx,hs,'FALSE: '+str(bad[:2]) if bad else 'proved (finitely many points, each checked)',log)
def _limit():
    import resource
    mb=int(__import__('os').environ.get('WORKER_MB','900'))
    resource.setrlimit(resource.RLIMIT_AS,(mb<<20,mb<<20))
if __name__=='__main__':
    jobs=[]
    for l in open(sys.argv[1]):
        p=l.split('|')
        if p[0].strip()=='undecided' or len(sys.argv)>4:
            jobs.append(([int(k) for k in p[1].split()],[int(k) for k in re.findall(r'\d+',p[2])]))
    with Pool(int(sys.argv[3]),initializer=_limit) as P, open(sys.argv[2],'w') as o:
        for Sx,hs,st,log in P.imap_unordered(run,jobs):
            o.write('%s | %s | %s | %s\n'%(st,' '.join(map(str,Sx)),' v '.join(map(str,hs)),'; '.join(log)[:300])); o.flush()
