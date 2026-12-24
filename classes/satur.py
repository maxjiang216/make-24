# Prove rules S => h1 v .. v hk on the region (a>=1, b,c,d>=601) via saturation: points with S true and every
# hi false lie on V(J), J = <S-24> : (prod(hi-24))^inf = (<S-24, 1-y*prod> eliminate y). The rule holds iff J
# has no integer point in the region with prod != 0; J is handed to the exact provers (squeeze, then curve).
# A point they report is a genuine counterexample only if it satisfies S and no hi; it is checked.
# usage: python satur.py nd_radical.txt nd_mc.txt OUT workers
import sys,re,signal
from multiprocessing import Pool
from sympy import symbols,groebner,sympify,Mul
sys.argv+=['']*0
import squeeze, curve
a,b,c,d,y=symbols('a b c d y')
nm=[l.split()[0] for l in open('f.txt').read().split('\n')[1:1171]]
def run(job):
    Sx,hs=job; eqs=[sympify(nm[k])-24 for k in Sx]; prod=Mul(*[sympify(nm[h])-24 for h in hs])
    G=groebner(eqs+[1-y*prod],y,a,b,c,d,order='lex'); J=[g for g in G.exprs if not g.has(y)]
    if J==[1] or J==[] and False: return (Sx,hs,'proved','radical')
    def bad(sols): return [v for v in sols if all(eval(nm[h],{},v)!=24 for h in hs)]
    r=squeeze.run(Sx,J)
    if r[1]=='impossible': return (Sx,hs,'proved','squeeze: '+r[2])
    if r[1]=='solvable' and bad(r[3]): return (Sx,hs,'FALSE',str(bad(r[3])[:2]))
    signal.signal(signal.SIGALRM,curve.alarm); signal.alarm(60)
    try:
        q=curve.solve_sys(Sx,J)
    except curve.TO: q=('undecided','timeout',[])
    finally: signal.alarm(0)
    if q[0]=='impossible': return (Sx,hs,'proved','curve: '+str(q[1])[:80])
    if q[0]=='solvable' and bad(q[2]): return (Sx,hs,'FALSE',str(bad(q[2])[:2]))
    return (Sx,hs,'undecided','squeeze %s; curve %s %s'%(r[1],q[0],str(q[1])[:120]))
if __name__=='__main__':
    mc={l.split('|')[0].strip():l for l in open(sys.argv[2])}
    jobs=[]
    for l in open(sys.argv[1]):
        if l.startswith('not over C'):
            Sx=[int(k) for k in l.split('|')[1].split()]; m=mc[' '.join(map(str,Sx))]
            cm=[int(k) for k in re.findall(r'\d+',m.split('|')[3])]; cov=[int(k) for k in re.findall(r'\d+',m.split('|')[4])]
            jobs.append((Sx,cm if cm else cov))   # disjunction of all common extras: weakest, still rules out "alone"
    with Pool(int(sys.argv[4])) as P, open(sys.argv[3],'w') as o:
        for Sx,hs,st,info in P.imap_unordered(run,jobs):
            o.write('%s | %s | %s | %s\n'%(st,' '.join(map(str,Sx)),' v '.join(map(str,hs)),info)); o.flush()
