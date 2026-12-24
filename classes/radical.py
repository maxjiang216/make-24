# Exact proof of guessed rules over C (Rabinowitsch): S => h1 v .. v hk holds at every complex solution iff
# 1 is in <S-24, 1 - y*prod(hi-24)>. Then it holds at every integer point too. A failure means some complex
# component of S lacks the conclusion; that component may still have no integer points in the region.
# usage: python radical.py nd_mc.txt OUT workers
import sys,re
from multiprocessing import Pool
from sympy import symbols,groebner,sympify,Mul
a,b,c,d,y=symbols('a b c d y')
nm=[l.split()[0] for l in open('f.txt').read().split('\n')[1:1171]]
def run(l):
    p=l.split('|'); Sx=[int(k) for k in p[0].split()]
    cm=[int(k) for k in re.findall(r'\d+',p[3])]; cov=[int(k) for k in re.findall(r'\d+',p[4])]
    eqs=[sympify(nm[k])-24 for k in Sx]
    if cm:   # try each common extra alone
        for h in cm:
            if list(groebner(eqs+[1-y*(sympify(nm[h])-24)],y,a,b,c,d,order='grevlex').exprs)==[1]: return (Sx,'proved',[h])
        return (Sx,'not over C',cm)
    prod=Mul(*[sympify(nm[h])-24 for h in cov])
    if list(groebner(eqs+[1-y*prod],y,a,b,c,d,order='grevlex').exprs)==[1]: return (Sx,'proved',cov)
    return (Sx,'not over C',cov)
if __name__=='__main__':
    L=[l for l in open(sys.argv[1]) if l.strip()]
    with Pool(int(sys.argv[3])) as P, open(sys.argv[2],'w') as o:
        for Sx,st,h in P.imap_unordered(run,L): o.write('%s | %s | %s\n'%(st,' '.join(map(str,Sx)),' v '.join(map(str,h))))
