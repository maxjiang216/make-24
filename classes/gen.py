# All distinct rational functions from trees using a,b,c,d once each with + - * /
import random
from itertools import permutations
P=(1<<61)-1; random.seed(1)
pts=[[random.randrange(2,P) for _ in range(4)] for _ in range(3)]
def mul(p,q):
    r={}
    for i,x in p.items():
        for j,y in q.items(): r[i|j]=r.get(i|j,0)+x*y
    return {k:v for k,v in r.items() if v}
def add(p,q,s):
    r=dict(p)
    for k,v in q.items(): r[k]=r.get(k,0)+s*v
    return {k:v for k,v in r.items() if v}
def ev(p,x):
    t=0
    for m,c in p.items():
        for i in range(4):
            if m>>i&1: c=c*x[i]%P
        t+=c
    return t%P
def sig(f): return tuple(ev(f[0],x)*pow(ev(f[1],x),P-2,P)%P for x in pts)
T={}
for S in sorted(range(1,16),key=lambda s:bin(s).count('1')):
    D={}
    if bin(S).count('1')==1:
        f=({S:1},{0:1}); D[sig(f)]=(f,'abcd'[S.bit_length()-1])
    A=(S-1)&S
    while A:
        for (f,s) in T[A].values():
            for (g,t) in T[S^A].values():
                for op in '+-*/':
                    if op in '+-': h=(add(mul(f[0],g[1]),mul(g[0],f[1]),1 if op=='+' else -1),mul(f[1],g[1]))
                    elif op=='*': h=(mul(f[0],g[0]),mul(f[1],g[1]))
                    else: h=(mul(f[0],g[1]),mul(f[1],g[0]))
                    D.setdefault(sig(h),(h,f'({s}{op}{t})'))
        A=(A-1)&S
    T[S]=D
L=list(T[15].items()); idx={k:i for i,(k,_) in enumerate(L)}
print(len(T[1]),len(T[3]),len(T[7]),len(L))
with open('f.txt','w') as o:
    o.write(f'{len(L)}\n')
    for k,(f,s) in L: o.write(s+' '+' '.join(str(p.get(m,0)) for p in f for m in range(16))+'\n')
    for p in permutations(range(4)):
        def pm(m): return sum(1<<p[i] for i in range(4) if m>>i&1)
        o.write(' '.join(str(idx[sig(tuple({pm(m):c for m,c in q.items()} for q in f))]) for _,(f,s) in L)+'\n')
