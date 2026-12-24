# Checks the hand proof (README, "The last three pairs") that [24 383], [24 910], [24 593] never occur alone
# when a>=1 and b,c,d>=601. x = c-d throughout; formula 24 gives a = 24 + x*b, so x>=0.
import collections
from sympy import symbols,expand
L=open('f.txt').read().split('\n'); n=int(L[0]); nm=[l.split()[0] for l in L[1:n+1]]
pr=[list(map(int,l.split())) for l in L[n+1:n+25]]; P=[k for k in range(n) if '/' not in nm[k]]
can=lambda s:min(tuple(sorted(p[k] for k in s)) for p in pr)
K={can([nm.index(e) for e in l.rstrip().split(' | ')[2].split()]) for l in open('nd_classes.txt') if l[0]!='#'}
b,d,x,y=symbols('b d x y')
E=lambda k,**v:expand(eval(nm[k],{},v)-24)
# 1. identities used in the proof
A=24+x*b
assert E(24,a=A,b=b,c=d+x,d=d)==0
assert expand(E(383,a=A,b=b,c=d+x,d=d)-(d*d+(x-24)*d-24-b*(x*d+1)))==0
q=expand(x**2*(d*d+(x-24)*d-24)-(1-x)*(1+25*x))            # must be divisible by x*d+1
from sympy import div; assert div(q,x*d+1,d)[1]==0
assert expand(E(910,a=A,b=b,c=b+y,d=b+y-x)-(b*(x*y-1)-(24-x-23*y)))==0
assert expand(E(593,a=A,b=b,c=b-y+x,d=b-y)-(b*(x*y-1)-(24+x-25*y)))==0
print('identities ok')
# 2. brute force: every solution with b,d in 601..B (c, a determined through x), independent of the proof
B=2600
import numpy as np
D=np.arange(601,B+1,dtype=np.int64)
for k in (383,910,593):
    seen=collections.Counter(); sets=collections.Counter(); bad=0; un=0
    for bb in range(601,B+1):
        for xx in range(0,41):
            aa=24+xx*bb; v=dict(a=aa,b=bb,c=D+xx,d=D)
            for dd in D[eval(nm[k],{},v)==24]:
                w=dict(a=aa,b=bb,c=int(dd)+xx,d=int(dd)); s=[j for j in P if eval(nm[j],{},w)==24]
                assert 24 in s and k in s; seen[xx]+=1; bad+=len(s)==2; un+=can(s) not in K; sets[tuple(s)]+=1
    print('pair 24',k,'solutions by x',dict(seen),'| exactly the pair:',bad,'| class not in list:',un)
    for s,c in sets.most_common(3): print('    ',c,' ; '.join(nm[j] for j in s))
