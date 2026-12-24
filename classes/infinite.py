# Proves classes infinite from the families printed by gaps.py (IN = its output). A family is a tuple of polynomials; fix all
# parameters but one and let that one, t, grow. Infinite if every number is eventually >= 1, every formula of S is identically 24,
# and no other formula is identically 24 (each other formula then agrees with 24 for finitely many t only).
import sys,re,random
from sympy import symbols,Poly,sympify
L=open('f.txt').read().split('\n'); n=int(L[0]); nm=[l.split()[0] for l in L[1:n+1]]
pr=[list(map(int,l.split())) for l in L[n+1:n+25]]; P=[k for k in range(n) if '/' not in nm[k]]
can=lambda s:min(tuple(sorted(p[k] for k in s)) for p in pr); T=symbols('T'); random.seed(1)
ix={x:i for i,x in enumerate(nm)}; rows=[l.rstrip('\n').split(' | ') for l in open('nd_classes.txt') if l[0]!='#']
st={can([ix[e] for e in r[2].split()]):r[0] for r in rows}
def eventually(p): return p.LC()>0 if p.degree()>0 else p.LC()>=1
def test(S,fam):
    vs=sorted(set(re.findall(r'\b(?:[abcd]|t\d+)\b',fam)))
    for v in vs:
        for _ in range(12):
            env={w:(T if w==v else random.choice([1,2,3,5,7,30,617,701,1009,2003])) for w in vs}
            x=[Poly(sympify(e),T) for e in eval('('+fam.replace('^','**')+')',{},env)]
            if not all(eventually(p) for p in x) or all(p.degree()<=0 for p in x): continue
            hit={k for k in P if eval(nm[k],{},dict(zip('abcd',x)))==Poly(24,T)}
            if hit==set(S): return [str(p.as_expr()) for p in x]
W={}
for l in open(sys.argv[1]):
    p=l.split(' | ')
    if p[0]!='family': continue
    S=[int(k) for k in p[1].split()]; c=can(S)
    if c in W: continue
    w=test(S,re.match(r'\((.*)\) with',p[3]).group(1))
    if w: W[c]=w
import collections
print('classes with an infinite line/curve family',len(W),collections.Counter(st[c] for c in W))
print('still open',sum(1 for c in st if st[c]=='open' and c not in W))
with open('nd_infinite.txt','w') as o:
    for c,w in sorted(W.items()): o.write('%s | %s\n'%(' '.join(map(str,c)),', '.join(w)))
