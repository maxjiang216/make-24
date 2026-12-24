# usage: python realpts.py  (reads mc/tri_s5000.cert; samples survivors / LP-killed triples)
# Numeric (evidence only): does the real curve of a triple enter the large region? For each slot k (x_k >= 1, others
# >= 601) and each choice of two fixed coordinates, grid them log-uniformly, solve the first pair for the other two
# (quadratic), keep real points in the region, look for a sign change of h_3 between neighbouring grid points.
import numpy as np, itertools, sys
L=open('f.txt').read().split('\n'); n=int(L[0])
H=np.array([[int(x) for x in l.split()[1:33]] for l in L[1:n+1]]); H=H[:,:16]-24*H[:,16:]
def coef(h,i,j,u,w,X,Y):
    c=np.zeros((4,)+u.shape)
    for m in range(16):
        t=h[m]*(u if m>>i&1 else 1)*(w if m>>j&1 else 1); c[(m>>X&1)*2+(m>>Y&1)]+=t
    return c  # p q r s : xy x y 1
def evalh(h,P):
    s=0
    for m in range(16):
        t=h[m]
        for v in range(4):
            if m>>v&1: t=t*P[v]
        s=s+t
    return s
g=np.exp(np.linspace(np.log(1),np.log(1e8),160))
def test(t):
    f,gg,hh=H[t[0]],H[t[1]],H[t[2]]
    for i,j in itertools.combinations(range(4),2):
        X,Y=[z for z in range(4) if z not in (i,j)]
        U,W=np.meshgrid(g,g,indexing='ij')
        p1,q1,r1,s1=coef(f,i,j,U,W,X,Y)[::-1][::-1][[3,2,1,0]]
        p2,q2,r2,s2=coef(gg,i,j,U,W,X,Y)[[3,2,1,0]]
        A=r1*p2-r2*p1; B=r1*q2+s1*p2-r2*q1-s2*p1; C=s1*q2-s2*q1
        Dd=B*B-4*A*C
        for e in (-1,1):
            with np.errstate(all='ignore'):
                y=(-B+e*np.sqrt(np.where(Dd>=0,Dd,np.nan)))/(2*A)
                x=-(r1*y+s1)/(p1*y+q1)
            P=[None]*4; P[i]=U; P[j]=W; P[X]=x; P[Y]=y
            with np.errstate(all='ignore'):
                val=evalh(hh,P)/np.maximum(1,np.abs(x)*np.abs(y)*U*W)
                for k in range(4):
                    ok=np.ones(U.shape,bool)
                    for v in range(4): ok&=(P[v]>=(1 if v==k else 601))
                    ok&=np.isfinite(val)
                    for ax in (0,1):
                        a_=np.take(val,range(len(g)-1),axis=ax); b_=np.take(val,range(1,len(g)),axis=ax)
                        oa=np.take(ok,range(len(g)-1),axis=ax)&np.take(ok,range(1,len(g)),axis=ax)
                        if np.any(oa&(np.sign(a_)*np.sign(b_)<0)): return True
    return False
rows=[l for l in open('mc/tri_s5000.cert')]
import random; random.seed(0)
sv=[l for l in rows if not l.rstrip().endswith('all')]; kl=[l for l in rows if l.rstrip().endswith('all')]
for name,S in (('survivors',random.sample(sv,300)),('LP-killed',random.sample(kl,150))):
    r=sum(test(list(map(int,l.split('|')[0].split()))) for l in S); print(name,len(S),'real crossing in large region:',r)
