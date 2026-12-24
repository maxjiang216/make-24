# Empirical: solutions with all numbers <=R; a quantity is called bounded if its max is
# the same for R=50 and R=100 (and well below 50). Evidence, not proof.
import numpy as np, collections
L=open('f.txt').read().split('\n'); n=int(L[0])
nm=[l.split()[0] for l in L[1:n+1]]; F=[list(map(int,l.split()[1:])) for l in L[1:n+1]]
pr=[list(map(int,l.split())) for l in L[n+1:n+25]]
reps=sorted({min(p[k] for p in pr) for k in range(n)})
R=100; g=np.arange(1,R+1); a,b,c=[x.ravel() for x in np.meshgrid(g,g,g,indexing='ij')]
mo=[(a if m&1 else 1)*(b if m&2 else 1)*(c if m&4 else 1)*np.ones_like(a) for m in range(8)]
lin=lambda f,o:sum(f[m+o]*mo[m] for m in range(8) if f[m+o]) + 0*a
C=collections.defaultdict(list)
for k in reps:
    f=F[k]; q,p,s,r=(lin(f,o) for o in (0,8,16,24)); A=p-24*r; N=24*s-q
    ok=(A!=0); d=np.zeros_like(a); d[ok]=N[ok]//A[ok]; ok&=(d*A==N)&(d>=1)&(d<=R)&(r*d+s!=0)
    X=[np.stack([a[ok],b[ok],c[ok],d[ok]])]
    fr=(A==0)&(N==0)
    if fr.any():
        for t in range(1,R+1):
            o=fr&(r*t+s!=0); X.append(np.stack([a[o],b[o],c[o],np.full(o.sum(),t)]))
    X=np.concatenate(X,1); S=X[:,X.max(0)<=50]
    bd=lambda h:S.size and h(X).max()==h(S).max() and h(X).max()<45
    v=[i for i in range(4) if bd(lambda Y:Y[i])]
    D=[(i,j) for i in range(4) for j in range(i) if not(i in v and j in v) and bd(lambda Y:abs(Y[i]-Y[j]))]
    sp=bd(lambda Y:Y.max(0)-Y.min(0))
    C[(len(v)==4,bool(sp),len(v),len(D))].append((nm[k],''.join('abcd'[i] for i in v),[ 'abcd'[j]+'-'+'abcd'[i] for i,j in D]))
for key in sorted(C,reverse=True):
    print('all bounded=%s spread bounded=%s #bounded vars=%d #bounded diffs=%d :: %d formulas'%(*key,len(C[key])))
    for x in C[key][:4]: print('    ',*x)
