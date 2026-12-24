# Large-region pair graph at cutoff 601: solvable pairs minus those certified in all four slots by certreg
# (mc/case3_601.cert), triangle count, and the open triples still in the graph -> mc/rest_large601.npy.
# Needs: mc/pair_x2.npy (pairreg.py), mc/p_G100.sig.rest.npy (mcan.py), mc/case3_601.cert (certreg).
import numpy as np
L=open('f.txt').read().split('\n'); n=int(L[0]); names=[l.split()[0] for l in L[1:n+1]]
pr=np.array([list(map(int,l.split())) for l in L[n+1:n+25]])
I,J=np.triu_indices(n,1); best=None
for p in pr:
    x,y=p[I],p[J]; k=np.minimum(x,y)*n+np.maximum(x,y); best=k if best is None else np.minimum(best,k)
M=np.zeros((n,n),np.int64); M[I,J]=best; M[J,I]=best
sol,x2=np.load('mc/pair_x2.npy')
c2={int(l.split()[0])*n+int(l.split()[1]) for l in open('mc/case3_601.cert') if l.rstrip().endswith('all')}
keep=np.array([k for k in sol if k not in c2]); print('large-region graph pairs',len(keep))
A=np.isin(M,keep).astype(np.float64); np.fill_diagonal(A,0); t=np.trace(A@A@A)/6
print('triangles raw %d ~canon %d'%(t,t/24))
div=np.array(['/' in x for x in names])
rest=np.load('mc/p_G100.sig.rest.npy'); x=rest//(n*n); y=(rest//n)%n; z=rest%n
ok=A[x,y].astype(bool)&A[x,z].astype(bool)&A[y,z].astype(bool)
print('open triples',len(rest),'in large-region graph',int(ok.sum()),'with division',int((ok&(div[x]|div[y]|div[z])).sum()))
np.save('mc/rest_large601.npy',rest[ok])
