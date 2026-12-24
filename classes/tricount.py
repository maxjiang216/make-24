# Candidate triples (every pair solvable), witnessed ones (inside a known class), unwitnessed -> mc/rest.npy
# (canonical keys (x*n+y)*n+z, min over the 24 relabelings). usage: python tricount.py   (~4 min)
import numpy as np, itertools, time
t0=time.time()
L=open('f.txt').read().split('\n'); n=int(L[0]); names=[l.split()[0] for l in L[1:n+1]]; idx={x:i for i,x in enumerate(names)}
pr=np.array([list(map(int,l.split())) for l in L[n+1:n+25]])
I,J=np.triu_indices(n,1); best=None
for p in pr:
    x,y=p[I],p[J]; k=np.minimum(x,y)*n+np.maximum(x,y); best=k if best is None else np.minimum(best,k)
M=np.zeros((n,n),np.int64); M[I,J]=best; M[J,I]=best
T=set(); classes=[]
for f in ('classes.txt','classes3_110.txt','classes3_600.txt','e4_601_1200.txt'):
    for l in open(f):
        s=tuple(sorted(idx[x] for x in l.split('|')[2].split())); classes.append(s)
classes=set(classes)
import glob
for f in glob.glob('probe/*.txt'):
    try:
        for l in open(f):
            p=l.split('|')
            if len(p)>2: classes.add(tuple(sorted(idx[x] for x in p[2].split())))
    except Exception as e: pass
for s in classes:
    if len(s)>1:
        a,b=np.triu_indices(len(s),1); s=np.array(s); T.update(M[s[a],s[b]].tolist())
big={M[idx[w[5]],idx[w[6]]] for w in map(str.split,open('big_witnesses.txt'))}
dw={M[int(l.split('|')[1].split()[0]),int(l.split('|')[1].split()[1])] for l in open('div_status.txt') if l.startswith('witness')}
solv=T|big|dw
print('classes',len(classes),'solvable canonical pairs',len(solv),'(T',len(T),'big',len(big),'div',len(dw),')')
A=np.isin(M,np.array(sorted(solv))); np.fill_diagonal(A,False)
div=np.array(['/' in x for x in names])
# canonical triples
P=pr
def canon(x,y,z):
    best=None
    for p in P:
        t=np.sort(np.stack([p[x],p[y],p[z]]),axis=0); k=(t[0]*n+t[1])*n+t[2]
        best=k if best is None else np.minimum(best,k)
    return best
cand=set()
for x in range(n):
    ys=np.nonzero(A[x])[0]; ys=ys[ys>x]
    for y in ys:
        zs=np.nonzero(A[x]&A[y])[0]; zs=zs[zs>y]
        if len(zs)==0: continue
        k=canon(np.full(len(zs),x),np.full(len(zs),y),zs); cand.update(k.tolist())
print('candidate canonical triples',len(cand),time.time()-t0)
wit=set()
for s in classes:
    if len(s)>=3:
        c=np.array(list(itertools.combinations(s,3)))
        wit.update(canon(c[:,0],c[:,1],c[:,2]).tolist())
print('witnessed triples',len(wit),'not candidate?',len(wit-cand))
rest=cand-wit
dd=lambda k:(div[k//(n*n)] or div[(k//n)%n] or div[k%n])
print('unwitnessed',len(rest),'with division',sum(1 for k in rest if dd(k)),'division-free',sum(1 for k in rest if not dd(k)))
np.save('mc/rest.npy',np.array(sorted(rest)))
print(time.time()-t0)
