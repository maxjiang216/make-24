# Analyse mcdiv output: new classes (solution sets not in the known class files, up to relabeling) and which
# candidate triples are now witnessed. usage: python mcan.py SIGFILE [REST.npy]  (REST: unwitnessed canonical triples)
import sys, itertools, glob, numpy as np
L=open('f.txt').read().split('\n'); n=int(L[0]); names=[l.split()[0] for l in L[1:n+1]]; idx={x:i for i,x in enumerate(names)}
P=np.array([list(map(int,l.split())) for l in L[n+1:n+25]])
def cset(s):
    s=list(s); return min(tuple(sorted(P[p][list(s)].tolist())) for p in range(24))
def ctri(c):
    best=None
    for p in P:
        t=np.sort(p[c],axis=1); k=(t[:,0]*n+t[:,1])*n+t[:,2]; best=k if best is None else np.minimum(best,k)
    return best
known=set()
for f in ['classes.txt','classes3_110.txt','classes3_600.txt','e4_601_1200.txt']+glob.glob('probe/*.txt'):
    for l in open(f):
        p=l.split('|')
        if len(p)>2:
            try: known.add(cset(idx[x] for x in p[2].split()))
            except KeyError: pass
sig=[(l.split('|')[1].strip(),tuple(map(int,l.split('|')[3].split()))) for l in open(sys.argv[1])]
new={}
for w,s in sig:
    c=cset(s)
    if c not in known: new.setdefault(c,w)
print('known classes',len(known),'mc signatures',len(sig),'new classes',len(new))
from collections import Counter
print('new by size',sorted(Counter(len(c) for c in new).items())[:15])
with open(sys.argv[1]+'.new','w') as o:
    for c,w in new.items(): o.write('%s | %d | %s\n'%(w,len(c),' '.join(map(str,c))))
if len(sys.argv)>2:
    rest=np.load(sys.argv[2]); hit=set()
    for _,s in sig:
        if len(s)>=3:
            c=np.array(list(itertools.combinations(s,3))); hit.update(ctri(c).tolist())
    r=np.isin(rest,np.fromiter(hit,np.int64)); print('open triples',len(rest),'now witnessed',int(r.sum()),'left',int((~r).sum()))
    np.save(sys.argv[1]+'.rest.npy',rest[~r])
