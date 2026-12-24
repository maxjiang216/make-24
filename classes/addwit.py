# usage: addwit.py out witness-file result-file...: full division-free solution set of every point the prover found
import sys
L=open('f.txt').read().split('\n'); n=int(L[0]); P=[]
for k,l in enumerate(L[1:n+1]):
    v=list(map(int,l.split()[1:]))
    if abs(v[16])==1 and not any(v[17:]): P.append((k,[(m,c*v[16]) for m,c in enumerate(v[:16]) if c]))
S=set(); lines=open(sys.argv[2]).read().splitlines()
for f in sys.argv[3:]:
    for l in open(f):
        w=l.split('@')[1].split()
        if len(w)!=4: continue
        x=list(map(int,w)); mo=[1]*16
        for m in range(16):
            for i in range(4):
                if m>>i&1: mo[m]*=x[i]
        s=tuple(k for k,p in P if sum(c*mo[m] for m,c in p)==24)
        if len(s)>1 and s not in S: S.add(s); lines.append(' '.join(w)+' |1| '+' '.join(map(str,s)))
pr=[list(map(int,l.split())) for l in L[n+1:n+25]]
# points with all four numbers >=601: the unrestricted number can be any of them
ex=set()
for l in lines:
    if min(map(int,l.split('|')[0].split()))>=601:
        s=[int(k) for k in l.split('|')[2].split()]
        for p in pr: ex.add(tuple(sorted(p[k] for k in s)))
lines+=['all4 |1| '+' '.join(map(str,s)) for s in ex]; print('relabeled all-large sets',len(ex))
open(sys.argv[1],'w').write('\n'.join(lines)+'\n'); print('new sets from prover points',len(S),'total lines',len(lines))
