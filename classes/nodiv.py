# Restrict to formulas without division (polynomials) and project the known classes.
import collections
L=open('f.txt').read().split('\n'); n=int(L[0]); nm=[];poly=[]
for l in L[1:n+1]:
    t=l.split(); v=list(map(int,t[17:])); nm.append(t[0]); poly.append(abs(v[0])==1 and not any(v[1:]))
idx={s:i for i,s in enumerate(nm)}; pr=[list(map(int,l.split())) for l in L[n+1:n+25]]
P=[k for k in range(n) if poly[k]]; orb=lambda k:min(p[k] for p in pr)
print('division-free formulas',len(P),'up to relabeling',len({orb(k) for k in P}))
pc=lambda i,j:min(tuple(sorted((p[i],p[j]))) for p in pr)
allp={pc(i,j) for a,i in enumerate(P) for j in P[:a]}
op={pc(*map(int,l.split()[:2])) for l in open('c_open3.txt')}
C={};cache={}
for l in open('classes3_600.txt'):
    rep,_,s=l.split('|'); s=tuple(k for k in (idx[x] for x in s.split()) if poly[k])
    if not s: continue
    if s not in cache: cache[s]=min(tuple(sorted(p[k] for k in s)) for p in pr)
    r=sorted(map(int,rep.split())); c=cache[s]
    if c not in C or (r[1],r[3])<(C[c][1],C[c][3]): C[c]=r
seen={pc(i,j) for c in C for a,i in enumerate(c) for j in c[:a]}
print('pairs',len(allp),'can occur',len(allp&seen),'open',len(allp&op),'impossible',len(allp-seen-op))
print('classes found',len(C),'by #solutions',sorted(collections.Counter(map(len,C)).items()))
b=collections.Counter(r[1] for r in C.values())
print('last new class at second-smallest =',max(b),' tail:',sorted(b.items())[-12:])
for r in sorted(C.values(),key=lambda r:-r[3])[:3]: print('  largest',r)
for c,r in sorted(C.items(),key=lambda t:-t[1][1])[:4]: print('  latest',r,[nm[k] for k in c])
print('open pairs:',[(nm[i],nm[j]) for i,j in sorted(allp&op)][:12])
