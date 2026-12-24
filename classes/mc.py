# For each solvable pair (three numbers >=601): N = witnesses seen, and for every other formula h the share
# of those witnesses where h also holds. share=1 -> rule guess; the largest share <1 = most tempting fake.
import collections
exec(open('closure.py').read().split("bad={can")[0])
hits=collections.Counter()
import glob
for f in ['ndwit_601_2000.txt']+glob.glob('ndwitA_601_2000.txt')+glob.glob('ndwitB_2001_*.txt'):
    for l in open(f):
        _,c,s=l.split('|'); s=[int(k) for k in s.split()]
        for p in S3: hits[frozenset(p[k] for k in s)]+=int(c)
by=collections.defaultdict(list)
for r in hits:
    for k in r: by[k].append(r)
P=[tuple(map(int,l.split('@')[0].split()[1:])) for l in open('nd_prior4.txt') if l[0]=='2']; P=[s for s in P if len(s)==2]
NR=[];fake=[];alone=[];few=0;none=0
for s in P:
    R=[r for r in by[s[0]] if s[1] in r]; N=sum(hits[r] for r in R)
    if not N: none+=1; continue
    c=collections.Counter()
    for r in R:
        for k in r:
            if k not in s: c[k]+=hits[r]
    if any(v==N for v in c.values()): NR.append(N)
    t=[v/N for v in c.values() if v<N]; fake.append((max(t) if t else 0,N,s))
q=lambda v:[sorted(v)[int(len(v)*x)] for x in (0,.1,.25,.5,.75,.9)]+[max(v)]
print('pairs',len(P),'without counted witnesses',none)
print('rule guesses',len(NR),'witnesses behind each: min/10/25/50/75/90%/max',q(NR)); print('guesses resting on <10 witnesses:',sum(x<10 for x in NR),' <100:',sum(x<100 for x in NR))
f=[x[0] for x in fake]; print('most tempting fake share per pair: min/10/25/50/75/90%/max',[round(x,4) for x in q(f)])
print('pairs whose best fake share >0.5:',sum(x>.5 for x in f),' >0.9:',sum(x>.9 for x in f))
for p,N,s in sorted(fake,reverse=True)[:6]: print('  share %.4f N=%d'%(p,N),[nm[k] for k in s])
