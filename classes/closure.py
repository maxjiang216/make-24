# First pass at "does it appear alone?" for no-division sets with three numbers >=601.
# Rows = exact solution sets of known points (labelled, unrestricted number = a).
# closure(S) = intersection of all rows containing S: a GUESS at what S forces, to be proved.
import sys,collections
L=open('f.txt').read().split('\n'); n=int(L[0]); idx={l.split()[0]:i for i,l in enumerate(L[1:n+1])}; nm=list(idx)
V=[list(map(int,l.split()[1:])) for l in L[1:n+1]]; pr=[list(map(int,l.split())) for l in L[n+1:n+25]]
poly=[abs(v[16])==1 and not any(v[17:]) for v in V]
# relabelings fixing a: those fixing the formula sets {contains a alone as factor}: use a*(b*c*d)-free test on a-(d*c)*b
k0=next(i for i in range(n) if poly[i] and {m:c*V[i][16] for m,c in enumerate(V[i][:16]) if c}=={1:1,14:-1})
S3=[p for p in pr if p[k0]==k0]; assert len(S3)==6
can=lambda s,G:min(tuple(sorted(p[k] for k in s)) for p in G)
K={can([idx[x] for x in l.split('|')[2].split() if poly[idx[x]]],pr) for f in ('classes3_600.txt','e4_601_1200.txt') for l in open(f) if any(poly[idx[x]] for x in l.split('|')[2].split())}
rows=set()
for l in open('ndwit_all.txt'):
    s=[int(k) for k in l.split('|')[2].split()]
    for p in S3: rows.add(frozenset(p[k] for k in s))
bad={can(r,pr) for r in rows}-K
print('known classes',len(K),'| distinct large-region rows',len(rows),'| classes they hit',len({can(r,pr) for r in rows}),'| NOT in known list',len(bad))
by=collections.defaultdict(list)
for r in rows:
    for k in r: by[k].append(r)
P=[tuple(map(int,l.split('@')[0].split()[1:])) for l in open('nd_prior4.txt') if l[0]=='2']
G=open('nd_guess.txt','w'); A=open('nd_alone.txt','w')
for z in range(2,8):
    c=collections.Counter(); ex={}
    for s in (s for s in P if len(s)==z):
        R=[r for r in by[s[0]] if all(k in r for k in s)]
        if not R: t='no exact row yet'
        elif frozenset(s) in R: t='appears alone'; A.write(' '.join(map(str,s))+'\n')
        else:
            cl=frozenset.intersection(*R); t='guess: forces more' if len(cl)>z else 'closed but never alone (either/or?)'
            if len(cl)>z: G.write(' '.join(map(str,s))+' | '+' '.join(map(str,sorted(cl-set(s))))+'\n')
            if len(cl)>z: ex.setdefault('f',[]).append((s,cl-set(s),len(R)))
        c[t]+=1; ex.setdefault(t,[]).append(s)
    print('size',z,dict(c))
    for s,e,m in sorted(ex.get('f',[]),key=lambda t:-t[2])[:4]: print('   ',[nm[k] for k in s],'=> ',[nm[k] for k in e][:4],f'({m} rows)')
    for t in ('no exact row yet','closed but never alone (either/or?)'):
        for s in ex.get(t,[])[:3]: print('   ',t,[nm[k] for k in s])
