# The minimal impossible division-free sets (region a >= 1, b,c,d >= 601) that the level search of big.cpp relied on:
# candidates (all proper subsets survive) that the final list big_601.txt / nd_prior6.txt does not contain.
# Writes nd_min_impossible.txt ("impossible? | ids |"), to be re-proved by gaps3.py with IMP=1.
L=open('f.txt').read().split('\n'); n=int(L[0])
CO=[list(map(int,l.split()[1:])) for l in L[1:n+1]]
tok=' '.join(L[n+1:]).split(); SY=[[int(x) for x in tok[i*n:(i+1)*n]] for i in range(24)]
P=[k for k in range(n) if abs(CO[k][16])==1 and not any(CO[k][17:])]
def fixes_a(p):
    "the relabeling keeps a in place: every formula's image has the same value when a is kept"
    import itertools
    for q in itertools.permutations(range(4)):
        if q[0]: continue
        def img(k):
            v=[0]*16
            for m in range(16):
                w=sum(1<<q[i] for i in range(4) if m>>i&1); v[w]=CO[k][m]
            return v
        if all(img(k)==CO[p[k]][:16] or [-x for x in img(k)]==CO[p[k]][:16] for k in P): return True
    return False
S=[p for p in SY if fixes_a(p)]; assert len(S)==6, len(S)
canon=lambda s:min(tuple(sorted(p[x] for x in s)) for p in S)
listed=set()
for l in open('nd_prior6.txt'):
    t=l.split('@')[0].split(); listed.add(canon([int(x) for x in t[1:]]))
out=[]; alive={()}; lv=1
while alive:
    cand={canon(t+(k,)) for t in alive for k in P if (not t or k>t[-1]) and all(tuple(x for x in t+(k,) if x!=y) in alive for y in t)}
    out+=sorted(c for c in cand if c not in listed)
    alive={tuple(sorted(p[x] for x in c)) for c in cand if c in listed for p in S}
    print('size',lv,'candidates',len(cand),'impossible',sum(1 for c in cand if c not in listed),'survivors',sum(1 for c in cand if c in listed)); lv+=1
open('nd_min_impossible.txt','w').write(''.join('candidate | %s |\n'%' '.join(map(str,c)) for c in out))
print('minimal impossible sets',len(out))
